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
#include <cstring>
#include <algorithm>
#include <functional>

#include <Wt/WPen.h>
#include <Wt/WFont.h>
#include <Wt/WBrush.h>
#include <Wt/WColor.h>
#include <Wt/WRectF.h>
#include <Wt/WPointF.h>
#include <Wt/WString.h>
#include <Wt/WPainter.h>
#include <Wt/WPainterPath.h>
#include <Wt/WApplication.h>
#include <Wt/WPaintDevice.h>

#include <nlohmann/json.hpp>

#include "SpecUtils/StringAlgo.h"

#include "io/DetectorResponse.h"

#include "InterSpec/InterSpec.h"
#include "InterSpec/CeeLoUtils.h"
#include "InterSpec/ColorTheme.h"
#include "InterSpec/PhysicalUnits.h"
#include "InterSpec/SpectrumChartImage.h"
#include "InterSpec/DetectorGeometryDiagram.h"

using namespace Wt;
using namespace std;

namespace
{
  const double kPi = 3.14159265358979323846;

  /** The English text of every `dgd-*` key, so #buildModel can be exercised (unit tests) with no
   Wt session; with a session the message bundle wins. */
  const char *english_text( const char *key )
  {
    static const std::pair<const char *,const char *> table[] = {
      { "dgd-front",        "front (source side)" },
      { "dgd-crystal",      "Active crystal volume" },
      { "dgd-dead",         "Dead layer (inactive crystal)" },
      { "dgd-bore",         "Bore hole (void)" },
      { "dgd-layer",        "Layer {1}: {2}" },
      { "dgd-collimator",   "Collimator: {1}" },
      { "dgd-material",     "{1} ({2} g/cm\xc2\xb3)" },
      { "dgd-dims-cyl",     "Diameter {1}, length {2}" },
      { "dgd-dims-box",     "{1} \xc3\x97 {2} \xc3\x97 {3} (width \xc3\x97 height \xc3\x97 length)" },
      { "dgd-fillet",       "Front edge fillet radius {1}" },
      { "dgd-bore-dims",    "Diameter {1}, depth {2} from the back{3}" },
      { "dgd-bore-rounded", " (rounded tip)" },
      { "dgd-dead-dims",    "Front {1}, side {2}" },
      { "dgd-dead-dims-back", "Front {1}, side {2}, back {3}" },
      { "dgd-layer-dims",   "Front {1}, side {2}; outer diameter {3}" },
      { "dgd-layer-back",   "Back plate {1}" },
      { "dgd-coll-dims",    "Thickness {1}, extends {2} past the face; inner diameter {3}" },
      { "dgd-volume",       "Volume: {1} cm\xc2\xb3" },
      { "dgd-mass",         "Mass: {1}" },
      { "dgd-void",         "(empty)" },
      { "dgd-vacuum",       "vacuum" }
    };

    for( const auto &entry : table )
    {
      if( strcmp( entry.first, key ) == 0 )
        return entry.second;
    }

    return key;
  }//english_text(...)


  /** `WString::tr(key)` in a session, else (or if the message bundle is not loaded, where it gives
   "??key??") the English text. */
  WString text( const char *key )
  {
    if( WApplication::instance() )
    {
      const WString txt = WString::tr( key );
      const std::string utf8 = txt.toUTF8();
      if( (utf8.size() < 4) || (utf8.compare( 0, 2, "??" ) != 0) )
        return txt;
    }
    return WString::fromUTF8( english_text(key) );
  }//text(...)


  WString length_str( const double cm )
  {
    return WString::fromUTF8( PhysicalUnits::printToBestLengthUnitsCompact( cm * PhysicalUnits::cm, 4 ) );
  }

  WString mass_str( const double grams )
  {
    return WString::fromUTF8( PhysicalUnits::printToBestMassUnits( grams * PhysicalUnits::gram ) );
  }

  WString compact_str( const double value )
  {
    return WString::fromUTF8( SpecUtils::printCompact( value, 3 ) );
  }


  /** Volume a quarter-torus fillet of radius `r_b` removes from the front edge of a cylinder of
   radius `R` (Pappus: the (1 - pi/4) r_b^2 corner cross-section swept around its centroid, plus
   the correction for the centroid sitting inside the sweep radius). */
  double fillet_volume( const double R, const double r_b )
  {
    if( (r_b <= 0.0) || (R <= r_b) )
      return 0.0;
    return 2.0*kPi*(R - r_b)*r_b*r_b*(1.0 - kPi/4.0) + kPi*r_b*r_b*r_b/3.0;
  }

  /** Volume of the bore solid between the axial positions `z0` and `z1`, given a bore of radius
   `R_b` whose apex (tip) is at `z_apex` and which runs back to `z_back`.

   A z-range rather than a depth, because the active crystal and the dead layer each take only
   part of the bore: with a hemispherical tip the bore's cross-section varies over the first
   `R_b` of its length, so "the length of the overlap" is not enough to say how much of the bore
   lies in a given slab.
   */
  double bore_volume_between( const double R_b, const double z_apex, const double z_back,
                              const bool rounded, const double z0, const double z1 )
  {
    const double lo = std::max( z0, z_apex );
    const double hi = std::min( z1, z_back );
    if( (R_b <= 0.0) || (hi <= lo) )
      return 0.0;

    // Hemispherical tip: r(z)^2 = R_b^2 - (z_apex + R_b - z)^2 over [z_apex, z_apex + R_b].
    double volume = 0.0;
    double straight_from = lo;
    if( rounded )
    {
      const double cap_end = std::min( hi, z_apex + R_b );
      if( cap_end > lo )
      {
        // Integral of pi*(R_b^2 - u^2) du, u = (z_apex + R_b) - z, taken between the two ends.
        const double u_lo = (z_apex + R_b) - cap_end;   //u decreases as z grows
        const double u_hi = (z_apex + R_b) - lo;
        auto anti = [R_b]( const double u ){ return R_b*R_b*u - u*u*u/3.0; };
        volume += kPi * ( anti(u_hi) - anti(u_lo) );
        straight_from = cap_end;
      }
    }//if( rounded )

    if( hi > straight_from )
      volume += kPi*R_b*R_b*(hi - straight_from);

    return volume;
  }


  /** Appends the sorted, unique members of `values` that lie within [lo, hi]. */
  void add_knots( std::vector<double> &knots, const std::vector<double> &values,
                  const double lo, const double hi )
  {
    for( const double v : values )
    {
      if( (v >= lo - 1e-12) && (v <= hi + 1e-12) )
        knots.push_back( v );
    }
  }

  void finish_knots( std::vector<double> &knots )
  {
    std::sort( begin(knots), end(knots) );
    knots.erase( std::unique( begin(knots), end(knots),
                              []( double a, double b ){ return std::fabs(a - b) < 1e-9; } ),
                 end(knots) );
  }
}//namespace


DetectorGeometryDiagram::DetectorGeometryDiagram()
  : WContainerWidget(),
    m_geometryJson(),
    m_stale( false ),
    m_fitOrientation( false ),
    m_jsDefined( false )
{
  addStyleClass( "DetectorGeometryDiagram" );

  InterSpec *viewer = InterSpec::instance();
  if( viewer )
    viewer->useMessageResourceBundle( "DetectorGeometryDiagram" );

  wApp->require( "InterSpec_resources/d3.v3.min.js", "d3.v3.js" );
  wApp->require( "InterSpec_resources/DetectorGeometryDiagram.js" );
  wApp->useStyleSheet( "InterSpec_resources/DetectorGeometryDiagram.css" );
}//DetectorGeometryDiagram constructor


DetectorGeometryDiagram::~DetectorGeometryDiagram()
{
}


void DetectorGeometryDiagram::doXsJs( const std::string &method_call )
{
  // See the note on this function in the header: the element and the object may both be absent.
  doJavaScript( "{const c=" + jsRef() + ";if(c&&c.xs){c.xs." + method_call + ";}}" );
}//doXsJs(...)


void DetectorGeometryDiagram::defineJavaScript()
{
  m_jsDefined = true;

  // minPx: the thinnest a layer may draw, so a 10-um window is still a visible line.
  // minRoomPx / minRoomHeightPx: below this much room in the row it shares, the drawing hides
  //   itself rather than being squeezed, pushed underneath, or drawn as a sliver.
  // fitOrientation: see setFitOrientation.
  //
  // Guarded: `jsRef()` is a getElementById, which is null while this widget is only a stub on a tab
  //  that has not been shown.  Wt re-applies JavaScript members when the real element replaces the
  //  stub, so the object gets built then instead.
  setJavaScriptMember( "xs", "(function(){const e=" + jsRef()
                             + ";return e ? new DetectorGeometryDiagram(e,"
                               " {minPx: 2, minRoomPx: 80, minRoomHeightPx: 120, fitOrientation: "
                             + string( m_fitOrientation ? "true" : "false" ) + "}) : null;})()" );

  setJavaScriptMember( "resizeObserver",
    "new ResizeObserver(entries => {"
      "for (let entry of entries) {"
        "if( entry.target && (entry.target.id === '" + id() + "') ){"
          "const c=" + jsRef() + ";"
          "if(c && c.xs)"
            "c.xs.handleResize();"
        "}"
      "}"
    "});"
  );

  doJavaScript( "{const e=" + jsRef() + ";if(e&&e.resizeObserver)e.resizeObserver.observe(e);}" );

  // Re-send what the drawing is currently showing, rather than replaying a one-shot queue: this runs
  //  again whenever the client-side object is (re)built, and the object that is built is empty.
  if( !m_geometryJson.empty() )
    doXsJs( "setData(" + m_geometryJson + ")" );
}//defineJavaScript()


void DetectorGeometryDiagram::render( Wt::WFlags<Wt::RenderFlag> flags )
{
  const bool renderFull = flags.test( Wt::RenderFlag::Full );

  WContainerWidget::render( flags );

  // `!m_jsDefined` as well as the Full flag: a first render does not always carry it, and without
  //  the client-side object every call hits `undefined`.
  if( renderFull || !m_jsDefined )
    defineJavaScript();
}//render(...)


void DetectorGeometryDiagram::setGeometry( const ceelo::GeometryDescriptor &gd )
{
  m_geometryJson = toJson( buildModel(gd) );   //kept so defineJavaScript can re-send it
  doXsJs( "setData(" + m_geometryJson + ")" );
  setStale( false );
}//setGeometry(...)


void DetectorGeometryDiagram::setFitOrientation( const bool fit )
{
  if( fit == m_fitOrientation )
    return;
  m_fitOrientation = fit;
  doXsJs( string("setFitOrientation(") + (fit ? "true" : "false") + ")" );
}//setFitOrientation(...)


void DetectorGeometryDiagram::setStale( const bool stale )
{
  if( stale == m_stale )
    return;
  m_stale = stale;
  toggleStyleClass( "DgdStale", stale );
}//setStale(...)


DetectorGeometryDiagram::Model DetectorGeometryDiagram::buildModel( const ceelo::GeometryDescriptor &gd )
{
  Model model;

  const bool box = (gd.shape == ceelo::DetectorShape::Box);
  const vector<double> &dims = gd.dimensions_cm;
  if( dims.size() < (box ? 3u : 2u) )
    return model;   //nothing sensible to draw

  model.box = box;

  // Transverse extents are stored as halves, the length in full (CeeLo's convention); the x
  //  half-extent plays the role of the radius for a box.
  const double R = dims[0];
  const double hy = box ? dims[1] : 0.0;
  const double L = box ? dims[2] : dims[1];
  if( (R <= 0.0) || (L <= 0.0) )
    return model;

  auto material_name = [&gd]( const int index ) -> string {
    if( (index >= 0) && (index < static_cast<int>(gd.materials.size())) )
      return gd.materials[static_cast<size_t>(index)].name;
    return string();
  };
  auto material_density = [&gd]( const int index ) -> double {
    if( (index >= 0) && (index < static_cast<int>(gd.materials.size())) )
      return gd.materials[static_cast<size_t>(index)].density_g_per_cm3;
    return 0.0;
  };

  // An empty gap rather than a material: named as one (the geometry form lets a layer material be
  //  left blank), or carrying a density no real material has (an imported geometry's filler).
  auto void_material = [&material_name, &material_density]( const int index ) -> bool {
    return CeeLoUtils::isVacuumMaterialName( material_name(index) )
           || (material_density(index) < 1.0E-6);
  };

  // --- the crystal: dead layer (any shape), fillet and bore (cylinders only) ---------------------
  //  For a box the side view is the x cross-section, so `R` (the x half-extent) is the "radius".
  const double r_b = box ? 0.0 : std::max( 0.0, gd.bullet_radius_cm );
  double t_f = 0.0, t_s = 0.0, t_b = 0.0;
  if( gd.dead_layer )
  {
    t_f = std::max( 0.0, gd.dead_layer->front );
    t_s = std::max( 0.0, gd.dead_layer->side );
    t_b = std::max( 0.0, gd.dead_layer->back );
  }
  double R_bore = 0.0, D_bore = 0.0;
  bool rounded = false;
  if( !box && gd.bore && (gd.bore->radius > 0.0) && (gd.bore->depth > 0.0) )
  {
    R_bore = gd.bore->radius;
    D_bore = std::min( gd.bore->depth, L );
    rounded = gd.bore->rounded_tip;
  }

  const double rho_c = R - r_b;                           //fillet arc centre radius
  const double R_a = std::max( 0.0, R - t_s );            //active radius
  const double z_a0 = std::min( t_f, L );                 //active volume front
  const double z_a1 = std::max( z_a0, L - t_b );          //active volume back
  const double r_ba = std::max( 0.0, r_b - std::max(t_f, t_s) );  //fillet of the active volume
  const double rho_ca = R_a - r_ba;
  const double z_apex = L - D_bore;                       //bore apex (tip), from the front

  // Outer radius of the crystal at z (the front-edge fillet is a quarter circle).
  auto rmax_at = [=]( const double z ) -> double {
    if( (r_b <= 0.0) || (z >= r_b) )
      return R;
    if( z <= 0.0 )
      return rho_c;
    const double dz = r_b - z;
    return rho_c + std::sqrt( std::max( 0.0, r_b*r_b - dz*dz ) );
  };
  // Outer radius of the active volume (the fillet, offset inward by the dead layer).
  auto rmax_active_at = [=]( const double z ) -> double {
    if( (r_ba <= 0.0) || (z >= z_a0 + r_ba) )
      return R_a;
    if( z <= z_a0 )
      return rho_ca;
    const double dz = (z_a0 + r_ba) - z;
    return rho_ca + std::sqrt( std::max( 0.0, r_ba*r_ba - dz*dz ) );
  };
  // Inner radius carved by the bore at z (zero ahead of the apex; a hemisphere for a rounded tip).
  auto rmin_bore_at = [=]( const double z ) -> double {
    if( (R_bore <= 0.0) || (z < z_apex) )
      return 0.0;
    if( !rounded || (z >= z_apex + R_bore) )
      return R_bore;
    const double dz = (z_apex + R_bore) - z;
    return std::sqrt( std::max( 0.0, R_bore*R_bore - dz*dz ) );
  };

  // The z values a profile over [z0,z1] is sampled at: its ends, any interior edges, and the arcs
  //  (24 segments each) - a step at an interior z comes out as two planes (just before / just after).
  auto sample_zs = [=]( const double z0, const double z1, const std::vector<double> &edges ) -> std::vector<double> {
    std::vector<double> zs{ z0, z1 };
    add_knots( zs, edges, z0, z1 );
    auto add_arc = [&]( const double a, const double b ){
      if( b <= a )
        return;
      for( int i = 0; i <= 24; ++i )
      {
        const double z = a + (b - a)*i/24.0;
        if( (z >= z0) && (z <= z1) )
          zs.push_back( z );
      }
    };
    if( r_b > 0.0 )
      add_arc( 0.0, r_b );
    if( r_ba > 0.0 )
      add_arc( z_a0, z_a0 + r_ba );
    if( rounded && (R_bore > 0.0) )
      add_arc( z_apex, z_apex + R_bore );
    finish_knots( zs );
    return zs;
  };

  // Builds a profile from radius functions, emitting a plane pair wherever either radius steps.
  auto make_profile = [&]( const std::vector<double> &zs,
                           const std::function<double(double)> &rmin_fn,
                           const std::function<double(double)> &rmax_fn ) -> std::vector<Plane> {
    std::vector<Plane> profile;
    const double eps = 1e-9;
    for( size_t i = 0; i < zs.size(); ++i )
    {
      const double z = zs[i];
      const bool first = (i == 0), last = (i + 1 == zs.size());
      const bool interior = !first && !last;
      const double zb = interior ? (z - eps) : z;   //just before (interior planes only)
      const double za = interior ? (z + eps) : z;   //just after
      const Plane before{ z, std::max(0.0, rmin_fn(zb)), std::max(0.0, rmax_fn(zb)) };
      const Plane after{ z, std::max(0.0, rmin_fn(za)), std::max(0.0, rmax_fn(za)) };
      const bool steps = (std::fabs(before.rmin - after.rmin) > 1e-7)
                         || (std::fabs(before.rmax - after.rmax) > 1e-7);
      if( first )
        profile.push_back( after );
      else if( last )
        profile.push_back( before );
      else if( steps )
      {
        profile.push_back( before );
        profile.push_back( after );
      }else
      {
        profile.push_back( after );
      }
    }//for( size_t i = 0; i < zs.size(); ++i )

    for( Plane &p : profile )
      p.rmax = std::max( p.rmax, p.rmin );
    return profile;
  };

  const string crystal_name = material_name( gd.crystal_material_index );
  const double crystal_density = material_density( gd.crystal_material_index );

  // Crystal volumes (cm3): the whole solid, the bore, the active part, and the dead remainder.
  double v_solid = 0.0, v_active = 0.0, v_bore = 0.0, v_dead = 0.0;
  if( box )
  {
    //The side dead layer is on all four side faces (as RayTrace.cpp's box trace has it)
    v_solid = 4.0*R*hy*L;
    v_active = 4.0*R_a*std::max( 0.0, hy - t_s )*std::max( 0.0, z_a1 - z_a0 );
    v_dead = std::max( 0.0, v_solid - v_active );
  }else
  {
    v_solid = kPi*R*R*L - fillet_volume( R, r_b );
    v_bore = bore_volume_between( R_bore, z_apex, L, rounded, 0.0, L );
    const double active_len = std::max( 0.0, z_a1 - z_a0 );
    // Only the part of the bore that falls inside the active slab comes out of the active volume;
    //  whatever is left of it is inside the dead layer, which is the remainder below.
    //
    //  CeeLo describes this same solid twice more, and all three have to stay in step:
    //  Geometry::trace_cylinder_geometry (external_libs/CeeLo/src/geometry/RayTrace.cpp) builds the
    //  dead layer as outer - active - bore, and Geant4Export writes it as one polycone whose rmin is
    //  the bore over the whole profile.  If one of the three moves, move all three.
    v_active = kPi*R_a*R_a*active_len - fillet_volume( R_a, r_ba )
               - bore_volume_between( R_bore, z_apex, L, rounded, z_a0, z_a1 );
    v_active = std::max( 0.0, v_active );
    v_dead = std::max( 0.0, v_solid - v_bore - v_active );
  }

  // --- regions, outermost first so the crystal and bore draw on top ---------------------------
  std::vector<Region> layer_regions;
  Region collimator_region;
  bool have_collimator = false;

  int drawn_layers = 0;   //what the tooltip numbers: a skipped zero-thickness row must not leave a gap
  double r_in = R;        //inner radius of the next layer (layers start at the crystal radius)
  double hy_in = hy;      //and the box's y half-extent
  double z_if = 0.0;      //inner front z of the next layer (the crystal face, then each layer's front)
  double z_ib = L;        //inner back z of the next layer (the crystal back, then each layer's back)
  for( size_t k = 0; k < gd.layers.size(); ++k )
  {
    const ceelo::LayerSpec &spec = gd.layers[k];
    const double f = std::max( 0.0, spec.front_thickness_cm );
    const double s = std::max( 0.0, spec.side_thickness_cm );
    const double b = gd.layer_back_thickness_cm( k );   //a back plate: z_end past the inner back
    if( (f <= 0.0) && (s <= 0.0) && (b <= 0.0) )
      continue;

    const double r_out = r_in + s;
    const double hy_out = hy_in + s;
    const double z_of = z_if - f;
    const double z_ob = z_ib + b;

    Region region;
    region.id = "layer" + std::to_string( k );
    region.kind = void_material( spec.material_index ) ? "void" : "layer";
    // A cup: a front disk, the side tube, and a back disk - each only when it has a thickness (a
    //  zero-width tube still separates a front disk from a back disk).
    if( f > 0.0 )
      region.profile = { {z_of, 0.0, r_out}, {z_if, 0.0, r_out} };
    if( (s > 0.0) || ((f > 0.0) && (b > 0.0)) )
    {
      region.profile.push_back( {z_if, r_in, r_out} );
      region.profile.push_back( {z_ib, r_in, r_out} );
    }
    if( b > 0.0 )
    {
      region.profile.push_back( {z_ib, 0.0, r_out} );
      region.profile.push_back( {z_ob, 0.0, r_out} );
    }

    // The outer cylinder (or box) less the cavity it wraps.
    if( box )
      region.volume_cm3 = 4.0*r_out*hy_out*(z_ob - z_of) - 4.0*r_in*hy_in*(z_ib - z_if);
    else
      region.volume_cm3 = kPi*r_out*r_out*(z_ob - z_of) - kPi*r_in*r_in*(z_ib - z_if);
    region.volume_cm3 = std::max( 0.0, region.volume_cm3 );
    region.mass_g = region.volume_cm3 * material_density( spec.material_index );

    const bool is_void = (region.kind == "void");
    const string mat = material_name( spec.material_index );
    const WString mat_txt = (is_void && mat.empty()) ? text("dgd-vacuum") : WString::fromUTF8(mat);
    region.tip_title = text("dgd-layer").arg( ++drawn_layers ).arg( mat_txt ).toUTF8();
    if( !is_void )
      region.tip_lines.push_back( text("dgd-material").arg( mat_txt )
                                    .arg( compact_str( material_density(spec.material_index) ) ).toUTF8() );
    region.tip_lines.push_back( text("dgd-layer-dims").arg( length_str(f) ).arg( length_str(s) )
                                  .arg( length_str(2.0*r_out) ).toUTF8() );
    if( b > 0.0 )
      region.tip_lines.push_back( text("dgd-layer-back").arg( length_str(b) ).toUTF8() );
    region.tip_lines.push_back( text("dgd-volume").arg( compact_str(region.volume_cm3) ).toUTF8() );
    // A void has no mass worth quoting (`vacuumMaterialSpec` gives it 1e-25 g/cm3 so the transport
    //  code has something to work with), so say it is empty instead - as the bore does.
    region.tip_lines.push_back( is_void ? text("dgd-void").toUTF8()
                                        : text("dgd-mass").arg( mass_str(region.mass_g) ).toUTF8() );
    layer_regions.push_back( region );

    r_in = r_out;
    hy_in = hy_out;
    z_if = z_of;
    z_ib = z_ob;
  }//for( each layer )

  if( gd.collimator && (gd.collimator->side_thickness_cm > 0.0) )
  {
    const ceelo::CollimatorSpec &spec = *gd.collimator;
    const double t_c = spec.side_thickness_cm;
    const double r_out = r_in + t_c;
    const double hy_out = hy_in + t_c;
    // The tube always spans the whole endcap: it starts at its own extension past the face, or at
    //  the outermost layer's front, whichever is further forward (as the ray trace has it).
    const double z_cs = std::min( spec.z_start_cm, z_if );
    const double z_ce = std::max( spec.z_end_cm, z_ib );   //and reaches back at least as far

    collimator_region.id = "collimator";
    collimator_region.kind = void_material( spec.material_index ) ? "void" : "collimator";
    collimator_region.profile = { {z_cs, r_in, r_out}, {z_ce, r_in, r_out} };
    if( box )
      collimator_region.volume_cm3 = 4.0*(r_out*hy_out - r_in*hy_in)*(z_ce - z_cs);
    else
      collimator_region.volume_cm3 = kPi*(r_out*r_out - r_in*r_in)*(z_ce - z_cs);
    collimator_region.mass_g = collimator_region.volume_cm3 * material_density( spec.material_index );

    const bool coll_void = (collimator_region.kind == "void");
    const string mat = material_name( spec.material_index );
    const WString mat_txt = (coll_void && mat.empty()) ? text("dgd-vacuum") : WString::fromUTF8(mat);
    collimator_region.tip_title = text("dgd-collimator").arg( mat_txt ).toUTF8();
    if( !coll_void )
      collimator_region.tip_lines.push_back( text("dgd-material").arg( mat_txt )
                                               .arg( compact_str( material_density(spec.material_index) ) ).toUTF8() );
    // The extension the user entered, measured from the detector face - not from z_cs, which is
    //  pulled forward to the endcap front when the endcap reaches further than the collimator.
    collimator_region.tip_lines.push_back( text("dgd-coll-dims").arg( length_str(t_c) )
                                             .arg( length_str( std::max(0.0, -spec.z_start_cm) ) )
                                             .arg( length_str(2.0*r_in) ).toUTF8() );
    collimator_region.tip_lines.push_back( text("dgd-volume").arg( compact_str(collimator_region.volume_cm3) ).toUTF8() );
    collimator_region.tip_lines.push_back( coll_void ? text("dgd-void").toUTF8()
                            : text("dgd-mass").arg( mass_str(collimator_region.mass_g) ).toUTF8() );
    have_collimator = true;

    r_in = r_out;
    z_if = z_cs;
  }//if( collimator )

  if( have_collimator )
    model.regions.push_back( collimator_region );
  for( size_t k = layer_regions.size(); k > 0; --k )
    model.regions.push_back( layer_regions[k-1] );   //outermost first

  // Dead layer: an L (front slab + side band, and a back slab when there is one) as one profile -
  //  valid because [rmin, rmax] is unique at every z.  A box has no fillet or bore, so the same
  //  profile functions give its rectangular shell.
  if( (t_f > 0.0) || (t_s > 0.0) || (t_b > 0.0) )
  {
    Region dead;
    dead.id = "dead";
    dead.kind = "dead";
    auto dead_rmin = [=]( const double z ) -> double {
      if( (z < z_a0) || (z > z_a1) )
        return rmin_bore_at( z );      //front / back slab: the bore, if it reaches this far
      return rmax_active_at( z );      //side band: outside the active volume
    };
    const std::vector<double> zs = sample_zs( 0.0, L, { z_a0, z_a1, z_apex, z_apex + R_bore, r_b } );
    dead.profile = make_profile( zs, dead_rmin, rmax_at );
    dead.volume_cm3 = v_dead;
    dead.mass_g = v_dead * crystal_density;
    dead.tip_title = text("dgd-dead").toUTF8();
    dead.tip_lines.push_back( text("dgd-material").arg( WString::fromUTF8(crystal_name) )
                                .arg( compact_str(crystal_density) ).toUTF8() );
    if( t_b > 0.0 )
      dead.tip_lines.push_back( text("dgd-dead-dims-back").arg( length_str(t_f) ).arg( length_str(t_s) )
                                  .arg( length_str(t_b) ).toUTF8() );
    else
      dead.tip_lines.push_back( text("dgd-dead-dims").arg( length_str(t_f) ).arg( length_str(t_s) ).toUTF8() );
    dead.tip_lines.push_back( text("dgd-volume").arg( compact_str(v_dead) ).toUTF8() );
    dead.tip_lines.push_back( text("dgd-mass").arg( mass_str(dead.mass_g) ).toUTF8() );
    model.regions.push_back( dead );
  }//if( dead layer )

  // The active crystal.
  {
    Region crystal;
    crystal.id = "crystal";
    crystal.kind = "crystal";
    const std::vector<double> zs = sample_zs( z_a0, z_a1, { z_apex, z_apex + R_bore } );
    crystal.profile = make_profile( zs, rmin_bore_at, rmax_active_at );
    crystal.volume_cm3 = v_active;
    crystal.mass_g = v_active * crystal_density;
    crystal.tip_title = text("dgd-crystal").toUTF8();
    crystal.tip_lines.push_back( text("dgd-material").arg( WString::fromUTF8(crystal_name) )
                                   .arg( compact_str(crystal_density) ).toUTF8() );
    if( box )
      crystal.tip_lines.push_back( text("dgd-dims-box").arg( length_str(2.0*R) ).arg( length_str(2.0*hy) )
                                     .arg( length_str(L) ).toUTF8() );
    else
      crystal.tip_lines.push_back( text("dgd-dims-cyl").arg( length_str(2.0*R) ).arg( length_str(L) ).toUTF8() );
    if( r_b > 0.0 )
      crystal.tip_lines.push_back( text("dgd-fillet").arg( length_str(r_b) ).toUTF8() );
    crystal.tip_lines.push_back( text("dgd-volume").arg( compact_str(v_active) ).toUTF8() );
    crystal.tip_lines.push_back( text("dgd-mass").arg( mass_str(crystal.mass_g) ).toUTF8() );
    model.regions.push_back( crystal );
  }

  // The bore (empty).
  if( R_bore > 0.0 )
  {
    Region bore;
    bore.id = "bore";
    bore.kind = "void";
    const std::vector<double> zs = sample_zs( z_apex, L, { z_apex + R_bore } );
    bore.profile = make_profile( zs, []( double ){ return 0.0; }, rmin_bore_at );
    bore.volume_cm3 = v_bore;
    bore.mass_g = 0.0;
    bore.tip_title = text("dgd-bore").toUTF8();
    bore.tip_lines.push_back( text("dgd-bore-dims").arg( length_str(2.0*R_bore) ).arg( length_str(D_bore) )
                                .arg( rounded ? text("dgd-bore-rounded") : WString() ).toUTF8() );
    bore.tip_lines.push_back( text("dgd-volume").arg( compact_str(v_bore) ).toUTF8() );
    bore.tip_lines.push_back( text("dgd-void").toUTF8() );
    model.regions.push_back( bore );
  }//if( bore )

  // --- extents and knots -------------------------------------------------------------------------
  double z_min = 0.0, z_max = L, r_max = R;
  for( const Region &region : model.regions )
  {
    for( const Plane &p : region.profile )
    {
      z_min = std::min( z_min, p.z );
      z_max = std::max( z_max, p.z );
      r_max = std::max( r_max, p.rmax );
    }
  }//for( each region )

  // The arc samples are not knots (the JS scales them like any other point); only true edges are,
  //  and only of the features the geometry actually has.
  model.z_knots = { 0.0, L };
  model.r_knots = { 0.0, R };
  if( r_b > 0.0 )
  {
    model.z_knots.push_back( r_b );
    model.r_knots.push_back( rho_c );
  }
  if( t_f > 0.0 )
    model.z_knots.push_back( z_a0 );
  if( t_s > 0.0 )
    model.r_knots.push_back( R_a );
  if( r_ba > 0.0 )
  {
    model.z_knots.push_back( z_a0 + r_ba );
    model.r_knots.push_back( rho_ca );
  }
  if( t_b > 0.0 )
    model.z_knots.push_back( z_a1 );
  if( R_bore > 0.0 )
  {
    model.z_knots.push_back( z_apex );
    model.r_knots.push_back( R_bore );
    if( rounded )
      model.z_knots.push_back( z_apex + R_bore );
  }
  // Every layer/collimator edge is a true step in the geometry, so it seeds the min-pixel map (this
  //  is what keeps a 10 um window a visible 2 px).  The crystal/dead/bore profiles are sampled arcs
  //  whose points are not edges; their handful of real knots are the ones added by hand above.
  //  Iterate the source lists rather than filtering `model.regions` by kind: a vacuum layer's kind
  //  is "void", the same as the bore's.
  auto add_edge_knots = [&model]( const Region &region ){
    for( const Plane &p : region.profile )
    {
      model.z_knots.push_back( p.z );
      model.r_knots.push_back( p.rmin );
      model.r_knots.push_back( p.rmax );
    }
  };
  for( const Region &region : layer_regions )
    add_edge_knots( region );
  if( have_collimator )
    add_edge_knots( collimator_region );
  finish_knots( model.z_knots );
  finish_knots( model.r_knots );

  model.z_min = z_min;
  model.z_max = z_max;
  model.r_max = r_max;

  return model;
}//buildModel(...)


std::string DetectorGeometryDiagram::toJson( const Model &model )
{
  nlohmann::json j;
  j["box"] = model.box;
  j["zMin"] = model.z_min;
  j["zMax"] = model.z_max;
  j["rMax"] = model.r_max;
  j["knots"]["z"] = model.z_knots;
  j["knots"]["r"] = model.r_knots;
  j["labels"]["front"] = text("dgd-front").toUTF8();

  nlohmann::json regions = nlohmann::json::array();
  for( const Region &region : model.regions )
  {
    nlohmann::json r;
    r["id"] = region.id;
    r["kind"] = region.kind;
    nlohmann::json profile = nlohmann::json::array();
    for( const Plane &p : region.profile )
      profile.push_back( { p.z, p.rmin, p.rmax } );
    r["profile"] = profile;
    r["tip"]["title"] = region.tip_title;
    r["tip"]["lines"] = region.tip_lines;
    regions.push_back( r );
  }//for( each region )
  j["regions"] = regions;

  // `replace`: a material name that is not valid UTF-8 (an imported descriptor can carry one) would
  //  otherwise throw, and the drawing would silently freeze on its last content with nothing saying
  //  why.  A replacement character in a tooltip is the better failure.
  return j.dump( -1, ' ', false, nlohmann::json::error_handler_t::replace );
}//toJson(...)


// --- The drawing as a static image (paintImage) ----------------------------------------------------
//  A WPainter port of DetectorGeometryDiagram.js's layout - keep the two in step - plus what an image
//  needs in place of tooltips: dimensions and a legend.

namespace
{
  using Model = DetectorGeometryDiagram::Model;
  using Region = DetectorGeometryDiagram::Region;

  /** Every gap between region edges is drawn at least this wide, so thin layers stay visible. */
  const double ns_min_px = 2.0;

  const double ns_font_px = 11.0;

  WFont image_font()
  {
    WFont f;
    f.setFamily( Wt::FontFamily::SansSerif );
    f.setSize( WLength( ns_font_px, WLength::Unit::Pixel ) );
    return f;
  }

  /** The on-screen length of the gaps between consecutive knots at scale `s` (px/cm), each at
   least `ns_min_px` wide (as DetectorGeometryDiagram.js's dgdInflatedExtent). */
  double inflated_extent( const vector<double> &knots, const double s )
  {
    double e = 0.0;
    for( size_t i = 0; (i + 1) < knots.size(); ++i )
      e += std::max( s*(knots[i+1] - knots[i]), ns_min_px );
    return e;
  }

  /** A monotone piecewise-linear map cm -> px through the knots at scale `s`, thin gaps widened
   (as DetectorGeometryDiagram.js's dgdBuildMap). */
  std::function<double(double)> build_map( const vector<double> &knots, const double s )
  {
    vector<double> pos( 1, 0.0 );
    for( size_t i = 0; (i + 1) < knots.size(); ++i )
      pos.push_back( pos[i] + std::max( s*(knots[i+1] - knots[i]), ns_min_px ) );

    return [knots, pos, s]( const double v ) -> double {
      const size_t n = knots.size();
      if( n == 0 )
        return s*v;
      if( v <= knots[0] )
        return pos[0] + s*(v - knots[0]);
      if( v >= knots[n-1] )
        return pos[n-1] + s*(v - knots[n-1]);
      const size_t hi = static_cast<size_t>( std::upper_bound( begin(knots), end(knots), v ) - begin(knots) );
      const size_t lo = hi - 1;
      const double span = knots[hi] - knots[lo];
      const double f = (span > 0.0) ? (v - knots[lo]) / span : 0.0;
      return pos[lo] + f*(pos[hi] - pos[lo]);
    };
  }//build_map(...)

  /** How opaque a region's fill is, by kind - as DetectorGeometryDiagram.css has it. */
  double fill_alpha( const Region &region, const size_t layer_number )
  {
    if( region.kind == "crystal" )
      return 0.28;
    if( region.kind == "dead" )
      return 0.55;
    if( region.kind == "collimator" )
      return 0.40;
    if( region.kind == "layer" )
      return (layer_number % 2) ? 0.10 : 0.22;  //adjacent layers told apart
    return 0.0;  //void
  }

  WColor with_alpha( const WColor &c, const double alpha )
  {
    return WColor( c.red(), c.green(), c.blue(), static_cast<int>( std::round( 255.0*alpha ) ) );
  }

  /** A legend entry: a swatch for the region, its name (and material) and its dimensions. */
  struct LegendEntry
  {
    const Region *region;
    size_t layer_number;
    WString title, detail;

    /** #title and #detail, broken into lines that fit (see wrap_text). */
    vector<WString> title_lines, detail_lines;
  };//struct LegendEntry


  /** `text` in lines no wider than `max_w`, broken after a "; ", ", " or ": " (a piece wider than
   that gets a line of its own, however wide). */
  vector<WString> wrap_text( WPainter &painter, const WString &text, const double max_w )
  {
    const string txt = text.toUTF8();
    vector<string> pieces;
    size_t start = 0;
    for( size_t i = 0; (i + 1) < txt.size(); ++i )
    {
      if( ((txt[i] == ';') || (txt[i] == ',') || (txt[i] == ':')) && (txt[i+1] == ' ') )
      {
        pieces.push_back( txt.substr( start, i + 1 - start ) );
        start = i + 2;
      }
    }
    pieces.push_back( txt.substr( start ) );

    vector<WString> lines;
    string current;
    for( const string &piece : pieces )
    {
      const string candidate = current.empty() ? piece : (current + " " + piece);
      if( current.empty()
          || (SpectrumChartImage::textWidth( painter, WString::fromUTF8(candidate) ) <= max_w) )
      {
        current = candidate;
      }else
      {
        lines.push_back( WString::fromUTF8(current) );
        current = piece;
      }
    }//for( const string &piece : pieces )

    if( !current.empty() )
      lines.push_back( WString::fromUTF8(current) );

    return lines;
  }//wrap_text(...)

  vector<LegendEntry> legend_entries( const Model &model )
  {
    // Innermost first: the regions are outermost first
    vector<LegendEntry> entries;
    size_t layer_number = 0;
    vector<size_t> layer_numbers( model.regions.size(), 0 );
    for( size_t i = model.regions.size(); i > 0; --i )
    {
      if( model.regions[i-1].kind == "layer" )
        layer_numbers[i-1] = layer_number++;
    }

    for( size_t i = model.regions.size(); i > 0; --i )
    {
      const Region &region = model.regions[i-1];
      LegendEntry entry;
      entry.region = &region;
      entry.layer_number = layer_numbers[i-1];

      // The crystal and dead layer name their material in the first line; layers and collimators
      //  in their title.  A void has no material line.
      const bool material_line = (region.kind != "void") && !region.tip_lines.empty();
      const bool title_has_material = (region.kind == "layer") || (region.kind == "collimator");
      string title = region.tip_title;
      if( material_line && !title_has_material )
        title += ": " + region.tip_lines[0];
      const size_t dims_index = material_line ? 1 : 0;
      entry.title = WString::fromUTF8( title );
      if( dims_index < region.tip_lines.size() )
        entry.detail = WString::fromUTF8( region.tip_lines[dims_index] );
      entries.push_back( entry );
    }//for( each region, innermost first )

    return entries;
  }//legend_entries(...)
}//namespace


bool DetectorGeometryDiagram::paintImage( Wt::WPaintDevice &device, const ceelo::GeometryDescriptor &gd,
                                          const ImageOptions &options )
{
  // The region text comes from this bundle, which a session that never showed the geometry form
  //  has not loaded
  if( InterSpec *viewer = InterSpec::instance() )
    viewer->useMessageResourceBundle( "DetectorGeometryDiagram" );

  const Model model = buildModel( gd );

  vector<double> zK = model.z_knots, rK = model.r_knots;
  std::sort( begin(zK), end(zK) );
  std::sort( begin(rK), end(rK) );
  if( model.regions.empty() || (zK.size() < 2) || (rK.size() < 2) )
    return false;

  const double W = device.width().toPixels();
  const double H = device.height().toPixels();
  if( (W < 80.0) || (H < 80.0) )
    return false;

  const shared_ptr<const ColorTheme> theme = options.theme ? options.theme : make_shared<const ColorTheme>();
  const WColor line_color = theme->spectrumAxisLines.isDefault() ? WColor(Wt::StandardColor::Black)
                                                                 : theme->spectrumAxisLines;
  const WColor text_color = theme->spectrumChartText.isDefault() ? line_color : theme->spectrumChartText;
  const WColor background = !theme->spectrumChartBackground.isDefault() ? theme->spectrumChartBackground
                                                                        : theme->spectrumChartMargins;

  WPainter painter( &device );
  painter.setFont( image_font() );

  if( !background.isDefault() )
    painter.fillRect( WRectF(0.0, 0.0, W, H), WBrush(background) );

  const double margin = 8.0;
  const double row_h = ns_font_px + 3.0;

  // --- the crystal's dimensions, and the room their labels take --------------------------------
  const bool box = model.box;
  const vector<double> &dims = gd.dimensions_cm;
  const double crystal_w = (dims.size() > 0) ? 2.0*dims[0] : 0.0;
  const double crystal_h = (box && (dims.size() > 1)) ? 2.0*dims[1] : 0.0;
  const double crystal_l = box ? ((dims.size() > 2) ? dims[2] : 0.0) : ((dims.size() > 1) ? dims[1] : 0.0);

  const WString width_label = box ? WString::fromUTF8( length_str(crystal_w).toUTF8() + " \xc3\x97 " + length_str(crystal_h).toUTF8() )
                                  : WString::fromUTF8( "\xc3\x98 " + length_str(crystal_w).toUTF8() );
  const WString length_label = length_str( crystal_l );

  const double dim_gap = 6.0;
  const double right_room = options.dimensions ? (dim_gap + 6.0 + SpectrumChartImage::textWidth( painter, length_label ) + 4.0) : 0.0;
  const double bottom_room = options.dimensions ? (dim_gap + 4.0 + row_h) : 0.0;
  const double label_band = row_h + 4.0;  //the "front" label, above

  // --- the legend: beside a wide image (taking at most half of it), under a tall one; its lines
  //  wrap to fit.  When it leaves the drawing too little room, or doesn't fit, it drops the
  //  dimension lines, then goes altogether - an image is always made. ---------------------------
  const vector<LegendEntry> all_entries = options.legend ? legend_entries( model ) : vector<LegendEntry>{};
  const double swatch = 10.0;
  const bool legend_right = !all_entries.empty() && (W >= 1.15*H);
  const double max_legend_w = legend_right ? 0.5*W : (W - 2.0*margin);
  const double max_text_w = max_legend_w - swatch - 6.0 - 4.0;

  vector<LegendEntry> entries;
  WRectF area, legend_area;
  double availZ = 0.0, availR = 0.0;
  for( int level = (all_entries.empty() ? 0 : 2); level >= 0; --level )
  {
    entries = (level > 0) ? all_entries : vector<LegendEntry>{};

    double text_w = 0.0;
    size_t num_rows = 0;
    for( LegendEntry &e : entries )
    {
      e.title_lines = wrap_text( painter, e.title, max_text_w );
      e.detail_lines.clear();
      if( (level > 1) && !e.detail.empty() )
        e.detail_lines = wrap_text( painter, e.detail, max_text_w - 8.0 );
      for( const WString &line : e.title_lines )
        text_w = std::max( text_w, SpectrumChartImage::textWidth( painter, line ) );
      for( const WString &line : e.detail_lines )
        text_w = std::max( text_w, 8.0 + SpectrumChartImage::textWidth( painter, line ) );
      num_rows += e.title_lines.size() + e.detail_lines.size();
    }//for( LegendEntry &e : entries )

    const double legend_w = entries.empty() ? 0.0 : std::min( swatch + 6.0 + text_w + 4.0, max_legend_w );
    const double legend_h = entries.empty() ? 0.0 : (num_rows*row_h + 4.0*(entries.size() - 1));

    area = WRectF( margin, margin, W - 2.0*margin, H - 2.0*margin );
    if( !entries.empty() )
    {
      if( legend_right )
      {
        legend_area = WRectF( W - margin - legend_w, std::max( margin, 0.5*(H - legend_h) ), legend_w, legend_h );
        area = WRectF( margin, margin, W - 3.0*margin - legend_w, H - 2.0*margin );
      }else
      {
        legend_area = WRectF( margin, H - margin - legend_h, W - 2.0*margin, legend_h );
        area = WRectF( margin, margin, W - 2.0*margin, std::max( 0.0, H - 3.0*margin - legend_h ) );
      }
    }//if( a legend )

    availZ = area.height() - label_band - bottom_room;
    availR = area.width() - 2.0*right_room;  //symmetric, so the drawing stays centred

    const double min_drawing = (level > 0) ? 50.0 : 20.0;
    const bool legend_fits = entries.empty() || (legend_h <= (H - 2.0*margin));
    if( legend_fits && (availZ >= min_drawing) && (availR >= min_drawing) )
      break;
  }//for( less and less legend )

  if( (availZ < 20.0) || (availR < 20.0) )
  {
    painter.end();
    return false;
  }

  // The largest common scale at which both the length and the (mirrored) width fit
  const double zSpan = zK.back() - zK.front();
  const double rSpan = rK.back() - rK.front();
  double lo = 0.0, hi = 2.0*std::max( availZ/std::max(zSpan, 1.0E-9), availR/std::max(2.0*rSpan, 1.0E-9) );
  for( int it = 0; it < 40; ++it )
  {
    const double mid = 0.5*(lo + hi);
    if( (inflated_extent(zK, mid) <= availZ) && (2.0*inflated_extent(rK, mid) <= availR) )
      lo = mid;
    else
      hi = mid;
  }
  const double s = std::max( lo, 1.0E-6 );
  const std::function<double(double)> mapZ = build_map( zK, s );
  const std::function<double(double)> mapR = build_map( rK, s );
  const double zExt = inflated_extent( zK, s );

  // Standing, front (source side) at the top
  const double center_x = area.left() + 0.5*area.width();
  const double origin_y = area.top() + label_band + 0.5*(availZ - zExt);
  const auto toXY = [&]( const double r, const double z ) -> WPointF {
    const double px = (r >= 0.0) ? mapR(r) : -mapR(-r);
    return WPointF( center_x + px, origin_y + mapZ(z) );
  };

  // --- fills: each region as one closed path, the full mirrored section ------------------------
  vector<size_t> layer_number( model.regions.size(), 0 );
  {
    size_t n = 0;
    for( size_t i = model.regions.size(); i > 0; --i )
      if( model.regions[i-1].kind == "layer" )
        layer_number[i-1] = n++;
  }

  painter.setPen( WPen(Wt::PenStyle::None) );
  for( size_t ri = 0; ri < model.regions.size(); ++ri )
  {
    const Region &region = model.regions[ri];
    const double alpha = fill_alpha( region, layer_number[ri] );
    const vector<DetectorGeometryDiagram::Plane> &prof = region.profile;
    if( (alpha <= 0.0) || (prof.size() < 2) )
      continue;

    vector<WPointF> pts;
    for( size_t i = 0; i < prof.size(); ++i )
      pts.push_back( toXY( prof[i].rmax, prof[i].z ) );
    for( size_t i = prof.size(); i > 0; --i )
      pts.push_back( toXY( prof[i-1].rmin, prof[i-1].z ) );
    for( size_t i = 0; i < prof.size(); ++i )
      pts.push_back( toXY( -prof[i].rmin, prof[i].z ) );
    for( size_t i = prof.size(); i > 0; --i )
      pts.push_back( toXY( -prof[i-1].rmax, prof[i-1].z ) );

    WPainterPath path;
    path.moveTo( pts[0] );
    for( size_t i = 1; i < pts.size(); ++i )
      path.lineTo( pts[i] );
    path.closeSubPath();

    painter.setBrush( WBrush( with_alpha( line_color, alpha ) ) );
    painter.drawPath( path );
  }//for( each region )

  // --- outlines, after every fill: outer edges, inner edges off the axis, and the end caps -----
  WPen outline( line_color );
  outline.setWidth( 1 );
  painter.setPen( outline );
  painter.setBrush( WBrush() );
  const auto polyline = [&painter]( const vector<WPointF> &pts ) {
    for( size_t i = 1; i < pts.size(); ++i )
      painter.drawLine( pts[i-1], pts[i] );
  };

  for( const Region &region : model.regions )
  {
    const vector<DetectorGeometryDiagram::Plane> &prof = region.profile;
    if( prof.size() < 2 )
      continue;

    for( const double sign : { 1.0, -1.0 } )
    {
      vector<WPointF> outer;
      for( const auto &p : prof )
        outer.push_back( toXY( sign*p.rmax, p.z ) );
      polyline( outer );

      vector<WPointF> run;
      for( const auto &p : prof )
      {
        if( p.rmin > 0.0 )
        {
          run.push_back( toXY( sign*p.rmin, p.z ) );
        }else
        {
          polyline( run );
          run.clear();
        }
      }
      polyline( run );
    }//for( both sides )

    for( const size_t idx : { size_t(0), prof.size() - 1 } )
    {
      const auto &p = prof[idx];
      if( p.rmin > 0.0 )
      {
        painter.drawLine( toXY( p.rmin, p.z ), toXY( p.rmax, p.z ) );
        painter.drawLine( toXY( -p.rmin, p.z ), toXY( -p.rmax, p.z ) );
      }else
      {
        painter.drawLine( toXY( -p.rmax, p.z ), toXY( p.rmax, p.z ) );
      }
    }//for( the two end caps )
  }//for( each region )

  // --- the axis, and the source side ------------------------------------------------------------
  {
    WPen axis_pen( with_alpha( line_color, 0.5 ) );
    axis_pen.setStyle( Wt::PenStyle::DashLine );
    painter.setPen( axis_pen );
    painter.drawLine( center_x, origin_y - 4.0, center_x, origin_y + zExt + 4.0 );

    painter.setPen( WPen(text_color) );
    painter.drawText( WRectF( area.left(), origin_y - 4.0 - row_h, area.width(), row_h ),
                      Wt::AlignmentFlag::Center | Wt::AlignmentFlag::Bottom, Wt::TextFlag::SingleLine,
                      text( "dgd-front" ) );
  }

  // --- dimensions: the crystal's width under the drawing, its length beside it -----------------
  if( options.dimensions && (crystal_w > 0.0) && (crystal_l > 0.0) )
  {
    double drawing_bottom = origin_y, drawing_right = center_x;
    for( const Region &region : model.regions )
    {
      for( const auto &p : region.profile )
      {
        drawing_bottom = std::max( drawing_bottom, toXY( p.rmax, p.z ).y() );
        drawing_right = std::max( drawing_right, toXY( p.rmax, p.z ).x() );
      }
    }

    painter.setPen( WPen(line_color) );

    // Width: across the crystal (not its housing), under everything
    const double y = drawing_bottom + dim_gap;
    const double x0 = toXY( -0.5*crystal_w, 0.0 ).x(), x1 = toXY( 0.5*crystal_w, 0.0 ).x();
    painter.drawLine( x0, y, x1, y );
    painter.drawLine( x0, y - 3.0, x0, y + 3.0 );
    painter.drawLine( x1, y - 3.0, x1, y + 3.0 );

    // Length: the crystal's front face to its back, beside everything
    const double x = drawing_right + dim_gap;
    const double y0 = toXY( 0.0, 0.0 ).y(), y1 = toXY( 0.0, crystal_l ).y();
    painter.drawLine( x, y0, x, y1 );
    painter.drawLine( x - 3.0, y0, x + 3.0, y0 );
    painter.drawLine( x - 3.0, y1, x + 3.0, y1 );

    painter.setPen( WPen(text_color) );
    painter.drawText( WRectF( center_x - 0.5*area.width(), y + 3.0, area.width(), row_h ),
                      Wt::AlignmentFlag::Center | Wt::AlignmentFlag::Top, Wt::TextFlag::SingleLine,
                      width_label );
    painter.drawText( WRectF( x + 6.0, 0.5*(y0 + y1) - 0.5*row_h, right_room + 40.0, row_h ),
                      Wt::AlignmentFlag::Left | Wt::AlignmentFlag::Middle, Wt::TextFlag::SingleLine,
                      length_label );
  }//if( options.dimensions )

  // --- the legend -------------------------------------------------------------------------------
  double ly = legend_area.top();
  for( const LegendEntry &e : entries )
  {
    const double alpha = fill_alpha( *e.region, e.layer_number );
    painter.setPen( outline );
    painter.setBrush( (alpha > 0.0) ? WBrush( with_alpha( line_color, alpha ) ) : WBrush() );
    painter.drawRect( WRectF( legend_area.left(), ly + 0.5*(row_h - swatch), swatch, swatch ) );

    painter.setPen( WPen(text_color) );
    const double tx = legend_area.left() + swatch + 6.0;
    for( const WString &line : e.title_lines )
    {
      painter.drawText( WRectF( tx, ly, std::max( 10.0, W - tx - 2.0 ), row_h ),
                        Wt::AlignmentFlag::Left | Wt::AlignmentFlag::Middle, Wt::TextFlag::SingleLine,
                        line );
      ly += row_h;
    }
    for( const WString &line : e.detail_lines )
    {
      painter.drawText( WRectF( tx + 8.0, ly, std::max( 10.0, W - tx - 10.0 ), row_h ),
                        Wt::AlignmentFlag::Left | Wt::AlignmentFlag::Middle, Wt::TextFlag::SingleLine,
                        line );
      ly += row_h;
    }
    ly += 4.0;
  }//for( const LegendEntry &e : entries )

  painter.end();
  return true;
}//paintImage(...)
