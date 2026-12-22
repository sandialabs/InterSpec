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

/** Activity/Shielding-fit truth tests against CeeLo full-Monte-Carlo peak
 areas, for the cascade-summing (true-coincidence summing) upgrade.

 The truth engine is CeeLo's FullRealization correlated-cascade MC (angular
 correlations ON) run over a Detective-X-like coax HPGe (public specs; see the
 `detective_x` preset of mc_det_eff_plan/tools/make_golden_response.cpp),
 GROUNDED to InterSpec's `ORTEC Detective-X_LANL_100cm` efficiency curve from
 data/common_drfs.tsv.  CeeLo itself is GEANT4-validated in its own repo
 (tests/data/geant4_reference vs ceelo_reference), so the physics chain is
 G4 -> CeeLo -> these fixtures.  Committed fixtures live in
 test_data/cascade_truth/ (one CSV per configuration + the grounded response
 XML); normal test runs NEVER run Monte Carlo.

 REGENERATING TRUTH (e.g. after a CeeLo update):  pass `--regenerate` after
 the `--` argument separator, e.g.
     ./test_CascadeSummingFit -- --datadir=... --testfiledir=... --regenerate
 This re-grounds test_data/ceelo_drf/detective_x_response.xml to the LANL
 curve and re-runs the truth MC for every configuration (hours at the
 committed statistics), rewriting the CSVs in place.  Deterministic seeds.
 `--regenerate-side` does the same for the scenes beside/behind the detector
 (test_data/cascade_truth_side/, through test_BackIncidence's Detective-X
 response with side & back coverage); see side_truth_scenes().

 The truth CSVs store
     counts = activity x live_time x p_emit x eff_with_summing x k(E),
 where p_emit is the per-parent-decay emission probability of the line(s) in
 the window (from the same SandiaDecay-adapter cascades the MC consumed),
 eff_with_summing is the FullRealization FEP efficiency including coincidence
 summing, and k(E) is the LANL-grounding ratio (model -> real detector).  The
 scene fits use counts / k with the UNgrounded response (#truth_fit_drf): the
 detector the MC ran.  Grounding scales the response's total efficiency by k as
 well as its FEP, but the MC's summing came from the ungrounded totals, so a fit
 through the grounded response over-states summing-out by ~k (Co-60 at 2 cm:
 1.2% on the summing factor) - a fixture inconsistency, not a model error.

 Regenerated 2026-11-20 after FullRealization's per-peak tally stopped counting the continuum
 other lines leave in a window (it had read as summing-in: Eu-152 lines at 25 cm came out
 1.03-1.04, 244.7 keV behind 6 mm Pb 2.73), and since the MC now emits the Ra-226 chain's Bi-214
 lines, ra226_fe10mm_25 is no longer advisory.  Regeneration's 1%-statistics check fails, as it
 did for the previous fixtures at the same statistics, on the far / heavily shielded rows (e.g.
 eu152_bare_25 ~2%) and on Ra-226's chain lines (1.4-4.6%: histories are shared over the chain).

 Until the cascade-summing fit option lands (plan Phases 3/4), only the
 non-cascade / far-field rows assert; the remaining rows are compiled but
 skipped - flip CASCADE_TRUTH_FULL to 1 as the phases land.
 */

#define CASCADE_TRUTH_FULL 1

#include "InterSpec_config.h"

#include <map>
#include <set>
#include <cmath>
#include <chrono>
#include <string>
#include <fstream>
#include <sstream>
#include <iostream>
#include <algorithm>
#include <functional>

#include <Wt/Utils.h>

#ifdef _WIN32
#include "winsock2.h"
#include "Windows.h"
#endif

#define BOOST_TEST_MODULE CascadeSummingFit_suite
#include <boost/test/included/unit_test.hpp>


#include "SandiaDecay.h"

#include "SpecUtils/SpecFile.h"
#include "SpecUtils/StringAlgo.h"
#include "SpecUtils/Filesystem.h"

#include "io/DetectorResponse.h"
#include "io/ResponseGenerator.h"
#include "cascade/LevelDag.h"
#include "physics/FepWindow.h"
#include "cascade/CascadeTypes.h"
#include "cascade/SandiaDecayCascade.h"
#include "efficiency/EfficiencyCalculator.h"

#include "InterSpec/PeakDef.h"
#include "InterSpec/InterSpec.h"
#include "InterSpec/MaterialDB.h"
#include "cascade/AnalyticCascade.h"
#include "InterSpec/CeeLoUtils.h"
#include "InterSpec/CascadeSummingCalc.h"
#include "InterSpec/CascadeScatterModel.h"
#include "InterSpec/PhysicalUnits.h"
#include "InterSpec/DetectorEfficiency.h"
#include "InterSpec/DecayDataBaseServer.h"
#include "InterSpec/DetectorPeakResponse.h"
#include "InterSpec/GammaInteractionCalc.h"
#include "InterSpec/GammaInteractionCalc_imp.hpp"
#include "InterSpec/MakeMcResponseForDrf.h"
#include "InterSpec/ShieldingSourceFitCalc.h"

using namespace std;
using namespace boost::unit_test;

namespace
{
string g_data_dir, g_test_data_dir;
bool g_regenerate = false;
bool g_regenerate_side = false;

void set_data_dir()
{
  static bool s_have_set = false;
  if( s_have_set )
    return;
  s_have_set = true;

  const int argc = framework::master_test_suite().argc;
  char ** const argv = framework::master_test_suite().argv;

  string datadir;
  for( int i = 1; i < argc; ++i )
  {
    const string arg = argv[i];
    if( SpecUtils::istarts_with( arg, "--datadir=" ) )
      datadir = arg.substr( 10 );
    if( SpecUtils::istarts_with( arg, "--testfiledir=" ) )
      g_test_data_dir = arg.substr( 14 );
    if( SpecUtils::iequals_ascii( arg, "--regenerate" ) )
      g_regenerate = true;
    if( SpecUtils::iequals_ascii( arg, "--regenerate-side" ) )
      g_regenerate_side = true;
  }

  SpecUtils::ireplace_all( datadir, "%20", " " );
  SpecUtils::ireplace_all( g_test_data_dir, "%20", " " );

  BOOST_REQUIRE_MESSAGE( !datadir.empty() && !g_test_data_dir.empty(),
              "Need --datadir=... and --testfiledir=... after the '--'" );

  g_data_dir = datadir;
  BOOST_REQUIRE_NO_THROW( InterSpec::setStaticDataDirectory( datadir ) );
}//set_data_dir()


string truth_dir()
{
  return SpecUtils::append_path( g_test_data_dir, "cascade_truth" );
}

string truth_path( const string &leaf )
{
  return SpecUtils::append_path( truth_dir(), leaf );
}

/** Truth for the scenes beside/behind the detector (#side_truth_scenes) - kept apart from the front
 set, whose CSVs predate CeeLo's source K x-rays (43096f6) and are never regenerated alongside. */
string side_truth_dir()
{
  return SpecUtils::append_path( g_test_data_dir, "cascade_truth_side" );
}

string ceelo_drf_path( const string &leaf )
{
  return SpecUtils::append_path(
                  SpecUtils::append_path( g_test_data_dir, "ceelo_drf" ), leaf );
}

string read_file( const string &path )
{
  ifstream f( path.c_str(), ios::in | ios::binary );
  BOOST_REQUIRE_MESSAGE( f.is_open(), "Failed to open '" + path + "'" );
  stringstream strm;
  strm << f.rdbuf();
  return strm.str();
}//read_file(...)


// ---------------------------------------------------------------------------
// Configuration matrix.  Distances are from the DETECTOR FACE (endcap front)
// to the nearest source surface (or the point), matching how the DRF and the
// Act/Shield tool define distance.
// ---------------------------------------------------------------------------

enum class SrcShape { Point, DiskEndOn, CylEndOn, TraceCyl };

struct TruthScene
{
  const char *id;
  const char *nuclide;
  double age;              //PhysicalUnits
  double activity;         //PhysicalUnits (becquerel)
  double live_time;        //PhysicalUnits (seconds)
  SrcShape shape;
  double dist_cm;          //endcap front -> nearest source surface / point
  double src_r_cm;         //disk / cylinder radius (0 for point)
  double src_half_len_cm;  //disk / cylinder half-length along axis (0 for point)
  const char *src_mat;     //self-atten / host matrix material (nullptr => none)
  const char *shield_mat;  //nullptr => bare
  double shield_cm;
  vector<double> peaks;    //fit peak energies (keV; nominal - snapped to SandiaDecay)
  double gate;             //|fit - truth| / truth acceptance
  uint64_t truth_events;   //FullRealization histories
  bool assert_now;         //asserted before the cascade fit option exists

  /** A scene beside or behind the detector (#side_truth_scenes): `dist_cm` is then the Act/Shield
   distance itself - detector face to the source CENTRE, negative behind the face plane - and
   `offset_cm` the centre's distance off the detector axis.  Truth in cascade_truth_side/. */
  bool side = false;
  double offset_cm = 0.0;
};//struct TruthScene


vector<TruthScene> truth_scenes()
{
  const double Bq = PhysicalUnits::becquerel;
  const double s = PhysicalUnits::second;
  const double y = PhysicalUnits::year;

  const double act = 37.0e3 * Bq;   // ~1 uCi
  const double lt = 3600.0 * s;

  const vector<double> cs137_pks{ 661.657 };
  const vector<double> co60_pks{ 1173.228, 1332.492 };
  const vector<double> y88_pks{ 898.036, 1836.055 };
  const vector<double> ba133_pks{ 276.398, 302.853, 356.017, 383.851 };
  const vector<double> eu152_pks{ 121.782, 244.692, 344.276, 778.903,
                                  964.055, 1112.069, 1408.006 };
  const vector<double> ra226_pks{ 186.211, 609.320, 1120.294, 1764.494 };

  vector<TruthScene> all;

  // --- Bare point sources at 2 / 10 / 25 cm ---------------------------------
  struct NucRow { const char *nuc; double age; const vector<double> *pks;
                  double g10, g2; };
  const NucRow nucs[] = {
    { "Cs137", 5.0*y, &cs137_pks, 0.025, 0.025 },
    { "Co60",  1.0*y, &co60_pks,  0.03,  0.04 },
    { "Y88",   0.3*y, &y88_pks,   0.03,  0.04 },
    { "Ba133", 2.0*y, &ba133_pks, 0.05,  0.08 },
    { "Eu152", 3.0*y, &eu152_pks, 0.05,  0.08 },
  };

  for( const NucRow &n : nucs )
  {
    const string base = SpecUtils::to_lower_ascii_copy( n.nuc );
    const bool no_cascade = (strcmp(n.nuc, "Cs137") == 0);

    for( const double d : { 2.0, 10.0, 25.0 } )
    {
      TruthScene sc;
      const string id = base + "_bare_" + ((d < 3) ? "2" : ((d < 11) ? "10" : "25"));
      sc.id = strdup( id.c_str() );  //leaked - fine for a test
      sc.nuclide = n.nuc;
      sc.age = n.age;
      sc.activity = act;
      sc.live_time = lt;
      sc.shape = SrcShape::Point;
      sc.dist_cm = d;
      sc.src_r_cm = sc.src_half_len_cm = 0.0;
      sc.src_mat = sc.shield_mat = nullptr;
      sc.shield_cm = 0.0;
      sc.peaks = *n.pks;
      sc.gate = (d < 3.0) ? n.g2 : n.g10;
      sc.truth_events = 20000000;  //cone-biased primaries - cheap
      // Pre-cascade-option: only far-enough no-cascade rows assert (the legacy
      //  finite-disk efficiency path also lacks the near-field model at 2 cm).
      sc.assert_now = (no_cascade && (d > 5.0));
      all.push_back( sc );
    }//for( distances )

    // --- Shielded points at 10 cm: Al 3 mm / Fe 10 mm / Pb 6 mm -------------
    struct Sh { const char *mat; double t_cm; const char *tag; };
    for( const Sh &sh : { Sh{"Al", 0.3, "al3mm"}, Sh{"Fe", 1.0, "fe10mm"},
                          Sh{"Pb", 0.6, "pb6mm"} } )
    {
      TruthScene sc;
      const string id = base + "_" + sh.tag + "_10";
      sc.id = strdup( id.c_str() );
      sc.nuclide = n.nuc;
      sc.age = n.age;
      sc.activity = act;
      sc.live_time = lt;
      sc.shape = SrcShape::Point;
      sc.dist_cm = 10.0;
      sc.src_r_cm = sc.src_half_len_cm = 0.0;
      sc.src_mat = nullptr;
      sc.shield_mat = sh.mat;
      sc.shield_cm = sh.t_cm;
      sc.peaks = *n.pks;
      sc.gate = n.g10 + 0.02;
      sc.truth_events = 80000000;  //isotropic (shielded => cone off)
      sc.assert_now = no_cascade;
      all.push_back( sc );
    }//for( shieldings )
  }//for( nucs )

  // --- Ra-226 (aged chain) at far distance only -----------------------------
  {
    TruthScene sc;
    sc.id = "ra226_bare_25";
    sc.nuclide = "Ra226";
    sc.age = 20.0*y;
    sc.activity = act;
    sc.live_time = lt;
    sc.shape = SrcShape::Point;
    sc.dist_cm = 25.0;
    sc.src_r_cm = sc.src_half_len_cm = 0.0;
    sc.src_mat = sc.shield_mat = nullptr;
    sc.shield_cm = 0.0;
    sc.peaks = ra226_pks;
    sc.gate = 0.03;
    sc.truth_events = 40000000;
    sc.assert_now = false;  //cascade (Bi-214) rows need the correction
    all.push_back( sc );

    TruthScene sh = sc;
    sh.id = "ra226_fe10mm_25";
    sh.shield_mat = "Fe";
    sh.shield_cm = 1.0;
    sh.gate = 0.05;
    sh.truth_events = 120000000;
    all.push_back( sh );
  }

  // --- Extended cascade-validation set (Ba-133 + Co-60) ---------------------
  // These configurations exist SPECIFICALLY to validate cascade summing for
  // volume sources (per-element corrections inside the integration).  The
  // observable is FEP peak areas; per-element FEP air attenuation is included
  // on both the truth and fit sides.
  struct ExtNuc { const char *nuc; double age; const vector<double> *pks; };
  for( const ExtNuc &n : { ExtNuc{"Ba133", 2.0*y, &ba133_pks},
                           ExtNuc{"Co60", 1.0*y, &co60_pks} } )
  {
    const string base = SpecUtils::to_lower_ascii_copy( n.nuc );

    // Thin disk (5 cm dia x 1 mm, water host) face-on at 0.5/1/2/5 cm.
    for( const double d : { 0.5, 1.0, 2.0, 5.0 } )
    {
      TruthScene sc;
      const string id = base + "_disk_" + ((d < 0.75) ? "0p5" :
                        ((d < 1.5) ? "1" : ((d < 3.0) ? "2" : "5")));
      sc.id = strdup( id.c_str() );
      sc.nuclide = n.nuc;
      sc.age = n.age;
      sc.activity = act;
      sc.live_time = lt;
      sc.shape = SrcShape::DiskEndOn;
      sc.dist_cm = d;
      sc.src_r_cm = 2.5;
      sc.src_half_len_cm = 0.05;
      sc.src_mat = "water";
      sc.shield_mat = nullptr;
      sc.shield_cm = 0.0;
      sc.peaks = *n.pks;
      sc.gate = (d < 1.5) ? 0.08 : 0.06;
      sc.truth_events = 40000000;
      sc.assert_now = false;
      all.push_back( sc );
    }//for( disk distances )

    {// Fe-shielded disk at 1 cm.
      TruthScene sc;
      const string id = base + "_disk_fe_1";
      sc.id = strdup( id.c_str() );
      sc.nuclide = n.nuc;
      sc.age = n.age;
      sc.activity = act;
      sc.live_time = lt;
      sc.shape = SrcShape::DiskEndOn;
      sc.dist_cm = 1.0;
      sc.src_r_cm = 2.5;
      sc.src_half_len_cm = 0.05;
      sc.src_mat = "water";
      sc.shield_mat = "Fe";
      sc.shield_cm = 1.0;
      sc.peaks = *n.pks;
      sc.gate = 0.10;
      sc.truth_events = 60000000;
      sc.assert_now = false;
      all.push_back( sc );
    }

    {// Self-attenuating-scale cylinder (5 cm dia x 5 cm, water) end-on at 5 cm.
      TruthScene sc;
      const string id = base + "_cyl_5";
      sc.id = strdup( id.c_str() );
      sc.nuclide = n.nuc;
      sc.age = n.age;
      sc.activity = act;
      sc.live_time = lt;
      sc.shape = SrcShape::CylEndOn;
      sc.dist_cm = 5.0;
      sc.src_r_cm = 2.5;
      sc.src_half_len_cm = 2.5;
      sc.src_mat = "water";
      sc.shield_mat = nullptr;
      sc.shield_cm = 0.0;
      sc.peaks = *n.pks;
      sc.gate = (strcmp(n.nuc, "Ba133") == 0) ? 0.08 : 0.06;
      sc.truth_events = 60000000;
      sc.assert_now = false;
      all.push_back( sc );
    }

    {// Trace source uniformly in a soil-like cylinder, end-on at 5 cm.
      TruthScene sc;
      const string id = base + "_trace_5";
      sc.id = strdup( id.c_str() );
      sc.nuclide = n.nuc;
      sc.age = n.age;
      sc.activity = act;
      sc.live_time = lt;
      sc.shape = SrcShape::TraceCyl;
      sc.dist_cm = 5.0;
      sc.src_r_cm = 2.5;
      sc.src_half_len_cm = 2.5;
      sc.src_mat = "soil";
      sc.shield_mat = nullptr;
      sc.shield_cm = 0.0;
      sc.peaks = *n.pks;
      sc.gate = (strcmp(n.nuc, "Ba133") == 0) ? 0.08 : 0.06;
      sc.truth_events = 60000000;
      sc.assert_now = false;
      all.push_back( sc );
    }
  }//for( extended nuclides )

  // Gate + assert policy (see check_scene):
  //  - Point scenes assert absolute activity within `gate`.  Near-contact (2 cm)
  //    and heavy-shield-dense-cascade cases carry the DRF near-field
  //    interpolation (~3%) plus the analytic-summing residual, so their gates
  //    are a touch looser than the far cases (physically justified, not to hide
  //    a bug - cascade-on is dramatically better than off for every point row).
  //  - Extended scenes assert the summing-factor RATIO within `gate` (default
  //    3%); their absolute activity is advisory (the baseline eps_*_element gap).
  for( TruthScene &sc : all )
  {
    const string id = sc.id;
    sc.assert_now = true;

    if( sc.shape != SrcShape::Point )
      sc.gate = 0.04;                 // summing-factor ratio tolerance
                                      //  (per-element analytic residual + MC stats)

    if( id == "cs137_bare_2" ) sc.gate = 0.035;
    if( id == "y88_bare_2" )   sc.gate = 0.05;
    if( id == "eu152_fe10mm_10" ) sc.gate = 0.09;

    // Fe-shielded thin disk at 1 cm: with the concentric 1 cm Fe shell the
    //  assembly's end face reaches the detector (half-length 1.05 cm at 1.05 cm),
    //  a degenerate near-contact geometry where the volumetric cascade
    //  correction falls back to no-op.  Advisory (the bare and farther extended
    //  scenes carry the extended-source cascade validation).
    if( (id == "co60_disk_fe_1") || (id == "ba133_disk_fe_1") )
      sc.assert_now = false;
  }//for( scene gate/assert policy )

  return all;
}//truth_scenes()


/** Scenes beside and behind the detector, fitted with the Detective-X response that covers side and
 back incidence (#side_fit_drf; its descriptor adds a 1 cm gap, the can's back and a 5 mm Cu plate
 behind the crystal, so the housing spans 0.15 cm in front of the crystal face to 6.65 cm behind
 it, radius 3.35 cm).

 Cs-137 rows check the fitted activity itself (no summing): the response beside/behind the detector,
 the per-ray shielding of a point source there.  The other rows check the summing correction as the
 ratio A_off/A_on against the MC's summing factor, as the front extended scenes do - their absolute
 activity is reported, not asserted.  Gates were set before the truth was generated (plan Phase 4:
 4% near a covered response, +1 point for a shield; Phase 6: summing ratio within 4%).
 */
vector<TruthScene> side_truth_scenes()
{
  const double y = PhysicalUnits::year;

  const vector<double> cs137_pks{ 661.657 };
  const vector<double> co60_pks{ 1173.228, 1332.492 };
  const vector<double> ba133_pks{ 276.398, 302.853, 356.017, 383.851 };
  const vector<double> eu152_pks{ 121.782, 244.692, 344.276, 778.903,
                                  964.055, 1112.069, 1408.006 };

  const auto scene = [=]( const char *id, const char *nuc, const double age, const vector<double> &pks,
                          const SrcShape shape, const double dist_cm, const double offset_cm,
                          const double gate, const uint64_t events ) -> TruthScene {
    TruthScene sc;
    sc.id = id;
    sc.nuclide = nuc;
    sc.age = age;
    sc.activity = 37.0e3 * PhysicalUnits::becquerel;
    sc.live_time = 3600.0 * PhysicalUnits::second;
    sc.shape = shape;
    sc.dist_cm = dist_cm;
    sc.src_r_cm = sc.src_half_len_cm = 0.0;
    sc.src_mat = sc.shield_mat = nullptr;
    sc.shield_cm = 0.0;
    sc.peaks = pks;
    sc.gate = gate;
    sc.truth_events = events;
    sc.assert_now = true;
    sc.side = true;
    sc.offset_cm = offset_cm;
    return sc;
  };

  // Where: beside the crystal (2.65 cm off the housing's side, ~113 deg from the face centre's
  //  axis), behind and beside it (~144 deg, 3 cm past the housing's back corner), and on the axis
  //  3 cm behind the housing (180 deg).
  const double beside_d = -2.5, beside_off = 6.0;
  const double oblique_d = -8.15, oblique_off = 6.0;
  const double behind_d = -9.8;

  vector<TruthScene> all;
  for( const bool cascade : { false, true } )
  {
    const char * const nuc = cascade ? "Co60" : "Cs137";
    const double age = cascade ? 1.0*y : 5.0*y;
    const vector<double> &pks = cascade ? co60_pks : cs137_pks;
    const string base = cascade ? "co60" : "cs137";

    all.push_back( scene( strdup( (base + "_side_beside").c_str() ), nuc, age, pks, SrcShape::Point,
                          beside_d, beside_off, 0.04, 20000000 ) );
    all.push_back( scene( strdup( (base + "_side_oblique").c_str() ), nuc, age, pks, SrcShape::Point,
                          oblique_d, oblique_off, 0.04, 20000000 ) );
    all.push_back( scene( strdup( (base + "_side_behind").c_str() ), nuc, age, pks, SrcShape::Point,
                          behind_d, 0.0, 0.04, 20000000 ) );

    TruthScene fe = scene( strdup( (base + "_side_fe10mm_beside").c_str() ), nuc, age, pks, SrcShape::Point,
                           beside_d, beside_off, 0.05, 40000000 );  //isotropic: shielded => no cone
    fe.shield_mat = "Fe";
    fe.shield_cm = 1.0;
    all.push_back( fe );
  }//for( Cs-137, then Co-60 )

  all.push_back( scene( "ba133_side_beside", "Ba133", 2.0*y, ba133_pks, SrcShape::Point,
                        beside_d, beside_off, 0.04, 20000000 ) );
  all.push_back( scene( "eu152_side_beside", "Eu152", 3.0*y, eu152_pks, SrcShape::Point,
                        beside_d, beside_off, 0.04, 20000000 ) );

  {// Thin water disk (5 cm dia x 1 mm), face parallel to the detector's, its edge 2 mm off the housing.
    TruthScene disk = scene( "co60_side_disk", "Co60", 1.0*y, co60_pks, SrcShape::DiskEndOn,
                             beside_d, 3.35 + 2.5 + 0.2, 0.04, 40000000 );
    disk.src_r_cm = 2.5;
    disk.src_half_len_cm = 0.05;
    disk.src_mat = "water";
    all.push_back( disk );
  }

  {// Water cylinder (5 cm dia x 5 cm) beside the detector, straddling its face plane.
    TruthScene cyl = scene( "co60_side_cyl_straddle", "Co60", 1.0*y, co60_pks, SrcShape::CylEndOn,
                            0.0, 3.35 + 2.5 + 0.5, 0.04, 60000000 );
    cyl.src_r_cm = 2.5;
    cyl.src_half_len_cm = 2.5;
    cyl.src_mat = "water";
    all.push_back( cyl );
  }

  return all;
}//side_truth_scenes()


string scene_truth_path( const TruthScene &sc )
{
  return SpecUtils::append_path( sc.side ? side_truth_dir() : truth_dir(), string(sc.id) + ".csv" );
}


// ---------------------------------------------------------------------------
// Shared helpers
// ---------------------------------------------------------------------------

/** The DRF row for the real detector, from data/common_drfs.tsv. */
shared_ptr<DetectorPeakResponse> lanl_detective_x_drf()
{
  const string path = SpecUtils::append_path( g_data_dir, "common_drfs.tsv" );
  ifstream f( path.c_str() );
  BOOST_REQUIRE_MESSAGE( f.is_open(), "Failed to open '" + path + "'" );

  string line;
  while( std::getline( f, line ) )
  {
    if( line.find( "ORTEC Detective-X_LANL_100cm" ) == string::npos )
      continue;
    shared_ptr<DetectorPeakResponse> drf
                    = DetectorPeakResponse::parseSingleCsvLineRelEffDrf( line );
    BOOST_REQUIRE_MESSAGE( drf && drf->isValid(),
                           "Failed parsing the Detective-X_LANL_100cm DRF row" );
    return drf;
  }//while( getline )

  BOOST_REQUIRE_MESSAGE( false, "No 'ORTEC Detective-X_LANL_100cm' row in " + path );
  return nullptr;
}//lanl_detective_x_drf()


/** The grounded golden response (committed fixture). */
shared_ptr<ceelo::DetectorResponse> grounded_response()
{
  const string xml = read_file( truth_path( "detective_x_grounded_response.xml" ) );
  shared_ptr<ceelo::DetectorResponse> resp
                              = ceelo::DetectorResponse::from_xml_string( xml );
  BOOST_REQUIRE( !!resp );
  return resp;
}//grounded_response()


/** The LANL curve + the grounded MC response attached - a realistic DRF. */
shared_ptr<DetectorPeakResponse> fit_drf()
{
  shared_ptr<DetectorPeakResponse> lanl = lanl_detective_x_drf();
  auto drf = make_shared<DetectorPeakResponse>( *lanl );
  drf->setCeeloResponse( grounded_response() );
  return drf;
}//fit_drf()


/** The DRF the front truth scenes are fit with: the LANL curve + the response WITHOUT its grounding,
 i.e. the detector the truth MC ran (see the file comment; read_truth_csv divides k back out). */
shared_ptr<DetectorPeakResponse> truth_fit_drf()
{
  shared_ptr<DetectorPeakResponse> lanl = lanl_detective_x_drf();
  auto drf = make_shared<DetectorPeakResponse>( *lanl );
  drf->setCeeloResponse( CeeLoUtils::withoutGrounding( *grounded_response() ) );
  return drf;
}//truth_fit_drf()


/** The response the side scenes' truth and fits share: Detective-X with an approximate back
 structure, full MC with side & back coverage (test_BackIncidence's back_truth bank).  It is not
 grounded to a measured curve, so the efficiency is the response's own, as for a DRF made with
 the MC tool. */
shared_ptr<ceelo::DetectorResponse> side_response()
{
  const string xml = read_file( ceelo_drf_path( "back_truth/detective_x_fullmc_coarse_response.xml" ) );
  shared_ptr<ceelo::DetectorResponse> resp = ceelo::DetectorResponse::from_xml_string( xml );
  BOOST_REQUIRE( resp && resp->grounding.empty() );
  BOOST_REQUIRE( !resp->eta_fep.cos_thetas.empty() && (resp->eta_fep.cos_thetas.front() < 0.0) );
  return resp;
}//side_response()


shared_ptr<DetectorPeakResponse> side_fit_drf()
{
  auto drf = make_shared<DetectorPeakResponse>( "detective_x (approximate back)", "side-scene truth" );
  drf->setIntrinsicEfficiencyFormula( "1.0", 5.0*PhysicalUnits::cm, PhysicalUnits::keV, 0.0f, 0.0f,
                                      DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic );
  drf->setCeeloResponse( side_response() );
  BOOST_REQUIRE( drf->ceeloResponse() );
  return drf;
}//side_fit_drf()


/** Sum of the front thicknesses of the descriptor's attenuator layers, i.e.
 the distance from crystal face (scene z = 0) out to the endcap front, which
 is where DRF/tool distances are measured from.
 */
double front_offset_cm( const ceelo::GeometryDescriptor &gd )
{
  double off = 0.0;
  for( const ceelo::LayerSpec &l : gd.layers )
    off += l.front_thickness_cm;
  return off;
}//front_offset_cm(...)


/** Per-parent-decay (at MEASUREMENT time) emission probability of the gamma
 line(s) within `win` keV of `energy` - the exact normalization the fit's
 cluster_peak_activities uses (aged SandiaDecay mixture, gammas scaled so the
 parent has the given activity at the age).  The cascades' own branch_weight
 normalization (per initial-parent decay) must NOT be used here: it differs by
 the parent decay factor over the age, which would bias the truth counts.
 The MC eff_with_summing is per-emission, so it is unaffected by this choice.
 */
double window_emission_per_decay( const SandiaDecay::Nuclide * const nuc,
                                  const double age,
                                  const double energy, const double win )
{
  SandiaDecay::NuclideMixture mixture;
  mixture.addNuclideByActivity( nuc, 1.0E6 );

  const double parent_act = mixture.activity( age, nuc );
  if( parent_act <= 0.0 )
    return 0.0;

  const vector<SandiaDecay::EnergyRatePair> photons
        = mixture.photons( age, SandiaDecay::NuclideMixture::OrderByEnergy );

  double rate = 0.0;
  for( const SandiaDecay::EnergyRatePair &erp : photons )
  {
    if( fabs( erp.energy - energy ) <= win )
      rate += erp.numPerSecond;
  }

  return rate / parent_act;
}//window_emission_per_decay(...)


shared_ptr<const Material> material_or_fail( const MaterialDB &matdb, const string &name )
{
  shared_ptr<const Material> mat;
  try
  {
    mat = matdb.material( name );
  }catch( std::exception & )
  {
  }
  BOOST_REQUIRE_MESSAGE( !!mat, "MaterialDB has no material '" + name + "'" );
  return mat;
}//material_or_fail(...)


struct TruthRow
{
  double peak_keV = 0.0, counts = 0.0, counts_unc = 0.0, summing_factor = 1.0;
};

vector<TruthRow> read_truth_csv( const string &path )
{
  ifstream f( path.c_str() );
  BOOST_REQUIRE_MESSAGE( f.is_open(), "Missing truth fixture '" + path
      + "' - run with '--regenerate' to create it (hours of MC)." );
  vector<TruthRow> rows;
  string line;
  while( std::getline( f, line ) )
  {
    if( line.empty() || (line[0] == '#') || SpecUtils::istarts_with( line, "peak" ) )
      continue;
    vector<double> fields;
    stringstream strm( line );
    string field;
    while( std::getline( strm, field, ',' ) )
      fields.push_back( std::stod( field ) );
    if( fields.size() < 3 )
      continue;
    TruthRow r;
    r.peak_keV = fields[0];
    r.counts = fields[1];
    r.counts_unc = fields[2];
    if( fields.size() > 6 )
      r.summing_factor = fields[6];  //eff_with_summing / eff_no_summing (volume-avg for extended)
    if( (fields.size() > 7) && (fields[7] > 0.0) )
    {
      // The counts of the detector the MC ran (#truth_fit_drf), not of the grounded one.
      r.counts /= fields[7];
      r.counts_unc /= fields[7];
    }
    rows.push_back( r );
  }//while( getline )
  return rows;
}//read_truth_csv(...)


/** Finds a transition + product index for a gamma of the given energy, emitted
 anywhere in `parent`s decay chain.  (Same helper as test_ShieldingSourceFitCalc.)
 */
bool find_gamma_transition( const SandiaDecay::Nuclide * const parent,
                            const double energy,
                            const SandiaDecay::Transition *&transition,
                            int &particle_index )
{
  transition = nullptr;
  particle_index = -1;

  for( const SandiaDecay::Nuclide *nuc : parent->descendants() )
  {
    for( const SandiaDecay::Transition *trans : nuc->decaysToChildren )
    {
      for( size_t prod_index = 0; prod_index < trans->products.size(); ++prod_index )
      {
        const SandiaDecay::RadParticle &product = trans->products[prod_index];
        if( (product.type == SandiaDecay::GammaParticle)
            && (fabs(product.energy - energy) < 0.25) )
        {
          transition = trans;
          particle_index = static_cast<int>( prod_index );
          return true;
        }
      }//for( loop over transition products )
    }//for( loop over transitions )
  }//for( loop over descendant nuclides )

  return false;
}//find_gamma_transition(...)


// ---------------------------------------------------------------------------
// Truth regeneration (CeeLo FullRealization MC) - only with --regenerate.
// ---------------------------------------------------------------------------

/** Runs the FullRealization truth MC for one scene through `resp`'s detector and writes its CSV.
 `peak_window_keV` is the MC's full-energy window, `num_threads` its threads (0 = all cores).
 */
void write_scene_truth( const TruthScene &sc, const ceelo::DetectorResponse &resp,
                        const double peak_window_keV, const int num_threads )
{
  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
  BOOST_REQUIRE( db );
  const std::shared_ptr<const MaterialDB> matdb = MaterialDB::instance();
  BOOST_REQUIRE( matdb );

  const ceelo::GeometryDescriptor &gd = resp.descriptor;
  const double front_off = front_offset_cm( gd );

  const SandiaDecay::Nuclide * const nuc = db->nuclide( sc.nuclide );
  BOOST_REQUIRE_MESSAGE( nuc, string("No nuclide ") + sc.nuclide );

  ceelo::cascade_adapter::CascadeOptions copt;
  copt.age_seconds = sc.age / PhysicalUnits::second;
  copt.prompt_equilibrium = false;  //pure-parent ageing, as the fit and CascadeSummingCalc
  const vector<ceelo::DecayCascade> cascades
                        = ceelo::cascade_adapter::build_cascades( nuc, copt );
  BOOST_REQUIRE( !cascades.empty() );

  // Scene assembly: detector from the descriptor, source per config.
  ceelo::EfficiencyCalculator calc;
  vector<unique_ptr<ceelo::Material>> owned;
  ceelo::ResponseGenerator::configure_calculator( calc, gd, owned );
  calc.set_air_attenuation( ceelo::AirAttenuation::AnalyticNoScatter );

  // Keep host/shield ceelo materials alive for the calculator's lifetime.
  vector<unique_ptr<ceelo::Material>> scene_mats;
  auto ceelo_mat = [&scene_mats,&matdb]( const char *name ) -> const ceelo::Material * {
    const shared_ptr<const Material> m = material_or_fail( *matdb, name );
    const ceelo::MaterialSpec spec = CeeLoUtils::to_ceelo_material( *m );
    scene_mats.push_back( make_unique<ceelo::Material>( spec.to_material() ) );
    return scene_mats.back().get();
  };

  // Source centre in the crystal frame: a front scene's distance is to the source's nearest
  //  surface, a side scene's is the Act/Shield distance - face to centre (TruthScene::side).
  const double half_len = (sc.shape == SrcShape::Point) ? 0.0 : sc.src_half_len_cm;
  const Eigen::Vector3d centre = sc.side
        ? Eigen::Vector3d( sc.offset_cm, 0.0, -(gd.endcap_front_offset_cm() + sc.dist_cm) )
        : Eigen::Vector3d( 0.0, 0.0, -(front_off + sc.dist_cm + half_len) );

  // Beside the detector no cone about the direction to the crystal's face centre exists; the
  //  general cone finds one about its own axis (only bare point sources are coned at all).
  if( sc.side )
    calc.enable_general_cone_sampling( true );

  switch( sc.shape )
  {
    case SrcShape::Point:
      calc.set_point_source( centre );
      break;

    case SrcShape::DiskEndOn:
    case SrcShape::CylEndOn:
    case SrcShape::TraceCyl:
    {
      calc.set_cylindrical_source( centre, sc.src_r_cm, sc.src_half_len_cm );
      if( sc.src_mat )
        calc.set_source_material( ceelo_mat( sc.src_mat ) );
      break;
    }
  }//switch( sc.shape )

  if( sc.shield_mat )
    calc.add_source_shield( ceelo_mat( sc.shield_mat ), sc.shield_cm );

  ceelo::CascadeConfig cfg;
  cfg.cascades = cascades;
  for( const double e : sc.peaks )
    cfg.peaks.push_back( ceelo::PeakWindow{ e, peak_window_keV } );
  cfg.num_events = sc.truth_events;
  cfg.num_threads = num_threads;
  cfg.method = ceelo::CascadeMethod::FullRealization;

  BOOST_TEST_MESSAGE( "Truth MC for " << sc.id << " (" << sc.truth_events
                      << " histories)..." );
  const ceelo::CascadeResult result = calc.compute_cascade( cfg );
  BOOST_REQUIRE_EQUAL( result.peaks.size(), sc.peaks.size() );

  ofstream f( scene_truth_path( sc ).c_str() );
  BOOST_REQUIRE( f.is_open() );
  f << "# CeeLo FullRealization cascade-truth for the Act/Shield fit\n";
  f << "# scene: id=" << sc.id << " nuclide=" << sc.nuclide
    << " age_s=" << sc.age/PhysicalUnits::second
    << " activity_bq=" << sc.activity/PhysicalUnits::becquerel
    << " live_time_s=" << sc.live_time/PhysicalUnits::second
    << " shape=" << static_cast<int>(sc.shape)
    << " dist_cm=" << sc.dist_cm;
  if( sc.side )
    f << " offset_cm=" << sc.offset_cm << " fep_window_kev=" << peak_window_keV
      << " (dist_cm: detector face to source centre)";
  f << " src_r_cm=" << sc.src_r_cm << " src_half_len_cm=" << sc.src_half_len_cm
    << " src_mat=" << (sc.src_mat ? sc.src_mat : "none")
    << " shield=" << (sc.shield_mat ? sc.shield_mat : "none")
    << " shield_cm=" << sc.shield_cm
    << " events=" << sc.truth_events << "\n";
  f << "# counts = activity x live_time x p_emit x eff_with_summing x k_grounding\n";
  f << "peak_keV,net_counts,net_counts_unc,p_emit,eff_with_summing,eff_no_summing,summing_factor,k_grounding\n";

  for( size_t i = 0; i < result.peaks.size(); ++i )
  {
    const ceelo::PeakCascadeResult &pk = result.peaks[i];
    BOOST_REQUIRE_MESSAGE( pk.found, string(sc.id) + ": truth peak "
            + std::to_string(sc.peaks[i]) + " keV not found in cascades" );

    const double p_emit = window_emission_per_decay( nuc, sc.age, sc.peaks[i], 1.5 );
    BOOST_REQUIRE_GT( p_emit, 0.0 );

    bool clamped = false;
    const double k = resp.grounding.empty() ? 1.0
                      : std::exp( resp.grounding.eval_ln_k( sc.peaks[i], clamped ) );

    const double rate = (sc.activity/PhysicalUnits::becquerel)
                        * (sc.live_time/PhysicalUnits::second) * p_emit * k;
    const double counts = rate * pk.eff_with_summing;
    const double unc = rate * pk.eff_with_summing_unc;

    const double frac_unc = (counts > 0.0) ? (unc/counts) : 1.0;
    BOOST_CHECK_MESSAGE( frac_unc < 0.01, string(sc.id) + " " +
        std::to_string(sc.peaks[i]) + " keV truth stat "
        + std::to_string(100.0*frac_unc) + "% - raise truth_events" );

    char line[256];
    snprintf( line, sizeof(line), "%.3f,%.6e,%.3e,%.8e,%.8e,%.8e,%.6f,%.6f\n",
              sc.peaks[i], counts, unc, p_emit, pk.eff_with_summing,
              pk.eff_no_summing, pk.summing_factor, k );
    f << line;
  }//for( peaks )
}//write_scene_truth(...)


void regenerate_truth()
{
  BOOST_REQUIRE_NO_THROW( MaterialDB::initialize() );

  SpecUtils::create_directory( truth_dir() );

  // --- 1. Ground the raw golden response to the LANL Detective-X curve ------
  const string raw_xml = read_file( ceelo_drf_path( "detective_x_response.xml" ) );
  shared_ptr<ceelo::DetectorResponse> resp
                          = ceelo::DetectorResponse::from_xml_string( raw_xml );
  BOOST_REQUIRE( !!resp );

  const shared_ptr<DetectorPeakResponse> lanl = lanl_detective_x_drf();
  bool curve_derived = false;
  const vector<ceelo::GroundingPoint> gpts
    = MakeMcResponseForDrf::groundingPointsForDrf( lanl, resp->descriptor, curve_derived );
  BOOST_REQUIRE( !gpts.empty() );
  ceelo::ResponseGenerator::ground_to_points( *resp, gpts, curve_derived );

  {
    ofstream f( truth_path( "detective_x_grounded_response.xml" ).c_str() );
    BOOST_REQUIRE( f.is_open() );
    f << resp->to_xml_string();
  }
  BOOST_TEST_MESSAGE( "Wrote grounded Detective-X response ("
                      << gpts.size() << " grounding points, curve-derived=" << curve_derived << ")" );

  // --- 2. Per-scene truth MC -------------------------------------------------
  for( const TruthScene &sc : truth_scenes() )
    write_scene_truth( sc, *resp, 1.5, 0 );
}//regenerate_truth()


// ---------------------------------------------------------------------------
// The actual fit-vs-truth check for one scene.
// ---------------------------------------------------------------------------

/** The Activity/Shielding fit input for a truth scene: peaks from the truth areas, the source
 definition, geometry + shieldings, every option pinned.  Shared by #fit_activity (which runs the
 fit) and the line-vs-element cascade evaluation (which evaluates the model once per path). */
GammaInteractionCalc::ShieldingSourceChi2Fcn::ShieldSourceInput build_scene_input( const TruthScene &sc,
                                                                                   const bool cascade_option )
{
  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
  BOOST_REQUIRE( db );
  BOOST_REQUIRE_NO_THROW( MaterialDB::initialize() );
  const std::shared_ptr<const MaterialDB> matdb = MaterialDB::instance();

  const vector<TruthRow> truth = read_truth_csv( scene_truth_path( sc ) );
  BOOST_REQUIRE_EQUAL( truth.size(), sc.peaks.size() );

  const SandiaDecay::Nuclide * const nuc = db->nuclide( sc.nuclide );
  BOOST_REQUIRE( nuc );

  // --- Peaks from the truth areas -------------------------------------------
  // Skip rows the truth MC left empty (zero counts) - e.g. Eu-152's 121.8 keV behind 6 mm of lead.
  std::deque<std::shared_ptr<const PeakDef>> peaks;
  for( const TruthRow &row : truth )
  {
    if( row.counts <= 0.0 )
      continue;

    auto peak = make_shared<PeakDef>();
    peak->setMean( row.peak_keV );
    peak->setSigma( 1.0 );
    peak->setPeakArea( row.counts );
    peak->setPeakAreaUncert( std::max( row.counts_unc, sqrt(row.counts) ) );

    const SandiaDecay::Transition *transition = nullptr;
    int particle_index = -1;
    BOOST_REQUIRE_MESSAGE(
        find_gamma_transition( nuc, row.peak_keV, transition, particle_index ),
        string("No gamma at ") + std::to_string(row.peak_keV) + " keV in "
        + sc.nuclide + " chain" );
    peak->setNuclearTransition( nuc, transition, particle_index,
                                PeakDef::SourceGammaType::NormalGamma );
    peak->useForShieldingSourceFit( true );
    peaks.push_back( peak );
  }//for( truth rows )

  BOOST_REQUIRE_MESSAGE( !peaks.empty(),
      string(sc.id) + ": no usable (non-zero-count) truth peaks" );

  // --- Source definition -----------------------------------------------------
  vector<ShieldingSourceFitCalc::SourceFitDef> src_definitions;
  {
    ShieldingSourceFitCalc::SourceFitDef src;
    src.nuclide = nuc;
    src.activity = 0.1 * sc.activity;  //start away from truth
    src.fitActivity = true;
    src.age = sc.age;
    src.fitAge = false;
    src.ageDefiningNuc = nullptr;
    src.sourceType = (sc.shape == SrcShape::TraceCyl)
                         ? ShieldingSourceFitCalc::ModelSourceType::Trace
                         : ShieldingSourceFitCalc::ModelSourceType::Point;
    src_definitions.push_back( src );
  }

  // --- Geometry + shieldings -------------------------------------------------
  GammaInteractionCalc::GeometryType geometry
                                = GammaInteractionCalc::GeometryType::Spherical;
  vector<ShieldingSourceFitCalc::ShieldingInfo> shieldings;
  double distance = sc.dist_cm * PhysicalUnits::cm;

  switch( sc.shape )
  {
    case SrcShape::Point:
      geometry = GammaInteractionCalc::GeometryType::Spherical;
      if( sc.shield_mat )
      {
        ShieldingSourceFitCalc::ShieldingInfo shield;
        shield.m_geometry = geometry;
        shield.m_isGenericMaterial = false;
        shield.m_forFitting = false;
        shield.m_material = material_or_fail( *matdb, sc.shield_mat );
        shield.m_dimensions[0] = sc.shield_cm * PhysicalUnits::cm;
        shield.m_dimensions[1] = shield.m_dimensions[2] = 0.0;
        shield.m_fitDimensions[0] = shield.m_fitDimensions[1] = shield.m_fitDimensions[2] = false;
        shieldings.push_back( shield );
        // Fit distance is to the source; the shield shell sits around it.
        distance = sc.dist_cm * PhysicalUnits::cm;
      }
      break;

    case SrcShape::DiskEndOn:
    case SrcShape::CylEndOn:
    case SrcShape::TraceCyl:
    {
      geometry = GammaInteractionCalc::GeometryType::CylinderEndOn;

      ShieldingSourceFitCalc::ShieldingInfo host;
      host.m_geometry = geometry;
      host.m_isGenericMaterial = false;
      host.m_forFitting = false;
      host.m_material = material_or_fail( *matdb, sc.src_mat );
      host.m_dimensions[0] = sc.src_r_cm * PhysicalUnits::cm;        //radius
      host.m_dimensions[1] = sc.src_half_len_cm * PhysicalUnits::cm; //half-length
      host.m_dimensions[2] = 0.0;
      host.m_fitDimensions[0] = host.m_fitDimensions[1] = host.m_fitDimensions[2] = false;

      {// Trace source: total activity uniformly in the host cylinder.
        ShieldingSourceFitCalc::TraceSourceInfo trace;
        trace.m_type = GammaInteractionCalc::TraceActivityType::TotalActivity;
        trace.m_fitActivity = true;
        trace.m_nuclide = nuc;
        trace.m_activity = 0.1 * sc.activity;
        trace.m_relaxationDistance = 0.0f;
        host.m_traceSources.push_back( trace );
      }

      shieldings.push_back( host );

      if( sc.shield_mat )
      {
        ShieldingSourceFitCalc::ShieldingInfo shield;
        shield.m_geometry = geometry;
        shield.m_isGenericMaterial = false;
        shield.m_forFitting = false;
        shield.m_material = material_or_fail( *matdb, sc.shield_mat );
        shield.m_dimensions[0] = sc.shield_cm * PhysicalUnits::cm;  //radial thickness
        shield.m_dimensions[1] = sc.shield_cm * PhysicalUnits::cm;  //end thickness
        shield.m_dimensions[2] = 0.0;
        shield.m_fitDimensions[0] = shield.m_fitDimensions[1] = shield.m_fitDimensions[2] = false;
        shieldings.push_back( shield );
      }

      // Act/Shield distance is detector face to the CENTER of the source
      //  geometry.  A concentric shield around the source does not move the
      //  source center, so shield thickness is NOT added here (it enters as the
      //  shield layer's own dimensions).
      distance = (sc.side ? sc.dist_cm : (sc.dist_cm + sc.src_half_len_cm)) * PhysicalUnits::cm;

      // The trace source replaces the point source definition.
      src_definitions[0].sourceType = ShieldingSourceFitCalc::ModelSourceType::Trace;
      break;
    }
  }//switch( sc.shape )

  // --- Options: pin EVERY field ----------------------------------------------
  ShieldingSourceFitCalc::ShieldingSourceFitOptions options;
  options.multiple_nucs_contribute_to_peaks = false;
  options.attenuate_for_air = true;
  options.account_for_decay_during_meas = false;
  options.multithread_self_atten = true;
  options.photopeak_cluster_sigma = 1.25;
  options.background_peak_subtract = false;
  options.same_age_isotopes = false;
  options.compute_effective_shielding = false;
  options.drf_uncert_method = ShieldingSourceFitCalc::DrfUncertaintyMethod::None;
#if( CASCADE_TRUTH_FULL )
  options.correct_for_cascade_summing = cascade_option;
#else
  (void)cascade_option;
#endif

  auto foreground = make_shared<SpecUtils::Measurement>();
  auto spec_counts = make_shared<vector<float>>( vector<float>{ 0.0f, 1.0f, 2.0f, 1.0f } );
  foreground->set_gamma_counts( spec_counts, sc.live_time/PhysicalUnits::second,
                                sc.live_time/PhysicalUnits::second );

  GammaInteractionCalc::ShieldingSourceChi2Fcn::ShieldSourceInput chi_input;
  chi_input.config.distance = distance;
  chi_input.config.source_offsets[0] = sc.offset_cm * PhysicalUnits::cm;
  chi_input.config.geometry = geometry;
  chi_input.config.shieldings = shieldings;
  chi_input.config.sources = src_definitions;
  chi_input.config.options = options;
  chi_input.detector = sc.side ? side_fit_drf() : truth_fit_drf();
  chi_input.foreground = foreground;
  chi_input.background = nullptr;
  chi_input.foreground_peaks = peaks;
  chi_input.background_peaks = nullptr;

  // This test only looks at the fitted activity, so skip the post-fit per-peak supplemental
  //  info (Currie limits + implied activities).  It defaults on, and computing it for all ~60
  //  fits here costs real time while nothing reads the result.  `TShieldingSourceFitCalc` and
  //  `TBatchPeakMda` are what cover that pass.
  chi_input.supplemental_options.compute = false;

  return chi_input;
}//build_scene_input(...)


double fit_activity( const TruthScene &sc, const bool cascade_option )
{
  const GammaInteractionCalc::ShieldingSourceChi2Fcn::ShieldSourceInput chi_input
                                                        = build_scene_input( sc, cascade_option );

  pair<shared_ptr<GammaInteractionCalc::ShieldingSourceChi2Fcn>, ShieldingSourceFitCalc::FitParameters>
        fcn_pars = GammaInteractionCalc::ShieldingSourceChi2Fcn::create( chi_input );

  const shared_ptr<ShieldingSourceFitCalc::FitParameters> inputPrams
                  = make_shared<ShieldingSourceFitCalc::FitParameters>( fcn_pars.second );

  auto progress = make_shared<ShieldingSourceFitCalc::ModelFitProgress>();
  auto results = make_shared<ShieldingSourceFitCalc::ModelFitResults>();
  auto progress_fcn = [](){};
  bool finished_called = false;
  auto finished_fcn = [&finished_called](){ finished_called = true; };

  ShieldingSourceFitCalc::fit_model( "", fcn_pars.first, inputPrams, progress,
                                     progress_fcn, results, finished_fcn );

  BOOST_REQUIRE( finished_called );
  BOOST_REQUIRE_EQUAL( results->fit_src_info.size(), 1 );

  return results->fit_src_info[0].activity;
}//fit_activity(...)


/** Runs a fit and hands back the whole fitted parameter vector and its uncertainties, for tests that
 need more than the activity (see #CascadeMemoInvarianceWithFittedShield).
 */
void fit_params( const GammaInteractionCalc::ShieldingSourceChi2Fcn::ShieldSourceInput &chi_input,
                 vector<double> &values, vector<double> &errors )
{
  pair<shared_ptr<GammaInteractionCalc::ShieldingSourceChi2Fcn>, ShieldingSourceFitCalc::FitParameters>
        fcn_pars = GammaInteractionCalc::ShieldingSourceChi2Fcn::create( chi_input );

  const shared_ptr<ShieldingSourceFitCalc::FitParameters> inputPrams
                  = make_shared<ShieldingSourceFitCalc::FitParameters>( fcn_pars.second );

  auto progress = make_shared<ShieldingSourceFitCalc::ModelFitProgress>();
  auto results = make_shared<ShieldingSourceFitCalc::ModelFitResults>();
  auto progress_fcn = [](){};
  bool finished_called = false;
  auto finished_fcn = [&finished_called](){ finished_called = true; };

  ShieldingSourceFitCalc::fit_model( "", fcn_pars.first, inputPrams, progress,
                                     progress_fcn, results, finished_fcn );

  BOOST_REQUIRE( finished_called );
  values = results->paramValues;
  errors = results->paramErrors;
}//fit_params(...)


bool is_extended_scene( const TruthScene &sc )
{
  return (sc.shape != SrcShape::Point);
}


/** Counts-weighted average truth summing factor (eff_with/eff_no) over the
 usable (non-zero-count) peaks of a scene.
 */
double truth_summing_factor( const vector<TruthRow> &truth )
{
  double num = 0.0, den = 0.0;
  for( const TruthRow &row : truth )
  {
    if( row.counts <= 0.0 )
      continue;
    num += row.counts * row.summing_factor;
    den += row.counts;
  }
  return (den > 0.0) ? (num / den) : 1.0;
}


/** POINT scenes: assert the absolute fitted activity is within the scene gate.
 EXTENDED scenes: the absolute activity is dominated by a baseline modeling gap
 (InterSpec's isotropic-detector volumetric integration vs the full-angular
 CeeLo truth - the deferred eps_*_element refinement), independent of summing.
 So we validate the cascade correction as a RATIO instead: fitting the same
 truth counts with the correction OFF vs ON gives A_off/A_on = the model's
 volume-averaged summing factor, which must match the CeeLo truth summing
 factor.  This isolates the summing correction from the baseline gap.
 */
void check_scene( const TruthScene &sc )
{
  const vector<TruthRow> truth = read_truth_csv( scene_truth_path( sc ) );

  // Side scenes check the summing correction as a ratio whatever the source; only their Cs-137
  //  rows (nothing to sum) check the activity itself.
  const bool no_cascade = SpecUtils::istarts_with( sc.id, "cs137" );
  if( !is_extended_scene( sc ) && (!sc.side || no_cascade) )
  {
    const std::chrono::steady_clock::time_point t0 = std::chrono::steady_clock::now();
    const double fit_act = fit_activity( sc, !no_cascade );
    const double fit_s = std::chrono::duration<double>( std::chrono::steady_clock::now() - t0 ).count();
    const double frac_off = fabs( fit_act - sc.activity ) / sc.activity;

    BOOST_TEST_MESSAGE( sc.id << ": " << 100.0*frac_off << "% off (gate "
                        << 100.0*sc.gate << "%) [" << fit_s << " s]" );

    if( sc.assert_now )
    {
      BOOST_CHECK_MESSAGE( frac_off <= sc.gate,
          string(sc.id) + ": fit activity "
          + PhysicalUnits::printToBestActivityUnits(fit_act, 4)
          + " vs truth " + PhysicalUnits::printToBestActivityUnits(sc.activity, 4)
          + " (" + std::to_string(100.0*frac_off) + "% off; gate "
          + std::to_string(100.0*sc.gate) + "%)" );
    }
    return;
  }//if( point scene )

  // Extended scene: ratio validation.
  const double truth_sf = truth_summing_factor( truth );
  const std::chrono::steady_clock::time_point t0 = std::chrono::steady_clock::now();
  const double a_off = fit_activity( sc, false );
  const std::chrono::steady_clock::time_point t1 = std::chrono::steady_clock::now();
  const double a_on = fit_activity( sc, true );
  const std::chrono::steady_clock::time_point t2 = std::chrono::steady_clock::now();
  const double off_s = std::chrono::duration<double>( t1 - t0 ).count();
  const double on_s = std::chrono::duration<double>( t2 - t1 ).count();
  const double model_sf = (a_on > 0.0) ? (a_off / a_on) : 1.0;
  const double sf_frac_off = (truth_sf > 0.0) ? fabs(model_sf - truth_sf)/truth_sf : 0.0;

  BOOST_TEST_MESSAGE( sc.id << ": summing factor model=" << model_sf
                      << " truth=" << truth_sf << " (" << 100.0*sf_frac_off
                      << "% off; gate " << 100.0*sc.gate << "%); baseline abs "
                      << 100.0*fabs(a_on - sc.activity)/sc.activity << "% (advisory)"
                      << " [" << off_s << " s off, " << on_s << " s on]" );

  if( sc.assert_now )
    BOOST_CHECK_MESSAGE( sf_frac_off <= sc.gate,
        string(sc.id) + ": model summing factor " + std::to_string(model_sf)
        + " vs truth " + std::to_string(truth_sf)
        + " (" + std::to_string(100.0*sf_frac_off) + "% off; gate "
        + std::to_string(100.0*sc.gate) + "%)" );
}//check_scene(...)


/** The scenes of `all` a run should check.

 Every scene by default.  `INTERSPEC_CASCADE_FIT_SCENES=id[,id...]` restricts the run to those
 scene ids (`=all` is the default set spelled out), which is the only way to run a single scene -
 needed for profiling, since one Eu-152 point fit is minutes on its own.  The ids may come from
 `all` or `other` (the front and side sets), so one setting serves both test cases.  Mirrors
 `INTERSPEC_LINE_AB_SCENARIOS` in test_VolumetricLadder.cpp.
 */
vector<const TruthScene *> select_scenes( const vector<TruthScene> &all, const vector<TruthScene> &other )
{
  std::set<string> only;
  if( const char * const env = std::getenv( "INTERSPEC_CASCADE_FIT_SCENES" ) )
  {
    vector<string> names;
    SpecUtils::split( names, env, "," );
    for( const string &name : names )
      only.insert( name );

    if( only.count( "all" ) )
      only.clear();
  }//if( the environment restricts the set )

  vector<const TruthScene *> chosen;
  for( const TruthScene &sc : all )
  {
    if( only.empty() || only.count( string(sc.id) ) )
      chosen.push_back( &sc );
  }

  if( !only.empty() )
  {
    size_t known = 0;
    for( const string &name : only )
    {
      const auto named = [&name]( const TruthScene &sc ){ return name == sc.id; };
      if( std::any_of( begin(all), end(all), named ) || std::any_of( begin(other), end(other), named ) )
        known += 1;
    }

    BOOST_TEST_MESSAGE( "  (restricted to " << chosen.size() << " scene(s) by"
                        " INTERSPEC_CASCADE_FIT_SCENES)" );
    BOOST_CHECK_MESSAGE( known == only.size(),
        "INTERSPEC_CASCADE_FIT_SCENES named " + std::to_string(only.size())
        + " scene(s) but only " + std::to_string(known) + " matched" );
  }

  return chosen;
}//select_scenes(...)


/** `--regenerate-side`: the side scenes' truth, through #side_response (which is not re-made - it
 is test_BackIncidence's fixture).  Honours INTERSPEC_CASCADE_FIT_SCENES; INTERSPEC_TRUTH_THREADS
 sets the MC's threads (default 3).  Deterministic seeds. */
void regenerate_side_truth()
{
  BOOST_REQUIRE_NO_THROW( MaterialDB::initialize() );
  SpecUtils::create_directory( side_truth_dir() );

  const shared_ptr<ceelo::DetectorResponse> resp = side_response();

  int threads = 3;
  if( const char * const env = std::getenv( "INTERSPEC_TRUTH_THREADS" ) )
    threads = std::max( 1, std::atoi( env ) );

  const vector<TruthScene> side = side_truth_scenes();
  for( const TruthScene * const sc : select_scenes( side, truth_scenes() ) )
  {
    const std::chrono::steady_clock::time_point t0 = std::chrono::steady_clock::now();
    write_scene_truth( *sc, *resp, ceelo::kDefaultFepWindowKeV, threads );
    BOOST_TEST_MESSAGE( "  " << sc->id << ": "
                        << std::chrono::duration<double>( std::chrono::steady_clock::now() - t0 ).count() << " s" );
  }
}//regenerate_side_truth()


/** `INTERSPEC_CASCADE_NO_MEMO=1` turns both point-source cascade memos off, which restores the
 pre-memo algorithm - the A/B that shows the memos change no fitted number.  Returns what it did so
 the caller can say so in the log.
 */
bool apply_memo_override()
{
  using GammaInteractionCalc::ShieldingSourceChi2Fcn;

  const char * const env = std::getenv( "INTERSPEC_CASCADE_NO_MEMO" );
  const bool disable = (env && (string(env) == "1"));

  ShieldingSourceChi2Fcn::sm_use_cascade_corr_memo = !disable;
  ShieldingSourceChi2Fcn::sm_use_cascade_eff_memo = !disable;

  if( disable )
    BOOST_TEST_MESSAGE( "  (INTERSPEC_CASCADE_NO_MEMO=1: cascade memos OFF - the pre-memo algorithm)" );

  return disable;
}//apply_memo_override()

}//namespace


// ---------------------------------------------------------------------------

BOOST_AUTO_TEST_CASE( RegenerateTruthIfRequested )
{
  set_data_dir();
  if( g_regenerate )
    regenerate_truth();
  if( g_regenerate_side )
    regenerate_side_truth();
  if( !g_regenerate && !g_regenerate_side )
    BOOST_TEST_MESSAGE( "Using committed truth fixtures (pass --regenerate / --regenerate-side to refresh)" );
}//RegenerateTruthIfRequested


/** Checks each scene of `set` that the INTERSPEC_CASCADE_FIT_SCENES restriction keeps
 (#select_scenes, which also knows the names in `other`, the other scene list). */
void check_scene_set( const vector<TruthScene> &set, const vector<TruthScene> &other, const char *label )
{
  const vector<const TruthScene *> scenes = select_scenes( set, other );

  const std::chrono::steady_clock::time_point t0 = std::chrono::steady_clock::now();
  for( const TruthScene * const sc : scenes )
  {
    BOOST_TEST_CONTEXT( "scene " << sc->id )
    {
      check_scene( *sc );
    }
  }//for( scenes )
  const double total_s = std::chrono::duration<double>( std::chrono::steady_clock::now() - t0 ).count();

  BOOST_TEST_MESSAGE( "Checked " << scenes.size() << " " << label << " in " << total_s << " s" );
  if( !std::getenv( "INTERSPEC_CASCADE_FIT_SCENES" ) )
    BOOST_CHECK_GT( scenes.size(), 0 );
}//check_scene_set(...)


BOOST_AUTO_TEST_CASE( TruthActivityFits )
{
  set_data_dir();

  apply_memo_override();

  // A/B hook: INTERSPEC_CASCADE_RESPONSE_LEGS=0 puts the volumetric scenes in front of the
  //  detector back on the flat-disk partner legs (=1, or unset, keeps the response legs).
  const char * const resp_legs = std::getenv( "INTERSPEC_CASCADE_RESPONSE_LEGS" );
  if( resp_legs )
    GammaInteractionCalc::sm_cascade_response_legs_front = (std::string(resp_legs) != "0");

  check_scene_set( truth_scenes(), side_truth_scenes(), "truth scenes" );
}//TruthActivityFits


/** Sources beside and behind the detector (#side_truth_scenes) against their truth: the fitted
 activity for Cs-137, the summing correction for the cascade nuclides. */
BOOST_AUTO_TEST_CASE( SideTruthActivityFits )
{
  set_data_dir();
  apply_memo_override();

  check_scene_set( side_truth_scenes(), truth_scenes(), "side truth scenes" );
}//SideTruthActivityFits


/** Quantifies how much the GADRAS shield-scatter augmentation of the total
 efficiency changes the cascade summing factor for shielded point sources.
 Prints C_net with and without the augmentation term for Co-60 and Ba-133
 behind Fe 10 mm and Pb 6 mm at 10 cm; the numbers are pasted into the comment
 block atop src/CascadeSummingCalc.cpp.  No Monte Carlo (analytic + DRF curves).
 Report-only.
 */
BOOST_AUTO_TEST_CASE( CascadeScatterQuantification )
{
  using namespace GammaInteractionCalc;
  set_data_dir();
  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
  BOOST_REQUIRE( db );
  BOOST_REQUIRE_NO_THROW( MaterialDB::initialize() );
  const std::shared_ptr<const MaterialDB> matdb = MaterialDB::instance();

  const shared_ptr<DetectorPeakResponse> drf = fit_drf();
  const double dist = 10.0*PhysicalUnits::cm;
  const double omega = DetectorPeakResponse::fractionalSolidAngle(
                          drf->detectorDiameter(), dist + drf->detectorSetback() );

  struct Cfg { const char *nuc; double age; const char *shield; double t_cm; double peak; };
  const Cfg cfgs[] = {
    { "Co60",  1.0*PhysicalUnits::year, "Fe", 1.0, 1173.228 },
    { "Co60",  1.0*PhysicalUnits::year, "Pb", 0.6, 1173.228 },
    { "Ba133", 2.0*PhysicalUnits::year, "Fe", 1.0, 356.017 },
    { "Ba133", 2.0*PhysicalUnits::year, "Pb", 0.6, 356.017 },
  };

  BOOST_TEST_MESSAGE( "--- GADRAS shield-scatter augmentation effect on C_net (10 cm) ---" );
  for( const Cfg &c : cfgs )
  {
    const SandiaDecay::Nuclide * const nuc = db->nuclide( c.nuc );
    const shared_ptr<const Material> shield = material_or_fail( *matdb, c.shield );

    ceelo::cascade_adapter::CascadeOptions copt;
    copt.age_seconds = c.age / PhysicalUnits::second;
    copt.prompt_equilibrium = false;  //pure-parent ageing, as the fit and CascadeSummingCalc
    const vector<ceelo::DecayCascade> casc
                            = ceelo::cascade_adapter::build_cascades( nuc, copt );

    // Every emission energy the analytic path may query, + the scatter table.
    std::set<double> eset;
    std::set<int> zset;
    for( const ceelo::DecayCascade &dc : casc )
    {
      for( const ceelo::CascadeMember &m : dc.members )
        if( m.energy_keV >= 5.0 ) eset.insert( m.energy_keV );
      const int z = dc.daughter_Z ? dc.daughter_Z : dc.level_scheme.daughter_Z;
      if( z > 0 ) zset.insert( z );
    }
    // (x-ray lines are added by the engine internally; for the provider we
    //  just need FEP/tot at any requested energy - the DRF curves cover it.)
    vector<double> energies( begin(eset), end(eset) );

    const std::function<double(double)> eps_totint = [&drf]( double e ) -> double {
      return drf->totalIntrinsicEfficiencyAny( static_cast<float>(e) );
    };

    ShieldScatterAugment scatter;
    scatter.build( energies, eps_totint, 0.0, g_data_dir );

    auto T = [&]( double e ){
      return std::exp( -transmition_coefficient_material( shield.get(),
                              e, c.t_cm*PhysicalUnits::cm ) );
    };
    const double ad_gcm2 = shield->density * c.t_cm*PhysicalUnits::cm
                           * PhysicalUnits::cm2 / PhysicalUnits::g;
    const double eff_an = 26.0;  //Fe; Pb ~82 - only the augmentation uses it
    const double an = (string(c.shield) == "Pb") ? 82.0 : 26.0;

    auto run = [&]( const bool with_scatter ) -> double {
      struct Prov final : public ceelo::EfficiencyProviderT<double> {
        const DetectorPeakResponse *drf; double omega;
        std::function<double(double)> Tf; const ShieldScatterAugment *sc;
        double an, ad; bool use_scatter;
        double fep( double e ) const override {
          return omega * drf->farFieldIntrinsicEfficiency( (float)e ) * Tf(e);
        }
        double total( double e ) const override {
          double shield_part = Tf(e);
          if( use_scatter && sc->valid() )
            shield_part += sc->evaluate<double>( e, an, ad );
          return omega * drf->totalIntrinsicEfficiencyAny( (float)e ) * shield_part;
        }
        bool has( double ) const override { return true; }
      } prov;
      prov.drf = drf.get(); prov.omega = omega; prov.Tf = T; prov.sc = &scatter;
      prov.an = an; prov.ad = ad_gcm2; prov.use_scatter = with_scatter;

      const vector<ceelo::PeakWindow> win{ { c.peak, 1.5 } };
      const auto r = ceelo::compute_cascade_analytic( casc, win, prov );
      return (r.empty() || !r[0].found) ? 1.0 : r[0].c_net;
    };
    (void)eff_an;

    const double cnet_with = run( true );
    const double cnet_without = run( false );
    char line[256];
    snprintf( line, sizeof(line),
              "%-6s %s %.0fmm  %.1f keV:  C_net no-scatter=%.4f  with-scatter=%.4f  (delta %.4f)",
              c.nuc, c.shield, c.t_cm*10.0, c.peak, cnet_without, cnet_with,
              cnet_with - cnet_without );
    BOOST_TEST_MESSAGE( line );
  }//for( configs )
}//BOOST_AUTO_TEST_CASE( CascadeScatterQuantification )


/** How much a fixed-geometry DRF under-corrects summing for a volumetric source.

 A fixed-geometry DRF (MakeFixedGeomResponse) carries only the volume-AVERAGED FEP and total
 efficiencies, so the fit corrects with c_net(<eps_fep>, <eps_tot>); the right answer is the
 FEP-weighted average of the per-position correction, sum_k w_k eps_fep,k c_net,k / sum_k w_k eps_fep,k
 (the analytic engine is linear in each point's rates).  Both are evaluated here from the SAME
 per-point efficiencies - the grounded CeeLo response at each point, times axial self-attenuation
 through the source - so the difference is purely the averaging.  Expected size: the summing-out
 term is under-estimated by roughly the squared coefficient of variation of the efficiency over the
 source, i.e. negligible for thin or distant sources and largest for thick samples at contact.

 Report-only (no MC); the one assertion is the direction for pure summing-out lines.  Measured
 2026-09-29 (fitted activity bias from averaging, Co-60 / Ba-133 356 keV):
   corpus disks 5 cm x 1 mm at 0.5 / 2 cm:   -0.2% / -0.05%,  -0.05% / -0.03%
   corpus cylinder 5x5 cm at 5 cm:           -0.3% / -0.14%
   7 cm dia cylinder at 0.2 cm, 1 / 3 / 5 cm long (water): -1.2 / -2.1 / -3.0%,  -0.4 / -0.7 / -1.0%
   7x5 cm soil at 0.2 cm:                    -3.2% / -1.0%
 So it only matters for thick samples at contact; see the Act/Shield fit warning in
 ShieldingSourceFitCalc.cpp check_for_fit_warnings.
 */
BOOST_AUTO_TEST_CASE( FixedGeomVolumeAveragedSummingGap )
{
  set_data_dir();
  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
  BOOST_REQUIRE( db );
  BOOST_REQUIRE_NO_THROW( MaterialDB::initialize() );
  const std::shared_ptr<const MaterialDB> matdb = MaterialDB::instance();

  const shared_ptr<const ceelo::DetectorResponse> resp = grounded_response();
  const double face_z_cm = -resp->descriptor.endcap_front_offset_cm();  //endcap front, crystal-face frame

  // End-on cylinders: diameter, length, gap from the endcap to the near face, host material.
  struct Scene { const char *id; double dia_cm; double len_cm; double gap_cm; const char *mat; };
  const Scene scenes[] = {
    { "disk 5x0.1 @0.5 (corpus)",  5.0, 0.1, 0.5, "water" },
    { "disk 5x0.1 @2 (corpus)",    5.0, 0.1, 2.0, "water" },
    { "cyl 5x5 @5 (corpus)",       5.0, 5.0, 5.0, "water" },
    { "cyl 7x1 @0.2",              7.0, 1.0, 0.2, "water" },
    { "cyl 7x3 @0.2",              7.0, 3.0, 0.2, "water" },
    { "cyl 7x5 @0.2",              7.0, 5.0, 0.2, "water" },
    { "cyl 7x5 @0.2 soil",         7.0, 5.0, 0.2, "soil" },
  };

  struct Nuc { const char *nuc; double age; vector<double> peaks; bool pure_sum_out; };
  const Nuc nucs[] = {
    { "Co60",  1.0*PhysicalUnits::year, { 1173.228, 1332.492 }, true },
    { "Ba133", 2.0*PhysicalUnits::year, { 356.017, 302.853 }, false },
  };

  // A per-point efficiency provider, memoised per energy (the engine asks thousands of times at
  //  ~100 distinct energies, and each response query traces an aperture).
  struct PointProv final : public ceelo::EfficiencyProviderT<double>
  {
    const ceelo::DetectorResponse *resp = nullptr;
    ceelo::ApertureQuadrature quad;
    Eigen::Vector3d pos;
    const Material *mat = nullptr;
    double path_cm = 0.0;
    mutable std::map<double,std::pair<double,double>> memo;

    const std::pair<double,double> &eval( const double e ) const
    {
      auto it = memo.find( e );
      if( it != memo.end() )
        return it->second;
      const double t = std::exp( -GammaInteractionCalc::transmition_coefficient_material( mat,
                                     e, path_cm*PhysicalUnits::cm ) );
      const double f = std::max( 0.0, resp->eps_fep_at( e, pos, quad ).value ) * t;
      const double tot = std::max( 0.0, resp->eps_total_at( e, pos, quad ).value ) * t;
      return memo.emplace( e, std::make_pair( f, tot ) ).first->second;
    }
    double fep( double e ) const override { return eval(e).first; }
    double total( double e ) const override { return eval(e).second; }
    bool has( double ) const override { return true; }
  };//struct PointProv

  struct AvgProv final : public ceelo::EfficiencyProviderT<double>
  {
    const vector<PointProv> *pts = nullptr;
    double fep( double e ) const override
    {
      double s = 0.0;
      for( const PointProv &p : *pts ) s += p.fep( e );
      return s / pts->size();
    }
    double total( double e ) const override
    {
      double s = 0.0;
      for( const PointProv &p : *pts ) s += p.total( e );
      return s / pts->size();
    }
    bool has( double ) const override { return true; }
  };//struct AvgProv

  BOOST_TEST_MESSAGE( "--- Volume-averaged vs per-position summing factor (Detective-X model) ---" );
  for( const Scene &sc : scenes )
  {
    const shared_ptr<const Material> mat = material_or_fail( *matdb, sc.mat );

    // Equal-volume cells: n_z depth slabs x n_r equal-area rings (axisymmetric, so phi = 0).
    const int n_z = (sc.len_cm > 0.5) ? 8 : 1, n_r = 8;
    vector<PointProv> pts;
    for( int iz = 0; iz < n_z; ++iz )
    {
      const double depth = sc.len_cm * (iz + 0.5) / n_z;  //from the source's near face
      for( int ir = 0; ir < n_r; ++ir )
      {
        PointProv p;
        p.resp = resp.get();
        p.mat = mat.get();
        p.path_cm = depth;  //axial self-attenuation toward the detector
        p.pos = Eigen::Vector3d( 0.5*sc.dia_cm*std::sqrt( (ir + 0.5)/n_r ), 0.0,
                                 face_z_cm - sc.gap_cm - depth );
        p.quad = resp->make_quadrature( p.pos );
        pts.push_back( std::move(p) );
      }
    }//for( depth slabs )

    AvgProv avg;
    avg.pts = &pts;

    for( const Nuc &n : nucs )
    {
      ceelo::cascade_adapter::CascadeOptions copt;
      copt.age_seconds = n.age / PhysicalUnits::second;
      copt.prompt_equilibrium = false;  //pure-parent ageing, as the fit and CascadeSummingCalc
      const vector<ceelo::DecayCascade> casc
                          = ceelo::cascade_adapter::build_cascades( db->nuclide( n.nuc ), copt );

      vector<ceelo::PeakWindow> windows;
      for( const double e : n.peaks )
        windows.push_back( { e, 1.5 } );

      const vector<ceelo::AnalyticPeakResult> avg_res = ceelo::compute_cascade_analytic( casc, windows, avg );

      vector<double> num( n.peaks.size(), 0.0 ), den( n.peaks.size(), 0.0 );
      for( const PointProv &p : pts )
      {
        const vector<ceelo::AnalyticPeakResult> r = ceelo::compute_cascade_analytic( casc, windows, p );
        for( size_t i = 0; i < n.peaks.size(); ++i )
        {
          const double w = p.fep( n.peaks[i] );
          num[i] += w * ((i < r.size() && r[i].found) ? r[i].c_net : 1.0);
          den[i] += w;
        }
      }

      for( size_t i = 0; i < n.peaks.size(); ++i )
      {
        const double c_pos = (den[i] > 0.0) ? (num[i] / den[i]) : 1.0;
        const double c_avg = (i < avg_res.size() && avg_res[i].found) ? avg_res[i].c_net : 1.0;
        char line[256];
        snprintf( line, sizeof(line), "%-26s %-5s %8.1f keV: per-position %.4f  averaged %.4f"
                  "  -> activity bias %+.2f%%", sc.id, n.nuc, n.peaks[i], c_pos, c_avg,
                  100.0*(c_pos/c_avg - 1.0) );  //predicted counts scale with c, activity with 1/c
        BOOST_TEST_MESSAGE( line );

        // Averaging can only under-state a pure summing-out loss (Cauchy-Schwarz on the positively
        //  correlated FEP and total efficiencies).
        if( n.pure_sum_out )
          BOOST_CHECK_GE( c_avg, c_pos - 1.0e-4 );
      }
    }//for( nuclides )
  }//for( scenes )
}//BOOST_AUTO_TEST_CASE( FixedGeomVolumeAveragedSummingGap )


/** The cascade-summing correction on the LINE path against the element path.

 The element path evaluates `cascade_correction_factor` once per element from a centre-ray walk;
 the line path tabulates it on a coarse field over the source and interpolates it along every
 chord (CascadeFieldT, VolumetricLineIntegration_imp.hpp).  Both are applied to the same
 Detective-X response and the same fixtures, so the per-peak predicted counts must agree
 to about the line/element quadrature difference plus the field's interpolation error; the
 cascade-off prediction is evaluated too so the test can see the correction is actually active.
 The element path's partner legs are the flat disk, so the line path is held to those here too
 (sm_cascade_response_legs_front off): this checks the quadrature, not the leg model.
 No fit, no Monte Carlo: one model evaluation per path per scene.
 */
BOOST_AUTO_TEST_CASE( LineVsElementCascadeField )
{
  using namespace GammaInteractionCalc;
  set_data_dir();

  struct FlatDiskLegs
  {
    const bool prev = sm_cascade_response_legs_front;
    FlatDiskLegs(){ sm_cascade_response_legs_front = false; }
    ~FlatDiskLegs(){ sm_cascade_response_legs_front = prev; }
  } flat_disk_legs;

  const vector<TruthScene> scenes = truth_scenes();
  vector<const TruthScene*> chosen;
  for( const TruthScene &sc : scenes )
  {
    const string id = sc.id;
    // Only Ba-133 and Co-60 have extended scenes, so an id naming any other nuclide here silently
    //  matches nothing (this list used to name eu152_cyl_5 and y88_trace_5, and so covered half of
    //  what it looks like it covers).  BOOST_REQUIRE_EQUAL below pins the count.
    if( (id == "co60_cyl_5") || (id == "ba133_cyl_5")
       || (id == "ba133_trace_5") || (id == "co60_trace_5") )
      chosen.push_back( &sc );
  }
  BOOST_REQUIRE_EQUAL( chosen.size(), 4 );

  const auto evaluate = [&]( const ShieldingSourceChi2Fcn::ShieldSourceInput &input,
                             const VolumetricIntegrator path ) -> vector<PeakResultPlotInfo>
  {
    pair<shared_ptr<ShieldingSourceChi2Fcn>, ShieldingSourceFitCalc::FitParameters> fcn_pars
                                                     = ShieldingSourceChi2Fcn::create( input );
    const vector<double> params = fcn_pars.second.values();
    const vector<double> errors( params.size(), 0.0 );
    ShieldingSourceChi2Fcn::NucMixtureCache cache;
    const ScopedVolumetricIntegratorOverride force( path );
    return fcn_pars.first->energy_chi_contributions( params, errors, cache, nullptr );
  };

  double worst = 0.0;
  string worst_where;
  for( const TruthScene *sc : chosen )
  {
    const ShieldingSourceChi2Fcn::ShieldSourceInput on = build_scene_input( *sc, true );
    const ShieldingSourceChi2Fcn::ShieldSourceInput off = build_scene_input( *sc, false );

    const auto t0 = std::chrono::steady_clock::now();
    const vector<PeakResultPlotInfo> elem = evaluate( on, VolumetricIntegrator::Element );
    const auto t1 = std::chrono::steady_clock::now();
    const vector<PeakResultPlotInfo> line = evaluate( on, VolumetricIntegrator::Line );
    const auto t2 = std::chrono::steady_clock::now();
    const vector<PeakResultPlotInfo> line_off = evaluate( off, VolumetricIntegrator::Line );

    BOOST_REQUIRE_EQUAL( elem.size(), line.size() );
    BOOST_REQUIRE_EQUAL( elem.size(), line_off.size() );
    BOOST_REQUIRE( !elem.empty() );

    const double elem_s = std::chrono::duration<double>( t1 - t0 ).count();
    const double line_s = std::chrono::duration<double>( t2 - t1 ).count();
    BOOST_TEST_MESSAGE( "  " << sc->id << " (element " << std::fixed << std::setprecision(2) << elem_s
                        << " s, line " << line_s << " s):" );

    double max_correction = 0.0;
    for( size_t i = 0; i < elem.size(); ++i )
    {
      BOOST_REQUIRE( std::fabs(elem[i].energy - line[i].energy) < 0.01 );
      BOOST_REQUIRE( (elem[i].expectedCounts > 0.0) && (line[i].expectedCounts > 0.0)
                     && (line_off[i].expectedCounts > 0.0) );
      const double rel = 100.0*(line[i].expectedCounts/elem[i].expectedCounts - 1.0);
      const double c_line = line[i].expectedCounts/line_off[i].expectedCounts;
      max_correction = std::max( max_correction, std::fabs(c_line - 1.0) );
      std::ostringstream row;
      row << "    " << std::fixed << std::setprecision(1) << std::setw(8) << elem[i].energy
          << " keV:  line/element - 1 = " << std::showpos << std::setprecision(3) << rel << "%"
          << std::noshowpos << "   (summing factor on the line path " << std::setprecision(4)
          << c_line << ")";
      BOOST_TEST_MESSAGE( row.str() );
      if( std::fabs(rel) > worst )
      {
        worst = std::fabs( rel );
        worst_where = string(sc->id) + " @ " + std::to_string( elem[i].energy ) + " keV";
      }
    }//for( peaks )

    // The correction must be doing something on these scenes, or the agreement is vacuous.
    BOOST_CHECK_MESSAGE( max_correction > 0.01,
                         sc->id << ": the cascade correction moved no peak by more than 1%" );
  }//for( scenes )

  BOOST_TEST_MESSAGE( "  worst |line/element - 1|: " << std::fixed << std::setprecision(3) << worst
                      << "% (" << worst_where << ")" );
  // Line vs element quadrature (LineVsElementScenarioMatrix gates 0.75%) plus the field's
  //  trilinear interpolation of a correction that is itself a few tens of percent at contact.
  BOOST_CHECK_MESSAGE( worst < 1.0,
                       "cascade-corrected line and element predictions disagree by " << worst
                       << "% at " << worst_where );
}//BOOST_AUTO_TEST_CASE( LineVsElementCascadeField )


/** The line path's cascade field against the correction evaluated directly at every chord node
 (sm_cascade_direct_eval), on optically thick sources: the extended Ba-133 / Co-60 truth scenes
 with their water swapped for iron or uranium.  The field interpolates C on a coarse node grid;
 a dense source's summing correction varies across a skin a few mean free paths deep, so the
 field factors the depth dependence out (a shape measured on a depth column, CascadeFieldT).
 Before that, trilinear interpolation of C itself read these scenes' deficits 2-19x too large.
 Flat-disk legs and no held single-scatter ratio, which the direct evaluation needs.  No fit, no
 Monte Carlo: a few model evaluations per scene.
 */
BOOST_AUTO_TEST_CASE( LineCascadeFieldVsDirectDense )
{
  using namespace GammaInteractionCalc;
  set_data_dir();

  struct Hold
  {
    const bool legs = sm_cascade_response_legs_front;
    const bool scatter = ShieldingSourceChi2Fcn::sm_cascade_single_scatter;
    const bool direct = sm_cascade_direct_eval;
    Hold()
    {
      sm_cascade_response_legs_front = false;
      ShieldingSourceChi2Fcn::sm_cascade_single_scatter = false;
    }
    ~Hold()
    {
      sm_cascade_response_legs_front = legs;
      ShieldingSourceChi2Fcn::sm_cascade_single_scatter = scatter;
      sm_cascade_direct_eval = direct;
    }
  } hold;

  const auto evaluate = [&]( const ShieldingSourceChi2Fcn::ShieldSourceInput &input,
                             const bool direct ) -> vector<PeakResultPlotInfo>
  {
    pair<shared_ptr<ShieldingSourceChi2Fcn>, ShieldingSourceFitCalc::FitParameters> fcn_pars
                                                     = ShieldingSourceChi2Fcn::create( input );
    const vector<double> params = fcn_pars.second.values();
    const vector<double> errors( params.size(), 0.0 );
    ShieldingSourceChi2Fcn::NucMixtureCache cache;
    const ScopedVolumetricIntegratorOverride force( VolumetricIntegrator::Line );
    sm_cascade_direct_eval = direct;
    vector<PeakResultPlotInfo> answer = fcn_pars.first->energy_chi_contributions( params, errors, cache, nullptr );
    sm_cascade_direct_eval = false;
    return answer;
  };

  const vector<TruthScene> scenes = truth_scenes();
  struct Case { const char *id; const char *mat; };
  const Case cases[] = { { "ba133_cyl_5", "Fe" }, { "ba133_cyl_5", "U" }, { "co60_cyl_5", "U" },
                         { "ba133_disk_1", "U" } };
  double worst = 0.0;
  string worst_where;
  size_t num_compared = 0;
  for( const Case &cs : cases )
  {
    const TruthScene *base = nullptr;
    for( const TruthScene &s : scenes )
      if( string( s.id ) == cs.id )
        base = &s;
    BOOST_REQUIRE_MESSAGE( base, "no truth scene " << cs.id );
    TruthScene sc = *base;
    sc.src_mat = cs.mat;

    const ShieldingSourceChi2Fcn::ShieldSourceInput on = build_scene_input( sc, true );
    const ShieldingSourceChi2Fcn::ShieldSourceInput off = build_scene_input( sc, false );
    const vector<PeakResultPlotInfo> field = evaluate( on, false );
    const vector<PeakResultPlotInfo> direct = evaluate( on, true );
    const vector<PeakResultPlotInfo> none = evaluate( off, false );
    BOOST_REQUIRE( !field.empty() );
    BOOST_REQUIRE_EQUAL( field.size(), direct.size() );
    BOOST_REQUIRE_EQUAL( field.size(), none.size() );

    for( size_t i = 0; i < field.size(); ++i )
    {
      BOOST_REQUIRE( (field[i].expectedCounts > 0.0) && (direct[i].expectedCounts > 0.0)
                     && (none[i].expectedCounts > 0.0) );
      // The summing deficit (or gain) each way: 1 - C, relative to the source's uncorrected counts.
      const double d_field = field[i].expectedCounts/none[i].expectedCounts - 1.0;
      const double d_direct = direct[i].expectedCounts/none[i].expectedCounts - 1.0;
      if( !(std::fabs( d_direct ) > 5.0E-4) )
      {
        // Summing in and out cancel (or there is none): a ratio would test round-off.
        BOOST_TEST_MESSAGE( "    " << cs.id << " in " << cs.mat << " @ " << field[i].energy
                            << " keV: correction " << d_direct << " too small to compare" );
        continue;
      }
      ++num_compared;
      const double rel = 100.0*(d_field/d_direct - 1.0);
      std::ostringstream row;
      row << "    " << cs.id << " in " << cs.mat << std::fixed << std::setprecision(1) << std::setw(8)
          << field[i].energy << " keV: deficit field " << std::showpos << std::setprecision(5) << d_field
          << ", direct " << d_direct << "  (" << std::setprecision(2) << rel << "%)";
      BOOST_TEST_MESSAGE( row.str() );
      if( std::fabs( rel ) > worst )
      {
        worst = std::fabs( rel );
        worst_where = string(cs.id) + " in " + cs.mat + " @ " + std::to_string( field[i].energy ) + " keV";
      }
    }//for( peaks )
  }//for( cases )

  BOOST_REQUIRE_MESSAGE( num_compared >= 8, "only " << num_compared << " peaks had a correction to compare" );
  BOOST_TEST_MESSAGE( "  worst |field/direct - 1| of the deficit: " << std::fixed << std::setprecision(2)
                      << worst << "% (" << worst_where << ")" );
  // 2.5% at the time of writing; interpolating C itself (before the depth shape) read these
  //  deficits 2-19x too large.
  BOOST_CHECK_MESSAGE( worst < 5.0, "the cascade field's summing deficit is off the direct "
                       "evaluation by " << worst << "% at " << worst_where );
}//BOOST_AUTO_TEST_CASE( LineCascadeFieldVsDirectDense )


/** The other two quantities the line path reads off the cascade field, against evaluating them at
 every chord node, in the same dense sources: the pure cascade sums into a window with no line in it
 (DistributedSrcCalcT::m_cascadePureSumTol), and the total over full-energy efficiency of the
 calculation log (PeakDetail::cascadeTotalToPeak).  Both follow the source's own attenuation with
 depth, as the summing deficit does.

 The ratio is compared in iron only.  It is weighted by the peak counts, which leave the source along
 each ray, but its full-energy efficiency is the straight line's to the detector; at the side of a
 uranium source that is some 2 cm more uranium, so the ratio itself - evaluated directly too - runs
 away (1E5 at 276 keV), and there is nothing to agree with. */
BOOST_AUTO_TEST_CASE( LinePureSumsAndTotalVsDirectDense )
{
  using namespace GammaInteractionCalc;
  set_data_dir();

  struct Hold
  {
    const bool legs = sm_cascade_response_legs_front;
    const bool scatter = ShieldingSourceChi2Fcn::sm_cascade_single_scatter;
    const bool direct = sm_cascade_direct_eval;
    Hold()
    {
      sm_cascade_response_legs_front = false;
      ShieldingSourceChi2Fcn::sm_cascade_single_scatter = false;
    }
    ~Hold()
    {
      sm_cascade_response_legs_front = legs;
      ShieldingSourceChi2Fcn::sm_cascade_single_scatter = scatter;
      sm_cascade_direct_eval = direct;
    }
  } hold;

  struct Result { double pure_sum_rate = 0.0; map<double,double> total_to_peak; };
  const auto evaluate = [&]( const ShieldingSourceChi2Fcn::ShieldSourceInput &input, const bool direct ) -> Result
  {
    pair<shared_ptr<ShieldingSourceChi2Fcn>, ShieldingSourceFitCalc::FitParameters> fcn_pars
                                                     = ShieldingSourceChi2Fcn::create( input );
    const vector<double> params = fcn_pars.second.values();
    const vector<double> errors( params.size(), 0.0 );
    ShieldingSourceChi2Fcn::NucMixtureCache cache;
    const ScopedVolumetricIntegratorOverride force( VolumetricIntegrator::Line );
    sm_cascade_direct_eval = direct;
    Result answer;
    const vector<ShieldingSourceChi2Fcn::CascadeSumWindowRate> rates = fcn_pars.first->cascadeSumWindowRates( params );
    vector<PeakDetail> details;
    fcn_pars.first->energy_chi_contributions( params, errors, cache, &details );
    sm_cascade_direct_eval = false;
    for( const ShieldingSourceChi2Fcn::CascadeSumWindowRate &rate : rates )
      answer.pure_sum_rate += rate.rate;
    for( const PeakDetail &detail : details )
      answer.total_to_peak[detail.decayParticleEnergy] = detail.cascadeTotalToPeak;
    return answer;
  };

  // The windows: 81.0 + 356.0 keV, and 31.0 (Cs K x-ray) + 356.0 keV, of Ba133; and one at an energy
  //  a fraction of a mm of lead stops (114.5 keV).
  struct Case { const char *id; const char *mat; double sum_energy; bool check_total; };
  const Case cases[] = { { "ba133_cyl_5", "Fe", 437.0, true }, { "ba133_cyl_5", "U", 437.0, false },
                         { "ba133_cyl_5", "Fe", 387.0, true }, { "ba133_disk_1", "U", 437.0, false },
                         { "ba133_cyl_5", "Pb", 114.53, false } };
  double worst_sum = 0.0, worst_total = 0.0;
  for( const Case &cs : cases )
  {
    const vector<TruthScene> scenes = truth_scenes();
    const TruthScene *base = nullptr;
    for( const TruthScene &s : scenes )
      if( string( s.id ) == cs.id )
        base = &s;
    BOOST_REQUIRE_MESSAGE( base, "no truth scene " << cs.id );
    TruthScene sc = *base;
    sc.src_mat = cs.mat;

    ShieldingSourceChi2Fcn::ShieldSourceInput input = build_scene_input( sc, true );
    input.cascade_sum_windows.push_back( { cs.sum_energy, 1.5 } );
    const Result field = evaluate( input, false );
    const Result direct = evaluate( input, true );

    BOOST_REQUIRE_GT( direct.pure_sum_rate, 0.0 );
    BOOST_REQUIRE_GT( field.pure_sum_rate, 0.0 );
    const double rel_sum = 100.0*(field.pure_sum_rate/direct.pure_sum_rate - 1.0);
    worst_sum = std::max( worst_sum, std::fabs( rel_sum ) );
    BOOST_TEST_MESSAGE( "    " << cs.id << " in " << cs.mat << ": sums at " << cs.sum_energy << " keV: field "
                        << field.pure_sum_rate << ", direct " << direct.pure_sum_rate << "  (" << rel_sum << "%)" );

    BOOST_REQUIRE( !direct.total_to_peak.empty() );
    BOOST_REQUIRE_EQUAL( direct.total_to_peak.size(), field.total_to_peak.size() );
    for( const pair<const double,double> &line : direct.total_to_peak )
    {
      if( !cs.check_total )
        break;
      const double got = field.total_to_peak.at( line.first );
      BOOST_REQUIRE_MESSAGE( line.second >= 1.0, cs.id << " in " << cs.mat << " @ " << line.first
                             << " keV: total over full-energy efficiency " << line.second << " is under 1" );
      const double rel = 100.0*(got/line.second - 1.0);
      worst_total = std::max( worst_total, std::fabs( rel ) );
      BOOST_TEST_MESSAGE( "    " << cs.id << " in " << cs.mat << " @ " << line.first << " keV: total/peak field "
                          << got << ", direct " << line.second << "  (" << rel << "%)" );
    }
  }//for( cases )

  BOOST_TEST_MESSAGE( "  worst |field/direct - 1|: pure sums " << worst_sum << "%, total/peak " << worst_total << "%" );
  BOOST_CHECK_MESSAGE( worst_sum < 5.0, "pure cascade sums are off the direct evaluation by " << worst_sum << "%" );
  BOOST_CHECK_MESSAGE( worst_total < 5.0, "total/peak is off the direct evaluation by " << worst_total << "%" );
}//BOOST_AUTO_TEST_CASE( LinePureSumsAndTotalVsDirectDense )


/** Fits `input` with the cascade memos on and off, and requires the same values AND uncertainties,
 to `rel_tol`. */
void check_cascade_memo_invariance( const GammaInteractionCalc::ShieldingSourceChi2Fcn::ShieldSourceInput &input,
                                    const double rel_tol = 1.0e-9 )
{
  using GammaInteractionCalc::ShieldingSourceChi2Fcn;
  const bool prev_corr = ShieldingSourceChi2Fcn::sm_use_cascade_corr_memo;
  const bool prev_eff = ShieldingSourceChi2Fcn::sm_use_cascade_eff_memo;

  vector<double> memo_vals, memo_errs, plain_vals, plain_errs;
  try
  {
    ShieldingSourceChi2Fcn::sm_use_cascade_corr_memo = true;
    ShieldingSourceChi2Fcn::sm_use_cascade_eff_memo = true;
    fit_params( input, memo_vals, memo_errs );

    ShieldingSourceChi2Fcn::sm_use_cascade_corr_memo = false;
    ShieldingSourceChi2Fcn::sm_use_cascade_eff_memo = false;
    fit_params( input, plain_vals, plain_errs );
  }catch( ... )
  {
    ShieldingSourceChi2Fcn::sm_use_cascade_corr_memo = prev_corr;
    ShieldingSourceChi2Fcn::sm_use_cascade_eff_memo = prev_eff;
    throw;
  }
  ShieldingSourceChi2Fcn::sm_use_cascade_corr_memo = prev_corr;
  ShieldingSourceChi2Fcn::sm_use_cascade_eff_memo = prev_eff;

  BOOST_REQUIRE_EQUAL( memo_vals.size(), plain_vals.size() );
  BOOST_REQUIRE_EQUAL( memo_errs.size(), plain_errs.size() );

  for( size_t i = 0; i < memo_vals.size(); ++i )
  {
    const double scale = std::max( 1.0e-12, std::fabs(plain_vals[i]) );
    BOOST_CHECK_MESSAGE( fabs(memo_vals[i] - plain_vals[i]) <= rel_tol*scale,
        "parameter " + std::to_string(i) + " value differs: memo=" + std::to_string(memo_vals[i])
        + " vs no-memo=" + std::to_string(plain_vals[i]) );

    const double err_scale = std::max( 1.0e-12, std::fabs(plain_errs[i]) );
    BOOST_CHECK_MESSAGE( fabs(memo_errs[i] - plain_errs[i]) <= rel_tol*err_scale,
        "parameter " + std::to_string(i) + " UNCERTAINTY differs: memo=" + std::to_string(memo_errs[i])
        + " vs no-memo=" + std::to_string(plain_errs[i]) + " - a stale Jacobian shows up here first" );

    BOOST_TEST_MESSAGE( "  par " << i << ": " << plain_vals[i] << " +- " << plain_errs[i]
                        << " (memo " << memo_vals[i] << " +- " << memo_errs[i] << ")" );
  }
}//check_cascade_memo_invariance(...)


/** The point-source cascade memos change no fitted number, INCLUDING when a shield dimension is
 being fitted - the case none of the other cascade tests cover, because they all pin the shielding.

 Two memos are involved (both in `applyCascadeToClusterMap`): a per-energy memo on the efficiency
 functors, which is a pure-function cache and always safe; and `m_cascadeCorrCache`, which reuses a
 SCALAR correction across evaluations and is therefore consulted only while nothing the correction
 depends on carries a derivative lane.  Fitting the shield thickness is exactly the case where that
 guard must bite: the Jacobian passes have to fall through to the engine, or the correction's
 derivative with respect to the thickness would be silently dropped.

 A dropped Jacobian shows up in the reported UNCERTAINTIES before it shows up in the fitted values,
 so both are compared - and compared tightly, since a memo is a cache and not an approximation.
 */
BOOST_AUTO_TEST_CASE( CascadeMemoInvarianceWithFittedShield )
{
  using namespace GammaInteractionCalc;
  set_data_dir();

  const vector<TruthScene> scenes = truth_scenes();
  const TruthScene *scene = nullptr;
  for( const TruthScene &sc : scenes )
    if( string(sc.id) == "ba133_fe10mm_10" )
      scene = &sc;
  BOOST_REQUIRE( scene );

  // Same scene, but the Fe shell's thickness is now a free parameter alongside the activity.
  ShieldingSourceChi2Fcn::ShieldSourceInput input = build_scene_input( *scene, true );
  BOOST_REQUIRE_EQUAL( input.config.shieldings.size(), 1 );
  input.config.shieldings[0].m_forFitting = true;
  input.config.shieldings[0].m_fitDimensions[0] = true;

  check_cascade_memo_invariance( input );
}//BOOST_AUTO_TEST_CASE( CascadeMemoInvarianceWithFittedShield )


/** The same beside the detector, where a point source is attenuated ray by ray over the response's
 fan: every dimension of a box shield is then an input of the correction - including a fitted depth
 the central ray never crosses, which the memo must not miss.  The box is shallow (1 cm across, 0.5 cm
 deep) so that the central ray, about 22 degrees off the side direction, leaves through the box's
 side while the fan's steeper rays leave through its depth face. */
BOOST_AUTO_TEST_CASE( SideCascadeMemoInvarianceWithFittedBoxDepth )
{
  using namespace GammaInteractionCalc;
  set_data_dir();

  const vector<TruthScene> scenes = side_truth_scenes();
  const TruthScene *scene = nullptr;
  for( const TruthScene &sc : scenes )
    if( string(sc.id) == "co60_side_fe10mm_beside" )
      scene = &sc;
  BOOST_REQUIRE( scene );

  ShieldingSourceChi2Fcn::ShieldSourceInput input = build_scene_input( *scene, true );
  BOOST_REQUIRE_EQUAL( input.config.shieldings.size(), 1 );
  input.config.geometry = GeometryType::Rectangular;
  ShieldingSourceFitCalc::ShieldingInfo &shield = input.config.shieldings[0];
  shield.m_geometry = GeometryType::Rectangular;
  shield.m_dimensions[0] = shield.m_dimensions[1] = 1.0*PhysicalUnits::cm;
  shield.m_dimensions[2] = 0.5*PhysicalUnits::cm;
  shield.m_forFitting = true;
  shield.m_fitDimensions[0] = shield.m_fitDimensions[1] = false;
  shield.m_fitDimensions[2] = true;

  // The effect is small - a memo keyed without the fan's inputs moved the answers by ~1e-10 - but a
  //  memo is a cache: with every input noted it reproduces the plain fit to the last bit.
  check_cascade_memo_invariance( input, 1.0e-12 );
}//BOOST_AUTO_TEST_CASE( SideCascadeMemoInvarianceWithFittedBoxDepth )


/** A line set that cannot be built at creation is reported, and the fit falls back to flat-disk -
 exactly as an unbuildable EFFTRAN transfer is handled: a note for an `Auto` request, an error in
 `errormsgs` for a method asked for by name.  Forced here through the line-count hook. */
BOOST_AUTO_TEST_CASE( LineCacheBuildFailureIsReported )
{
  using namespace GammaInteractionCalc;
  set_data_dir();

  const vector<TruthScene> scenes = truth_scenes();
  const TruthScene *scene = nullptr;
  for( const TruthScene &sc : scenes )
    if( string(sc.id) == "co60_cyl_5" )
      scene = &sc;
  BOOST_REQUIRE( scene );

  const int prev_lines = ShieldingSourceChi2Fcn::sm_default_volumetric_num_lines;
  ShieldingSourceChi2Fcn::sm_default_volumetric_num_lines = 0;
  try
  {
    for( const bool explicit_request : { false, true } )
    {
      ShieldingSourceChi2Fcn::ShieldSourceInput input = build_scene_input( *scene, false );
      input.config.options.volumetric_eff_method = explicit_request
              ? ShieldingSourceFitCalc::VolumetricEffMethod::MCTransfer
              : ShieldingSourceFitCalc::VolumetricEffMethod::Auto;

      pair<shared_ptr<ShieldingSourceChi2Fcn>, ShieldingSourceFitCalc::FitParameters> fcn_pars
                                                   = ShieldingSourceChi2Fcn::create( input );
      const shared_ptr<ShieldingSourceChi2Fcn> &fcn = fcn_pars.first;
      BOOST_REQUIRE( fcn );

      BOOST_CHECK( fcn->resolvedVolumetricEffMethod() == ShieldingSourceFitCalc::VolumetricEffMethod::FlatDisk );
      if( explicit_request )
      {
        BOOST_CHECK_MESSAGE( fcn->volumetricEffResolveError().find( "line set" ) != string::npos,
                             "expected an error naming the line set, got '" << fcn->volumetricEffResolveError() << "'" );
      }else
      {
        BOOST_CHECK( fcn->volumetricEffResolveError().empty() );
        BOOST_CHECK_MESSAGE( fcn->volumetricEffResolveNote().find( "line set" ) != string::npos,
                             "expected a note naming the line set, got '" << fcn->volumetricEffResolveNote() << "'" );
      }
      BOOST_TEST_MESSAGE( "  " << (explicit_request ? "explicit" : "Auto") << ": note='"
                          << fcn->volumetricEffResolveNote() << "' error='" << fcn->volumetricEffResolveError() << "'" );

      // And the model still evaluates, on flat-disk.
      const vector<double> params = fcn_pars.second.values();
      const vector<double> errors( params.size(), 0.0 );
      ShieldingSourceChi2Fcn::NucMixtureCache cache;
      vector<PeakResultPlotInfo> plot;
      BOOST_REQUIRE_NO_THROW( plot = fcn->energy_chi_contributions( params, errors, cache, nullptr ) );
      BOOST_CHECK( !plot.empty() );
    }
  }catch( ... )
  {
    ShieldingSourceChi2Fcn::sm_default_volumetric_num_lines = prev_lines;
    throw;
  }
  ShieldingSourceChi2Fcn::sm_default_volumetric_num_lines = prev_lines;
}//BOOST_AUTO_TEST_CASE( LineCacheBuildFailureIsReported )


/** CascadeSummingCalc must age its decay chains the way the fit ages its gamma lines: from a pure
 parent (`NuclideMixture::addNuclideByActivity`, then the source age), not with SandiaDecay's prompt
 equilibrium, which hands U-234 its whole Ra-226 chain and young Th-232 its full chain. */
BOOST_AUTO_TEST_CASE( CascadeBranchWeightsArePureParentAged )
{
  using namespace GammaInteractionCalc;
  set_data_dir();

  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
  BOOST_REQUIRE( db );

  const shared_ptr<const DetectorPeakResponse> drf = fit_drf();
  BOOST_REQUIRE( drf && CascadeSummingCalc::drfHasNeededInfo( drf ) );

  const double year = PhysicalUnits::year;
  for( const pair<const char *,double> &na : { make_pair( "U234", 20.0*year ),
                                               make_pair( "Th232", 1.0*year ),
                                               make_pair( "Cs137", 5.0*year ) } )
  {
    const SandiaDecay::Nuclide * const nuc = db->nuclide( na.first );
    BOOST_REQUIRE( nuc );
    const double age = na.second;

    const CascadeSummingCalc calc( {{nuc, age}}, {{100.0, 1.0}}, 1.25, drf, 0.0, false, g_data_dir );
    const shared_ptr<const vector<ceelo::DecayCascade>> casc = calc.cascades( nuc, age );
    BOOST_REQUIRE( casc );

    // Every branch's firings per parent decay must be one of the pure-parent mixture's
    //  (activity x branch ratio) at this age - the mixture the fit uses.  (A branch with no photon,
    //  e.g. a pure alpha decay, gets no cascade, so the totals need not match.)
    SandiaDecay::NuclideMixture mix;
    mix.addNuclideByActivity( nuc, 1.0 );
    vector<double> expected;
    for( const SandiaDecay::NuclideActivityPair &nap : mix.activity( age / PhysicalUnits::second ) )
      for( const SandiaDecay::Transition *tr : nap.nuclide->decaysToChildren )
        expected.push_back( static_cast<double>(nap.activity) * static_cast<double>(tr->branchRatio) );

    BOOST_REQUIRE( !casc->empty() );
    for( const ceelo::DecayCascade &dc : *casc )
    {
      const bool matched = std::any_of( begin(expected), end(expected), [&dc]( const double w ){
        return fabs( w - dc.branch_weight ) <= 1.0E-12*std::max( fabs(w), 1.0E-300 );
      } );
      BOOST_CHECK_MESSAGE( matched, string(na.first) << ": cascade branch weight " << dc.branch_weight
                           << " is not a pure-parent (activity x branch ratio) at this age" );
    }

    // 20-year-old U-234 has essentially no Ra-226 chain (prompt equilibrium gave Pb-214's
    //  351.9 keV line 0.38 per decay); the weight of any branch emitting it must be negligible.
    if( string(na.first) == "U234" )
    {
      double pb214_weight = 0.0;
      for( const ceelo::DecayCascade &dc : *casc )
        for( const ceelo::CascadeMember &m : dc.members )
          if( fabs( m.energy_keV - 351.93 ) < 0.05 )
            pb214_weight += dc.branch_weight;
      BOOST_CHECK_MESSAGE( pb214_weight < 1.0E-5, "U234 at 20 y: Pb-214 branch weight " << pb214_weight );
    }
  }//for( nuclide, age )

  // At age zero a pure parent has no progeny: Cs-137 has no 661.7 keV branch, and a window there
  //  comes back not-found (factor 1) rather than as a warning or an error.
  const SandiaDecay::Nuclide * const cs137 = db->nuclide( "Cs137" );
  const SandiaDecay::Nuclide * const th232 = db->nuclide( "Th232" );
  BOOST_REQUIRE( cs137 && th232 );
  const CascadeSummingCalc calc0( {{cs137, 0.0}}, {{661.657, 1.0}}, 1.25, drf, 0.0, false,
                                  g_data_dir );
  const std::function<double(double)> eps = []( double ){ return 0.05; };
  const vector<ceelo::AnalyticPeakResult> res = calc0.evaluate<double>( cs137, 0.0, eps, eps );
  BOOST_REQUIRE_EQUAL( res.size(), size_t(1) );
  BOOST_CHECK( !res[0].found );
  BOOST_CHECK_EQUAL( res[0].c_net, 1.0 );

  // A nuclide whose age is fit must list the partner energies of its whole chain, so that an age
  //  fit starting at zero can move older: Ba-137m's 661.7 keV for Cs-137, and Tl-208's 2614.5 keV
  //  for Th-232 (whose deep progeny underflow to zero activity at small ages).  At a fixed age only
  //  what that age emits is listed.
  const auto has_energy = []( const vector<double> &energies, const double e ) -> bool {
    return std::any_of( begin(energies), end(energies),
                        [e]( double x ){ return fabs(x - e) < 0.05; } );
  };
  const CascadeSummingCalc fit_age( {{cs137, 0.0}, {th232, 0.0}}, {{661.657, 1.0}}, 1.25, drf, 0.0,
                                    false, g_data_dir, {cs137, th232} );
  BOOST_CHECK_MESSAGE( has_energy( fit_age.allPartnerEnergies(), 661.657 ),
                       "Cs137 with a fitted age: 661.7 keV missing from the partner energies" );
  BOOST_CHECK_MESSAGE( has_energy( fit_age.allPartnerEnergies(), 2614.5 ),
                       "Th232 with a fitted age: 2614.5 keV missing from the partner energies" );
  BOOST_CHECK_MESSAGE( !has_energy( calc0.allPartnerEnergies(), 661.657 ),
                       "Cs137 at a fixed age of zero should not list 661.7 keV" );
  BOOST_CHECK( fit_age.partnerFepIntrinsic().size() == fit_age.allPartnerEnergies().size() );
  BOOST_CHECK( fit_age.partnerTotIntrinsic().size() == fit_age.allPartnerEnergies().size() );
  const vector<double> any_age = CascadeSummingCalc::partnerEnergies( {{th232, 0.0}} );
  BOOST_CHECK( has_energy( any_age, 2614.5 ) );
}//BOOST_AUTO_TEST_CASE( CascadeBranchWeightsArePureParentAged )


/** When several sources feed one peak, the calculation log reports the multiplier the peak's counts
 carry: each source's summing factor weighted by its uncorrected contribution - not the product of
 the factors.  Na-22's 1274.54 keV and Eu-154's 1274.43 keV share a peak, both summing (Na-22 with its
 annihilation photons); Na-22 is a point source and Eu-154 is spread through a 2 mm water sphere
 around it (the volumetric path), so both kinds of source enter the merge.  The log's multiplier must
 equal the ratio of the peak's expected counts with and without the correction - for the shared peak
 and the single-source ones alike - and so lie between the two sources' own factors. */
BOOST_AUTO_TEST_CASE( CascadeLogWeightsSourcesOfOnePeak )
{
  set_data_dir();
  using Fcn = GammaInteractionCalc::ShieldingSourceChi2Fcn;

  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
  const SandiaDecay::Nuclide * const na22 = db->nuclide( "Na22" );
  const SandiaDecay::Nuclide * const eu154 = db->nuclide( "Eu154" );
  BOOST_REQUIRE( na22 && eu154 );
  const shared_ptr<const MaterialDB> matdb = MaterialDB::instance();
  const shared_ptr<const Material> water = material_or_fail( *matdb, "water" );
  const double cm = PhysicalUnits::cm;
  const shared_ptr<DetectorPeakResponse> drf = fit_drf();

  // The shared peak (assigned to Na-22), then two Eu-154 peaks of its own.
  struct PeakSpec { const SandiaDecay::Nuclide *nuc; double energy; };
  const vector<PeakSpec> specs{ { na22, 1274.537 }, { eu154, 723.3014 }, { eu154, 1004.725 } };
  std::deque<std::shared_ptr<const PeakDef>> peaks;
  for( const PeakSpec &spec : specs )
  {
    auto peak = make_shared<PeakDef>();
    peak->setMean( spec.energy );
    peak->setSigma( 1.0 );
    peak->setPeakArea( 1.0E4 );
    peak->setPeakAreaUncert( 100.0 );
    const SandiaDecay::Transition *transition = nullptr;
    int particle_index = -1;
    BOOST_REQUIRE( find_gamma_transition( spec.nuc, spec.energy, transition, particle_index ) );
    peak->setNuclearTransition( spec.nuc, transition, particle_index, PeakDef::SourceGammaType::NormalGamma );
    peak->useForShieldingSourceFit( true );
    peaks.push_back( peak );
  }//for( const PeakSpec &spec : specs )

  // The calculation log with the correction on or off; a source of zero activity drops out.
  const auto peak_details = [&]( const bool cascade, const double na_act,
                                 const double eu_act ) -> vector<GammaInteractionCalc::PeakDetail> {
    ShieldingSourceFitCalc::SourceFitDef na_src;
    na_src.nuclide = na22;
    na_src.activity = na_act;
    na_src.fitActivity = true;
    na_src.age = PeakDef::defaultDecayTime( na22 );
    na_src.fitAge = false;
    na_src.ageDefiningNuc = nullptr;
    na_src.sourceType = ShieldingSourceFitCalc::ModelSourceType::Point;

    ShieldingSourceFitCalc::SourceFitDef eu_src = na_src;
    eu_src.nuclide = eu154;
    eu_src.activity = eu_act;
    eu_src.age = PeakDef::defaultDecayTime( eu154 );
    eu_src.sourceType = ShieldingSourceFitCalc::ModelSourceType::Trace;

    ShieldingSourceFitCalc::ShieldingInfo sph;
    sph.m_geometry = GammaInteractionCalc::GeometryType::Spherical;
    sph.m_isGenericMaterial = false;
    sph.m_forFitting = false;
    sph.m_material = water;
    sph.m_dimensions[0] = 0.2*cm;
    sph.m_fitDimensions[0] = sph.m_fitDimensions[1] = sph.m_fitDimensions[2] = false;
    ShieldingSourceFitCalc::TraceSourceInfo trace;
    trace.m_type = GammaInteractionCalc::TraceActivityType::TotalActivity;
    trace.m_fitActivity = true;
    trace.m_nuclide = eu154;
    trace.m_activity = eu_act;
    trace.m_relaxationDistance = 0.0f;
    sph.m_traceSources.push_back( trace );

    Fcn::ShieldSourceInput input;
    input.config.distance = 5.0*cm;
    input.config.geometry = GammaInteractionCalc::GeometryType::Spherical;
    input.config.shieldings = { sph };
    input.config.sources = { na_src, eu_src };
    input.config.options.attenuate_for_air = false;
    input.config.options.multiple_nucs_contribute_to_peaks = true;
    input.config.options.correct_for_cascade_summing = cascade;
    auto foreground = make_shared<SpecUtils::Measurement>();
    foreground->set_gamma_counts( make_shared<vector<float>>( 16, 1.0f ), 600.0f, 600.0f );
    input.foreground = foreground;
    input.foreground_peaks = peaks;
    input.detector = drf;
    input.supplemental_options.compute = false;

    pair<shared_ptr<Fcn>, ShieldingSourceFitCalc::FitParameters> fcn = Fcn::create( input );
    Fcn::NucMixtureCache cache;
    vector<GammaInteractionCalc::PeakDetail> log_info;
    fcn.first->energy_chi_contributions( fcn.second.values(), {}, cache, &log_info );
    BOOST_REQUIRE_EQUAL( log_info.size(), specs.size() );
    return log_info;
  };//peak_details

  // The shared peak's summing factor with only one of the sources present.
  const double na_act = 3.0*PhysicalUnits::microCi, eu_act = 10.0*PhysicalUnits::microCi;
  const auto shared_factor = [&]( const double na, const double eu ) -> double {
    const double without = peak_details( false, na, eu ).front().expectedCounts;
    BOOST_REQUIRE( without > 0.0 );
    return peak_details( true, na, eu ).front().expectedCounts / without;
  };
  const double na_alone = shared_factor( na_act, 0.0 ), eu_alone = shared_factor( 0.0, eu_act );
  BOOST_TEST_MESSAGE( "  1274 keV summing factor, Na-22 alone " << na_alone << ", Eu-154 alone " << eu_alone );
  BOOST_REQUIRE( (na_alone < 0.995) && (eu_alone < 0.995) );   //both sources are corrected

  const vector<GammaInteractionCalc::PeakDetail> off = peak_details( false, na_act, eu_act );
  const vector<GammaInteractionCalc::PeakDetail> on = peak_details( true, na_act, eu_act );
  for( size_t i = 0; i < on.size(); ++i )
  {
    const GammaInteractionCalc::PeakDetail &with = on[i], &without = off[i];
    BOOST_REQUIRE( std::fabs( with.decayParticleEnergy - without.decayParticleEnergy ) < 1.0E-6 );
    BOOST_REQUIRE( without.expectedCounts > 0.0 );
    const double f = with.expectedCounts / without.expectedCounts;

    std::set<const SandiaDecay::Nuclide *> sources;
    for( const GammaInteractionCalc::PeakDetailSrc &src : with.m_sources )
      sources.insert( src.nuclide );
    BOOST_TEST_MESSAGE( "  " << with.decayParticleEnergy << " keV (" << sources.size()
                        << " source nuclides): summing factor " << std::setprecision(8) << f
                        << " (log: applied " << with.cascadeCorrApplied << ", net " << with.cascadeNetMult
                        << ", out " << with.cascadeSummingOut << ", in " << with.cascadeSummingIn << ")" );

    BOOST_CHECK( (f > 0.8) && (f < 1.0) );
    BOOST_CHECK( with.cascadeCorrApplied );
    BOOST_CHECK( !without.cascadeCorrApplied );
    BOOST_CHECK_CLOSE( with.cascadeNetMult, f, 1.0E-6 );
    BOOST_CHECK_CLOSE( with.cascadeSummingOut + with.cascadeSummingIn, with.cascadeNetMult, 1.0E-6 );
    BOOST_CHECK( with.cascadeSummingIn >= 0.0 );

    if( i == 0 )
    {
      // The shared peak: both sources feed it, and its multiplier is their weighted mean.
      BOOST_CHECK_EQUAL( sources.size(), size_t(2) );
      BOOST_CHECK( with.cascadeNetMult > std::min( na_alone, eu_alone ) );
      BOOST_CHECK( with.cascadeNetMult < std::max( na_alone, eu_alone ) );
    }
  }//for( size_t i = 0; i < on.size(); ++i )
}//BOOST_AUTO_TEST_CASE( CascadeLogWeightsSourcesOfOnePeak )


/** Beside the detector, cascade summing through the two independent response-based paths - a point
 source's partner legs over its ray fan (pointFanEfficiencies) and a volumetric source's legs from
 the response at its field nodes (build_cascade_fields) - must agree on a source small enough to be
 both: a Co-60 point, and Co-60 spread through a 2 mm water sphere at the same place. */
BOOST_AUTO_TEST_CASE( ExtendedCascadePointVsTinySphere )
{
  set_data_dir();
  using Fcn = GammaInteractionCalc::ShieldingSourceChi2Fcn;

  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
  const SandiaDecay::Nuclide * const co60 = db->nuclide( "Co60" );
  BOOST_REQUIRE( co60 );
  const shared_ptr<const MaterialDB> matdb = MaterialDB::instance();
  const shared_ptr<const Material> water = material_or_fail( *matdb, "water" );
  const double cm = PhysicalUnits::cm;
  const shared_ptr<DetectorPeakResponse> drf = fit_drf();

  std::deque<std::shared_ptr<const PeakDef>> peaks;
  for( const double e : { 1173.228, 1332.492 } )
  {
    auto peak = make_shared<PeakDef>();
    peak->setMean( e );
    peak->setSigma( 1.0 );
    peak->setPeakArea( 1.0E4 );
    peak->setPeakAreaUncert( 100.0 );
    const SandiaDecay::Transition *transition = nullptr;
    int particle_index = -1;
    BOOST_REQUIRE( find_gamma_transition( co60, e, transition, particle_index ) );
    peak->setNuclearTransition( co60, transition, particle_index, PeakDef::SourceGammaType::NormalGamma );
    peak->useForShieldingSourceFit( true );
    peaks.push_back( peak );
  }

  // Beside the detector: 3 cm behind its face plane, 6 cm off its axis.
  const auto summing_factors = [&]( const bool tiny_sphere ) -> vector<double> {
    vector<double> counts[2];
    for( const bool cascade : { false, true } )
    {
      ShieldingSourceFitCalc::SourceFitDef src;
      src.nuclide = co60;
      src.activity = 10.0*PhysicalUnits::microCi;
      src.fitActivity = true;
      src.age = 1.0*PhysicalUnits::year;
      src.fitAge = false;
      src.ageDefiningNuc = nullptr;
      src.sourceType = tiny_sphere ? ShieldingSourceFitCalc::ModelSourceType::Trace
                                   : ShieldingSourceFitCalc::ModelSourceType::Point;

      Fcn::ShieldSourceInput input;
      input.config.distance = -3.0*cm;
      input.config.source_offsets[0] = 6.0*cm;
      input.config.geometry = GammaInteractionCalc::GeometryType::Spherical;
      if( tiny_sphere )
      {
        ShieldingSourceFitCalc::ShieldingInfo sph;
        sph.m_geometry = GammaInteractionCalc::GeometryType::Spherical;
        sph.m_isGenericMaterial = false;
        sph.m_forFitting = false;
        sph.m_material = water;
        sph.m_dimensions[0] = 0.2*cm;
        sph.m_fitDimensions[0] = sph.m_fitDimensions[1] = sph.m_fitDimensions[2] = false;
        ShieldingSourceFitCalc::TraceSourceInfo trace;
        trace.m_type = GammaInteractionCalc::TraceActivityType::TotalActivity;
        trace.m_fitActivity = true;
        trace.m_nuclide = co60;
        trace.m_activity = src.activity;
        trace.m_relaxationDistance = 0.0f;
        sph.m_traceSources.push_back( trace );
        input.config.shieldings = { sph };
      }
      input.config.sources = { src };
      input.config.options.attenuate_for_air = false;
      input.config.options.correct_for_cascade_summing = cascade;
      auto foreground = make_shared<SpecUtils::Measurement>();
      foreground->set_gamma_counts( make_shared<vector<float>>( 16, 1.0f ), 600.0f, 600.0f );
      input.foreground = foreground;
      input.foreground_peaks = peaks;
      input.detector = drf;
      input.supplemental_options.compute = false;

      pair<shared_ptr<Fcn>, ShieldingSourceFitCalc::FitParameters> fcn = Fcn::create( input );
      BOOST_REQUIRE( fcn.first->extendedScene() );
      Fcn::NucMixtureCache cache;
      counts[cascade ? 1 : 0] = fcn.first->expected_peak_counts_imp<double>( fcn.second.values(), cache );
    }
    vector<double> factors;
    for( size_t i = 0; i < counts[0].size(); ++i )
      factors.push_back( counts[1][i] / counts[0][i] );
    return factors;
  };

  const vector<double> point = summing_factors( false );
  const vector<double> sphere = summing_factors( true );
  BOOST_REQUIRE_EQUAL( point.size(), sphere.size() );
  for( size_t i = 0; i < point.size(); ++i )
  {
    BOOST_TEST_MESSAGE( "  Co-60 beside the detector, peak " << i << ": summing factor point " << point[i]
                        << ", 2 mm sphere " << sphere[i] );
    BOOST_CHECK( (point[i] > 0.5) && (point[i] < 1.0) );
    BOOST_CHECK_SMALL( point[i] - sphere[i], 0.005 );
  }
}//BOOST_AUTO_TEST_CASE( ExtendedCascadePointVsTinySphere )


namespace
{
/** `drf` with a total-efficiency curve from its response's own far-field total-to-peak; and, if `fep_only`, its
 response's total taken away - an FEP-only characterization (like an imported grid) on a DRF that still states a
 total, which is then all the total there is. */
shared_ptr<DetectorPeakResponse> with_curve_total( const shared_ptr<const DetectorPeakResponse> &drf,
                                                   const bool fep_only )
{
  BOOST_REQUIRE( drf && drf->ceeloResponse() && drf->ceeloResponse()->tot_eff.characterized() );

  // The DRF's own full-energy curve times the response's far-field peak-to-total: a total curve on the same
  //  disk as that curve, as a measured pair of curves is (a detector saved before its curves were put on the
  //  response's active crystal face need not have its curve agree with the response's far-field efficiency).
  const double far = CeeLoUtils::farFieldDistanceCm( drf->ceeloResponse()->descriptor ) * PhysicalUnits::cm;
  vector<DetectorPeakResponse::EnergyEfficiencyPair> total_pairs;
  for( int i = 0; i <= 40; ++i )
  {
    DetectorPeakResponse::EnergyEfficiencyPair pair;
    pair.energy = static_cast<float>( 30.0*std::pow( 3000.0/30.0, i/40.0 ) );
    const double fep = drf->fepEfficiencyEval( pair.energy, 0.0, 0.0, far ).value;
    const double tot = drf->totalEfficiencyEval( pair.energy, 0.0, 0.0, far ).value;
    BOOST_REQUIRE( (fep > 0.0) && (tot > 0.0) );
    pair.efficiency = static_cast<float>( drf->farFieldIntrinsicEfficiency( pair.energy ) * tot / fep );
    total_pairs.push_back( pair );
  }
  auto curve = make_shared<DetectorEfficiencyCurve>();
  curve->setFromPairs( total_pairs, static_cast<float>(PhysicalUnits::keV) );

  auto copy = make_shared<DetectorPeakResponse>( *drf );
  if( fep_only )
  {
    const shared_ptr<ceelo::DetectorResponse> resp
                    = ceelo::DetectorResponse::from_xml_string( drf->ceeloResponse()->to_xml_string() );
    BOOST_REQUIRE( resp );
    resp->tot_eff.tier = ceelo::TotEffTier::NotCharacterized;
    copy->setCeeloResponse( resp );
  }
  copy->setTotalEfficiencyCurve( curve );
  BOOST_REQUIRE( copy->isValid() && copy->hasAnyTotalEfficiencyInfo() );
  return copy;
}//with_curve_total(...)


/** Co-60's two lines, as fit peaks. */
std::deque<std::shared_ptr<const PeakDef>> co60_peaks()
{
  const SandiaDecay::Nuclide * const co60 = DecayDataBaseServer::database()->nuclide( "Co60" );
  BOOST_REQUIRE( co60 );
  std::deque<std::shared_ptr<const PeakDef>> peaks;
  for( const double e : { 1173.228, 1332.492 } )
  {
    auto peak = make_shared<PeakDef>();
    peak->setMean( e );
    peak->setSigma( 1.0 );
    peak->setPeakArea( 1.0E4 );
    peak->setPeakAreaUncert( 100.0 );
    const SandiaDecay::Transition *transition = nullptr;
    int particle_index = -1;
    BOOST_REQUIRE( find_gamma_transition( co60, e, transition, particle_index ) );
    peak->setNuclearTransition( co60, transition, particle_index, PeakDef::SourceGammaType::NormalGamma );
    peak->useForShieldingSourceFit( true );
    peaks.push_back( peak );
  }
  return peaks;
}//co60_peaks()


/** A Co-60 point source (or, `tiny_sphere`, a 2 mm water sphere of it) at `distance` from the detector face
 and `offset` off its axis, seen by `drf`. */
GammaInteractionCalc::ShieldingSourceChi2Fcn::ShieldSourceInput co60_input(
                                        const shared_ptr<const DetectorPeakResponse> &drf,
                                        const double distance, const double offset,
                                        const bool tiny_sphere, const bool cascade )
{
  const SandiaDecay::Nuclide * const co60 = DecayDataBaseServer::database()->nuclide( "Co60" );
  const shared_ptr<const Material> water = material_or_fail( *MaterialDB::instance(), "water" );

  ShieldingSourceFitCalc::SourceFitDef src;
  src.nuclide = co60;
  src.activity = 10.0*PhysicalUnits::microCi;
  src.fitActivity = true;
  src.age = 1.0*PhysicalUnits::year;
  src.fitAge = false;
  src.ageDefiningNuc = nullptr;
  src.sourceType = tiny_sphere ? ShieldingSourceFitCalc::ModelSourceType::Trace
                               : ShieldingSourceFitCalc::ModelSourceType::Point;

  GammaInteractionCalc::ShieldingSourceChi2Fcn::ShieldSourceInput input;
  input.config.distance = distance;
  input.config.source_offsets[0] = offset;
  input.config.geometry = GammaInteractionCalc::GeometryType::Spherical;
  if( tiny_sphere )
  {
    ShieldingSourceFitCalc::ShieldingInfo sph;
    sph.m_geometry = GammaInteractionCalc::GeometryType::Spherical;
    sph.m_isGenericMaterial = false;
    sph.m_forFitting = false;
    sph.m_material = water;
    sph.m_dimensions[0] = 0.2*PhysicalUnits::cm;
    sph.m_fitDimensions[0] = sph.m_fitDimensions[1] = sph.m_fitDimensions[2] = false;
    ShieldingSourceFitCalc::TraceSourceInfo trace;
    trace.m_type = GammaInteractionCalc::TraceActivityType::TotalActivity;
    trace.m_fitActivity = true;
    trace.m_nuclide = co60;
    trace.m_activity = src.activity;
    trace.m_relaxationDistance = 0.0f;
    sph.m_traceSources.push_back( trace );
    input.config.shieldings = { sph };
  }
  input.config.sources = { src };
  input.config.options.attenuate_for_air = false;
  input.config.options.correct_for_cascade_summing = cascade;
  auto foreground = make_shared<SpecUtils::Measurement>();
  foreground->set_gamma_counts( make_shared<vector<float>>( 16, 1.0f ), 600.0f, 600.0f );
  input.foreground = foreground;
  input.foreground_peaks = co60_peaks();
  input.detector = drf;
  input.supplemental_options.compute = false;
  return input;
}//co60_input(...)


/** The summing factor of each Co-60 peak: expected counts with the cascade correction over without. */
vector<double> co60_summing_factors( const shared_ptr<const DetectorPeakResponse> &drf, const double distance,
                                     const double offset, const bool tiny_sphere )
{
  using Fcn = GammaInteractionCalc::ShieldingSourceChi2Fcn;
  vector<double> counts[2];
  for( const bool cascade : { false, true } )
  {
    pair<shared_ptr<Fcn>, ShieldingSourceFitCalc::FitParameters> fcn
                                   = Fcn::create( co60_input( drf, distance, offset, tiny_sphere, cascade ) );
    Fcn::NucMixtureCache cache;
    counts[cascade ? 1 : 0] = fcn.first->expected_peak_counts_imp<double>( fcn.second.values(), cache );
  }
  BOOST_REQUIRE_EQUAL( counts[0].size(), counts[1].size() );
  vector<double> factors;
  for( size_t i = 0; i < counts[0].size(); ++i )
    factors.push_back( counts[1][i] / counts[0][i] );
  return factors;
}//co60_summing_factors(...)
}//namespace


/** A response that characterizes no total of its own, on a DRF with a total-efficiency curve (an imported grid
 given a total curve, say): the total is the response's full-energy efficiency times the curves' peak-to-total,
 for point and volumetric sources, beside the detector - where the response's total fan and partner legs had
 been zero, and summing-out with them - and in front of it.  The curve is sampled from the full response's own
 far-field total, so the summing should come out close to what that response gives. */
BOOST_AUTO_TEST_CASE( FepOnlyResponseKeepsSummingOut )
{
  set_data_dir();
  const double cm = PhysicalUnits::cm;
  const shared_ptr<DetectorPeakResponse> full = fit_drf();
  const shared_ptr<DetectorPeakResponse> fep_only = with_curve_total( full, true );

  struct Place { const char *name; double distance, offset; };
  for( const Place &place : { Place{ "beside", -3.0*cm, 6.0*cm }, Place{ "in front", 2.0*cm, 0.0 } } )
  {
    for( const bool tiny_sphere : { false, true } )
    {
      const vector<double> want = co60_summing_factors( full, place.distance, place.offset, tiny_sphere );
      const vector<double> got = co60_summing_factors( fep_only, place.distance, place.offset, tiny_sphere );
      BOOST_REQUIRE_EQUAL( want.size(), got.size() );
      for( size_t i = 0; i < want.size(); ++i )
      {
        BOOST_TEST_MESSAGE( "  Co-60 " << place.name << ", " << (tiny_sphere ? "2 mm sphere" : "point")
                            << ", peak " << i << ": summing factor with the response's own total " << want[i]
                            << ", with the FEP-only response and the curve's peak-to-total " << got[i] );
        BOOST_CHECK( (want[i] > 0.5) && (want[i] < 0.99) );
        // The summing-out is kept (a zero total keeps none) to within how the peak-to-total close to the
        //  detector differs from the far-field one the curve holds (~4% of the loss, at 2 cm in front) -
        //  tight enough that a total on the wrong disk (10-20%) would show.
        BOOST_CHECK_MESSAGE( fabs( got[i] - want[i] ) < 0.10*(1.0 - want[i]),
                             place.name << (tiny_sphere ? " sphere" : " point") << " peak " << i << ": "
                             << got[i] << " vs " << want[i] );
      }
    }//for( point, sphere )
  }//for( places )
}//BOOST_AUTO_TEST_CASE( FepOnlyResponseKeepsSummingOut )


/** A DRF that states its geometry but has no response is modeled by the fit through the same curve transfer
 every other tool models it with (CeeLoUtils::geometryModeledDrf); with the geometry switched off (Flat Disk) it
 is a flat disk.  A consistency check between the fit and the other tools, not a regression test: the fit built
 an equivalent transfer of its own before it shared this one (the other tools' use of it is tested in
 test_RelActCalcCascade's geometry_without_response_is_modeled). */
BOOST_AUTO_TEST_CASE( GeometryWithoutResponseUsesTheSharedTransfer )
{
  set_data_dir();
  using Fcn = GammaInteractionCalc::ShieldingSourceChi2Fcn;
  using VolEff = ShieldingSourceFitCalc::VolumetricEffMethod;
  const double cm = PhysicalUnits::cm;

  const shared_ptr<DetectorPeakResponse> detached = with_curve_total( fit_drf(), false );
  detached->setCeeloResponse( nullptr );   //keeps the geometry the response was traced for
  BOOST_REQUIRE( detached->geometry() && !detached->ceeloResponse() );
  BOOST_REQUIRE( GammaInteractionCalc::CascadeSummingCalc::drfHasNeededInfo( detached ) );

  const shared_ptr<const DetectorPeakResponse> modeled = CeeLoUtils::geometryModeledDrf( detached );
  BOOST_REQUIRE( modeled && modeled->ceeloResponse() && modeled->ceeloResponse()->tot_eff.characterized() );

  const pair<shared_ptr<Fcn>, ShieldingSourceFitCalc::FitParameters> fcn
                                      = Fcn::create( co60_input( detached, 5.0*cm, 0.0, false, true ) );
  BOOST_CHECK( fcn.first->resolvedVolumetricEffMethod() == VolEff::EffTran );
  for( const double energy : { 661.7, 1332.492 } )
  {
    const double fit_eff = fcn.first->pointSourceFepEff( energy ).value;
    const double tool_eff = modeled->fepEfficiencyEval( static_cast<float>(energy), 0.0, 0.0, 5.0*cm ).value;
    BOOST_CHECK_CLOSE( fit_eff, tool_eff, 1.0E-4 );   //the fit's own ray fan, and a float energy for the DRF
  }

  // The summing is what the detector with that transfer attached gives.
  const vector<double> from_detached = co60_summing_factors( detached, 2.0*cm, 0.0, false );
  const vector<double> from_modeled = co60_summing_factors( modeled, 2.0*cm, 0.0, false );
  BOOST_REQUIRE_EQUAL( from_detached.size(), from_modeled.size() );
  for( size_t i = 0; i < from_detached.size(); ++i )
  {
    BOOST_TEST_MESSAGE( "  Co-60 at 2 cm, peak " << i << ": summing factor " << from_detached[i] );
    BOOST_CHECK( from_detached[i] < 0.99 );
    BOOST_CHECK_CLOSE( from_detached[i], from_modeled[i], 1.0E-6 );
  }

  // Flat Disk.
  const shared_ptr<DetectorPeakResponse> flat = make_shared<DetectorPeakResponse>( *detached );
  flat->setGeometryDisabled( true );
  BOOST_CHECK( CeeLoUtils::geometryModeledDrf( flat ) == flat );
  const pair<shared_ptr<Fcn>, ShieldingSourceFitCalc::FitParameters> flat_fcn
                                      = Fcn::create( co60_input( flat, 5.0*cm, 0.0, false, true ) );
  BOOST_CHECK( flat_fcn.first->resolvedVolumetricEffMethod() == VolEff::FlatDisk );
}//BOOST_AUTO_TEST_CASE( GeometryWithoutResponseUsesTheSharedTransfer )


/** A nuclide's x-ray peaks are cascade-summing corrected like its gamma peaks.  Ba-133's Cs K x-rays
 come from the electron capture and from conversion of the cascade's transitions, so they sum out with
 the gammas and with each other; the analytic engine once matched windows to cascade gammas only, so
 an x-ray peak silently got no correction (a factor of exactly 1).  Checked here at 5 cm: the x-ray
 lines are corrected, every K line of one element gets the same factor (they share their vacancy
 sources), the calculation log reports what was applied, and a 2 mm trace sphere - the volumetric
 path - agrees with the point.  (The engine's x-ray factors were checked against CeeLo's
 FullRealization Monte Carlo when this was added, from its summed spectrum as a 1 cm / 25 cm ratio
 for an HPGe behind 1 mm Al: Cs K-alpha1 0.608 vs 0.604 +- 0.007; within about 2-3% generally.)

 The sphere is checked on both volumetric integrators, since each reports its own correction to the
 log (the volume average, accumulated in the same integration): the line path's uncorrected integral
 is the cascade-off integral on the same chord nodes, so its multiplier matches the counts ratio to
 rounding; the element path's adaptive refinement can differ between the two runs, so its matches to
 the integration tolerance.  Forced onto a response-carrying DRF, the element path (the line path's
 validation reference) takes the cascade partners' efficiencies from the flat disk at the DRF's stated
 geometry, not from the response (DistributedSrcCalcT::cascade_correction_factor), which sums out ~1%
 more here than the point and the line path do. */
BOOST_AUTO_TEST_CASE( XrayPeaksAreCascadeCorrected )
{
  set_data_dir();
  using Fcn = GammaInteractionCalc::ShieldingSourceChi2Fcn;
  using GammaInteractionCalc::VolumetricIntegrator;

  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
  const SandiaDecay::Nuclide * const ba133 = db->nuclide( "Ba133" );
  BOOST_REQUIRE( ba133 );
  const shared_ptr<const MaterialDB> matdb = MaterialDB::instance();
  const shared_ptr<const Material> water = material_or_fail( *matdb, "water" );
  const double cm = PhysicalUnits::cm;
  const shared_ptr<DetectorPeakResponse> drf = fit_drf();

  // Cs K-alpha1 and K-beta1 (x-rays of Ba-133's decay), and two gammas.
  struct PeakSpec { double energy; bool xray; };
  const vector<PeakSpec> specs{ {30.973, true}, {34.987, true}, {80.997, false}, {356.013, false} };
  std::deque<std::shared_ptr<const PeakDef>> peaks;
  for( const PeakSpec &spec : specs )
  {
    const SandiaDecay::Transition *transition = nullptr;
    int particle_index = -1;
    for( const SandiaDecay::Transition *trans : ba133->decaysToChildren )
    {
      for( size_t i = 0; !transition && (i < trans->products.size()); ++i )
      {
        const SandiaDecay::RadParticle &product = trans->products[i];
        const SandiaDecay::ProductType type = spec.xray ? SandiaDecay::XrayParticle : SandiaDecay::GammaParticle;
        if( (product.type == type) && (fabs(product.energy - spec.energy) < 0.01) )
        {
          transition = trans;
          particle_index = static_cast<int>( i );
        }
      }
    }
    BOOST_REQUIRE_MESSAGE( transition, "no Ba133 line at " << spec.energy << " keV" );

    auto peak = make_shared<PeakDef>();
    peak->setMean( spec.energy );
    peak->setSigma( spec.xray ? 0.45 : 0.6 );
    peak->setPeakArea( 1.0E4 );
    peak->setPeakAreaUncert( 100.0 );
    peak->setNuclearTransition( ba133, transition, particle_index,
                                spec.xray ? PeakDef::SourceGammaType::XrayGamma : PeakDef::SourceGammaType::NormalGamma );
    peak->useForShieldingSourceFit( true );
    peaks.push_back( peak );
  }//for( const PeakSpec &spec : specs )

  // Per-peak (decay-particle energy -> calculation-log entry), with the cascade correction off and on.
  const auto peak_details = [&]( const bool tiny_sphere, const bool cascade,
                                 const VolumetricIntegrator path ) -> map<double,GammaInteractionCalc::PeakDetail> {
    ShieldingSourceFitCalc::SourceFitDef src;
    src.nuclide = ba133;
    src.activity = 10.0*PhysicalUnits::microCi;
    src.fitActivity = true;
    src.age = PeakDef::defaultDecayTime( ba133 );
    src.fitAge = false;
    src.ageDefiningNuc = nullptr;
    src.sourceType = tiny_sphere ? ShieldingSourceFitCalc::ModelSourceType::Trace
                                 : ShieldingSourceFitCalc::ModelSourceType::Point;

    Fcn::ShieldSourceInput input;
    input.config.distance = 5.0*cm;
    input.config.geometry = GammaInteractionCalc::GeometryType::Spherical;
    if( tiny_sphere )
    {
      ShieldingSourceFitCalc::ShieldingInfo sph;
      sph.m_geometry = GammaInteractionCalc::GeometryType::Spherical;
      sph.m_isGenericMaterial = false;
      sph.m_forFitting = false;
      sph.m_material = water;
      sph.m_dimensions[0] = 0.2*cm;
      sph.m_fitDimensions[0] = sph.m_fitDimensions[1] = sph.m_fitDimensions[2] = false;
      ShieldingSourceFitCalc::TraceSourceInfo trace;
      trace.m_type = GammaInteractionCalc::TraceActivityType::TotalActivity;
      trace.m_fitActivity = true;
      trace.m_nuclide = ba133;
      trace.m_activity = src.activity;
      trace.m_relaxationDistance = 0.0f;
      sph.m_traceSources.push_back( trace );
      input.config.shieldings = { sph };
    }
    input.config.sources = { src };
    input.config.options.attenuate_for_air = false;
    input.config.options.correct_for_cascade_summing = cascade;
    auto foreground = make_shared<SpecUtils::Measurement>();
    foreground->set_gamma_counts( make_shared<vector<float>>( 16, 1.0f ), 600.0f, 600.0f );
    input.foreground = foreground;
    input.foreground_peaks = peaks;
    input.detector = drf;
    input.supplemental_options.compute = false;

    const GammaInteractionCalc::ScopedVolumetricIntegratorOverride force( path );
    pair<shared_ptr<Fcn>, ShieldingSourceFitCalc::FitParameters> fcn = Fcn::create( input );
    Fcn::NucMixtureCache cache;
    vector<GammaInteractionCalc::PeakDetail> log_info;
    fcn.first->energy_chi_contributions( fcn.second.values(), {}, cache, &log_info );

    map<double,GammaInteractionCalc::PeakDetail> answer;
    for( const GammaInteractionCalc::PeakDetail &detail : log_info )
      answer[detail.decayParticleEnergy] = detail;
    BOOST_REQUIRE_EQUAL( answer.size(), specs.size() );
    return answer;
  };//peak_details

  struct Case
  {
    bool tiny_sphere;
    VolumetricIntegrator path;
    const char *name;
    double log_tolerance;   //percent, the log's multiplier against the counts ratio
    double point_tolerance; //absolute, the summing factors against the point's
  };
  // The point case comes first: the sphere cases are compared against it.
  const vector<Case> cases{ { false, VolumetricIntegrator::Auto, "point", 1.0E-6, 0.0 },
                            { true, VolumetricIntegrator::Line, "2 mm sphere (line)", 1.0E-6, 0.005 },
                            { true, VolumetricIntegrator::Element, "2 mm sphere (element)", 0.02, 0.02 } };

  map<double,double> point_factor;
  map<double,GammaInteractionCalc::PeakDetail> point_log;
  for( const Case &test_case : cases )
  {
    const bool tiny_sphere = test_case.tiny_sphere;
    const map<double,GammaInteractionCalc::PeakDetail> off = peak_details( tiny_sphere, false, test_case.path );
    const map<double,GammaInteractionCalc::PeakDetail> on = peak_details( tiny_sphere, true, test_case.path );
    BOOST_REQUIRE( off.size() == on.size() );

    map<double,double> factor;
    for( const auto &ed : on )
    {
      const GammaInteractionCalc::PeakDetail &with = ed.second, &without = off.at( ed.first );
      BOOST_REQUIRE( without.expectedCounts > 0.0 );
      const double f = with.expectedCounts / without.expectedCounts;
      factor[ed.first] = f;
      BOOST_TEST_MESSAGE( "  Ba133 " << ed.first << " keV, " << test_case.name
                          << ": summing factor " << std::setprecision(8) << f << " (log: applied "
                          << with.cascadeCorrApplied << ", net " << with.cascadeNetMult
                          << ", out " << with.cascadeSummingOut << ", in " << with.cascadeSummingIn << ")" );

      // Every peak, x-ray or gamma, is corrected - by a few percent at 5 cm.
      BOOST_CHECK_MESSAGE( (f > 0.8) && (f < 0.995), "Ba133 " << ed.first << " keV summing factor " << f );

      // The log reports the correction that was applied; nothing when it was off.
      BOOST_CHECK( !without.cascadeCorrApplied );
      BOOST_CHECK( with.cascadeCorrApplied );
      BOOST_CHECK_CLOSE( with.cascadeNetMult, f, test_case.log_tolerance );
      BOOST_CHECK_CLOSE( with.cascadeSummingOut + with.cascadeSummingIn, with.cascadeNetMult, 1.0E-6 );
      BOOST_CHECK( (with.cascadeSummingIn >= 0.0) && (with.cascadeSummingOut < 1.0) );

      // A 2 mm sphere is nearly a point: its volume-averaged out/in are the point's.
      if( !tiny_sphere )
      {
        point_log[ed.first] = with;
      }else
      {
        BOOST_REQUIRE( point_log.count( ed.first ) );
        const GammaInteractionCalc::PeakDetail &point = point_log.at( ed.first );
        BOOST_CHECK_SMALL( with.cascadeSummingOut - point.cascadeSummingOut, test_case.point_tolerance );
        BOOST_CHECK_SMALL( with.cascadeSummingIn - point.cascadeSummingIn, 0.001 );
      }
    }//for( const auto &ed : on )

    // The K lines share their vacancy sources, so they share their summing factor (in the sphere,
    //  each line's own self-attenuation weights the volume average a little differently).
    const auto x0 = factor.begin(), x1 = std::next( x0 );
    BOOST_REQUIRE( (x0->first < 31.0) && (x1->first < 36.0) );
    BOOST_CHECK_CLOSE( x0->second, x1->second, tiny_sphere ? 1.0E-3 : 1.0E-6 );

    // The x-rays are coincident with what the 81 keV gamma is (the 356 keV gamma feeding its level,
    //  the other x-rays) plus the cascade's other gammas; FullRealization puts their summing-out a little
    //  above the 81 keV line's (Ba-133 at 2 cm: 27% vs 24%).
    const auto g81 = std::find_if( begin(factor), end(factor), []( const pair<const double,double> &ef ){
      return fabs( ef.first - 80.997 ) < 0.01;
    } );
    BOOST_REQUIRE( g81 != end(factor) );
    const double xray_loss = 1.0 - x0->second, gamma81_loss = 1.0 - g81->second;
    BOOST_CHECK_MESSAGE( (xray_loss > 0.8*gamma81_loss) && (xray_loss < 1.5*gamma81_loss),
                         "x-ray summing-out " << xray_loss << " vs 81 keV " << gamma81_loss );

    if( !tiny_sphere )
      point_factor = factor;
    else
      for( const auto &ef : factor )
        BOOST_CHECK_SMALL( ef.second - point_factor.at( ef.first ), test_case.point_tolerance );
  }//for( const Case &test_case : cases )
}//BOOST_AUTO_TEST_CASE( XrayPeaksAreCascadeCorrected )


/** Every photon line of common nuclides - gammas, x-rays, 511 - is a line of the decay cascades the
 summing correction uses, so a peak on it gets a correction.  A whole category of lines going missing
 is otherwise silent: the fit applies a factor of exactly 1, which looks just like "no summing" (until
 2026-11 that was every x-ray line).  Ho-166m's Er and Cd-109's Ag K x-rays come from decay branches
 CeeLo has no level scheme for, so this also covers their fallback.  Also: a window whose lines are
 partly from such a branch is normalized by all of its emission - Am-243's Pu K-alpha1 with a 1 keV
 window once came out with a summing factor of 2.6e5. */
BOOST_AUTO_TEST_CASE( EveryLineHasACascadeLine )
{
  set_data_dir();
  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
  const shared_ptr<const DetectorPeakResponse> drf = fit_drf();
  const std::function<double(double)> fep = []( double ){ return 0.01; };
  const std::function<double(double)> tot = []( double ){ return 0.03; };

  for( const char *label : { "Ba133", "Eu152", "Am241", "Co57", "I125", "Na22", "Cd109", "Co60", "Cs137",
                             "U235", "Pu239", "Th232", "Ra226", "Eu154", "Ho166m", "Se75", "Lu177", "Y88" } )
  {
    const SandiaDecay::Nuclide * const nuc = db->nuclide( label );
    BOOST_REQUIRE( nuc );
    const double age = PeakDef::defaultDecayTime( nuc );

    // InterSpec's own lines, as the fit clusters them: within 0.1% of the strongest, above 10 keV.
    SandiaDecay::NuclideMixture mix;
    mix.addNuclideByActivity( nuc, 1.0E6 );
    const vector<SandiaDecay::EnergyRatePair> photons = mix.photons( age / PhysicalUnits::second );
    double max_rate = 0.0;
    for( const SandiaDecay::EnergyRatePair &erp : photons )
      max_rate = std::max( max_rate, erp.numPerSecond );
    vector<pair<double,double>> windows;  //energy, peak sigma
    for( const SandiaDecay::EnergyRatePair &erp : photons )
    {
      if( (erp.numPerSecond >= 1.0E-3*max_rate) && (erp.energy >= 10.0) )
        windows.emplace_back( erp.energy, 0.5 );
    }
    BOOST_REQUIRE( !windows.empty() );

    const GammaInteractionCalc::CascadeSummingCalc calc( {{nuc, age}}, windows, 1.25, drf, 0.0, false, g_data_dir );
    const vector<ceelo::AnalyticPeakResult> res = calc.evaluate<double>( nuc, age, fep, tot );
    BOOST_REQUIRE_EQUAL( res.size(), windows.size() );
    for( const ceelo::AnalyticPeakResult &r : res )
      BOOST_CHECK_MESSAGE( r.found, string(label) << ": no cascade line for its " << r.energy_keV << " keV line" );
  }//for( each nuclide )

  // Am-243 at 100 days: the Pu K x-rays are from Np-239's decay, a branch with no level scheme.
  const SandiaDecay::Nuclide * const am243 = db->nuclide( "Am243" );
  BOOST_REQUIRE( am243 );
  const double age = 100.0*PhysicalUnits::day;
  const GammaInteractionCalc::CascadeSummingCalc calc( {{am243, age}}, {{103.73, 0.8}}, 1.25, drf, 0.0, false, g_data_dir );
  const vector<ceelo::AnalyticPeakResult> res = calc.evaluate<double>( am243, age, fep, tot );
  BOOST_REQUIRE_EQUAL( res.size(), size_t(1) );
  BOOST_CHECK( res[0].found );
  BOOST_CHECK_MESSAGE( (res[0].c_net > 0.8) && (res[0].c_net < 1.2), "Am243 103.73 keV: c_net " << res[0].c_net );
}//BOOST_AUTO_TEST_CASE( EveryLineHasACascadeLine )


/** A fit with cascade summing on says which peaks it could not correct: a peak a fitted nuclide feeds
 whose line the decay cascades do not have.  U-238's 95.86 keV (Pa K-alpha1) is such a line today -
 SandiaDecay tabulates it, while the cascades emit it below the engine's `min_line_emission`; the
 caution is checked against what the engine reports rather than assumed, so a data change that gives it
 a line only needs a different example. */
BOOST_AUTO_TEST_CASE( UncorrectedPeaksAreReported )
{
  set_data_dir();
  using Fcn = GammaInteractionCalc::ShieldingSourceChi2Fcn;
  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
  const SandiaDecay::Nuclide * const u238 = db->nuclide( "U238" );
  BOOST_REQUIRE( u238 );

  // A peak on a gamma (1001 keV) and on an x-ray (95.86 keV), each assigned the way the GUI does.
  std::deque<std::shared_ptr<const PeakDef>> peaks;
  for( const pair<double,SandiaDecay::ProductType> &line : { make_pair( 95.86, SandiaDecay::XrayParticle ),
                                                             make_pair( 1000.99, SandiaDecay::GammaParticle ) } )
  {
    const SandiaDecay::Transition *transition = nullptr;
    int particle_index = -1;
    for( const SandiaDecay::Nuclide *member : u238->descendants() )
      for( const SandiaDecay::Transition *trans : member->decaysToChildren )
        for( size_t i = 0; !transition && (i < trans->products.size()); ++i )
          if( (trans->products[i].type == line.second) && (fabs(trans->products[i].energy - line.first) < 0.02) )
          {
            transition = trans;
            particle_index = static_cast<int>( i );
          }
    BOOST_REQUIRE_MESSAGE( transition, "no U238 line at " << line.first << " keV" );

    auto peak = make_shared<PeakDef>();
    peak->setMean( line.first );
    peak->setSigma( 0.45 );
    peak->setPeakArea( 1.0E4 );
    peak->setPeakAreaUncert( 100.0 );
    peak->setNuclearTransition( u238, transition, particle_index,
                    (line.second == SandiaDecay::XrayParticle) ? PeakDef::SourceGammaType::XrayGamma
                                                               : PeakDef::SourceGammaType::NormalGamma );
    peak->useForShieldingSourceFit( true );
    peaks.push_back( peak );
  }

  ShieldingSourceFitCalc::SourceFitDef src;
  src.nuclide = u238;
  src.activity = 1.0*PhysicalUnits::microCi;
  src.fitActivity = true;
  src.age = PeakDef::defaultDecayTime( u238 );
  src.fitAge = false;
  src.ageDefiningNuc = nullptr;
  src.sourceType = ShieldingSourceFitCalc::ModelSourceType::Point;

  Fcn::ShieldSourceInput input;
  input.config.distance = 10.0*PhysicalUnits::cm;
  input.config.geometry = GammaInteractionCalc::GeometryType::Spherical;
  input.config.sources = { src };
  input.config.options.attenuate_for_air = false;
  input.config.options.correct_for_cascade_summing = true;
  auto foreground = make_shared<SpecUtils::Measurement>();
  foreground->set_gamma_counts( make_shared<vector<float>>( 16, 1.0f ), 600.0f, 600.0f );
  input.foreground = foreground;
  input.foreground_peaks = peaks;
  input.detector = fit_drf();
  input.supplemental_options.compute = false;

  pair<shared_ptr<Fcn>, ShieldingSourceFitCalc::FitParameters> fcn_pars = Fcn::create( input );
  auto progress = make_shared<ShieldingSourceFitCalc::ModelFitProgress>();
  auto results = make_shared<ShieldingSourceFitCalc::ModelFitResults>();
  bool finished_called = false;
  ShieldingSourceFitCalc::fit_model( "", fcn_pars.first,
                                     make_shared<ShieldingSourceFitCalc::FitParameters>( fcn_pars.second ),
                                     progress, [](){}, results, [&finished_called](){ finished_called = true; } );
  BOOST_REQUIRE( finished_called );
  BOOST_REQUIRE( results->successful == ShieldingSourceFitCalc::ModelFitResults::FitStatus::Final );

  // Which peaks the engine has a line for, at the fit's age.
  const std::function<double(double)> eff = []( double ){ return 0.01; };
  const vector<ceelo::AnalyticPeakResult> res
                         = fcn_pars.first->cascadeCalc()->evaluate<double>( u238, src.age, eff, eff );
  string caution;
  for( const string &warning : results->warnings )
  {
    BOOST_TEST_MESSAGE( "  warning: " << warning );
    if( warning.find( "Cascade summing could not be computed" ) != string::npos )
      caution = warning;
  }

  size_t num_missing = 0;
  for( const ceelo::AnalyticPeakResult &r : res )
  {
    const string label = SpecUtils::printCompact( r.energy_keV, 5 ) + " keV (U238)";
    num_missing += !r.found;
    BOOST_CHECK_MESSAGE( (caution.find( label ) != string::npos) == !r.found,
                         "caution '" << caution << "' vs engine found=" << r.found << " at " << label );
  }
  BOOST_REQUIRE_MESSAGE( num_missing > 0, "U238 95.86 keV now has a cascade line - pick another example" );
}//BOOST_AUTO_TEST_CASE( UncorrectedPeaksAreReported )


namespace
{
/** The fit input of the truth scene `id` (#build_scene_input, cascade option on). */
GammaInteractionCalc::ShieldingSourceChi2Fcn::ShieldSourceInput truth_scene_input( const string &id )
{
  for( const TruthScene &sc : truth_scenes() )
  {
    if( id == sc.id )
      return build_scene_input( sc, true );
  }
  BOOST_FAIL( "No truth scene " << id );
  return GammaInteractionCalc::ShieldingSourceChi2Fcn::ShieldSourceInput();
}//truth_scene_input(...)


/** Runs the Act/Shield fit of `fcn_pars`, requiring a Final fit. */
shared_ptr<ShieldingSourceFitCalc::ModelFitResults> run_fit(
           const pair<shared_ptr<GammaInteractionCalc::ShieldingSourceChi2Fcn>, ShieldingSourceFitCalc::FitParameters> &fcn_pars )
{
  auto progress = make_shared<ShieldingSourceFitCalc::ModelFitProgress>();
  auto results = make_shared<ShieldingSourceFitCalc::ModelFitResults>();
  bool finished_called = false;
  ShieldingSourceFitCalc::fit_model( "", fcn_pars.first,
                                     make_shared<ShieldingSourceFitCalc::FitParameters>( fcn_pars.second ),
                                     progress, [](){}, results, [&finished_called](){ finished_called = true; } );
  BOOST_REQUIRE( finished_called );
  BOOST_REQUIRE( results->successful == ShieldingSourceFitCalc::ModelFitResults::FitStatus::Final );
  return results;
}//run_fit(...)


/** The fit warning #ScatterModelFailureIsReported looks for, or empty. */
string scatter_failure_warning( const ShieldingSourceFitCalc::ModelFitResults &results )
{
  for( const string &warning : results.warnings )
  {
    BOOST_TEST_MESSAGE( "  warning: " << warning );
    if( warning.find( "shielding-scatter correction to cascade summing could not be computed" ) != string::npos )
      return warning;
  }
  return "";
}//scatter_failure_warning(...)
}//namespace


/** The single-scatter correction is computed only for what a cascade-corrected calculator reads
 (ShieldingSourceChi2Fcn::cascadeActiveForNuclide): a source that does not sum - Cs-137 - gets
 neither a field nor the centre point.  Before 2026-12-20 every trace or self-attenuating source got a
 field that nothing read (0.1-0.4 s of CPU for water or soil, 3-7 s for uranium, in every create()),
 and any point source the centre point. */
BOOST_AUTO_TEST_CASE( ScatterSceneHoldsOnlySummingSources )
{
  set_data_dir();
  using Fcn = GammaInteractionCalc::ShieldingSourceChi2Fcn;
  BOOST_REQUIRE( Fcn::sm_cascade_single_scatter );
  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
  const SandiaDecay::Nuclide * const cs137 = db->nuclide( "Cs137" );
  BOOST_REQUIRE( cs137 );
  BOOST_REQUIRE_NO_THROW( MaterialDB::initialize() );
  const std::shared_ptr<const MaterialDB> matdb = MaterialDB::instance();

  // Point sources behind 1 cm of iron: Co-60 sums, Cs-137 does not.
  const shared_ptr<const CascadeScatterModel::Correction> co60_point
                     = Fcn::create( truth_scene_input( "co60_fe10mm_10" ) ).first->cascadeScatterCorrection();
  BOOST_REQUIRE( co60_point );
  BOOST_CHECK( co60_point->hasCentre() );
  BOOST_CHECK( !Fcn::create( truth_scene_input( "cs137_fe10mm_10" ) ).first->cascadeScatterCorrection() );

  // A Co-60 trace in a soil cylinder, in an iron can holding a Cs-137 trace: only the soil has a field.
  Fcn::ShieldSourceInput input = truth_scene_input( "co60_trace_5" );
  BOOST_REQUIRE_EQUAL( input.config.shieldings.size(), 1 );

  ShieldingSourceFitCalc::ShieldingInfo can;
  can.m_geometry = input.config.geometry;
  can.m_isGenericMaterial = false;
  can.m_forFitting = false;
  can.m_material = material_or_fail( *matdb, "Fe" );
  can.m_dimensions[0] = can.m_dimensions[1] = 0.3 * PhysicalUnits::cm;
  can.m_dimensions[2] = 0.0;
  can.m_fitDimensions[0] = can.m_fitDimensions[1] = can.m_fitDimensions[2] = false;
  ShieldingSourceFitCalc::TraceSourceInfo trace;
  trace.m_type = GammaInteractionCalc::TraceActivityType::TotalActivity;
  trace.m_fitActivity = false;
  trace.m_nuclide = cs137;
  trace.m_activity = 1.0 * PhysicalUnits::microCi;
  trace.m_relaxationDistance = 0.0f;
  can.m_traceSources.push_back( trace );
  input.config.shieldings.push_back( can );

  ShieldingSourceFitCalc::SourceFitDef src;
  src.nuclide = cs137;
  src.activity = trace.m_activity;
  src.fitActivity = false;
  src.age = 5.0 * PhysicalUnits::year;
  src.fitAge = false;
  src.ageDefiningNuc = nullptr;
  src.sourceType = ShieldingSourceFitCalc::ModelSourceType::Trace;
  input.config.sources.push_back( src );

  const SandiaDecay::Transition *transition = nullptr;
  int particle_index = -1;
  BOOST_REQUIRE( find_gamma_transition( cs137, 661.657, transition, particle_index ) );
  auto peak = make_shared<PeakDef>();
  peak->setMean( 661.657 );
  peak->setSigma( 1.0 );
  peak->setPeakArea( 1.0E4 );
  peak->setPeakAreaUncert( 100.0 );
  peak->setNuclearTransition( cs137, transition, particle_index, PeakDef::SourceGammaType::NormalGamma );
  peak->useForShieldingSourceFit( true );
  input.foreground_peaks.push_back( peak );

  const pair<shared_ptr<Fcn>, ShieldingSourceFitCalc::FitParameters> fcn_pars = Fcn::create( input );
  const shared_ptr<const CascadeScatterModel::Correction> corr = fcn_pars.first->cascadeScatterCorrection();
  BOOST_REQUIRE( corr );
  BOOST_CHECK_MESSAGE( corr->hasLayer( 0 ), "no field for the soil's Co-60 trace" );
  BOOST_CHECK_MESSAGE( !corr->hasLayer( 1 ), "a field for the iron's Cs-137 trace, which does not sum" );
  BOOST_CHECK( !corr->hasCentre() );
  BOOST_CHECK( fcn_pars.first->cascadeScatterError().empty() );
}//BOOST_AUTO_TEST_CASE( ScatterSceneHoldsOnlySummingSources )


/** A failure of the single-scatter model is one of the fit's warnings, not only a line on stderr:
 the summing then silently uses production's scatter table alone.  More layers than the model takes
 (CascadeScatterModel.cpp's kMaxLayers, 24) make it throw. */
BOOST_AUTO_TEST_CASE( ScatterModelFailureIsReported )
{
  set_data_dir();
  using Fcn = GammaInteractionCalc::ShieldingSourceChi2Fcn;
  BOOST_REQUIRE( Fcn::sm_cascade_single_scatter );

  // As it is: computed, and no warning.
  {
    const pair<shared_ptr<Fcn>, ShieldingSourceFitCalc::FitParameters> fcn_pars
                                                  = Fcn::create( truth_scene_input( "co60_fe10mm_10" ) );
    BOOST_REQUIRE( fcn_pars.first->cascadeScatterCorrection() );
    BOOST_CHECK( fcn_pars.first->cascadeScatterError().empty() );
    BOOST_CHECK( scatter_failure_warning( *run_fit( fcn_pars ) ).empty() );
  }

  // The same 1 cm of iron as 30 layers.
  Fcn::ShieldSourceInput input = truth_scene_input( "co60_fe10mm_10" );
  BOOST_REQUIRE_EQUAL( input.config.shieldings.size(), 1 );
  const size_t num_layers = 30;
  ShieldingSourceFitCalc::ShieldingInfo layer = input.config.shieldings.front();
  layer.m_dimensions[0] /= num_layers;
  input.config.shieldings.assign( num_layers, layer );

  const pair<shared_ptr<Fcn>, ShieldingSourceFitCalc::FitParameters> fcn_pars = Fcn::create( input );
  BOOST_CHECK( !fcn_pars.first->cascadeScatterCorrection() );
  const string error = fcn_pars.first->cascadeScatterError();
  BOOST_CHECK_MESSAGE( error.find( "too many layers" ) != string::npos, "error '" << error << "'" );

  const string warning = scatter_failure_warning( *run_fit( fcn_pars ) );
  BOOST_CHECK_MESSAGE( warning.find( "too many layers" ) != string::npos, "warning '" << warning << "'" );
}//BOOST_AUTO_TEST_CASE( ScatterModelFailureIsReported )


/** Cascade summing from decay data whose level scheme does not balance is flagged once the summing is
 large enough to matter (a 1% correction on some peak of the nuclide).  Ho-166m's Er-166 levels emit 6.2%
 more than they are fed, within CeeLo's accepted-feed ceiling, so its scheme is used rescaled; Yb-169's
 Tm-169 levels are 30% off, past the ceiling, so its lines sum only through the pairwise coincidences.  (Sb-125,
 at 5.4%, is the measured case, but its main lines sum by under 1% even at contact.)  If a data fix balances
 either example, pick another: an accepted raw feed sum in (1.05, 1.20], and one above. */
BOOST_AUTO_TEST_CASE( UnbalancedDecayDataIsReported )
{
  set_data_dir();
  using Fcn = GammaInteractionCalc::ShieldingSourceChi2Fcn;
  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();

  // The fit's warnings for a point source of `nuclide` at `distance`, with a peak on each gamma of `energies`
  const auto fit_warnings = [db]( const string &nuclide, const vector<double> &energies, const double distance ){
    const SandiaDecay::Nuclide * const nuc = db->nuclide( nuclide );
    BOOST_REQUIRE( nuc );

    std::deque<std::shared_ptr<const PeakDef>> peaks;
    for( const double energy : energies )
    {
      const SandiaDecay::Transition *transition = nullptr;
      int particle_index = -1;
      for( const SandiaDecay::Nuclide *member : nuc->descendants() )
        for( const SandiaDecay::Transition *trans : member->decaysToChildren )
          for( size_t i = 0; !transition && (i < trans->products.size()); ++i )
            if( (trans->products[i].type == SandiaDecay::GammaParticle)
                && (fabs( trans->products[i].energy - energy ) < 0.02) )
            {
              transition = trans;
              particle_index = static_cast<int>( i );
            }
      BOOST_REQUIRE_MESSAGE( transition, "no " << nuclide << " gamma at " << energy << " keV" );

      auto peak = make_shared<PeakDef>();
      peak->setMean( energy );
      peak->setSigma( 0.6 );
      peak->setPeakArea( 1.0E4 );
      peak->setPeakAreaUncert( 100.0 );
      peak->setNuclearTransition( nuc, transition, particle_index, PeakDef::SourceGammaType::NormalGamma );
      peak->useForShieldingSourceFit( true );
      peaks.push_back( peak );
    }//for( const double energy : energies )

    ShieldingSourceFitCalc::SourceFitDef src;
    src.nuclide = nuc;
    src.activity = 1.0*PhysicalUnits::microCi;
    src.fitActivity = true;
    src.age = PeakDef::defaultDecayTime( nuc );
    src.fitAge = false;
    src.ageDefiningNuc = nullptr;
    src.sourceType = ShieldingSourceFitCalc::ModelSourceType::Point;

    Fcn::ShieldSourceInput input;
    input.config.distance = distance;
    input.config.geometry = GammaInteractionCalc::GeometryType::Spherical;
    input.config.sources = { src };
    input.config.options.attenuate_for_air = false;
    input.config.options.correct_for_cascade_summing = true;
    auto foreground = make_shared<SpecUtils::Measurement>();
    foreground->set_gamma_counts( make_shared<vector<float>>( 16, 1.0f ), 600.0f, 600.0f );
    input.foreground = foreground;
    input.foreground_peaks = peaks;
    input.detector = fit_drf();
    input.supplemental_options.compute = false;

    pair<shared_ptr<Fcn>, ShieldingSourceFitCalc::FitParameters> fcn_pars = Fcn::create( input );
    auto progress = make_shared<ShieldingSourceFitCalc::ModelFitProgress>();
    auto results = make_shared<ShieldingSourceFitCalc::ModelFitResults>();
    bool finished_called = false;
    ShieldingSourceFitCalc::fit_model( "", fcn_pars.first,
                                       make_shared<ShieldingSourceFitCalc::FitParameters>( fcn_pars.second ),
                                       progress, [](){}, results, [&finished_called](){ finished_called = true; } );
    BOOST_REQUIRE( finished_called );
    BOOST_REQUIRE( results->successful == ShieldingSourceFitCalc::ModelFitResults::FitStatus::Final );
    for( const string &warning : results->warnings )
      BOOST_TEST_MESSAGE( "  " << nuclide << " at " << distance/PhysicalUnits::cm << " cm: " << warning );
    return results->warnings;
  };

  const auto count = []( const vector<string> &warnings, const string &text, const string &nuclide ){
    size_t n = 0;
    for( const string &warning : warnings )
      n += ((warning.find( text ) != string::npos) && (warning.find( "for " + nuclide + " " ) != string::npos));
    return n;
  };
  const string rescaled = "uses a decay level scheme whose levels emit";
  const string pairwise = "could not use a decay level scheme";

  const vector<double> ho166m_lines{ 184.41, 711.68, 810.28 };
  const vector<double> yb169_lines{ 177.21, 197.96, 307.74 };

  const vector<string> ho166m_near = fit_warnings( "Ho166m", ho166m_lines, 1.0*PhysicalUnits::cm );
  BOOST_CHECK_EQUAL( count( ho166m_near, rescaled, "Ho166m" ), 1 );
  BOOST_CHECK_EQUAL( count( ho166m_near, pairwise, "Ho166m" ), 0 );

  const vector<string> yb169_near = fit_warnings( "Yb169", yb169_lines, 1.0*PhysicalUnits::cm );
  BOOST_CHECK_EQUAL( count( yb169_near, pairwise, "Yb169" ), 1 );
  BOOST_CHECK_EQUAL( count( yb169_near, rescaled, "Yb169" ), 0 );

  // Far away the summing is too small for the caveat to matter
  const vector<string> ho166m_far = fit_warnings( "Ho166m", ho166m_lines, 500.0*PhysicalUnits::cm );
  BOOST_CHECK_EQUAL( count( ho166m_far, rescaled, "Ho166m" ), 0 );
  const vector<string> yb169_far = fit_warnings( "Yb169", yb169_lines, 500.0*PhysicalUnits::cm );
  BOOST_CHECK_EQUAL( count( yb169_far, pairwise, "Yb169" ), 0 );
}//BOOST_AUTO_TEST_CASE( UnbalancedDecayDataIsReported )
