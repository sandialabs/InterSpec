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

/* The ENERGY AXIS of a generated CeeLo detector response, against direct Monte Carlo.

 A generated response stores ln eta(E) = ln(eps_FEP / K) at a greedy-thinned subset of a
 log-spaced backbone scan, PCHIP-interpolated in ln E (segmented at crystal K edges), and the
 angular / near-field shape at a handful of "shape energies", interpolated linearly in ln E.  This
 study asks whether those energies are enough: it runs Monte Carlo through the same descriptor at
 energies BETWEEN the stored nodes (and beyond the generated range) and records the response's
 answer beside it.  Nothing is judged here - every case writes raw CSV rows, and the analysis lives
 with the study's notes (scratch/<date>_energy_grid_study/), so a re-analysis costs seconds.

 Everything is opt-in: every case is a no-op unless --grid-out=<dir> is given.  Each output file
 ends with a "#complete" line; a probe file is appended row by row and a re-run skips the rows it
 already has, so a killed multi-hour run resumes where it stopped.

 Cases:
   FarFieldEnergyAxis - per detector: a far-field response as the GUI makes it (Balanced precision),
                        its raw backbone scan (<det>_scan.csv), the sampled legacy curve and the
                        flat-disk snapshot against the live response (<det>_sampled.csv, no MC), and
                        on-axis far-field Monte Carlo probes between and beyond the nodes
                        (<det>_far_probes.csv).
   NearShapeEnergy    - a General / Contact response for a few detectors, probed off axis and close
                        in at energies between its shape energies (<det>_near_probes.csv).
   MeasuredPoints     - detectors with measured calibration points: the response (over the range
                        the GUI would use) and direct Monte Carlo at each point's own geometry, and
                        k(E) grounded to all points and to leave-out subsets (<det>_points.csv).

 Arguments (after `--`): --datadir= --testfiledir= --grid-out=<dir>
   [--grid-detdir=<scratch/20261109_detector_copy>] [--grid-llnl=<scratch/20261210_LLNL_coinc_work_copy>]
   [--grid-only=<name substring>] [--grid-threads=N] [--grid-precision=<truth FEP rel. precision>]
   [--grid-max-cpu=<CPU-s per probe>] [--grid-emin=35 --grid-emax=3000] (the generated range)
   [--grid-tag=<suffix>] (appended to every output name, to keep variants apart)
   [--grid-scale-counts] (scan / shape-energy counts scaled to keep today's density over the range)
 */

#include "InterSpec_config.h"

#include <set>
#include <map>
#include <cmath>
#include <limits>
#include <memory>
#include <string>
#include <thread>
#include <vector>
#include <fstream>
#include <sstream>
#include <iomanip>
#include <iostream>
#include <algorithm>

#define BOOST_TEST_MODULE CeeLoEnergyGrid_suite
#include <boost/test/included/unit_test.hpp>

#include <rapidxml/rapidxml.hpp>

#include "SpecUtils/StringAlgo.h"
#include "SpecUtils/Filesystem.h"

#include "InterSpec/InterSpec.h"
#include "InterSpec/CeeLoUtils.h"
#include "InterSpec/PhysicalUnits.h"
#include "InterSpec/DetectorEfficiency.h"
#include "InterSpec/GammaInteractionCalc.h"
#include "InterSpec/DetectorPeakResponse.h"

#include "physics/FepWindow.h"
#include "io/ResponseKernel.h"
#include "io/DetectorResponse.h"
#include "io/ResponseGenerator.h"
#include "materials/Material.h"
#include "cross_sections/CrossSectionData.h"
#include "efficiency/EfficiencyCalculator.h"


using namespace std;
using namespace boost::unit_test;

namespace
{
  string g_data_dir, g_test_data_dir, g_out, g_only, g_tag;
  string g_det_dir = "/workspaces/project/scratch/20261109_detector_copy";
  string g_llnl_dir = "/workspaces/project/scratch/20261210_LLNL_coinc_work_copy";
  unsigned g_threads = 6;
  double g_precision = 0.0015;  //truth MC: target FEP fractional precision
  double g_max_cpu = 150.0;     //truth MC: CPU-s cap per probe
  double g_emin = 35.0, g_emax = 3000.0;  //the generated range (CeeLo's defaults)
  bool g_scale_counts = false;  //keep today's per-ln(E) grid density over [g_emin, g_emax]
  bool g_new_grid = false;      //the grid InterSpec now generates on (CeeLoUtils::setMonteCarloEnergyGrid)

  struct Fixture
  {
    Fixture()
    {
      const int argc = framework::master_test_suite().argc;
      char ** const argv = framework::master_test_suite().argv;
      for( int i = 1; i < argc; ++i )
      {
        const string arg = argv[i];
        const auto value = [&arg]( const string &key, string &dest ) -> bool {
          if( !SpecUtils::istarts_with( arg, key ) )
            return false;
          dest = arg.substr( key.size() );
          return true;
        };
        string v;
        if( value( "--datadir=", g_data_dir ) || value( "--testfiledir=", g_test_data_dir )
            || value( "--grid-out=", g_out ) || value( "--grid-only=", g_only )
            || value( "--grid-detdir=", g_det_dir ) || value( "--grid-llnl=", g_llnl_dir )
            || value( "--grid-tag=", g_tag ) )
          continue;
        if( value( "--grid-threads=", v ) )
          g_threads = static_cast<unsigned>( std::max( 1, std::stoi( v ) ) );
        else if( value( "--grid-precision=", v ) )
          g_precision = std::stod( v );
        else if( value( "--grid-max-cpu=", v ) )
          g_max_cpu = std::stod( v );
        else if( value( "--grid-emin=", v ) )
          g_emin = std::stod( v );
        else if( value( "--grid-emax=", v ) )
          g_emax = std::stod( v );
        else if( arg == "--grid-scale-counts" )
          g_scale_counts = true;
        else if( arg == "--grid-new" )
          g_new_grid = true;
      }//for( loop over arguments )

      if( !g_data_dir.empty() )
        InterSpec::setStaticDataDirectory( g_data_dir );
      if( !g_out.empty() )
        SpecUtils::create_directory( g_out );
    }//Fixture()
  };//struct Fixture


  /** One study detector: a geometry, and optionally a DRF carrying measured points. */
  struct GridDet
  {
    string name;
    string geom_path;   //CeeLo geometry XML; empty to take the geometry from `drf_path`
    string drf_path;    //DRF with measured points (MeasuredPoints case); may be empty
    bool far_probes;    //run FarFieldEnergyAxis for it
    int near_profile;   //0: none, 1: General, 2: Contact (NearShapeEnergy)
  };//struct GridDet


  vector<GridDet> study_detectors()
  {
    const auto geom = []( const string &n ) {
      return SpecUtils::append_path( SpecUtils::append_path( g_det_dir, n ), n + ".geometry.xml" );
    };
    const auto s2 = []( const string &n ) {
      return SpecUtils::append_path( SpecUtils::append_path( g_det_dir, n ), n + ".s2-userfit.drf.xml" );
    };
    const string mch2 = SpecUtils::append_path( SpecUtils::append_path( g_llnl_dir, "drf" ), "MCH2.final.drf.xml" );

    return {
      { "NaI_3x3",            geom("NaI_3x3"),            "",                       true,  1 },
      { "NaI_1x1",            geom("NaI_1x1"),            "",                       true,  0 },
      { "IdentiFINDER-NGH",   geom("IdentiFINDER-NGH"),   s2("IdentiFINDER-NGH"),   true,  0 },
      { "MCH2",               "",                         mch2,                     true,  2 },
      { "HPGe-Coax_40pct",    geom("HPGe-Coax_40pct"),    "",                       true,  0 },
      { "MicroDetective",     geom("MicroDetective"),     s2("MicroDetective"),     true,  0 },
      { "HPGe-Planar_50pct",  geom("HPGe-Planar_50pct"),  "",                       true,  2 },
      { "SRM50-LaBr3",        geom("SRM50-LaBr3"),        "",                       true,  0 },
      { "D3S",                geom("D3S"),                s2("D3S"),                true,  0 },
      { "Kromek-GR1-CZT",     geom("Kromek-GR1-CZT"),     s2("Kromek-GR1-CZT"),     true,  1 },
      { "M400_25cm",          geom("M400_25cm"),          s2("M400_25cm"),          true,  0 },
      { "Kromek-D5-LLNL",     geom("Kromek-D5-LLNL"),     "",                       true,  0 },
      { "RadEye",             geom("RadEye"),             "",                       true,  0 },
      // Measured points only
      { "CZT_1.5x2x2cm",      geom("CZT_1.5x2x2cm"),      s2("CZT_1.5x2x2cm"),      false, 0 },
      { "CZT_1x1x1cm",        geom("CZT_1x1x1cm"),        s2("CZT_1x1x1cm"),        false, 0 },
      { "Detective",          geom("Detective"),          s2("Detective"),          false, 0 },
      { "Detective-EX",       geom("Detective-EX"),       s2("Detective-EX"),       false, 0 },
      { "Detective-EX100",    geom("Detective-EX100"),    s2("Detective-EX100"),    false, 0 }
    };
  }//study_detectors()


  bool selected( const GridDet &det )
  {
    return g_only.empty() || SpecUtils::icontains( det.name, g_only );
  }


  string read_file( const string &path )
  {
    ifstream in( path.c_str(), ios::binary );
    if( !in )
      throw runtime_error( "Could not open '" + path + "'" );
    stringstream ss;
    ss << in.rdbuf();
    return ss.str();
  }//read_file(...)


  shared_ptr<DetectorPeakResponse> load_drf( const string &path )
  {
    string data = read_file( path );
    data.push_back( '\0' );
    rapidxml::xml_document<char> doc;
    doc.parse<rapidxml::parse_default>( &data[0] );
    const rapidxml::xml_node<char> *node = doc.first_node( "DetectorPeakResponse" );
    if( !node )
      throw runtime_error( "No DetectorPeakResponse in '" + path + "'" );
    shared_ptr<DetectorPeakResponse> drf = make_shared<DetectorPeakResponse>();
    drf->fromXml( node );
    return drf;
  }//load_drf(...)


  ceelo::GeometryDescriptor load_geometry( const GridDet &det )
  {
    ceelo::GeometryDescriptor gd;
    if( !det.geom_path.empty() )
    {
      gd = ceelo::GeometryDescriptor::from_xml_string( read_file( det.geom_path ) );
    }else
    {
      const shared_ptr<DetectorPeakResponse> drf = load_drf( det.drf_path );
      if( !drf->geometry() )
        throw runtime_error( det.drf_path + " carries no geometry" );
      gd = *drf->geometry();
    }

    const vector<ceelo::GeometryProblem> problems = gd.problems();
    if( !problems.empty() )
      throw runtime_error( det.name + ": invalid geometry (" + ceelo::to_string( problems.front() ) + ")" );
    return gd;
  }//load_geometry(...)


  /** `<out>/<det>_<what>`, with any `--grid-tag=` inserted before the extension. */
  string out_path( const string &det, const string &what )
  {
    string name = det + "_" + what;
    if( !g_tag.empty() )
      name.insert( std::min( name.size(), name.rfind( '.' ) ), "_" + g_tag );
    return SpecUtils::append_path( g_out, name );
  }


  /** Whether `path` was written to completion (ends with a "#complete" line). */
  bool file_complete( const string &path )
  {
    ifstream in( path.c_str() );
    string line, last;
    while( std::getline( in, line ) )
    {
      if( !line.empty() )
        last = line;
    }
    return (last == "#complete");
  }//file_complete(...)


  /** The keys (first two columns, "region,energy") of the rows an earlier run already wrote. */
  set<string> rows_done( const string &path )
  {
    set<string> done;
    ifstream in( path.c_str() );
    string line;
    while( std::getline( in, line ) )
    {
      if( line.empty() || (line[0] == '#') || SpecUtils::istarts_with( line, "key" ) )
        continue;
      done.insert( line.substr( 0, line.find( ',' ) ) );
    }
    return done;
  }//rows_done(...)


  /** The generation options InterSpec's "Location Support" uses with its Balanced precision; with
   --grid-new and a geometry, on the energy grid it now generates on. */
  ceelo::GenerationOptions gui_options( const ceelo::ResponseProfile profile, const double e_min,
                                        const double e_max, const ceelo::GeometryDescriptor *gd = nullptr )
  {
    ceelo::GenerationOptions opts;
    opts.profile = profile;
    opts.node_fep_precision = 0.003;
    opts.precision_profile = ceelo::PrecisionProfile::RelaxMild;
    opts.e_min_keV = e_min;
    opts.e_max_keV = e_max;
    opts.num_threads = g_threads;
    opts.base_seed = 1;

    // --grid-scale-counts: the counts that give today's density (CeeLo's defaults over [35, 3000]
    //  keV) over this range - an estimate of what a wider range costs before the generator has a
    //  density-based grid.  The greedy node cap goes to the scan size, so tolerance alone decides.
    if( g_scale_counts )
    {
      const ceelo::GenerationOptions defaults;
      const double ln_ref = std::log( 3000.0 / 35.0 ), ln_new = std::log( e_max / e_min );
      opts.n_energy_scan = static_cast<int>( std::ceil( (defaults.n_energy_scan - 1) * ln_new / ln_ref ) ) + 1;
      opts.n_shape_energies = static_cast<int>( std::ceil( (defaults.n_shape_energies - 1) * ln_new / ln_ref ) ) + 1;
      opts.n_energy_nodes = opts.n_energy_scan;
    }

    if( g_new_grid && gd )
      CeeLoUtils::setMonteCarloEnergyGrid( opts, *gd, e_min, e_max );
    return opts;
  }//gui_options(...)


  /** The response for `key`: read back from an earlier run, or generated (and saved). */
  shared_ptr<ceelo::DetectorResponse> response_for( const string &det, const string &key,
                                                    const ceelo::GeometryDescriptor &gd,
                                                    ceelo::GenerationOptions opts,
                                                    ceelo::GenerationStats *stats )
  {
    const string path = out_path( det, key + "_response.xml" );
    if( SpecUtils::is_file( path ) && (!stats || file_complete( out_path( det, key + "_stats.csv" ) )) )
    {
      cerr << "[" << det << "] reading " << path << endl;
      return ceelo::DetectorResponse::from_xml_string( read_file( path ) );
    }

    ceelo::GenerationStats local_stats;
    opts.stats_out = stats ? stats : &local_stats;
    opts.detector_name = det;
    double last_frac = -1.0;
    opts.progress = [&last_frac, &det]( const double frac, const string &stage ){
      if( frac - last_frac >= 0.05 )
      {
        last_frac = frac;
        cerr << "  [" << det << "] " << static_cast<int>( 100*frac ) << "% " << stage << endl;
      }
    };

    cerr << "[" << det << "] generating " << key << " ("
         << ceelo::ResponseGenerator::plan_nodes( gd, opts ).total() << " nodes planned)" << endl;
    const shared_ptr<ceelo::DetectorResponse> resp = ceelo::ResponseGenerator::generate( gd, opts );
    opts.stats_out = nullptr;

    {
      ofstream out( path.c_str() );
      out << resp->to_xml_string();
    }

    // Every node's raw outcome: the scan the stored grid was selected and smoothed from
    const ceelo::GenerationStats &st = *(stats ? stats : &local_stats);
    ofstream csv( out_path( det, key + "_stats.csv" ).c_str() );
    csv << "stage,energy_keV,d_cm,cos_theta,eps_fep,fep_rel_prec,eps_tot,tot_rel_prec,events,cpu_s,stop\n";
    csv << setprecision( 10 );
    for( const ceelo::NodeStat &n : st.nodes )
      csv << n.stage << "," << n.energy_keV << "," << n.d_cm << "," << n.cos_theta << ","
          << n.eps_fep << "," << n.fep_rel_prec << "," << n.eps_tot << "," << n.tot_rel_prec << ","
          << n.events << "," << n.cpu_s << "," << static_cast<int>( n.stop ) << "\n";
    csv << "#complete\n";
    cerr << "[" << det << "] generated " << key << ": " << st.nodes.size() << " nodes, "
         << st.total_cpu_s << " CPU-s" << endl;

    return resp;
  }//response_for(...)


  struct McPoint
  {
    double fep = 0.0, fep_sig = 0.0, tot = 0.0, tot_sig = 0.0;
    uint64_t events = 0;
    double cpu_s = 0.0;
    int stop = 0;
  };//struct McPoint


  /** Direct Monte Carlo through `gd`, configured exactly as the generator's nodes are (the
   descriptor's detector side and the default FEP window; no general cone in front of the face). */
  McPoint run_mc( const ceelo::GeometryDescriptor &gd, const Eigen::Vector3d &src, const double energy,
                  const double precision, const uint64_t seed )
  {
    vector<unique_ptr<ceelo::Material>> owned;
    ceelo::EfficiencyCalculator calc;
    ceelo::ResponseGenerator::configure_calculator( calc, gd, owned );
    calc.set_fep_window_keV( ceelo::kDefaultFepWindowKeV );
    calc.set_point_source( src );

    ceelo::SimulationConfig cfg;
    cfg.energy_keV = energy;
    cfg.termination.target_fep_rel_precision = precision;
    cfg.termination.max_events = 400000000;
    cfg.termination.max_cpu_seconds = g_max_cpu;
    cfg.termination.max_wall_seconds = 10.0 * g_max_cpu / g_threads;
    cfg.termination.min_events = 20000;
    cfg.num_threads = g_threads;
    cfg.batch_size = std::max<uint64_t>( 2000, 20000 / g_threads );
    cfg.seed = seed;

    const ceelo::EfficiencyResult r = calc.compute( cfg );
    McPoint p;
    p.fep = r.full_energy_peak_efficiency;
    p.fep_sig = r.fep_uncertainty;
    p.tot = r.total_efficiency;
    p.tot_sig = r.total_uncertainty;
    p.events = r.num_events_simulated;
    p.cpu_s = r.cpu_time_seconds;
    p.stop = static_cast<int>( r.stop_reason );
    return p;
  }//run_mc(...)


  /** The generator's far-field node position (crystal-face frame): on axis at max(10 a, 10 cm). */
  Eigen::Vector3d generator_far_position( const ceelo::GeometryDescriptor &gd )
  {
    const double d_far = std::max( 10.0 * gd.transverse_half_extent(), 10.0 );
    return Eigen::Vector3d( 0.0, 0.0, -d_far );
  }


  /** K edges (keV) of every element of every material in `gd` other than the crystal's, within
   [lo, hi] - the edges a passive layer puts into the kernel. */
  vector<double> passive_edges( const ceelo::GeometryDescriptor &gd, const double lo, const double hi )
  {
    set<double> edges;
    const ceelo::CrossSectionData &db = ceelo::CrossSectionData::instance();
    for( size_t i = 0; i < gd.materials.size(); ++i )
    {
      if( static_cast<int>(i) == gd.crystal_material_index )
        continue;
      for( const ceelo::MaterialComponent &c : gd.materials[i].composition )
      {
        const ceelo::FluorescenceData * const f = db.fluorescence( c.Z );
        if( f && (f->k_edge_keV >= lo) && (f->k_edge_keV <= hi) )
          edges.insert( std::round( 1000.0 * f->k_edge_keV ) / 1000.0 );
      }
    }
    return vector<double>( begin(edges), end(edges) );
  }//passive_edges(...)


  /** (region, energy) probe list for the on-axis far-field study; see the file comment. */
  vector<pair<string,double>> far_probe_energies( const ceelo::GeometryDescriptor &gd )
  {
    vector<pair<string,double>> probes;

    // P1: quarter points of every interval of today's backbone scan (CeeLo's default range and
    //  count), carried on at the same spacing down to 18 keV and up to 3.3 MeV.
    const ceelo::GenerationOptions base = gui_options( ceelo::ResponseProfile::FarField, 35.0, 3000.0 );
    const double ratio = std::pow( base.e_max_keV / base.e_min_keV, 1.0 / (base.n_energy_scan - 1) );
    vector<double> scan;
    for( double e = base.e_min_keV; e > 18.0; e /= ratio )
      scan.push_back( e );
    for( double e = base.e_min_keV * ratio; e < 3300.0*ratio; e *= ratio )
      scan.push_back( e );
    std::sort( begin(scan), end(scan) );
    for( size_t i = 0; (i + 1) < scan.size(); ++i )
    {
      for( const double f : { 0.0, 0.25, 0.5, 0.75 } )
      {
        const double e = scan[i] * std::pow( scan[i+1]/scan[i], f );
        if( (e >= 18.0) && (e <= 3300.0) )
          probes.push_back( { "P1", e } );
      }
    }

    // P2: zooms on the regions in question
    for( double e = 18.0; e <= 50.0; e *= 1.025 )
      probes.push_back( { "P2lo", e } );
    for( double e = 70.0; e <= 135.0; e *= 1.02 )
      probes.push_back( { "P2a", e } );
    for( double e = 150.0; e <= 230.0; e *= 1.02 )
      probes.push_back( { "P2b", e } );

    // ... and either side of every K edge, of the crystal and of the passive materials
    vector<double> edges = gd.crystal_k_edges( 15.0, 3000.0 );
    for( const double e : passive_edges( gd, 15.0, 3000.0 ) )
      edges.push_back( e );
    for( const double edge : edges )
    {
      for( const double off : { -0.03, -0.01, -0.003, 0.003, 0.01, 0.03 } )
        probes.push_back( { "P2edge", edge * (1.0 + off) } );
    }

    // P3: past the generated range
    for( double e = 3000.0*1.08; e <= 10000.0; e *= 1.08 )
      probes.push_back( { "P3", e } );

    return probes;
  }//far_probe_energies(...)


  string key_of( const string &region, const double energy )
  {
    char buf[64];
    snprintf( buf, sizeof(buf), "%s@%.4f", region.c_str(), energy );
    return buf;
  }


  /** Model columns at a position: FEP value, sigma, model-sigma, flag; total value, sigma, flag. */
  string model_columns( const ceelo::DetectorResponse &resp, const double energy,
                        const Eigen::Vector3d &pos, const ceelo::ApertureQuadrature &q )
  {
    const ceelo::EffResult fep = resp.eps_fep_at( energy, pos, q );
    const ceelo::EffResult tot = resp.eps_total_at( energy, pos, q );
    stringstream ss;
    ss << setprecision( 10 ) << fep.value << "," << fep.sigma << "," << fep.sigma_model << ","
       << ceelo::to_string( fep.flag ) << "," << tot.value << "," << tot.sigma << ","
       << ceelo::to_string( tot.flag ) << ","
       << resp.kernel_K( energy, q, ceelo::MuChoice::Total ) << ","
       << resp.kernel_K( energy, q, ceelo::MuChoice::NoRayleigh ) << ","
       << ((q.omega_frac_active > 0.0) ? (resp.kernel_transmitted( energy, q ) / q.omega_frac_active) : 0.0);
    return ss.str();
  }//model_columns(...)

  const char * const sm_model_header
    = "model_fep,model_fep_sig,model_fep_sig_model,model_fep_flag,model_tot,model_tot_sig,"
      "model_tot_flag,K_fep,K_nors,front_transmission";

  const char * const sm_mc_header = "mc_fep,mc_fep_sig,mc_tot,mc_tot_sig,events,cpu_s,stop";

  string mc_columns( const McPoint &p )
  {
    stringstream ss;
    ss << setprecision( 10 ) << p.fep << "," << p.fep_sig << "," << p.tot << "," << p.tot_sig << ","
       << p.events << "," << p.cpu_s << "," << p.stop;
    return ss.str();
  }


  /** No MC: the legacy curve (setLegacyEfficiencyFromResponse) and the flat-disk snapshot
   (flatDiskSnapshotAt) against the live response they stand in for, on a fine grid. */
  void write_sampled_curves( const string &det, const shared_ptr<const ceelo::DetectorResponse> &resp,
                             const ceelo::GeometryDescriptor &gd )
  {
    const string path = out_path( det, "sampled.csv" );
    if( file_complete( path ) )
      return;

    shared_ptr<DetectorPeakResponse> drf = make_shared<DetectorPeakResponse>( det, "" );
    CeeLoUtils::setLegacyEfficiencyFromResponse( *drf, resp );
    drf->setGeometry( make_shared<const ceelo::GeometryDescriptor>( gd ) );
    drf->setCeeloResponse( resp );

    const double snap_dist = 25.0 * PhysicalUnits::cm;
    const shared_ptr<const DetectorPeakResponse> snapshot = CeeLoUtils::flatDiskSnapshotAt( drf, snap_dist );
    const bool have_snapshot = snapshot && (snapshot != drf) && !snapshot->ceeloResponse();

    ofstream csv( path.c_str() );
    csv << "energy_keV,live_intrinsic,legacy_intrinsic,live_flag,live_abs_25cm,snapshot_abs_25cm,"
           "legacy_lower_keV,legacy_upper_keV\n" << setprecision( 10 );
    for( double e = 18.0; e <= 11000.0; e *= 1.0025 )
    {
      const DetectorPeakResponse::EffEval live = drf->intrinsicEfficiencyEval( static_cast<float>(e) );
      const double legacy = drf->farFieldIntrinsicEfficiency( static_cast<float>(e) );
      const double live_abs = drf->efficiency( static_cast<float>(e), snap_dist );
      const double snap_abs = have_snapshot ? snapshot->efficiency( static_cast<float>(e), snap_dist ) : 0.0;
      csv << e << "," << live.value << "," << legacy << "," << DetectorPeakResponse::effFlagName( live.flag )
          << "," << live_abs << "," << snap_abs << "," << drf->lowerEnergy() << "," << drf->upperEnergy() << "\n";
    }
    csv << "#complete\n";
  }//write_sampled_curves(...)


  /** Direct-MC results already computed for a detector, keyed by probe and precision.  The truth
   does not depend on the response under test, so a variant (another range, another grid - see
   --grid-tag) re-scores the same Monte Carlo instead of re-running it. */
  class TruthCache
  {
  public:
    TruthCache( const string &det, const string &kind )
      : m_path( SpecUtils::append_path( g_out, det + "_" + kind + "_truth.csv" ) )
    {
      ifstream in( m_path.c_str() );
      string line;
      while( std::getline( in, line ) )
      {
        const size_t pos = line.find( ',' );
        if( (pos != string::npos) && !line.empty() && (line[0] != '#') )
          m_rows[line.substr( 0, pos )] = line.substr( pos + 1 );
      }
    }

    /** The MC columns (#mc_columns) for the probe; runs it, and records it, if not cached. */
    string get( const string &key, const ceelo::GeometryDescriptor &gd, const Eigen::Vector3d &pos,
                const double energy, const double precision, const uint64_t seed )
    {
      char prec[32];
      snprintf( prec, sizeof(prec), "|%.5g", precision );
      const string full_key = key + prec;
      const map<string,string>::const_iterator iter = m_rows.find( full_key );
      if( iter != m_rows.end() )
        return iter->second;

      const string cols = mc_columns( run_mc( gd, pos, energy, precision, seed ) );
      ofstream out( m_path.c_str(), ios::app );
      out << full_key << "," << cols << endl;
      m_rows[full_key] = cols;
      return cols;
    }

  private:
    string m_path;
    map<string,string> m_rows;
  };//class TruthCache


  /** Appends a probe's row (model + MC) unless an earlier run wrote it; `index` seeds the MC. */
  void probe_row( ofstream &csv, const set<string> &done, TruthCache &truth, const string &key,
                  const string &prefix_cols, const ceelo::GeometryDescriptor &gd,
                  const ceelo::DetectorResponse &resp, const double energy, const Eigen::Vector3d &pos,
                  const ceelo::ApertureQuadrature &q, const double precision, const uint64_t index )
  {
    if( done.count( key ) )
      return;
    const string mc = truth.get( key, gd, pos, energy, precision, 900000001ull + 7919ull * index );
    csv << key << "," << prefix_cols << "," << setprecision( 10 ) << energy << ","
        << model_columns( resp, energy, pos, q ) << "," << mc << endl;
  }//probe_row(...)
}//namespace

BOOST_GLOBAL_FIXTURE( Fixture );


/* Per detector: the far-field response, its scan, its sampled curves, and on-axis far-field probes. */
BOOST_AUTO_TEST_CASE( FarFieldEnergyAxis )
{
  if( g_out.empty() )
  {
    BOOST_TEST_MESSAGE( "FarFieldEnergyAxis: skipped (needs --grid-out=<dir>)" );
    return;
  }

  for( const GridDet &det : study_detectors() )
  {
    if( !det.far_probes || !selected( det ) )
      continue;

    const ceelo::GeometryDescriptor gd = load_geometry( det );
    ceelo::GenerationStats stats;
    const ceelo::GenerationOptions opts = gui_options( ceelo::ResponseProfile::FarField, g_emin, g_emax, &gd );
    const shared_ptr<ceelo::DetectorResponse> resp = response_for( det.name, "far", gd, opts, &stats );
    BOOST_REQUIRE( resp );

    write_sampled_curves( det.name, resp, gd );

    // What the response stored, for the analysis to mark
    {
      ofstream info( out_path( det.name, "far_grid.csv" ).c_str() );
      info << "what,energy_keV\n" << setprecision( 10 );
      for( const double e : resp->eta_fep.energies_keV )
        info << "eta_node," << e << "\n";
      for( const double e : resp->eta_fep.edges_keV )
        info << "crystal_edge," << e << "\n";
      for( const double e : passive_edges( gd, 15.0, 3000.0 ) )
        info << "passive_edge," << e << "\n";
      for( const double e : ceelo::ResponseGenerator::backbone_scan_energies( gd, opts ) )
        info << "scan," << e << "\n";
      for( const double e : resp->tot_eff.b_energies_keV )
        info << "b_knot," << e << "\n";
      info << "tot_tier," << static_cast<int>( resp->tot_eff.tier ) << "\n";
      info << "valid_min," << resp->provenance.valid_e_min_keV << "\n";
      info << "valid_max," << resp->provenance.valid_e_max_keV << "\n";
      info << "far_distance_cm," << -generator_far_position( gd ).z() << "\n";
      info << "#complete\n";
    }

    const Eigen::Vector3d far_pos = generator_far_position( gd );
    const ceelo::ApertureQuadrature q_far = resp->make_quadrature( far_pos );

    // The raw backbone scan beside the stored model at the same energies: what the node selection
    //  and smoothing did to the data they were made from (no MC)
    {
      ifstream in( out_path( det.name, "far_stats.csv" ).c_str() );
      ofstream scan( out_path( det.name, "far_scan.csv" ).c_str() );
      scan << "energy_keV,eps_fep,fep_rel_prec,eps_tot,tot_rel_prec," << sm_model_header << "\n";
      string line;
      while( std::getline( in, line ) )
      {
        vector<string> f;
        SpecUtils::split( f, line, "," );
        if( (f.size() < 8) || (f[0] != "1") )
          continue;  //header, sentinel, or not a backbone node
        const double e = std::stod( f[1] );
        scan << f[1] << "," << f[4] << "," << f[5] << "," << f[6] << "," << f[7] << ","
             << model_columns( *resp, e, far_pos, q_far ) << "\n";
      }
      scan << "#complete\n";
    }

    const string path = out_path( det.name, "far_probes.csv" );
    if( file_complete( path ) )
      continue;
    const set<string> done = rows_done( path );
    const bool fresh = done.empty();
    ofstream csv( path.c_str(), ios::app );
    if( fresh )
      csv << "key,region,energy_keV," << sm_model_header << "," << sm_mc_header << endl;

    TruthCache truth( det.name, "far" );
    const vector<pair<string,double>> probes = far_probe_energies( gd );
    cerr << "[" << det.name << "] " << probes.size() << " far-field probes (" << done.size() << " done)" << endl;
    for( size_t i = 0; i < probes.size(); ++i )
    {
      const string key = key_of( probes[i].first, probes[i].second );
      // Truth at the requested precision through 1 MeV - where the structure in question is - and
      //  looser above it, where high-energy histories are expensive and eta is smooth
      const double prec = (probes[i].first == "P3") ? std::max( g_precision, 0.003 )
                          : ((probes[i].second > 1000.0) ? std::max( g_precision, 0.0025 ) : g_precision);
      probe_row( csv, done, truth, key, probes[i].first, gd, *resp, probes[i].second, far_pos, q_far, prec, i );
    }
    csv << "#complete" << endl;
  }//for( loop over detectors )
}//BOOST_AUTO_TEST_CASE( FarFieldEnergyAxis )


/* A near-field profile response, probed off axis and close in between its shape energies. */
BOOST_AUTO_TEST_CASE( NearShapeEnergy )
{
  if( g_out.empty() )
  {
    BOOST_TEST_MESSAGE( "NearShapeEnergy: skipped (needs --grid-out=<dir>)" );
    return;
  }

  for( const GridDet &det : study_detectors() )
  {
    if( !det.near_profile || !selected( det ) )
      continue;

    const ceelo::GeometryDescriptor gd = load_geometry( det );
    const ceelo::ResponseProfile profile = (det.near_profile == 2) ? ceelo::ResponseProfile::Contact
                                                                   : ceelo::ResponseProfile::General;
    const ceelo::GenerationOptions opts = gui_options( profile, g_emin, g_emax, &gd );
    ceelo::GenerationStats stats;
    const shared_ptr<ceelo::DetectorResponse> resp = response_for( det.name, "near", gd, opts, &stats );
    BOOST_REQUIRE( resp );
    BOOST_REQUIRE( !resp->near_field.empty() );

    {
      ofstream info( out_path( det.name, "near_grid.csv" ).c_str() );
      info << "what,energy_keV\n" << setprecision( 10 );
      for( const double e : resp->near_field.energies_keV )
        info << "shape_energy," << e << "\n";
      for( const double e : resp->eta_fep.energies_keV )
        info << "eta_node," << e << "\n";
      for( const double e : resp->eta_fep.edges_keV )
        info << "crystal_edge," << e << "\n";
      info << "#complete\n";
    }

    const string path = out_path( det.name, "near_probes.csv" );
    if( file_complete( path ) )
      continue;
    const set<string> done = rows_done( path );
    const bool fresh = done.empty();
    ofstream csv( path.c_str(), ios::app );
    if( fresh )
      csv << "key,position,cos_theta,d_cm,d_over_a,energy_keV," << sm_model_header << "," << sm_mc_header << endl;

    // Energies: each shape energy, and three between each adjacent pair
    const vector<double> &shape_e = resp->near_field.energies_keV;
    vector<double> energies;
    for( size_t i = 0; i < shape_e.size(); ++i )
    {
      energies.push_back( shape_e[i] );
      if( (i + 1) < shape_e.size() )
      {
        for( const double f : { 0.25, 0.5, 0.75 } )
          energies.push_back( shape_e[i] * std::pow( shape_e[i+1]/shape_e[i], f ) );
      }
    }
    // ... and either side of each crystal edge inside the range
    for( const double edge : gd.crystal_k_edges( shape_e.front(), shape_e.back() ) )
    {
      energies.push_back( 0.99 * edge );
      energies.push_back( 1.01 * edge );
      energies.push_back( 1.1 * edge );
    }
    // ... and past the highest shape energy, where the shapes are held (a coarse grid's high end)
    const double held_above = shape_e.back();
    for( const double e : { 4000.0, 6000.0, 9000.0 } )
    {
      if( (e > 1.2*held_above) && (e <= resp->provenance.valid_e_max_keV) )
        energies.push_back( e );
    }
    std::sort( begin(energies), end(energies) );

    // Positions (name, cos theta, distance in units of a from the crystal-face origin; 0 = far)
    const double a = gd.transverse_half_extent();
    const vector<tuple<string,double,double>> positions = {
      { "ax_0.3a", 1.0, 0.3 }, { "ax_1a", 1.0, 1.0 }, { "ct0.5_far", 0.5, 0.0 },
      { "ct0.5_1.5a", 0.5, 1.5 }, { "ct0.1_far", 0.1, 0.0 }, { "ct0.1_1.5a", 0.1, 1.5 }
    };
    const ceelo::GeometryDescriptor::Envelope env = gd.outer_envelope();

    TruthCache truth( det.name, "near" );
    uint64_t index = 0;
    for( const tuple<string,double,double> &p : positions )
    {
      const double ct = std::get<1>( p );
      const Eigen::Vector3d u = ceelo::source_position( 1.0, ct, 0.0 );
      double d = (std::get<2>( p ) > 0.0) ? (std::get<2>( p ) * a) : std::max( 10.0 * a, 10.0 );
      d = std::max( d, env.exit_distance_cm( u ) + 0.2 );  //stay outside the detector
      const Eigen::Vector3d pos = ceelo::source_position( d, ct, 0.0 );
      const ceelo::ApertureQuadrature q = resp->make_quadrature( pos );

      stringstream prefix;
      prefix << std::get<0>( p ) << "," << ct << "," << d << "," << (d / a);
      for( const double e : energies )
      {
        // Looser past the held shapes: histories there cost several times more, for a coarse estimate
        const double prec = std::max( g_precision, (e > 1.2*held_above) ? 0.005 : 0.003 );
        probe_row( csv, done, truth, key_of( std::get<0>( p ), e ), prefix.str(), gd, *resp, e, pos, q,
                   prec, 100000 + index );
        ++index;
      }
    }//for( loop over positions )
    csv << "#complete" << endl;
  }//for( loop over detectors )
}//BOOST_AUTO_TEST_CASE( NearShapeEnergy )


/* Measured calibration points: the response and direct MC at each point, and leave-out groundings. */
BOOST_AUTO_TEST_CASE( MeasuredPoints )
{
  if( g_out.empty() )
  {
    BOOST_TEST_MESSAGE( "MeasuredPoints: skipped (needs --grid-out=<dir>)" );
    return;
  }

  for( const GridDet &det : study_detectors() )
  {
    if( det.drf_path.empty() || !selected( det ) )
      continue;

    const string path = out_path( det.name, "points.csv" );
    if( file_complete( path ) )
      continue;

    const ceelo::GeometryDescriptor gd = load_geometry( det );
    const shared_ptr<DetectorPeakResponse> drf = load_drf( det.drf_path );
    const shared_ptr<const MeasuredDrfPoints> measured = drf->measuredPoints();
    BOOST_REQUIRE_MESSAGE( measured && !measured->empty(), det.name + ": no measured points" );

    // The points as grounding points, with the air between source and detector divided out (the
    //  Monte Carlo is in vacuum) - as the s3 DRFs were made.
    vector<ceelo::GroundingPoint> points = CeeLoUtils::groundingPoints( measured->points() );
    vector<double> energies;
    for( ceelo::GroundingPoint &g : points )
    {
      const double mu_d = GammaInteractionCalc::transmission_coefficient_air( g.energy_keV,
                                                                    g.distance_cm * PhysicalUnits::cm );
      g.measured_eff /= exp( -mu_d );
      energies.push_back( g.energy_keV );
    }
    BOOST_REQUIRE( points.size() >= 2 );

    // The study's range, widened to cover the points as the baseline GUI did (down to 0.9 of the
    //  lowest, not below 20 keV; up to 1.05 of the highest)
    double e_lo = g_emin, e_hi = g_emax;
    for( const double e : energies )
    {
      e_lo = std::min( e_lo, std::max( 0.9*e, 20.0 ) );
      e_hi = std::max( e_hi, 1.05*e );
    }
    ceelo::GenerationOptions opts = gui_options( ceelo::ResponseProfile::FarField, e_lo, e_hi, &gd );
    // The far-field study's response when the range is the same (it is the same generation)
    const bool same_range = (opts.e_min_keV == g_emin) && (opts.e_max_keV == g_emax);
    ceelo::GenerationStats stats;
    const shared_ptr<ceelo::DetectorResponse> resp
                         = response_for( det.name, (same_range ? "far" : "data"), gd, opts, &stats );
    BOOST_REQUIRE( resp );

    // Groundings: all points; without those below 100 keV; without the top quarter of the ln-E span
    const double ln_lo = std::log( *std::min_element( begin(energies), end(energies) ) );
    const double ln_hi = std::log( *std::max_element( begin(energies), end(energies) ) );
    const double high_cut = std::exp( ln_hi - 0.25*(ln_hi - ln_lo) );
    const auto grounded = [&]( const std::function<bool(const ceelo::GroundingPoint &)> &keep )
                                                     -> shared_ptr<const ceelo::DetectorResponse> {
      vector<ceelo::GroundingPoint> subset;
      for( const ceelo::GroundingPoint &g : points )
      {
        if( keep( g ) )
          subset.push_back( g );
      }
      set<double> distinct;
      for( const ceelo::GroundingPoint &g : subset )
        distinct.insert( std::round( 10.0*g.energy_keV ) );
      if( distinct.size() < 3 )
        return nullptr;
      const shared_ptr<ceelo::DetectorResponse> copy = ceelo::DetectorResponse::from_xml_string( resp->to_xml_string() );
      CeeLoUtils::groundResponseToFacePoints( *copy, subset, false, CeeLoUtils::measuredPointGroundingOptions() );
      return copy;
    };
    const shared_ptr<const ceelo::DetectorResponse> g_all = grounded( []( const ceelo::GroundingPoint & ){ return true; } );
    const shared_ptr<const ceelo::DetectorResponse> g_low = grounded( []( const ceelo::GroundingPoint &g ){ return g.energy_keV >= 100.0; } );
    const shared_ptr<const ceelo::DetectorResponse> g_high = grounded( [high_cut]( const ceelo::GroundingPoint &g ){ return g.energy_keV <= high_cut; } );

    ofstream csv( path.c_str() );
    csv << "key,source,distance_cm,energy_keV,meas_eff,frac_stat_sigma,frac_cert_sigma,"
        << sm_model_header << "," << sm_mc_header
        << ",all_eff,all_sig,all_flag,lowout_eff,lowout_sig,lowout_flag,highout_eff,highout_sig,highout_flag,high_cut_keV\n";

    TruthCache truth( det.name, "points" );
    for( size_t i = 0; i < points.size(); ++i )
    {
      const ceelo::GroundingPoint &g = points[i];
      const Eigen::Vector3d pos = CeeLoUtils::sourcePositionFromFace( gd, 0.0, 0.0, g.distance_cm );
      const ceelo::ApertureQuadrature q = resp->make_quadrature( pos );
      char key[96];
      snprintf( key, sizeof(key), "pt%d@%.4f@%.4f", static_cast<int>(i), g.energy_keV, g.distance_cm );
      const string mc = truth.get( key, gd, pos, g.energy_keV, 0.002, 500000001ull + 7919ull * i );

      csv << "pt" << i << "," << g.source_key << "," << setprecision( 10 ) << g.distance_cm << ","
          << g.energy_keV << "," << g.measured_eff << "," << g.frac_stat_sigma << "," << g.frac_cert_sigma << ","
          << model_columns( *resp, g.energy_keV, pos, q ) << "," << mc;
      for( const shared_ptr<const ceelo::DetectorResponse> &gr : { g_all, g_low, g_high } )
      {
        if( !gr )
        {
          csv << ",0,0,none";
          continue;
        }
        // Its own quadrature: a quadrature's material slots belong to the response that traced it
        const ceelo::EffResult r = gr->eps_fep_at( g.energy_keV, pos, gr->make_quadrature( pos ) );
        csv << "," << r.value << "," << r.sigma << "," << ceelo::to_string( r.flag );
      }
      csv << "," << high_cut << endl;
    }//for( loop over points )
    csv << "#complete" << endl;
  }//for( loop over detectors )
}//BOOST_AUTO_TEST_CASE( MeasuredPoints )


/* The Monte-Carlo energy range rules (no MC; always runs). */
BOOST_AUTO_TEST_CASE( MonteCarloEnergyRange )
{
  const double nan = std::numeric_limits<double>::quiet_NaN();
  const double inf = std::numeric_limits<double>::infinity();
  const auto range = []( const vector<double> &energies, const double spec_max ) -> pair<double,double> {
    return CeeLoUtils::monteCarloEnergyRange( energies, spec_max );
  };

  // No information: the [20, 3000] keV default.
  BOOST_CHECK_EQUAL( range( {}, 0.0 ).first, 20.0 );
  BOOST_CHECK_EQUAL( range( {}, 0.0 ).second, 3000.0 );

  // Points well inside the default leave it alone; 0.9*E_lo only lowers the low end below 22.2 keV.
  BOOST_CHECK_EQUAL( range( {59.54, 661.66, 1332.49}, 0.0 ).first, 20.0 );
  BOOST_CHECK_EQUAL( range( {59.54, 661.66, 1332.49}, 0.0 ).second, 3000.0 );
  BOOST_CHECK_CLOSE( range( {13.95, 1332.49}, 0.0 ).first, 0.9*13.95, 1.0E-12 );

  // The high end: 1.25 x the highest point, or 1.1 x the spectrum's top, whichever is larger.
  BOOST_CHECK_CLOSE( range( {59.54, 2614.5}, 0.0 ).second, 1.25*2614.5, 1.0E-12 );
  BOOST_CHECK_CLOSE( range( {59.54, 2614.5}, 2900.0 ).second, 1.25*2614.5, 1.0E-12 );
  BOOST_CHECK_CLOSE( range( {59.54, 1332.49}, 3500.0 ).second, 1.1*3500.0, 1.0E-12 );
  BOOST_CHECK_CLOSE( range( {}, 2900.0 ).second, 1.1*2900.0, 1.0E-12 );

  // Clipped to the [10, 10000] keV span of the stored attenuation tables.
  BOOST_CHECK_EQUAL( range( {5.9}, 0.0 ).first, 10.0 );
  BOOST_CHECK_EQUAL( range( {59.54, 9000.0}, 0.0 ).second, 10000.0 );
  BOOST_CHECK_EQUAL( range( {}, 12000.0 ).second, 10000.0 );

  // Unusable inputs are ignored.
  BOOST_CHECK_EQUAL( range( {0.0, -5.0, nan, inf}, nan ).first, 20.0 );
  BOOST_CHECK_EQUAL( range( {0.0, -5.0, nan, inf}, inf ).second, 3000.0 );
  BOOST_CHECK_EQUAL( range( {}, -1.0 ).second, 3000.0 );
}//BOOST_AUTO_TEST_CASE( MonteCarloEnergyRange )


/* CeeLoUtils::setMonteCarloEnergyGrid for a 3x3 NaI: over CeeLo's default range, the generator's
 own default grids; over a wide one, the same density - coarse above 3 MeV, with shape energies
 stopping there, and points just above the iodine K-edge. */
BOOST_AUTO_TEST_CASE( MonteCarloEnergyGrid )
{
  ceelo::GeometryDescriptor gd;
  gd.set_dimensions( ceelo::CylinderDims{ 3.81, 7.62 } );
  gd.materials = { ceelo::MaterialSpec::from( ceelo::make_NaI() ),
                   ceelo::MaterialSpec::from( ceelo::make_Aluminum() ) };
  gd.crystal_material_index = 0;
  ceelo::LayerSpec can;
  can.material_index = 1;
  can.front_thickness_cm = 0.05;
  can.side_thickness_cm = 0.05;
  can.z_end_cm = 7.62;
  gd.layers.push_back( can );

  const double eps = 1.0E-9;
  const double fine_step = std::log( 3000.0 / 35.0 ) / 39.0;
  const double shape_step = std::log( 3000.0 / 35.0 ) / 8.0;

  {// [35, 3000] keV: what the generator does by default
    const ceelo::GenerationOptions defaults;
    ceelo::GenerationOptions opts;
    CeeLoUtils::setMonteCarloEnergyGrid( opts, gd, 35.0, 3000.0 );
    const ceelo::ResponseGenerator::NodePlan plan = ceelo::ResponseGenerator::plan_nodes( gd, opts );
    const ceelo::ResponseGenerator::NodePlan def = ceelo::ResponseGenerator::plan_nodes( gd, defaults );
    BOOST_REQUIRE_EQUAL( plan.backbone_energies_keV.size(), def.backbone_energies_keV.size() );
    for( size_t i = 0; i < def.backbone_energies_keV.size(); ++i )
      BOOST_CHECK_CLOSE( plan.backbone_energies_keV[i], def.backbone_energies_keV[i], 1.0E-7 );
    BOOST_REQUIRE_EQUAL( plan.shape_energies_keV.size(), def.shape_energies_keV.size() );
    for( size_t i = 0; i < def.shape_energies_keV.size(); ++i )
      BOOST_CHECK_CLOSE( plan.shape_energies_keV[i], def.shape_energies_keV[i], 1.0E-7 );
    BOOST_CHECK_EQUAL( opts.n_tot_b_knots, defaults.n_tot_b_knots );
    BOOST_CHECK_EQUAL( opts.coarse_above_keV, 0.0 );
    BOOST_CHECK_EQUAL( plan.total(), def.total() );
  }

  {// [20, 10000] keV
    ceelo::GenerationOptions opts;
    CeeLoUtils::setMonteCarloEnergyGrid( opts, gd, 20.0, 10000.0 );
    const vector<double> &bb = opts.backbone_energies_keV;
    BOOST_REQUIRE( bb.size() > 40 );
    BOOST_CHECK_CLOSE( bb.front(), 20.0, 1.0E-9 );
    BOOST_CHECK_CLOSE( bb.back(), 10000.0, 1.0E-9 );
    for( size_t i = 1; i < bb.size(); ++i )
    {
      const double max_step = (bb[i] <= 3000.0*(1.0 + eps)) ? fine_step : (1.0/3.0);
      BOOST_CHECK_MESSAGE( std::log( bb[i] / bb[i-1] ) <= max_step*(1.0 + eps),
                           "backbone gap " << bb[i-1] << " - " << bb[i] << " keV" );
    }
    const auto has = []( const vector<double> &v, const double e ){
      return std::any_of( begin(v), end(v), [e]( double x ){ return std::fabs( x/e - 1.0 ) < 1.0E-9; } );
    };
    BOOST_CHECK( has( bb, 3000.0 ) );

    const vector<double> edges = gd.crystal_k_edges( 20.0, 10000.0 );
    BOOST_REQUIRE_EQUAL( edges.size(), 1u );   //iodine; sodium's is below the range
    for( const double f : { 1.003, 1.006, 1.01, 1.017, 1.025, 1.035, 1.05 } )
      BOOST_CHECK( has( bb, f*edges[0] ) );

    const vector<double> &shapes = opts.shape_energy_targets_keV;
    BOOST_REQUIRE( shapes.size() > 9 );
    BOOST_CHECK_CLOSE( shapes.front(), 20.0, 1.0E-9 );
    BOOST_CHECK_CLOSE( shapes.back(), 3000.0, 1.0E-9 );
    BOOST_CHECK( has( shapes, 1.003*edges[0] ) );
    for( size_t i = 1; i < shapes.size(); ++i )
      BOOST_CHECK( std::log( shapes[i] / shapes[i-1] ) <= shape_step*(1.0 + eps) );

    BOOST_CHECK_EQUAL( opts.coarse_above_keV, 3000.0 );
    BOOST_CHECK( opts.n_tot_b_knots > 8 );
    BOOST_CHECK( opts.guarded_shape_blend );
    BOOST_CHECK( opts.skip_transmission_below > 0.0 );
    BOOST_CHECK( opts.mu_edge_flank_rel < 1.0E-4 );

    // As the generator takes it: shapes stop at 3 MeV, the backbone goes on to 10 MeV
    const ceelo::ResponseGenerator::NodePlan plan = ceelo::ResponseGenerator::plan_nodes( gd, opts );
    BOOST_CHECK( plan.shape_energies_keV.back() <= 3000.0*(1.0 + eps) );
    BOOST_CHECK_CLOSE( plan.backbone_energies_keV.back(), 10000.0, 1.0E-9 );
  }

  {// All above 3 MeV: the coarse backbone, and one shape energy
    ceelo::GenerationOptions opts;
    CeeLoUtils::setMonteCarloEnergyGrid( opts, gd, 3500.0, 9000.0 );
    const vector<double> &bb = opts.backbone_energies_keV;
    BOOST_REQUIRE( bb.size() >= 2 );
    for( size_t i = 1; i < bb.size(); ++i )
      BOOST_CHECK( std::log( bb[i] / bb[i-1] ) <= (1.0/3.0)*(1.0 + eps) );
    BOOST_CHECK_EQUAL( opts.shape_energy_targets_keV.size(), 1u );
    BOOST_CHECK_NO_THROW( ceelo::ResponseGenerator::plan_nodes( gd, opts ) );
  }

  {// All below 3 MeV: nothing coarse
    ceelo::GenerationOptions opts;
    CeeLoUtils::setMonteCarloEnergyGrid( opts, gd, 50.0, 2000.0 );
    BOOST_CHECK_EQUAL( opts.coarse_above_keV, 0.0 );
    BOOST_CHECK_CLOSE( opts.backbone_energies_keV.back(), 2000.0, 1.0E-9 );
  }

  ceelo::GenerationOptions opts;
  BOOST_CHECK_THROW( CeeLoUtils::setMonteCarloEnergyGrid( opts, gd, 100.0, 50.0 ), std::exception );
  BOOST_CHECK_THROW( CeeLoUtils::setMonteCarloEnergyGrid( opts, gd, 0.0, 50.0 ), std::exception );
  BOOST_CHECK_THROW( CeeLoUtils::setMonteCarloEnergyGrid( opts, gd, 20.0, std::numeric_limits<double>::quiet_NaN() ),
                     std::exception );
}//BOOST_AUTO_TEST_CASE( MonteCarloEnergyGrid )


/* The stored curve (setLegacyEfficiencyFromResponse) and the flat-disk snapshot (flatDiskSnapshotAt)
 follow the live response to the sampler's tolerance (1.5x allowed, between its check points)
 everywhere but right at an absorption edge - over the stored fixtures' range stretched to 20 - 10000 keV, so
 below 35 keV the efficiency rises near-exponentially behind the endcap, and the iodine K-edge is
 inside. */
BOOST_AUTO_TEST_CASE( SampledCurvesTrackResponse )
{
  BOOST_REQUIRE_MESSAGE( !g_test_data_dir.empty(), "needs --testfiledir=<target/testing/test_data>" );

  for( const char * const name : { "hpge_coax", "nai3x3" } )
  {
    const string path = SpecUtils::append_path( g_test_data_dir, string("ceelo_drf/") + name + "_response.xml" );
    shared_ptr<ceelo::DetectorResponse> resp = ceelo::DetectorResponse::from_xml_string( read_file( path ) );
    BOOST_REQUIRE( resp );
    resp->provenance.valid_e_min_keV = 20.0;
    resp->provenance.valid_e_max_keV = 10000.0;

    shared_ptr<DetectorPeakResponse> drf = make_shared<DetectorPeakResponse>( name, "" );
    CeeLoUtils::setLegacyEfficiencyFromResponse( *drf, resp );
    drf->setGeometry( make_shared<const ceelo::GeometryDescriptor>( resp->descriptor ) );
    drf->setCeeloResponse( resp );

    const double snap_dist = 10.0 * PhysicalUnits::cm;
    const shared_ptr<const DetectorPeakResponse> snapshot = CeeLoUtils::flatDiskSnapshotAt( drf, snap_dist );
    BOOST_REQUIRE( snapshot && (snapshot != drf) && !snapshot->ceeloResponse() );

    vector<double> edges;
    const ceelo::CrossSectionData &db = ceelo::CrossSectionData::instance();
    for( const ceelo::MaterialSpec &m : resp->descriptor.materials )
    {
      for( const ceelo::MaterialComponent &c : m.composition )
      {
        if( const ceelo::FluorescenceData * const k = db.fluorescence( c.Z ) )
          edges.push_back( k->k_edge_keV );
      }
    }

    struct Row{ double e, live, curve, live_abs, snap_abs; };
    vector<Row> rows;
    double peak = 0.0, peak_abs = 0.0;
    for( double e = 20.0; e <= 10000.0; e *= 1.0011 )
    {
      if( std::any_of( begin(edges), end(edges), [e]( double edge ){ return std::fabs( e/edge - 1.0 ) < 1.0E-3; } ) )
        continue;
      const float ef = static_cast<float>( e );
      rows.push_back( { e, drf->intrinsicEfficiencyEval( ef ).value, drf->farFieldIntrinsicEfficiency( ef ),
                        drf->efficiency( ef, snap_dist ), snapshot->efficiency( ef, snap_dist ) } );
      peak = std::max( peak, rows.back().live );
      peak_abs = std::max( peak_abs, rows.back().live_abs );
    }//for( loop over energies )

    // In units of the sampler's tolerance, 0.2% plus 1e-7 of the peak (nothing a peak could be
    //  measured at is held to 0.2%); and, for the message, the relative error where it matters.
    double max_curve = 0.0, max_snap = 0.0, at_curve = 0.0, at_snap = 0.0, rel_curve = 0.0, rel_snap = 0.0;
    for( const Row &r : rows )
    {
      const double m_curve = std::fabs( r.curve - r.live ) / (0.002*r.live + 1.0E-7*peak);
      const double m_snap = std::fabs( r.snap_abs - r.live_abs ) / (0.002*r.live_abs + 1.0E-7*peak_abs);
      if( m_curve > max_curve ){ max_curve = m_curve; at_curve = r.e; }
      if( m_snap > max_snap ){ max_snap = m_snap; at_snap = r.e; }
      if( r.live > 1.0E-3*peak )
        rel_curve = std::max( rel_curve, std::fabs( r.curve/r.live - 1.0 ) );
      if( r.live_abs > 1.0E-3*peak_abs )
        rel_snap = std::max( rel_snap, std::fabs( r.snap_abs/r.live_abs - 1.0 ) );
    }//for( const Row &r : rows )

    BOOST_TEST_MESSAGE( name << ": stored curve within " << max_curve << " tolerances (worst at " << at_curve
                        << " keV; " << 100*rel_curve << "% where above 1e-3 of the peak), snapshot within "
                        << max_snap << " (" << at_snap << " keV; " << 100*rel_snap << "%); "
                        << drf->getEnergyEfficiencyPair().size() << " points" );
    BOOST_CHECK_MESSAGE( max_curve < 1.5, name << ": stored curve off by " << max_curve << " tolerances at " << at_curve << " keV" );
    BOOST_CHECK_MESSAGE( max_snap < 1.5, name << ": snapshot off by " << max_snap << " tolerances at " << at_snap << " keV" );
    BOOST_CHECK( drf->getEnergyEfficiencyPair().size() <= 600 );
  }//for( loop over fixtures )
}//BOOST_AUTO_TEST_CASE( SampledCurvesTrackResponse )
