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

/** global_fit_study: the falsification experiments of the global-continuum spike, run with the truth
 known, so they test the continuum model and nothing else.

   E1  continuum representability: fit the TRUE continuum (PCF record 3 less every truth line) with the
       spline alone, optionally plus Compton-edge/backscatter terms at the strong truth lines and a
       background-continuum template, then scan the residual with a model-width Gaussian matched filter
       in units of the measurement's Poisson noise.  A residual site is continuum structure the model
       cannot follow: where a requested line sits on one, a fit would turn it into peak area.
   E2  oracle: fit the measured spectrum (record 0; or Poisson replicas of record 3) with every truth
       signal line as a column at its true energy and width, background lines held at their truth
       areas, and the same continuum model.  Its areas are the floor any Gaussian-peak fitter with this
       continuum can reach; compare with a fitter run's per_truth_area.tsv cluster by cluster.
   E3  presence calibration: inject Gaussians of known significance away from truth lines into Poisson
       replicas of record 3, refit with a column at the site, and record z = sqrt(delta deviance);
       z_target 0 gives the false-positive rate.

 See ~/.claude/plans/i-would-like-to-eventual-kite.md.  Typical use:
   global_fit_study --datadir=data --corpus=$FPR_INJ/IdentiFINDER-R500-NaI/Livermore/300_seconds \
       --experiment=e1 --out=DIR --orders=2,3 --lengths=1,1.5,2,3 --physics=0,1 --bg=none,rec1
 */

#include "InterSpec_config.h"

#include <map>
#include <set>
#include <cmath>
#include <mutex>
#include <atomic>
#include <random>
#include <string>
#include <thread>
#include <vector>
#include <memory>
#include <fstream>
#include <sstream>
#include <iostream>
#include <algorithm>
#include <functional>
#include <stdexcept>

#include "Eigen/Dense"

#include "SpecUtils/SpecFile.h"
#include "SpecUtils/StringAlgo.h"
#include "SpecUtils/Filesystem.h"

#include "InterSpec/PeakDef.h"
#include "InterSpec/PeakFit.h"
#include "InterSpec/InterSpec.h"
#include "InterSpec/PeakDists.h"
#include "InterSpec/PeakFitLM.h"
#include "InterSpec/PeakFitUtils.h"
#include "InterSpec/PeakRoiPolicy.h"
#include "InterSpec/PeakFitDetPrefs.h"
#include "InterSpec/DecayDataBaseServer.h"
#include "InterSpec/DetectorPeakResponse.h"

#include "GlobalFitCore.h"
#include "FitPeaksCorpusScore.h"

using namespace std;
using namespace FitPeaksCorpus;

namespace
{
const double sk_fwhm_to_sigma = 1.0 / 2.354820045;
const double sk_electron_mass = 510.998950;


struct StudyOptions
{
  string datadir;
  string corpus;
  string out;
  string problems;                 // comma list of ids or id prefixes
  string experiment = "e1";        // e1 | e2 | e3 | gross | calib | contshape
  string det_type = "Low";         // gross: the class the background search assumes (Low | LaBr | CZT)
  int threads = 2;
  vector<int> orders{ 2 };
  vector<double> lengths{ 1.0, 1.5, 2.0, 3.0 };
  vector<int> physics{ 0, 1 };
  vector<string> bg_modes{ "none" };   // none | rec1 | rec2
  int replicas = 0;                // E2: Poisson replicas of record 3 besides record 0; E3: replicas per site
  unsigned seed = 1;
  double knot = 0.5;               // knot spacing, FWHM
  int sites = 12;                  // E3 injection sites per spectrum
  double strong_z = 10.0;          // truth clusters at least this strong get edge/backscatter terms
  double physics_min_energy = 250.0;
  double min_energy = 20.0;
  bool plots = false;

  // contshape (see run_contshape)
  string det_label;                // detector name for the output rows (default: from --corpus)
  double cs_min_z = 20.0;          // truth clusters at least this significant (noise-free z)
  double cs_iso_fwhm = 2.5;        // ... with no other line within this many FWHM ...
  double cs_iso_frac = 0.01;       // ... carrying at least this fraction of the line's area
  vector<string> cs_extents{ "policy", "2", "3", "4" };
  vector<double> cs_live{ 30.0, 300.0, 1800.0 };   // replica live times (s); record 3 scaled
  vector<string> cs_rep_extents{ "policy", "3" };
  bool cs_free = true;             // also fit with the peak's mean and width free
  bool cs_rep_free = true;         // ... for the replicas too
  bool cs_peakfitlm = true;        // check the InterSpec types against PeakFitLM
  bool cs_singles = true;          // isolated lines
  bool cs_doublets = false;        // pairs: a strong line and one significant neighbour within cs_iso_fwhm
  vector<double> cs_exclude;       // unlisted background lines (keV): lines within cs_iso_fwhm are skipped
  vector<string> cs_forms;         // empty = all
  bool cs_dbl_lls_all = false;     // doublets: also fit InterSpec's CDF steps the study's way (one shift, one width scale)
  vector<string> cs_select;        // form selection: fit these forms on the same replicas, a row each (replaces the per-form study)
  string cs_dump;                  // "all": overlay rows for every line
  vector<string> cs_dump_list;     // id@energy: overlay rows for these lines
  string skew_drf_dir;             // GADRAS detector directory whose fixed skew the peaks take
};


struct StudyConfig
{
  int order = 2;
  double length = 1.0;
  bool physics = false;
  string bg = "none";

  string label() const
  {
    char buffer[96];
    snprintf( buffer, sizeof(buffer), "o%d_L%g_p%d_%s", order, length, physics ? 1 : 0, bg.c_str() );
    return buffer;
  }
};


void parallel_for( const size_t count, const int threads, const std::function<void(size_t)> &fcn )
{
  const int nthreads = std::max( 1, std::min( threads, static_cast<int>(count) ) );
  std::atomic<size_t> next{ 0 };
  vector<std::thread> workers;
  for( int t = 0; t < nthreads; ++t )
  {
    workers.emplace_back( [&](){
      while( true )
      {
        const size_t i = next.fetch_add( 1 );
        if( i >= count )
          break;
        fcn( i );
      }
    } );
  }
  for( std::thread &w : workers )
    w.join();
}//parallel_for(...)


/** The detector resolution from the truth: FWHM^2 = a + bE + cE^2 fit (relative errors, area weighted)
 to the photopeak lines, or a power law when that goes non-positive anywhere in 10-4000 keV. */
GlobalFit::FwhmFcn truth_resolution( const InjectTruth &truth )
{
  vector<double> es, fs, ws;
  for( const TruthPhotopeak &cluster : truth.combined )
  {
    for( const TruthLine &line : cluster.lines )
    {
      if( (line.label == "Peak") && (line.area > 1.0) && (line.fwhm > 0.0) && (line.energy > 10.0) )
      {
        es.push_back( line.energy );
        fs.push_back( line.fwhm );
        ws.push_back( line.area );
      }
    }
  }
  if( es.empty() )
    throw runtime_error( "no photopeak lines to take the resolution from" );

  Eigen::Matrix3d M = Eigen::Matrix3d::Zero();
  Eigen::Vector3d r = Eigen::Vector3d::Zero();
  for( size_t i = 0; i < es.size(); ++i )
  {
    const double f2 = fs[i]*fs[i];
    const double w = ws[i] / (f2*f2);
    const Eigen::Vector3d x( 1.0, es[i], es[i]*es[i] );
    M += w * x * x.transpose();
    r += w * x * f2;
  }
  const Eigen::Vector3d c = M.ldlt().solve( r );
  bool positive = std::isfinite( c(0) ) && std::isfinite( c(1) ) && std::isfinite( c(2) );
  for( double e = 10.0; positive && (e <= 4000.0); e *= 1.1 )
    positive = ((c(0) + c(1)*e + c(2)*e*e) > 0.0);
  if( positive )
  {
    const double a = c(0), b = c(1), q = c(2);
    return [a,b,q]( const double e ) -> double { return std::sqrt( a + b*e + q*e*e ); };
  }

  // Power law in log-log
  double sw = 0.0, sx = 0.0, sy = 0.0, sxx = 0.0, sxy = 0.0;
  for( size_t i = 0; i < es.size(); ++i )
  {
    const double x = std::log( es[i] ), y = std::log( fs[i] ), w = ws[i];
    sw += w; sx += w*x; sy += w*y; sxx += w*x*x; sxy += w*x*y;
  }
  const double det = sw*sxx - sx*sx;
  const double slope = (std::fabs( det ) > 1.0E-12) ? ((sw*sxy - sx*sy) / det) : 0.0;
  const double icept = (sy - slope*sx) / sw;
  return [slope,icept]( const double e ) -> double { return std::exp( icept + slope*std::log( std::max( e, 1.0 ) ) ); };
}//truth_resolution(...)


/** Gaussian counts of the lines of `clusters` over the channel range (truth widths, truth areas). */
vector<double> line_counts( const vector<TruthPhotopeak> &clusters, const GlobalFit::Channels &ch )
{
  vector<GlobalFit::Line> lines;
  for( const TruthPhotopeak &cluster : clusters )
  {
    if( cluster.lines.empty() )
    {
      lines.push_back( { cluster.energy, cluster.fwhm * sk_fwhm_to_sigma, cluster.area } );
      continue;
    }
    for( const TruthLine &l : cluster.lines )
      lines.push_back( { l.energy, l.fwhm * sk_fwhm_to_sigma, l.area } );
  }
  const GlobalFit::Column col = GlobalFit::gaussian_column( ch, lines, "lines" );
  vector<double> answer( ch.n, 0.0 );
  for( size_t i = 0; i < col.values.size(); ++i )
    answer[col.offset + i] = col.values[i];
  return answer;
}//line_counts(...)


/** One cluster's lines as a column whose coefficient is the cluster's area. */
GlobalFit::Column cluster_column( const TruthPhotopeak &cluster, const GlobalFit::Channels &ch, const string &label )
{
  vector<GlobalFit::Line> lines;
  double total = 0.0;
  for( const TruthLine &l : cluster.lines )
    total += l.area;
  if( cluster.lines.empty() || !(total > 0.0) )
  {
    lines.push_back( { cluster.energy, cluster.fwhm * sk_fwhm_to_sigma, 1.0 } );
  }else
  {
    for( const TruthLine &l : cluster.lines )
      lines.push_back( { l.energy, l.fwhm * sk_fwhm_to_sigma, l.area / total } );
  }
  return GlobalFit::gaussian_column( ch, lines, label );
}//cluster_column(...)


vector<double> range_counts( const SpecUtils::Measurement &m, const GlobalFit::Channels &ch, const double scale = 1.0 )
{
  vector<double> answer( ch.n, 0.0 );
  const shared_ptr<const vector<float>> &counts = m.gamma_counts();
  for( size_t i = 0; counts && (i < ch.n) && ((ch.first + i) < counts->size()); ++i )
    answer[i] = scale * (*counts)[ch.first + i];
  return answer;
}


/** Everything an experiment needs about one problem. */
struct Prepared
{
  string id;
  const CorpusProblem *problem = nullptr;
  GlobalFit::Channels ch;
  vector<double> data;          // record 0 over the range
  vector<double> expected;      // record 3
  vector<double> lines;         // every truth line (combined section)
  vector<double> bg_lines;      // the background section's lines (foreground live time)
  vector<double> true_cont;     // expected - lines
  vector<double> strong_lines;  // energies of strong truth clusters (physics terms, site classes)
  vector<double> all_line_energies;   // every truth line with any weight (E3 site exclusion)
  map<string,vector<double>> bg_templates;   // mode -> background continuum over the range, fg live time
};


/** Stage A: the background spectrum's continuum, smoothed by a soft spline fit with the truth's
 background lines as free columns, scaled to the foreground live time. */
vector<double> background_template( const SpecUtils::Measurement &bg, const SpecUtils::Measurement &fg,
                                    const InjectTruth &truth, const GlobalFit::Channels &ch, const double knot )
{
  const double scale = fg.live_time() / std::max( bg.live_time(), 1.0E-6f );
  GlobalFit::Problem p;
  p.ch = ch;
  p.data = range_counts( bg, ch );
  for( size_t k = 0; k < truth.background.size(); ++k )
    p.columns.push_back( cluster_column( truth.background[k], ch, "bgline" + std::to_string( k ) ) );
  p.spline_first = p.columns.size();
  const vector<GlobalFit::Column> spline = GlobalFit::spline_columns( ch, knot );
  p.columns.insert( end(p.columns), begin(spline), end(spline) );
  p.spline_count = spline.size();
  p.knot_spacing = knot;
  p.smoothing_length = 0.5;
  const GlobalFit::Solution sol = GlobalFit::solve( p );
  vector<double> answer = GlobalFit::component( p, sol, p.spline_first, p.spline_first + p.spline_count );
  for( double &v : answer )
    v *= scale;
  return answer;
}//background_template(...)


Prepared prepare( const CorpusProblem &problem, const StudyOptions &opt )
{
  Prepared prep;
  prep.id = problem.id;
  prep.problem = &problem;
  if( !problem.expected || !problem.inject_truth )
    throw runtime_error( "no record 3 or no truth" );
  const InjectTruth &truth = *problem.inject_truth;
  const SpecUtils::Measurement &fg = *problem.foreground;

  size_t lo_ch = 0, hi_ch = fg.num_gamma_channels() - 1;
  if( !PeakFitUtils::find_spectroscopic_extent( problem.foreground, lo_ch, hi_ch ) )
  {
    lo_ch = 0;
    hi_ch = fg.num_gamma_channels() - 1;
  }
  lo_ch = std::max( lo_ch, fg.find_gamma_channel( static_cast<float>(opt.min_energy) ) );
  hi_ch = std::min( hi_ch, fg.num_gamma_channels() - 2 );
  if( hi_ch < (lo_ch + 20) )
    throw runtime_error( "spectroscopic range too short" );

  const GlobalFit::FwhmFcn fwhm = truth_resolution( truth );
  prep.ch = GlobalFit::make_channels( fg, lo_ch, hi_ch, fwhm );
  prep.data = range_counts( fg, prep.ch );
  prep.expected = range_counts( *problem.expected, prep.ch );
  prep.lines = line_counts( truth.combined, prep.ch );
  prep.bg_lines = line_counts( truth.background, prep.ch );
  prep.true_cont.resize( prep.ch.n );
  for( size_t i = 0; i < prep.ch.n; ++i )
    prep.true_cont[i] = prep.expected[i] - prep.lines[i];

  for( const TruthPhotopeak &cluster : truth.combined )
  {
    if( cluster.z_det() >= opt.strong_z )
      prep.strong_lines.push_back( cluster.energy );
    for( const TruthLine &l : cluster.lines )
      prep.all_line_energies.push_back( l.energy );
    if( cluster.lines.empty() )
      prep.all_line_energies.push_back( cluster.energy );
  }

  for( const string &mode : opt.bg_modes )
  {
    if( mode == "rec1" && problem.background )
      prep.bg_templates[mode] = background_template( *problem.background, fg, truth, prep.ch, opt.knot );
    else if( mode == "rec2" && problem.long_background )
      prep.bg_templates[mode] = background_template( *problem.long_background, fg, truth, prep.ch, opt.knot );
  }
  return prep;
}//prepare(...)


/** Columns shared by every experiment: [background template] [physics terms] then the spline (last,
 so experiments can put their own columns in front). Returns the problem with spline_* set. */
GlobalFit::Problem base_problem( const Prepared &prep, const StudyConfig &cfg, const StudyOptions &opt )
{
  GlobalFit::Problem p;
  p.ch = prep.ch;
  const map<string,vector<double>>::const_iterator bg = prep.bg_templates.find( cfg.bg );
  if( bg != end(prep.bg_templates) )
  {
    GlobalFit::Column col;
    col.label = "bg_template";
    col.offset = 0;
    col.values = bg->second;
    for( double &v : col.values )
      v = std::max( v, 0.0 );
    p.columns.push_back( col );
  }
  if( cfg.physics )
  {
    for( const double e : prep.strong_lines )
    {
      if( e < opt.physics_min_energy )
        continue;
      p.columns.push_back( GlobalFit::compton_edge_column( prep.ch, e, "edge_" + std::to_string( static_cast<int>(e) ) ) );
      p.columns.push_back( GlobalFit::backscatter_column( prep.ch, e, "bs_" + std::to_string( static_cast<int>(e) ) ) );
    }
  }
  return p;
}//base_problem(...)


void append_spline( GlobalFit::Problem &p, const StudyConfig &cfg, const StudyOptions &opt )
{
  p.spline_first = p.columns.size();
  const vector<GlobalFit::Column> spline = GlobalFit::spline_columns( p.ch, opt.knot );
  p.columns.insert( end(p.columns), begin(spline), end(spline) );
  p.spline_count = spline.size();
  p.knot_spacing = opt.knot;
  p.smoothing_length = cfg.length;
  p.penalty_order = cfg.order;
}


/** Matched-filter scan of a residual: z of a model-width Gaussian at every channel, in units of the
 noise `variance`; local extrema with |z| >= 3, at least a FWHM apart. */
struct Site
{
  double energy = 0.0;
  double z = 0.0;
  double amplitude = 0.0;
};

vector<Site> scan_residual( const vector<double> &residual, const vector<double> &variance, const GlobalFit::Channels &ch )
{
  const size_t n = ch.n;
  vector<double> z( n, 0.0 ), amp( n, 0.0 );
  for( size_t k = 0; k < n; ++k )
  {
    const double e = ch.center[k];
    GlobalFit::Line l;
    l.energy = e;
    l.sigma = ch.fwhm_eff( e ) * sk_fwhm_to_sigma;
    const GlobalFit::Column g = GlobalFit::gaussian_column( ch, { l }, "probe" );
    double num = 0.0, den = 0.0;
    for( size_t i = 0; i < g.values.size(); ++i )
    {
      const size_t c = g.offset + i;
      const double w = 1.0 / std::max( variance[c], 1.0 );
      num += residual[c] * g.values[i] * w;
      den += g.values[i] * g.values[i] * w;
    }
    if( den > 0.0 )
    {
      z[k] = num / std::sqrt( den );
      amp[k] = num / den;
    }
  }
  vector<Site> sites;
  for( size_t k = 0; k < n; ++k )
  {
    if( std::fabs( z[k] ) < 3.0 )
      continue;
    const double u0 = ch.u[k];
    bool is_max = true;
    for( size_t j = 0; is_max && (j < n); ++j )
    {
      if( (j != k) && (std::fabs( ch.u[j] - u0 ) <= 1.0) && (std::fabs( z[j] ) > std::fabs( z[k] )) )
        is_max = false;
    }
    if( is_max )
      sites.push_back( { ch.center[k], z[k], amp[k] } );
  }
  return sites;
}//scan_residual(...)


/** What physics puts a residual site where it is, relative to the strong truth lines. */
string classify_site( const double e, const Prepared &prep )
{
  const GlobalFit::Channels &ch = prep.ch;
  if( (ch.u_of( e ) - ch.u.front()) < 2.0 )
    return "turnon";
  for( const double line : prep.strong_lines )
  {
    if( std::fabs( e - line ) <= 0.5 * ch.fwhm_eff( line ) )
      return "at_line";
  }
  for( const double line : prep.strong_lines )
  {
    if( (e < line) && ((line - e) <= 1.5 * ch.fwhm_eff( line )) )
      return "below_line";
  }
  for( const double line : prep.strong_lines )
  {
    const double edge = line - line / (1.0 + 2.0*line/sk_electron_mass);
    if( std::fabs( e - edge ) <= ch.fwhm_eff( edge ) )
      return "edge";
    const double bs = 1.05 * line / (1.0 + 2.0*line/sk_electron_mass);
    if( std::fabs( e - bs ) <= 1.5 * ch.fwhm_eff( bs ) )
      return "backscatter";
  }
  return "other";
}//classify_site(...)


/** Plot JSON for one fit: the range's edges, data, expected, model and its components. */
void write_plot( const string &path, const Prepared &prep, const GlobalFit::Problem &p, const GlobalFit::Solution &sol,
                 const vector<double> &target, const string &title )
{
  ofstream out( path.c_str() );
  out.precision( 7 );
  const auto arr = [&out]( const char *name, const vector<double> &v ){
    out << ",\n\"" << name << "\":[";
    for( size_t i = 0; i < v.size(); ++i )
      out << (i ? "," : "") << v[i];
    out << "]";
  };
  out << "{\"title\":\"" << title << "\"";
  arr( "x", prep.ch.edges );
  arr( "data", prep.data );
  arr( "target", target );
  arr( "expected", prep.expected );
  arr( "true_cont", prep.true_cont );
  arr( "model", sol.model );
  arr( "spline", GlobalFit::component( p, sol, p.spline_first, p.spline_first + p.spline_count ) );
  vector<double> physics( prep.ch.n, 0.0 ), bg( prep.ch.n, 0.0 ), peaks( prep.ch.n, 0.0 );
  for( size_t c = 0; c < p.columns.size(); ++c )
  {
    if( (c >= p.spline_first) && (c < (p.spline_first + p.spline_count)) )
      continue;
    const string &label = p.columns[c].label;
    vector<double> &dest = SpecUtils::starts_with( label, "edge" ) || SpecUtils::starts_with( label, "bs_" ) ? physics
                           : ((label == "bg_template") ? bg : peaks);
    const vector<double> comp = GlobalFit::component( p, sol, c, c + 1 );
    for( size_t i = 0; i < comp.size(); ++i )
      dest[i] += comp[i];
  }
  arr( "physics", physics );
  arr( "bg", bg );
  arr( "peaks", peaks );
  if( !p.offset.empty() )
    arr( "offset", p.offset );
  out << "}\n";
}//write_plot(...)


vector<StudyConfig> configs_of( const StudyOptions &opt )
{
  vector<StudyConfig> answer;
  for( const int order : opt.orders )
    for( const double length : opt.lengths )
      for( const int phys : opt.physics )
        for( const string &bg : opt.bg_modes )
        {
          StudyConfig c;
          c.order = order;
          c.length = length;
          c.physics = (phys != 0);
          c.bg = bg;
          answer.push_back( c );
        }
  return answer;
}


string band_of( const double e )
{
  if( e < 100.0 )
    return "lt100";
  if( e < 300.0 )
    return "100_300";
  if( e < 1000.0 )
    return "300_1000";
  return "ge1000";
}


/** E1: rows of e1_sites.tsv and e1_fits.tsv for one problem. */
void run_e1( const Prepared &prep, const StudyOptions &opt, ostringstream &sites_out, ostringstream &fits_out )
{
  vector<double> variance( prep.ch.n );   // the measurement's noise: Poisson on record 3
  vector<double> target( prep.ch.n ), extra_var( prep.ch.n );
  for( size_t i = 0; i < prep.ch.n; ++i )
  {
    variance[i] = std::max( prep.expected[i], 1.0 );
    target[i] = std::max( prep.true_cont[i], 0.0 );
    extra_var[i] = std::max( prep.expected[i] - target[i], 0.0 );
  }

  for( const StudyConfig &cfg : configs_of( opt ) )
  {
    if( (cfg.bg != "none") && !prep.bg_templates.count( cfg.bg ) )
      continue;
    GlobalFit::Problem p = base_problem( prep, cfg, opt );
    append_spline( p, cfg, opt );
    p.data = target;
    p.extra_variance = extra_var;
    const GlobalFit::Solution sol = GlobalFit::solve( p );
    if( !sol.ok )
      continue;
    vector<double> residual( prep.ch.n );
    double chi2 = 0.0;
    for( size_t i = 0; i < prep.ch.n; ++i )
    {
      residual[i] = prep.true_cont[i] - sol.model[i];
      chi2 += residual[i]*residual[i] / variance[i];
    }
    const vector<Site> sites = scan_residual( residual, variance, prep.ch );
    fits_out << prep.id << '\t' << cfg.label() << '\t' << cfg.order << '\t' << cfg.length << '\t' << (cfg.physics ? 1 : 0)
             << '\t' << cfg.bg << '\t' << prep.ch.n << '\t' << prep.ch.center.front() << '\t' << prep.ch.center.back()
             << '\t' << (chi2 / prep.ch.n) << '\t' << sites.size() << '\t' << sol.irls_iterations << '\n';
    for( const Site &s : sites )
    {
      sites_out << prep.id << '\t' << cfg.label() << '\t' << s.energy << '\t' << band_of( s.energy ) << '\t' << s.z << '\t'
                << s.amplitude << '\t' << classify_site( s.energy, prep ) << '\n';
    }
    if( opt.plots )
      write_plot( SpecUtils::append_path( SpecUtils::append_path( opt.out, "plots" ), prep.id + "__e1_" + cfg.label() + ".json" ),
                  prep, p, sol, prep.true_cont, prep.id + " E1 " + cfg.label() );
  }//for( configs )
}//run_e1(...)


/** The oracle problem: base terms + every signal truth cluster as a free column + spline, with the
 background lines held at their truth areas.  Returns the index range of the signal columns. */
GlobalFit::Problem oracle_problem( const Prepared &prep, const StudyConfig &cfg, const StudyOptions &opt,
                                   size_t &signal_first, size_t &signal_count )
{
  const InjectTruth &truth = *prep.problem->inject_truth;
  GlobalFit::Problem p = base_problem( prep, cfg, opt );
  signal_first = p.columns.size();
  for( size_t k = 0; k < truth.signal.size(); ++k )
    p.columns.push_back( cluster_column( truth.signal[k], prep.ch, "sig" + std::to_string( k ) ) );
  signal_count = truth.signal.size();
  append_spline( p, cfg, opt );
  p.offset = prep.bg_lines;
  return p;
}//oracle_problem(...)


vector<double> poisson_draw( const vector<double> &mean, std::mt19937_64 &rng )
{
  vector<double> answer( mean.size() );
  for( size_t i = 0; i < mean.size(); ++i )
  {
    const double m = std::max( mean[i], 0.0 );
    if( m <= 0.0 )
    {
      answer[i] = 0.0;
      continue;
    }
    std::poisson_distribution<long long> d( m );
    answer[i] = static_cast<double>( d( rng ) );
  }
  return answer;
}


uint64_t seed_of( const string &id, const unsigned seed, const uint64_t salt )
{
  uint64_t h = 1469598103934665603ULL ^ (static_cast<uint64_t>(seed) << 32) ^ salt;
  for( const char c : id )
  {
    h ^= static_cast<unsigned char>( c );
    h *= 1099511628211ULL;
  }
  return h;
}


/** E2: one row per merged signal cluster per config per replica. */
void run_e2( const Prepared &prep, const StudyOptions &opt, ostringstream &out, ostringstream &fits_out )
{
  const InjectTruth &truth = *prep.problem->inject_truth;
  const double rel_floor = ScoreWeights().truth_area_rel_floor;
  const vector<double> xrays = source_xray_energies( prep.problem->sources );

  for( const StudyConfig &cfg : configs_of( opt ) )
  {
    if( (cfg.bg != "none") && !prep.bg_templates.count( cfg.bg ) )
      continue;
    size_t sig_first = 0, sig_count = 0;
    GlobalFit::Problem p = oracle_problem( prep, cfg, opt, sig_first, sig_count );
    std::mt19937_64 rng( seed_of( prep.id, opt.seed, 2 ) );
    for( int rep = 0; rep <= opt.replicas; ++rep )
    {
      p.data = (rep == 0) ? prep.data : poisson_draw( prep.expected, rng );
      const GlobalFit::Solution sol = GlobalFit::solve( p );
      if( !sol.ok )
        continue;

      double fidelity = 0.0;
      for( size_t i = 0; i < prep.ch.n; ++i )
        fidelity += std::pow( sol.model[i] - prep.expected[i], 2.0 ) / std::max( prep.expected[i], 1.0 );
      fits_out << prep.id << '\t' << cfg.label() << '\t' << rep << '\t' << (sol.chi2 / prep.ch.n) << '\t'
               << (fidelity / prep.ch.n) << '\t' << sol.irls_iterations << '\n';

      for( size_t m = 0; m < truth.merged_signal.size(); ++m )
      {
        const TruthPhotopeak &t = truth.merged_signal[m];
        double area = 0.0, var = 0.0;
        for( size_t k = 0; k < sig_count; ++k )
        {
          const double e = truth.signal[k].energy;
          if( (e >= (t.energy_lo - 1.0E-6)) && (e <= (t.energy_hi + 1.0E-6)) )
          {
            area += sol.coef[sig_first + k];
            var += std::pow( sol.coef_sigma[sig_first + k], 2.0 );
          }
        }
        const double sigma = std::sqrt( std::max( 1.0, t.area + t.continuum_within_fwhm() ) + std::pow( rel_floor * t.area, 2.0 ) );
        bool xray = false;
        const double win = std::max( t.fwhm, 0.5 );
        for( const double e : xrays )
          xray = xray || (std::fabs( e - t.energy ) <= win);
        const bool in_range = (t.energy >= prep.ch.edges.front()) && (t.energy <= prep.ch.edges.back());
        out << prep.id << '\t' << cfg.label() << '\t' << rep << '\t' << m << '\t' << t.energy << '\t' << band_of( t.energy )
            << '\t' << t.area << '\t' << t.z_det() << '\t' << area << '\t' << std::sqrt( var ) << '\t' << sigma << '\t'
            << ((area - t.area) / sigma) << '\t' << (xray ? 1 : 0) << '\t' << (in_range ? 1 : 0) << '\n';
      }
      if( opt.plots && (rep == 0) )
        write_plot( SpecUtils::append_path( SpecUtils::append_path( opt.out, "plots" ), prep.id + "__e2_" + cfg.label() + ".json" ),
                    prep, p, sol, prep.data, prep.id + " E2 " + cfg.label() );
    }//for( replicas )
  }//for( configs )
}//run_e2(...)


/** E3: injection-recovery rows. */
void run_e3( const Prepared &prep, const StudyOptions &opt, ostringstream &out )
{
  const GlobalFit::Channels &ch = prep.ch;
  const double z_targets[] = { 0.0, 2.0, 3.0, 4.0, 6.0, 8.0 };

  for( const StudyConfig &cfg : configs_of( opt ) )
  {
    if( (cfg.bg != "none") && !prep.bg_templates.count( cfg.bg ) )
      continue;
    std::mt19937_64 rng( seed_of( prep.id, opt.seed, 3 ) );
    std::uniform_real_distribution<double> uni( ch.u.front() + 2.0, ch.u.back() - 2.0 );

    // Sites uniform in u, at least 2 FWHM from every truth line
    vector<double> sites;
    for( int tries = 0; (static_cast<int>(sites.size()) < opt.sites) && (tries < 50*opt.sites); ++tries )
    {
      const double u = uni( rng );
      const size_t k = static_cast<size_t>( std::lower_bound( begin(ch.u), end(ch.u), u ) - begin(ch.u) );
      if( k >= ch.n )
        continue;
      const double e = ch.center[k];
      bool clear = true;
      for( const double l : prep.all_line_energies )
        clear = clear && (std::fabs( ch.u_of( l ) - u ) >= 2.0);
      if( clear )
        sites.push_back( e );
    }

    size_t sig_first = 0, sig_count = 0;
    const GlobalFit::Problem base = oracle_problem( prep, cfg, opt, sig_first, sig_count );
    for( const double e : sites )
    {
      GlobalFit::Line l;
      l.energy = e;
      l.sigma = ch.fwhm( e ) * sk_fwhm_to_sigma;
      const GlobalFit::Column probe = GlobalFit::gaussian_column( ch, { l }, "probe" );
      GlobalFit::Problem p = base;
      p.columns.insert( begin(p.columns) + p.spline_first, probe );
      const size_t probe_index = p.spline_first;
      p.spline_first += 1;

      // background counts within +-1 FWHM, for the injected significance
      double bkg = 0.0;
      const double f = ch.fwhm( e );
      for( size_t i = 0; i < ch.n; ++i )
      {
        if( std::fabs( ch.center[i] - e ) <= f )
          bkg += prep.expected[i];
      }
      for( const double zt : z_targets )
      {
        for( int rep = 0; rep < std::max( 1, opt.replicas ); ++rep )
        {
          const double amp = (zt > 0.0) ? (0.5*(zt*zt + zt*std::sqrt( zt*zt + 4.0*bkg )) / 0.7610) : 0.0;  // 76.1 % within +-1 FWHM
          vector<double> mean = prep.expected;
          for( size_t i = 0; i < probe.values.size(); ++i )
            mean[probe.offset + i] += amp * probe.values[i];
          p.data = poisson_draw( mean, rng );
          const GlobalFit::Solution with = GlobalFit::solve( p );
          const GlobalFit::Solution without = GlobalFit::solve( p, 8, &with, { probe_index } );
          if( !with.ok || !without.ok )
            continue;
          const double ddev = std::max( 0.0, without.deviance - with.deviance );
          const double zfit = (with.coef[probe_index] > 0.0) ? std::sqrt( ddev ) : 0.0;
          out << prep.id << '\t' << cfg.label() << '\t' << e << '\t' << band_of( e ) << '\t' << zt << '\t' << rep << '\t'
              << amp << '\t' << with.coef[probe_index] << '\t' << with.coef_sigma[probe_index] << '\t' << zfit << '\n';
        }
      }
    }//for( sites )
  }//for( configs )
}//run_e3(...)


/** Gross truth: the background lines under each signal photopeak.  A fit that does not subtract the
 background delivers them as part of the source peak, but the truth's areas are net, and its background
 section misses lines the recorded background has (the NGH's own Cs137, Bi214 609 keV).  So the long
 background (record 2) is fit: the listed background rows and record 2's own search peaks as Gaussian
 columns (truth resolution) on a soft spline, scaled to the foreground live time.  Each line is given to
 the signal photopeak the scorer would pool a peak at its energy into (1 FWHM of the cluster's range). */
void run_gross( const Prepared &prep, const StudyOptions &opt, ostringstream &out )
{
  const CorpusProblem &problem = *prep.problem;
  if( !problem.long_background || !problem.long_background->gamma_counts() )
    throw runtime_error( "no long background (record 2)" );
  const InjectTruth &truth = *problem.inject_truth;
  const GlobalFit::Channels &ch = prep.ch;
  const double scale = problem.foreground->live_time() / problem.long_background->live_time();

  GlobalFit::Problem p;
  p.ch = ch;
  p.data = range_counts( *problem.long_background, ch );
  vector<double> energies, fwhms;
  vector<int> listed;
  for( size_t k = 0; k < truth.background.size(); ++k )
  {
    const TruthPhotopeak &row = truth.background[k];
    if( (row.energy < ch.edges.front()) || (row.energy > ch.edges.back()) )
      continue;
    p.columns.push_back( cluster_column( row, ch, "listed" + std::to_string( k ) ) );
    energies.push_back( row.energy );
    fwhms.push_back( row.fwhm );
    listed.push_back( 1 );
  }

  auto prefs = make_shared<PeakFitDetPrefs>();
  prefs->m_det_type = (opt.det_type == "LaBr") ? PeakFitUtils::CoarseResolutionType::LaBr
                    : ((opt.det_type == "CZT") ? PeakFitUtils::CoarseResolutionType::CZT : PeakFitUtils::CoarseResolutionType::Low);
  const vector<shared_ptr<const PeakDef>> search
        = ExperimentalAutomatedPeakSearch::search_for_peaks( problem.long_background, nullptr, nullptr, true, prefs );
  const size_t num_listed = energies.size();
  for( const shared_ptr<const PeakDef> &pk : search )
  {
    if( !pk || !pk->gausPeak() || (pk->mean() < ch.edges.front()) || (pk->mean() > ch.edges.back())
        || !(pk->amplitudeUncert() > 0.0) || ((pk->amplitude() / pk->amplitudeUncert()) < 3.0) )
      continue;
    const double f = ch.fwhm( pk->mean() );
    bool covered = false;
    for( size_t k = 0; k < num_listed; ++k )
      covered = covered || (std::fabs( energies[k] - pk->mean() ) <= 0.5*f);
    if( covered )
      continue;
    p.columns.push_back( GlobalFit::gaussian_column( ch, { { pk->mean(), f * sk_fwhm_to_sigma, 1.0 } }, "search" ) );
    energies.push_back( pk->mean() );
    fwhms.push_back( f );
    listed.push_back( 0 );
  }

  p.spline_first = p.columns.size();
  const vector<GlobalFit::Column> spline = GlobalFit::spline_columns( ch, opt.knot );
  p.columns.insert( end(p.columns), begin(spline), end(spline) );
  p.spline_count = spline.size();
  p.knot_spacing = opt.knot;
  p.smoothing_length = 0.5;
  const GlobalFit::Solution sol = GlobalFit::solve( p );
  if( !sol.ok )
    throw runtime_error( "record 2 fit failed" );

  const vector<TruthPhotopeak> &clusters = truth.merged_signal;
  for( size_t k = 0; k < energies.size(); ++k )
  {
    // FitPeaksCorpusScore's nearest_truth_cluster with the default match window (1 FWHM, >= 0.5 keV)
    int best = -1;
    double best_dist = 0.0;
    for( size_t c = 0; c < clusters.size(); ++c )
    {
      const double window = std::max( std::max( clusters[c].fwhm, fwhms[k] ), 0.5 );
      const double dist = (energies[k] < clusters[c].energy_lo) ? (clusters[c].energy_lo - energies[k])
                        : ((energies[k] > clusters[c].energy_hi) ? (energies[k] - clusters[c].energy_hi) : 0.0);
      if( (dist <= window) && ((best < 0) || (dist < best_dist)) )
      {
        best = static_cast<int>( c );
        best_dist = dist;
      }
    }
    // lines under no signal cluster are written too (cluster -1): they say where real background lines are
    out << prep.id << "\t" << best << "\t" << ((best >= 0) ? clusters[best].energy : 0.0) << "\t" << energies[k] << "\t" << listed[k]
        << "\t" << std::max( 0.0, sol.coef[k] ) * scale << "\t" << sol.coef_sigma[k] * scale << "\t" << scale << "\n";
  }
}//run_gross(...)


/** Calibration oracle: where the noise-free spectrum (record 3) puts each strong, isolated truth photopeak
 against its nominal energy.  The centroid of record 3 above a straight line through its sidebands (1.25-1.75
 FWHM out; not the true continuum, which is record 3 less the truth's lines AT their nominal energies), over
 the core (+-0.5 FWHM, iterated so the window follows the peak), is little moved by a GADRAS tail. */
void run_calib( const Prepared &prep, const StudyOptions &opt, ostringstream &out )
{
  const InjectTruth &truth = *prep.problem->inject_truth;
  const GlobalFit::Channels &ch = prep.ch;
  for( size_t c = 0; c < truth.combined.size(); ++c )
  {
    const TruthPhotopeak &t = truth.combined[c];
    if( (t.z_det() < opt.strong_z) || (t.energy < (ch.edges.front() + t.fwhm)) || (t.energy > (ch.edges.back() - t.fwhm)) )
      continue;
    bool isolated = true;
    for( size_t o = 0; isolated && (o < truth.combined.size()); ++o )
    {
      const TruthPhotopeak &u = truth.combined[o];
      isolated = (o == c) || (std::fabs( u.energy - t.energy ) > 1.5*std::max( t.fwhm, u.fwhm ))
                 || (u.area < 0.05*t.area);
    }
    // a cluster whose lines spread over more than a third of a FWHM has no single nominal energy
    double lo = t.energy, hi = t.energy;
    for( const TruthLine &l : t.lines )
    {
      if( l.area > 0.05*t.area )
      {
        lo = std::min( lo, l.energy );
        hi = std::max( hi, l.energy );
      }
    }
    if( !isolated || ((hi - lo) > (t.fwhm / 3.0)) )
      continue;

    // sideband means per keV, at the sidebands' centres
    double side_lo = 0.0, side_hi = 0.0, width_lo = 0.0, width_hi = 0.0;
    for( size_t i = 0; i < ch.n; ++i )
    {
      const double d = (ch.center[i] - t.energy) / t.fwhm, w = ch.edges[i+1] - ch.edges[i];
      if( (d >= -1.75) && (d <= -1.25) )
      {
        side_lo += prep.expected[i];
        width_lo += w;
      }else if( (d >= 1.25) && (d <= 1.75) )
      {
        side_hi += prep.expected[i];
        width_hi += w;
      }
    }
    if( !(width_lo > 0.0) || !(width_hi > 0.0) )
      continue;
    const double e_lo = t.energy - 1.5*t.fwhm, e_hi = t.energy + 1.5*t.fwhm;
    const double d_lo = side_lo / width_lo, d_hi = side_hi / width_hi;
    const auto baseline = [&]( const size_t i ) -> double {
      const double frac = (ch.center[i] - e_lo) / (e_hi - e_lo);
      return (d_lo + frac*(d_hi - d_lo)) * (ch.edges[i+1] - ch.edges[i]);
    };

    double centroid = t.energy, sum = 0.0;
    for( int it = 0; it < 4; ++it )
    {
      double s = 0.0, se = 0.0;
      for( size_t i = 0; i < ch.n; ++i )
      {
        if( std::fabs( ch.center[i] - centroid ) > 0.5*t.fwhm )
          continue;
        const double v = std::max( 0.0, prep.expected[i] - baseline( i ) );
        s += v;
        se += v * ch.center[i];
      }
      if( !(s > 0.0) )
        break;
      centroid = se / s;
      sum = s;
    }
    if( !(sum > 0.0) )
      continue;
    out << prep.id << "\t" << t.energy << "\t" << centroid << "\t" << (centroid - t.energy) << "\t" << t.fwhm
        << "\t" << t.z_det() << "\t" << (t.signal ? 1 : 0) << "\n";
  }
}//run_calib(...)



/* ---------------------------------------------------------------------------------------------------------------
 contshape: which ROI continuum form describes the scatter under a scintillator photopeak.

 For isolated, strong truth lines it fits the line's own peak (the truth cluster's lines, at their truth energies
 and widths, one amplitude) plus each candidate continuum over a ROI, to the noise-free spectrum (record 3) and to
 Poisson replicas of it, and compares the area with the GADRAS truth and the fitted continuum with the true one
 (record 3 less the truth lines).  With the peak's mean and width fixed, every form but a fitted decay length is
 linear least squares: each peak has its own step coefficient, so the CDF steps' "coefficient x area" is one
 linear term.  Other truth lines inside the ROI are known: held at their truth areas.
 --------------------------------------------------------------------------------------------------------------- */

enum class CsStep { None, Cdf, CdfBiLinear, Decay, DecayCdf, Ramp, RampShared, Oracle };
enum class CsLambda { None, KFwhm, Span, Fitted };

struct CsForm
{
  string name;
  int npoly = 2;          // polynomial terms in (E - E0)/FWHM
  CsStep step = CsStep::None;
  CsLambda lambda = CsLambda::None;
  double k = 0.0;         // CsLambda::KFwhm: decay length in FWHM
};

const vector<CsForm> &cs_all_forms()
{
  static const vector<CsForm> forms = {
    { "Linear", 2, CsStep::None },
    { "Quadratic", 3, CsStep::None },
    { "FlatStepCDF", 1, CsStep::Cdf },
    { "LinearStepCDF", 2, CsStep::Cdf },
    { "BiLinearStepCDF", 2, CsStep::CdfBiLinear },
    { "DecayK1_Lin", 2, CsStep::Decay, CsLambda::KFwhm, 1.0 },
    { "DecayK3_Lin", 2, CsStep::Decay, CsLambda::KFwhm, 3.0 },
    { "DecayK3_Quad", 3, CsStep::Decay, CsLambda::KFwhm, 3.0 },
    { "DecaySpan_Lin", 2, CsStep::Decay, CsLambda::Span },
    { "DecaySpan_Quad", 3, CsStep::Decay, CsLambda::Span },
    { "DecayFit_Lin", 2, CsStep::Decay, CsLambda::Fitted },
    { "DecayFit_Quad", 3, CsStep::Decay, CsLambda::Fitted },
    { "DecaySpanFlat", 1, CsStep::Decay, CsLambda::Span },
    // single scatter (a decaying step per peak) plus multiple scatter (a level step shared like InterSpec's): unbounded
    { "DecayFlat_Lin", 2, CsStep::DecayCdf, CsLambda::Span },
    // a ramp per peak from 0 at E(theta) up to the line: theta = 180 deg (k = 1 - cos(theta) = 2), or 90 deg (forward scatter)
    { "Ramp_Lin", 2, CsStep::Ramp, CsLambda::None, 2.0 },
    { "Ramp90_Lin", 2, CsStep::Ramp, CsLambda::None, 1.0 },
    // one coefficient on the peaks' area-weighted ramps, as InterSpec shares a CDF step (same as Ramp_Lin for one peak)
    { "RampShared_Lin", 2, CsStep::RampShared, CsLambda::None, 2.0 },
    { "Oracle", 0, CsStep::Oracle }
  };
  return forms;
}


/** The line under test: its truth cluster's lines, normalized weights. */
struct CsLine
{
  const TruthPhotopeak *cluster = nullptr;
  vector<GlobalFit::Line> lines;   // energy, sigma, weight (weights sum to 1)
  double energy = 0.0;             // area-weighted centroid
  double fwhm = 0.0;               // resolution at the line (truth model)
  double area = 0.0;
  double z = 0.0;
  bool single = true;              // one line carries >= 99 % of the cluster
  // A doublet has two components (peaks), each with its own amplitude; `comp` says which each line belongs to, and
  //  each component's line weights sum to 1.  Empty `comp` = one component.
  int ncomp = 1;
  vector<int> comp;
  vector<double> comp_energy, comp_fwhm, comp_area;
  const TruthPhotopeak *cluster2 = nullptr;
};


/** Peak shape (skew) every peak column uses. */
struct CsShape
{
  PeakDef::SkewType type = PeakDef::SkewType::NoSkew;
  vector<double> pars;
};


/** One ROI fit problem: channels [c0, c1] of the full spectrum. */
struct CsRoi
{
  size_t c0 = 0, c1 = 0;
  string extent;                   // policy | pm2 | pm3 | pm4
  vector<float> edges;             // n + 1 channel lower edges
  vector<double> expected;         // record 3 (n)
  vector<double> true_cont;        // record 3 less every truth line (n)
  double a_in = 0.0;               // PeakFitLM's input amplitude, for its step bound; 0 = the fitted area
  vector<double> neighbours;       // other truth lines inside the ROI, at truth areas (n)
  vector<double> data0;            // record 0
  size_t num_neighbours = 0;
  PeakContinuum::OffsetType policy_type = PeakContinuum::OffsetType::NoOffset;
  size_t n() const { return c1 - c0 + 1; }
  double lower() const { return edges.front(); }
  double upper() const { return edges.back(); }
};


/** Nonlinear parameters: peak shift (in sigma), ln width scale, ln(decay length / FWHM). */
struct CsTheta
{
  double shift = 0.0, ln_scale = 0.0, ln_lambda = std::log( 3.0 );
};


struct CsFit
{
  bool ok = false;
  double area = 0.0, area_sigma = 0.0;
  double chi2 = 0.0;               // with the weights used
  size_t dof = 0;
  CsTheta theta;
  vector<double> cont;             // fitted continuum (n)
  vector<double> total;            // fitted model (n)
  vector<double> area_weight;      // d(area)/d(data_i) at the solution (fixed-shape fits)
  vector<double> beta;             // the linear parameters
  vector<bool> fixed;              // ... held at a step bound
  bool bound_hit = false;          // a step coefficient sits on its bound
  double step_ratio = std::numeric_limits<double>::quiet_NaN();  // step height at the line / continuum level
};


/** The columns of a form for given nonlinear parameters; `offset` gets the fixed counts. */
struct CsDesign
{
  Eigen::MatrixXd A;               // n x m; column 0 is the peak (unit total area)
  vector<double> offset;           // fixed counts: the neighbouring truth lines, plus offset_cont
  vector<double> offset_cont;      // the part of `offset` that is continuum (the Oracle form's true continuum)
  vector<bool> cont_col;           // which columns are continuum
  vector<double> dx;               // channel widths (keV)
  // PeakFitLM's step bound: |beta_k| <= bound_coef[k] * (continuum density) * (area / a_in); 0 = unbounded.  The
  //  density is from the ROI's edge channels, as cdf_step_scale_for_roi() takes it.
  vector<double> bound_coef;
  double a_in = 0.0;               // the input peak amplitude PeakFitLM scales by; 0 = the fitted area
  int step_col = -1;               // the first step column (its coefficient is the step height at the line)
};

/** PeakFitLM bounds its CDF-step coefficients (sm_cdf_step_bound); off to see the unbounded forms. */
bool s_cs_step_bound = true;

CsDesign cs_design( const CsRoi &roi, const CsLine &line, const CsShape &shape, const CsForm &form, const CsTheta &th )
{
  const size_t n = roi.n();
  const double sigma0 = line.fwhm * sk_fwhm_to_sigma;
  const double shift = th.shift * sigma0, scale = std::exp( th.ln_scale );

  // Peaks: one column per component; each component's lines shifted together and widened together
  const int ncomp = std::max( 1, line.ncomp );
  vector<vector<double>> peak( ncomp, vector<double>( n, 0.0 ) );
  for( size_t li = 0; li < line.lines.size(); ++li )
  {
    const GlobalFit::Line &l = line.lines[li];
    const int c = line.comp.empty() ? 0 : line.comp[li];
    PeakDists::photopeak_function_integral<double>( l.energy + shift, l.sigma * scale, l.weight, shape.type,
                                                    shape.pars.empty() ? nullptr : shape.pars.data(), n, roi.edges.data(),
                                                    peak[c].data() );
  }
  // ROI-anchored CDF at channel centers, as PeakFit_imp.hpp's unit_pdf_to_cdf builds it
  vector<vector<double>> cdf( ncomp, vector<double>( n, 0.0 ) );
  for( int c = 0; c < ncomp; ++c )
  {
    double cumsum = 0.0;
    for( size_t i = 0; i < n; ++i )
    {
      cdf[c][i] = cumsum + 0.5*peak[c][i];
      cumsum += peak[c][i];
    }
  }
  vector<double> ce( ncomp ), cf( ncomp ), sw( ncomp, 1.0 );   // component energy, FWHM, shared-step weight
  double sw_sum = 0.0;
  for( int c = 0; c < ncomp; ++c )
  {
    ce[c] = ((ncomp == 1) ? line.energy : line.comp_energy[c]) + shift;
    cf[c] = (ncomp == 1) ? line.fwhm : line.comp_fwhm[c];
    sw[c] = (ncomp == 1) ? 1.0 : line.comp_area[c];
    sw_sum += sw[c];
  }
  for( double &v : sw )
    v /= sw_sum;

  const double e0 = ce[0];
  const double ref = e0, f = cf[0];
  const int npoly = form.npoly;
  int nstep = 0;
  switch( form.step )
  {
    case CsStep::None: case CsStep::Oracle: nstep = 0; break;
    case CsStep::Cdf: case CsStep::RampShared: nstep = 1; break;   // InterSpec's: one coefficient on the amplitude-weighted CDFs
    case CsStep::CdfBiLinear: nstep = 2; break;
    case CsStep::Decay: case CsStep::Ramp: nstep = ncomp; break;   // one per peak
    case CsStep::DecayCdf: nstep = ncomp + 1; break;
  }
  const int m = ncomp + npoly + nstep;
  CsDesign d;
  d.A.resize( n, m );
  d.cont_col.assign( m, true );
  for( int c = 0; c < ncomp; ++c )
    d.cont_col[c] = false;
  d.offset = roi.neighbours;
  d.offset_cont.assign( n, 0.0 );
  d.dx.resize( n );
  d.bound_coef.assign( m, 0.0 );
  d.a_in = roi.a_in;
  const int s0 = ncomp + npoly;
  if( nstep > 0 )
    d.step_col = s0;
  // InterSpec's CDF steps: +-2 on (step / continuum level), and on (slope * ROI width / level) for BiLinearStepCDF
  if( s_cs_step_bound && ((form.step == CsStep::Cdf) || (form.step == CsStep::CdfBiLinear)) )
    d.bound_coef[s0] = 2.0;
  if( s_cs_step_bound && (form.step == CsStep::CdfBiLinear) )
    d.bound_coef[s0 + 1] = 2.0 / (roi.upper() - roi.lower());
  if( form.step == CsStep::Oracle )
  {
    for( size_t i = 0; i < n; ++i )
      d.offset[i] += roi.true_cont[i];
    d.offset_cont = roi.true_cont;
  }

  vector<double> lambda( ncomp, 0.0 ), e_min( ncomp, 0.0 );
  for( int c = 0; c < ncomp; ++c )
  {
    const double one_minus_cos = ((form.step == CsStep::Ramp) || (form.step == CsStep::RampShared)) ? form.k : 2.0;
    e_min[c] = ce[c] / (1.0 + one_minus_cos*ce[c]/sk_electron_mass);
    if( (form.step == CsStep::Decay) || (form.step == CsStep::DecayCdf) )
    {
      switch( form.lambda )
      {
        case CsLambda::KFwhm:  lambda[c] = form.k * cf[c]; break;
        case CsLambda::Span:   lambda[c] = ce[c] - e_min[c]; break;
        case CsLambda::Fitted: lambda[c] = std::exp( th.ln_lambda ) * cf[c]; break;
        case CsLambda::None:   lambda[c] = 3.0*cf[c]; break;
      }
    }
  }

  for( size_t i = 0; i < n; ++i )
  {
    const double x0 = roi.edges[i], x1 = roi.edges[i+1], dx = x1 - x0, x = 0.5*(x0 + x1);
    d.dx[i] = dx;
    for( int c = 0; c < ncomp; ++c )
      d.A( i, c ) = peak[c][i];
    const double u0 = (x0 - ref)/f, u1 = (x1 - ref)/f;
    double p0 = u0, p1 = u1;
    for( int k = 0; k < npoly; ++k )
    {
      d.A( i, ncomp + k ) = f * (p1 - p0) / (k + 1.0);   // integral of ((E - ref)/f)^k over the channel
      p0 *= u0;
      p1 *= u1;
    }
    double shared_cdf = 0.0;
    for( int c = 0; c < ncomp; ++c )
      shared_cdf += sw[c] * cdf[c][i];
    switch( form.step )
    {
      case CsStep::None: case CsStep::Oracle:
        break;
      case CsStep::Cdf:
        d.A( i, s0 ) = shared_cdf * dx;
        break;
      case CsStep::CdfBiLinear:
        // referenced to the ROI's lower edge, in keV, as PeakFitLM sets up a new continuum - so the bound means the same
        d.A( i, s0 ) = shared_cdf * dx;
        d.A( i, s0 + 1 ) = shared_cdf * dx * (x - roi.lower());
        break;
      case CsStep::Decay:
        for( int c = 0; c < ncomp; ++c )
          d.A( i, s0 + c ) = (1.0 - cdf[c][i]) * std::exp( -std::max( 0.0, ce[c] - x ) / lambda[c] ) * dx;
        break;
      case CsStep::DecayCdf:
        for( int c = 0; c < ncomp; ++c )
          d.A( i, s0 + c ) = (1.0 - cdf[c][i]) * std::exp( -std::max( 0.0, ce[c] - x ) / lambda[c] ) * dx;
        d.A( i, s0 + ncomp ) = shared_cdf * dx;
        break;
      case CsStep::Ramp:
        for( int c = 0; c < ncomp; ++c )
          d.A( i, s0 + c ) = (1.0 - cdf[c][i]) * std::min( 1.0, std::max( 0.0, (x - e_min[c])/(ce[c] - e_min[c]) ) ) * dx;
        break;
      case CsStep::RampShared:
        d.A( i, s0 ) = 0.0;
        for( int c = 0; c < ncomp; ++c )
          d.A( i, s0 ) += sw[c] * (1.0 - cdf[c][i]) * std::min( 1.0, std::max( 0.0, (x - e_min[c])/(ce[c] - e_min[c]) ) ) * dx;
        break;
    }
  }//for( channels )
  return d;
}//cs_design(...)


/** Weighted LLS of `y - offset` on the design; fills area, its sigma, continuum and model.

 Bounded step coefficients (CsDesign::bound_coef) are held by an active set: solve, hold the worst violator at its
 bound, re-solve the rest.  When the bound scales with the fitted area (a_in > 0), the held values follow it.
 */
bool cs_lls( const CsDesign &d, const vector<double> &y, const vector<double> &w, CsFit &fit, const bool want_weights )
{
  const size_t n = y.size();
  const Eigen::Index m = d.A.cols();

  // The continuum density from the ROI's edge channels, as cdf_step_scale_for_roi() takes it
  double density = 0.0;
  {
    const size_t nedge = std::max( size_t(1), std::min( size_t(4), n/4 ) );
    double lo = 0.0, hi = 0.0, lo_w = 0.0, hi_w = 0.0, sum = 0.0, width = 0.0;
    for( size_t i = 0; i < n; ++i )
    {
      sum += y[i];
      width += d.dx[i];
      if( i < nedge )
      {
        lo += y[i];
        lo_w += d.dx[i];
      }
      if( (i + nedge) >= n )
      {
        hi += y[i];
        hi_w += d.dx[i];
      }
    }
    density = 0.5*(lo/lo_w + hi/hi_w);
    if( !std::isfinite( density ) || (density <= 0.0) )
      density = sum / width;
    if( !std::isfinite( density ) || (density <= 0.0) )
      density = 1.0 / width;
  }

  vector<bool> fixed( m, false );
  vector<double> sign( m, 0.0 );
  Eigen::VectorXd beta = Eigen::VectorXd::Zero( m );
  Eigen::MatrixXd cov_free;
  vector<Eigen::Index> free_cols;
  double area_ratio = 1.0;
  for( int pass = 0; pass < 20; ++pass )
  {
    free_cols.clear();
    for( Eigen::Index k = 0; k < m; ++k )
      if( !fixed[k] )
        free_cols.push_back( k );
    // the held columns' values at the current area
    for( Eigen::Index k = 0; k < m; ++k )
      if( fixed[k] )
        beta( k ) = sign[k] * d.bound_coef[k] * density * area_ratio;

    const Eigen::Index mf = static_cast<Eigen::Index>( free_cols.size() );
    Eigen::MatrixXd Aw( n, mf );
    Eigen::VectorXd yw( n );
    for( size_t i = 0; i < n; ++i )
    {
      const double sw = std::sqrt( w[i] );
      double target = y[i] - d.offset[i];
      for( Eigen::Index k = 0; k < m; ++k )
        if( fixed[k] )
          target -= d.A( i, k ) * beta( k );
      for( Eigen::Index j = 0; j < mf; ++j )
        Aw( i, j ) = sw * d.A( i, free_cols[j] );
      yw( i ) = sw * target;
    }
    const Eigen::MatrixXd N = Aw.transpose() * Aw;
    const Eigen::LDLT<Eigen::MatrixXd> ldlt( N );
    if( ldlt.info() != Eigen::Success )
      return false;
    const Eigen::VectorXd bf = ldlt.solve( Aw.transpose() * yw );
    if( !bf.allFinite() )
      return false;
    cov_free = ldlt.solve( Eigen::MatrixXd::Identity( mf, mf ) );
    for( Eigen::Index j = 0; j < mf; ++j )
      beta( free_cols[j] ) = bf( j );

    const double new_ratio = (d.a_in > 0.0) ? std::fabs( beta( 0 ) ) / d.a_in : 1.0;
    // the worst violation among the free bounded columns
    Eigen::Index worst = -1;
    double worst_excess = 1.0 + 1.0E-9;
    for( Eigen::Index k = 1; k < m; ++k )
    {
      if( fixed[k] || (d.bound_coef[k] <= 0.0) )
        continue;
      const double excess = std::fabs( beta( k ) ) / (d.bound_coef[k] * density * new_ratio);
      if( excess > worst_excess )
      {
        worst_excess = excess;
        worst = k;
      }
    }
    const bool ratio_moved = std::fabs( new_ratio - area_ratio ) > 1.0E-10 * std::max( 1.0, area_ratio );
    area_ratio = new_ratio;
    if( worst >= 0 )
    {
      fixed[worst] = true;
      sign[worst] = (beta( worst ) < 0.0) ? -1.0 : 1.0;
      continue;
    }
    bool any_fixed = false;
    for( Eigen::Index k = 0; k < m; ++k )
      any_fixed = any_fixed || fixed[k];
    if( !any_fixed || !ratio_moved )
      break;
  }//for( active-set passes )

  fit.beta.assign( beta.data(), beta.data() + m );
  fit.fixed = fixed;
  fit.bound_hit = false;
  for( Eigen::Index k = 0; k < m; ++k )
    fit.bound_hit = fit.bound_hit || fixed[k];
  fit.step_ratio = (d.step_col >= 0) ? beta( d.step_col ) / density : std::numeric_limits<double>::quiet_NaN();
  fit.area = beta( 0 );
  assert( !fixed[0] && (free_cols.front() == 0) );
  fit.area_sigma = std::sqrt( std::max( cov_free( 0, 0 ), 0.0 ) );
  if( fit.bound_hit )
  {
    // As PeakFitLM reports it: its step coefficients are Ceres parameters, and Ceres' covariance ignores their
    //  bounds, so a held step still contributes its variance to the area's.
    Eigen::MatrixXd Aw( n, m );
    for( size_t i = 0; i < n; ++i )
      Aw.row( i ) = std::sqrt( w[i] ) * d.A.row( i );
    const Eigen::MatrixXd cov_all = (Aw.transpose() * Aw).completeOrthogonalDecomposition().pseudoInverse();
    if( cov_all.allFinite() && (cov_all( 0, 0 ) > 0.0) )
      fit.area_sigma = std::sqrt( cov_all( 0, 0 ) );
  }
  fit.cont.assign( n, 0.0 );
  fit.total.assign( n, 0.0 );
  fit.chi2 = 0.0;
  // `cont` is the continuum alone (comparable to the true continuum); `total` adds the peaks and the fixed neighbours
  for( size_t i = 0; i < n; ++i )
  {
    double cont = d.offset_cont[i], total = d.offset[i];
    for( Eigen::Index k = 0; k < m; ++k )
    {
      total += d.A( i, k ) * beta( k );
      if( d.cont_col[k] )
        cont += d.A( i, k ) * beta( k );
    }
    fit.cont[i] = cont;
    fit.total[i] = total;
    fit.chi2 += w[i] * std::pow( y[i] - fit.total[i], 2.0 );
  }
  fit.dof = (n > static_cast<size_t>( m )) ? (n - m) : 0;
  if( want_weights )
  {
    // area = row 0 of (A'WA)^-1 A'W (free columns) applied to (y - offset - held steps); a held step's value only
    //  depends on the data through the density, which we ignore here
    const Eigen::Index mf = static_cast<Eigen::Index>( free_cols.size() );
    fit.area_weight.assign( n, 0.0 );
    for( size_t i = 0; i < n; ++i )
    {
      double v = 0.0;
      for( Eigen::Index j = 0; j < mf; ++j )
        v += d.A( i, free_cols[j] ) * cov_free( 0, j );
      fit.area_weight[i] = w[i] * v;
    }
  }
  fit.ok = std::isfinite( fit.area );
  return fit.ok;
}//cs_lls(...)


/** Which nonlinear parameters a fit frees: the decay length of a fitted-lambda form, and the peak's shift and width
 scale when `free_shape`. */
vector<int> cs_free_params( const CsForm &form, const bool free_shape )
{
  vector<int> answer;
  if( free_shape )
  {
    answer.push_back( 0 );
    answer.push_back( 1 );
  }
  if( (form.step == CsStep::Decay) && (form.lambda == CsLambda::Fitted) )
    answer.push_back( 2 );
  return answer;
}

/** Linear plus nonlinear parameters a fit of `form` has on this ROI. */
size_t cs_num_params( const CsRoi &roi, const CsLine &line, const CsShape &shape, const CsForm &form, const bool free_shape )
{
  return static_cast<size_t>( cs_design( roi, line, shape, form, CsTheta() ).A.cols() ) + cs_free_params( form, free_shape ).size();
}

double &cs_theta_par( CsTheta &th, const int k )
{
  return (k == 0) ? th.shift : ((k == 1) ? th.ln_scale : th.ln_lambda);
}

void cs_clamp( CsTheta &th )
{
  th.shift = std::min( 2.0, std::max( -2.0, th.shift ) );
  th.ln_scale = std::min( std::log( 2.0 ), std::max( std::log( 0.5 ), th.ln_scale ) );
  th.ln_lambda = std::min( std::log( 200.0 ), std::max( std::log( 0.2 ), th.ln_lambda ) );
}


/** Profile chi2 over the nonlinear parameters by Levenberg-Marquardt (numeric Jacobian of the profiled
 residuals), linear parameters by LLS at each point. */
CsFit cs_fit( const CsRoi &roi, const CsLine &line, const CsShape &shape, const CsForm &form, const vector<double> &y,
              const vector<double> &w, const bool free_shape, const bool want_weights, CsTheta start = CsTheta() )
{
  const vector<int> pars = cs_free_params( form, free_shape );
  cs_clamp( start );
  CsFit best;
  if( !cs_lls( cs_design( roi, line, shape, form, start ), y, w, best, want_weights && pars.empty() ) )
    return best;
  best.theta = start;
  if( pars.empty() )
    return best;

  const size_t n = y.size(), np = pars.size();
  const auto residuals = [&]( const CsTheta &th, CsFit &f ) -> bool {
    if( !cs_lls( cs_design( roi, line, shape, form, th ), y, w, f, false ) )
      return false;
    f.theta = th;
    return true;
  };
  const auto rvec = [&]( const CsFit &f, Eigen::VectorXd &r ){
    r.resize( n );
    for( size_t i = 0; i < n; ++i )
      r( i ) = std::sqrt( w[i] ) * (y[i] - f.total[i]);
  };

  double mu = 1.0E-3;
  Eigen::VectorXd r0;
  rvec( best, r0 );
  for( int iter = 0; iter < 60; ++iter )
  {
    Eigen::MatrixXd J( n, np );
    for( size_t k = 0; k < np; ++k )
    {
      const double h = 1.0E-4;
      CsTheta tp = best.theta, tm = best.theta;
      cs_theta_par( tp, pars[k] ) += h;
      cs_theta_par( tm, pars[k] ) -= h;
      CsFit fp, fm;
      if( !residuals( tp, fp ) || !residuals( tm, fm ) )
        return best;
      Eigen::VectorXd rp, rm;
      rvec( fp, rp );
      rvec( fm, rm );
      J.col( k ) = (rp - rm) / (2.0*h);
    }
    const Eigen::MatrixXd JtJ = J.transpose() * J;
    const Eigen::VectorXd g = J.transpose() * r0;
    bool improved = false;
    for( int tries = 0; tries < 12; ++tries )
    {
      Eigen::MatrixXd M = JtJ;
      for( size_t k = 0; k < np; ++k )
        M( k, k ) += mu * std::max( JtJ( k, k ), 1.0E-12 );
      const Eigen::VectorXd step = -M.ldlt().solve( g );
      CsTheta trial = best.theta;
      for( size_t k = 0; k < np; ++k )
        cs_theta_par( trial, pars[k] ) += step( k );
      cs_clamp( trial );
      CsFit f;
      if( step.allFinite() && residuals( trial, f ) && (f.chi2 < best.chi2) )
      {
        const double gain = best.chi2 - f.chi2;
        best = f;
        rvec( best, r0 );
        mu = std::max( mu * 0.3, 1.0E-9 );
        improved = true;
        if( gain < 1.0E-7 * std::max( 1.0, best.chi2 ) )
          iter = 1000;
        break;
      }
      mu *= 10.0;
    }
    if( !improved )
      break;
  }//for( LM iterations )

  // Area uncertainty with the nonlinear parameters free: full Jacobian of the model in (linear, nonlinear) at the solution
  {
    const CsDesign d = cs_design( roi, line, shape, form, best.theta );
    const Eigen::Index m = d.A.cols();
    const Eigen::VectorXd beta = Eigen::Map<const Eigen::VectorXd>( best.beta.data(), m );
    Eigen::MatrixXd J( n, m + static_cast<Eigen::Index>( np ) );
    J.leftCols( m ) = d.A;   // a held step's column stays: see cs_lls()
    // model derivative at fixed linear parameters: numeric
    for( size_t k = 0; k < np; ++k )
    {
      const double h = 1.0E-4;
      CsTheta tp = best.theta, tm = best.theta;
      cs_theta_par( tp, pars[k] ) += h;
      cs_theta_par( tm, pars[k] ) -= h;
      const CsDesign dp = cs_design( roi, line, shape, form, tp ), dm = cs_design( roi, line, shape, form, tm );
      J.col( m + k ) = ((dp.A * beta) - (dm.A * beta)) / (2.0*h);
    }
    Eigen::MatrixXd Jw = J;
    for( size_t i = 0; i < n; ++i )
      Jw.row( i ) *= std::sqrt( w[i] );
    const Eigen::MatrixXd N = Jw.transpose() * Jw;
    const Eigen::MatrixXd cov = N.completeOrthogonalDecomposition().pseudoInverse();
    if( cov.allFinite() )
      best.area_sigma = std::sqrt( std::max( cov( 0, 0 ), 0.0 ) );
    best.dof = (n > static_cast<size_t>( m + np )) ? (n - m - np) : 0;
  }
  return best;
}//cs_fit(...)


/** Poisson maximum likelihood by iteratively reweighted fits (weights 1/max(model, 0.5)), from Neyman weights. */
CsFit cs_fit_poisson( const CsRoi &roi, const CsLine &line, const CsShape &shape, const CsForm &form,
                      const vector<double> &y, const bool free_shape, const CsTheta &start )
{
  const size_t n = y.size();
  vector<double> w( n );
  for( size_t i = 0; i < n; ++i )
    w[i] = 1.0 / std::max( y[i], 1.0 );
  CsFit fit = cs_fit( roi, line, shape, form, y, w, free_shape, false, start );
  for( int it = 0; fit.ok && (it < 3); ++it )
  {
    for( size_t i = 0; i < n; ++i )
      w[i] = 1.0 / std::max( fit.total[i], 0.5 );
    const CsFit next = cs_fit( roi, line, shape, form, y, w, free_shape, false, fit.theta );
    if( !next.ok )
      break;
    const bool converged = std::fabs( next.area - fit.area ) < 1.0E-4 * std::max( 1.0, fit.area_sigma );
    fit = next;
    if( converged )
      break;
  }
  // Pearson chi2 at the final model
  if( fit.ok )
  {
    fit.chi2 = 0.0;
    for( size_t i = 0; i < n; ++i )
      fit.chi2 += std::pow( y[i] - fit.total[i], 2.0 ) / std::max( fit.total[i], 0.5 );
  }
  return fit;
}//cs_fit_poisson(...)


/** A GADRAS detector directory's fixed skew (as PeakFitDetPrefs gives it), loaded once. */
CsShape cs_detector_shape( const string &dir )
{
  static std::mutex s_mutex;
  static map<string,CsShape> s_shapes;
  std::lock_guard<std::mutex> lock( s_mutex );
  if( s_shapes.count( dir ) )
    return s_shapes[dir];
  CsShape shape;
  if( !dir.empty() )
  {
    auto drf = make_shared<DetectorPeakResponse>();
    drf->fromGadrasDirectory( dir );
    const shared_ptr<const PeakFitDetPrefs> prefs = drf->peakFitDetPrefs();
    if( prefs && (prefs->m_peak_skew_type != PeakDef::SkewType::NoSkew) )
    {
      shape.type = prefs->m_peak_skew_type;
      shape.pars.assign( PeakDef::num_skew_parameters( shape.type ), 0.0 );
      for( size_t k = 0; k < shape.pars.size(); ++k )
      {
        if( !prefs->m_lower_energy_skew[k].has_value() )
          throw runtime_error( "detector " + dir + " leaves skew parameter " + std::to_string( k ) + " to the fit" );
        shape.pars[k] = *prefs->m_lower_energy_skew[k];
      }
    }
  }
  s_shapes[dir] = shape;
  return shape;
}//cs_detector_shape(...)


string geometry_of( const string &id )
{
  if( id.find( "_Phantom" ) != string::npos )
    return "Phantom";
  if( id.find( "_Unsh" ) != string::npos )
    return "Unsh";
  if( id.find( "_Sh" ) != string::npos )
    return "Sh";
  return "other";
}


/** The channels [c0, c1] holding [lo, hi] keV. */
bool cs_make_roi( const Prepared &prep, const CsLine &line, const vector<CsLine> &all_lines, const double lo, const double hi,
                  const string &extent, CsRoi &roi, const CsShape &shape )
{
  const SpecUtils::Measurement &fg = *prep.problem->foreground;
  const size_t nch = fg.num_gamma_channels();
  if( (lo < prep.ch.edges.front()) || (hi > prep.ch.edges.back()) )
    return false;
  roi.c0 = fg.find_gamma_channel( static_cast<float>( lo ) );
  roi.c1 = fg.find_gamma_channel( static_cast<float>( hi ) );
  if( (roi.c1 >= nch) || (roi.c1 < (roi.c0 + 4)) || (roi.c0 < prep.ch.first) || (roi.c1 >= (prep.ch.first + prep.ch.n)) )
    return false;
  roi.extent = extent;
  const size_t n = roi.n();
  const shared_ptr<const vector<float>> &energies = prep.problem->expected->channel_energies();
  roi.edges.assign( energies->begin() + roi.c0, energies->begin() + roi.c1 + 2 );
  roi.expected.resize( n );
  roi.true_cont.resize( n );
  roi.data0.resize( n );
  const vector<float> &rec3 = *prep.problem->expected->gamma_counts();
  const vector<float> &rec0 = *prep.problem->foreground->gamma_counts();
  for( size_t i = 0; i < n; ++i )
  {
    roi.expected[i] = rec3[roi.c0 + i];
    roi.data0[i] = rec0[roi.c0 + i];
    roi.true_cont[i] = prep.true_cont[roi.c0 + i - prep.ch.first];
  }
  // Other truth lines (every cluster but this one) at their truth areas
  roi.neighbours.assign( n, 0.0 );
  roi.num_neighbours = 0;
  const InjectTruth &truth = *prep.problem->inject_truth;
  for( const TruthPhotopeak &c : truth.combined )
  {
    if( (&c == line.cluster) || (&c == line.cluster2) )
      continue;
    const vector<TruthLine> lines = c.lines.empty() ? vector<TruthLine>{ TruthLine{ c.energy, c.area, c.fwhm, "Peak" } } : c.lines;
    for( const TruthLine &l : lines )
    {
      const double s = l.fwhm * sk_fwhm_to_sigma;
      if( !(l.area > 0.0) || (l.energy < (roi.lower() - 6.0*s)) || (l.energy > (roi.upper() + 6.0*s)) )
        continue;
      PeakDists::photopeak_function_integral<double>( l.energy, s, l.area, PeakDef::SkewType::NoSkew, nullptr, n,
                                                      roi.edges.data(), roi.neighbours.data() );
      if( (l.energy > roi.lower()) && (l.energy < roi.upper()) && (l.area > 0.001*line.area) )
        roi.num_neighbours += 1;
    }
  }
  (void)all_lines;

  // A skewed detector (GADRAS CZT): its truth peaks carry the tail, so the true continuum and the neighbours are record 3
  //  less the truth lines in THAT shape - lines above and below the ROI included, as tails reach into it
  if( shape.type != PeakDef::SkewType::NoSkew )
  {
    vector<double> all( n, 0.0 );
    roi.neighbours.assign( n, 0.0 );
    for( const TruthPhotopeak &c : truth.combined )
    {
      const bool own = (&c == line.cluster) || (&c == line.cluster2);
      const vector<TruthLine> lines = c.lines.empty() ? vector<TruthLine>{ TruthLine{ c.energy, c.area, c.fwhm, "Peak" } } : c.lines;
      for( const TruthLine &l : lines )
      {
        const double s = l.fwhm * sk_fwhm_to_sigma;
        if( !(l.area > 0.0) || (l.energy < (roi.lower() - 20.0*s)) )
          continue;
        vector<double> counts( n, 0.0 );
        PeakDists::photopeak_function_integral<double>( l.energy, s, l.area, shape.type, shape.pars.data(), n, roi.edges.data(),
                                                        counts.data() );
        for( size_t i = 0; i < n; ++i )
        {
          all[i] += counts[i];
          if( !own )
            roi.neighbours[i] += counts[i];
        }
      }
    }
    for( size_t i = 0; i < n; ++i )
      roi.true_cont[i] = roi.expected[i] - all[i];
  }
  return true;
}//cs_make_roi(...)


/** Fit of an existing InterSpec continuum type by PeakFitLM to record 3 x1000 (one Gaussian, no neighbours), for the
 check that cs_fit reproduces it. Returns the area / 1000, or NaN. */
double cs_peakfitlm_area( const Prepared &prep, const CsRoi &roi, const CsLine &line, const PeakContinuum::OffsetType type,
                          const bool free_shape, const PeakFitUtils::CoarseResolutionType det_type )
{
  const double scale = 1000.0;
  vector<float> counts( prep.problem->expected->gamma_counts()->begin(), prep.problem->expected->gamma_counts()->end() );
  for( size_t i = 0; i < roi.n(); ++i )
    counts[roi.c0 + i] = static_cast<float>( roi.expected[i] - roi.neighbours[i] );
  for( float &c : counts )
    c = static_cast<float>( scale * std::max( 0.0f, c ) );
  auto meas = make_shared<SpecUtils::Measurement>( *prep.problem->expected );
  meas->set_gamma_counts( make_shared<const vector<float>>( std::move(counts) ), prep.problem->expected->live_time(),
                          prep.problem->expected->real_time() );
  auto cont = make_shared<PeakContinuum>();
  cont->setType( type );
  // find_gamma_channel floors, so the ROI's last channel's upper edge would bring in one more channel
  const double top_dx = roi.edges[roi.n()] - roi.edges[roi.n() - 1];
  cont->setRange( roi.lower(), roi.upper() - 0.001*top_dx );
  auto p = make_shared<PeakDef>( line.lines.front().energy, line.lines.front().sigma, scale * line.area );
  p->setContinuum( cont );
  p->setFitFor( PeakDef::Mean, free_shape );
  p->setFitFor( PeakDef::Sigma, free_shape );
  try
  {
    const vector<shared_ptr<const PeakDef>> fit = PeakFitLM::fit_peaks_in_roi_LM( { p }, meas, det_type );
    if( fit.size() != 1 )
      return std::numeric_limits<double>::quiet_NaN();
    if( getenv( "CS_DEBUG" ) )
    {
      // the plain LLS, for comparison
      const vector<float> &cts = *meas->gamma_counts();
      const float *x = meas->channel_energies()->data() + roi.c0;
      vector<double> amps, cc, au, cu;
      const double chi2 = ::fit_amp_and_offset( x, cts.data() + roi.c0, roi.n(), type, roi.lower(),
                                     { line.lines.front().energy }, { line.lines.front().sigma }, {}, PeakDef::SkewType::NoSkew,
                                     nullptr, amps, cc, au, cu );
      fprintf( stderr, "LLS amp=%.2f chi2=%.6g cc=%.6g,%.6g\n", amps.empty() ? -1.0 : amps[0] / scale, chi2, cc.size() > 0 ? cc[0] : 0.0, cc.size() > 1 ? cc[1] : 0.0 );
      if( (type == PeakContinuum::OffsetType::Linear) && (cc.size() == 2) && !amps.empty() )
      {
        vector<double> pk( roi.n(), 0.0 );
        PeakDists::photopeak_function_integral<double>( line.lines.front().energy, line.lines.front().sigma, amps[0], PeakDef::SkewType::NoSkew,
                                                        nullptr, roi.n(), x, pk.data() );
        double c2 = 0.0, dsum = 0.0;
        for( size_t i = 0; i < roi.n(); ++i )
        {
          const double x0 = x[i] - roi.lower(), x1 = x[i+1] - roi.lower();
          const double m = pk[i] + cc[0]*(x1 - x0) + 0.5*cc[1]*(x1*x1 - x0*x0);
          const double d = cts[roi.c0 + i];
          dsum += d;
          c2 += (d - m)*(d - m) / std::max( d, 1.0 );
        }
        fprintf( stderr, "LLS recomputed chi2=%.6g datasum/1000=%.3f\n", c2, dsum/scale );
      }
      const shared_ptr<const PeakContinuum> fc = fit.front()->continuum();
      fprintf( stderr, "PFLM %s c0=%zu/%zu c1=%zu/%zu type=%s mean=%.4f/%.4f sigma=%.4f/%.4f amp=%.2f range=%.3f-%.3f chi2dof=%.4g\n",
               prep.id.c_str(), roi.c0, meas->find_gamma_channel( static_cast<float>( fc->lowerEnergy() ) ),
               roi.c1, meas->find_gamma_channel( static_cast<float>( fc->upperEnergy() ) ),
               PeakContinuum::offset_type_name( type ), line.lines.front().energy, fit.front()->mean(),
               line.lines.front().sigma, fit.front()->sigma(), fit.front()->amplitude() / scale, fc->lowerEnergy(), fc->upperEnergy(),
               fit.front()->chi2dof() );
      // the fitted continuum coefficients, against PeakFitLM's +-2 dimensionless step bound
      const vector<double> &cp = fc->parameters();
      double lo_d = 0.0, hi_d = 0.0, lo_w = 0.0, hi_w = 0.0;
      const size_t nedge = std::max( size_t(1), std::min( size_t(4), roi.n()/4 ) );
      for( size_t i = 0; i < nedge; ++i )
      {
        lo_d += meas->gamma_channel_content( roi.c0 + i );
        lo_w += meas->gamma_channel_width( roi.c0 + i );
        hi_d += meas->gamma_channel_content( roi.c1 - i );
        hi_w += meas->gamma_channel_width( roi.c1 - i );
      }
      const double sscale = 0.5*(lo_d/lo_w + hi_d/hi_w) / fit.front()->amplitude();
      const double range = fc->upperEnergy() - fc->lowerEnergy();
      fprintf( stderr, "PFLM pars:" );
      for( const double v : cp )
        fprintf( stderr, " %.6g", v );
      fprintf( stderr, "   step/scale: s0=%.4g s1=%.4g (bound 2)\n", (cp.size() > 2) ? cp[2]/sscale : 0.0,
               (cp.size() > 3) ? cp[3]/(sscale/range) : 0.0 );
    }
    return fit.front()->amplitude() / scale;
  }catch( std::exception & )
  {
    return std::numeric_limits<double>::quiet_NaN();
  }
}//cs_peakfitlm_area(...)


PeakContinuum::OffsetType cs_interspec_type( const string &name )
{
  if( name == "Linear" ) return PeakContinuum::OffsetType::Linear;
  if( name == "Quadratic" ) return PeakContinuum::OffsetType::Quadratic;
  if( name == "FlatStepCDF" ) return PeakContinuum::OffsetType::FlatStepCDF;
  if( name == "LinearStepCDF" ) return PeakContinuum::OffsetType::LinearStepCDF;
  if( name == "BiLinearStepCDF" ) return PeakContinuum::OffsetType::BiLinearStepCDF;
  return PeakContinuum::OffsetType::NoOffset;
}


/** The isolated, strong truth clusters of a problem. */
/** A truth cluster as one peak: its lines with normalized weights (negligible ones dropped), centroid and FWHM.  False if
 it has no area. */
bool cs_atom( const Prepared &prep, const TruthPhotopeak &c, CsLine &line )
{
  if( !(c.area > 0.0) )
    return false;
  line = CsLine();
  line.cluster = &c;
  line.area = c.area;
  line.z = c.z_det();
  double wsum = 0.0, esum = 0.0, wmax = 0.0;
  const vector<TruthLine> lines = c.lines.empty() ? vector<TruthLine>{ TruthLine{ c.energy, c.area, c.fwhm, "Peak" } } : c.lines;
  for( const TruthLine &l : lines )
  {
    if( !(l.area > 0.0) )
      continue;
    line.lines.push_back( { l.energy, l.fwhm * sk_fwhm_to_sigma, l.area } );
    wsum += l.area;
    esum += l.area * l.energy;
    wmax = std::max( wmax, l.area );
  }
  if( line.lines.empty() || !(wsum > 0.0) )
    return false;
  for( GlobalFit::Line &l : line.lines )
    l.weight /= wsum;
  // GADRAS lists every emission it folded in (most ~1e-10 of the cluster); drop the negligible ones
  line.lines.erase( std::remove_if( begin(line.lines), end(line.lines), []( const GlobalFit::Line &l ){ return l.weight < 1.0E-5; } ),
                    end(line.lines) );
  line.energy = esum / wsum;
  line.single = (wmax >= 0.99 * wsum);
  line.fwhm = prep.ch.fwhm( line.energy );
  return true;
}//cs_atom(...)


vector<CsLine> cs_select_lines( const Prepared &prep, const StudyOptions &opt, ostringstream &lines_out )
{
  const InjectTruth &truth = *prep.problem->inject_truth;
  vector<CsLine> answer;
  for( const TruthPhotopeak &c : truth.combined )
  {
    CsLine line;
    if( !cs_atom( prep, c, line ) || (line.z < opt.cs_min_z) )
      continue;

    // Isolation: no other truth line carrying >= cs_iso_frac of this one within cs_iso_fwhm FWHM, and the cluster's
    // own lines within 0.5 FWHM of its centroid
    string why;
    for( const GlobalFit::Line &l : line.lines )
      if( (l.weight >= 0.01) && (std::fabs( l.energy - line.energy ) > 0.5 * line.fwhm) )
        why = "spread_cluster";
    for( const TruthPhotopeak &o : truth.combined )
    {
      if( (&o == &c) || !why.empty() )
        continue;
      const vector<TruthLine> olines = o.lines.empty() ? vector<TruthLine>{ TruthLine{ o.energy, o.area, o.fwhm, "Peak" } } : o.lines;
      for( const TruthLine &l : olines )
        if( (l.area >= opt.cs_iso_frac * line.area) && (std::fabs( l.energy - line.energy ) < opt.cs_iso_fwhm * line.fwhm) )
          why = "neighbour_" + std::to_string( static_cast<int>( std::round( l.energy ) ) );
    }
    for( const double e : opt.cs_exclude )
      if( why.empty() && (std::fabs( e - line.energy ) < opt.cs_iso_fwhm * line.fwhm) )
        why = "unlisted_bkg_" + std::to_string( static_cast<int>( std::round( e ) ) );
    // Above the turn-on: the widest fixed extent must fit in the spectroscopic range
    if( why.empty() && ((line.energy - 4.0*line.fwhm) < prep.ch.edges.front()) )
      why = "turn_on";
    if( why.empty() && ((line.energy + 4.0*line.fwhm) > prep.ch.edges.back()) )
      why = "range_top";

    lines_out << prep.id << '\t' << line.energy << '\t' << line.fwhm << '\t' << line.area << '\t' << line.z << '\t'
              << line.lines.size() << '\t' << (line.single ? 1 : 0) << '\t' << (why.empty() ? "selected" : why) << '\n';
    if( why.empty() )
      answer.push_back( line );
  }
  return answer;
}//cs_select_lines(...)


/** Pairs: a strong cluster (z >= cs_min_z) with exactly one other cluster carrying >= cs_iso_frac of its area within
 cs_iso_fwhm FWHM, at least 0.5 FWHM away, and nothing else that significant near either.  The larger line leads. */
vector<CsLine> cs_select_doublets( const Prepared &prep, const StudyOptions &opt, ostringstream &lines_out )
{
  const InjectTruth &truth = *prep.problem->inject_truth;
  vector<CsLine> atoms;
  for( const TruthPhotopeak &c : truth.combined )
  {
    CsLine a;
    if( cs_atom( prep, c, a ) )
      atoms.push_back( a );
  }

  const auto spread = []( const CsLine &l ) -> bool {
    for( const GlobalFit::Line &x : l.lines )
      if( (x.weight >= 0.01) && (std::fabs( x.energy - l.energy ) > 0.5 * l.fwhm) )
        return true;
    return false;
  };

  vector<CsLine> answer;
  for( size_t i = 0; i < atoms.size(); ++i )
  {
    const CsLine &a = atoms[i];
    if( a.z < opt.cs_min_z )
      continue;
    vector<size_t> partners;
    for( size_t j = 0; j < atoms.size(); ++j )
      if( (j != i) && (atoms[j].area >= opt.cs_iso_frac * a.area) && (std::fabs( atoms[j].energy - a.energy ) < opt.cs_iso_fwhm * a.fwhm) )
        partners.push_back( j );
    if( partners.size() != 1 )
      continue;
    const CsLine &b = atoms[partners.front()];
    if( (b.area > a.area) || ((b.area == a.area) && (b.energy < a.energy)) )
      continue;   // the larger line leads the pair

    string why;
    if( std::fabs( b.energy - a.energy ) < 0.5 * a.fwhm )
      why = "unresolved";
    for( size_t j = 0; why.empty() && (j < atoms.size()); ++j )
      if( (j != i) && (j != partners.front()) && (atoms[j].area >= opt.cs_iso_frac * a.area)
          && (std::fabs( atoms[j].energy - b.energy ) < opt.cs_iso_fwhm * b.fwhm) )
        why = "third_" + std::to_string( static_cast<int>( std::round( atoms[j].energy ) ) );
    if( why.empty() && (spread( a ) || spread( b )) )
      why = "spread_cluster";
    for( const double e : opt.cs_exclude )
      if( why.empty() && ((std::fabs( e - a.energy ) < opt.cs_iso_fwhm * a.fwhm) || (std::fabs( e - b.energy ) < opt.cs_iso_fwhm * b.fwhm)) )
        why = "unlisted_bkg_" + std::to_string( static_cast<int>( std::round( e ) ) );
    const CsLine &lo = (a.energy < b.energy) ? a : b, &hi = (a.energy < b.energy) ? b : a;
    if( why.empty() && ((lo.energy - 4.0*lo.fwhm) < prep.ch.edges.front()) )
      why = "turn_on";
    if( why.empty() && ((hi.energy + 4.0*hi.fwhm) > prep.ch.edges.back()) )
      why = "range_top";

    lines_out << prep.id << '\t' << a.energy << '\t' << b.energy << '\t' << a.fwhm << '\t' << a.area << '\t' << b.area << '\t'
              << a.z << '\t' << b.z << '\t' << (std::fabs( b.energy - a.energy ) / a.fwhm) << '\t'
              << (why.empty() ? "selected" : why) << '\n';
    if( !why.empty() )
      continue;

    CsLine d = a;
    d.ncomp = 2;
    d.cluster2 = b.cluster;
    d.comp.assign( a.lines.size(), 0 );
    d.lines.insert( end(d.lines), begin(b.lines), end(b.lines) );
    d.comp.resize( d.lines.size(), 1 );
    d.comp_energy = { a.energy, b.energy };
    d.comp_fwhm = { a.fwhm, b.fwhm };
    d.comp_area = { a.area, b.area };
    d.single = a.single && b.single;
    answer.push_back( d );
  }
  return answer;
}//cs_select_doublets(...)


/** PeakFitLM's own fit of an InterSpec continuum type to a doublet: record 3 less the other truth lines, x1000, started
 at the truth.  Its CDF steps share one coefficient across the ROI's peaks, which our linear forms cannot express. */
bool cs_peakfitlm_doublet( const Prepared &prep, const CsRoi &roi, const CsLine &line, const PeakContinuum::OffsetType type,
                           const bool free_shape, const PeakFitUtils::CoarseResolutionType det_type, CsFit &out )
{
  const double scale = 1000.0;
  const size_t n = roi.n();
  vector<float> counts( prep.problem->expected->gamma_counts()->begin(), prep.problem->expected->gamma_counts()->end() );
  for( size_t i = 0; i < n; ++i )
    counts[roi.c0 + i] = static_cast<float>( roi.expected[i] - roi.neighbours[i] );
  for( float &c : counts )
    c = static_cast<float>( scale * std::max( 0.0f, c ) );
  auto meas = make_shared<SpecUtils::Measurement>( *prep.problem->expected );
  meas->set_gamma_counts( make_shared<const vector<float>>( std::move(counts) ), prep.problem->expected->live_time(),
                          prep.problem->expected->real_time() );
  auto cont = make_shared<PeakContinuum>();
  cont->setType( type );
  const double top_dx = roi.edges[n] - roi.edges[n - 1];
  cont->setRange( roi.lower(), roi.upper() - 0.001*top_dx );   // find_gamma_channel floors
  vector<shared_ptr<const PeakDef>> input;
  for( int c = 0; c < line.ncomp; ++c )
  {
    double wsum = 0.0, ssum = 0.0;
    for( size_t li = 0; li < line.lines.size(); ++li )
      if( line.comp[li] == c )
      {
        wsum += line.lines[li].weight;
        ssum += line.lines[li].weight * line.lines[li].sigma;
      }
    auto p = make_shared<PeakDef>( line.comp_energy[c], ssum / wsum, scale * line.comp_area[c] );
    p->setContinuum( cont );
    p->setFitFor( PeakDef::Mean, free_shape );
    p->setFitFor( PeakDef::Sigma, free_shape );
    input.push_back( p );
  }
  vector<shared_ptr<const PeakDef>> fit;
  try
  {
    fit = PeakFitLM::fit_peaks_in_roi_LM( input, meas, det_type );
  }catch( std::exception & )
  {
    return false;
  }
  if( fit.size() != static_cast<size_t>( line.ncomp ) )
    return false;
  // match the fitted peaks to the components by energy
  std::sort( begin(fit), end(fit), []( const shared_ptr<const PeakDef> &x, const shared_ptr<const PeakDef> &y ){ return x->mean() < y->mean(); } );
  vector<size_t> order( line.ncomp );
  std::iota( begin(order), end(order), size_t(0) );
  std::sort( begin(order), end(order), [&line]( size_t x, size_t y ){ return line.comp_energy[x] < line.comp_energy[y]; } );
  out = CsFit();
  out.beta.assign( line.ncomp, 0.0 );
  for( int k = 0; k < line.ncomp; ++k )
    out.beta[order[k]] = fit[k]->amplitude() / scale;
  out.area = out.beta[0];
  out.cont.assign( n, 0.0 );
  fit.front()->continuum()->offset_integral( roi.edges.data(), out.cont.data(), n, meas, fit );
  out.total.assign( n, 0.0 );
  for( const shared_ptr<const PeakDef> &p : fit )
    PeakDists::photopeak_function_integral<double>( p->mean(), p->sigma(), p->amplitude(), PeakDef::SkewType::NoSkew, nullptr, n,
                                                    roi.edges.data(), out.total.data() );
  for( size_t i = 0; i < n; ++i )
  {
    out.cont[i] /= scale;
    out.total[i] = out.total[i] / scale + out.cont[i] + roi.neighbours[i];
  }
  // the CDF step coefficient against PeakFitLM's +-2 bound (step / continuum level, edge-channel level)
  const vector<double> &cp = fit.front()->continuum()->parameters();
  const size_t npoly = PeakContinuum::num_linear_fit_pars( type );
  if( cp.size() > npoly )
  {
    const size_t nedge = std::max( size_t(1), std::min( size_t(4), n/4 ) );
    double lo = 0.0, hi = 0.0, lo_w = 0.0, hi_w = 0.0, amp = 0.0;
    for( size_t i = 0; i < nedge; ++i )
    {
      lo += roi.expected[i] - roi.neighbours[i];
      lo_w += roi.edges[i+1] - roi.edges[i];
      hi += roi.expected[n-1-i] - roi.neighbours[n-1-i];
      hi_w += roi.edges[n-i] - roi.edges[n-1-i];
    }
    for( const shared_ptr<const PeakDef> &p : fit )
      amp += p->amplitude() / scale;
    const double density = 0.5*(lo/lo_w + hi/hi_w);
    out.step_ratio = cp[npoly] * amp / density;
    out.bound_hit = std::fabs( out.step_ratio ) > 1.98;
    if( cp.size() > (npoly + 1) )
      out.bound_hit = out.bound_hit || (std::fabs( cp[npoly + 1] * amp * (roi.upper() - roi.lower()) / density ) > 1.98);
  }
  for( int k = 0; k < line.ncomp; ++k )
    if( order[k] == 0 )
    {
      out.theta.shift = (fit[k]->mean() - line.comp_energy[0]) / (line.fwhm * sk_fwhm_to_sigma);
      out.theta.ln_scale = std::log( fit[k]->sigma() / (line.fwhm * sk_fwhm_to_sigma) );
    }
  out.ok = std::isfinite( out.area );
  return out.ok;
}//cs_peakfitlm_doublet(...)


/** Doublets: noise-free fits of each form (ours by LLS with per-peak steps; InterSpec's CDF types by PeakFitLM), both
 components' area bias, continuum fidelity.  No replicas. */
void run_doublets( const Prepared &prep, const StudyOptions &opt, ostringstream &lines_out, ostringstream &fits_out,
                   ostringstream &overlay_out )
{
  const PeakFitUtils::CoarseResolutionType det_type = PeakFitDetPrefs::coarse_res_from_str( opt.det_type );
  const CsShape shape = cs_detector_shape( opt.skew_drf_dir );
  const string geom = geometry_of( prep.id );
  const vector<CsLine> pairs = cs_select_doublets( prep, opt, lines_out );
  auto prefs = make_shared<PeakFitDetPrefs>();
  prefs->m_det_type = det_type;

  for( const CsLine &dbl : pairs )
  {
    const double e_lo = std::min( dbl.comp_energy[0], dbl.comp_energy[1] ), e_hi = std::max( dbl.comp_energy[0], dbl.comp_energy[1] );
    const double f_lo = (dbl.comp_energy[0] < dbl.comp_energy[1]) ? dbl.comp_fwhm[0] : dbl.comp_fwhm[1];
    const double f_hi = (dbl.comp_energy[0] < dbl.comp_energy[1]) ? dbl.comp_fwhm[1] : dbl.comp_fwhm[0];
    vector<CsRoi> rois;
    for( const string &ext : opt.cs_extents )
    {
      CsRoi roi;
      if( ext == "policy" )
      {
        try
        {
          PeakRoiPolicy policy( prep.problem->foreground, prefs, nullptr, dbl.energy, dbl.fwhm );
          const PeakRoiPolicy::RoiChoice choice = policy.choose_new_roi( { PeakRoiPolicy::Line{ dbl.comp_energy[0], dbl.comp_area[0] },
                                                                           PeakRoiPolicy::Line{ dbl.comp_energy[1], dbl.comp_area[1] } } );
          if( !choice.valid || !cs_make_roi( prep, dbl, {}, choice.lower, choice.upper, "policy", roi, shape ) )
            continue;
          roi.policy_type = choice.continuum;
        }catch( std::exception & )
        {
          continue;
        }
      }else
      {
        const double k = std::stod( ext );
        if( !cs_make_roi( prep, dbl, {}, e_lo - k*f_lo, e_hi + k*f_hi, "pm" + ext, roi, shape ) )
          continue;
      }
      rois.push_back( roi );
    }

    std::ostringstream key;
    key << prep.id << "@" << dbl.comp_energy[0] << "+" << dbl.comp_energy[1];
    for( const CsRoi &roi : rois )
    {
      const size_t n = roi.n();
      vector<double> w300( n );
      for( size_t i = 0; i < n; ++i )
        w300[i] = 1.0 / std::max( roi.expected[i], 0.5 );
      const string pol_type = (roi.extent == "policy") ? PeakContinuum::offset_type_name( roi.policy_type ) : "-";

      // (method, form): ours for every form but InterSpec's CDF steps; PeakFitLM for InterSpec's five
      vector<pair<string,CsForm>> todo;
      for( const CsForm &f : cs_all_forms() )
      {
        if( !opt.cs_forms.empty() && (std::find( begin(opt.cs_forms), end(opt.cs_forms), f.name ) == end(opt.cs_forms)) )
          continue;
        if( opt.cs_dbl_lls_all || ((f.step != CsStep::Cdf) && (f.step != CsStep::CdfBiLinear)) )
          todo.push_back( { "lls", f } );
        if( cs_interspec_type( f.name ) != PeakContinuum::OffsetType::NoOffset )
          todo.push_back( { "pflm", f } );
      }

      for( const auto &item : todo )
      {
        const string &method = item.first;
        const CsForm &form = item.second;
        for( const bool free_shape : { false, true } )
        {
          if( free_shape && !opt.cs_free )
            continue;
          CsFit fit;
          bool ok = false;
          const bool underdetermined = (n <= cs_num_params( roi, dbl, shape, form, free_shape ));
          if( underdetermined )
          {
            // no more channels than parameters: see run_contshape
          }else if( method == "lls" )
          {
            fit = cs_fit( roi, dbl, shape, form, roi.expected, w300, free_shape, false );
            ok = fit.ok;
          }else if( shape.type == PeakDef::SkewType::NoSkew )
          {
            ok = cs_peakfitlm_doublet( prep, roi, dbl, cs_interspec_type( form.name ), free_shape, det_type, fit );
          }
          fits_out << prep.id << '\t' << opt.det_label << '\t' << geom << '\t' << band_of( dbl.energy ) << '\t'
                   << dbl.comp_energy[0] << '\t' << dbl.comp_energy[1] << '\t' << dbl.fwhm << '\t'
                   << dbl.comp_area[0] << '\t' << dbl.comp_area[1] << '\t' << roi.extent << '\t' << pol_type << '\t'
                   << roi.lower() << '\t' << roi.upper() << '\t' << roi.num_neighbours << '\t' << method << '\t' << form.name << '\t'
                   << (free_shape ? "free" : "fixed") << '\t';
          if( !ok )
          {
            fits_out << (underdetermined ? "underdetermined" : "fail") << '\n';
            continue;
          }
          double fid2 = 0.0, under = 0.0, under_var = 0.0, chi2 = 0.0;
          for( size_t i = 0; i < n; ++i )
          {
            const double dz = (fit.cont[i] - roi.true_cont[i]) / std::sqrt( std::max( roi.expected[i], 0.5 ) );
            fid2 += dz*dz;
            chi2 += w300[i] * std::pow( roi.expected[i] - fit.total[i], 2.0 );
            const double c = 0.5*(roi.edges[i] + roi.edges[i+1]);
            if( (std::fabs( c - dbl.comp_energy[0] ) <= dbl.comp_fwhm[0]) || (std::fabs( c - dbl.comp_energy[1] ) <= dbl.comp_fwhm[1]) )
            {
              under += fit.cont[i] - roi.true_cont[i];
              under_var += roi.expected[i];
            }
          }
          const double a2 = (fit.beta.size() > 1) ? fit.beta[1] : std::numeric_limits<double>::quiet_NaN();
          const double lambda_fwhm = ((form.step == CsStep::Decay) && (form.lambda == CsLambda::Fitted)) ? std::exp( fit.theta.ln_lambda )
                                                                                                          : std::numeric_limits<double>::quiet_NaN();
          fits_out << "ok\t" << fit.area << '\t' << a2 << '\t' << ((fit.area - dbl.comp_area[0]) / dbl.comp_area[0]) << '\t'
                   << ((a2 - dbl.comp_area[1]) / dbl.comp_area[1]) << '\t' << std::sqrt( fid2 / n ) << '\t'
                   << (under / std::sqrt( std::max( under_var, 1.0 ) )) << '\t' << (chi2 / std::max<double>( 1.0, n )) << '\t'
                   << fit.theta.shift << '\t' << std::exp( fit.theta.ln_scale ) << '\t' << lambda_fwhm << '\t' << fit.step_ratio << '\t'
                   << (fit.bound_hit ? 1 : 0) << '\n';
          if( !free_shape )
            for( size_t i = 0; i < n; ++i )
              overlay_out << key.str() << '\t' << opt.det_label << '\t' << roi.extent << '\t' << method << ":" << form.name << '\t'
                          << 0.5*(roi.edges[i] + roi.edges[i+1]) << '\t' << roi.expected[i] << '\t' << roi.true_cont[i] << '\t'
                          << roi.data0[i] << '\t' << roi.neighbours[i] << '\t' << fit.cont[i] << '\t' << fit.total[i] << '\n';
        }//for( free_shape )
      }//for( forms )
    }//for( rois )
  }//for( pairs )
}//run_doublets(...)


/** One problem's rows: lines (selection), fits (noise-free), reps (replica summaries), overlay, pflm (PeakFitLM check). */
void run_contshape( const Prepared &prep, const StudyOptions &opt, ostringstream &lines_out, ostringstream &fits_out,
                    ostringstream &reps_out, ostringstream &overlay_out, ostringstream &pflm_out, ostringstream &dbl_lines_out,
                    ostringstream &dbl_fits_out )
{
  if( opt.cs_doublets )
    run_doublets( prep, opt, dbl_lines_out, dbl_fits_out, overlay_out );
  if( !opt.cs_singles )
    return;

  const PeakFitUtils::CoarseResolutionType det_type = PeakFitDetPrefs::coarse_res_from_str( opt.det_type );
  const CsShape shape = cs_detector_shape( opt.skew_drf_dir );
  const string geom = geometry_of( prep.id );
  const double live0 = std::max( 1.0f, prep.problem->expected->live_time() );
  const vector<CsLine> lines = cs_select_lines( prep, opt, lines_out );
  if( lines.empty() )
    return;

  vector<CsForm> forms;
  for( const CsForm &f : cs_all_forms() )
    if( opt.cs_forms.empty() || (std::find( begin(opt.cs_forms), end(opt.cs_forms), f.name ) != end(opt.cs_forms)) )
      forms.push_back( f );

  auto prefs = make_shared<PeakFitDetPrefs>();
  prefs->m_det_type = det_type;
  std::mt19937_64 rng( seed_of( prep.id, opt.seed, 7 ) );

  for( const CsLine &line : lines )
  {
    // The ROIs: what the app's ROI policy draws for this line on the measured spectrum, then fixed widths
    vector<CsRoi> rois;
    for( const string &ext : opt.cs_extents )
    {
      CsRoi roi;
      if( ext == "policy" )
      {
        try
        {
          PeakRoiPolicy policy( prep.problem->foreground, prefs, nullptr, line.energy, line.fwhm );
          const PeakRoiPolicy::RoiChoice choice = policy.choose_new_roi( { PeakRoiPolicy::Line{ line.energy, line.area } } );
          if( !choice.valid || !cs_make_roi( prep, line, lines, choice.lower, choice.upper, "policy", roi, shape ) )
            continue;
          roi.policy_type = choice.continuum;
        }catch( std::exception & )
        {
          continue;
        }
      }else
      {
        const double k = std::stod( ext );
        if( !cs_make_roi( prep, line, lines, line.energy - k*line.fwhm, line.energy + k*line.fwhm, "pm" + ext, roi, shape ) )
          continue;
      }
      rois.push_back( roi );
    }

    const string line_key = prep.id + "@" + std::to_string( line.energy );
    bool dump = (opt.cs_dump == "all");
    for( const string &d : opt.cs_dump_list )
    {
      const size_t at = d.find( '@' );
      if( (at != string::npos) && (d.substr( 0, at ) == prep.id)
          && (std::fabs( std::stod( d.substr( at + 1 ) ) - line.energy ) < line.fwhm) )
        dump = true;
    }

    for( const CsRoi &roi : rois )
    {
      const size_t n = roi.n();
      vector<double> w300( n );
      for( size_t i = 0; i < n; ++i )
        w300[i] = 1.0 / std::max( roi.expected[i], 0.5 );
      const double lo_fwhm = (line.energy - roi.lower()) / line.fwhm, hi_fwhm = (roi.upper() - line.energy) / line.fwhm;
      const string pol_type = (roi.extent == "policy") ? PeakContinuum::offset_type_name( roi.policy_type ) : "-";

      // Noise-free continuum shoulder diagnostic (the truth's peak-shape convention): quadratic through the true
      // continuum beyond 1.5 FWHM of the line; the excess inside, each side, as a fraction of the line's area
      double shoulder_lo = 0.0, shoulder_hi = 0.0;
      {
        Eigen::MatrixXd X( n, 3 );
        Eigen::VectorXd t( n ), sw( n );
        size_t used = 0;
        for( size_t i = 0; i < n; ++i )
        {
          const double c = 0.5*(roi.edges[i] + roi.edges[i+1]);
          const double u = (c - line.energy) / line.fwhm;
          const bool side = std::fabs( u ) > 1.5;
          sw( i ) = side ? 1.0 / std::sqrt( std::max( roi.expected[i], 0.5 ) ) : 0.0;
          X.row( i ) << sw( i ), sw( i )*u, sw( i )*u*u;
          t( i ) = sw( i ) * roi.true_cont[i];
          used += side ? 1 : 0;
        }
        if( used >= 6 )
        {
          const Eigen::Vector3d q = X.colPivHouseholderQr().solve( t );
          for( size_t i = 0; i < n; ++i )
          {
            const double c = 0.5*(roi.edges[i] + roi.edges[i+1]);
            const double u = (c - line.energy) / line.fwhm;
            const double base = q( 0 ) + q( 1 )*u + q( 2 )*u*u;
            if( (u >= -1.5) && (u < 0.0) )
              shoulder_lo += roi.true_cont[i] - base;
            else if( (u >= 0.0) && (u <= 1.5) )
              shoulder_hi += roi.true_cont[i] - base;
          }
          shoulder_lo /= line.area;
          shoulder_hi /= line.area;
        }
      }

      // Form selection from the spectrum alone: every candidate fit to the same replica, one row per replica and
      //  candidate (rep -1: record 3 with its 300 s weights); the per-form study is not run alongside
      if( !opt.cs_select.empty() )
      {
        if( std::find( begin(opt.cs_rep_extents), end(opt.cs_rep_extents), roi.extent ) == end(opt.cs_rep_extents) )
          continue;
        vector<CsForm> cands;
        for( const string &name : opt.cs_select )
          for( const CsForm &f : cs_all_forms() )
            if( f.name == name )
              cands.push_back( f );
        for( const bool free_shape : { false, true } )
        {
          if( free_shape && !(opt.cs_free && opt.cs_rep_free) )
            continue;
          vector<size_t> npar( cands.size() );
          vector<CsFit> start( cands.size() );
          for( size_t k = 0; k < cands.size(); ++k )
          {
            npar[k] = cs_num_params( roi, line, shape, cands[k], free_shape );
            if( n > npar[k] )
              start[k] = cs_fit( roi, line, shape, cands[k], roi.expected, w300, free_shape, false );
          }
          const auto write_row = [&]( const double live, const int rep, const size_t k, const CsFit &rf, const vector<double> &y,
                                      const double truth_area ){
            double dev = std::numeric_limits<double>::quiet_NaN();
            if( rf.ok )
            {
              dev = 0.0;
              for( size_t i = 0; i < n; ++i )
              {
                const double mu = std::max( rf.total[i], 1.0E-9 );
                dev += 2.0*(mu - y[i] + ((y[i] > 0.0) ? y[i]*std::log( y[i]/mu ) : 0.0));
              }
            }
            ostringstream bs;
            bs.precision( 7 );
            for( size_t j = 0; j < rf.beta.size(); ++j )
              bs << (j ? ";" : "") << rf.beta[j];
            const string beta = bs.str();
            reps_out << prep.id << '\t' << opt.det_label << '\t' << geom << '\t' << band_of( line.energy ) << '\t' << line.energy
                     << '\t' << line.fwhm << '\t' << line.z << '\t' << roi.extent << '\t' << pol_type << '\t' << roi.lower() << '\t'
                     << roi.upper() << '\t' << n << '\t' << (free_shape ? "free" : "fixed") << '\t' << live << '\t' << rep << '\t'
                     << cands[k].name << '\t' << (rf.ok ? 1 : 0) << '\t' << truth_area << '\t' << rf.area << '\t' << rf.area_sigma
                     << '\t' << rf.chi2 << '\t' << dev << '\t' << npar[k] << '\t' << (rf.bound_hit ? 1 : 0) << '\t' << rf.step_ratio
                     << '\t' << (beta.empty() ? "-" : beta) << '\n';
          };
          for( size_t k = 0; k < cands.size(); ++k )
            write_row( live0, -1, k, start[k], roi.expected, line.area );
          for( const double live : opt.cs_live )
          {
            const double f = live / live0;
            CsRoi rroi = roi;
            for( size_t i = 0; i < n; ++i )
            {
              rroi.expected[i] *= f;
              rroi.true_cont[i] *= f;
              rroi.neighbours[i] *= f;
            }
            for( int rep = 0; rep < opt.replicas; ++rep )
            {
              const vector<double> y = poisson_draw( rroi.expected, rng );
              for( size_t k = 0; k < cands.size(); ++k )
              {
                const CsFit rf = start[k].ok ? cs_fit_poisson( rroi, line, shape, cands[k], y, free_shape, start[k].theta ) : CsFit();
                write_row( live, rep, k, rf, y, f*line.area );
              }
            }
          }//for( live times )
        }//for( free_shape )
        continue;
      }//if( form selection )

      for( const CsForm &form : forms )
      {
        for( const bool free_shape : { false, true } )
        {
          if( free_shape && !opt.cs_free )
            continue;
          // Noise-free: record 3 with its own Poisson weights (the 300 s noise), so chi2 is the misfit a 300 s
          // measurement would see
          // A form with no more channels than parameters interpolates the data: its area says nothing about the form
          //  (coarsely binned spectra, e.g. SAM's ~12 keV channels at 150 keV, give such ROIs)
          const bool underdetermined = (n <= cs_num_params( roi, line, shape, form, free_shape ));
          const CsFit nf = underdetermined ? CsFit() : cs_fit( roi, line, shape, form, roi.expected, w300, free_shape, !free_shape );
          if( underdetermined || !nf.ok )
          {
            fits_out << prep.id << '\t' << opt.det_label << '\t' << geom << '\t' << band_of( line.energy ) << '\t' << line.energy
                     << '\t' << line.fwhm << '\t' << line.area << '\t' << line.z << '\t' << roi.extent << '\t' << pol_type
                     << '\t' << roi.lower() << '\t' << roi.upper() << '\t' << lo_fwhm << '\t' << hi_fwhm << '\t' << roi.num_neighbours
                     << '\t' << form.name << '\t' << (free_shape ? "free" : "fixed") << '\t'
                     << (underdetermined ? "underdetermined" : "fail") << '\n';
            continue;
          }
          // Continuum fidelity in units of the 300 s Poisson noise per channel; and under the peak (+-1 FWHM)
          double fid2 = 0.0, fid_mean = 0.0, under = 0.0, under_var = 0.0;
          for( size_t i = 0; i < n; ++i )
          {
            const double dz = (nf.cont[i] - roi.true_cont[i]) / std::sqrt( std::max( roi.expected[i], 0.5 ) );
            fid2 += dz*dz;
            fid_mean += dz;
            const double c = 0.5*(roi.edges[i] + roi.edges[i+1]);
            if( std::fabs( c - line.energy ) <= line.fwhm )
            {
              under += nf.cont[i] - roi.true_cont[i];
              under_var += roi.expected[i];
            }
          }
          const double fid_rms = std::sqrt( fid2 / n );
          fid_mean /= n;
          const double under_z = under / std::sqrt( std::max( under_var, 1.0 ) );
          // Area bias from the near-line band below the line [E0 - 1 FWHM, E0): sum of area weights times the
          // continuum error there (the whole sum is the bias; fixed-shape fits only)
          double bias_near = std::numeric_limits<double>::quiet_NaN();
          if( !free_shape && !nf.area_weight.empty() )
          {
            bias_near = 0.0;
            for( size_t i = 0; i < n; ++i )
            {
              const double c = 0.5*(roi.edges[i] + roi.edges[i+1]);
              if( (c >= (line.energy - line.fwhm)) && (c < line.energy) )
                bias_near += -nf.area_weight[i] * (nf.cont[i] - roi.true_cont[i]);
            }
            bias_near /= line.area;
          }
          const double lambda_fwhm = ((form.step == CsStep::Decay) && (form.lambda == CsLambda::Fitted))
                                     ? std::exp( nf.theta.ln_lambda ) : std::numeric_limits<double>::quiet_NaN();
          double pflm = std::numeric_limits<double>::quiet_NaN();
          const PeakContinuum::OffsetType itype = cs_interspec_type( form.name );
          if( opt.cs_peakfitlm && (itype != PeakContinuum::OffsetType::NoOffset) && line.single
              && (shape.type == PeakDef::SkewType::NoSkew) && ((roi.extent == "policy") || (roi.extent == "pm3")) )
          {
            // the same single Gaussian (the cluster's dominant line) on the same data (record 3 less the neighbours)
            CsLine one = line;
            one.lines.assign( 1, line.lines.front() );
            for( const GlobalFit::Line &l : line.lines )
              if( l.weight > one.lines.front().weight )
                one.lines.front() = l;
            one.lines.front().weight = 1.0;
            one.energy = one.lines.front().energy;
            CsRoi bare = roi;
            vector<double> ybare( n );
            for( size_t i = 0; i < n; ++i )
              ybare[i] = std::max( 0.0, roi.expected[i] - roi.neighbours[i] );
            bare.neighbours.assign( n, 0.0 );
            bare.a_in = line.area;   // PeakFitLM scales its step bound by the input amplitude: the truth area here
            vector<double> wbare( n );
            for( size_t i = 0; i < n; ++i )
              wbare[i] = 1.0 / std::max( 1000.0*ybare[i], 1.0 );
            const CsFit mine = cs_fit( bare, one, shape, form, ybare, wbare, free_shape, false );
            if( getenv( "CS_DEBUG" ) )
            {
              double ysum = 0.0, csum = 0.0;
              for( size_t i = 0; i < n; ++i ) { ysum += ybare[i]; csum += mine.cont[i]; }
              fprintf( stderr, "MINE amp=%.2f chi2(x1000)=%.6g n=%zu ysum=%.3f contsum=%.3f\n", mine.area, mine.chi2*1.0E6, n, ysum, csum );
            }
            pflm = cs_peakfitlm_area( prep, roi, one, itype, free_shape, det_type );
            pflm_out << prep.id << '\t' << opt.det_label << '\t' << line.energy << '\t' << roi.extent << '\t' << form.name << '\t'
                     << (free_shape ? "free" : "fixed") << '\t' << line.area << '\t' << mine.area << '\t' << pflm << '\t'
                     << ((pflm - mine.area) / mine.area) << '\n';
          }

          fits_out << prep.id << '\t' << opt.det_label << '\t' << geom << '\t' << band_of( line.energy ) << '\t' << line.energy
                   << '\t' << line.fwhm << '\t' << line.area << '\t' << line.z << '\t' << roi.extent << '\t' << pol_type << '\t'
                   << roi.lower() << '\t' << roi.upper() << '\t' << lo_fwhm << '\t' << hi_fwhm << '\t' << roi.num_neighbours << '\t'
                   << form.name << '\t' << (free_shape ? "free" : "fixed") << '\t' << "ok" << '\t' << nf.area << '\t'
                   << ((nf.area - line.area) / line.area) << '\t' << nf.area_sigma << '\t'
                   << ((nf.area - line.area) / std::max( nf.area_sigma, 1.0E-9 )) << '\t' << bias_near << '\t'
                   << (nf.dof ? nf.chi2 / nf.dof : 0.0) << '\t' << fid_rms << '\t' << fid_mean << '\t' << under_z << '\t'
                   << nf.theta.shift << '\t' << std::exp( nf.theta.ln_scale ) << '\t' << lambda_fwhm << '\t'
                   << shoulder_lo << '\t' << shoulder_hi << '\t' << nf.step_ratio << '\t' << (nf.bound_hit ? 1 : 0) << '\n';

          if( dump && !free_shape )
          {
            for( size_t i = 0; i < n; ++i )
              overlay_out << line_key << '\t' << opt.det_label << '\t' << roi.extent << '\t' << form.name << '\t'
                          << 0.5*(roi.edges[i] + roi.edges[i+1]) << '\t' << roi.expected[i] << '\t' << roi.true_cont[i] << '\t'
                          << roi.data0[i] << '\t' << roi.neighbours[i] << '\t' << nf.cont[i] << '\t' << nf.total[i] << '\n';
          }

          // Precision: Poisson replicas of record 3 at other live times, Poisson-likelihood fits
          const bool rep_extent = std::find( begin(opt.cs_rep_extents), end(opt.cs_rep_extents), roi.extent ) != end(opt.cs_rep_extents);
          if( (opt.replicas <= 0) || !rep_extent || (free_shape && !opt.cs_rep_free) )
            continue;
          for( const double live : opt.cs_live )
          {
            const double f = live / live0;
            // the ROI at this live time: the data's mean, and the fixed neighbours and true continuum with it
            CsRoi rroi = roi;
            for( size_t i = 0; i < n; ++i )
            {
              rroi.expected[i] *= f;
              rroi.true_cont[i] *= f;
              rroi.neighbours[i] *= f;
            }
            const vector<double> &mean = rroi.expected;
            const double truth_area = f * line.area, pseudo = f * nf.area;
            size_t nok = 0, nfail = 0, ntail = 0, nbadfit = 0, nbound = 0;
            double s_area = 0.0, s_area2 = 0.0, s_pull = 0.0, s_pull2 = 0.0, s_tpull = 0.0, s_sig = 0.0, s_err2 = 0.0;
            vector<double> areas;
            for( int rep = 0; rep < opt.replicas; ++rep )
            {
              const vector<double> y = poisson_draw( mean, rng );
              const CsFit rf = cs_fit_poisson( rroi, line, shape, form, y, free_shape, nf.theta );
              if( !rf.ok || !std::isfinite( rf.area_sigma ) || !(rf.area_sigma > 0.0) )
              {
                ++nfail;
                continue;
              }
              ++nok;
              nbound += rf.bound_hit ? 1 : 0;
              const double pull = (rf.area - pseudo) / rf.area_sigma;
              s_area += rf.area;
              s_area2 += rf.area * rf.area;
              s_pull += pull;
              s_pull2 += pull * pull;
              s_tpull += (rf.area - truth_area) / rf.area_sigma;
              s_sig += rf.area_sigma;
              s_err2 += std::pow( rf.area - truth_area, 2.0 );
              ntail += (std::fabs( pull ) > 3.0) ? 1 : 0;
              // bad fit: chi2 p < 0.001 (Wilson-Hilferty)
              if( rf.dof > 0 )
              {
                const double k = rf.dof, x = std::pow( rf.chi2 / k, 1.0/3.0 );
                const double zwh = (x - (1.0 - 2.0/(9.0*k))) / std::sqrt( 2.0/(9.0*k) );
                nbadfit += (zwh > 3.09) ? 1 : 0;
              }
              areas.push_back( rf.area );
            }
            const double nn = std::max<double>( 1.0, nok );
            const double mean_area = s_area / nn, sd_area = std::sqrt( std::max( 0.0, s_area2/nn - mean_area*mean_area ) );
            const double mean_pull = s_pull / nn, sd_pull = std::sqrt( std::max( 0.0, s_pull2/nn - mean_pull*mean_pull ) );
            reps_out << prep.id << '\t' << opt.det_label << '\t' << geom << '\t' << band_of( line.energy ) << '\t' << line.energy
                     << '\t' << line.z << '\t' << roi.extent << '\t' << form.name << '\t' << (free_shape ? "free" : "fixed") << '\t'
                     << live << '\t' << opt.replicas << '\t' << nok << '\t' << nfail << '\t' << truth_area << '\t' << pseudo << '\t'
                     << mean_area << '\t' << sd_area << '\t' << (s_sig / nn) << '\t' << mean_pull << '\t' << sd_pull << '\t'
                     << (s_tpull / nn) << '\t' << (static_cast<double>( ntail ) / nn) << '\t'
                     << (static_cast<double>( nbadfit ) / nn) << '\t' << (std::sqrt( s_err2 / nn ) / truth_area) << '\t'
                     << (static_cast<double>( nbound ) / nn) << '\n';
          }//for( live times )
        }//for( free_shape )
      }//for( forms )
    }//for( rois )
  }//for( lines )
}//run_contshape(...)


vector<string> split_list( const string &s )
{
  vector<string> answer;
  SpecUtils::split( answer, s, "," );
  return answer;
}

}//namespace


int main( int argc, char **argv )
{
  StudyOptions opt;
  try
  {
    for( int i = 1; i < argc; ++i )
    {
      string arg = argv[i];
      if( !SpecUtils::istarts_with( arg, "--" ) )
        throw runtime_error( "Unexpected argument '" + arg + "'" );
      arg = arg.substr( 2 );
      const size_t eq = arg.find( '=' );
      const string name = arg.substr( 0, eq );
      string value = (eq == string::npos) ? string() : arg.substr( eq + 1 );
      if( (eq == string::npos) && (name != "plots") )
      {
        if( (i + 1) >= argc )
          throw runtime_error( "--" + name + " needs a value" );
        value = argv[++i];
      }
      if( name == "datadir" )            opt.datadir = value;
      else if( name == "corpus" )        opt.corpus = value;
      else if( name == "out" )           opt.out = value;
      else if( name == "problems" )      opt.problems = value;
      else if( name == "experiment" )    opt.experiment = value;
      else if( name == "det-type" )      opt.det_type = value;
      else if( name == "threads" )       opt.threads = std::stoi( value );
      else if( name == "replicas" )      opt.replicas = std::stoi( value );
      else if( name == "seed" )          opt.seed = static_cast<unsigned>( std::stoul( value ) );
      else if( name == "knot" )          opt.knot = std::stod( value );
      else if( name == "sites" )         opt.sites = std::stoi( value );
      else if( name == "strong-z" )      opt.strong_z = std::stod( value );
      else if( name == "min-energy" )    opt.min_energy = std::stod( value );
      else if( name == "plots" )         opt.plots = true;
      else if( name == "det-label" )     opt.det_label = value;
      else if( name == "cs-min-z" )      opt.cs_min_z = std::stod( value );
      else if( name == "cs-iso-fwhm" )   opt.cs_iso_fwhm = std::stod( value );
      else if( name == "cs-iso-frac" )   opt.cs_iso_frac = std::stod( value );
      else if( name == "cs-extents" )    opt.cs_extents = split_list( value );
      else if( name == "cs-rep-extents" ) opt.cs_rep_extents = split_list( value );
      else if( name == "cs-free" )       opt.cs_free = (value != "0");
      else if( name == "cs-step-bound" ) s_cs_step_bound = (value != "0");
      else if( name == "cs-singles" )    opt.cs_singles = (value != "0");
      else if( name == "cs-doublets" )   opt.cs_doublets = (value != "0");
      else if( name == "cs-rep-free" )   opt.cs_rep_free = (value != "0");
      else if( name == "cs-peakfitlm" )  opt.cs_peakfitlm = (value != "0");
      else if( name == "cs-forms" )      opt.cs_forms = split_list( value );
      else if( name == "cs-select" )     opt.cs_select = split_list( value );
      else if( name == "cs-dbl-lls-all" ) opt.cs_dbl_lls_all = (value != "0");
      else if( name == "cs-dump" )
      {
        if( value == "all" )
          opt.cs_dump = value;
        else
          opt.cs_dump_list = split_list( value );
      }
      else if( name == "skew-drf-dir" )  opt.skew_drf_dir = value;
      else if( name == "cs-live" )
      {
        opt.cs_live.clear();
        for( const string &v : split_list( value ) )
          opt.cs_live.push_back( std::stod( v ) );
      }
      else if( name == "cs-exclude" )
      {
        opt.cs_exclude.clear();
        for( const string &v : split_list( value ) )
          opt.cs_exclude.push_back( std::stod( v ) );
      }
      else if( name == "orders" )
      {
        opt.orders.clear();
        for( const string &v : split_list( value ) )
          opt.orders.push_back( std::stoi( v ) );
      }else if( name == "lengths" )
      {
        opt.lengths.clear();
        for( const string &v : split_list( value ) )
          opt.lengths.push_back( std::stod( v ) );
      }else if( name == "physics" )
      {
        opt.physics.clear();
        for( const string &v : split_list( value ) )
          opt.physics.push_back( std::stoi( v ) );
      }else if( name == "bg" )
      {
        opt.bg_modes = split_list( value );
      }else
      {
        throw runtime_error( "Unknown option --" + name );
      }
    }//for( arguments )

    if( opt.datadir.empty() || opt.corpus.empty() || opt.out.empty() )
      throw runtime_error( "--datadir, --corpus and --out are required" );
    if( (opt.experiment != "e1") && (opt.experiment != "e2") && (opt.experiment != "e3") && (opt.experiment != "gross")
        && (opt.experiment != "calib") && (opt.experiment != "contshape") )
      throw runtime_error( "--experiment must be e1, e2, e3, gross, calib or contshape" );
    if( opt.det_label.empty() )
    {
      // <detector>/<site>/<dwell>_seconds
      string dir = opt.corpus;
      while( !dir.empty() && (dir.back() == '/') )
        dir.pop_back();
      opt.det_label = SpecUtils::filename( SpecUtils::parent_path( SpecUtils::parent_path( dir ) ) );
    }

    InterSpec::setStaticDataDirectory( opt.datadir );
    if( !DecayDataBaseServer::database() )
      throw runtime_error( "Could not load the decay database from " + opt.datadir );

    SpecUtils::create_directory( opt.out );
    if( !SpecUtils::is_directory( opt.out ) )
      throw runtime_error( "Could not create --out '" + opt.out + "' (its parent must exist)" );
    if( opt.plots )
      SpecUtils::create_directory( SpecUtils::append_path( opt.out, "plots" ) );

    vector<string> files = SpecUtils::ls_files_in_directory( opt.corpus, "_truth.csv" );
    std::sort( begin(files), end(files) );
    const vector<string> filters = split_list( opt.problems );
    vector<string> selected;
    for( const string &f : files )
    {
      string id = problem_id_from_path( f );
      if( SpecUtils::iends_with( id, "_truth" ) )
        id = id.substr( 0, id.size() - 6 );
      bool ok = filters.empty();
      for( const string &flt : filters )
        ok = ok || (id == flt) || SpecUtils::starts_with( id, flt.c_str() );
      if( ok )
        selected.push_back( f );
    }
    if( selected.empty() )
      throw runtime_error( "No problems selected" );

    vector<ostringstream> rows_a( selected.size() ), rows_b( selected.size() ), rows_c( selected.size() ),
                          rows_d( selected.size() ), rows_e( selected.size() ), rows_f( selected.size() ), rows_g( selected.size() );
    std::mutex print_mutex;
    std::atomic<size_t> done{ 0 };
    parallel_for( selected.size(), opt.threads, [&]( const size_t i ){
      string status = "ok";
      try
      {
        const CorpusProblem problem = load_inject_problem( selected[i] );
        const Prepared prep = prepare( problem, opt );
        if( opt.experiment == "e1" )
          run_e1( prep, opt, rows_a[i], rows_b[i] );
        else if( opt.experiment == "e2" )
          run_e2( prep, opt, rows_a[i], rows_b[i] );
        else if( opt.experiment == "gross" )
          run_gross( prep, opt, rows_a[i] );
        else if( opt.experiment == "calib" )
          run_calib( prep, opt, rows_a[i] );
        else if( opt.experiment == "contshape" )
          run_contshape( prep, opt, rows_a[i], rows_b[i], rows_c[i], rows_d[i], rows_e[i], rows_f[i], rows_g[i] );
        else
          run_e3( prep, opt, rows_a[i] );
      }catch( std::exception &e )
      {
        status = string( "skipped: " ) + e.what();
      }
      const size_t n = ++done;
      std::lock_guard<std::mutex> lock( print_mutex );
      cout << "[" << n << "/" << selected.size() << "] " << problem_id_from_path( selected[i] ) << " " << status << endl;
    } );

    const string base = SpecUtils::append_path( opt.out, opt.experiment );
    if( opt.experiment == "e1" )
    {
      ofstream sites( (base + "_sites.tsv").c_str() ), fits( (base + "_fits.tsv").c_str() );
      sites << "id\tconfig\tenergy\tband\tz\tamplitude\tclass\n";
      fits << "id\tconfig\torder\tlength\tphysics\tbg\tn_channels\tlower\tupper\tchi2_per_channel\tn_sites\tirls\n";
      for( size_t i = 0; i < selected.size(); ++i )
      {
        sites << rows_a[i].str();
        fits << rows_b[i].str();
      }
    }else if( opt.experiment == "e2" )
    {
      ofstream clusters( (base + "_clusters.tsv").c_str() ), fits( (base + "_fits.tsv").c_str() );
      clusters << "id\tconfig\treplica\tcluster\tenergy\tband\ttruth_area\ttruth_z\tfit_area\tfit_sigma\tscore_sigma\tpull\txray\tin_range\n";
      fits << "id\tconfig\treplica\tchi2_per_channel\tfidelity_per_channel\tirls\n";
      for( size_t i = 0; i < selected.size(); ++i )
      {
        clusters << rows_a[i].str();
        fits << rows_b[i].str();
      }
    }else if( opt.experiment == "gross" )
    {
      ofstream lines( (base + "_lines.tsv").c_str() );
      lines << "id\tcluster\tcluster_energy\tline_energy\tlisted\tarea\tarea_sigma\tlive_time_ratio\n";
      for( size_t i = 0; i < selected.size(); ++i )
        lines << rows_a[i].str();
    }else if( opt.experiment == "contshape" )
    {
      ofstream lines( (base + "_lines.tsv").c_str() ), fits( (base + "_fits.tsv").c_str() ), reps( (base + "_reps.tsv").c_str() ),
               overlay( (base + "_overlay.tsv").c_str() ), pflm( (base + "_peakfitlm.tsv").c_str() );
      lines << "id\tenergy\tfwhm\tarea\tz\tnum_lines\tsingle\tstatus\n";
      fits << "id\tdet\tgeom\tband\tenergy\tfwhm\ttruth_area\ttruth_z\textent\tpolicy_type\troi_lo\troi_hi\tlo_fwhm\thi_fwhm"
              "\tneighbours\tform\tshape\tstatus\tarea\tbias_rel\tarea_sigma300\tbias_z300\tbias_near_rel\tchi2dof300\tcont_rms_z"
              "\tcont_mean_z\tcont_under_z\tshift_sigma\twidth_scale\tlambda_fwhm\tshoulder_lo\tshoulder_hi\tstep_ratio\tbound_hit\n";
      if( opt.cs_select.empty() )
        reps << "id\tdet\tgeom\tband\tenergy\ttruth_z\textent\tform\tshape\tlive\treplicas\tok\tfail\ttruth_area\tpseudo_area"
                "\tmean_area\tsd_area\tmean_sigma\tmean_pull\tsd_pull\tmean_truth_pull\ttail3\tbadfit\trmse_rel\tbound_frac\n";
      else
        reps << "id\tdet\tgeom\tband\tenergy\tfwhm\ttruth_z\textent\tpolicy_type\troi_lo\troi_hi\tnchan\tshape\tlive\trep"
                "\tform\tok\ttruth_area\tarea\tarea_sigma\tchi2\tdeviance\tnpar\tbound_hit\tstep_ratio\tbeta\n";
      overlay << "line\tdet\textent\tform\tenergy\texpected\ttrue_cont\tdata0\tneighbours\tfit_cont\tfit_total\n";
      pflm << "id\tdet\tenergy\textent\tform\tshape\ttruth_area\tcs_area\tpeakfitlm_area\trel_diff\n";
      std::unique_ptr<ofstream> dlines, dfits;
      if( opt.cs_doublets )
      {
        dlines.reset( new ofstream( (base + "_dbl_lines.tsv").c_str() ) );
        dfits.reset( new ofstream( (base + "_dbl_fits.tsv").c_str() ) );
        *dlines << "id\te1\te2\tfwhm\tarea1\tarea2\tz1\tz2\tsep_fwhm\tstatus\n";
        *dfits << "id\tdet\tgeom\tband\te1\te2\tfwhm\ttruth1\ttruth2\textent\tpolicy_type\troi_lo\troi_hi\tneighbours\tmethod"
                  "\tform\tshape\tstatus\tarea1\tarea2\tbias1_rel\tbias2_rel\tcont_rms_z\tcont_under_z\tchi2_per_ch300"
                  "\tshift_sigma\twidth_scale\tlambda_fwhm\tstep_ratio\tbound_hit\n";
      }
      for( size_t i = 0; i < selected.size(); ++i )
      {
        if( dlines )
        {
          *dlines << rows_f[i].str();
          *dfits << rows_g[i].str();
        }
        lines << rows_a[i].str();
        fits << rows_b[i].str();
        reps << rows_c[i].str();
        overlay << rows_d[i].str();
        pflm << rows_e[i].str();
      }
    }else if( opt.experiment == "calib" )
    {
      ofstream peaks( (base + "_peaks.tsv").c_str() );
      peaks << "id\tenergy\tcentroid\toffset\tfwhm\tz\tsignal\n";
      for( size_t i = 0; i < selected.size(); ++i )
        peaks << rows_a[i].str();
    }else
    {
      ofstream sites( (base + "_sites.tsv").c_str() );
      sites << "id\tconfig\tenergy\tband\tz_target\treplica\tinjected\tfit_area\tfit_sigma\tz_fit\n";
      for( size_t i = 0; i < selected.size(); ++i )
        sites << rows_a[i].str();
    }
    cout << "Wrote " << base << "_*.tsv" << endl;
  }catch( std::exception &e )
  {
    cerr << "Error: " << e.what() << endl;
    return 1;
  }
  return 0;
}//main
