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

/** fit_peaks_corpus_eval: scores FitPeaksForNuclides::fit_peaks_for_nuclides against manually fit
 reference N42 files (peak presence, ROI grouping, continuum family, ROI extent, parameters), with
 parameter sweeps, determinism repeats, an HTML review gallery and result N42s.

 Typical use (Release build; see the plan in ~/.claude/plans for the surrounding workflow):

   fit_peaks_corpus_eval --datadir=/path/to/InterSpec/data \
      --corpus=/path/to/manual_fits/Detective-X_300_seconds --out=/tmp/run1
   fit_peaks_corpus_eval ... --sweep=auto_keep_significance_z=2,2.5,3,4 --out=/tmp/sweep_keepz
   fit_peaks_corpus_eval ... --mode=norm-all --out=/tmp/norm
   fit_peaks_corpus_eval ... --dump-truth-stats --out=/tmp/truth

 Run with --help for the full option list.
 */
#include "InterSpec_config.h"

#include <map>
#include <set>
#include <mutex>
#include <cmath>
#include <ctime>
#include <deque>
#include <atomic>
#include <chrono>
#include <thread>
#include <string>
#include <vector>
#include <cstdio>
#include <memory>
#include <random>
#include <cstdlib>
#include <fstream>
#include <sstream>
#include <iostream>
#include <algorithm>
#include <stdexcept>
#include <functional>

#include <Wt/WFlags.h>

#include "SpecUtils/SpecFile.h"
#include "SpecUtils/EnergyCalibration.h"
#include "SpecUtils/StringAlgo.h"
#include "SpecUtils/Filesystem.h"

#include "SandiaDecay/SandiaDecay.h"

#include "InterSpec/PeakDef.h"
#include "InterSpec/PeakFit.h"
#include "InterSpec/EnergyCal.h"
#include "InterSpec/PeakFitLM.h"
#include "InterSpec/InterSpec.h"
#include "InterSpec/RelActCalc.h"
#include "InterSpec/PeakFitUtils.h"
#include "InterSpec/PeakRoiPolicy.h"
#include "InterSpec/PeakFitDetPrefs.h"
#include "InterSpec/DetectorPeakResponse.h"
#include "InterSpec/RelActCalcAuto.h"
#include "InterSpec/JointPeakPlanner.h"
#include "InterSpec/DecayDataBaseServer.h"
#include "InterSpec/FitPeaksForNuclides.h"

#include "GlobalFitSpike.h"
#include "PeakSearchEval.h"
#include "FitPeaksCorpusScore.h"
#include "FitPeaksCorpusReport.h"

using namespace std;
using namespace FitPeaksCorpus;

namespace
{

struct Options
{
  string datadir;
  string corpus;
  string out;
  string problems;             // comma list of ids or id prefixes
  string problem_glob;         // simple wildcard on the id
  string mode = "source";      // source | norm-all | norm-each | all | sequential
  string engine = "legacy";    // legacy | policy
  string fit_options;          // comma list of FitSrcPeaksOptions names
  string det_type = "High";
  string background = "none";  // none | file
  string config_file;
  string resources_dir;
  string order;                // sequential mode source order
  string problem_order;        // reverse | shuffle:SEED (default: sorted by id)
  string sources_override;     // force the requested sources for every selected problem
  string score_set = "observable";  // observable | fit | uncombined
  string corpus_format = "n42";     // n42 (InterSpec files with user peaks) | inject (GADRAS-inject truth csv + pcf)
  string truth_inject;              // inject directory whose <Source>_truth.csv files describe the n42 corpus spectra
  string debug_id;
  string sweep_name;
  vector<string> sweep_values;
  vector<pair<string,string>> sets;
  vector<pair<string,string>> weight_sets;
  int threads = 0;
  int solve_threads = 1;
  int repeat = 1;
  int gallery_max = 400;
  double fit_timeout = 900.0;   // seconds per fit before the cancel flag is raised
  bool html = true;
  bool plot_data = true;
  bool gallery_background = false;
  bool n42 = false;
  bool dump_truth_stats = false;
  bool list_only = false;
  bool force = false;
  bool help = false;

  // --search-only: score the automated peak search (see PeakSearchEval.h)
  bool search_only = false;
  string fitter = "nuclides";  // nuclides (fit_peaks_for_nuclides) | global (the global-continuum spike) | hybrid
  string hybrid_continuum = "matched";   // matched | smooth: see hybrid_peaks()
  bool local_refit = false;              // --local-refit: see local_refit_peaks()
  bool policy_refit = false;             // --policy-refit: see policy_refit_peaks()
  double policy_hold_mean_z = 0.0;       // --policy-hold-mean-z: see policy_refit_peaks()
  bool policy_cont_guide = false;        // --policy-cont-guide: see guide_continuum()
  bool policy_hold_width = false;        // --policy-hold-width: see policy_refit_peaks()
  bool candidates_from_global = false;   // --candidates-from-global: see with_global_candidates()
  string drf_dir;                        // --drf-dir: a GADRAS detector directory, given to fit_peaks_for_nuclides
  string planner_drf_dir;                // --planner-drf-dir: a GADRAS detector directory, given to JointPeakPlanner only
  bool policy_guide_matched = false;     // --policy-cont-guide=matched: see policy_refit_peaks()
  vector<pair<string,string>> global_sets;   // --gset: GlobalFitSpike::Options fields
  bool search_recovery = true;
  bool legacy_roi_rules = false;  // PeakFitDetPrefs::m_legacy_roi_rules for every fit and search
  bool search_decision_peaks = false;
  vector<pair<string,string>> search_sets;
  string search_sweep_name;
  vector<string> search_sweep_values;
  // --miscal: the fitters see a foreground whose energy calibration is wrong by
  //  E' = offset + (1 + gain) E + bend (E / 3000 keV)^2; their peaks are mapped back before scoring
  double miscal_gain = 0.0, miscal_offset = 0.0, miscal_bend = 0.0;
  bool miscal_background = true;   // move the background spectrum the same way (same detector, same drift)
  bool miscal() const { return (miscal_gain != 0.0) || (miscal_offset != 0.0) || (miscal_bend != 0.0); }
};//struct Options


void print_usage()
{
  cout <<
  "fit_peaks_corpus_eval - score fit_peaks_for_nuclides against manually fit reference N42 files\n\n"
  "Options (all --name=value or --name value):\n"
  "  --datadir DIR           InterSpec data directory (sandia.decay.xml); guessed if omitted\n"
  "  --corpus DIR            directory of reference N42 files (default: the Detective-X 300 s manual fits)\n"
  "  --out DIR               output directory (must not exist unless --force)\n"
  "  --problems a,b,...      only problems whose id equals or starts with one of these\n"
  "  --problem-glob PAT      only problems whose id matches the wildcard pattern (e.g. 'q1*')\n"
  "  --problem-order O       reverse | shuffle:SEED - run the problems in another order (history checks)\n"
  "  --mode M                source | norm-all | norm-each | all | sequential (default source)\n"
  "  --engine E              legacy (default) | policy (adds DisableAutoInterfererFit)\n"
  "  --options a,b           FitSrcPeaksOptions by name, e.g. DoNotVaryEnergyCal,FitNormBkgrndPeaks\n"
  "  --sources a,b           force the requested sources for every selected problem\n"
  "  --order a,b             sequential mode: source order (default: the problem's sources)\n"
  "  --det-type T            PeakFitDetPrefs coarse type (default High)\n"
  "  --legacy-roi-rules      use the pre-PeakRoiPolicy ROI extent/join/continuum rules for searched and\n"
  "                          clicked peaks (PeakFitDetPrefs::m_legacy_roi_rules)\n"
  "  --background none|file  supply the file's background spectrum to the fit (default none)\n"
  "  --set name=value        override a PeakFitForNuclideConfig field (repeatable)\n"
  "  --config FILE           name=value lines of config overrides\n"
  "  --sweep name=v1,v2,...  run once per value of one config field\n"
  "  --weight name=value     override a ScoreWeights field (repeatable)\n"
  "  --truth-min-z Z         don't-care threshold for reference peaks (default 1.5)\n"
  "  --score-set S           observable (default) | fit | uncombined\n"
  "  --truth-inject DIR      GADRAS-inject directory (<Det>/<Loc>/<time>_seconds) holding the truth of the\n"
  "                          n42 corpus spectra; unmatched fitted peaks on its photopeaks are 'legit', and\n"
  "                          fitted/reference areas are graded against it (default: the Detective-X\n"
  "                          Livermore 300 s directory when the default corpus is used; 'none' to skip)\n"
  "  --no-plot-data          skip the per-problem plot_data/<id>.json files (for plot_fit_peaks_rois.py)\n"
  "  --threads N             problems in parallel (default: hardware threads - 2)\n"
  "  --solve-threads N       threads inside each solve (default 1)\n"
  "  --repeat K              run K times and flag nondeterministic problems\n"
  "  --fit-timeout S         cancel a fit after S seconds and score it as a failure (default 900)\n"
  "  --n42                   write result N42 files (fitted peaks + reference peaks)\n"
  "  --no-html               skip the HTML gallery\n"
  "  --gallery-max N         charts in the gallery (default 400)\n"
  "  --gallery-background    also draw the background spectrum in the gallery charts (bigger file)\n"
  "  --resources-dir DIR     directory with d3.v3.min.js, SpectrumChartD3.js/.css\n"
  "  --dump-truth-stats      only write the reference-set statistics (no fitting)\n"
  "  --list                  list the selected problems and their sources, then exit\n"
  "  --debug ID              run one problem serially with the fitter's debug trace\n"
  "  --force                 allow writing into an existing output directory\n"
  "  --fitter F              nuclides (default: fit_peaks_for_nuclides) | global (GlobalFitSpike, scintillators)\n"
  "                          | hybrid (fit_peaks_for_nuclides' ROIs refit on GlobalFitSpike's continuum)\n"
  "                          | planner (src/ JointPeakPlanner, its peaks refit in PeakRoiPolicy ROIs with widths held:\n"
  "                          the ported 'global --policy-refit --policy-hold-width')\n"
  "  --planner-drf-dir DIR   --fitter=planner: the detector response the planner is given (its FWHM and skew)\n"
  "  --hybrid-continuum C    matched (default: the spike's model less the ROI's own lines) | smooth\n"
  "  --local-refit           with --fitter=global: refit the spike's ROIs to the data with local continua\n"
  "  --policy-refit          with --fitter=global: the spike's peaks in PeakRoiPolicy ROIs, fit by PeakFitLM\n"
  "  --policy-hold-mean-z Z  with --policy-refit: peaks the spike found at z < Z keep its energy (default 0: none)\n"
  "  --policy-cont-guide     with --policy-refit: each ROI's continuum is fit to the spike's smooth continuum and held\n"
  "  --policy-hold-width     with --policy-refit: every peak keeps the spike's width (its resolution model)\n"
  "  --candidates-from-global  fit_peaks_for_nuclides (default fitter) with the global fitter's lines added to its\n"
  "                          search peaks wherever no search peak lies within half a FWHM (--gset applies)\n"
  "  --drf-dir DIR           give fit_peaks_for_nuclides this GADRAS detector response (its FWHM, skew and\n"
  "                          efficiency), as the global fitter's --gset skew_drf_dir gives it its shape\n"
  "  --policy-cont-guide-matched  as --policy-cont-guide, but the guide is the spike's whole model less the lines\n"
  "                          the ROI fits as peaks (lines the spike modelled but the ROI does not fit stay in it)\n"
  "  --gset name=value       set a GlobalFitSpike::Options field (repeatable)\n"
  "  --search-only           score only the automated peak search (and background-peak recovery) against\n"
  "                          the inject truth; writes search_peaks.tsv, search_truth.tsv, summary.tsv\n"
  "  --search-set name=value set an ExperimentalAutomatedPeakSearch::SearchCuts field (repeatable; every mode)\n"
  "  --search-sweep name=v1,v2,...  run the search once per value of one of those\n"
  "  --no-recovery           --search-only: skip the background search and recovery\n"
  "  --search-decision-peaks --search-only: score the search's chi2 decision fits, not its peaks as reported\n"
  "  --miscal gain=G,offset=O,bend=B,bkg=same|true  fit a foreground whose energy calibration is wrong:\n"
  "                          E' = O + (1+G) E + B (E/3000 keV)^2 (G a fraction, O and B in keV); the background\n"
  "                          is moved the same way unless bkg=true.  Fitted peaks are mapped back to the true\n"
  "                          calibration before scoring.\n";
}


bool wildcard_match( const string &pattern, const string &text )
{
  size_t p = 0, t = 0, star = string::npos, match = 0;
  while( t < text.size() )
  {
    if( (p < pattern.size()) && ((pattern[p] == '?') || (pattern[p] == text[t])) )
    {
      ++p; ++t;
    }else if( (p < pattern.size()) && (pattern[p] == '*') )
    {
      star = p++;
      match = t;
    }else if( star != string::npos )
    {
      p = star + 1;
      t = ++match;
    }else
    {
      return false;
    }
  }
  while( (p < pattern.size()) && (pattern[p] == '*') )
    ++p;
  return p == pattern.size();
}


Options parse_options( const int argc, char **argv )
{
  Options opt;
  for( int i = 1; i < argc; ++i )
  {
    string arg = argv[i];
    if( !SpecUtils::istarts_with( arg, "--" ) )
      throw runtime_error( "Unexpected argument '" + arg + "'" );
    arg = arg.substr( 2 );
    string name = arg, value;
    bool have_value = false;
    const size_t eq = arg.find( '=' );
    if( eq != string::npos )
    {
      name = arg.substr( 0, eq );
      value = arg.substr( eq + 1 );
      have_value = true;
    }

    const auto need_value = [&]() -> string {
      if( have_value )
        return value;
      if( (i + 1) >= argc )
        throw runtime_error( "Option --" + name + " needs a value" );
      return argv[++i];
    };

    if( name == "help" )                  opt.help = true;
    else if( name == "datadir" )          opt.datadir = need_value();
    else if( name == "corpus" )           opt.corpus = need_value();
    else if( name == "out" )              opt.out = need_value();
    else if( name == "problems" )         opt.problems = need_value();
    else if( name == "problem-glob" )     opt.problem_glob = need_value();
    else if( name == "problem-order" )    opt.problem_order = need_value();
    else if( name == "mode" )             opt.mode = need_value();
    else if( name == "engine" )           opt.engine = need_value();
    else if( name == "options" )          opt.fit_options = need_value();
    else if( name == "sources" )          opt.sources_override = need_value();
    else if( name == "order" )            opt.order = need_value();
    else if( name == "det-type" )         opt.det_type = need_value();
    else if( name == "background" )       opt.background = need_value();
    else if( name == "config" )           opt.config_file = need_value();
    else if( name == "resources-dir" )    opt.resources_dir = need_value();
    else if( name == "score-set" )        opt.score_set = need_value();
    else if( name == "corpus-format" )    opt.corpus_format = need_value();
    else if( name == "truth-inject" )     opt.truth_inject = need_value();
    else if( name == "no-plot-data" )     opt.plot_data = false;
    else if( name == "no-structure" )
    {
      for( const char *w : { "share_disagree", "family_step_disagree", "family_poly_disagree", "extent_per_fwhm" } )
        opt.weight_sets.emplace_back( w, "0" );
    }
    else if( name == "debug" )            opt.debug_id = need_value();
    else if( name == "threads" )          opt.threads = std::stoi( need_value() );
    else if( name == "solve-threads" )    opt.solve_threads = std::stoi( need_value() );
    else if( name == "repeat" )           opt.repeat = std::stoi( need_value() );
    else if( name == "gallery-max" )      opt.gallery_max = std::stoi( need_value() );
    else if( name == "fit-timeout" )      opt.fit_timeout = std::stod( need_value() );
    else if( name == "truth-min-z" )      opt.weight_sets.emplace_back( "truth_min_z", need_value() );
    else if( name == "n42" )              opt.n42 = true;
    else if( name == "gallery-background" ) opt.gallery_background = true;
    else if( name == "no-html" )          opt.html = false;
    else if( name == "html" )             opt.html = true;
    else if( name == "dump-truth-stats" ) opt.dump_truth_stats = true;
    else if( name == "list" )             opt.list_only = true;
    else if( name == "force" )            opt.force = true;
    else if( name == "search-only" )      opt.search_only = true;
    else if( name == "fitter" )           opt.fitter = need_value();
    else if( name == "hybrid-continuum" ) opt.hybrid_continuum = need_value();
    else if( name == "local-refit" )      opt.local_refit = true;
    else if( name == "policy-refit" )     opt.policy_refit = true;
    else if( name == "policy-hold-mean-z" ) opt.policy_hold_mean_z = std::stod( need_value() );
    else if( name == "policy-cont-guide" ) opt.policy_cont_guide = true;
    else if( name == "policy-cont-guide-matched" ){ opt.policy_cont_guide = true; opt.policy_guide_matched = true; }
    else if( name == "policy-hold-width" ) opt.policy_hold_width = true;
    else if( name == "candidates-from-global" ) opt.candidates_from_global = true;
    else if( name == "drf-dir" )          opt.drf_dir = need_value();
    else if( name == "planner-drf-dir" )  opt.planner_drf_dir = need_value();
    else if( name == "no-recovery" )      opt.search_recovery = false;
    else if( name == "miscal" )
    {
      vector<string> fields;
      SpecUtils::split( fields, need_value(), "," );
      for( const string &field : fields )
      {
        const size_t pos = field.find( '=' );
        if( pos == string::npos )
          throw runtime_error( "--miscal field '" + field + "' is not name=value" );
        const string key = field.substr( 0, pos ), val = field.substr( pos + 1 );
        if( key == "gain" )        opt.miscal_gain = std::stod( val );
        else if( key == "offset" ) opt.miscal_offset = std::stod( val );
        else if( key == "bend" )   opt.miscal_bend = std::stod( val );
        else if( key == "bkg" )    opt.miscal_background = (val == "same");
        else throw runtime_error( "--miscal: unknown field '" + key + "'" );
      }
    }
    else if( name == "legacy-roi-rules" )
    {
#if( ALLOW_USE_LEGACY_ROI_CONTINUUM_RULES )
      opt.legacy_roi_rules = true;
#else
      throw runtime_error( "--legacy-roi-rules needs ALLOW_USE_LEGACY_ROI_CONTINUUM_RULES" );
#endif
    }
    else if( name == "search-decision-peaks" ) opt.search_decision_peaks = true;
    else if( (name == "set") || (name == "weight") || (name == "sweep") || (name == "search-set") || (name == "search-sweep") || (name == "gset") )
    {
      const string v = need_value();
      const size_t veq = v.find( '=' );
      if( veq == string::npos )
        throw runtime_error( "--" + name + " expects name=value, got '" + v + "'" );
      const string field = v.substr( 0, veq );
      const string rhs = v.substr( veq + 1 );
      if( name == "set" )
        opt.sets.emplace_back( field, rhs );
      else if( name == "weight" )
        opt.weight_sets.emplace_back( field, rhs );
      else if( name == "search-set" )
        opt.search_sets.emplace_back( field, rhs );
      else if( name == "gset" )
        opt.global_sets.emplace_back( field, rhs );
      else if( name == "search-sweep" )
      {
        if( !opt.search_sweep_name.empty() )
          throw runtime_error( "Only one --search-sweep is supported" );
        opt.search_sweep_name = field;
        SpecUtils::split( opt.search_sweep_values, rhs, "," );
      }
      else
      {
        if( !opt.sweep_name.empty() )
          throw runtime_error( "Only one --sweep is supported" );
        opt.sweep_name = field;
        SpecUtils::split( opt.sweep_values, rhs, "," );
      }
    }else
    {
      throw runtime_error( "Unknown option --" + name );
    }
  }//for( int i = 1; i < argc; ++i )

  if( (opt.fitter != "nuclides") && (opt.fitter != "global") && (opt.fitter != "hybrid") && (opt.fitter != "planner") )
    throw runtime_error( "--fitter must be nuclides, global or hybrid" );
  if( !opt.search_only && (!opt.search_sweep_name.empty() || !opt.search_recovery || opt.search_decision_peaks) )
    throw runtime_error( "--search-sweep, --no-recovery and --search-decision-peaks need --search-only" );

  return opt;
}//parse_options


bool set_weight( ScoreWeights &w, const string &name, const string &value )
{
  const map<string,double *> fields = {
    { "truth_min_z", &w.truth_min_z }, { "min_scored_energy", &w.min_scored_energy }, { "match_num_fwhm", &w.match_num_fwhm },
    { "match_min_kev", &w.match_min_kev }, { "weak_z", &w.weak_z }, { "strong_z", &w.strong_z },
    { "missed_weak", &w.missed_weak }, { "missed_moderate", &w.missed_moderate },
    { "missed_strong", &w.missed_strong }, { "ghost_z", &w.ghost_z }, { "extra_ghost", &w.extra_ghost },
    { "extra_weak", &w.extra_weak }, { "extra_significant", &w.extra_significant },
    { "share_max_sep_fwhm", &w.share_max_sep_fwhm }, { "share_disagree", &w.share_disagree },
    { "family_step_disagree", &w.family_step_disagree }, { "family_poly_disagree", &w.family_poly_disagree },
    { "extent_per_fwhm", &w.extent_per_fwhm }, { "extent_deadband_fwhm", &w.extent_deadband_fwhm },
    { "extent_cap_fwhm", &w.extent_cap_fwhm }, { "area_pull_weight", &w.area_pull_weight },
    { "area_rel_floor", &w.area_rel_floor }, { "area_pull_cap", &w.area_pull_cap },
    { "mean_offset_weight", &w.mean_offset_weight }, { "mean_offset_deadband_fwhm", &w.mean_offset_deadband_fwhm },
    { "mean_offset_cap_fwhm", &w.mean_offset_cap_fwhm }, { "failure", &w.failure },
    { "nondeterminism", &w.nondeterminism }, { "legit_truth_min_z", &w.legit_truth_min_z },
    { "truth_area_weight", &w.truth_area_weight }, { "truth_area_rel_floor", &w.truth_area_rel_floor },
    { "truth_area_cap", &w.truth_area_cap }, { "truth_area_min_z", &w.truth_area_min_z },
    { "legit_max_pull", &w.legit_max_pull }, { "merged_max_sep_fwhm", &w.merged_max_sep_fwhm }
  };
  const auto pos = fields.find( name );
  if( pos == end(fields) )
    return false;
  *pos->second = std::stod( value );
  return true;
}


string run_command( const string &command )
{
  string output;
  FILE *pipe = popen( command.c_str(), "r" );
  if( !pipe )
    return output;
  char buffer[512];
  while( fgets( buffer, sizeof(buffer), pipe ) )
    output += buffer;
  pclose( pipe );
  SpecUtils::trim( output );
  return output;
}


string now_string()
{
  const time_t now = time( nullptr );
  char buffer[64];
  strftime( buffer, sizeof(buffer), "%Y-%m-%d %H:%M:%S", localtime( &now ) );
  return buffer;
}


Wt::WFlags<FitPeaksForNuclides::FitSrcPeaksOptions> parse_fit_options( const string &csv )
{
  Wt::WFlags<FitPeaksForNuclides::FitSrcPeaksOptions> flags;
  vector<string> names;
  SpecUtils::split( names, csv, "," );
  for( string &n : names )
  {
    SpecUtils::trim( n );
    if( n.empty() )
      continue;
    if( SpecUtils::iequals_ascii( n, "DoNotUseExistingRois" ) )
      flags |= FitPeaksForNuclides::FitSrcPeaksOptions::DoNotUseExistingRois;
    else if( SpecUtils::iequals_ascii( n, "ExistingPeaksAsFreePeak" ) )
      flags |= FitPeaksForNuclides::FitSrcPeaksOptions::ExistingPeaksAsFreePeak;
    else if( SpecUtils::iequals_ascii( n, "DoNotVaryEnergyCal" ) )
      flags |= FitPeaksForNuclides::FitSrcPeaksOptions::DoNotVaryEnergyCal;
    else if( SpecUtils::iequals_ascii( n, "DoNotRefineEnergyCal" ) )
      flags |= FitPeaksForNuclides::FitSrcPeaksOptions::DoNotRefineEnergyCal;
    else if( SpecUtils::iequals_ascii( n, "FitNormBkgrndPeaks" ) )
      flags |= FitPeaksForNuclides::FitSrcPeaksOptions::FitNormBkgrndPeaks;
    else if( SpecUtils::iequals_ascii( n, "FitNormBkgrndPeaksDontUse" ) )
      flags |= FitPeaksForNuclides::FitSrcPeaksOptions::FitNormBkgrndPeaksDontUse;
    else if( SpecUtils::iequals_ascii( n, "DisableAutoInterfererFit" ) )
      flags |= FitPeaksForNuclides::FitSrcPeaksOptions::DisableAutoInterfererFit;
    else
      throw runtime_error( "Unknown FitSrcPeaksOptions name '" + n + "'" );
  }
  return flags;
}


const char *status_name( const RelActCalcAuto::RelActAutoSolution::Status status )
{
  using Status = RelActCalcAuto::RelActAutoSolution::Status;
  switch( status )
  {
    case Status::Success:              return "Success";
    case Status::NotInitiated:         return "NotInitiated";
    case Status::FailedToSetupProblem: return "FailedToSetupProblem";
    case Status::FailToSolveProblem:   return "FailToSolveProblem";
    case Status::UserCanceled:         return "UserCanceled";
    case Status::UsableWithWarnings:   return "UsableWithWarnings";
  }
  return "Unknown";
}


/** One fit to perform: a problem, the sources, the option flags and the reference peaks to score against. */
struct Variant
{
  size_t problem = 0;
  string id;
  string mode;
  string sources_str;
  vector<RelActCalcAuto::SrcVariant> sources;
  Wt::WFlags<FitPeaksForNuclides::FitSrcPeaksOptions> options;
  vector<shared_ptr<const PeakDef>> truth;
  vector<shared_ptr<const PeakDef>> user_peaks;
};


void parallel_for( const size_t count, const int threads, const std::function<void(size_t)> &fcn )
{
  const int nthreads = std::max( 1, std::min( threads, static_cast<int>(count) ) );
  if( nthreads == 1 )
  {
    for( size_t i = 0; i < count; ++i )
      fcn( i );
    return;
  }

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
}


vector<shared_ptr<const PeakDef>> to_shared( const vector<PeakDef> &peaks )
{
  vector<shared_ptr<const PeakDef>> answer;
  answer.reserve( peaks.size() );
  for( const PeakDef &p : peaks )
    answer.push_back( make_shared<PeakDef>( p ) );
  return answer;
}


/** A copy of `meas` whose energy calibration is wrong by E' = offset + (1 + gain) E + bend (E / 3000)^2, as a
 drifted or badly calibrated detector would report it.  Polynomial and full-range-fraction calibrations stay
 that type (the fitters' calibration fits treat lower-channel-edge calibrations differently); deviation pairs
 are kept as they are. */
shared_ptr<const SpecUtils::Measurement> miscalibrated( const shared_ptr<const SpecUtils::Measurement> &meas,
                                                       const double gain, const double offset, const double bend )
{
  if( !meas || !meas->energy_calibration() || !meas->energy_calibration()->valid() )
    return meas;
  const shared_ptr<const SpecUtils::EnergyCalibration> cal = meas->energy_calibration();
  const size_t nchannel = cal->num_channels();
  auto answer = make_shared<SpecUtils::Measurement>( *meas );
  auto new_cal = make_shared<SpecUtils::EnergyCalibration>();
  const double k = bend / (3000.0 * 3000.0);
  switch( cal->type() )
  {
    case SpecUtils::EnergyCalType::Polynomial:
    case SpecUtils::EnergyCalType::UnspecifiedUsingDefaultPolynomial:
    case SpecUtils::EnergyCalType::FullRangeFraction:
    {
      const bool frf = (cal->type() == SpecUtils::EnergyCalType::FullRangeFraction);
      const vector<float> c = frf ? SpecUtils::fullrangefraction_coef_to_polynomial( cal->coefficients(), nchannel )
                                  : cal->coefficients();
      // E'(x) = offset + (1 + gain) E(x) + k E(x)^2, with E(x) = sum c_i x^i
      vector<double> out( (k != 0.0) ? std::max( size_t(1), 2*c.size() - 1 ) : c.size(), 0.0 );
      for( size_t i = 0; i < c.size(); ++i )
      {
        out[i] += (1.0 + gain) * c[i];
        if( k != 0.0 )
          for( size_t j = 0; j < c.size(); ++j )
            out[i+j] += k * c[i] * c[j];
      }
      out[0] += offset;
      const vector<float> coefs( begin(out), end(out) );
      if( frf )
        new_cal->set_full_range_fraction( nchannel, SpecUtils::polynomial_coef_to_fullrangefraction( coefs, nchannel ),
                                          cal->deviation_pairs() );
      else
        new_cal->set_polynomial( nchannel, coefs, cal->deviation_pairs() );
      break;
    }
    case SpecUtils::EnergyCalType::LowerChannelEdge:
    {
      vector<float> edges( begin(*cal->channel_energies()), end(*cal->channel_energies()) );
      for( float &e : edges )
        e = static_cast<float>( offset + (1.0 + gain) * e + k * e * e );
      new_cal->set_lower_channel_energy( nchannel, std::move( edges ) );
      break;
    }
    case SpecUtils::EnergyCalType::InvalidEquationType:
      return meas;
  }//switch( cal->type() )
  answer->set_energy_calibration( new_cal );
  return answer;
}//miscalibrated(...)


struct FitContext
{
  const vector<CorpusProblem> *problems = nullptr;
  const vector<vector<shared_ptr<const PeakDef>>> *auto_peaks = nullptr;
  PeakFitUtils::CoarseResolutionType det_type = PeakFitUtils::CoarseResolutionType::High;
  bool supply_background = false;
  bool global_fitter = false;                // GlobalFitSpike instead of fit_peaks_for_nuclides
  bool hybrid_fitter = false;                // fit_peaks_for_nuclides' ROIs refit on GlobalFitSpike's continuum
  bool planner_fitter = false;               // JointPeakPlanner, refit by policy_refit_peaks() with widths held
  shared_ptr<const DetectorPeakResponse> planner_drf;  // --planner-drf-dir
  bool hybrid_matched = true;                // ... its model less the ROI's own lines (else its smooth part)
  bool local_refit = false;                  // with global_fitter: its ROIs refit to the data with local continua
  bool policy_refit = false;                 // with global_fitter: its peaks in PeakRoiPolicy ROIs, fit by PeakFitLM
  double policy_hold_mean_z = 0.0;           // ... peaks the spike found at z below this keep its energy
  bool policy_cont_guide = false;            // ... each ROI's continuum fit to the spike's smooth one and held
  bool policy_hold_width = false;            // ... every peak keeps the spike's width
  bool candidates_from_global = false;       // the spike's lines added to fit_peaks_for_nuclides' search peaks
  shared_ptr<const DetectorPeakResponse> drf;  // --drf-dir: the detector response fit_peaks_for_nuclides is given
  bool policy_guide_matched = false;         // ... the guide is the spike's whole model less this ROI's lines
  GlobalFitSpike::Options global_options;
  string score_set = "observable";
  double fit_timeout = 900.0;
  bool truth_is_inject = false;   // truth came from a GADRAS inject file, not from hand fits
  bool legacy_roi_rules = false;
  ScoreWeights weights;
  // --miscal: the spectra the fitters see (per problem), when they differ from the problems' own
  const vector<shared_ptr<const SpecUtils::Measurement>> *fit_foregrounds = nullptr;
  const vector<shared_ptr<const SpecUtils::Measurement>> *fit_backgrounds = nullptr;
};


/** The peak-fit prefs every fit and search of the run uses. */
shared_ptr<PeakFitDetPrefs> make_fit_prefs( const PeakFitUtils::CoarseResolutionType det_type,
                                            const bool legacy_roi_rules,
                                            const shared_ptr<const DetectorPeakResponse> &drf = nullptr )
{
  // With a detector response, its peak-fit preferences (skew type and values), as the app uses a DRF's when
  //  the spectrum has none of its own; the run's detector class and ROI rules are kept.
  auto prefs = (drf && drf->peakFitDetPrefs()) ? make_shared<PeakFitDetPrefs>( *drf->peakFitDetPrefs() )
                                               : make_shared<PeakFitDetPrefs>();
  prefs->m_det_type = det_type;
#if( ALLOW_USE_LEGACY_ROI_CONTINUUM_RULES )
  prefs->m_legacy_roi_rules = legacy_roi_rules;
#else
  if( legacy_roi_rules )
    throw runtime_error( "--legacy-roi-rules needs ALLOW_USE_LEGACY_ROI_CONTINUUM_RULES" );
#endif
  return prefs;
}//make_fit_prefs(...)


/** The alternative to the spike's own delivery: fit_peaks_for_nuclides' ROIs and peaks, each ROI's continuum
 swapped for the spike's global one and its peaks refit on it with PeakFitLM.  `matched` (h2): the spike's whole
 model less its own columns for the lines this ROI has as peaks (within 0.75 FWHM of one), so a line the spike
 modelled but the ROI does not fit stays in the continuum; else (h1) the smooth part only (spline, physics terms,
 background template), which feeds every unfitted line into the ROI's peaks.  Background lines a peak holds
 are part of its gross area either way.  An ROI outside the spike's range, or whose refit fails, keeps its own
 fit. */
vector<shared_ptr<const PeakDef>> hybrid_peaks( const vector<shared_ptr<const PeakDef>> &peaks,
                                                const GlobalFitSpike::Result &global,
                                                const shared_ptr<const SpecUtils::Measurement> &foreground,
                                                const PeakFitUtils::CoarseResolutionType det_type, const bool matched,
                                                vector<string> &trace )
{
  const map<string,vector<double>>::const_iterator cont = global.components.find( matched ? "total" : "continuum" );
  if( (cont == end(global.components)) || cont->second.empty() || !foreground )
    return peaks;
  const size_t nchannel = foreground->num_gamma_channels();
  const double range_lo = foreground->gamma_channel_lower( global.first_channel );
  const double range_hi = foreground->gamma_channel_upper( std::min( nchannel, global.first_channel + cont->second.size() ) - 1 );
  // The continuum for an ROI holding `roi_peaks`, as a full-spectrum histogram
  const auto continuum_for = [&]( const vector<shared_ptr<const PeakDef>> &roi_peaks ) -> shared_ptr<SpecUtils::Measurement> {
    vector<double> c = cont->second;
    if( matched )
    {
      for( const GlobalFitSpike::Result::LineComponent &lc : global.line_components )
      {
        bool fitted_here = false;
        for( const shared_ptr<const PeakDef> &p : roi_peaks )
          fitted_here = fitted_here || (std::fabs( lc.energy - p->mean() ) <= (0.75 * p->fwhm()));
        if( fitted_here )
        {
          for( size_t i = 0; (i < c.size()) && (i < lc.counts.size()); ++i )
            c[i] -= lc.counts[i];
        }
      }
    }
    auto counts = make_shared<vector<float>>( nchannel, 0.0f );
    for( size_t i = 0; (i < c.size()) && ((global.first_channel + i) < nchannel); ++i )
      (*counts)[global.first_channel + i] = static_cast<float>( std::max( 0.0, c[i] ) );
    auto hist = make_shared<SpecUtils::Measurement>( *foreground );
    hist->set_gamma_counts( counts, foreground->live_time(), foreground->real_time() );
    return hist;
  };

  // ROIs in order, by shared continuum
  vector<vector<shared_ptr<const PeakDef>>> rois;
  map<const PeakContinuum *,size_t> index;
  for( const shared_ptr<const PeakDef> &p : peaks )
  {
    const PeakContinuum * const c = p->continuum().get();
    if( !index.count( c ) )
    {
      index[c] = rois.size();
      rois.emplace_back();
    }
    rois[index[c]].push_back( p );
  }

  vector<shared_ptr<const PeakDef>> answer;
  size_t num_refit = 0;
  for( const vector<shared_ptr<const PeakDef>> &roi : rois )
  {
    const shared_ptr<const PeakContinuum> old_cont = roi.front()->continuum();
    const double lower = old_cont->lowerEnergy(), upper = old_cont->upperEnergy();
    if( (lower < range_lo) || (upper > range_hi) || !roi.front()->gausPeak() )
    {
      answer.insert( end(answer), begin(roi), end(roi) );
      continue;
    }
    auto new_cont = make_shared<PeakContinuum>( *old_cont );
    new_cont->setType( PeakContinuum::OffsetType::External );
    new_cont->setExternalContinuum( continuum_for( roi ) );
    new_cont->setRange( lower, upper );
    vector<shared_ptr<const PeakDef>> input;
    for( const shared_ptr<const PeakDef> &p : roi )
    {
      auto np = make_shared<PeakDef>( *p );
      np->setContinuum( new_cont );
      input.push_back( np );
    }
    try
    {
      const vector<shared_ptr<const PeakDef>> refit = PeakFitLM::fit_peaks_in_roi_LM( input, foreground, det_type );
      if( refit.empty() )
        throw runtime_error( "no peaks returned" );
      answer.insert( end(answer), begin(refit), end(refit) );
      num_refit += 1;
    }catch( std::exception &e )
    {
      trace.push_back( "hybrid: ROI " + std::to_string( lower ) + "-" + std::to_string( upper ) + " kept its own fit ("
                       + e.what() + ")" );
      answer.insert( end(answer), begin(roi), end(roi) );
    }
  }
  trace.push_back( "hybrid: " + std::to_string( num_refit ) + " of " + std::to_string( rois.size() )
                   + " ROIs refit on the global continuum" );
  return answer;
}//hybrid_peaks(...)


/** The reverse hybrid: the spike decides which peaks there are, where and in which ROIs; each ROI is then fit
 to the data alone by PeakFitLM with a local continuum, as fit_peaks_for_nuclides fits its ROIs - Linear and
 FlatStepCDF tried, the lower chi2/dof kept, means, widths and areas free, any detector skew held.  Splits the
 spike's advantage into what it finds and what its global continuum does for the areas.  An ROI whose refits
 both fail keeps the spike's own fit. */
vector<shared_ptr<const PeakDef>> local_refit_peaks( const vector<PeakDef> &spike_peaks,
                                                     const shared_ptr<const SpecUtils::Measurement> &foreground,
                                                     const PeakFitUtils::CoarseResolutionType det_type,
                                                     vector<string> &trace )
{
  vector<vector<PeakDef>> rois;
  map<const PeakContinuum *,size_t> index;
  for( const PeakDef &p : spike_peaks )
  {
    const PeakContinuum * const c = p.continuum().get();
    if( !index.count( c ) )
    {
      index[c] = rois.size();
      rois.emplace_back();
    }
    rois[index[c]].push_back( p );
  }

  vector<shared_ptr<const PeakDef>> answer;
  size_t num_refit = 0;
  for( const vector<PeakDef> &roi : rois )
  {
    const shared_ptr<const PeakContinuum> old_cont = roi.front().continuum();
    vector<shared_ptr<const PeakDef>> best;
    double best_chi2 = std::numeric_limits<double>::infinity();
    for( const PeakContinuum::OffsetType type : { PeakContinuum::OffsetType::Linear, PeakContinuum::OffsetType::FlatStepCDF } )
    {
      auto cont = make_shared<PeakContinuum>();
      cont->setType( type );
      cont->setRange( old_cont->lowerEnergy(), old_cont->upperEnergy() );
      vector<shared_ptr<const PeakDef>> input;
      for( const PeakDef &p : roi )
      {
        auto np = make_shared<PeakDef>( p );
        np->setContinuum( cont );
        for( const PeakDef::CoefficientType c : { PeakDef::SkewPar0, PeakDef::SkewPar1, PeakDef::SkewPar2,
                                                  PeakDef::SkewPar3, PeakDef::SkewPar4, PeakDef::SkewPar5 } )
          np->setFitFor( c, false );
        input.push_back( np );
      }
      try
      {
        const vector<shared_ptr<const PeakDef>> refit = PeakFitLM::fit_peaks_in_roi_LM( input, foreground, det_type );
        if( !refit.empty() && (refit.front()->chi2dof() < best_chi2) )
        {
          best_chi2 = refit.front()->chi2dof();
          best = refit;
        }
      }catch( std::exception & )
      {
      }
    }
    if( best.empty() )
    {
      trace.push_back( "local refit: ROI " + std::to_string( old_cont->lowerEnergy() ) + "-"
                       + std::to_string( old_cont->upperEnergy() ) + " kept the spike's fit" );
      for( const PeakDef &p : roi )
        answer.push_back( make_shared<PeakDef>( p ) );
      continue;
    }
    answer.insert( end(answer), begin(best), end(best) );
    num_refit += 1;
  }
  trace.push_back( "local refit: " + std::to_string( num_refit ) + " of " + std::to_string( rois.size() )
                   + " of the spike's ROIs fit to the data with a local continuum" );
  return answer;
}//local_refit_peaks(...)


/** B+: sets `cont`'s coefficients (its type, range and the ROI's peaks as given) to the weighted least-squares
 fit of the spike's smooth continuum (spline, physics terms, background template) over the ROI's channels, and
 marks them not fit; policy_refit_peaks() then holds it while PeakFitLM fits the peaks.  The continuum is linear in its coefficients for every
 polynomial and step type; each coefficient's column is taken as the change from a large positive offset, which
 keeps offset_integral's clamp at zero out of the way.  Returns false (continuum untouched) if the ROI is outside
 the spike's range or the fit is singular. */
bool guide_continuum( const shared_ptr<PeakContinuum> &cont, const vector<shared_ptr<const PeakDef>> &roi_peaks,
                      const shared_ptr<const SpecUtils::Measurement> &foreground,
                      const vector<double> &smooth, const size_t first_channel, vector<string> *trace )
{
  const PeakContinuum::OffsetType type = cont->type();
  const size_t npar = PeakContinuum::num_parameters( type );
  if( !foreground || smooth.empty() || (npar == 0) || (type == PeakContinuum::OffsetType::External) )
    return false;
  const shared_ptr<const vector<float>> energies = foreground->channel_energies();
  if( !energies || (energies->size() < 2) )
    return false;
  const size_t lo_chan = foreground->find_gamma_channel( static_cast<float>( cont->lowerEnergy() ) );
  const size_t hi_chan = foreground->find_gamma_channel( static_cast<float>( cont->upperEnergy() ) );
  if( (hi_chan <= lo_chan) || (lo_chan < first_channel) || ((hi_chan - first_channel) >= smooth.size())
      || ((hi_chan + 1) >= energies->size()) )
    return false;
  const size_t nchan = hi_chan - lo_chan + 1;

  const double ref = cont->referenceEnergy();
  const double half_width = std::max( std::fabs( cont->upperEnergy() - ref ), std::fabs( ref - cont->lowerEnergy() ) ) + 1.0;
  double big = 10.0 * (1.0 + half_width*half_width*half_width);   // dominates every polynomial term
  for( const shared_ptr<const PeakDef> &p : roi_peaks )
    big += 10.0 * std::fabs( p->amplitude() );                     // and every step term
  vector<double> pars( npar, 0.0 ), uncerts( npar, 0.0 );
  const auto evaluate = [&]( vector<double> &out ){
    out.assign( nchan, 0.0 );
    cont->setParameters( ref, pars, uncerts );
    cont->offset_integral( &((*energies)[lo_chan]), out.data(), nchan, foreground, roi_peaks );
  };
  pars[0] = big;
  vector<double> base;
  evaluate( base );
  vector<vector<double>> columns( npar );
  for( size_t k = 0; k < npar; ++k )
  {
    pars.assign( npar, 0.0 );
    pars[0] = big;
    pars[k] += 1.0;
    evaluate( columns[k] );
    for( size_t i = 0; i < nchan; ++i )
      columns[k][i] -= base[i];
  }

  // Normal equations, weights 1/max(guide,1): the guide's own Poisson variance
  vector<vector<double>> a( npar, vector<double>( npar + 1, 0.0 ) );
  for( size_t i = 0; i < nchan; ++i )
  {
    const double y = smooth[lo_chan - first_channel + i];
    const double w = 1.0 / std::max( y, 1.0 );
    for( size_t r = 0; r < npar; ++r )
    {
      for( size_t c = 0; c < npar; ++c )
        a[r][c] += w * columns[r][i] * columns[c][i];
      a[r][npar] += w * columns[r][i] * y;
    }
  }
  for( size_t c = 0; c < npar; ++c )
  {
    size_t piv = c;
    for( size_t r = c + 1; r < npar; ++r )
      piv = (std::fabs( a[r][c] ) > std::fabs( a[piv][c] )) ? r : piv;
    if( !(std::fabs( a[piv][c] ) > 1.0E-300) )
      return false;
    std::swap( a[c], a[piv] );
    for( size_t r = 0; r < npar; ++r )
    {
      if( r == c )
        continue;
      const double f = a[r][c] / a[c][c];
      for( size_t k = c; k <= npar; ++k )
        a[r][k] -= f * a[c][k];
    }
  }
  for( size_t k = 0; k < npar; ++k )
  {
    pars[k] = a[k][npar] / a[k][k];
    if( !std::isfinite( pars[k] ) )
      return false;
  }
  cont->setParameters( ref, pars, vector<double>( npar, 0.0 ) );
  for( size_t k = 0; k < npar; ++k )
    cont->setPolynomialCoefFitFor( k, false );
  if( trace )
  {
    vector<double> held( nchan, 0.0 );
    cont->offset_integral( &((*energies)[lo_chan]), held.data(), nchan, foreground, roi_peaks );
    double held_sum = 0.0, guide_sum = 0.0, data_sum = 0.0;
    for( size_t i = 0; i < nchan; ++i )
    {
      held_sum += held[i];
      guide_sum += smooth[lo_chan - first_channel + i];
      data_sum += foreground->gamma_channel_content( lo_chan + i );
    }
    char buffer[256];
    snprintf( buffer, sizeof(buffer), "  guide %.1f-%.1f keV: held %.1f, spike %.1f, data %.1f counts; pars",
              cont->lowerEnergy(), cont->upperEnergy(), held_sum, guide_sum, data_sum );
    string line = buffer;
    for( const double v : pars )
      line += " " + SpecUtils::printCompact( v, 5 );
    trace->push_back( line );
  }
  return true;
}//guide_continuum(...)


/** Direction B of the low-res round ("prototype as planner"): the spike decides which peaks there are, and
 its delivered peaks give their starting energies, widths and areas; PeakRoiPolicy, the ROI policy every
 InterSpec peak fit uses, groups them into ROIs, draws each ROI's extent and chooses its continuum; PeakFitLM
 fits each ROI to the data alone, as InterSpec's own ROI fits do, with any detector skew held.  The policy
 has no say in whether a peak is there (the source-fit planner's admission gates are not used), so this
 measures what the spike's presence decisions are worth with InterSpec's native ROIs and continua.  A peak
 the spike found at z (its area over the area's uncertainty) below `hold_mean_z` keeps the spike's energy: a
 weak peak beside a strong one, free to move, slides onto it.  A peak fit to no area is dropped; an ROI whose
 fit fails keeps the spike's own peaks. */
/** The review's "presence list as candidates" ablation: the automated search peaks, plus each of the spike's
 delivered lines that no search peak lies within half a FWHM of, as a peak of its own on a straight continuum
 (from 4 channels either side of mean +- 1.5 FWHM) - what a search peak looks like to fit_peaks_for_nuclides. */
vector<shared_ptr<const PeakDef>> with_global_candidates( const vector<shared_ptr<const PeakDef>> &search_peaks,
                                                          const vector<PeakDef> &spike_peaks,
                                                          const shared_ptr<const SpecUtils::Measurement> &foreground,
                                                          vector<string> &trace )
{
  vector<shared_ptr<const PeakDef>> answer = search_peaks;
  for( const PeakDef &sp : spike_peaks )
  {
    const double fwhm = sp.fwhm();
    if( !(fwhm > 0.0) || !(sp.amplitude() > 0.0) )
      continue;
    const bool near_search = std::any_of( begin(search_peaks), end(search_peaks), [&]( const shared_ptr<const PeakDef> &p ){
      return p && (std::fabs( p->mean() - sp.mean() ) < 0.5*fwhm);
    } );
    if( near_search )
      continue;
    try
    {
      auto peak = make_shared<PeakDef>( sp.mean(), sp.sigma(), sp.amplitude() );
      peak->setAmplitudeUncert( sp.amplitudeUncert() );
      shared_ptr<PeakContinuum> cont = peak->getContinuum();
      cont->setType( PeakContinuum::OffsetType::Linear );
      const double lo = sp.mean() - 1.5*fwhm, hi = sp.mean() + 1.5*fwhm;
      cont->calc_linear_continuum_eqn( foreground, sp.mean(), lo, hi, 4, 4 );
      answer.push_back( peak );
      char buffer[128];
      snprintf( buffer, sizeof(buffer), "global candidate %.1f keV (FWHM %.1f, area %.0f) added to the search peaks",
                sp.mean(), fwhm, sp.peakArea() );
      trace.push_back( buffer );
    }catch( std::exception & )
    {
    }
  }
  std::sort( begin(answer), end(answer), []( const shared_ptr<const PeakDef> &a, const shared_ptr<const PeakDef> &b ){
    return a->mean() < b->mean();
  } );
  return answer;
}//with_global_candidates(...)


vector<shared_ptr<const PeakDef>> policy_refit_peaks( const vector<PeakDef> &spike_peaks,
                                                     const shared_ptr<const SpecUtils::Measurement> &foreground,
                                                     const vector<shared_ptr<const PeakDef>> &auto_search_peaks,
                                                     const shared_ptr<const PeakFitDetPrefs> &prefs,
                                                     const PeakFitUtils::CoarseResolutionType det_type,
                                                     const double hold_mean_z,
                                                     const GlobalFitSpike::Result * const guide,
                                                     const bool hold_width,
                                                     const bool guide_matched,
                                                     const shared_ptr<std::atomic_bool> &cancel_flag,
                                                     vector<string> &trace )
{
  vector<shared_ptr<const PeakDef>> peaks;
  for( const PeakDef &p : spike_peaks )
  {
    if( p.gausPeak() && (p.amplitude() > 0.0) && (p.mean() > 0.0) && (p.sigma() > 0.0) )
      peaks.push_back( make_shared<PeakDef>( p ) );
  }
  std::sort( begin(peaks), end(peaks), []( const shared_ptr<const PeakDef> &a, const shared_ptr<const PeakDef> &b ){
    return a->mean() < b->mean();
  } );
  vector<shared_ptr<const PeakDef>> answer;
  if( peaks.empty() || !foreground )
    return answer;

  // The policy's widths: the detector class' curve through the resolution model of the spike's peaks, at the
  //  strongest one; its obstacles: the spike's other peaks (a ROI's own lines are never its obstacles), and the
  //  automated-search peaks the spike has none within a FWHM of: the spike decided which features there are, and
  //  delivers a feature of several lines as one peak, so a search peak on a feature's shoulder is that feature.
  size_t strongest = 0;
  for( size_t i = 1; i < peaks.size(); ++i )
    strongest = (peaks[i]->amplitude() > peaks[strongest]->amplitude()) ? i : strongest;
  const double ref_energy = peaks[strongest]->mean();
  const double ref_fwhm = PeakRoiPolicy::fwhm_from_peaks( foreground, det_type, peaks, ref_energy );
  // The spike's peak shape (the CZT tail) is the shape the ROIs are drawn for (a skewed peak gets more low-side room)
  auto policy_prefs = make_shared<PeakFitDetPrefs>( prefs ? *prefs : PeakFitDetPrefs() );
  policy_prefs->m_det_type = det_type;
  policy_prefs->m_peak_skew_type = peaks[strongest]->skewType();
  PeakRoiPolicy policy( foreground, policy_prefs, nullptr, ref_energy, (ref_fwhm > 0.0) ? ref_fwhm : peaks[strongest]->fwhm() );
  vector<shared_ptr<const PeakDef>> obstacles( begin(peaks), end(peaks) );
  for( const shared_ptr<const PeakDef> &a : auto_search_peaks )
  {
    const bool explained = a && std::any_of( begin(peaks), end(peaks), [&a]( const shared_ptr<const PeakDef> &p ){
      return std::fabs( p->mean() - a->mean() ) < p->fwhm();
    } );
    if( a && !explained )
      obstacles.push_back( a );
  }
  policy.set_obstacles( obstacles );

  struct Roi
  {
    vector<size_t> members;
    PeakRoiPolicy::RoiChoice choice;
  };
  vector<Roi> rois;
  const auto line_of = [&peaks]( const size_t i ) -> PeakRoiPolicy::Line {
    PeakRoiPolicy::Line line;
    line.energy = peaks[i]->mean();
    line.amplitude = peaks[i]->amplitude();
    return line;
  };
  const auto roi_peaks = [&peaks]( const Roi &roi ) -> vector<shared_ptr<const PeakDef>> {
    auto cont = make_shared<PeakContinuum>();
    cont->setType( roi.choice.continuum );
    cont->setRange( roi.choice.lower, roi.choice.upper );
    vector<shared_ptr<const PeakDef>> out;
    for( const size_t i : roi.members )
    {
      auto p = make_shared<PeakDef>( *peaks[i] );
      p->setContinuum( cont );
      out.push_back( p );
    }
    return out;
  };
  // (Re)chooses a ROI's extent and continuum below `lower_limit`'s neighbour; when the policy finds no ROI
  //  for a grown member list, the previous extent is widened to take in the new lines instead.
  const auto choose = [&]( Roi &roi, const double lower_limit ) -> bool {
    vector<PeakRoiPolicy::Line> lines;
    for( const size_t i : roi.members )
      lines.push_back( line_of( i ) );
    const PeakRoiPolicy::RoiChoice choice = policy.choose_new_roi( lines, lower_limit );
    if( choice.valid )
    {
      roi.choice = choice;
      return true;
    }
    if( !roi.choice.valid )
    {
      roi.choice = choice;
      return false;
    }
    for( const size_t i : roi.members )
    {
      const double f = std::max( peaks[i]->fwhm(), 0.0 );
      roi.choice.lower = std::max( lower_limit, std::min( roi.choice.lower, peaks[i]->mean() - 1.5*f ) );
      roi.choice.upper = std::max( roi.choice.upper, peaks[i]->mean() + 1.5*f );
    }
    roi.choice.continuum = policy.choose_continuum( roi.choice.lower, roi.choice.upper, lines );
    return true;
  };

  size_t num_joined = 0, num_no_roi = 0;
  for( size_t i = 0; i < peaks.size(); ++i )
  {
    const double limit_below_last = (rois.size() > 1) ? rois[rois.size() - 2].choice.upper
                                                       : -std::numeric_limits<double>::infinity();
    if( !rois.empty() && policy.should_join( { line_of( i ) }, roi_peaks( rois.back() ) ) )
    {
      rois.back().members.push_back( i );
      choose( rois.back(), limit_below_last );
      num_joined += 1;
      continue;
    }
    Roi roi;
    roi.members.push_back( i );
    const double limit = rois.empty() ? -std::numeric_limits<double>::infinity() : rois.back().choice.upper;
    if( !choose( roi, limit ) )
    {
      if( roi.choice.no_room && !rois.empty() )
      {
        rois.back().members.push_back( i );
        choose( rois.back(), limit_below_last );
        num_joined += 1;
        continue;
      }
      num_no_roi += 1;
      char buffer[256];
      snprintf( buffer, sizeof(buffer), "policy refit: no ROI for the %.2f keV peak (%s); not delivered",
                peaks[i]->mean(), roi.choice.reason.c_str() );
      trace.push_back( buffer );
      continue;
    }
    rois.push_back( roi );
  }//for( size_t i = 0; i < peaks.size(); ++i )

  std::map<string,size_t> num_by_type;
  size_t num_failed = 0, num_dropped = 0, num_guided = 0;
  const vector<double> *smooth = nullptr;
  if( guide )
  {
    const map<string,vector<double>>::const_iterator c = guide->components.find( guide_matched ? "total" : "continuum" );
    smooth = ((c != end(guide->components)) && !c->second.empty()) ? &(c->second) : nullptr;
  }
  for( const Roi &roi : rois )
  {
    num_by_type[PeakContinuum::offset_type_str( roi.choice.continuum )] += 1;
    {
      string energies;
      for( const size_t i : roi.members )
        energies += (energies.empty() ? "" : ",") + SpecUtils::printCompact( peaks[i]->mean(), 5 );
      trace.push_back( "policy refit ROI " + SpecUtils::printCompact( roi.choice.lower, 5 ) + "-"
                       + SpecUtils::printCompact( roi.choice.upper, 5 ) + " keV [" + energies + "] "
                       + PeakContinuum::offset_type_str( roi.choice.continuum ) + ": " + roi.choice.reason );
    }
    vector<shared_ptr<const PeakDef>> input;
    for( const shared_ptr<const PeakDef> &p : roi_peaks( roi ) )
    {
      auto np = make_shared<PeakDef>( *p );
      for( const PeakDef::CoefficientType c : { PeakDef::SkewPar0, PeakDef::SkewPar1, PeakDef::SkewPar2,
                                                PeakDef::SkewPar3, PeakDef::SkewPar4, PeakDef::SkewPar5 } )
        np->setFitFor( c, false );
      const double z = (np->amplitudeUncert() > 0.0) ? (np->amplitude() / np->amplitudeUncert()) : 0.0;
      if( z < hold_mean_z )
        np->setFitFor( PeakDef::Mean, false );
      if( hold_width )
        np->setFitFor( PeakDef::Sigma, false );
      input.push_back( np );
    }
    // B+: the guided native continuum, as a histogram the fit holds (an External continuum keeps the peak
    //  areas on PeakFitLM's linear solve; pinning the polynomial coefficients instead moves the areas into
    //  Ceres, where these fits collapse to zero area); the delivered peaks get the native continuum back.
    shared_ptr<PeakContinuum> native_cont;
    if( guide && smooth )
    {
      const shared_ptr<PeakContinuum> cont = std::const_pointer_cast<PeakContinuum>( input.front()->continuum() );
      for( const shared_ptr<const PeakDef> &p : input )
        assert( p->continuum() == cont );
      // Matched: the spike's whole model less its own columns for the lines this ROI fits as peaks
      vector<double> matched;
      if( guide_matched )
      {
        matched = *smooth;
        for( const GlobalFitSpike::Result::LineComponent &lc : guide->line_components )
        {
          const bool fitted_here = std::any_of( begin(input), end(input), [&lc]( const shared_ptr<const PeakDef> &p ){
            return std::fabs( lc.energy - p->mean() ) <= (0.75 * p->fwhm());
          } );
          for( size_t i = 0; fitted_here && (i < matched.size()) && (i < lc.counts.size()); ++i )
            matched[i] -= lc.counts[i];
        }
      }
      if( guide_continuum( cont, input, foreground, guide_matched ? matched : *smooth, guide->first_channel, &trace ) )
      {
        num_guided += 1;
        native_cont = cont;
        const size_t nchannel = foreground->num_gamma_channels();
        const size_t lo_chan = foreground->find_gamma_channel( static_cast<float>( cont->lowerEnergy() ) );
        const size_t hi_chan = std::min( nchannel - 1, foreground->find_gamma_channel( static_cast<float>( cont->upperEnergy() ) ) );
        vector<double> held( hi_chan - lo_chan + 1, 0.0 );
        cont->offset_integral( &((*foreground->channel_energies())[lo_chan]), held.data(), held.size(), foreground, input );
        auto counts = make_shared<vector<float>>( nchannel, 0.0f );
        for( size_t i = 0; i < held.size(); ++i )
          (*counts)[lo_chan + i] = static_cast<float>( std::max( 0.0, held[i] ) );
        auto hist = make_shared<SpecUtils::Measurement>( *foreground );
        hist->set_gamma_counts( counts, foreground->live_time(), foreground->real_time() );
        auto ext = make_shared<PeakContinuum>();
        ext->setType( PeakContinuum::OffsetType::External );
        ext->setExternalContinuum( hist );
        ext->setRange( cont->lowerEnergy(), cont->upperEnergy() );
        for( shared_ptr<const PeakDef> &p : input )
        {
          auto np = make_shared<PeakDef>( *p );
          np->setContinuum( ext );
          p = np;
        }
      }
    }
    vector<shared_ptr<const PeakDef>> fit;
    try
    {
      fit = PeakFitLM::fit_peaks_in_roi_LM( input, foreground, det_type, {}, cancel_flag );
    }catch( std::exception & )
    {
    }
    if( fit.empty() )
    {
      num_failed += 1;
      for( const size_t i : roi.members )
        answer.push_back( peaks[i] );
      continue;
    }
    if( native_cont )
    {
      for( shared_ptr<const PeakDef> &p : fit )
      {
        auto np = make_shared<PeakDef>( *p );
        np->setContinuum( native_cont );
        p = np;
      }
    }
    for( const shared_ptr<const PeakDef> &p : fit )
    {
      if( p && (p->amplitude() > 0.0) )
        answer.push_back( p );
      else
        num_dropped += 1;
    }
  }//for( const Roi &roi : rois )

  string types;
  for( const auto &t : num_by_type )
    types += (types.empty() ? "" : ", ") + std::to_string( t.second ) + " " + t.first;
  char buffer[512];
  snprintf( buffer, sizeof(buffer), "policy refit: %zu spike peaks in %zu ROIs (%s; %zu joined a neighbour), %zu without a ROI,"
            " %zu ROI fits failed (spike's peaks kept), %zu peaks fit to no area dropped, %zu continua held to the spike's",
            peaks.size(), rois.size(), types.c_str(), num_joined, num_no_roi, num_failed, num_dropped, num_guided );
  trace.push_back( buffer );
  return answer;
}//policy_refit_peaks(...)


/** Runs one fit and scores it. */
ProblemResult run_variant( const Variant &v, const FitPeaksForNuclides::PeakFitForNuclideConfig &config,
                           const FitContext &ctx )
{
  const CorpusProblem &problem = (*ctx.problems)[v.problem];
  ProblemResult r;
  r.id = v.id;
  r.mode = v.mode;
  r.sources = v.sources_str;
  r.spectrum_path = problem.path;
  r.foreground = problem.foreground;
  r.background = problem.background;
  r.truth_peaks = v.truth;

  const shared_ptr<PeakFitDetPrefs> prefs = make_fit_prefs( ctx.det_type, ctx.legacy_roi_rules, ctx.drf );
  // As the app's callers do, the skew type the preferences give (only differs from `config` with --drf-dir)
  FitPeaksForNuclides::PeakFitForNuclideConfig drf_config = config;
  if( ctx.drf )
    drf_config.skew_type = prefs->m_peak_skew_type;

  // With --miscal the fitters see the miscalibrated spectra; everything is scored on the problem's own.
  const shared_ptr<const SpecUtils::Measurement> fit_fg = ctx.fit_foregrounds ? (*ctx.fit_foregrounds)[v.problem] : problem.foreground;
  const shared_ptr<const SpecUtils::Measurement> background = !ctx.supply_background ? nullptr
                                     : (ctx.fit_backgrounds ? (*ctx.fit_backgrounds)[v.problem] : problem.background);
  vector<shared_ptr<const PeakDef>> user_peaks = v.user_peaks;
  if( ctx.fit_foregrounds && !user_peaks.empty() )
  {
    const deque<shared_ptr<const PeakDef>> moved = EnergyCal::translatePeaksForCalibrationChange(
                   deque<shared_ptr<const PeakDef>>( begin(user_peaks), end(user_peaks) ),
                   problem.foreground->energy_calibration(), fit_fg->energy_calibration() );
    user_peaks.assign( begin(moved), end(moved) );
  }

  FitPeaksForNuclides::PeakFitResult fit;
  const auto start = chrono::steady_clock::now();

  // Watchdog: raise the cooperative cancel flag when the fit exceeds its time budget, so one
  // pathological solve cannot hold the whole corpus run.
  auto cancel_flag = make_shared<std::atomic_bool>( false );
  std::atomic<bool> fit_done{ false };
  std::atomic<bool> timed_out{ false };
  std::thread watchdog( [&](){
    const auto deadline = start + chrono::duration_cast<chrono::steady_clock::duration>( chrono::duration<double>( ctx.fit_timeout ) );
    while( !fit_done.load() )
    {
      if( chrono::steady_clock::now() > deadline )
      {
        timed_out.store( true );
        cancel_flag->store( true );
        break;
      }
      std::this_thread::sleep_for( chrono::milliseconds( 200 ) );
    }
  } );

  vector<PeakDef> global_peaks;
  try
  {
    if( ctx.planner_fitter )
    {
      JointPeakPlanner::Result g = JointPeakPlanner::fit( fit_fg, background, v.sources, (*ctx.auto_peaks)[v.problem],
                                                          ctx.det_type, ctx.planner_drf, JointPeakPlanner::Options() );
      if( !g.ok )
        throw runtime_error( g.error );
      fit.status = RelActCalcAuto::RelActAutoSolution::Status::Success;
      fit.roi_plan_trace = g.trace;
      const vector<shared_ptr<const PeakDef>> refit = JointPeakPlanner::refit_in_policy_rois( g.peaks, fit_fg,
                                                        (*ctx.auto_peaks)[v.problem], prefs, ctx.det_type,
                                                        g.turn_on_energy, cancel_flag, fit.roi_plan_trace );
      for( const shared_ptr<const PeakDef> &p : refit )
        global_peaks.push_back( *p );
      r.components_first = g.first_channel;
      r.components = std::move( g.components );
    }else if( ctx.global_fitter )
    {
      GlobalFitSpike::Result g = GlobalFitSpike::fit( fit_fg, background, v.sources,
                                                      (*ctx.auto_peaks)[v.problem], ctx.det_type, ctx.global_options );
      if( !g.ok )
        throw runtime_error( g.error );
      fit.status = RelActCalcAuto::RelActAutoSolution::Status::Success;
      fit.roi_plan_trace = g.trace;
      global_peaks = std::move( g.peaks );
      if( ctx.local_refit )
      {
        const vector<shared_ptr<const PeakDef>> refit = local_refit_peaks( global_peaks, fit_fg, ctx.det_type,
                                                                           fit.roi_plan_trace );
        global_peaks.clear();
        for( const shared_ptr<const PeakDef> &p : refit )
          global_peaks.push_back( *p );
      }else if( ctx.policy_refit )
      {
        const vector<shared_ptr<const PeakDef>> refit = policy_refit_peaks( global_peaks, fit_fg,
                                                          (*ctx.auto_peaks)[v.problem], prefs, ctx.det_type,
                                                          ctx.policy_hold_mean_z, ctx.policy_cont_guide ? &g : nullptr, ctx.policy_hold_width,
                                                          ctx.policy_guide_matched,
                                                          cancel_flag, fit.roi_plan_trace );
        global_peaks.clear();
        for( const shared_ptr<const PeakDef> &p : refit )
          global_peaks.push_back( *p );
      }
      r.components_first = g.first_channel;
      r.components = std::move( g.components );
    }else
    {
    vector<shared_ptr<const PeakDef>> search_peaks = (*ctx.auto_peaks)[v.problem];
    vector<string> candidate_notes;
    if( ctx.candidates_from_global )
    {
      const GlobalFitSpike::Result g = GlobalFitSpike::fit( fit_fg, background, v.sources,
                                                            search_peaks, ctx.det_type, ctx.global_options );
      if( g.ok )
        search_peaks = with_global_candidates( search_peaks, g.peaks, fit_fg, candidate_notes );
      else
        candidate_notes.push_back( "global candidates: the global fit failed (" + g.error + ")" );
    }
    fit = FitPeaksForNuclides::fit_peaks_for_nuclides( search_peaks, fit_fg,
                                                       v.sources, user_peaks, background, ctx.drf,
                                                       v.options, drf_config, prefs, cancel_flag );
    fit.roi_plan_trace.insert( begin(fit.roi_plan_trace), begin(candidate_notes), end(candidate_notes) );
    if( ctx.hybrid_fitter )
    {
      GlobalFitSpike::Result g = GlobalFitSpike::fit( fit_fg, background, v.sources,
                                                      (*ctx.auto_peaks)[v.problem], ctx.det_type, ctx.global_options );
      if( !g.ok )
        throw runtime_error( "hybrid: " + g.error );
      vector<string> notes;
      const vector<shared_ptr<const PeakDef>> own = to_shared( (ctx.score_set == "fit") ? fit.fit_peaks
                                                      : ((ctx.score_set == "uncombined") ? fit.uncombined_fit_peaks : fit.observable_peaks) );
      for( const shared_ptr<const PeakDef> &p : hybrid_peaks( own, g, fit_fg, ctx.det_type, ctx.hybrid_matched, notes ) )
        global_peaks.push_back( *p );
      fit.roi_plan_trace.insert( end(fit.roi_plan_trace), begin(notes), end(notes) );
      r.components_first = g.first_channel;
      r.components = std::move( g.components );
    }
    }
    r.status = status_name( fit.status );
    for( const RelActCalcAuto::RoiRange &roi : fit.planned_rois )
      r.planned_rois.emplace_back( roi.lower_energy, roi.upper_energy );
    r.error = fit.error_message;
    r.warnings = fit.warnings;
    // The solver's own warnings do not reach PeakFitResult::warnings, but they are what turns a
    // fit into UsableWithWarnings (rank deficiency, an exhausted iteration budget); surface them
    // so a run can be asked which fits the data did not actually constrain.
    for( const std::string &w : fit.solution.m_warnings )
      r.warnings.push_back( "Solver: " + w );
    r.roi_plan_trace = fit.roi_plan_trace;
    r.mechanical_failure = !RelActCalcAuto::RelActAutoSolution::is_usable_status( fit.status );
  }catch( std::exception &e )
  {
    r.status = "Exception";
    r.error = e.what();
    r.mechanical_failure = true;
  }
  fit_done.store( true );
  watchdog.join();
  r.wall_seconds = chrono::duration<double>( chrono::steady_clock::now() - start ).count();
  if( timed_out.load() )
  {
    r.status = "Timeout";
    r.error = "Fit exceeded the " + std::to_string( ctx.fit_timeout ) + " s budget and was cancelled"
              + (r.error.empty() ? "" : ("; " + r.error));
    r.mechanical_failure = true;
  }

  for( const string &w : r.warnings )
  {
    if( SpecUtils::starts_with( w, "DevCheck:" ) )
      r.dev_check_failures += 1;
  }

  if( ctx.global_fitter || ctx.hybrid_fitter || ctx.planner_fitter )
    r.fitted_peaks = to_shared( global_peaks );
  else if( ctx.score_set == "fit" )
    r.fitted_peaks = to_shared( fit.fit_peaks );
  else if( ctx.score_set == "uncombined" )
    r.fitted_peaks = to_shared( fit.uncombined_fit_peaks );
  else
    r.fitted_peaks = to_shared( fit.observable_peaks );
  if( ctx.fit_foregrounds && !r.fitted_peaks.empty() )
  {
    const deque<shared_ptr<const PeakDef>> back = EnergyCal::translatePeaksForCalibrationChange(
                   deque<shared_ptr<const PeakDef>>( begin(r.fitted_peaks), end(r.fitted_peaks) ),
                   fit_fg->energy_calibration(), problem.foreground->energy_calibration() );
    r.fitted_peaks.assign( begin(back), end(back) );
  }

  r.truth = make_peak_set( v.truth, problem.foreground, ctx.weights.truth_min_z );
  r.fitted = make_peak_set( r.fitted_peaks, problem.foreground, -1.0 );
  vector<shared_ptr<const PeakDef>> search_shown = (*ctx.auto_peaks)[v.problem];
  if( ctx.fit_foregrounds && !search_shown.empty() )
  {
    const deque<shared_ptr<const PeakDef>> back = EnergyCal::translatePeaksForCalibrationChange(
                   deque<shared_ptr<const PeakDef>>( begin(search_shown), end(search_shown) ),
                   fit_fg->energy_calibration(), problem.foreground->energy_calibration() );
    search_shown.assign( begin(back), end(back) );
  }
  r.autosearch = make_peak_set( search_shown, problem.foreground, -1.0 );
  // The inject truth describes the source's own photopeaks; it applies to the source fits only
  // (not to NORM fits of the background files, whose truth would be the background photopeaks).
  r.inject_truth = (v.mode == "source") ? problem.inject_truth : nullptr;
  r.truth_is_inject = ctx.truth_is_inject;
  const std::vector<double> xrays = source_xray_energies( v.sources );
  const std::vector<double> src_lines = source_line_energies( v.sources );
  r.score = score_problem( r.truth, r.fitted, ctx.weights, r.inject_truth.get(),
                           xrays.empty() ? nullptr : &xrays, problem.foreground,
                           src_lines.empty() ? nullptr : &src_lines );
  if( r.mechanical_failure )
    r.score.cost_failure += ctx.weights.failure;

  // Judged against the noise-free spectrum too (inject problems; diagnostics, not part of the cost).
  if( v.mode == "source" )
  {
    r.expected = problem.expected;
    compute_roi_fidelity( r );
  }

  return r;
}//run_variant


/** Applies a fit result to an accumulated user-peak list the way the GUI does. */
vector<shared_ptr<const PeakDef>> apply_fit_result( const vector<shared_ptr<const PeakDef>> &current,
                                                    const FitPeaksForNuclides::PeakFitResult &result )
{
  if( !RelActCalcAuto::RelActAutoSolution::is_usable_status( result.status ) || result.observable_peaks.empty() )
    return current;

  set<const PeakDef *> remove;
  for( const shared_ptr<const PeakDef> &p : result.original_peaks_to_remove )
    remove.insert( p.get() );

  vector<shared_ptr<const PeakDef>> updated;
  for( const shared_ptr<const PeakDef> &p : current )
  {
    if( p && !remove.count( p.get() ) )
      updated.push_back( p );
  }
  for( const PeakDef &p : result.observable_peaks )
    updated.push_back( make_shared<const PeakDef>( p ) );
  return updated;
}


/** Sequential-mode consistency: all-at-once vs one-at-a-time (given and reversed order). */
vector<ProblemResult> run_sequential( const size_t problem_index, const vector<RelActCalcAuto::SrcVariant> &order,
                                      const Wt::WFlags<FitPeaksForNuclides::FitSrcPeaksOptions> options,
                                      const FitPeaksForNuclides::PeakFitForNuclideConfig &config,
                                      const FitContext &ctx )
{
  const CorpusProblem &problem = (*ctx.problems)[problem_index];
  vector<ProblemResult> results;

  Variant all;
  all.problem = problem_index;
  all.id = problem.id + "|all";
  all.mode = "sequential";
  all.sources = order;
  for( const RelActCalcAuto::SrcVariant &s : order )
    all.sources_str += (all.sources_str.empty() ? "" : ",") + RelActCalcAuto::to_name( s );
  all.options = options;
  all.truth = problem.truth_peaks;
  ProblemResult all_result = run_variant( all, config, ctx );
  const vector<shared_ptr<const PeakDef>> all_peaks = all_result.fitted_peaks;
  results.push_back( all_result );

  const shared_ptr<PeakFitDetPrefs> prefs = make_fit_prefs( ctx.det_type, ctx.legacy_roi_rules, ctx.drf );
  const shared_ptr<const SpecUtils::Measurement> background = ctx.supply_background ? problem.background : nullptr;

  for( const bool reversed : { false, true } )
  {
    vector<RelActCalcAuto::SrcVariant> seq = order;
    if( reversed )
      std::reverse( begin(seq), end(seq) );

    ProblemResult r;
    r.id = problem.id + (reversed ? "|seq_rev" : "|seq_fwd");
    r.mode = "sequential";
    r.foreground = problem.foreground;
    r.background = problem.background;
    r.truth_peaks = all_peaks;
    r.status = "Success";
    vector<shared_ptr<const PeakDef>> accumulated;
    const auto start = chrono::steady_clock::now();
    for( const RelActCalcAuto::SrcVariant &src : seq )
    {
      r.sources += (r.sources.empty() ? "" : ",") + RelActCalcAuto::to_name( src );
      try
      {
        const FitPeaksForNuclides::PeakFitResult fit = FitPeaksForNuclides::fit_peaks_for_nuclides(
          (*ctx.auto_peaks)[problem_index], problem.foreground, vector<RelActCalcAuto::SrcVariant>{ src },
          accumulated, background, nullptr, options, config, prefs );
        for( const string &w : fit.warnings )
        {
          r.warnings.push_back( RelActCalcAuto::to_name( src ) + ": " + w );
          if( SpecUtils::starts_with( w, "DevCheck:" ) )
            r.dev_check_failures += 1;
        }
        for( const string &line : fit.roi_plan_trace )
          r.roi_plan_trace.push_back( "[" + RelActCalcAuto::to_name( src ) + "] " + line );
        if( !RelActCalcAuto::RelActAutoSolution::is_usable_status( fit.status ) )
        {
          r.warnings.push_back( RelActCalcAuto::to_name( src ) + ": " + status_name( fit.status ) + " " + fit.error_message );
          r.mechanical_failure = true;
          r.status = status_name( fit.status );
        }
        accumulated = apply_fit_result( accumulated, fit );
      }catch( std::exception &e )
      {
        r.warnings.push_back( RelActCalcAuto::to_name( src ) + ": exception " + e.what() );
        r.mechanical_failure = true;
        r.status = "Exception";
      }
    }//for( const RelActCalcAuto::SrcVariant &src : seq )
    r.wall_seconds = chrono::duration<double>( chrono::steady_clock::now() - start ).count();

    r.fitted_peaks = accumulated;
    r.truth = make_peak_set( all_peaks, problem.foreground, ctx.weights.truth_min_z );
    r.fitted = make_peak_set( accumulated, problem.foreground, -1.0 );
    r.score = score_problem( r.truth, r.fitted, ctx.weights );
    if( r.mechanical_failure )
      r.score.cost_failure += ctx.weights.failure;
    results.push_back( r );
  }//for( const bool reversed : { false, true } )

  return results;
}//run_sequential


void ensure_directory( const string &dir, const bool force )
{
  if( SpecUtils::is_directory( dir ) )
  {
    if( !force && !SpecUtils::ls_files_in_directory( dir, "" ).empty() )
      throw runtime_error( "Output directory '" + dir + "' already has files (use --force to overwrite)" );
    return;
  }
  SpecUtils::create_directory( dir );
  if( !SpecUtils::is_directory( dir ) )
    throw runtime_error( "Could not create output directory '" + dir + "'" );
}


map<string,string> read_manifest( const string &corpus )
{
  map<string,string> answer;
  const string path = SpecUtils::append_path( corpus, "manifest.tsv" );
  ifstream in( path );
  if( !in.good() )
    return answer;
  string line;
  vector<string> header;
  int id_col = -1, src_col = -1;
  while( std::getline( in, line ) )
  {
    vector<string> cells;
    SpecUtils::split_no_delim_compress( cells, line, "\t" );
    if( header.empty() )
    {
      header = cells;
      for( size_t i = 0; i < header.size(); ++i )
      {
        if( (header[i] == "problem_id") || (header[i] == "id") )
          id_col = static_cast<int>( i );
        if( (header[i] == "requested_sources") || (header[i] == "sources") )
          src_col = static_cast<int>( i );
      }
      if( (id_col < 0) || (src_col < 0) )
      {
        cerr << "manifest.tsv has no problem_id/requested_sources columns; ignoring it" << endl;
        return answer;
      }
      continue;
    }
    if( (static_cast<int>(cells.size()) > id_col) && (static_cast<int>(cells.size()) > src_col) )
      answer[cells[id_col]] = cells[src_col];
  }
  return answer;
}


void write_outputs( const string &dir, const Options &opt, const vector<ProblemResult> &results,
                    const RunMeta &meta, const vector<CorpusProblem> &problems,
                    const map<string,size_t> &problem_index_by_result )
{
  ensure_directory( dir, true );
  write_run_meta( SpecUtils::append_path( dir, "run_meta.txt" ), meta );
  write_per_problem_tsv( SpecUtils::append_path( dir, "per_problem.tsv" ), results );
  write_per_peak_tsv( SpecUtils::append_path( dir, "per_peak.tsv" ), results );
  write_planned_rois_tsv( SpecUtils::append_path( dir, "planned_rois.tsv" ), results );
  write_per_roi_tsv( SpecUtils::append_path( dir, "per_roi.tsv" ), results );
  write_per_pair_tsv( SpecUtils::append_path( dir, "per_pair.tsv" ), results );
  write_per_truth_area_tsv( SpecUtils::append_path( dir, "per_truth_area.tsv" ), results );
  write_per_roi_fidelity_tsv( SpecUtils::append_path( dir, "per_roi_fidelity.tsv" ), results );
  write_summary_json( SpecUtils::append_path( dir, "summary.json" ), results, meta );

  if( opt.plot_data )
  {
    const string plot_dir = SpecUtils::append_path( dir, "plot_data" );
    ensure_directory( plot_dir, true );
    for( const ProblemResult &r : results )
    {
      string name = r.id;
      for( char &c : name )
      {
        if( (c == '|') || (c == '/') || (c == ' ') )
          c = '_';
      }
      try
      {
        write_plot_data_json( SpecUtils::append_path( plot_dir, name + ".json" ), r );
      }catch( std::exception &e )
      {
        cerr << "Failed to write plot data for " << r.id << ": " << e.what() << endl;
      }
    }
  }//if( opt.plot_data )

  {
    ofstream timing( SpecUtils::append_path( dir, "timing.tsv" ) );
    ofstream exceptions( SpecUtils::append_path( dir, "exceptions.log" ) );
    ofstream devchecks( SpecUtils::append_path( dir, "dev_checks.log" ) );
    ofstream plan_trace( SpecUtils::append_path( dir, "roi_plan_trace.txt" ) );
    timing << "id\twall_seconds\tstatus\n";
    for( const ProblemResult &r : results )
    {
      timing << r.id << '\t' << r.wall_seconds << '\t' << r.status << '\n';
      if( r.mechanical_failure )
        exceptions << r.id << ": " << r.status << ": " << r.error << '\n';
      if( !r.roi_plan_trace.empty() )
      {
        plan_trace << "==== " << r.id << " (" << r.sources << ")\n";
        for( const string &line : r.roi_plan_trace )
          plan_trace << "  " << line << '\n';
      }
      for( const string &w : r.warnings )
      {
        if( SpecUtils::starts_with( w, "DevCheck:" ) )
          devchecks << r.id << ": " << w << '\n';
      }
    }
  }

  if( opt.html )
  {
    write_gallery_html( SpecUtils::append_path( dir, "gallery.html" ), opt.resources_dir,
                        "fit_peaks_corpus_eval " + meta.mode, meta, results,
                        static_cast<size_t>( std::max( 0, opt.gallery_max ) ), opt.gallery_background );
  }

  if( opt.n42 )
  {
    const string n42_dir = SpecUtils::append_path( dir, "n42" );
    ensure_directory( n42_dir, true );
    for( const ProblemResult &r : results )
    {
      const auto pos = problem_index_by_result.find( r.id );
      if( pos == end(problem_index_by_result) )
        continue;
      string name = r.id;
      for( char &c : name )
      {
        if( (c == '|') || (c == '/') || (c == ' ') )
          c = '_';
      }
      try
      {
        write_result_n42( problems[pos->second], r, SpecUtils::append_path( n42_dir, name + ".n42" ) );
      }catch( std::exception &e )
      {
        cerr << "Failed to write N42 for " << r.id << ": " << e.what() << endl;
      }
    }
  }
}//write_outputs

}//namespace


int main( int argc, char **argv )
{
  Options opt;
  try
  {
    opt = parse_options( argc, argv );
  }catch( std::exception &e )
  {
    cerr << e.what() << endl;
    print_usage();
    return 1;
  }

  if( opt.help )
  {
    print_usage();
    return 0;
  }

  try
  {
    if( opt.datadir.empty() )
    {
      for( const char *d : { "data", "../data", "../../data", "../../../data", "../../../../data" } )
      {
        if( SpecUtils::is_file( SpecUtils::append_path( d, "sandia.decay.xml" ) ) )
        {
          opt.datadir = d;
          break;
        }
      }
    }
    if( opt.datadir.empty() || !SpecUtils::is_file( SpecUtils::append_path( opt.datadir, "sandia.decay.xml" ) ) )
      throw runtime_error( "--datadir must point at the InterSpec data directory" );

    if( opt.corpus.empty() )
      opt.corpus = "/Users/wcjohns/coding/InterSpec_peaks_for_source_opt/scratch/20260724_peaks_for_sources_manual_fits/Detective-X_300_seconds";
    if( !SpecUtils::is_directory( opt.corpus ) )
      throw runtime_error( "--corpus '" + opt.corpus + "' is not a directory" );

    if( opt.resources_dir.empty() )
      opt.resources_dir = SpecUtils::append_path( SpecUtils::append_path( SpecUtils::append_path( opt.datadir, ".." ), "external_libs" ), "SpecUtils/d3_resources" );

    if( opt.out.empty() && !opt.list_only )
      throw runtime_error( "--out is required" );

    if( opt.threads <= 0 )
      opt.threads = std::max( 1, static_cast<int>( std::thread::hardware_concurrency() ) - 2 );
    if( !opt.debug_id.empty() )
      opt.threads = 1;

    InterSpec::setStaticDataDirectory( opt.datadir );
    if( !DecayDataBaseServer::database() )
      throw runtime_error( "Could not load the decay database from " + opt.datadir );

    RelActCalc::set_max_solve_threads( static_cast<unsigned>( std::max( 1, opt.solve_threads ) ) );
    FitPeaksForNuclides::set_dev_checks_throw( true );
    FitPeaksForNuclides::set_debug_printout( !opt.debug_id.empty() );

    // ---- discover and load problems ----
    const bool inject_format = (opt.corpus_format == "inject");
    if( !inject_format && (opt.corpus_format != "n42") )
      throw runtime_error( "Unknown --corpus-format '" + opt.corpus_format + "' (n42 or inject)" );
    const map<string,string> manifest = inject_format ? map<string,string>{} : read_manifest( opt.corpus );
    vector<string> files = SpecUtils::ls_files_in_directory( opt.corpus, inject_format ? "_truth.csv" : ".n42" );
    std::sort( begin(files), end(files) );
    const auto id_of_file = [inject_format]( const string &f ) -> string {
      string id = problem_id_from_path( f );
      if( inject_format && SpecUtils::iends_with( id, "_truth" ) )
        id = id.substr( 0, id.size() - 6 );
      return id;
    };

    vector<string> id_filters;
    SpecUtils::split( id_filters, opt.problems, "," );
    const auto selected = [&]( const string &id ) -> bool {
      if( !opt.debug_id.empty() )
        return id == opt.debug_id;
      bool ok = id_filters.empty();
      for( const string &f : id_filters )
        ok = ok || (id == f) || SpecUtils::starts_with( id, f.c_str() );
      if( !ok )
        return false;
      if( !opt.problem_glob.empty() && !wildcard_match( opt.problem_glob, id ) )
        return false;
      return true;
    };

    vector<string> source_files, background_files;
    for( const string &f : files )
    {
      const string id = id_of_file( f );
      if( !inject_format && SpecUtils::istarts_with( id, "background" ) )
        background_files.push_back( f );
      else if( selected( id ) )
        source_files.push_back( f );
    }

    const bool want_source = (opt.mode == "source") || (opt.mode == "all") || (opt.mode == "sequential");
    const bool want_norm_all = (opt.mode == "norm-all") || (opt.mode == "all");
    const bool want_norm_each = (opt.mode == "norm-each") || (opt.mode == "all");
    if( !want_source && !want_norm_all && !want_norm_each )
      throw runtime_error( "Unknown --mode '" + opt.mode + "'" );

    vector<string> load_files;
    if( want_source )
      load_files = source_files;
    if( want_norm_all || want_norm_each )
      load_files.insert( end(load_files), begin(background_files), end(background_files) );
    if( load_files.empty() )
      throw runtime_error( "No problems selected" );

    vector<CorpusProblem> problems( load_files.size() );
    vector<string> load_errors( load_files.size() );
    parallel_for( load_files.size(), opt.threads, [&]( const size_t i ){
      try
      {
        problems[i] = inject_format ? load_inject_problem( load_files[i] )
                                    : load_problem( load_files[i], manifest );
      }catch( std::exception &e )
      {
        load_errors[i] = e.what();
      }
    } );

    {
      // Inject problems with an unknown source (pure beta emitters, unparsable names) are skipped
      // with a note; the hand-fit corpus must load completely.
      vector<CorpusProblem> loaded;
      for( size_t i = 0; i < problems.size(); ++i )
      {
        if( load_errors[i].empty() )
          loaded.push_back( std::move( problems[i] ) );
        else if( inject_format )
          cerr << "Skipping " << load_files[i] << ": " << load_errors[i] << endl;
        else
          throw runtime_error( "Problem load failed: " + load_errors[i] );
      }
      problems = std::move( loaded );
      if( problems.empty() )
        throw runtime_error( "No problems could be loaded" );
    }

    if( opt.problem_order == "reverse" )
    {
      std::reverse( begin(problems), end(problems) );
    }else if( SpecUtils::starts_with( opt.problem_order, "shuffle:" ) )
    {
      std::mt19937 rng( static_cast<unsigned>( std::stoul( opt.problem_order.substr( 8 ) ) ) );
      std::shuffle( begin(problems), end(problems), rng );
    }else if( !opt.problem_order.empty() )
    {
      throw runtime_error( "Unknown --problem-order '" + opt.problem_order + "'" );
    }

    // Inject truth for the hand-fit corpus (the 300 s Detective-X hand fits are the Livermore inject
    // spectra; the truth files carry the expected photopeak areas that settle what the hand fits left
    // ambiguous).
    if( !inject_format )
    {
      const string default_corpus = "/Users/wcjohns/coding/InterSpec_peaks_for_source_opt/scratch/20260724_peaks_for_sources_manual_fits/Detective-X_300_seconds";
      const string default_truth = "/Users/wcjohns/coding/InterSpec_peak_fit_improve/peak_fit_accuracy_inject_compact/Detective-X/Livermore/300_seconds";
      if( opt.truth_inject.empty() && (opt.corpus == default_corpus) && SpecUtils::is_directory( default_truth ) )
        opt.truth_inject = default_truth;
      if( opt.truth_inject == "none" )
        opt.truth_inject.clear();
      if( !opt.truth_inject.empty() )
      {
        if( !SpecUtils::is_directory( opt.truth_inject ) )
          throw runtime_error( "--truth-inject '" + opt.truth_inject + "' is not a directory" );
        std::atomic<size_t> attached{ 0 }, unverified{ 0 };
        vector<string> attach_errors( problems.size() );
        parallel_for( problems.size(), opt.threads, [&]( const size_t i ){
          try
          {
            if( attach_inject_truth( problems[i], opt.truth_inject ) )
            {
              attached += 1;
              if( !problems[i].notes.empty() && SpecUtils::icontains( problems[i].notes.back(), "NOT VERIFIED" ) )
                unverified += 1;
            }
          }catch( std::exception &e )
          {
            attach_errors[i] = e.what();
          }
        } );
        for( size_t i = 0; i < problems.size(); ++i )
        {
          if( !attach_errors[i].empty() )
            cerr << "Inject truth for " << problems[i].id << ": " << attach_errors[i] << endl;
        }
        cout << "Inject truth attached to " << attached.load() << " of " << problems.size() << " problems ("
             << unverified.load() << " with a spectrum mismatch) from " << opt.truth_inject << endl;
      }
    }//if( !inject_format )

    const vector<RelActCalcAuto::SrcVariant> forced_sources = [&](){
      vector<RelActCalcAuto::SrcVariant> srcs;
      for( const string &n : split_source_list( opt.sources_override ) )
      {
        const RelActCalcAuto::SrcVariant s = RelActCalcAuto::source_from_string( n );
        if( RelActCalcAuto::is_null( s ) )
          throw runtime_error( "Unknown source '" + n + "' in --sources" );
        srcs.push_back( s );
      }
      return srcs;
    }();

    if( !forced_sources.empty() )
    {
      for( CorpusProblem &p : problems )
      {
        p.sources = forced_sources;
        p.requested_source_names = split_source_list( opt.sources_override );
        p.notes.push_back( "sources forced from --sources" );
      }
    }

    if( opt.list_only )
    {
      for( const CorpusProblem &p : problems )
      {
        cout << p.id << "\t" << SpecUtils::filename( p.path ) << "\tsources=";
        for( size_t i = 0; i < p.sources.size(); ++i )
          cout << (i ? "," : "") << RelActCalcAuto::to_name( p.sources[i] );
        cout << "\ttruth_peaks=" << p.truth_peaks.size() << "\tbackground=" << (p.background ? "yes" : "no")
             << "\tinject_truth=" << (p.inject_truth ? std::to_string( p.inject_truth->merged_signal.size() ) + " photopeaks" : string("none"));
        for( const string &n : p.notes )
          cout << "\t[" << n << "]";
        cout << "\n";
      }
      return 0;
    }

    // ---- weights, config ----
    ScoreWeights weights;
    for( const pair<string,string> &kv : opt.weight_sets )
    {
      if( !set_weight( weights, kv.first, kv.second ) )
        throw runtime_error( "Unknown --weight field '" + kv.first + "'" );
    }

    const PeakFitUtils::CoarseResolutionType det_type = PeakFitDetPrefs::coarse_res_from_str( opt.det_type );
    FitPeaksForNuclides::PeakFitForNuclideConfig config
      = FitPeaksForNuclides::PeakFitForNuclideConfig::default_config( det_type );

    if( !opt.config_file.empty() )
    {
      ifstream in( opt.config_file );
      if( !in.good() )
        throw runtime_error( "Could not open --config '" + opt.config_file + "'" );
      string line;
      while( std::getline( in, line ) )
      {
        const size_t hash = line.find( '#' );
        if( hash != string::npos )
          line = line.substr( 0, hash );
        SpecUtils::trim( line );
        if( line.empty() )
          continue;
        const size_t eq = line.find( '=' );
        if( eq == string::npos )
          throw runtime_error( "Bad config line '" + line + "'" );
        if( !config.set_field( line.substr( 0, eq ), line.substr( eq + 1 ) ) )
          throw runtime_error( "Bad config line '" + line + "' (unknown field or value)" );
      }
    }
    for( const pair<string,string> &kv : opt.sets )
    {
      if( !config.set_field( kv.first, kv.second ) )
        throw runtime_error( "--set " + kv.first + "=" + kv.second + ": unknown field or bad value" );
    }

    Wt::WFlags<FitPeaksForNuclides::FitSrcPeaksOptions> base_options = parse_fit_options( opt.fit_options );
    if( opt.engine == "policy" )
      base_options |= FitPeaksForNuclides::FitSrcPeaksOptions::DisableAutoInterfererFit;
    else if( opt.engine != "legacy" )
      throw runtime_error( "Unknown --engine '" + opt.engine + "'" );

    // ---- variants ----
    vector<Variant> variants;
    vector<size_t> sequential_problems;
    const vector<string> norm_nuclides = { "Th232", "U238", "Ra226", "K40", "U235" };
    for( size_t i = 0; i < problems.size(); ++i )
    {
      const CorpusProblem &p = problems[i];
      const bool is_background = SpecUtils::istarts_with( p.id, "background" );

      if( !is_background && want_source )
      {
        if( opt.mode == "sequential" )
        {
          sequential_problems.push_back( i );
          continue;
        }
        Variant v;
        v.problem = i;
        v.id = p.id;
        v.mode = "source";
        v.sources = p.sources;
        for( size_t k = 0; k < p.sources.size(); ++k )
          v.sources_str += (k ? "," : "") + RelActCalcAuto::to_name( p.sources[k] );
        v.options = base_options;
        v.truth = p.truth_peaks;
        variants.push_back( v );
      }

      if( is_background && want_norm_all )
      {
        Variant v;
        v.problem = i;
        v.id = p.id + "|norm-all";
        v.mode = "norm-all";
        v.sources_str = "NORM";
        v.options = base_options | FitPeaksForNuclides::FitSrcPeaksOptions::FitNormBkgrndPeaks;
        v.truth = p.truth_peaks;
        variants.push_back( v );
      }

      if( is_background && want_norm_each )
      {
        for( const string &nuc : norm_nuclides )
        {
          Variant v;
          v.truth = filter_peaks_by_source( p.truth_peaks, { nuc } );
          if( v.truth.empty() )
            continue;
          v.problem = i;
          v.id = p.id + "|" + nuc;
          v.mode = "norm-each";
          v.sources_str = nuc;
          v.sources.push_back( RelActCalcAuto::source_from_string( nuc ) );
          v.options = base_options;
          variants.push_back( v );
        }
      }
    }//for( size_t i = 0; i < problems.size(); ++i )

    RunMeta meta;
    for( int i = 0; i < argc; ++i )
      meta.command_line += string( i ? " " : "" ) + argv[i];
    meta.started = now_string();
    const string repo_dir = SpecUtils::append_path( opt.datadir, ".." );
    meta.git_head = run_command( "git -C '" + repo_dir + "' rev-parse --short HEAD 2>/dev/null" );
    meta.git_dirty = run_command( "git -C '" + repo_dir + "' status --porcelain 2>/dev/null | head -c 1" ).empty() ? "clean" : "dirty";
    meta.binary_sha256 = run_command( string("shasum -a 256 '") + argv[0] + "' 2>/dev/null | cut -c1-16" );
    meta.corpus_dir = opt.corpus;
    meta.mode = opt.mode + " engine=" + opt.engine + " background=" + opt.background + " score_set=" + opt.score_set
                + (opt.truth_inject.empty() ? string() : (" truth_inject=" + opt.truth_inject));
    meta.weights_text = weights.to_string();

    ensure_directory( opt.out, opt.force );

    // The search cuts apply to every mode (the fit consumes the search's peaks).
    for( const pair<string,string> &kv : opt.search_sets )
    {
      if( !apply_search_setting( kv.first, kv.second ) )
        throw runtime_error( "--search-set " + kv.first + "=" + kv.second + ": unknown name or bad value" );
    }
    {
      string settings_line = search_settings_text();
      std::replace( begin(settings_line), end(settings_line), '\n', ' ' );
      meta.mode += " search_settings{" + settings_line + "}";
    }

    if( opt.search_only )
    {
      if( !inject_format )
        throw runtime_error( "--search-only needs --corpus-format=inject" );
      SearchEvalSettings search_settings;
      search_settings.out = opt.out;
      search_settings.det_type = det_type;
      search_settings.recovery = opt.search_recovery;
      search_settings.legacy_roi_rules = opt.legacy_roi_rules;
      search_settings.decision_peaks = opt.search_decision_peaks;
      search_settings.plot_data = opt.plot_data;
      search_settings.repeat = opt.repeat;
      search_settings.sets = opt.search_sets;
      search_settings.sweep_name = opt.search_sweep_name;
      search_settings.sweep_values = opt.search_sweep_values;
      search_settings.truth_min_z = weights.truth_min_z;
      search_settings.min_energy = std::max( 0.0, weights.min_scored_energy );
      search_settings.match_num_fwhm = weights.match_num_fwhm;
      search_settings.match_min_kev = weights.match_min_kev;
      search_settings.moderate_z = weights.weak_z;
      search_settings.strong_z = weights.strong_z;
      return run_search_eval( problems, search_settings, meta,
                              [&opt]( const size_t n, const std::function<void(size_t)> &fcn ){ parallel_for( n, opt.threads, fcn ); } );
    }//if( opt.search_only )

    // ---- auto-search peaks, once per problem ----
    // --miscal: the spectra the fitters (and the automated search) see
    vector<shared_ptr<const SpecUtils::Measurement>> fit_foregrounds, fit_backgrounds;
    if( opt.miscal() )
    {
      if( opt.mode == "sequential" )
        throw runtime_error( "--miscal is not supported with --mode=sequential" );
      for( const CorpusProblem &p : problems )
      {
        fit_foregrounds.push_back( miscalibrated( p.foreground, opt.miscal_gain, opt.miscal_offset, opt.miscal_bend ) );
        fit_backgrounds.push_back( opt.miscal_background
                                   ? miscalibrated( p.background, opt.miscal_gain, opt.miscal_offset, opt.miscal_bend )
                                   : p.background );
      }
      cout << "Miscalibrated foregrounds: E' = " << opt.miscal_offset << " + (1 + " << opt.miscal_gain << ") E + "
           << opt.miscal_bend << " (E/3000)^2 keV; background " << (opt.miscal_background ? "moved too" : "left true") << endl;
    }

    vector<vector<shared_ptr<const PeakDef>>> auto_peaks( problems.size() );
    {
      const auto start = chrono::steady_clock::now();
      parallel_for( problems.size(), opt.threads, [&]( const size_t i ){
        const shared_ptr<PeakFitDetPrefs> prefs = make_fit_prefs( det_type, opt.legacy_roi_rules );
        try
        {
          auto_peaks[i] = ExperimentalAutomatedPeakSearch::search_for_peaks( opt.miscal() ? fit_foregrounds[i] : problems[i].foreground,
                                                                             nullptr, nullptr, true, prefs );
        }catch( std::exception &e )
        {
          cerr << "Auto-search failed for " << problems[i].id << ": " << e.what() << endl;
        }
      } );
      cout << "Auto-search of " << problems.size() << " spectra took "
           << chrono::duration<double>( chrono::steady_clock::now() - start ).count() << " s" << endl;
    }

    FitContext ctx;
    ctx.problems = &problems;
    ctx.auto_peaks = &auto_peaks;
    if( opt.miscal() )
    {
      ctx.fit_foregrounds = &fit_foregrounds;
      ctx.fit_backgrounds = &fit_backgrounds;
    }
    ctx.det_type = det_type;
    ctx.legacy_roi_rules = opt.legacy_roi_rules;
    ctx.supply_background = (opt.background == "file");
    ctx.score_set = opt.score_set;
    ctx.global_fitter = (opt.fitter == "global");
    ctx.hybrid_fitter = (opt.fitter == "hybrid");
    ctx.planner_fitter = (opt.fitter == "planner");
    if( !opt.planner_drf_dir.empty() )
    {
      auto drf = make_shared<DetectorPeakResponse>();
      drf->fromGadrasDirectory( opt.planner_drf_dir );
      if( !drf->isValid() )
        throw runtime_error( "--planner-drf-dir " + opt.planner_drf_dir + ": not a valid detector response" );
      ctx.planner_drf = drf;
    }
    ctx.hybrid_matched = (opt.hybrid_continuum != "smooth");
    ctx.local_refit = opt.local_refit;
    ctx.policy_refit = opt.policy_refit;
    ctx.policy_hold_mean_z = opt.policy_hold_mean_z;
    ctx.policy_cont_guide = opt.policy_cont_guide;
    ctx.policy_hold_width = opt.policy_hold_width;
    ctx.candidates_from_global = opt.candidates_from_global;
    if( !opt.drf_dir.empty() )
    {
      auto drf = make_shared<DetectorPeakResponse>();
      drf->fromGadrasDirectory( opt.drf_dir );
      if( !drf->isValid() )
        throw runtime_error( "--drf-dir " + opt.drf_dir + ": not a valid detector response" );
      ctx.drf = drf;
    }
    ctx.policy_guide_matched = opt.policy_guide_matched;
    if( (ctx.policy_cont_guide || ctx.policy_hold_width) && !ctx.policy_refit )
      throw runtime_error( "--policy-cont-guide and --policy-hold-width need --policy-refit" );
    if( (ctx.local_refit || ctx.policy_refit) && !ctx.global_fitter )
      throw runtime_error( "--local-refit and --policy-refit go with --fitter=global" );
    if( ctx.local_refit && ctx.policy_refit )
      throw runtime_error( "--local-refit and --policy-refit are alternatives" );
    for( const pair<string,string> &gs : opt.global_sets )
    {
      if( !ctx.global_options.set_field( gs.first, gs.second ) )
        throw runtime_error( "--gset " + gs.first + "=" + gs.second + ": unknown field or bad value" );
    }
    if( (ctx.global_fitter || ctx.hybrid_fitter || ctx.planner_fitter) && (det_type == PeakFitUtils::CoarseResolutionType::High) )
      throw runtime_error( "--fitter=global is for scintillators: pass --det-type Low, LaBr or CZT" );
    if( ctx.planner_fitter )
      meta.mode += " fitter=planner" + (opt.planner_drf_dir.empty() ? string() : (" drf=" + opt.planner_drf_dir));
    if( ctx.global_fitter || ctx.hybrid_fitter )
      meta.mode += string( ctx.global_fitter ? " fitter=global " : " fitter=hybrid " ) + ctx.global_options.to_string()
                   + (ctx.local_refit ? " local_refit" : "")
                   + (ctx.policy_refit ? (" policy_refit hold_mean_z=" + std::to_string( ctx.policy_hold_mean_z )
                                       + (ctx.policy_cont_guide ? (ctx.policy_guide_matched ? " cont_guide_matched" : " cont_guide") : "")
                                       + (ctx.policy_hold_width ? " hold_width" : "")) : "");
    ctx.fit_timeout = opt.fit_timeout;
    ctx.weights = weights;
    ctx.truth_is_inject = inject_format;

    map<string,size_t> problem_index_by_result;
    for( const Variant &v : variants )
      problem_index_by_result[v.id] = v.problem;
    for( const size_t pi : sequential_problems )
    {
      problem_index_by_result[problems[pi].id + "|all"] = pi;
      problem_index_by_result[problems[pi].id + "|seq_fwd"] = pi;
      problem_index_by_result[problems[pi].id + "|seq_rev"] = pi;
    }


    // ---- truth statistics only ----
    if( opt.dump_truth_stats )
    {
      vector<ProblemResult> truth_only;
      for( const Variant &v : variants )
      {
        ProblemResult r;
        r.id = v.id;
        r.mode = v.mode;
        r.sources = v.sources_str;
        r.status = "truth-only";
        r.foreground = problems[v.problem].foreground;
        r.truth_peaks = v.truth;
        r.truth = make_peak_set( v.truth, problems[v.problem].foreground, weights.truth_min_z );
        truth_only.push_back( r );
      }
      meta.config_text = config.to_string();
      write_truth_stats( SpecUtils::append_path( opt.out, "truth_stats.txt" ), truth_only );
      write_per_peak_tsv( SpecUtils::append_path( opt.out, "per_truth_peak.tsv" ), truth_only );
      write_per_roi_tsv( SpecUtils::append_path( opt.out, "per_truth_roi.tsv" ), truth_only );
      write_run_meta( SpecUtils::append_path( opt.out, "run_meta.txt" ), meta );
      cout << "Wrote reference statistics to " << opt.out << endl;
      return 0;
    }

    // ---- the run (with optional sweep and repeats) ----
    const auto run_all = [&]( const FitPeaksForNuclides::PeakFitForNuclideConfig &cfg, const string &progress_dir ) -> vector<ProblemResult> {
      vector<ProblemResult> results( variants.size() );
      std::mutex print_mutex;
      std::atomic<size_t> done{ 0 };
      ensure_directory( progress_dir, true );
      ofstream progress( SpecUtils::append_path( progress_dir, "progress.tsv" ), std::ios::app );
      parallel_for( variants.size(), opt.threads, [&]( const size_t i ){
        results[i] = run_variant( variants[i], cfg, ctx );
        const size_t n = ++done;
        std::lock_guard<std::mutex> lock( print_mutex );
        cout << "[" << n << "/" << variants.size() << "] " << results[i].id << " " << results[i].status
             << " raw=" << results[i].score.raw_cost() << " (" << results[i].wall_seconds << " s)" << endl;
        // Incremental record, so a killed or straggling run still leaves per-problem evidence.
        progress << results[i].id << '\t' << results[i].status << '\t' << results[i].score.raw_cost()
                 << '\t' << results[i].wall_seconds << '\t' << results[i].error << endl;
      } );

      vector<vector<ProblemResult>> seq_results( sequential_problems.size() );
      parallel_for( sequential_problems.size(), opt.threads, [&]( const size_t i ){
        seq_results[i] = run_sequential( sequential_problems[i], problems[sequential_problems[i]].sources,
                                         base_options, cfg, ctx );
        std::lock_guard<std::mutex> lock( print_mutex );
        for( const ProblemResult &r : seq_results[i] )
          cout << "[seq] " << r.id << " " << r.status << " raw=" << r.score.raw_cost() << endl;
      } );
      for( const vector<ProblemResult> &sr : seq_results )
        results.insert( end(results), begin(sr), end(sr) );

      if( opt.repeat > 1 )
      {
        for( int rep = 1; rep < opt.repeat; ++rep )
        {
          vector<ProblemResult> again( variants.size() );
          parallel_for( variants.size(), opt.threads, [&]( const size_t i ){
            again[i] = run_variant( variants[i], cfg, ctx );
          } );
          for( size_t i = 0; i < variants.size(); ++i )
          {
            if( fitted_fingerprint( again[i].fitted ) != fitted_fingerprint( results[i].fitted ) )
            {
              if( !results[i].nondeterministic )
              {
                results[i].nondeterministic = true;
                results[i].score.cost_failure += ctx.weights.nondeterminism;
                results[i].warnings.push_back( "Nondeterministic: repeat " + std::to_string( rep ) + " differs" );
              }
            }
          }
        }
      }//if( opt.repeat > 1 )

      return results;
    };//run_all

    if( !opt.sweep_name.empty() )
    {
      ofstream sweep_summary( SpecUtils::append_path( opt.out, "sweep_summary.tsv" ) );
      sweep_summary << summary_tsv_header() << "\n";
      for( const string &value : opt.sweep_values )
      {
        FitPeaksForNuclides::PeakFitForNuclideConfig cfg = config;
        if( !cfg.set_field( opt.sweep_name, value ) )
          throw runtime_error( "--sweep " + opt.sweep_name + "=" + value + ": unknown field or bad value" );
        cout << "==== sweep " << opt.sweep_name << "=" << value << " ====" << endl;
        const string sub_dir = SpecUtils::append_path( opt.out, "sweep_" + opt.sweep_name + "_" + value );
        const vector<ProblemResult> results = run_all( cfg, sub_dir );
        const AggregateCounts agg = aggregate( results );
        cout << summary_line( agg ) << endl;
        RunMeta sweep_meta = meta;
        sweep_meta.mode += " sweep " + opt.sweep_name + "=" + value;
        sweep_meta.config_text = cfg.to_string();
        write_outputs( sub_dir, opt, results, sweep_meta, problems, problem_index_by_result );
        sweep_summary << summary_tsv_row( opt.sweep_name + "=" + value, agg ) << "\n";
        sweep_summary.flush();
      }
      cout << "Sweep summary written to " << SpecUtils::append_path( opt.out, "sweep_summary.tsv" ) << endl;
      return 0;
    }

    const vector<ProblemResult> results = run_all( config, opt.out );
    const AggregateCounts agg = aggregate( results );
    meta.config_text = config.to_string();
    write_outputs( opt.out, opt, results, meta, problems, problem_index_by_result );
    cout << summary_line( agg ) << endl;
    cout << "Outputs written to " << opt.out << endl;
  }catch( std::exception &e )
  {
    cerr << "Error: " << e.what() << endl;
    return 1;
  }

  return 0;
}//main
