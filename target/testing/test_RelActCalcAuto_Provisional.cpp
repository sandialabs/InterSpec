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
 Foundation, Inc., 59 Temple Place, Suite 330, Boston, MA 02111-1307 USA
 */

/* The in-progress snapshots `RelActCalcAuto::solve(...)` reports while it runs
 (`SolveProgress::provisional`): that they are made, only from the steps they should be, hold what the GUI
 shows, and do not change the answer.  Needs the InterSpec "data" directory and the test_data directory
 (`-- --datadir=... --testfiledir=...`).
 */

#include "InterSpec_config.h"

#include <cmath>
#include <atomic>
#include <chrono>
#include <limits>
#include <memory>
#include <string>
#include <thread>
#include <vector>
#include <optional>
#include <algorithm>

// See test_RelActCalcAuto_MassFracConstraint.cpp: winsock2.h must come before <windows.h> on MSVC.
#ifdef _WIN32
  #define WIN32_LEAN_AND_MEAN
  #include <winsock2.h>
  #include <windows.h>
#endif

#include "SpecUtils/SpecFile.h"
#include "SpecUtils/Filesystem.h"
#include "SpecUtils/StringAlgo.h"

#include "SandiaDecay/SandiaDecay.h"

#include "InterSpec/PeakDef.h"
#include "InterSpec/SpecMeas.h"
#include "InterSpec/InterSpec.h"
#include "InterSpec/PeakFitUtils.h"
#include "InterSpec/RelActCalcAuto.h"
#include "InterSpec/DecayDataBaseServer.h"
#include "InterSpec/DetectorPeakResponse.h"

#define BOOST_TEST_MODULE RelActCalcAuto_Provisional_suite
#include <boost/test/included/unit_test.hpp>

using namespace std;
using namespace boost::unit_test;

static_assert( USE_REL_ACT_TOOL, "Compile-time support for the Rel. Act. tool is required for this test." );

namespace
{
  string g_test_file_dir;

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
        g_test_file_dir = arg.substr( 14 );
    }

    SpecUtils::ireplace_all( datadir, "%20", " " );
    SpecUtils::ireplace_all( g_test_file_dir, "%20", " " );

    if( datadir.empty() )
    {
      for( const char *d : { "data", "../data", "../../data", "../../../data" } )
      {
        if( SpecUtils::is_file( SpecUtils::append_path(d, "sandia.decay.xml") ) )
        {
          datadir = d;
          break;
        }
      }
    }

    if( g_test_file_dir.empty() )
    {
      for( const char *d : { "test_data", "../test_data", "../../test_data",
                             "../../target/testing/test_data" } )
      {
        if( SpecUtils::is_directory( SpecUtils::append_path(d, "RelActAutoReport") ) )
        {
          g_test_file_dir = d;
          break;
        }
      }
    }

    const string sandia_decay_file = SpecUtils::append_path( datadir, "sandia.decay.xml" );
    BOOST_REQUIRE_MESSAGE( SpecUtils::is_file( sandia_decay_file ),
                           "sandia.decay.xml not at '" << sandia_decay_file << "'" );

    BOOST_REQUIRE_NO_THROW( InterSpec::setStaticDataDirectory( datadir ) );

    const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
    BOOST_REQUIRE_MESSAGE( db, "Error initializing SandiaDecayDataBase" );
  }//set_data_dir()


  /** The uranium HPGe test spectrum, its detector response, and the RelActAuto options embedded in it. */
  struct UraniumProblem
  {
    shared_ptr<const SpecUtils::Measurement> foreground, background;
    shared_ptr<const DetectorPeakResponse> drf;
    RelActCalcAuto::Options options;
  };

  UraniumProblem load_uranium_problem()
  {
    set_data_dir();

    const string spec_path = SpecUtils::append_path(
        SpecUtils::append_path( g_test_file_dir, "RelActAutoReport" ), "U235_Unshielded_6000.n42" );
    BOOST_REQUIRE_MESSAGE( SpecUtils::is_file( spec_path ), "Test spectrum not at '" << spec_path << "'" );

    const shared_ptr<SpecMeas> meas = make_shared<SpecMeas>();
    BOOST_REQUIRE_MESSAGE( meas->load_file( spec_path, SpecUtils::ParserType::Auto ),
                           "Failed to load '" << spec_path << "'" );

    UraniumProblem problem;
    for( const shared_ptr<const SpecUtils::Measurement> &m : meas->measurements() )
    {
      if( !m )
        continue;
      if( m->source_type() == SpecUtils::SourceType::Background )
        problem.background = m;
      else if( !problem.foreground )
        problem.foreground = m;
    }
    BOOST_REQUIRE_MESSAGE( problem.foreground, "No foreground measurement in '" << spec_path << "'" );

    problem.drf = meas->detector();
    BOOST_REQUIRE_MESSAGE( problem.drf, "Test N42 has no embedded detector response." );

    const unique_ptr<RelActCalcAuto::RelActAutoGuiState> state = meas->getRelActAutoGuiState();
    BOOST_REQUIRE_MESSAGE( state, "Test N42 missing embedded RelActAuto state." );
    BOOST_REQUIRE_MESSAGE( !state->options.rel_eff_curves.empty(), "Embedded state has no rel-eff curve." );
    problem.options = state->options;

    return problem;
  }//load_uranium_problem()


  RelActCalcAuto::RelActAutoSolution solve_problem( const UraniumProblem &problem,
                                                    const RelActCalcAuto::SolveProgressFcn &progress_fcn )
  {
    RelActCalcAuto::RelActAutoSolution sol;
    BOOST_REQUIRE_NO_THROW( sol = RelActCalcAuto::solve( problem.options, problem.foreground, problem.background,
                                    problem.drf, {}, PeakFitUtils::coarse_det_type( problem.foreground, nullptr ),
                                    nullptr, nullptr, progress_fcn ) );
    BOOST_REQUIRE_MESSAGE( RelActCalcAuto::RelActAutoSolution::is_usable_status( sol.m_status ),
                           "Solve failed: status=" << static_cast<int>(sol.m_status)
                           << ", error='" << sol.m_error_message << "'" );
    return sol;
  }//solve_problem(...)


  /** A snapshot, and the progress report it first came with. */
  struct SnapshotRecord
  {
    shared_ptr<const RelActCalcAuto::ProvisionalSolution> snapshot;
    RelActCalcAuto::SolveProgress::Phase phase = RelActCalcAuto::SolveProgress::Phase::InitialFit;
    size_t phase_index = 0;
    std::optional<RelActCalcAuto::SolveProgress::Step> step;
    /** The lowest chi2 the step had reached when the snapshot was first reported. */
    double reported_chi2 = std::numeric_limits<double>::quiet_NaN();
  };
}//namespace


BOOST_AUTO_TEST_CASE( ProvisionalSnapshots )
{
  using Phase = RelActCalcAuto::SolveProgress::Phase;
  using Step = RelActCalcAuto::SolveProgress::Step;

  const UraniumProblem problem = load_uranium_problem();

  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
  const SandiaDecay::Nuclide * const u235 = db->nuclide( "U235" );
  BOOST_REQUIRE( u235 );

  vector<SnapshotRecord> snapshots;
  const RelActCalcAuto::SolveProgressFcn progress_fcn = [&snapshots]( const RelActCalcAuto::SolveProgress &progress ){
    if( progress.provisional && (snapshots.empty() || (snapshots.back().snapshot != progress.provisional)) )
      snapshots.push_back( { progress.provisional, progress.phase, progress.phase_index, progress.step, progress.chi2 } );

    // Snapshots are made at most once a second, so slow down the steps they come from - which does not
    //  change the fit - until there are a few, however fast this machine solves the problem.
    if( (snapshots.size() < 3) && progress.step.has_value()
       && ((*progress.step == Step::PreFit) || (*progress.step == Step::MainFit)) )
      std::this_thread::sleep_for( std::chrono::milliseconds(25) );
  };

  const RelActCalcAuto::RelActAutoSolution with_progress = solve_problem( problem, progress_fcn );
  const RelActCalcAuto::RelActAutoSolution without_progress = solve_problem( problem, nullptr );

  BOOST_REQUIRE_MESSAGE( !snapshots.empty(), "No in-progress snapshots were made" );
  BOOST_TEST_MESSAGE( "Made " << snapshots.size() << " in-progress snapshots" );

  const size_t num_curves = problem.options.rel_eff_curves.size();
  for( size_t snap_index = 0; snap_index < snapshots.size(); ++snap_index )
  {
    const SnapshotRecord &record = snapshots[snap_index];
    const RelActCalcAuto::ProvisionalSolution &snap = *record.snapshot;

    // Only ever from the fit of the primary problem (and an alternate start that replaces it)
    BOOST_CHECK( (record.phase == Phase::InitialFit) || (record.phase == Phase::RoiRefinement) );
    BOOST_REQUIRE( record.step.has_value() );
    BOOST_CHECK( (*record.step == Step::PreFit) || (*record.step == Step::MainFit)
                 || (*record.step == Step::AlternateStarts) );

    BOOST_TEST_MESSAGE( "Snapshot " << snap_index << ": phase " << static_cast<int>(record.phase)
                        << "." << record.phase_index << ", step " << static_cast<int>(*record.step)
                        << ", chi2=" << snap.chi2 << " (reported " << record.reported_chi2 << ")" );
    BOOST_CHECK( std::isfinite( snap.chi2 ) && (snap.chi2 >= 0.0) );
    BOOST_CHECK( snap.dof > 0 );

    // The snapshot's chi2 is evaluated at its own point, so this checks it is of the best point the fit had
    //  reached, rather than e.g. of where the Ceres solve started.  (The snapshot made when the fit finishes
    //  can be a little above the lowest chi2 reported: the bound polish only keeps a round that gains more
    //  than `ActiveSet::PolishSettings::min_absolute_gain`, which is 0.01.)
    if( (*record.step == Step::PreFit) || (*record.step == Step::MainFit) )
      BOOST_CHECK_MESSAGE( fabs(snap.chi2 - record.reported_chi2) <= 0.01 + 1.0E-6*record.reported_chi2,
                           "Snapshot " << snap_index << " has chi2=" << snap.chi2
                           << ", but the fit reported chi2=" << record.reported_chi2 );

    // A step's fit only ever improves
    if( snap_index > 0 )
    {
      const SnapshotRecord &prev = snapshots[snap_index - 1];
      if( (prev.phase == record.phase) && (prev.phase_index == record.phase_index) && (prev.step == record.step) )
        BOOST_CHECK_MESSAGE( snap.chi2 <= prev.snapshot->chi2*(1.0 + 1.0E-9),
                             "Snapshot " << snap_index << " chi2 rose from " << prev.snapshot->chi2
                             << " to " << snap.chi2 );
    }

    BOOST_CHECK_MESSAGE( !snap.fit_peaks.empty(), "Snapshot " << snap_index << " has no peaks" );
    BOOST_CHECK( std::is_sorted( begin(snap.fit_peaks), end(snap.fit_peaks), &PeakDef::lessThanByMean ) );
    for( const PeakDef &peak : snap.fit_peaks )
      BOOST_CHECK( std::isfinite( peak.mean() ) && std::isfinite( peak.amplitude() ) && (peak.sigma() > 0.0) );

    // The peaks for showing on the foreground, when the fit is to background-subtracted data
    BOOST_CHECK_EQUAL( snap.fit_peaks_without_back_sub.size(),
                       (problem.background ? snap.fit_peaks.size() : size_t(0)) );

    BOOST_REQUIRE_EQUAL( snap.curves.size(), num_curves );
    for( size_t curve_index = 0; curve_index < num_curves; ++curve_index )
    {
      const RelActCalcAuto::ProvisionalSolution::Curve &curve = snap.curves[curve_index];
      BOOST_CHECK_MESSAGE( !curve.rel_eff_js_fcn.empty(),
                           "Snapshot " << snap_index << " curve " << curve_index << " has no rel. eff. function" );
      BOOST_CHECK_EQUAL( curve.rel_activities.size(), problem.options.rel_eff_curves[curve_index].nuclides.size() );
      for( const RelActCalcAuto::NuclideRelAct &rel_act : curve.rel_activities )
        BOOST_CHECK( std::isfinite( rel_act.rel_activity ) && std::isfinite( rel_act.age ) );

      const auto u235_frac = std::find_if( begin(curve.mass_fractions), end(curve.mass_fractions),
                       []( const pair<const SandiaDecay::Nuclide *,double> &v ){ return v.first->symbol == "U235"; } );
      BOOST_REQUIRE_MESSAGE( u235_frac != end(curve.mass_fractions),
                             "Snapshot " << snap_index << " has no U235 mass fraction" );
      BOOST_CHECK_MESSAGE( (u235_frac->second >= 0.0) && (u235_frac->second <= 1.0),
                           "Snapshot " << snap_index << " U235 mass fraction " << u235_frac->second );
    }//for( loop over curves )
  }//for( loop over snapshots )

  // Making snapshots (and asking for Ceres to keep the best point in the parameters every iteration) must
  //  not change the answer at all.
  BOOST_CHECK( with_progress.m_status == without_progress.m_status );
  BOOST_CHECK_EQUAL( with_progress.m_chi2, without_progress.m_chi2 );
  BOOST_CHECK_EQUAL( with_progress.m_num_function_eval_total, without_progress.m_num_function_eval_total );
  BOOST_CHECK_EQUAL_COLLECTIONS( begin(with_progress.m_warnings), end(with_progress.m_warnings),
                                 begin(without_progress.m_warnings), end(without_progress.m_warnings) );
  BOOST_CHECK_EQUAL_COLLECTIONS( begin(with_progress.m_final_parameters), end(with_progress.m_final_parameters),
                                 begin(without_progress.m_final_parameters), end(without_progress.m_final_parameters) );

  BOOST_REQUIRE_EQUAL( with_progress.m_rel_activities.size(), without_progress.m_rel_activities.size() );
  for( size_t curve_index = 0; curve_index < with_progress.m_rel_activities.size(); ++curve_index )
  {
    const vector<RelActCalcAuto::NuclideRelAct> &lhs = with_progress.m_rel_activities[curve_index];
    const vector<RelActCalcAuto::NuclideRelAct> &rhs = without_progress.m_rel_activities[curve_index];
    BOOST_REQUIRE_EQUAL( lhs.size(), rhs.size() );
    for( size_t i = 0; i < lhs.size(); ++i )
    {
      BOOST_CHECK_EQUAL( lhs[i].rel_activity, rhs[i].rel_activity );
      BOOST_CHECK_EQUAL( lhs[i].age, rhs[i].age );
    }
  }//for( loop over curves )

  BOOST_CHECK_EQUAL( with_progress.mass_enrichment_fraction( u235, 0 ).first,
                     without_progress.mass_enrichment_fraction( u235, 0 ).first );
}//BOOST_AUTO_TEST_CASE( ProvisionalSnapshots )


// A cancel that lands after the fit converged - e.g., the GUI superseding a calculation while it simplifies
//  the model or computes uncertainties - must come back as cancelled: from then on the cost function returns
//  zeros, so a covariance computed from it is garbage (which tripped an assert in `eval_eqn_uncertainty`).
BOOST_AUTO_TEST_CASE( CancelAfterFitConverged )
{
  using Phase = RelActCalcAuto::SolveProgress::Phase;
  using Step = RelActCalcAuto::SolveProgress::Step;

  const UraniumProblem problem = load_uranium_problem();

  struct CancelPoint
  {
    std::optional<Phase> phase;  //any phase, if not set
    Step step;
    bool auto_simplify;          //cancelling during auto-simplify keeps the converged fit
    bool must_reach;
  };

  const vector<CancelPoint> cancel_points{
    { std::nullopt, Step::ModelSimplification, true, true },
    { std::nullopt, Step::Uncertainties, false, true },
    { Phase::RoiRefinement, Step::Uncertainties, false, false }  //only if this problem re-sizes its ROIs
  };

  for( const CancelPoint &point : cancel_points )
  {
    const string desc = "cancel at step " + std::to_string( static_cast<int>(point.step) )
               + (point.phase ? (" of phase " + std::to_string( static_cast<int>(*point.phase) )) : string());

    const shared_ptr<std::atomic_bool> cancel = make_shared<std::atomic_bool>( false );
    bool reached = false;
    const RelActCalcAuto::SolveProgressFcn progress_fcn
                                        = [&reached, &cancel, &point]( const RelActCalcAuto::SolveProgress &progress ){
      if( progress.step.has_value() && (*progress.step == point.step)
         && (!point.phase || (progress.phase == *point.phase)) )
      {
        reached = true;
        cancel->store( true );
      }
    };

    RelActCalcAuto::Options options = problem.options;
    if( point.auto_simplify )
      options.auto_simplify_model = true;

    RelActCalcAuto::RelActAutoSolution sol;
    BOOST_REQUIRE_NO_THROW( sol = RelActCalcAuto::solve( options, problem.foreground, problem.background,
                                       problem.drf, {}, PeakFitUtils::coarse_det_type( problem.foreground, nullptr ),
                                       cancel, nullptr, progress_fcn ) );

    if( !reached )
    {
      BOOST_REQUIRE_MESSAGE( !point.must_reach, "Never reached the " << desc );
      BOOST_TEST_MESSAGE( "Not reached for this problem: " << desc );
      continue;
    }

    BOOST_CHECK_MESSAGE( sol.m_status == RelActCalcAuto::RelActAutoSolution::Status::UserCanceled,
                         desc << " gave status " << static_cast<int>(sol.m_status)
                         << " ('" << sol.m_error_message << "')" );
    BOOST_CHECK_MESSAGE( sol.m_covariance.empty() && sol.m_rel_eff_covariance.empty(),
                         desc << " left a covariance computed after the cancel." );
    BOOST_CHECK_MESSAGE( sol.m_bound_limit_messages.empty(), desc << " gave parameter-limit messages." );
  }//for( const CancelPoint &point : cancel_points )
}//BOOST_AUTO_TEST_CASE( CancelAfterFitConverged )
