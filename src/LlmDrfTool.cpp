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
#include <cmath>
#include <deque>
#include <mutex>
#include <regex>
#include <atomic>
#include <chrono>
#include <cstdio>
#include <limits>
#include <memory>
#include <string>
#include <vector>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <sstream>
#include <utility>
#include <variant>
#include <iostream>
#include <optional>
#include <algorithm>
#include <stdexcept>
#include <functional>

#include <boost/asio/steady_timer.hpp>
#include <boost/system/error_code.hpp>

#include "external_libs/SpecUtils/3rdparty/rapidxml/rapidxml.hpp"
#include "external_libs/SpecUtils/3rdparty/rapidxml/rapidxml_print.hpp"

#include <Wt/WColor.h>
#include <Wt/WObject.h>
#include <Wt/WServer.h>
#include <Wt/WIOService.h>
#include <Wt/WApplication.h>
#include <Wt/WPaintDevice.h>

#include "SpecUtils/DateTime.h"
#include "SpecUtils/SpecFile.h"
#include "SpecUtils/Filesystem.h"
#include "SpecUtils/StringAlgo.h"

#include "SandiaDecay/SandiaDecay.h"

// CeeLo (external_libs/CeeLo/src)
#include "io/DetectorResponse.h"
#include "io/ResponseGenerator.h"

#include "InterSpec/MakeDrf.h"
#include "InterSpec/PeakDef.h"
#include "InterSpec/SpecMeas.h"
#include "InterSpec/DrfImport.h"
#include "InterSpec/InterSpec.h"
#include "InterSpec/PeakModel.h"
#include "InterSpec/CeeLoUtils.h"
#include "InterSpec/LlmDrfTool.h"
#include "InterSpec/MakeDrfCalc.h"
#include "InterSpec/MakeDrfChart.h"
#include "InterSpec/PeakFitUtils.h"
#include "InterSpec/AnalystChecks.h"
#include "InterSpec/PeakFitDetPrefs.h"
#include "InterSpec/PhysicalUnits.h"
#include "InterSpec/LlmToolRegistry.h"
#include "InterSpec/MakeDrfWorkspace.h"
#include "InterSpec/SpectrumChartImage.h"
#include "InterSpec/DecayDataBaseServer.h"
#include "InterSpec/DetectorPeakResponse.h"
#include "InterSpec/DetectorGeometryState.h"
#include "InterSpec/DetectorGeometryDiagram.h"

using namespace std;
using json = nlohmann::json;

namespace
{
  using Workspace = MakeDrfWorkspace;

  /** What the worker thread of a Monte Carlo run tells its session of how far along it is. */
  struct McProgress
  {
    std::atomic<int> nodesDone{ 0 }, nodesTotal{ 0 }, stage{ 0 };

    /** When the session was last told, in milliseconds of the steady clock. */
    std::atomic<long long> lastPostMs{ 0 };
  };//struct McProgress


  /** A tool call waiting on the Monte Carlo run. */
  struct McWaiter
  {
    int id = 0;
    LlmTools::SharedTool::AsyncCallback callback;
    LlmTools::SharedTool::AsyncProgressFn progress;  //may be empty

    /** Ends the wait when the time the call asked for has passed.  Its own timer, cancelled when
     the call is answered sooner, rather than `WServer::schedule()`: Wt's IO service does not
     finish stopping until every pending timer has fired. */
    shared_ptr<boost::asio::steady_timer> timer;
  };//struct McWaiter


  /** Ids of Monte Carlo runs, and of the calls waiting on them.  Of the process, not of a session:
   what the worker of a session that has since been cleared posts back then finds no run of its id
   in the session's new workspace. */
  int next_mc_id()
  {
    static std::atomic<int> s_next_id{ 1 };
    return s_next_id++;
  }//next_mc_id()


  /** How many Monte Carlo runs the tool has going in the process: each one uses every core, and a
   server thread, until it ends. */
  std::atomic<int> &mc_runs_in_progress()
  {
    static std::atomic<int> s_num_runs{ 0 };
    return s_num_runs;
  }//mc_runs_in_progress()

  const int sm_max_mc_runs = 1;


  /** The Monte Carlo response generation of a session's workspace: one run at a time. */
  struct McRun
  {
    /** Of the run in progress, or the last one; see #next_mc_id. */
    int id = 0;
    bool running = false;

    /** The workspace, and the geometry, the run is for: its result is for no other. */
    std::uint64_t epoch = 0;
    string geometryKey;

    /** How the response is being made, in words. */
    string madeWith;

    shared_ptr<std::atomic<bool>> cancel;
    shared_ptr<McProgress> progress;
    std::chrono::steady_clock::time_point started;

    vector<McWaiter> waiters;

    /** What the last run gave, and whether a call was given it.  Kept after it was: the call that
     was waiting may have been given up on by its client, so a later call is told of it again. */
    json lastResult;
    bool lastResultGiven = false;

    /** Why the run was stopped, if not because a call asked. */
    string stopReason;
  };//struct McRun


  /** Holds a session's workspace as a child of its InterSpec, so it goes when that does. */
  class WorkspaceHolder : public Wt::WObject
  {
  public:
    explicit WorkspaceHolder( const InterSpec * const owner );
    virtual ~WorkspaceHolder() override;

    MakeDrfWorkspace m_workspace;
    McRun m_mcRun;

    /** Set while a peak shape fit (drf_fit_peak_shape) is being made, to stop it; and the call it
     is owed an answer to. */
    shared_ptr<std::atomic<bool>> m_peakShapeCancel;
    shared_ptr<LlmTools::SharedTool::AsyncCallback> m_peakShapeAnswer;

    /** The peak fit preferences the tools have given spectrum files, for the detector's peak
     shape: those are replaced when that shape changes; a file's own are not. */
    vector<std::weak_ptr<const PeakFitDetPrefs>> m_shapePrefsGiven;

    const InterSpec * const m_owner;
  };//class WorkspaceHolder

  /** Each session's holder; only looked up from that session, but sessions come and go on any
   thread.  Never destroyed, so a session that ends as the program does still finds it. */
  struct Holders
  {
    std::mutex mutex;
    std::map<const InterSpec *,WorkspaceHolder *> holders;
  };//struct Holders

  Holders &session_holders()
  {
    static Holders * const s_holders = new Holders();
    return *s_holders;
  }//session_holders()


  WorkspaceHolder::WorkspaceHolder( const InterSpec * const owner )
    : Wt::WObject(),
      m_workspace(),
      m_mcRun(),
      m_owner( owner )
  {
  }

  WorkspaceHolder::~WorkspaceHolder()
  {
    // A Monte Carlo run of a session that is gone has no one to give its result to
    if( m_mcRun.cancel )
      m_mcRun.cancel->store( true );
    if( m_peakShapeCancel )
      m_peakShapeCancel->store( true );

    // The calls waiting on them are each owed an answer.  Given from a server thread, not from
    //  here: this may be within the teardown of what the callbacks report to.
    try
    {
      if( m_peakShapeAnswer && (*m_peakShapeAnswer) )
      {
        const LlmTools::SharedTool::AsyncCallback callback = std::move( *m_peakShapeAnswer );
        m_peakShapeAnswer.reset();

        const std::function<void()> answer = [callback](){
          callback( string( "The session's DRF workspace was cleared (its session was cleared or ended)"
                            " while the peak shape was being fit." ) );
        };

        Wt::WServer * const server = Wt::WServer::instance();
        if( server )
          boost::asio::post( server->ioService(), answer );
        else
          answer();
      }//if( a peak shape fit is owed an answer )

      vector<LlmTools::SharedTool::AsyncCallback> callbacks;
      for( McWaiter &waiter : m_mcRun.waiters )
      {
        if( waiter.callback )
          callbacks.push_back( std::move(waiter.callback) );

        try
        {
          if( waiter.timer )
            waiter.timer->cancel();
        }catch( std::exception & )
        {
          // (its handler finds no holder of this session's, and does nothing)
        }
      }//for( loop over the calls waiting )
      m_mcRun.waiters.clear();

      if( !callbacks.empty() )
      {
        const std::function<void()> answer = [callbacks](){
          for( const LlmTools::SharedTool::AsyncCallback &callback : callbacks )
            callback( string( "The session's DRF workspace was cleared (its session was cleared or ended)"
                              " while this call waited; the Monte Carlo run was stopped." ) );
        };

        Wt::WServer * const server = Wt::WServer::instance();
        if( server )
          boost::asio::post( server->ioService(), answer );
        else
          answer();
      }//if( calls are waiting )
    }catch( std::exception &e )
    {
      cerr << "~WorkspaceHolder: could not answer the calls waiting on the workspace: " << e.what() << endl;
    }

    Holders &all = session_holders();
    const std::lock_guard<std::mutex> lock( all.mutex );
    const std::map<const InterSpec *,WorkspaceHolder *>::iterator pos = all.holders.find( m_owner );
    if( (pos != end(all.holders)) && (pos->second == this) )
      all.holders.erase( pos );
  }


  /** `obj[key]` if it is there, and not null; else nullptr. */
  const json *find( const json &obj, const char * const key )
  {
    if( !obj.is_object() )
      return nullptr;

    const json::const_iterator pos = obj.find( key );
    if( (pos == obj.end()) || pos->is_null() )
      return nullptr;

    return &(*pos);
  }//find(...)


  bool has( const json &obj, const char * const key )
  {
    return find( obj, key ) != nullptr;
  }


  /** A string parameter; empty if it is not there.  A number is taken as its text. */
  string string_param( const json &obj, const char * const key )
  {
    const json * const val = find( obj, key );
    if( !val )
      return "";

    if( val->is_string() )
      return SpecUtils::trim_copy( val->get<string>() );

    if( val->is_number() )
      return val->dump();

    throw runtime_error( "'" + string(key) + "' must be a string." );
  }//string_param(...)


  /** A number parameter - a number, or a string holding just a number. */
  optional<double> number_param( const json &obj, const char * const key )
  {
    const json * const val = find( obj, key );
    if( !val )
      return nullopt;

    if( val->is_number() )
      return val->get<double>();

    if( val->is_string() )
    {
      if( const optional<double> answer = LlmTools::number_from_text( val->get<string>() ) )
        return answer;
    }

    throw runtime_error( "'" + string(key) + "' must be a number (received " + val->dump() + ")." );
  }//number_param(...)


  optional<bool> bool_param( const json &obj, const char * const key )
  {
    if( !LlmTools::is_given( obj, key ) )
      return nullopt;

    return LlmTools::parse_boolean( obj[key], key );
  }//bool_param(...)


  /** A length for a DetectorGeometryState, as its text; empty if it is not there.  `name` names it in the error if it is not a length with
   units, as they must be here, while the state takes a number to be in cm. */
  string length_param( const json &obj, const char * const key, const string &name )
  {
    const string text = string_param( obj, key );
    if( text.empty() )
      return text;

    const double length = LlmTools::parse_length( text, name );
    return (length == 0.0) ? string("0 cm") : text;  //zero may be without units
  }//length_param(...)


  /** A number for a result: `nsig` significant figures, null if not finite. */
  json num( const double value, const int nsig = 5 )
  {
    if( !std::isfinite( value ) )
      return json();
    return LlmTools::round_to_sig_figs( value, nsig );
  }


  /** A distance given as text with units; `what` names it in the error. */
  double parse_distance( const string &text, const string &what, const bool allow_zero )
  {
    const double value = LlmTools::parse_length( text, what );
    if( !allow_zero && (value <= 0.0) )
      throw runtime_error( "The " + what + " '" + text + "' must be greater than zero." );

    return value;
  }//parse_distance(...)


  string length_text( const double length )
  {
    if( length == 0.0 )
      return "0 cm";
    return PhysicalUnits::printToBestLengthUnitsCompact( length, 6 );
  }


  /** An activity in becquerel-based units, with no more digits than it has. */
  string activity_text( const double activity )
  {
    const double bq = activity / PhysicalUnits::bq;
    const char *unit = "Bq";
    double scale = 1.0;
    if( fabs(bq) >= 1.0E9 )
    {
      unit = "GBq";
      scale = 1.0E9;
    }else if( fabs(bq) >= 1.0E6 )
    {
      unit = "MBq";
      scale = 1.0E6;
    }else if( fabs(bq) >= 1.0E3 )
    {
      unit = "kBq";
      scale = 1.0E3;
    }

    return SpecUtils::printCompact( bq / scale, 6 ) + " " + unit;
  }//activity_text(...)


  /** Equation coefficients for a result: enough digits to give the same curve back. */
  json coefficients_json( const vector<float> &coefs, const int nsig )
  {
    json answer = json::array();
    for( const float c : coefs )
      answer.push_back( num( c, nsig ) );
    return answer;
  }//coefficients_json(...)


  /** A date, or date and time, in ISO 8601 form - nothing else, so a day and month can not be
   swapped.  `has_time` gets whether there was a time of day. */
  SpecUtils::time_point_t parse_iso_date( const string &text, const string &what, bool &has_time )
  {
    static const std::regex date_regex( R"(^\d{4}-\d{2}-\d{2}$)" );
    // The time of day is range checked here, as time_from_string() gives midnight for a bad one.
    static const std::regex date_time_regex( R"(^\d{4}-\d{2}-\d{2}[T ]([01]\d|2[0-3]):[0-5]\d(:[0-5]\d(\.\d+)?)?Z?$)" );

    const bool is_date = std::regex_match( text, date_regex );
    const bool is_date_time = !is_date && std::regex_match( text, date_time_regex );
    if( !is_date && !is_date_time )
      throw runtime_error( "The " + what + " '" + text + "' must be an ISO date, YYYY-MM-DD"
                           " (or with a time, YYYY-MM-DDTHH:MM:SS, from 00:00:00 to 23:59:59)." );

    const SpecUtils::time_point_t when = SpecUtils::time_from_string( text );
    if( SpecUtils::is_special( when ) )
      throw runtime_error( "The " + what + " '" + text + "' is not a valid date." );

    has_time = is_date_time;
    return when;
  }//parse_iso_date(...)


  string date_text( const SpecUtils::time_point_t &when, const bool with_time )
  {
    if( SpecUtils::is_special( when ) )
      return "";

    string text = SpecUtils::to_extended_iso_string( when );
    if( !with_time && (text.size() > 10) )
      text = text.substr( 0, 10 );
    else if( text.size() > 19 )
      text = text.substr( 0, 19 );  //no fractions of a second

    return text;
  }//date_text(...)


  const char *status_name( const MakeDrfCalc::PeakPoint::Status status )
  {
    switch( status )
    {
      case MakeDrfCalc::PeakPoint::Status::Used:                return "used";
      case MakeDrfCalc::PeakPoint::Status::NoUserBranchRatio:   return "no_user_branch_ratio";
      case MakeDrfCalc::PeakPoint::Status::NeedsUnusableSource: return "needs_unusable_source";
      case MakeDrfCalc::PeakPoint::Status::NoSourceGammas:      return "no_source_gammas";
      case MakeDrfCalc::PeakPoint::Status::NoNetArea:           return "no_net_area";
    }//switch( status )

    assert( 0 );
    return "";
  }//status_name(...)


  const char *problem_name( const ceelo::GeometryProblem problem )
  {
    switch( problem )
    {
      case ceelo::GeometryProblem::DimensionsMissing:     return "dimensions_missing";
      case ceelo::GeometryProblem::CrystalMaterialMissing: return "crystal_material_missing";
      case ceelo::GeometryProblem::DeadLayerNotFinite:    return "dead_layer_not_finite";
      case ceelo::GeometryProblem::DeadLayerTooThick:     return "dead_layer_too_thick";
      case ceelo::GeometryProblem::BulletOnNonCylinder:   return "front_edge_radius_on_non_cylinder";
      case ceelo::GeometryProblem::BulletNotFinite:       return "front_edge_radius_not_finite";
      case ceelo::GeometryProblem::BulletTooWide:         return "front_edge_radius_too_wide";
      case ceelo::GeometryProblem::BulletTooLong:         return "front_edge_radius_too_long";
      case ceelo::GeometryProblem::BulletNoDeadLayerRoom: return "front_edge_radius_no_dead_layer_room";
      case ceelo::GeometryProblem::BoreOnNonCylinder:     return "bore_on_non_cylinder";
      case ceelo::GeometryProblem::BoreNotFinite:         return "bore_not_finite";
      case ceelo::GeometryProblem::BoreTooWide:           return "bore_too_wide";
      case ceelo::GeometryProblem::BoreTooDeep:           return "bore_too_deep";
      case ceelo::GeometryProblem::BoreTipTooBlunt:       return "bore_tip_too_blunt";
      case ceelo::GeometryProblem::BoreOutsideFillet:     return "bore_outside_front_edge_radius";
      case ceelo::GeometryProblem::BoreInsideDeadLayer:   return "bore_inside_dead_layer";
      case ceelo::GeometryProblem::LayerInvalid:          return "layer_invalid";
      case ceelo::GeometryProblem::AperturePlateInvalid:  return "aperture_plate_invalid";
      case ceelo::GeometryProblem::MaterialInvalid:       return "material_invalid";
    }//switch( problem )

    assert( 0 );
    return "geometry_problem";
  }//problem_name(...)


  /** The name the geometry tool's input has for an input of the geometry state. */
  string field_name( const DetectorGeometryCalc::Field field, const int layer, const bool box )
  {
    using DetectorGeometryCalc::Field;
    const string layer_prefix = "layers[" + std::to_string( std::max(layer, 0) ) + "].";

    switch( field )
    {
      case Field::None:                return "";
      case Field::Shape:               return "shape";
      case Field::CrystalMaterial:     return "crystal_material";
      case Field::Dim1:                return box ? "width" : "diameter";
      case Field::Dim2:                return box ? "height" : "length";
      case Field::Dim3:                return "length";
      case Field::BulletRadius:        return "front_edge_radius";
      case Field::BoreDiameter:        return "bore.diameter";
      case Field::BoreDepth:           return "bore.depth";
      case Field::DeadFront:           return "dead_layer.front";
      case Field::DeadSide:            return "dead_layer.side";
      case Field::DeadBack:            return "dead_layer.back";
      case Field::LayerMaterial:       return layer_prefix + "material";
      case Field::LayerFront:          return layer_prefix + "front";
      case Field::LayerSide:           return layer_prefix + "side";
      case Field::LayerBack:           return layer_prefix + "back";
      case Field::CollimatorMaterial:  return "collimator.material";
      case Field::CollimatorThickness: return "collimator.thickness";
      case Field::CollimatorExtension: return "collimator.extension";
    }//switch( field )

    return "";
  }//field_name(...)


  const char *fwhm_form_name( const DetectorPeakResponse::ResolutionFnctForm form )
  {
    switch( form )
    {
      case DetectorPeakResponse::kGadrasResolutionFcn:    return "gadras";
      case DetectorPeakResponse::kSqrtPolynomial:         return "sqrt_polynomial";
      case DetectorPeakResponse::kSqrtEnergyPlusInverse:  return "sqrt_energy_plus_inverse";
      case DetectorPeakResponse::kConstantPlusSqrtEnergy: return "constant_plus_sqrt_energy";
      case DetectorPeakResponse::kNumResolutionFnctForm:  break;
    }//switch( form )

    return "none";
  }//fwhm_form_name(...)


  DetectorPeakResponse::ResolutionFnctForm fwhm_form_from_name( const string &name )
  {
    for( const DetectorPeakResponse::ResolutionFnctForm form : { DetectorPeakResponse::kGadrasResolutionFcn,
           DetectorPeakResponse::kSqrtPolynomial, DetectorPeakResponse::kSqrtEnergyPlusInverse,
           DetectorPeakResponse::kConstantPlusSqrtEnergy } )
    {
      if( SpecUtils::iequals_ascii( name, fwhm_form_name(form) ) )
        return form;
    }

    throw runtime_error( "Unknown fwhm_form '" + name + "': use gadras, sqrt_polynomial,"
                         " sqrt_energy_plus_inverse, or constant_plus_sqrt_energy." );
  }//fwhm_form_from_name(...)


  /** The session's workspace; throws if there is nothing in it yet. */
  Workspace &existing_workspace( InterSpec * const interspec )
  {
    Workspace * const ws = LlmTools::DrfTool::workspace( interspec, false );
    if( !ws )
      throw runtime_error( "The DRF workspace is empty: describe the detector with"
                           " drf_set_detector_geometry, and add calibration spectra with drf_add_foreground." );
    return *ws;
  }//existing_workspace(...)


  // ---------------------------------------------------------------------------------------------
  //  Sources
  // ---------------------------------------------------------------------------------------------

  /** The fields of a source description, after `first` (which says what the source is, or is of). */
  vector<const char *> source_fields( const vector<const char *> &first )
  {
    vector<const char *> answer = first;
    for( const char * const name : { "activity", "activity_uncertainty", "coverage_factor", "reference_date",
                                     "age_at_reference", "distance", "distance_uncertainty", "shielding", "note" } )
      answer.push_back( name );
    return answer;
  }//source_fields(...)


  /** Reads the fields of a source description that `obj` has into `spec`, leaving what it does not
   have as `spec` has it; with `nuclide_required`, it must name the nuclide.  A field given as an
   empty string takes what was given for it away. */
  void read_source_fields( const json &obj, Workspace::SourceSpec &spec, const bool nuclide_required )
  {
    if( !obj.is_object() )
      throw runtime_error( "Each source must be an object." );

    const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
    if( !db )
      throw runtime_error( "The nuclide database is not available." );

    const string nuc_name = string_param( obj, "nuclide" );
    if( !nuc_name.empty() )
    {
      const SandiaDecay::Nuclide * const nuc = db->nuclide( nuc_name );
      if( !nuc )
        throw runtime_error( "'" + nuc_name + "' is not a nuclide." );
      spec.nuclide = nuc;
    }else if( nuclide_required )
    {
      throw runtime_error( "Each source needs its 'nuclide'." );
    }

    const string who = spec.nuclide ? spec.nuclide->symbol : string("source");

    const string activity = string_param( obj, "activity" );
    if( !activity.empty() )
    {
      try
      {
        spec.activity = PhysicalUnits::stringToActivity( PhysicalUnits::removeThousandsCommas( activity ) );
      }catch( std::exception & )
      {
        throw runtime_error( "The " + who + " activity '" + activity + "' is not an activity: give a"
                             " number with units, e.g. \"370.3 kBq\" or \"10.2 uCi\"." );
      }
      if( !(spec.activity > 0.0) )
        throw runtime_error( "The " + who + " activity must be greater than zero." );
    }//if( !activity.empty() )

    // The uncertainty, kept as it was stated: a percentage of the activity, or an activity
    const bool had_uncert = (spec.activityUncert > 0.0);
    const string uncert = string_param( obj, "activity_uncertainty" );
    if( !uncert.empty() )
    {
      const size_t percent_pos = uncert.find( '%' );
      if( percent_pos != string::npos )
      {
        const optional<double> percent = LlmTools::plain_number( SpecUtils::trim_copy( uncert.substr( 0, percent_pos ) ) );
        if( !percent || (*percent < 0.0) )
          throw runtime_error( "The " + who + " activity_uncertainty '" + uncert + "' is not a percentage." );
        spec.activityUncert = 0.01 * (*percent);
        spec.activityUncertIsFraction = true;
      }else
      {
        try
        {
          spec.activityUncert = PhysicalUnits::stringToActivity( PhysicalUnits::removeThousandsCommas( uncert ) );
        }catch( std::exception & )
        {
          throw runtime_error( "The " + who + " activity_uncertainty '" + uncert + "' must be a percentage"
                               " (\"0.6 %\") or an activity (\"2.2 kBq\")." );
        }
        spec.activityUncertIsFraction = false;
      }//if( a percentage ) / else

      if( spec.activityUncert < 0.0 )
        throw runtime_error( "The " + who + " activity_uncertainty must not be negative." );
    }else if( has( obj, "activity_uncertainty" ) )
    {
      // Given, but empty: no uncertainty is stated
      spec.activityUncert = 0.0;
      spec.activityUncertIsFraction = false;
      spec.coverageFactor = 1.0;
    }//if( an uncertainty ) / else if( it is taken away )

    if( const optional<double> k = number_param( obj, "coverage_factor" ) )
    {
      if( !(*k >= 1.0) || (*k > 5.0) )
        throw runtime_error( "The " + who + " coverage_factor must be from 1 to 5 (1 for one standard"
                             " deviation, 2 for the usual ~95% expanded uncertainty)." );
      if( !(spec.activityUncert > 0.0) )
        throw runtime_error( "The " + who + " coverage_factor was given with no activity_uncertainty for it"
                             " to be of." );
      spec.coverageFactor = *k;
    }else if( !uncert.empty() && (spec.activityUncert > 0.0) && !had_uncert )
    {
      throw runtime_error( "The " + who + " activity_uncertainty needs its 'coverage_factor' - the k"
                           " the certificate states it at: 1 for one standard deviation, 2 for the usual"
                           " ~95% expanded uncertainty.  If the certificate does not say, ask the user." );
    }

    if( has( obj, "reference_date" ) )
    {
      const string date = string_param( obj, "reference_date" );
      if( SpecUtils::iequals_ascii( date, "measurement" ) )
      {
        spec.referenceTime.reset();
        spec.referenceHasTimeOfDay = false;
      }else if( date.empty() )
      {
        throw runtime_error( "The " + who + " reference_date must be an ISO date (YYYY-MM-DD), or"
                             " \"measurement\" if the activity is as of the measurement." );
      }else
      {
        bool has_time = false;
        spec.referenceTime = parse_iso_date( date, who + " reference_date", has_time );
        spec.referenceHasTimeOfDay = has_time;
      }
    }//if( has( obj, "reference_date" ) )

    if( has( obj, "age_at_reference" ) )
    {
      const string age = string_param( obj, "age_at_reference" );
      if( age.empty() )
      {
        spec.ageAtReference = -1.0;
      }else
      {
        try
        {
          spec.ageAtReference = PhysicalUnits::stringToTimeDurationPossibleHalfLife( PhysicalUnits::removeThousandsCommas( age ),
                                                         spec.nuclide ? spec.nuclide->halfLife : -1.0 );
        }catch( std::exception & )
        {
          throw runtime_error( "The " + who + " age_at_reference '" + age + "' is not a time: give e.g."
                               " \"2.5 y\" or \"30 d\"." );
        }
        if( spec.ageAtReference < 0.0 )
          throw runtime_error( "The " + who + " age_at_reference must not be negative." );
      }
    }//if( has( obj, "age_at_reference" ) )

    const string distance = string_param( obj, "distance" );
    if( !distance.empty() )
      spec.distance = parse_distance( distance, who + " distance", false );

    if( has( obj, "distance_uncertainty" ) )
    {
      const string dist_uncert = string_param( obj, "distance_uncertainty" );
      spec.distanceUncert = dist_uncert.empty() ? 0.0
                              : parse_distance( dist_uncert, who + " distance_uncertainty", true );
    }

    // The shielding is one thing: given, it is as given; an empty object is none
    if( const json * const shield = find( obj, "shielding" ) )
    {
      if( !shield->is_object() )
        throw runtime_error( "The " + who + " shielding must be an object." );
      LlmTools::check_fields( *shield, { "material", "thickness", "atomic_number", "areal_density_g_cm2" },
                              "the " + who + " shielding" );

      spec.shieldMaterial.clear();
      spec.shieldThickness = spec.shieldAtomicNumber = spec.shieldArealDensity = 0.0;

      if( !shield->empty() )
      {
        const string material = string_param( *shield, "material" );
        const optional<double> an = number_param( *shield, "atomic_number" );
        const optional<double> ad = number_param( *shield, "areal_density_g_cm2" );

        if( !material.empty() )
        {
          if( an || ad )
            throw runtime_error( "The " + who + " shielding must be either a 'material' and 'thickness', or"
                                 " an 'atomic_number' and 'areal_density_g_cm2' - not both." );
          const string thickness = string_param( *shield, "thickness" );
          if( thickness.empty() )
            throw runtime_error( "The " + who + " shielding of '" + material + "' needs its 'thickness'." );
          spec.shieldMaterial = material;
          spec.shieldThickness = parse_distance( thickness, who + " shielding thickness", false );
        }else
        {
          if( !an || !ad )
            throw runtime_error( "The " + who + " shielding must be a 'material' and 'thickness', or an"
                                 " 'atomic_number' and 'areal_density_g_cm2'." );
          if( !(*an >= 1.0) || (*an > 98.0) || !(*ad >= 0.0) )
            throw runtime_error( "The " + who + " shielding atomic_number must be from 1 to 98, and its"
                                 " areal_density_g_cm2 not negative." );
          spec.shieldAtomicNumber = *an;
          spec.shieldArealDensity = (*ad) * PhysicalUnits::gram / PhysicalUnits::cm2;
        }
      }//if( !shield->empty() )
    }//if( shielding )

    if( has( obj, "note" ) )
      spec.note = string_param( obj, "note" );
  }//read_source_fields(...)


  /** Checks a source has what it takes to be used. */
  void check_source_complete( const Workspace::SourceSpec &spec )
  {
    const string who = spec.nuclide ? spec.nuclide->symbol : string("source");
    if( !spec.nuclide )
      throw runtime_error( "Each source needs its 'nuclide'." );
    if( !(spec.activity > 0.0) )
      throw runtime_error( "The " + who + " source needs its 'activity' (with units), as on its certificate."
                           "  Do not estimate one: ask the user." );
    if( !(spec.distance > 0.0) )
      throw runtime_error( "The " + who + " source needs its 'distance' from the detector face (with units)." );
  }//check_source_complete(...)


  json source_given_json( const Workspace::SourceSpec &spec )
  {
    json j = json::object();
    j["nuclide"] = spec.nuclide ? spec.nuclide->symbol : string();
    j["activity"] = activity_text( spec.activity );
    if( spec.activityUncert > 0.0 )
    {
      j["activity_uncertainty"] = spec.activityUncertIsFraction
                                    ? (SpecUtils::printCompact( 100.0*spec.activityUncert, 5 ) + " %")
                                    : activity_text( spec.activityUncert );
      j["coverage_factor"] = num( spec.coverageFactor, 3 );
    }else
    {
      j["activity_uncertainty"] = "none given";
    }

    if( spec.referenceTime )
      j["reference_date"] = date_text( *spec.referenceTime, spec.referenceHasTimeOfDay );
    else
      j["reference_date"] = "measurement (the activity is as of the measurement)";

    if( spec.ageAtReference >= 0.0 )
      j["age_at_reference"] = PhysicalUnits::printToBestTimeUnits( spec.ageAtReference, 3 );

    j["distance"] = length_text( spec.distance );
    if( spec.distanceUncert > 0.0 )
      j["distance_uncertainty"] = length_text( spec.distanceUncert );

    if( !spec.shieldMaterial.empty() )
      j["shielding"] = { {"material", spec.shieldMaterial}, {"thickness", length_text( spec.shieldThickness )} };
    else if( spec.shieldArealDensity > 0.0 )
      j["shielding"] = { {"atomic_number", num( spec.shieldAtomicNumber, 4 )},
                         {"areal_density_g_cm2", num( spec.shieldArealDensity / (PhysicalUnits::gram/PhysicalUnits::cm2), 4 )} };

    if( !spec.note.empty() )
      j["note"] = spec.note;

    return j;
  }//source_given_json(...)


  json source_json( const Workspace::SourceSpec &spec, const Workspace::EntrySource &src )
  {
    json j = json::object();
    j["given"] = source_given_json( spec );

    const MakeDrfCalc::CalSource &cs = src.atMeasurement.source;
    if( !src.error.empty() )
    {
      j["usable"] = false;
      j["error"] = src.error;
      return j;
    }

    j["usable"] = true;

    json at = json::object();
    at["activity"] = activity_text( cs.activity );
    at["activity_bq"] = num( cs.activity / PhysicalUnits::bq, 6 );
    at["activity_uncertainty_1sigma_percent"] = num( 100.0*cs.fracActivityUncert, 3 );
    if( spec.referenceTime )
    {
      at["decayed_for_days"] = num( src.atMeasurement.elapsedSeconds / 86400.0, 7 );
      at["decay_counted_in"] = src.atMeasurement.wholeDays ? "whole days (no time of day was given)"
                                                           : "elapsed time";
    }
    if( cs.nuclide && !PeakDef::ageSetNotAllowed( cs.nuclide ) )
    {
      at["age"] = PhysicalUnits::printToBestTimeUnits( cs.age, 3 );
      if( src.atMeasurement.ageAssumed )
        at["age_assumed"] = "the age was not given; a typical one was assumed - give age_at_reference"
                            " if the source's age is known";
    }
    j["at_measurement"] = std::move( at );

    return j;
  }//source_json(...)


  /** The index of `entry` in the workspace's entries; they are parallel to Computed::sources. */
  size_t entry_index( const Workspace &ws, const int entry_id )
  {
    const vector<Workspace::Entry> &entries = ws.entries();
    for( size_t i = 0; i < entries.size(); ++i )
    {
      if( entries[i].id == entry_id )
        return i;
    }

    throw runtime_error( "There is no entry " + std::to_string(entry_id) + " in the DRF workspace (see drf_list)." );
  }//entry_index(...)


  /** The entry ids of the array `ids` (parameter `key`); throws if one is not a whole number, or not
   an entry of the workspace. */
  set<int> entry_ids( const Workspace &ws, const json &ids, const string &key )
  {
    if( !ids.is_array() )
      throw runtime_error( "'" + key + "' must be an array of entry ids." );

    set<int> answer;
    for( const json &id : ids )
    {
      if( !id.is_number() || (id.get<double>() != std::round( id.get<double>() )) )
        throw runtime_error( "'" + key + "': " + id.dump() + " is not an entry id (see drf_list)." );
      const int entry_id = static_cast<int>( std::lround( id.get<double>() ) );
      entry_index( ws, entry_id );
      answer.insert( entry_id );
    }
    return answer;
  }//entry_ids(...)


  /** The id of the entry a tool call is about: its `entry`; or, with none, the only one. */
  int entry_id_param( const json &params, const Workspace &ws )
  {
    if( const optional<double> id = number_param( params, "entry" ) )
    {
      if( *id != std::round( *id ) )
        throw runtime_error( "'entry' must be an entry id (see drf_list)." );
      const int entry_id = static_cast<int>( std::lround( *id ) );
      entry_index( ws, entry_id );  //throws if there is none
      return entry_id;
    }

    if( ws.entries().size() == 1 )
      return ws.entries().front().id;

    throw runtime_error( "Give the 'entry' (its id, see drf_list)." );
  }//entry_id_param(...)


  /** What an entry is, and what its sources and peaks gave. */
  json entry_json( const Workspace &ws, const Workspace::Entry &entry,
                   const Workspace::Computed &computed, const bool with_points )
  {
    const size_t index = entry_index( ws, entry.id );
    assert( index < computed.sources.size() );
    const vector<Workspace::EntrySource> &sources = computed.sources.at( index );

    json j = json::object();
    j["entry"] = entry.id;
    j["file"] = entry.fileName;
    j["samples"] = entry.sampleNumbers;
    // What tells the spectra of a loaded characterization file apart: each is a sample of the one file
    if( entry.spectrum && !entry.spectrum->title().empty() )
      j["spectrum_title"] = entry.spectrum->title();
    j["start_time"] = SpecUtils::is_special( entry.startTime ) ? json() : json( date_text( entry.startTime, true ) );
    j["live_time_s"] = num( entry.liveTime, 7 );
    j["real_time_s"] = num( entry.realTime, 7 );

    size_t num_used = 0, num_not_used = 0;
    for( const Workspace::Point &point : computed.points )
    {
      if( point.entry != entry.id )
        continue;
      if( point.point.status == MakeDrfCalc::PeakPoint::Status::Used )
        ++num_used;
      else
        ++num_not_used;
    }
    j["efficiency_points"] = num_used;
    if( num_not_used )
      j["peaks_giving_no_efficiency"] = num_not_used;

    json srcs = json::array();
    for( size_t i = 0; i < entry.sources.size(); ++i )
      srcs.push_back( source_json( entry.sources[i], sources.at(i) ) );
    j["sources"] = std::move( srcs );

    if( with_points )
    {
      json rows = json::array();
      for( const Workspace::Point &point : computed.points )
      {
        if( point.entry != entry.id )
          continue;

        const MakeDrfCalc::PeakPoint &pt = point.point;
        const SandiaDecay::Nuclide * const nuc = entry.sources.at( point.source ).nuclide;
        const bool used = (pt.status == MakeDrfCalc::PeakPoint::Status::Used);

        json row = json::array();
        row.push_back( num( pt.energy, 6 ) );
        row.push_back( nuc ? nuc->symbol : string() );
        row.push_back( status_name( pt.status ) );
        row.push_back( num( pt.peakArea, 5 ) );
        row.push_back( num( pt.peakAreaUncert, 3 ) );
        row.push_back( num( pt.sourceRate, 5 ) );
        row.push_back( used ? num( pt.measured.efficiency, 5 ) : json() );
        row.push_back( used ? num( 100.0*pt.measured.fracStatUncert, 3 ) : json() );
        row.push_back( used ? num( 100.0*pt.measured.fracCertUncert, 3 ) : json() );
        row.push_back( (pt.bkgLiveTime > 0.0) ? num( pt.bkgArea * entry.liveTime / pt.bkgLiveTime, 4 ) : json( 0 ) );
        rows.push_back( std::move(row) );
      }//for( loop over points )

      j["peaks"] = {
        {"columns", { "energy_keV", "nuclide", "status", "net_area", "net_area_uncert",
                      "source_gammas_per_s", "absolute_efficiency", "stat_uncert_pct",
                      "source_uncert_pct", "background_counts_subtracted" }},
        {"rows", std::move(rows)}
      };
    }//if( with_points )

    // The background, and what it has at this entry's source peak energies
    const Workspace::Background * const back = (entry.backgroundId >= 0) ? ws.background( entry.backgroundId ) : nullptr;
    if( back )
    {
      json b = json::object();
      b["file"] = back->fileName;
      b["samples"] = back->sampleNumbers;
      b["live_time_s"] = num( back->liveTime, 7 );

      if( with_points )
      {
        json rows = json::array();
        for( const Workspace::BackgroundPeakFit &fit : entry.backgroundFits )
        {
          // The source peak it was fit at
          double fore_rate = 0.0;
          for( const Workspace::Point &point : computed.points )
          {
            if( (point.entry != entry.id) || (fabs(point.point.energy - fit.energy) >= 0.01) )
              continue;  //another entry's point: its peak index is into that entry's peaks

            const shared_ptr<const PeakDef> &peak = entry.peaks.at( point.peak );
            if( peak && (entry.liveTime > 0.0) )
              fore_rate = peak->peakArea() / entry.liveTime;
          }//for( loop over points )

          const double bkg_rate = (back->liveTime > 0.0) ? (fit.area / back->liveTime) : 0.0;

          json row = json::array();
          row.push_back( num( fit.energy, 6 ) );
          row.push_back( fit.nuclide );
          row.push_back( fit.peak ? num( fit.area, 4 ) : json() );
          row.push_back( fit.peak ? num( fit.areaUncert, 3 ) : json() );
          row.push_back( fit.peak ? num( fit.significance, 3 ) : json() );
          row.push_back( fit.kept );
          row.push_back( (fit.peak && (fore_rate > 0.0)) ? num( 100.0*bkg_rate/fore_rate, 3 ) : json() );
          row.push_back( fit.peak ? num( fit.meanShift, 3 ) : json() );
          row.push_back( fit.error );
          rows.push_back( std::move(row) );
        }//for( loop over the background peaks fit for this entry )

        b["peaks_fit_at_source_energies"] = {
          {"columns", { "energy_keV", "nuclide", "area", "area_uncert", "significance", "subtracted",
                        "pct_of_foreground_rate", "mean_shift_keV", "error" }},
          {"rows", std::move(rows)},
          {"notes", "mean_shift_keV: a clear background peak's shift - another energy calibration."}
        };
      }//if( with_points )

      j["background"] = std::move( b );
    }else
    {
      j["background"] = "none";
    }//if( back ) / else

    return j;
  }//entry_json(...)


  json geometry_json( const Workspace::Geometry &geom )
  {
    if( !geom.defined() )
      return json( "not set: describe the detector with drf_set_detector_geometry before drf_fit" );

    json j = json::object();
    j["mode"] = geom.descriptor ? "full_geometry" : "diameter_only";
    json fields = json::array();
    for( const Workspace::Geometry::Field &field : geom.fields )
      fields.push_back( { {"name", field.name}, {"value", field.value}, {"origin", field.origin} } );
    j["fields"] = std::move( fields );
    if( !geom.seededFrom.empty() )
      j["seeded_from"] = geom.seededFrom;
    if( !geom.notes.empty() )
      j["notes"] = geom.notes;

    return j;
  }//geometry_json(...)


  // ---------------------------------------------------------------------------------------------
  //  The foreground, and its background
  // ---------------------------------------------------------------------------------------------

  /** What of the session's displayed spectra an entry is made from. */
  struct DisplayedSpectrum
  {
    shared_ptr<const SpecMeas> file;
    set<int> samples;
    vector<string> detectors;
    string key;
  };//struct DisplayedSpectrum


  DisplayedSpectrum displayed_spectrum( InterSpec * const interspec, const SpecUtils::SpectrumType type )
  {
    DisplayedSpectrum answer;
    answer.file = interspec->measurment( type );
    if( !answer.file )
      return answer;

    answer.samples = interspec->displayedSamples( type );
    answer.detectors = interspec->detectorsToDisplay( type );
    answer.key = Workspace::spectrumKey( answer.file->uuid(), answer.samples, answer.detectors );

    return answer;
  }//displayed_spectrum(...)


  /** The spectrum a displayed one is: the measurement itself (a copy) when it is one sample of one
   detector, else the sum - as Make Detector Response records it. */
  shared_ptr<const SpecUtils::Measurement> summed_spectrum( const DisplayedSpectrum &disp )
  {
    assert( disp.file );
    if( (disp.samples.size() == 1) && (disp.detectors.size() == 1) )
    {
      const shared_ptr<const SpecUtils::Measurement> m
                               = disp.file->measurement( *begin(disp.samples), disp.detectors[0] );
      if( m )
        return make_shared<SpecUtils::Measurement>( *m );
    }

    return disp.file->sum_measurements( disp.samples, disp.detectors, nullptr );
  }//summed_spectrum(...)


  SpecUtils::time_point_t start_time( const DisplayedSpectrum &disp )
  {
    for( const int sample : disp.samples )
    {
      for( const string &det : disp.detectors )
      {
        const shared_ptr<const SpecUtils::Measurement> m = disp.file->measurement( sample, det );
        if( m && !SpecUtils::is_special( m->start_time() ) )
          return m->start_time();
      }
    }//for( const int sample : disp.samples )

    return SpecUtils::time_point_t{};
  }//start_time(...)


  /** The nuclides of `specs` that have no peak of theirs among `peaks`: none assigned to one of
   their gammas; or, with `for_efficiency`, none that gives an efficiency point. */
  vector<string> sources_without_peaks( const vector<Workspace::SourceSpec> &specs,
                                        const vector<shared_ptr<const PeakDef>> &peaks,
                                        const bool for_efficiency )
  {
    vector<string> answer;
    for( const Workspace::SourceSpec &spec : specs )
    {
      const bool has_peak = std::any_of( begin(peaks), end(peaks),
        [&spec, for_efficiency]( const shared_ptr<const PeakDef> &p ){
          if( !p )
            return false;
          return for_efficiency ? Workspace::isSourcePeak( *p, spec.nuclide )
                                : ((p->parentNuclide() == spec.nuclide) && p->nuclearTransition());
      } );
      if( !has_peak && spec.nuclide )
        answer.push_back( spec.nuclide->symbol );
    }//for( const Workspace::SourceSpec &spec : specs )

    return answer;
  }//sources_without_peaks(...)


  vector<shared_ptr<const PeakDef>> foreground_peaks( InterSpec * const interspec )
  {
    vector<shared_ptr<const PeakDef>> answer;
    const shared_ptr<PeakModel> model = interspec->peakModel();
    const shared_ptr<const deque<shared_ptr<const PeakDef>>> peaks = model ? model->peaks() : nullptr;
    if( peaks )
      answer.assign( begin(*peaks), end(*peaks) );
    return answer;
  }//foreground_peaks(...)


  /** What `drf_add_foreground` was asked, once read. */
  struct AddRequest
  {
    vector<Workspace::SourceSpec> sources;

    /** Whether to fit the declared sources' peaks: not set to fit those of sources with none. */
    optional<bool> fitPeaks;

    bool useBackground = true;
    double backgroundMinSignificance = 2.0;
    optional<SpecUtils::time_point_t> measurementDate;

    /** The foreground it was asked about, and the workspace it is for. */
    string foregroundKey;
    std::uint64_t epoch = 0;
  };//struct AddRequest


  /** Adds the foreground as it now is; the peak fitting, if any, is done. */
  json finish_add_foreground( InterSpec * const interspec, const AddRequest &request,
                              const vector<string> &fit_for, const vector<string> &fit_warnings )
  {
    Workspace * const ws = LlmTools::DrfTool::workspace( interspec, true );
    assert( ws );
    if( ws->epoch() != request.epoch )
      throw runtime_error( "The DRF workspace was cleared while the peaks were being fit; nothing was added." );

    const DisplayedSpectrum fore = displayed_spectrum( interspec, SpecUtils::SpectrumType::Foreground );
    if( !fore.file || (fore.key != request.foregroundKey) )
      throw runtime_error( "The foreground changed while the peaks were being fit; nothing was added." );

    Workspace::Entry entry;
    entry.key = fore.key;
    entry.fileName = SpecUtils::filename( fore.file->filename() );
    entry.sampleNumbers = SpecUtils::sequencesToBriefString( fore.samples );
    entry.detectorNames = fore.detectors;
    entry.spectrum = summed_spectrum( fore );
    if( !entry.spectrum || (entry.spectrum->num_gamma_channels() < 8) )
      throw runtime_error( "The foreground has no gamma spectrum." );

    const MakeDrfCalc::SampleTimes times = MakeDrfCalc::sampleTimes( *fore.file, fore.samples, fore.detectors );
    entry.liveTime = times.liveTime;
    entry.realTime = times.realTime;
    if( !(entry.liveTime > 0.0) )
      throw runtime_error( "The foreground has no live time." );

    entry.startTime = request.measurementDate ? *request.measurementDate : start_time( fore );
    entry.manufacturer = fore.file->manufacturer();
    entry.instrumentId = fore.file->instrument_id();
    entry.instrumentType = fore.file->instrument_type();
    entry.instrumentModel = fore.file->instrument_model();
    entry.detectorType = fore.file->detector_type();
    entry.peaks = foreground_peaks( interspec );
    entry.sources = request.sources;
    entry.peakFitPrefs = fore.file->peakFitDetPrefs();
    entry.backgroundMinSignificance = request.backgroundMinSignificance;

    // Peaks that were there already may not have the detector's shape (drf_fit_peak_shape)
    const shared_ptr<const PeakFitDetPrefs> detector_shape = ws->peakShapePrefs();
    entry.ownPeakShape = (detector_shape && !Workspace::peaksHaveShape( entry.peaks, entry.spectrum, *detector_shape ));

    // The peaks of the declared sources
    vector<shared_ptr<const PeakDef>> source_peaks;
    for( const shared_ptr<const PeakDef> &peak : entry.peaks )
    {
      const bool of_source = peak && std::any_of( begin(entry.sources), end(entry.sources),
                 [&peak]( const Workspace::SourceSpec &s ){ return Workspace::isSourcePeak( *peak, s.nuclide ); } );
      if( of_source )
        source_peaks.push_back( peak );
    }//for( loop over the foreground's peaks )

    json result = json::object();
    json warnings = json::array();

    // Its background: fit at the source peak energies, with the shapes of the source peaks
    const DisplayedSpectrum back = displayed_spectrum( interspec, SpecUtils::SpectrumType::Background );
    if( request.useBackground && back.file && (back.key == fore.key) )
    {
      warnings.push_back( "The background is the same spectrum as the foreground, so it was not used." );
    }else if( request.useBackground && back.file )
    {
      Workspace::Background background;
      background.key = back.key;
      background.fileName = SpecUtils::filename( back.file->filename() );
      background.sampleNumbers = SpecUtils::sequencesToBriefString( back.samples );
      background.spectrum = summed_spectrum( back );
      background.liveTime = MakeDrfCalc::sampleTimes( *back.file, back.samples, back.detectors ).liveTime;

      if( !background.spectrum || !(background.liveTime > 0.0) )
      {
        warnings.push_back( "The background has no spectrum or live time, so it was not used." );
      }else
      {
        PeakFitUtils::CoarseResolutionType det_type
             = PeakFitUtils::effective_det_type( fore.file->peakFitDetPrefs(), entry.spectrum, fore.file );
        if( (det_type == PeakFitUtils::CoarseResolutionType::Unknown) && PeakFitUtils::is_likely_high_res( interspec ) )
          det_type = PeakFitUtils::CoarseResolutionType::High;

        entry.backgroundDetType = det_type;
        entry.backgroundFits = Workspace::fitBackgroundPeaks( source_peaks, entry.peaks, background.spectrum,
                                                              det_type, request.backgroundMinSignificance );
        entry.backgroundId = ws->addBackground( std::move(background) );
      }
    }//if( the background is the foreground ) / else if( there is a background )

    bool replaced = false;
    const int entry_id = ws->addOrReplaceEntry( std::move(entry), &replaced );
    const Workspace::Entry * const added = ws->entry( entry_id );
    assert( added );

    const Workspace::Computed computed = ws->compute( ws->fitOptions().airAttenuation );
    result = entry_json( *ws, *added, computed, true );
    result["replaced_existing_entry"] = replaced;

    // What was fit, so it can be told from what was already there
    const vector<string> no_peaks = sources_without_peaks( added->sources, added->peaks, true );
    result["peaks_fit_now_for"] = fit_for;
    vector<string> reused;
    for( const Workspace::SourceSpec &spec : added->sources )
    {
      const bool fit_now = spec.nuclide && (std::find( begin(fit_for), end(fit_for), spec.nuclide->symbol ) != end(fit_for));
      const bool has_none = spec.nuclide && (std::find( begin(no_peaks), end(no_peaks), spec.nuclide->symbol ) != end(no_peaks));
      if( spec.nuclide && !fit_now && !has_none )
        reused.push_back( spec.nuclide->symbol );
    }
    result["existing_peaks_used_for"] = reused;
    for( const string &w : fit_warnings )
      warnings.push_back( w );

    if( !no_peaks.empty() )
    {
      result["declared_sources_with_no_peaks"] = no_peaks;
      warnings.push_back( "Some declared sources have no peaks that give an efficiency point." );
    }

    // Peaks of nuclides that were not declared: they give nothing, which may not be what is wanted
    set<string> undeclared;
    for( const shared_ptr<const PeakDef> &peak : added->peaks )
    {
      const SandiaDecay::Nuclide * const nuc = peak ? peak->parentNuclide() : nullptr;
      const bool declared = std::any_of( begin(added->sources), end(added->sources),
                                  [nuc]( const Workspace::SourceSpec &s ){ return s.nuclide == nuc; } );
      if( nuc && !declared )
        undeclared.insert( nuc->symbol );
    }
    if( !undeclared.empty() )
      result["nuclides_with_peaks_but_not_declared"] = vector<string>( begin(undeclared), end(undeclared) );

    if( SpecUtils::is_special( added->startTime ) )
      warnings.push_back( "The spectrum has no start time; a source with a reference_date can not be"
                          " decayed to it - give measurement_date." );

    if( !ws->geometry().defined() )
      warnings.push_back( "The detector has not been described: call drf_set_detector_geometry before drf_fit." );

    if( !warnings.empty() )
      result["warnings"] = std::move( warnings );
    result["workspace_entries"] = ws->entries().size();

    return result;
  }//finish_add_foreground(...)


  // ---------------------------------------------------------------------------------------------
  //  Images
  // ---------------------------------------------------------------------------------------------

  /** The size of an image: `width` by `height` unless `max_size` says its longest side. */
  void image_size( const json &params, const int default_width, const int default_height,
                   int &width, int &height )
  {
    width = default_width;
    height = default_height;

    if( const optional<double> max_size = number_param( params, "max_size" ) )
    {
      if( !(*max_size >= 200.0) || (*max_size > 4000.0) )
        throw runtime_error( "max_size must be from 200 to 4000 pixels." );
      const double scale = (*max_size) / std::max( width, height );
      width = static_cast<int>( std::lround( scale * width ) );
      height = static_cast<int>( std::lround( scale * height ) );
    }
  }//image_size(...)


  string image_format( const json &params )
  {
    const string format = SpecUtils::to_lower_ascii_copy( string_param( params, "format" ) );
    if( format.empty() )
      return "png";
    if( (format != "png") && (format != "jpeg") && (format != "svg") )
      throw runtime_error( "Invalid format '" + format + "': use png, jpeg, or svg." );
    return format;
  }//image_format(...)


  /** Hands a painted image to a tool's callback, as an image result with `description`. */
  SpectrumChartImage::ImageCallback image_result_callback( LlmTools::SharedTool::AsyncCallback callback,
                                                           const string &description, const json &extra )
  {
    return [callback, description, extra]( SpectrumChartImage::ImageResult image ){
      if( !image.ok() )
      {
        callback( string( "The image could not be made: " )
                  + (image.error.empty() ? string( "no image was made." ) : image.error) );
        return;
      }

      json result = extra.is_object() ? extra : json::object();
      result["description"] = description + " (" + std::to_string( image.width ) + "x"
                              + std::to_string( image.height ) + ")";
      result["_image"] = {
        {"base64Data", std::move( image.base64 )},
        {"mimeType", image.mime_type},
        {"widthPx", image.width},
        {"heightPx", image.height}
      };

      callback( result );
    };
  }//image_result_callback(...)
}//namespace


namespace LlmTools
{
namespace DrfTool
{

/** The holder of `interspec`'s workspace; made if there is none and `create`, else nullptr. */
static WorkspaceHolder *workspace_holder( InterSpec *interspec, const bool create )
{
  if( !interspec )
    return nullptr;

  Holders &all = session_holders();
  {
    const std::lock_guard<std::mutex> lock( all.mutex );
    const std::map<const InterSpec *,WorkspaceHolder *>::const_iterator pos = all.holders.find( interspec );
    if( pos != end(all.holders) )
      return pos->second;
  }

  if( !create )
    return nullptr;

  std::unique_ptr<WorkspaceHolder> holder = std::make_unique<WorkspaceHolder>( interspec );
  WorkspaceHolder * const raw = holder.get();
  {
    const std::lock_guard<std::mutex> lock( all.mutex );
    all.holders[interspec] = raw;
  }

  // `interspec` owns it from here: it is destroyed with it, and then takes itself off the list
  interspec->addChild( std::move(holder) );

  return raw;
}//workspace_holder(...)


MakeDrfWorkspace *workspace( InterSpec *interspec, const bool create )
{
  WorkspaceHolder * const holder = workspace_holder( interspec, create );
  return holder ? &(holder->m_workspace) : nullptr;
}//workspace(...)


/** #executeSetDetectorGeometry; `seedDrf`, if not null, is what the description starts from - as a
 `seed_from` of `params` would otherwise say - and `seedLabel` what to call it. */
static nlohmann::json set_detector_geometry( const nlohmann::json &params, InterSpec *interspec,
                                             const shared_ptr<const DetectorPeakResponse> &seedDrf,
                                             const string &seedLabel );

/** Stops the session's Monte Carlo run if the workspace, or the geometry, it is for is gone. */
static bool mc_cancel_if_stale( WorkspaceHolder &holder );

/** What the DRF of the workspace gives its efficiency at other distances and angles with. */
static string response_description( const Workspace &ws );

/** The options of a fit, as the arguments of `drf_fit` that would make it again. */
static json fit_options_json( const Workspace::FitOptions &options );
static json peak_shape_json( const Workspace &ws );
static void set_file_peak_shape( InterSpec * const interspec, WorkspaceHolder &holder, const bool replace_own );


static nlohmann::json executeSetDetectorGeometry( const nlohmann::json &params, InterSpec *interspec )
{
  return set_detector_geometry( params, interspec, nullptr, "" );
}//executeSetDetectorGeometry(...)


nlohmann::json set_detector_geometry( const nlohmann::json &params, InterSpec *interspec,
                                      const shared_ptr<const DetectorPeakResponse> &seedDrf,
                                      const string &seedLabel )
{
  if( !interspec )
    throw runtime_error( "No InterSpec session." );

  check_fields( params, { "seed_from", "crystal_material", "shape", "diameter", "length", "width", "height",
                          "front_edge_radius", "bore", "dead_layer", "layers", "collimator",
                          "detector_diameter", "setback", "efficiency_multiple" }, "drf_set_detector_geometry" );

  Workspace * const ws = workspace( interspec, true );
  assert( ws );

  Workspace::Geometry geom;
  json problems = json::array();

  // What the description starts from
  shared_ptr<const ceelo::GeometryDescriptor> seed_descriptor;
  double seed_diameter = 0.0, seed_setback = 0.0, seed_multiple = 1.0;
  bool have_seed = false, seed_has_multiple = false;

  // Starting from the workspace's own description: where each of its values was from
  map<string,string> prior_origins;

  shared_ptr<const DetectorPeakResponse> drf = seedDrf;
  if( drf )
    geom.seededFrom = seedLabel;

  if( const json * const seed = (drf ? nullptr : find( params, "seed_from" )) )
  {
    if( !seed->is_object() )
      throw runtime_error( "'seed_from' must be an object with a 'source'." );
    check_fields( *seed, { "source", "identifier", "path" }, "seed_from" );

    const string source = SpecUtils::to_lower_ascii_copy( string_param( *seed, "source" ) );

    if( source == "current_drf" )
    {
      const shared_ptr<const SpecMeas> fore = interspec->measurment( SpecUtils::SpectrumType::Foreground );
      drf = fore ? fore->detector() : nullptr;
      if( !drf )
        throw runtime_error( "There is no detector efficiency function loaded to seed from." );
      geom.seededFrom = "current DRF '" + drf->name() + "'";
    }else if( source == "library_drf" )
    {
      const string identifier = string_param( *seed, "identifier" );
      if( identifier.empty() )
        throw runtime_error( "seed_from a library_drf needs its 'identifier' (see"
                             " available_detector_efficiency_functions)." );
      string loaded_from;
      drf = ToolRegistry::findDetectorByIdentifier( identifier, "", "AnySource", interspec, loaded_from );
      if( !drf )
        throw runtime_error( "No detector efficiency function '" + identifier + "' was found." );
      geom.seededFrom = "DRF '" + drf->name() + "'";
    }else if( source == "file" )
    {
      const string path = string_param( *seed, "path" );
      if( path.empty() )
        throw runtime_error( "seed_from a file needs its 'path'." );

      const string resolved = LlmTools::resolve_client_file_path( path );
      string from_name;
      vector<string> notes;
      seed_descriptor = DrfImport::geometryFromFile( resolved, SpecUtils::filename( path ), from_name, notes );
      geom.notes = notes;
      if( !seed_descriptor )
        throw runtime_error( "'" + SpecUtils::filename( path ) + "' does not give a detector geometry"
                             + (notes.empty() ? string(".") : (": " + notes.front())) );
      geom.seededFrom = "file '" + SpecUtils::filename( path ) + "'"
                        + ((from_name.empty() || (from_name == SpecUtils::filename( path ))) ? string() : (" (" + from_name + ")"));
      have_seed = true;
    }else if( source == "workspace" )
    {
      const Workspace::Geometry &current = ws->geometry();
      if( !current.defined() )
        throw runtime_error( "The workspace has no detector description to start from yet." );
      seed_descriptor = current.descriptor;
      seed_diameter = current.diameter;
      seed_setback = current.setback;
      seed_multiple = current.efficiencyMultiple;
      seed_has_multiple = true;
      // What is kept keeps where it was from - given stays given, and assumed stays assumed
      for( const Workspace::Geometry::Field &field : current.fields )
        prior_origins[field.name] = field.origin;
      geom.seededFrom = current.seededFrom;
      have_seed = true;
    }else
    {
      throw runtime_error( "seed_from 'source' must be current_drf, library_drf, file, or workspace." );
    }
  }//if( seed_from )

  if( drf )
  {
    seed_descriptor = drf->monteCarloGeometry();
    seed_diameter = drf->detectorDiameter();
    seed_setback = drf->detectorSetback();
    seed_multiple = drf->efficiencyMultiple();
    seed_has_multiple = true;
    have_seed = true;
    if( !seed_descriptor )
      geom.notes.push_back( "The DRF seeded from states only a diameter"
                            + string( (seed_setback > 0.0) ? " and setback" : "" ) + ", not a full geometry." );
  }//if( drf )

  // Which of the two ways of describing the detector the call is using
  const char * const shape_keys[] = { "crystal_material", "shape", "diameter", "length", "width", "height",
                                      "front_edge_radius", "bore", "dead_layer", "layers", "collimator" };
  const bool gave_shape = std::any_of( begin(shape_keys), end(shape_keys),
                                       [&params]( const char *key ){ return has( params, key ); } );
  const bool gave_disk = has( params, "detector_diameter" ) || has( params, "setback" );
  if( gave_shape && gave_disk )
    throw runtime_error( "Give either the full geometry (crystal_material, shape, dimensions, ...) or just"
                         " detector_diameter (and setback), not both." );

  if( !gave_shape && !gave_disk && !have_seed )
    throw runtime_error( "Nothing to describe the detector with was given: give its geometry"
                         " (crystal_material, shape, and dimensions), or at least detector_diameter, or a"
                         " seed_from to start from.  Do not guess dimensions - ask the user for what is not known." );

  const bool full_geometry = gave_shape || (!gave_disk && seed_descriptor);

  const auto add_field = [&geom]( const string &name, const string &value, const string &origin ){
    geom.fields.push_back( { name, value, origin } );
  };

  /** Where a value that was not given is from: what the workspace had it as, the seed, or a default. */
  const auto not_given_origin = [&prior_origins]( const string &name, const bool from_seed ) -> string {
    const map<string,string>::const_iterator pos = prior_origins.find( name );
    if( pos != end(prior_origins) )
      return pos->second;
    return from_seed ? "seeded" : "assumed_default";
  };

  // What to do instead, for a call that gave part of a geometry with nothing to add it to
  const string part_hint = "  To change part of the description the workspace already has, add seed_from:"
                           " {\"source\": \"workspace\"}.  If the crystal is not known beyond its diameter,"
                           " give only detector_diameter.";

  // The efficiency multiple
  if( const optional<double> multiple = number_param( params, "efficiency_multiple" ) )
  {
    if( !(*multiple > 0.0) || !std::isfinite( *multiple ) )
      throw runtime_error( "efficiency_multiple must be greater than zero." );
    geom.efficiencyMultiple = *multiple;
  }else
  {
    geom.efficiencyMultiple = seed_has_multiple ? seed_multiple : 1.0;
  }
  const string multiple_origin = has( params, "efficiency_multiple" ) ? string("given")
                                         : not_given_origin( "efficiency_multiple", seed_has_multiple );

  json result = json::object();

  if( !full_geometry )
  {
    // Just a diameter, and how far the crystal is behind the face
    const string diameter = string_param( params, "detector_diameter" );
    if( !diameter.empty() )
      geom.diameter = parse_distance( diameter, "detector_diameter", false );
    else if( have_seed && (seed_diameter > 0.0) )
      geom.diameter = seed_diameter;
    else
      throw runtime_error( "detector_diameter is needed." );
    add_field( "detector_diameter", length_text( geom.diameter ),
               diameter.empty() ? not_given_origin( "detector_diameter", true ) : string("given") );

    if( has( params, "setback" ) )
    {
      geom.setback = parse_distance( string_param( params, "setback" ), "setback", true );
      add_field( "setback", length_text( geom.setback ), "given" );
    }else if( have_seed && !seed_descriptor )
    {
      geom.setback = seed_setback;
      add_field( "setback", length_text( geom.setback ), not_given_origin( "setback", true ) );
    }else
    {
      geom.setback = 0.0;
      add_field( "setback", "0 (crystal at the detector face)", "assumed_default" );
    }
  }else
  {
    // The full geometry: the seed, with what was given replacing what it has
    DetectorGeometryState state;
    string substituted_crystal;
    const bool seeded_state = static_cast<bool>( seed_descriptor );
    if( seeded_state )
      state = DetectorGeometryCalc::fromDescriptor( *seed_descriptor, 6, &substituted_crystal );
    else
      state.crystalMaterial = -1;  //not given until it is

    // A blank row a seed with no layers leaves is not a layer
    if( seeded_state && (state.layers.size() == 1) && !state.layers[0].seeded && state.layers[0].material.empty() )
      state.layers.clear();

    set<string> given;
    const int seed_shape = state.shape;

    const string shape = SpecUtils::to_lower_ascii_copy( string_param( params, "shape" ) );
    if( !shape.empty() )
    {
      if( shape == "cylinder" )
        state.shape = 0;
      else if( (shape == "coaxial") || (shape == "coax") )
        state.shape = 1;
      else if( (shape == "box") || (shape == "rectangular") )
        state.shape = 2;
      else
        throw runtime_error( "shape must be cylinder, coaxial, or box." );
      given.insert( "shape" );
    }else if( !seeded_state )
    {
      throw runtime_error( "The crystal 'shape' is needed: cylinder, coaxial (a cylinder that may have a bore"
                           " hole), or box." + part_hint );
    }

    const bool box = (state.shape == 2);

    // A seed of another shape: what does not apply to the new one is not kept
    if( seeded_state && (state.shape != seed_shape) )
    {
      if( box != (seed_shape == 2) )
        state.dim1 = state.dim2 = state.dim3 = "";  //a width is not a diameter
      if( state.shape != 1 )
      {
        state.boreDiam = state.boreDepth = "";
        state.boreRounded = false;
      }
      if( box )
        state.bulletRadius = "";
    }//if( the shape was changed )

    const string crystal = string_param( params, "crystal_material" );
    if( !crystal.empty() )
    {
      const vector<string> &names = CeeLoUtils::crystalMaterialNames();
      int index = -1;
      for( size_t i = 0; (index < 0) && (i < names.size()); ++i )
      {
        if( SpecUtils::iequals_ascii( names[i], crystal ) )
          index = static_cast<int>( i );
      }
      if( index < 0 )
      {
        const string guess = CeeLoUtils::crystalNameFromText( crystal );
        const vector<string>::const_iterator pos = std::find( begin(names), end(names), guess );
        if( !guess.empty() && (pos != end(names)) )
          index = static_cast<int>( pos - begin(names) );
      }
      if( index < 0 )
      {
        string all;
        for( const string &name : names )
          all += (all.empty() ? "" : ", ") + name;
        throw runtime_error( "crystal_material '" + crystal + "' is not one of: " + all + "." );
      }
      state.crystalMaterial = index;
      given.insert( "crystal_material" );
    }else if( !seeded_state )
    {
      throw runtime_error( "The 'crystal_material' is needed (e.g. HPGe, NaI, LaBr3, CZT, CsI)." + part_hint );
    }

    const auto take = [&given]( const json &obj, const char * const key, const string &name, string &into ){
      if( has( obj, key ) )
      {
        into = length_param( obj, key, name );
        given.insert( name );
      }
    };

    if( box )
    {
      take( params, "width", "width", state.dim1 );
      take( params, "height", "height", state.dim2 );
      take( params, "length", "length", state.dim3 );
      for( const char * const key : { "diameter", "front_edge_radius", "bore" } )
      {
        if( has( params, key ) )
          throw runtime_error( "'" + string(key) + "' does not apply to a box-shaped crystal." );
      }
    }else
    {
      take( params, "diameter", "diameter", state.dim1 );
      take( params, "length", "length", state.dim2 );
      for( const char * const key : { "width", "height" } )
      {
        if( has( params, key ) )
          throw runtime_error( "'" + string(key) + "' applies only to a box-shaped crystal." );
      }
      take( params, "front_edge_radius", "front_edge_radius", state.bulletRadius );

      // Of the bore and collimator (and the dead layer, below), what is given replaces that part of what the seed
      //  has; an empty object says there is none.
      if( const json * const bore = find( params, "bore" ) )
      {
        if( !bore->is_object() )
          throw runtime_error( "'bore' must be an object with 'diameter' and 'depth'." );
        check_fields( *bore, { "diameter", "depth", "rounded_tip" }, "bore" );
        if( state.shape != 1 )
          throw runtime_error( "A 'bore' needs the coaxial shape." );

        if( bore->empty() )
        {
          state.boreDiam = state.boreDepth = "";
          state.boreRounded = false;
          given.insert( "bore.diameter" );
          given.insert( "bore.depth" );
        }else
        {
          take( *bore, "diameter", "bore.diameter", state.boreDiam );
          take( *bore, "depth", "bore.depth", state.boreDepth );
          if( const optional<bool> rounded = bool_param( *bore, "rounded_tip" ) )
          {
            state.boreRounded = *rounded;
            given.insert( "bore.rounded_tip" );
          }
        }//if( no bore ) / else
      }//if( bore )
    }//if( box ) / else

    // The dead layer applies to every shape (for a box, 'side' is on all four side faces).
    if( const json * const dead = find( params, "dead_layer" ) )
    {
      if( !dead->is_object() )
        throw runtime_error( "'dead_layer' must be an object with 'front', 'side', and/or 'back'." );
      check_fields( *dead, { "front", "side", "back" }, "dead_layer" );

      if( dead->empty() )
      {
        state.deadFront = state.deadSide = state.deadBack = "";
        given.insert( "dead_layer.front" );
        given.insert( "dead_layer.side" );
        given.insert( "dead_layer.back" );
      }else
      {
        take( *dead, "front", "dead_layer.front", state.deadFront );
        take( *dead, "side", "dead_layer.side", state.deadSide );
        take( *dead, "back", "dead_layer.back", state.deadBack );
      }
    }//if( dead_layer )

    if( const json * const layers = find( params, "layers" ) )
    {
      if( !layers->is_array() )
        throw runtime_error( "'layers' must be an array, innermost layer first." );
      state.layers.clear();
      for( const json &layer : *layers )
      {
        if( !layer.is_object() )
          throw runtime_error( "Each of 'layers' must be an object with 'material' and thicknesses." );
        check_fields( layer, { "material", "front", "side", "back" }, "a layer" );
        DetectorGeometryState::Layer l;
        l.material = string_param( layer, "material" );
        const string name = "layers[" + std::to_string( state.layers.size() ) + "].";
        l.frontThickness = length_param( layer, "front", name + "front" );
        l.sideThickness = length_param( layer, "side", name + "side" );
        l.backThickness = length_param( layer, "back", name + "back" );
        state.layers.push_back( l );
      }
      given.insert( "layers" );
    }//if( layers )

    if( const json * const collimator = find( params, "collimator" ) )
    {
      if( !collimator->is_object() )
        throw runtime_error( "'collimator' must be an object with 'material' and 'thickness'." );
      check_fields( *collimator, { "material", "thickness", "extension" }, "collimator" );

      if( collimator->empty() )
      {
        state.hasCollimator = false;
        state.collimatorMaterial = state.collimatorThickness = state.collimatorExtension = "";
        given.insert( "collimator" );
      }else
      {
        state.hasCollimator = true;
        if( has( *collimator, "material" ) )
        {
          state.collimatorMaterial = string_param( *collimator, "material" );
          given.insert( "collimator.material" );
        }
        take( *collimator, "thickness", "collimator.thickness", state.collimatorThickness );
        take( *collimator, "extension", "collimator.extension", state.collimatorExtension );
      }
    }//if( collimator )

    const vector<string> &crystal_names = CeeLoUtils::crystalMaterialNames();
    string crystal_name = ((state.crystalMaterial >= 0) && (state.crystalMaterial < static_cast<int>(crystal_names.size())))
                          ? crystal_names[static_cast<size_t>(state.crystalMaterial)] : string();

    // The descriptor: the seed's own when nothing of it was changed (text does not hold it exactly)
    shared_ptr<const ceelo::GeometryDescriptor> descriptor;
    if( seeded_state && given.empty() )
    {
      descriptor = seed_descriptor;
      if( !substituted_crystal.empty() )
        crystal_name = substituted_crystal;  //it is kept as it is
      const vector<ceelo::GeometryProblem> seed_problems = descriptor->problems();
      for( const ceelo::GeometryProblem problem : seed_problems )
        problems.push_back( { {"code", problem_name( problem )}, {"field", ""},
                              {"message", ceelo::to_string( problem )} } );
    }else if( !substituted_crystal.empty() && !given.count( "crystal_material" ) )
    {
      // The seed is being changed, so is put together again from its parts - which its crystal is
      //  not one that can be: say so, rather than let another material stand in for it.
      string all;
      for( const string &name : crystal_names )
        all += (all.empty() ? "" : ", ") + name;
      problems.push_back( { {"code", "crystal_material_not_supported"}, {"field", "crystal_material"},
                            {"message", "The crystal of what is seeded from, '" + substituted_crystal + "', is not"
                                        " one a changed geometry can be made with: give crystal_material, one of "
                                        + all + "."} } );
    }else
    {
      try
      {
        descriptor = make_shared<const ceelo::GeometryDescriptor>( DetectorGeometryCalc::toDescriptor( state ) );
        if( seeded_state && !seed_descriptor->aperture_plates.empty() )
          geom.notes.push_back( "The aperture plate of what is seeded from can not be kept in a changed geometry,"
                                " so was left out." );
      }catch( DetectorGeometryCalc::StateError &e )
      {
        string code = e.problem ? string( problem_name( *e.problem ) ) : e.msgId;
        if( SpecUtils::starts_with( code, "dgi-err-" ) )
          code = code.substr( 8 );
        std::replace( begin(code), end(code), '-', '_' );
        json problem = { {"code", code}, {"field", field_name( e.field, e.layer, box )}, {"message", e.what()} };
        problems.push_back( std::move(problem) );
      }
    }//if( the seed as it is ) / else

    if( !problems.empty() )
    {
      result["applied"] = false;
      result["problems"] = std::move( problems );
      result["note"] = "The detector description was NOT changed.  Correct the input - asking the user for"
                       " anything not known, rather than guessing - and call again."
                       + string( seeded_state ? "" : part_hint.c_str() );
      return result;
    }

    geom.descriptor = descriptor;

    // What the description is made of, and where each part is from
    const auto origin_of = [&given, &not_given_origin, seeded_state]( const string &name, const bool has_value ) -> string {
      if( given.count( name ) )
        return "given";
      return not_given_origin( name, (seeded_state && has_value) );
    };

    add_field( "crystal_material", crystal_name, origin_of( "crystal_material", true ) );
    add_field( "shape", box ? "box" : ((state.shape == 1) ? "coaxial" : "cylinder"), origin_of( "shape", true ) );
    if( box )
    {
      add_field( "width", state.dim1, origin_of( "width", true ) );
      add_field( "height", state.dim2, origin_of( "height", true ) );
      add_field( "length", state.dim3, origin_of( "length", true ) );
    }else
    {
      add_field( "diameter", state.dim1, origin_of( "diameter", true ) );
      add_field( "length", state.dim2, origin_of( "length", true ) );
      add_field( "front_edge_radius", state.bulletRadius.empty() ? "none (square front edge)" : state.bulletRadius,
                 origin_of( "front_edge_radius", !state.bulletRadius.empty() ) );
      if( state.shape == 1 )
      {
        const bool has_bore = !state.boreDiam.empty();
        add_field( "bore.diameter", has_bore ? state.boreDiam : "none (no bore hole)", origin_of( "bore.diameter", has_bore ) );
        add_field( "bore.depth", has_bore ? state.boreDepth : "none", origin_of( "bore.depth", has_bore ) );
        if( has_bore )
          add_field( "bore.rounded_tip", state.boreRounded ? "true" : "false", origin_of( "bore.rounded_tip", true ) );
      }
    }//if( box ) / else
    add_field( "dead_layer.front", state.deadFront.empty() ? "none" : state.deadFront,
               origin_of( "dead_layer.front", !state.deadFront.empty() ) );
    add_field( "dead_layer.side", state.deadSide.empty() ? "none" : state.deadSide,
               origin_of( "dead_layer.side", !state.deadSide.empty() ) );
    if( !state.deadBack.empty() )  //few detectors have one, so not worth saying that it is not there
      add_field( "dead_layer.back", state.deadBack, origin_of( "dead_layer.back", true ) );

    if( state.layers.empty() )
    {
      add_field( "layers", "none (bare crystal at the detector face: no endcap, window, or gap)",
                 origin_of( "layers", false ) );
    }else
    {
      for( size_t i = 0; i < state.layers.size(); ++i )
      {
        const DetectorGeometryState::Layer &l = state.layers[i];
        string value = (l.material.empty() ? string("vacuum gap") : l.material);
        value += ": front " + (l.frontThickness.empty() ? string("0") : l.frontThickness)
                 + ", side " + (l.sideThickness.empty() ? string("0") : l.sideThickness);
        if( !l.backThickness.empty() )
          value += ", back " + l.backThickness;
        const string name = "layers[" + std::to_string(i) + "]";
        add_field( name, value, given.count( "layers" ) ? string("given") : not_given_origin( name, seeded_state ) );
      }
    }//if( no layers ) / else

    if( state.hasCollimator )
    {
      add_field( "collimator.material", state.collimatorMaterial, origin_of( "collimator.material", true ) );
      add_field( "collimator.thickness", state.collimatorThickness, origin_of( "collimator.thickness", true ) );
      add_field( "collimator.extension",
                 state.collimatorExtension.empty() ? "none (it ends at the detector face)" : state.collimatorExtension,
                 origin_of( "collimator.extension", !state.collimatorExtension.empty() ) );
    }else
    {
      add_field( "collimator", "none", origin_of( "collimator", false ) );
    }
  }//if( !full_geometry ) / else

  add_field( "efficiency_multiple", SpecUtils::printCompact( geom.efficiencyMultiple, 6 ), multiple_origin );
  add_field( "distance_reference", "every source distance is measured from the front face of the detector (its endcap)",
             "fixed" );

  // What follows from the description
  json derived = json::object();
  if( geom.descriptor )
  {
    const ceelo::GeometryDescriptor &gd = *geom.descriptor;
    try
    {
      const DetectorGeometryDiagram::Model model = DetectorGeometryDiagram::buildModel( gd );
      for( const DetectorGeometryDiagram::Region &region : model.regions )
      {
        if( (region.kind == "crystal") || (region.kind == "dead") || (region.id == "bore") )
        {
          const string name = (region.kind == "crystal") ? "active_crystal" : ((region.kind == "dead") ? "dead_layer" : "bore");
          derived[name + "_volume_cm3"] = num( region.volume_cm3, 5 );
          if( region.mass_g > 0.0 )
            derived[name + "_mass_g"] = num( region.mass_g, 5 );
        }
      }//for( loop over regions )
    }catch( std::exception & )
    {
      //The volumes are only for information
    }

    derived["detector_diameter_the_drf_is_quoted_against"] = length_text( 2.0*CeeLoUtils::activeFaceRadius(gd)*PhysicalUnits::cm );
    derived["face_to_crystal_distance"] = length_text( gd.endcap_front_offset_cm()*PhysicalUnits::cm );
    derived["face_to_active_crystal_distance"] = length_text( CeeLoUtils::activeFaceSetback(gd)*PhysicalUnits::cm );
    if( gd.back_structure_extent_cm() <= 0.0 )
      geom.notes.push_back( "Nothing is described behind the crystal (no back plate, cold finger, or"
                            " electronics); that only matters for sources beside or behind the detector." );
  }else
  {
    derived["detector_diameter_the_drf_is_quoted_against"] = length_text( geom.diameter );
    derived["face_to_crystal_distance"] = length_text( geom.setback );
    geom.notes.push_back( "With only a diameter the detector is treated as a flat disk: points taken at"
                          " different or close distances will not fall on one curve as well as with the"
                          " full geometry (crystal length, material, and endcap)." );
  }//if( geom.descriptor ) / else

  const Workspace::Geometry applied = geom;
  const bool had_mc_response = (ws->mcResponse() != nullptr);
  ws->setGeometry( std::move(geom) );

  if( WorkspaceHolder * const holder = workspace_holder( interspec, false ) )
  {
    if( mc_cancel_if_stale( *holder ) )
      result["monte_carlo_run"] = "The Monte Carlo run in progress was for the geometry before, so was stopped.";
  }
  if( had_mc_response && !ws->mcResponse() )
    result["monte_carlo_response"] = "The Monte Carlo response was of the geometry before, so was dropped;"
                                     " drf_generate_mc_response makes one for this geometry.";

  result["applied"] = true;
  const json geometry = geometry_json( applied );
  for( auto iter = geometry.begin(); iter != geometry.end(); ++iter )
    result[iter.key()] = iter.value();
  result["derived"] = std::move( derived );

  // What was assumed of the detector itself (one element and no collimator are what nearly every
  //  detector is, so are not worth a question)
  string assumed;
  for( const Workspace::Geometry::Field &f : applied.fields )
  {
    if( (f.origin == "assumed_default") && (f.name != "efficiency_multiple") && (f.name != "collimator") )
      assumed += (assumed.empty() ? "" : ", ") + f.name;
  }
  if( !assumed.empty() )
    result["check"] = "Not given, so assumed (origin 'assumed_default'): " + assumed + ".  Show these to the"
                      " user and ask, rather than leaving a guess in place: a dead layer, endcap, or gap that"
                      " is really there changes the low-energy and close-distance efficiency.";

  return result;
}//set_detector_geometry(...)


/** Adds the displayed foreground to the workspace; `callback` is called once, on the session
 thread - before this returns, unless peaks have to be fit first. */
static void executeAddForeground( const nlohmann::json &params, InterSpec *interspec,
                           SharedTool::AsyncCallback callback )
{
  if( !interspec )
    throw runtime_error( "No InterSpec session." );

  check_fields( params, { "sources", "fit_peaks_for_sources", "background", "background_min_significance",
                          "measurement_date" }, "drf_add_foreground" );

  AddRequest request;

  const json * const sources = find( params, "sources" );
  if( !sources || !sources->is_array() || sources->empty() )
    throw runtime_error( "Give the calibration 'sources' in this spectrum: for each, its nuclide, activity,"
                         " reference_date, and distance." );

  for( const json &src : *sources )
  {
    check_fields( src, source_fields( { "nuclide" } ), "a source" );

    Workspace::SourceSpec spec;
    read_source_fields( src, spec, true );
    check_source_complete( spec );
    if( !has( src, "reference_date" ) )
      throw runtime_error( "The " + spec.nuclide->symbol + " source needs its 'reference_date': the date its"
                           " activity is for (YYYY-MM-DD), as on its certificate - or \"measurement\" if the"
                           " activity given is already as of this measurement.  Do not guess a date: ask the user." );

    const bool repeated = std::any_of( begin(request.sources), end(request.sources),
                       [&spec]( const Workspace::SourceSpec &s ){ return s.nuclide == spec.nuclide; } );
    if( repeated )
      throw runtime_error( "The nuclide " + spec.nuclide->symbol + " is given twice; combine the sources"
                           " of one nuclide into one." );
    request.sources.push_back( spec );
  }//for( const json &src : *sources )

  request.fitPeaks = bool_param( params, "fit_peaks_for_sources" );

  const string background = SpecUtils::to_lower_ascii_copy( string_param( params, "background" ) );
  if( !background.empty() && (background != "displayed") && (background != "none") )
    throw runtime_error( "'background' must be \"displayed\" (the default) or \"none\"." );
  request.useBackground = (background != "none");

  if( const optional<double> min_sig = number_param( params, "background_min_significance" ) )
  {
    if( !(*min_sig >= 0.0) )
      throw runtime_error( "background_min_significance must not be negative." );
    request.backgroundMinSignificance = *min_sig;
  }

  const string meas_date = string_param( params, "measurement_date" );
  if( !meas_date.empty() )
  {
    bool has_time = false;
    request.measurementDate = parse_iso_date( meas_date, "measurement_date", has_time );
  }

  const DisplayedSpectrum fore = displayed_spectrum( interspec, SpecUtils::SpectrumType::Foreground );
  if( !fore.file || !interspec->displayedHistogram( SpecUtils::SpectrumType::Foreground ) )
    throw runtime_error( "No foreground spectrum is loaded: load a calibration-source spectrum with"
                         " load_spectrum_file first." );
  request.foregroundKey = fore.key;

  // The file's own start time is what the sources are decayed to; a date is only taken in its place
  //  when there is none
  const SpecUtils::time_point_t file_start = start_time( fore );
  if( request.measurementDate && !SpecUtils::is_special( file_start ) )
    throw runtime_error( "The spectrum has its own start time, " + date_text( file_start, true )
                         + ", which is used: measurement_date is only for a file with none." );

  Workspace * const ws = workspace( interspec, true );
  assert( ws );
  request.epoch = ws->epoch();

  // Which sources to fit peaks for
  vector<string> to_fit;
  if( !request.fitPeaks.has_value() )
  {
    to_fit = sources_without_peaks( request.sources, foreground_peaks( interspec ), false );
  }else if( *request.fitPeaks )
  {
    for( const Workspace::SourceSpec &spec : request.sources )
      to_fit.push_back( spec.nuclide->symbol );
  }

  if( to_fit.empty() )
  {
    callback( finish_add_foreground( interspec, request, {}, {} ) );
    return;
  }

  // The peak shape fit to the workspace's spectra (drf_fit_peak_shape) is the detector's: the peaks
  //  about to be fit get it, unless the spectrum's file has a skew of its own.
  if( WorkspaceHolder * const holder = workspace_holder( interspec, false ) )
    set_file_peak_shape( interspec, *holder, false );

  AnalystChecks::FitPeaksForNuclideOptions options;
  options.sources = to_fit;
  options.specType = SpecUtils::SpectrumType::Foreground;
  options.allowStandInDrf = false;  // these peaks make the DRF: no other detector's efficiency in them

  // The fit is done off the session thread; what comes back to it re-finds the session's things,
  //  as they may have gone while it was away.
  AnalystChecks::fit_peaks_for_nuclides_async( options, interspec,
    [request, to_fit, callback]( std::variant<AnalystChecks::FitPeaksForNuclideStatus,std::string> fit_result ){
      if( const std::string * const err = std::get_if<std::string>( &fit_result ) )
      {
        callback( "The peaks of the sources could not be fit: " + (*err) );
        return;
      }

      InterSpec * const viewer = InterSpec::instance();
      if( !viewer )
      {
        callback( std::string( "The session is no longer there." ) );
        return;
      }

      try
      {
        const AnalystChecks::FitPeaksForNuclideStatus &status
                                      = std::get<AnalystChecks::FitPeaksForNuclideStatus>( fit_result );
        vector<string> warnings = status.warnings;
        if( status.noObservablePeaksFit )
          warnings.push_back( "No observable peaks could be fit for some or all of the sources." );
        if( status.peaksWereRemovedFromSession && !status.peaksToRemove.empty() )
          warnings.push_back( std::to_string( status.peaksToRemove.size() ) + " existing peak(s) that"
                              " overlapped the newly fit ones were replaced." );

        callback( finish_add_foreground( viewer, request, to_fit, warnings ) );
      }catch( std::exception &e )
      {
        callback( std::string( e.what() ) );
      }
    } );
}//executeAddForeground(...)


static nlohmann::json executeList( const nlohmann::json &params, InterSpec *interspec )
{
  check_fields( params, { "include_peaks" }, "drf_list" );

  json result = json::object();

  Workspace * const ws = workspace( interspec, false );
  if( !ws || (ws->entries().empty() && !ws->geometry().defined()) )
  {
    result["entries"] = json::array();
    result["detector"] = "not set";
    result["note"] = "The DRF workspace is empty: describe the detector with drf_set_detector_geometry,"
                     " then for each calibration spectrum load it, check its peaks, and drf_add_foreground.";
    return result;
  }

  const bool with_peaks = bool_param( params, "include_peaks" ).value_or( false );

  result["detector"] = geometry_json( ws->geometry() );

  const Workspace::Fit * const fit = ws->lastFit();
  const Workspace::Computed computed = fit ? fit->computed : ws->compute( ws->fitOptions().airAttenuation );

  // The foreground now displayed, if it is an entry whose peaks have since changed
  const DisplayedSpectrum fore = interspec ? displayed_spectrum( interspec, SpecUtils::SpectrumType::Foreground )
                                           : DisplayedSpectrum();
  const vector<shared_ptr<const PeakDef>> current_peaks = interspec ? foreground_peaks( interspec )
                                                                    : vector<shared_ptr<const PeakDef>>();

  json entries = json::array();
  for( const Workspace::Entry &entry : ws->entries() )
  {
    json e = entry_json( *ws, entry, computed, with_peaks );
    if( fit )
      e["in_fit"] = fit->options.entryInFit( entry.id );

    // A spectrum whose peaks have a shape of their own, and not the detector's
    if( entry.ownPeakShape )
    {
      set<string> types;
      for( const shared_ptr<const PeakDef> &peak : entry.peaks )
      {
        if( peak && peak->gausPeak() )
          types.insert( PeakDef::to_string( peak->skewType() ) );
      }
      e["own_peak_shape"] = (types.size() == 1) ? (*begin(types)) : string( "mixed" );
    }//if( entry.ownPeakShape )

    if( fore.file && (fore.key == entry.key) )
    {
      e["is_displayed_foreground"] = true;

      // (the same peaks, in whatever order)
      vector<shared_ptr<const PeakDef>> shown = current_peaks, taken = entry.peaks;
      std::sort( begin(shown), end(shown) );
      std::sort( begin(taken), end(taken) );
      if( shown != taken )
        e["peaks_changed_since_added"] = "The foreground's peaks have changed since this entry was added;"
                                         " call drf_add_foreground again to take them.";
    }
    entries.push_back( std::move(e) );
  }//for( loop over entries )
  result["entries"] = std::move( entries );

  result["drf_response"] = response_description( *ws );
  result["peak_shape"] = peak_shape_json( *ws );
  if( WorkspaceHolder * const holder = workspace_holder( interspec, false ) )
  {
    const McRun &run = holder->m_mcRun;
    if( run.running )
      result["monte_carlo_run"] = "running: " + std::to_string( run.progress->nodesDone.load() ) + " of "
                                  + std::to_string( run.progress->nodesTotal.load() ) + " nodes (" + run.madeWith
                                  + "); drf_generate_mc_response waits for it, or stops it";
    else if( !run.lastResult.is_null() && (!run.lastResultGiven || (run.lastResult.value( "status", string() ) != "done")) )
      result["monte_carlo_run"] = "ended (" + run.lastResult.value( "status", string() )
                                  + "): drf_generate_mc_response gives its result";
  }

  if( fit )
  {
    json f = json::object();
    f["efficiency_terms"] = fit->results.eff.coefs.size();
    f["chi2"] = num( fit->results.eff.chi2, 4 );
    f["dof"] = fit->results.eff.dof;
    f["points_fit"] = fit->numFitPoints;
    f["points_not_fit"] = fit->numOtherPoints;
    f["energy_range_keV"] = { num( fit->results.lowerEnergy, 5 ), num( fit->results.upperEnergy, 5 ) };
    if( fit->summing )
      f["summing_corrected_resolving_time_us"] = num( fit->summing->resolvingTime / (1.0E-6*PhysicalUnits::second), 4 );
    result["fit"] = std::move( f );
  }else
  {
    result["fit"] = ws->entries().empty() ? "none" : "none, or out of date: call drf_fit";
  }

  // What drf_fit fits with, for what is not given it
  if( !ws->entries().empty() )
    result["fit_options"] = fit_options_json( ws->fitOptions() );

  return result;
}//executeList(...)


static nlohmann::json executeUpdateSource( const nlohmann::json &params, InterSpec *interspec )
{
  check_fields( params, source_fields( { "entry", "nuclide" } ), "drf_update_source" );

  Workspace &ws = existing_workspace( interspec );
  const int entry_id = entry_id_param( params, ws );
  const Workspace::Entry * const entry = ws.entry( entry_id );
  assert( entry );

  vector<Workspace::SourceSpec> sources = entry->sources;
  if( sources.empty() )
    throw runtime_error( "Entry " + std::to_string(entry_id) + " has no sources." );

  // Which of its sources
  size_t which = 0;
  const string nuc_name = string_param( params, "nuclide" );
  if( nuc_name.empty() )
  {
    if( sources.size() > 1 )
      throw runtime_error( "Entry " + std::to_string(entry_id) + " has more than one source: give the 'nuclide'." );
  }else
  {
    const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
    const SandiaDecay::Nuclide * const nuc = db ? db->nuclide( nuc_name ) : nullptr;
    const vector<Workspace::SourceSpec>::const_iterator pos = std::find_if( begin(sources), end(sources),
                         [nuc]( const Workspace::SourceSpec &s ){ return nuc && (s.nuclide == nuc); } );
    if( pos == end(sources) )
      throw runtime_error( "Entry " + std::to_string(entry_id) + " has no " + nuc_name + " source." );
    which = static_cast<size_t>( pos - begin(sources) );
  }

  // The nuclide says which source; it is not something to change (the peaks are of it)
  json fields = params;
  fields.erase( "nuclide" );
  fields.erase( "entry" );
  for( json::iterator iter = fields.begin(); iter != fields.end(); )  //client bookkeeping, and nothing given
    iter = (SpecUtils::starts_with( iter.key(), "_" ) || iter->is_null()) ? fields.erase( iter ) : std::next( iter );
  if( fields.empty() )
    throw runtime_error( "Give what to change: activity, activity_uncertainty, coverage_factor,"
                         " reference_date, age_at_reference, distance, distance_uncertainty, shielding, or note." );

  // Only what is given changes; the rest of the source stays as it was described
  read_source_fields( fields, sources[which], false );
  check_source_complete( sources[which] );

  json changed = json::array();
  for( json::const_iterator iter = fields.begin(); iter != fields.end(); ++iter )
    changed.push_back( iter.key() );

  ws.setSources( entry_id, sources );

  const Workspace::Computed computed = ws.compute( ws.fitOptions().airAttenuation );
  json result = entry_json( ws, *ws.entry( entry_id ), computed, true );
  result["changed"] = std::move( changed );
  result["note"] = "Only the fields given were changed.  The efficiency points were recomputed; call"
                   " drf_fit to fit the curve again.";

  return result;
}//executeUpdateSource(...)


static nlohmann::json executeRemove( const nlohmann::json &params, InterSpec *interspec )
{
  check_fields( params, { "entries", "all" }, "drf_remove" );

  Workspace &ws = existing_workspace( interspec );

  json result = json::object();

  if( bool_param( params, "all" ).value_or( false ) )
  {
    const size_t num = ws.entries().size();
    ws.clear();
    result["removed_entries"] = num;
    result["note"] = "The DRF workspace was cleared: its entries, detector description, and fit.";
    if( WorkspaceHolder * const holder = workspace_holder( interspec, false ) )
    {
      if( mc_cancel_if_stale( *holder ) )
        result["monte_carlo_run"] = "The Monte Carlo run in progress was stopped.";

      // (its call is answered, that it was not applied, when the fit notices)
      if( holder->m_peakShapeCancel )
        holder->m_peakShapeCancel->store( true );
    }
    return result;
  }

  const json * const ids = find( params, "entries" );
  if( !ids || !ids->is_array() || ids->empty() )
    throw runtime_error( "Give the 'entries' to remove (their ids, see drf_list), or 'all': true to clear"
                         " the whole workspace." );

  const set<int> to_remove = entry_ids( ws, *ids, "entries" );  //throws before anything is removed

  for( const int entry_id : to_remove )
    ws.removeEntry( entry_id );

  result["removed_entries"] = to_remove;
  result["workspace_entries"] = ws.entries().size();

  return result;
}//executeRemove(...)


static nlohmann::json executeFit( const nlohmann::json &params, InterSpec *interspec )
{
  check_fields( params, { "efficiency_terms", "energy_units", "fwhm_form", "fwhm_terms", "air_attenuation",
                          "fit_entries", "exclude_entries", "exclude_points", "summing_correction",
                          "resolving_time_us", "fit_resolving_time" }, "drf_fit" );

  Workspace &ws = existing_workspace( interspec );
  if( ws.entries().empty() )
    throw runtime_error( "There are no calibration spectra in the DRF workspace: add them with drf_add_foreground." );

  // What is not given stays as the workspace has it: the last fit's options, or a loaded file's
  Workspace::FitOptions options = ws.fitOptions();

  if( const optional<double> terms = number_param( params, "efficiency_terms" ) )
  {
    options.efficiencyTerms = static_cast<int>( std::lround( *terms ) );  //0: the default for the points
    if( (options.efficiencyTerms < 0) || (options.efficiencyTerms > 8) )
      throw runtime_error( "efficiency_terms must be from 1 to 8 (0 for the default)." );
  }

  const string units = SpecUtils::to_lower_ascii_copy( string_param( params, "energy_units" ) );
  if( !units.empty() && (units != "mev") && (units != "kev") )
    throw runtime_error( "energy_units must be MeV or keV." );
  if( !units.empty() )
    options.efficiencyInMeV = (units == "mev");

  const string fwhm_form = string_param( params, "fwhm_form" );
  if( !fwhm_form.empty() )
    options.fwhmForm = fwhm_form_from_name( fwhm_form );

  if( const optional<double> terms = number_param( params, "fwhm_terms" ) )
    options.sqrtTerms = static_cast<int>( std::lround( *terms ) );

  if( const optional<bool> air = bool_param( params, "air_attenuation" ) )
    options.airAttenuation = *air;

  // The coincidence-summing correction of the points, and its pile-up resolving time
  if( const optional<bool> summing = bool_param( params, "summing_correction" ) )
    options.summing.enabled = *summing;
  if( const optional<bool> fit_tau = bool_param( params, "fit_resolving_time" ) )
    options.summing.fitResolvingTime = *fit_tau;
  if( const optional<double> tau_us = number_param( params, "resolving_time_us" ) )
  {
    if( !(*tau_us >= 0.0) || (*tau_us > 50.0) )
      throw runtime_error( "resolving_time_us must be from 0 (none) to 50 microseconds." );
    options.summing.resolvingTime = (*tau_us) * 1.0E-6 * PhysicalUnits::second;
  }

  // Which entries are fit to: either list replaces what was chosen; an empty one means all of them
  const json * const fit_entries = find( params, "fit_entries" );
  const json * const exclude_entries = find( params, "exclude_entries" );
  if( fit_entries && exclude_entries )
    throw runtime_error( "Give fit_entries or exclude_entries, not both." );
  if( fit_entries || exclude_entries )
  {
    const set<int> ids = entry_ids( ws, fit_entries ? *fit_entries : *exclude_entries,
                                    fit_entries ? "fit_entries" : "exclude_entries" );
    options.onlyEntries.reset();
    options.excludedEntries.clear();
    if( fit_entries && !ids.empty() )
      options.onlyEntries = ids;  //so an entry added later is not fit to, until asked for
    else if( exclude_entries )
      options.excludedEntries = ids;
  }//if( the entries fit to are given )

  if( const json * const exclude_points = find( params, "exclude_points" ) )
  {
    if( !exclude_points->is_array() )
      throw runtime_error( "'exclude_points' must be an array of {entry, energy_keV}." );
    options.excludedPoints.clear();
    for( const json &pt : *exclude_points )
    {
      check_fields( pt, { "entry", "energy_keV" }, "an exclude_points item" );
      const optional<double> id = number_param( pt, "entry" );
      const optional<double> energy = number_param( pt, "energy_keV" );
      if( !id || !energy )
        throw runtime_error( "Each of 'exclude_points' needs its 'entry' and 'energy_keV'." );
      if( *id != std::round( *id ) )
        throw runtime_error( "An exclude_points 'entry' must be an entry id (see drf_list)." );
      Workspace::FitOptions::ExcludedPoint ex;
      ex.entry = static_cast<int>( std::lround( *id ) );
      ex.energy = *energy;
      entry_index( ws, ex.entry );
      options.excludedPoints.push_back( ex );
    }
  }//if( exclude_points )

  const Workspace::Fit &fit = ws.fit( options );
  const MakeDrfCalc::FitResults &results = fit.results;

  json result = json::object();
  json warnings = json::array();
  for( const string &w : fit.warnings )
    warnings.push_back( w );

  // Entries a kept fit_entries leaves out - ones added since it was given, say
  if( !fit_entries && options.onlyEntries )
  {
    string left_out;
    for( const Workspace::Entry &entry : ws.entries() )
    {
      if( !options.onlyEntries->count( entry.id ) )
        left_out += (left_out.empty() ? "" : ", ") + std::to_string( entry.id );
    }
    if( !left_out.empty() )
      warnings.push_back( "fit_entries, as given before, leaves entries " + left_out + " out of the fit;"
                          " give fit_entries (or an empty array, for every entry) to change it." );
  }//if( fit_entries was kept from before )

  for( const Workspace::FitOptions::ExcludedPoint &ex : fit.unmatchedExclusions )
  {
    char energy[32] = { '\0' };
    snprintf( energy, sizeof(energy), "%.7g", ex.energy );
    warnings.push_back( "exclude_points: entry " + std::to_string( ex.entry ) + " has no efficiency point within"
                        " 0.5 keV of " + string( energy ) + " keV, so nothing was left out for it (see the energies"
                        " of the points table)." );
  }

  // The efficiency curve
  json eff = json::object();
  eff["equation"] = "intrinsic_efficiency(E) = exp( c0 + c1*ln(x) + c2*ln(x)^2 + ... ), x = E in "
                    + string( results.effInMeV ? "MeV" : "keV" );
  eff["coefficients"] = coefficients_json( results.eff.coefs, 9 );
  eff["uncertainties"] = coefficients_json( results.eff.uncerts, 3 );
  eff["chi2"] = num( results.eff.chi2, 5 );
  eff["dof"] = results.eff.dof;
  if( results.eff.dof > 0 )
    eff["chi2_per_dof"] = num( results.eff.chi2 / results.eff.dof, 4 );
  if( results.eff.birgeScale > 1.0 )
    eff["uncertainties_inflated_by"] = num( std::sqrt( results.eff.birgeScale ), 4 );
  eff["points_fit"] = fit.numFitPoints;
  eff["points_not_fit"] = fit.numOtherPoints;
  eff["calibrated_energy_range_keV"] = { num( results.lowerEnergy, 6 ), num( results.upperEnergy, 6 ) };
  eff["footing"] = (fit.geometry.geometry ? "full geometry" : "flat disk of the given diameter");
  eff["drf_response"] = response_description( ws );
  if( fit.geometry.efficiencyMultiple != 1.0 )
    eff["efficiency_multiple"] = num( fit.geometry.efficiencyMultiple, 6 );
  result["efficiency"] = std::move( eff );
  result["fit_options"] = fit_options_json( options );

  // The FWHM
  if( !results.fwhm.coefs.empty() )
  {
    json fwhm = json::object();
    fwhm["form"] = fwhm_form_name( results.fwhmForm );
    fwhm["coefficients"] = coefficients_json( results.fwhm.coefs, 7 );
    fwhm["uncertainties"] = coefficients_json( results.fwhm.uncerts, 3 );
    fwhm["chi2"] = num( results.fwhm.chi2, 5 );
    fwhm["dof"] = results.fwhm.dof;
    json at = json::object();
    for( const float energy : { 59.5f, 122.0f, 661.7f, 1332.5f } )
    {
      if( (energy >= 0.5f*results.lowerEnergy) && (energy <= 1.5f*results.upperEnergy) )
        at[SpecUtils::printCompact( energy, 5 ) + " keV"]
            = num( DetectorPeakResponse::peakResolutionFWHM( energy, results.fwhmForm, results.fwhm.coefs ), 4 );
    }
    fwhm["fwhm_keV_at"] = std::move( at );
    result["fwhm"] = std::move( fwhm );
  }else
  {
    result["fwhm"] = "not fit";
  }

  // The DRF this makes, to compare each point with what it gives at the point's own distance
  shared_ptr<const DetectorPeakResponse> drf;
  try
  {
    drf = ws.assembleDrf( "workspace fit", "" );
    const double rel_eff = drf->relativeEfficiencyIeee325();
    if( rel_eff > 0.0 )
      result["relative_efficiency_ieee325_percent"] = num( rel_eff, 4 );
  }catch( std::exception &e )
  {
    warnings.push_back( "The detector efficiency function could not be assembled from this fit: " + string(e.what()) );
  }

  // How the Monte Carlo response was corrected to the points: the lines' scatter it allowed for
  const shared_ptr<const ceelo::DetectorResponse> response = drf ? drf->ceeloResponse() : nullptr;
  if( response && !response->grounding.empty() && !response->grounding.curve_derived )
  {
    const ceelo::GroundingBlock &grounding = response->grounding;
    const ceelo::GroundingOptions bounds = CeeLoUtils::measuredPointGroundingOptions();
    const double tau = grounding.line_frac_sigma;

    json correction = json::object();
    correction["line_scatter_percent"] = num( 100.0*tau, 3 );
    correction["line_scatter_bounds_percent"] = { num( 100.0*bounds.min_line_frac_sigma, 3 ),
                                                  num( 100.0*bounds.max_line_frac_sigma, 3 ) };
    string note = "Added in quadrature to each point's uncertainty when the Monte Carlo response was corrected"
                  " to the points: how far the lines scatter beyond their counting and certificate uncertainties"
                  " (emission probabilities, peak areas, summing, structure the correction cannot follow),"
                  " estimated from the points within 3 sigma of the correction.";
    if( tau <= 1.0001*bounds.min_line_frac_sigma )
      note += "  At its lower bound: the points agree to within their uncertainties, or are too few to show more.";
    else if( tau >= 0.9999*bounds.max_line_frac_sigma )
      note += "  At its upper bound: the points scatter more than this - look at those far from the DRF"
              " (measured_over_drf), and leave out the ones that are not what they seem (exclude_points).";
    correction["note"] = note;

    // The points too far from the correction to count toward the scatter (they are still fit to)
    map<string,pair<int,string>> by_key;  //source key -> {entry, nuclide}
    for( const Workspace::Point &point : fit.computed.points )
    {
      const Workspace::Entry * const entry = ws.entry( point.entry );
      if( entry && (point.source < entry->sources.size()) )
      {
        const SandiaDecay::Nuclide * const nuc = entry->sources[point.source].nuclide;
        by_key[point.point.measured.sourceKey] = { point.entry, nuc ? nuc->symbol : string() };
      }
    }

    json aside = json::array();
    for( const ceelo::GroundingPoint &gp : grounding.points )
    {
      if( !gp.scatter_outlier )
        continue;
      json p = json::object();
      const auto pos = by_key.find( gp.source_key );
      if( pos != end(by_key) )
      {
        p["entry"] = pos->second.first;
        p["nuclide"] = pos->second.second;
      }
      p["energy_keV"] = num( gp.energy_keV, 6 );
      p["distance_cm"] = num( gp.distance_cm, 5 );
      aside.push_back( std::move(p) );
    }//for( loop over the points the response was corrected to )

    if( !aside.empty() )
      correction["points_not_counted_for_scatter"] = std::move( aside );
    result["monte_carlo_correction"] = std::move( correction );
  }//if( the DRF has a Monte Carlo response corrected to measured points )

  // Each point against the curve
  struct Stats
  {
    size_t n = 0;
    double sum_w = 0.0, sum_wres = 0.0, sum_pull2 = 0.0, max_abs_pull = 0.0;
    double sum_w_drf = 0.0, sum_w_drf_ratio = 0.0;
  };//struct Stats
  map<pair<int,string>,Stats> stats;  //by entry and nuclide

  json rows = json::array();
  for( const Workspace::Point &point : fit.computed.points )
  {
    if( point.point.status != MakeDrfCalc::PeakPoint::Status::Used )
      continue;

    const Workspace::Entry * const entry = ws.entry( point.entry );
    assert( entry );
    const Workspace::SourceSpec &spec = entry->sources.at( point.source );
    const MakeDrfCalc::EffResidual &res = point.data.residual;
    const MeasuredEffPoint &measured = point.point.measured;

    json drf_ratio = json();
    if( drf && (measured.distance > 0.0f) )
    {
      const DetectorPeakResponse::EffEval eval = drf->efficiencyEval( measured.energy, measured.distance );
      if( eval.value > 0.0 )
        drf_ratio = num( measured.efficiency / eval.value, 5 );
    }

    json row = json::array();
    row.push_back( point.entry );
    row.push_back( spec.nuclide ? spec.nuclide->symbol : string() );
    row.push_back( num( point.point.energy, 6 ) );
    row.push_back( num( measured.distance / PhysicalUnits::cm, 5 ) );
    row.push_back( point.inFit );
    row.push_back( point.excludedWhy );
    row.push_back( num( res.measured, 5 ) );
    row.push_back( num( res.fit, 5 ) );
    row.push_back( res.valid() ? num( 100.0*res.relative, 3 ) : json() );
    row.push_back( res.valid() ? num( 100.0*res.relativeUncert, 3 ) : json() );
    row.push_back( num( res.pull, 3 ) );
    row.push_back( drf_ratio );
    if( fit.summing )
    {
      const MakeDrfCalc::SummingFactor &sf = point.summing;
      row.push_back( sf.computed ? num( sf.factor, 5 ) : json() );
      row.push_back( sf.cascadeComputed ? num( sf.cascadeOut, 5 ) : json() );
      row.push_back( sf.cascadeComputed ? num( sf.cascadeIn, 4 ) : json() );
      row.push_back( sf.computed ? num( sf.pileupLoss, 5 ) : json() );
      row.push_back( sf.computed ? num( sf.randomSumIn, 4 ) : json() );
    }
    rows.push_back( std::move(row) );

    if( res.valid() )
    {
      Stats &s = stats[{point.entry, spec.nuclide ? spec.nuclide->symbol : string()}];
      const double w = (res.relativeUncert > 0.0) ? 1.0/(res.relativeUncert*res.relativeUncert) : 0.0;
      ++s.n;
      s.sum_w += w;
      s.sum_wres += w * res.relative;
      if( std::isfinite( res.pull ) )
      {
        s.sum_pull2 += res.pull * res.pull;
        s.max_abs_pull = std::max( s.max_abs_pull, fabs( res.pull ) );
      }
      if( drf_ratio.is_number() )
      {
        s.sum_w_drf += w;
        s.sum_w_drf_ratio += w * drf_ratio.get<double>();
      }
    }//if( res.valid() )
  }//for( loop over points )

  vector<string> columns{ "entry", "nuclide", "energy_keV", "distance_cm", "in_fit", "not_fit_because",
                          "measured_intrinsic_eff", "curve_intrinsic_eff", "residual_pct", "residual_uncert_pct",
                          "pull", "measured_over_drf" };
  string points_note = "residual_pct, pull: against the fitted curve.  measured_over_drf: against the DRF itself,"
                       " at the point's energy and distance.";
  if( fit.summing )
  {
    columns.insert( end(columns), { "summing_factor", "cascade_out", "cascade_in", "pileup_loss", "random_sum_in" } );
    points_note += "  The efficiencies are corrected for coincidence summing: each was divided by summing_factor"
                   " = (cascade_out + cascade_in) x pileup_loss + random_sum_in, its peak as measured over what the"
                   " line alone would give (null where it was not corrected; cascade parts null where cascade summing"
                   " was not computed).";
  }
  result["points"] = {
    {"columns", columns},
    {"rows", std::move(rows)},
    {"notes", points_note}
  };

  // The coincidence-summing correction as a whole
  if( fit.summing )
  {
    const MakeDrfCalc::SummingResult &sr = *fit.summing;
    const double us = 1.0E-6 * PhysicalUnits::second;
    json summing = json::object();
    if( sr.resolvingTime > 0.0 )
    {
      summing["resolving_time_us"] = num( sr.resolvingTime / us, 4 );
      if( sr.resolvingTimeUncert > 0.0 )
        summing["resolving_time_uncert_us"] = num( sr.resolvingTimeUncert / us, 3 );
      summing["resolving_time_from"] = sr.resolvingTimeFit
              ? ("fit to " + std::to_string( sr.numSumPeaks ) + " sum peak(s) in " + std::to_string( sr.numSumPeakSpectra )
                 + " entr" + string( (sr.numSumPeakSpectra == 1) ? "y" : "ies" ))
              : string( "entered" );
      summing["note"] = "The DRF carries this resolving time; the Activity/Shielding fit uses it for random summing"
                        " when none is entered there.";
    }else
    {
      summing["resolving_time_us"] = json();
      summing["note"] = "Random (pile-up) summing was not corrected for: no resolving time (give resolving_time_us,"
                        " or mark sum peaks in the spectra and fit_resolving_time).";
    }
    // The range over the points fit to: a point only compared with the curve can be far off (a weak line
    //  close in that summing nearly makes, say), and is in the points table
    double min_factor = 1.0, max_factor = 1.0;
    bool any_factor = false;
    for( const Workspace::Point &point : fit.computed.points )
    {
      if( !point.inFit || !point.summing.computed )
        continue;
      min_factor = any_factor ? std::min( min_factor, point.summing.factor ) : point.summing.factor;
      max_factor = any_factor ? std::max( max_factor, point.summing.factor ) : point.summing.factor;
      any_factor = true;
    }
    summing["factor_range_of_points_fit"] = { num( min_factor, 5 ), num( max_factor, 5 ) };
    if( !sr.warnings.empty() )
      summing["notes"] = sr.warnings;
    result["summing_correction"] = std::move( summing );
  }//if( fit.summing )

  // Per source of each entry: how its points sit, on average
  json summary = json::array();
  for( const std::pair<const pair<int,string>,Stats> &entry_stats : stats )
  {
    const int entry_id = entry_stats.first.first;
    const Stats &s = entry_stats.second;
    const Workspace::Entry * const entry = ws.entry( entry_id );
    assert( entry );

    json row = json::object();
    row["entry"] = entry_id;
    row["file"] = entry->fileName;
    row["nuclide"] = entry_stats.first.second;
    const vector<Workspace::SourceSpec>::const_iterator src_pos = std::find_if( begin(entry->sources), end(entry->sources),
            [&]( const Workspace::SourceSpec &sp ){ return sp.nuclide && (sp.nuclide->symbol == entry_stats.first.second); } );
    if( src_pos != end(entry->sources) )
      row["distance"] = length_text( src_pos->distance );
    row["in_fit"] = options.entryInFit( entry_id );
    row["points"] = s.n;
    if( s.sum_w > 0.0 )
      row["weighted_mean_residual_pct"] = num( 100.0 * s.sum_wres / s.sum_w, 3 );
    if( s.n )
      row["rms_pull"] = num( std::sqrt( s.sum_pull2 / s.n ), 3 );
    row["max_abs_pull"] = num( s.max_abs_pull, 3 );
    if( s.sum_w_drf > 0.0 )
      row["weighted_mean_measured_over_drf"] = num( s.sum_w_drf_ratio / s.sum_w_drf, 5 );
    summary.push_back( std::move(row) );
  }//for( loop over the sources of the entries )
  result["by_source"] = std::move( summary );

  // Sources whose problems kept them out
  for( size_t i = 0; i < ws.entries().size(); ++i )
  {
    const Workspace::Entry &entry = ws.entries()[i];
    for( size_t j = 0; j < entry.sources.size(); ++j )
    {
      const Workspace::EntrySource &src = fit.computed.sources.at(i).at(j);
      if( !src.error.empty() )
        warnings.push_back( "Entry " + std::to_string(entry.id) + " " + (entry.sources[j].nuclide ? entry.sources[j].nuclide->symbol : string("source"))
                            + " was not used: " + src.error );
    }
  }//for( loop over entries )

  // Nothing in this fit corrects for coincidence summing; say so where it is likely to matter
  {
    set<string> close_sources;
    for( const Workspace::Entry &entry : ws.entries() )
    {
      for( const Workspace::SourceSpec &spec : entry.sources )
      {
        if( !spec.nuclide || !options.entryInFit( entry.id ) || (spec.distance > 15.0*PhysicalUnits::cm) )
          continue;
        for( const char * const cascade : { "Co60", "Eu152", "Ba133", "Na22", "Y88", "Eu154", "Cs134", "Bi207",
                                            "Th228", "Th232", "Ra226", "U232", "Co56", "Se75", "Ho166m" } )
        {
          if( spec.nuclide->symbol == cascade )
            close_sources.insert( spec.nuclide->symbol + " at " + length_text( spec.distance ) );
        }
      }
    }//for( loop over entries )

    if( !close_sources.empty() && !options.summing.enabled )
    {
      string list;
      for( const string &s : close_sources )
        list += (list.empty() ? "" : ", ") + s;
      warnings.push_back( "True-coincidence (cascade) summing is NOT corrected for.  It lowers the peaks of"
                          " nuclides that emit gammas in cascade when the source is close to the detector,"
                          " and is in this fit for: " + list + ".  Compare their points with single-gamma"
                          " nuclides (Cs137, Mn54, Am241) and with the same nuclide farther away, or correct"
                          " for it (summing_correction: true; needs a Monte Carlo response)." );
    }
  }

  if( (results.eff.dof > 0) && ((results.eff.chi2 / results.eff.dof) > 3.0) )
    warnings.push_back( "chi2/dof is well above 1: the points scatter more than their uncertainties allow."
                        "  Look at drf_chart_image and the pulls for a source whose activity, date, or"
                        " distance is off, or for peaks that are not what they are assigned to." );

  if( !warnings.empty() )
    result["warnings"] = std::move( warnings );

  return result;
}//executeFit(...)


/** Images of the efficiency fit, and of the detector geometry; `callback` is called once, on the
 session thread, possibly before these return. */
static void executeChartImage( const nlohmann::json &params, InterSpec *interspec,
                        SharedTool::AsyncCallback callback )
{
  check_fields( params, { "format", "max_size", "show_fwhm" }, "drf_chart_image" );

  Workspace &ws = existing_workspace( interspec );

  bool refit = false;
  const Workspace::Fit &fit = ws.currentFit( &refit );

  shared_ptr<MakeDrfChart::FitImageInput> input = make_shared<MakeDrfChart::FitImageInput>();
  input->fit = fit.results;
  input->geometry = fit.geometry;
  for( const Workspace::Point &point : fit.computed.points )
  {
    if( point.point.status == MakeDrfCalc::PeakPoint::Status::Used )
      input->points.push_back( point.data );
  }
  input->showFwhm = bool_param( params, "show_fwhm" ).value_or( true );
  input->showUnusedPoints = true;
  input->theme = nullptr;  //the default (light) colors: an image to be read, whatever the app's theme
  input->margin = 16.0;

  const string format = image_format( params );
  int width = 0, height = 0;
  image_size( params, 1200, 750, width, height );

  json extra = json::object();
  extra["points_fit"] = fit.numFitPoints;
  extra["points_not_fit"] = fit.numOtherPoints;
  if( refit )
    extra["fit_recomputed"] = "The workspace had changed since the last fit, so it was fit again with the"
                              " same options.";

  const string description = "Efficiency fit: the curve and its points (filled: fit to; hollow: not),"
                             " with the residuals beneath" + string( input->showFwhm ? ", and the FWHM" : "" );

  interspec->renderPaintedImage( width, height, format, Wt::WColor( 255, 255, 255 ),
      [input]( Wt::WPaintDevice &device ){ MakeDrfChart::paintFitImage( device, *input ); },
      image_result_callback( std::move(callback), description, extra ) );
}//executeChartImage(...)


static void executeGeometryImage( const nlohmann::json &params, InterSpec *interspec,
                           SharedTool::AsyncCallback callback )
{
  check_fields( params, { "format", "max_size", "dimensions", "legend" }, "drf_geometry_image" );

  Workspace &ws = existing_workspace( interspec );

  const shared_ptr<const ceelo::GeometryDescriptor> descriptor = ws.geometry().descriptor;
  if( !descriptor )
    throw runtime_error( ws.geometry().defined()
          ? "The detector is described by its diameter only, so there is no geometry to draw."
          : "The detector has not been described: call drf_set_detector_geometry." );

  DetectorGeometryDiagram::ImageOptions options;
  options.theme = nullptr;
  options.dimensions = bool_param( params, "dimensions" ).value_or( true );
  options.legend = bool_param( params, "legend" ).value_or( true );

  const string format = image_format( params );
  int width = 0, height = 0;
  image_size( params, 1000, 800, width, height );

  const string description = "Cross-section of the detector as described: the source side (front face) is at"
                             " the top";

  interspec->renderPaintedImage( width, height, format, Wt::WColor( 255, 255, 255 ),
      [descriptor, options]( Wt::WPaintDevice &device ){
        DetectorGeometryDiagram::paintImage( device, *descriptor, options );
      },
      image_result_callback( std::move(callback), description, json::object() ) );
}//executeGeometryImage(...)


static string response_description( const Workspace &ws )
{
  if( !ws.geometry().descriptor )
    return "none: the detector is a flat disk of the given diameter, the same at every distance";

  const Workspace::McResponse * const mc = ws.mcResponse();
  if( !mc || !mc->response )
    return "instant: the fitted curve carried to other distances and angles through the geometry, with no"
           " Monte Carlo (drf_generate_mc_response makes one)";

  return "Monte Carlo (" + mc->madeWith + ")"
         + string( mc->response->grounding.empty() ? "; as the geometry alone gives it, not corrected to the measured points"
                                                   : "; corrected to the points this fit is of" );
}//response_description(...)


/** The options of a fit, as the arguments of `drf_fit` that would make it again. */
static json fit_options_json( const Workspace::FitOptions &options )
{
  json answer = json::object();
  if( options.efficiencyTerms > 0 )
    answer["efficiency_terms"] = options.efficiencyTerms;
  answer["energy_units"] = options.efficiencyInMeV ? "MeV" : "keV";
  answer["fwhm_form"] = fwhm_form_name( options.fwhmForm );
  if( (options.fwhmForm == DetectorPeakResponse::kSqrtPolynomial) && (options.sqrtTerms > 0) )
    answer["fwhm_terms"] = options.sqrtTerms;
  answer["air_attenuation"] = options.airAttenuation;
  if( options.onlyEntries )
    answer["fit_entries"] = vector<int>( begin(*options.onlyEntries), end(*options.onlyEntries) );
  if( !options.excludedEntries.empty() )
    answer["exclude_entries"] = vector<int>( begin(options.excludedEntries), end(options.excludedEntries) );
  if( !options.excludedPoints.empty() )
  {
    json points = json::array();
    for( const Workspace::FitOptions::ExcludedPoint &ex : options.excludedPoints )
      points.push_back( { {"entry", ex.entry}, {"energy_keV", num( ex.energy, 7 )} } );
    answer["exclude_points"] = std::move( points );
  }

  answer["summing_correction"] = options.summing.enabled;
  if( options.summing.enabled )
  {
    answer["fit_resolving_time"] = options.summing.fitResolvingTime;
    if( options.summing.resolvingTime > 0.0 )
      answer["resolving_time_us"] = num( options.summing.resolvingTime / (1.0E-6*PhysicalUnits::second), 5 );
  }

  return answer;
}//fit_options_json(...)


/** Whether the start of the file at `path` contains `signature` - i.e., it is a file of the kind
 #executeSave writes, so may be replaced by it. */
static bool file_starts_with_signature( const string &path, const string &signature )
{
#ifdef _WIN32
  std::ifstream file( SpecUtils::convert_from_utf8_to_utf16( path ).c_str(), std::ios::in | std::ios::binary );
#else
  std::ifstream file( path.c_str(), std::ios::in | std::ios::binary );
#endif
  if( !file.is_open() )
    return false;

  string start( 2048, '\0' );
  file.read( &start[0], static_cast<std::streamsize>( start.size() ) );
  start.resize( static_cast<size_t>( file.gcount() ) );
  return (start.find( signature ) != string::npos);
}//file_starts_with_signature(...)


/** Writes `data` to `path` by way of a temporary file in the same directory, renamed into place: an
 interrupted write never leaves a partial file, and a symbolic link at `path` is replaced rather than
 written through. */
static void write_file_replacing( const string &path, const string &data )
{
  const string tmp_path = SpecUtils::temp_file_name( SpecUtils::filename( path ), SpecUtils::parent_path( path ) );
  {
#ifdef _WIN32
    std::ofstream file( SpecUtils::convert_from_utf8_to_utf16( tmp_path ).c_str(),
                        std::ios::out | std::ios::binary | std::ios::trunc );
#else
    std::ofstream file( tmp_path.c_str(), std::ios::out | std::ios::binary | std::ios::trunc );
#endif
    if( file.is_open() )
      file.write( data.data(), static_cast<std::streamsize>( data.size() ) );
    file.close();
    if( !file )
    {
      SpecUtils::remove_file( tmp_path );
      throw runtime_error( "could not write" );
    }
  }

  // (SpecUtils::rename_file wont replace a file; removing a symbolic link removes the link only.)
  if( (SpecUtils::is_file( path ) && !SpecUtils::remove_file( path ))
      || !SpecUtils::rename_file( tmp_path, path ) )
  {
    SpecUtils::remove_file( tmp_path );
    throw runtime_error( "could not replace the existing file" );
  }
}//write_file_replacing(...)


/** Writes the detector response (as InterSpec's XML), the N42 file that records the
 characterization, and/or the CSV summary; and can add the response to the user's stored ones,
 and make it the session's.

 The tool's arguments may come from a prompt-injected LLM, and outside the multi-session server it
 can write anywhere the user can - so each file must have its kind's extension (no shell profile,
 key file, or executable), and only a file of the same kind (one InterSpec wrote) is ever replaced.
 */
static nlohmann::json executeSave( const nlohmann::json &params, InterSpec *interspec )
{
  check_fields( params, { "name", "description", "n42_path", "drf_xml_path", "csv_path", "overwrite",
                          "add_to_library", "make_active" }, "drf_save" );

  Workspace &ws = existing_workspace( interspec );

  const string name = SpecUtils::trim_copy( string_param( params, "name" ) );
  const string description = SpecUtils::trim_copy( string_param( params, "description" ) );
  if( name.empty() )
    throw runtime_error( "The detector efficiency function needs a 'name'." );

  const bool overwrite = bool_param( params, "overwrite" ).value_or( false );
  const bool add_to_library = bool_param( params, "add_to_library" ).value_or( false );
  const bool make_active = bool_param( params, "make_active" ).value_or( false );

  // Where each file goes; nothing is written unless all of them can be
  struct Output
  {
    const char *param;
    const char *kind;
    vector<string> extensions;  // lower case; the file name must end in one
    string signature;           // in the start of every file of this kind (see #file_starts_with_signature)
    string given, resolved, data;
  };//struct Output

  vector<Output> outputs;
  for( const Output &spec : vector<Output>{
         {"n42_path", "N42 file recording the characterization", {".n42", ".xml"}, "RadInstrumentData", "", "", ""},
         {"drf_xml_path", "detector efficiency function (InterSpec XML)", {".xml"}, "<DetectorPeakResponse", "", "", ""},
         {"csv_path", "CSV summary", {".csv"}, "# Detector Response Function generated by InterSpec", "", "", ""} } )
  {
    Output output = spec;
    output.given = string_param( params, output.param );
    if( output.given.empty() )
      continue;

    const string what = "'" + string(output.param) + "'";

    const string filename = SpecUtils::filename( output.given );
    const bool good_extension = std::any_of( begin(output.extensions), end(output.extensions),
                            [&filename]( const string &ext ){
                              return (filename.size() > ext.size()) && SpecUtils::iends_with( filename, ext );
                            } );
    if( !good_extension )
    {
      string allowed;
      for( size_t i = 0; i < output.extensions.size(); ++i )
        allowed += (i ? " or " : "") + output.extensions[i];
      throw runtime_error( what + " must be a file name ending in " + allowed + "." );
    }

    // A ':' in the name would be a Windows alternate data stream (e.g. "run.bat:x.csv") - of some other file
    if( filename.find( ':' ) != string::npos )
      throw runtime_error( what + " may not have a ':' in its file name." );
#if( BUILD_AS_MCP_HTTP_SERVER )
    // In the session's output directory itself: "output/../input/x" is in the session, but not there
    const string output_dir = LlmTools::resolve_client_file_path( "output" );
    output.resolved = LlmTools::resolve_client_file_path( output.given );
    if( !SpecUtils::starts_with( output.given, "output/" )
        || (SpecUtils::parent_path( output.resolved ) != output_dir) )
      throw runtime_error( what + " must be a file in the session's output directory, like \"output/<filename>\"." );
    if( !SpecUtils::is_directory( output_dir ) && !SpecUtils::create_directory( output_dir ) )
      throw runtime_error( "The session's output directory could not be made." );
#else
    if( !SpecUtils::is_absolute_path( output.given ) )
      throw runtime_error( what + " must be an absolute path." );
    output.resolved = output.given;
    if( !SpecUtils::is_directory( SpecUtils::parent_path( output.resolved ) ) )
      throw runtime_error( "The directory of " + what + " ('" + SpecUtils::parent_path( output.given )
                           + "') does not exist." );
#endif

    if( SpecUtils::is_directory( output.resolved ) )
      throw runtime_error( what + " ('" + output.given + "') is a directory: give the file to write." );

    if( SpecUtils::is_file( output.resolved ) )
    {
      if( !overwrite )
        throw runtime_error( "'" + output.given + "' already exists; give another path, or overwrite: true"
                             " to replace it." );
      if( !file_starts_with_signature( output.resolved, output.signature ) )
        throw runtime_error( "'" + output.given + "' already exists, and is not a " + string(output.kind)
                             + " InterSpec wrote, so will not be replaced; give another path." );
    }//if( SpecUtils::is_file( output.resolved ) )

    for( const Output &other : outputs )
    {
      if( other.resolved == output.resolved )
        throw runtime_error( what + " and '" + string(other.param) + "' are the same file." );
    }

    outputs.push_back( std::move(output) );
  }//for( loop over the files that can be written )

  if( outputs.empty() && !add_to_library && !make_active )
    throw runtime_error( "Nothing to do: give n42_path, drf_xml_path, and/or csv_path to write files, or"
                         " add_to_library or make_active." );

  bool refit = false;
  const Workspace::Fit &fit = ws.currentFit( &refit );
  const shared_ptr<DetectorPeakResponse> drf = ws.assembleDrf( name, description );
  if( !drf || !drf->isValid() )
    throw runtime_error( "The detector efficiency function could not be made." );

  json warnings = json::array();
  for( const string &w : fit.warnings )
    warnings.push_back( w );

  // Everything is made before anything is written
  for( Output &output : outputs )
  {
    std::ostringstream strm;
    if( string(output.param) == "n42_path" )
    {
      vector<string> file_warnings;
      const shared_ptr<SpecMeas> file = MakeDrfCalc::assembleCalFile( ws.calFileInput( drf, &file_warnings ) );
      if( !file || !file->write_2012_N42( strm ) )
        throw runtime_error( "The N42 file could not be made." );
      for( const string &w : file_warnings )
        warnings.push_back( w );
    }else if( string(output.param) == "drf_xml_path" )
    {
      rapidxml::xml_document<char> doc;
      drf->toXml( &doc, &doc );
      rapidxml::print( static_cast<std::ostream &>( strm ), doc, 0 );
    }else
    {
      MakeDrfCalc::writeCsvSummary( strm, ws.csvSummaryInput( name, description, drf ) );
    }

    output.data = strm.str();
    if( output.data.empty() )
      throw runtime_error( "The " + string(output.kind) + " could not be made." );
  }//for( Output &output : outputs )

  json files = json::array();
  for( const Output &output : outputs )
  {
    assert( output.data.find( output.signature ) < 2048 );  // what lets this file be replaced later
    try
    {
      write_file_replacing( output.resolved, output.data );
    }catch( std::exception &e )
    {
      throw runtime_error( "'" + output.given + "' could not be written (" + string( e.what() ) + ")"
                           + string( files.empty() ? "." : "; the files before it were." ) );
    }

    files.push_back( { {"path", output.given}, {"contents", output.kind}, {"bytes", output.data.size()} } );
  }//for( const Output &output : outputs )

  // After the files: one that fails here leaves them written, which the result then says
  bool added_to_library = false, made_active = false;
  try
  {
    if( add_to_library )
    {
      MakeDrf::storeDrf( interspec, drf, true, false );
      added_to_library = true;
    }
    if( make_active )
    {
      MakeDrf::storeDrf( interspec, drf, false, true );
      made_active = true;
    }
  }catch( std::exception &e )
  {
    warnings.push_back( string( "The detector efficiency function could not be " )
                        + (add_to_library && !added_to_library ? "added to the library" : "made the session's")
                        + ": " + e.what() + (files.empty() ? "" : "  The files were written.") );
  }

  json result = json::object();
  result["name"] = name;
  result["files"] = std::move( files );
  result["added_to_library"] = added_to_library;
  result["made_active"] = made_active;
  result["fit_recomputed"] = refit;

  json summary = json::object();
  summary["efficiency_terms"] = fit.results.eff.coefs.size();
  summary["chi2"] = num( fit.results.eff.chi2, 4 );
  summary["dof"] = fit.results.eff.dof;
  summary["points_fit"] = fit.numFitPoints;
  summary["energy_range_keV"] = { num( fit.results.lowerEnergy, 5 ), num( fit.results.upperEnergy, 5 ) };
  summary["full_geometry"] = static_cast<bool>( fit.geometry.geometry );
  summary["drf_response"] = response_description( ws );
  result["fit"] = std::move( summary );

  if( WorkspaceHolder * const holder = workspace_holder( interspec, false ) )
  {
    if( holder->m_mcRun.running )
      warnings.push_back( "A Monte Carlo run is in progress: what was saved does not have its response."
                          "  Save again once it is done (drf_generate_mc_response)." );
  }

  if( ws.backgrounds().size() > 1 )
    warnings.push_back( std::to_string( ws.backgrounds().size() ) + " different backgrounds were subtracted, each"
                        " from its own spectrum.  InterSpec's \"Make Detector Response\" tool subtracts the peaks of"
                        " every background of a file from every spectrum, so the N42 file may give slightly"
                        " different efficiencies when opened there." );

  if( !warnings.empty() )
    result["warnings"] = std::move( warnings );

  return result;
}//executeSave(...)


/** Replaces the workspace with what an N42 file #executeSave (or Make Detector Response) wrote. */
static nlohmann::json executeWorkspaceLoad( const nlohmann::json &params, InterSpec *interspec )
{
  if( !interspec )
    throw runtime_error( "No InterSpec session." );

  check_fields( params, { "n42_path" }, "drf_workspace_load" );

  const string path = string_param( params, "n42_path" );
  if( path.empty() )
    throw runtime_error( "The 'n42_path' of the file to load is needed." );

#if( !BUILD_AS_MCP_HTTP_SERVER )
  if( !SpecUtils::is_absolute_path( path ) )
    throw runtime_error( "'n42_path' must be an absolute path." );
#endif

  const string resolved = LlmTools::resolve_client_file_path( path );
  const string filename = SpecUtils::filename( path );
  if( !SpecUtils::is_file( resolved ) )
    throw runtime_error( "There is no file '" + path + "'." );

  SpecMeas file;
  if( !file.load_file( resolved, SpecUtils::ParserType::Auto, resolved ) )
    throw runtime_error( "'" + filename + "' could not be read as a spectrum file." );

  const MakeDrfCalc::CalFileContents contents = MakeDrfCalc::parseCalFile( file );
  if( contents.drf && contents.drf->isFixedGeometry() )
    throw runtime_error( "'" + filename + "' characterizes a fixed-geometry efficiency, which the DRF tools do"
                         " not handle; open it in InterSpec's \"Make Detector Response\" tool." );

  Workspace * const ws = workspace( interspec, true );
  assert( ws );

  // Throws, leaving the workspace as it was, if the file is not a characterization
  const vector<string> load_warnings = ws->loadCalFile( contents, file.uuid(), filename );

  // A peak shape being fit is of the spectra that were: it will not be applied
  if( WorkspaceHolder * const holder = workspace_holder( interspec, false ) )
  {
    if( holder->m_peakShapeCancel )
      holder->m_peakShapeCancel->store( true );
  }

  json warnings = json::array();
  for( const string &w : load_warnings )
    warnings.push_back( w );

  if( WorkspaceHolder * const holder = workspace_holder( interspec, false ) )
  {
    if( mc_cancel_if_stale( *holder ) )
      warnings.push_back( "The Monte Carlo run in progress was for the workspace before, so was stopped." );
  }

  // The detector, as the file's efficiency function describes it
  if( contents.drf && contents.drf->isValid() )
  {
    try
    {
      const json geometry = set_detector_geometry( json::object(), interspec, contents.drf,
                              "file '" + filename + "' (its efficiency function '" + contents.drf->name() + "')" );
      if( !geometry.value( "applied", false ) )
        warnings.push_back( "The detector description of the file could not be restored ("
                            + geometry.value( "problems", json::array() ).dump()
                            + "); describe the detector with drf_set_detector_geometry." );

      // A Monte Carlo response the file's efficiency function has is the workspace's again: a copy,
      //  through its codec, as a response is not copyable and the file's is not to be changed
      const shared_ptr<const ceelo::DetectorResponse> file_response = contents.drf->ceeloResponse();
      if( geometry.value( "applied", false ) && file_response && !contents.drf->hasImportedGrid()
          && (file_response->provenance.method != ceelo::ProductionMethod::CurveTransfer) )
      {
        try
        {
          Workspace::McResponse mc;
          mc.response = ceelo::DetectorResponse::from_xml_string( file_response->to_xml_string() );
          mc.madeWith = string( ceelo::to_string( file_response->provenance.method ) ) + ", as the file has it";
          ws->setMcResponse( std::move(mc) );
        }catch( std::exception &e )
        {
          warnings.push_back( "The Monte Carlo response of the file was not kept (" + string(e.what())
                              + "); drf_generate_mc_response makes one." );
        }
      }//if( the file has a Monte Carlo response )
    }catch( std::exception &e )
    {
      warnings.push_back( "The detector description of the file could not be restored (" + string(e.what())
                          + "); describe the detector with drf_set_detector_geometry." );
    }
  }else
  {
    warnings.push_back( "The file has no detector efficiency function, so no detector description; describe"
                        " the detector with drf_set_detector_geometry." );
  }//if( the file has a DRF ) / else

  // Points corrected for summing need a Monte Carlo response's total efficiency to be corrected
  //  again; without one (none in the file, or only its curve transfer), the workspace starts with the
  //  correction off rather than unable to fit at all
  if( ws->fitOptions().summing.enabled && !ws->mcResponse() )
  {
    Workspace::FitOptions options = ws->fitOptions();
    options.summing.enabled = false;
    ws->setFitOptions( options );
    warnings.push_back( "The file's efficiency points were corrected for coincidence summing, which needs a"
                        " Monte Carlo response of the detector; the correction is off until one is made"
                        " (drf_generate_mc_response) and drf_fit is called with summing_correction true." );
  }//if( summing, but no Monte Carlo response )

  // The fit the file's options give, and how its curve compares with the one the file has
  json comparison;
  if( ws->geometry().defined() )
  {
    try
    {
      const Workspace::Fit &fit = ws->currentFit();
      const vector<float> &coefs = fit.results.eff.coefs;
      if( contents.drf && (contents.drf->efficiencyFcnType() == DetectorPeakResponse::kExpOfLogPowerSeries) )
      {
        const vector<float> &file_coefs = contents.drf->efficiencyExpOfLogsCoeffs();
        const bool file_in_mev = (contents.drf->efficiencyEnergyUnits() > 10.0f*static_cast<float>(PhysicalUnits::keV));
        // A file with its sources recorded in full has its coefficients written exactly, so gives
        //  its curve back to rounding; one of before either is itself a few hundredths of a percent
        //  from the curve that was fit.
        const double tolerance = contents.sourcesFromItems ? 1.0E-5 : 5.0E-4;

        double max_diff = 0.0;
        bool differs = false;
        const int num_energies = 25;
        for( int i = 0; i < num_energies; ++i )
        {
          const double energy = fit.results.lowerEnergy
                           + (fit.results.upperEnergy - fit.results.lowerEnergy) * i / (num_energies - 1.0);
          const double now_energy = fit.results.effInMeV ? energy/1000.0 : energy;
          const double then_energy = file_in_mev ? energy/1000.0 : energy;
          const double now = DetectorPeakResponse::expOfLogPowerSeriesEfficiency( static_cast<float>( now_energy ), coefs );
          const double then = DetectorPeakResponse::expOfLogPowerSeriesEfficiency( static_cast<float>( then_energy ), file_coefs );
          if( (now <= 0.0) || (then <= 0.0) )
            continue;

          // The coefficients are floats, and the terms of the series cancel (most of all with the
          //  energy in keV): what the last bit of each is worth to the curve is not a difference.
          double float_rounding = 0.0;
          for( size_t term = 0; term < coefs.size(); ++term )
            float_rounding += fabs( coefs[term] * std::pow( std::log( now_energy ), static_cast<double>( term ) ) );
          for( size_t term = 0; term < file_coefs.size(); ++term )
            float_rounding += fabs( file_coefs[term] * std::pow( std::log( then_energy ), static_cast<double>( term ) ) );
          float_rounding *= std::numeric_limits<float>::epsilon();

          const double diff = fabs( now/then - 1.0 );
          max_diff = std::max( max_diff, diff );
          differs = (differs || (diff >= (tolerance + float_rounding)));
        }//for( loop over energies )

        comparison = { {"max_fractional_difference_from_the_files_curve", num( max_diff, 3 )},
                       {"reproduces_the_files_curve", !differs} };
        if( differs && !contents.sourcesFromItems )
          warnings.push_back( "The efficiency curve fit to the file's data differs from the one the file has, by"
                              " up to " + SpecUtils::printCompact( 100.0*max_diff, 3 ) + "%.  That is expected of a"
                              " file whose sources are only in its remarks: the activity uncertainties, which"
                              " weight the fit, are not in them.  Give them with drf_update_source." );
        else if( differs )
          warnings.push_back( "The efficiency curve fit to the file's data differs from the one the file has, by"
                              " up to " + SpecUtils::printCompact( 100.0*max_diff, 3 ) + "%: something the fit"
                              " depends on was not recorded as it was used (see the other warnings, if any)." );
      }//if( the file's curve can be compared )
    }catch( std::exception &e )
    {
      warnings.push_back( "The file's data could not be fit: " + string( e.what() ) );
    }
  }//if( the detector is described )

  json result = executeList( json::object(), interspec );
  result["loaded_from"] = filename;
  result["sources_from"] = contents.sourcesFromItems
        ? "the file's source records: everything about each source, as it was given"
        : "the file's 'Source:' remarks and spectrum titles: the activity at the measurement, with no"
          " uncertainty or reference date - check each source, and give what is missing with drf_update_source";
  result["fit_options"] = fit_options_json( ws->fitOptions() );
  if( !comparison.is_null() )
    result["compared_with_file"] = std::move( comparison );
  result["note"] = "The workspace was replaced by the file's contents; drf_fit keeps its fit_options unless told otherwise.";
  if( !warnings.empty() )
    result["warnings"] = std::move( warnings );

  return result;
}//executeWorkspaceLoad(...)


// -------------------------------------------------------------------------------------------------
//  The Monte Carlo response
// -------------------------------------------------------------------------------------------------

/** What a Monte Carlo run computes with; nothing of the session, so a worker thread can have it. */
struct McJob
{
  ceelo::GeometryDescriptor geometry;
  ceelo::GenerationOptions options;

  /** The measured points to correct the response to; none to leave it as the geometry gives it. */
  vector<ceelo::GroundingPoint> groundingPoints;
};//struct McJob


/** What a Monte Carlo run gave. */
struct McOutcome
{
  shared_ptr<ceelo::DetectorResponse> response;
  string error;
  bool cancelled = false;
  double cpuSeconds = 0.0;
  size_t numNodes = 0;
};//struct McOutcome


/** Runs `job` to its end: touches nothing but its argument, so may be on any thread. */
static McOutcome run_mc_job( const McJob &job )
{
  McOutcome outcome;
  ceelo::GenerationStats stats;

  try
  {
    ceelo::GenerationOptions options = job.options;
    options.stats_out = &stats;
    outcome.response = ceelo::ResponseGenerator::generate( job.geometry, options );

    // A response that was to be corrected, and can not be, is not the one asked for: the DRF made
    //  of it would take its efficiency from the simulation alone, and stay so however the points
    //  of the fit were then put right (see MakeDrfCalc::assembleDrf).
    if( outcome.response && !job.groundingPoints.empty() )
    {
      try
      {
        CeeLoUtils::groundResponseToFacePoints( *outcome.response, job.groundingPoints, /*curve_derived=*/false,
                                                CeeLoUtils::measuredPointGroundingOptions() );
      }catch( std::exception &e )
      {
        outcome.error = "The response was simulated, but could not be corrected to the measured points ("
                        + string( e.what() ) + ").  Check the detector geometry, and the points of the fit"
                        " (drf_fit); correct_to_measured: false gives a response as the geometry alone"
                        " gives it.";
        outcome.response.reset();
      }
    }//if( correct the response to the measured points )
  }catch( ceelo::GenerationCancelled & )
  {
    outcome.cancelled = true;
    outcome.response.reset();
  }catch( std::exception &e )
  {
    outcome.error = e.what();
    outcome.response.reset();
  }catch( ... )
  {
    outcome.error = "The simulation failed.";
    outcome.response.reset();
  }

  outcome.cpuSeconds = stats.total_cpu_s;
  outcome.numNodes = stats.nodes.size();
  if( !outcome.response && !outcome.cancelled && outcome.error.empty() )
    outcome.error = "No response was made.";

  return outcome;
}//run_mc_job(...)


/** Runs `fcn` in the session `session_id`, if it is still there.  By a `schedule()` rather than a
 `post()`: that goes through one strand shared by the whole server, on which a long tool call of
 one session holds up what every other session has posted. */
static void run_in_session( const string &session_id, const std::function<void()> &fcn )
{
  Wt::WServer * const server = Wt::WServer::instance();
  if( !server )
    return;

  server->schedule( std::chrono::milliseconds(1), session_id, [fcn](){
    try
    {
      fcn();
    }catch( std::exception &e )
    {
      cerr << "DRF tools: unexpected exception in the session: " << e.what() << endl;
    }catch( ... )
    {
      cerr << "DRF tools: unexpected exception in the session." << endl;
    }

    if( wApp )
      wApp->triggerUpdate();
  } );
}//run_in_session(...)


static const char *mc_stage_name( const int stage )
{
  switch( stage )
  {
    case 1: return "on-axis energies";
    case 2: return "angles";
    case 3: return "near field";
    case 4: return "side and back";
    case 5: return "side and back, near field";
    default: break;
  }
  return "starting";
}//mc_stage_name(...)


/** The reply of a call that stops waiting on a run still going. */
static json mc_running_json( const McRun &run )
{
  assert( run.running && run.progress );
  const int done = run.progress->nodesDone.load(), total = run.progress->nodesTotal.load();
  const double elapsed = std::chrono::duration<double>( std::chrono::steady_clock::now() - run.started ).count();
  const bool cancelling = run.cancel && run.cancel->load();

  json j = json::object();
  j["status"] = cancelling ? "cancelling" : "running";
  j["nodes_done"] = done;
  j["nodes_total"] = total;
  j["stage"] = mc_stage_name( run.progress->stage.load() );
  j["elapsed_s"] = num( elapsed, 3 );
  j["made_with"] = run.madeWith;
  j["note"] = cancelling
      ? "The run was told to stop, and does at the end of the node it is on; call again to see that it has."
      : "Still running.  Call again with no arguments (or just wait_seconds) to keep waiting for it, or with"
        " cancel: true to stop it.  The nodes are not alike - the first, on the axis, are the quickest - so"
        " the fraction done is not the fraction of the time.  The other DRF tools can be used meanwhile;"
        " changing the detector geometry, or clearing the workspace, stops the run."
#if( BUILD_AS_MCP_HTTP_SERVER )
        "  A session that makes no call for half an hour is ended, and its run with it: call again at"
        " least every twenty minutes."
#endif
        ;
  return j;
}//mc_running_json(...)


/** What there is of a Monte Carlo response when no run is going. */
static json mc_idle_json( const WorkspaceHolder &holder )
{
  const Workspace &ws = holder.m_workspace;

  json j = json::object();
  if( const Workspace::McResponse * const mc = ws.mcResponse() )
  {
    j["status"] = "done";
    j["made_with"] = mc->madeWith;
    j["corrected_to_measured"] = (mc->response && !mc->response->grounding.empty());
    j["note"] = "The workspace has this Monte Carlo response; the DRF (drf_fit's measured_over_drf, drf_save)"
                " uses it.  Give 'method' to generate another in its place.";
  }else
  {
    j["status"] = "none";
    j["note"] = ws.geometry().descriptor
        ? "No Monte Carlo response has been generated: the DRF carries the fitted curve to other distances"
          " and angles through the geometry alone.  Give 'method' (quick or full) to generate one."
        : "No Monte Carlo response: the detector is described by its diameter only, so the DRF is a flat"
          " disk.  A response needs the full geometry (drf_set_detector_geometry).";
  }

  // How the last run ended - again, as the call it was first given to may not have been listened to
  if( !holder.m_mcRun.lastResult.is_null() )
    j["last_run"] = holder.m_mcRun.lastResult;

  return j;
}//mc_idle_json(...)


/** The result of the last run if no call has been given it; else what #mc_idle_json gives. */
static json mc_ended_json( WorkspaceHolder &holder )
{
  McRun &run = holder.m_mcRun;
  assert( !run.running );
  if( run.lastResult.is_null() || run.lastResultGiven )
    return mc_idle_json( holder );

  run.lastResultGiven = true;
  const json result = run.lastResult;

  // One of a workspace, or geometry, that is gone has now been told of: there is no more to say of it
  if( result.value( "status", string() ) == "dropped" )
    run.lastResult = json();

  return result;
}//mc_ended_json(...)


/** What the run of `holder` that `outcome` is of comes to: keeps its response, if the workspace is
 still the one, with the geometry, it was made for.  For #mc_finish. */
static json mc_result_json( WorkspaceHolder &holder, const McOutcome &outcome, const double elapsed )
{
  McRun &run = holder.m_mcRun;
  Workspace &ws = holder.m_workspace;

  json result = json::object();
  result["made_with"] = run.madeWith;
  result["elapsed_s"] = num( elapsed, 3 );
  if( outcome.numNodes )
    result["nodes"] = outcome.numNodes;
  if( outcome.cpuSeconds > 0.0 )
    result["cpu_s"] = num( outcome.cpuSeconds, 3 );

  const shared_ptr<const ceelo::GeometryDescriptor> descriptor = ws.geometry().descriptor;
  const bool same_workspace = (ws.epoch() == run.epoch) && descriptor
                              && (descriptor->to_xml_string() == run.geometryKey);

  // A run told to stop is stopped, even if it got to its end before it saw that it was
  if( outcome.cancelled || (run.cancel && run.cancel->load()) )
  {
    result["status"] = "cancelled";
    result["note"] = run.stopReason.empty()
        ? string( "The run was stopped; the workspace's Monte Carlo response, if it had one, is as it was." )
        : ("The run was stopped: " + run.stopReason);
    return result;
  }

  if( !outcome.error.empty() || !outcome.response )
  {
    result["status"] = "failed";
    result["error"] = outcome.error.empty() ? string("No response was made.") : outcome.error;
    return result;
  }

  if( !same_workspace )
  {
    result["status"] = "discarded";
    result["note"] = "The run finished, but the detector geometry was changed (or the workspace cleared)"
                     " while it ran, so its response is of another detector and was not kept.";
    return result;
  }

  const bool corrected = !outcome.response->grounding.empty();

  Workspace::McResponse mc;
  mc.response = outcome.response;
  mc.madeWith = run.madeWith;
  ws.setMcResponse( std::move(mc) );

  result["status"] = "done";
  result["corrected_to_measured"] = corrected;

  if( corrected )
  {
    // How far the geometry, as described, is from what was measured.  From the DRF as it is made
    //  now, which is corrected to the points of the fit as they now are: they may not be the ones
    //  the run started with.
    shared_ptr<const ceelo::DetectorResponse> used = outcome.response;
    try
    {
      const shared_ptr<const DetectorPeakResponse> drf = ws.assembleDrf( "workspace fit", "" );
      if( drf && drf->ceeloResponse() && !drf->ceeloResponse()->grounding.empty() )
        used = drf->ceeloResponse();
    }catch( std::exception & )
    {
      // (no fit can be made of the workspace as it now is: the points of when the run started)
    }

    const ceelo::GroundingBlock &grounding = used->grounding;
    if( grounding.knot_ln_energies.size() == grounding.ln_k.size() )
    {
      json energies = json::array(), factors = json::array();
      for( size_t i = 0; i < grounding.ln_k.size(); ++i )
      {
        energies.push_back( num( std::exp( grounding.knot_ln_energies[i] ), 4 ) );
        factors.push_back( num( std::exp( grounding.ln_k[i] ), 4 ) );
      }
      result["measured_over_uncorrected_model"] = { {"energy_keV", std::move(energies)}, {"ratio", std::move(factors)},
        {"note", "The correction the simulation needed to match the points: much the same at every energy"
                 " points at the activities, distances or crystal size; a low-energy trend at a dead layer or"
                 " the endcap; a high-energy one at the crystal size."} };
    }
  }//if( corrected )

  result["note"] = corrected
      ? "The DRF now uses this response (drf_fit, drf_save), until the geometry changes."
      : "The DRF now uses this response, uncorrected: its efficiency is the simulation's (drf_fit's"
        " measured_over_drf shows how far the points are from it), until the geometry changes.";

  return result;
}//mc_result_json(...)


/** Ends the run `run_id` of this session, if it is still the one going: keeps its response if the
 workspace is still the one, with the geometry, it was made for; and answers the calls waiting. */
static void mc_finish( WorkspaceHolder &holder, const int run_id, const McOutcome &outcome )
{
  McRun &run = holder.m_mcRun;
  if( !run.running || (run.id != run_id) )
    return;

  run.running = false;

  // Whatever goes wrong, the calls waiting are answered
  json result;
  try
  {
    const double elapsed = std::chrono::duration<double>( std::chrono::steady_clock::now() - run.started ).count();
    result = mc_result_json( holder, outcome, elapsed );
  }catch( std::exception &e )
  {
    result = json{ {"status", "failed"}, {"made_with", run.madeWith}, {"error", string( e.what() )} };
  }

  // Moved out first: a callback may call back into the tools
  const vector<McWaiter> waiters = std::move( run.waiters );
  run.waiters.clear();

  run.lastResult = result;
  run.lastResultGiven = !waiters.empty();

  for( const McWaiter &waiter : waiters )
  {
    try
    {
      if( waiter.timer )
        waiter.timer->cancel();
      if( waiter.callback )
        waiter.callback( result );
    }catch( std::exception &e )
    {
      cerr << "drf_generate_mc_response: a waiting call could not be answered: " << e.what() << endl;
    }
  }//for( loop over the calls waiting )
}//mc_finish(...)


/** To be called when the workspace's geometry, or the workspace itself, may have been changed:
 stops the session's Monte Carlo run if what it is for is no longer there, and has what the last run
 gave no longer say that its response is in use.  Returns whether a run was stopped. */
static bool mc_cancel_if_stale( WorkspaceHolder &holder )
{
  McRun &run = holder.m_mcRun;
  const Workspace &ws = holder.m_workspace;

  const shared_ptr<const ceelo::GeometryDescriptor> descriptor = ws.geometry().descriptor;
  const bool same = (ws.epoch() == run.epoch) && descriptor && (descriptor->to_xml_string() == run.geometryKey);
  if( same )
    return false;

  const char * const reason = (ws.epoch() == run.epoch)
      ? "the detector geometry was changed"
      : "the workspace was cleared, or replaced";

  if( !run.running )
  {
    // What the last run gave is of a workspace, or a geometry, that is gone
    if( run.lastResult.is_null() )
      return false;

    if( run.lastResultGiven )
    {
      run.lastResult = json();
    }else if( run.lastResult.value( "status", string() ) == "done" )
    {
      // No call has been told of it: it is, but not that its response is the DRF's
      run.lastResult["status"] = "dropped";
      run.lastResult["note"] = "The run finished, but " + string( reason ) + " before any call was told of"
                               " it, so its response - of the detector as it was described then - was dropped.";
      run.lastResult.erase( "corrected_to_measured" );
    }
    return false;
  }//if( !run.running )

  if( !run.cancel || run.cancel->load() )
    return false;

  run.stopReason = string( reason ) + ((ws.epoch() == run.epoch)
      ? " while it ran, and a response is of the geometry it was made for."
      : " while it ran.");
  run.cancel->store( true );
  return true;
}//mc_cancel_if_stale(...)


/** Starts a run for the workspace as it is, with the options of `params`.  Throws if it can not be. */
static void mc_start( WorkspaceHolder &holder, const json &params )
{
  Workspace &ws = holder.m_workspace;
  McRun &run = holder.m_mcRun;
  assert( !run.running );

  const shared_ptr<const ceelo::GeometryDescriptor> descriptor = ws.geometry().descriptor;
  if( !descriptor )
    throw runtime_error( ws.geometry().defined()
        ? "The detector is described by its diameter only.  A Monte Carlo response needs its full geometry"
          " (crystal material and dimensions, dead layers, endcap): give it with drf_set_detector_geometry -"
          " asking the user for what is not known, rather than guessing."
        : "The detector has not been described: call drf_set_detector_geometry." );

  if( !descriptor->problems().empty() )
    throw runtime_error( "The detector geometry is not one that can be simulated: "
                         + string( ceelo::to_string( descriptor->problems().front() ) ) );

  McJob job;
  job.geometry = *descriptor;
  ceelo::GenerationOptions &opts = job.options;

  const string method = SpecUtils::to_lower_ascii_copy( string_param( params, "method" ) );
  if( (method != "quick") && (method != "full") )
    throw runtime_error( "method must be quick or full." );
  const bool quick = (method == "quick");

  const string precision = SpecUtils::to_lower_ascii_copy( string_param( params, "precision" ) );
  string precision_text;
  if( precision.empty() || (precision == "normal") )
  {
    opts.node_fep_precision = 0.003;
    precision_text = "0.3% per node";
  }else if( precision == "fast" )
  {
    opts.node_fep_precision = 0.01;
    precision_text = "1% per node";
  }else if( precision == "balanced" )
  {
    opts.node_fep_precision = 0.003;
    opts.precision_profile = ceelo::PrecisionProfile::RelaxMild;
    precision_text = "0.3% per node, relaxed at high energy";
  }else if( precision == "thorough" )
  {
    opts.node_fep_precision = 0.001;
    precision_text = "0.1% per node";
  }else
  {
    throw runtime_error( "precision must be fast, normal, balanced, or thorough." );
  }

  string made_with;
  if( quick )
  {
    for( const char * const key : { "coverage", "back_coverage" } )
    {
      if( has( params, key ) )
        throw runtime_error( "'" + string(key) + "' applies only to method full." );
    }

    // The on-axis energies by Monte Carlo (and, unless told not to, a few off-axis angles); the
    //  ray-traced geometry carries those to other distances and angles
    const bool off_axis = bool_param( params, "off_axis_angles" ).value_or( true );
    opts.transfer_mode = true;
    opts.n_anchor_angles = off_axis ? 3 : 1;
    made_with = string("quick Monte Carlo: on-axis energies") + (off_axis ? ", and 3 off-axis angles" : " only");
  }else
  {
    if( has( params, "off_axis_angles" ) )
      throw runtime_error( "'off_axis_angles' applies only to method quick." );

    const string coverage = SpecUtils::to_lower_ascii_copy( string_param( params, "coverage" ) );
    if( coverage.empty() || (coverage == "general") )
      opts.profile = ceelo::ResponseProfile::General;
    else if( coverage == "far_field" )
      opts.profile = ceelo::ResponseProfile::FarField;
    else if( coverage == "contact" )
      opts.profile = ceelo::ResponseProfile::Contact;
    else
      throw runtime_error( "coverage must be general, far_field, or contact." );

    const string back = SpecUtils::to_lower_ascii_copy( string_param( params, "back_coverage" ) );
    if( back.empty() || (back == "coarse") )
      opts.back_coverage = ceelo::GenerationOptions::BackCoverage::Coarse;
    else if( back == "none" )
      opts.back_coverage = ceelo::GenerationOptions::BackCoverage::None;
    else if( back == "fine" )
      opts.back_coverage = ceelo::GenerationOptions::BackCoverage::Fine;
    else
      throw runtime_error( "back_coverage must be none, coarse, or fine." );

    // As Make Detector Response: no Monte Carlo is spent where the body of a detector is
    opts.back_body_depth_cm = 15.0;

    made_with = "full Monte Carlo: " + (coverage.empty() ? string("general") : coverage) + " coverage, side and back "
                + (back.empty() ? string("coarse") : back);
  }//if( quick ) / else

  made_with += "; " + precision_text;

  opts.num_threads = CeeLoUtils::monteCarloThreadCount();
  opts.efficiency_scale = ws.geometry().efficiencyMultiple;
  opts.detector_name = "DRF workspace";  //the DRF it becomes part of is only named when saved
  opts.base_seed = 1;  //the same setup gives the same response

  // The measured points it is corrected to: those of the fit, as the DRF then corrects it to
  const bool correct = bool_param( params, "correct_to_measured" ).value_or( true );
  if( correct )
  {
    const char * const no_points = "  Add calibration spectra (drf_add_foreground) and fit them (drf_fit) first;"
                                   " or give correct_to_measured: false, for the response as the geometry"
                                   " alone gives it.";
    const Workspace::Fit *fit = nullptr;
    try
    {
      fit = &ws.currentFit();
    }catch( std::exception &e )
    {
      throw runtime_error( "There is no fit to correct the response to (" + string(e.what()) + ")." + no_points );
    }

    job.groundingPoints = CeeLoUtils::groundingPoints( fit->measured.points() );

    if( job.groundingPoints.empty() )
      throw runtime_error( string("There are no measured points to correct the response to.") + no_points );

  }//if( correct the response to the measured points )

  // The energies simulated: those given, else from the points it is corrected to and the spectra (as
  //  Make Detector Response does)
  {
    vector<double> point_energies;
    for( const ceelo::GroundingPoint &p : job.groundingPoints )
      point_energies.push_back( p.energy_keV );
    double spectrum_max = 0.0;
    for( const Workspace::Entry &entry : ws.entries() )
    {
      if( entry.spectrum && (entry.spectrum->num_gamma_channels() > 1) )
        spectrum_max = std::max( spectrum_max, static_cast<double>( entry.spectrum->gamma_energy_max() ) );
    }
    const pair<double,double> automatic = CeeLoUtils::monteCarloEnergyRange( point_energies, spectrum_max );

    const std::optional<double> e_min = number_param( params, "energy_min_keV" );
    const std::optional<double> e_max = number_param( params, "energy_max_keV" );
    for( const std::optional<double> &e : { e_min, e_max } )
    {
      if( e && !((*e >= 10.0) && (*e <= 10000.0)) )
        throw runtime_error( "energy_min_keV and energy_max_keV must be from 10 to 10000 keV." );
    }
    const pair<double,double> range{ e_min.value_or( automatic.first ), e_max.value_or( automatic.second ) };
    if( !(range.second > 1.01*range.first) )
    {
      // Say which end was given, since one left out takes the automatic value
      char msg[256];
      if( e_min && e_max )
        snprintf( msg, sizeof(msg), "energy_max_keV (%.1f) must be more than 1%% above"
                  " energy_min_keV (%.1f).", *e_max, *e_min );
      else if( e_min )
        snprintf( msg, sizeof(msg), "energy_min_keV (%.1f) must be more than 1%% below the automatic"
                  " maximum energy (%.1f keV), or also give energy_max_keV.", *e_min, automatic.second );
      else
        snprintf( msg, sizeof(msg), "energy_max_keV (%.1f) must be more than 1%% above the automatic"
                  " minimum energy (%.1f keV), or also give energy_min_keV.", *e_max, automatic.first );
      throw runtime_error( msg );
    }

    CeeLoUtils::setMonteCarloEnergyGrid( opts, job.geometry, range.first, range.second );
    char range_text[64];
    snprintf( range_text, sizeof(range_text), "; %.1f to %.0f keV", range.first, range.second );
    made_with += range_text;
  }

  // Throws if the options can not be planned
  const ceelo::ResponseGenerator::NodePlan plan = ceelo::ResponseGenerator::plan_nodes( job.geometry, opts );

  // Everything that can fail is done before the session's run is said to be going
  const string geometry_key = descriptor->to_xml_string();
  const shared_ptr<std::atomic<bool>> cancel = make_shared<std::atomic<bool>>( false );
  const shared_ptr<McProgress> progress = make_shared<McProgress>();
  progress->nodesTotal = plan.total();
  opts.cancel = cancel;

  // One run in the process at a time: this one's place is given back when its worker is done
  //  with it (or never came to be)
  int num_runs = mc_runs_in_progress().load();
  do
  {
    if( num_runs >= sm_max_mc_runs )
      throw runtime_error( "Another Monte Carlo run - of another session, or one that is still stopping - has"
                           " this computer's processors.  One that is stopping is done within the minute;"
                           " another session's may take minutes (a quick run) to hours (a full one)." );
  }while( !mc_runs_in_progress().compare_exchange_weak( num_runs, num_runs + 1 ) );
  shared_ptr<void> run_slot( nullptr, []( void * ){ --mc_runs_in_progress(); } );

  const int run_id = next_mc_id();

#if( BUILD_AS_UNIT_TEST_SUITE )
  // The unit tests hold the session's lock on the thread that calls the tools, so nothing posted to
  //  the session would run: the run is made here, as the tools that are asynchronous elsewhere are.
  opts.node_progress = [progress]( const ceelo::NodeProgress &p ){
    progress->nodesDone = p.nodes_done;
    progress->nodesTotal = p.nodes_total;
    progress->stage = static_cast<int>( p.stage );
  };
#else
  Wt::WApplication * const app = Wt::WApplication::instance();
  Wt::WServer * const server = Wt::WServer::instance();
  if( !app || !server )
    throw runtime_error( "No session to run the Monte Carlo in." );

  // Only values go to the worker, and back: the session's run is found again from the session
  const string session_id = app->sessionId();

  opts.node_progress = [progress, session_id, run_id]( const ceelo::NodeProgress &p ){
    progress->nodesDone = p.nodes_done;
    progress->nodesTotal = p.nodes_total;
    progress->stage = static_cast<int>( p.stage );

    // The calls waiting are told every few seconds
    const long long now_ms = std::chrono::duration_cast<std::chrono::milliseconds>(
                                       std::chrono::steady_clock::now().time_since_epoch() ).count();
    long long last_ms = progress->lastPostMs.load();
    if( ((now_ms - last_ms) < 3000) || !progress->lastPostMs.compare_exchange_strong( last_ms, now_ms ) )
      return;

    run_in_session( session_id, [run_id](){
      WorkspaceHolder * const session_holder = workspace_holder( InterSpec::instance(), false );
      if( !session_holder || !session_holder->m_mcRun.running || (session_holder->m_mcRun.id != run_id) )
        return;

      const McRun &session_run = session_holder->m_mcRun;
      const json item{ {"type", "Monte Carlo: " + std::to_string( session_run.progress->nodesDone.load() ) + " of "
                                + std::to_string( session_run.progress->nodesTotal.load() ) + " nodes ("
                                + mc_stage_name( session_run.progress->stage.load() ) + ")"} };
      for( const McWaiter &waiter : session_run.waiters )
      {
        if( waiter.progress )
          waiter.progress( item );
      }
    } );
  };//node_progress
#endif

  const shared_ptr<const McJob> shared_job = make_shared<const McJob>( std::move(job) );

  run.id = run_id;
  run.running = true;
  run.epoch = ws.epoch();
  run.geometryKey = geometry_key;
  run.madeWith = made_with;
  run.cancel = cancel;
  run.progress = progress;
  run.started = std::chrono::steady_clock::now();
  run.waiters.clear();
  run.lastResult = json();
  run.lastResultGiven = false;
  run.stopReason.clear();

#if( BUILD_AS_UNIT_TEST_SUITE )
  mc_finish( holder, run_id, run_mc_job( *shared_job ) );
#else
  try
  {
    boost::asio::post( server->ioService(), [shared_job, session_id, run_id, run_slot]() mutable {
      try
      {
        const shared_ptr<const McOutcome> outcome = make_shared<const McOutcome>( run_mc_job( *shared_job ) );

        // The place is given back before the session is told: it may start another run at once
        run_slot.reset();

        run_in_session( session_id, [outcome, run_id](){
          WorkspaceHolder * const session_holder = workspace_holder( InterSpec::instance(), false );
          if( session_holder )
            mc_finish( *session_holder, run_id, *outcome );
        } );
      }catch( ... )
      {
        cerr << "drf_generate_mc_response: the session could not be told that its run ended." << endl;
      }
    } );
  }catch( std::exception & )
  {
    run.running = false;
    throw;
  }
#endif
}//mc_start(...)


/** Generates a Monte Carlo response for the workspace's detector geometry, on a worker thread;
 or waits on, or stops, the run in progress.  `callback` is called once, on the session thread:
 when the run ends, or the time the call asked to wait for has passed (the run then goes on, and
 another call picks it up); or, with an error, from a server thread if the session's workspace
 is destroyed while the call waits.  `progress`, if not empty, is called on the session thread as
 the run goes.  In the unit tests the run is made before this returns.
 */
static void executeGenerateMcResponse( const nlohmann::json &params, InterSpec *interspec,
                                SharedTool::AsyncCallback callback, SharedTool::AsyncProgressFn progress )
{
  // The call is answered through `answer`, which is still there to be if what follows throws
  //  after the wait on the run has been set up
  const shared_ptr<SharedTool::AsyncCallback> answer = make_shared<SharedTool::AsyncCallback>( std::move(callback) );

  try
  {
    check_fields( params, { "method", "precision", "coverage", "back_coverage", "off_axis_angles",
                            "correct_to_measured", "energy_min_keV", "energy_max_keV", "wait_seconds", "cancel" },
                  "drf_generate_mc_response" );

    existing_workspace( interspec );  //throws if there is none
    WorkspaceHolder * const holder = workspace_holder( interspec, false );
    assert( holder );
    if( !holder )
      throw runtime_error( "The DRF workspace is empty." );

    McRun &run = holder->m_mcRun;

    const bool cancel = bool_param( params, "cancel" ).value_or( false );
    const bool starting = has( params, "method" );
    for( const char * const key : { "precision", "coverage", "back_coverage", "off_axis_angles", "correct_to_measured",
                                    "energy_min_keV", "energy_max_keV" } )
    {
      if( has( params, key ) && !starting )
        throw runtime_error( "'" + string(key) + "' is an option of starting a run: give 'method' (quick or full) too." );
    }

    double wait_s = number_param( params, "wait_seconds" ).value_or( 45.0 );
    if( !(wait_s >= 0.0) || (wait_s > 240.0) )
      throw runtime_error( "wait_seconds must be from 0 to 240." );

    if( cancel )
    {
      if( starting )
        throw runtime_error( "Give cancel alone: it stops the run in progress." );

      if( !run.running )
      {
        json result = mc_ended_json( *holder );
        result["note"] = "No Monte Carlo run is in progress, so there was nothing to stop.  "
                         + result.value( "note", string() );
        (*answer)( result );
        return;
      }

      run.cancel->store( true );
      wait_s = std::min( wait_s, 30.0 );  //it stops at the end of the node it is on
    }else if( run.running )
    {
      if( starting && run.cancel && run.cancel->load() )
        throw runtime_error( "The last Monte Carlo run is still stopping (it does at the end of the node it is"
                             " on): call with no arguments to wait until it has, then start another." );

      if( starting )
        throw runtime_error( "A Monte Carlo run is in progress (" + std::to_string( run.progress->nodesDone.load() )
                             + " of " + std::to_string( run.progress->nodesTotal.load() ) + " nodes): call with no"
                             " arguments to wait for it, or with cancel: true to stop it, before starting another." );
    }else if( starting )
    {
      mc_start( *holder, params );
    }else
    {
      (*answer)( mc_ended_json( *holder ) );
      return;
    }

    // The run may have ended already (as it has where it is made as it is started)
    if( !run.running )
    {
      (*answer)( mc_ended_json( *holder ) );
      return;
    }

    Wt::WApplication * const app = Wt::WApplication::instance();
    Wt::WServer * const server = Wt::WServer::instance();
    if( (wait_s <= 0.0) || !app || !server )
    {
      (*answer)( mc_running_json( run ) );
      return;
    }

    // Wait: answered by the run ending (mc_finish), or by the time below passing
    const int waiter_id = next_mc_id();
    const string session_id = app->sessionId();

    McWaiter waiter;
    waiter.id = waiter_id;
    waiter.progress = std::move( progress );
    waiter.callback = [answer]( std::variant<json,string> result ){ (*answer)( std::move(result) ); };
    waiter.timer = make_shared<boost::asio::steady_timer>( server->ioService() );
    waiter.timer->expires_after( std::chrono::milliseconds( static_cast<long long>( 1000.0*wait_s ) ) );
    waiter.timer->async_wait( [session_id, waiter_id]( const boost::system::error_code &ec ){
      if( ec )
        return;  //cancelled: the call was answered

      run_in_session( session_id, [waiter_id](){
        WorkspaceHolder * const session_holder = workspace_holder( InterSpec::instance(), false );
        if( !session_holder )
          return;

        McRun &session_run = session_holder->m_mcRun;
        const vector<McWaiter>::iterator pos = std::find_if( begin(session_run.waiters), end(session_run.waiters),
                                     [waiter_id]( const McWaiter &w ){ return w.id == waiter_id; } );
        if( pos == end(session_run.waiters) )
          return;  //answered already, by the run ending

        const McWaiter waiting = std::move( *pos );
        session_run.waiters.erase( pos );
        if( waiting.callback )
          waiting.callback( session_run.running ? mc_running_json( session_run ) : mc_ended_json( *session_holder ) );
      } );
    } );

    run.waiters.push_back( std::move(waiter) );
  }catch( std::exception &e )
  {
    // (if the wait was being set up, it was not: the waiter is not among the run's)
    (*answer)( string( e.what() ) );
  }
}//executeGenerateMcResponse(...)

// -------------------------------------------------------------------------------------------------
//  The peak shape
// -------------------------------------------------------------------------------------------------

/** A peak shape (skew), as peak fit preferences have it; the energies its values that depend on
 energy are at are the ends of `spectrum`. */
static json peak_shape_json( const PeakFitDetPrefs &prefs, const shared_ptr<const SpecUtils::Measurement> &spectrum )
{
  const PeakDef::SkewType type = prefs.m_peak_skew_type;
  if( type == PeakDef::NoSkew )
    return "Gaussian, with no skew";

  json j = json::object();
  j["skew_type"] = PeakDef::to_string( type );

  double lower_energy = 0.0, upper_energy = 0.0;
  if( spectrum && (spectrum->num_gamma_channels() > 1) )
  {
    lower_energy = spectrum->gamma_channel_lower( 0 );
    upper_energy = spectrum->gamma_channel_upper( spectrum->num_gamma_channels() - 1 );
  }

  json params = json::array();
  for( size_t p = 0; p < PeakDef::num_skew_parameters( type ); ++p )
  {
    const PeakDef::CoefficientType coef = PeakDef::CoefficientType( PeakDef::SkewPar0 + p );
    json par = json::object();
    par["parameter"] = PeakDef::to_string( coef );
    if( !prefs.m_lower_energy_skew[p].has_value() )
    {
      par["value"] = "fit for each ROI";
    }else if( PeakDef::is_energy_dependent( type, coef ) && prefs.m_upper_energy_skew[p].has_value() )
    {
      par["linear_in_energy"] = { { {"energy_keV", num( lower_energy, 5 )}, {"value", num( *prefs.m_lower_energy_skew[p], 5 )} },
                                  { {"energy_keV", num( upper_energy, 5 )}, {"value", num( *prefs.m_upper_energy_skew[p], 5 )} } };
    }else
    {
      par["value"] = num( *prefs.m_lower_energy_skew[p], 5 );
    }
    params.push_back( std::move(par) );
  }//for( loop over the skew parameters )
  j["parameters"] = std::move( params );

  return j;
}//peak_shape_json(...)


/** The detector's peak shape: what the workspace's DRF records. */
static json peak_shape_json( const Workspace &ws )
{
  const shared_ptr<const PeakFitDetPrefs> prefs = ws.peakShapePrefs();
  if( !prefs )
    return "Gaussian, with no skew (drf_fit_peak_shape fits one across the spectra)";

  shared_ptr<const SpecUtils::Measurement> spectrum;
  if( !ws.entries().empty() )
    spectrum = ws.entries().front().spectrum;

  return peak_shape_json( *prefs, spectrum );
}//peak_shape_json(...)


/** The result of drf_fit_peak_shape: the shape, what it was fit to, and what it did to the peaks. */
static json peak_shape_result( const Workspace &ws, const Workspace::PeakShapeJob &job, const MakeDrfCalc::SkewFit &fit,
                               const vector<Workspace::PeakShapeChange> &changes, const bool only_source_rois )
{
  json result = json::object();
  assert( fit.prefs );
  shared_ptr<const SpecUtils::Measurement> first_spectrum;
  size_t num_peaks = 0, num_entries_fit = 0;
  for( const MakeDrfCalc::SkewFitSpectrum &spectrum : job.spectra )
  {
    if( !first_spectrum && !spectrum.fitPeaks.empty() )
      first_spectrum = spectrum.spectrum;
    num_peaks += (spectrum.refit ? spectrum.peaks.size() : size_t(0));
    num_entries_fit += (spectrum.fitPeaks.empty() ? 0 : 1);
  }

  result["peak_shape"] = peak_shape_json( *fit.prefs, first_spectrum );

  // The shape's values that were held, not fit (the GADRAS extents, unless fit_all_skew_parameters)
  json held = json::array();
  for( size_t p = 0; p < fit.parametersFit.size(); ++p )
  {
    if( !fit.parametersFit[p] )
      held.push_back( PeakDef::to_string( PeakDef::CoefficientType( PeakDef::SkewPar0 + p ) ) );
  }
  if( !held.empty() )
    result["parameters_held"] = std::move( held );
  if( fit.numRoisWithOwnValues )
    result["rois_with_their_own_values"] = fit.numRoisWithOwnValues;

  result["applied_to"] = job.forAllEntries
      ? "every entry: it is now the detector's peak shape, which the DRF records"
      : "the entries of apply_to_entries only: it is theirs, and the detector's peak shape is as it was";

  const string of_what = only_source_rois ? "the ROIs of the declared sources' peaks" : "the ROIs of every peak";
  result["fit_to"] = { {"entries", num_entries_fit}, {"rois", fit.numRoisFit}, {"peaks", fit.numPeaksFit},
                       {"which", (fit.numRoisFit < job.numCandidateRois)
                                   ? ("the " + std::to_string( fit.numRoisFit ) + " with the most significant peaks, across the"
                                      " energy range, of " + of_what + " (" + std::to_string( job.numCandidateRois ) + ")")
                                   : of_what} };
  result["mean_roi_chi2_per_dof"] = { {"as_they_were", num( fit.chi2DofBefore, 4 )}, {"with_this_shape", num( fit.chi2DofAfter, 4 )} };
  result["peaks_refit"] = num_peaks - std::min( num_peaks, fit.notRefit.size() );
  if( fit.notRefit.size() )
    result["peaks_given_the_shape_but_not_refit"] = fit.notRefit.size();

  json entries = json::array();
  for( const Workspace::PeakShapeChange &change : changes )
  {
    json e = json::object();
    e["entry"] = change.entry;
    e["peaks"] = change.numPeaks;
    e["source_peaks"] = change.numSourcePeaks;
    if( change.numSourcePeaks )
    {
      e["mean_area_change_pct"] = num( 100.0*change.meanAreaChange, 3 );
      e["largest_area_change"] = { {"energy_keV", num( change.largestAreaChangeEnergy, 6 )},
                                   {"pct", num( 100.0*change.largestAreaChange, 3 )} };
    }
    entries.push_back( std::move(e) );
  }
  result["entries"] = std::move( entries );

  // The peaks that are not weak, of the ROIs that could not be refit: those to look at
  json not_refit = json::array();
  for( const pair<size_t,size_t> &index : fit.notRefit )
  {
    if( (index.first >= job.spectra.size()) || (index.second >= job.spectra[index.first].peaks.size()) )
      continue;

    const shared_ptr<const PeakDef> &peak = job.spectra[index.first].peaks[index.second];
    const double uncert = (peak->amplitudeUncert() > 0.0) ? peak->amplitudeUncert() : sqrt( std::max( peak->amplitude(), 1.0 ) );
    if( ((peak->amplitude() / uncert) >= 10.0) && (not_refit.size() < 30) )
      not_refit.push_back( { {"entry", job.entryIds[index.first]}, {"energy_keV", num( peak->mean(), 6 )},
                             {"area_over_its_uncertainty", num( peak->amplitude() / uncert, 3 )} } );
  }
  if( !not_refit.empty() )
    result["significant_peaks_not_refit"] = std::move( not_refit );

  json warnings = json::array();
  if( (fit.chi2DofBefore > 0.0) && (fit.chi2DofAfter > 1.02*fit.chi2DofBefore) )
    warnings.push_back( "The ROIs fit worse with this shape than they did: another skew_type may suit the"
                        " detector better (NoSkew puts the peaks back to plain Gaussians)." );
  if( fit.notRefit.size() )
    warnings.push_back( std::to_string( fit.notRefit.size() ) + " peak(s) are in ROIs that could not be refit"
                        " with the shape held: they have the shape, with the areas they had." );
  if( !fit.converged )
    warnings.push_back( "The shape's values were still changing when the fit stopped (it refines them a step at"
                        " a time): call drf_fit_peak_shape again, with the same arguments, to go on from here." );
  if( fit.energyRangesDiffer )
    warnings.push_back( "The spectra do not all span the same energies.  A shape's energy-dependent values are"
                        " kept as those at the two ends of a spectrum, so spectra of different spans get"
                        " somewhat different shapes from them than the one fit: fit spectra of one span"
                        " together (fit_entries, apply_to_entries)." );
  if( !warnings.empty() )
    result["warnings"] = std::move( warnings );

  result["note"] = job.forAllEntries
      ? "Every peak of the workspace was refit with this shape, which the DRF records.  Next: drf_fit."
      : "The peaks of apply_to_entries were refit with this shape, theirs alone (own_peak_shape).  Next: drf_fit.";

  return result;
}//peak_shape_result(...)


/** Has the displayed foreground's file fit peaks with the detector's peak shape (that of the
 workspace of `holder`), where the file has no skew of its own - or `replace_own`, or what it has is
 what this gave it for an earlier shape.  Only the skew of its preferences is changed. */
static void set_file_peak_shape( InterSpec * const interspec, WorkspaceHolder &holder, const bool replace_own )
{
  const shared_ptr<SpecMeas> file = interspec ? interspec->measurment( SpecUtils::SpectrumType::Foreground ) : nullptr;
  if( !file )
    return;

  const shared_ptr<const PeakFitDetPrefs> shape = holder.m_workspace.peakShapePrefs();
  const shared_ptr<const PeakFitDetPrefs> own = file->peakFitDetPrefs();
  if( !shape && !own )
    return;

  vector<std::weak_ptr<const PeakFitDetPrefs>> &given = holder.m_shapePrefsGiven;
  given.erase( std::remove_if( begin(given), end(given),
                               []( const std::weak_ptr<const PeakFitDetPrefs> &p ){ return p.expired(); } ), end(given) );
  const bool was_given = own && std::any_of( begin(given), end(given),
                               [&own]( const std::weak_ptr<const PeakFitDetPrefs> &p ){ return (p.lock() == own); } );

  // (a NoSkew the user chose for the file is a skew of its own)
  const bool has_none = !own || ((own->m_peak_skew_type == PeakDef::NoSkew)
                                 && (own->m_source != PeakFitDetPrefs::LoadingSource::UserInputInGui));
  if( !replace_own && !was_given && !(shape && has_none) )
    return;

  const shared_ptr<PeakFitDetPrefs> prefs = make_shared<PeakFitDetPrefs>( own ? *own : *shape );
  prefs->m_peak_skew_type = shape ? shape->m_peak_skew_type : PeakDef::NoSkew;
  for( size_t p = 0; p < std::size( prefs->m_lower_energy_skew ); ++p )
  {
    prefs->m_lower_energy_skew[p] = shape ? shape->m_lower_energy_skew[p] : std::optional<double>();
    prefs->m_upper_energy_skew[p] = shape ? shape->m_upper_energy_skew[p] : std::optional<double>();
  }
  if( shape )
    prefs->m_roi_independent_skew = shape->m_roi_independent_skew;
  prefs->m_source = PeakFitDetPrefs::LoadingSource::UserInputInGui;

  if( own && ((*prefs) == (*own)) )
    return;

  file->setPeakFitDetPrefs( prefs );
  given.push_back( prefs );
  interspec->peakFitDetPrefsChanged().emit();
}//set_file_peak_shape(...)


/** After a peak shape fit was applied (Workspace::applyPeakShape): if the displayed foreground is
 an entry that was refit, and its peaks are still the ones the fit was of, it is given the refit
 peaks - so what is shown, edited, and taken by a later drf_add_foreground, has the shape. */
static void show_refit_peaks( InterSpec * const interspec, WorkspaceHolder &holder, const Workspace::PeakShapeJob &job )
{
  if( !interspec )
    return;

  const DisplayedSpectrum fore = displayed_spectrum( interspec, SpecUtils::SpectrumType::Foreground );
  const shared_ptr<PeakModel> model = interspec->peakModel();
  if( !fore.file || !model )
    return;

  const vector<Workspace::Entry> &entries = holder.m_workspace.entries();
  for( size_t i = 0; (i < entries.size()) && (i < job.spectra.size()); ++i )
  {
    const Workspace::Entry &entry = entries[i];
    if( !job.spectra[i].refit || (entry.key != fore.key) )
      continue;

    vector<shared_ptr<const PeakDef>> shown = foreground_peaks( interspec ), fit_of = job.spectra[i].peaks;
    std::sort( begin(shown), end(shown) );
    std::sort( begin(fit_of), end(fit_of) );
    if( shown != fit_of )
      continue;  //changed since: drf_list says so

    model->setPeaks( entry.peaks );
    if( job.forAllEntries )
      set_file_peak_shape( interspec, holder, true );
  }//for( loop over the entries )
}//show_refit_peaks(...)


/** Fits one peak shape (skew) to the peaks of the workspace's spectra together, refits every peak
 with it held, and records it in the peak fit preferences the DRF is saved with - as Make Detector
 Response's skew tool does.  The fit is made on a worker thread; `callback` is called once, on the
 session thread (in the unit tests, before this returns). */
static void executeFitPeakShape( const nlohmann::json &params, InterSpec *interspec, SharedTool::AsyncCallback callback )
{
  try
  {
    check_fields( params, { "skew_type", "fit_to", "fit_entries", "apply_to_entries", "max_rois",
                            "fit_all_skew_parameters", "fit_for_each_roi" }, "drf_fit_peak_shape" );

    Workspace &ws = existing_workspace( interspec );
    WorkspaceHolder * const holder = workspace_holder( interspec, false );
    assert( holder );
    if( !holder )
      throw runtime_error( "The DRF workspace is empty." );

    if( holder->m_peakShapeCancel )
      throw runtime_error( "A peak shape fit is in progress: wait for it." );

    // The skew type, by the names the peak tools take
    const string type_name = string_param( params, "skew_type" );
    optional<PeakDef::SkewType> skew_type;
    try
    {
      if( !type_name.empty() )
        skew_type = PeakDef::skew_from_string( type_name );
    }catch( std::exception & )
    {
    }

    if( !skew_type.has_value() || (*skew_type >= PeakDef::NumSkewType) )
    {
      string type_names;
      for( PeakDef::SkewType type = PeakDef::SkewType(0); type < PeakDef::NumSkewType; type = PeakDef::SkewType( type + 1 ) )
        type_names += (type_names.empty() ? "" : ", ") + string( PeakDef::to_string( type ) );
      throw runtime_error( (type_name.empty() ? string("skew_type is required") : ("'" + type_name + "' is not a skew type"))
                           + "; it is one of: " + type_names + "." );
    }

    const string fit_to = SpecUtils::to_lower_ascii_copy( string_param( params, "fit_to" ) );
    if( !fit_to.empty() && (fit_to != "source_peaks") && (fit_to != "all_peaks") )
      throw runtime_error( "fit_to must be source_peaks or all_peaks." );
    const bool only_source_rois = (fit_to != "all_peaks");

    const auto optional_ids = [&params, &ws]( const char * const key ) -> optional<set<int>> {
      const json * const ids = find( params, key );
      if( !ids )
        return std::nullopt;
      const set<int> answer = entry_ids( ws, *ids, key );
      if( answer.empty() )
        throw runtime_error( string(key) + " is empty: leave it out for every entry." );
      return answer;
    };//optional_ids lambda

    const optional<set<int>> fit_entries = optional_ids( "fit_entries" );
    const optional<set<int>> apply_entries = optional_ids( "apply_to_entries" );

    size_t max_rois = Workspace::sm_defaultPeakShapeRois;
    if( const optional<double> given = number_param( params, "max_rois" ) )
    {
      // (the time a fit takes goes about as their number squared, and it is made a few times)
      if( !(*given >= 1.0) || (*given > 80.0) )
        throw runtime_error( "max_rois must be from 1 to 80." );
      max_rois = static_cast<size_t>( std::lround( *given ) );
    }

    MakeDrfCalc::SkewFitOptions options;
    options.fitAllParameters = bool_param( params, "fit_all_skew_parameters" ).value_or( false );

    // The skew values each strong ROI then gets its own of: by their names (Skew0, Skew1, ...)
    if( const json * const each_roi = find( params, "fit_for_each_roi" ) )
    {
      const size_t num_params = PeakDef::num_skew_parameters( *skew_type );
      if( !each_roi->is_array() )
        throw runtime_error( "fit_for_each_roi must be an array of skew parameter names, e.g. [\"Skew0\", \"Skew1\"]." );

      options.fitForEachRoi.assign( num_params, false );
      for( const json &name : *each_roi )
      {
        size_t index = num_params;
        for( size_t p = 0; name.is_string() && (p < num_params); ++p )
        {
          if( SpecUtils::iequals_ascii( name.get<string>(), PeakDef::to_string( PeakDef::CoefficientType( PeakDef::SkewPar0 + p ) ) ) )
            index = p;
        }

        if( index >= num_params )
          throw runtime_error( "fit_for_each_roi: " + name.dump() + " is not a parameter of " + string( PeakDef::to_string( *skew_type ) )
                               + ", which has Skew0" + ((num_params > 1) ? (" to Skew" + std::to_string( num_params - 1 )) : string()) + "." );
        options.fitForEachRoi[index] = true;
      }
    }//if( fit_for_each_roi )

    const shared_ptr<const Workspace::PeakShapeJob> job
          = make_shared<const Workspace::PeakShapeJob>( ws.peakShapeJob( *skew_type, only_source_rois, fit_entries,
                                                                         max_rois, apply_entries ) );
    const shared_ptr<std::atomic<bool>> cancel = make_shared<std::atomic<bool>>( false );

#if( BUILD_AS_UNIT_TEST_SUITE )
    // The unit tests hold the session's lock on the thread that calls the tools: the fit is made here
    const MakeDrfCalc::SkewFit fit = MakeDrfCalc::fitSharedSkew( job->spectra, job->skewType, job->startPrefs,
                                                                 options, cancel );
    const vector<Workspace::PeakShapeChange> changes = ws.applyPeakShape( *job, fit );
    show_refit_peaks( interspec, *holder, *job );
    callback( peak_shape_result( ws, *job, fit, changes, only_source_rois ) );
#else
    Wt::WApplication * const app = Wt::WApplication::instance();
    Wt::WServer * const server = Wt::WServer::instance();
    if( !app || !server )
      throw runtime_error( "No session to fit the peak shape in." );

    // Only values go to the worker, and back: the session's workspace is found again from the session.
    //  The call's answer stays with the workspace's holder, which gives it if it goes first.
    const string session_id = app->sessionId();
    const shared_ptr<SharedTool::AsyncCallback> answer = make_shared<SharedTool::AsyncCallback>( std::move(callback) );
    holder->m_peakShapeCancel = cancel;
    holder->m_peakShapeAnswer = answer;

    try
    {
      boost::asio::post( server->ioService(), [job, cancel, session_id, only_source_rois, options](){
        const shared_ptr<MakeDrfCalc::SkewFit> fit = make_shared<MakeDrfCalc::SkewFit>();
        try
        {
          *fit = MakeDrfCalc::fitSharedSkew( job->spectra, job->skewType, job->startPrefs, options, cancel );
        }catch( std::exception &e )
        {
          fit->error = string( "The peak shape could not be fit: " ) + e.what();
        }catch( ... )
        {
          fit->error = "The peak shape could not be fit.";
        }

        try
        {
          run_in_session( session_id, [job, cancel, fit, only_source_rois](){
            InterSpec * const viewer = InterSpec::instance();
            WorkspaceHolder * const session_holder = workspace_holder( viewer, false );

            // (a holder that has gone answered the call as it went)
            if( !session_holder || (session_holder->m_peakShapeCancel != cancel) )
              return;

            const shared_ptr<SharedTool::AsyncCallback> owed = session_holder->m_peakShapeAnswer;
            session_holder->m_peakShapeCancel.reset();
            session_holder->m_peakShapeAnswer.reset();
            if( !owed || !(*owed) )
              return;

            try
            {
              Workspace &session_ws = session_holder->m_workspace;
              const vector<Workspace::PeakShapeChange> changes = session_ws.applyPeakShape( *job, *fit );
              show_refit_peaks( viewer, *session_holder, *job );
              (*owed)( peak_shape_result( session_ws, *job, *fit, changes, only_source_rois ) );
            }catch( std::exception &e )
            {
              (*owed)( string( e.what() ) );
            }
          } );
        }catch( std::exception &e )
        {
          cerr << "drf_fit_peak_shape: could not get back to the session: " << e.what() << endl;
        }
      } );
    }catch( std::exception & )
    {
      holder->m_peakShapeCancel.reset();
      holder->m_peakShapeAnswer.reset();
      callback = std::move( *answer );
      throw;
    }
#endif
  }catch( std::exception &e )
  {
    if( callback )
      callback( string( e.what() ) );
  }
}//executeFitPeakShape(...)


const std::vector<std::string> &toolNames()
{
  static const std::vector<std::string> names{
    "drf_set_detector_geometry", "drf_add_foreground", "drf_list", "drf_update_source", "drf_remove",
    "drf_fit", "drf_fit_peak_shape", "drf_chart_image", "drf_geometry_image", "drf_generate_mc_response",
    "drf_save", "drf_workspace_load"
  };

  return names;
}//toolNames()


bool bindExecutor( const std::string &toolName, SharedTool &tool )
{
  using SyncFcn = json (*)( const json &, InterSpec * );
  using AsyncFcn = void (*)( const json &, InterSpec *, SharedTool::AsyncCallback );

  const auto bind_sync = [&tool]( const SyncFcn fcn ){
    tool.executor = [fcn]( const json &params, InterSpec *interspec, std::shared_ptr<LlmInteraction>,
                           LlmConversationHistory * ) -> json {
      return fcn( params, interspec );
    };
  };

  const auto bind_async = [&tool]( const AsyncFcn fcn ){
    tool.asyncExecutor = [fcn]( const json &params, InterSpec *interspec, std::shared_ptr<LlmInteraction>,
                                LlmConversationHistory *, SharedTool::AsyncCallback callback, SharedTool::CancelFlag ){
      fcn( params, interspec, std::move(callback) );
    };
  };

  if( toolName == "drf_set_detector_geometry" )
  {
    bind_sync( &executeSetDetectorGeometry );
  }else if( toolName == "drf_add_foreground" )
  {
    bind_async( &executeAddForeground );
  }else if( toolName == "drf_list" )
  {
    bind_sync( &executeList );
  }else if( toolName == "drf_update_source" )
  {
    bind_sync( &executeUpdateSource );
  }else if( toolName == "drf_remove" )
  {
    bind_sync( &executeRemove );
  }else if( toolName == "drf_fit" )
  {
    bind_sync( &executeFit );
  }else if( (toolName == "drf_chart_image") || (toolName == "drf_geometry_image") )
  {
    bind_async( (toolName == "drf_chart_image") ? &executeChartImage : &executeGeometryImage );
    tool.returnsImage = true;
    // Painted on the server where it can make a raster image (the stdio server always can); else
    //  the session's browser has to turn the drawing into one.
    tool.requiresBrowser = !BUILD_AS_MCP_STDIO_SERVER && !SpectrumChartImage::canRenderRaster();
    tool.asyncTimeoutMs = 90000;
  }else if( toolName == "drf_generate_mc_response" )
  {
    // Both: a client that takes progress gets it, and one that does not is still answered
    tool.asyncExecutor = []( const json &params, InterSpec *interspec, std::shared_ptr<LlmInteraction>,
                             LlmConversationHistory *, SharedTool::AsyncCallback callback, SharedTool::CancelFlag ){
      executeGenerateMcResponse( params, interspec, std::move(callback), nullptr );
    };
    tool.asyncStreamingExecutor = []( const json &params, InterSpec *interspec, std::shared_ptr<LlmInteraction>,
                                      LlmConversationHistory *, SharedTool::AsyncCallback callback,
                                      SharedTool::AsyncProgressFn progress, SharedTool::CancelFlag ){
      executeGenerateMcResponse( params, interspec, std::move(callback), std::move(progress) );
    };
    // A call waits at most four minutes of the run (wait_seconds); the run itself has no limit
    tool.asyncTimeoutMs = 280000;
  }else if( toolName == "drf_fit_peak_shape" )
  {
    bind_async( &executeFitPeakShape );
    tool.asyncTimeoutMs = 600000;  //every peak of every spectrum is fit, twice
  }else if( toolName == "drf_save" )
  {
    bind_sync( &executeSave );
  }else if( toolName == "drf_workspace_load" )
  {
    bind_sync( &executeWorkspaceLoad );
  }else
  {
    return false;
  }

  return true;
}//bindExecutor(...)

}//namespace DrfTool
}//namespace LlmTools
