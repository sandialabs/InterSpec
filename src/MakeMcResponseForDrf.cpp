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
#include <atomic>
#include <chrono>
#include <memory>
#include <string>
#include <vector>
#include <iostream>
#include <stdexcept>
#include <functional>

#include <boost/asio/post.hpp>
#include <boost/asio/io_context.hpp>

#include <Wt/Utils.h>
#include <Wt/WText.h>
#include <Wt/WLabel.h>
#include <Wt/WTable.h>
#include <Wt/WTimer.h>
#include <Wt/WLogger.h>
#include <Wt/WServer.h>
#include <Wt/WCheckBox.h>
#include <Wt/WTableRow.h>
#include <Wt/WIOService.h>
#include <Wt/WTableCell.h>
#include <Wt/WGridLayout.h>
#include <Wt/WComboBox.h>
#include <Wt/WLineEdit.h>
#include <Wt/WPushButton.h>
#include <Wt/WApplication.h>
#include <Wt/WProgressBar.h>
#include <Wt/WContainerWidget.h>
#include <Wt/WDoubleValidator.h>
#include <Wt/WRegExpValidator.h>

// CeeLo (external_libs/CeeLo/src)
#include "io/DetectorResponse.h"
#include "io/ResponseGenerator.h"
#include "efficiency/EfficiencyCalculator.h"

#include "SpecUtils/SpecFile.h"
#include "SpecUtils/StringAlgo.h"

#include "InterSpec/SpecMeas.h"
#include "InterSpec/DrfChart.h"
#include "InterSpec/GroupBox.h"
#include "InterSpec/DrfImport.h"
#include "InterSpec/WidgetUtils.h"
#include "InterSpec/InterSpec.h"
#include "InterSpec/CeeLoUtils.h"
#include "InterSpec/WarningWidget.h"
#include "InterSpec/HelpSystem.h"
#include "InterSpec/SimpleDialog.h"
#include "InterSpec/PhysicalUnits.h"
#include "InterSpec/UndoRedoManager.h"
#include "InterSpec/DetectorEfficiency.h"
#include "InterSpec/DetectorEffG2kPar.h"
#include "InterSpec/DetectorPeakResponse.h"
#include "InterSpec/MakeMcResponseForDrf.h"
#include "InterSpec/DetectorGeometryInput.h"
#include "InterSpec/FileDragUploadResource.h"

using namespace Wt;
using namespace std;


/** Measured Monte-Carlo throughput for one geometry, from which every planned node's cost is
 extrapolated: the events a node needs for a fractional precision p are `rel_var_per_event / p^2`
 (the probe's own (sigma/eps)^2 x N, which folds in CeeLo's variance-reduction biasing - the analog
 (1 - eps)/eps rule would not), and they run at `events_per_cpu_s` across `parallelism` threads.
 Nodes that stop on the total's precision (ceelo::GenerationOptions::scans_stop_on_total) use the
 total's `tot_rel_var_per_event` instead.
 */
struct McTimeCalibration
{
  std::string geometry_key;        //ceelo::GeometryDescriptor::to_xml_string() it was measured for
  double rel_var_per_event = 0.0;
  double tot_rel_var_per_event = 0.0;
  double events_per_cpu_s = 0.0;
  double parallelism = 1.0;        //cpu_s / wall_s
  bool from_full_run = false;      //derived from a real generation's per-node costs, not the probe

  bool valid() const { return (rel_var_per_event > 0.0) && (events_per_cpu_s > 0.0); }
};//struct McTimeCalibration


/** Shared with the generation worker: atomics only, so no lock and nothing widget-side crosses. */
struct McProgressSnapshot
{
  std::atomic<int> nodes_done{ 0 };
  std::atomic<int> nodes_total{ 0 };
  std::atomic<int> stage{ 0 };   //ceelo::NodeProgress::stage of the last finished node
};//struct McProgressSnapshot


namespace
{
  /** The per-node target precision a run would use (an explicit map, the graded RelaxMild map, or
   the flat scalar) - built once, since the graded map is a std::function. */
  std::function<double(uint32_t,double)> node_precision_map( const ceelo::GenerationOptions &opts )
  {
    std::function<double(uint32_t,double)> map;
    if( opts.node_precision )
    {
      map = opts.node_precision;
    }else if( opts.precision_profile == ceelo::PrecisionProfile::RelaxMild )
    {
      map = ceelo::relax_mild_precision_map( opts.node_fep_precision );
    }else
    {
      const double base = opts.node_fep_precision;
      map = [base]( uint32_t, double ) -> double { return base; };
    }

    if( !(opts.coarse_above_keV > 0.0) )
      return map;

    // Above it, no tighter than the coarse precision - as CeeLo's resolve_node_precision does.
    const double coarse_above = opts.coarse_above_keV, coarse = opts.coarse_precision;
    return [map, coarse_above, coarse]( uint32_t stage, double energy ) -> double {
      const double p = map( stage, energy );
      return (energy > coarse_above) ? std::max( p, coarse ) : p;
    };
  }//node_precision_map(...)


  /** Predicted wall-seconds for one node at fractional precision `prec` - of the total efficiency
   when `on_total`, else of the FEP: from the measured throughput when there is one, else the
   historical ballpark (an M1-class laptop, capped like the per-node budget); either way the
   per-node event/CPU caps apply as in CeeLo's apply_node_budget.
   */
  double node_cost_s( const double prec, const bool on_total, const ceelo::GenerationOptions &opts,
                      const McTimeCalibration *calib )
  {
    if( !calib || !calib->valid() || (on_total && !(calib->tot_rel_var_per_event > 0.0)) )
    {
      // Measured, not guessed: a full 814-node run of a 3x3 NaI + 1 mm Al can on a 10-thread M1
      //  took 351 s, i.e. 0.431 s/node at the default 0.3% precision.  The 1/p^2 shape is right
      //  (node cost is dominated by the events needed to reach `prec`), the old 0.05 coefficient
      //  was not: it predicted 0.100 s/node, so the estimate read 1.4 min for a 5.9 min run and
      //  6.8 min for a 43 min one.  Better to be honest before the probe refines it.  Stopping on
      //  the total took 0.13x the CPU of stopping on the FEP (35 scan nodes of a 5x5 cm HPGe).
      const double precision_part = (on_total ? 0.13 : 1.0) * 0.22 * std::pow( 0.003/prec, 2.0 );
      return std::min( 8.0, precision_part + 0.21 );
    }

    const double rel_var = on_total ? calib->tot_rel_var_per_event : calib->rel_var_per_event;
    const double needed = rel_var / (prec * prec);
    const double events = std::min( std::max( needed, double(opts.min_events_per_node) ),
                                    double(opts.max_events_per_node) );
    double cpu = events / calib->events_per_cpu_s;
    if( opts.max_cpu_seconds_per_node > 0.0 )
      cpu = std::min( cpu, opts.max_cpu_seconds_per_node );

    return cpu / std::max( 1.0, calib->parallelism ) + 0.03;  //+ per-node setup (calculator, quadrature)
  }//node_cost_s(...)


  /** Predicted cumulative wall-seconds after each planned node, in generation order (backbone
   energies ascending, then the angular nodes of each shape energy, then the near-field nodes of
   each, then the side & back nodes of each, then the side & back near-field nodes of each); size
   total + 1, [0] = 0. */
  std::vector<double> prior_cumulative_cost( const ceelo::ResponseGenerator::NodePlan &plan,
                                             const ceelo::GenerationOptions &opts,
                                             const McTimeCalibration *calib )
  {
    const std::function<double(uint32_t,double)> prec = node_precision_map( opts );

    std::vector<double> cum;
    cum.reserve( static_cast<size_t>( std::max( 0, plan.total() ) ) + 1 );
    cum.push_back( 0.0 );

    auto push = [&]( const uint32_t stage, const double energy ){
      const bool on_total = opts.scans_stop_on_total && (stage != 1);
      cum.push_back( cum.back() + node_cost_s( prec(stage, energy), on_total, opts, calib ) );
    };

    for( const double energy : plan.backbone_energies_keV )
      push( 1, energy );
    for( const double energy : plan.shape_energies_keV )
      for( int i = 0; i < plan.n_cos_theta * plan.n_phi; ++i )
        push( 2, energy );
    for( const double energy : plan.shape_energies_keV )
      for( int i = 0; i < plan.n_near_positions; ++i )
        push( 3, energy );
    for( const double energy : plan.shape_energies_keV )
      for( int i = 0; i < plan.n_back_cos_theta * plan.n_phi; ++i )
        cum.push_back( cum.back() + node_cost_s( opts.back_precision_scale * prec(4, energy),
                                                 opts.scans_stop_on_total, opts, calib ) );
    for( const double energy : plan.shape_energies_keV )
      for( int i = 0; i < plan.n_back_near_positions; ++i )
        cum.push_back( cum.back() + node_cost_s( opts.back_precision_scale * prec(5, energy),
                                                 opts.scans_stop_on_total, opts, calib ) );

    return cum;
  }//prior_cumulative_cost(...)


  /** "0.4", "5.2", "12" minutes - pre-formatted, because WString::arg(double) is locale-formatted
   with no say over the decimals. */
  std::string minutes_str( const double seconds )
  {
    const double minutes = seconds / 60.0;
    char buf[32];
    snprintf( buf, sizeof(buf), (minutes < 10.0) ? "%.1f" : "%.0f", minutes );
    return buf;
  }//minutes_str(...)


  /** "under a minute" / "N minute(s)" / "H.h hour(s)" for a predicted duration. */
  WString duration_phrase( const double seconds )
  {
    if( seconds < 60.0 )
      return WString::tr("mmr-est-under-minute");

    const double minutes = seconds / 60.0;
    if( minutes >= 90.0 )
    {
      char buf[32];
      snprintf( buf, sizeof(buf), "%.1f", minutes / 60.0 );
      return WString::tr("mmr-est-hours").arg( string(buf) );
    }

    return WString::tr("mmr-est-minutes").arg( static_cast<int>( std::ceil(minutes) ) );
  }//duration_phrase(...)


  /** Attaches a generated `response` to `drf`, a copy of the seed DRF - or, without one, of the
   foreground's detector.  The response was made with the seed's efficiency multiple (1 with no seed;
   see #generationOptions), and the multiple goes with the response (DetectorPeakResponse::
   setCeeloResponse), so a copy of some other detector takes the response's rather than tripping
   setCeeloResponse's check that a response was made for the DRF it is attached to.  (A copy that
   already carries a response adopts the new one's scale on its own.) */
  void attach_generated_response( DetectorPeakResponse &drf,
                                  const shared_ptr<const ceelo::DetectorResponse> &response )
  {
    assert( response );
    if( !drf.ceeloResponse() && (drf.efficiencyMultiple() != response->efficiency_scale) )
      drf.setEfficiencyMultiple( response->efficiency_scale );
    drf.setCeeloResponse( response );
    assert( drf.efficiencyMultiple() == response->efficiency_scale );

    // A seed's curve is quoted against whatever diameter it states (typed for a diameter-only
    //  characterization, say); put it on the active crystal face the response quotes its intrinsic
    //  against, so the response, the curve and the flat-disk model share one disk.
    CeeLoUtils::restateOnActiveFace( drf );
  }//attach_generated_response(...)
}//namespace


vector<ceelo::GroundingPoint> MakeMcResponseForDrf::groundingPointsForDrf(
                            const shared_ptr<const DetectorPeakResponse> &drf,
                            const ceelo::GeometryDescriptor &geom,
                            bool &curve_derived )
{
    vector<ceelo::GroundingPoint> answer;
    curve_derived = false;

    if( !drf || !drf->isValid() )
      return answer;

    // An imported grid is the detector's efficiency at any position - far better than its legacy
    //  curve, which is only a far-field sample of it.
    if( drf->hasImportedGrid() )
    {
      curve_derived = true;  //sampled from the grid, not measured
      return DetEffG2kPar::groundingPoints( *drf->ceeloResponse() );
    }

    const shared_ptr<const MeasuredDrfPoints> raw = drf->measuredPoints();
    if( raw && !raw->empty() )
    {
      answer = CeeLoUtils::groundingPoints( raw->points() );

      if( !answer.empty() )
        return answer;
    }//if( raw && !raw->empty() )

    if( drf->isFixedGeometry() )
      return answer;  //no geometry to map a fixed-geometry curve through

    // Curve fallback: the legacy intrinsic curve as absolute efficiencies at one distance - the
    //  same anchor the curve transfer uses (CeeLoUtils::transferAnchorForDrf): the far field, where
    //  the flat-disk reconstruction is trustworthy, or the distance an absolute curve was stated
    //  at.  This used to anchor at max(50 cm, 10a), close enough in that the flat-disk near-field
    //  error (~11% for a 3x3 NaI at 50 cm) was baked into the grounding.
    curve_derived = true;

    const CeeLoUtils::TransferAnchor anchor = CeeLoUtils::transferAnchorForDrf( drf, geom, -1.0 );
    for( size_t i = 0; i < anchor.curve.energies_keV.size(); ++i )
    {
      ceelo::GroundingPoint gp;
      gp.energy_keV = anchor.curve.energies_keV[i];
      gp.measured_eff = anchor.curve.eff[i];
      gp.frac_stat_sigma = (i < anchor.curve.frac_sigma.size()) ? anchor.curve.frac_sigma[i]
                                                                : CeeLoUtils::sm_default_anchor_frac_sigma;
      gp.frac_cert_sigma = 0.0;
      gp.source_key = "legacy-curve";
      gp.distance_cm = anchor.ref_distance_cm;
      gp.cos_theta = 1.0;
      answer.push_back( std::move(gp) );
    }//for( anchor points )

    return answer;
}//groundingPointsForDrf(...)


MakeMcResponseForDrf::MakeMcResponseForDrf( InterSpec *viewer,
                            std::shared_ptr<const DetectorPeakResponse> seed_drf )
  : WContainerWidget(),
    m_interspec( viewer ),
    m_seedDrf( seed_drf ),
    m_seedProvider(),
    m_geometry( nullptr ),
    m_method( nullptr ),
    m_profile( nullptr ),
    m_precision( nullptr ),
    m_customPrecision( nullptr ),
    m_anchorAngles( nullptr ),
    m_backCoverage( nullptr ),
    m_energyMin( nullptr ),
    m_energyMax( nullptr ),
    m_energyRangeRow( nullptr ),
    m_spectrumMaxProvider(),
    m_backInfo( nullptr ),
    m_groundCb( nullptr ),
    m_groundInfo( nullptr ),
    m_groundRow( nullptr ),
    m_groundInfoRow( nullptr ),
    m_anchorInfo( nullptr ),
    m_refDistance( nullptr ),
    m_estimate( nullptr ),
    m_profileRow( nullptr ),
    m_precRow( nullptr ),
    m_anchorAnglesRow( nullptr ),
    m_backCoverageRow( nullptr ),
    m_backInfoRow( nullptr ),
    m_anchorInfoRow( nullptr ),
    m_anchorRow( nullptr ),
    m_generate( nullptr ),
    m_hideGenerateButton( false ),
    m_autoBuildTransfer( true ),
    m_anchorHidden( false ),
    m_gridResponse{},
    m_gridNote( nullptr ),
    m_gridFepOnly{},
    m_gridWithTotal{},
    m_totalGeometryKey(),
    m_formBaseline{},
    m_formBaselineState(),
    m_gridGeomRow( nullptr ),
    m_revertGeomBtn( nullptr ),
    m_importGeomBtn( nullptr ),
    m_importGeomDialog(),
    m_importGeomUpload( nullptr ),
    m_gridTotalInfo( nullptr ),
    m_gridTotalRow( nullptr ),
    m_cancelBtn( nullptr ),
    m_progress( nullptr ),
    m_status( nullptr ),
    m_chartBox( nullptr ),
    m_chart( nullptr ),
    m_chartMode( nullptr ),
    m_chartDistance( nullptr ),
    m_chartRangeSet( false ),
    m_restoringState( false ),
    m_seedingFromDrf( false ),
    m_generationId( 0 ),
    m_cancelFlag( nullptr ),
    m_result( nullptr ),
    m_validationChanged(),
    m_geometryChanged(),
    m_geometryImported(),
    m_hideChart( false ),
    m_responseGenerated(),
    m_updatedDrf(),
    m_calibration( nullptr ),
    m_calibrationId( 0 ),
    m_calibrating( false ),
    m_shown( false ),
    m_calibTimer( nullptr ),
    m_generating( false ),
    m_progressSnapshot( nullptr ),
    m_progressTimer( nullptr ),
    m_generationStart(),
    m_runGeometryKey(),
    m_nodesTotal( 0 ),
    m_priorCumulative(),
    m_transferAnchors( false ),
    m_nearFieldTotalRun( false )
{
  assert( m_interspec );
  wApp->useStyleSheet( "InterSpec_resources/MakeMcResponseForDrf.css" );
  m_interspec->useMessageResourceBundle( "MakeMcResponseForDrf" );

  addStyleClass( "MakeMcResponseForDrf" );

  const shared_ptr<const ceelo::DetectorResponse> seed_resp
                             = m_seedDrf ? m_seedDrf->ceeloResponse() : nullptr;
  if( DetEffG2kPar::isGridResponse( seed_resp ) )
  {
    m_gridResponse = seed_resp;

    // A total it already carries was generated for the DRF's Monte-Carlo geometry.
    if( seed_resp->tot_eff.characterized() )
    {
      m_gridWithTotal = seed_resp;
      const shared_ptr<const ceelo::GeometryDescriptor> mc_geom = m_seedDrf->monteCarloGeometry();
      m_totalGeometryKey = (mc_geom ? *mc_geom : seed_resp->descriptor).to_xml_string();
    }
  }//if( the seed carries an imported grid )

  //Geometry
  GroupBox *geomBox = addNew<GroupBox>( WString::tr("mmr-geometry-title") );
  geomBox->addStyleClass( "McGeomBox" );
  m_geometry = geomBox->addNew<DetectorGeometryInput>( m_interspec );
  setFormBaseline( m_geometry->seedFromDrf( m_seedDrf ) );  //the DRFs own geometry, when it has one
  m_geometry->changed().connect( this, &MakeMcResponseForDrf::handleGeometryChanged );

  if( m_gridResponse )
  {
    // The geometry stays editable for a grid - it is what a Monte Carlo of the detector uses - so
    //  say what an edit does and does not change, and offer the way back.
    m_gridGeomRow = geomBox->addNew<WContainerWidget>();
    m_gridGeomRow->addStyleClass( "McGridGeomRow" );
    WText *geomNote = m_gridGeomRow->addNew<WText>( WString::tr("mmr-grid-geom-edited") );
    geomNote->addStyleClass( "McUpgradeNote" );
    geomNote->setInline( false );
    m_revertGeomBtn = m_gridGeomRow->addNew<WPushButton>( WString::tr("mmr-grid-geom-revert") );
    m_revertGeomBtn->clicked().connect( this, &MakeMcResponseForDrf::revertToImportedGeometry );
    m_gridGeomRow->hide();
  }//if( m_gridResponse )

  // The geometry can be taken from another detector file - e.g., for a detector with no recorded
  //  shape, or to replace a guessed or mistyped one.
  m_importGeomBtn = m_geometry->footerActions()->addNew<WPushButton>( WString::tr("mmr-import-geom-btn") );
  m_importGeomBtn->addStyleClass( "LinkBtn McImportGeomBtn" );
  m_importGeomBtn->setToolTip( WString::tr("mmr-tt-import-geom") );
  m_importGeomBtn->clicked().connect( this, &MakeMcResponseForDrf::showImportGeometryDialog );

  //Characterization options - a label/input table, so the inputs line up with each other and with
  //  the geometry form above (see `DgiTable` in DetectorGeometryInput).
  GroupBox *optsBox = addNew<GroupBox>( WString::tr("mmr-options-title") );
  optsBox->addStyleClass( "McOptsBox" );

  WTable *optsTable = optsBox->addNew<WTable>();
  optsTable->addStyleClass( "McOptsTable" );

  int opt_row = 0;
  auto add_row = [optsTable,&opt_row]( const WString &label ) -> WTableCell * {
    optsTable->elementAt( opt_row, 0 )->addNew<WLabel>( label );
    WTableCell *cell = optsTable->elementAt( opt_row, 1 );
    ++opt_row;
    return cell;
  };

  //A full-width row, for the notes/estimates that read as prose rather than a labeled field.
  auto add_wide_row = [optsTable,&opt_row]() -> WTableCell * {
    WTableCell *cell = optsTable->elementAt( opt_row, 0 );
    cell->setColumnSpan( 2 );
    ++opt_row;
    return cell;
  };

  {
    WTableCell *cell = add_row( WString::tr("mmr-method") );
    m_method = cell->addNew<WComboBox>();
  }

  m_method->addItem( WString::tr("mmr-method-full-mc") );        //Method::FullMc
  m_method->addItem( WString::tr("mmr-method-quick-mc") );       //Method::QuickMc
  m_method->addItem( WString::tr("mmr-method-curve-transfer") ); //Method::CurveTransfer
  if( m_gridResponse )
    m_method->addItem( WString::tr("mmr-method-imported-grid") ); //Method::ImportedGrid
  m_method->setCurrentIndex( 0 );
  m_method->activated().connect( this, &MakeMcResponseForDrf::handleMethodChanged );
  HelpSystem::attachToolTipOn( m_method, WString::tr("mmr-tt-method"), true );

  if( m_gridResponse )
  {
    m_gridNote = add_wide_row()->addNew<WText>( WString::tr("mmr-grid-replaced-note") );
    m_gridNote->addStyleClass( "McUpgradeNote" );
    m_gridNote->setInline( false );

    m_gridTotalInfo = add_wide_row()->addNew<WText>( "" );
    m_gridTotalRow = optsTable->rowAt( opt_row - 1 );
    m_gridTotalInfo->addStyleClass( "McAnchorInfo" );
    m_gridTotalInfo->setInline( false );
  }
  // When the DRF already carries a quick/transfer response, nudge toward the
  //  full characterization as the accuracy upgrade.
  if( seed_resp && seed_resp->model_transfer.has_value() )
  {
    WText *upgradeNote = add_wide_row()->addNew<WText>( WString::tr("mmr-upgrade-note") );
    upgradeNote->addStyleClass( "McUpgradeNote" );
    upgradeNote->setInline( false );
  }

  m_profile = add_row( WString::tr("mmr-profile") )->addNew<WComboBox>();
  m_profileRow = optsTable->rowAt( opt_row - 1 );
  m_profile->addItem( WString::tr("mmr-profile-general") );
  m_profile->addItem( WString::tr("mmr-profile-farfield") );
  m_profile->addItem( WString::tr("mmr-profile-contact") );
  m_profile->setCurrentIndex( 0 );
  m_profile->activated().connect( this, &MakeMcResponseForDrf::handleOptionChanged );
  HelpSystem::attachToolTipOn( m_profile, WString::tr("mmr-tt-profile"), true );

  // A far-field scan beside and behind the detector, so a source there (an Activity/Shielding fit
  //  with offsets) is answered from Monte Carlo rather than extrapolated or refused.
  m_backCoverage = add_row( WString::tr("mmr-back-coverage") )->addNew<WComboBox>();
  m_backCoverageRow = optsTable->rowAt( opt_row - 1 );
  m_backCoverage->addItem( WString::tr("mmr-back-coverage-none") );    //idx0
  m_backCoverage->addItem( WString::tr("mmr-back-coverage-coarse") );  //idx1
  m_backCoverage->addItem( WString::tr("mmr-back-coverage-fine") );    //idx2
  m_backCoverage->setCurrentIndex( 1 );
  m_backCoverage->activated().connect( this, &MakeMcResponseForDrf::handleOptionChanged );
  HelpSystem::attachToolTipOn( m_backCoverage, WString::tr("mmr-tt-back-coverage"), true );

  m_backInfo = add_wide_row()->addNew<WText>( WString::tr("mmr-back-no-structure") );
  m_backInfoRow = optsTable->rowAt( opt_row - 1 );
  m_backInfo->addStyleClass( "McAnchorInfo" );
  m_backInfo->setInline( false );
  m_backInfoRow->hide();

  WTableCell *precCell = add_row( WString::tr("mmr-precision") );
  m_precRow = optsTable->rowAt( opt_row - 1 );
  m_precision = precCell->addNew<WComboBox>();
  m_precision->addItem( WString::tr("mmr-precision-fast") );      //idx0: 1%
  m_precision->addItem( WString::tr("mmr-precision-normal") );    //idx1: 0.3%
  m_precision->addItem( WString::tr("mmr-precision-balanced") );  //idx2: relax_mild (0.3% base, relaxed high-E)
  m_precision->addItem( WString::tr("mmr-precision-thorough") );  //idx3: 0.1%
  m_precision->addItem( WString::tr("mmr-precision-custom") );    //idx4
  m_precision->setCurrentIndex( 1 );
  m_precision->activated().connect( this, &MakeMcResponseForDrf::handlePrecisionChanged );
  HelpSystem::attachToolTipOn( m_precision, WString::tr("mmr-tt-precision"), true );

  m_customPrecision = precCell->addNew<WLineEdit>();
  m_customPrecision->setTextSize( 5 );
  m_customPrecision->setPlaceholderText( "0.3%" );
  m_customPrecision->changed().connect( this, &MakeMcResponseForDrf::handleOptionChanged );
  m_customPrecision->hide();

  // The energies the Monte Carlo covers; a blank field is the automatic value it shows greyed.
  {
    WTableCell *cell = add_row( WString::tr("mmr-energy-range") );
    m_energyRangeRow = optsTable->rowAt( opt_row - 1 );
    cell->addStyleClass( "McEnergyRange" );
    m_energyMin = cell->addNew<WLineEdit>();
    cell->addNew<WText>( WString::tr("mmr-energy-range-to") );
    m_energyMax = cell->addNew<WLineEdit>();
    cell->addNew<WText>( WString::tr("mmr-energy-range-unit") );
    for( WLineEdit * const edit : { m_energyMin, m_energyMax } )
    {
      edit->setTextSize( 6 );
      edit->setValidator( std::make_shared<WDoubleValidator>( 10.0, 10000.0 ) );
      WidgetUtils::acceptThousandsCommas( edit );
      edit->changed().connect( this, &MakeMcResponseForDrf::handleOptionChanged );
      HelpSystem::attachToolTipOn( edit, WString::tr("mmr-tt-energy-range"), true );
    }
  }

  m_anchorAngles = add_row( WString::tr("mmr-anchor-angles") )->addNew<WComboBox>();
  m_anchorAnglesRow = optsTable->rowAt( opt_row - 1 );
  m_anchorAngles->addItem( WString::tr("mmr-anchor-angles-1") );  //on-axis only
  m_anchorAngles->addItem( WString::tr("mmr-anchor-angles-3") );  //3 cos-theta anchors
  m_anchorAngles->setCurrentIndex( 1 );  //3 anchors: off-axis FEP + real HPGe total
  m_anchorAngles->activated().connect( this, &MakeMcResponseForDrf::handleOptionChanged );
  HelpSystem::attachToolTipOn( m_anchorAngles, WString::tr("mmr-tt-anchor-angles"), true );
  m_anchorAnglesRow->hide();

  // Whether the MC response gets corrected to the detectors own measured efficiency, and what it
  //  would be corrected against - the difference between "this detector, measured" and "a detector
  //  of this shape, computed".
  {
    WTableCell *cell = add_row( WString::tr("mmr-grounding") );
    m_groundRow = optsTable->rowAt( opt_row - 1 );
    m_groundCb = cell->addNew<WCheckBox>( WString::tr("mmr-grounding-cb") );
    m_groundCb->setChecked( true );
    m_groundCb->changed().connect( this, &MakeMcResponseForDrf::handleOptionChanged );
    HelpSystem::attachToolTipOn( m_groundCb, WString::tr("mmr-tt-grounding"), true );
  }

  m_groundInfo = add_wide_row()->addNew<WText>( "" );
  m_groundInfoRow = optsTable->rowAt( opt_row - 1 );
  m_groundInfo->addStyleClass( "McAnchorInfo" );
  m_groundInfo->setInline( false );

  m_anchorInfo = add_wide_row()->addNew<WText>( "" );
  m_anchorInfoRow = optsTable->rowAt( opt_row - 1 );
  m_anchorInfo->addStyleClass( "McAnchorInfo" );
  m_anchorInfo->setInline( false );
  m_anchorInfoRow->hide();

  m_refDistance = add_row( WString::tr("mmr-ref-distance") )->addNew<WLineEdit>();
  m_anchorRow = optsTable->rowAt( opt_row - 1 );
  m_refDistance->setTextSize( 10 );
  {
    auto validator = std::make_shared<WRegExpValidator>( PhysicalUnits::sm_distanceUnitOptionalRegex );
    validator->setFlags( Wt::RegExpFlag::MatchCaseInsensitive );
    validator->setInvalidNoMatchText( WString::tr("dgi-tt-dist-format") );
    m_refDistance->setValidator( validator );
    WidgetUtils::acceptThousandsCommas( m_refDistance );
    WidgetUtils::addMissingDistanceUnit( m_refDistance );
  }
  m_refDistance->changed().connect( this, &MakeMcResponseForDrf::handleGeometryChanged );
  HelpSystem::attachToolTipOn( m_refDistance, WString::tr("mmr-tt-ref-distance"), true );
  m_anchorRow->hide();

  m_estimate = add_wide_row()->addNew<WText>( "" );
  m_estimate->addStyleClass( "McEstimate" );
  m_estimate->setInline( false );

  //Run row - inside the group box, since running is what these options configure.
  WContainerWidget *runRow = optsBox->addNew<WContainerWidget>();
  runRow->addStyleClass( "McRunRow" );
  m_status = runRow->addNew<WText>( "" );
  m_status->addStyleClass( "McStatus" );
  m_generate = runRow->addNew<WPushButton>( WString::tr("mmr-generate-btn") );
  //A lambda, not the slot directly: startGeneration() returns whether it actually started.
  m_generate->clicked().connect( this, [this](){ startGeneration(); } );
  m_cancelBtn = runRow->addNew<WPushButton>( WString::tr("Cancel") );
  m_cancelBtn->clicked().connect( this, &MakeMcResponseForDrf::cancelGeneration );
  m_cancelBtn->hide();
  m_progress = optsBox->addNew<WProgressBar>();
  m_progress->setRange( 0.0, 1.0 );
  m_progress->hide();

  // The calibration probe waits out a burst of edits; the progress timer only runs during a
  //  generation.  Plain WObjects owned here (no widget parent).
  m_calibTimer = make_unique<WTimer>();
  m_calibTimer->setSingleShot( true );
  m_calibTimer->setInterval( std::chrono::milliseconds(1500) );
  m_calibTimer->timeout().connect( this, &MakeMcResponseForDrf::startTimeCalibration );

  m_progressTimer = make_unique<WTimer>();
  m_progressTimer->setInterval( std::chrono::milliseconds(2000) );
  m_progressTimer->timeout().connect( this, &MakeMcResponseForDrf::refreshProgressText );

  // Response preview: per-angle efficiency curves for the generated response.
  //  Hidden until a response exists.
  m_chartBox = addNew<GroupBox>( WString::tr("mmr-chart-title") );
  m_chartBox->addStyleClass( "McChartBox" );

  WContainerWidget *chartCtrlRow = m_chartBox->addNew<WContainerWidget>();
  chartCtrlRow->addStyleClass( "McChartCtrlRow" );
  chartCtrlRow->addNew<WLabel>( WString::tr("mmr-chart-mode") );
  m_chartMode = chartCtrlRow->addNew<WComboBox>();
  m_chartMode->addItem( WString::tr("mmr-chart-mode-absolute") );   //idx0
  m_chartMode->addItem( WString::tr("mmr-chart-mode-intrinsic") );  //idx1
  m_chartMode->setCurrentIndex( 0 );
  m_chartMode->activated().connect( this, &MakeMcResponseForDrf::handleChartOptionChanged );

  WLabel *distLabel = chartCtrlRow->addNew<WLabel>( WString::tr("mmr-chart-distance") );
  m_chartDistance = chartCtrlRow->addNew<WLineEdit>( "25 cm" );
  m_chartDistance->setTextSize( 8 );
  distLabel->setBuddy( m_chartDistance );
  WidgetUtils::addMissingDistanceUnit( m_chartDistance );
  WidgetUtils::acceptThousandsCommas( m_chartDistance );
  m_chartDistance->changed().connect( this, &MakeMcResponseForDrf::handleChartOptionChanged );
  m_chartDistance->enterPressed().connect( this, &MakeMcResponseForDrf::handleChartOptionChanged );
  HelpSystem::attachToolTipOn( m_chartDistance, WString::tr("mmr-tt-chart-distance"), true );

  m_chart = m_chartBox->addNew<DrfChart>();
  m_chart->addStyleClass( "McChart" );
  m_chart->setShowFwhm( false );  //this chart previews the geometrys efficiency, not the FWHM

  m_chartBox->hide();

  // Open on the support the detector actually has, rather than on a default the user then has to
  //  correct: the method that produced its response, or - for a detector that states its shape and
  //  has an efficiency but no response - the no-MC transfer, which is the only support that can be
  //  had without a run, and which builds itself the moment the geometry is usable.
  //
  // Deliberately NOT for a DRF whose geometry is only the cylinder guessed from its diameter: a
  //  transfer built on a guessed shape would be attached, silently, by the next "Use".
  if( m_gridResponse )
    m_method->setCurrentIndex( static_cast<int>(Method::ImportedGrid) );
  else if( seed_resp )
  {
    m_method->setCurrentIndex( static_cast<int>(seed_resp->provenance.method) );
    restoreGenerationChoices( *seed_resp );
  }
  else if( m_seedDrf && m_seedDrf->isValid() && m_seedDrf->geometry() )
    m_method->setCurrentIndex( static_cast<int>(Method::CurveTransfer) );

  m_seedingFromDrf = true;
  handleMethodChanged();   //row visibility for the selected method; clears m_result
  m_seedingFromDrf = false;

  if( m_gridResponse )
  {
    syncGridResult();  //the grid, with the total it carries (current for the seeded geometry)
    m_status->setText( WString::tr("mmr-status-grid") );
  }else if( seed_resp )
  {
    // The response the DRF already carries; showing it is the point of opening on its method.
    m_result = seed_resp;
    m_status->setText( WString::tr("mmr-status-existing") );
    m_validationChanged.emit( true );
    updateResponseChart();
  }else
  {
    handleGeometryChanged();  //lets the no-MC transfer build itself, now that seeding is done
  }
}//MakeMcResponseForDrf constructor


MakeMcResponseForDrf::~MakeMcResponseForDrf()
{
  // The worker only holds the cancel flag and plain strings - never `this` -
  //  so all we need to do is ask any in-flight generation to stop.
  if( m_cancelFlag )
    m_cancelFlag->store( true );
  if( m_calibTimer )
    m_calibTimer->stop();
  if( m_progressTimer )
    m_progressTimer->stop();
}//~MakeMcResponseForDrf()


void MakeMcResponseForDrf::setGeometryFromDescriptor( const ceelo::GeometryDescriptor &geometry,
                                                      const std::vector<std::string> &notes )
{
  m_geometry->setFromDescriptor( geometry, notes );
  setFormBaseline( make_shared<const ceelo::GeometryDescriptor>( geometry ) );
  handleGeometryChanged();   //refresh estimate / anchor / any generated result
}//setGeometryFromDescriptor(...)


void MakeMcResponseForDrf::setSeedDrf( std::shared_ptr<const DetectorPeakResponse> seed_drf )
{
  m_seedDrf = seed_drf;

  // Only refresh the rows that read the seed; deliberately NOT seedFromDrf()/method resets/
  //  auto-generate - the owner has already applied its edits and drives generation itself.
  updateAnchorInfo();
  updateGroundingInfo();
  updateResponseChart();
  updateEstimate();
}//setSeedDrf(...)


void MakeMcResponseForDrf::setSeedProvider( std::function<std::shared_ptr<const DetectorPeakResponse>()> provider )
{
  m_seedProvider = std::move( provider );
  refreshSeedFromProvider();
}//setSeedProvider(...)


void MakeMcResponseForDrf::refreshSeedFromProvider()
{
  if( !m_seedProvider )
    return;

  // Pulled before every generation, so an automatic rebuild cannot anchor on a seed that predates
  //  the owner's edits (which would produce a response that ignores them while looking current).
  const std::shared_ptr<const DetectorPeakResponse> seed = m_seedProvider();
  if( seed )
    setSeedDrf( seed );
}//refreshSeedFromProvider()


void MakeMcResponseForDrf::setGenerateButtonHidden( bool hidden )
{
  m_hideGenerateButton = hidden;
  if( m_generate && hidden )
  {
    m_generate->hide();
    // Its click handler calls startGeneration() directly rather than through the owner, so a run
    //  started that way would leave the owner's footer button enabled over it.  No path shows this
    //  button again while the flag is set, so this is defence in depth against a forged
    //  client-side signal rather than a fix for anything reachable.
    m_generate->setEnabled( false );
  }
}//setGenerateButtonHidden(...)


bool MakeMcResponseForDrf::generationReady() const
{
  return m_geometry->generationReady();
}//generationReady()


std::string MakeMcResponseForDrf::geometryProblem() const
{
  return m_geometry->problemDescription();
}//geometryProblem()


Wt::Signal<bool> &MakeMcResponseForDrf::validationChanged()
{
  return m_validationChanged;
}


bool MakeMcResponseForDrf::hasResult() const
{
  return !!m_result;
}


std::shared_ptr<const ceelo::DetectorResponse> MakeMcResponseForDrf::generatedResponse() const
{
  return m_result;
}


int MakeMcResponseForDrf::generationId() const
{
  return m_generationId;
}


bool MakeMcResponseForDrf::isGenerating() const
{
  return m_generating;
}


Wt::Signal<> &MakeMcResponseForDrf::userChangedNoRegen()
{
  return m_userChangedNoRegen;
}


Wt::Signal<std::shared_ptr<ceelo::DetectorResponse>> &MakeMcResponseForDrf::responseGenerated()
{
  return m_responseGenerated;
}


Wt::Signal<std::shared_ptr<DetectorPeakResponse>> &MakeMcResponseForDrf::updatedDrf()
{
  return m_updatedDrf;
}


bool MakeMcResponseForDrf::State::operator==( const State &rhs ) const
{
  return (method == rhs.method)
         && (profile == rhs.profile)
         && (precision == rhs.precision)
         && (anchorAngles == rhs.anchorAngles)
         && (backCoverage == rhs.backCoverage)
         && (chartMode == rhs.chartMode)
         && (groundToMeasured == rhs.groundToMeasured)
         && (customPrecision == rhs.customPrecision)
         && (refDistance == rhs.refDistance)
         && (chartDistance == rhs.chartDistance)
         && (energyMin == rhs.energyMin)
         && (energyMax == rhs.energyMax)
         && (result == rhs.result)
         && (status == rhs.status)
         && (geometry == rhs.geometry)
         && (gridWithTotal == rhs.gridWithTotal)
         && (totalGeometryKey == rhs.totalGeometryKey);
}//State::operator==


MakeMcResponseForDrf::State MakeMcResponseForDrf::currentState() const
{
  State state;

  state.method = m_method->currentIndex();
  state.profile = m_profile->currentIndex();
  state.precision = m_precision->currentIndex();
  state.anchorAngles = m_anchorAngles->currentIndex();
  state.backCoverage = m_backCoverage->currentIndex();
  state.chartMode = m_chartMode->currentIndex();
  state.groundToMeasured = m_groundCb->isChecked();
  state.customPrecision = m_customPrecision->text().toUTF8();
  state.refDistance = m_refDistance->text().toUTF8();
  state.chartDistance = m_chartDistance->text().toUTF8();
  state.energyMin = m_energyMin->text().toUTF8();
  state.energyMax = m_energyMax->text().toUTF8();
  state.result = m_result;
  state.status = m_status->text().toUTF8();
  state.geometry = m_geometry->currentState();
  state.gridWithTotal = m_gridWithTotal;
  state.totalGeometryKey = m_totalGeometryKey;

  return state;
}//MakeMcResponseForDrf::currentState()


void MakeMcResponseForDrf::setState( const State &state )
{
  m_restoringState = true;

  // A generation that is still running would land on top of the state being restored; its finish
  //  handler is stale-guarded by the generation id.
  ++m_generationId;
  if( m_cancelFlag )
    m_cancelFlag->store( true );
  m_progress->hide();
  m_cancelBtn->hide();
  m_generating = false;
  setEditingEnabled( true );   //abandons a run without a finish handler, as handleMethodChanged does
  if( m_progressTimer )
    m_progressTimer->stop();
  ++m_calibrationId;   //a probe in flight belongs to the state being replaced
  m_calibrating = false;
  if( m_calibTimer )
    m_calibTimer->stop();

  m_method->setCurrentIndex( state.method );
  m_profile->setCurrentIndex( state.profile );
  m_precision->setCurrentIndex( state.precision );
  m_anchorAngles->setCurrentIndex( state.anchorAngles );
  m_backCoverage->setCurrentIndex( state.backCoverage );
  m_chartMode->setCurrentIndex( state.chartMode );
  m_groundCb->setChecked( state.groundToMeasured );
  m_customPrecision->setText( WString::fromUTF8(state.customPrecision) );
  m_refDistance->setText( WString::fromUTF8(state.refDistance) );
  m_chartDistance->setText( WString::fromUTF8(state.chartDistance) );
  m_energyMin->setText( WString::fromUTF8(state.energyMin) );
  m_energyMax->setText( WString::fromUTF8(state.energyMax) );

  m_geometry->setState( state.geometry );

  const bool had_result = !!m_result;
  m_result = state.result;
  m_gridWithTotal = state.gridWithTotal;
  m_totalGeometryKey = state.totalGeometryKey;

  // Re-sync the per-method row visibility and the estimate/anchor text without going through
  //  `handleMethodChanged`, which exists to *invalidate* a result on a user edit.
  updateMethodRows();
  m_generate->setEnabled( m_geometry->generationReady() );
  m_customPrecision->setHidden( m_precision->currentIndex() != 4 );

  m_status->setText( WString::fromUTF8(state.status) );
  updateAnchorInfo();
  updateGroundingInfo();
  updateEstimate();
  updateResponseChart();
  syncGridResult();   //the grid's rows; its result is the one just restored

  if( had_result != !!m_result )
    m_validationChanged.emit( !!m_result );

  m_restoringState = false;
}//MakeMcResponseForDrf::setState(...)


Wt::Signal<> &MakeMcResponseForDrf::userChanged()
{
  return m_userChanged;
}


MakeMcResponseForDrf::Method MakeMcResponseForDrf::selectedMethod() const
{
  switch( m_method->currentIndex() )
  {
    case 1: return Method::QuickMc;
    case 2: return Method::CurveTransfer;
    case 3: return m_gridResponse ? Method::ImportedGrid : Method::FullMc;
    default: return Method::FullMc;
  }
}//selectedMethod()


void MakeMcResponseForDrf::updateMethodRows()
{
  const Method method = selectedMethod();
  const bool grid = (method == Method::ImportedGrid);
  const bool no_mc = (method == Method::CurveTransfer);

  // The profile matters for an imported grid's total too: only General / Contact measure it close in.
  m_profileRow->setHidden( (method != Method::FullMc) && !grid );
  m_precRow->setHidden( no_mc );
  m_energyRangeRow->setHidden( no_mc || grid );  //an imported grid's total covers the grid's range
  m_anchorAnglesRow->setHidden( method != Method::QuickMc );
  // The transfer methods have no back scan; an imported grid's total efficiency does.
  m_backCoverageRow->setHidden( (method != Method::FullMc) && !grid );
  // The anchor rows are shown by updateAnchorInfo(), which every method change reaches.

  // The measured-curve transfer is instant and rebuilds automatically - no
  //  explicit "Generate" step (this is what guarantees that entering geometry
  //  and accepting the dialog always yields an attached, distance-aware
  //  response).  For an imported grid, generating makes its total efficiency.
  m_generate->setHidden( m_hideGenerateButton || no_mc );
  m_generate->setText( WString::tr( grid ? "mmr-generate-total-btn" : "mmr-generate-btn" ) );

  if( m_gridNote )
    m_gridNote->setHidden( grid );
  if( m_gridTotalRow )
    m_gridTotalRow->setHidden( !grid );
  if( m_gridGeomRow && !grid )
    m_gridGeomRow->hide();  //shown by syncGridResult, for an edited geometry

  updateImportGeometryLink();
}//updateMethodRows()


void MakeMcResponseForDrf::updateImportGeometryLink()
{
  if( m_importGeomBtn )
    m_importGeomBtn->setHidden( selectedMethod() == Method::ImportedGrid );
}//updateImportGeometryLink()


void MakeMcResponseForDrf::setAutoBuildTransfer( const bool build )
{
  m_autoBuildTransfer = build;
}//setAutoBuildTransfer(...)


void MakeMcResponseForDrf::setAnchorHidden( const bool hidden )
{
  m_anchorHidden = hidden;
  updateAnchorInfo();
}//setAnchorHidden(...)


Wt::Signal<> &MakeMcResponseForDrf::geometryImported()
{
  return m_geometryImported;
}


void MakeMcResponseForDrf::showImportGeometryDialog()
{
  wApp->require( "InterSpec_resources/BatchGuiWidget.js" );

  SimpleDialog *dialog = SimpleDialog::make<SimpleDialog>( WString::tr("mmr-import-geom-title") );
  dialog->addStyleClass( "McImportGeomDialog" );

  // The dialog body is the drop area (and click to browse).  Registered with setupOnDragEnterDom,
  //  so while it shows, the app does not take a drop as a spectrum file (see InterSpec.js).
  const bool isMobile = m_interspec && m_interspec->isMobile();
  WContainerWidget *drop = dialog->contents()->addNew<WContainerWidget>();
  drop->addStyleClass( "McImportGeomDrop" );
  WText *dropTxt = drop->addNew<WText>( WString::tr( isMobile ? "mmr-import-geom-drop-mobile"
                                                              : "mmr-import-geom-drop" ) );
  dropTxt->addStyleClass( "McImportGeomDropTitle" );
  dropTxt->setInline( false );
  WText *formatsTxt = drop->addNew<WText>( WString::tr("mmr-import-geom-body") );
  formatsTxt->addStyleClass( "McImportGeomDropSub" );
  formatsTxt->setInline( false );

  if( !m_importGeomUpload )
  {
    m_importGeomUpload = addChild( std::make_unique<FileDragUploadResource>() );
    m_importGeomUpload->fileDrop().connect( this, &MakeMcResponseForDrf::handleImportGeometryUpload );
  }

  drop->doJavaScript( "BatchInputDropUploadSetup(" + drop->jsRef() + ", '" + m_importGeomUpload->url() + "');" );
  drop->doJavaScript( "setupOnDragEnterDom(['" + drop->id() + "']);" );
  const string unregister_js = "if(window.removeOnDragEnterDom)removeOnDragEnterDom(['" + drop->id() + "']);";
  dialog->finished().connect( [unregister_js](){ wApp->doJavaScript( unregister_js ); } );

  dialog->addButton( WString::tr("Cancel"), WidgetUtils::ButtonRole::Dismiss );

  m_importGeomDialog = dialog;
}//showImportGeometryDialog()


void MakeMcResponseForDrf::handleImportGeometryUpload( const std::string &display_name,
                                                       const std::string &spool_file )
{
  // A file without a geometry leaves the dialog up for another try.  Several files dropped at once
  //  upload one after another; the first with a geometry is used, and the rest ignored.
  if( m_importGeomDialog && importGeometryFromUpload( spool_file, display_name ) )
  {
    m_importGeomDialog->accept();   //deletes itself later in the event loop
    m_importGeomDialog = nullptr;
  }

  m_importGeomUpload->clearSpooledFiles();  //read (or ignored) already
}//handleImportGeometryUpload(...)


bool MakeMcResponseForDrf::importGeometryFromUpload( const std::string &spool_file,
                                                     const std::string &display_name )
{
  shared_ptr<const ceelo::GeometryDescriptor> geom;
  string from_name;
  vector<string> parse_notes;  //why a file that parsed has no geometry (e.g., a zero crystal length)

  try
  {
    geom = DrfImport::geometryFromFile( spool_file, display_name, from_name, parse_notes );
  }catch( std::exception &e )
  {
    passMessage( WString::tr("mmr-import-geom-error").arg( Wt::Utils::htmlEncode(display_name) )
                   .arg( Wt::Utils::htmlEncode( string(e.what()) ) ), WarningWidget::WarningMsgHigh );
    return false;
  }//try / catch

  if( !geom )
  {
    // The notes are plain text from the parsers, and the message is XHTML
    WString msg = WString::tr("mmr-import-geom-none").arg( Wt::Utils::htmlEncode(display_name) );
    if( !parse_notes.empty() )
      msg = WString::tr("mmr-import-geom-none-why").arg( Wt::Utils::htmlEncode(display_name) )
                                                    .arg( Wt::Utils::htmlEncode(parse_notes.front()) );
    passMessage( msg, WarningWidget::WarningMsgHigh );
    return false;
  }//if( !geom )

  string note = "Geometry imported from " + display_name;
  if( !from_name.empty() && (from_name != display_name) )
    note += " (" + from_name + ")";
  note += ".";

  // Emits userChanged (through the form's change, and handleGeometryChanged), so an owner records
  //  this as one undo step.
  setGeometryFromDescriptor( *geom, { note } );
  m_geometryImported.emit();
  return true;
}//importGeometryFromUpload(...)


void MakeMcResponseForDrf::handleMethodChanged()
{
  const Method method = selectedMethod();

  updateMethodRows();

  // A result from a different method is not what the user is configuring;
  //  abandon any in-flight generation too (its finish handler is stale-guarded
  //  and balances the update lock itself), and take back the run-row UI.
  ++m_generationId;
  if( m_cancelFlag )
    m_cancelFlag->store( true );
  m_progress->hide();
  m_cancelBtn->hide();
  m_generating = false;
  setEditingEnabled( true );   //this path abandons a run without a finish handler
  if( m_progressTimer )
    m_progressTimer->stop();
  if( m_result )
  {
    m_result.reset();
    m_validationChanged.emit( false );
  }
  m_status->setText( "" );

  handleGeometryChanged();

  if( method == Method::ImportedGrid )
  {
    syncGridResult();
    m_status->setText( WString::tr("mmr-status-grid") );
  }

  if( !m_restoringState )
    m_userChanged.emit();
}//handleMethodChanged()


void MakeMcResponseForDrf::handleGeometryChanged()
{
  //Any geometry change invalidates a previously generated response - except the imported grid,
  //  whose FEP is tied to the imported geometry whatever the form says; only a total efficiency
  //  generated for some other geometry goes (and comes back if the edit is undone).
  if( selectedMethod() == Method::ImportedGrid )
  {
    syncGridResult();
  }else if( m_result )
  {
    m_result.reset();
    m_validationChanged.emit( false );
    m_status->setText( WString::tr("mmr-status-stale") );
    updateResponseChart();
  }

  m_generate->setEnabled( m_geometry->generationReady() );
  updateAnchorInfo();
  updateGroundingInfo();
  updateEstimate();
  scheduleTimeCalibration();  //a changed geometry has a different Monte-Carlo cost

  // Auto-build the instant transfer whenever the inputs are usable - except while the constructor
  //  is still seeding, where a response the DRF already carries is about to be installed.
  if( m_autoBuildTransfer && !m_seedingFromDrf
      && (selectedMethod() == Method::CurveTransfer) && m_geometry->generationReady() )
    startGeneration();

  if( !m_restoringState )
    m_userChanged.emit();

  m_geometryChanged.emit();
}//handleGeometryChanged()


CeeLoUtils::TransferAnchor MakeMcResponseForDrf::transferAnchor( const ceelo::GeometryDescriptor &gd ) const
{
  // The seed has its response detached (see #setSeedProvider), so the grid is not on it.
  if( m_gridResponse )
    return CeeLoUtils::gridTransferAnchor( *m_gridResponse, refDistanceOverrideCm() );

  // A DRF whose curve carries a covariance (a fitted equation's coefficient covariance, or per-point
  //  node covariance) is anchored on that curve with the covariance, so correlations between
  //  energies survive into the response; otherwise the raw-point / sampled-curve anchor.  The
  //  former takes no reference distance (see #anchorsOnCurveCovariance), so a stale typed one
  //  cannot reach it.
  if( anchorsOnCurveCovariance() )
    return CeeLoUtils::curveAnchorWithCovarianceForDrf( m_seedDrf, gd, -1.0 );
  return CeeLoUtils::transferAnchorForDrf( m_seedDrf, gd, refDistanceOverrideCm() );
}//transferAnchor(...)


bool MakeMcResponseForDrf::anchorsOnCurveCovariance() const
{
  if( m_gridResponse || !m_seedDrf )
    return false;
  const shared_ptr<const DetectorEfficiencyCurve> curve = m_seedDrf->efficiencyCurve();
  return (curve && curve->uncertainty() && !curve->uncertainty()->isEmpty());
}//anchorsOnCurveCovariance()


void MakeMcResponseForDrf::setMethod( const Method method )
{
  if( (method == Method::ImportedGrid) && !m_gridResponse )
    return;
  m_method->setCurrentIndex( static_cast<int>(method) );
  handleMethodChanged();
}//setMethod(...)


void MakeMcResponseForDrf::setProfile( const ceelo::ResponseProfile profile )
{
  int index = 0;  //General
  switch( profile )
  {
    case ceelo::ResponseProfile::FarField: index = 1; break;
    case ceelo::ResponseProfile::Contact:  index = 2; break;
    default:                               index = 0; break;
  }
  
  m_profile->setCurrentIndex( index );
  handleOptionChanged();
}//setProfile(...)


void MakeMcResponseForDrf::setPrecision( const Precision precision )
{
  m_precision->setCurrentIndex( static_cast<int>(precision) );
  handlePrecisionChanged();
}//setPrecision(...)


void MakeMcResponseForDrf::setSpectrumMaxEnergyProvider( std::function<double()> provider )
{
  m_spectrumMaxProvider = std::move( provider );
  updateEstimate();  //and the automatic range it shows
}//setSpectrumMaxEnergyProvider(...)


std::pair<double,double> MakeMcResponseForDrf::automaticEnergyRange() const
{
  // The measured points the response is corrected to (or the curve's range, when the detector has
  //  no points), as drf_generate_mc_response does
  vector<double> energies;
  if( m_seedDrf )
  {
    const shared_ptr<const MeasuredDrfPoints> points = m_seedDrf->measuredPoints();
    if( points && !points->empty() )
    {
      for( const MeasuredEffPoint &p : points->points() )
        energies.push_back( p.energy );
    }else if( m_seedDrf->upperEnergy() > m_seedDrf->lowerEnergy() )
    {
      energies = { m_seedDrf->lowerEnergy(), m_seedDrf->upperEnergy() };
    }
  }//if( m_seedDrf )

  double spectrum_max = 0.0;
  if( m_spectrumMaxProvider )
  {
    spectrum_max = m_spectrumMaxProvider();
  }else if( m_interspec )
  {
    const shared_ptr<const SpecUtils::Measurement> fore
                        = m_interspec->displayedHistogram( SpecUtils::SpectrumType::Foreground );
    if( fore && (fore->num_gamma_channels() > 1) )
      spectrum_max = fore->gamma_energy_max();
  }

  return CeeLoUtils::monteCarloEnergyRange( energies, spectrum_max );
}//automaticEnergyRange()


std::pair<double,double> MakeMcResponseForDrf::selectedEnergyRange() const
{
  const pair<double,double> automatic = automaticEnergyRange();

  // A valid entry replaces its end of the automatic range; a range that would then be empty is not
  //  what anyone meant, so it is the automatic one.
  const auto entered = []( const WLineEdit * const edit, const double automatic_value ) -> double {
    const string text = edit ? SpecUtils::trim_copy( edit->text().toUTF8() ) : string();
    double value = 0.0;
    if( text.empty() || !SpecUtils::parse_double( text.c_str(), text.size(), value )
        || !(value >= 10.0) || !(value <= 10000.0) )   //the fields' validator range
      return automatic_value;
    return value;
  };

  const double e_min = entered( m_energyMin, automatic.first );
  const double e_max = entered( m_energyMax, automatic.second );
  if( !(e_max > 1.01*e_min) )
    return automatic;
  return { e_min, e_max };
}//selectedEnergyRange()


void MakeMcResponseForDrf::updateEnergyRangePlaceholders()
{
  if( !m_energyMin || !m_energyMax )
    return;

  // Whole keV (printCompact would give "3E3"), with a decimal below 100 keV
  const auto keV_text = []( const double energy ) -> WString {
    char buf[32];
    snprintf( buf, sizeof(buf), (energy >= 100.0) ? "%.0f" : "%.1f", energy );
    return WString::fromUTF8( buf );
  };

  const pair<double,double> automatic = automaticEnergyRange();
  m_energyMin->setPlaceholderText( keV_text( automatic.first ) );
  m_energyMax->setPlaceholderText( keV_text( automatic.second ) );
}//updateEnergyRangePlaceholders()


void MakeMcResponseForDrf::setEditingEnabled( const bool enabled )
{
  // Individually, rather than disabling a parent: the run row must stay live so the user can still
  //  cancel, and Wt's isEnabled() reports an ancestor's state as the child's.
  if( m_geometry )
    m_geometry->setDisabled( !enabled );
  if( m_revertGeomBtn )
    m_revertGeomBtn->setEnabled( enabled );
  
  if( m_method )
    m_method->setEnabled( enabled );
  if( m_profile )
    m_profile->setEnabled( enabled );
  if( m_backCoverage )
    m_backCoverage->setEnabled( enabled );
  if( m_precision )
    m_precision->setEnabled( enabled );
  if( m_customPrecision )
    m_customPrecision->setEnabled( enabled );
  if( m_energyMin )
    m_energyMin->setEnabled( enabled );
  if( m_energyMax )
    m_energyMax->setEnabled( enabled );
  if( m_anchorAngles )
    m_anchorAngles->setEnabled( enabled );
  
  // Deliberately NOT the grounding checkbox: `groundToMeasured()` is defined as
  //  "enabled and checked", so disabling it here would read back as unchecked - and
  //  `currentState()` would record that, letting an undo/redo snapshot taken during a run
  //  silently turn grounding off.  It is one checkbox, and the run has already captured its
  //  grounding points by the time we get here.
}//setEditingEnabled(...)


void MakeMcResponseForDrf::setOffAxisAnchors( const bool use_off_axis )
{
  m_anchorAngles->setCurrentIndex( use_off_axis ? 1 : 0 );
  handleOptionChanged();
}//setOffAxisAnchors(...)


void MakeMcResponseForDrf::requireSideBackCoverage()
{
  if( m_backCoverage->currentIndex() == 0 )   //None
  {
    m_backCoverage->setCurrentIndex( 1 );     //Coarse
    handleOptionChanged();
  }
}//requireSideBackCoverage()


void MakeMcResponseForDrf::setChartHidden( const bool hidden )
{
  m_hideChart = hidden;
  if( m_chartBox && hidden )
    m_chartBox->hide();
  else if( m_chartBox && m_result )
    updateResponseChart();
}//setChartHidden(...)


Wt::Signal<> &MakeMcResponseForDrf::geometryChanged()
{
  return m_geometryChanged;
}


bool MakeMcResponseForDrf::geometryValid() const
{
  return m_geometry->isValid();
}


ceelo::GeometryDescriptor MakeMcResponseForDrf::geometryDescriptor() const
{
  return m_geometry->toDescriptor();
}


DetectorGeometryInput *MakeMcResponseForDrf::geometryInput()
{
  return m_geometry;
}


std::shared_ptr<const ceelo::GeometryDescriptor> MakeMcResponseForDrf::effectiveGeometry() const
{
  if( m_formBaseline && (m_geometry->currentState() == m_formBaselineState) )
    return m_formBaseline;
  return make_shared<const ceelo::GeometryDescriptor>( m_geometry->toDescriptor() );
}//effectiveGeometry()


void MakeMcResponseForDrf::setFormBaseline( std::shared_ptr<const ceelo::GeometryDescriptor> seeded_from )
{
  m_formBaseline = std::move( seeded_from );
  m_formBaselineState = m_geometry->currentState();
}//setFormBaseline(...)


std::shared_ptr<const ceelo::DetectorResponse> MakeMcResponseForDrf::gridFepOnly()
{
  if( !m_gridFepOnly && m_gridResponse )
  {
    m_gridFepOnly = m_gridResponse;

    // Only a grid that already carries a total needs re-making without it - an XML round trip of a
    //  multi-MB response, so not until a geometry edit actually makes that total stale.
    if( m_gridResponse->tot_eff.characterized() )
    {
      try
      {
        m_gridFepOnly = DetEffG2kPar::attachTotalEfficiency( *m_gridResponse, nullptr );
      }catch( std::exception &e )
      {
        cerr << "MakeMcResponseForDrf: failed to remove a stale total efficiency: " << e.what() << endl;
        assert( 0 );
      }
    }
  }//if( not made yet )

  return m_gridFepOnly;
}//gridFepOnly()


void MakeMcResponseForDrf::syncGridResult()
{
  if( !m_gridResponse || (selectedMethod() != Method::ImportedGrid) )
    return;

  string key;
  try
  {
    key = effectiveGeometry()->to_xml_string();
  }catch( std::exception & )
  {
    //an incomplete form: no total is current for it
  }

  const bool total_current = (m_gridWithTotal && !key.empty() && (key == m_totalGeometryKey));
  const shared_ptr<const ceelo::DetectorResponse> want = total_current ? m_gridWithTotal : gridFepOnly();
  if( want != m_result )
  {
    const bool had_result = !!m_result;
    m_result = want;
    if( !had_result )
      m_validationChanged.emit( true );
    updateResponseChart();
  }//if( want != m_result )

  if( m_gridGeomRow )
    m_gridGeomRow->setHidden( !key.empty() && (key == m_gridResponse->descriptor.to_xml_string()) );

  if( m_gridTotalInfo )
  {
    const char *msg = "mmr-grid-total-none";
    if( total_current )
      msg = "mmr-grid-total-current";
    else if( m_gridWithTotal )
      msg = "mmr-grid-total-stale";
    m_gridTotalInfo->setText( WString::tr(msg) );
  }//if( m_gridTotalInfo )
}//syncGridResult()


void MakeMcResponseForDrf::revertToImportedGeometry()
{
  if( !m_gridResponse )
    return;

  const shared_ptr<const ceelo::GeometryDescriptor> imported
                  = make_shared<const ceelo::GeometryDescriptor>( m_gridResponse->descriptor );
  m_geometry->setFromDescriptor( *imported );
  setFormBaseline( imported );
  handleGeometryChanged();
}//revertToImportedGeometry()


void MakeMcResponseForDrf::updateAnchorInfo()
{
  m_anchorRow->hide();  //shown below, only where a typed distance changes the transfer

  const bool shown = (selectedMethod() == Method::CurveTransfer) && !m_anchorHidden;
  m_anchorInfoRow->setHidden( !shown );
  if( !shown )
    return;

  if( !m_geometry->isValid() )
  {
    m_anchorInfo->setText( "" );
    return;
  }

  if( !m_gridResponse && (!m_seedDrf || !m_seedDrf->isValid()) )
  {
    m_anchorInfo->setText( WString::tr("mmr-anchor-no-curve") );
    return;
  }

  try
  {
    const ceelo::GeometryDescriptor gd = m_geometry->toDescriptor();
    const CeeLoUtils::TransferAnchor anchor = transferAnchor( gd );

    const WString dist_str = WString::fromUTF8( PhysicalUnits::printToBestLengthUnits(
                                                    anchor.ref_distance_cm * PhysicalUnits::cm ) );
    const int npoints = static_cast<int>( anchor.curve.energies_keV.size() );

    if( !anchor.curve_derived )
    {
      // Raw measured points pin the distance
      m_refDistance->setText( "" );
      m_anchorInfo->setText( WString::tr("mmr-anchor-src-points").arg( npoints ).arg( dist_str ) );
    }else if( anchorsOnCurveCovariance() )
    {
      m_anchorInfo->setText( WString::tr("mmr-anchor-src-curve-cov") );
    }else
    {
      // The imported grid, or the curve sampled through the flat-disk model: where it is sampled
      //  matters.  The field's text is only ever the user's override; the distance used when it
      //  is blank is its placeholder, so it follows the geometry and seed.
      m_refDistance->setPlaceholderText( dist_str );
      m_anchorRow->show();
      const char *msg = m_gridResponse ? "mmr-anchor-src-grid" : "mmr-anchor-src-curve";
      m_anchorInfo->setText( WString::tr(msg).arg( npoints ).arg( dist_str ) );
    }
  }catch( std::exception &e )
  {
    m_anchorInfo->setText( WString::tr("mmr-anchor-unusable")
                            .arg( WString::fromUTF8(e.what()) ) );
  }
}//updateAnchorInfo()


bool MakeMcResponseForDrf::groundToMeasured() const
{
  return (m_groundCb && m_groundCb->isEnabled() && m_groundCb->isChecked());
}//bool groundToMeasured() const


void MakeMcResponseForDrf::updateGroundingInfo()
{
  if( !m_groundCb || !m_groundInfo || !m_groundRow || !m_groundInfoRow )
    return;

  // The measured-curve transfer IS anchored on the measured efficiency by construction, so a
  //  separate grounding choice would be meaningless there - it has its own anchor row.
  const bool applies = (selectedMethod() == Method::FullMc) || (selectedMethod() == Method::QuickMc);
  m_groundRow->setHidden( !applies );
  m_groundInfoRow->setHidden( !applies );
  if( !applies )
  {
    m_groundInfo->setText( "" );
    return;
  }//if( !applies )

  size_t npoints = 0;
  bool curve_derived = false;
  if( m_gridResponse )
  {
    // The seed has its response detached, so ground to the grid itself (as startGeneration does).
    try
    {
      npoints = DetEffG2kPar::groundingPoints( *m_gridResponse ).size();
      curve_derived = true;
    }catch( std::exception & )
    {
    }
  }else if( m_geometry->isValid() )
  {
    try
    {
      const ceelo::GeometryDescriptor gd = m_geometry->toDescriptor();
      npoints = groundingPointsForDrf( m_seedDrf, gd, curve_derived ).size();
    }catch( std::exception & )
    {
    }
  }//if( m_gridResponse ) / else

  m_groundCb->setEnabled( npoints > 0 );

  if( npoints == 0 )
    m_groundInfo->setText( WString::tr("mmr-ground-none") );
  else if( !groundToMeasured() )
    m_groundInfo->setText( WString::tr("mmr-ground-off") );
  else
    m_groundInfo->setText( WString::tr( m_gridResponse ? "mmr-ground-grid"
                                        : (curve_derived ? "mmr-ground-curve" : "mmr-ground-points") )
                            .arg( static_cast<int>(npoints) ) );
}//void updateGroundingInfo()


double MakeMcResponseForDrf::refDistanceOverrideCm() const
{
  if( m_anchorHidden )
    return -1.0;

  string txt = m_refDistance->text().toUTF8();
  SpecUtils::trim( txt );
  if( txt.empty() )
    return -1.0;

  try
  {
    const double dist = PhysicalUnits::stringToDistance( txt );
    return (dist > 0.0) ? (dist / PhysicalUnits::cm) : -1.0;
  }catch( std::exception & )
  {
    return -1.0;
  }
}//refDistanceOverrideCm()


void MakeMcResponseForDrf::updateResponseChart()
{
  if( !m_chart || !m_chartBox )
    return;

  if( !m_result || m_hideChart )
  {
    m_chartBox->hide();
    m_chart->updateChart( nullptr );
    return;
  }

  // Wrap the generated response in a (throw-away) DetectorPeakResponse so the
  //  chart can sample it through the normal per-angle API.  Clone the seed/
  //  foreground DRF when available (keeps diameter / energy range), else a
  //  minimal far-field shell.
  shared_ptr<SpecMeas> foreground = m_interspec->measurment( SpecUtils::SpectrumType::Foreground );
  shared_ptr<const DetectorPeakResponse> base = m_seedDrf
                                        ? m_seedDrf
                                        : (foreground ? foreground->detector() : nullptr);
  shared_ptr<DetectorPeakResponse> preview;
  if( base )
    preview = make_shared<DetectorPeakResponse>( *base );

  // A seed with no efficiency curve of its own (a geometry-only import) is not "valid", and the
  //  chart refuses an invalid DRF for both the curve and the per-angle series - so give the preview
  //  the backbone curve sampled from the response, exactly as accepting it would.  Fall back to a
  //  unit formula shell (which is valid) if that fails, or when there is no seed at all.
  if( preview && !preview->isValid() )
  {
    try
    {
      CeeLoUtils::setLegacyEfficiencyFromResponse( *preview, m_result );
    }catch( std::exception & )
    {
      preview.reset();
    }
  }//if( preview && !preview->isValid() )

  if( !preview )
  {
    const double a_cm = CeeLoUtils::activeFaceRadius( m_result->descriptor );
    preview = make_shared<DetectorPeakResponse>( "preview", "" );
    preview->setIntrinsicEfficiencyFormula( "1.0", 2.0*a_cm*PhysicalUnits::cm,
                    PhysicalUnits::keV, 0.0f, 0.0f,
                    DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic );
  }//if( !preview )

  attach_generated_response( *preview, m_result );

  // Chart source distance (absolute mode); default to 25 cm when unparseable.
  double dist = 25.0 * PhysicalUnits::cm;
  try
  {
    string txt = m_chartDistance->text().toUTF8();
    SpecUtils::trim( txt );
    if( !txt.empty() )
    {
      const double d = PhysicalUnits::stringToDistance( txt );
      if( d > 0.0 )
        dist = d;
    }
  }catch( std::exception & )
  {
  }

  m_chart->setShowResponseAngles( true );
  m_chart->setSourceDistance( dist );
  m_chart->setIntrinsicEfficiency( m_chartMode->currentIndex() == 1 );
  m_chart->updateChart( preview );

  // Start on the DRFs valid range, but no further than 3 MeV - above that the curves are mostly
  //  empty chart.  Only the first showing picks a range; later re-draws (`updateChart`) reset it to
  //  the DRFs own initial range (DetectorPeakResponse::toJSON's "initialRange").
  if( !m_chartRangeSet )
  {
    const double lower = std::max( 0.0, preview->lowerEnergy() );
    double upper = preview->upperEnergy();
    if( upper <= (lower + 100.0) )   //the DRF didnt declare a usable range
      upper = 3000.0;
    m_chart->setXAxisRange( lower, std::min( upper, 3000.0 ) );
    m_chartRangeSet = true;
  }//if( !m_chartRangeSet )

  m_chartBox->show();
}//updateResponseChart()


void MakeMcResponseForDrf::invalidateResultForOptionChange()
{
  // The profile, precision, anchor-angle count and grounding choice all change what a run would
  //  produce, but none of them is part of the DRF content `DrfModifyCalc::seedFingerprint` hashes -
  //  so an owner's staleness test cannot see them, and a held result would read as still current.
  //  Drop it, the same way a method or geometry change does, so the owner's "Generate Response"
  //  offers the re-run the user just asked for instead of staying greyed over the old answer.
  //  Not for an imported grid: its result is the grid, which no option changes (a total it carries
  //  stays until regenerated).
  if( !m_result || (selectedMethod() == Method::ImportedGrid) )
    return;

  m_result.reset();
  m_validationChanged.emit( false );
  m_status->setText( WString::tr("mmr-status-stale") );
  updateResponseChart();
}//invalidateResultForOptionChange()


void MakeMcResponseForDrf::handleOptionChanged()
{
  invalidateResultForOptionChange();
  updateEstimate();

  if( !m_restoringState )
    m_userChanged.emit();
}//handleOptionChanged()


void MakeMcResponseForDrf::handleChartOptionChanged()
{
  updateResponseChart();

  // `userChangedNoRegen`, not `userChanged`: the chart distance and the absolute/intrinsic mode only
  //  change how the Response preview is DRAWN.  Reporting them as edits made an owner mark the
  //  generated response stale, so looking at the result you just computed - at a different distance -
  //  lit up "Generate Response" and made "Use" offer to regenerate.  They are still part of the
  //  tool's state, so the owner still needs them for its undo step.
  if( !m_restoringState )
    m_userChangedNoRegen.emit();
}//handleChartOptionChanged()


void MakeMcResponseForDrf::handlePrecisionChanged()
{
  m_customPrecision->setHidden( m_precision->currentIndex() != 4 );
  invalidateResultForOptionChange();
  updateEstimate();

  if( !m_restoringState )
    m_userChanged.emit();
}//handlePrecisionChanged()


bool MakeMcResponseForDrf::selectedRelaxMild() const
{
  return (m_precision->currentIndex() == 2);
}//selectedRelaxMild()


void MakeMcResponseForDrf::restoreGenerationChoices( const ceelo::DetectorResponse &resp )
{
  const ceelo::ResponseProvenance &prov = resp.provenance;
  if( prov.method == ceelo::ProductionMethod::CurveTransfer )
    return;  //no Monte Carlo: nothing was chosen beyond the method

  if( prov.method == ceelo::ProductionMethod::FullMc )  //transfer mode always runs Far-field
  {
    switch( prov.profile )
    {
      case ceelo::ResponseProfile::General:  m_profile->setCurrentIndex( 0 ); break;
      case ceelo::ResponseProfile::FarField: m_profile->setCurrentIndex( 1 ); break;
      case ceelo::ResponseProfile::Contact:  m_profile->setCurrentIndex( 2 ); break;
    }
  }//if( FullMc )

  // The precision options, by the target they run (see #selectedPrecision); anything else is custom.
  const double prec = prov.node_fep_precision;
  const bool relax = (prov.precision_profile == ceelo::PrecisionProfile::RelaxMild);
  const auto is = [prec]( const double target ){ return fabs( prec - target ) < 1.0E-6*target; };
  int prec_index = 4;
  if( relax && is(0.003) )
    prec_index = 2;
  else if( !relax && is(0.01) )
    prec_index = 0;
  else if( !relax && is(0.003) )
    prec_index = 1;
  else if( !relax && is(0.001) )
    prec_index = 3;
  m_precision->setCurrentIndex( prec_index );
  m_customPrecision->setHidden( prec_index != 4 );
  if( prec_index == 4 )
    m_customPrecision->setText( WString::fromUTF8( SpecUtils::printCompact( 100.0*prec, 4 ) + "%" ) );

  if( prov.back_coverage )
  {
    switch( *prov.back_coverage )
    {
      case ceelo::BackCoverage::None:   m_backCoverage->setCurrentIndex( 0 ); break;
      case ceelo::BackCoverage::Coarse: m_backCoverage->setCurrentIndex( 1 ); break;
      case ceelo::BackCoverage::Fine:   m_backCoverage->setCurrentIndex( 2 ); break;
    }
  }//if( back coverage recorded )

  if( prov.n_anchor_angles )
    m_anchorAngles->setCurrentIndex( (*prov.n_anchor_angles <= 1) ? 0 : 1 );

  m_groundCb->setChecked( !resp.grounding.empty() );
}//restoreGenerationChoices(...)


double MakeMcResponseForDrf::selectedPrecision() const
{
  switch( m_precision->currentIndex() )
  {
    case 0: return 0.01;
    case 1: return 0.003;
    case 2: return 0.003;  //Balanced: relax_mild base precision (0.3%)
    case 3: return 0.001;
    default:
      break;
  }

  //Custom: accept "0.5%", "0.005", etc.
  string txt = m_customPrecision->text().toUTF8();
  SpecUtils::trim( txt );
  const bool percent = !txt.empty() && (txt.back() == '%');
  if( percent )
    txt.pop_back();

  try
  {
    double value = std::stod( txt );
    if( percent || (value >= 0.05) )  //"0.3" almost certainly means percent
      value /= 100.0;
    if( (value < 1.0E-4) || (value > 0.2) )
      throw runtime_error( "" );
    return value;
  }catch( std::exception & )
  {
    return 0.003;
  }
}//selectedPrecision()


void MakeMcResponseForDrf::updateEstimate()
{
  const Method method = selectedMethod();

  // Whatever changed the estimate (the seed's points, say) may have changed the automatic range too
  updateEnergyRangePlaceholders();

  // A side & back scan of a geometry with nothing described behind the crystal characterizes a
  //  bare crystal back - say so, as the real detector's back housing would shield those sources.
  bool bare_back = false;
  if( ((method == Method::FullMc) || (method == Method::ImportedGrid))
      && (m_backCoverage->currentIndex() != 0) && m_geometry->isValid() )
  {
    try
    {
      bare_back = !(m_geometry->toDescriptor().back_structure_extent_cm() > 0.0);
    }catch( std::exception & )
    {
    }
  }//if( a side & back scan is selected )
  m_backInfoRow->setHidden( !bare_back );

  if( method == Method::CurveTransfer )
  {
    m_estimate->setText( WString::tr("mmr-estimate-instant") );
    return;
  }

  if( !m_geometry->isValid() )
  {
    m_estimate->setText( "" );
    return;
  }

  try
  {
    const ceelo::GeometryDescriptor gd = m_geometry->toDescriptor();
    const ceelo::GenerationOptions opts = generationOptions( &gd );
    const ceelo::ResponseGenerator::NodePlan plan = ceelo::ResponseGenerator::plan_nodes( gd, opts );

    // The measured throughput applies only to the geometry it was measured on; until the probe for
    //  this one lands, the ballpark model stands in (and the text says which it is).
    const McTimeCalibration *calib = nullptr;
    if( m_calibration && (m_calibration->geometry_key == gd.to_xml_string()) )
      calib = m_calibration.get();

    const vector<double> cum = prior_cumulative_cost( plan, opts, calib );
    const double total_s = cum.empty() ? 0.0 : cum.back();

    // "40 on-axis energies + 14 angles x 9 energies + 72 near-field positions x 9 energies"
    const int nE = static_cast<int>( plan.shape_energies_keV.size() );
    WString parts = WString::tr("mmr-est-part-backbone").arg( plan.n_backbone() );
    if( (plan.n_cos_theta > 0) && (nE > 0) )
    {
      WString angular;
      if( plan.transfer_anchors )
        angular = WString::tr("mmr-est-part-anchors").arg( plan.n_cos_theta ).arg( nE );
      else if( plan.n_phi > 1 )
        angular = WString::tr("mmr-est-part-angular-box").arg( plan.n_cos_theta ).arg( plan.n_phi ).arg( nE );
      else
        angular = WString::tr("mmr-est-part-angular").arg( plan.n_cos_theta ).arg( nE );
      parts = WString::tr("mmr-est-part-join").arg( parts ).arg( angular );
    }//if( angular nodes )

    if( (plan.n_near_positions > 0) && (nE > 0) )
    {
      const WString near_part = WString::tr("mmr-est-part-near").arg( plan.n_near_positions ).arg( nE );
      parts = WString::tr("mmr-est-part-join").arg( parts ).arg( near_part  );
    }//if( near-field nodes )

    if( (plan.n_back() > 0) && (nE > 0) )
    {
      const WString back_part = WString::tr("mmr-est-part-back").arg( plan.n_back_cos_theta * plan.n_phi ).arg( nE );
      parts = WString::tr("mmr-est-part-join").arg( parts ).arg( back_part );
    }//if( side & back nodes )

    if( (plan.n_back_near() > 0) && (nE > 0) )
    {
      const WString back_near_part = WString::tr("mmr-est-part-back-near").arg( plan.n_back_near_positions ).arg( nE );
      parts = WString::tr("mmr-est-part-join").arg( parts ).arg( back_near_part );
    }//if( side & back near-field nodes )

    const char *durKey = "mmr-est-dur-model";
    if( m_calibrating )
      durKey = "mmr-est-dur-measuring";
    else if( calib )
      durKey = calib->from_full_run ? "mmr-est-dur-from-run" : "mmr-est-dur-calibrated";
    const WString duration = WString::tr(durKey).arg( duration_phrase(total_s) );

    if( method == Method::QuickMc )
    {
      // Show the saving against a full General-profile characterization.
      ceelo::GenerationOptions full_opts = opts;
      full_opts.transfer_mode = false;
      full_opts.n_anchor_angles = 1;
      full_opts.profile = ceelo::ResponseProfile::General;
      const int full_nodes = ceelo::ResponseGenerator::estimated_node_count( gd, full_opts );
      m_estimate->setText( WString::tr("mmr-estimate-transfer-v2")
                            .arg( plan.total() ).arg( parts ).arg( duration ).arg( full_nodes ) );
    }else
    {
      m_estimate->setText( WString::tr("mmr-estimate-v2")
                            .arg( plan.total() ).arg( parts ).arg( duration ) );
    }
  }catch( std::exception & )
  {
    m_estimate->setText( "" );
  }
}//updateEstimate()


bool MakeMcResponseForDrf::generationRunning() const
{
  return m_generating;
}//generationRunning()


bool MakeMcResponseForDrf::startGeneration()
{
  // One run at a time.  Without this a second click (the dialog's footer button re-enables itself
  //  while a run is in flight, since `m_result` is null then) started a second full-core Monte
  //  Carlo, and the line below would replace the cancel flag the first run is watching - leaving it
  //  burning every core to completion, uncancellable, even after the window is closed.
  if( m_generating )
    return false;

  m_nearFieldTotalRun = false;

  // Whatever the owner's edits currently say - see #setSeedProvider.
  refreshSeedFromProvider();

  const Method method = selectedMethod();

  ceelo::GeometryDescriptor gd;
  try
  {
    // An imported grid's total is generated for exactly the geometry the DRF will record.
    gd = (method == Method::ImportedGrid) ? *effectiveGeometry() : m_geometry->toDescriptor();
  }catch( std::exception &e )
  {
    m_status->setText( WString::fromUTF8( e.what() ) );
    return false;
  }

  // A valid-but-guessed geometry (length fabricated from the diameter of a legacy DRF) is not
  //  enough to characterize - require a real, user-confirmed shape.
  if( !m_geometry->generationReady() )
  {
    m_status->setText( WString::tr("mmr-status-geom-incomplete") );
    return false;
  }

  ++m_generationId;
  const int generation_id = m_generationId;

  // A calibration probe in flight (or waiting) is moot once the real thing runs.
  ++m_calibrationId;
  m_calibrating = false;
  if( m_calibTimer )
    m_calibTimer->stop();

  // An imported grid stays the result while its total is generated; anything else is replaced.
  if( method != Method::ImportedGrid )
  {
    m_result.reset();
    m_validationChanged.emit( false );
  }

  if( method == Method::CurveTransfer )
  {
    // Instant, deterministic, no MC.  The anchor curves read the DRF, so they
    //  are built HERE on the session thread; the worker gets only value
    //  copies and pure-CeeLo inputs.
    CeeLoUtils::TransferAnchor anchor;
    try
    {
      anchor = transferAnchor( gd );
    }catch( std::exception &e )
    {
      m_status->setText( WString::tr("mmr-anchor-unusable")
                          .arg( WString::fromUTF8(e.what()) ) );
      return false;
    }

    const ceelo::AnchorCurve tot_curve
                       = CeeLoUtils::totalTransferAnchorForDrf( m_seedDrf, anchor );
    const string det_name = m_seedDrf ? m_seedDrf->name() : string("user geometry");
    const double efficiency_scale = m_seedDrf ? m_seedDrf->efficiencyMultiple() : 1.0;

    const string sessionId = wApp->sessionId();
    const string widgetId = id();

    auto worker = [gd,anchor,tot_curve,det_name,efficiency_scale,sessionId,widgetId,generation_id](){
      shared_ptr<ceelo::DetectorResponse> response;
      string errmsg;
      try
      {
        response = CeeLoUtils::makeTransferResponse( gd, anchor, tot_curve, det_name, efficiency_scale );
      }catch( std::exception &e )
      {
        errmsg = e.what();
      }

      WServer::instance()->post( sessionId, [widgetId,response,errmsg,generation_id](){
        auto *tool = dynamic_cast<MakeMcResponseForDrf *>( wApp->domRoot()->findById(widgetId) );
        if( tool )
          tool->handleGenerationFinished( response, errmsg, generation_id, nullptr );
        else
          wApp->enableUpdates( false );  //balance startGeneration's enableUpdates(true) regardless
        wApp->triggerUpdate();
      } );
    };//worker

    m_status->setText( WString::tr("mmr-status-transfer-building") );

    m_generating = true;   //handleGenerationFinished clears it, as for the MC methods
    setEditingEnabled( false );
    wApp->enableUpdates( true );
    boost::asio::post( WServer::instance()->ioService(), worker );
    return true;
  }//if( method == Method::CurveTransfer )

  ceelo::GenerationOptions opts = generationOptions( &gd );
  opts.detector_name = m_seedDrf ? m_seedDrf->name() : string("user geometry");
  opts.base_seed = 1;  //deterministic; re-running the same setup reproduces

  // Belt and braces with the m_generating guard above: signal whatever the previous run was
  //  watching before letting go of it, so no worker can ever be left without a way to be stopped.
  if( m_cancelFlag )
    m_cancelFlag->store( true );
  m_cancelFlag = make_shared<std::atomic<bool>>( false );
  opts.cancel = m_cancelFlag;

  // Grounding anchors are captured NOW (value copies) - nothing from the
  //  widget tree crosses into the worker thread.  An imported grid is what the detector measures, so
  //  a total for it is always grounded to it; the seed has its response detached, so the grid is
  //  sampled from here rather than through the seed.
  bool curve_derived = false;
  vector<ceelo::GroundingPoint> ground_pts;
  try
  {
    if( m_gridResponse && ((method == Method::ImportedGrid) || groundToMeasured()) )
    {
      curve_derived = true;
      ground_pts = DetEffG2kPar::groundingPoints( *m_gridResponse );
    }else if( groundToMeasured() )
    {
      ground_pts = groundingPointsForDrf( m_seedDrf, gd, curve_derived );
    }
  }catch( std::exception &e )
  {
    m_status->setText( WString::tr("mmr-status-error").arg( WString::fromUTF8(e.what()) ) );
    return false;
  }

  // The grid a generated total is attached to (DetEffG2kPar::attachTotalEfficiency).
  const shared_ptr<const ceelo::DetectorResponse> grid
                       = (method == Method::ImportedGrid) ? m_gridResponse : nullptr;

  const string sessionId = wApp->sessionId();
  const string widgetId = id();

  // What the run will do, and what each node is predicted to cost: the prior the ETA refines from
  //  the measured rate as nodes land (see refreshProgressText).
  m_runGeometryKey = gd.to_xml_string();
  // plan_nodes() throws on a malformed scan range (e_min_keV <= 0, or e_max_keV not above it).
  //  generationOptions() cannot currently produce one - both fields keep their defaults - but this
  //  is an event handler, so an escaping throw would take the session with it.  Not const only
  //  because the assignment has to happen inside the try.
  ceelo::ResponseGenerator::NodePlan plan;
  try
  {
    plan = ceelo::ResponseGenerator::plan_nodes( gd, opts );
  }catch( std::exception &e )
  {
    m_status->setText( WString::fromUTF8( e.what() ) );
    return false;
  }

  const McTimeCalibration *calib
      = (m_calibration && (m_calibration->geometry_key == m_runGeometryKey)) ? m_calibration.get() : nullptr;
  m_nodesTotal = plan.total();
  m_transferAnchors = plan.transfer_anchors;
  m_priorCumulative = prior_cumulative_cost( plan, opts, calib );
  m_generationStart = std::chrono::steady_clock::now();
  m_progressSnapshot = make_shared<McProgressSnapshot>();
  m_progressSnapshot->nodes_total = m_nodesTotal;

  // Per-node progress: the worker writes the snapshot (atomics only - nothing widget-side crosses
  //  the thread boundary; findById(...) on the session thread is the only widget access), and the
  //  2 s timer paints it.  A post is made only when the stage changes or the last node lands, so
  //  a stage transition or the finish never waits on the timer.
  const shared_ptr<McProgressSnapshot> snapshot = m_progressSnapshot;
  auto last_stage = make_shared<std::atomic<int>>( 0 );
  opts.node_progress = [sessionId,widgetId,generation_id,snapshot,last_stage]( const ceelo::NodeProgress &p ){
    snapshot->nodes_done = p.nodes_done;
    snapshot->nodes_total = p.nodes_total;
    const int stage = static_cast<int>( p.stage );
    snapshot->stage = stage;

    const bool last_node = (p.nodes_done >= p.nodes_total);
    if( (last_stage->exchange(stage) == stage) && !last_node )
      return;

    WServer::instance()->post( sessionId, [widgetId,generation_id](){
      auto *tool = dynamic_cast<MakeMcResponseForDrf *>( wApp->domRoot()->findById(widgetId) );
      if( tool )
        tool->updateProgress( generation_id );
      wApp->triggerUpdate();
    } );
  };

  auto worker = [gd,opts,ground_pts,curve_derived,grid,sessionId,widgetId,generation_id](){
    shared_ptr<ceelo::DetectorResponse> response;
    string errmsg;

    // Per-node costs of the run: the best possible calibration for this geometry's next estimate.
    auto stats = make_shared<ceelo::GenerationStats>();
    try
    {
      ceelo::GenerationOptions run_opts = opts;
      run_opts.stats_out = stats.get();
      response = ceelo::ResponseGenerator::generate( gd, run_opts );
      // The point distances are from the detector face (InterSpec's convention, not the
      //  descriptor's reference point) - see CeeLoUtils::groundResponseToFacePoints.  (For an
      //  imported grid, k only feeds the consistency figure logged below: attachTotalEfficiency
      //  takes the Monte Carlo's total/FEP ratio, ignoring any grounding.)
      if( response && !ground_pts.empty() )
        CeeLoUtils::groundResponseToFacePoints( *response, ground_pts, curve_derived,
                                                CeeLoUtils::measuredPointGroundingOptions() );

      // Keep only its total, re-expressed onto the grid, whose FEP stays the file's.
      if( response && grid )
      {
        // How well this geometry's Monte Carlo reproduces the grid's FEP close in - logged only,
        //  for now.
        const DetEffG2kPar::GridFepConsistency c = DetEffG2kPar::gridFepConsistency( *grid, *response );
        if( c.num_nodes )
          Wt::log("info") << "Imported-grid total: Monte-Carlo FEP vs grid FEP over " << c.num_nodes
                          << " near-field nodes: mean " << 100.0*c.mean_ln << "%, RMS " << 100.0*c.rms_ln
                          << "%, worst " << 100.0*c.worst_ln << "% (" << c.worst_energy_keV << " keV, "
                          << c.worst_dist_cm << " cm, cos " << c.worst_cos_theta << ")";

        response = DetEffG2kPar::attachTotalEfficiency( *grid, response.get() );
      }
    }catch( ceelo::GenerationCancelled & )
    {
      errmsg = "cancelled";
    }catch( std::exception &e )
    {
      errmsg = e.what();
    }

    WServer::instance()->post( sessionId, [widgetId,response,errmsg,generation_id,stats](){
      auto *tool = dynamic_cast<MakeMcResponseForDrf *>( wApp->domRoot()->findById(widgetId) );
      if( tool )
      {
        tool->handleGenerationFinished( response, errmsg, generation_id, stats );
      }else
      {
        cerr << "MakeMcResponseForDrf deleted while MC generation ran" << endl;
        wApp->enableUpdates( false );  //balance startGeneration's enableUpdates(true) regardless
      }
      wApp->triggerUpdate();
    } );
  };//worker

  m_generate->hide();
  m_cancelBtn->show();
  m_progress->setValue( 0.0 );
  m_progress->show();
  m_status->setText( WString::tr("mmr-progress-starting").arg( m_nodesTotal ) );
  m_generating = true;
  setEditingEnabled( false );
  m_progressTimer->start();

  wApp->enableUpdates( true );

  boost::asio::post( WServer::instance()->ioService(), worker );

  return true;
}//startGeneration()


bool MakeMcResponseForDrf::startNearFieldTotal( std::shared_ptr<const ceelo::DetectorResponse> base )
{
  // The imported-grid result is the grid itself (see handleGenerationFinished), not a response to
  //  replace; and an MC grid total is generated fresh, with its near-field table, anyway.
  if( m_generating || !base || !CeeLoUtils::needsNearFieldTotal( *base )
      || (selectedMethod() == Method::ImportedGrid) )
    return false;

  m_nearFieldTotalRun = true;
  ++m_generationId;
  const int generation_id = m_generationId;

  // A calibration probe in flight (or waiting) is moot once a run goes.
  ++m_calibrationId;
  m_calibrating = false;
  if( m_calibTimer )
    m_calibTimer->stop();

  // `m_result` stays: the run only adds to it, and a cancel or failure leaves it as it was.

  ceelo::GenerationOptions opts = generationOptions( nullptr );   //the precision setting
  opts.base_seed = 1;  //deterministic, as a generation

  if( m_cancelFlag )
    m_cancelFlag->store( true );
  m_cancelFlag = make_shared<std::atomic<bool>>( false );
  opts.cancel = m_cancelFlag;

  // Progress as for a generation: the worker fills the snapshot, a post repaints on the last node,
  //  and the timer otherwise.  No node plan to cost, so the prior is a flat ~0.4 s a node (a
  //  coaxial HPGe on a laptop); the ETA re-scales it from the measured nodes within a few.
  m_runGeometryKey = base->descriptor.to_xml_string();
  m_nodesTotal = ceelo::ResponseGenerator::near_field_total_node_count( *base );
  m_transferAnchors = false;
  m_priorCumulative.assign( static_cast<size_t>( m_nodesTotal ) + 1, 0.0 );
  for( size_t i = 1; i < m_priorCumulative.size(); ++i )
    m_priorCumulative[i] = 0.4 * static_cast<double>( i );
  m_generationStart = std::chrono::steady_clock::now();
  m_progressSnapshot = make_shared<McProgressSnapshot>();
  m_progressSnapshot->nodes_total = m_nodesTotal;

  const string sessionId = wApp->sessionId();
  const string widgetId = id();
  const shared_ptr<McProgressSnapshot> snapshot = m_progressSnapshot;
  opts.node_progress = [sessionId,widgetId,generation_id,snapshot]( const ceelo::NodeProgress &p ){
    snapshot->nodes_done = p.nodes_done;
    snapshot->nodes_total = p.nodes_total;
    snapshot->stage = static_cast<int>( p.stage );
    if( p.nodes_done < p.nodes_total )
      return;  //the timer repaints until the last node

    WServer::instance()->post( sessionId, [widgetId,generation_id](){
      auto *tool = dynamic_cast<MakeMcResponseForDrf *>( wApp->domRoot()->findById(widgetId) );
      if( tool )
        tool->updateProgress( generation_id );
      wApp->triggerUpdate();
    } );
  };

  auto worker = [base,opts,sessionId,widgetId,generation_id](){
    shared_ptr<ceelo::DetectorResponse> response;
    string errmsg;
    try
    {
      response = CeeLoUtils::withNearFieldTotal( *base, opts );
    }catch( ceelo::GenerationCancelled & )
    {
      errmsg = "cancelled";
    }catch( std::exception &e )
    {
      errmsg = e.what();
    }

    WServer::instance()->post( sessionId, [widgetId,response,errmsg,generation_id](){
      auto *tool = dynamic_cast<MakeMcResponseForDrf *>( wApp->domRoot()->findById(widgetId) );
      if( tool )
        tool->handleGenerationFinished( response, errmsg, generation_id, nullptr );
      else
        wApp->enableUpdates( false );  //balance the enableUpdates(true) below regardless
      wApp->triggerUpdate();
    } );
  };//worker

  m_generate->hide();
  m_cancelBtn->show();
  m_progress->setValue( 0.0 );
  m_progress->show();
  m_status->setText( WString::tr("mmr-progress-starting").arg( m_nodesTotal ) );
  m_generating = true;
  setEditingEnabled( false );
  m_progressTimer->start();

  wApp->enableUpdates( true );
  boost::asio::post( WServer::instance()->ioService(), worker );

  return true;
}//startNearFieldTotal(...)


void MakeMcResponseForDrf::cancelGeneration()
{
  if( m_cancelFlag )
    m_cancelFlag->store( true );
  if( m_progressTimer )
    m_progressTimer->stop();   //so "Cancelling..." stays up
  m_status->setText( WString::tr("mmr-status-cancelling") );
}//cancelGeneration()


void MakeMcResponseForDrf::updateProgress( const int generation_id )
{
  if( generation_id != m_generationId )
    return;  //stale run

  refreshProgressText();
}//updateProgress(...)


void MakeMcResponseForDrf::refreshProgressText()
{
  if( !m_generating || !m_progressSnapshot )
    return;

  // A cancel is in flight: leave "Cancelling..." alone.
  if( m_cancelFlag && m_cancelFlag->load() )
    return;

  const int n = m_progressSnapshot->nodes_done.load();
  const int N = std::max( 1, m_progressSnapshot->nodes_total.load() );
  const int stage = m_progressSnapshot->stage.load();

  const double elapsed = std::chrono::duration<double>( std::chrono::steady_clock::now()
                                                        - m_generationStart ).count();

  // ETA: the prior's remaining cost, scaled by how the finished nodes ran against their
  //  prediction - blended toward 1 with a pseudo-count so the first few (cheap, noisy) nodes do
  //  not swing it, and clamped so a single slow node cannot either.
  double total = elapsed;
  if( m_priorCumulative.size() > static_cast<size_t>( std::max(n, 0) ) )
  {
    const double predicted_done = m_priorCumulative[static_cast<size_t>( std::max(n, 0) )];
    const double predicted_total = m_priorCumulative.back();
    const double rho = ((n >= 3) && (predicted_done > 0.0)) ? (elapsed / predicted_done) : 1.0;
    const double rho_b = std::min( 5.0, std::max( 0.2, (n*rho + 8.0) / (n + 8.0) ) );
    total = elapsed + rho_b * std::max( 0.0, predicted_total - predicted_done );
  }//if( have a prior )

  m_progress->setValue( std::min( 1.0, double(n) / N ) );

  if( n <= 0 )
  {
    m_status->setText( WString::tr("mmr-progress-starting").arg( N ) );
    return;
  }

  const char *stageKey = "mmr-stage-finishing";
  if( n < N )
  {
    switch( stage )
    {
      case 1:  stageKey = "mmr-stage-backbone"; break;
      case 2:  stageKey = m_transferAnchors ? "mmr-stage-anchors" : "mmr-stage-angular"; break;
      case 3:  stageKey = "mmr-stage-near"; break;
      case 4:  stageKey = "mmr-stage-back"; break;
      case 5:  stageKey = "mmr-stage-back-near"; break;
      default: break;
    }
  }//if( n < N )

  m_status->setText( WString::tr("mmr-progress").arg( n ).arg( N ).arg( WString::tr(stageKey) )
                       .arg( minutes_str(elapsed) ).arg( minutes_str(total) ) );
}//refreshProgressText()


void MakeMcResponseForDrf::render( Wt::WFlags<Wt::RenderFlag> flags )
{
  WContainerWidget::render( flags );

  // Deliberately NOT starting the timing probe here.  Being rendered does not mean being looked at:
  //  the Geom & MC tab is `ContentLoading::Eager` (so findById can see this tool), and
  //  WStackedWidget merely `setHidden()`s the pages that are not current - they stay in the tree and
  //  do get a Full render.  Probing here spent up to 3 CPU-seconds x every core for a tab the user
  //  never opened.  `DrfModifyWidget::handleTabSelected` calls scheduleTimeCalibration() when this
  //  tab is actually selected, and the standalone window does so from its own constructor.
  if( flags.test( Wt::RenderFlag::Full ) )
    m_shown = true;
}//render(...)


void MakeMcResponseForDrf::setDisabled( bool disabled )
{
  // `WWidget::enable()/disable()` are stateless slots Wt may pre-learn and then replay client-side;
  //  this override changes server state (it can start a timer and a Monte-Carlo probe), so it has
  //  to opt out - see the setDisabled() note in Wt/WWidget.h.
  isNotStateless();

  WContainerWidget::setDisabled( disabled );
  if( !disabled )
    scheduleTimeCalibration();  //Flat Disk -> Geometry Modeled: the estimate now matters
}//setDisabled(...)


ceelo::GenerationOptions MakeMcResponseForDrf::generationOptions( const ceelo::GeometryDescriptor *grid_geometry ) const
{
  ceelo::GenerationOptions opts;
  opts.node_fep_precision = selectedPrecision();
  opts.precision_profile = selectedRelaxMild()
                           ? ceelo::PrecisionProfile::RelaxMild
                           : ceelo::PrecisionProfile::Uniform;
  switch( m_profile->currentIndex() )
  {
    case 1: opts.profile = ceelo::ResponseProfile::FarField; break;
    case 2: opts.profile = ceelo::ResponseProfile::Contact; break;
    default: opts.profile = ceelo::ResponseProfile::General; break;
  }

  if( (selectedMethod() == Method::FullMc) || (selectedMethod() == Method::ImportedGrid) )
  {
    switch( m_backCoverage->currentIndex() )
    {
      case 0:  opts.back_coverage = ceelo::GenerationOptions::BackCoverage::None;   break;
      case 2:  opts.back_coverage = ceelo::GenerationOptions::BackCoverage::Fine;   break;
      default: opts.back_coverage = ceelo::GenerationOptions::BackCoverage::Coarse; break;
    }
    // HPGe, NaI and similar detectors keep at least about this much cryostat, photomultiplier or
    //  electronics behind the crystal face, described or not (pager-sized ones excepted, which do
    //  not need this precision), so the side & back near field spends no Monte Carlo there.  A
    //  source can still be placed there, and is then left to the ray-traced geometry.
    opts.back_body_depth_cm = 15.0;
  }//if( Full MC, or an imported grid's total )

  if( selectedMethod() == Method::QuickMc )
  {
    // EFFTRAN-style transfer: MC only the on-axis energy backbone (plus a few
    //  forced cos-theta anchors when selected); the ray-traced kernel carries
    //  the distance/angle transfer.  generate() forces the FarField profile.
    opts.transfer_mode = true;
    opts.n_anchor_angles = (m_anchorAngles->currentIndex() == 0) ? 1 : 3;
  }

  pair<double,double> range = selectedEnergyRange();

  if( (selectedMethod() == Method::ImportedGrid) && m_gridResponse )
  {
    // Only the total is wanted - the grid is the FEP - and attachTotalEfficiency takes it as the
    //  Monte Carlo's total/FEP ratio.  The profile still matters: the General / Contact near-field
    //  scan is what measures that ratio close in (Far-field leaves it carried inward by geometry
    //  alone - 1-4% off at grazing angles a few cm out).  The scans stop on the total's precision -
    //  a 5x5 cm HPGe took 10 minutes instead of about an hour on 4 threads - although the ratio's
    //  noise follows the FEP's (the FEP counts are a subset of the total's): on the mock pair that
    //  cost ~0.1% RMS, which is not worth the hour.  Only the on-axis backbone stops on the FEP.
    //  Cover the grid's own energy range, not the default.
    opts.scans_stop_on_total = true;
    // attachTotalEfficiency reads the total/FEP ratio at the grid's own nodes, none of which are a
    //  side & back near-field position, so that scan would be spent for nothing.
    opts.back_near_field = false;
    const ceelo::ResponseProvenance &prov = m_gridResponse->provenance;
    if( (prov.valid_e_min_keV > 0.0) && (prov.valid_e_max_keV > prov.valid_e_min_keV) )
      range = { prov.valid_e_min_keV, prov.valid_e_max_keV };
  }//if( a total efficiency for an imported grid )

  // Set after the precision: the grid coarsens the nodes above 3 MeV from it.
  opts.e_min_keV = range.first;
  opts.e_max_keV = range.second;
  if( grid_geometry )
    CeeLoUtils::setMonteCarloEnergyGrid( opts, *grid_geometry, range.first, range.second );

  opts.num_threads = CeeLoUtils::monteCarloThreadCount();

  // The seed's multiple (its geometry is one of that many summed elements) - set here, so the
  //  measured-point grounding that follows generation fits k(E) with it in the model.
  opts.efficiency_scale = m_seedDrf ? m_seedDrf->efficiencyMultiple() : 1.0;

  return opts;
}//generationOptions()


void MakeMcResponseForDrf::scheduleTimeCalibration()
{
  // m_calibrating: a probe already running is a multi-core Monte Carlo on the shared server thread
  //  pool; queueing more of them behind a burst of edits would just take cores from the session.
  if( !m_calibTimer || !m_shown || m_generating || m_calibrating || !isEnabled()
      || (selectedMethod() == Method::CurveTransfer) || !m_geometry->isValid() )
  {
    return;
  }

  // Already measured for exactly this geometry: nothing to do but show it.
  try
  {
    if( m_calibration && (m_calibration->geometry_key == m_geometry->toDescriptor().to_xml_string()) )
    {
      updateEstimate();
      return;
    }
  }catch( std::exception & )
  {
    return;
  }

  m_calibTimer->stop();
  m_calibTimer->start();  //restarting is the debounce
}//scheduleTimeCalibration()


void MakeMcResponseForDrf::startTimeCalibration()
{
  if( m_generating || !isEnabled() || (selectedMethod() == Method::CurveTransfer) )
    return;

  ceelo::GeometryDescriptor gd;
  try
  {
    gd = m_geometry->toDescriptor();
  }catch( std::exception & )
  {
    return;
  }

  const string key = gd.to_xml_string();
  ++m_calibrationId;
  const int calibration_id = m_calibrationId;
  m_calibrating = true;
  updateEstimate();  //says "timing a short test run..."

  const string sessionId = wApp->sessionId();
  const string widgetId = id();

  // One short MC node of THIS geometry: on axis at the far-field backbone distance, 662 keV (a
  //  little above the log-midpoint of the range, since cost rises with energy), loose precision,
  //  and hard event/CPU/wall caps so it is a second or three at most.  Only value copies and the
  //  widget id cross into the worker.
  auto worker = [gd,key,sessionId,widgetId,calibration_id](){
    McTimeCalibration calib;
    calib.geometry_key = key;

    try
    {
      std::vector<std::unique_ptr<ceelo::Material>> owned;
      ceelo::EfficiencyCalculator calc;
      ceelo::ResponseGenerator::configure_calculator( calc, gd, owned );

      const double a = gd.transverse_half_extent();
      calc.set_point_source( Eigen::Vector3d( 0.0, 0.0, -std::max( 10.0*a, 10.0 ) ) );

      ceelo::SimulationConfig cfg;
      cfg.energy_keV = 661.7;
      cfg.termination.target_fep_rel_precision = 0.03;
      cfg.termination.min_events = 20000;
      cfg.termination.max_events = 300000;
      cfg.termination.max_cpu_seconds = 3.0;
      cfg.termination.max_wall_seconds = 6.0;
      cfg.seed = 7;
      // The run's thread count, so the parallelism measured here is the run's.
      const unsigned threads = CeeLoUtils::monteCarloThreadCount();
      cfg.num_threads = threads;
      cfg.batch_size = std::max<uint64_t>( 2000, 20000 / threads );

      const ceelo::EfficiencyResult r = calc.compute( cfg );
      const double eps = r.full_energy_peak_efficiency;
      if( (eps > 0.0) && (r.num_events_simulated > 0)
          && (r.cpu_time_seconds > 0.0) && (r.wall_time_seconds > 0.0) )
      {
        const double rel = r.fep_uncertainty / eps;
        calib.rel_var_per_event = rel * rel * double(r.num_events_simulated);
        if( r.total_efficiency > 0.0 )
        {
          const double tot_rel = r.total_uncertainty / r.total_efficiency;
          calib.tot_rel_var_per_event = tot_rel * tot_rel * double(r.num_events_simulated);
        }
        calib.events_per_cpu_s = double(r.num_events_simulated) / r.cpu_time_seconds;
        calib.parallelism = std::max( 1.0, r.cpu_time_seconds / r.wall_time_seconds );
      }
    }catch( std::exception & )
    {
      //calib stays invalid: the model estimate stands
    }

    WServer::instance()->post( sessionId, [widgetId,calib,calibration_id](){
      auto *tool = dynamic_cast<MakeMcResponseForDrf *>( wApp->domRoot()->findById(widgetId) );
      if( tool )
        tool->handleTimeCalibrationFinished( calib, calibration_id );
      else
        wApp->enableUpdates( false );  //balance the enableUpdates(true) below
      wApp->triggerUpdate();
    } );
  };//worker

  wApp->enableUpdates( true );
  boost::asio::post( WServer::instance()->ioService(), worker );
}//startTimeCalibration()


void MakeMcResponseForDrf::handleTimeCalibrationFinished( const McTimeCalibration &calib,
                                                          const int calibration_id )
{
  wApp->enableUpdates( false );  //FIRST - every started probe posts exactly one finish

  if( calibration_id != m_calibrationId )
    return;  //superseded by an edit, a run, or a restore

  m_calibrating = false;
  if( calib.valid() )
    m_calibration = make_shared<const McTimeCalibration>( calib );

  updateEstimate();
}//handleTimeCalibrationFinished(...)


void MakeMcResponseForDrf::handleGenerationFinished(
                              std::shared_ptr<ceelo::DetectorResponse> result,
                              const std::string &errmsg,
                              const int generation_id,
                              std::shared_ptr<const ceelo::GenerationStats> stats )
{
  // Balance the enableUpdates(true) from startGeneration FIRST - every started
  //  generation posts exactly one finish, including runs made stale by a
  //  restart or method switch (Wt refcounts the update lock, so a stale
  //  finish must still decrement it or server push stays on forever).
  wApp->enableUpdates( false );

  if( generation_id != m_generationId )
    return;  //stale run - a newer run/state owns the UI

  m_generating = false;
  setEditingEnabled( true );
  if( m_progressTimer )
    m_progressTimer->stop();

  // The run's own per-node costs are the best calibration there is for this geometry - even from a
  //  cancelled run, once a few nodes are in.
  if( stats && (stats->nodes.size() >= 3) && (stats->total_cpu_s > 0.0) && (stats->total_wall_s > 0.0) )
  {
    double sum_var = 0.0, sum_tot_var = 0.0;
    int n_var = 0, n_tot_var = 0;
    for( const ceelo::NodeStat &ns : stats->nodes )
    {
      if( (ns.fep_rel_prec > 0.0) && (ns.events > 0) )
      {
        sum_var += ns.fep_rel_prec * ns.fep_rel_prec * double(ns.events);
        ++n_var;
      }
      if( (ns.tot_rel_prec > 0.0) && (ns.events > 0) )
      {
        sum_tot_var += ns.tot_rel_prec * ns.tot_rel_prec * double(ns.events);
        ++n_tot_var;
      }
    }//for( each node )

    if( n_var >= 3 )
    {
      auto calib = make_shared<McTimeCalibration>();
      calib->geometry_key = m_runGeometryKey;
      calib->rel_var_per_event = sum_var / n_var;
      calib->tot_rel_var_per_event = (n_tot_var > 0) ? (sum_tot_var / n_tot_var) : 0.0;
      calib->events_per_cpu_s = double(stats->total_events) / stats->total_cpu_s;
      calib->parallelism = std::max( 1.0, stats->total_cpu_s / stats->total_wall_s );
      calib->from_full_run = true;

      // Only a usable measurement: an unusable one would both mislabel the estimate ("from the
      //  last run") and, being keyed on this geometry, stop it ever being measured again.
      if( calib->valid() )
        m_calibration = calib;
    }//if( n_var >= 3 )
  }//if( have run statistics )

  m_generate->setHidden( m_hideGenerateButton || (selectedMethod() == Method::CurveTransfer) );
  m_generate->setEnabled( m_geometry->generationReady() );
  m_cancelBtn->hide();
  m_progress->hide();

  const bool grid_mode = (selectedMethod() == Method::ImportedGrid);

  if( !result || !errmsg.empty() )
  {
    if( grid_mode )
    {
      syncGridResult();  //the grid itself is still there
    }else if( m_nearFieldTotalRun )
    {
      //the response it was adding to is untouched, and still the result
    }else
    {
      m_result.reset();
      m_validationChanged.emit( false );
      updateResponseChart();
    }
    if( errmsg == "cancelled" )
      m_status->setText( WString::tr("mmr-status-cancelled") );
    else
      m_status->setText( WString::tr("mmr-status-error").arg( WString::fromUTF8(errmsg) ) );

    updateEstimate();  //a cancelled run still measured a few nodes
    m_userChanged.emit();
    return;
  }//if( failed )

  if( grid_mode )
  {
    // The geometry was held still for the run (setEditingEnabled), so the total is current for it.
    m_gridWithTotal = result;
    m_totalGeometryKey = m_runGeometryKey;
    syncGridResult();
  }else
  {
    m_result = result;
    m_validationChanged.emit( true );
    updateResponseChart();
  }

  const bool grounded = !result->grounding.empty();
  if( m_nearFieldTotalRun )
  {
    m_status->setText( WString::tr("mmr-status-nf-total-done") );
  }else if( grid_mode )
  {
    m_status->setText( WString::tr("mmr-status-grid-total-done") );
  }else if( result->model_transfer.has_value() )
  {
    // A transfer (quick-MC or measured-curve) response: state the validity
    //  floor - off-axis/near queries carry an honest, inflated uncertainty.
    const string min_dist = PhysicalUnits::printToBestLengthUnits(
                    CeeLoUtils::faceDistanceFromCrystalOrigin( result->descriptor,
                                                               result->provenance.min_distance_cm )
                    * PhysicalUnits::cm );
    m_status->setText( WString::tr("mmr-status-transfer-done")
                        .arg( min_dist ) );
  }else if( grounded && !result->grounding.curve_derived && (result->grounding.line_frac_sigma > 0.0) )
  {
    // How far the measured lines scatter beyond their own uncertainties, as the grounding found
    size_t num_aside = 0;
    for( const ceelo::GroundingPoint &p : result->grounding.points )
      num_aside += p.scatter_outlier;
    m_status->setText( WString::tr( num_aside ? "mmr-status-done-grounded-scatter-aside"
                                              : "mmr-status-done-grounded-scatter" )
                        .arg( SpecUtils::printCompact( 100.0*result->grounding.line_frac_sigma, 2 ) )
                        .arg( static_cast<int>(num_aside) )
                        .arg( static_cast<int>(result->grounding.points.size()) ) );
  }else
  {
    m_status->setText( WString::tr( grounded ? "mmr-status-done-grounded"
                                             : "mmr-status-done" ) );
  }

  updateEstimate();       //now "from the last run"; done before the emits, see below

  // Nothing below may touch `this`.  A handler of either signal can apply the response and accept
  //  the dialog this tool lives in, which (Wt4) destroys the whole window tree synchronously -
  //  the hazard `AuxWindow::emitReject` documents.  Wt's signal ring is itself deletion-safe, so
  //  the emit call completes; it is the *frame* that must not carry on through freed members.
  //  Only the widget id is held across the emit - never an observing_ptr - and it is resolved on
  //  this same session thread.
  const WidgetUtils::WidgetHandle self( this );

  m_responseGenerated.emit( result );

  if( !self.resolve_as<MakeMcResponseForDrf>() )
    return;  //a handler accepted the dialog and took this tool with it

  m_userChanged.emit();   //a new response is state an undo/redo owner needs to capture
}//handleGenerationFinished(...)


void MakeMcResponseForDrf::acceptResponse()
{
  if( !m_result )
    return;

  shared_ptr<SpecMeas> foreground = m_interspec->measurment( SpecUtils::SpectrumType::Foreground );
  shared_ptr<DetectorPeakResponse> prev_det = foreground ? foreground->detector() : nullptr;

  const shared_ptr<const DetectorPeakResponse> base = m_seedDrf ? m_seedDrf : prev_det;

  shared_ptr<DetectorPeakResponse> new_det;
  if( base )
  {
    new_det = make_shared<DetectorPeakResponse>( *base );
    new_det->setParentHashValue( base->hashValue() );
  }else
  {
    new_det = make_shared<DetectorPeakResponse>( "MC characterized detector",
                                          "Monte-Carlo parameterized response" );
  }//if( base ) / else

  // Sample the response into an ordinary efficiency curve whenever the DRF has
  //  none of its own - a geometry-only characterization, or no seed DRF at all.
  //  This used to be a flat `setIntrinsicEfficiencyFormula("1.0")` placeholder,
  //  which left a DRF that answered every EffEval query correctly through the
  //  attached response but was not valid, serializable or exportable.
  if( !new_det->isValid() )
  {
    try
    {
      CeeLoUtils::setLegacyEfficiencyFromResponse( *new_det, m_result );
    }catch( std::exception &e )
    {
      passMessage( WString::tr("mmr-err-no-backbone").arg(e.what()),
                   WarningWidget::WarningMsgHigh );
      return;
    }
  }//if( !new_det->isValid() )

  // Record the geometry the user described, as well as the response built from it.  The response
  //  carries its own descriptor, but detaching it later (Modify Detector Response -> Flat Disk) must
  //  not leave the detector with no statement of what it physically is.
  //  For an imported grid this is the user's own description of the detector, which the grid's
  //  descriptor (the imported geometry) does not shadow - see DetectorPeakResponse::monteCarloGeometry.
  try
  {
    if( selectedMethod() == Method::ImportedGrid )
      new_det->setGeometry( effectiveGeometry() );
    else if( m_geometry && m_geometry->generationReady() )
      new_det->setGeometry( make_shared<const ceelo::GeometryDescriptor>( m_geometry->toDescriptor() ) );
  }catch( std::exception & )
  {
    //an incomplete form; the response's own descriptor is still there
  }

  attach_generated_response( *new_det, m_result );

  m_interspec->detectorChanged().emit( new_det );

  UndoRedoManager * const undoManager = m_interspec->undoRedoManager();
  if( undoManager && undoManager->canAddUndoRedoNow() )
  {
    auto undo = [prev_det](){
      InterSpec::instance()->detectorChanged().emit( prev_det );
    };
    auto redo = [new_det](){
      InterSpec::instance()->detectorChanged().emit( new_det );
    };
    undoManager->addUndoRedoStep( undo, redo, "Attach MC response to DRF" );
  }//if( undoManager )

  m_updatedDrf.emit( new_det );
}//acceptResponse()


MakeMcResponseForDrf *MakeMcResponseForDrfWindow::tool()
{
  return m_tool;
}


MakeMcResponseForDrfWindow::MakeMcResponseForDrfWindow(
                          std::shared_ptr<const DetectorPeakResponse> seed_drf )
 : AuxWindow( WString::tr("window-title-mc-response"),
             (AuxWindowProperties::TabletNotFullScreen
              | AuxWindowProperties::SetCloseable
              | AuxWindowProperties::DisableCollapse
              | AuxWindowProperties::EnableResize
              | AuxWindowProperties::IsModal) ),
  m_tool( nullptr )
{
  InterSpec *viewer = InterSpec::instance();
  assert( viewer );
  if( !viewer )
    return;

  viewer->useMessageResourceBundle( "MakeMcResponseForDrf" );

  const int ww = viewer->renderedWidth();
  const int wh = viewer->renderedHeight();
  if( ww > 100 && wh > 100 )
  {
    const int width = std::min( (8*ww)/9, 640 );
    const int height = std::min( 700, ((wh < 420) ? wh : (19*wh)/20 ) );
    resizeWindow( width, height );
    setMinimumSize( std::min(width,480), std::min(height,400) );
  }//if( ww > 100 && wh > 100 )

  if( !seed_drf )
  {
    shared_ptr<SpecMeas> foreground = viewer->measurment( SpecUtils::SpectrumType::Foreground );
    seed_drf = foreground ? foreground->detector() : nullptr;
  }

  {
    auto toolOwner = std::make_unique<MakeMcResponseForDrf>( viewer, seed_drf );
    m_tool = toolOwner.get();
    stretcher()->addWidget( std::move(toolOwner), 0, 0 );
  }
  stretcher()->setContentsMargins( 0, 0, 0, 0 );

  // The run-time estimate is refined by a short test Monte Carlo.  The embedded copy starts it when
  //  its tab is selected; this window is, by definition, already being looked at.
  m_tool->scheduleTimeCalibration();

  AuxWindow::addHelpInFooter( footer(), "make-mc-response" );

  WPushButton *closeButton = addCloseButtonToFooter( WString::tr("Close") );
  closeButton->clicked().connect( this, &AuxWindow::hide );

  WPushButton *useBtn = footer()->addNew<WPushButton>( WString::tr("mmr-use-response-btn") );
  WidgetUtils::applyButtonRole( useBtn, WidgetUtils::ButtonRole::Affirm );
  useBtn->clicked().connect( m_tool, &MakeMcResponseForDrf::acceptResponse );
  m_tool->validationChanged().connect( useBtn, [useBtn]( bool valid ){
    useBtn->setEnabled( valid );
  } );
  useBtn->disable();

  show();
  centerWindowHeavyHanded();
}//MakeMcResponseForDrfWindow constructor
