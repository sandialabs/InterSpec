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
#include <mutex>
#include <chrono>
#include <cstdio>
#include <optional>

#include <boost/math/distributions/chi_squared.hpp>

#include "rapidxml/rapidxml.hpp"
#include "rapidxml/rapidxml_print.hpp"
#include "rapidxml/rapidxml_utils.hpp"

#include <Wt/WMenu.h>
#include <Wt/WText.h>
#include <Wt/WLabel.h>
#include <Wt/WPoint.h>
#include <Wt/WTimer.h>
#include <Wt/WServer.h>
#include <Wt/WCheckBox.h>
#include <Wt/WComboBox.h>
#include <Wt/WVBoxLayout.h>
#include <Wt/WMenuItem.h>
#include <Wt/WResource.h>
#include <Wt/WIOService.h>
#include <Wt/WFileUpload.h>
#include <Wt/WGridLayout.h>
#include <Wt/WPushButton.h>
#include <Wt/WInPlaceEdit.h>
#include <Wt/Http/Request.h>
#include <Wt/Http/Response.h>
#include <Wt/WStackedWidget.h>
#include <Wt/WContainerWidget.h>
#include <Wt/WStandardItem.h>
#include <Wt/WStandardItemModel.h>
#include <Wt/WRegExpValidator.h>
#include <Wt/WSuggestionPopup.h>

#include "SpecUtils/SpecFile.h"
#include "SpecUtils/Filesystem.h"
#include "SpecUtils/StringAlgo.h"
#include "SpecUtils/SpecUtilsAsync.h"
#include "SpecUtils/RapidXmlUtils.hpp"

#include "InterSpec/WidgetUtils.h"
#include "InterSpec/PeakFit.h"
#include "InterSpec/PopupDiv.h"
#include "InterSpec/SpecMeas.h"
#include "InterSpec/AuxWindow.h"
#include "InterSpec/DrfSelect.h"
#include "InterSpec/InterSpec.h"
#include "InterSpec/GroupBox.h"
#include "InterSpec/PeakModel.h"
#include "InterSpec/ColorTheme.h"
#include "InterSpec/HelpSystem.h"
#include "InterSpec/MaterialDB.h"
#include "InterSpec/RelActCalc.h"
#include "InterSpec/ColorSelect.h"
#include "InterSpec/UserLibrary.h"
#include "InterSpec/RelEffChart.h"
#include "InterSpec/InterSpecApp.h"
#include "InterSpec/PeakFitUtils.h"
#include "InterSpec/SimpleDialog.h"
#include "InterSpec/SkewParamsGrid.h"
#include "InterSpec/PeakFitDetPrefs.h"
#include "InterSpec/EnergyCalTool.h"
#include "InterSpec/PhysicalUnits.h"
#include "InterSpec/RelActAutoGui.h"
#include "InterSpec/WarningWidget.h"
#include "InterSpec/RelActCalcAuto.h"
#include "InterSpec/SwitchCheckbox.h"
#include "InterSpec/SpecMeasManager.h"
#include "InterSpec/UndoRedoManager.h"
#include "InterSpec/UserPreferences.h"
#include "InterSpec/RelActTxtResults.h"
#include "InterSpec/NativeFloatSpinBox.h"
#include "InterSpec/RelActCalcAuto_Roi.h"
#include "InterSpec/RelEffShieldWidget.h"
#include "InterSpec/DecayDataBaseServer.h"
#include "InterSpec/D3SpectrumDisplayDiv.h"
#include "InterSpec/DetectorPeakResponse.h"
#include "InterSpec/RelActAutoGuiNuclide.h"
#include "InterSpec/NuclideAgeSensitivity.h"
#include "InterSpec/RelActAutoGuiFreePeak.h"
#include "InterSpec/IsotopeNameFilterModel.h"
#include "InterSpec/PhysicalUnitsLocalized.h"
#include "InterSpec/RelActAutoGuiEnergyRange.h"
#include "InterSpec/ReferencePhotopeakDisplay.h"
#include "InterSpec/RelActAutoGuiRelEffOptions.h"


using namespace Wt;
using namespace std;

namespace
{
  using WidgetUtils::removeWidgetLater;


  /** Updates the indexes of Rel. Eff. curves in `options.profile_targets` and `options.option_rules`, for the curve at
   `removed` no longer being there; what is about that curve is removed.
   */
  void remove_curve_index( RelActCalcAuto::Options &options, const size_t removed )
  {
    using RelActCalcAuto::Options;

    // These return false if it is about the removed curve
    const auto update_index = [removed]( size_t &index ) -> bool {
      const bool keep = (index != removed);
      if( index > removed )
        index -= 1;
      return keep;
    };
    const auto update_target = [&update_index]( Options::ProfileTarget &target ) -> bool {
      return update_index( target.rel_eff_curve_index )
             && ((target.kind != Options::ProfileTarget::Kind::ActivityRatio)
                 || update_index( target.denominator_curve_index ));
    };

    vector<Options::ProfileTarget> targets;
    for( Options::ProfileTarget &target : options.profile_targets )
    {
      if( update_target( target ) )
        targets.push_back( target );
    }
    options.profile_targets = targets;

    vector<Options::OptionRule> rules;
    for( Options::OptionRule &rule : options.option_rules )
    {
      bool keep = true;
      for( Options::OptionRule::Condition &condition : rule.conditions )
        keep = (update_target( condition.quantity ) && keep);

      vector<Options::OptionRule::CurveChange> changes;
      for( Options::OptionRule::CurveChange &change : rule.curve_changes )
      {
        if( update_index( change.rel_eff_curve_index ) )
          changes.push_back( change );
      }
      rule.curve_changes = changes;

      if( keep )
        rules.push_back( rule );
    }//for( Options::OptionRule &rule : options.option_rules )
    options.option_rules = rules;
  }//void remove_curve_index(...)


  /** Helper function to format numeric values consistently for localization.
   * 
   * \param value The numeric value to format
   * \param decimal_places Number of decimal places to show (e.g., 1 for "123.4", 2 for "123.45")
   * \returns Formatted string representation of the number
   * 
   * Examples:
   *   formatNumber(123.456, 1) → "123.5" (for energy values)
   *   formatNumber(0.12345, 5) → "0.12345" (for gain/quad values)  
   *   formatNumber(12.345, 2) → "12.35" (for energy offsets)
   */
  std::string formatNumber( const double value, const int decimal_places )
  {
    char buffer[32];
    char format_str[8];
    snprintf( format_str, sizeof(format_str), "%%.%df", decimal_places );
    
    //std::snprintf(buffer, sizeof(buffer), "%.*f", decimal_places, value);
    
    snprintf( buffer, sizeof(buffer), format_str, value );
    return std::string( buffer );
  }//formatNumber(...)

  struct DoWorkOnDestruct
  {
    std::function<void()> m_worker;
    DoWorkOnDestruct( std::function<void()> &&worker ) : m_worker( std::move(worker) ){}
    ~DoWorkOnDestruct(){ if(m_worker) m_worker(); }
  };//struct DoWorkOnDestruct

  //DeleteOnClosePopupMenu - same class as from D3SpectrumDisplayDiv... should refactor
  /** A right-click popup menu that is owned by the widget that pops it up.

   Note: this deliberately has no `delete this` on hide any more.  Under Wt3 the menu was an
   ownerless app-global widget and had to self-destruct; under Wt4 `makePopupMenu`-style menus are
   owned by a parent (`addChild`), so `delete this` would double-free.  Callers instead own the menu
   and drop it from an `aboutToHide()` handler, deferred through `WServer::post` so the menu
   outlives its own signal emission - see the right-click handlers in this file.
   */
  class DeleteOnClosePopupMenu : public PopupDivMenu
  {
  public:
    DeleteOnClosePopupMenu() : PopupDivMenu() {}
    virtual ~DeleteOnClosePopupMenu(){}
  };//class DeleteOnClosePopupMenu


  class RelActAutoReportResource : public Wt::WResource
  {
    Wt::WApplication *m_app;
    RelActAutoGui *m_tool;
    std::shared_ptr<const RelActCalcAuto::RelActAutoSolution> m_solution;
    
  public:
    RelActAutoReportResource( RelActAutoGui *tool, WObject* /*parent*/ = nullptr )
    : WResource(), m_app( WApplication::instance() ), m_tool( tool ), m_solution( nullptr )
    {
      assert( m_app );
      assert( m_tool );
      setTakesUpdateLock( true );
    }
  
    virtual ~RelActAutoReportResource()
    {
      beingDeleted();
    }
  
    void updateSolution( const shared_ptr<const RelActCalcAuto::RelActAutoSolution> &solution )
    {
      m_solution = solution;
    }
    
    virtual void handleRequest( const Wt::Http::Request &request, Wt::Http::Response &response )
    {
      assert( m_app );
      
      try
      {
        WApplication::UpdateLock lock( m_app );
        
        if( !lock )
          throw std::runtime_error( "Error grabbing application lock to from RelActAutoReportResource resource." );
        
        //const shared_ptr<const RelActCalcAuto::RelActAutoSolution> solution = m_tool->getCurrentSolution();
        
        if( !m_solution )
        {
          response.out() << "<!DOCTYPE html>\n"
          "\t<head><meta charset=\"utf-8\"><title>No <em>Isotopics by nuclides</em> solution available</title></head>"
          "\t<body>"
          "\t\tSorry - no solution currently available."
          "\t</body>"
          "</html>";
          
          return;
        }//if( !m_solution )
        
        string filename;
        InterSpec *viewer = InterSpec::instance();
        shared_ptr<SpecMeas> meas = viewer ? viewer->measurment(SpecUtils::SpectrumType::Foreground) : nullptr;
        
        if( meas )
          filename = meas->filename();
        
        if( filename.empty() )
          filename = "rel_act_from_nuc";
        const string orig_extension = SpecUtils::file_extension(filename);
        if( orig_extension.size() && (orig_extension.size() < filename.size()) )
          filename = filename.substr(0,filename.size() - orig_extension.size());
        filename += ".html";
        
        //Remove bad filename characters
        const string notallowed = "\\/:?\"<>|*";
        for( auto it = begin(filename) ; it < end(filename) ; ++it )
        {
          if( notallowed.find(*it) != string::npos )
            *it = ' ';
        }
        
        suggestFileName( filename, ContentDisposition::Attachment );
        response.setMimeType( "application/octet-stream" );
              
        m_solution->print_html_report( response.out() );
      }catch( std::exception &e )
      {
        log("error") << "Error handling request for RelActAutoReportResource: " << e.what();
        response.out() << "Error creating HTML file: " << e.what()
        << "\n\nPlease report to InterSpec@sandia.gov.";
      }//try / catch
    }//void handleRequest(...)
  };//class RelActAutoReportResource


  class RelActAutoParamsResource : public Wt::WResource
  {
    Wt::WApplication *m_app;
    RelActAutoGui *m_tool;
    
  public:
    RelActAutoParamsResource( RelActAutoGui *tool, WObject* /*parent*/ = nullptr )
    : WResource(), m_app( WApplication::instance() ), m_tool( tool )
    {
      assert( m_app );
      assert( m_tool );
      setTakesUpdateLock( true );
    }
    
    virtual ~RelActAutoParamsResource()
    {
      beingDeleted();
    }
    
    virtual void handleRequest( const Wt::Http::Request &request, Wt::Http::Response &response )
    {
      assert( m_app );
      
      try
      {
        WApplication::UpdateLock lock( m_app );
        
        if( !lock )
          throw std::runtime_error( "Error grabbing application lock to from RelActAutoReportResource resource." );
        
        //const shared_ptr<const RelActCalcAuto::RelActAutoSolution> solution = m_tool->getCurrentSolution();
        string filename = "isotopics_by_nuclides";
        InterSpec *viewer = InterSpec::instance();
        shared_ptr<SpecMeas> meas = viewer ? viewer->measurment(SpecUtils::SpectrumType::Foreground) : nullptr;
        
        if( meas && !meas->filename().empty() )
          filename += "_" + meas->filename();
        
        const string orig_extension = SpecUtils::file_extension(filename);
        if( orig_extension.size() && (orig_extension.size() < filename.size()) )
          filename = filename.substr(0,filename.size() - orig_extension.size());
        filename += "_releff.xml";
        
        suggestFileName( filename, ContentDisposition::Attachment );
        response.setMimeType( "application/xml" );
        
        std::unique_ptr<rapidxml::xml_document<char>> xml = m_tool->guiStateToXml();
        
        if( !xml )
        {
          response.out() << "Error getting XML state.\n";
          return;
        }
        
        rapidxml::print( response.out(), *xml, 0 );
      }catch( std::exception &e )
      {
        log("error") << "Error handling request for RelActAutoReportResource: " << e.what();
        response.out() << "Error creating XML parameter file: " << e.what()
        << "\n\nPlease report to InterSpec@sandia.gov.";
      }//try / catch
    }//void handleRequest(...)
  };//class RelActAutoReportResource


  /** Returns all curves that shield `curve`, either directly, or through a chain of curves.

   @param shielded_by The curves directly shielding each curve (i.e., `shielded_by_other_phys_model_curve_shieldings`).
   */
  set<size_t> outer_curves_of( const vector<set<size_t>> &shielded_by, const size_t curve )
  {
    set<size_t> answer;
    if( curve >= shielded_by.size() )
      return answer;

    vector<size_t> to_visit( begin(shielded_by[curve]), end(shielded_by[curve]) );
    while( !to_visit.empty() )
    {
      const size_t index = to_visit.back();
      to_visit.pop_back();
      if( (index >= shielded_by.size()) || !answer.insert(index).second )
        continue;
      to_visit.insert( end(to_visit), begin(shielded_by[index]), end(shielded_by[index]) );
    }

    return answer;
  }//outer_curves_of(...)


  /** Makes the `outer` curve shield the `inner` curve, while keeping the shielding physically consistent:
   - Any cycle this would create is broken by no longer having `outer` (or the curves shielding it) be shielded by
     `inner`; i.e., the latest choice wins.
   - The curves shielding `outer` are also added to `inner`, and `outer`, along with the curves shielding it, are also
     added to every curve behind `inner`; the solver does not do this implicitly.
   */
  void add_shielding_curve( vector<set<size_t>> &shielded_by, const size_t inner, const size_t outer )
  {
    assert( (inner < shielded_by.size()) && (outer < shielded_by.size()) && (inner != outer) );
    if( (inner >= shielded_by.size()) || (outer >= shielded_by.size()) || (inner == outer) )
      return;

    set<size_t> outer_and_beyond = outer_curves_of( shielded_by, outer );
    outer_and_beyond.insert( outer );
    for( const size_t index : outer_and_beyond )
      shielded_by[index].erase( inner );

    // Breaking cycles may have changed which curves shield `outer`, so recompute
    outer_and_beyond = outer_curves_of( shielded_by, outer );
    outer_and_beyond.insert( outer );
    assert( !outer_and_beyond.count(inner) );

    vector<size_t> inner_and_behind{ inner };
    for( size_t index = 0; index < shielded_by.size(); ++index )
    {
      if( (index != inner) && outer_curves_of( shielded_by, index ).count(inner) )
        inner_and_behind.push_back( index );
    }

    for( const size_t index : inner_and_behind )
      shielded_by[index].insert( begin(outer_and_beyond), end(outer_and_beyond) );
  }//void add_shielding_curve(...)


  /** The text `RelActAutoGui::m_status_indicator` shows while calculating; `progress` is empty until
   the calculation first reports. */
  WString calc_progress_text( const std::optional<RelActCalcAuto::SolveProgress> &progress,
                              const double elapsed_seconds )
  {
    using RelActCalcAuto::SolveProgress;

    WString step_txt, phase_txt;
    if( progress && progress->step )
    {
      const SolveProgress::Step step = *progress->step;
      switch( step )
      {
        case SolveProgress::Step::Setup:
          step_txt = WString::tr("raag-calc-step-setup");
          break;
        case SolveProgress::Step::PeakSearch:
          step_txt = WString::tr("raag-calc-step-peak-search");
          break;
        case SolveProgress::Step::InitialEstimate:
          step_txt = WString::tr("raag-calc-step-initial-estimate");
          break;
        case SolveProgress::Step::PreFit:
          step_txt = WString::tr("raag-calc-step-pre-fit");
          break;
        case SolveProgress::Step::MainFit:
          step_txt = WString::tr("raag-calc-step-main-fit");
          break;
        case SolveProgress::Step::AlternateStarts:
          step_txt = WString::tr("raag-calc-step-alt-starts")
                       .arg( static_cast<unsigned long long>(progress->step_index) )
                       .arg( static_cast<unsigned long long>(progress->step_count) );
          break;
        case SolveProgress::Step::ModelSimplification:
          step_txt = WString::tr("raag-calc-step-simplify")
                       .arg( static_cast<unsigned long long>(progress->step_index) );
          break;
        case SolveProgress::Step::Uncertainties:
          step_txt = WString::tr("raag-calc-step-uncertainties");
          break;
      }//switch( step )

      // The chi2 of the other steps is of trial fits, so would just be confusing.
      const bool is_fit = ((step == SolveProgress::Step::PreFit) || (step == SolveProgress::Step::MainFit));
      if( is_fit && (progress->num_iterations > 0) && std::isfinite(progress->chi2) && (progress->dof > 0) )
        step_txt = WString::tr("raag-calc-iteration")
                     .arg( step_txt )
                     .arg( static_cast<unsigned long long>(progress->num_iterations) )
                     .arg( SpecUtils::printCompact(progress->chi2 / progress->dof, 4) );
    }//if( progress && progress->step )

    if( progress )
    {
      switch( progress->phase )
      {
        case SolveProgress::Phase::InitialFit:
          break;
        case SolveProgress::Phase::RoiRefinement:
          if( progress->phase_count > 1 )
            phase_txt = WString::tr("raag-calc-phase-roi-refine-n")
                          .arg( static_cast<unsigned long long>(progress->phase_index) )
                          .arg( static_cast<unsigned long long>(progress->phase_count) );
          else
            phase_txt = WString::tr("raag-calc-phase-roi-refine");
          break;
        case SolveProgress::Phase::NestedSourceCheck:
          phase_txt = WString::tr("raag-calc-phase-nested-source");
          break;
        case SolveProgress::Phase::MergedCurveComparison:
          phase_txt = WString::tr("raag-calc-phase-merged-curve");
          break;
        case SolveProgress::Phase::TiedEnrichmentComparison:
          phase_txt = WString::tr("raag-calc-phase-tied-enrich");
          break;
        case SolveProgress::Phase::ProfileLikelihood:
          phase_txt = WString::tr("raag-calc-phase-profile");
          break;
      }//switch( progress->phase )
    }//if( progress )

    WString desc;
    if( !phase_txt.empty() && !step_txt.empty() )
      desc = WString::tr("raag-calc-phase-step").arg( phase_txt ).arg( step_txt );
    else if( !phase_txt.empty() )
      desc = phase_txt;
    else if( !step_txt.empty() )
      desc = step_txt;
    else
      desc = WString::tr("raag-calculating");

    // Shown once a second, so whole seconds are precise enough.
    const long long seconds = std::llround( elapsed_seconds );
    if( seconds < 60 )
      return WString::tr("raag-calc-elapsed").arg( desc ).arg( seconds );
    return WString::tr("raag-calc-elapsed-min").arg( desc ).arg( seconds / 60 ).arg( seconds % 60 );
  }//calc_progress_text(...)


  /** The nuclides (not elements or reactions) of a rel. eff. curve. */
  set<const SandiaDecay::Nuclide *> curve_nuclides( const vector<RelActCalcAuto::NuclideRelAct> &rel_acts )
  {
    set<const SandiaDecay::Nuclide *> nuclides;
    for( const RelActCalcAuto::NuclideRelAct &rel_act : rel_acts )
    {
      const SandiaDecay::Nuclide * const nuc = RelActCalcAuto::nuclide( rel_act.source );
      if( nuc )
        nuclides.insert( nuc );
    }
    return nuclides;
  }//curve_nuclides(...)


  /** The isotope whose mass fraction is reported as the "enrichment" of a curve with `nuclides`: U235 when
   it has U235 and U238 (and no Pu239), Pu239 when it has Pu239 and Pu240 (and no U235); otherwise null.
   */
  const SandiaDecay::Nuclide *enrichment_isotope( const set<const SandiaDecay::Nuclide *> &nuclides )
  {
    const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
    assert( db );
    const SandiaDecay::Nuclide * const u235 = db->nuclide( "U235" );
    const SandiaDecay::Nuclide * const u238 = db->nuclide( "U238" );
    const SandiaDecay::Nuclide * const pu239 = db->nuclide( "Pu239" );
    const SandiaDecay::Nuclide * const pu240 = db->nuclide( "Pu240" );
    assert( u235 && u238 && pu239 && pu240 );

    if( nuclides.count(u235) && nuclides.count(u238) && !nuclides.count(pu239) )
      return u235;

    if( nuclides.count(pu239) && nuclides.count(pu240) && !nuclides.count(u235) )
      return pu239;

    return nullptr;
  }//enrichment_isotope(...)
}//namespace


/** Shared between `RelActAutoGui` and its calculation thread, so a calculation the GUI has moved on
 from just writes into its own instance, which nothing reads. */
struct RelActAutoGui::CalcProgress
{
  explicit CalcProgress( const bool back_sub ) : m_back_sub( back_sub ) {}

  std::mutex m_mutex;
  std::optional<RelActCalcAuto::SolveProgress> m_latest;
  const std::chrono::steady_clock::time_point m_start = std::chrono::steady_clock::now();
  /** Whether the calculation is of background-subtracted data. */
  const bool m_back_sub;

  /** The in-progress snapshot last shown; only used on the GUI thread. */
  std::shared_ptr<const RelActCalcAuto::ProvisionalSolution> m_shown_provisional;
};//struct RelActAutoGui::CalcProgress


std::pair<RelActAutoGui *,AuxWindow *> RelActAutoGui::createWindow( InterSpec *viewer  )
{
  assert( viewer );
  
  AuxWindow *window = nullptr;
  RelActAutoGui *disp = nullptr;

  try
  {
    auto disp_owner = std::make_unique<RelActAutoGui>( viewer );
    disp = disp_owner.get();

    window = AuxWindow::make( WString::tr("raag-window-title"),
                            (AuxWindowProperties::SetCloseable | AuxWindowProperties::EnableResize) );
    if( !viewer->isPhone() )
    {
      // We have to set minimum size before calling setResizable, or else Wt's Resizable.js functions
      //  will be called first, which will then default to using the initial size as minimum allowable
      window->setMinimumSize( 800, 480 );
      window->setResizable( true );
    }//if( !viewer->isPhone() )
    window->contents()->setOffsets(WLength(0,WLength::Unit::Pixel));

    disp->setHeight( WLength(100, WLength::Unit::Percentage) );
    disp->setWidth( WLength(100, WLength::Unit::Percentage) );

    window->contents()->addWidget( std::move(disp_owner) );
    
    //window->stretcher()->addWidget( disp, 0, 0 );
    //window->stretcher()->setContentsMargins(0,0,0,0);
    //    window->footer()->resize(WLength::Auto, WLength(50.0));
    
    // On phone, the close button is float:left (a back arrow) and should appear leftmost,
    // so add it before the help link and download/upload links.
    if( viewer->isPhone() )
    {
      WPushButton *closeButton = window->addCloseButtonToFooter();
      closeButton->clicked().connect( window, &AuxWindow::hide );
      AuxWindow::addHelpInFooter( window->footer(), "rel-act-dialog" );
      disp->addDownloadAndUploadLinks( window->footer() );
    }else
    {
      AuxWindow::addHelpInFooter( window->footer(), "rel-act-dialog" );
      disp->addDownloadAndUploadLinks( window->footer() );
      WPushButton *closeButton = window->addCloseButtonToFooter();
      closeButton->clicked().connect( window, &AuxWindow::hide );
    }//if( phone ) / else

    //window->rejectWhenEscapePressed();
    
    // TODO: Similar to activity shielding fit, should store the current widget state in the SpecMeas
    
    double windowWidth = viewer->renderedWidth();
    double windowHeight = viewer->renderedHeight();
    
    if( (windowHeight > 110) && (windowWidth > 110) )
    {
      if( !viewer->isPhone() )
      {
        // A size of 1050px by 650px is about the smallest that renders everything okay-ish.
        if( (windowWidth > (1050.0/0.8)) && (windowHeight > (650.0/0.8)) )
        {
          windowWidth = 0.8*windowWidth;
          windowHeight = 0.8*windowHeight;
          window->resizeWindow( windowWidth, windowHeight );
        }else
        {
          windowWidth = 0.9*windowWidth;
          windowHeight = 0.99*windowHeight;
          window->resizeWindow( windowWidth, windowHeight );
        }
      }//if( !viewer->isPhone() )
    }else if( !viewer->isPhone() )
    {
      //When loading an application state that is showing this window, we may
      //  not know the window size (e.g., windowWidth==windowHeight==0), so
      //  instead skip giving the initial size hint, and instead size things
      //  client side (maybe we should just do this always?)
      window->resizeScaledWindow( 0.90, 0.90 );
    }
    
    window->centerWindow();
    // finished() is connected by the caller (InterSpec::relActAutoWindow); do not
    // duplicate the slot here, otherwise handleRelActAutoClose runs twice on close.

    window->WDialog::setHidden(false);
    window->show();
    window->centerWindow();
  }catch( std::exception &e )
  {
    passMessage( WString::tr("raag-error-creating-tool").arg(e.what()),
                WarningWidget::WarningMsgHigh );
    
    // Wt4: `disp` is owned either by `disp_owner` (if we threw before addWidget, it was
    //  already destroyed during stack unwinding) or by `window->contents()` (after addWidget,
    //  destroyed by deleteAuxWindow below) - an explicit `delete disp` would double-free.
    disp = nullptr;

    if( window )
      AuxWindow::deleteAuxWindow( window );
    window = nullptr;
  }//try / catch
  
  return make_pair( disp, window );
}//createWindow( InterSpec *viewer  )



const char *RelActAutoGui::to_str( const RelActAutoGui::AddUncert val )
{
  switch( val )
  {
    case RelActAutoGui::AddUncert::StatOnly:           return "StatOnly";
    case RelActAutoGui::AddUncert::OneHundrethPercent: return "OneHundrethPercent";
    case RelActAutoGui::AddUncert::OneTenthPercent:    return "OneTenthPercent";
    case RelActAutoGui::AddUncert::OnePercent:         return "OnePercent";
    case RelActAutoGui::AddUncert::FivePercent:        return "FivePercent";
    case RelActAutoGui::AddUncert::TenPercent:         return "TenPercent";
    case RelActAutoGui::AddUncert::TwentyFivePercent:  return "TwentyFivePercent";
    case RelActAutoGui::AddUncert::FiftyPercent:       return "FiftyPercent";
    case RelActAutoGui::AddUncert::SeventyFivePercent: return "SeventyFivePercent";
    case RelActAutoGui::AddUncert::OneHundredPercent:  return "OneHundredPercent";
    case RelActAutoGui::AddUncert::NumAddUncert:       return "NumAddUncert";
  }//
  
  return "InvalidAddUncert";
}//to_str( const AddUncert val )


double RelActAutoGui::add_uncert_value( const RelActAutoGui::AddUncert val )
{
  switch( val )
  {
    case AddUncert::StatOnly:           return 0.00;
    case AddUncert::OneHundrethPercent: return 0.0001;
    case AddUncert::OneTenthPercent:    return 0.001;
    case AddUncert::OnePercent:         return 0.01;
    case AddUncert::FivePercent:        return 0.05;
    case AddUncert::TenPercent:         return 0.10;
    case AddUncert::TwentyFivePercent:  return 0.25;
    case AddUncert::FiftyPercent:       return 0.50;
    case AddUncert::SeventyFivePercent: return 0.75;
    case AddUncert::OneHundredPercent:  return 1.00;
    case AddUncert::NumAddUncert:       break;
  }//switch( val )
  
  assert( 0 );
  return 0.0;
}//add_uncert_value( const AddUncert val )



RelActAutoGui::RelActAutoGui( InterSpec *viewer )
: WContainerWidget(),
  m_render_flags(),
  m_default_par_sets_dir( "" ),
  m_user_par_sets_dir( "" ),
  m_interspec( viewer ),
  m_foreground( nullptr ),
  m_background( nullptr ),
  m_background_sf( 0.0 ),
  m_back_sub_foreground( nullptr ),
  m_status_indicator( nullptr ),
  m_calc_progress{},
  m_progress_timer( nullptr ),
  m_spectrum( nullptr ),
  m_peak_model( nullptr ),
  m_rel_eff_chart( nullptr ),
  m_txt_results( nullptr ),
  m_upper_menu( nullptr ),
  m_presets( nullptr ),
  m_loading_preset( false ),
  m_state_needs_saving( false ),
  m_pending_edit_saved( false ),
  m_current_preset_index( -1 ),
  m_user_note( nullptr ),
  m_error_msg( nullptr ),
  m_fit_chi2_msg( nullptr ),
  m_rel_eff_opts_menu( nullptr ),
  m_rel_eff_opts_stack( nullptr ),
  m_fwhm_eqn_form( nullptr ),
  m_fwhm_estimation_method( nullptr ),
  m_fit_energy_cal( nullptr ),
  m_background_subtract( nullptr ),
  m_same_z_age_enabled( false ),
  m_same_z_age( nullptr ),
  m_skew_type( nullptr ),
  m_add_uncert( nullptr ),
  m_other_add_uncert( 0.0 ),
  m_lorentzian_xrays_enabled( false ),
  m_lorentzian_xrays( nullptr ),
  m_skew_source( nullptr ),
  m_skew_params( nullptr ),
  m_skew_note( nullptr ),
  m_skew_use_fit( nullptr ),
  m_edge_defaults_det_type( PeakFitUtils::CoarseResolutionType::Unknown ),
  m_auto_simplify( nullptr ),
  m_auto_simplify_dchi2_div( nullptr ),
  m_auto_simplify_max_dchi2( nullptr ),
  m_auto_profile_weak_mass_fractions( nullptr ),
  m_robust_solve( nullptr ),
  m_more_options_menu( nullptr ),
  m_apply_energy_cal_item( nullptr ),
  m_show_ref_lines_item( nullptr ),
  m_hide_ref_lines_item( nullptr ),
  m_set_peaks_foreground( nullptr ),
  m_show_background( nullptr ),
  m_hide_background( nullptr ),
  m_showing_background( false ),
  m_photopeak_widget(),
  m_clear_energy_ranges( nullptr ),
  m_sort_energy_ranges( nullptr ),
  m_show_free_peak( nullptr ),
  m_free_peaks_container( nullptr ),
  m_rel_eff_nuclides_menu( nullptr ),
  m_rel_eff_nuclides_stack( nullptr ),
//  m_u_pu_data_source( nullptr ),
  m_energy_ranges( nullptr ),
  m_free_peaks( nullptr ),
  m_is_calculating( false ),
  m_calc_number( 0 ),
  m_cancel_calc{},
  m_solution{},
  m_calc_started(),
  m_calc_successful(),
  m_calc_failed(),
  m_solution_updated(),
  m_html_download_rsc( std::make_shared<RelActAutoReportResource>( this ) ),
  m_xml_download_rsc( std::make_shared<RelActAutoParamsResource>( this ) )
{
  assert( m_interspec );
  if( !m_interspec )
    throw runtime_error( "RelActAutoGui: requires pointer to InterSpec" );
  
  InterSpecApp *app = dynamic_cast<InterSpecApp *>( WApplication::instance() );
  assert( app );
  if( app )
    app->useMessageResourceBundle( "RelActAutoGui" );
    
  wApp->useStyleSheet( "InterSpec_resources/RelActAutoGui.css" );
  wApp->useStyleSheet( "InterSpec_resources/GridLayoutHelpers.css" );

  addStyleClass( "RelActAutoGui" );

  const bool isPhone = m_interspec->isPhone();
  if( isPhone )
    addStyleClass( "Phone" );

  const bool showToolTips = UserPreferences::preferenceValue<bool>( "ShowTooltips", m_interspec );
  
  //WText *alpha_warning = new WText( "This tool is under active development - this is an early preview", this );
  //alpha_warning->addStyleClass( "RelActCalcAutoAlphaBuildWarning" );
    
  WContainerWidget *upper_div = addNew<WContainerWidget>();
  upper_div->addStyleClass( "RelActAutoUpperArea" );

  // Create the stack first (needed by WMenu constructor), but don't add to DOM yet
  auto upper_stack_owner = std::make_unique<WStackedWidget>();
  WStackedWidget *upper_stack = upper_stack_owner.get();
  upper_stack->addStyleClass( "UpperStack" );
  // Adding this transformation causes the "Rel. Eff." chart to resize wrong initially when you click to it
  //WAnimation animation(Wt::WAnimation::Fade, Wt::WAnimation::Linear, 200);
  //upper_stack->setTransitionAnimation( animation, true );

  // Menu must be added before the stack in the DOM so tabs appear on the left side
  m_upper_menu = upper_div->addNew<WMenu>( upper_stack );
  m_upper_menu->addStyleClass( "UpperMenu LightNavMenu" );

  // Now add the stack to the DOM after the menu
  upper_div->addWidget( std::move(upper_stack_owner) );

  
  {
    auto spectrum_owner = std::make_unique<D3SpectrumDisplayDiv>();
    m_spectrum = spectrum_owner.get();
    m_spectrum->setCompactAxis( true );
    m_spectrum->disableLegend();

    const bool logypref = UserPreferences::preferenceValue<bool>( "LogY", m_interspec );
    m_spectrum->setYAxisLog( logypref );

    UserPreferences * const preferences = m_interspec->preferences();

    preferences->addCallbackWhenChanged( "LogY", m_spectrum,
                                                       &D3SpectrumDisplayDiv::setYAxisLog );
    preferences->addIntCallbackWhenChanged( "RefLineThickness", m_spectrum,
                                               &D3SpectrumDisplayDiv::handleRefLineThicknessPreferenceChangeCallback );
    const int ref_line_thick = std::max(0, std::min(3, UserPreferences::preferenceValue<int>( "RefLineThickness", m_interspec) ));
    m_spectrum->setRefLineThickness( static_cast<D3SpectrumDisplayDiv::RefLineThickness>(ref_line_thick) );

    preferences->addIntCallbackWhenChanged( "RefLineVerbosity", m_spectrum,
                                               &D3SpectrumDisplayDiv::handleRefLineVerbosityPreferenceChangeCallback );
    const int ref_line_verbosity = std::max(0, std::min(2, UserPreferences::preferenceValue<int>( "RefLineVerbosity", m_interspec) ));
    m_spectrum->setRefLineVerbosity( static_cast<D3SpectrumDisplayDiv::RefLineVerbosity>(ref_line_verbosity) );

    m_peak_model = PeakModel::create();
    m_peak_model->setNoSpecMeasBacking();
    // The model is owned by this widget's `m_peak_model` (shared_ptr) and co-owned by the chart.
    m_spectrum->setPeakModel( m_peak_model );

    m_spectrum->existingRoiEdgeDragUpdate().connect( this, &RelActAutoGui::handleRoiDrag );
    m_spectrum->dragCreateRoiUpdate().connect( this, &RelActAutoGui::handleCreateRoiDrag );
    m_spectrum->rightClicked().connect( this, &RelActAutoGui::handleRightClick );
    m_spectrum->shiftKeyDragged().connect( this, &RelActAutoGui::handleShiftDrag );
    m_spectrum->xRangeChanged().connect( this, &RelActAutoGui::handleChartXRangeChange );
    m_spectrum->doubleLeftClick().connect( this, [this]( double a1, double a2, std::string a3, Wt::WFlags<Wt::KeyboardModifier> a4 ){
      handleDoubleLeftClick( a1, a2, a3, a4 );
    } );

    WMenuItem *item = m_upper_menu->addItem( WString::tr("raag-spec"), std::move(spectrum_owner) );
    // When outside the link area is clicked, the item doesnt get selected, so we'll work around this.
    item->clicked().connect( this, [this,item](){ m_upper_menu->select( item ); } );
  }

  {
    auto rel_eff_owner = std::make_unique<RelEffChart>();
    m_rel_eff_chart = rel_eff_owner.get();
    WMenuItem *item = m_upper_menu->addItem( WString::tr("raag-rel-eff"), std::move(rel_eff_owner) );
    item->clicked().connect( this, [this,item](){ m_upper_menu->select( item ); } );
  }

  // The text of the badge both charts show while a fit in progress is shown (see `setProvisionalShown`).
  m_spectrum->setAttributeValue( "data-provisional-txt", WString::tr("raag-fit-in-progress") );
  m_rel_eff_chart->setAttributeValue( "data-provisional-txt", WString::tr("raag-fit-in-progress") );

  {
    auto txt_results_owner = std::make_unique<RelActTxtResults>();
    m_txt_results = txt_results_owner.get();
    WMenuItem *item = m_upper_menu->addItem( WString::tr("raag-result"), std::move(txt_results_owner) );
    item->clicked().connect( this, [this,item](){ m_upper_menu->select( item ); } );
  }
  
  m_upper_menu->select( static_cast<int>(0) );
  
  m_interspec->spectrumScaleFactorChanged().connect( this, [this]( SpecUtils::SpectrumType a1, double ){
    handleDisplayedSpectrumChange( a1 );
  } );
  m_interspec->displayedSpectrumChanged().connect( this, [this]( SpecUtils::SpectrumType a1,
      std::shared_ptr<SpecMeas>, std::set<int>, std::vector<std::string> ){
    handleDisplayedSpectrumChange( a1 );
  } );
  
  m_interspec->detectorChanged().connect( this, &RelActAutoGui::handleDetectorChange );
  m_interspec->detectorModified().connect( this, &RelActAutoGui::handleDetectorChange );
  m_interspec->peakFitDetPrefsChanged().connect( this, &RelActAutoGui::handlePeakFitDetPrefsChanged );

  m_default_par_sets_dir = SpecUtils::append_path( InterSpec::staticDataDirectory(), "rel_act" );
#if( USE_USER_LIBRARY )
  try
  {
    m_user_par_sets_dir = SpecUtils::append_path( InterSpec::writableDataDirectory(), "rel_act" );
  }catch( std::exception & )
  {
    cerr << "RelActAutoGui: Writable data directory not set.\n";
  }
#endif
  
  WContainerWidget *presetDiv = addNew<WContainerWidget>();
  presetDiv->addStyleClass( "PresetsRow" );
  WLabel *label = presetDiv->addNew<WLabel>( WString::tr("raag-presets") );
  m_presets = presetDiv->addNew<WComboBox>();
  label->setBuddy( m_presets );
  
  m_presets->addItem( WString::tr("raag-preset-blank") );
  m_preset_paths.push_back( "" );
  
  // InterSpec's own presets, then those from user library packages, then the user's own (disabled
  //  ones, and package presets that need a newer InterSpec, are left out).
  const vector<UserLibrary::Item> preset_items = UserLibrary::items( "rel_act_preset" );
  for( const UserLibrary::SourceKind kind : { UserLibrary::SourceKind::BuiltIn,
                                              UserLibrary::SourceKind::Package,
                                              UserLibrary::SourceKind::User } )
  {
    for( const UserLibrary::Item &item : preset_items )
    {
      if( item.source.kind != kind )
        continue;

      string dispname = item.names.empty() ? SpecUtils::filename( item.found.path ) : item.names.front();
      if( SpecUtils::iends_with( dispname, ".xml" ) )
        dispname = dispname.substr( 0, dispname.size() - 4 );

      WString txt = WString::fromUTF8( dispname );
      if( kind == UserLibrary::SourceKind::User )
        txt = WString::tr("raag-user-preset").arg( txt );
      else if( kind == UserLibrary::SourceKind::Package )
        txt = WString::tr("raag-package-preset").arg( txt ).arg( WString::fromUTF8( item.source.label ) );

      m_presets->addItem( txt );
      m_preset_paths.push_back( item.found.path );
    }//for( loop over preset items )
  }//for( loop over source kinds )
  
  // m_presets->addItem( WString::fromUTF8("Custom") );
  
  m_presets->setCurrentIndex( 0 );
  m_current_preset_index = 0;
  m_presets->changed().connect( this, &RelActAutoGui::handlePresetChange );

  // We'll add a place the user can make a note about the RelEff setup -
  // TODO: we currently have zero discoverability that the user can enter a note
  m_user_note = presetDiv->addNew<WInPlaceEdit>();
  m_user_note->setButtonsEnabled( false );
  m_user_note->addStyleClass( "RelActAutoUserNote" );
  m_user_note->valueChanged().connect( this, &RelActAutoGui::handleUserNoteChanged );
  // We need to make the widget clickable
  m_user_note->setMinimumSize( 15, 10 );
  m_user_note->textWidget()->setMinimumSize( 15, 10 );
  m_user_note->textWidget()->setInline( false );

  //WContainerWidget *spacer = new WContainerWidget( presetDiv );
  //spacer->addStyleClass( "RelActAutoSpacer" );

  m_error_msg = presetDiv->addNew<WText>( WString::tr("raag-not-calculated") );
  m_error_msg->addStyleClass( "RelActAutoErrMsg" );
  m_error_msg->addStyleClass( "SelectableTxt" );

  m_fit_chi2_msg = presetDiv->addNew<WText>( WString() );
  m_fit_chi2_msg->addStyleClass( "RelActAutoChi2Msg" );
  m_fit_chi2_msg->addStyleClass( "SelectableTxt" );

  m_status_indicator = presetDiv->addNew<WText>( WString::tr("raag-calculating") );
  m_status_indicator->addStyleClass( "RelActAutoStatusMsg" );
  m_status_indicator->addStyleClass( "SelectableTxt" );
  m_status_indicator->hide();

  m_progress_timer = addChild( std::make_unique<WTimer>() );
  m_progress_timer->setInterval( std::chrono::seconds(1) );
  m_progress_timer->timeout().connect( this, &RelActAutoGui::updateCalcProgressText );

  if( isPhone )
  {
    // On phone, show the status / chi2 / error line ABOVE the preset combo.
    // Capture the unique_ptr returned by removeWidget, then re-insert at the front.
    std::unique_ptr<WWidget> error_owner = presetDiv->removeWidget( m_error_msg );
    std::unique_ptr<WWidget> chi2_owner = presetDiv->removeWidget( m_fit_chi2_msg );
    std::unique_ptr<WWidget> status_owner = presetDiv->removeWidget( m_status_indicator );
    presetDiv->insertWidget( 0, std::move(status_owner) );
    presetDiv->insertWidget( 0, std::move(chi2_owner) );
    presetDiv->insertWidget( 0, std::move(error_owner) );
  }//if( isPhone )

  // The options that apply to all types of Rel Eff curves, with the peak skew in a box to their right.
  WContainerWidget *spectrumOptionsRow = addNew<WContainerWidget>();
  spectrumOptionsRow->addStyleClass( "RelActAutoSpectrumOptionsRow" );

  GroupBox *generalOptionsDiv = spectrumOptionsRow->addNew<GroupBox>( WString::tr("raag-spectrum-peak-options") );
  generalOptionsDiv->addStyleClass( "RelActAutoGeneralOptionsRow" );

  WContainerWidget *energyCalDiv = generalOptionsDiv->addNew<WContainerWidget>();
  energyCalDiv->addStyleClass( "RelActAutoEnergyCalDiv" );
  label = energyCalDiv->addNew<WLabel>( WString::tr("raag-energy-cal-label") );
  m_fit_energy_cal = energyCalDiv->addNew<WComboBox>();
  label->setBuddy( m_fit_energy_cal );

  for( int i = 0; i <= static_cast<int>(RelActCalcAuto::EnergyCalFitType::NonLinearFit); ++i )
  {
    WString name;
    switch( RelActCalcAuto::EnergyCalFitType(i) )
    {
      case RelActCalcAuto::EnergyCalFitType::NoFit:
        name = WString::tr( "raag-energy-cal-nofit" );
        break;
      case RelActCalcAuto::EnergyCalFitType::LinearFit:
        name = WString::tr( "raag-energy-cal-linear" );
        break;
      case RelActCalcAuto::EnergyCalFitType::NonLinearFit:
        name = WString::tr( "raag-energy-cal-nonlinear" );
        break;
    }//switch( RelActCalcAuto::EnergyCalFitType(i) )

    m_fit_energy_cal->addItem( name );
  }//for( loop over EnergyCalFitType )

  m_fit_energy_cal->activated().connect( this, &RelActAutoGui::handleFitEnergyCalChanged );

  WString tooltip = WString::tr("raag-tt-energy-cal-type");
  HelpSystem::attachToolTipOn( {label, m_fit_energy_cal}, tooltip, showToolTips );

  m_background_subtract = generalOptionsDiv->addNew<WCheckBox>( WString::tr("raag-back-sub") );
  m_background_subtract->checked().connect( this, &RelActAutoGui::handleBackgroundSubtractChanged );
  m_background_subtract->unChecked().connect( this, &RelActAutoGui::handleBackgroundSubtractChanged );

  WContainerWidget *fwhmEstDiv = generalOptionsDiv->addNew<WContainerWidget>();
  fwhmEstDiv->addStyleClass( "RelActAutoFwhmEstDiv" );
  label = fwhmEstDiv->addNew<WLabel>( WString::tr("raag-fwhm-est") );
  m_fwhm_estimation_method = fwhmEstDiv->addNew<WComboBox>();
  label->setBuddy( m_fwhm_estimation_method );

  for( int i = 0; i <= static_cast<int>(RelActCalcAuto::FwhmEstimationMethod::FixedToDetectorEfficiency); ++i )
  {
    WString name;
    switch( RelActCalcAuto::FwhmEstimationMethod(i) )
    {
      case RelActCalcAuto::FwhmEstimationMethod::StartFromDetEffOrPeaksInSpectrum: 
        name = WString::tr("raag-fwhm-start-det-peaks"); 
        break;

      case RelActCalcAuto::FwhmEstimationMethod::StartingFromAllPeaksInSpectrum: 
        name = WString::tr("raag-fwhm-start-peaks"); 
        break;
      
      case RelActCalcAuto::FwhmEstimationMethod::FixedToAllPeaksInSpectrum: 
        name = WString::tr("raag-fwhm-fixed-peaks"); 
        break;

      case RelActCalcAuto::FwhmEstimationMethod::StartingFromDetectorEfficiency: 
        name = WString::tr("raag-fwhm-start-det-eff"); 
        break;

      case RelActCalcAuto::FwhmEstimationMethod::FixedToDetectorEfficiency: 
        name = WString::tr("raag-fwhm-fixed-det-eff"); 
        break;
    }//switch( RelActCalcAuto::FwhmEstimationMethod(i) )
    
    m_fwhm_estimation_method->addItem( name );
  }//for( loop over RelActCalcAuto::FwhmEstimationMethod )

  WContainerWidget *fwhmFormDiv = generalOptionsDiv->addNew<WContainerWidget>();
  fwhmFormDiv->addStyleClass( "RelActAutoFwhmFormDiv" );
  label = fwhmFormDiv->addNew<WLabel>( WString::tr("raag-fwhm-form") );

  m_fwhm_eqn_form = fwhmFormDiv->addNew<WComboBox>();
  label->setBuddy( m_fwhm_eqn_form );
  WAbstractItemModel *fwhm_eqn_form_model = m_fwhm_eqn_form->model().get();

  int SqrtEnergyPlusInverse_index = -1;
  for( int i = 0; i < static_cast<int>(RelActCalcAuto::FwhmForm::NotApplicable); ++i )
  {
    WString name;
    const RelActCalcAuto::FwhmForm fwhm_form = RelActCalcAuto::FwhmForm(i);
    switch( fwhm_form )
    {
      case RelActCalcAuto::FwhmForm::Gadras:        name = WString::fromUTF8("Gadras"); break;
      case RelActCalcAuto::FwhmForm::SqrtEnergyPlusInverse:
        name = WString::fromUTF8("sqrt(A0 + A1*E + A2/E)");
        SqrtEnergyPlusInverse_index = i;
        break;
      case RelActCalcAuto::FwhmForm::ConstantPlusSqrtEnergy: name = WString::fromUTF8("A0 + A1*sqrt(E)"); break;
      case RelActCalcAuto::FwhmForm::Polynomial_2:  name = WString::fromUTF8("sqrt(A0 + A1*E)"); break;
      case RelActCalcAuto::FwhmForm::Polynomial_3:  name = WString::fromUTF8("sqrt(A0 + A1*E + A2*E*E)"); break;
      case RelActCalcAuto::FwhmForm::Polynomial_4:  name = WString::fromUTF8("sqrt(A0 + A1*E^1...A3*E^3)"); break;
      case RelActCalcAuto::FwhmForm::Polynomial_5:  name = WString::fromUTF8("sqrt(A0 + A1*E^1...A4*E^4)"); break;
      case RelActCalcAuto::FwhmForm::Polynomial_6:  name = WString::fromUTF8("sqrt(A0 + A1*E^1...A5*E^5)"); break;
      case RelActCalcAuto::FwhmForm::Berstein_2:    name = WString::fromUTF8("sqrt(A0 + A1*E) - stable"); break;
      case RelActCalcAuto::FwhmForm::Berstein_3:    name = WString::fromUTF8("sqrt(A0 + A1*E + A2*E*E) - stable"); break;
      case RelActCalcAuto::FwhmForm::Berstein_4:    name = WString::fromUTF8("sqrt(A0 + A1*E^1...A3*E^3) - stable"); break;
      case RelActCalcAuto::FwhmForm::Berstein_5:    name = WString::fromUTF8("sqrt(A0 + A1*E^1...A4*E^4) - stable"); break;
      case RelActCalcAuto::FwhmForm::Berstein_6:    name = WString::fromUTF8("sqrt(A0 + A1*E^1...A5*E^5) - stable"); break;
      case RelActCalcAuto::FwhmForm::NoisePlusCurvedPower: name = WString::fromUTF8("sqrt(noise² + (A*E^s(E))²) - monotone"); break;
      case RelActCalcAuto::FwhmForm::NotApplicable: name = WString::tr("raag-use-det-eff"); break;
    }//switch( RelActCalcAuto::FwhmForm(i) )
    
    const int num_rows = fwhm_eqn_form_model->rowCount();
    m_fwhm_eqn_form->addItem( name );
    fwhm_eqn_form_model->setData( fwhm_eqn_form_model->index(num_rows, 0), fwhm_form, Wt::ItemDataRole::User );
  }//for( loop over RelActCalcAuto::FwhmForm )

  tooltip = WString::tr("raag-tt-fwhm-form");
  HelpSystem::attachToolTipOn( fwhmFormDiv, tooltip, showToolTips );
    
  // TODO: need to set m_fwhm_eqn_form based on energy ranges selected
  m_fwhm_eqn_form->setCurrentIndex( SqrtEnergyPlusInverse_index );
  m_fwhm_estimation_method->setCurrentIndex( static_cast<int>(RelActCalcAuto::FwhmEstimationMethod::StartFromDetEffOrPeaksInSpectrum) );
  m_fwhm_eqn_form->changed().connect( this, &RelActAutoGui::handleFwhmFormChanged );
  m_fwhm_estimation_method->changed().connect( this, &RelActAutoGui::handleFwhmEstimationMethodChanged );
  

  WContainerWidget *addUncertDiv = generalOptionsDiv->addNew<WContainerWidget>();
  addUncertDiv->addStyleClass( "RelActAutoAddUncertDiv" );
  label = addUncertDiv->addNew<WLabel>( WString::tr("raag-add-uncert") );
  m_add_uncert = addUncertDiv->addNew<WComboBox>();
  label->setBuddy( m_add_uncert );
  m_add_uncert->activated().connect( this, &RelActAutoGui::handleAdditionalUncertChanged );
    
  for( RelActAutoGui::AddUncert i = RelActAutoGui::AddUncert(0);
      i < RelActAutoGui::AddUncert::NumAddUncert;
      i = RelActAutoGui::AddUncert(static_cast<int>(i) + 1) )
  {
    WString uncert_txt;
    switch( i )
    {
      case AddUncert::StatOnly:           uncert_txt = WString::tr("raag-none");  break;
      case AddUncert::OneHundrethPercent: uncert_txt = WString::fromUTF8("0.01%"); break;
      case AddUncert::OneTenthPercent:    uncert_txt = WString::fromUTF8("0.1%");  break;
      case AddUncert::OnePercent:         uncert_txt = WString::fromUTF8("1%");    break;
      case AddUncert::FivePercent:        uncert_txt = WString::fromUTF8("5%");    break;
      case AddUncert::TenPercent:         uncert_txt = WString::fromUTF8("10%");   break;
      case AddUncert::TwentyFivePercent:  uncert_txt = WString::fromUTF8("25%");   break;
      case AddUncert::FiftyPercent:       uncert_txt = WString::fromUTF8("50%");   break;
      case AddUncert::SeventyFivePercent: uncert_txt = WString::fromUTF8("75%");   break;
      case AddUncert::OneHundredPercent:  uncert_txt = WString::fromUTF8("100%");  break;
      case AddUncert::NumAddUncert:       assert(0);                               break;
    }//switch( i )
       
    m_add_uncert->addItem( uncert_txt );
  }//for( loop over AddUncert )
     
  m_add_uncert->setCurrentIndex( static_cast<int>(RelActAutoGui::AddUncert::StatOnly) );

  // Auto-simplify model: a checkbox that, when checked, reveals a chi2-increase tolerance input.  Drives
  //  Options::auto_simplify_model / auto_simplify_max_dchi2 (greedy redundant-DOF removal).  The checkbox
  //  and its tolerance input are grouped in a single container so they stay together on one row.
  WContainerWidget *autoSimplifyDiv = generalOptionsDiv->addNew<WContainerWidget>();
  autoSimplifyDiv->addStyleClass( "RelActAutoAutoSimplifyDiv" );

  m_auto_simplify = autoSimplifyDiv->addNew<WCheckBox>( WString::tr("raag-auto-simplify") );
  m_auto_simplify->addStyleClass( "AutoSimplifyCb CbNoLineBreak" );
  m_auto_simplify->checked().connect( this, &RelActAutoGui::handleAutoSimplifyChanged );
  m_auto_simplify->unChecked().connect( this, &RelActAutoGui::handleAutoSimplifyChanged );
  HelpSystem::attachToolTipOn( m_auto_simplify, WString::tr("raag-tt-auto-simplify"), showToolTips );

  m_auto_simplify_dchi2_div = autoSimplifyDiv->addNew<WContainerWidget>();
  m_auto_simplify_dchi2_div->addStyleClass( "RelActAutoAutoSimplifyDchi2Div" );
  WLabel *autoSimplifyLabel = m_auto_simplify_dchi2_div->addNew<WLabel>( WString::tr("raag-auto-simplify-dchi2") );
  m_auto_simplify_max_dchi2 = m_auto_simplify_dchi2_div->addNew<NativeFloatSpinBox>();
  m_auto_simplify_max_dchi2->addStyleClass( "RelActAutoAutoSimplifyDchi2Input" );
  m_auto_simplify_max_dchi2->setValue( 1.0f );
  m_auto_simplify_max_dchi2->setMinimum( 0.0f );
  m_auto_simplify_max_dchi2->setSpinnerHidden( false );
  autoSimplifyLabel->setBuddy( m_auto_simplify_max_dchi2 );
  m_auto_simplify_max_dchi2->valueChanged().connect( this, &RelActAutoGui::handleAutoSimplifyChanged );
  HelpSystem::attachToolTipOn( m_auto_simplify_dchi2_div, WString::tr("raag-tt-auto-simplify-dchi2"), showToolTips );
  m_auto_simplify_dchi2_div->setHidden( true );  // revealed only when the checkbox is checked

  m_robust_solve = generalOptionsDiv->addNew<WCheckBox>( WString::tr("raag-robust-solve") );
  m_robust_solve->addStyleClass( "RobustSolveCb CbNoLineBreak" );
  m_robust_solve->setChecked( false );
  m_robust_solve->checked().connect( this, &RelActAutoGui::handleAutoSimplifyChanged );
  m_robust_solve->unChecked().connect( this, &RelActAutoGui::handleAutoSimplifyChanged );
  HelpSystem::attachToolTipOn( m_robust_solve,
                              WString::tr("raag-tt-robust-solve"), showToolTips );

  // The profile-weak option only has effect during a robust solve, so it is created after
  //  m_robust_solve and only shown when robust solve is enabled.
  m_auto_profile_weak_mass_fractions = generalOptionsDiv->addNew<WCheckBox>(
                                                    WString::tr("raag-auto-profile-mass-frac") );
  m_auto_profile_weak_mass_fractions->addStyleClass( "AutoProfileMassFracCb CbNoLineBreak" );
  m_auto_profile_weak_mass_fractions->setChecked( true );
  m_auto_profile_weak_mass_fractions->checked().connect( this, &RelActAutoGui::handleAutoSimplifyChanged );
  m_auto_profile_weak_mass_fractions->unChecked().connect( this, &RelActAutoGui::handleAutoSimplifyChanged );
  HelpSystem::attachToolTipOn( m_auto_profile_weak_mass_fractions,
                              WString::tr("raag-tt-auto-profile-mass-frac"), showToolTips );
  m_auto_profile_weak_mass_fractions->setHidden( !m_robust_solve->isChecked() );


  // The peak skew: either from the peak-fit preferences, or custom values (and whether to fit them).
  GroupBox *skewGroup = spectrumOptionsRow->addNew<GroupBox>( WString::tr("raag-peak-skew") );
  skewGroup->addStyleClass( "RelActAutoSkewGroup" );

  WContainerWidget *skewRow = skewGroup->addNew<WContainerWidget>();
  skewRow->addStyleClass( "RelActAutoSkewDiv" );
  label = skewRow->addNew<WLabel>( WString::tr("raag-skew-source") );
  m_skew_source = skewRow->addNew<WComboBox>();
  label->setBuddy( m_skew_source );
  m_skew_source->addItem( WString::tr("raag-skew-source-prefs") );
  m_skew_source->addItem( WString::tr("raag-skew-source-custom") );
  m_skew_source->setCurrentIndex( 0 );
  m_skew_source->activated().connect( this, &RelActAutoGui::handleSkewSourceChanged );
  HelpSystem::attachToolTipOn( {label, m_skew_source}, WString::tr("raag-tt-skew-source"), showToolTips );

  label = skewRow->addNew<WLabel>( WString::tr("raag-skew-type") );
  m_skew_type = skewRow->addNew<WComboBox>();
  label->setBuddy( m_skew_type );
  m_skew_type->activated().connect( this, &RelActAutoGui::handleSkewTypeChanged );
  HelpSystem::attachToolTipOn( {label, m_skew_type}, WString::tr("raag-tt-skew-type"), showToolTips );

  // Use WStandardItemModel to store enum values with each item
  m_skew_type->setModel( std::make_shared<WStandardItemModel>() );
  populateSkewTypeComboBox( false ); // false = show all skew types

  // Lorentzian X-rays checkbox - initially hidden, shown when x-rays present in ROIs
  m_lorentzian_xrays = skewGroup->addNew<WCheckBox>( WString::tr("raag-lorentzian-xrays") );
  m_lorentzian_xrays->addStyleClass( "LorentzianXraysCb CbNoLineBreak" );
  m_lorentzian_xrays->setHidden( true );
  m_lorentzian_xrays->checked().connect( this, &RelActAutoGui::handleLorentzianXraysChanged );
  m_lorentzian_xrays->unChecked().connect( this, &RelActAutoGui::handleLorentzianXraysChanged );
  HelpSystem::attachToolTipOn( m_lorentzian_xrays, WString::tr("raag-tt-lorentzian-xrays"), showToolTips );

  m_skew_note = skewGroup->addNew<WText>( WString::tr("raag-skew-roi-indep-note") );
  m_skew_note->addStyleClass( "RelActAutoSkewNote" );
  m_skew_note->setHidden( true );

  m_skew_params = skewGroup->addNew<SkewParamsGrid>( true, false );
  m_skew_params->addStyleClass( "RelActAutoSkewParams" );
  m_skew_params->userChanged().connect( this, &RelActAutoGui::handleSkewParamsChanged );

  m_skew_use_fit = skewGroup->addNew<WText>( WString::tr("raag-skew-use-fit") );
  m_skew_use_fit->addStyleClass( "RelActAutoSkewUseFit" );
  m_skew_use_fit->setHidden( true );
  m_skew_use_fit->clicked().connect( this, &RelActAutoGui::handleUseFitSkewValues );
  HelpSystem::attachToolTipOn( m_skew_use_fit, WString::tr("raag-tt-skew-use-fit"), showToolTips );

  handlePeakFitDetPrefsChanged();  // Show the skew of the current prefs


  GroupBox *optionsDiv = addNew<GroupBox>( WString::tr("raag-rel-eff-curve-options") );
  optionsDiv->addStyleClass( "RelActAutoOptions" );

  {
    auto stack_owner = std::make_unique<WStackedWidget>();
    m_rel_eff_opts_stack = stack_owner.get();
    m_rel_eff_opts_stack->addStyleClass( "RelEffCurveOptsStack" );
    //Do not set a transition animation, it will cause all elements of the stack to be hidden,
    //  and totally stuck hidden, when we remove an element from the WMenu/WStackedWidget.
    //m_rel_eff_opts_stack->setTransitionAnimation( animation, true );

    m_rel_eff_opts_menu = optionsDiv->addNew<WMenu>( m_rel_eff_opts_stack );
    m_rel_eff_opts_menu->addStyleClass( "RelEffCurveOptsMenu LightNavMenu" );
    optionsDiv->addWidget( std::move(stack_owner) );
  }

/*
  label = new WLabel( WString::tr("raag-yield-info"), optionsDiv );
  label->addStyleClass( "GridSeventhCol GridFirstRow" );
  
  m_u_pu_data_source = new WComboBox( optionsDiv );
  label->setBuddy( m_u_pu_data_source );
  m_u_pu_data_source->activated().connect( this, &RelActAutoGui::handleNucDataSrcChanged );
  m_u_pu_data_source->addStyleClass( "GridEighthCol GridFirstRow" );
  
  tooltip = WString::tr("raag-tt-u-pu-data-source");
  HelpSystem::attachToolTipOn( {label, m_u_pu_data_source}, tooltip, showToolTips );
  
  using RelActCalcManual::PeakCsvInput::NucDataSrc;
  for( NucDataSrc src = NucDataSrc(0); src < NucDataSrc::Undefined; src = NucDataSrc(static_cast<int>(src) + 1) )
  {
    const char *src_label = "";
    switch( src )
    {
      case NucDataSrc::Icrp107_U:         src_label = "ICRP 107";   break;
      case NucDataSrc::Lanl_U:            src_label = "FRAM";       break;
      case NucDataSrc::IcrpLanlGadras_U:  src_label = "Combo";      break;
      case NucDataSrc::SandiaDecay:       src_label = "InterSpec";  break;
      case NucDataSrc::Undefined:         assert( 0 );              break;
    }//switch( src )
    
    m_u_pu_data_source->addItem( WString::fromUTF8(src_label) );
  }//for( loop over sources )
  
  m_u_pu_data_source->setCurrentIndex( static_cast<int>(NucDataSrc::SandiaDecay) );
  m_u_pu_data_source->changed().connect( this, &RelActAutoGui::handleDataSrcChanged );
 */
  
    
  WPushButton *more_btn = addNew<WPushButton>();
  more_btn->setIcon( "InterSpec_resources/images/more_menu_icon.svg" );
  more_btn->addStyleClass( "MoreMenuIcon Wt-icon" );
  
  m_more_options_menu = makePopupMenu( more_btn );
  // Note: on phones, makePopupMenu's setupAsTransientMenu automatically inserts a Close back-item
  // when given a menuParent — don't add another or it appears twice.
  
  m_apply_energy_cal_item = m_more_options_menu->addMenuItem( WString::tr("raag-apply-energy-cal") );
  m_apply_energy_cal_item->triggered().connect( this, &RelActAutoGui::startApplyFitEnergyCalToSpecFile );
  
  m_show_ref_lines_item = m_more_options_menu->addMenuItem( WString::tr("raag-show-ref-lines") );
  m_show_ref_lines_item->triggered().connect( this, [this](){ handleShowRefLines( true ); } );

  m_hide_ref_lines_item = m_more_options_menu->addMenuItem( WString::tr("raag-hide-ref-lines") );
  m_hide_ref_lines_item->triggered().connect( this, [this](){ handleShowRefLines( false ); } );
  m_hide_ref_lines_item->setHidden( true );
  m_hide_ref_lines_item->setDisabled( true );
  
  m_set_peaks_foreground = m_more_options_menu->addMenuItem( WString::tr("raag-set-peaks-foreground") );
  m_set_peaks_foreground->triggered().connect( this, [this](){ setPeaksToForeground(); } );
  m_set_peaks_foreground->setDisabled( true );

  m_show_background = m_more_options_menu->addMenuItem( WString::tr("raag-show-background") );
  m_show_background->triggered().connect( this, [this](){ handleShowBackground( true ); } );
  m_show_background->setDisabled( true );

  m_hide_background = m_more_options_menu->addMenuItem( WString::tr("raag-hide-background") );
  m_hide_background->triggered().connect( this, [this](){ handleShowBackground( false ); } );
  m_hide_background->setDisabled( true );

  m_showing_background = UserPreferences::preferenceValue<bool>( "IsoByNucsShowBackground", m_interspec );
  m_show_background->setHidden( m_showing_background );
  m_hide_background->setHidden( !m_showing_background );


  WContainerWidget *bottomArea = addNew<WContainerWidget>();
  bottomArea->addStyleClass( "EnergiesAndNuclidesHolder" );

  GroupBox *nuclidesHolder = bottomArea->addNew<GroupBox>( WString::tr("raag-nuclides") );
  nuclidesHolder->addStyleClass( "NuclidesHolder" );

  GroupBox *energiesHolder = bottomArea->addNew<GroupBox>( WString::tr("raag-energy-ranges") );
  energiesHolder->addStyleClass( "EnergiesHolder" );

  m_free_peaks_container = bottomArea->addNew<GroupBox>( WString::tr("raag-free-peaks") );
  m_free_peaks_container->addStyleClass( "FreePeaksHolder" );
  m_free_peaks_container->hide();

  //WText *nuc_header = new WText( "Nuclides", nuclidesHolder );
  //nuc_header->addStyleClass( "EnergyNucHeader" );

  {
    auto nuc_stack_owner = std::make_unique<WStackedWidget>();
    m_rel_eff_nuclides_stack = nuc_stack_owner.get();
    m_rel_eff_nuclides_stack->addStyleClass( "RelEffNuclidesStack" );

    // Wt4's WStackedWidget ctor sets an inline `overflow:hidden`, which beats the `overflow-y`
    //  our stylesheet sets on this stack (Wt3's ctor only added the style class, so the CSS
    //  worked).  Set it through the API so we win on specificity, else content taller than the
    //  container is clipped with no scrollbar.
    m_rel_eff_nuclides_stack->setOverflow( Wt::Overflow::Auto, Wt::Orientation::Vertical );
    m_rel_eff_nuclides_menu = nuclidesHolder->addNew<WMenu>( m_rel_eff_nuclides_stack );
    m_rel_eff_nuclides_menu->addStyleClass( "RelEffNuclidesMenu LightNavMenu" );
    nuclidesHolder->addWidget( std::move(nuc_stack_owner) );
  }
  WContainerWidget *nuclides_content = nuclidesHolder->addNew<WContainerWidget>();
  (void)nuclides_content; // used for layout only

  m_rel_eff_opts_menu->itemSelected().connect( this, &RelActAutoGui::handleRelEffCurveOptionsSelected );
  m_rel_eff_nuclides_menu->itemSelected().connect( this, &RelActAutoGui::handleRelEffNuclidesSelected );

  handleAddRelEffCurve();

  WContainerWidget *nuc_footer = nuclidesHolder->addNew<WContainerWidget>();
  nuc_footer->addStyleClass( "EnergyNucFooter" );

  WPushButton *add_nuc_icon = nuc_footer->addNew<WPushButton>();
  add_nuc_icon->setStyleClass( "AddEnergyRangeOrNuc Wt-icon" );
  add_nuc_icon->setIcon("InterSpec_resources/images/plus_min_black.svg");
  add_nuc_icon->clicked().connect( this, &RelActAutoGui::handleAddNuclideForCurrentRelEffCurve );
  tooltip = WString::tr("raag-tt-add-source");
  HelpSystem::attachToolTipOn( add_nuc_icon, tooltip, showToolTips );

  WContainerWidget *spacer = nuc_footer->addNew<WContainerWidget>();
  spacer->addStyleClass( "RelActAutoSpacer" );

  // same_z_age is something that _could_ be a per-relative-efficiency option,
  //  but it's a little cleaner and maybe clearer to have it here, near the nuclides
  //  (and we are currently forcing nuclides to be same age between RelEff curves...)
  m_same_z_age = nuc_footer->addNew<WCheckBox>( WString::tr("raag-same-z-same-age") );
  m_same_z_age->addStyleClass( "SameZAgeCb CbNoLineBreak" );
  m_same_z_age->checked().connect( this, &RelActAutoGui::handleSameAgeChanged );
  m_same_z_age->unChecked().connect( this, &RelActAutoGui::handleSameAgeChanged );
  m_same_z_age_enabled = true;

  //WText *energy_header = new WText( "Energy Ranges", energiesHolder );
  //energy_header->addStyleClass( "EnergyNucHeader" );

  m_energy_ranges = energiesHolder->addNew<WContainerWidget>();
  m_energy_ranges->addStyleClass( "EnergyNucContent" );

  WContainerWidget *energies_footer = energiesHolder->addNew<WContainerWidget>();
  energies_footer->addStyleClass( "EnergyNucFooter" );

  WPushButton *add_energy_icon = energies_footer->addNew<WPushButton>();
  add_energy_icon->setStyleClass( "AddEnergyRangeOrNuc Wt-icon" );
  add_energy_icon->setIcon("InterSpec_resources/images/plus_min_black.svg");
  add_energy_icon->clicked().connect( this, &RelActAutoGui::handleAddEnergy );
  
  tooltip = WString::tr("raag-tt-add-energy-range");
  HelpSystem::attachToolTipOn( add_energy_icon, tooltip, showToolTips );


  m_sort_energy_ranges = energies_footer->addNew<WPushButton>();
  m_sort_energy_ranges->setStyleClass( "SortEneRanges Decend Wt-icon" );
  m_sort_energy_ranges->setIcon("InterSpec_resources/images/sort_decend_icon.svg");
  m_sort_energy_ranges->clicked().connect( this, &RelActAutoGui::handleSortEnergyRanges );
  HelpSystem::attachToolTipOn( m_sort_energy_ranges, WString::tr("raag-sort-energy-ranges-tt"), showToolTips );
  m_sort_energy_ranges->hide();

  spacer = energies_footer->addNew<WContainerWidget>();
  spacer->addStyleClass( "RelActAutoSpacer" );

  m_show_free_peak = energies_footer->addNew<WPushButton>( WString::tr("raag-add-free-peaks") );
  m_show_free_peak->addStyleClass( "ShowFreePeaks LightButton" );
  m_show_free_peak->clicked().connect( this, &RelActAutoGui::handleShowFreePeaks );

  m_clear_energy_ranges = energies_footer->addNew<WPushButton>( WString::tr("raag-clear-all-ranges") );
  m_clear_energy_ranges->addStyleClass( "ClearEnergyRanges LightButton" );
  m_clear_energy_ranges->clicked().connect( this, &RelActAutoGui::handleClearAllEnergyRanges );
  HelpSystem::attachToolTipOn( m_clear_energy_ranges, WString::tr("raag-remove-all-ranges-tt"), showToolTips );
  m_clear_energy_ranges->hide();
  m_sort_energy_ranges->hide();

  //WText *free_peaks_header = new WText( "Free Peaks", m_free_peaks_container );
  //free_peaks_header->addStyleClass( "EnergyNucHeader" );
  m_free_peaks = m_free_peaks_container->addNew<WContainerWidget>();
  m_free_peaks->addStyleClass( "EnergyNucContent" );

  WContainerWidget *free_peaks_footer = m_free_peaks_container->addNew<WContainerWidget>();
  free_peaks_footer->addStyleClass( "EnergyNucFooter" );

  WPushButton *add_free_peak_icon = free_peaks_footer->addNew<WPushButton>();
  add_free_peak_icon->setStyleClass( "AddEnergyRangeOrNuc Wt-icon" );
  add_free_peak_icon->setIcon("InterSpec_resources/images/plus_min_black.svg");
  add_free_peak_icon->clicked().connect( this, [this](){ handleAddFreePeak( 0.0, true, true ); } );

  WPushButton *hide_free_peak = free_peaks_footer->addNew<WPushButton>( WString::tr("Close") );
  hide_free_peak->addStyleClass( "HideFreePeaks LightButton" );
  hide_free_peak->clicked().connect( this, &RelActAutoGui::handleHideFreePeaks );
  
  HelpSystem::attachToolTipOn( hide_free_peak, WString::tr("raag-remove-free-peaks-tt"), showToolTips );
  
  
  HelpSystem::attachToolTipOn( {m_free_peaks_container,m_show_free_peak}, WString::tr("raag-free-peaks-tt"), showToolTips );
  
    
  auto html_rsc = dynamic_cast<RelActAutoReportResource *>( m_html_download_rsc.get() );
  m_solution_updated.connect( this, [html_rsc]( std::shared_ptr<const RelActCalcAuto::RelActAutoSolution> a1 ){
    html_rsc->updateSolution( a1 );
  } );
  
  m_render_flags |= RenderActions::UpdateSpectra;
  m_render_flags |= RenderActions::UpdateCalculations;

  if( isPhone )
  {
    // Re-organize the layout for phone: collapse the side-by-side Nuclides / Energy Ranges /
    // Free Peaks holders and the Options group-boxes into three horizontal sub-tabs.
    auto phoneSubStackOwner = std::make_unique<WStackedWidget>();
    WStackedWidget * const phoneSubStack = phoneSubStackOwner.get();
    phoneSubStack->addStyleClass( "PhoneSubStack" );

    // Wt4's WStackedWidget ctor sets an inline `overflow:hidden`, which beats the `overflow-y`
    //  our stylesheet sets on this stack (Wt3's ctor only added the style class, so the CSS
    //  worked).  Set it through the API so we win on specificity, else content taller than the
    //  container is clipped with no scrollbar.
    phoneSubStack->setOverflow( Wt::Overflow::Auto, Wt::Orientation::Vertical );
    phoneSubStack->setOverflow( Wt::Overflow::Hidden, Wt::Orientation::Horizontal );

    auto optionsPanelOwner = std::make_unique<WContainerWidget>();
    WContainerWidget * const optionsPanel = optionsPanelOwner.get();
    optionsPanel->addStyleClass( "PhoneOptionsPanel" );
    optionsPanel->addWidget( spectrumOptionsRow->removeFromParent() );
    optionsPanel->addWidget( optionsDiv->removeFromParent() );

    auto nucsPanelOwner = std::make_unique<WContainerWidget>();
    WContainerWidget * const nucsPanel = nucsPanelOwner.get();
    nucsPanel->addStyleClass( "PhoneNucsPanel" );
    nucsPanel->addWidget( nuclidesHolder->removeFromParent() );

    auto roisPanelOwner = std::make_unique<WContainerWidget>();
    WContainerWidget * const roisPanel = roisPanelOwner.get();
    roisPanel->addStyleClass( "PhoneRoisPanel" );
    roisPanel->addWidget( energiesHolder->removeFromParent() );
    roisPanel->addWidget( m_free_peaks_container->removeFromParent() );

    WMenu * const phoneSubMenu = addNew<WMenu>( phoneSubStack );
    phoneSubMenu->addStyleClass( "PhoneSubTabs LightNavMenu" );

    // When outside the link area is clicked, the item doesnt get selected,
    // so we'll work around this for each sub-tab (same pattern as UpperMenu above).
    const auto addSubTab = [phoneSubMenu]( const Wt::WString &text, std::unique_ptr<Wt::WWidget> content ) -> WMenuItem* {
      WMenuItem * const it = phoneSubMenu->addItem( text, std::move(content) );
      it->clicked().connect( std::bind([phoneSubMenu, it](){ phoneSubMenu->select( it ); }) );
      return it;
    };

    addSubTab( WString::tr("raag-subtab-options"), std::move(optionsPanelOwner) );
    addSubTab( WString::tr("raag-subtab-nucs"),    std::move(nucsPanelOwner)    );
    addSubTab( WString::tr("raag-subtab-rois"),    std::move(roisPanelOwner)    );
    phoneSubMenu->select( 0 );

    addWidget( std::move(phoneSubStackOwner) );

    bottomArea->removeFromParent();
  }//if( isPhone )
}//RelActAutoGui constructor
  

RelActAutoGui::~RelActAutoGui()
{
  // In Wt4, PopupDivMenu (WPopupMenu) is owned by the widget hierarchy.
  //  Use removeFromParent() to properly remove and destroy it before the
  //  rest of the widget tree is cleared by the base class destructor.
  if( m_more_options_menu )
    m_more_options_menu->removeFromParent();
  
  if( m_cancel_calc )
    m_cancel_calc->store( true );
}//~RelActAutoGui();


RelActAutoGui::GuiUndoState RelActAutoGui::currentUndoState() const
{
  GuiUndoState answer;

  shared_ptr<RelActCalcAuto::RelActAutoGuiState> state = make_shared<RelActCalcAuto::RelActAutoGuiState>();
  serialize( *state );  //may throw
  answer.state = state;

  answer.preset_index = m_current_preset_index;
  answer.preset_items.reserve( static_cast<size_t>(m_presets->count()) );
  for( int i = 0; i < m_presets->count(); ++i )
    answer.preset_items.push_back( m_presets->itemText(i) );

  return answer;
}//GuiUndoState RelActAutoGui::currentUndoState() const


void RelActAutoGui::captureGuiStateForUndo()
{
  try
  {
    m_currentGuiState = currentUndoState();
  }catch( std::exception &e )
  {
    // `getCalcOptions()` throws if a rel-eff curve is in a half-built state.  Leaving the previous
    //  baseline in place is the best we can do; the next successful render will correct it.
    cerr << "RelActAutoGui unexpectedly caught exception capturing undo/redo state: "
         << e.what() << endl;
#if( PERFORM_DEVELOPER_CHECKS )
    log_developer_error( __func__, ("Failed to capture RelActAutoGui undo state: "
                                    + string(e.what())).c_str() );
#endif
  }//try / catch
}//void RelActAutoGui::captureGuiStateForUndo()


void RelActAutoGui::setPresetSelection( const GuiUndoState &undo_state )
{
  if( (undo_state.preset_index < 0) || undo_state.preset_items.empty() )
    return;

  const int num_items = static_cast<int>( undo_state.preset_items.size() );

  // Any trailing entries we drop take their saved configurations with them; otherwise a later
  //  `checkIfInUserConfigOrCreateOne(...)` could re-use the index and pick up a stale config.
  for( int i = num_items; i < m_presets->count(); ++i )
    m_previous_presets.erase( i );

  while( m_presets->count() > num_items )
    m_presets->removeItem( m_presets->count() - 1 );

  for( int i = 0; i < num_items; ++i )
  {
    if( i < m_presets->count() )
      m_presets->setItemText( i, undo_state.preset_items[i] );
    else
      m_presets->addItem( undo_state.preset_items[i] );
  }

  // Set `m_current_preset_index` before the combo, so that even if `changed()` were to fire,
  //  `handlePresetChange()` would see no change and return.
  m_current_preset_index = (undo_state.preset_index < num_items) ? undo_state.preset_index : (num_items - 1);
  m_presets->setCurrentIndex( m_current_preset_index );
}//void RelActAutoGui::setPresetSelection( const GuiUndoState & )


void RelActAutoGui::restoreUndoState( const GuiUndoState &undo_state )
{
  if( !undo_state.state )
    return;

  // Clear before deSerialize: restoring a state is not itself a user edit.  `deSerialize` also
  //  clears the flag, so the render it schedules records no step, and re-baselines
  //  `m_currentGuiState` from the settled GUI via `captureGuiStateForUndo()`.
  m_render_flags.clear( RenderActions::AddUndoRedoStep );
  deSerialize( *undo_state.state );
  setPresetSelection( undo_state );

  // The user undid/redid a change to the configuration.
  m_state_needs_saving = true;
}//void RelActAutoGui::restoreUndoState( const GuiUndoState & )


void RelActAutoGui::addUndoRedoStep( const GuiUndoState &prev, const GuiUndoState &next,
                                     const std::string &description )
{
  UndoRedoManager *undoRedo = UndoRedoManager::instance();
  if( !undoRedo || !undoRedo->canAddUndoRedoNow() || !prev.state || !next.state )
    return;

  // Go through `InterSpec::relActAutoWindow(...)` rather than capturing `this`, so the step is
  //  still valid if the user has closed the tool since.
  auto apply = []( const GuiUndoState &state ){
    InterSpec *viewer = InterSpec::instance();
    RelActAutoGui *gui = viewer ? viewer->relActAutoWindow( true ) : nullptr;
    if( gui )
      gui->restoreUndoState( state );
  };

  undoRedo->addUndoRedoStep( [prev,apply](){ apply(prev); },
                             [next,apply](){ apply(next); },
                             description );
}//void RelActAutoGui::addUndoRedoStep( const GuiUndoState &, const GuiUndoState &, const string & )


void RelActAutoGui::addUndoRedoStep( const GuiUndoState &baseline )
{
  UndoRedoManager *undoRedo = UndoRedoManager::instance();
  if( !undoRedo || !undoRedo->canAddUndoRedoNow() )
    return;

  // `baseline.state` is null only on the very first render, or if a previous serialization failed.
  //  `m_currentGuiState` has just been refreshed by `captureGuiStateForUndo()`; if that threw, it
  //  still holds `baseline` and the comparison below correctly finds nothing to record.
  if( !baseline.state || !m_currentGuiState.state )
    return;

  // Compare only the analysis configuration.  A preset-selector change with no accompanying state
  //  change (selecting a different preset that happens to deserialize to an identical state) is
  //  deliberately not recorded - there is nothing for the user to get back.
  if( *m_currentGuiState.state == *baseline.state )
    return;

  addUndoRedoStep( baseline, m_currentGuiState, "RelActAutoGui gui change." );
}//void addUndoRedoStep(...)


bool RelActAutoGui::stateNeedsSaving() const
{
  // An edit sets AddUndoRedoStep right away, but is only compared to the previous state in render().
  const bool pending_edit = m_render_flags.test( RenderActions::AddUndoRedoStep ) && !m_pending_edit_saved;
  return m_state_needs_saving || pending_edit;
}


void RelActAutoGui::markStateSaved()
{
  m_state_needs_saving = false;
  m_pending_edit_saved = m_render_flags.test( RenderActions::AddUndoRedoStep );
}


void RelActAutoGui::showLoadedStateAsCustom()
{
  // `checkIfInUserConfigOrCreateOne(true)` names its entry "Custom".
  const bool showing_custom = (m_current_preset_index >= static_cast<int>(m_preset_paths.size()))
                              && (m_current_preset_index < m_presets->count())
                              && (m_presets->itemText( m_current_preset_index ).toUTF8() == "Custom");
  if( !showing_custom )
    checkIfInUserConfigOrCreateOne( true );
}//void showLoadedStateAsCustom()


void RelActAutoGui::setChartEnergyRange( const double lower_energy, const double upper_energy )
{
  m_spectrum->setXAxisRange( lower_energy, upper_energy );

  // `D3SpectrumDisplayDiv::setXAxisRange(...)` does not emit `xRangeChanged()`, so patch the two
  //  display-energy fields of the baseline ourselves.  Without this the baseline would think the
  //  chart is still showing the old range, and the range change would get folded into the undo
  //  step of whatever the user edits next.
  //
  // Note: the values must be stored verbatim - `RelActAutoGuiState::operator==` compares the
  //  display energies with exact `double` equality, and `serialize()` reads them straight back
  //  out of the chart, so any rounding here would make every state compare unequal.
  if( m_currentGuiState.state )
  {
    shared_ptr<RelActCalcAuto::RelActAutoGuiState> updated
                = make_shared<RelActCalcAuto::RelActAutoGuiState>( *m_currentGuiState.state );
    updated->lower_display_energy = lower_energy;
    updated->upper_display_energy = upper_energy;
    m_currentGuiState.state = updated;
  }//if( m_currentGuiState.state )
}//void RelActAutoGui::setChartEnergyRange( const double, const double )


void RelActAutoGui::handleChartXRangeChange( const double xmin, const double xmax,
                                             const double oldXmin, const double oldXmax,
                                             const bool user_interaction )
{
  // Keep the undo baseline tracking the chart, whether or not we add a step - see the comment in
  //  `setChartEnergyRange(...)`.
  if( m_currentGuiState.state )
  {
    shared_ptr<RelActCalcAuto::RelActAutoGuiState> updated
                = make_shared<RelActCalcAuto::RelActAutoGuiState>( *m_currentGuiState.state );
    updated->lower_display_energy = xmin;
    updated->upper_display_energy = xmax;
    m_currentGuiState.state = updated;
  }//if( m_currentGuiState.state )

  // Mirrors `InterSpec::handleSpectrumChartXRangeChange(...)`: only user zoom/pan is undoable, and
  //  only a step carrying the two ranges is needed - not a whole GUI state.
  UndoRedoManager *undoRedo = UndoRedoManager::instance();
  if( !undoRedo || !user_interaction
     || ((fabs(xmin - oldXmin) < 0.5) && (fabs(xmax - oldXmax) < 0.5)) )
    return;

  // `relActAutoWindow(false)`: re-creating the tool just to change a chart range would be
  //  surprising; if the tool is gone, the step is a no-op.
  auto set_range = []( const double lower, const double upper ){
    InterSpec *viewer = InterSpec::instance();
    RelActAutoGui *gui = viewer ? viewer->relActAutoWindow( false ) : nullptr;
    if( gui )
      gui->setChartEnergyRange( lower, upper );
  };

  undoRedo->addUndoRedoStep( [oldXmin,oldXmax,set_range](){ set_range(oldXmin,oldXmax); },
                             [xmin,xmax,set_range](){ set_range(xmin,xmax); },
                             "Isotopics-by-nuclides energy range change." );
}//void RelActAutoGui::handleChartXRangeChange(...)


void RelActAutoGui::render( Wt::WFlags<Wt::RenderFlag> flags )
{
  // Snapshot the undo baseline BEFORE any of the update work below: some of it mutates
  //  `m_currentGuiState` itself (ChartToDefaultRange -> `setChartEnergyRange`), and an undo step
  //  must revert to what the user was looking at when they acted - not to a chart range this
  //  render just changed.
  const GuiUndoState baseline = m_currentGuiState;

  if( m_render_flags.test(RenderActions::UpdateSpectra) )
  {
    updateDuringRenderForSpectrumChange();
    m_render_flags |= RenderActions::UpdateCalculations;

    // A different type of detector has different default ROI extents.
    if( currentDetType() != m_edge_defaults_det_type )
      m_render_flags |= RenderActions::UpdateEnergyRanges;
  }

  if( m_render_flags.test(RenderActions::UpdateShowHideBack) )
    updateDuringRenderForShowHideBackground();

  if( m_render_flags.test(RenderActions::UpdateFreePeaks)
     || m_render_flags.test(RenderActions::UpdateEnergyRanges)
     || m_render_flags.test(RenderActions::UpdateFitEnergyCal) )
  {
    updateDuringRenderForFreePeakChange();
    m_render_flags |= RenderActions::UpdateCalculations;
  }
  
  if( m_render_flags.test(RenderActions::UpdateNuclidesPresent) )
  {
    updateDuringRenderForNuclideChange();
    m_render_flags |= RenderActions::UpdateCalculations;
  }
  
  if( m_render_flags.test(RenderActions::UpdateNuclidesPresent)
     || m_render_flags.test(RenderActions::UpdateRefGammaLines) )
  {
    updateDuringRenderForRefGammaLineChange();
  }
  
  if( m_render_flags.test(RenderActions::UpdateEnergyRanges) )
  {
    updateDuringRenderForEnergyRangeChange();
    m_render_flags |= RenderActions::UpdateCalculations;
  }

  if( m_render_flags.test(RenderActions::UpdateXRaysInRois)
     || m_render_flags.test(RenderActions::UpdateNuclidesPresent)
     || m_render_flags.test(RenderActions::UpdateEnergyRanges) )
  {
    updateDuringRenderForXRaysInRois();
  }

  // Cheap (cached), so update whenever anything that may change the calculation changes
  if( m_render_flags.test(RenderActions::UpdateCalculations) )
    updateDuringRenderForAgeDeterminable();

  if( m_render_flags.test(RenderActions::ChartToDefaultRange) )
  {
    updateSpectrumToDefaultEnergyRange();
  }
  
  if( m_render_flags.test(RenderActions::UpdateCalculations) )
  {
    startUpdatingCalculation();
  }

  // Re-baseline on EVERY render - not just flagged ones - so the paths that change serialized
  //  state without recording a step (calc write-back, spectrum change, energy-cal apply,
  //  deSerialize) do not leave a stale baseline for the next user edit to diff against.
  const bool add_undo_step = m_render_flags.test( RenderActions::AddUndoRedoStep );

  captureGuiStateForUndo();

  // A user edit to the configuration means it should be saved for the displayed samples - whether or
  //  not the undo/redo manager is accepting steps right now.
  if( add_undo_step && !m_pending_edit_saved && baseline.state && m_currentGuiState.state
     && !(*m_currentGuiState.state == *baseline.state) )
  {
    m_state_needs_saving = true;
  }
  m_pending_edit_saved = false;

  if( add_undo_step )
    addUndoRedoStep( baseline );

  m_render_flags = Wt::WFlags<RenderActions>();
  m_loading_preset = false;

  WContainerWidget::render( flags );
}//void render( Wt::WFlags<Wt::RenderFlag> flags )


void RelActAutoGui::handleDisplayedSpectrumChange( SpecUtils::SpectrumType type )
{
  // Note: deliberately no `AddUndoRedoStep` - the user changed the displayed spectrum, not this
  //  tools configuration, and that change carries its own undo step.  The `scheduleRender()`
  //  calls below still re-baseline the undo state (see `captureGuiStateForUndo`), which matters
  //  because the spectrum title / file names / sample numbers are part of the serialized state.

  switch( type )
  {
    case SpecUtils::SpectrumType::Foreground:
    case SpecUtils::SpectrumType::Background:
      break;
      
    case SpecUtils::SpectrumType::SecondForeground:
      return;
  }//switch( type )
  
  const auto fore = m_interspec->displayedHistogram( SpecUtils::SpectrumType::Foreground );
  const auto back = m_interspec->displayedHistogram( SpecUtils::SpectrumType::Background );
  const double backsf = m_interspec->displayScaleFactor( SpecUtils::SpectrumType::Background );
  
  const bool enableBackSub = (back && fore);
  if( enableBackSub != m_background_subtract->isEnabled() )
    m_background_subtract->setEnabled( enableBackSub );
  
  if( fore != m_foreground )
  {
    m_cached_drf.reset();
    m_cached_all_peaks.clear();
    
    m_render_flags |= RenderActions::ChartToDefaultRange;
  }//if( fore != m_foreground )
  
  
  m_render_flags |= RenderActions::UpdateSpectra;
  scheduleRender();
}//void handleDisplayedSpectrumChange( SpecUtils::SpectrumType )


void RelActAutoGui::updateDuringRenderForAgeDeterminable()
{
  vector<pair<double,double>> ranges;
  for( const RelActCalcAuto::RoiRange &roi : getRoiRanges() )
    ranges.emplace_back( roi.lower_energy, roi.upper_energy );

  const bool same_age = (m_same_z_age_enabled && m_same_z_age->isChecked());

  for( int rel_eff_index = 0; rel_eff_index < m_rel_eff_nuclides_menu->count(); ++rel_eff_index )
  {
    const vector<RelActAutoGuiNuclide *> nuc_displays = getNuclideDisplays( rel_eff_index );
    for( RelActAutoGuiNuclide *src_widget : nuc_displays )
    {
      const SandiaDecay::Nuclide * const nuc = src_widget ? RelActCalcAuto::nuclide( src_widget->source() ) : nullptr;
      if( !nuc )
        continue;

      // With shared ages, any isotope of the element can determine the age
      bool determinable = ranges.empty() || AgeSensitivity::lines_depend_on_age( nuc, ranges );
      for( size_t i = 0; !determinable && same_age && (i < nuc_displays.size()); ++i )
      {
        const SandiaDecay::Nuclide * const other = RelActCalcAuto::nuclide( nuc_displays[i]->source() );
        determinable = (other && (other->atomicNumber == nuc->atomicNumber)
                        && AgeSensitivity::lines_depend_on_age( other, ranges ));
      }

      src_widget->setAgeDeterminable( determinable );
    }//for( RelActAutoGuiNuclide *src_widget : nuc_displays )
  }//for( loop over rel eff curves )
}//void updateDuringRenderForAgeDeterminable()


void RelActAutoGui::checkIfInUserConfigOrCreateOne( const bool force_create )
{
  // `m_loading_preset` is set by `deSerialize(...)` and not cleared until the next render, so
  //  handlers triggered while loading a state dont each mark it as user-modified.  A
  //  `force_create` caller is however explicitly asking us to mark the just-loaded state as
  //  custom, so it must not be suppressed.
  if( m_loading_preset && !force_create )
    return;

  if( !force_create && (m_current_preset_index >= static_cast<int>(m_preset_paths.size())) )
  {
    // We are in a user-modified state, go ahead and return
    return;
  }

  string name;
  if( force_create )
    name = "Custom";
  else if( m_current_preset_index == 0 )
    name = "User Created";
  else
    name = "Modified " + m_presets->itemText(m_current_preset_index).toUTF8();

  // Note: entries with duplicate names are possible (modify preset B, go back to B, modify again),
  //  and are deliberately left alone.  Collapsing same-named entries onto one index would make the
  //  second modification silently overwrite the first ones saved config in `m_previous_presets`.
  //  Undo/redo does not grow this list: `setPresetSelection()` restores the combo contents along
  //  with the rest of the state.
  m_presets->addItem( WString::fromUTF8(name) );

  m_current_preset_index = m_presets->count() - 1;
  m_presets->setCurrentIndex( m_current_preset_index );
}//void checkIfInUserConfigOrCreateOne()


RelActCalcAuto::Options RelActAutoGui::getCalcOptions() const
{
  RelActCalcAuto::Options options;
  
  
  options.energy_cal_type = RelActCalcAuto::EnergyCalFitType( std::max( 0, m_fit_energy_cal->currentIndex() ) );
  options.fwhm_form = getFwhmFormFromCombo();
  options.fwhm_estimation_method = RelActCalcAuto::FwhmEstimationMethod( std::max(0,m_fwhm_estimation_method->currentIndex()) );
  if( options.fwhm_estimation_method == RelActCalcAuto::FwhmEstimationMethod::FixedToDetectorEfficiency )
    options.fwhm_form = RelActCalcAuto::FwhmForm::NotApplicable;
  
  const shared_ptr<const SpecUtils::Measurement> fore
                           = m_interspec->displayedHistogram( SpecUtils::SpectrumType::Foreground );
  const shared_ptr<const SpecMeas> meas
                                   = m_interspec->measurment( SpecUtils::SpectrumType::Foreground );
  if( fore && !fore->title().empty() )
    options.spectrum_title = fore->title();
  else if( meas && !meas->filename().empty() )
    options.spectrum_title = meas->filename();

  // Populate foreground/background filename + sample numbers (with the trivial-omit rule
  // applied for samples).
  {
    const shared_ptr<const SpecMeas> back_meas
                                = m_interspec->measurment( SpecUtils::SpectrumType::Background );
    const string fg_filename = meas ? meas->filename() : string();
    const string bg_filename = back_meas ? back_meas->filename() : string();
    const set<int> fg_total = meas ? meas->sample_numbers() : set<int>();
    const set<int> bg_total = back_meas ? back_meas->sample_numbers() : set<int>();
    const set<int> fg_samples = m_interspec->displayedSamples( SpecUtils::SpectrumType::Foreground );
    const set<int> bg_samples = m_interspec->displayedSamples( SpecUtils::SpectrumType::Background );
    RelActCalcAuto::set_input_spec_info( options,
                                         fg_filename, fg_total, fg_samples,
                                         bg_filename, bg_total, bg_samples );
  }
  
  options.skew_type = currentSkewType();
  options.lorentzian_xrays = (m_lorentzian_xrays_enabled && m_lorentzian_xrays->isChecked()
                              && RelActCalcAuto::Options::lorentzian_xrays_compatible( options.skew_type ));

  // Skew from the peak-fit preferences is applied by `RelActCalcAuto::solve(...)`, from the
  //  preferences we give it; custom skew values are given explicitly, as fit from (if checked) or
  //  held at.
  options.skew_from_peak_fit_prefs = skewFromPeakFitPrefs();
  if( !options.skew_from_peak_fit_prefs )
  {
    const size_t num_skew = PeakDef::num_skew_parameters( options.skew_type );
    for( size_t i = 0; i < num_skew; ++i )
    {
      if( m_skew_params->isFit( i ) )
      {
        options.start_lower_skew[i] = m_skew_params->lowerValue( i );
        options.start_upper_skew[i] = m_skew_params->upperValue( i );
      }else
      {
        options.fixed_lower_skew[i] = m_skew_params->lowerValue( i );
        options.fixed_upper_skew[i] = m_skew_params->upperValue( i );
      }
    }
  }//if( custom skew )

  const auto add_uncert = RelActAutoGui::AddUncert(m_add_uncert->currentIndex());
  options.additional_br_uncert = (add_uncert == AddUncert::NumAddUncert) ? m_other_add_uncert : add_uncert_value( add_uncert );
  assert( options.additional_br_uncert >= 0.0 );
  options.additional_br_uncert = std::max( options.additional_br_uncert, 0.0 );
  
  options.floating_peaks = getFloatingPeaks();
  options.rois = getRoiRanges();
  
  int num_phys_model_curves = 0;
  bool any_using_corr_fcn = false, same_corr_fcn_all_curves = false, same_ext_shieldings = false;
  vector<shared_ptr<const RelActCalc::PhysicalModelShieldInput>> phys_model_external_attens;
  
  const int num_rel_eff_curves = m_rel_eff_opts_menu->count();
  assert( num_rel_eff_curves > 0 );
  const vector<set<size_t>> gui_shielding_curves = guiShieldingCurves();
  assert( gui_shielding_curves.size() == static_cast<size_t>(num_rel_eff_curves) );

  for( int rel_eff_curve_index = 0; rel_eff_curve_index < num_rel_eff_curves; ++rel_eff_curve_index )
  {
    const RelActAutoGuiRelEffOptions *opts = getRelEffCurveOptions( rel_eff_curve_index );
    if( !opts )
      throw runtime_error( "Failed to get RelActAutoGuiRelEffOptions" );

    RelActCalcAuto::RelEffCurveInput rel_eff_curve;
    rel_eff_curve.name = opts->name().toUTF8();
    rel_eff_curve.nuclides = getNucInputInfo( rel_eff_curve_index );
    rel_eff_curve.act_ratio_constraints = getActRatioConstraints( rel_eff_curve_index );
    rel_eff_curve.mass_fraction_constraints = getMassFractionConstraints( rel_eff_curve_index );
    rel_eff_curve.nucs_of_el_same_age = (m_same_z_age_enabled && m_same_z_age->isChecked());
    rel_eff_curve.rel_eff_eqn_type = opts->rel_eff_eqn_form();
    rel_eff_curve.rel_eff_eqn_order = opts->rel_eff_eqn_order();
    rel_eff_curve.phys_model_self_atten = opts->phys_model_self_atten();
    rel_eff_curve.phys_model_external_atten = opts->phys_model_external_atten();
    rel_eff_curve.phys_model_corr = opts->phys_model_corr();
    rel_eff_curve.cascade_summing = opts->cascade_summing();
    rel_eff_curve.pu242_correlation_method = opts->pu242_correlation_method();

    if( rel_eff_curve.rel_eff_eqn_type == RelActCalc::RelEffEqnForm::FramPhysicalModel )
    {
      num_phys_model_curves += 1;
      any_using_corr_fcn = (any_using_corr_fcn || rel_eff_curve.uses_phys_model_correction());
      if( phys_model_external_attens.empty() )
        phys_model_external_attens = rel_eff_curve.phys_model_external_atten;
      same_ext_shieldings = (same_ext_shieldings || opts->physModelSameExtShieldAllCurves());
      same_corr_fcn_all_curves = (same_corr_fcn_all_curves || opts->physModelSameCorrFcnOnAllCurves());

      rel_eff_curve.shielded_by_other_phys_model_curve_shieldings = gui_shielding_curves.at( rel_eff_curve_index );
    }//if( rel_eff_curve.rel_eff_eqn_type == RelActCalc::RelEffEqnForm::FramPhysicalModel )

    options.rel_eff_curves.push_back( rel_eff_curve );
  }//for( int rel_eff_curve_index = 0; rel_eff_curve_index < num_rel_eff_curves; ++rel_eff_curve_index )

  options.same_corr_fcn_for_all_rel_eff_curves = false;
  options.same_external_shielding_for_all_rel_eff_curves = false;
  if( (num_phys_model_curves > 1) && (same_ext_shieldings || same_corr_fcn_all_curves) )
  {
    if( any_using_corr_fcn && same_corr_fcn_all_curves )
    {
      options.same_corr_fcn_for_all_rel_eff_curves = true;

      // Shared correction uses the FIRST physical-model curve's settings (matching the solver); copy that
      //  curve's correction config onto all physical-model curves so they are identical.
      const RelActCalcAuto::RelEffCurveInput::PhysModelCorrInput *first_corr = nullptr;
      for( const RelActCalcAuto::RelEffCurveInput &curve : options.rel_eff_curves )
      {
        if( curve.rel_eff_eqn_type == RelActCalc::RelEffEqnForm::FramPhysicalModel )
        {
          first_corr = &curve.phys_model_corr;
          break;
        }
      }
      if( first_corr )
      {
        for( RelActCalcAuto::RelEffCurveInput &curve : options.rel_eff_curves )
        {
          if( curve.rel_eff_eqn_type == RelActCalc::RelEffEqnForm::FramPhysicalModel )
            curve.phys_model_corr = *first_corr;
        }
      }//if( first_corr )
    }//if( any_using_corr_fcn and all should share a Hoerl)
    
    if( same_ext_shieldings && !phys_model_external_attens.empty() )
    {
      options.same_external_shielding_for_all_rel_eff_curves = true;
      
      for( RelActCalcAuto::RelEffCurveInput &curve : options.rel_eff_curves )
      {
        if( curve.rel_eff_eqn_type != RelActCalc::RelEffEqnForm::FramPhysicalModel )
          continue;

        assert( curve.phys_model_external_atten.size() == phys_model_external_attens.size() );
        curve.phys_model_external_atten = phys_model_external_attens;
      }
    }//if( all should share ext atten and there are some defined )
  }//if( num_phys_model_curves > 1 )

  // Auto-simplify (greedy redundant-DOF removal).
  options.auto_simplify_model = (m_auto_simplify && m_auto_simplify->isChecked());
  if( m_auto_simplify_max_dchi2 )
    options.auto_simplify_max_dchi2 = std::max( 0.0, static_cast<double>(m_auto_simplify_max_dchi2->value()) );
  options.auto_profile_weak_mass_fractions = !m_auto_profile_weak_mass_fractions
                                             || m_auto_profile_weak_mass_fractions->isChecked();
  options.robust_solve = m_robust_solve && m_robust_solve->isChecked();

  copyOptionsWithoutInput( m_options_without_input, options );

  // The requested profiles are not shown, so ones the user has since made impossible (e.g., by removing the nuclide) are
  //  left out, or else the fit would be refused for something the user can not change.
  options.profile_targets.clear();
  for( const RelActCalcAuto::Options::ProfileTarget &target : m_options_without_input.profile_targets )
  {
    if( target.why_not_usable( options ).empty() )
      options.profile_targets.push_back( target );
  }

  return options;
}//RelActCalcAuto::Options getCalcOptions() const


void RelActAutoGui::copyOptionsWithoutInput( const RelActCalcAuto::Options &from, RelActCalcAuto::Options &to )
{
  to.starting_fwhm_form = from.starting_fwhm_form;
  to.starting_fwhm_coefficients = from.starting_fwhm_coefficients;
  to.iodine_escape_peaks = from.iodine_escape_peaks;
  to.model_lines_outside_roi_span = from.model_lines_outside_roi_span;
  to.additional_br_min_yield_fraction = from.additional_br_min_yield_fraction;
  to.random_sum_peaks = from.random_sum_peaks;
  to.fwhm_max_ratio_to_start = from.fwhm_max_ratio_to_start;
  to.fwhm_channel_floor_factor = from.fwhm_channel_floor_factor;
  to.max_solve_iterations = from.max_solve_iterations;
  to.roi_settings = from.roi_settings;
  to.profile_targets = from.profile_targets;
  to.option_rules = from.option_rules;
}//void copyOptionsWithoutInput( const Options &from, Options &to )


vector<RelActCalcAuto::NucInputInfo> RelActAutoGui::getNucInputInfo( const int rel_eff_curve_index ) const
{
  vector<RelActCalcAuto::NucInputInfo> answer;
  
  const vector<const RelActAutoGuiNuclide *> nuc_displays = getNuclideDisplays( rel_eff_curve_index );
  for( const RelActAutoGuiNuclide *nuc : nuc_displays )
  {
    assert( nuc );
    if( !nuc || RelActCalcAuto::is_null(nuc->source()) )
      continue;
    
    answer.push_back( nuc->toNucInputInfo() );
  }//for( RelActAutoGuiNuclide *nuc : nuc_displays )
  
  return answer;
}//RelActCalcAuto::NucInputInfo getNucInputInfo() const


vector<RelActCalcAuto::RelEffCurveInput::ActRatioConstraint> RelActAutoGui::getActRatioConstraints( const int rel_eff_curve_index ) const
{
  vector<RelActCalcAuto::RelEffCurveInput::ActRatioConstraint> answer;
  
  const vector<const RelActAutoGuiNuclide *> nuc_displays = getNuclideDisplays( rel_eff_curve_index );
  for( const RelActAutoGuiNuclide *src : nuc_displays )
  {
    assert( src );
    if( !src || RelActCalcAuto::is_null(src->source()) )
      continue;
    
    if( src->hasActRatioConstraint() )
      answer.push_back( src->actRatioConstraint() );
  }//for( RelActAutoGuiNuclide *src : nuc_displays )

  return answer;
}//vector<RelActCalcAuto::RelEffCurveInput::ActRatioConstraint> getActRatioConstraints() const


vector<RelActCalcAuto::RelEffCurveInput::MassFractionConstraint> RelActAutoGui::getMassFractionConstraints( const int rel_eff_curve_index ) const
{
  vector<RelActCalcAuto::RelEffCurveInput::MassFractionConstraint> answer;
  
  const vector<const RelActAutoGuiNuclide *> nuc_displays = getNuclideDisplays( rel_eff_curve_index );
  for( const RelActAutoGuiNuclide *src : nuc_displays )
  {
    assert( src );
    if( !src || RelActCalcAuto::is_null(src->source()) )
      continue;
    
    if( src->hasMassFractionConstraint() )
      answer.push_back( src->massFractionConstraint() );
  }//for( RelActAutoGuiNuclide *src : nuc_displays )

  return answer;
}//vector<RelActCalcAuto::MassFractionConstraint> getMassFractionConstraints() const


vector<RelActCalcAuto::RoiRange> RelActAutoGui::getRoiRanges() const
{
  vector<RelActCalcAuto::RoiRange> answer;
  const vector<WWidget *> &kids = m_energy_ranges->children();
  for( WWidget *w : kids )
  {
    const RelActAutoGuiEnergyRange *roi = dynamic_cast<const RelActAutoGuiEnergyRange *>( w );
    assert( roi );
    if( roi && !roi->isEmpty() )
      answer.push_back( roi->toRoiRange() );
  }//for( WWidget *w : kids )
  
  return answer;
}//RelActCalcAuto::RoiRange getRoiRanges() const


vector<RelActAutoGuiEnergyRange *> RelActAutoGui::nonEmptyRoiRows() const
{
  vector<RelActAutoGuiEnergyRange *> rows;
  for( WWidget *w : m_energy_ranges->children() )
  {
    RelActAutoGuiEnergyRange *row = dynamic_cast<RelActAutoGuiEnergyRange *>( w );
    assert( row );
    if( row && !row->isEmpty() )
      rows.push_back( row );
  }
  return rows;
}//nonEmptyRoiRows()


bool RelActAutoGui::isFitOfCurrentRois( const shared_ptr<const RelActCalcAuto::RelActAutoSolution> &solution ) const
{
  return solution
         && RelActCalcAuto::RelActAutoSolution::is_usable_status( solution->m_status )
         && (solution->m_final_roi_info.size() == solution->m_final_roi_ranges.size())
         && (solution->m_input_rois == getRoiRanges());
}//isFitOfCurrentRois(...)


void RelActAutoGui::replaceRoiRows( const vector<RelActAutoGuiEnergyRange *> &rows,
                                    const vector<RelActCalcAuto::RoiRange> &ranges )
{
  const vector<WWidget *> &kids = m_energy_ranges->children();
  size_t index = kids.size();
  for( RelActAutoGuiEnergyRange *row : rows )
  {
    const auto pos = std::find( begin(kids), end(kids), static_cast<WWidget *>(row) );
    if( pos != end(kids) )
      index = std::min( index, static_cast<size_t>( pos - begin(kids) ) );
  }

  assert( index < kids.size() );
  if( index >= kids.size() )
    return;

  // Wt4: detach now, destroy after the current event/emit unwinds (avoids double-free / freeing an
  //  emitting signal).  The rows are all at or after `index`, so it stays where the first one was.
  for( RelActAutoGuiEnergyRange *row : rows )
    removeWidgetLater( m_energy_ranges, row );

  // Inserted in reverse order, at a fixed index, so they end up in the order given.
  for( auto iter = ranges.rbegin(); iter != ranges.rend(); ++iter )
  {
    auto roi_owner = std::make_unique<RelActAutoGuiEnergyRange>();
    RelActAutoGuiEnergyRange *roi = roi_owner.get();
    roi->updated().connect( this, &RelActAutoGui::handleEnergyRangeChange );
    roi->remove().connect( this, [this, roi](){ handleRemoveEnergy( static_cast<WWidget *>(roi) ); } );
    roi->splitRangesRequested().connect( this, [this]( RelActAutoGuiEnergyRange *a1 ){
      handleConvertEnergyRangeToIndividuals( static_cast<WWidget *>(a1) );
    } );

    roi->setFromRoiRange( *iter );
    roi->setForceFullRange( true );

    m_energy_ranges->insertWidget( static_cast<int>(index), std::move(roi_owner) );
  }//for( loop over ranges )

  handleEnergyRangeChange();
}//replaceRoiRows(...)


vector<RelActCalcAuto::FloatingPeak> RelActAutoGui::getFloatingPeaks() const
{
  // We will only return peaks within defined ROIs; for ROIs sized from the peak shape, within the
  //  range last fit (the calculation extends these ROIs to cover a floating peak next to them).
  vector<pair<double,double>> rois;
  for( const RelActAutoGuiEnergyRange *roi : nonEmptyRoiRows() )
    rois.push_back( roi->displayRange() );
  
  
  vector<RelActCalcAuto::FloatingPeak> answer;
  const std::vector<WWidget *> &kids = m_free_peaks->children();
  for( WWidget *w : kids )
  {
    RelActAutoGuiFreePeak *free_peak = dynamic_cast<RelActAutoGuiFreePeak *>(w);
    assert( free_peak );
    if( !free_peak )
      continue;
    
    const float energy = free_peak->energy();
    bool in_roi = false;
    for( const auto &roi : rois )
      in_roi = (in_roi || ((energy >= roi.first) && (energy <= roi.second)));
    
    if( !in_roi )
      continue;
    
    RelActCalcAuto::FloatingPeak peak;
    peak.energy = energy;
    peak.release_fwhm = !free_peak->fwhmConstrained();
    peak.energy_origin = free_peak->applyEnergyCal()
      ? RelActCalcAuto::FloatingPeak::EnergyType::Known
      : RelActCalcAuto::FloatingPeak::EnergyType::ObservedInSpectrum;
    
    answer.push_back( peak );
  }//for( loop over RelActAutoGuiFreePeak widgets )
  
  return answer;
}//RelActCalcAuto::FloatingPeak getFloatingPeaks() const


shared_ptr<const RelActCalcAuto::RelActAutoSolution> RelActAutoGui::getCurrentSolution() const
{
  return m_solution;
}



void RelActAutoGui::updateMultiPhysicalModelUI( RelActAutoGuiRelEffOptions *changed_opts,
                                               RelActAutoGuiRelEffOptions *added_opts )
{
  // Get the number of rel eff curve options we have
  const size_t num_rel_eff_curves = m_rel_eff_opts_menu->count();
  
  // Track the number of physical models
  int num_phys_models = 0;
  
  // Loop through and count physical models
  for( int i = 0; i < num_rel_eff_curves; ++i )
  {
    RelActAutoGuiRelEffOptions *options = getRelEffCurveOptions(i);
    assert( options );
    if( options )
      num_phys_models += (options->rel_eff_eqn_form() == RelActCalc::RelEffEqnForm::FramPhysicalModel);
  }
  
  // Update each physical model curve to show/hide shared settings controls
  const bool multiple_phys_models = (num_phys_models > 1);
  for( int i = 0; i < num_rel_eff_curves; ++i )
  {
    RelActAutoGuiRelEffOptions *options = getRelEffCurveOptions(i);
    if( options )
      options->setHasMultiplePhysicalModels( multiple_phys_models );
  }

  // Let each curve know which other physical model curves could shield it
  vector<pair<const RelActAutoGuiRelEffOptions *,WString>> phys_model_curves;
  for( int i = 0; i < num_rel_eff_curves; ++i )
  {
    const RelActAutoGuiRelEffOptions *options = getRelEffCurveOptions(i);
    if( options && (options->rel_eff_eqn_form() == RelActCalc::RelEffEqnForm::FramPhysicalModel) )
    {
      const WString name = options->name().empty() ? WString::fromUTF8("Curve " + std::to_string(i)) : options->name();
      phys_model_curves.emplace_back( options, name );
    }
  }//for( int i = 0; i < num_rel_eff_curves; ++i )

  for( int i = 0; i < num_rel_eff_curves; ++i )
  {
    RelActAutoGuiRelEffOptions *options = getRelEffCurveOptions(i);
    if( !options )
      continue;

    vector<pair<const RelActAutoGuiRelEffOptions *,WString>> other_curves;
    for( const pair<const RelActAutoGuiRelEffOptions *,WString> &curve : phys_model_curves )
    {
      if( curve.first != options )
        other_curves.push_back( curve );
    }
    options->setOtherPhysModelCurves( other_curves );
  }//for( int i = 0; i < num_rel_eff_curves; ++i )

  updateShieldingCurvesLayout();
}//void updateMultiPhysicalModelUI()


vector<set<size_t>> RelActAutoGui::guiShieldingCurves() const
{
  const int num_rel_eff_curves = m_rel_eff_opts_menu->count();
  vector<const RelActAutoGuiRelEffOptions *> curves( std::max(num_rel_eff_curves, 0), nullptr );
  for( int i = 0; i < num_rel_eff_curves; ++i )
    curves[i] = getRelEffCurveOptions( i );

  vector<set<size_t>> shielded_by( curves.size() );
  for( size_t inner = 0; inner < curves.size(); ++inner )
  {
    if( !curves[inner] )
      continue;

    const set<const RelActAutoGuiRelEffOptions *> shielding_curves = curves[inner]->shieldingCurves();
    for( size_t outer = 0; outer < curves.size(); ++outer )
    {
      if( (outer != inner) && curves[outer] && shielding_curves.count( curves[outer] )
         && (curves[outer]->rel_eff_eqn_form() == RelActCalc::RelEffEqnForm::FramPhysicalModel) )
      {
        shielded_by[inner].insert( outer );
      }
    }//for( size_t outer = 0; outer < curves.size(); ++outer )
  }//for( size_t inner = 0; inner < curves.size(); ++inner )

  return shielded_by;
}//vector<set<size_t>> guiShieldingCurves() const


void RelActAutoGui::setGuiShieldingCurves( const vector<set<size_t>> &shielded_by )
{
  const int num_rel_eff_curves = m_rel_eff_opts_menu->count();
  for( int inner = 0; inner < num_rel_eff_curves; ++inner )
  {
    RelActAutoGuiRelEffOptions * const inner_curve = getRelEffCurveOptions( inner );
    assert( inner_curve );
    if( !inner_curve )
      continue;

    // `setShieldingCurves(...)` ignores curves that arent other physical model curves
    set<const RelActAutoGuiRelEffOptions *> shielding_curves;
    if( static_cast<size_t>(inner) < shielded_by.size() )
    {
      for( const size_t outer : shielded_by[inner] )
      {
        if( outer < static_cast<size_t>(num_rel_eff_curves) )
          shielding_curves.insert( getRelEffCurveOptions( static_cast<int>(outer) ) );
      }
    }//if( static_cast<size_t>(inner) < shielded_by.size() )

    inner_curve->setShieldingCurves( shielding_curves );
  }//for( int inner = 0; inner < num_rel_eff_curves; ++inner )

  updateShieldingCurvesLayout();
}//void setGuiShieldingCurves(...)


void RelActAutoGui::updateShieldingCurvesLayout()
{
  // We'll grow the curve options for all curves, if any curve shows the extra row, so switching curves wont jump around
  bool any_showing = false;
  for( int i = 0; !any_showing && (i < m_rel_eff_opts_menu->count()); ++i )
  {
    const RelActAutoGuiRelEffOptions * const options = getRelEffCurveOptions( i );
    any_showing = (options && options->isShowingShieldingCurves());
  }

  m_rel_eff_opts_stack->toggleStyleClass( "ShowingShieldingCurves", any_showing );
}//void updateShieldingCurvesLayout()


void RelActAutoGui::handleRoiDrag( double new_roi_lower_energy,
                   double new_roi_upper_energy,
                   double new_roi_px,
                   const double original_roi_lower_energy,
                   string spectrum_type,
                   const bool is_final_range )
{
  if( !is_final_range )
  {
    // While dragging, just show the ROI with its new extent.
    shared_ptr<const deque<PeakModel::PeakShrdPtr>> origpeaks = m_peak_model->peaks();
    if( !origpeaks )
      return;
    
    double min_de = 999999.9;
    std::shared_ptr<const PeakContinuum> continuum;
    for( auto p : *origpeaks )
    {
      const double de = fabs( p->continuum()->lowerEnergy() - original_roi_lower_energy );
      if( de < min_de )
      {
        min_de = de;
        continuum = p->continuum();
      }
    }//for( auto p : *origpeaks )
    
    if( !continuum || min_de > 1.0 )  //0.001 would probably be fine instead of 1.0
    {
      m_spectrum->updateRoiBeingDragged( {} );
      return;
    }//if( failed to find continuum )
    
    
    auto new_continuum = std::make_shared<PeakContinuum>( *continuum );
    
    // re-use the c++ ROI value that we arent dragging, to avoid rounding or whatever
    const bool dragginUpperEnergy = (fabs(new_roi_lower_energy - continuum->lowerEnergy())
                                      < fabs(new_roi_upper_energy - continuum->upperEnergy()));
    
    if( dragginUpperEnergy )
      new_roi_lower_energy = continuum->lowerEnergy();
    else
      new_roi_upper_energy = continuum->upperEnergy();
    
    new_continuum->setRange( new_roi_lower_energy, new_roi_upper_energy );
    
    vector< shared_ptr<const PeakDef>> new_roi_initial_peaks;
    for( auto p : *origpeaks )
    {
      if( p->continuum() == continuum )
      {
        auto newpeak = make_shared<PeakDef>(*p);
        newpeak->setContinuum( new_continuum );
        new_roi_initial_peaks.push_back( newpeak );
      }
    }//for( auto p : *origpeaks )
    
    m_spectrum->updateRoiBeingDragged( new_roi_initial_peaks );
    return;
  }//if( !is_final_range )

  // Dragging an edge sets the ROI's extent directly, so the ROI becomes a fixed range; dragging it off
  //  the chart (`new_roi_px < 0`) removes it.
  const bool remove_roi = (new_roi_px < 0.0);
  const vector<RelActAutoGuiEnergyRange *> rows = nonEmptyRoiRows();

  // Sometimes the ROI might say its original lower energy is like 603 keV, but the ROI we have
  //  might say 604.2, so we allow a little slop when matching.
  const double max_energy_diff = 2.5;

  // With a fit of the current rows, the chart shows the ROIs fit; a row split by lines is several of
  //  them, and rows whose ROIs merged share one.
  const shared_ptr<const RelActCalcAuto::RelActAutoSolution> solution = m_solution;
  if( isFitOfCurrentRois( solution ) )
  {
    const vector<RelActCalcAuto::RoiRange> &final_rois = solution->m_final_roi_ranges;
    const vector<RelActCalcAuto::RoiResolutionInfo> &final_info = solution->m_final_roi_info;

    size_t dragged = final_rois.size();
    double min_de = max_energy_diff;
    for( size_t i = 0; i < final_rois.size(); ++i )
    {
      const double de = fabs( final_rois[i].lower_energy - original_roi_lower_energy );
      if( de < min_de )
      {
        min_de = de;
        dragged = i;
      }
    }//for( loop over final ROIs )

    if( dragged < final_rois.size() )
    {
      // The rows the dragged ROI came from, and the fit ROIs those rows gave (following merges until
      //  no more rows are involved).
      set<size_t> from_rows( begin(final_info[dragged].input_roi_indices), end(final_info[dragged].input_roi_indices) );
      vector<size_t> row_rois;
      for( size_t num_rows = 0; num_rows != from_rows.size(); )
      {
        num_rows = from_rows.size();
        row_rois.clear();
        for( size_t i = 0; i < final_rois.size(); ++i )
        {
          const vector<size_t> &inputs = final_info[i].input_roi_indices;
          if( std::any_of( begin(inputs), end(inputs), [&from_rows]( size_t r ){ return from_rows.count(r) > 0; } ) )
          {
            row_rois.push_back( i );
            from_rows.insert( begin(inputs), end(inputs) );
          }
        }//for( loop over final ROIs )
      }//for( until no more rows are involved )

      const bool rows_valid = std::all_of( begin(from_rows), end(from_rows), [&rows]( size_t r ){ return r < rows.size(); } );
      assert( rows_valid );
      if( rows_valid && (from_rows.size() == 1) && (row_rois.size() == 1) )
      {
        // A row that was fit as a single ROI
        RelActAutoGuiEnergyRange * const row = rows[*begin(from_rows)];
        if( remove_roi )
        {
          handleRemoveEnergy( row );
        }else
        {
          row->setForceFullRange( true );
          row->setEnergyRange( new_roi_lower_energy, new_roi_upper_energy );
          handleEnergyRangeChange();
        }
        return;
      }//if( a row that was fit as a single ROI )

      if( rows_valid )
      {
        // Replace the rows with the ROIs fit for them, with the dragged one changed (or removed).
        vector<RelActCalcAuto::RoiRange> ranges;
        for( const size_t i : row_rois )
        {
          RelActCalcAuto::RoiRange range = final_rois[i];
          if( i == dragged )
          {
            if( remove_roi )
              continue;
            range.lower_energy = new_roi_lower_energy;
            range.upper_energy = new_roi_upper_energy;
          }
          ranges.push_back( range );
        }//for( const size_t i : row_rois )

        vector<RelActAutoGuiEnergyRange *> to_replace;
        for( const size_t r : from_rows )
          to_replace.push_back( rows[r] );

        replaceRoiRows( to_replace, ranges );
        return;
      }//if( rows_valid )
    }//if( dragged < final_rois.size() )
  }//if( isFitOfCurrentRois( solution ) )

  // Otherwise the chart shows each row over its range last fit (see `makeZeroAmplitudeRoisToChart()`).
  double min_de = max_energy_diff;
  RelActAutoGuiEnergyRange *range = nullptr;
  for( RelActAutoGuiEnergyRange *row : rows )
  {
    const double de = fabs( row->displayRange().first - original_roi_lower_energy );
    if( de < min_de )
    {
      min_de = de;
      range = row;
    }
  }//for( RelActAutoGuiEnergyRange *row : rows )

  if( !range )
  {
    cerr << "RelActAutoGui::handleRoiDrag: couldnt find ROI with lower energy " << original_roi_lower_energy
         << " keV" << endl;
    return;
  }//if( failed to find ROI )
  
  if( remove_roi )
  {
    handleRemoveEnergy( range );
    return;
  }
  
  range->setForceFullRange( true );
  range->setEnergyRange( new_roi_lower_energy, new_roi_upper_energy );
  handleEnergyRangeChange();
}//void handleRoiDrag(...)


void RelActAutoGui::handleCreateRoiDrag( const double lower_energy,
                         const double upper_energy,
                         const int num_peaks_to_force,
                         const bool is_final_range )
{
  //cout << "RelActAutoGui::handleCreateRoiDrag: lower_energy=" << lower_energy
  //<< ", upper_energy=" << upper_energy << ", num_peaks_to_force=" << num_peaks_to_force
  //<< ", is_final_range=" << is_final_range << endl;
  
  if( !m_foreground )
  {
    m_spectrum->updateRoiBeingDragged( {} );
    return;
  }
  
  const double roi_lower = std::min( lower_energy, upper_energy );
  const double roi_upper = std::max( lower_energy, upper_energy );
  
  if( is_final_range )
  {
    m_spectrum->updateRoiBeingDragged( {} );
    
    RelActAutoGuiEnergyRange *energy_range = m_energy_ranges->addNew<RelActAutoGuiEnergyRange>();
    
    energy_range->updated().connect( this, &RelActAutoGui::handleEnergyRangeChange );
    
    energy_range->remove().connect( this, [this, energy_range](){ handleRemoveEnergy( static_cast<WWidget *>(energy_range) ); } );
    energy_range->splitRangesRequested().connect( this, [this]( RelActAutoGuiEnergyRange *a1 ){
      handleConvertEnergyRangeToIndividuals( static_cast<WWidget *>(a1) );
    } );

    energy_range->setEnergyRange( roi_lower, roi_upper );
    energy_range->setForceFullRange( true );
    
    handleEnergyRangeChange();
    
    return;
  }//if( is_final_range )
  
  
  try
  {
    // Make a single peak with zero amplitude to at least give feedback (the continuum range line)
    //  to the user about where they have dragged.
    const double mean = 0.5*(roi_lower + roi_upper);
    const double sigma = 0.5*fabs( roi_upper - roi_lower );
    const double amplitude = 0.0;
    
    auto peak = make_shared<PeakDef>(mean, sigma, amplitude );
    
    peak->continuum()->setRange( roi_lower, roi_upper );
    shared_ptr<const SpecUtils::Measurement> histogram = m_spectrum->data();
    if( !histogram )
      histogram = m_foreground;
    peak->continuum()->calc_linear_continuum_eqn( histogram, mean, roi_lower, roi_upper, 3, 3 );
    
    m_spectrum->updateRoiBeingDragged( vector< shared_ptr<const PeakDef>>{peak} );
  }catch( std::exception &e )
  {
    m_spectrum->updateRoiBeingDragged( {} );
    cerr << "RelActAutoGui::handleCreateRoiDrag caught exception: " << e.what() << endl;
    return;
  }//try / catch
}//void handleCreateRoiDrag(...)


void RelActAutoGui::handleShiftDrag( const double lower_energy, const double upper_energy )
{
  const vector<WWidget *> kids = m_energy_ranges->children();
  for( WWidget *w : kids )
  {
    RelActAutoGuiEnergyRange *roi = dynamic_cast<RelActAutoGuiEnergyRange *>( w );
    assert( roi );
    if( !roi || roi->isEmpty() )
      continue;
    
    const double roi_lower = roi->lowerEnergy();
    const double roi_upper = roi->upperEnergy();
    
    // If the ranges intersect, deal with it
    if( (upper_energy >= roi_lower) && (lower_energy <= roi_upper) )
      handleRemovePartOfEnergyRange( w, lower_energy, upper_energy );
  }//for( WWidget *w : kids )
}//void handleShiftDrag( const double lower_energy, const double upper_energy )


void RelActAutoGui::handleDoubleLeftClick( const double energy, const double /* counts */,
                                          const std::string &/* ref_line_name */,
                                          const Wt::WFlags<Wt::KeyboardModifier> /* modifiers */ )
{
  try
  {
    // Check if click was in a ROI, and if so ignore it
    const vector<RelActCalcAuto::RoiRange> orig_rois = getRoiRanges();
    for( const RelActCalcAuto::RoiRange &roi : orig_rois )
    {
      if( (energy > roi.lower_energy) && (energy < roi.upper_energy) )
      {
        const WString msg = WString::tr("raag-energy-already-in-range")
                          .arg(formatNumber(energy, 1))
                          .arg(formatNumber(roi.lower_energy, 1))
                          .arg(formatNumber(roi.upper_energy, 1));
        
        passMessage( msg, WarningWidget::WarningMsgMedium );
        return;
      }
    }//for( const RelActCalcAuto::RoiRange &roi : orig_rois )
    
    // If we're here, the double-click was not in an existing ROI.
    if( !m_foreground )
      return;
    
    const double xmin = m_spectrum->xAxisMinimum();
    const double xmax = m_spectrum->xAxisMaximum();
    
    const double specWidthPx = m_spectrum->chartWidthInPixels();
    const double pixPerKeV = (xmax > xmin && xmax > 0.0 && specWidthPx > 10.0) ? std::max(0.001,(specWidthPx/(xmax - xmin))): 0.001;
    
    // We'll prefer the DRF from m_solution, to what the user has picked
    shared_ptr<const DetectorPeakResponse> det = m_solution ? m_solution->m_drf : nullptr;
    shared_ptr<const SpecMeas> meas = m_interspec->measurment(SpecUtils::SpectrumType::Foreground);
    const set<int> sample_nums = m_interspec->displayedSamples(SpecUtils::SpectrumType::Foreground);

    if( (!det || !det->hasResolutionInfo()) && meas )
      det = meas->detector();

    const shared_ptr<const deque<shared_ptr<const PeakDef>>> auto_peaks = meas ? meas->automatedSearchPeaks(sample_nums) : nullptr;

    shared_ptr<const PeakFitDetPrefs> fitPrefs = meas ? meas->peakFitDetPrefs() : nullptr;

    const auto found_peaks = searchForPeakFromUser( energy, pixPerKeV, m_foreground, {}, det, auto_peaks, fitPrefs );

    // If we didnt fit a peak, and we dont
    double lower_energy = energy - 10;
    double upper_energy = energy + 10;
    shared_ptr<const PeakDef> peak = found_peaks.first.empty() ? nullptr : found_peaks.first.front();
    if( peak )
    {
      // Found a peak
      lower_energy = peak->lowerX();
      upper_energy = peak->upperX();
    }else if( det && det->hasResolutionInfo() )
    {
      // No peak found, but we have a DRF with FWHM info
      const float fwhm = std::max( 1.0f, det->peakResolutionFWHM(energy) );
      
      // We'll make a ROI that is +-4 FWHM (arbitrary choice)
      lower_energy = energy - 4*fwhm;
      upper_energy = energy + 4*fwhm;
    }else
    {
      // If we're here, were desperate - lets pluck some values out of the air
      //  (We could check on auto-searched peaks and estimate from those, but
      //   really, at this point, its not worth the effort as things are probably
      //   low quality)
      const bool isHPGe = (PeakFitUtils::coarse_det_type( m_foreground, nullptr ) == PeakFitUtils::CoarseResolutionType::High);
      if( isHPGe )
      {
        lower_energy = energy - 5;
        upper_energy = energy + 5;
      }else
      {
        lower_energy = 0.8*energy;
        upper_energy = 1.2*energy;
      }
    }//if( peak ) / else if( det ) / else
    
    RelActCalcAuto::RoiRange new_roi;
    new_roi.lower_energy = lower_energy;
    new_roi.upper_energy = upper_energy;
    new_roi.continuum_type = PeakContinuum::OffsetType::Linear;
    new_roi.range_limits_type = RelActCalcAuto::RoiRange::RangeLimitsType::Fixed;
    
    
    // Now check if we overlap with a ROI, or perhaps we need to expand an existing ROI
    
    const vector<WWidget *> prev_roi_widgets = m_energy_ranges->children();
    
    RelActAutoGuiEnergyRange *new_roi_w = m_energy_ranges->addNew<RelActAutoGuiEnergyRange>();
    new_roi_w->updated().connect( this, &RelActAutoGui::handleEnergyRangeChange );
    new_roi_w->remove().connect( this, [this, new_roi_w](){ handleRemoveEnergy( static_cast<WWidget *>(new_roi_w) ); } );
    new_roi_w->splitRangesRequested().connect( this, [this]( RelActAutoGuiEnergyRange *a1 ){
      handleConvertEnergyRangeToIndividuals( static_cast<WWidget *>(a1) );
    } );
    new_roi_w->setFromRoiRange( new_roi );
    
    vector<RelActAutoGuiEnergyRange *> overlapping_rois;
    for( WWidget *w : prev_roi_widgets )
    {
      RelActAutoGuiEnergyRange *roi = dynamic_cast<RelActAutoGuiEnergyRange *>( w );
      assert( roi );
      if( !roi )
        continue;
      if( (new_roi.upper_energy > roi->lowerEnergy()) && (new_roi.lower_energy < roi->upperEnergy()) )
        overlapping_rois.push_back( roi );
    }
    
    bool combined_an_roi = false;
    for( RelActAutoGuiEnergyRange *roi : overlapping_rois )
    {
      WWidget *w = handleCombineRoi( roi, new_roi_w );
      RelActAutoGuiEnergyRange *combined_roi = dynamic_cast<RelActAutoGuiEnergyRange *>( w );
      
      assert( combined_roi );
      if( !combined_roi )
        break;
      
      combined_an_roi = true;
      new_roi_w = combined_roi;
    }
    
    lower_energy = new_roi_w->lowerEnergy();
    upper_energy = new_roi_w->upperEnergy();
    
    WString msg;
    if( combined_an_roi )
    {
      msg = WString::tr("raag-extended-energy-range")
            .arg(formatNumber(lower_energy, 1))
            .arg(formatNumber(upper_energy, 1));
    }else
    {
      msg = WString::tr("raag-added-new-energy-range")
            .arg(formatNumber(lower_energy, 1))
            .arg(formatNumber(upper_energy, 1));
    }//if( combined_an_roi ) / else
        
    passMessage( msg, WarningWidget::WarningMsgLow );
    
    checkIfInUserConfigOrCreateOne( false );
    m_render_flags |= RenderActions::UpdateEnergyRanges;
    m_render_flags |= RenderActions::UpdateCalculations;
    m_render_flags |= RenderActions::AddUndoRedoStep;
    scheduleRender();
  }catch( std::exception &e )
  {
    passMessage( WString::tr("raag-handle-double-click-error").arg(e.what()), WarningWidget::WarningMsgHigh );
  }//try / catch
}//void handleDoubleLeftClick( const double energy, const double counts )


void RelActAutoGui::handleRightClick( const double energy, const double counts,
                      const int page_x_px, const int page_y_px )
{
  vector<RelActAutoGuiEnergyRange *> ranges;
  const vector<WWidget *> &kids = m_energy_ranges->children();
  for( WWidget *w : kids )
  {
    RelActAutoGuiEnergyRange *roi = dynamic_cast<RelActAutoGuiEnergyRange *>( w );
    assert( roi );
    if( roi && !roi->isEmpty() )
       ranges.push_back( roi );
  }//for( WWidget *w : kids )
  
  std::sort( begin(ranges), end(ranges),
             []( const RelActAutoGuiEnergyRange *lhs, const RelActAutoGuiEnergyRange *rhs) -> bool{
    return lhs->displayRange().first < rhs->displayRange().first;
  } );
  
  
  // The range each ROI covers on the chart (for a ROI sized from the peak shape, its energies are
  //  lines - a single point, for a single line - so the range last fit, or a little around its lines).
  RelActAutoGuiEnergyRange *range = nullptr, *range_to_left = nullptr, *range_to_right = nullptr;
  for( size_t i = 0; i < ranges.size(); ++i )
  {
    RelActAutoGuiEnergyRange *roi = ranges[i];
    pair<double,double> extent = roi->displayRange();
    if( !roi->forceFullRange() && (extent.second < (extent.first + 4.0)) )
      extent = { extent.first - 2.0, extent.second + 2.0 };
  
    if( (energy >= extent.first) && (energy < extent.second) )
    {
      range = roi;
      if( i > 0 )
        range_to_left = ranges[i-1];
      if( (i + 1) < ranges.size() )
        range_to_right = ranges[i+1];
      
      break;
    }//
  }//for( RelActAutoGuiEnergyRange *roi : ranges )
  
  if( !range )
  {
    cerr << "Right-click is not in an ROI" << endl;
    return;
  }//if( failed to find continuum )
  
  
  // Wt4: own the menu via this widget (addChild) so it can't leak as an ownerless global widget,
  //  and remove it (deferred, routed through the owner) when it hides.  DeleteOnClosePopupMenu's
  //  own `markForDelete` + `delete this` cannot be used: WPopupWidget's ctor hands ownership back
  //  to nobody, and WPopupMenu::done() hides *before* emitting aboutToHide(), so the flag is set
  //  after the only setHidden(true) and the delete never fires.  Same fix as in
  //  D3SpectrumDisplayDiv::  (see its right-click "Peaks To Keep In ROI" menu).
  //  `aboutToHide()` alone does not bound this though: it is skipped whenever the menu is already
  //  hidden when an item is selected, and the mobile tap-outside dismissal is pure client-side JS
  //  with no server signal at all.  So also drop any menu left over from the previous right-click.
  if( m_roiRightClickMenu )
    removeChild( m_roiRightClickMenu.get() );

  DeleteOnClosePopupMenu *menu = addChild( std::make_unique<DeleteOnClosePopupMenu>() );
  m_roiRightClickMenu = menu;
  const string menuownerid = id();
  menu->aboutToHide().connect( menu, [menuownerid, menu](){
    WServer::instance()->post( wApp->sessionId(), [menuownerid, menu](){
      RelActAutoGui *owner = dynamic_cast<RelActAutoGui *>( wApp->domRoot() ? wApp->domRoot()->findById(menuownerid) : nullptr );
      // Identity-check before removing: the owner also drops the previous menu when it puts up a new
      //  one, so by the time this deferred task runs `menu` may already be gone and a *replacement*
      //  may sit at the same address.
      if( owner && (owner->m_roiRightClickMenu.get() == menu) )
        owner->removeChild( menu );  // still the live menu; frees it exactly once
    } );
  } );
  menu->setPositionScheme( Wt::PositionScheme::Absolute );
  
  PopupDivMenuItem *item = nullptr;

  const bool is_phone = m_interspec->isPhone();
  if( is_phone )
    item = menu->addPhoneBackItem( nullptr );
  
  item = menu->addMenuItem( WString::tr("raag-roi-options") );
  item->disable();
  item->setSelectable( false );
  menu->addSeparator();
  
  const auto roi = range->toRoiRange();
  
  PopupDivMenu *continuum_menu = menu->addPopupMenuItem( "Set Continuum Type" );
  for( auto type = PeakContinuum::OffsetType(0);
      type < PeakContinuum::External; type = PeakContinuum::OffsetType(type+1) )
  {
    WMenuItem *item = continuum_menu->addItem( WString::tr(PeakContinuum::offset_type_label_tr(type)) );
    item->triggered().connect( this, [range, type](){ range->setContinuumType( type ); } );
    if( !roi.auto_continuum && (type == roi.continuum_type) )
      item->setDisabled( true );
  }//for( loop over PeakContinuum::OffsetTypes )
  
  item = menu->addMenuItem( WString::tr("raag-remove-roi") );
  item->triggered().connect( this, [this, range](){ handleRemoveEnergy( static_cast<WWidget *>(range) ); } );

  const WString split_text = WString::tr("raag-split-roi-at").arg(formatNumber(energy, 1));
  item = menu->addMenuItem( split_text );
  item->triggered().connect( this, [this, range, energy](){ handleSplitEnergyRange( static_cast<WWidget *>(range), energy ); } );

  const bool is_fixed = (roi.range_limits_type == RelActCalcAuto::RoiRange::RangeLimitsType::Fixed);
  item = menu->addMenuItem( WString::tr( is_fixed ? "raag-dont-force-full-range" : "raager-force-full-range" ) );
  item->triggered().connect( this, [this, range](){ handleToggleForceFullRange( static_cast<WWidget *>(range) ); } );

  // TODO: we could be a little more intelligent about when offering to combine ROIs
  if( range_to_left )
  {
    item = menu->addMenuItem( WString::tr("raag-combine-roi-left") );
    item->triggered().connect( this, [this, range_to_left, range](){
      handleCombineRoi( static_cast<WWidget *>(range_to_left), static_cast<WWidget *>(range) );
    } );
  }//if( range_to_left )

  if( range_to_right )
  {
    item = menu->addMenuItem( WString::tr("raag-combine-roi-right") );
    item->triggered().connect( this, [this, range, range_to_right](){
      handleCombineRoi( static_cast<WWidget *>(range), static_cast<WWidget *>(range_to_right) );
    } );
  }//if( range_to_right )

  // TODO: Add floating peak item
  const WString free_peak_text = WString::tr("raag-add-free-peak-at").arg(formatNumber(energy, 1));
  item = menu->addMenuItem( free_peak_text );
  item->triggered().connect( this, [this, energy](){ handleAddFreePeak( energy, true, true ); } );
  
  
  if( is_phone )
  {
    menu->addStyleClass( " Wt-popupmenu Wt-outset" );
    menu->showMobile();
  }else
  {
    menu->addStyleClass( " Wt-popupmenu Wt-outset RelActAutoGuiContextMenu" );
    menu->popup( WPoint(page_x_px - 30, page_y_px - 30) );
  }
}//void handleRightClick(...)


void RelActAutoGui::setCalcOptionsGui( const RelActCalcAuto::Options &options )
{
  assert( options.rel_eff_curves.size() >= 1 );
  if( options.rel_eff_curves.empty() )
    throw runtime_error( "RelActAutoGui::setCalcOptionsGui: for dev, must have at least one rel-eff curve." );
  
  m_fit_energy_cal->setCurrentIndex( static_cast<int>(options.energy_cal_type) );

  m_fwhm_estimation_method->setCurrentIndex( static_cast<int>(options.fwhm_estimation_method) );
  const bool fixed_to_det_eff = (options.fwhm_estimation_method == RelActCalcAuto::FwhmEstimationMethod::FixedToDetectorEfficiency);
  
  m_fwhm_eqn_form->setHidden( fixed_to_det_eff );
  if( m_fwhm_eqn_form->label() )
    m_fwhm_eqn_form->label()->setHidden( fixed_to_det_eff );
  if( !fixed_to_det_eff )
  {
    // Stale configs pairing NotApplicable with a non-Fixed estimation method get the same concrete
    //  form BatchRelActAuto::load_state_from_xml_file coerces to, so GUI and headless runs of the
    //  same config XML use the same FWHM model (previously the combo silently kept its prior value).
    setFwhmFormFromCombo( (options.fwhm_form == RelActCalcAuto::FwhmForm::NotApplicable)
                            ? RelActCalcAuto::FwhmForm::Polynomial_2 : options.fwhm_form );
  }//if( !fixed_to_det_eff )
  
  // The skew: the options' own (used if there are no peak-fit prefs), then that of the prefs, if wanted
  m_lorentzian_xrays->setChecked( options.lorentzian_xrays );
  m_skew_source->setCurrentIndex( options.skew_from_peak_fit_prefs ? 0 : 1 );
  setSkewGuiFromOptions( options );
  if( options.skew_from_peak_fit_prefs )
    showInheritedSkew();
  updateSkewControlsEnabled();
  m_skew_params->setResults( {} );
  m_skew_use_fit->setHidden( true );

  // If the additional uncertainty is not one of the choices, it is added as one, so it is what will be used
  removeOtherAddUncert();
  const double br_uncert = std::max( options.additional_br_uncert, 0.0 );
  int add_uncert_index = 0;
  while( (add_uncert_index < static_cast<int>(AddUncert::NumAddUncert))
         && (fabs(add_uncert_value( AddUncert(add_uncert_index) ) - br_uncert) > 1.0E-5*br_uncert) )
    ++add_uncert_index;
  if( add_uncert_index == static_cast<int>(AddUncert::NumAddUncert) )
  {
    m_other_add_uncert = br_uncert;
    m_add_uncert->addItem( WString::fromUTF8( SpecUtils::printCompact( 100.0*br_uncert, 4 ) + "%" ) );
  }
  m_add_uncert->setCurrentIndex( add_uncert_index );

  // Auto-simplify (greedy redundant-DOF removal); the value input is only shown when enabled.
  if( m_auto_simplify )
    m_auto_simplify->setChecked( options.auto_simplify_model );
  if( m_auto_simplify_max_dchi2 )
    m_auto_simplify_max_dchi2->setValue( static_cast<float>(options.auto_simplify_max_dchi2) );
  if( m_auto_simplify_dchi2_div )
    m_auto_simplify_dchi2_div->setHidden( !options.auto_simplify_model );
  if( m_auto_profile_weak_mass_fractions )
    m_auto_profile_weak_mass_fractions->setChecked( options.auto_profile_weak_mass_fractions );
  if( m_robust_solve )
    m_robust_solve->setChecked( options.robust_solve );
  // The profile-weak option only has effect during a robust solve, so only show it then.
  if( m_auto_profile_weak_mass_fractions && m_robust_solve )
    m_auto_profile_weak_mass_fractions->setHidden( !options.robust_solve );

  // First, remove any extra Rel Eff curve GUIs
  const size_t num_rel_eff_curves = options.rel_eff_curves.size();
  while( m_rel_eff_opts_menu->count() > num_rel_eff_curves )
  {
    RelActAutoGuiRelEffOptions *opts = getRelEffCurveOptions( m_rel_eff_opts_menu->count() - 1 );
    assert( opts );
    handleDelRelEffCurve( opts );
  }
  
  // Add any new Rel Eff curve GUIs we need
  while( m_rel_eff_opts_menu->count() < num_rel_eff_curves )
  {
    handleAddRelEffCurve();
  }

  assert( m_rel_eff_opts_menu->count() == static_cast<int>(num_rel_eff_curves) );
  assert( m_rel_eff_nuclides_menu->count() == static_cast<int>(num_rel_eff_curves) );


  // Now, set the values for each Rel Eff curve
  for( size_t i = 0; i < num_rel_eff_curves; ++i )
  {
    const RelActCalcAuto::RelEffCurveInput &rel_eff = options.rel_eff_curves[i];
    RelActAutoGuiRelEffOptions *opts = getRelEffCurveOptions( static_cast<int>(i) );
    assert( opts );
    opts->setRelEffCurveInput( rel_eff );
  }

  // We'll set the "Same El. Same Age" checkbox based on whether any of the
  //  Rel Eff curves had this option enabled.
  bool nucs_of_el_same_age = false;
  for( size_t i = 0; i < num_rel_eff_curves; ++i )
    nucs_of_el_same_age |= options.rel_eff_curves[i].nucs_of_el_same_age;
  m_same_z_age->setChecked( nucs_of_el_same_age );

  
  // Update the nuclide widgets
  for( size_t curve_index = 0; curve_index < num_rel_eff_curves; ++curve_index )
  {
    // Clear the nuclides from the GUI for this Rel Eff curve
    WMenuItem *item = m_rel_eff_nuclides_menu->itemAt( static_cast<int>(curve_index) );
    assert( item );
    WContainerWidget *content = dynamic_cast<WContainerWidget *>( item->contents() );
    assert( content );
    if( content )
      content->clear();

    // Add the nuclides to the GUI for this Rel Eff curve
    const vector<RelActCalcAuto::NucInputInfo> &nuclides = options.rel_eff_curves[curve_index].nuclides;
    vector<RelActAutoGuiNuclide *> nuc_widgets( nuclides.size(), nullptr );
    for( size_t nuc_index = 0; nuc_index < nuclides.size(); ++nuc_index )
    {
      const RelActCalcAuto::NucInputInfo &nuc = nuclides[nuc_index];
      
      RelActAutoGuiNuclide *nuc_widget = content->addNew<RelActAutoGuiNuclide>( this );
      nuc_widgets[nuc_index] = nuc_widget;
      nuc_widget->updated().connect( this, &RelActAutoGui::handleNuclidesChanged );
      nuc_widget->remove().connect( this, [this, nuc_widget](){ handleRemoveNuclide( static_cast<WWidget *>(nuc_widget) ); } );
      nuc_widget->fit_age_changed().connect( this, &RelActAutoGui::handleNuclideFitAgeChanged );
      nuc_widget->age_changed().connect( this, [this]( RelActAutoGuiNuclide *a1 ){ handleNuclideAgeChanged( a1 ); } );
      nuc_widget->fromNucInputInfo( nuc );
    }//for( const size_t nuc_index = 0; nuc_index < nuclides.size(); ++nuc_index )

    // We are adding the constraints after adding all the nuclides, because otherwise some constraints wont be
    //  valid until multiple nuclides are added, but when there is only one GUI nuclide and the constraint is set,
    //  it will be discarded because it is not valid - so we have two loops.
    for( size_t nuc_index = 0; nuc_index < nuclides.size(); ++nuc_index )
    {
      const RelActCalcAuto::NucInputInfo &nuc = nuclides[nuc_index];

      RelActAutoGuiNuclide * const nuc_widget = nuc_widgets[nuc_index];
      assert( nuc_widget );

      if( nuc.min_rel_act.has_value() || nuc.max_rel_act.has_value() )
      {
        nuc_widget->addRelActRangeConstraint( nuc.min_rel_act, nuc.max_rel_act );
      }

      assert( curve_index < options.rel_eff_curves.size() );
      const RelActCalcAuto::RelEffCurveInput &rel_eff = options.rel_eff_curves[curve_index];
      for( const RelActCalcAuto::RelEffCurveInput::ActRatioConstraint &constraint : rel_eff.act_ratio_constraints )
      {
        if( constraint.constrained_source == nuc.source )
          nuc_widget->addActRatioConstraint( constraint );
      }//for( const auto &constraint : nuc.act_ratio_constraints )

      if( const SandiaDecay::Nuclide * const nuc_nuclide = RelActCalcAuto::nuclide(nuc.source) )
      {
        for( const RelActCalcAuto::RelEffCurveInput::MassFractionConstraint &constraint : rel_eff.mass_fraction_constraints )
        {
          if( constraint.nuclide == nuc_nuclide )
            nuc_widget->addMassFractionConstraint( constraint );
        }//for( const auto &constraint : nuc.mass_fraction_constraints )
      }//if( nuc_nuclide )
    }//for( size_t nuc_index = 0; nuc_index < nuclides.size(); ++nuc_index )
  }//for( loop over curve_index )

  
  copyOptionsWithoutInput( options, m_options_without_input );
  for( const RelActCalcAuto::Options::ProfileTarget &target : options.profile_targets )
  {
    const string reason = target.why_not_usable( options );
    if( !reason.empty() )
      passMessage( WString::tr("raag-profile-target-not-usable").arg( target.display_name() ).arg( reason ),
                   WarningWidget::WarningMsgHigh );
  }

  m_energy_ranges->clear();
  for( const RelActCalcAuto::RoiRange &roi : options.rois )
  {
    RelActAutoGuiEnergyRange *energy_range = m_energy_ranges->addNew<RelActAutoGuiEnergyRange>();
    
    energy_range->updated().connect( this, &RelActAutoGui::handleEnergyRangeChange );
    
    energy_range->remove().connect( this, [this, energy_range](){ handleRemoveEnergy( static_cast<WWidget *>(energy_range) ); } );
    energy_range->splitRangesRequested().connect( this, [this]( RelActAutoGuiEnergyRange *a1 ){
      handleConvertEnergyRangeToIndividuals( static_cast<WWidget *>(a1) );
    } );

    energy_range->setFromRoiRange( roi );
  }//for( const RelActCalcAuto::RoiRange &roi : rois )
  
  
  // Free Peaks
  m_free_peaks->clear();
  if( options.floating_peaks.empty() && !m_free_peaks_container->isHidden() )
    handleHideFreePeaks();
  
  if( !options.floating_peaks.empty() && m_free_peaks_container->isHidden() )
    handleShowFreePeaks();
  
  for( const RelActCalcAuto::FloatingPeak &peak : options.floating_peaks )
    handleAddFreePeak( peak.energy, !peak.release_fwhm,
                       (peak.energy_origin == RelActCalcAuto::FloatingPeak::EnergyType::Known) );
  
  handleNuclidesChanged();
  
  // Make sure all
  //  Note: this call, and the `setGuiShieldingCurves(...)` below, must remain after *all* curves have been set from
  //  `options`.  While the loop above sets each curve, a curve name change rebuilds the per-curve "shielded by"
  //  checkboxes (see `handleRelEffCurveNameChanged(...)`) using curve types that may not have been updated yet, so
  //  those intermediate checkbox lists and selections may be wrong; this is where they are made correct again.
  updateMultiPhysicalModelUI( nullptr, nullptr );

  // Now that each curve knows the other physical model curves, we can set which curves shield each curve
  vector<set<size_t>> shielded_by;
  for( const RelActCalcAuto::RelEffCurveInput &rel_eff : options.rel_eff_curves )
    shielded_by.push_back( rel_eff.shielded_by_other_phys_model_curve_shieldings );
  setGuiShieldingCurves( shielded_by );
  
  // Just to make sure if we have multie Phys Model curves, and they should all have the same
  //  external shieldings, we will enforce that, even though its probably already true.
  vector<const RelEffShieldWidget *> phys_model_ext_attens;
  if( options.same_external_shielding_for_all_rel_eff_curves )
  {
    for( int i = 0; i < num_rel_eff_curves; ++i )
    {
      RelActAutoGuiRelEffOptions *rel_eff_opts = getRelEffCurveOptions(i);
      if( rel_eff_opts && (rel_eff_opts->rel_eff_eqn_form() == RelActCalc::RelEffEqnForm::FramPhysicalModel) )
      {
        phys_model_ext_attens = rel_eff_opts->externalAttenWidgets();
        break;
      }
    }//for( int i = 0; i < num_rel_eff_curves; ++i )
  }//if( options.same_external_shielding_for_all_rel_eff_curves )
  
  
  for( int i = 0; i < num_rel_eff_curves; ++i )
  {
    RelActAutoGuiRelEffOptions *rel_eff_opts = getRelEffCurveOptions(i);
    assert( rel_eff_opts );
    if( !rel_eff_opts || (rel_eff_opts->rel_eff_eqn_form() != RelActCalc::RelEffEqnForm::FramPhysicalModel) )
      continue;
    
    rel_eff_opts->setPhysModelSameCorrFcnOnAllCurves( options.same_corr_fcn_for_all_rel_eff_curves );
    rel_eff_opts->setPhysModelSameExtShieldAllCurves( options.same_external_shielding_for_all_rel_eff_curves );
    
    if( options.same_external_shielding_for_all_rel_eff_curves )
      rel_eff_opts->update_external_atten_shield_widget( phys_model_ext_attens );
  }//for( int i = 0; i < num_rel_eff_curves; ++i )

  // options.spectrum_title
  m_render_flags |= RenderActions::UpdateNuclidesPresent;  //To trigger calling `updateDuringRenderForNuclideChange()`
  m_render_flags |= RenderActions::UpdateCalculations;
  scheduleRender();
}//void setCalcOptionsGui( const RelActCalcAuto::Options &options )


void RelActAutoGui::handleToggleForceFullRange( Wt::WWidget *w )
{
  if( !w )
    return;
  
  const std::vector<WWidget *> &kids = m_energy_ranges->children();
  const auto pos = std::find( begin(kids), end(kids), w );
  if( pos == end(kids) )
  {
    cerr << "Failed to find a RelActAutoGuiEnergyRange in m_energy_ranges!" << endl;
    assert( 0 );
    return;
  }
  
  assert( dynamic_cast<RelActAutoGuiEnergyRange *>(w) );
  
  RelActAutoGuiEnergyRange *roi = dynamic_cast<RelActAutoGuiEnergyRange *>(w);
  assert( roi );
  if( !roi )
    return;
  
  roi->setForceFullRange( !roi->forceFullRange() );
}//void handleToggleForceFullRange( Wt::WWidget *w )


Wt::WWidget *RelActAutoGui::handleCombineRoi( Wt::WWidget *left_roi, Wt::WWidget *right_roi )
{
  if( !left_roi || !right_roi || (left_roi == right_roi) )
  {
    assert( 0 );
    return nullptr;
  }
  
  const std::vector<WWidget *> &kids = m_energy_ranges->children();
  const auto left_pos = std::find( begin(kids), end(kids), left_roi );
  const auto right_pos = std::find( begin(kids), end(kids), right_roi );
  if( (left_pos == end(kids)) || (right_pos == end(kids)) )
  {
    cerr << "Failed to find left or right RelActAutoGuiEnergyRange in m_energy_ranges!" << endl;
    assert( 0 );
    return nullptr;
  }
  
  RelActAutoGuiEnergyRange *left_range = dynamic_cast<RelActAutoGuiEnergyRange *>(left_roi);
  RelActAutoGuiEnergyRange *right_range = dynamic_cast<RelActAutoGuiEnergyRange *>(right_roi);
  
  assert( left_range && right_range );
  if( !left_range || !right_range )
    return nullptr;
  
  const RelActCalcAuto::RoiRange lroi = left_range->toRoiRange();
  const RelActCalcAuto::RoiRange rroi = right_range->toRoiRange();
  
  // If either ROI is Fixed, the combined ROI is Fixed; otherwise if either is split by lines, the
  //  combined ROI is too; otherwise it is anchored on the lines of both.
  using RangeType = RelActCalcAuto::RoiRange::RangeLimitsType;
  const auto either_is = [&lroi, &rroi]( const RangeType type ) -> bool {
    return (lroi.range_limits_type == type) || (rroi.range_limits_type == type);
  };

  RelActCalcAuto::RoiRange new_roi = lroi;
  if( either_is( RangeType::Fixed ) )
    new_roi.range_limits_type = RangeType::Fixed;
  else if( either_is( RangeType::CanBeBrokenUp ) || either_is( RangeType::CanExpandForFwhm ) )
    new_roi.range_limits_type = RangeType::CanBeBrokenUp;
  else
    new_roi.range_limits_type = RangeType::LineAnchored;

  // The energies of a "Lines + peak width" ROI are its lines; when combined into a range, the range
  //  covers what the ROI was last fit over.
  const auto extent = [&new_roi]( const RelActAutoGuiEnergyRange *row,
                                  const RelActCalcAuto::RoiRange &roi ) -> pair<double,double> {
    if( (roi.range_limits_type == RangeType::LineAnchored) && (new_roi.range_limits_type != RangeType::LineAnchored) )
      return row->displayRange();
    return { roi.lower_energy, roi.upper_energy };
  };
  const pair<double,double> lextent = extent( left_range, lroi ), rextent = extent( right_range, rroi );
  new_roi.lower_energy = std::min( lextent.first, rextent.first );
  new_roi.upper_energy = std::max( lextent.second, rextent.second );

  // Each side keeps the extent settings of the ROI it came from.
  new_roi.lower_edge = (lextent.first <= rextent.first) ? lroi.lower_edge : rroi.lower_edge;
  new_roi.upper_edge = (rextent.second >= lextent.second) ? rroi.upper_edge : lroi.upper_edge;

  // The combined ROI keeps the more capable continuum, and chooses it automatically if either did.
  new_roi.continuum_type = RelActCalcAutoRoi::merged_continuum_type( lroi.continuum_type, rroi.continuum_type );
  new_roi.auto_continuum = (lroi.auto_continuum || rroi.auto_continuum);
  
  // Wt4: detach now, destroy after the current signal emit unwinds (avoids double-free and freeing
  //  an emitting signal).
  removeWidgetLater( m_energy_ranges, right_range );
  right_roi = nullptr;
  right_range = nullptr;
  
  left_range->setFromRoiRange( new_roi );
  
  checkIfInUserConfigOrCreateOne( false );
  m_render_flags |= RenderActions::UpdateEnergyRanges;
  m_render_flags |= RenderActions::UpdateCalculations;
  m_render_flags |= RenderActions::AddUndoRedoStep;
  scheduleRender();

  return left_range;
}//void handleCombineRoi( Wt::WWidget *left_roi, Wt::WWidget *right_roi );


void RelActAutoGui::serialize( RelActCalcAuto::RelActAutoGuiState &state ) const
{
  state.note = m_user_note->text().toUTF8();
  state.description = m_description;
  state.options = getCalcOptions();
  state.background_subtract = (m_background_subtract->isEnabled() && m_background_subtract->isChecked());
  state.show_ref_lines = m_hide_ref_lines_item->isEnabled();
  state.lower_display_energy = m_spectrum->xAxisMinimum();
  state.upper_display_energy = m_spectrum->xAxisMaximum();
}//void serialize( RelActCalcAuto::RelActAutoGuiState &state ) const


void RelActAutoGui::deSerialize( const RelActCalcAuto::RelActAutoGuiState &state )
{
  // Loading a state is not itself a user edit, so this function never records an undo step, and
  //  clears the flag both on entry and on exit (`setCalcOptionsGui` below re-sets it).  Callers
  //  that DO want a step either set AddUndoRedoStep after we return (e.g. handlePresetChange),
  //  or use `deSerializeWithUndo`.
#if( PERFORM_DEVELOPER_CHECKS )
  if( m_currentGuiState.state && m_render_flags.test( RenderActions::AddUndoRedoStep ) )
    log_developer_error( __func__, "AddUndoRedoStep was set entering deSerialize - the pending"
                                   " user edit it represents will not be recorded." );
#endif
  m_render_flags.clear( RenderActions::AddUndoRedoStep );

  // Cancel any in-progress calculation so its results dont overwrite the state we are about to restore.
  if( m_cancel_calc )
    m_cancel_calc->store( true );

  const WString user_note = WString::fromUTF8(state.note);
  m_user_note->setText( user_note );
  m_user_note->setToolTip( user_note );
  m_description = state.description;

  m_background_subtract->setChecked( state.background_subtract );

  m_show_ref_lines_item->setHidden( state.show_ref_lines );
  m_hide_ref_lines_item->setHidden( !state.show_ref_lines );
  m_show_ref_lines_item->setDisabled( state.show_ref_lines );
  m_hide_ref_lines_item->setDisabled( !state.show_ref_lines );

  if( state.lower_display_energy < state.upper_display_energy )
  {
    // Note: this next line only works when creating this widget and then loading its state
    //       because #updateDuringRenderForSpectrumChange checks if the widget has rendered
    //       yet, and if not, and it looks like a custom range has been set, then it wont
    //       reset the range.

    setChartEnergyRange( state.lower_display_energy, state.upper_display_energy );
  }

  m_loading_preset = true;

  setCalcOptionsGui( state.options );

  m_solution.reset();
  m_peak_model->setPeaks( vector<PeakDef>{} );

  // A cancelled fit's in-progress curve would look like a result once no longer marked in progress.
  if( hasStyleClass( "RelActAutoProvisional" ) )
    m_rel_eff_chart->setData( RelEffChart::ReCurveInfo{} );
  setProvisionalShown( false );

  m_solution_updated.emit( m_solution );
  m_calc_failed.emit();

  m_render_flags |= RenderActions::UpdateNuclidesPresent;
  m_render_flags |= RenderActions::UpdateEnergyRanges;
  m_render_flags |= RenderActions::UpdateCalculations;
  m_render_flags |= RenderActions::UpdateFreePeaks;
  m_render_flags |= RenderActions::UpdateRefGammaLines;
  if( state.lower_display_energy >= state.upper_display_energy )
    m_render_flags |= RenderActions::ChartToDefaultRange;

  scheduleRender();

  // setCalcOptionsGui above invokes user-action handlers (handleNuclidesChanged, handleAddFreePeak,
  //  handleHideFreePeaks, etc.) that each set AddUndoRedoStep on m_render_flags. Loading a state
  //  is not itself a user edit, so we clear that side-effect here: the next render must not capture
  //  an undo step from this load. Callers that DO want an undo step (e.g. handlePresetChange) set
  //  AddUndoRedoStep again after deSerialize returns.
  m_render_flags.clear( RenderActions::AddUndoRedoStep );
}//void deSerialize( const RelActCalcAuto::RelActAutoGuiState &state )


void RelActAutoGui::deSerializeWithUndo( const RelActCalcAuto::RelActAutoGuiState &state,
                                         const std::string &undo_description )
{
  GuiUndoState prev;
  try
  {
    prev = currentUndoState();
  }catch( std::exception &e )
  {
    // The load must still happen; the user just wont be able to undo past it.
    cerr << "RelActAutoGui::deSerializeWithUndo: failed to capture previous state: "
         << e.what() << endl;
  }

  deSerialize( state );

  // A load the user initiated (an LLM tool call, a config file, ...).
  m_state_needs_saving = true;

  if( !prev.state )
    return;

  GuiUndoState next = prev;   //keeps the preset selection, which `deSerialize` does not change
  next.state = make_shared<RelActCalcAuto::RelActAutoGuiState>( state );

  addUndoRedoStep( prev, next, undo_description );

  // `deSerialize` scheduled a render, which will re-baseline `m_currentGuiState`.
}//void RelActAutoGui::deSerializeWithUndo( const RelActAutoGuiState &, const std::string & )


rapidxml::xml_node<char> *RelActAutoGui::serialize( rapidxml::xml_node<char> *parent_node ) const
{
  RelActCalcAuto::RelActAutoGuiState state;
  serialize( state );  // Use new struct-based method

  return state.serialize( parent_node );
}//rapidxml::xml_node<char> *RelActAutoGui::serialize( rapidxml::xml_node<char> *parent )


void RelActAutoGui::deSerialize( const rapidxml::xml_node<char> *base_node )
{
  RelActCalcAuto::RelActAutoGuiState state;
  state.deSerialize( base_node );

  deSerialize( state );  // Use new struct-based method
}//void deSerialize( const rapidxml::xml_node<char> *base_node )


std::unique_ptr<rapidxml::xml_document<char>> RelActAutoGui::guiStateToXml() const
{
  std::unique_ptr<rapidxml::xml_document<char>> doc( new rapidxml::xml_document<char>() );

  RelActCalcAuto::RelActAutoGuiState state;
  serialize( state );  // Use new struct-based method
  state.serialize( doc.get() );  // Serialize struct to XML

  return doc;
}//std::unique_ptr<rapidxml::xml_document<char>> guiStateToXml() const


void RelActAutoGui::setGuiStateFromXml( const rapidxml::xml_document<char> *doc,
                                        const std::string &undo_description )
{
  if( !doc )
    throw runtime_error( "RelActAutoGui::setGuiStateFromXml: nullptr passed in." );

  const rapidxml::xml_node<char> *base_node = doc->first_node( "RelActCalcAuto" );
  if( !base_node )
    throw runtime_error( "RelActAutoGui::setGuiStateFromXml: couldnt find <RelActCalcAuto> node." );

  RelActCalcAuto::RelActAutoGuiState state;
  state.deSerialize( base_node );

  if( undo_description.empty() )
    deSerialize( state );
  else
    deSerializeWithUndo( state, undo_description );
}//void setGuiStateFromXml( const rapidxml::xml_node<char> *node );


void RelActAutoGui::handlePresetChange()
{
  // Right now this function just handles setting GUI to default values, but eventually it will
  //  check if the user is in a modified parameter set, and if so save it to memory, so it can go
  //  back to it later
  //
  // Note: the preset selector is restored by undo/redo via `RelActAutoGui::GuiUndoState`, which
  //  carries the combo contents and selected index alongside the analysis state.  It is kept out
  //  of `RelActAutoGuiState` because that struct is persisted into the `SpecMeas` and read by
  //  headless code, where a GUI widget index has no meaning.

  const int index = m_presets->currentIndex();
  if( index == m_current_preset_index )
    return;
  
  m_render_flags |= RenderActions::UpdateNuclidesPresent;
  m_render_flags |= RenderActions::UpdateEnergyRanges;
  m_render_flags |= RenderActions::UpdateCalculations;
  m_render_flags |= RenderActions::ChartToDefaultRange;
  // AddUndoRedoStep is set at each exit, AFTER any setGuiStateFromXml call, so that the deSerialize
  //  invariant (no AddUndoRedoStep on entry when m_currentGuiState is non-null) holds.
  scheduleRender();

  if( m_current_preset_index >= static_cast<int>(m_preset_paths.size()) )
    m_previous_presets[m_current_preset_index] = guiStateToXml();

  m_current_preset_index = index;

  m_energy_ranges->clear();

  while( m_rel_eff_opts_menu->count() > 1 )
  {
    RelActAutoGuiRelEffOptions *opts = getRelEffCurveOptions( m_rel_eff_opts_menu->count() - 1 );
    assert( opts );
    handleDelRelEffCurve( opts );
  }

  assert( m_rel_eff_opts_menu->count() == 1 );
  assert( m_rel_eff_nuclides_menu->count() == 1 );
  for( int i = 0; i < m_rel_eff_nuclides_menu->count(); ++i )
  {
    WMenuItem *item = m_rel_eff_nuclides_menu->itemAt( i );
    assert( item );
    WContainerWidget *content = dynamic_cast<WContainerWidget *>( item->contents() );
    assert( content );
    if( content )
      content->clear();
  }

  // What was loaded, but isnt shown, shouldnt stay for the new configuration
  m_description.clear();
  m_options_without_input = RelActCalcAuto::Options{};
  getRelEffCurveOptions( 0 )->setCascadeSumming( {} );

  if( index <= 0 )
  {
    // Clear everything out!
    m_render_flags |= RenderActions::AddUndoRedoStep;
    return;
  }

  if( index >= m_preset_paths.size() )
  {
    // TODO: let users download config, or clone them

    const auto iter = m_previous_presets.find(index);
    if( iter == std::end(m_previous_presets) )
    {
      passMessage( WString::tr("raag-expected-state-info").arg(m_presets->currentText()), WarningWidget::WarningMsgHigh );

      m_render_flags |= RenderActions::AddUndoRedoStep;
      return;
    }//if( iter == std::end(m_previous_presets) )

    if( !iter->second )
    {
      passMessage( WString::tr("raag-state-info-not-saved").arg(m_presets->currentText()), WarningWidget::WarningMsgHigh );

      m_render_flags |= RenderActions::AddUndoRedoStep;
      return;
    }//if( !iter->second )

    try
    {
      setGuiStateFromXml( iter->second.get() );
    }catch( std::exception &e )
    {
      passMessage( WString::tr("raag-error-deserializing").arg(e.what()),
                  WarningWidget::WarningMsgHigh );
    }

    m_render_flags |= RenderActions::AddUndoRedoStep;
    return;
  }//if( index >= m_preset_paths.size() )

  assert( index < m_preset_paths.size() && (index > 0) );
  if( index >= m_preset_paths.size() || (index <= 0) )
    throw runtime_error( "RelActAutoGui::handlePresetChange: invalid selection index " );

  unique_ptr<rapidxml::file<char>> input_file; // define file out here to keep in scope for catch

  try
  {
    const string xml_path = m_preset_paths[index];
    input_file.reset( new rapidxml::file<char>( xml_path.c_str() ) );
    rapidxml::xml_document<char> doc;
    doc.parse<rapidxml::parse_trim_whitespace>( input_file->data() );

    setGuiStateFromXml( &doc );
  }catch( rapidxml::parse_error &e )
  {
    string msg = "Error parsing preset XML: " + string(e.what());
    const char * const position = e.where<char>();
    if( position && *position )
    {
      const char *end_pos = position;
      for( size_t i = 0; (*end_pos) && (i < 80); ++i )
        end_pos += 1;
      msg += "<br />&nbsp;&nbsp;At: " + std::string(position, end_pos);
    }//if( position )

    passMessage( msg, WarningWidget::WarningMsgHigh );
  }catch( std::exception &e )
  {
    passMessage( WString::tr("raag-error-loading-preset").arg(e.what()), WarningWidget::WarningMsgHigh );
  }//try / cat to read the XML

  m_render_flags |= RenderActions::AddUndoRedoStep;
}//void RelActAutoGui::handlePresetChange()


void RelActAutoGui::handleRelEffEqnTypeChanged( RelActAutoGuiRelEffOptions *rel_eff_curve_gui )
{
  //for( int i = 0; i < m_rel_eff_opts_stack->count(); ++i )
 // {
 //   RelActAutoGuiRelEffOptions *opts = getRelEffCurveOptions( i );
 //   assert( opts );
 //   opts->showAndHideOptionsForEqnType();
 // }
  
  // Update the UI based on the number of physical model curves
  updateMultiPhysicalModelUI( rel_eff_curve_gui, nullptr );
  
  if( rel_eff_curve_gui->rel_eff_eqn_form() == RelActCalc::RelEffEqnForm::FramPhysicalModel )
  {
    vector<const RelEffShieldWidget *> ext_shields;
    bool same_corr_fcn = false, same_ext_shield = false;
    RelActCalcAuto::RelEffCurveInput::PhysModelCorrInput shared_corr; // adopted from a sibling phys-model curve

    const int num_rel_eff_curves = m_rel_eff_opts_menu->count();
    for( int i = 0; i < num_rel_eff_curves; ++i )
    {
      RelActAutoGuiRelEffOptions *options = getRelEffCurveOptions(i);
      assert( options );
      if( options && (options != rel_eff_curve_gui) && (options->rel_eff_eqn_form() == RelActCalc::RelEffEqnForm::FramPhysicalModel) )
      {
        same_corr_fcn = options->physModelSameCorrFcnOnAllCurves();
        same_ext_shield = options->physModelSameExtShieldAllCurves();
        if( same_corr_fcn )
          shared_corr = options->phys_model_corr();
        if( same_ext_shield )
          ext_shields = options->externalAttenWidgets();
        break; //
      }
    }//for( int i = 0; i < num_rel_eff_curves; ++i )

    rel_eff_curve_gui->setPhysModelSameCorrFcnOnAllCurves( same_corr_fcn );
    rel_eff_curve_gui->setPhysModelSameExtShieldAllCurves( same_ext_shield );

    if( same_corr_fcn )
      rel_eff_curve_gui->setPhysModelCorr( shared_corr );
    if( same_ext_shield )
      rel_eff_curve_gui->update_external_atten_shield_widget( ext_shields );
  }//if( rel_eff_curve_gui->rel_eff_eqn_form() == RelActCalc::RelEffEqnForm::FramPhysicalModel )
  
  checkIfInUserConfigOrCreateOne( false );
  m_render_flags |= RenderActions::UpdateCalculations;
  m_render_flags |= RenderActions::AddUndoRedoStep;
  scheduleRender();
}//void handleRelEffEqnTypeChanged();


void RelActAutoGui::handleSameCorrFcnOnAllCurvesChanged( RelActAutoGuiRelEffOptions *rel_eff_curve_gui )
{
  assert( rel_eff_curve_gui );
  if( !rel_eff_curve_gui )
    return;
  
  // Show/hide physical model elements
  updateMultiPhysicalModelUI( rel_eff_curve_gui, nullptr );
  
  const bool same_corr_fcn = rel_eff_curve_gui->physModelSameCorrFcnOnAllCurves();
  const RelActCalcAuto::RelEffCurveInput::PhysModelCorrInput shared_corr = rel_eff_curve_gui->phys_model_corr();

  const int num_rel_eff_curves = m_rel_eff_opts_menu->count();

  for( int i = 0; i < num_rel_eff_curves; ++i )
  {
    RelActAutoGuiRelEffOptions *options = getRelEffCurveOptions(i);
    assert( options );
    if( !options )
      continue;

    options->setPhysModelSameCorrFcnOnAllCurves( same_corr_fcn );
    if( same_corr_fcn )
      options->setPhysModelCorr( shared_corr );
  }//for( int i = 0; i < num_rel_eff_curves; ++i )
  
  checkIfInUserConfigOrCreateOne( false );
  m_render_flags |= RenderActions::UpdateCalculations;
  m_render_flags |= RenderActions::AddUndoRedoStep;
  scheduleRender();
}//void handleSameCorrFcnOnAllCurvesChanged( RelActAutoGuiRelEffOptions *rel_eff_curve_gui )


void RelActAutoGui::handleSameExtShieldingOnAllCurvesChanged( RelActAutoGuiRelEffOptions *rel_eff_curve_gui )
{
  assert( rel_eff_curve_gui );
  if( !rel_eff_curve_gui )
    return;
  
  updateMultiPhysicalModelUI( rel_eff_curve_gui, nullptr );
  
  const bool same_shield = rel_eff_curve_gui->physModelSameExtShieldAllCurves();
  const int num_rel_eff_curves = m_rel_eff_opts_menu->count();
  
  for( int i = 0; i < num_rel_eff_curves; ++i )
  {
    RelActAutoGuiRelEffOptions *options = getRelEffCurveOptions(i);
    assert( options );

    if( options && same_shield )
      options->setPhysModelShieldedByOtherCurves( false );

    if( !options || (options == rel_eff_curve_gui) )
      continue;
    
    options->setPhysModelSameExtShieldAllCurves( same_shield );
    if( same_shield && (options->rel_eff_eqn_form() == RelActCalc::RelEffEqnForm::FramPhysicalModel) )
    {
      const vector<const RelEffShieldWidget *> ext_atten_widgets = rel_eff_curve_gui->externalAttenWidgets();
      options->update_external_atten_shield_widget( ext_atten_widgets );
    }
  }//for( int i = 0; i < num_rel_eff_curves; ++i )

  updateShieldingCurvesLayout();
  
  checkIfInUserConfigOrCreateOne( false );
  m_render_flags |= RenderActions::UpdateCalculations;
  m_render_flags |= RenderActions::AddUndoRedoStep;
  scheduleRender();
}//void handleSameExtShieldingOnAllCurvesChanged( RelActAutoGuiRelEffOptions *rel_eff_curve_gui )


void RelActAutoGui::handleShieldedByOtherCurvesChanged( RelActAutoGuiRelEffOptions *rel_eff_curve_gui )
{
  assert( rel_eff_curve_gui );
  if( !rel_eff_curve_gui )
    return;

  const bool shielded_by_others = rel_eff_curve_gui->physModelShieldedByOtherCurves();
  if( shielded_by_others )
  {
    const int num_rel_eff_curves = m_rel_eff_opts_menu->count();
    int curve_index = -1;
    for( int index = 0; index < num_rel_eff_curves; ++index )
    {
      RelActAutoGuiRelEffOptions *this_curve = getRelEffCurveOptions( index );
      assert( this_curve );
      if( this_curve )
        this_curve->setPhysModelSameExtShieldAllCurves( false );
      if( this_curve == rel_eff_curve_gui )
        curve_index = index;
    }

    assert( curve_index >= 0 );
    if( curve_index >= 0 )
    {
      // Any previous (hidden) selection of shielding curves is replaced by the default selection: all other physical
      //  model curves not already behind this curve.  If there are none of these (e.g., there are two curves, and the
      //  other curve is shielded by this one), then this latest choice wins, and the reverse shielding is removed.
      vector<set<size_t>> shielded_by = guiShieldingCurves();
      shielded_by[curve_index].clear();

      vector<size_t> other_curves, unshielded_curves;
      for( int index = 0; index < num_rel_eff_curves; ++index )
      {
        const RelActAutoGuiRelEffOptions *this_curve = getRelEffCurveOptions( index );
        if( (index == curve_index) || !this_curve
           || (this_curve->rel_eff_eqn_form() != RelActCalc::RelEffEqnForm::FramPhysicalModel) )
        {
          continue;
        }

        other_curves.push_back( index );
        if( !outer_curves_of( shielded_by, index ).count( curve_index ) )
          unshielded_curves.push_back( index );
      }//for( int index = 0; index < num_rel_eff_curves; ++index )

      for( const size_t outer_index : (unshielded_curves.empty() ? other_curves : unshielded_curves) )
        add_shielding_curve( shielded_by, curve_index, outer_index );

      setGuiShieldingCurves( shielded_by );
    }//if( curve_index >= 0 )
  }//if( shielded_by_others )

  updateShieldingCurvesLayout();

  checkIfInUserConfigOrCreateOne( false );
  m_render_flags |= RenderActions::UpdateCalculations;
  m_render_flags |= RenderActions::AddUndoRedoStep;
  scheduleRender();
}//void handleShieldedByOtherCurvesChanged( RelActAutoGuiRelEffOptions *rel_eff_curve_gui )


void RelActAutoGui::handleShieldingCurveToggled( RelActAutoGuiRelEffOptions *rel_eff_curve_gui,
                                                 const RelActAutoGuiRelEffOptions *shielding_curve,
                                                 const bool is_shielding )
{
  assert( rel_eff_curve_gui && shielding_curve );
  if( !rel_eff_curve_gui || !shielding_curve )
    return;

  int curve_index = -1, shielding_index = -1;
  for( int index = 0; index < m_rel_eff_opts_menu->count(); ++index )
  {
    const RelActAutoGuiRelEffOptions *this_curve = getRelEffCurveOptions( index );
    if( this_curve == rel_eff_curve_gui )
      curve_index = index;
    if( this_curve == shielding_curve )
      shielding_index = index;
  }

  assert( (curve_index >= 0) && (shielding_index >= 0) );
  if( (curve_index < 0) || (shielding_index < 0) )
    return;

  // When a shielding curve is removed, we wont remove any of the layers implied by it, so the user can choose to keep
  //  them; but when one is added, we will add the layers implied by it, and break any cycle it would cause.
  vector<set<size_t>> shielded_by = guiShieldingCurves();
  if( is_shielding )
    add_shielding_curve( shielded_by, curve_index, shielding_index );

  // Will also uncheck "Shielded by other curves", if no shielding curves are left
  setGuiShieldingCurves( shielded_by );

  checkIfInUserConfigOrCreateOne( false );
  m_render_flags |= RenderActions::UpdateCalculations;
  m_render_flags |= RenderActions::AddUndoRedoStep;
  scheduleRender();
}//void handleShieldingCurveToggled(...)


void RelActAutoGui::handleRelEffEqnOrderChanged()
{
  checkIfInUserConfigOrCreateOne( false );
  m_render_flags |= RenderActions::UpdateCalculations;
  m_render_flags |= RenderActions::AddUndoRedoStep;
  scheduleRender();
}//void handleRelEffEqnOrderChanged();


void RelActAutoGui::handleFwhmFormChanged()
{
  checkIfInUserConfigOrCreateOne( false );
  m_render_flags |= RenderActions::UpdateCalculations;
  m_render_flags |= RenderActions::AddUndoRedoStep;
  scheduleRender();
}//void handleFwhmFormChanged()


RelActCalcAuto::FwhmForm RelActAutoGui::getFwhmFormFromCombo() const
{
  if( !m_fwhm_eqn_form )
  {
    cerr << "RelActAutoGui::getFwhmFormFromCombo(): m_fwhm_eqn_form is null" << endl;
    throw std::logic_error( "m_fwhm_eqn_form is null" );
  }
    
  const int current_index = m_fwhm_eqn_form->currentIndex();
  if( current_index < 0 )
  {
    cerr << "RelActAutoGui::getFwhmFormFromCombo(): current_index is negative (" << current_index << ")" << endl;
    throw std::logic_error( "m_fwhm_eqn_form has invalid current index" );
  }
    
  const WAbstractItemModel *model = m_fwhm_eqn_form->model().get();
  const WModelIndex model_index = model->index( current_index, 0 );
  const Wt::cpp17::any data = model->data( model_index, Wt::ItemDataRole::User );
  
  try
  {
    return Wt::cpp17::any_cast<RelActCalcAuto::FwhmForm>( data );
  }catch( const std::bad_any_cast &e )
  {
    cerr << "RelActAutoGui::getFwhmFormFromCombo(): Failed to cast model data to FwhmForm at index " 
         << current_index << ": " << e.what() << endl;
    throw std::logic_error( "Failed to get FwhmForm from combo box model data" );
  }
}//RelActCalcAuto::FwhmForm getFwhmFormFromCombo()


void RelActAutoGui::setFwhmFormFromCombo( const RelActCalcAuto::FwhmForm form )
{
  if( !m_fwhm_eqn_form )
  {
    cerr << "RelActAutoGui::setFwhmFormFromCombo(): m_fwhm_eqn_form is null" << endl;
    throw std::logic_error( "m_fwhm_eqn_form is null" );
  }
    
  const WAbstractItemModel *model = m_fwhm_eqn_form->model().get();
  const int num_rows = model->rowCount();
  
  for( int i = 0; i < num_rows; ++i )
  {
    const WModelIndex model_index = model->index( i, 0 );
    const Wt::cpp17::any data = model->data( model_index, Wt::ItemDataRole::User );
    
    try
    {
      const RelActCalcAuto::FwhmForm stored_form = Wt::cpp17::any_cast<RelActCalcAuto::FwhmForm>( data );
      if( stored_form == form )
      {
        m_fwhm_eqn_form->setCurrentIndex( i );
        return;
      }
    }catch( const std::bad_any_cast &e )
    {
      cerr << "RelActAutoGui::setFwhmFormFromCombo(): Failed to cast model data at index " 
           << i << ": " << e.what() << endl;
      continue;
    }
  }
  
  cerr << "RelActAutoGui::setFwhmFormFromCombo(): Could not find FwhmForm " 
       << static_cast<int>(form) << " in combo box model data" << endl;
  throw std::logic_error( "Could not find specified FwhmForm in combo box model data" );
}//void setFwhmFormFromCombo()


void RelActAutoGui::handleFwhmEstimationMethodChanged()
{
  const RelActCalcAuto::FwhmEstimationMethod index 
           = static_cast<RelActCalcAuto::FwhmEstimationMethod>( m_fwhm_estimation_method->currentIndex() );
  
  const bool fixed_to_det_eff = (index == RelActCalcAuto::FwhmEstimationMethod::FixedToDetectorEfficiency);
  if( m_fwhm_eqn_form->label() )
    m_fwhm_eqn_form->label()->setHidden( fixed_to_det_eff );
  m_fwhm_eqn_form->setHidden( fixed_to_det_eff );
  
  checkIfInUserConfigOrCreateOne( false );
  m_render_flags |= RenderActions::UpdateCalculations;
  m_render_flags |= RenderActions::AddUndoRedoStep;
  scheduleRender();
}//void handleFwhmEstimationMethodChanged()


void RelActAutoGui::handleFitEnergyCalChanged()
{
  checkIfInUserConfigOrCreateOne( false );
  m_render_flags |= RenderActions::UpdateFitEnergyCal;
  m_render_flags |= RenderActions::UpdateCalculations;
  m_render_flags |= RenderActions::AddUndoRedoStep;
  scheduleRender();
}//void handleFitEnergyCalChanged();


void RelActAutoGui::handleUserNoteChanged()
{
  checkIfInUserConfigOrCreateOne( false );
  m_render_flags |= RenderActions::AddUndoRedoStep;
  scheduleRender();
}


void RelActAutoGui::handleBackgroundSubtractChanged()
{
  const bool canShowBackground = (m_background && !m_background_subtract->isChecked());
  m_show_background->setDisabled( !canShowBackground );
  m_hide_background->setDisabled( !canShowBackground );

  checkIfInUserConfigOrCreateOne( false );
  m_render_flags |= RenderActions::UpdateCalculations;
  m_render_flags |= RenderActions::UpdateShowHideBack;
  m_render_flags |= RenderActions::AddUndoRedoStep;
  scheduleRender();
}


void RelActAutoGui::handleSameAgeChanged()
{
  DoWorkOnDestruct do_work( [&](){
    checkIfInUserConfigOrCreateOne( false );
    m_render_flags |= RenderActions::UpdateCalculations;
    m_render_flags |= RenderActions::AddUndoRedoStep;
    scheduleRender();
  } );


  if( !m_same_z_age_enabled || !m_same_z_age->isChecked() )
    return;

  // Go through and set the the ages of all nuclides of each element to the same value.
  //  We will just use the age of the first nuclide of each element.
  std::map<short int, WString> z_to_age;
  std::map<short int, bool> z_to_fit_age;
  vector<pair<const SandiaDecay::Nuclide *, RelActAutoGuiNuclide *>> srcs_with_nuclides;
  for( int rel_eff_index = 0; rel_eff_index < m_rel_eff_nuclides_menu->count(); ++rel_eff_index )
  {
    const vector<RelActAutoGuiNuclide *> nuc_displays = getNuclideDisplays( rel_eff_index );
    for( RelActAutoGuiNuclide *src_widget : nuc_displays )
    {
      assert( src_widget );
      if( !src_widget )
        continue;

      const RelActCalcAuto::SrcVariant src_info = src_widget->nuclide();
      const SandiaDecay::Nuclide * const nuclide = RelActCalcAuto::nuclide(src_info);
      if( !nuclide )
        continue;

      srcs_with_nuclides.push_back( std::make_pair( nuclide, src_widget ) );

      const short int atomicNumber = nuclide->atomicNumber;
    
      const WString orig_age_str = src_widget->ageStr();

      if( !z_to_fit_age.count(atomicNumber) )
        z_to_fit_age[atomicNumber] = false;
      z_to_fit_age[atomicNumber] |= src_widget->fitAge();
    
      if( !z_to_age.count(atomicNumber) )
      {
        // We are on first nuclide of this element, so we dont need to update its age.
        z_to_age[atomicNumber] = orig_age_str;
      }else
      {
        const WString &age_str = z_to_age[atomicNumber];
        if( orig_age_str != age_str )
          src_widget->setAge( age_str );
      }
    }//for( RelActAutoGuiNuclide *src_widget : nuc_displays )
  }//for( int rel_eff_index = 0; rel_eff_index < m_rel_eff_nuclides_menu->count(); ++rel_eff_index )

  // If any nuclides age is being fit, then all nuclides of that element should be fit. 
  for( const pair<const SandiaDecay::Nuclide *, RelActAutoGuiNuclide *> &nuc_pair : srcs_with_nuclides )
  {
    const SandiaDecay::Nuclide * const nuclide = nuc_pair.first;
    RelActAutoGuiNuclide * const nuc_widget = nuc_pair.second;
    const short int atomicNumber = nuclide->atomicNumber;
    assert( z_to_fit_age.count(atomicNumber) );
    if( !z_to_fit_age.count(atomicNumber) )
      continue;

    const bool fit_age = z_to_fit_age[atomicNumber];
    if( fit_age )
      nuc_widget->setFitAge( fit_age );
  }//for( loop over srcs_with_nuclides )
}//void RelActAutoGui::handleSameAgeChanged()


void RelActAutoGui::handlePuByCorrelationChanged()
{
  checkIfInUserConfigOrCreateOne( false );
  m_render_flags |= RenderActions::UpdateCalculations;
  m_render_flags |= RenderActions::AddUndoRedoStep;
  scheduleRender();
}

namespace
{
  /** The peak-fit prefs of the foreground, and those of its detector (either may be null). */
  pair<shared_ptr<const PeakFitDetPrefs>,shared_ptr<const PeakFitDetPrefs>> foreground_peak_fit_prefs( InterSpec *viewer )
  {
    const shared_ptr<const SpecMeas> meas = viewer ? viewer->measurment( SpecUtils::SpectrumType::Foreground ) : nullptr;
    const shared_ptr<const DetectorPeakResponse> drf = meas ? meas->detector() : nullptr;
    return { meas ? meas->peakFitDetPrefs() : nullptr, drf ? drf->peakFitDetPrefs() : nullptr };
  }
}//namespace


void RelActAutoGui::handleSkewTypeChanged()
{
  // Start the new skew type from what the peak-fit prefs (or the detector) give for it, if anything.
  const auto [prefs, drf_prefs] = foreground_peak_fit_prefs( m_interspec );
  RelActCalcAuto::Options skew_opts;
  skew_opts.set_skew_from_prefs( currentSkewType(), prefs.get(), drf_prefs.get() );
  setSkewGuiFromOptions( skew_opts );

  checkIfInUserConfigOrCreateOne( false );
  m_render_flags |= RenderActions::UpdateCalculations;
  m_render_flags |= RenderActions::AddUndoRedoStep;
  scheduleRender();
}//void handleSkewTypeChanged()


void RelActAutoGui::handleSkewSourceChanged()
{
  // Switching to custom keeps the skew shown, for the user to then change.
  if( skewFromPeakFitPrefs() )
    showInheritedSkew();
  updateSkewControlsEnabled();
  updateSkewFitResults();

  checkIfInUserConfigOrCreateOne( false );
  m_render_flags |= RenderActions::UpdateCalculations;
  m_render_flags |= RenderActions::AddUndoRedoStep;
  scheduleRender();
}//void handleSkewSourceChanged()


void RelActAutoGui::handleSkewParamsChanged()
{
  checkIfInUserConfigOrCreateOne( false );
  m_render_flags |= RenderActions::UpdateCalculations;
  m_render_flags |= RenderActions::AddUndoRedoStep;
  scheduleRender();
}//void handleSkewParamsChanged()


void RelActAutoGui::handleUseFitSkewValues()
{
  const vector<RelActCalcAuto::RelActAutoSolution::SkewParResult> results
                                     = m_solution ? m_solution->skew_parameters() : vector<RelActCalcAuto::RelActAutoSolution::SkewParResult>{};
  if( results.empty() || (m_solution->m_options.skew_type != currentSkewType()) )
    return;

  m_skew_source->setCurrentIndex( 1 );
  for( size_t i = 0; i < results.size(); ++i )
    m_skew_params->setValue( i, results[i].lower, results[i].upper );
  updateSkewControlsEnabled();
  updateSkewFitResults();

  checkIfInUserConfigOrCreateOne( false );
  m_render_flags |= RenderActions::UpdateCalculations;
  m_render_flags |= RenderActions::AddUndoRedoStep;
  scheduleRender();
}//void handleUseFitSkewValues()


bool RelActAutoGui::skewFromPeakFitPrefs() const
{
  return (m_skew_source->currentIndex() == 0);
}


void RelActAutoGui::showInheritedSkew()
{
  const auto [prefs, drf_prefs] = foreground_peak_fit_prefs( m_interspec );
  if( !prefs )
    return;  // `RelActCalcAuto::solve` will use the options' own skew

  RelActCalcAuto::Options skew_opts;
  skew_opts.skew_from_peak_fit_prefs = true;
  skew_opts.apply_peak_fit_prefs( prefs.get(), drf_prefs.get() );
  setSkewGuiFromOptions( skew_opts );

  // ROI-independent prefs give only the skew type
  m_skew_note->setHidden( (skew_opts.skew_type == PeakDef::SkewType::NoSkew) || !prefs->m_roi_independent_skew );
}//void showInheritedSkew()


void RelActAutoGui::setSkewGuiFromOptions( const RelActCalcAuto::Options &options )
{
  // The type list is limited for Lorentzian x-rays, but not if the prefs give an incompatible skew.
  const bool lorentzian_types = m_lorentzian_xrays->isChecked()
                    && RelActCalcAuto::Options::lorentzian_xrays_compatible( options.skew_type );
  populateSkewTypeComboBox( lorentzian_types );
  setCurrentSkewType( options.skew_type );

  // A parameter is fit if it is given a starting value; without a value, its default is used.
  m_skew_params->setSkewType( options.skew_type );
  const size_t num_skew = PeakDef::num_skew_parameters( options.skew_type );
  for( size_t i = 0; i < num_skew; ++i )
  {
    if( options.fixed_lower_skew[i].has_value() )
    {
      m_skew_params->setValue( i, options.fixed_lower_skew[i], options.fixed_upper_skew[i] );
      m_skew_params->setFit( i, false );
    }else if( options.start_lower_skew[i].has_value() )
    {
      m_skew_params->setValue( i, options.start_lower_skew[i], options.start_upper_skew[i] );
      m_skew_params->setFit( i, true );
    }
  }//for( size_t i = 0; i < num_skew; ++i )

  m_skew_note->setHidden( true );
}//void setSkewGuiFromOptions( const RelActCalcAuto::Options &options )


void RelActAutoGui::updateSkewControlsEnabled()
{
  const bool custom = !skewFromPeakFitPrefs();
  m_skew_type->setEnabled( custom );
  m_skew_params->setEditable( custom );

  // Lorentzian x-rays can't be used with a skew from the prefs that is incompatible with them.
  m_lorentzian_xrays->setEnabled( custom
                     || RelActCalcAuto::Options::lorentzian_xrays_compatible( currentSkewType() ) );
}//void updateSkewControlsEnabled()


void RelActAutoGui::updateSkewFitResults()
{
  const bool have_results = m_solution
                            && RelActCalcAuto::RelActAutoSolution::is_usable_status( m_solution->m_status )
                            && (m_solution->m_options.skew_type == currentSkewType());
  const vector<RelActCalcAuto::RelActAutoSolution::SkewParResult> results
               = have_results ? m_solution->skew_parameters() : vector<RelActCalcAuto::RelActAutoSolution::SkewParResult>{};

  // Values of parameters auto-simplify held (at their no-skew value) are in parentheses
  vector<WString> txt, tooltips;
  bool any_fit = false;
  for( const RelActCalcAuto::RelActAutoSolution::SkewParResult &result : results )
  {
    any_fit |= (result.was_fit || result.simplified);
    string value;
    if( result.was_fit || result.simplified )
    {
      value = SpecUtils::printCompact( result.lower, 4 );
      if( result.upper != result.lower )
        value += " / " + SpecUtils::printCompact( result.upper, 4 );
      if( result.simplified )
        value = "(" + value + ")";
    }
    txt.push_back( WString::fromUTF8( value ) );
    if( result.simplified )
      tooltips.push_back( WString::tr("raag-tt-skew-simplified") );
    else if( result.energy_dependence_simplified )
      tooltips.push_back( WString::tr("raag-tt-skew-energy-dep-simplified") );
    else
      tooltips.push_back( WString() );
  }//for( loop over results )

  if( !any_fit )
    txt.clear();

  m_skew_params->setResults( txt, tooltips );
  m_skew_use_fit->setHidden( txt.empty() );
}//void updateSkewFitResults()


void RelActAutoGui::populateSkewTypeComboBox( const bool lorentzian_mode )
{
  WStandardItemModel *model = dynamic_cast<WStandardItemModel *>( m_skew_type->model().get() );
  assert( model );
  if( !model )
    return;

  // Check if model already has correct entries for this mode to avoid unnecessary updates
  const int expected_count = lorentzian_mode ? 2 : static_cast<int>(PeakDef::SkewType::NumSkewType);
  if( model->rowCount() == expected_count )
    return;

  // Remember current selection if possible
  PeakDef::SkewType current_skew = PeakDef::SkewType::NoSkew;
  if( m_skew_type->currentIndex() >= 0 )
  {
    const int row = m_skew_type->currentIndex();
    if( row < model->rowCount() )
    {
      const Wt::cpp17::any data = model->data( model->index(row, 0), Wt::ItemDataRole::User );
      if( data.has_value() )
        current_skew = Wt::cpp17::any_cast<PeakDef::SkewType>( data );
    }
  }

  model->clear();

  for( PeakDef::SkewType st = PeakDef::SkewType(0);
       st < PeakDef::SkewType::NumSkewType;
       st = PeakDef::SkewType(static_cast<int>(st) + 1) )
  {
    // In lorentzian mode, only show NoSkew and GaussPlusBortel
    if( lorentzian_mode
       && (st != PeakDef::SkewType::NoSkew)
       && (st != PeakDef::SkewType::GaussPlusBortel) )
      continue;

    auto item = std::make_unique<WStandardItem>( PeakDef::to_label(st) );
    item->setData( st, Wt::ItemDataRole::User );
    model->appendRow( std::move(item) );
  }

  // Restore selection or adjust to compatible type
  int new_index = 0;
  for( int row = 0; row < model->rowCount(); ++row )
  {
    const Wt::cpp17::any data = model->data( model->index(row, 0), Wt::ItemDataRole::User );
    if( data.has_value() && (Wt::cpp17::any_cast<PeakDef::SkewType>(data) == current_skew) )
    {
      new_index = row;
      break;
    }
  }

  // If lorentzian mode and current was something other than NoSkew/GaussPlusBortel, switch to GaussPlusBortel
  if( lorentzian_mode
     && (current_skew != PeakDef::SkewType::NoSkew)
     && (current_skew != PeakDef::SkewType::GaussPlusBortel) )
  {
    for( int row = 0; row < model->rowCount(); ++row )
    {
      const Wt::cpp17::any data = model->data( model->index(row, 0), Wt::ItemDataRole::User );
      if( data.has_value() && (Wt::cpp17::any_cast<PeakDef::SkewType>(data) == PeakDef::SkewType::GaussPlusBortel) )
      {
        new_index = row;
        break;
      }
    }
  }

  m_skew_type->setCurrentIndex( new_index );
}//void RelActAutoGui::populateSkewTypeComboBox( const bool lorentzian_mode )


void RelActAutoGui::handleLorentzianXraysChanged()
{
  checkIfInUserConfigOrCreateOne( false );

  // Limit the skew types to those compatible with Lorentzian x-rays; if this changes the (custom) skew
  //  type, start it from its defaults.  The checkbox is disabled if the prefs skew is incompatible.
  const PeakDef::SkewType previous_type = currentSkewType();
  populateSkewTypeComboBox( m_lorentzian_xrays->isChecked() );
  if( currentSkewType() != previous_type )
  {
    const auto [prefs, drf_prefs] = foreground_peak_fit_prefs( m_interspec );
    RelActCalcAuto::Options skew_opts;
    skew_opts.set_skew_from_prefs( currentSkewType(), prefs.get(), drf_prefs.get() );
    setSkewGuiFromOptions( skew_opts );
  }

  m_render_flags |= RenderActions::UpdateCalculations;
  m_render_flags |= RenderActions::AddUndoRedoStep;
  scheduleRender();
}//void RelActAutoGui::handleLorentzianXraysChanged()


void RelActAutoGui::handlePeakFitDetPrefsChanged()
{
  // Note: deliberately no `AddUndoRedoStep` - the user changed the peak-fit preferences, not this
  //  tools configuration, and that change carries its own undo step.  The `scheduleRender()` below
  //  still re-baselines the undo state (see `captureGuiStateForUndo`), which matters because the
  //  skew type we show here is part of the serialized state.
  if( skewFromPeakFitPrefs() )
  {
    showInheritedSkew();
    updateSkewControlsEnabled();
    updateSkewFitResults();
    m_render_flags |= RenderActions::UpdateCalculations;
  }

  // The detector type sets the default extents of ROIs that are not fixed ranges (shown, and fit).
  if( currentDetType() != m_edge_defaults_det_type )
    m_render_flags |= RenderActions::UpdateEnergyRanges;

  // Render even when the calculation does not need redoing: we may have just changed the skew type,
  //  which is serialized state, and the undo baseline has to be refreshed so the users next edit
  //  does not fold this change into its undo step.
  scheduleRender();
}//void RelActAutoGui::handlePeakFitDetPrefsChanged()


void RelActAutoGui::handleAutoSimplifyChanged()
{
  checkIfInUserConfigOrCreateOne( false );

  // Reveal the chi2-tolerance input only when auto-simplify is enabled.
  if( m_auto_simplify_dchi2_div && m_auto_simplify )
    m_auto_simplify_dchi2_div->setHidden( !m_auto_simplify->isChecked() );

  // The profile-weak option only has effect during a robust solve, so only show it then.
  if( m_auto_profile_weak_mass_fractions && m_robust_solve )
    m_auto_profile_weak_mass_fractions->setHidden( !m_robust_solve->isChecked() );

  m_render_flags |= RenderActions::UpdateCalculations;
  m_render_flags |= RenderActions::AddUndoRedoStep;
  scheduleRender();
}//void RelActAutoGui::handleAutoSimplifyChanged()


PeakDef::SkewType RelActAutoGui::currentSkewType() const
{
  WStandardItemModel *model = dynamic_cast<WStandardItemModel *>( m_skew_type->model().get() );
  if( !model || (m_skew_type->currentIndex() < 0) )
    return PeakDef::SkewType::NoSkew;

  const int row = m_skew_type->currentIndex();
  if( row >= model->rowCount() )
    return PeakDef::SkewType::NoSkew;

  const Wt::cpp17::any data = model->data( model->index(row, 0), Wt::ItemDataRole::User );
  if( !data.has_value() )
    return PeakDef::SkewType::NoSkew;

  return Wt::cpp17::any_cast<PeakDef::SkewType>( data );
}//PeakDef::SkewType RelActAutoGui::currentSkewType() const


void RelActAutoGui::setCurrentSkewType( const PeakDef::SkewType skew_type )
{
  WStandardItemModel *model = dynamic_cast<WStandardItemModel *>( m_skew_type->model().get() );
  if( !model )
    return;

  for( int row = 0; row < model->rowCount(); ++row )
  {
    const Wt::cpp17::any data = model->data( model->index(row, 0), Wt::ItemDataRole::User );
    if( data.has_value() && (Wt::cpp17::any_cast<PeakDef::SkewType>(data) == skew_type) )
    {
      m_skew_type->setCurrentIndex( row );
      return;
    }
  }
}//void RelActAutoGui::setCurrentSkewType( const PeakDef::SkewType skew_type )


bool RelActAutoGui::hasXraysInRois() const
{
  const int num_rel_eff_curves = m_rel_eff_opts_menu->count();
  const vector<RelActCalcAuto::RoiRange> rois = getRoiRanges();

  for( int rel_eff_curve_index = 0; rel_eff_curve_index < num_rel_eff_curves; ++rel_eff_curve_index )
  {
    const vector<RelActCalcAuto::NucInputInfo> nuclides = getNucInputInfo( rel_eff_curve_index );
    for( const RelActCalcAuto::NucInputInfo &src : nuclides )
    {
      const SandiaDecay::Nuclide *nuc = RelActCalcAuto::nuclide( src.source );
      const SandiaDecay::Element *el = RelActCalcAuto::element( src.source );

      // Elements are x-ray sources by definition
      if( el )
      {
        // Check if element x-rays fall within any ROI
        for( const SandiaDecay::EnergyIntensityPair &xray : el->xrays )
        {
          for( const RelActCalcAuto::RoiRange &roi : rois )
          {
            if( (xray.energy >= roi.lower_energy) && (xray.energy <= roi.upper_energy) )
              return true;
          }
        }
      }
      else if( nuc )
      {
        // Check if nuclide decay produces x-rays in any ROI
        SandiaDecay::NuclideMixture mixture;
        mixture.addNuclide( SandiaDecay::NuclideActivityPair(nuc, 1.0) );
        const double age = std::max( 0.0, src.age );
        const vector<SandiaDecay::EnergyRatePair> xrays = mixture.xrays( age );

        for( const SandiaDecay::EnergyRatePair &xray : xrays )
        {
          for( const RelActCalcAuto::RoiRange &roi : rois )
          {
            if( (xray.energy >= roi.lower_energy) && (xray.energy <= roi.upper_energy) )
              return true;
          }
        }
      }
    }//for( const RelActCalcAuto::NucInputInfo &src : nuclides )
  }//for( int rel_eff_curve_index = 0; rel_eff_curve_index < num_rel_eff_curves; ++rel_eff_curve_index )

  return false;
}//bool RelActAutoGui::hasXraysInRois() const


void RelActAutoGui::updateDuringRenderForXRaysInRois()
{
  const bool has_xrays_in_rois = hasXraysInRois();

  // Update lorentzian x-rays checkbox visibility
  if( (m_lorentzian_xrays->isVisible() != has_xrays_in_rois) || (m_lorentzian_xrays_enabled != has_xrays_in_rois) )
  {
    m_lorentzian_xrays_enabled = has_xrays_in_rois;
    m_lorentzian_xrays->setHidden( !has_xrays_in_rois );
    if( !has_xrays_in_rois )
    {
      m_lorentzian_xrays->setChecked( false );
      populateSkewTypeComboBox( false ); // Restore full skew type list
    }
  }
}//void RelActAutoGui::updateDuringRenderForXRaysInRois()


void RelActAutoGui::handleNucDataSrcChanged()
{
  checkIfInUserConfigOrCreateOne( false );
  m_render_flags |= RenderActions::UpdateCalculations;
  m_render_flags |= RenderActions::AddUndoRedoStep;
  scheduleRender();
}//void handleNucDataSrcChanged()


void RelActAutoGui::handleNuclidesChanged()
{
  checkIfInUserConfigOrCreateOne( false );

  // We could pick out just the Rel Eff curve that changed, and update those sources, but its
  //  cheap enough that we'll just update everything so we dont miss a corner case somewhere or something.
  for( int rel_eff_index = 0; rel_eff_index < m_rel_eff_nuclides_menu->count(); ++rel_eff_index )
  {
    const vector<RelActAutoGuiNuclide *> nuc_displays = getNuclideDisplays( rel_eff_index );
    for( RelActAutoGuiNuclide *src_widget : nuc_displays )
    {
      assert( src_widget );
      if( src_widget )
        src_widget->updateAllowedConstraints();
    }//for( RelActAutoGuiNuclide *src_widget : nuc_displays )
  }//for( int rel_eff_index = 0; rel_eff_index < m_rel_eff_nuclides_menu->count(); ++rel_eff_index )

  m_render_flags |= RenderActions::UpdateNuclidesPresent;
  m_render_flags |= RenderActions::UpdateCalculations;
  m_render_flags |= RenderActions::UpdateRefGammaLines;
  m_render_flags |= RenderActions::AddUndoRedoStep;

  scheduleRender();
}//void handleNuclidesChanged()


void RelActAutoGui::handleNuclideFitAgeChanged( RelActAutoGuiNuclide *nuc, bool fit_age )
{
  DoWorkOnDestruct do_work( [&](){
    checkIfInUserConfigOrCreateOne( false );
    m_render_flags |= RenderActions::UpdateCalculations;
    m_render_flags |= RenderActions::UpdateRefGammaLines;
    m_render_flags |= RenderActions::AddUndoRedoStep;
    scheduleRender();
  } );
    
  if( !nuc )
    return;

  if( !m_same_z_age_enabled || !m_same_z_age->isChecked() )
    return;

  const RelActCalcAuto::SrcVariant src_info = nuc->source();
  const SandiaDecay::Nuclide * const nuclide = RelActCalcAuto::nuclide(src_info);
  if( !nuclide )
    return;

  const short int atomicNumber = nuclide->atomicNumber;

  for( int rel_eff_index = 0; rel_eff_index < m_rel_eff_nuclides_menu->count(); ++rel_eff_index )
  {
    const vector<RelActAutoGuiNuclide *> nuc_displays = getNuclideDisplays( rel_eff_index );
    for( RelActAutoGuiNuclide *src_widget : nuc_displays )
    {
      assert( src_widget );
      if( !src_widget )
        continue;

      const RelActCalcAuto::SrcVariant this_src_info = src_widget->source();
      const SandiaDecay::Nuclide * const this_nuclide = RelActCalcAuto::nuclide(this_src_info);
      if( this_nuclide && (this_nuclide->atomicNumber == atomicNumber) )
        src_widget->setFitAge( fit_age );
    }//for( RelActAutoGuiNuclide *src_widget : nuc_displays )
  }//for( int rel_eff_index = 0; rel_eff_index < m_rel_eff_nuclides_menu->count(); ++rel_eff_index )
}//void handleNuclideFitAgeChanged()


void RelActAutoGui::handleNuclideAgeChanged( RelActAutoGuiNuclide *nuc )
{
  DoWorkOnDestruct do_work( [&](){
    checkIfInUserConfigOrCreateOne( false );
    m_render_flags |= RenderActions::UpdateCalculations;
    m_render_flags |= RenderActions::UpdateRefGammaLines;
    m_render_flags |= RenderActions::AddUndoRedoStep;
    scheduleRender();
  } );

  
  if( !nuc || !m_same_z_age_enabled || !m_same_z_age->isChecked() )
    return;

  const RelActCalcAuto::SrcVariant src_info = nuc->source();
  const SandiaDecay::Nuclide * const nuclide = RelActCalcAuto::nuclide(src_info);
  if( !nuclide )
    return;

  const bool fit_age = nuc->fitAge();
  const WString age_str = nuc->ageStr();
  const pair<WString,WString> age_range = nuc->ageRangeStr();

  const short int atomicNumber = nuclide->atomicNumber;
  
  for( int rel_eff_index = 0; rel_eff_index < m_rel_eff_nuclides_menu->count(); ++rel_eff_index )
  {
    const vector<RelActAutoGuiNuclide *> nuc_displays = getNuclideDisplays( rel_eff_index );
    for( RelActAutoGuiNuclide *src_widget : nuc_displays )
    {
      assert( src_widget );
      if( !src_widget )
        continue;

      const RelActCalcAuto::SrcVariant this_src_info = src_widget->source();
      const SandiaDecay::Nuclide * const this_nuclide = RelActCalcAuto::nuclide(this_src_info);
      if( !this_nuclide || (this_nuclide->atomicNumber != atomicNumber) )
        continue;

      src_widget->setAge( age_str );
      if( fit_age )
        src_widget->setAgeRange( age_range.first, age_range.second );
    }//for( RelActAutoGuiNuclide *src_widget : nuc_displays )
  }//for( int rel_eff_index = 0; rel_eff_index < m_rel_eff_nuclides_menu->count(); ++rel_eff_index )
}//void handleNuclideAgeChanged()


bool RelActAutoGui::suggestInitialNuclideAge( const int rel_eff_index,
                              const SandiaDecay::Nuclide * const nuc,
                              std::string &agestr,
                              bool &fit_age,
                              std::string &fit_lower_age,
                              std::string &fit_upper_age)
{
  if( !nuc )
    return false;

  const int num_rel_curves = m_rel_eff_nuclides_menu->count();
  if( (rel_eff_index < 0) || (rel_eff_index >= num_rel_curves) )
    return false;

  if( m_same_z_age->isChecked() )
  {
    // See if we can find an nuclide of the same element.
    const vector<RelActAutoGuiNuclide *> sources = getNuclideDisplays( rel_eff_index );

    for( const RelActAutoGuiNuclide *src : sources )
    {
      const SandiaDecay::Nuclide * const this_nuc = src->nuclide();
      if( !this_nuc || (this_nuc == nuc) ) //dont return the age the nuclide already is
        continue;

      if( this_nuc->atomicNumber == nuc->atomicNumber )
      {
        agestr = src->ageStr().toUTF8();
        fit_age = src->fitAge();

        const pair<optional<double>,optional<double>> age_range = src->ageRange();
        const pair<WString,WString> age_range_str = src->ageRangeStr();
        if( age_range.first.has_value() )
          fit_lower_age = age_range_str.first.toUTF8();

        if( age_range.second.has_value() )
          fit_upper_age = age_range_str.second.toUTF8();

        return true;
      }
    }//for( const RelActAutoGuiNuclide *src : sources )
  }//if( m_same_z_age->isChecked() )


  return false;
}//suggestInitialNuclideAge(...)



int RelActAutoGui::relEffCurveIndex( const RelActAutoGuiNuclide * const src )
{
  const int num_rel_curves = m_rel_eff_nuclides_menu->count();

  // If there is only one Rel. Eff. curve defined, just return 0.
  //  I'm a little on edge about this, because it introduces a different behaviour for one vs
  //  mutliple Rel. Eff. curves, which seems like it is some debugging waiting to happen since
  //  we may be here during loading of a new state or something.
  if( num_rel_curves == 1 )
    return 0;

  for( int rel_eff_index = 0; rel_eff_index < num_rel_curves; rel_eff_index += 1 )
  {
    vector<RelActAutoGuiNuclide *> sources = getNuclideDisplays( rel_eff_index );
    for( const RelActAutoGuiNuclide *this_src : sources )
    {
      if( this_src == src )
        return rel_eff_index;
    }//for( loop over sources )
  }//for( loop over rel eff curves )

  throw runtime_error( "RelActAutoGui::relEffCurveIndex(): couldnt find rel eff curve" );
}//size_t relEffCurveIndex( const RelActAutoGuiNuclide * const src )



void RelActAutoGui::handleEnergyRangeChange()
{
  checkIfInUserConfigOrCreateOne( false );
  m_render_flags |= RenderActions::UpdateEnergyRanges;
  m_render_flags |= RenderActions::UpdateCalculations;
  m_render_flags |= RenderActions::AddUndoRedoStep;

  scheduleRender();
}//void handleEnergyRangeChange()


void RelActAutoGui::handleFreePeakChange()
{
  checkIfInUserConfigOrCreateOne( false );
  m_render_flags |= RenderActions::UpdateFreePeaks;
  m_render_flags |= RenderActions::UpdateCalculations;
  m_render_flags |= RenderActions::AddUndoRedoStep;
  scheduleRender();
}//void handleFreePeakChange()


void RelActAutoGui::removeOtherAddUncert()
{
  const int index = static_cast<int>( AddUncert::NumAddUncert );
  if( m_add_uncert->count() > index )
    m_add_uncert->removeItem( index );
}//void removeOtherAddUncert()


void RelActAutoGui::handleAdditionalUncertChanged()
{
  if( m_add_uncert->currentIndex() != static_cast<int>(AddUncert::NumAddUncert) )
    removeOtherAddUncert();

  checkIfInUserConfigOrCreateOne( false );
  m_render_flags |= RenderActions::UpdateCalculations;
  m_render_flags |= RenderActions::AddUndoRedoStep;
  scheduleRender();
}//void handleAdditionalUncertChanged()


void RelActAutoGui::setOptionsForNoSolution()
{
  //if( !m_spectrum->chartTitle().empty() )
  //  m_spectrum->setChartTitle( WString() );
  m_fit_chi2_msg->setText( "" );
  m_fit_chi2_msg->hide();
  setProvisionalShown( false );

  for( WWidget *w : m_energy_ranges->children() )
  {
    RelActAutoGuiEnergyRange *roi = dynamic_cast<RelActAutoGuiEnergyRange *>( w );
    assert( roi );
    if( roi )
    {
      roi->enableSplitToIndividualRanges( false );
      roi->setFitRange( 0.0, 0.0 );
    }
  }//for( WWidget *w : kids )

  // After clearing the fit ranges, so the chart does not show the ranges of a previous fit.
  makeZeroAmplitudeRoisToChart();
  m_set_peaks_foreground->setDisabled( true );
  
  m_rel_eff_chart->setData( RelEffChart::ReCurveInfo{} );

  m_skew_params->setResults( {} );
  m_skew_use_fit->setHidden( true );
}//void setOptionsForNoSolution()


void RelActAutoGui::setOptionsForValidSolution()
{
  assert( m_solution && RelActCalcAuto::RelActAutoSolution::is_usable_status(m_solution->m_status) );
  if( !m_solution || !RelActCalcAuto::RelActAutoSolution::is_usable_status(m_solution->m_status) )
    return;
    
  // Check if we should allow setting energy calibration from fit solution
  const bool fit_energy_cal = (m_solution->m_fit_energy_cal[0] || m_solution->m_fit_energy_cal[1]);
  m_apply_energy_cal_item->setDisabled( !fit_energy_cal );
  m_set_peaks_foreground->setDisabled( m_solution->m_fit_peaks_in_spectrums_cal.empty() );
  
  // Each (non-empty) ROI row is the input ROI of the same index; show each row the range(s) it was
  //  actually fit over, and only offer to split a row that resulted in more than one ROI.  (If the
  //  rows were changed since the calculation started, the fit can not be related to them.)
  const bool fit_of_rows = isFitOfCurrentRois( m_solution );
  const vector<RelActCalcAuto::RoiRange> &final_rois = m_solution->m_final_roi_ranges;
  const vector<RelActCalcAuto::RoiResolutionInfo> &final_info = m_solution->m_final_roi_info;
  size_t input_index = 0;
  for( WWidget *w : m_energy_ranges->children() )
  {
    RelActAutoGuiEnergyRange *roi = dynamic_cast<RelActAutoGuiEnergyRange *>( w );
    assert( roi );
    if( !roi )
      continue;

    if( roi->isEmpty() || !fit_of_rows )
    {
      roi->setFitRange( 0.0, 0.0 );
      roi->enableSplitToIndividualRanges( false );
      continue;
    }

    double fit_lower = std::numeric_limits<double>::infinity();
    double fit_upper = -std::numeric_limits<double>::infinity();
    size_t num_sub_ranges = 0;
    for( size_t i = 0; (i < final_rois.size()) && (i < final_info.size()); ++i )
    {
      const vector<size_t> &inputs = final_info[i].input_roi_indices;
      if( std::find( begin(inputs), end(inputs), input_index ) == end(inputs) )
        continue;

      num_sub_ranges += 1;
      fit_lower = std::min( fit_lower, final_rois[i].lower_energy );
      fit_upper = std::max( fit_upper, final_rois[i].upper_energy );
    }//for( loop over final ROIs )

    roi->setFitRange( fit_lower, fit_upper );
    roi->enableSplitToIndividualRanges( (num_sub_ranges > 1) );
    input_index += 1;
  }//for( WWidget *w : kids )

  updateSkewFitResults();
}//void setOptionsForValidSolution()


void RelActAutoGui::makeZeroAmplitudeRoisToChart()
{
  m_peak_model->setPeaks( vector<PeakDef>{} );

  // Draw each ROI over the range it was last fit over, or if not known, its energies - widened a
  //  little for ROIs whose extent comes from the peak shape (e.g., a single line).
  vector<RelActCalcAuto::RoiRange> rois;
  for( WWidget *w : m_energy_ranges->children() )
  {
    const RelActAutoGuiEnergyRange *row = dynamic_cast<const RelActAutoGuiEnergyRange *>( w );
    if( !row || row->isEmpty() )
      continue;

    RelActCalcAuto::RoiRange roi = row->toRoiRange();
    const pair<double,double> range = row->displayRange();
    roi.lower_energy = range.first;
    roi.upper_energy = range.second;
    if( !row->forceFullRange() && (roi.upper_energy < (roi.lower_energy + 4.0)) )
    {
      roi.lower_energy -= 2.0;
      roi.upper_energy += 2.0;
    }
    rois.push_back( roi );
  }//for( loop over ROI rows )
  
  if( !m_foreground )
    return;
  
  vector<shared_ptr<const PeakDef>> peaks;
  for( const auto &roi : rois )
  {
    try
    {
      const double mean = 0.5*(roi.lower_energy + roi.upper_energy);
      const double sigma = 0.5*fabs( roi.upper_energy - roi.lower_energy );
      const double amplitude = 0.0;
      
      auto peak = make_shared<PeakDef>(mean, sigma, amplitude );
      
      peak->continuum()->setRange( roi.lower_energy, roi.upper_energy );
      peak->continuum()->calc_linear_continuum_eqn( m_foreground, mean, roi.lower_energy, roi.upper_energy, 3, 3 );
      
      peaks.push_back( peak );
    }catch( std::exception &e )
    {
      m_spectrum->updateRoiBeingDragged( {} );
      cerr << "RelActAutoGui::makeZeroAmplitudeRoisToChart caught exception: " << e.what() << endl;
      return;
    }//try / catch
  }//for( const auto &roi : rois )
  
  m_peak_model->setPeaks( peaks );
}//void RelActAutoGui::makeZeroAmplitudeRoisToChart()


RelActAutoGuiNuclide *RelActAutoGui::addNuclideForRelEffCurve( const int rel_eff_index )
{
  const vector<RelActAutoGuiNuclide *> prev_nuc_widgets = getNuclideDisplays( rel_eff_index );
  WMenuItem *rel_eff_item = m_rel_eff_nuclides_menu->itemAt( rel_eff_index );
  assert( rel_eff_item );
  WContainerWidget *nuc_container = rel_eff_item ? dynamic_cast<WContainerWidget *>( rel_eff_item->contents() ) : nullptr;
  assert( nuc_container );
  if( !nuc_container )
    return nullptr;
  
  
  RelActAutoGuiNuclide *nuc_widget = nuc_container->addNew<RelActAutoGuiNuclide>( this );
  nuc_widget->updated().connect( this, &RelActAutoGui::handleNuclidesChanged );
  nuc_widget->remove().connect( this, [this, nuc_widget](){ handleRemoveNuclide( static_cast<WWidget *>(nuc_widget) ); } );
  nuc_widget->fit_age_changed().connect( this, &RelActAutoGui::handleNuclideFitAgeChanged );
  nuc_widget->age_changed().connect( this, [this]( RelActAutoGuiNuclide *a1 ){ handleNuclideAgeChanged( a1 ); } );
  nuc_widget->setNuclideEditFocus();
  
  shared_ptr<const ColorTheme> theme = InterSpec::instance()->getColorTheme();
  if( theme )
  {
    vector<WColor> colors = theme->referenceLineColor;
    if( colors.empty() )
      colors = ReferencePhotopeakDisplay::sm_def_line_colors;
    
    for( int i = 0; i < m_rel_eff_nuclides_menu->count(); ++i )
    {
      const vector<RelActAutoGuiNuclide *> src_widgets = getNuclideDisplays( i );
      for( RelActAutoGuiNuclide *src_widget : src_widgets )
      {
        const WColor color = src_widget->color();
        const auto pos = std::find_if( begin(colors), end(colors), [&color]( const WColor &rhs ){
          return ColorTheme::sameRgb( color, rhs );
        } );
        if( pos != end(colors) )
          colors.erase( pos );
      }
    }
    
    if( colors.size() )
      nuc_widget->setColor( colors.front() );
  }//if( theme )
  
  return nuc_widget;
}//RelActAutoGuiNuclide *addNuclideForRelEffCurve( const int rel_eff_index )


void RelActAutoGui::handleAddNuclideForCurrentRelEffCurve()
{
  const int rel_eff_index = m_rel_eff_nuclides_menu->currentIndex();
  RelActAutoGuiNuclide * const nuc_widget = addNuclideForRelEffCurve( rel_eff_index );
  
  assert( nuc_widget );
  if( !nuc_widget )
    return;
  
  checkIfInUserConfigOrCreateOne( false );
  m_render_flags |= RenderActions::AddUndoRedoStep;
  scheduleRender();

  // If we just added a blank source widget - no need to trigger a calc update
  //m_render_flags |= RenderActions::UpdateNuclidesPresent;
  //m_render_flags |= RenderActions::UpdateCalculations;
}//void handleAddNuclideForCurrentRelEffCurve()


PeakFitUtils::CoarseResolutionType RelActAutoGui::currentDetType() const
{
  const std::shared_ptr<const SpecMeas> meas = m_interspec ? m_interspec->measurment( SpecUtils::SpectrumType::Foreground )
                                                           : nullptr;
  const std::shared_ptr<const PeakFitDetPrefs> prefs = meas ? meas->peakFitDetPrefs() : nullptr;

  // A spectrum's prefs default to an Unknown type, for it to be classified when used; solving with
  //  Unknown would bound peak widths from the best HPGe to beyond the worst NaI.
  return PeakFitUtils::effective_det_type( prefs, m_foreground, meas );
}//PeakFitUtils::CoarseResolutionType currentDetType() const


void RelActAutoGui::handleAddEnergy()
{
  const int nprev = m_energy_ranges->count();
  
  RelActAutoGuiEnergyRange *energy_range = m_energy_ranges->addNew<RelActAutoGuiEnergyRange>();
  
  energy_range->updated().connect( this, &RelActAutoGui::handleEnergyRangeChange );
  
  energy_range->remove().connect( this, [this, energy_range](){ handleRemoveEnergy( static_cast<WWidget *>(energy_range) ); } );
  energy_range->splitRangesRequested().connect( this, [this]( RelActAutoGuiEnergyRange *a1 ){
    handleConvertEnergyRangeToIndividuals( static_cast<WWidget *>(a1) );
  } );
  if( nprev == 0 )
  {
    // The first ROI spans most of the spectrum, so is split up around the significant lines, rather
    //  than fit as a single ROI (whose continuum could not follow the spectrum).
    const auto cal = m_foreground ? m_foreground->energy_calibration() : nullptr;
    RelActCalcAuto::RoiRange roi;
    roi.lower_energy = 125.0;
    roi.upper_energy = (cal && cal->valid()) ? cal->upper_energy() : 3000.0;
    roi.continuum_type = PeakContinuum::OffsetType::Linear;
    roi.auto_continuum = true;
    roi.range_limits_type = RelActCalcAuto::RoiRange::RangeLimitsType::CanBeBrokenUp;
    energy_range->setFromRoiRange( roi );
  }else
  {
    RelActCalcAuto::RoiRange roi;
    roi.lower_energy = roi.upper_energy = 0.0;
    roi.continuum_type = PeakContinuum::OffsetType::Linear;
    roi.auto_continuum = true;
    roi.range_limits_type = RelActCalcAuto::RoiRange::RangeLimitsType::Fixed;
    energy_range->setFromRoiRange( roi );
  }//if( this is the first energy range ) / else
  
  checkIfInUserConfigOrCreateOne( false );
  m_render_flags |= RenderActions::UpdateEnergyRanges;
  m_render_flags |= RenderActions::UpdateCalculations;
  m_render_flags |= RenderActions::AddUndoRedoStep;
  scheduleRender();
}//void handleAddEnergy()


void RelActAutoGui::handleSortEnergyRanges()
{
  const bool ascend = m_sort_energy_ranges->hasStyleClass( "Ascend" );
  m_sort_energy_ranges->removeStyleClass( ascend ? "Ascend" : "Decend" );
  m_sort_energy_ranges->addStyleClass( ascend ? "Decend" : "Ascend" );

  const vector<WWidget *> &kids = m_energy_ranges->children();
  vector<RelActAutoGuiEnergyRange *> ranges;
  for( WWidget *w : kids )
  {
    RelActAutoGuiEnergyRange *roi = dynamic_cast<RelActAutoGuiEnergyRange *>( w );
    assert( roi );
    if( roi )
      ranges.push_back( roi );
  }//for( WWidget *w : kids )

  std::sort( begin(ranges), end(ranges), [ascend]( RelActAutoGuiEnergyRange *lhs, RelActAutoGuiEnergyRange *rhs ){
    return ascend ? (rhs->lowerEnergy() < lhs->lowerEnergy()) : (lhs->lowerEnergy() < rhs->lowerEnergy());
  } );

  vector<std::unique_ptr<WWidget>> range_owners;
  for( RelActAutoGuiEnergyRange *range : ranges )
    range_owners.push_back( m_energy_ranges->removeWidget( range ) );

  for( auto &w : range_owners )
    m_energy_ranges->addWidget( std::move(w) );

  // No need to update the calculation - the fit does not care about ROI order.  We do need the
  //  undo step and the render though: `getRoiRanges()` walks the children in order, and
  //  `Options::operator==` compares `rois` as an ordered vector, so sorting IS a state change;
  //  without this the next user edit would record a step reaching back past the sort.
  checkIfInUserConfigOrCreateOne( false );
  m_render_flags |= RenderActions::AddUndoRedoStep;
  scheduleRender();
}//void handleSortEnergyRanges()


void RelActAutoGui::handleClearAllEnergyRanges()
{
  SimpleDialog *dialog = SimpleDialog::make( WString::tr("raag-clear-energy-ranges-title"), "&nbsp;" );
  WPushButton *yes = dialog->addButton( WString::tr("Yes"), WidgetUtils::ButtonRole::Affirm );
  dialog->addButton( WString::tr("No"), WidgetUtils::ButtonRole::Dismiss );
  yes->clicked().connect( this, &RelActAutoGui::removeAllEnergyRanges );
}//void handleClearAllEnergyRanges()


void RelActAutoGui::removeAllEnergyRanges()
{
  m_energy_ranges->clear();
  
  checkIfInUserConfigOrCreateOne( false );
  m_render_flags |= RenderActions::UpdateEnergyRanges;
  m_render_flags |= RenderActions::UpdateCalculations;
  m_render_flags |= RenderActions::AddUndoRedoStep;
  scheduleRender();
}//void removeAllEnergyRanges()


void RelActAutoGui::handleShowFreePeaks()
{
  m_show_free_peak->hide();
  m_free_peaks_container->show();
}//void handleShowFreePeaks()


void RelActAutoGui::handleHideFreePeaks()
{
  const int nfree_peaks = m_free_peaks->count();
  m_free_peaks->clear();
  m_show_free_peak->show();
  m_free_peaks_container->hide();
  
  if( nfree_peaks )
  {
    checkIfInUserConfigOrCreateOne( false );
    m_render_flags |= RenderActions::UpdateCalculations;
    m_render_flags |= RenderActions::UpdateFreePeaks;
    m_render_flags |= RenderActions::AddUndoRedoStep;
    scheduleRender();
  }
}//void handleHideFreePeaks()


void RelActAutoGui::handleRemoveFreePeak( Wt::WWidget *w )
{
  if( !w )
    return;
  
  const std::vector<WWidget *> &kids = m_free_peaks->children();
  const auto pos = std::find( begin(kids), end(kids), w );
  if( pos == end(kids) )
  {
    cerr << "Failed to find a RelActAutoGuiFreePeak in m_free_peaks!" << endl;
    assert( 0 );
    return;
  }
  
  assert( dynamic_cast<RelActAutoGuiFreePeak *>(w) );

  // Wt4: m_free_peaks owns this child via a unique_ptr (so `delete w` would double-free), and we are
  //  inside `w`'s own remove() signal emission - detach now, destroy after the emit unwinds (else we
  //  free the emitting signal -> use-after-free).
  removeWidgetLater( m_free_peaks, w );
  
  checkIfInUserConfigOrCreateOne( false );
  m_render_flags |= RenderActions::UpdateEnergyRanges;
  m_render_flags |= RenderActions::UpdateCalculations;
  m_render_flags |= RenderActions::AddUndoRedoStep;
  scheduleRender();
}//void handleRemoveFreePeak( Wt::WWidget *w )


void RelActAutoGui::handleRemoveEnergy( WWidget *w )
{
  if( !w )
    return;
  
  const std::vector<WWidget *> &kids = m_energy_ranges->children();
  const auto pos = std::find( begin(kids), end(kids), w );
  if( pos == end(kids) )
  {
    cerr << "Failed to find a RelActAutoGuiEnergyRange in m_energy_ranges!" << endl;
    assert( 0 );
    return;
  }
  
  assert( dynamic_cast<RelActAutoGuiEnergyRange *>(w) );

  // Wt4: m_energy_ranges owns this child via a unique_ptr (so `delete w` would double-free); detach
  //  now and destroy after the current signal emit unwinds (avoids freeing an emitting signal).
  removeWidgetLater( m_energy_ranges, w );
  
  checkIfInUserConfigOrCreateOne( false );
  m_render_flags |= RenderActions::UpdateEnergyRanges;
  m_render_flags |= RenderActions::UpdateCalculations;
  m_render_flags |= RenderActions::AddUndoRedoStep;
  scheduleRender();
}//void handleRemoveEnergy( Wt::WContainerWidget *w )


void RelActAutoGui::handleSplitEnergyRange( Wt::WWidget *w, const double energy )
{
  handleRemovePartOfEnergyRange( w, energy, energy );
}


void RelActAutoGui::handleConvertEnergyRangeToIndividuals( Wt::WWidget *w )
{
  RelActAutoGuiEnergyRange *energy_range = dynamic_cast<RelActAutoGuiEnergyRange *>(w);
  assert( energy_range );
  
  // The button is only shown for a row a solution split into multiple ROIs, but the rows may have
  //  changed since (e.g., while a new calculation is running).
  const shared_ptr<const RelActCalcAuto::RelActAutoSolution> solution = m_solution;
  if( !isFitOfCurrentRois( solution ) )
  {
    SimpleDialog *dialog = SimpleDialog::make( WString::tr("raag-cant-perform-action"),
                                            "Sorry, a valid solution is needed before an energy range can be split." );
    dialog->addButton( WString::tr("Continue"), WidgetUtils::ButtonRole::Affirm );
    
    return;
  }//if( !solution || !is_usable_status(solution->m_status) )
  
  if( !energy_range || energy_range->isEmpty() )
  {
    SimpleDialog *dialog = SimpleDialog::make( WString::tr("raag-cant-perform-action"),
                                            "Sorry, energy range is currently not valid." );
    dialog->addButton( WString::tr("Continue"), WidgetUtils::ButtonRole::Affirm );
    return;
  }
  
  const float lower_energy = energy_range->lowerEnergy();
  const float upper_energy = energy_range->upperEnergy();

  // This row's index among the (non-empty) rows is its index in the ROIs the solution was fit with.
  size_t input_index = 0;
  for( WWidget *kid : m_energy_ranges->children() )
  {
    const RelActAutoGuiEnergyRange *row = dynamic_cast<const RelActAutoGuiEnergyRange *>( kid );
    if( row == energy_range )
      break;
    if( row && !row->isEmpty() )
      input_index += 1;
  }//for( loop over ROI rows )
  
  vector<RelActCalcAuto::RoiRange> to_ranges;
  const vector<RelActCalcAuto::RoiRange> &final_rois = solution->m_final_roi_ranges;
  const vector<RelActCalcAuto::RoiResolutionInfo> &final_info = solution->m_final_roi_info;
  for( size_t i = 0; i < final_rois.size(); ++i )
  {
    const vector<size_t> &inputs = final_info[i].input_roi_indices;
    if( std::find( begin(inputs), end(inputs), input_index ) != end(inputs) )
      to_ranges.push_back( final_rois[i] );
  }//for( loop over m_final_roi_ranges )
  
  
  if( to_ranges.empty() )
  {
    const WString msg = WString::tr("raag-energy-range-no-contributions")
                      .arg(formatNumber(lower_energy, 1))
                      .arg(formatNumber(upper_energy, 1));
    SimpleDialog *dialog = SimpleDialog::make( WString::tr("raag-cant-perform-action"), msg );
    dialog->addButton( WString::tr("Continue"), WidgetUtils::ButtonRole::Affirm );
    return;
  }//if( to_ranges.empty() )
  

  
  const WString msg = WString::tr("raag-divide-energy-range-msg")
                    .arg(formatNumber(lower_energy, 1))
                    .arg(formatNumber(upper_energy, 1))
                    .arg(static_cast<int>(to_ranges.size()));
  
  SimpleDialog *dialog = SimpleDialog::make( WString::tr("raag-divide-energy-range-title"), msg );
  WPushButton *yes_button = dialog->addButton( WString::tr("Yes"), WidgetUtils::ButtonRole::Affirm );
  dialog->addButton( WString::tr("No"), WidgetUtils::ButtonRole::Dismiss );
  
  
  const auto on_yes = [this,w,to_ranges](){
    // (`w` may have been removed since the dialog was shown, so is not dereferenced until found.)
    const std::vector<WWidget *> &kids = m_energy_ranges->children();
    const bool found = (std::find( begin(kids), end(kids), w ) != end(kids));
    RelActAutoGuiEnergyRange * const row = found ? dynamic_cast<RelActAutoGuiEnergyRange *>( w ) : nullptr;
    if( !row )
    {
      SimpleDialog *dialog = SimpleDialog::make( WString::tr("raag-error"), WString::tr("raag-unexpected-error-finding-original")
                                              + " energy range - sorry, cant complete operation." );
      dialog->addButton( WString::tr("Continue"), WidgetUtils::ButtonRole::Affirm );
      return;
    }//

    replaceRoiRows( { row }, to_ranges );
  };//on_yes lamda
  
  
  yes_button->clicked().connect( this, on_yes );
}//void RelActAutoGui::handleConvertEnergyRangeToIndividuals( Wt::WWidget *w )


void RelActAutoGui::handleAddFreePeak( const double energy, const bool constrain_fwhm, const bool apply_cal )
{
  if( m_free_peaks_container->isHidden() )
    handleShowFreePeaks();
  
  RelActAutoGuiFreePeak *peak = m_free_peaks->addNew<RelActAutoGuiFreePeak>();
  peak->updated().connect( this, &RelActAutoGui::handleFreePeakChange );
  peak->remove().connect( this, [this, peak](){ handleRemoveFreePeak( static_cast<WWidget *>(peak) ); } );
  peak->setEnergy( static_cast<float>(energy) );
  peak->setFwhmConstrained( constrain_fwhm );
  peak->setApplyEnergyCal( apply_cal );
  
  checkIfInUserConfigOrCreateOne( false );
  m_render_flags |= UpdateFreePeaks;
  m_render_flags |= RenderActions::AddUndoRedoStep;
  scheduleRender();
}//void handleAddFreePeak( const double energy, const bool constrain_fwhm )


void RelActAutoGui::handleRemovePartOfEnergyRange( Wt::WWidget *w,
                                                  double lower_energy,
                                                  double upper_energy )
{
  if( !w )
    return;
 
  if( upper_energy < lower_energy )
    std::swap( lower_energy, upper_energy );
  
  const std::vector<WWidget *> &kids = m_energy_ranges->children();
  const auto pos = std::find( begin(kids), end(kids), w );
  if( pos == end(kids) )
  {
    cerr << "Failed to find a RelActAutoGuiEnergyRange in m_energy_ranges (handleRemovePartOfEnergyRange)!" << endl;
    assert( 0 );
    return;
  }
  
  const int orig_w_index = static_cast<int>( pos - begin(kids) );
  RelActAutoGuiEnergyRange *range = dynamic_cast<RelActAutoGuiEnergyRange *>( w );
  assert( range );
  if( !range )
    return;
  
  RelActCalcAuto::RoiRange roi = range->toRoiRange();

  // A "Lines + peak width" ROI's energies are lines, so it is cut up as the range it covers, into
  //  fixed ranges (pieces anchored on the lines at the cut would extend back over it, and be merged).
  if( roi.range_limits_type == RelActCalcAuto::RoiRange::RangeLimitsType::LineAnchored )
  {
    const pair<double,double> extent = range->displayRange();
    roi.lower_energy = extent.first;
    roi.upper_energy = extent.second;
    roi.range_limits_type = RelActCalcAuto::RoiRange::RangeLimitsType::Fixed;
  }
  
  if( (upper_energy < roi.lower_energy) || (lower_energy > roi.upper_energy) )
  {
    assert( 0 );
    return;
  }

  // Wt4: m_energy_ranges owns this child via a unique_ptr (so `delete w` would double-free); detach
  //  now and destroy after the current signal emit unwinds (avoids freeing an emitting signal).
  removeWidgetLater( m_energy_ranges, w );
  
  // Check if we want the whole energy range removed
  if( (lower_energy <= roi.lower_energy) && (upper_energy >= roi.upper_energy) )
  {
    // TODO: remove peaks from ROI from PeakModel
    handleEnergyRangeChange();
    return;
  }
  
  const bool is_in_middle = ((upper_energy < roi.upper_energy) && (lower_energy > roi.lower_energy));
  const bool is_left = ((upper_energy > roi.lower_energy) && (lower_energy <= roi.lower_energy));
  const bool is_right = ((lower_energy > roi.lower_energy) && (upper_energy >= roi.upper_energy));
  
  assert( is_in_middle || is_left || is_right );
  assert( (int(is_in_middle) + int(is_left) + int(is_right)) == 1 );
  
  if( is_in_middle )
  {
    auto left_owner = std::make_unique<RelActAutoGuiEnergyRange>();
    RelActAutoGuiEnergyRange *left_range = left_owner.get();
    left_range->updated().connect( this, &RelActAutoGui::handleEnergyRangeChange );
    left_range->remove().connect( this, [this, left_range](){ handleRemoveEnergy( static_cast<WWidget *>(left_range) ); } );
    left_range->splitRangesRequested().connect( this, [this]( RelActAutoGuiEnergyRange *a1 ){
      handleConvertEnergyRangeToIndividuals( static_cast<WWidget *>(a1) );
    } );

    auto right_owner = std::make_unique<RelActAutoGuiEnergyRange>();
    RelActAutoGuiEnergyRange *right_range = right_owner.get();
    right_range->updated().connect( this, &RelActAutoGui::handleEnergyRangeChange );
    right_range->remove().connect( this, [this, right_range](){ handleRemoveEnergy( static_cast<WWidget *>(right_range) ); } );
    right_range->splitRangesRequested().connect( this, [this]( RelActAutoGuiEnergyRange *a1 ){
      handleConvertEnergyRangeToIndividuals( static_cast<WWidget *>(a1) );
    } );

    left_range->setFromRoiRange( roi );
    right_range->setFromRoiRange( roi );
    left_range->setEnergyRange( roi.lower_energy, lower_energy );
    right_range->setEnergyRange( upper_energy, roi.upper_energy );

    m_energy_ranges->insertWidget( orig_w_index, std::move(right_owner) );
    m_energy_ranges->insertWidget( orig_w_index, std::move(left_owner) );

    // TODO: we could split PeakModels ROI peaks here and set them to provide instant feedback during computation
  }else if( is_left )
  {
    auto right_owner = std::make_unique<RelActAutoGuiEnergyRange>();
    RelActAutoGuiEnergyRange *right_range = right_owner.get();
    right_range->updated().connect( this, &RelActAutoGui::handleEnergyRangeChange );
    right_range->remove().connect( this, [this, right_range](){ handleRemoveEnergy( static_cast<WWidget *>(right_range) ); } );
    right_range->splitRangesRequested().connect( this, [this]( RelActAutoGuiEnergyRange *a1 ){
      handleConvertEnergyRangeToIndividuals( static_cast<WWidget *>(a1) );
    } );
    right_range->setFromRoiRange( roi );
    right_range->setEnergyRange( upper_energy, roi.upper_energy );
    m_energy_ranges->insertWidget( orig_w_index, std::move(right_owner) );

    // TODO: we could update PeakModels peaks/range here and set them to provide instant feedback during computation
  }else if( is_right )
  {
    auto left_owner = std::make_unique<RelActAutoGuiEnergyRange>();
    RelActAutoGuiEnergyRange *left_range = left_owner.get();
    left_range->updated().connect( this, &RelActAutoGui::handleEnergyRangeChange );
    left_range->remove().connect( this, [this, left_range](){ handleRemoveEnergy( static_cast<WWidget *>(left_range) ); } );
    left_range->splitRangesRequested().connect( this, [this]( RelActAutoGuiEnergyRange *a1 ){
      handleConvertEnergyRangeToIndividuals( static_cast<WWidget *>(a1) );
    } );
    left_range->setFromRoiRange( roi );
    left_range->setEnergyRange( roi.lower_energy, lower_energy );
    m_energy_ranges->insertWidget( orig_w_index, std::move(left_owner) );
    
    // TODO: we could update PeakModels peaks/range here and set them to provide instant feedback during computation
  }
  
  handleEnergyRangeChange();
}//void handleSplitEnergyRange( Wt::WWidget *energy_range, const double energy )


void RelActAutoGui::handleRemoveNuclide( Wt::WWidget *w )
{
  if( !w )
    return;
  
  RelActAutoGuiNuclide *src_widget = dynamic_cast<RelActAutoGuiNuclide *>(w);
  assert( src_widget );

  if( !src_widget )
  {
    cerr << "Failed to cast WWidget to RelActAutoGuiNuclide!" << endl;
    assert( 0 );
    return;
  }
  
  bool found_widget = false;
  const int num_rel_effs = m_rel_eff_nuclides_menu->count();
  for( int rel_eff_index = 0; !found_widget && (rel_eff_index < num_rel_effs); ++rel_eff_index )
  {
    const vector<RelActAutoGuiNuclide *> src_widgets = getNuclideDisplays( rel_eff_index );
    const auto pos = std::find( begin(src_widgets), end(src_widgets), src_widget );
    if( pos != end(src_widgets) )
    {
      found_widget = true;
      break;
    }
  }//for( int rel_eff_index = 0; rel_eff_index < m_rel_eff_nuclides_menu->count(); ++rel_eff_index )
  
  if( !found_widget )
  {
    cerr << "Failed to find a RelActAutoGuiNuclide Widget to remove!" << endl;
    assert( 0 );
    return;
  }
  
  // Wt4: w's parent owns it via a unique_ptr (so `delete w` would double-free), and we are inside
  //  `w`'s own remove() signal emission - detach now, destroy after the emit unwinds.
  removeWidgetLater( w );

  for( int rel_eff_index = 0; rel_eff_index < num_rel_effs; ++rel_eff_index )
  {
    const vector<RelActAutoGuiNuclide *> src_widgets = getNuclideDisplays( rel_eff_index );
    for( RelActAutoGuiNuclide *src : src_widgets )
    {
      assert( src );
      if( src )
         src->updateAllowedConstraints();
    }//for( RelActAutoGuiNuclide * src : src_widgets )
  }//for( int rel_eff_index = 0; rel_eff_index < num_rel_effs; ++rel_eff_index )

  
  checkIfInUserConfigOrCreateOne( false );
  m_render_flags |= RenderActions::UpdateNuclidesPresent;
  m_render_flags |= RenderActions::UpdateCalculations;
  m_render_flags |= RenderActions::UpdateRefGammaLines;
  m_render_flags |= RenderActions::AddUndoRedoStep;

  scheduleRender();
}//void handleRemoveNuclide( Wt::WWidget *w )


void RelActAutoGui::startApplyFitEnergyCalToSpecFile()
{
  const bool fit_offset = (m_solution && m_solution->m_fit_energy_cal[0]);
  const bool fit_gain = (m_solution && m_solution->m_fit_energy_cal[1]);
  const bool has_dev_pairs = (m_solution && !m_solution->m_deviation_pair_offsets.empty());
  if( !fit_offset && !fit_gain && !has_dev_pairs )
    return;
  
  // Build the adjustments part of the message
  WString adjustments;
  bool printed_some = false;
  if( fit_offset )
  {
    double offset = -(m_solution->m_energy_cal_adjustments[0]/RelActCalcAuto::RelActAutoSolution::sm_energy_par_offset - 1.0)
                      * RelActCalcAuto::RelActAutoSolution::sm_energy_cal_multiple;
    adjustments += WString::tr("raag-add-energy-offset").arg(formatNumber(offset, 2));
    printed_some = true;
  }
  
  if( fit_gain )
  {
    double gain = -(m_solution->m_energy_cal_adjustments[1]/RelActCalcAuto::RelActAutoSolution::sm_energy_par_offset - 1.0)
                      * RelActCalcAuto::RelActAutoSolution::sm_energy_cal_multiple;
    adjustments += WString::tr(printed_some ? "raag-increase-gain-additional" : "raag-increase-gain-first")
                   .arg(formatNumber(gain, 5));
    printed_some = true;
  }//if( fit_gain )
  
  if( m_solution && (m_solution->m_fit_energy_cal.size() > 2) && m_solution->m_fit_energy_cal[2] )
  {
    double quad = -(m_solution->m_energy_cal_adjustments[2]/RelActCalcAuto::RelActAutoSolution::sm_energy_par_offset - 1.0)
                      * RelActCalcAuto::RelActAutoSolution::sm_energy_cal_multiple;
    adjustments += WString::tr(printed_some ? "raag-increase-quad-additional" : "raag-increase-quad-first")
                   .arg(formatNumber(quad, 5));
    printed_some = true;
  }//if( fit_gain )

  if( m_solution && !m_solution->m_deviation_pair_offsets.empty() )
  {
    const size_t num_dev_pairs = m_solution->m_deviation_pair_offsets.size();
    const size_t num_to_print = std::min( num_dev_pairs, size_t(4) );

    WString dev_pair_str = "[";
    for( size_t i = 0; i < num_to_print; ++i )
    {
      const double energy = m_solution->m_deviation_pair_offsets[i].first;
      const double offset = m_solution->m_deviation_pair_offsets[i].second;

      char buffer[64];
      snprintf( buffer, sizeof(buffer), "{%.1f,%.2f}", energy, offset );

      if( i > 0 )
        dev_pair_str += ", ";
      dev_pair_str += buffer;
    }

    if( num_dev_pairs > 4 )
      dev_pair_str += ",...";
    dev_pair_str += "]";

    adjustments += WString::tr( printed_some ? "raag-dev-pairs-additional" : "raag-dev-pairs-first" )
                   .arg( dev_pair_str );
    printed_some = true;
  }//if( deviation pairs )

  // Build the complete message
  const bool has_back = !!m_interspec->displayedHistogram(SpecUtils::SpectrumType::Background);
  const WString background_part = has_back ? WString::tr("raag-and-background") : WString();
  const WString files_part = has_back ? WString::tr("raag-files") : WString::tr("raag-file");
  
  const WString msg = WString::tr("raag-apply-energy-cal-msg")
                      .arg(adjustments)
                      .arg(background_part)
                      .arg(files_part);
  
  SimpleDialog *dialog = SimpleDialog::make( WString::tr("raag-apply-fit-energy-cal-title"), msg );
  WPushButton *yes = dialog->addButton( WString::tr("Yes"), WidgetUtils::ButtonRole::Affirm );
  dialog->addButton( WString::tr("No"), WidgetUtils::ButtonRole::Dismiss );
  yes->clicked().connect( this, &RelActAutoGui::applyFitEnergyCalToSpecFile );
}//void startApplyFitEnergyCalToSpecFile();


void RelActAutoGui::applyFitEnergyCalToSpecFile()
{
  // We will apply to currently displayed spectra; its too complicated to
  //  give the user all the options of what to apply it to, like the
  //  energy calibration tool
  //
  // Note: deliberately no `AddUndoRedoStep` - the energy calibration change is undone through the
  //  energy calibration tool.  The `scheduleRender()` at the end still re-baselines the undo state
  //  (see `captureGuiStateForUndo`), which matters because we also set `m_fit_energy_cal` to
  //  "no fit" here, and that IS part of the serialized state.
  //
  // If the shared energy-cal tool isn't currently open, make a temporary one (owned by `ownedTool`)
  //  just to apply the calibration; it is freed automatically when this function returns.
  std::unique_ptr<EnergyCalTool> ownedTool;
  EnergyCalTool *tool = nullptr;
  try
  {
    assert( m_solution->m_foreground );
    if( !m_solution || !m_solution->m_foreground )
      throw runtime_error( "Solution foreground not set???" );
    
    const auto orig_cal = m_solution->m_foreground->energy_calibration();
    assert( orig_cal && orig_cal->valid() );
    if( !orig_cal || !orig_cal->valid() )
      throw runtime_error( "Solution foreground energy calibration invalid???" );
    
    const size_t nchannel = orig_cal->num_channels();
    
    shared_ptr<const SpecUtils::EnergyCalibration> new_cal = m_solution->m_spectrum
                                      ? m_solution->m_spectrum->energy_calibration() : nullptr; // or m_solution->get_adjusted_energy_cal()
    
    assert( new_cal && new_cal->valid() );
    if( !new_cal || !new_cal->valid() ) //shouldnt ever happen
      throw runtime_error( "Updated energy calibration is invalid - not applying" );
    
    tool = m_interspec->energyCalTool();
    if( !tool )
    {
      ownedTool = std::make_unique<EnergyCalTool>( m_interspec, m_interspec->peakModel() );
      tool = ownedTool.get();
    }
    
    MeasToApplyCoefChangeTo fore, back;
    fore.meas = m_interspec->measurment(SpecUtils::SpectrumType::Foreground);
    fore.sample_numbers = m_interspec->displayedSamples(SpecUtils::SpectrumType::Foreground);
    const auto fore_dets = m_interspec->detectorsToDisplay(SpecUtils::SpectrumType::Foreground);
    fore.detectors = set<string>( begin(fore_dets), end(fore_dets) );
    
    back.meas = m_interspec->measurment(SpecUtils::SpectrumType::Background);
    back.sample_numbers = m_interspec->displayedSamples(SpecUtils::SpectrumType::Background);
    const auto back_dets = m_interspec->detectorsToDisplay(SpecUtils::SpectrumType::Background);
    back.detectors = set<string>( begin(back_dets), end(back_dets) );
    
    // Should we apply it to the secondary spectrum?
    
    vector<MeasToApplyCoefChangeTo> change_meas;
    if( fore.meas )
      change_meas.push_back( fore );
    if( back.meas )
      change_meas.push_back( back );
    
    if( change_meas.empty() ) // never expect to happe
      throw runtime_error( "Somehow invalid foreground or background SpecMeas?" );
    
    tool->applyCalChange( orig_cal, new_cal, change_meas, false );
    
    const WString background_part = back.meas ? WString::tr("raag-and-background-period") : WString();
    const WString msg = WString::tr("raag-energy-cal-updated").arg(background_part);
    
    passMessage( msg, WarningWidget::WarningMsgInfo );
    m_fit_energy_cal->setCurrentIndex( static_cast<int>(RelActCalcAuto::EnergyCalFitType::NoFit) );
  }catch( std::exception &e )
  {
    passMessage( WString::tr("raag-error-applying-energy-cal").arg(e.what()), WarningWidget::WarningMsgHigh );
  }// try / catch

  // `ownedTool` (if we created a temporary EnergyCalTool) is freed here as it goes out of scope.

  m_render_flags |= RenderActions::UpdateSpectra;
  m_render_flags |= RenderActions::UpdateCalculations;
  m_render_flags |= RenderActions::ChartToDefaultRange;
  scheduleRender();
}//void applyFitEnergyCalToSpecFile()


void RelActAutoGui::handleShowRefLines( const bool show )
{
  if( show == m_hide_ref_lines_item->isEnabled() )
    return;
  
  m_show_ref_lines_item->setHidden( show );
  m_hide_ref_lines_item->setHidden( !show );
  
  // We will use the enabled/disabled state to track which option
  //  the user wants.  The isHidden() state is affected by the popup
  //  menu status, so we cant use it.
  m_show_ref_lines_item->setDisabled( show );
  m_hide_ref_lines_item->setDisabled( !show );
  
  m_render_flags |= RenderActions::UpdateRefGammaLines;
  m_render_flags |= RenderActions::AddUndoRedoStep;
  scheduleRender();
}//void RelActAutoGui::handleShowRefLines()


void RelActAutoGui::handleShowBackground( const bool show )
{
  if( show != m_showing_background )
  {
    m_showing_background = show;
    m_show_background->setHidden( show );
    m_hide_background->setHidden( !show );

    try
    {
      UserPreferences::setPreferenceValue( "IsoByNucsShowBackground", show, m_interspec );
    } catch( std::exception & )
    {
      assert( 0 );
    }
  }//if( show != m_showing_background )

  const bool can_show = m_background && !m_background_subtract->isChecked();
  if( can_show == m_show_background->isDisabled() )
  {
    m_show_background->setDisabled( !can_show );
    m_hide_background->setDisabled( !can_show );
  }

  if( can_show )
  {
    m_render_flags |= RenderActions::UpdateShowHideBack;
    m_render_flags |= RenderActions::AddUndoRedoStep;
    scheduleRender();
  }
}//void handleShowBackground( const bool show )


void RelActAutoGui::setPeaksToForeground()
{
  assert( m_solution && !m_solution->m_fit_peaks_in_spectrums_cal.empty() );
  if( !m_solution || m_solution->m_fit_peaks_in_spectrums_cal.empty() )
  {
    SimpleDialog *dialog = SimpleDialog::make( WString::tr("raag-cant-continue"), WString::tr("raag-no-peaks-in-solution") );
    dialog->addButton( WString::tr("Close"), WidgetUtils::ButtonRole::Dismiss );
    return;
  }//if( no solution peaks )
  
  const std::shared_ptr<PeakModel> peak_model = m_interspec->peakModel();
  assert( peak_model );
  if( !peak_model )
    return;
  
  SimpleDialog *dialog = SimpleDialog::make( "Use peaks with foreground?", "" );
  dialog->addStyleClass( "SetToPeaksDialog" );
  WText *message = dialog->contents()->addNew<WText>( WString::tr("raag-peaks-uncert-based-on-fit") );
  message->addStyleClass( "content" );
  message->setInline( false );

  SwitchCheckbox *replace_or_add = nullptr;
  const vector<PeakDef> previous_peaks = peak_model->peakVec();
  if( !previous_peaks.empty() )
  {
    WContainerWidget *holder = dialog->contents()->addNew<WContainerWidget>();
    holder->addStyleClass( "AddOrReplaceSwitchRow" );

    replace_or_add = holder->addNew<SwitchCheckbox>( "Add peaks", "Replace peaks" );
    replace_or_add->setChecked( true ); //Make "Replace peaks" the default answer
  }//if( we have peaks )

  WContainerWidget *refit_holder = dialog->contents()->addNew<WContainerWidget>();
  refit_holder->addStyleClass( "AddOrReplaceRefitRow" );
  WCheckBox *refit_peaks = refit_holder->addNew<WCheckBox>( WString::tr("raag-refit-peaks") );
  
  const bool showToolTips = UserPreferences::preferenceValue<bool>( "ShowTooltips", InterSpec::instance() );
  const char *tooltip = 
  "When checked, peaks will be refit without the constraints of the relative efficiency curve,"
  " expected branching ratios, or FWHM constraints from other ROIs.<br/>"
  "Peaks that are within 0.53 FWHM (1.25 sigma) of each other will be merged together.<br/>"
  "  Peak mean, FWHM, and continuums will be refit, with usually peak means limited to be changed"
  " by no more than 0.11 times the peak FWHM, but if this fails,"
  " then the limit may be increased to 0.21 times the peak FWHM. <br/>"
  "Fit peak amplitudes may also be limits in how much can be changed from the relative efficiency"
  " peak amplitude, so you may need to manually refit some peaks again.<br/>";
  HelpSystem::attachToolTipOn( refit_holder, tooltip, showToolTips );
  
  
  dialog->addButton( "No", WidgetUtils::ButtonRole::Dismiss );
  WPushButton *yes = dialog->addButton( "Yes", WidgetUtils::ButtonRole::Affirm );
  
  
  const vector<PeakDef> solution_peaks = m_solution->m_fit_peaks_in_spectrums_cal;
  std::shared_ptr<const DetectorPeakResponse> ana_drf = m_solution->m_drf;
  
  if( m_solution->m_options.energy_cal_type != RelActCalcAuto::EnergyCalFitType::NoFit )
  {
    // The fit peaks have already been adjusted for energy calibration, so I dont
    //  think we need to update them here
  }//if( fitting energy cal )
  
  yes->clicked().connect( this, [solution_peaks, replace_or_add, refit_peaks, ana_drf](){
    // Must be the first thing we do: it snapshots the foreground peaks now, and records a single
    //  undo step when it goes out of scope - without it, "Replace peaks" below would destroy the
    //  users existing peaks irrecoverably.
    UndoRedoManager::PeakModelChange peak_undo_creator;

    const bool replace_peaks = (!replace_or_add || replace_or_add->isChecked());

    InterSpec *interpsec = InterSpec::instance();
    assert( interpsec );
    if( !interpsec )
      return;
    
    shared_ptr<const SpecUtils::Measurement> foreground = interpsec->displayedHistogram(SpecUtils::SpectrumType::Foreground);
    
    vector<PeakDef> final_peaks;
    if( foreground && refit_peaks->isChecked() )
    {
      map< shared_ptr<const PeakContinuum>,vector<shared_ptr<const PeakDef>> > rois;
     
      for( const PeakDef &peak : solution_peaks )
        rois[peak.continuum()].push_back( make_shared<PeakDef>(peak) );
      
      
      vector<shared_ptr<const PeakDef>> solution_peaks_ptrs;
      for( const PeakDef &p : solution_peaks )
        solution_peaks_ptrs.push_back( make_shared<const PeakDef>(p) );
      shared_ptr<const PeakFitDetPrefs> fitPrefs;
      shared_ptr<const SpecMeas> specmeas = interpsec->measurment( SpecUtils::SpectrumType::Foreground );
      if( specmeas )
        fitPrefs = specmeas->peakFitDetPrefs();
      if( !fitPrefs && ana_drf )
        fitPrefs = ana_drf->peakFitDetPrefs();
      if( !fitPrefs )
      {
        auto prefs = make_shared<PeakFitDetPrefs>();
        prefs->m_det_type = PeakFitUtils::coarse_resolution_from_peaks( solution_peaks_ptrs );
        fitPrefs = prefs;
      }

      // Prefs default to an Unknown type, to be classified when used.
      const PeakFitUtils::CoarseResolutionType resType
                    = (fitPrefs->m_det_type != PeakFitUtils::CoarseResolutionType::Unknown)
                      ? fitPrefs->m_det_type
                      : PeakFitUtils::coarse_resolution_from_peaks( solution_peaks_ptrs );

      vector< vector<shared_ptr<const PeakDef>> > fit_peaks( rois.size() );

      SpecUtilsAsync::ThreadPool pool;
      size_t roi_num = 0;
      for( const auto &cont_peaks : rois )
      {
        const vector<shared_ptr<const PeakDef>> *peaks = &(cont_peaks.second);

        pool.post( [&fit_peaks, roi_num, foreground, peaks, ana_drf, fitPrefs, resType](){
          
          // If two peaks are near each other, we wont be able to resolve them in the fit,
          //  so just get rid of the smaller amplitude peak
          vector<shared_ptr<const PeakDef>> peaks_to_filter = *peaks;
          std::sort( begin(peaks_to_filter), end(peaks_to_filter),
                []( const shared_ptr<const PeakDef> &lhs, const shared_ptr<const PeakDef> &rhs ) -> bool {
            if( (lhs->type() != PeakDef::GaussianDefined) 
               || (rhs->type() != PeakDef::GaussianDefined) )
            {
              return (lhs->type() < rhs->type());
            }
            return lhs->amplitude() > rhs->amplitude();
          } ); //sort(...)
          
          
          vector<shared_ptr<const PeakDef>> peaks_to_refit;
          for( const auto &to_add : peaks_to_filter )
          {
            if( to_add->type() != PeakDef::GaussianDefined )
            {
              peaks_to_refit.push_back( to_add );
              continue;
            }
            
            bool keep = true;
            for( const auto &already_added : peaks_to_refit )
            {
              if( already_added->type() != PeakDef::GaussianDefined )
                continue;
              
              // Using the default value of ShieldingSourceFitOptions::photopeak_cluster_sigma,
              //  1.25, to decide if we should keep this peak or not
              if( fabs(to_add->mean() - already_added->mean()) < 1.25*already_added->sigma() )
              {
                keep = false;
                break;
              }
            }//for( const auto &already_added : peaks_to_refit )
            
            if( keep )
              peaks_to_refit.push_back( to_add );
          }//for( const auto &to_add : peaks_to_filter )
          
          std::sort( begin(peaks_to_refit), end(peaks_to_refit), &PeakDef::lessThanByMeanShrdPtr );
          
          WFlags<PeakFitLM::PeakFitLMOptions> fit_options;
          fit_options |= PeakFitLM::PeakFitLMOptions::MediumRefinementOnly; //Arbitrary
          
          fit_peaks[roi_num] = refitPeaksThatShareROI( foreground, ana_drf, peaks_to_refit, resType, fit_options );
          
          if( fit_peaks[roi_num].size() != peaks_to_refit.size() )
          {
            cout << "refitPeaksThatShareROI gave " << fit_peaks[roi_num].size() << " peaks, while"
            << " we wanted " << peaks->size() << ", will try fitPeaksInRange(...)" << endl;
            vector<PeakDef> input_peaks;
            for( const auto &p : peaks_to_refit )
              input_peaks.push_back( *p );
            
            const double lx = input_peaks.front().lowerX();
            const double ux = input_peaks.front().upperX();
            
            const double ncausality = 10;
            const double stat_threshold = 0.5;
            const double hypothesis_threshold = -1.0;
            Wt::WFlags<PeakFitLM::PeakFitLMOptions> fit_options;
            fit_options |= PeakFitLM::PeakFitLMOptions::SmallRefinementOnly; //THe peaks should be pretty close, so we'll only allow small changes to mean, so we dont fit into someunrelated peak...
            
            const vector<PeakDef> retry_peak = fitPeaksInRange( lx, ux, ncausality, stat_threshold,
                                                          hypothesis_threshold, input_peaks,
                                                          foreground, fit_options, resType );
            
            if( (retry_peak.size() == peaks_to_refit.size())
               || (fit_peaks[roi_num].empty() && !retry_peak.empty()) )
            {
              // This is *usually* the case
              fit_peaks[roi_num].clear();
              for( const auto &p : retry_peak )
                fit_peaks[roi_num].push_back( make_shared<PeakDef>(p) );
            }else if( !fit_peaks[roi_num].empty() )
            {
              // Maybe a peak became insignificant or something, just go with it
            }else
            {
              cerr << "fitPeaksInRange(...) also failed us, giving " << retry_peak.size()
              << " peaks when we wanted " << peaks_to_refit.size()
              << ", will just use Rel. Eff. peaks." << endl;
              fit_peaks[roi_num] = *peaks;
            }//if( retry_peak.size() == peaks->size() ) / else
          }//if( fit_peaks[roi_num].size() != peaks->size() )
        } );
        
        ++roi_num;
      }//for( auto &cont_peaks : rois )

      pool.join();
      
      for( const auto &pvec : fit_peaks )
      {
        for( const auto &p : pvec )
          final_peaks.push_back( *p );
      }
      std::sort( begin(final_peaks), end(final_peaks), &PeakDef::lessThanByMean );
    }else
    {
      final_peaks = solution_peaks;
    }
    
    const std::shared_ptr<PeakModel> peak_model = interpsec->peakModel();
    assert( peak_model );
    if( !peak_model )
      return;

    if( replace_peaks )
      peak_model->setPeaks( final_peaks );
    else
      peak_model->addPeaks( final_peaks );

    // Potential TODO: we could do something more sophisticated when adding peaks - kinda merge
    //  them like we do when we do a peak search, see the `PeakSelectorWindow` class constructor
    //  for how its done there
  } );
  
}//void setPeaksToForeground()


void RelActAutoGui::handleRelEffModelOptionsChanged( RelActAutoGuiRelEffOptions *curve )
{
  // Check if we need to keep the Physical Models external shieldings in sync.
  if( curve && (curve->rel_eff_eqn_form() == RelActCalc::RelEffEqnForm::FramPhysicalModel) )
  {
    const int num_rel_eff_curves = m_rel_eff_opts_menu->count();
    
    for( int i = 0; i < num_rel_eff_curves; ++i )
    {
      RelActAutoGuiRelEffOptions *options = getRelEffCurveOptions(i);
      assert( options );
      if( options && (options != curve)
         && (options->rel_eff_eqn_form() == RelActCalc::RelEffEqnForm::FramPhysicalModel) )
      {
        if( curve->physModelSameExtShieldAllCurves() )
          options->update_external_atten_shield_widget( curve->externalAttenWidgets() );
        if( curve->physModelSameCorrFcnOnAllCurves() )
          options->setPhysModelCorr( curve->phys_model_corr() );
      }
    }//for( int i = 0; i < num_rel_eff_curves; ++i )
  }//if( we need to make sure to keep external shieldings in sync )
  
  checkIfInUserConfigOrCreateOne( false );
  m_render_flags |= RenderActions::UpdateCalculations;
  m_render_flags |= RenderActions::AddUndoRedoStep;
  scheduleRender();
}//void handleRelEffModelOptionsChanged()



void RelActAutoGui::handleDetectorChange()
{
  // We could sometimes get away with not updating calculations if we arent using a physical model,
  //  but I think having the detectors FWHM may slightly impact the auto-search peaks (not 100% sure),
  //  so we'll just always refresh calculations on detector changes.
  //
  // Note: deliberately no `AddUndoRedoStep` - the DRF is not part of the serialized state, and
  //  changing it is undone through the detector widget itself.

  m_cached_drf = nullptr;
  m_cached_all_peaks.clear();

  // The detector's prefs give the starting values of skew parameters the spectrum's prefs do not.
  if( skewFromPeakFitPrefs() )
  {
    showInheritedSkew();
    updateSkewControlsEnabled();
  }

  m_render_flags |= RenderActions::UpdateCalculations;
  m_render_flags |= RenderActions::UpdateRefGammaLines;

  scheduleRender();
}//void RelActAutoGui::handleDetectorChange()


void RelActAutoGui::handleAddRelEffCurve()
{ 
  assert( m_rel_eff_opts_menu->count() == m_rel_eff_nuclides_menu->count() );
  assert( m_rel_eff_nuclides_menu->currentIndex() == m_rel_eff_opts_menu->currentIndex() );

  set<string> existing_curve_names;
  for( int index = 0; index < m_rel_eff_opts_menu->count(); ++index )
  {
    WMenuItem *this_item = m_rel_eff_opts_menu->itemAt( index );
    existing_curve_names.insert( this_item->text().toUTF8() );
  }

  string name;
  for( int index = 0; index < 10; ++index )
  {
    name = "Curve " + std::to_string(index);
    if( !existing_curve_names.count(name) )
      break;
  }

  // First we'll add the curve to the RelEffCurveOptsMenu/Stack
  auto rel_eff_curve_owner = std::make_unique<RelActAutoGuiRelEffOptions>( this, WString::fromUTF8(name) );
  RelActAutoGuiRelEffOptions *rel_eff_curve = rel_eff_curve_owner.get();
  auto item_owner = std::make_unique<WMenuItem>( WString::fromUTF8(name), std::move(rel_eff_curve_owner), ContentLoading::Eager );
  WMenuItem *item = item_owner.get();
  m_rel_eff_opts_menu->addItem( std::move(item_owner) );
  assert( item->contents() == static_cast<WWidget *>(rel_eff_curve) );
  
  // When outside the link area is clicked, the item doesnt get selected, so we'll work around this.
  item->clicked().connect( this, [this,item](){
    m_rel_eff_opts_menu->select( item );
    item->triggered().emit( item );
  } );

  rel_eff_curve->addRelEffCurve().connect( this, &RelActAutoGui::handleAddRelEffCurve );
  rel_eff_curve->delRelEffCurve().connect( this, [this]( RelActAutoGuiRelEffOptions *a1 ){
    handleDelRelEffCurve( a1 );
  } );
  rel_eff_curve->nameChanged().connect( this, &RelActAutoGui::handleRelEffCurveNameChanged );
  rel_eff_curve->optionsChanged().connect( this, [this]( RelActAutoGuiRelEffOptions *a1 ){
    handleRelEffModelOptionsChanged( a1 );
  } );
  rel_eff_curve->equationTypeChanged().connect( this, [this]( RelActAutoGuiRelEffOptions *a1 ){
    handleRelEffEqnTypeChanged( a1 );
  } );
  rel_eff_curve->sameCorrFcnOnAllCurvesChanged().connect( this, [this]( RelActAutoGuiRelEffOptions *a1 ){
    handleSameCorrFcnOnAllCurvesChanged( a1 );
  } );
  rel_eff_curve->sameExternalShieldingChanged().connect( this, [this]( RelActAutoGuiRelEffOptions *a1 ){
    handleSameExtShieldingOnAllCurvesChanged( a1 );
  } );

  rel_eff_curve->shieldedByOtherCurvesChanged().connect( this, [this]( RelActAutoGuiRelEffOptions *a1 ){
    handleShieldedByOtherCurvesChanged( a1 );
  } );

  rel_eff_curve->shieldingCurveToggled().connect( this,
    [this]( RelActAutoGuiRelEffOptions *a1, const RelActAutoGuiRelEffOptions *a2, const bool a3 ){
      handleShieldingCurveToggled( a1, a2, a3 );
  } );

  const bool single_curve = (m_rel_eff_opts_menu->count() == 1);

  m_rel_eff_opts_menu->setHidden( single_curve );
  m_rel_eff_nuclides_menu->setHidden( single_curve );

  for( int index = 0; index < m_rel_eff_opts_menu->count(); ++index )
  {
    WMenuItem *this_item = m_rel_eff_opts_menu->itemAt( index );
    RelActAutoGuiRelEffOptions *this_curve = dynamic_cast<RelActAutoGuiRelEffOptions *>( this_item->contents() );
    assert( this_curve );
    if( this_curve )
      this_curve->setIsOnlyOneRelEffCurve( single_curve );
  }


  // Now we'll add the nuclides to the RelEffNuclidesMenu/Stack
  auto nuclides_content_owner = std::make_unique<WContainerWidget>();
  WContainerWidget *nuclides_content = nuclides_content_owner.get();
  nuclides_content->addStyleClass( "EnergyNucContent" );

  auto nuc_item_owner = std::make_unique<WMenuItem>( WString::fromUTF8(name), std::move(nuclides_content_owner), ContentLoading::Eager );
  WMenuItem *nuc_item = nuc_item_owner.get();
  m_rel_eff_nuclides_menu->addItem( std::move(nuc_item_owner) );
  assert( nuc_item->contents() == static_cast<WWidget *>(nuclides_content) );


  assert( m_rel_eff_opts_menu->count() == m_rel_eff_nuclides_menu->count() );
  
  //const bool was_blocked = m_rel_eff_opts_menu->itemSelected().isBlocked();
  //m_rel_eff_opts_menu->itemSelected().setBlocked( true );
  //m_rel_eff_nuclides_menu->itemSelected().setBlocked( true );
  
  m_rel_eff_opts_menu->select( item );
  m_rel_eff_nuclides_menu->select( nuc_item );
  
  //m_rel_eff_opts_menu->itemSelected().setBlocked( was_blocked );
  //m_rel_eff_nuclides_menu->itemSelected().setBlocked( was_blocked );
  
  assert( m_rel_eff_nuclides_menu->currentIndex() == m_rel_eff_opts_menu->currentIndex() );

  // Update the UI based on the number of physical model curves
  updateMultiPhysicalModelUI( nullptr, rel_eff_curve );

  m_render_flags |= RenderActions::UpdateCalculations;
  m_render_flags |= RenderActions::UpdateRefGammaLines;
  m_render_flags |= RenderActions::AddUndoRedoStep;

  scheduleRender();
}//void handleAddRelEffCurve( RelActAutoGuiRelEffOptions *curve )


void RelActAutoGui::handleDelRelEffCurve( RelActAutoGuiRelEffOptions *curve )
{
  assert( m_rel_eff_opts_menu->count() == m_rel_eff_nuclides_menu->count() );
  assert( m_rel_eff_nuclides_menu->currentIndex() == m_rel_eff_opts_menu->currentIndex() );

  assert( curve );
  if( !curve )
    return;

  assert( m_rel_eff_opts_menu->count() > 1 ); 
  if( m_rel_eff_opts_menu->count() <= 1 )
    return;

  int index_to_remove = 0;
  WMenuItem *item = nullptr;
  for( int index = 0; !item && (index < m_rel_eff_opts_menu->count()); ++index )
  {
    WMenuItem *this_item = m_rel_eff_opts_menu->itemAt( index );
    if( this_item->contents() == curve )
    {
      item = this_item;
      index_to_remove = index;
    }
  }
  
  assert( item );
  if( !item )
    return;

  // Wt4: removeItem() returns a unique_ptr owning the item AND (via the item) its contents `curve`.
  //  We are inside `curve`'s own delRelEffCurve() signal emission, so destroying it synchronously
  //  would free the emitting signal (use-after-free) - detach now, defer destruction past the emit.
  //  (An explicit `delete curve` would also double-free.)
  {
    WidgetUtils::destroyLater( m_rel_eff_opts_menu->removeItem( item ) );
  }

  // Options that refer to curves by index, but there are no inputs for
  remove_curve_index( m_options_without_input, static_cast<size_t>(index_to_remove) );

  WMenuItem *nuc_item = m_rel_eff_nuclides_menu->itemAt( index_to_remove );
  assert( nuc_item );
  if( nuc_item )
  {
    assert( dynamic_cast<WContainerWidget *>( nuc_item->contents() ) );

    // Wt4: removeItem() owns the item and its contents (nuc_content); defer its destruction too, to
    //  match the opts item above (explicit deletes would double-free).
    {
      WidgetUtils::destroyLater( m_rel_eff_nuclides_menu->removeItem( nuc_item ) );
    }
    nuc_item = nullptr;
  }

  assert( m_rel_eff_opts_menu->count() == m_rel_eff_nuclides_menu->count() );
  assert( m_rel_eff_nuclides_menu->currentIndex() == m_rel_eff_opts_menu->currentIndex() );
  if( m_rel_eff_opts_menu->count() != m_rel_eff_nuclides_menu->count() )
    throw logic_error( "Different number of Rel. Eff. curves options, and groups of nuclides." );
  
  const bool single_curve = (m_rel_eff_opts_menu->count() == 1);
  m_rel_eff_opts_menu->setHidden( single_curve );
  m_rel_eff_nuclides_menu->setHidden( single_curve );
  
  for( int index = 0; index < m_rel_eff_opts_menu->count(); ++index )
  {
    WMenuItem *this_item = m_rel_eff_opts_menu->itemAt( index );
    RelActAutoGuiRelEffOptions *this_curve = dynamic_cast<RelActAutoGuiRelEffOptions *>( this_item->contents() );
    assert( this_curve );
    if( this_curve )
      this_curve->setIsOnlyOneRelEffCurve( single_curve );
  }

  m_rel_eff_opts_menu->select( -1 );
  m_rel_eff_nuclides_menu->select( -1 );
  
  m_rel_eff_opts_menu->select( m_rel_eff_opts_menu->count() - 1 );
  m_rel_eff_nuclides_menu->select( m_rel_eff_nuclides_menu->count() - 1 );
  
  // Update the UI based on the number of physical model curves
  updateMultiPhysicalModelUI( nullptr, nullptr );
  
  m_render_flags |= RenderActions::UpdateCalculations;
  m_render_flags |= RenderActions::UpdateRefGammaLines;
  m_render_flags |= RenderActions::AddUndoRedoStep;

  scheduleRender();
}//void handleDelRelEffCurve( RelActAutoGuiRelEffOptions *curve )


void RelActAutoGui::handleRelEffCurveNameChanged( RelActAutoGuiRelEffOptions *curve, const Wt::WString &name )
{
  assert( m_rel_eff_opts_menu->count() == m_rel_eff_nuclides_menu->count() );
  assert( m_rel_eff_nuclides_menu->currentIndex() == m_rel_eff_opts_menu->currentIndex() );

  assert( curve );
  if( !curve )
    return;

  assert( curve->name() == name );
  
  int changed_index = 0;
  WMenuItem *item = nullptr;
  for( int index = 0; !item && (index < m_rel_eff_opts_menu->count()); ++index )
  {
    WMenuItem *this_item = m_rel_eff_opts_menu->itemAt( index );
    if( this_item->contents() == curve )
    {
      item = this_item;
      changed_index = index;
    }
  }
  
  assert( item );
  if( !item )
    return;

  item->setText( name );

  WMenuItem *nuc_changed_item = m_rel_eff_nuclides_menu->itemAt( changed_index );
  assert( nuc_changed_item );
  if( nuc_changed_item )
    nuc_changed_item->setText( name );

  // Update the curve names next to the "Shielded by other curves" checkboxes.
  //  Note: when loading a config, `RelActAutoGuiRelEffOptions::setRelEffCurveInput(...)` emits the name change before
  //  setting the curve's equation type (and later curves may not be set yet), so this rebuild may see stale curve types;
  //  `setCalcOptionsGui(...)` and `updateFromCalc(...)` rebuild, and re-apply the shielding selections, once all curves
  //  are set.
  updateMultiPhysicalModelUI( nullptr, nullptr );

  m_render_flags |= RenderActions::UpdateCalculations;
  m_render_flags |= RenderActions::AddUndoRedoStep;
  scheduleRender();
}//void handleRelEffCurveNameChanged( RelActAutoGuiRelEffOptions *curve, const Wt::WString &name )


void RelActAutoGui::handleRelEffCurveOptionsSelected()
{
  assert( m_rel_eff_opts_menu->count() == m_rel_eff_nuclides_menu->count() );

  if( m_rel_eff_opts_menu->count() != m_rel_eff_nuclides_menu->count() )
    throw logic_error( "Different number of Rel. Eff. curves options, and groups of nuclides." );
  
  int index = m_rel_eff_opts_menu->currentIndex();
  assert( index >= 0 );
  if( index < 0 )
    index = 0;

  m_rel_eff_nuclides_menu->select( index );
}//void handleRelEffCurveOptionsSelected()


void RelActAutoGui::handleRelEffNuclidesSelected()
{
  assert( m_rel_eff_opts_menu->count() == m_rel_eff_nuclides_menu->count() );

  if( m_rel_eff_opts_menu->count() != m_rel_eff_nuclides_menu->count() )
    throw logic_error( "Different number of Rel. Eff. curves options, and groups of nuclides." );
  
  int index = m_rel_eff_nuclides_menu->currentIndex();
  assert( index >= 0 );
  if( index < 0 )
    index = 0;

  m_rel_eff_opts_menu->select( index );
}//void handleRelEffNuclidesSelected()



Wt::Signal<> &RelActAutoGui::calculationStarted()
{
  return m_calc_started;
}

Wt::Signal<> &RelActAutoGui::calculationSuccessful()
{
  return m_calc_successful;
}


Wt::Signal<> &RelActAutoGui::calculationFailed()
{
  return m_calc_failed;
}


Signal<shared_ptr<const RelActCalcAuto::RelActAutoSolution> > &RelActAutoGui::solutionUpdated()
{
  return m_solution_updated;
}


void RelActAutoGui::addDownloadAndUploadLinks( Wt::WContainerWidget *parent )
{
  if( !parent )
    return;

  const bool isPhone = m_interspec && m_interspec->isPhone();
  const char * const html_label_key = isPhone ? "raag-html-report-short" : "raag-html-report";
  const char * const xml_label_key  = isPhone ? "raag-xml-config-short"  : "raag-xml-config";

#if( BUILD_AS_OSX_APP || IOS )
  WLink html_lnk( m_html_download_rsc );
  html_lnk.setTarget( LinkTarget::NewWindow );
  WAnchor *btn = parent->addNew<WAnchor>( html_lnk );
  btn->setStyleClass( "LinkBtn DownloadLink RelActDownload" );
  btn->setText( WString::tr(html_label_key) );
#else
  WPushButton *btn = parent->addNew<WPushButton>();
  btn->setIcon( "InterSpec_resources/images/download_small.svg" );
  {
    WLink html_lnk( m_html_download_rsc );
    html_lnk.setTarget( LinkTarget::NewWindow );
    btn->setLink( html_lnk );
  }
  btn->setStyleClass( "LinkBtn DownloadBtn RelActDownload" );

  btn->setText( WString::tr(html_label_key) );
#endif

  m_calc_started.connect( btn, &WWidget::disable );
  m_calc_failed.connect( btn, &WWidget::disable );
  m_calc_successful.connect( btn, &WWidget::enable );

#if( BUILD_AS_OSX_APP || IOS )
  {
    WLink xml_lnk( m_xml_download_rsc );
    xml_lnk.setTarget( LinkTarget::NewWindow );
    WAnchor *xmlbtn = parent->addNew<WAnchor>( xml_lnk );
    xmlbtn->setStyleClass( "LinkBtn DownloadLink RelActDownload" );
    xmlbtn->setText( WString::tr(xml_label_key) );
  }
#else
  WPushButton *xmlbtn = parent->addNew<WPushButton>( WString::tr(xml_label_key) );
  xmlbtn->setIcon( "InterSpec_resources/images/download_small.svg" );
  {
    WLink xml_lnk( m_xml_download_rsc );
    xml_lnk.setTarget( LinkTarget::NewWindow );
    xmlbtn->setLink( xml_lnk );
  }
  xmlbtn->setStyleClass( "LinkBtn DownloadBtn RelActDownload" );
#endif

  // TODO: add XML upload...
  WPushButton *uploadbtn = parent->addNew<WPushButton>();
  uploadbtn->setIcon( "InterSpec_resources/images/upload_small.svg" );
  uploadbtn->setStyleClass( "LinkBtn UploadBtn RelActDownload" );
  uploadbtn->clicked().connect( this, &RelActAutoGui::handleRequestToUploadXmlConfig );
}//void addDownloadAndUploadLinks( Wt::WContainerWidet *parent )


void RelActAutoGui::handleRequestToUploadXmlConfig()
{
  SimpleDialog *dialog = SimpleDialog::make();
  WPushButton *closeButton = dialog->addButton( WString::tr("Cancel"), WidgetUtils::ButtonRole::Dismiss );
  (void)closeButton;
  dialog->contents()->setLayout( std::make_unique<WGridLayout>() );
  WGridLayout *stretcher = static_cast<WGridLayout *>( dialog->contents()->layout() );
  stretcher->setContentsMargins( 0, 0, 0, 0 );
  dialog->contents()->setOverflow( Overflow::Visible,
                                  Wt::Orientation::Horizontal | Wt::Orientation::Vertical );
  WText *title = stretcher->addWidget( std::make_unique<WText>( WString::tr("raag-import-xml-config-title") ), 0, 0 );
  title->addStyleClass( "title" );

  WText *t = stretcher->addWidget( std::make_unique<WText>( WString::tr("raag-select-isotopics-xml-file") ),
                                   stretcher->rowCount(), 0,
                                   AlignmentFlag::Center | AlignmentFlag::Middle );
  t->setTextAlignment( Wt::AlignmentFlag::Center );

  WFileUpload *upload = stretcher->addWidget( std::make_unique<WFileUpload>(),
                                              stretcher->rowCount(), 0,
                                              AlignmentFlag::Center | AlignmentFlag::Middle );
  upload->fileTooLarge().connect( this, [=](){
    dialog->contents()->clear();
    dialog->footer()->clear();

    WPushButton *closeButton2 = dialog->addButton( WString::tr("Close"), WidgetUtils::ButtonRole::Dismiss );
    (void)closeButton2;
    dialog->contents()->setLayout( std::make_unique<WGridLayout>() );
    WGridLayout *inner_stretcher = static_cast<WGridLayout *>( dialog->contents()->layout() );
    inner_stretcher->setContentsMargins( 0, 0, 0, 0 );
    WText *inner_title = inner_stretcher->addWidget( std::make_unique<WText>( WString::tr("raag-file-too-large-title") ), 0, 0 );
    inner_title->addStyleClass( "title" );
  } );

  upload->changed().connect( upload, &WFileUpload::upload );
  upload->uploaded().connect( this, [this,dialog,upload](){

    unique_ptr<rapidxml::file<char>> input_file; // define file out here to keep in scope for catch

    try
    {
      const string xml_path = upload->spoolFileName();

      const size_t filesize = SpecUtils::file_size( xml_path );
      if( filesize > 50 * 1024 * 1024 )
        throw runtime_error( "Uploaded file is too large (max 50 MB)." );

      input_file.reset( new rapidxml::file<char>( xml_path.c_str() ) );
      rapidxml::xml_document<char> doc;
      doc.parse<rapidxml::parse_trim_whitespace>( input_file->data() );

      setGuiStateFromXml( &doc );
    }catch( rapidxml::parse_error &e )
    {
      string msg = "Error parsing config XML: " + string(e.what());
      const char * const position = e.where<char>();
      if( position && *position )
      {
        const char *end_pos = position;
        for( size_t i = 0; (*end_pos) && (i < 80); ++i )
          end_pos += 1;
        msg += "<br />&nbsp;&nbsp;At: " + std::string(position, end_pos);
      }//if( position )

      passMessage( msg, WarningWidget::WarningMsgHigh );
    }catch( std::exception &e )
    {
      passMessage( WString::tr("raag-error-loading-xml-config").arg(e.what()), WarningWidget::WarningMsgHigh );
    }//try / cat to read the XML

    dialog->accept();

    //wApp->doJavaScript( "$('.Wt-dialogcover').hide();" ); // JIC
    //dialog->done( Wt::DialogCode::Accepted );
  } );

  InterSpec *interspec = InterSpec::instance();
  if( interspec && !interspec->isPhone() )
  {
    t = stretcher->addWidget( std::make_unique<WText>( WString::tr("raag-drag-drop-note") ),
                              stretcher->rowCount(), 0,
                              AlignmentFlag::Center | AlignmentFlag::Middle );
    t->setTextAlignment( Wt::AlignmentFlag::Center );
  }
  
  /*
   //In case we want to use AuxWindow instead of SimpleDialog
   AuxWindow *window = AuxWindow::make( "Import CALp file",
   (AuxWindowProperties::IsModal
   | AuxWindowProperties::PhoneNotFullScreen
   | AuxWindowProperties::DisableCollapse
   | AuxWindowProperties::SetCloseable) );
   
   //...
   
   window->rejectWhenEscapePressed();
   window->show();
   window->resizeToFitOnScreen();
   window->centerWindow();
   
   WPushButton *close = window->addCloseButtonToFooter( WString::tr("Cancel") );
   close->clicked().connect( window, [window](){ window->hide(); } );

   window->finished().connect( window, [window](){ AuxWindow::deleteAuxWindow( window ); } );

   // TODO: add link to relevant section of documentation
   //AuxWindow::addHelpInFooter( window->footer(), "energy-cal-CALp" );
   */
}//void handleRequestToUploadXmlConfig();


RelActAutoGuiRelEffOptions *RelActAutoGui::getRelEffCurveOptions( const int index )
{
  assert( m_rel_eff_opts_menu );
  assert( index >= 0 );
  assert( index < m_rel_eff_opts_menu->count() );
  if( (index < 0) || (index >= m_rel_eff_opts_menu->count()) )
    return nullptr;
    
  Wt::WMenuItem * const item = m_rel_eff_opts_menu->itemAt( index );
  assert( item );
  if( !item )
    return nullptr;
  
  WWidget * const contents = item->contents();
  assert( contents );
  if( !contents )
    return nullptr;
  
  RelActAutoGuiRelEffOptions *ptr = dynamic_cast<RelActAutoGuiRelEffOptions *>( contents );
  if( !ptr )
    throw runtime_error( "Failed to cast to RelActAutoGuiRelEffOptions" );

  return ptr;
}//RelActAutoGuiRelEffOptions *RelActAutoGui::getRelEffCurveOptions( const size_t index )


const RelActAutoGuiRelEffOptions *RelActAutoGui::getRelEffCurveOptions( const int index ) const
{
  assert( m_rel_eff_opts_menu );
  assert( index >= 0 );
  assert( index < m_rel_eff_opts_menu->count() );
  if( (index < 0) || (static_cast<int>(index) >= m_rel_eff_opts_menu->count()) )
    return nullptr;
  
  Wt::WMenuItem * const item = m_rel_eff_opts_menu->itemAt( index );
  assert( item );
  if( !item )
    return nullptr;
  
  const WWidget * const contents = item->contents();
  assert( contents );
  if( !contents )
    return nullptr;
  
  const RelActAutoGuiRelEffOptions * const ptr = dynamic_cast<const RelActAutoGuiRelEffOptions *>( contents );
  if( !ptr )
    throw runtime_error( "Failed to cast to RelActAutoGuiRelEffOptions" );

  return ptr;
}//RelActAutoGuiRelEffOptions *RelActAutoGui::getRelEffCurveOptions( const size_t index )


std::vector<RelActAutoGuiNuclide *> RelActAutoGui::getNuclideDisplays( const int rel_eff_curve_index )
{
  assert( rel_eff_curve_index >= 0 );
  assert( rel_eff_curve_index < m_rel_eff_nuclides_menu->count() );
  if( (rel_eff_curve_index < 0) || (rel_eff_curve_index >= m_rel_eff_nuclides_menu->count()) )
    return {};

  WMenuItem *this_item = m_rel_eff_nuclides_menu->itemAt( rel_eff_curve_index );
  WContainerWidget *this_content = dynamic_cast<WContainerWidget *>( this_item->contents() );
  assert( this_content );
  if( !this_content )
    return {};
    
  vector<RelActAutoGuiNuclide *> nuc_displays;
  for( WWidget *child : this_content->children() )
  {
    RelActAutoGuiNuclide *nuc = dynamic_cast<RelActAutoGuiNuclide *>( child );
    assert( nuc );
    if( nuc )
      nuc_displays.push_back( nuc );
  }

  return nuc_displays;
}//std::vector<RelActAutoGuiNuclide *> RelActAutoGui::getNuclideDisplays( const int rel_eff_curve_index )


std::vector<const RelActAutoGuiNuclide *> RelActAutoGui::getNuclideDisplays( const int rel_eff_curve_index ) const
{
  assert( rel_eff_curve_index >= 0 );
  assert( rel_eff_curve_index < m_rel_eff_nuclides_menu->count() );
  if( (rel_eff_curve_index < 0) || (rel_eff_curve_index >= m_rel_eff_nuclides_menu->count()) )
    return {};

  const WMenuItem * const this_item = m_rel_eff_nuclides_menu->itemAt( rel_eff_curve_index );
  const WContainerWidget * const this_content = dynamic_cast<const WContainerWidget *>( this_item->contents() );
  assert( this_content );
  if( !this_content )
    return {};
    
  vector<const RelActAutoGuiNuclide *> nuc_displays;
  for( const WWidget *child : this_content->children() )
  {
    const RelActAutoGuiNuclide *src = dynamic_cast<const RelActAutoGuiNuclide *>( child );
    assert( src );
    if( src )
      nuc_displays.push_back( src );
  }

  return nuc_displays;
}//std::vector<const RelActAutoGuiNuclide *> RelActAutoGui::getNuclideDisplays( const int rel_eff_curve_index ) const


void RelActAutoGui::updateDuringRenderForSpectrumChange()
{
  const shared_ptr<const SpecUtils::Measurement> fore
                   = m_interspec->displayedHistogram( SpecUtils::SpectrumType::Foreground );
  const shared_ptr<const SpecUtils::Measurement> back
                   = m_interspec->displayedHistogram( SpecUtils::SpectrumType::Background );
  
  bool foreground_same = (fore == m_foreground);
  
  // If we are creating this widget, and deSerializing, we have already set the energy range we
  //  want to display, so dont overwrite that, if it looks like it has been set.
  if( !foreground_same
     && !m_spectrum->data()
     && fore
     && !m_spectrum->isRendered()
     && (m_spectrum->xAxisMaximum() > (5.0 + m_spectrum->xAxisMinimum()))
     && (m_spectrum->xAxisMinimum() >= fore->gamma_energy_min())
     && (m_spectrum->xAxisMaximum() <= fore->gamma_energy_max())
     )
  {
    foreground_same = true;
  }
  
  m_foreground = fore;
  m_background = back;
  if( m_background )
    m_background_sf = m_interspec->displayScaleFactor( SpecUtils::SpectrumType::Background );
  else
    m_background_sf = 1.0;

  // A newly loaded background file is almost always meant to be subtracted (otherwise, e.g., NORM
  //  lines are fit as if from the sources), so turn subtraction on; the user can still turn it off.
  //  A state being loaded says for itself whether to subtract.
  const shared_ptr<const SpecMeas> back_file = m_interspec->measurment( SpecUtils::SpectrumType::Background );
  if( m_foreground && m_background && back_file && (back_file != m_back_sub_background_file.lock()) )
  {
    m_back_sub_background_file = back_file;
    if( !m_loading_preset )
      m_background_subtract->setChecked( true );
  }

  m_back_sub_foreground = nullptr;
  m_spectrum->setData( m_foreground, foreground_same );
  const bool back_sub = m_background_subtract->isChecked();
  if( back_sub || !m_showing_background )
  {
    m_spectrum->setBackground( nullptr );
  }else if( m_showing_background )
  {
    m_spectrum->setBackground( m_background );
    m_spectrum->setDisplayScaleFactor( m_background_sf, SpecUtils::SpectrumType::Background );
  }

  m_spectrum->removeAllDecorativeHighlightRegions();
  //m_spectrum->setChartTitle( WString() );
  m_fit_chi2_msg->setText( "" );
  m_fit_chi2_msg->hide();

  const bool canBackSub = !!m_background;
  if( canBackSub != m_background_subtract->isEnabled() )
    m_background_subtract->setEnabled( canBackSub );

  const bool disableShowBack = (back_sub || !m_background);
  if( disableShowBack != m_show_background->isDisabled() )
  {
    m_show_background->setDisabled( disableShowBack );
    m_hide_background->setDisabled( disableShowBack );
  }
}//void updateDuringRenderForSpectrumChange()


void RelActAutoGui::updateDuringRenderForShowHideBackground()
{
  const bool back_sub = m_background_subtract->isChecked();
  const bool disableShowBack = (back_sub || !m_background);
  if( disableShowBack != m_show_background->isDisabled() )
  {
    m_show_background->setDisabled( disableShowBack );
    m_hide_background->setDisabled( disableShowBack );
  }

  if( m_background && !back_sub && m_showing_background )
  {
    m_background_sf = m_interspec->displayScaleFactor( SpecUtils::SpectrumType::Background );
    m_spectrum->setBackground( m_background );
    m_spectrum->setDisplayScaleFactor( m_background_sf, SpecUtils::SpectrumType::Background );
  }else
  {
    m_spectrum->setBackground( nullptr );
  }
}//void updateDuringRenderForShowHideBackground()


void RelActAutoGui::updateSpectrumToDefaultEnergyRange()
{
  if( !m_foreground || (m_foreground->gamma_energy_max() < 1.0f) )
  {
    setChartEnergyRange( 0, 3000 );
    return;
  }
  
  const double spec_min = m_foreground->gamma_energy_min();
  const double spec_max = m_foreground->gamma_energy_max();
  
  const vector<RelActCalcAuto::RoiRange> rois = getRoiRanges();
  if( rois.empty() )
  {
    setChartEnergyRange( spec_min, spec_max );
    return;
  }
  
  double min_energy = 3000, max_energy = 0;
  for( const RelActCalcAuto::RoiRange &roi : rois )
  {
    min_energy = std::min( min_energy, roi.lower_energy );
    max_energy = std::max( max_energy, roi.upper_energy );
  }
  
  //Make sure max energy is greater than min energy by at least ~10 keV; this is arbitrary, but we
  //  dont ant the spectrum hyper-zoomed-in to like a single channel
  if( (max_energy > min_energy) && ((max_energy - min_energy) > 10.0) )
  {
    const double range = max_energy - min_energy;
    min_energy -= 0.1*range;
    max_energy += 0.1*range;
    
    min_energy = std::max( min_energy, spec_min );
    max_energy = std::min( max_energy, spec_max );
    
    setChartEnergyRange( min_energy, max_energy );
  }else
  {
    setChartEnergyRange( spec_min, spec_max );
  }
}//void updateSpectrumToDefaultEnergyRange()


void RelActAutoGui::updateProfileEligibility()
{
  // Whether a source's profile can be honored is an OPTIONS-level property - a mass-fraction
  // window on a SIBLING nuclide, or a ratio constraint, can leave a target with no slot that
  // scans its reported quantity exactly - so it is evaluated against the fully assembled options
  // and pushed onto each force-profile checkbox.  The user then learns of the ineligibility, and
  // its reason, BEFORE paying for a solve that could only report a structured Failed.
  //
  // Done here, in the render cycle, rather than from each nuclide's `updated()` signal: assembling
  // the options walks every curve/nuclide/constraint widget, and the render cycle is where that
  // walk happens once for the calculation anyway.
  try
  {
    const RelActCalcAuto::Options options = getCalcOptions();
    const int num_curves = m_rel_eff_nuclides_menu->count();
    for( int rel_eff_index = 0; rel_eff_index < num_curves; ++rel_eff_index )
    {
      if( rel_eff_index >= static_cast<int>(options.rel_eff_curves.size()) )
        break;
      const RelActCalcAuto::RelEffCurveInput &curve = options.rel_eff_curves[rel_eff_index];
      const vector<RelActAutoGuiNuclide *> nuc_displays = getNuclideDisplays( rel_eff_index );
      for( RelActAutoGuiNuclide *src_widget : nuc_displays )
      {
        if( !src_widget )
          continue;
        const RelActCalcAuto::SrcVariant src = src_widget->source();
        if( RelActCalcAuto::is_null(src) )
          continue;

        const vector<RelActCalcAuto::Options::ProfileTarget::Kind> kinds
            = RelActCalcAuto::profilable_quantity_kinds( options, src,
                                                    static_cast<size_t>(rel_eff_index) );
        const bool mass_frac_offered = std::find( begin(kinds), end(kinds),
                                RelActCalcAuto::Options::ProfileTarget::Kind::MassFraction )
                                != end(kinds);
        const bool activity_offered = std::find( begin(kinds), end(kinds),
                                RelActCalcAuto::Options::ProfileTarget::Kind::RelativeActivity )
                                != end(kinds);
        // The checkbox requests the mass fraction, or - ONLY for the sole isotope of an element,
        // whose fraction is identically one - the relative activity.  A constraint-blocked mass
        // fraction is never rerouted to an activity (that would silently answer a different
        // question), so its checkbox disables with the reason instead; a fitted age alone is not
        // what the checkbox asks for either.  This must agree with the solver's own substitution
        // rule, which is why both ask `same_element_input_count`.
        const bool sole_isotope = (RelActCalcAuto::same_element_input_count(
                                       curve, RelActCalcAuto::nuclide(src) ) < 2);
        const bool allowed = mass_frac_offered || (sole_isotope && activity_offered);

        WString reason;
        if( !allowed )
        {
          RelActCalcAuto::Options::ProfileTarget target;
          target.kind = RelActCalcAuto::Options::ProfileTarget::Kind::MassFraction;
          target.source = src;
          target.rel_eff_curve_index = static_cast<size_t>(rel_eff_index);
          reason = WString::fromUTF8( target.why_not_usable(options) );
        }
        src_widget->setProfileEligibility( allowed, reason );
      }//for( RelActAutoGuiNuclide *src_widget : nuc_displays )
    }//for( each rel eff curve )
  }catch( const std::exception & )
  {
    // An incomplete configuration cannot be classified; leave the checkboxes as they are.
  }
}//void RelActAutoGui::updateProfileEligibility()


void RelActAutoGui::updateDuringRenderForNuclideChange()
{
  updateProfileEligibility();

  bool has_multiple_nucs_of_z = false;
  map<short,int> z_to_num_isotopes;
  
  const int num_rel_eff_curves = m_rel_eff_opts_menu->count();
  for( int rel_eff_curve_index = 0; rel_eff_curve_index < num_rel_eff_curves; ++rel_eff_curve_index )
  {
    set<string> nuc_names;

    RelActAutoGuiRelEffOptions *opts = getRelEffCurveOptions( rel_eff_curve_index );
    assert( opts );
    if( !opts )
      continue;

    const vector<RelActCalcAuto::NucInputInfo> nuclides = getNucInputInfo( rel_eff_curve_index );
    
    opts->updatePuCorrelationOptions( nuclides );

    for( const RelActCalcAuto::NucInputInfo &src : nuclides )
    {
      const SandiaDecay::Nuclide *src_nuc = RelActCalcAuto::nuclide(src.source);
      if( !src_nuc )
        continue;
    
      const short z = src_nuc->atomicNumber;
      if( !z_to_num_isotopes.count(z) )
        z_to_num_isotopes[z] = 0;
    
      int &num_this_z = z_to_num_isotopes[z];
      num_this_z += 1;
    
      has_multiple_nucs_of_z = has_multiple_nucs_of_z || (num_this_z > 1);
    }//for( const RelActCalcAuto::NucInputInfo &nuc : nuclides )
  }//for( int rel_eff_curve_index = 0; rel_eff_curve_index < num_rel_eff_curves; ++rel_eff_curve_index )

  if( (m_same_z_age->isVisible() != has_multiple_nucs_of_z) || (m_same_z_age_enabled != has_multiple_nucs_of_z) )
  {
    m_same_z_age_enabled = has_multiple_nucs_of_z;
    m_same_z_age->setHidden( !has_multiple_nucs_of_z );
    if( !has_multiple_nucs_of_z )
      m_same_z_age->setChecked( false );
  }

}//void updateDuringRenderForNuclideChange()


void RelActAutoGui::updateDuringRenderForRefGammaLineChange()
{
  UndoRedoManager::BlockUndoRedoInserts undo_blocker;
  
  // Determine if we should show/hide the reference lines.
  const bool show_ref_lines = m_hide_ref_lines_item->isEnabled();
  vector<RelActCalcAuto::NucInputInfo> nuclides;

  const int num_rel_eff_curves = m_rel_eff_opts_menu->count();
  for( int rel_eff_curve_index = 0; rel_eff_curve_index < num_rel_eff_curves; ++rel_eff_curve_index )
  {
    const vector<RelActCalcAuto::NucInputInfo> nucs = getNucInputInfo( rel_eff_curve_index );
    for( const RelActCalcAuto::NucInputInfo &nuc : nucs )
    {
      const auto pos = std::find_if( begin(nuclides), end(nuclides),
        [&nuc]( const RelActCalcAuto::NucInputInfo &nuc2 ){
          return (nuc.source == nuc2.source);
      } );

      if( pos == end(nuclides) )
        nuclides.push_back( nuc );
    }//for( const RelActCalcAuto::NucInputInfo &nuc : nucs )
  }//for( int rel_eff_curve_index = 0; rel_eff_curve_index < num_rel_eff_curves; ++rel_eff_curve_index )
  
  if( !show_ref_lines || nuclides.empty() )
  {
    if( m_photopeak_widget )
      m_photopeak_widget->clearAllLines();
  }else
  {
    if( !m_photopeak_widget )
    {
      m_photopeak_widget.reset( new ReferencePhotopeakDisplay( m_spectrum, m_interspec ) );
      
      // We need to set peaks getting assigned ref. line color, or else our call to
      //  #setColorsForSpecificSources will be useless.
      m_photopeak_widget->setPeaksGetAssignedRefLineColor( true );
    }//if( !m_photopeak_widget )
    
    assert( m_photopeak_widget );
    
    // First, clear out all the old lines
    m_photopeak_widget->clearAllLines();
    
    map<std::string,Wt::WColor> nuclide_colors;
    for( const RelActCalcAuto::NucInputInfo &src : nuclides )
    {
      if( !RelActCalcAuto::is_null(src.source) && !src.peak_color_css.empty() )
        nuclide_colors[RelActCalcAuto::to_name(src.source)] = WColor( src.peak_color_css );
    }
    
    // If the user has a ColorTheme preference to assign a specific color to a nuclide, that
    //  will over-ride the colors we are about to set, but this is a minor detail to ignore at
    //  the moment.
    m_photopeak_widget->setColorsForSpecificSources( nuclide_colors );

    for( size_t i = 0; i < nuclides.size(); ++i )
    {
      const RelActCalcAuto::NucInputInfo &src = nuclides[i];
      
      if( i )
        m_photopeak_widget->persistCurentLines();
      
      const SandiaDecay::Nuclide *src_nuc = RelActCalcAuto::nuclide(src.source);
      const SandiaDecay::Element *src_elem = RelActCalcAuto::element(src.source);
      const ReactionGamma::Reaction *src_rxn = RelActCalcAuto::reaction(src.source);

      if( src_nuc )
        m_photopeak_widget->setIsotope( src_nuc, src.age );
      else if( src_elem )
        m_photopeak_widget->setElement( src_elem );
      else if( src_rxn )
        m_photopeak_widget->setReaction( src_rxn );
      else { assert( 0 ); }

      const string name = RelActCalcAuto::to_name(src.source);
      const auto color_pos = nuclide_colors.find(name);
      if( color_pos != end(nuclide_colors) )
        m_photopeak_widget->setCurrentColor( color_pos->second ); //Override any peaks showing in the spectrum
    }//for( size_t i = 0; i < nuclides.size(); ++i )
  }//if( !show_ref_lines ) / else

}//void updateDuringRenderForRefGammaLineChange()


void RelActAutoGui::updateDuringRenderForFreePeakChange()
{
  // Check that free peaks are within ROIs, and if not, mark them as such

  if( m_free_peaks_container->isHidden() )
    return;
  
  // The same ROIs as `getFloatingPeaks()` uses.
  vector<pair<double,double>> rois;
  for( const RelActAutoGuiEnergyRange *roi : nonEmptyRoiRows() )
    rois.push_back( roi->displayRange() );
  
  
  const bool fit_energy_cal = (m_fit_energy_cal->currentIndex() != static_cast<int>(RelActCalcAuto::EnergyCalFitType::NoFit));

  const std::vector<WWidget *> &kids = m_free_peaks->children();
  for( WWidget *w : kids )
  {
    RelActAutoGuiFreePeak *free_peak = dynamic_cast<RelActAutoGuiFreePeak *>(w);
    assert( free_peak );
    if( !free_peak )
      continue;
    
    const float energy = free_peak->energy();
    bool in_roi = false;
    for( const auto &roi : rois )
      in_roi = (in_roi || ((energy >= roi.first) && (energy <= roi.second)));
    
    free_peak->setInvalidEnergy( !in_roi );
    free_peak->setApplyEnergyCalVisible( fit_energy_cal );
  }//for( loop over RelActAutoGuiFreePeak widgets )
}//void updateDuringRenderForFreePeakChange()


void RelActAutoGui::updateDuringRenderForEnergyRangeChange()
{
  // Check if we need to show/hide/edit:
  // - m_presets
  // - m_rel_eff_eqn_order
  // - m_fwhm_eqn_form
  //
  // Need to make sure energy ranges arent overlapping tooo much
  
  const bool show_clear_ranges = (m_energy_ranges->count() > 0);
  if( m_clear_energy_ranges->isHidden() == show_clear_ranges )
    m_clear_energy_ranges->setHidden( !show_clear_ranges );

  const bool show_sort_ranges = (m_energy_ranges->count() > 1);
  if( m_sort_energy_ranges->isHidden() == show_sort_ranges )
    m_sort_energy_ranges->setHidden( !show_sort_ranges );

  // So empty edge fields show the defaults that will be used, for this detector (rows may have been
  //  added since the options were last loaded, or the detector type changed).
  const PeakFitUtils::CoarseResolutionType det_type = currentDetType();
  m_edge_defaults_det_type = det_type;
  const RelActCalcAuto::RoiEdge lower_edge = RelActCalcAuto::default_roi_edge( det_type, true );
  const RelActCalcAuto::RoiEdge upper_edge = RelActCalcAuto::default_roi_edge( det_type, false );
  for( WWidget *w : m_energy_ranges->children() )
  {
    RelActAutoGuiEnergyRange *row = dynamic_cast<RelActAutoGuiEnergyRange *>( w );
    if( row )
      row->setEdgeDefaults( lower_edge, upper_edge );
  }
}//void updateDuringRenderForEnergyRangeChange()


void RelActAutoGui::startUpdatingCalculation()
{
  m_error_msg->setText("");
  m_error_msg->hide();
  m_fit_chi2_msg->setText("");
  m_fit_chi2_msg->hide();
  m_status_indicator->hide();
  
  // Disable being able to apply energy calibration fit from solution, until we get a new solution
  if( !m_apply_energy_cal_item->isDisabled() )
    m_apply_energy_cal_item->disable();
  
  assert( m_rel_eff_nuclides_menu->count() == m_rel_eff_opts_menu->count() );

  for( int rel_eff_index = 0; rel_eff_index < m_rel_eff_nuclides_menu->count(); ++rel_eff_index )
  {
    WMenuItem *this_item = m_rel_eff_nuclides_menu->itemAt( rel_eff_index );
    WContainerWidget *this_content = dynamic_cast<WContainerWidget *>( this_item->contents() );
    assert( this_content );
    if( !this_content )
      continue;
    
    for( WWidget *child : this_content->children() )
    {
      RelActAutoGuiNuclide *nuclide = dynamic_cast<RelActAutoGuiNuclide *>( child );
      assert( nuclide );
      if( nuclide )
        nuclide->setSummaryText( "", "" );
    }//for( WWidget *child : this_content->children() )
  }//for( int rel_eff_index = 0; rel_eff_index < m_rel_eff_nuclides_menu->count(); ++rel_eff_index )


  for( int index = 0; index < m_rel_eff_opts_menu->count(); ++index )
  {
    WMenuItem *this_item = m_rel_eff_opts_menu->itemAt( index );
    RelActAutoGuiRelEffOptions *this_curve = dynamic_cast<RelActAutoGuiRelEffOptions *>( this_item->contents() );
    assert( this_curve );
    if( this_curve )
      this_curve->setEqnTxt( "" );
  }


  shared_ptr<const SpecUtils::Measurement> foreground = m_foreground;
  shared_ptr<const SpecUtils::Measurement> background; // = m_background;
  RelActCalcAuto::Options options;
  
  try
  {
    if( !foreground )
      throw runtime_error( "No foreground spectrum is displayed." );
    
    if( !m_solution || !m_peak_model->rowCount() )
      makeZeroAmplitudeRoisToChart();
    
    if( m_background_subtract->isEnabled() && m_background_subtract->isChecked() )
    {
      assert( m_background );
      assert( m_background == m_interspec->displayedHistogram(SpecUtils::SpectrumType::Background) );
      background = m_background; //m_interspec->displayedHistogram( SpecUtils::SpectrumType::Background );
    }
    options = getCalcOptions();
    
    const string why_unusable = options.why_not_usable();
    if( !why_unusable.empty() )
      throw runtime_error( why_unusable );
  }catch( std::exception &e )
  {
    if( m_cancel_calc )
      m_cancel_calc->store( true );
   
    m_is_calculating = false;
    m_progress_timer->stop();
    m_calc_progress.reset();
    m_error_msg->setText( e.what() );
    m_error_msg->show();

    setOptionsForNoSolution();
    
    return;
  }//try / catch
  
  m_status_indicator->setText( WString::tr("raag-calculating") );
  m_status_indicator->show();
  
  if( m_cancel_calc )
    m_cancel_calc->store( true );
  
  const string sessionid = wApp->sessionId();
  m_is_calculating = true;
  m_calc_number += 1;
  shared_ptr<atomic_bool> cancel_calc = make_shared<std::atomic_bool>(false);
  m_cancel_calc = cancel_calc;

  // The solve reports progress many times a second, from its own thread, so it just records the
  //  latest, and `m_progress_timer` shows it once a second.
  const shared_ptr<CalcProgress> calc_progress = make_shared<CalcProgress>( !!background );
  m_calc_progress = calc_progress;
  const RelActCalcAuto::SolveProgressFcn progress_fcn
                               = [calc_progress]( const RelActCalcAuto::SolveProgress &progress ){
    std::lock_guard<std::mutex> lock( calc_progress->m_mutex );
    calc_progress->m_latest = progress;
  };
  m_progress_timer->start();
  
  shared_ptr<const DetectorPeakResponse> cached_drf = m_cached_drf;
  if( !cached_drf )
  {
    auto m = m_interspec->measurment(SpecUtils::SpectrumType::Foreground);
    if( m && m->detector() && m->detector()->isValid() )
      cached_drf = m->detector();
  }
  
  WApplication *app = WApplication::instance();
  const string sessionId = app->sessionId();
  
  vector<shared_ptr<const PeakDef>> cached_all_peaks = m_cached_all_peaks;
  
#if( !defined(NDEBUG) && PERFORM_DEVELOPER_CHECKS )
  if( cached_all_peaks.empty() )
  {
    // Debug builds are crazy slow to fit all the p
    std::shared_ptr<const SpecMeas> m = m_interspec->measurment(SpecUtils::SpectrumType::Foreground);
    const set<int> &samples = m_interspec->displayedSamples(SpecUtils::SpectrumType::Foreground);
    shared_ptr<const deque<shared_ptr<const PeakDef>>> auto_peaks = m ? m->automatedSearchPeaks(samples) : nullptr;
    if( auto_peaks && !auto_peaks->empty() )
    {
      cached_all_peaks.insert( end(cached_all_peaks), begin(*auto_peaks), end(*auto_peaks) );
      cerr << "\n\nUsing auto search peaks to send to `RelActCalcAuto::solve(...)` to save time on the debug build!" << endl;
    }
  }//if( cached_all_peaks.empty() )
#endif
  
  auto solution = make_shared<RelActCalcAuto::RelActAutoSolution>();
  auto error_msg = make_shared<string>();
  
  // Wt4: these callbacks fire on the session thread after the calc finishes; this RelActAutoGui may
  //  have been closed/destroyed by then (the `if(app)` check only confirms the session is alive, not
  //  this widget).  Re-resolve via findById() rather than capturing a raw `this` -> avoids UAF.
  const string thisid = id();
  auto gui_update_callback = std::function<void()>( [thisid, solution, cancel_calc, calc_number = m_calc_number](){
    RelActAutoGui *self = dynamic_cast<RelActAutoGui *>( wApp->domRoot() ? wApp->domRoot()->findById(thisid) : nullptr );
    if( self )
      self->updateFromCalc( solution, cancel_calc, calc_number );
  } );
  auto error_callback = std::function<void()>( [thisid, error_msg, cancel_calc](){
    RelActAutoGui *self = dynamic_cast<RelActAutoGui *>( wApp->domRoot() ? wApp->domRoot()->findById(thisid) : nullptr );
    if( self )
      self->handleCalcException( error_msg, cancel_calc );
  } );

  const PeakFitUtils::CoarseResolutionType det_type = currentDetType();
  std::shared_ptr<const PeakFitDetPrefs> peak_fit_prefs;
  {
    const std::shared_ptr<const SpecMeas> meas = m_interspec->measurment( SpecUtils::SpectrumType::Foreground );
    peak_fit_prefs = meas ? meas->peakFitDetPrefs() : nullptr;
    assert( peak_fit_prefs );
  }

  auto worker = [=](){
    try
    {
      RelActCalcAuto::RelActAutoSolution answer
        = RelActCalcAuto::solve( options, foreground, background, cached_drf, cached_all_peaks, det_type,
                                 cancel_calc, peak_fit_prefs, progress_fcn );
      
      WServer::instance()->post( sessionId, [=](){
        WApplication *app = WApplication::instance();
        
        if( app )
        {
          *solution = answer;
          gui_update_callback();
          app->triggerUpdate();
        }else
        {
          cerr << "Failed to get WApplication::instance() for worker in RelActAutoGui::startUpdatingCalculation" << endl;
          assert( 0 );
        }//if( lock ) / else
      } );
    }catch( std::exception &e )
    {
      const string msg = e.what();
      cout << "Caught exception: " << msg << endl;
      cout << endl;
      
      WServer::instance()->post( sessionId, [=](){
        WApplication *app = WApplication::instance();
        
        if( app )
        {
          *error_msg = msg;
          error_callback();
          app->triggerUpdate();
        }else
        {
          cerr << "Failed to get WApplication::UpdateLock for worker in RelActAutoGui::startUpdatingCalculation" << endl;
          assert( 0 );
        }//if( lock ) / else
      } );
    }//try / catch
  };//auto worker
  
  m_calc_started.emit();
  
  boost::asio::post( WServer::instance()->ioService(), worker );
}//void startUpdatingCalculation()


void RelActAutoGui::updateFromCalc( std::shared_ptr<RelActCalcAuto::RelActAutoSolution> answer,
                                    std::shared_ptr<std::atomic_bool> cancel_flag,
                                    const size_t calc_number )
{
  assert( answer );
  if( !answer )
    return;

  // Block undo/redo inserts while updating the GUI from computation results.
  //  Updating widgets (e.g., nuclide ages, shielding values) can trigger signal handlers
  //  that would otherwise create spurious undo steps.
  UndoRedoManager::BlockUndoRedoInserts undo_blocker;
  
  // If we started a new calculation between when this one was started, and right now, dont
  //  do anything to the GUI state.
  if( cancel_flag != m_cancel_calc )
    return;
  
  if( cancel_flag && (*cancel_flag) )
    return;
  
  // Check to see if a new calculation was launched; the `cancel_flag` should have caught things,
  //  but this is just a backup, that I dont think we need.
  if( calc_number != m_calc_number )
    return;

  // Everything past here mutates the GUI, and the failure branch of the status switch below
  //  returns early, so run the wrap-up on every exit rather than only at the bottom.
  //  We must render so the undo baseline picks up those mutations (see `captureGuiStateForUndo`)
  //  - otherwise the next user edit records a step reaching back past them, and one Ctrl-Z
  //  reverts more than the user did.  We must also clear AddUndoRedoStep, because the widget
  //  mutations invoke handlers that set it, and a calculation finishing is not a user edit;
  //  `BlockUndoRedoInserts` above only suppresses synchronous adds, not the deferred render.
  DoWorkOnDestruct render_and_rebaseline( [this](){
    m_render_flags.clear( RenderActions::AddUndoRedoStep );
    scheduleRender();
  } );

  m_is_calculating = false;
  m_progress_timer->stop();
  m_calc_progress.reset();
  m_status_indicator->hide();

  // If solution is background subtracted, check if we need to upldate our display
  const bool has_back_sub_spec = (answer->m_foreground && answer->m_background && answer->m_spectrum);
  if( has_back_sub_spec != (!!m_back_sub_foreground) )
  {
    m_background_subtract->setChecked( has_back_sub_spec );
    m_show_background->setDisabled( has_back_sub_spec );
    m_hide_background->setDisabled( has_back_sub_spec );

    if( !has_back_sub_spec )
    {
      m_back_sub_foreground = nullptr;
      m_spectrum->setData( m_foreground, true );
      m_spectrum->setBackground( m_showing_background ? m_background : nullptr );
      m_spectrum->setDisplayScaleFactor( m_background_sf, SpecUtils::SpectrumType::Background );
    }else
    {
      // `answer->m_spectrum` may have adjusted energy calibration, but we want to display in the original energy cal,
      //  although this is debatable how we should do it
      const auto new_spec = make_shared<SpecUtils::Measurement>( *answer->m_spectrum );
      const auto new_cal = make_shared<SpecUtils::EnergyCalibration>( *answer->m_foreground->energy_calibration() );
      new_spec->set_energy_calibration( new_cal );
      m_back_sub_foreground = new_spec;
      m_spectrum->setBackground( nullptr );
      m_spectrum->setData( new_spec, true );
    }
  }//if( solution being background subtracted, doesnt match our current display )


  switch( answer->m_status )
  {
    case RelActCalcAuto::RelActAutoSolution::Status::Success:
    case RelActCalcAuto::RelActAutoSolution::Status::UsableWithWarnings:
      break;
      
    case RelActCalcAuto::RelActAutoSolution::Status::NotInitiated:
    case RelActCalcAuto::RelActAutoSolution::Status::FailedToSetupProblem:
    case RelActCalcAuto::RelActAutoSolution::Status::FailToSolveProblem:
    case RelActCalcAuto::RelActAutoSolution::Status::UserCanceled:
    {
      string msg = "Calculation didn't complete.";
      if( !answer->m_error_message.empty() )
        msg += ": " + answer->m_error_message;
      
      m_error_msg->setText( msg );
      m_error_msg->show();

      m_txt_results->setNoResults();

      // If the computation got far-enough to compute auto-fit peaks, and we havent cached them yet,
      //  lets cac
      if( !m_cached_drf && m_cached_all_peaks.empty() && answer->m_drf && !answer->m_spectrum_peaks.empty() )
      {
        m_cached_drf = answer->m_drf;
        m_cached_all_peaks = answer->m_spectrum_peaks;
      }

      setOptionsForNoSolution();
      
      return;
    }//if( calculation wasnt successful )
  }//switch( answer->m_status )
  
  if( answer->m_drf )
    m_cached_drf = answer->m_drf;
  
  if( !answer->m_spectrum_peaks.empty() )
    m_cached_all_peaks = answer->m_spectrum_peaks;
  
  m_solution = answer;
  setProvisionalShown( false );
  
  m_txt_results->updateResults( *answer );
  
  m_peak_model->setPeaks( answer->m_fit_peaks_in_spectrums_cal );
  
  cout << "\n\n\nCalc finished: \n";
  answer->print_summary( std::cout );
  cout << "\n\n\n";
  
  const double live_time = answer->m_foreground ? answer->m_foreground->live_time() : 1.0f;


  // Goodness-of-fit uses the data-only chi2/dof (channel rows only); the full chi2 the optimizer
  //  minimized also includes anchor/prior/BR rows and is not a data goodness-of-fit.
  const string chi2_str = SpecUtils::printCompact(answer->m_chi2_data, 3);
  const int dof = static_cast<int>(answer->m_dof_data);
  WString chi2_title_tooltip;
  WString chi2_title = WString("χ²/dof = {1}/{2}{3}").arg( chi2_str ).arg( dof );
  try
  {
    const double chi2_dof = (answer->m_dof_data > 0) ? (answer->m_chi2_data / answer->m_dof_data) : 0.0;
    const string chi2_dof_str = SpecUtils::printCompact(chi2_dof, 3);
    boost::math::chi_squared chi2_dist(dof);
    const double prob = boost::math::cdf(chi2_dist,answer->m_chi2_data); //Probability we would have seen a chi2 this large.
    const double p_value = 1.0 - prob; //Probability we would have observed this good of a chi2, or better
    const string p_value_str = SpecUtils::printCompact(p_value, 3);

    chi2_title_tooltip = WString("χ²/dof = {1}/{2} = {3} --> p-value = {4}" );
    chi2_title_tooltip.arg(chi2_str).arg(dof).arg(chi2_dof_str).arg(p_value_str);
  }catch( std::exception & )
  {
  }//try / catch to compute the Chi2/DOF

  // If we have U or Pu, we'll give the enrichment, or if we have two nuclides we'll
  //  give their ratio
  size_t num_curves_with_enrich = 0;
  set<const SandiaDecay::Nuclide *> unique_enrich_isos;
  vector<const SandiaDecay::Nuclide *> enrich_iso;
  vector<set<const SandiaDecay::Nuclide *>> curve_isotopes;

  for( size_t rel_eff_index = 0; rel_eff_index < answer->m_rel_activities.size(); ++rel_eff_index )
  {
    const set<const SandiaDecay::Nuclide *> isotopes = curve_nuclides( answer->m_rel_activities[rel_eff_index] );
    const SandiaDecay::Nuclide * const iso = enrichment_isotope( isotopes );

    num_curves_with_enrich += (iso != nullptr);
    enrich_iso.push_back( iso );
    if( iso )
      unique_enrich_isos.insert( iso );

    curve_isotopes.push_back( isotopes );
  }//for( loop over enrich )

  assert( enrich_iso.size() == answer->m_rel_activities.size() );
  assert( curve_isotopes.size() == answer->m_rel_activities.size() );

  string chi2_info_arg;
  if( num_curves_with_enrich == 0 )
  {
    // We are only considering nuclides here, not elements or reactions - not sure why
    if( (answer->m_rel_activities.size() == 1) && (curve_isotopes[0].size() == 2) )
    {
      const vector<RelActCalcAuto::NuclideRelAct> &rel_acts = answer->m_rel_activities.at(0);
      const RelActCalcAuto::NuclideRelAct *num_rel_act = nullptr, *denom_rel_act = nullptr;
      for( size_t i = 0; i < rel_acts.size(); ++i )
      {
        // We only want nuclides here
        if( RelActCalcAuto::nuclide(rel_acts[i].source) )
        {
          if( !num_rel_act )
            num_rel_act = &(rel_acts[i]);
          else
            denom_rel_act = &(rel_acts[i]);
        }
      }//for( size_t i = 0; i < rel_acts.size(); ++i )

      assert( num_rel_act && denom_rel_act );

      if( num_rel_act && denom_rel_act )
      {
        if( num_rel_act->rel_activity > denom_rel_act->rel_activity )
          std::swap( num_rel_act, denom_rel_act );

        const string num_name = RelActCalcAuto::to_name(num_rel_act->source);
        const string den_name = RelActCalcAuto::to_name(denom_rel_act->source);

        const pair<double,optional<double>> ratio = answer->activity_ratio( num_rel_act->source, 0, denom_rel_act->source, 0 );

        string ratio_txt = ", act(" + num_name + "/" + den_name + ")="
                       + SpecUtils::printCompact(ratio.first, 4);
        if( ratio.second.has_value() )
          ratio_txt += "±" + SpecUtils::printCompact(ratio.second.value(), 4);

        chi2_info_arg = ratio_txt;
      }
    }//if( isotopes.size() == 2 )
  }else //if( num_curves_with_enrich == 0 )
  {
    size_t enrich_num = 0;
    for( size_t rel_eff_index = 0; rel_eff_index < enrich_iso.size(); ++rel_eff_index )
    {
      const SandiaDecay::Nuclide * const iso = enrich_iso[rel_eff_index];
      if( !iso )
        continue;

      try
      {
        const size_t precision = (num_curves_with_enrich > 1) ? 3 : 4;
        const RelActCalcAuto::RelActAutoSolution::MassFractionResult enrich_val
                                      = answer->mass_enrichment_result( iso, rel_eff_index );

        const double nominal = enrich_val.fraction;
        chi2_info_arg += ", " + SpecUtils::printCompact(100.0*nominal, precision) + "%";

        bool showed_profile = false;
        if( enrich_val.profile )
        {
          if( enrich_val.profile->status
              == RelActCalcAuto::RelActAutoSolution::MassFractionProfileStatus::NonIdentifiable )
          {
            chi2_info_arg += " (non-identifiable)";
            showed_profile = true;
          }
          if( !showed_profile )
          {
            for( const auto &interval : enrich_val.profile->intervals )
            {
              if( std::fabs(interval.confidence_level - 0.6827) < 0.01 )
              {
                chi2_info_arg += " (68%: " + SpecUtils::printCompact(100.0*interval.lower, precision)
                                 + "%–" + SpecUtils::printCompact(100.0*interval.upper, precision) + "%)";
                showed_profile = true;
                break;
              }
            }
          }
        }
        if( !showed_profile && enrich_val.covariance_one_sigma
            && (enrich_val.covariance_quality
                == RelActCalcAuto::RelActAutoSolution::MassFractionCovarianceQuality::Usable) )
        {
          const double lo = (std::max)(0.0, nominal - *enrich_val.covariance_one_sigma);
          const double hi = (std::min)(1.0, nominal + *enrich_val.covariance_one_sigma);
          chi2_info_arg += " (68%: " + SpecUtils::printCompact(100.0*lo, precision)
                           + "%–" + SpecUtils::printCompact(100.0*hi, precision) + "%)";
          showed_profile = true;
        }
        if( !showed_profile )
        {
          if( enrich_val.profile
              && (enrich_val.profile->status
                  == RelActCalcAuto::RelActAutoSolution::MassFractionProfileStatus::Failed) )
            chi2_info_arg += " (profile uncertainty failed)";
          else if( (enrich_val.covariance_quality
                    == RelActCalcAuto::RelActAutoSolution::MassFractionCovarianceQuality::LocallyUnreliable)
                   || (enrich_val.covariance_quality
                    == RelActCalcAuto::RelActAutoSolution::MassFractionCovarianceQuality::SpansFeasibleRange) )
            chi2_info_arg += " (local uncertainty unreliable)";
          else
            chi2_info_arg += " (uncertainty unavailable)";
        }
        if( enrich_val.pu242_correlation_extrapolated )
          chi2_info_arg += " [Pu-242 correlation extrapolated]";
      }catch( std::exception & )
      {
        // Shouldnt normally happen
      }

      enrich_num += 1;
      if( (unique_enrich_isos.size() > 1) || (enrich_num == enrich_iso.size()) )
        chi2_info_arg += " " + iso->symbol;
    }//for( size_t rel_eff_index = 0; rel_eff_index < enrich_iso.size(); ++rel_eff_index )
  }//if( num_curves_with_enrich == 0 ) / else

  chi2_title.arg( chi2_info_arg );

  assert( answer->m_fit_peaks_for_each_curve.size() == answer->m_rel_activities.size() );
  
  vector<RelEffChart::ReCurveInfo> info_sets;
  for( size_t i = 0; i < answer->m_rel_activities.size(); ++i )
  {
    RelEffChart::ReCurveInfo info;
    info.live_time = live_time;
    //Note: pass _all_ the points; `RelEffChart` uses `RelActAutoSolution::show_obs_eff_point(...)` to decide
    //  which to plot, and lists the rest (with why they were left out) in its omitted-points panel.
    if( i < answer->m_obs_eff_for_each_curve.size() ) //`m_obs_eff_for_each_curve` may be empty if computation failed
      info.obs_eff_data = answer->m_obs_eff_for_each_curve[i];
    info.rel_acts = answer->m_rel_activities[i];
    try
    {
      // For a physical model these throw if an areal density evaluates < 0.  Leave the strings empty on
      //  failure: RelEffChart serializes an empty equation as JS `null`, so the chart still shows the data
      //  points (just without a fit line / uncertainty band) instead of letting the exception escape the
      //  GUI update.
      info.js_rel_eff_eqn = answer->rel_eff_eqn_js_function(i);
      info.js_rel_eff_uncert_eqn = answer->rel_eff_eqn_js_uncert_fcn(i);
    }catch( const std::exception &e )
    {
      cerr << "RelActAutoGui: failed to build rel-eff equation JS for curve " << i << ": " << e.what() << endl;
    }

    info.re_curve_name = WString::fromUTF8( answer->m_options.rel_eff_curves[i].name );

    try
    { 
      info.re_curve_eqn_txt = "y = " + answer->rel_eff_txt( false, i ); 
    }catch( std::exception & ) 
    { 
      assert( 0 ); 
    }
    
    info_sets.push_back( info );
  }//for( size_t i = 0; i < answer->m_rel_activities.size(); ++i )
  
  m_rel_eff_chart->setData( info_sets );

  // Multi-curve fits: append the curve-separation verdict to the status line, with the interpretation
  //  (including the healthy ranges) in the tooltip; the full numeric details are in the Results tab's
  //  "Rel. eff. curve separation" block.  Status decided in
  //  RelActAutoSolution::compute_curve_separation_metrics().
  if( answer->m_options.rel_eff_curves.size() > 1 )
  {
    WString sep_status, sep_tooltip;
    switch( answer->m_curve_separation_status )
    {
      case RelActCalcAuto::RelActAutoSolution::CurveSeparationStatus::NotApplicable:
        break;

      case RelActCalcAuto::RelActAutoSolution::CurveSeparationStatus::WellSeparated:
        sep_status = WString::tr( "raag-curve-sep-well" );
        sep_tooltip = WString::tr( "raag-tt-curve-sep-well" );
        break;

      case RelActCalcAuto::RelActAutoSolution::CurveSeparationStatus::PoorlySeparated:
        // Detection evidence takes priority in the label: a clearly-detected pair of distinct
        //  curves must not read the same as "nothing separated".  Except on a failed fit (R^2
        //  floor) - the detection evidence comes from that same meaningless fit.
        if( answer->curves_detected_distinct() && !answer->poor_fit_quality() )
        {
          sep_status = WString::tr( "raag-curve-sep-distinct" );
          sep_tooltip = WString::tr( "raag-tt-curve-sep-distinct" );
        }else
        {
          sep_status = WString::tr( "raag-curve-sep-poor" );
          sep_tooltip = WString::tr( "raag-tt-curve-sep-poor" );
        }
        break;

      case RelActCalcAuto::RelActAutoSolution::CurveSeparationStatus::Degenerate:
        sep_status = WString::tr( "raag-curve-sep-degen" );
        sep_tooltip = WString::tr( "raag-tt-curve-sep-degen" );
        break;
    }//switch( answer->m_curve_separation_status )

    if( !sep_status.empty() )
    {
      chi2_title = WString("{1}; {2}").arg( chi2_title ).arg( sep_status );
      chi2_title_tooltip = WString("{1}\n{2}").arg( chi2_title_tooltip ).arg( sep_tooltip );
    }
  }//if( multi-curve )

  m_fit_chi2_msg->setText( chi2_title );
  m_fit_chi2_msg->setToolTip( chi2_title_tooltip );
  m_fit_chi2_msg->show();


  // Check if we need to update number of Rel Eff curves
  assert( m_solution->m_options.rel_eff_curves.size() >= 1 );
  const size_t num_rel_eff_curves = std::max( size_t(1), m_solution->m_options.rel_eff_curves.size() );
  assert( m_rel_eff_opts_menu->count() == static_cast<int>(num_rel_eff_curves) );

  // Remove any extra rel eff curve options
  while( m_rel_eff_opts_menu->count() > num_rel_eff_curves )
  {
    RelActAutoGuiRelEffOptions *opts = getRelEffCurveOptions( m_rel_eff_opts_menu->count() - 1 );
    assert( opts );
    handleDelRelEffCurve( opts );
  }

  // Add any missing rel eff curve options
  while( m_rel_eff_opts_menu->count() < num_rel_eff_curves )
  {
    handleAddRelEffCurve();
  }

  assert( m_rel_eff_opts_menu->count() == static_cast<int>(num_rel_eff_curves) );
  assert( m_rel_eff_nuclides_menu->count() == static_cast<int>(num_rel_eff_curves) );

  // Update the nuclide displays
  bool any_nucs_updated = false;
  for( size_t rel_eff_index = 0; rel_eff_index < num_rel_eff_curves; ++rel_eff_index )
  {
    if( rel_eff_index >= m_solution->m_rel_activities.size() )
      continue; //We would have asserted above (on debug builds) - things are whack - shouldnt be here, so just ignore this...
      
    const vector<RelActCalcAuto::NuclideRelAct> &rel_acts = m_solution->m_rel_activities[rel_eff_index];

    vector<RelActAutoGuiNuclide *> nuc_displays = getNuclideDisplays( static_cast<int>(rel_eff_index) );
    
    set<RelActAutoGuiNuclide *> updated_nuc_displays, empty_nuc_displays;
    vector<bool> use_rel_acts( rel_acts.size(), false );

    // A lambda to set GUI info from NuclideRelAct
    auto set_info_to_widget = [&rel_acts,this,rel_eff_index]( RelActAutoGuiNuclide *src_widget, const RelActCalcAuto::NuclideRelAct &fit_nuc ){
      assert( src_widget );
      assert( this->m_solution );
      if( !src_widget || !this->m_solution )
        return;

      const RelActCalcAuto::SrcVariant src = src_widget->source();

      // We will use the solution calculated Rel Act, because Pu242 correlation may effect things.
      //const double rel_act = fit_nuc.rel_activity;
      const double rel_act = this->m_solution->rel_activity(src, rel_eff_index);


      const string rel_act_str = SpecUtils::printCompact(rel_act, 4);
      string summary_text = "Rel. Act=" + rel_act_str;
      string tooltip_text = summary_text;

      try
      {
        const pair<double,double> act_uncert = this->m_solution->rel_activity_with_uncert(src, rel_eff_index);
        assert( fabs(act_uncert.first - rel_act) < 1.0E-3*std::max(fabs(act_uncert.first), fabs(rel_act))
               || (fabs(act_uncert.first - rel_act) < 1.0E-6) );
        const string uncert_str = " ± " + SpecUtils::printCompact(act_uncert.second, 4);
        summary_text += uncert_str;
        tooltip_text += uncert_str;
      }catch( std::exception &e )
      {
      }

      // A profiled relative activity (an explicit request, or a forced sole-isotope source whose
      // mass fraction is identically one) shows its bounded 68% band; the profile's message in
      // the tooltip carries the gauge caveat - the interval is quoted per this fit's
      // relative-activity normalization convention, not gauge-free.
      {
        RelActCalcAuto::Options::ProfileTarget act_target;
        act_target.kind = RelActCalcAuto::Options::ProfileTarget::Kind::RelativeActivity;
        act_target.source = src;
        act_target.rel_eff_curve_index = rel_eff_index;
        const RelActCalcAuto::RelActAutoSolution::ProfileResultEntry * const act_profile
            = m_solution->profile_result( act_target );
        if( act_profile )
        {
          for( const auto &interval : act_profile->profile.intervals )
          {
            if( std::fabs(interval.confidence_level - 0.6827) < 0.01 )
            {
              const string interval_str = " (68%: "
                              + SpecUtils::printCompact(interval.lower, 4) + "–"
                              + SpecUtils::printCompact(interval.upper, 4) + ")";
              summary_text += interval_str;
              tooltip_text += interval_str;
              break;
            }
          }
          if( !act_profile->profile.message.empty() )
            tooltip_text += "; " + act_profile->profile.message;
        }//if( act_profile )
      }

      if( fit_nuc.age_was_fit )
      {
        // The age input keeps the numeric fit value, so the next fit starts from it
        const string agestr = PhysicalUnitsLocalized::printToBestTimeUnits( fit_nuc.age, 3 );
        src_widget->setAge( agestr );

        if( fit_nuc.age_lower_limit )
        {
          const string limit = AgeSensitivity::lower_limit_age_str( *fit_nuc.age_lower_limit, false );
          summary_text += ", " + WString::tr("raag-age-lower-limit")
                                   .arg( AgeSensitivity::lower_limit_age_str( *fit_nuc.age_lower_limit ) ).toUTF8();
          tooltip_text += "; " + WString::tr("raag-age-lower-limit-tt").arg( limit ).arg( agestr ).toUTF8();
        }
      }
      
      if( const SandiaDecay::Nuclide * const nuc_nuclide = RelActCalcAuto::nuclide(src) )
      {
        size_t num_same_z = 0;
        //double total_rel_mass = 0.0;
        for( const RelActCalcAuto::NuclideRelAct &other_nuc : rel_acts )
        {
          const SandiaDecay::Nuclide * const other_nuc_nuclide = RelActCalcAuto::nuclide(other_nuc.source);
          if( other_nuc_nuclide && (nuc_nuclide->atomicNumber == other_nuc_nuclide->atomicNumber) )
          {
            ++num_same_z;
            //total_rel_mass += (other_nuc.rel_activity / other_nuc_nuclide->activityPerGram());
          }
        }//for( const RelActCalcAuto::NuclideRelAct &other_nuc : m_solution->m_rel_activities )
        
        if( num_same_z > 1 )
        {
          // We will use the solutions calculated enrichment, and not our local version, because we may be correcting
          //  for Pu242 correlation
          //const double this_rel_mass = (fit_nuc.rel_activity / nuc_nuclide->activityPerGram());
          //const double rel_mass_percent = 100.0 * this_rel_mass / total_rel_mass;
          try
          {
            const RelActCalcAuto::RelActAutoSolution::MassFractionResult enrich_val
                                  = m_solution->mass_enrichment_result( nuc_nuclide, rel_eff_index);
            
            const double rel_mass_percent = 100.0 * enrich_val.fraction;
            const SandiaDecay::SandiaDecayDataBase *db = DecayDataBaseServer::database();
            const SandiaDecay::Element *el = db->element( nuc_nuclide->atomicNumber );
            const string el_symbol = el ? el->symbol : "?";
            const string mass_frac_str = ", MassFrac(" + el_symbol + ")=" + SpecUtils::printCompact(rel_mass_percent, 3) + "%";
            summary_text += mass_frac_str;

            bool showed_profile = false;
            if( enrich_val.profile )
            {
              if( enrich_val.profile->status
                  == RelActCalcAuto::RelActAutoSolution::MassFractionProfileStatus::NonIdentifiable )
              {
                tooltip_text += mass_frac_str + "; uncertainty non-identifiable";
                showed_profile = true;
              }
              if( !showed_profile )
              {
                for( const auto &interval : enrich_val.profile->intervals )
                {
                  if( std::fabs(interval.confidence_level - 0.6827) < 0.01 )
                  {
                    const string interval_str = " (68%: "
                                    + SpecUtils::printCompact(100.0*interval.lower, 3) + "%–"
                                    + SpecUtils::printCompact(100.0*interval.upper, 3) + "%)";
                    summary_text += interval_str;
                    tooltip_text += mass_frac_str + interval_str;
                    showed_profile = true;
                    break;
                  }
                }
              }
            }
            if( !showed_profile && enrich_val.covariance_one_sigma
                && (enrich_val.covariance_quality
                    == RelActCalcAuto::RelActAutoSolution::MassFractionCovarianceQuality::Usable) )
            {
              const double lo = (std::max)(0.0, enrich_val.fraction - *enrich_val.covariance_one_sigma);
              const double hi = (std::min)(1.0, enrich_val.fraction + *enrich_val.covariance_one_sigma);
              // Not profiled: show a symmetric ± uncertainty in the visible text (the bounded
              //  68% interval is reserved for profiled quantities), but keep it in the tooltip.
              summary_text += " ± " + SpecUtils::printCompact(100.0 * (*enrich_val.covariance_one_sigma), 3) + "%";
              tooltip_text += mass_frac_str + " (68%: " + SpecUtils::printCompact(100.0*lo, 3)
                              + "%–" + SpecUtils::printCompact(100.0*hi, 3) + "%)";
              showed_profile = true;
            }
            if( !showed_profile )
            {
              if( enrich_val.profile
                  && (enrich_val.profile->status
                      == RelActCalcAuto::RelActAutoSolution::MassFractionProfileStatus::Failed) )
                tooltip_text += mass_frac_str + "; profile uncertainty failed";
              else if( (enrich_val.covariance_quality
                        == RelActCalcAuto::RelActAutoSolution::MassFractionCovarianceQuality::LocallyUnreliable)
                       || (enrich_val.covariance_quality
                        == RelActCalcAuto::RelActAutoSolution::MassFractionCovarianceQuality::SpansFeasibleRange) )
                tooltip_text += mass_frac_str + "; local Gaussian uncertainty unreliable";
              else
                tooltip_text += mass_frac_str + "; uncertainty unavailable";
            }
            if( enrich_val.pu242_correlation_extrapolated )
              tooltip_text += "; Pu-242 correlation extrapolated outside its validated range";
          }catch( std::exception & )
          {
            // We shouldnt get here
            assert( 0 );
          }//try / catch
        }//if( num_same_z > 1 )
      }//if( RelActCalcAuto::nuclide(src) )
      
      src_widget->setSummaryText( summary_text, tooltip_text );
    };//set_info_to_widget lambda
    
     // Update the rel. act., and if applicable, mass fraction for the nuclide displays
    for( size_t fit_nuc_index = 0; fit_nuc_index < rel_acts.size(); ++fit_nuc_index )
    {
      bool found_nuc = false;
      const RelActCalcAuto::NuclideRelAct &fit_nuc = rel_acts[fit_nuc_index];

      for( RelActAutoGuiNuclide *src_widget : nuc_displays )
      {
        assert( src_widget );
        const RelActCalcAuto::SrcVariant src = src_widget ? src_widget->source() : RelActCalcAuto::SrcVariant();
      
        if( RelActCalcAuto::is_null(src) )
        {
          if( src_widget )
            empty_nuc_displays.insert( src_widget );
          continue;
        }
        
        if( fit_nuc.source != src )
          continue;

        found_nuc = true;
        any_nucs_updated = true;
        updated_nuc_displays.insert( src_widget );
        use_rel_acts[fit_nuc_index] = true;

        set_info_to_widget( src_widget, fit_nuc );
        
        break;
      }//for( WWidget *w : nuclide_content->children() )

      assert( found_nuc );
      if( !found_nuc )
        cerr << "No nuclide found for rel. eff. curve " << rel_eff_index << " should fix this!" << endl;
    }//for( const RelActCalcAuto::NuclideRelAct &fit_nuc : rel_acts )


    // TODO: handle the possibility that some of the returned sources in the solution are not in the GUI.
    //       (which shouldnt happen, but just in case things get out of whack with the user editing while computing)
    for( size_t rel_act_index = 0; rel_act_index < use_rel_acts.size(); ++rel_act_index )
    {
      if( use_rel_acts[rel_act_index] )
        continue;
      
      // maybe add a GUI component for this nuclide? - first checking if there are any in `empty_nuc_displays`, before adding a new one
      // Make sure we set this to empty set
      const RelActCalcAuto::NuclideRelAct &fit_nuc = rel_acts[rel_act_index];
      assert( !RelActCalcAuto::is_null(fit_nuc.source) );
      if( RelActCalcAuto::is_null(fit_nuc.source) )
        continue;
        
      // Check if we have an unused RelActAutoGuiNuclide (from in empty_nuc_displays), and if so, use it
      //  else we will create a new display.
      RelActAutoGuiNuclide *gui_src = nullptr;
      if( !empty_nuc_displays.empty() )
      {
        gui_src = *begin(empty_nuc_displays);
        empty_nuc_displays.erase( gui_src );
      }
      
      if( !gui_src )
        gui_src = RelActAutoGui::addNuclideForRelEffCurve( static_cast<int>(rel_act_index) );
      
      assert( gui_src );
      if( !gui_src )
        continue;
      
      set_info_to_widget( gui_src, fit_nuc );
      updated_nuc_displays.insert( gui_src );
    }//for( size_t rel_act_index = 0; rel_act_index < use_rel_acts.size(); ++rel_act_index )

    
    // TODO: handle the possibility that some of the GUI nuclides are not in the solution
    //       (which shouldnt happen, but just in case things get out of whack with the user editing while computing???)
    for( RelActAutoGuiNuclide *nuc : nuc_displays )
    {
      if( !updated_nuc_displays.count(nuc) )
      {
        assert( RelActCalcAuto::is_null(nuc->source()) ); // we shouldnt get here
        if( RelActCalcAuto::is_null(nuc->source()) )
          continue;
        
        //Maybe remove the GUI component for this source.
        nuc->setSummaryText( "", "" );
        
        RelActCalcAuto::NucInputInfo info;
        info.peak_color_css = nuc->color().cssText(false);
        nuc->fromNucInputInfo( info );
      }//
    }//for( RelActAutoGuiNuclide *nuc : nuc_displays )
    
    //assert( (nuc_displays.size() - empty_nuc_displays.size()) == rel_acts.size() );
  }//for( size_t rel_eff_index = 0; rel_eff_index < num_rel_eff_curves; ++rel_eff_index )
  

  
  setOptionsForValidSolution();
  
  
  bool any_curve_reset = false;
  for( size_t rel_eff_index = 0; rel_eff_index < num_rel_eff_curves; ++rel_eff_index )
  {
    if( rel_eff_index >= m_solution->m_options.rel_eff_curves.size() )
    {
      continue; // solution didnt have any rel eff curves... which probably shouldnt happen.
    }

    RelActAutoGuiRelEffOptions *opts = getRelEffCurveOptions( static_cast<int>(rel_eff_index) );
    assert( opts ); //shouldnt happen, we adjusted the number of rel eff curve options above
    if( !opts )
      throw std::runtime_error( "Failed to get RelActAutoGuiRelEffOptions" );


    const RelActCalcAuto::RelEffCurveInput &rel_eff = m_solution->m_options.rel_eff_curves[rel_eff_index];
    
    bool correct_curve = true;
    if( rel_eff.rel_eff_eqn_type != opts->rel_eff_eqn_form() )
      correct_curve = false;
    
    if( (rel_eff.rel_eff_eqn_type != RelActCalc::RelEffEqnForm::FramPhysicalModel)
        && (rel_eff.rel_eff_eqn_order != opts->rel_eff_eqn_order()) )
      correct_curve = false;
    if( rel_eff.name != opts->name().toUTF8() )
      correct_curve = false;

    if( !correct_curve )
    {
      any_curve_reset = true;
      opts->setRelEffCurveInput( rel_eff );
    }

    std::optional<RelActCalcAuto::RelActAutoSolution::PhysicalModelFitInfo> phys_info;
    if( rel_eff_index < m_solution->m_phys_model_results.size() )
      phys_info = m_solution->m_phys_model_results[rel_eff_index];

    assert( (rel_eff.rel_eff_eqn_type != RelActCalc::RelEffEqnForm::FramPhysicalModel) || phys_info.has_value() );
    if( (rel_eff.rel_eff_eqn_type == RelActCalc::RelEffEqnForm::FramPhysicalModel) && phys_info.has_value() )
    {
      const RelActCalcAuto::RelActAutoSolution::PhysicalModelFitInfo &phys_info_ref = *phys_info;
      opts->update_self_atten_shield_widget( phys_info_ref.self_atten );
      opts->update_external_atten_shield_widget( phys_info_ref.ext_shields );
   
      //phys_info_ref.hoerl_b/hoerl_c will have (double) values iff the correction function was used
      assert( phys_info_ref.hoerl_b.has_value() == phys_info_ref.hoerl_c.has_value() );
      // An option rule may have changed which is used, but that is only for this spectrum, and not a change to the inputs.
      const bool soln_uses_corr = phys_info_ref.hoerl_b.has_value();
      if( (soln_uses_corr != opts->phys_model_corr().uses_correction()) && !m_solution->m_applied_option_rule )
      {
        cerr << "Warning: mismatch between solution using a correction function, and GUI saying it is"
        << " {solution: " << soln_uses_corr << ", GUI: " << opts->phys_model_corr().uses_correction() << "}";
        cerr << endl;
        RelActCalcAuto::RelEffCurveInput::PhysModelCorrInput corr = opts->phys_model_corr();
        corr.corr_fcn = phys_info_ref.corr_fcn;
        opts->setPhysModelCorr( corr );
      }
    }//if( Physical model fit info is available )


    try
    {
      const string rel_eff_eqn_txt = "y = " + answer->rel_eff_txt( true, rel_eff_index );
      opts->setEqnTxt( rel_eff_eqn_txt );
    }catch( std::exception & )
    {
      assert( 0 ); // we shouldnt get here, I dont think
      opts->setEqnTxt( "Error getting equation text" );
    }
  }//for( size_t rel_eff_index = 0; rel_eff_index < num_rel_eff_curves; ++rel_eff_index )

  // Cross-curve shielding isnt set by `setRelEffCurveInput(...)`, since it depends on the other curves.
  //  Note: this must remain after the loop above has set *all* curves: a curve name change inside that loop rebuilds the
  //  per-curve "shielded by" checkboxes (see `handleRelEffCurveNameChanged(...)`) using curve types that may not have
  //  been updated yet, so this is where the checkbox lists and selections are made correct again.  (A name change
  //  always sets `any_curve_reset`.)
  if( any_curve_reset )
  {
    updateMultiPhysicalModelUI( nullptr, nullptr );

    vector<set<size_t>> shielded_by;
    for( const RelActCalcAuto::RelEffCurveInput &rel_eff : m_solution->m_options.rel_eff_curves )
      shielded_by.push_back( rel_eff.shielded_by_other_phys_model_curve_shieldings );
    setGuiShieldingCurves( shielded_by );
  }//if( any_curve_reset )

  
  m_solution_updated.emit( m_solution );
  if( m_solution && RelActCalcAuto::RelActAutoSolution::is_usable_status(m_solution->m_status) )
    m_calc_successful.emit();
  else
    m_calc_failed.emit();
  
  if( any_nucs_updated )
    m_render_flags |= RenderActions::UpdateRefGammaLines;

  // `render_and_rebaseline` (declared at the top of this function) does the scheduleRender() and
  //  clears AddUndoRedoStep - here, and on the early return in the failure branch above.
}//void updateFromCalc( std::shared_ptr<RelActCalcAuto::RelActAutoSolution> answer )


void RelActAutoGui::handleCalcException( std::shared_ptr<std::string> message,
                                        std::shared_ptr<std::atomic_bool> cancel_flag )
{
  assert( message );
  if( !message )
    return;

  // Mirrors updateFromCalc: a calculation result arriving (success or failure) is not a
  //  user edit, so any synchronous addUndoRedoStep calls triggered by widget mutations
  //  below should be suppressed.
  UndoRedoManager::BlockUndoRedoInserts undo_blocker;

  // If we started a new calculation between when this one was started, and right now, dont
  //  do anything to the GUI state.
  if( cancel_flag != m_cancel_calc )
    return;

  m_is_calculating = false;
  m_progress_timer->stop();
  m_calc_progress.reset();
  m_status_indicator->hide();

  string msg = "Calculation error: ";
  msg += *message;

  m_error_msg->setText( msg );
  m_error_msg->show();

  m_fit_chi2_msg->setText( "" ); // should already be hidden, but JIC
  m_fit_chi2_msg->hide();

  m_solution.reset();

  setOptionsForNoSolution();

  m_solution_updated.emit( m_solution );
  m_calc_failed.emit();

  // See the matching comment in updateFromCalc: clear any AddUndoRedoStep flag set as a
  //  side-effect of the widget mutations above so the deferred render does not record a
  //  spurious undo step for a failure that the user did not initiate.  We do still want the
  //  render, so the undo baseline picks up the widget changes `setOptionsForNoSolution()` made.
  m_render_flags.clear( RenderActions::AddUndoRedoStep );
  scheduleRender();
}//void handleCalcException( std::shared_ptr<std::string> message )


void RelActAutoGui::updateCalcProgressText()
{
  // A canceled calculation (e.g., by `deSerialize`) is not reported on, even before it returns.
  const shared_ptr<CalcProgress> calc_progress = m_calc_progress;
  if( !m_is_calculating || !calc_progress || (m_cancel_calc && m_cancel_calc->load()) )
  {
    m_progress_timer->stop();
    return;
  }

  std::optional<RelActCalcAuto::SolveProgress> latest;
  {
    std::lock_guard<std::mutex> lock( calc_progress->m_mutex );
    latest = calc_progress->m_latest;
  }

  const std::chrono::duration<double> elapsed = std::chrono::steady_clock::now() - calc_progress->m_start;
  m_status_indicator->setText( calc_progress_text( latest, elapsed.count() ) );

  const shared_ptr<const RelActCalcAuto::ProvisionalSolution> prov = latest ? latest->provisional : nullptr;
  if( prov && (prov != calc_progress->m_shown_provisional) )
  {
    calc_progress->m_shown_provisional = prov;
    showProvisionalSolution( *prov, calc_progress->m_back_sub );
  }
}//void updateCalcProgressText()


void RelActAutoGui::showProvisionalSolution( const RelActCalcAuto::ProvisionalSolution &prov,
                                             const bool fit_is_back_sub )
{
  // Showing where a fit is heading is not a user edit.
  UndoRedoManager::BlockUndoRedoInserts undo_blocker;

  // The chart shows what the last finished fit was to (see `updateFromCalc`).  If that was background-subtracted
  //  data but this fit is not, show the foreground now, as the result will.
  if( m_back_sub_foreground && !fit_is_back_sub )
  {
    m_back_sub_foreground = nullptr;
    m_spectrum->setData( m_foreground, true );
    m_spectrum->setBackground( m_showing_background ? m_background : nullptr );
    m_spectrum->setDisplayScaleFactor( m_background_sf, SpecUtils::SpectrumType::Background );
  }

  // Peaks fit to background-subtracted data, shown on the foreground, get their continua re-fit to it.
  const bool use_refit_continua = fit_is_back_sub && !m_back_sub_foreground
                                  && !prov.fit_peaks_without_back_sub.empty();
  m_peak_model->setPeaks( use_refit_continua ? prov.fit_peaks_without_back_sub : prov.fit_peaks );

  // The Rel. Eff. tab gets just the curves: its data points need the free-peak fit that is only done on a
  //  finished solution.  Not until it has been rendered though, or the updates would pile up waiting for it.
  if( m_rel_eff_chart->isRendered()
     && (prov.curves.size() == static_cast<size_t>( m_rel_eff_opts_menu->count() )) )
  {
    // Show the energies the fit covers, as there are no data points to set the chart's energy range.
    pair<double,double> energy_extent{ std::numeric_limits<double>::max(), -std::numeric_limits<double>::max() };
    for( const PeakDef &peak : prov.fit_peaks )
    {
      energy_extent.first = (std::min)( energy_extent.first, peak.lowerX() );
      energy_extent.second = (std::max)( energy_extent.second, peak.upperX() );
    }

    vector<RelEffChart::ReCurveInfo> info_sets;
    for( const RelActCalcAuto::ProvisionalSolution::Curve &curve : prov.curves )
    {
      RelEffChart::ReCurveInfo info;
      info.rel_acts = curve.rel_activities;
      info.js_rel_eff_eqn = curve.rel_eff_js_fcn;
      info.re_curve_name = WString::fromUTF8( curve.name );
      info.energy_extent = energy_extent;
      info_sets.push_back( std::move(info) );
    }

    m_rel_eff_chart->setData( info_sets, true );
  }//if( Rel. Eff. chart can be updated )

  // The enrichment of each curve that has one (by the same rule as `updateFromCalc`), without uncertainty.
  string enrich_txt;
  for( const RelActCalcAuto::ProvisionalSolution::Curve &curve : prov.curves )
  {
    const SandiaDecay::Nuclide * const iso = enrichment_isotope( curve_nuclides( curve.rel_activities ) );
    if( !iso )
      continue;

    for( const pair<const SandiaDecay::Nuclide *,double> &mass_frac : curve.mass_fractions )
    {
      if( mass_frac.first == iso )
        enrich_txt += (enrich_txt.empty() ? "" : ", ") + iso->symbol + " ≈ "
                      + SpecUtils::printCompact( 100.0*mass_frac.second, 3 ) + "%";
    }
  }//for( const RelActCalcAuto::ProvisionalSolution::Curve &curve : prov.curves )

  if( enrich_txt.empty() )
  {
    m_fit_chi2_msg->setText( "" );
    m_fit_chi2_msg->hide();
  }else
  {
    m_fit_chi2_msg->setText( WString::tr("raag-provisional-enrich").arg( enrich_txt ) );
    m_fit_chi2_msg->setToolTip( WString::tr("raag-tt-provisional-enrich") );
    m_fit_chi2_msg->show();
  }

  setProvisionalShown( true );
}//void showProvisionalSolution(...)


void RelActAutoGui::setProvisionalShown( const bool shown )
{
  if( hasStyleClass( "RelActAutoProvisional" ) != shown )
    toggleStyleClass( "RelActAutoProvisional", shown );
}//void setProvisionalShown( const bool shown )
