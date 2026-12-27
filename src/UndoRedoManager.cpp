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

#include <atomic>
#include <string>
#include <iostream>
#include <algorithm>

#include <Wt/WServer.h>

#include "SpecUtils/SpecFile.h"
#include "SpecUtils/StringAlgo.h"

#include "InterSpec/SpecMeas.h"
#include "InterSpec/InterSpec.h"
#include "InterSpec/PeakModel.h"
#include "InterSpec/WidgetUtils.h"
#include "InterSpec/InterSpecApp.h"
#include "InterSpec/WarningWidget.h"
#include "InterSpec/UndoRedoManager.h"


using namespace std;

namespace
{
  /** The number of undo/redo steps to keep in memory; There may be `ns_max_steps + ns_nsteps_histerious`
   steps in memory before cleanup is triggered.
   
   This value applies to all sessions - in the future we could add a member variable to #UndoRedoManager to allow more
   fine-grained control.
   */
  std::atomic<int> ns_max_steps( 250 );
  
  /** The amount of steps we can go over #ns_max_steps, before triggering a cleanup.
   
   Current value of 10 is arbitrarily chosen, just so the #UndoRedoManager::limitTotalStepsInMemory
   isnt constantly being called, but also so we dont go to much over #ns_max_steps.
   */
  const int ns_nsteps_histerious = 10;
  
  
  struct ClearStateOnDestruct
  {
  protected:
    UndoRedoManager::State &m_state;
    
  public:
    ClearStateOnDestruct( UndoRedoManager::State &state, const UndoRedoManager::State new_state )
      : m_state( state )
    {
      m_state = new_state;
    }
    
    ~ClearStateOnDestruct()
    {
      m_state = UndoRedoManager::State::Neither;
    }
  };//struct DoWorkOnDestruct
}//namespace


bool UndoRedoManager::spec_key_equal( const spec_key_t &lhs, const spec_key_t &rhs )
{
  const std::weak_ptr<SpecMeas> &lptr = std::get<0>(lhs);
  const std::weak_ptr<SpecMeas> &rptr = std::get<0>(rhs);
  std::owner_less<std::weak_ptr<SpecMeas>> comp;
  const bool llr = comp(lptr,rptr);
  const bool rlr = comp(rptr,lptr);
  
  return ((llr == rlr) && (std::get<1>(lhs) == std::get<1>(rhs)));
}//bool spec_key_equal( const spec_key_t &lhs, const spec_key_t &rhs )



UndoRedoManager::UndoRedoManager( InterSpec *parent )
 : Wt::WObject(),
  m_state( UndoRedoManager::State::Neither ),
  m_steps{},
  m_step_offset{ 0 },
  m_event_loop_depth( 0 ),
  m_collected_steps{},
  m_current_specs{ nullptr },
  m_current_samples{},
  m_current_detectors{},
  m_num_steps_in_mem( 0 ),
  m_prev{},
  m_interspec( parent ),
  m_undoMenuDisableUpdate(),
  m_redoMenuDisableUpdate(),
  m_undoMenuToolTipUpdate(),
  m_redoMenuToolTipUpdate(),
  m_undoOrRedoExecuted(),
  m_PeakModelChange_counter( 0 ),
  m_PeakModelChange_starting_peaks{},
  m_PeakModelChange_starting_background_peaks{},
  m_PeakModelChange_starting_secondary_peaks{},
  m_BlockUndoRedoInserts_counter( 0 ),
  m_BlockGuiUndoRedo_counter( 0 )
{
  assert( m_interspec );
  if( !m_interspec )
    throw logic_error( "UndoRedoManager must be initializes with valid InterSpec pointer." );
  
  const SpecUtils::SpectrumType types[] = {
    SpecUtils::SpectrumType::Foreground,
    SpecUtils::SpectrumType::Background,
    SpecUtils::SpectrumType::SecondForeground
  };
  
  for( const SpecUtils::SpectrumType type : types )
  {
    const int index = static_cast<int>( type );
    m_current_specs[index] = m_interspec->measurment( type );
    m_current_samples[index] = m_interspec->displayedSamples( type );
    m_current_detectors[index] = m_interspec->detectorsToDisplay( type );
  }
    
  m_interspec->displayedSpectrumChanged().connect(
                [this]( const SpecUtils::SpectrumType a1, const std::shared_ptr<SpecMeas> a2,
                        const std::set<int> a3, const std::vector<std::string> a4 ){
                  handleSpectrumChange( a1, a2, a3, a4 );
                } );
}//UndoRedoManager


UndoRedoManager::~UndoRedoManager()
{
  
}//~UndoRedoManager()

void UndoRedoManager::PeakModelChange::setToCurrentPeaks()
{
  UndoRedoManager *manager = UndoRedoManager::instance();
  if( !manager || !manager->m_interspec )
    return;
  
  InterSpec *interspec = manager->m_interspec;
  
  // Clear all starting peaks
  auto &start_peaks = manager->m_PeakModelChange_starting_peaks;
  auto &start_background_peaks = manager->m_PeakModelChange_starting_background_peaks;
  auto &start_secondary_peaks = manager->m_PeakModelChange_starting_secondary_peaks;
  
  //assert( start_peaks.empty() );
  start_peaks.clear();
  start_background_peaks.clear();
  start_secondary_peaks.clear();
  
  // Get foreground peaks from PeakModel
  const std::shared_ptr<PeakModel> pmodel = interspec->peakModel();
  assert( pmodel );
  if( pmodel )
  {
    shared_ptr<const deque<PeakModel::PeakShrdPtr>> peaks = pmodel->peaks();
    if( peaks )
      start_peaks.insert( end(start_peaks), begin(*peaks), end(*peaks) );
  }
  
  // Get background peaks
  shared_ptr<SpecMeas> background_meas = interspec->measurment( SpecUtils::SpectrumType::Background );
  if( background_meas )
  {
    const set<int> &background_samples = interspec->displayedSamples( SpecUtils::SpectrumType::Background );
    if( !background_samples.empty() )
    {
      shared_ptr<const deque<shared_ptr<const PeakDef>>> bg_peaks = background_meas->peaks( background_samples );
      if( bg_peaks )
        start_background_peaks.insert( end(start_background_peaks), begin(*bg_peaks), end(*bg_peaks) );
    }
  }
  
  // Get secondary peaks
  shared_ptr<SpecMeas> secondary_meas = interspec->measurment( SpecUtils::SpectrumType::SecondForeground );
  if( secondary_meas )
  {
    const set<int> &secondary_samples = interspec->displayedSamples( SpecUtils::SpectrumType::SecondForeground );
    if( !secondary_samples.empty() && secondary_meas->sampleNumsWithPeaks().count(secondary_samples) )
    {
      shared_ptr<const deque<shared_ptr<const PeakDef>>> sec_peaks = secondary_meas->peaks( secondary_samples );
      if( sec_peaks )
        start_secondary_peaks.insert( end(start_secondary_peaks), begin(*sec_peaks), end(*sec_peaks) );
    }
  }
}//void UndoRedoManager::PeakModelChange::setToCurrentPeaks()


UndoRedoManager::PeakModelChange::PeakModelChange()
{
  UndoRedoManager *manager = UndoRedoManager::instance();
  if( !manager || !manager->m_interspec )
    return;
  
  if( manager->m_PeakModelChange_counter == 0 )
  {
    setToCurrentPeaks();
  }//if( manager->m_PeakModelChange_counter == 0 )
  
  manager->m_PeakModelChange_counter += 1;
}//PeakModelChange constructor


UndoRedoManager::PeakModelChange::~PeakModelChange()
{
  UndoRedoManager *manager = UndoRedoManager::instance();
  if( !manager || !manager->m_interspec )
    return;
  
  assert( manager->m_PeakModelChange_counter > 0 );
  if( manager->m_PeakModelChange_counter == 0 )
    return;
  
  manager->m_PeakModelChange_counter -= 1;
  if( manager->m_PeakModelChange_counter != 0 )
    return;
  
  // Copy starting peaks
  vector<shared_ptr<const PeakDef>> starting_peaks = manager->m_PeakModelChange_starting_peaks;
  vector<shared_ptr<const PeakDef>> starting_background_peaks = manager->m_PeakModelChange_starting_background_peaks;
  vector<shared_ptr<const PeakDef>> starting_secondary_peaks = manager->m_PeakModelChange_starting_secondary_peaks;
  
  // Clear the member variables
  manager->m_PeakModelChange_starting_peaks.clear();
  manager->m_PeakModelChange_starting_background_peaks.clear();
  manager->m_PeakModelChange_starting_secondary_peaks.clear();
  
  InterSpec *interspec = manager->m_interspec;
  
  // Get final foreground peaks
  vector<shared_ptr<const PeakDef>> final_peaks;
  const std::shared_ptr<PeakModel> pmodel = interspec->peakModel();
  assert( pmodel );
  if( pmodel )
  {
    shared_ptr<const deque<PeakModel::PeakShrdPtr>> peaks_now = pmodel->peaks();
    if( peaks_now )
      final_peaks.insert( end(final_peaks), begin(*peaks_now), end(*peaks_now) );
  }
  
  // Get final background peaks
  vector<shared_ptr<const PeakDef>> final_background_peaks;
  shared_ptr<SpecMeas> background_meas = interspec->measurment( SpecUtils::SpectrumType::Background );
  if( background_meas )
  {
    const set<int> &background_samples = interspec->displayedSamples( SpecUtils::SpectrumType::Background );
    if( !background_samples.empty() && background_meas->sampleNumsWithPeaks().count(background_samples) )
    {
      shared_ptr<const deque<shared_ptr<const PeakDef>>> bg_peaks = background_meas->peaks( background_samples );
      if( bg_peaks )
        final_background_peaks.insert( end(final_background_peaks), begin(*bg_peaks), end(*bg_peaks) );
    }
  }
  
  // Get final secondary peaks
  vector<shared_ptr<const PeakDef>> final_secondary_peaks;
  shared_ptr<SpecMeas> secondary_meas = interspec->measurment( SpecUtils::SpectrumType::SecondForeground );
  if( secondary_meas )
  {
    const set<int> &secondary_samples = interspec->displayedSamples( SpecUtils::SpectrumType::SecondForeground );
    if( !secondary_samples.empty() && secondary_meas->sampleNumsWithPeaks().count(secondary_samples) )
    {
      shared_ptr<const deque<shared_ptr<const PeakDef>>> sec_peaks = secondary_meas->peaks( secondary_samples );
      if( sec_peaks )
        final_secondary_peaks.insert( end(final_secondary_peaks), begin(*sec_peaks), end(*sec_peaks) );
    }
  }
  
  // Check if anything changed
  const bool foreground_changed = (starting_peaks != final_peaks);
  const bool background_changed = (starting_background_peaks != final_background_peaks);
  const bool secondary_changed = (starting_secondary_peaks != final_secondary_peaks);
  
  if( !foreground_changed && !background_changed && !secondary_changed )
    return;
  
  if( !foreground_changed )
  {
    starting_peaks.clear();
    final_peaks.clear();
  }
  
  if( !background_changed )
  {
    starting_background_peaks.clear();
    final_background_peaks.clear();
  }

  if( !secondary_changed )
  {
    starting_secondary_peaks.clear();
    final_secondary_peaks.clear();
  }
  
  // Create undo/redo functions
  function<void(bool)> undo_redo = [starting_peaks, final_peaks,
                                     starting_background_peaks, final_background_peaks,
                                     starting_secondary_peaks, final_secondary_peaks,
                                     foreground_changed, background_changed, secondary_changed]( const bool is_undo ){
    InterSpec *viewer = InterSpec::instance();
    assert( viewer );
    if( !viewer )
      return;
    
    // Restore foreground peaks
    if( foreground_changed )
    {
      const std::shared_ptr<PeakModel> pmodel = viewer->peakModel();
      assert( pmodel );
      if( pmodel )
        pmodel->setPeaks( is_undo ? starting_peaks : final_peaks );
    }
    
    // Restore background peaks
    if( background_changed )
    {
      try
      {
        const vector<shared_ptr<const PeakDef>> &peaks_to_set = is_undo ? starting_background_peaks : final_background_peaks;
        auto peaks_deque = make_shared<deque<shared_ptr<const PeakDef>>>( begin(peaks_to_set), end(peaks_to_set) );
        viewer->setPeaks( SpecUtils::SpectrumType::Background, peaks_deque );
      }catch( std::exception &e )
      {
        Wt::log("error") << "Error restoring background peaks: " << e.what();
      }
    }
    
    // Restore secondary peaks
    if( secondary_changed )
    {
      try
      {
        const vector<shared_ptr<const PeakDef>> &peaks_to_set = is_undo ? starting_secondary_peaks : final_secondary_peaks;
        auto peaks_deque = make_shared<deque<shared_ptr<const PeakDef>>>( begin(peaks_to_set), end(peaks_to_set) );
        viewer->setPeaks( SpecUtils::SpectrumType::SecondForeground, peaks_deque );
      }catch( std::exception &e )
      {
        Wt::log("error") << "Error restoring secondary peaks: " << e.what();
      }
    }
  };//undo_redo
  
  function<void()> undo = [undo_redo](){ undo_redo(true); };
  function<void()> redo = [undo_redo](){ undo_redo(false); };
  
  // Create description
  const int dpeaks = static_cast<int>(final_peaks.size()) - static_cast<int>(starting_peaks.size());
  const int dbackground = static_cast<int>(final_background_peaks.size()) - static_cast<int>(starting_background_peaks.size());
  const int dsecondary = static_cast<int>(final_secondary_peaks.size()) - static_cast<int>(starting_secondary_peaks.size());
  
  string desc;
  if( foreground_changed )
  {
    desc = (dpeaks == 0) ? "edit peak" : ((dpeaks < 0) ? "remove peak" : "add peak");
    if( abs(dpeaks) > 1 )
      desc += "s";
  }
  
  if( background_changed )
  {
    if( !desc.empty() )
      desc += " & ";
    string bg_desc = (dbackground == 0) ? "edit background peak" : ((dbackground < 0) ? "remove background peak" : "add background peak");
    if( abs(dbackground) > 1 )
      bg_desc += "s";
    desc += bg_desc;
  }
  
  if( secondary_changed )
  {
    if( !desc.empty() )
      desc += " & ";
    string sec_desc = (dsecondary == 0) ? "edit secondary peak" : ((dsecondary < 0) ? "remove secondary peak" : "add secondary peak");
    if( abs(dsecondary) > 1 )
      sec_desc += "s";
    desc += sec_desc;
  }
  
  manager->addUndoRedoStep( undo, redo, desc );
}//~PeakModelChange()


UndoRedoManager::BlockUndoRedoInserts::BlockUndoRedoInserts()
{
  UndoRedoManager *manager = UndoRedoManager::instance();
  if( manager )
    manager->m_BlockUndoRedoInserts_counter += 1;
}//BlockUndoRedoInserts constructor


UndoRedoManager::BlockUndoRedoInserts::~BlockUndoRedoInserts()
{
  UndoRedoManager *manager = UndoRedoManager::instance();
  if( manager )
  {
    assert( manager->m_BlockUndoRedoInserts_counter > 0 );
    if( manager->m_BlockUndoRedoInserts_counter > 0 )
      manager->m_BlockUndoRedoInserts_counter -= 1;
  }
}//~BlockUndoRedoInserts()


UndoRedoManager::BlockGuiUndoRedo::BlockGuiUndoRedo()
  : Wt::WObject(),
    m_valid( false ),
    m_peak_change( nullptr )
{
  UndoRedoManager *manager = UndoRedoManager::instance();
  if( !manager || !manager->canAddUndoRedoNow() )
    return;
  
  m_valid = true;
  m_peak_change = make_unique<UndoRedoManager::PeakModelChange>();
  
  if( manager->m_BlockGuiUndoRedo_counter == 0 )
  {
    manager->m_undoMenuDisableUpdate.emit( true );
    manager->m_redoMenuDisableUpdate.emit( true );
    manager->m_undoMenuToolTipUpdate.emit( Wt::WString() );
    manager->m_redoMenuToolTipUpdate.emit( Wt::WString() );
  }//if( manager->m_BlockGuiUndoRedo_counter == 0 )
  
  manager->m_BlockGuiUndoRedo_counter += 1;
}//BlockGuiUndoRedo constructor


UndoRedoManager::BlockGuiUndoRedo::~BlockGuiUndoRedo()
{
  if( !m_valid )
    return;
  
  UndoRedoManager *manager = UndoRedoManager::instance();
  if( !manager )
    return;
  
  assert( manager->m_BlockGuiUndoRedo_counter > 0 );
  if( manager->m_BlockGuiUndoRedo_counter > 0 )
    manager->m_BlockGuiUndoRedo_counter -= 1;
  
  if( manager->m_BlockGuiUndoRedo_counter == 0 )
  {
    // Add the steps held back while blocked; this is before `m_peak_change` destructs and adds its
    //  step.  Each held step is from a separate, earlier, user action, so they are inserted as
    //  separate steps, rather than being combined with each other, and with whatever else this
    //  event loop adds (e.g., closing the dialog), like #addUndoRedoStep would do.
    std::vector<UndoRedoStep> held;
    held.swap( manager->m_steps_after_gui_block );
    if( !held.empty() && manager->canAddUndoRedoNow() && (ns_max_steps >= 0) )
    {
      manager->flushCollectedSteps();
      for( UndoRedoStep &step : held )
        manager->insertStepInternal( std::move(step) );
    }//if( we can add the held steps )
    
    manager->updateMenuItemStates();
  }//if( manager->m_BlockGuiUndoRedo_counter == 0 )
}//BlockGuiUndoRedo destructor


UndoRedoManager::EventLoopSentry::EventLoopSentry()
 : m_invalidated( false )
{
  // Look the manager up fresh (rather than caching the pointer) so we are robust to the manager
  //  being created or destroyed during a notify.  If the manager we increment here gets destroyed
  //  mid-notify (e.g. "Clear Session..."), `InterSpecApp::notify` calls #invalidate so our destructor
  //  skips the matching #endEventLoop on the freshly created manager.
  UndoRedoManager *manager = UndoRedoManager::instance();
  if( manager )
    manager->beginEventLoop();
}//EventLoopSentry constructor


void UndoRedoManager::EventLoopSentry::invalidate()
{
  // Called when the manager we incremented was destroyed mid-notify; skip #endEventLoop on destruction.
  m_invalidated = true;
}//void invalidate()


UndoRedoManager::EventLoopSentry::~EventLoopSentry()
{
  if( m_invalidated )
    return;  // manager we incremented was destroyed mid-notify (e.g. Clear Session) - nothing to balance

  UndoRedoManager *manager = UndoRedoManager::instance();
  if( manager )
    manager->endEventLoop();  // endEventLoop -> flushCollectedSteps never throws
}//~EventLoopSentry()


UndoRedoManager *UndoRedoManager::instance()
{
  InterSpec *viewer = InterSpec::instance();
  
  //assert( viewer );  //this will hit sometimes in the destruction of the app
  if( !viewer )
    return nullptr;
  
  UndoRedoManager *manager = viewer->undoRedoManager();
  return manager;
}//UndoRedoManager::instance()


int UndoRedoManager::maxUndoRedoSteps()
{
  return ns_max_steps.load();
}


void UndoRedoManager::setMaxUndoRedoSteps( const int steps )
{
  ns_max_steps = steps;
}


void UndoRedoManager::addUndoRedoStep( std::function<void()> undo,
                                       std::function<void()> redo,
                                       const std::string &description,
                                       std::function<bool()> isValid )
{
  assert( undo || redo );
  
  if( !m_steps )
  {
    Wt::log("debug") << "No spectrum file set for undo/redo.";
    return;
  }
  
  assert( m_step_offset <= m_steps->size() );
  
  if( m_state != State::Neither )
  {
    Wt::log("debug") << "UndoRedoManager::addUndoRedoStep(): not adding undo/redo step"
                        " - currently executing undo or redo.";
    return;
  }//if( m_state != State::Neither )
  
  if( m_BlockUndoRedoInserts_counter > 0 )
  {
    Wt::log("debug") << "UndoRedoManager::addUndoRedoStep(): not adding undo/redo step"
                        " - currently an active BlockUndoRedoInserts.";
    return;
  }
  
  if( m_BlockGuiUndoRedo_counter > 0 )
  {
    Wt::log("debug") << "UndoRedoManager::addUndoRedoStep(): not adding undo/redo step"
                        " - currently an active BlockGuiUndoRedo.";
    return;
  }
  
  const int max_steps = ns_max_steps;
  if( max_steps < 0 )
  {
    Wt::log("debug") << "UndoRedoManager::addUndoRedoStep(): undo/redo disabled app-wide.";
    return;
  }

  UndoRedoStep step{ std::move(undo), std::move(redo), description,
                     std::chrono::system_clock::now(), std::move(isValid) };

  if( m_event_loop_depth > 0 )
  {
    // Inside an InterSpecApp::notify(...) event loop - collect the step now; all steps collected
    //  during this loop are combined into a single step when the loop finishes (#flushCollectedSteps).
    m_collected_steps.push_back( std::move(step) );
    return;
  }//if( m_event_loop_depth > 0 )

  // Not inside a notify event loop (e.g., a WResource::handleRequest(...) that grabbed a fresh
  //  WApplication::UpdateLock on a worker thread) - insert immediately, as we always have.
  insertStepInternal( std::move(step) );
}//void addUndoRedoStep(...)


void UndoRedoManager::addUndoRedoStepAfterGuiBlock( std::function<void()> undo,
                                                    std::function<void()> redo,
                                                    const std::string &description,
                                                    std::function<bool()> isValid )
{
  const bool otherwiseAllowed = (m_steps && (m_state == State::Neither)
                                 && (m_BlockUndoRedoInserts_counter == 0) && (ns_max_steps >= 0));
  if( (m_BlockGuiUndoRedo_counter > 0) && otherwiseAllowed )
  {
    m_steps_after_gui_block.push_back( UndoRedoStep{ std::move(undo), std::move(redo), description,
                                                    std::chrono::system_clock::now(), std::move(isValid) } );
    return;
  }//if( blocked only by the GUI block )
  
  addUndoRedoStep( std::move(undo), std::move(redo), description, std::move(isValid) );
}//void addUndoRedoStepAfterGuiBlock(...)


bool UndoRedoManager::stepIsUsable( const UndoRedoStep &step, const bool undo )
{
  if( !(undo ? step.m_undo : step.m_redo) )
    return false;
  
  try
  {
    return !step.m_isValid || step.m_isValid();
  }catch( std::exception &e )
  {
    Wt::log("error") << "UndoRedoManager: error checking step validity: " << e.what();
  }
  
  return false;
}//bool stepIsUsable( const UndoRedoStep &step, const bool undo )


void UndoRedoManager::insertStepInternal( UndoRedoStep step )
{
  assert( m_steps );
  if( !m_steps )
    return;

  assert( m_step_offset <= m_steps->size() );

  const int max_steps = ns_max_steps;
  const size_t num_steps = m_steps->size();

  if( (m_step_offset != 0) && (m_step_offset <= num_steps) )
  {
    // If we are here, we have hit 'undo' one or more times, and now we are making a new edit
    //  that we want an undo step for.  Instead of just discarding `m_step_offset` undo steps,
    //  like some programs, we'll instead make it so if the user hits undo, after this new step
    //  they are adding, the undo's will unwind the previous undo steps, and then re-execute
    //  the undo steps.
    for( size_t index = 0; index < m_step_offset; ++index )
    {
      UndoRedoStep prev_step = (*m_steps)[num_steps - 1 - index];
      std::swap( prev_step.m_redo, prev_step.m_undo );
      m_num_steps_in_mem += 1;
      m_steps->push_back( prev_step );
    }//
  }//if( m_step_offset != 0 )

  m_step_offset = 0;
  m_num_steps_in_mem += 1;
  m_steps->push_back( std::move(step) );

  m_undoMenuDisableUpdate.emit( false );
  m_undoMenuToolTipUpdate.emit( Wt::WString::fromUTF8(m_steps->back().m_description) );
  m_redoMenuDisableUpdate.emit( true );
  m_redoMenuToolTipUpdate.emit( Wt::WString() );


  // Cleaning up the history isnt a super-cheap operation, so we'll We'll wait until we
  //  are #ns_nsteps_histerious over the max limit, to bother to clean things up.
  //  Also, we'll clean things up outside of the main event loop
  if( (max_steps != 0) && (m_num_steps_in_mem > (max_steps + ns_nsteps_histerious)) )
    scheduleLimitTotalSteps( std::chrono::milliseconds(100) );
}//void insertStepInternal( UndoRedoStep step )


void UndoRedoManager::beginEventLoop()
{
  m_event_loop_depth += 1;
}//void beginEventLoop()


void UndoRedoManager::endEventLoop()
{
  assert( m_event_loop_depth > 0 );
  if( m_event_loop_depth == 0 )  // underflow guard: manager may have been created mid-notify
    return;

  m_event_loop_depth -= 1;

  if( m_event_loop_depth == 0 )
  {
    const bool had_steps = !m_collected_steps.empty();
    flushCollectedSteps();

    // `InterSpecApp::notify(...)` ends the loop after Wt has rendered its response, so push the
    //  undo/redo menu changes made by the flush, instead of leaving them for the next request.
    Wt::WApplication * const app = Wt::WApplication::instance();
    if( had_steps && app && app->updatesEnabled() )
      app->triggerUpdate();
  }//if( m_event_loop_depth == 0 )
}//void endEventLoop()


void UndoRedoManager::flushCollectedSteps()
{
  if( m_collected_steps.empty() )
    return;

  try
  {
    if( m_collected_steps.size() == 1 )
    {
      // Single step: insert it unchanged (this path is byte-for-byte the pre-coalescing behavior).
      insertStepInternal( std::move(m_collected_steps[0]) );
    }else
    {
      // Description: join the unique sub-step descriptions (in first-seen order) with " & ", capping
      //  the number shown so the menu tooltip doesnt grow without bound.
      const size_t max_desc_parts = 3;
      vector<string> desc_parts;
      for( const UndoRedoStep &s : m_collected_steps )
      {
        if( s.m_description.empty() )
          continue;
        if( std::find(begin(desc_parts), end(desc_parts), s.m_description) != end(desc_parts) )
          continue;
        desc_parts.push_back( s.m_description );
      }//for( const UndoRedoStep &s : m_collected_steps )

      string description;
      const size_t nparts = std::min( desc_parts.size(), max_desc_parts );
      for( size_t i = 0; i < nparts; ++i )
        description += (i ? " & " : "") + desc_parts[i];
      if( desc_parts.size() > max_desc_parts )
        description += " & ...";

      const std::chrono::time_point<std::chrono::system_clock> when = m_collected_steps.back().m_time;

      const shared_ptr<vector<UndoRedoStep>> steps
                       = make_shared<vector<UndoRedoStep>>( std::move(m_collected_steps) );

      bool any_undo = false, any_redo = false, all_have_validity = true;
      for( const UndoRedoStep &s : *steps )
      {
        any_undo = (any_undo || static_cast<bool>(s.m_undo));
        any_redo = (any_redo || static_cast<bool>(s.m_redo));
        all_have_validity = (all_have_validity && static_cast<bool>(s.m_isValid));
      }

      // The combined step is valid while any sub-step is (a sub-step without a test is always valid).
      std::function<bool()> combined_valid;
      if( all_have_validity )
      {
        combined_valid = [steps]() -> bool {
          for( const UndoRedoStep &s : *steps )
          {
            if( stepIsUsable( s, true ) || stepIsUsable( s, false ) )
              return true;
          }
          return false;
        };
      }//if( all_have_validity )

      // Undo runs the collected steps' undos in reverse order; redo runs the redos in forward order.
      //  Each sub-step is wrapped so one failure doesnt prevent reverting/replaying the rest.
      std::function<void()> combined_undo;
      if( any_undo )
      {
        combined_undo = [steps](){
          for( size_t i = steps->size(); i > 0; --i )
          {
            const std::function<void()> &fcn = (*steps)[i-1].m_undo;
            if( !stepIsUsable( (*steps)[i-1], true ) )
              continue;
            try{ fcn(); }catch( std::exception &e ){ Wt::log("error") << "Error in combined undo step: " << e.what(); }
          }
        };
      }//if( any_undo )

      std::function<void()> combined_redo;
      if( any_redo )
      {
        combined_redo = [steps](){
          for( size_t i = 0; i < steps->size(); ++i )
          {
            const std::function<void()> &fcn = (*steps)[i].m_redo;
            if( !stepIsUsable( (*steps)[i], false ) )
              continue;
            try{ fcn(); }catch( std::exception &e ){ Wt::log("error") << "Error in combined redo step: " << e.what(); }
          }
        };
      }//if( any_redo )

      insertStepInternal( UndoRedoStep{ std::move(combined_undo), std::move(combined_redo),
                                        description, when, std::move(combined_valid) } );
    }//if( m_collected_steps.size() == 1 ) / else
  }catch( std::exception &e )
  {
    Wt::log("error") << "UndoRedoManager::flushCollectedSteps(): error inserting combined step: " << e.what();
  }//try / catch

  m_collected_steps.clear();
}//void flushCollectedSteps()


bool UndoRedoManager::canUndo() const
{
  return m_steps && (m_step_offset < m_steps->size());
}


bool UndoRedoManager::canRedo() const
{
  return (m_step_offset > 0);
}

void UndoRedoManager::executeUndo()
{
  if( m_BlockGuiUndoRedo_counter > 0 )
  {
    Wt::log("debug") << "Currently blocking GUI undo.";
    return;
  }
  
  if( !m_steps || (m_step_offset >= m_steps->size()) )
  {
    updateMenuItemStates();
    Wt::log("debug") << "No more undo steps to execute.";
    return;
  }
  
  ClearStateOnDestruct state_guard( m_state, UndoRedoManager::State::InUndo );
  
  UndoRedoStep *step = nullptr;
  while( m_step_offset < m_steps->size() )
  {
    UndoRedoStep *this_step = &((*m_steps)[m_steps->size() - 1 - m_step_offset]);
    m_step_offset += 1;
    
    if( stepIsUsable( *this_step, true ) )
    {
      step = this_step;
      break;
    }
  }//while( m_step_offset < m_steps->size() )
  
  assert( !step || step->m_undo );
  if( !step )
  {
    assert( m_step_offset == m_steps->size() );
    m_step_offset = m_steps->size();
    updateMenuItemStates();
    Wt::log("debug") << "No non-empty undo steps to execute.";
    return;
  }//if( !step )
  
  
  try
  {
    step->m_undo();
  }catch( std::exception &e )
  {
    const string message = "Error executing undo step: " + std::string(e.what());
    Wt::log("error") << message;
    passMessage( message, WarningWidget::WarningMsgHigh );
  }// try / catch

  updateMenuItemStates();
  m_undoOrRedoExecuted.emit();
}//UndoRedoManager::executeUndo()


void UndoRedoManager::executeRedo()
{
  if( m_BlockGuiUndoRedo_counter > 0 )
  {
    Wt::log("debug") << "Currently blocking GUI redo.";
    return;
  }
  
  if( !m_steps || (m_step_offset == 0) || m_steps->empty() )
  {
    updateMenuItemStates();
    Wt::log("debug") << "No redo steps to execute.";
    return;
  }
  
  ClearStateOnDestruct state_guard( m_state, UndoRedoManager::State::InRedo );
  
  assert( m_step_offset <= m_steps->size() );
  if( m_step_offset > m_steps->size() )
    m_step_offset = m_steps->size();
  
  UndoRedoStep *step = nullptr;
  while( m_step_offset > 0 )
  {
    UndoRedoStep *this_step = &((*m_steps)[m_steps->size() - m_step_offset]);
    m_step_offset -= 1;
    
    if( stepIsUsable( *this_step, false ) )
    {
      step = this_step;
      break;
    }
  }//while( m_step_offset > 0 )
  
  assert( !step || step->m_redo );
  if( !step )
  {
    assert( m_step_offset == 0 );
    m_step_offset = 0;
    updateMenuItemStates();
    Wt::log("debug") << "No non-empty redo steps to execute.";
    return;
  }//if( !step )
  
  try
  {
    step->m_redo();
  }catch( std::exception &e )
  {
    const string message = "Error executing redo step: " + std::string(e.what());
    Wt::log("error") << message;
    passMessage( message, WarningWidget::WarningMsgHigh );
  }// try / catch

  updateMenuItemStates();
  m_undoOrRedoExecuted.emit();
}//void UndoRedoManager::executeRedo()


bool UndoRedoManager::isInUndo() const
{
  return (m_state == State::InUndo);
}


bool UndoRedoManager::isInRedu() const
{
  return (m_state == State::InRedo);
}


bool UndoRedoManager::isInUndoOrRedo() const
{
  return (m_state != State::Neither);
}


bool UndoRedoManager::canAddUndoRedoNow() const
{
  if( !m_steps )
    return false;
  
  if( m_state != State::Neither )
    return false;
  
  if( m_BlockUndoRedoInserts_counter > 0 )
    return false;
  
  if( m_BlockGuiUndoRedo_counter > 0 )
    return false;
  
  return true;
}//bool canAddUndoRedoNow() const


Wt::Signal<bool> &UndoRedoManager::undoMenuDisableUpdate()
{
  return m_undoMenuDisableUpdate;
}


Wt::Signal<bool> &UndoRedoManager::redoMenuDisableUpdate()
{
  return m_redoMenuDisableUpdate;
}


Wt::Signal<Wt::WString> &UndoRedoManager::undoMenuToolTipUpdate()
{
  return m_undoMenuToolTipUpdate;
}


Wt::Signal<Wt::WString> &UndoRedoManager::redoMenuToolTipUpdate()
{
  return m_redoMenuToolTipUpdate;
}


Wt::Signal<> &UndoRedoManager::undoOrRedoExecuted()
{
  return m_undoOrRedoExecuted;
}


void UndoRedoManager::clearUndoRedu()
{
  m_collected_steps.clear();
  m_steps_after_gui_block.clear();

  if( m_steps )
    m_steps->clear();
  m_step_offset = 0;

  updateMenuItemStates();
}//void clearUndoRedu()


void UndoRedoManager::updateMenuItemStates()
{
  if( !m_steps || m_steps->empty() )
  {
    m_undoMenuDisableUpdate.emit( true );
    m_redoMenuDisableUpdate.emit( true );
    m_undoMenuToolTipUpdate.emit( Wt::WString() );
    m_redoMenuToolTipUpdate.emit( Wt::WString() );
    
    return;
  }//if( !m_steps )
  
  
  // Find next undo step
  UndoRedoStep *undo_step = nullptr;
  for( size_t offset = m_step_offset; (offset < m_steps->size()) && !undo_step; ++offset )
  {
    UndoRedoStep *this_step = &((*m_steps)[m_steps->size() - 1 - offset]);
    
    if( stepIsUsable( *this_step, true ) )
      undo_step = this_step;
  }//while( m_step_offset < m_steps->size() )
  
  // Find next redo step
  UndoRedoStep *redo_step = nullptr;
  for( size_t offset = min(m_step_offset, m_steps->size()); (offset > 0) && !redo_step; --offset )
  {
    UndoRedoStep *this_step = &((*m_steps)[m_steps->size() - offset]);
    
    if( stepIsUsable( *this_step, false ) )
      redo_step = this_step;
  }//while( m_step_offset > 0 )
  
  
  m_undoMenuDisableUpdate.emit( !undo_step );
  auto undo_tooltip = undo_step ? Wt::WString::fromUTF8(undo_step->m_description) : Wt::WString();
  m_undoMenuToolTipUpdate.emit( undo_tooltip );
  
  m_redoMenuDisableUpdate.emit( !redo_step );
  auto redo_tooltip = redo_step ? Wt::WString::fromUTF8(redo_step->m_description) : Wt::WString();
  m_redoMenuToolTipUpdate.emit( redo_tooltip );
}//void updateMenuItemStates()


void UndoRedoManager::handleSpectrumChange( const SpecUtils::SpectrumType type,
                                           const shared_ptr<SpecMeas> &meas,
                                           const set<int> &sample_nums,
                                           const vector<string> &detector_names )
{
  const int type_index = static_cast<int>( type );
  if( (meas == m_current_specs[type_index]) && (sample_nums == m_current_samples[type_index]) )
    return;
 
  const shared_ptr<SpecMeas> prev_meas = std::move( m_current_specs[type_index] );
  const set<int> prev_samples = std::move( m_current_samples[type_index] );
  const vector<string> prev_dets = std::move( m_current_detectors[type_index] );
  const weak_ptr<SpecMeas> prev_weak = prev_meas;
  
  
  m_current_specs[type_index] = meas;
  m_current_samples[type_index] = sample_nums;
  m_current_detectors[type_index] = detector_names;
  
  const weak_ptr<SpecMeas> current_weak = meas;
  
  const bool was_valid = !!prev_meas;
  const bool is_valid = !!meas;
  
  
  if( type == SpecUtils::SpectrumType::Foreground )
  {
    // TODO: go through and cleanup files we are holding undo/redo for
    
    
    // We dont want to set the old peaks to the new spectrum, so we'll update it
    //  to the current spectrums peaks... not ideal, but something.
    if( m_PeakModelChange_counter > 0 )
    {
      UndoRedoManager::PeakModelChange::setToCurrentPeaks();
    }

    // Any undo/redo steps collected so far during this event loop belong to the spectrum context we
    //  are about to leave - insert them into the current m_steps before we park/replace it (this is
    //  an intentional flush while m_event_loop_depth may be > 0; it only touches m_steps/offset/menu).
    if( !m_collected_steps.empty() )
      flushCollectedSteps();

    if( m_steps && !m_steps->empty() )
    {
      const spec_key_t key{ prev_weak, prev_samples };
      m_prev.push_front( {key,m_steps} );
    }//if( !m_steps.empty() )
    
    m_step_offset = 0;
    m_steps.reset();
    
    if( meas && sample_nums.size() )
    {
      const spec_key_t key{ current_weak, sample_nums };
      
      for( auto iter = begin(m_prev); iter != end(m_prev); ++iter )
      {
        const auto &prev_key = std::get<0>(*iter);
        if( spec_key_equal(key, prev_key) )
        {
          m_steps = std::get<1>( *iter );
          m_prev.erase( iter );
          break;
        }//if( we found a previous instance of this file/sample )
      }//for( loop over prev spec-file/sample-nums to see if we have undo/redo history )
      
      if( !m_steps )
        m_steps = make_shared<deque<UndoRedoStep>>();
    }//if( meas && sample_nums.size() )
    
    // TODO: we could insert an undo/redo step here to change back to the previous spectrum
  }else
  {
    auto undo = [prev_weak,prev_samples,prev_dets,type,was_valid](){
      InterSpec *viewer = InterSpec::instance();
      const shared_ptr<SpecMeas> prev_meas = prev_weak.lock();
      
      if( !viewer || (was_valid && !prev_meas) )
      {
        Wt::log("error") << "Previous back/second meas no longer in memory for undo.";
        return;
      }
      
      Wt::WFlags<InterSpec::SetSpectrumOptions> options;
      options |= InterSpec::SetSpectrumOptions::CheckToPreservePreviousEnergyCal;
      options |= InterSpec::SetSpectrumOptions::CheckForRiidResults;
      options |= InterSpec::SetSpectrumOptions::SkipParseWarnings;
      
      viewer->setSpectrum( prev_meas, prev_samples, type, options );
    };//undo lamda
    
    auto redo = [current_weak,sample_nums,detector_names,type,is_valid](){
      InterSpec *viewer = InterSpec::instance();
      const shared_ptr<SpecMeas> current = current_weak.lock();
      
      if( !viewer || (is_valid && !current) )
      {
        Wt::log("error") << "Previous back/second meas no longer in memory for redo.";
        return;
      }
      
      Wt::WFlags<InterSpec::SetSpectrumOptions> options;
      options |= InterSpec::SetSpectrumOptions::CheckToPreservePreviousEnergyCal;
      options |= InterSpec::SetSpectrumOptions::CheckForRiidResults;
      options |= InterSpec::SetSpectrumOptions::SkipParseWarnings;
      
      viewer->setSpectrum( current, sample_nums, type, options );
    };//redo lamda
    
    const string spec_type = (type == SpecUtils::SpectrumType::Background)
                              ? "background" : "secondary";
    
    addUndoRedoStep( undo, redo, "Change " + spec_type + " spectrum"  );
  }//if( type != SpecUtils::SpectrumType::Foreground )
  
  updateMenuItemStates();
}//void handleSpectrumChange( SpecUtils::SpectrumType type )


void UndoRedoManager::scheduleLimitTotalSteps( const std::chrono::milliseconds delay )
{
  // "Clear Session..." may replace the viewer, and with it this manager, before this gets run.
  const WidgetUtils::WidgetHandle viewer_handle( m_interspec );
  
  Wt::WServer::instance()->schedule( delay, wApp->sessionId(), [viewer_handle](){
    InterSpec * const viewer = viewer_handle.resolve_as<InterSpec>();
    UndoRedoManager * const manager = viewer ? viewer->undoRedoManager() : nullptr;
    if( manager )
      manager->limitTotalStepsInMemory();
  } );
}//void scheduleLimitTotalSteps( const std::chrono::milliseconds delay )


void UndoRedoManager::limitTotalStepsInMemory()
{
  // We shouldnt be in undo or redo state, but just in case, well check,
  //  and if so, try again later.
  assert( m_state == State::Neither );
  if( m_state != State::Neither )
  {
    scheduleLimitTotalSteps( std::chrono::milliseconds(1000) );
    return;
  }
    
  const int max_steps = ns_max_steps;
  
  if( max_steps == 0 )
    return;
  
  if( max_steps < 0 )
  {
    if( m_steps || !m_prev.empty() )
    {
      m_steps = nullptr;
      m_prev.clear();
      m_step_offset = 0;
      m_num_steps_in_mem = 0;
      m_undoMenuDisableUpdate.emit(true);
      m_redoMenuDisableUpdate.emit(true);
      m_undoMenuToolTipUpdate.emit(Wt::WString());
      m_redoMenuToolTipUpdate.emit(Wt::WString());
      wApp->triggerUpdate();
    }//if( m_steps || !m_prev.empty() )
    
    return;
  }//if( max_steps < 0 )
  
  const size_t umax_steps = static_cast<size_t>( max_steps );
  
  m_num_steps_in_mem = 0;
  if( m_steps )
  {
    if( m_steps->size() > umax_steps )
    {
      // The most recent undo/redo steps are in the back of m_steps (e.g., we always
      //  do m_steps->push_back(...) )
      m_steps->erase( std::begin(*m_steps), std::end(*m_steps) - umax_steps );
      assert( m_steps->size() == umax_steps );
    }
    
    assert( m_steps->size() <= umax_steps );
    m_num_steps_in_mem = std::min(m_steps->size(), umax_steps);
  }//if( m_steps )
  
  assert( m_num_steps_in_mem <= umax_steps );
  
  for( auto iter = begin(m_prev); iter != end(m_prev); ++iter )
  {
    const auto &deque_ptr = std::get<1>( *iter );
    assert( deque_ptr );
    if( !deque_ptr )
      continue;
    
    if( (deque_ptr->size() + m_num_steps_in_mem) <= umax_steps )
    {
      // We can keep all items for this spec-file/sample-num
      m_num_steps_in_mem += deque_ptr->size();
      
      assert( m_num_steps_in_mem <= umax_steps );
    }else
    {
      // We have to limit the number of items for this spec-file/sample-num, and then
      //  remove all subsequent spec-file/sample-nums
      const size_t num_in_deque = deque_ptr->size();
      assert( m_num_steps_in_mem <= umax_steps );
      const size_t num_keep = umax_steps - m_num_steps_in_mem;
      
      if( num_keep == 0 )
      {
        m_prev.erase( iter, end(m_prev) );
      }else
      {
        assert( num_keep <= num_in_deque );
        const size_t num_erase = num_in_deque - num_keep;
        assert( num_erase <= num_in_deque );
        deque_ptr->erase( std::begin(*deque_ptr), std::begin(*deque_ptr) + num_erase );
        
        m_num_steps_in_mem += deque_ptr->size();
        assert( m_num_steps_in_mem == umax_steps );
        
        // Now erase all less-recent spec-file/sample-nums
        m_prev.erase( iter + 1, end(m_prev) );
      }//if( num_keep == 0 ) / else
      
      // We've deleted all the rest of m_prev, so we are done in this loop
      break;
    }//if( we can keep all these items ) / else
  }//for( auto iter = begin(m_prev); iter != end(m_prev); ++iter )
  
  
  m_step_offset = std::min(m_step_offset, (m_steps ? m_steps->size() : 0) );
}//void limitTotalStepsInMemory();
