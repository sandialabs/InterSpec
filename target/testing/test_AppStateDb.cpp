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

#if defined(_WIN32)
  #define WIN32_LEAN_AND_MEAN
  #include <winsock2.h>
  #include <windows.h>
#endif

#include "InterSpec_config.h"

#include <map>
#include <set>
#include <ctime>
#include <memory>
#include <string>
#include <vector>
#include <fstream>
#include <thread>
#include <chrono>
#include <sstream>
#include <filesystem>
#include <functional>

#define BOOST_TEST_MODULE TestAppStateDb
#include <boost/test/included/unit_test.hpp>

#include <nlohmann/json.hpp>

#include "rapidxml/rapidxml.hpp"

#include <Wt/WTree.h>
#include <Wt/WComboBox.h>
#include <Wt/WLocale.h>
#include <Wt/WLineEdit.h>
#include <Wt/WTextArea.h>
#include <Wt/WTreeNode.h>
#include <Wt/WPushButton.h>
#include <Wt/WSelectionBox.h>
#include <Wt/WTabWidget.h>
#include <Wt/WApplication.h>
#include <Wt/Dbo/Dbo.h>
#include <Wt/Dbo/QueryModel.h>
#include <Wt/Test/WTestEnvironment.h>

#include "SpecUtils/SpecFile.h"
#include "SpecUtils/DateTime.h"
#include "SpecUtils/Filesystem.h"
#include "SpecUtils/StringAlgo.h"

#include "InterSpec/PeakDef.h"
#include "InterSpec/SpecMeas.h"
#include "InterSpec/PeakModel.h"
#include "InterSpec/AuxWindow.h"
#include "InterSpec/InterSpec.h"
#include "InterSpec/InterSpecApp.h"
#include "InterSpec/InterSpecUser.h"
#include "InterSpec/DataBaseUtils.h"
#include "InterSpec/UserPreferences.h"
#include "InterSpec/SpecMeasManager.h"
#include "InterSpec/ZipArchive.h"
#include "InterSpec/DbFileBrowser.h"
#include "InterSpec/UserLibrary.h"
#include "InterSpec/SpectraFileModel.h"
#include "InterSpec/UserStatePackage.h"
#include "InterSpec/PhysicalUnits.h"
#include "InterSpec/SimpleDialog.h"
#include "InterSpec/ReferenceLineInfo.h"
#include "InterSpec/UserLibraryPackage.h"
#include "InterSpec/RowStretchTreeView.h"
#include "InterSpec/IsotopeSearchByEnergy.h"
#include "InterSpec/ShieldingSourceDisplay.h"
#include "InterSpec/ReferencePhotopeakDisplay.h"

using namespace std;

/** Tests of saving and restoring the application state to/from the database (the "Store",
 "Store As...", and "Tag..." menu items, auto-saved work, and end-of-session states).

 The central invariants (checked after every test, see `check_invariants`) are that every state
 exclusively owns the spectrum file rows it references, that no state-owned rows are orphaned, and
 that only explicitly storing a state ever changes that states rows.
 */

#if( USE_DB_TO_STORE_SPECTRA )
namespace
{
void set_test_data_dir()
{
  static bool s_have_set = false;
  if( s_have_set )
    return;
  s_have_set = true;

  const int argc = boost::unit_test::framework::master_test_suite().argc;
  char ** const argv = boost::unit_test::framework::master_test_suite().argv;

  string datadir;
  for( int i = 1; i < argc; ++i )
  {
    const string arg = argv[i];
    if( SpecUtils::istarts_with( arg, "--datadir=" ) )
      datadir = arg.substr( 10 );
  }

  SpecUtils::ireplace_all( datadir, "%20", " " );

  if( datadir.empty() )
  {
    for( const char * const d : { "data", "../data", "../../data", "../../../data" } )
    {
      if( SpecUtils::is_file( SpecUtils::append_path(d, "sandia.decay.xml") ) )
      {
        datadir = d;
        break;
      }
    }
  }//if( datadir.empty() )

  const string decay_file = SpecUtils::append_path( datadir, "sandia.decay.xml" );
  BOOST_REQUIRE_MESSAGE( SpecUtils::is_file(decay_file), "sandia.decay.xml not at '" << decay_file << "'" );
  BOOST_REQUIRE_NO_THROW( InterSpec::setStaticDataDirectory( datadir ) );
}//set_test_data_dir()


/** What the database holds for a `UserState`, read independently of the apps database session. */
struct StateRow
{
  long long int id = -1;
  int type = -1;
  long long int parent = -1;
  long long int user = -1;
  int fg = -1, bg = -1, sec = -1;
  string fgSamples, bgSamples, secSamples;
  int bgSubMode = -1;
};//struct StateRow


/** What the database holds for a `UserFileInDb` (and its data). */
struct FileRow
{
  long long int id = -1;
  bool partOfState = false;
  bool hasSnapshotParent = false;
  long long int otherOf = -1;  //The state this is an other (not displayed) file of, or -1
  string uuid;
  string filename;
  vector<unsigned char> data;
};//struct FileRow


struct DbSnapshot
{
  map<long long int,StateRow> states;
  map<long long int,FileRow> files;

  /** The (non-`kEndOfSessionTemp`) top-level user-saved states. */
  vector<StateRow> topLevelUserStates() const
  {
    vector<StateRow> answer;
    for( const auto &id_state : states )
    {
      if( (id_state.second.type == UserState::kUserSaved) && (id_state.second.parent < 0) )
        answer.push_back( id_state.second );
    }
    return answer;
  }

  vector<StateRow> children( const long long int parent, const int type ) const
  {
    vector<StateRow> answer;
    for( const auto &id_state : states )
    {
      if( (id_state.second.parent == parent) && (id_state.second.type == type) )
        answer.push_back( id_state.second );
    }
    return answer;
  }

  /** The other (not displayed) files of a state, by id. */
  vector<FileRow> otherFiles( const long long int state ) const
  {
    vector<FileRow> answer;
    for( const auto &id_file : files )
    {
      if( id_file.second.otherOf == state )
        answer.push_back( id_file.second );
    }
    return answer;
  }

  /** The uuids of the other files of a state. */
  set<string> otherFileUuids( const long long int state ) const
  {
    set<string> answer;
    for( const FileRow &f : otherFiles( state ) )
      answer.insert( f.uuid );
    return answer;
  }

  size_t numStandaloneFilesWithUuid( const string &uuid ) const
  {
    size_t n = 0;
    for( const auto &id_file : files )
      n += (!id_file.second.partOfState && (id_file.second.uuid == uuid));
    return n;
  }
};//struct DbSnapshot


/** Reads the database through its own session, so nothing cached by the app is seen.
 Must not be called while the app holds a transaction (there is a single in-memory connection).
 */
DbSnapshot snapshot()
{
  DbSnapshot answer;

  DataBaseUtils::DbSession probe;
  DataBaseUtils::DbTransaction transaction( probe );
  Wt::Dbo::Session &session = *probe.session();

  Wt::Dbo::collection<Wt::Dbo::ptr<UserState>> states = session.find<UserState>();
  for( const Wt::Dbo::ptr<UserState> &st : states )
  {
    StateRow row;
    row.id = st.id();
    row.type = static_cast<int>( st->stateType );
    row.parent = st->snapshotTagParent ? st->snapshotTagParent.id() : -1;
    row.user = st->user ? st->user.id() : -1;
    row.fg = st->foregroundId;
    row.bg = st->backgroundId;
    row.sec = st->secondForegroundId;
    row.fgSamples = st->foregroundSampleNumsCsvIds;
    row.bgSamples = st->backgroundSampleNumsCsvIds;
    row.secSamples = st->secondForegroundSampleNumsCsvIds;
    row.bgSubMode = static_cast<int>( st->backgroundSubMode );
    answer.states[row.id] = row;
  }//for( loop over states )

  Wt::Dbo::collection<Wt::Dbo::ptr<UserFileInDb>> files = session.find<UserFileInDb>();
  for( const Wt::Dbo::ptr<UserFileInDb> &f : files )
  {
    FileRow row;
    row.id = f.id();
    row.partOfState = f->isPartOfSaveState;
    row.hasSnapshotParent = !!f->snapshotParent;
    row.otherOf = f->otherFileOfState ? f->otherFileOfState.id() : -1;
    row.uuid = f->uuid;
    row.filename = f->filename;
    answer.files[row.id] = row;
  }//for( loop over files )

  // The spectrum data is read with its own query (rather than through each files collection)
  Wt::Dbo::collection<Wt::Dbo::ptr<UserFileInDbData>> datas = session.find<UserFileInDbData>();
  for( const Wt::Dbo::ptr<UserFileInDbData> &d : datas )
  {
    const long long int fileid = d->fileInfo.id();
    const auto pos = answer.files.find( fileid );
    BOOST_CHECK_MESSAGE( pos != end(answer.files), "Spectrum data for missing file " << fileid );
    if( pos != end(answer.files) )
      pos->second.data.assign( begin(d->fileData), end(d->fileData) );
  }//for( loop over file data )

  transaction.commit();

  return answer;
}//DbSnapshot snapshot()


/** A files database data (N42), without the time it was written (its `n42DocDateTime`). */
string without_write_time( const vector<unsigned char> &data )
{
  string answer( begin(data), end(data) );
  const size_t pos = answer.find( " n42DocDateTime=\"" );
  const size_t end_pos = (pos == string::npos) ? pos : answer.find( '"', pos + 17 );
  if( end_pos != string::npos )
    answer.erase( pos, end_pos + 1 - pos );
  return answer;
}//without_write_time(...)


/** Checks the database invariants the state saving/loading code must maintain. */
void check_invariants( const DbSnapshot &snap, const bool allowMultipleAutoSaved = false )
{
  map<long long int,set<long long int>> statesUsingFile;

  for( const auto &id_state : snap.states )
  {
    const StateRow &st = id_state.second;

    for( const int fileid : { st.fg, st.bg, st.sec } )
    {
      if( fileid < 0 )
        continue;

      statesUsingFile[fileid].insert( st.id );

      const auto pos = snap.files.find( fileid );
      BOOST_CHECK_MESSAGE( pos != end(snap.files),
                           "State " << st.id << " references missing file " << fileid );
      if( pos == end(snap.files) )
        continue;

      BOOST_CHECK_MESSAGE( !pos->second.data.empty(), "State " << st.id << " file " << fileid << " has no data" );
      BOOST_CHECK_MESSAGE( pos->second.partOfState,
                           "State " << st.id << " file " << fileid << " not marked as part of a state" );
    }//for( loop over file ids )

    // Every child states top-level ancestor is a user-saved state
    if( st.parent >= 0 )
    {
      long long int top = st.parent;
      while( snap.states.count(top) && (snap.states.at(top).parent >= 0) )
        top = snap.states.at(top).parent;
      BOOST_CHECK_MESSAGE( snap.states.count(top) && (snap.states.at(top).type == UserState::kUserSaved),
                           "State " << st.id << " top-level ancestor " << top << " is not a user-saved state" );
    }//if( st.parent >= 0 )

    if( !allowMultipleAutoSaved && (st.type == UserState::kUserSaved) && (st.parent < 0) )
    {
      const size_t nauto = snap.children( st.id, UserState::kUserStateAutoSavedWork ).size();
      BOOST_CHECK_MESSAGE( nauto <= 1, "State " << st.id << " has " << nauto << " auto-saved states" );
    }
  }//for( loop over states )

  // The other (not displayed) files of each state
  for( const auto &id_file : snap.files )
  {
    const FileRow &f = id_file.second;
    if( f.otherOf < 0 )
      continue;

    BOOST_CHECK_MESSAGE( snap.states.count( f.otherOf ), "File " << f.id << " is an other file of missing state " << f.otherOf );
    BOOST_CHECK_MESSAGE( !statesUsingFile.count( f.id ),
                         "File " << f.id << " is an other file of state " << f.otherOf << ", and also displayed by a state" );
    BOOST_CHECK_MESSAGE( !f.data.empty(), "Other file " << f.id << " has no data" );
    BOOST_CHECK_MESSAGE( f.partOfState, "Other file " << f.id << " not marked as part of a state" );
    statesUsingFile[f.id].insert( f.otherOf );
  }//for( loop over files )

  for( const auto &file_states : statesUsingFile )
  {
    BOOST_CHECK_MESSAGE( file_states.second.size() == 1,
                         "File " << file_states.first << " is shared by " << file_states.second.size() << " states" );
  }

  for( const auto &id_file : snap.files )
  {
    if( id_file.second.partOfState )
    {
      BOOST_CHECK_MESSAGE( statesUsingFile.count( id_file.first ),
                           "File " << id_file.first << " is part of a state, but no state references it" );
    }
  }//for( loop over files )
}//void check_invariants(...)


/** Checks the states, and the file rows they own, are identical in two snapshots. */
void check_same_states( const DbSnapshot &before, const DbSnapshot &after )
{
  BOOST_CHECK_EQUAL( before.states.size(), after.states.size() );
  for( const auto &id_state : before.states )
  {
    const auto pos = after.states.find( id_state.first );
    BOOST_CHECK_MESSAGE( pos != end(after.states), "State " << id_state.first << " removed" );
    if( pos == end(after.states) )
      continue;
    
    const StateRow &a = id_state.second, &b = pos->second;
    BOOST_CHECK_MESSAGE( (a.type == b.type) && (a.parent == b.parent) && (a.fg == b.fg) && (a.bg == b.bg)
                         && (a.sec == b.sec) && (a.fgSamples == b.fgSamples) && (a.bgSamples == b.bgSamples)
                         && (a.secSamples == b.secSamples) && (a.bgSubMode == b.bgSubMode),
                         "State " << a.id << " was changed" );
  }//for( loop over states )
  
  for( const auto &id_file : before.files )
  {
    if( !id_file.second.partOfState )
      continue;
    const auto pos = after.files.find( id_file.first );
    BOOST_CHECK_MESSAGE( (pos != end(after.files)) && (pos->second.data == id_file.second.data),
                         "State file " << id_file.first << " was removed or changed" );
  }//for( loop over files )
}//void check_same_states(...)


/** A minimal InterSpec session, with helpers to drive the state saving. */
class StateFixture
{
public:
  std::unique_ptr<Wt::Test::WTestEnvironment> m_env;
  InterSpecApp *m_app = nullptr;
  std::unique_ptr<Wt::WApplication::UpdateLock> m_lock;
  InterSpec *m_interspec = nullptr;
  SpecMeasManager *m_manager = nullptr;

  StateFixture()
  {
    set_test_data_dir();

    string app_root = SpecUtils::append_path( InterSpec::staticDataDirectory(), ".." );
    app_root = SpecUtils::lexically_normalize_path( app_root );

    m_env.reset( new Wt::Test::WTestEnvironment( "", "", Wt::EntryPointType::Application ) );
    m_env->setAppRoot( app_root );
    m_app = new InterSpecApp( *m_env );
    m_lock.reset( new Wt::WApplication::UpdateLock(m_app) );
    m_interspec = m_app->viewer();
    BOOST_REQUIRE( m_interspec );
    m_manager = m_interspec->fileManager();
    BOOST_REQUIRE( m_manager && m_manager->model() );

    UserPreferences::setPreferenceValue<bool>( "AutoSaveSpectraToDb", true, m_interspec );
  }

  ~StateFixture()
  {
    // `m_app` is owned by the environment
    m_lock.reset();
    m_env.reset();

    // The in-memory database is shared by all the tests, so clean up our states and files (otherwise
    //  the next tests session would pick up our end-of-session state, and counts would be off).
    try
    {
      DataBaseUtils::DbSession cleanup;
      DataBaseUtils::DbTransaction transaction( cleanup );
      cleanup.session()->execute( "DELETE FROM UserState" );
      cleanup.session()->execute( "DELETE FROM UserFileInDb" );
      transaction.commit();
    }catch( std::exception &e )
    {
      BOOST_ERROR( "Failed to clean up database: " << e.what() );
    }
  }//~StateFixture()

  /** A file of three foreground records (sample numbers 1, 2, 3), each a copy of a reference spectrum. */
  static shared_ptr<SpecMeas> make_file( const string &filename )
  {
    const string spec = SpecUtils::append_path( InterSpec::staticDataDirectory(),
                    "reference_spectra/Common_Field_Nuclides/Detective X/Br82_Unshielded.txt" );
    BOOST_REQUIRE_MESSAGE( SpecUtils::is_file(spec), "test spectrum not at '" << spec << "'" );

    SpecMeas src;
    BOOST_REQUIRE( src.load_file( spec, SpecUtils::ParserType::Auto, spec ) );
    BOOST_REQUIRE( src.num_measurements() > 0 );
    const shared_ptr<const SpecUtils::Measurement> base = src.measurement_at_index( 0 );
    BOOST_REQUIRE( base );

    auto meas = make_shared<SpecMeas>();
    for( int sample = 1; sample <= 3; ++sample )
    {
      auto m = make_shared<SpecUtils::Measurement>( *base );
      m->set_sample_number( sample );
      m->set_source_type( SpecUtils::SourceType::Foreground );
      meas->add_measurement( m, false );
    }

    meas->cleanup_after_load( SpecUtils::SpecFile::CleanupAfterLoadFlags::StandardCleanup
                             | SpecUtils::SpecFile::CleanupAfterLoadFlags::DontChangeOrReorderSamples );
    meas->set_filename( filename );
    meas->set_uuid( filename + "-uuid" );
    BOOST_REQUIRE( (meas->sample_numbers() == set<int>{1, 2, 3}) );

    return meas;
  }//make_file(...)

  /** A file too large to be stored in the database (its serialization exceeds
   `UserFileInDb::sm_maxFileSizeBytes`), with the same energy binning as `make_file`.
   */
  static shared_ptr<SpecMeas> make_large_file( const string &filename )
  {
    const shared_ptr<SpecMeas> small = make_file( filename );
    const shared_ptr<const SpecUtils::Measurement> base = small->measurement_at_index( 0 );
    BOOST_REQUIRE( base && (base->num_gamma_channels() > 16) );
    
    const size_t nchannel = base->num_gamma_channels();
    const auto counts = make_shared<const vector<float>>( nchannel, 12345.678f );
    const size_t nsample = 1 + (2 * UserFileInDb::sm_maxFileSizeBytes) / (8 * nchannel);
    
    auto meas = make_shared<SpecMeas>();
    for( size_t sample = 1; sample <= nsample; ++sample )
    {
      auto m = make_shared<SpecUtils::Measurement>( *base );
      m->set_sample_number( static_cast<int>(sample) );
      m->set_gamma_counts( counts, base->live_time(), base->real_time() );
      meas->add_measurement( m, false );
    }
    
    meas->cleanup_after_load( SpecUtils::SpecFile::CleanupAfterLoadFlags::StandardCleanup
                             | SpecUtils::SpecFile::CleanupAfterLoadFlags::DontChangeOrReorderSamples );
    meas->set_filename( filename );
    meas->set_uuid( filename + "-uuid" );
    
    return meas;
  }//make_large_file(...)

  /** Uses the apps database session (which flushes any changes it has pending), like the app does all the time. */
  void touchAppSession()
  {
    std::shared_ptr<DataBaseUtils::DbSession> sql = m_interspec->sql();
    DataBaseUtils::DbTransaction transaction( *sql );
    const size_t nstates = sql->session()->find<UserState>().resultList().size();
    BOOST_TEST_MESSAGE( "App session sees " << nstates << " states" );
    transaction.commit();
  }

  /** Runs a statement from another database session, as another window of the user, or another program, would. */
  static void executeInOtherSession( const string &sql )
  {
    DataBaseUtils::DbSession other;
    DataBaseUtils::DbTransaction transaction( other );
    other.session()->execute( sql );
    transaction.commit();
  }

  /** Adds a file to the file manager, and displays it as `type`. */
  shared_ptr<SpecMeas> show( const string &filename, const set<int> &samples,
                             const SpecUtils::SpectrumType type = SpecUtils::SpectrumType::Foreground )
  {
    const shared_ptr<SpecMeas> meas = make_file( filename );
    m_manager->addFile( meas->filename(), meas );
    m_interspec->setSpectrum( meas, samples, type, {} );
    BOOST_REQUIRE( m_interspec->measurment( type ) == meas );
    return meas;
  }//show(...)

  shared_ptr<SpecMeas> foreground() const
  {
    return m_interspec->measurment( SpecUtils::SpectrumType::Foreground );
  }

  /** Displays a new file as the foreground, adds `numPeaks` peaks to it, and has it saved to the database
   the way a spectrum the user works on - without storing a state - is; returns the id of its row.
   */
  long long int showAndSaveUnstored( const string &filename, const int numPeaks )
  {
    const shared_ptr<SpecMeas> meas = show( filename, {1} );
    for( int i = 0; i < numPeaks; ++i )
      addPeak( 554.3 + 100.0*i );

    const shared_ptr<SpectraFileHeader> header = m_manager->model()->fileHeader( meas );
    BOOST_REQUIRE( header );
    header->saveToDatabase( meas );
    BOOST_REQUIRE( header->dbEntry() );
    return header->dbEntry().id();
  }//showAndSaveUnstored(...)

  /** Adds a peak to the foreground (which marks it as modified). */
  void addPeak( const double energy )
  {
    PeakDef peak( energy, 1.0, 1000.0 );
    peak.continuum()->setRange( energy - 6.0, energy + 6.0 );
    m_interspec->peakModel()->addNewPeak( peak );
  }

  size_t npeaks() const
  {
    return m_interspec->peakModel()->npeaks();
  }

  long long int link() const
  {
    return m_interspec->currentAppStateDbId();
  }

  /** Like the "Store As..." menu item; returns the new states id. */
  long long int storeAs( const string &name )
  {
    m_interspec->finishStoreStateInDb( name, "", Wt::Dbo::ptr<UserState>() );
    const long long int id = link();
    BOOST_REQUIRE_MESSAGE( id >= 0, "Store As '" << name << "' did not connect to a state" );
    return id;
  }

  /** Like the "Store As..." menu item, also saving the given other (not displayed) files; returns the new
   states id.
   */
  long long int storeAs( const string &name, const vector<shared_ptr<SpectraFileHeader>> &otherFiles )
  {
    m_interspec->finishStoreStateInDb( name, "", Wt::Dbo::ptr<UserState>(), otherFiles );
    const long long int id = link();
    BOOST_REQUIRE_MESSAGE( id >= 0, "Store As '" << name << "' did not connect to a state" );
    return id;
  }

  /** Adds a file to the file manager, without displaying it; returns its header. */
  shared_ptr<SpectraFileHeader> open( const string &filename )
  {
    const shared_ptr<SpecMeas> meas = make_file( filename );
    const shared_ptr<SpectraFileHeader> header = m_manager->addFile( meas->filename(), meas );
    BOOST_REQUIRE( header );
    return header;
  }

  /** The header, in the file manager, of the open file with the given uuid; null if none. */
  shared_ptr<SpectraFileHeader> headerWithUuid( const string &uuid )
  {
    SpectraFileModel * const model = m_manager->model();
    for( int row = 0; row < model->rowCount(); ++row )
    {
      const shared_ptr<SpectraFileHeader> header = model->fileHeader( row );
      if( header && (header->m_uuid == uuid) )
        return header;
    }
    return nullptr;
  }

  /** The uuids of the open files that are not displayed. */
  set<string> nonDisplayedUuids()
  {
    set<string> answer;
    for( const shared_ptr<SpectraFileHeader> &header : m_interspec->nonDisplayedFiles() )
      answer.insert( header->m_uuid );
    return answer;
  }

  /** Like the "Tag..." menu item. */
  void tag( const string &name )
  {
    const long long int parent = link();
    BOOST_REQUIRE( parent >= 0 );
    m_interspec->finishStoreStateInDb( name, "", stateById( parent ) );
    BOOST_CHECK_EQUAL( link(), parent ); // We stay connected to the parent
  }

  /** The state, from the apps database session. */
  Wt::Dbo::ptr<UserState> stateById( const long long int id )
  {
    std::shared_ptr<DataBaseUtils::DbSession> sql = m_interspec->sql();
    DataBaseUtils::DbTransaction transaction( *sql );
    Wt::Dbo::ptr<UserState> state = sql->session()->find<UserState>().where( "id = ?" ).bind( id ).resultValue();
    transaction.commit();
    BOOST_REQUIRE_MESSAGE( state, "No state with id " << id );
    return state;
  }

  void load( const long long int id )
  {
    BOOST_REQUIRE_NO_THROW( m_interspec->loadStateFromDb( stateById( id ) ) );
  }

  /** Lets the session run what worker threads post to it, until `done` (or the time is up); returns if done. */
  bool run_posted( const std::function<bool()> &done, const int max_wait_ms )
  {
    for( int waited = 0; waited < max_wait_ms; waited += 50 )
    {
      m_lock.reset();
      m_env->endRequest();
      std::this_thread::sleep_for( std::chrono::milliseconds(50) );
      m_env->startRequest();
      m_lock.reset( new Wt::WApplication::UpdateLock( m_app ) );
      if( done() )
        return true;
    }
    return false;
  }//run_posted(...)

  /** Displays the file as foreground the same way the "Spectrum Files" tab does
   (see `CompactFileManager::handleFileChangeRequest`).
   */
  void displayViaFileManager( const shared_ptr<SpectraFileHeader> &header )
  {
    BOOST_REQUIRE( header );
    const Wt::WModelIndex index = m_manager->model()->index( header );
    BOOST_REQUIRE( index.isValid() );
    const shared_ptr<SpecMeas> meas = header->parseFile();
    m_manager->displayFile( index.row(), meas, SpecUtils::SpectrumType::Foreground, false, true,
                            SpecMeasManager::VariantChecksToDo::None );
  }
};//class StateFixture
}//namespace


// A state with summed foreground and background samples should restore those samples (the sample
//  numbers are stored as comma-separated values, which used to be parsed as just the first number).
BOOST_FIXTURE_TEST_CASE( SummedSamplesRoundTrip, StateFixture )
{
  show( "fore.n42", {1, 2} );
  show( "back.n42", {1, 2}, SpecUtils::SpectrumType::Background );
  show( "second.n42", {2, 3}, SpecUtils::SpectrumType::SecondForeground );
  addPeak( 554.3 );
  addPeak( 776.5 );
  BOOST_REQUIRE_EQUAL( npeaks(), 2 );

  const long long int state = storeAs( "Summed" );
  BOOST_CHECK_EQUAL( snapshot().states.at(state).bgSamples, "1,2" );
  BOOST_CHECK_EQUAL( snapshot().states.at(state).secSamples, "2,3" );

  show( "other.n42", {1} );
  BOOST_CHECK_EQUAL( link(), -1 );

  const DbSnapshot beforeLoad = snapshot();
  load( state );
  check_same_states( beforeLoad, snapshot() ); // Loading a state doesnt change the database
  BOOST_CHECK( (m_interspec->displayedSamples( SpecUtils::SpectrumType::Foreground ) == set<int>{1, 2}) );
  BOOST_CHECK( (m_interspec->displayedSamples( SpecUtils::SpectrumType::Background ) == set<int>{1, 2}) );
  BOOST_CHECK( (m_interspec->displayedSamples( SpecUtils::SpectrumType::SecondForeground ) == set<int>{2, 3}) );
  BOOST_CHECK_EQUAL( npeaks(), 2 );
  BOOST_CHECK_EQUAL( link(), state );

  check_invariants( snapshot() );
}//SummedSamplesRoundTrip


// Foreground and background from the same file, with different samples.
BOOST_FIXTURE_TEST_CASE( SameFileForeAndBackRoundTrip, StateFixture )
{
  const shared_ptr<SpecMeas> meas = show( "fore_and_back.n42", {1, 2} );
  m_interspec->setSpectrum( meas, {3}, SpecUtils::SpectrumType::Background, {} );

  const long long int state = storeAs( "SameFile" );
  const DbSnapshot snap = snapshot();
  BOOST_CHECK_EQUAL( snap.states.at(state).fg, snap.states.at(state).bg );

  show( "other.n42", {1} );
  load( state );
  BOOST_CHECK( (m_interspec->displayedSamples( SpecUtils::SpectrumType::Foreground ) == set<int>{1, 2}) );
  BOOST_CHECK( (m_interspec->displayedSamples( SpecUtils::SpectrumType::Background ) == set<int>{3}) );
  BOOST_CHECK( m_interspec->measurment( SpecUtils::SpectrumType::Background ) == foreground() );

  check_invariants( snapshot() );
}//SameFileForeAndBackRoundTrip


// Changing which samples are displayed must not disconnect from the state; "Store" then updates
//  the same database entry, recording the newly displayed samples.
BOOST_FIXTURE_TEST_CASE( ChangeSamplesThenStoreUpdatesSameEntry, StateFixture )
{
  show( "multi.n42", {1} );
  const long long int state = storeAs( "Multi" );
  const int fgRow = snapshot().states.at(state).fg;

  m_interspec->changeDisplayedSampleNums( {2}, SpecUtils::SpectrumType::Foreground );
  BOOST_CHECK_EQUAL( link(), state );

  m_interspec->stateSave();

  const DbSnapshot snap = snapshot();
  BOOST_CHECK_EQUAL( snap.topLevelUserStates().size(), 1 );
  BOOST_CHECK_EQUAL( snap.states.at(state).fg, fgRow );
  BOOST_CHECK_EQUAL( snap.states.at(state).fgSamples, "2" );
  check_invariants( snap );

  show( "other.n42", {1} );
  load( state );
  BOOST_CHECK( (m_interspec->displayedSamples( SpecUtils::SpectrumType::Foreground ) == set<int>{2}) );
}//ChangeSamplesThenStoreUpdatesSameEntry


// "Store As..." then "Store" (after changing samples back) must update the new state, and leave
//  the original state, and its rows, alone.
BOOST_FIXTURE_TEST_CASE( StoreAsThenStore, StateFixture )
{
  show( "multi.n42", {1} );
  const long long int stateA = storeAs( "A" );
  const StateRow beforeA = snapshot().states.at(stateA);
  const vector<unsigned char> beforeAData = snapshot().files.at(beforeA.fg).data;

  m_interspec->changeDisplayedSampleNums( {2}, SpecUtils::SpectrumType::Foreground );
  const long long int stateB = storeAs( "B" );
  BOOST_CHECK( stateB != stateA );
  BOOST_CHECK_EQUAL( link(), stateB );

  m_interspec->changeDisplayedSampleNums( {1}, SpecUtils::SpectrumType::Foreground );
  addPeak( 554.3 );
  m_interspec->stateSave();

  const DbSnapshot snap = snapshot();
  const StateRow &a = snap.states.at(stateA);
  const StateRow &b = snap.states.at(stateB);
  BOOST_CHECK_EQUAL( b.fgSamples, "1" );
  BOOST_CHECK_EQUAL( a.fgSamples, beforeA.fgSamples );
  BOOST_CHECK_EQUAL( a.fg, beforeA.fg );
  BOOST_CHECK( a.fg != b.fg );
  BOOST_CHECK( snap.files.at(a.fg).data == beforeAData );
  check_invariants( snap );
}//StoreAsThenStore


// Loading a tag must not change its parent, and storing afterwards updates the parent, not the tag.
BOOST_FIXTURE_TEST_CASE( TagIsImmutable, StateFixture )
{
  show( "fore.n42", {1} );
  const long long int state = storeAs( "Parent" );
  BOOST_REQUIRE_EQUAL( snapshot().states.at(state).bg, -1 );

  show( "back.n42", {1}, SpecUtils::SpectrumType::Background );
  addPeak( 554.3 );
  tag( "Tag" );

  DbSnapshot snap = snapshot();
  const vector<StateRow> tags = snap.children( state, UserState::kUserSaved );
  BOOST_REQUIRE_EQUAL( tags.size(), 1 );
  const StateRow tagRow = tags.front();
  BOOST_REQUIRE( tagRow.bg >= 0 );
  const vector<unsigned char> tagFgData = snap.files.at(tagRow.fg).data;
  const vector<unsigned char> tagBgData = snap.files.at(tagRow.bg).data;
  BOOST_CHECK_EQUAL( snap.states.at(state).bg, -1 ); // The parent wasnt changed by tagging
  check_invariants( snap );

  show( "other.n42", {1} );
  load( tagRow.id );
  BOOST_CHECK_EQUAL( link(), state );
  BOOST_CHECK_EQUAL( npeaks(), 1 );
  BOOST_CHECK_EQUAL( snapshot().states.at(state).bg, -1 ); // Loading doesnt change the parent

  addPeak( 776.5 );
  m_interspec->stateSave();

  snap = snapshot();
  const StateRow &parent = snap.states.at(state);
  const StateRow &tagAfter = snap.states.at(tagRow.id);
  BOOST_CHECK( parent.bg >= 0 );
  BOOST_CHECK( parent.bg != tagAfter.bg );
  BOOST_CHECK( parent.fg != tagAfter.fg );
  BOOST_CHECK_EQUAL( tagAfter.fg, tagRow.fg );
  BOOST_CHECK_EQUAL( tagAfter.bg, tagRow.bg );
  BOOST_CHECK( snap.files.at(tagAfter.fg).data == tagFgData );
  BOOST_CHECK( snap.files.at(tagAfter.bg).data == tagBgData );
  check_invariants( snap );
}//TagIsImmutable


// Auto-saving work when the foreground changes: when connected, a single auto-saved state is kept,
//  and the stored state is untouched; when not connected (but the files came from a state), a
//  standalone spectrum entry is written, and the state is again untouched.
BOOST_FIXTURE_TEST_CASE( AutoSaveOnForegroundChange, StateFixture )
{
  show( "fore.n42", {1} );
  const long long int state = storeAs( "Stored" );
  const DbSnapshot stored = snapshot();
  const vector<unsigned char> storedData = stored.files.at( stored.states.at(state).fg ).data;

  addPeak( 554.3 );
  m_interspec->saveStateAtForegroundChange( false );

  DbSnapshot snap = snapshot();
  vector<StateRow> autoSaved = snap.children( state, UserState::kUserStateAutoSavedWork );
  BOOST_REQUIRE_EQUAL( autoSaved.size(), 1 );
  const long long int firstAutoSaved = autoSaved.front().id;
  BOOST_CHECK( autoSaved.front().fg != snap.states.at(state).fg );
  BOOST_CHECK( snap.files.at( snap.states.at(state).fg ).data == storedData );
  check_invariants( snap );

  addPeak( 776.5 );
  m_interspec->saveStateAtForegroundChange( false );

  snap = snapshot();
  autoSaved = snap.children( state, UserState::kUserStateAutoSavedWork );
  BOOST_REQUIRE_EQUAL( autoSaved.size(), 1 );
  BOOST_CHECK( autoSaved.front().id != firstAutoSaved );
  BOOST_CHECK( snap.files.at( snap.states.at(state).fg ).data == storedData );
  check_invariants( snap );

  // Now load the state (so the file headers refer to its rows), and disconnect from it.
  show( "other.n42", {1} );
  load( state );
  m_interspec->resetCurrentAppStateDbId();
  const string uuid = foreground()->uuid();
  const size_t nstandalone = snapshot().numStandaloneFilesWithUuid( uuid );

  addPeak( 554.3 );
  m_interspec->saveStateAtForegroundChange( false );

  snap = snapshot();
  BOOST_CHECK( snap.files.at( snap.states.at(state).fg ).data == storedData );
  BOOST_CHECK_EQUAL( snap.numStandaloneFilesWithUuid( uuid ), nstandalone + 1 );
  check_invariants( snap );
}//AutoSaveOnForegroundChange


// Changing only the peaks of the background or secondary file is work to save too
BOOST_FIXTURE_TEST_CASE( AutoSaveOtherTypesPeaks, StateFixture )
{
  using SpecUtils::SpectrumType;
  const shared_ptr<PeakModel> pmodel = m_interspec->peakModel();
  for( const SpectrumType type : { SpectrumType::Background, SpectrumType::SecondForeground } )
  {
    BOOST_TEST_CONTEXT( ((type == SpectrumType::Background) ? "Background" : "Secondary") )
    {
      show( "fore.n42", {1} );
      const shared_ptr<SpecMeas> other = show( "other.n42", {1}, type );
      const long long int state = storeAs( "Stored" );
      BOOST_REQUIRE( !foreground()->modified() && !other->modified() );

      PeakDef peak( 554.3, 1.0, 1000.0 );
      peak.continuum()->setRange( 548.3, 560.3 );
      pmodel->setPeaks( { make_shared<const PeakDef>( peak ) }, type );
      BOOST_CHECK_EQUAL( other->peaks( set<int>{1} )->size(), 1 );
      BOOST_CHECK_MESSAGE( other->modified(), "The file is not marked as modified after its peaks were set" );

      m_interspec->saveStateAtForegroundChange( false );
      const DbSnapshot snap = snapshot();
      BOOST_CHECK_EQUAL( snap.children( state, UserState::kUserStateAutoSavedWork ).size(), 1 );
      check_invariants( snap );

      // The file being marked as modified, as it also is by a change of its energy calibration, has to be enough for saving
      const long long int next_state = storeAs( "Stored again" );
      BOOST_REQUIRE( !foreground()->modified() && !other->modified() );
      other->setModified();
      m_interspec->saveStateAtForegroundChange( false );
      BOOST_CHECK_MESSAGE( snapshot().children( next_state, UserState::kUserStateAutoSavedWork ).size() == 1,
                           "Not saved, although the file is marked as modified" );
      m_interspec->resetCurrentAppStateDbId();

      // What a double-click does when no peak is near
      other->reset_modified();
      m_interspec->addPeak( PeakDef( 776.5, 1.0, 1000.0 ), false, type );
      BOOST_CHECK_EQUAL( other->peaks( set<int>{1} )->size(), 2 );
      BOOST_CHECK_MESSAGE( other->modified(), "The file is not marked as modified after a peak was added" );
      m_interspec->setSpectrum( nullptr, {}, type, {} );
    }//BOOST_TEST_CONTEXT
  }//for( const SpectrumType type : ... )
}//AutoSaveOtherTypesPeaks


// The generic spectrum saving (used when files are removed from memory, etc.) must never write
//  to, or delete, a database entry that belongs to a state.
BOOST_FIXTURE_TEST_CASE( HeaderSaveNeverAltersState, StateFixture )
{
  show( "fore.n42", {1} );
  const long long int state = storeAs( "Stored" );
  show( "other.n42", {1} );
  load( state );

  const shared_ptr<SpecMeas> fg = foreground();
  const shared_ptr<SpectraFileHeader> header = m_manager->model()->fileHeader( fg );
  BOOST_REQUIRE( header );

  DbSnapshot snap = snapshot();
  const int stateRow = snap.states.at(state).fg;
  const vector<unsigned char> storedData = snap.files.at(stateRow).data;
  BOOST_REQUIRE( header->dbEntry() );
  BOOST_CHECK_EQUAL( header->dbEntry().id(), stateRow );

  // No changes since loading: nothing to write
  const size_t nfiles = snap.files.size();
  header->saveToDatabase( fg );
  BOOST_CHECK_EQUAL( snapshot().files.size(), nfiles );

  addPeak( 554.3 );
  header->saveToDatabase( fg );

  snap = snapshot();
  BOOST_CHECK( snap.files.at(stateRow).data == storedData );
  BOOST_CHECK_EQUAL( snap.files.size(), nfiles + 1 );
  BOOST_REQUIRE( header->dbEntry() );
  const long long int standalone = header->dbEntry().id();
  BOOST_CHECK( standalone != stateRow );
  BOOST_CHECK( !snap.files.at(standalone).partOfState );

  // A subsequent save updates the same standalone entry
  addPeak( 776.5 );
  header->saveToDatabase( fg );
  snap = snapshot();
  BOOST_CHECK_EQUAL( snap.files.size(), nfiles + 1 );
  BOOST_CHECK_EQUAL( header->dbEntry().id(), standalone );
  BOOST_CHECK( snap.files.at(stateRow).data == storedData );

  // Re-pointing a header that refers to a state row must not delete that row
  load( state );
  const shared_ptr<SpectraFileHeader> header2 = m_manager->model()->fileHeader( foreground() );
  BOOST_REQUIRE( header2 && header2->dbEntry() );
  BOOST_REQUIRE_EQUAL( header2->dbEntry().id(), stateRow );
  {
    std::shared_ptr<DataBaseUtils::DbSession> sql = m_interspec->sql();
    Wt::Dbo::ptr<UserFileInDb> other;
    {
      DataBaseUtils::DbTransaction transaction( *sql );
      other = sql->session()->find<UserFileInDb>().where( "id = ?" ).bind( standalone ).resultValue();
      transaction.commit();
    }
    BOOST_REQUIRE( other );
    header2->setDbEntry( other );
  }
  snap = snapshot();
  BOOST_CHECK( snap.files.count(stateRow) );
  check_invariants( snap );
}//HeaderSaveNeverAltersState


// After an explicit "Store", there is no unsaved work, so changing foreground shouldnt create an
//  auto-saved state; but changing samples is a change worth auto-saving.
BOOST_FIXTURE_TEST_CASE( StoreThenForegroundChangeMakesNoAutoSave, StateFixture )
{
  show( "fore.n42", {1} );
  const long long int state = storeAs( "Stored" );
  addPeak( 554.3 );
  BOOST_CHECK( foreground()->modified() );
  m_interspec->stateSave();
  BOOST_CHECK( !foreground()->modified() );

  m_interspec->saveStateAtForegroundChange( false );
  BOOST_CHECK( snapshot().children( state, UserState::kUserStateAutoSavedWork ).empty() );

  m_interspec->changeDisplayedSampleNums( {2}, SpecUtils::SpectrumType::Foreground );
  m_interspec->saveStateAtForegroundChange( false );
  BOOST_CHECK_EQUAL( snapshot().children( state, UserState::kUserStateAutoSavedWork ).size(), 1 );

  check_invariants( snapshot() );
}//StoreThenForegroundChangeMakesNoAutoSave


// Loading the auto-saved work of the connected state, while there are further unsaved changes,
//  must not delete the state being loaded.
BOOST_FIXTURE_TEST_CASE( LoadAutoSavedWorkWhileModified, StateFixture )
{
  show( "fore.n42", {1} );
  addPeak( 554.3 );
  const long long int state = storeAs( "Stored" );
  addPeak( 776.5 );
  m_interspec->saveStateAtForegroundChange( false );

  const vector<StateRow> autoSaved = snapshot().children( state, UserState::kUserStateAutoSavedWork );
  BOOST_REQUIRE_EQUAL( autoSaved.size(), 1 );

  addPeak( 619.1 );
  BOOST_REQUIRE_EQUAL( npeaks(), 3 );
  load( autoSaved.front().id );
  BOOST_CHECK_EQUAL( npeaks(), 2 );
  BOOST_CHECK_EQUAL( link(), state );

  // The just-discarded work (3 peaks) was itself auto-saved, alongside the one we loaded
  const DbSnapshot snap = snapshot();
  BOOST_CHECK_EQUAL( snap.children( state, UserState::kUserStateAutoSavedWork ).size(), 2 );
  check_invariants( snap, true );
}//LoadAutoSavedWorkWhileModified


// End-of-session states: without a connected state, loading it leaves us unconnected; with one,
//  it is a child of that state, and loading it re-connects to the state.
BOOST_FIXTURE_TEST_CASE( EndOfSessionStates, StateFixture )
{
  show( "unconnected.n42", {1} );
  addPeak( 554.3 );
  m_interspec->saveStateForEndOfSession();

  DbSnapshot snap = snapshot();
  vector<StateRow> eos = snap.children( -1, UserState::kEndOfSessionTemp );
  BOOST_REQUIRE_EQUAL( eos.size(), 1 );
  check_invariants( snap );

  show( "other.n42", {1} );
  load( eos.front().id );
  BOOST_CHECK_EQUAL( link(), -1 );
  BOOST_CHECK_EQUAL( npeaks(), 1 );

  show( "fore.n42", {1} );
  const long long int state = storeAs( "Stored" );
  const vector<unsigned char> storedData = snapshot().files.at( snapshot().states.at(state).fg ).data;
  addPeak( 554.3 );
  addPeak( 776.5 );
  m_interspec->saveStateForEndOfSession();

  snap = snapshot();
  BOOST_CHECK( snap.children( -1, UserState::kEndOfSessionTemp ).empty() ); // previous one removed
  eos = snap.children( state, UserState::kEndOfSessionTemp );
  BOOST_REQUIRE_EQUAL( eos.size(), 1 );
  check_invariants( snap );

  show( "other.n42", {1} );
  load( eos.front().id );
  BOOST_CHECK_EQUAL( link(), state );
  BOOST_CHECK_EQUAL( npeaks(), 2 );
  BOOST_CHECK( snapshot().files.at( snapshot().states.at(state).fg ).data == storedData );

  m_interspec->saveStateForEndOfSession();
  snap = snapshot();
  BOOST_CHECK_EQUAL( snap.children( state, UserState::kEndOfSessionTemp ).size(), 1 );
  check_invariants( snap );
}//EndOfSessionStates


// With the tool tabs hidden, the reference lines are shown for as long as their window is open.
BOOST_FIXTURE_TEST_CASE( ReferenceLinesWithHiddenToolTabs, StateFixture )
{
  show( "fore.n42", {1} );
  m_interspec->setToolTabsVisible( false );
  const long long int noLines = storeAs( "No lines" );

  m_interspec->showGammaLinesWindow();
  BOOST_REQUIRE( m_interspec->referenceLinesWidget() );
  m_interspec->referenceLinesWidget()->setNuclideAndAge( "Cs137", "" );
  m_interspec->referenceLinesWidget()->persistCurentLines();
  m_interspec->referenceLinesWidget()->setNuclideAndAge( "Co60", "" );
  m_interspec->saveStateForEndOfSession();
  const vector<StateRow> eos = snapshot().children( noLines, UserState::kEndOfSessionTemp );
  BOOST_REQUIRE_EQUAL( eos.size(), 1 );
  const long long int state = storeAs( "With lines" );

  for( const long long int id : { eos.front().id, state } )
  {
    m_interspec->closeGammaLinesWindow();
    BOOST_REQUIRE( !m_interspec->referenceLinesWidget() );

    load( id );
    BOOST_CHECK( !m_interspec->toolTabsVisible() );
    ReferencePhotopeakDisplay * const lines = m_interspec->referenceLinesWidget();
    BOOST_REQUIRE( lines );
    BOOST_CHECK_EQUAL( lines->currentlyShowingNuclide().m_input.m_input_txt, "Co60" );
    BOOST_REQUIRE_EQUAL( lines->persistedNuclides().size(), 1 );
    BOOST_CHECK_EQUAL( lines->persistedNuclides().front().m_input.m_input_txt, "Cs137" );
  }

  // No window is opened for a state without lines
  m_interspec->closeGammaLinesWindow();
  load( noLines );
  BOOST_CHECK( !m_interspec->referenceLinesWidget() );
}//ReferenceLinesWithHiddenToolTabs


namespace
{
/** To get at the protected parts of the Nuclide Search tool. */
struct NuclideSearch : public IsotopeSearchByEnergy
{
  static double minHalfLife( IsotopeSearchByEnergy *tool ){ return tool->*(&NuclideSearch::m_minHl); }
  static double minBranchRatio( IsotopeSearchByEnergy *tool ){ return tool->*(&NuclideSearch::m_minRelativeBr); }
  static string halfLifeText( IsotopeSearchByEnergy *tool ){ return (tool->*(&NuclideSearch::m_minHalfLife))->text().toUTF8(); }
  static int category( IsotopeSearchByEnergy *tool ){ return (tool->*(&NuclideSearch::m_search_category_select))->currentIndex(); }
  static RowStretchTreeView *results( IsotopeSearchByEnergy *tool ){ return tool->*(&NuclideSearch::m_results); }
  /** What the first time the tool is rendered does. */
  static void initCategories( IsotopeSearchByEnergy *tool ){ (tool->*(&NuclideSearch::initFilterTypes))(); }
};//struct NuclideSearch


/** To show the Nuclide Search, or another, tool tab. */
struct ToolTabs : public InterSpec
{
  static void showNuclideSearch( InterSpec *viewer )
  {
    (viewer->*(&ToolTabs::m_toolsTabs))->setCurrentWidget( viewer->*(&ToolTabs::m_nuclideSearchContainer) );
  }
  static void showPeaks( InterSpec *viewer ){ (viewer->*(&ToolTabs::m_toolsTabs))->setCurrentIndex( 0 ); }
  static bool nuclideSearchShowing( InterSpec *viewer )
  {
    return ((viewer->*(&ToolTabs::m_toolsTabs))->currentWidget() == viewer->*(&ToolTabs::m_nuclideSearchContainer));
  }
};//struct ToolTabs


string nuclide_search_xml( const string &min_br, const string &min_hl, const int category, const vector<double> &energies )
{
  string xml = "<IsotopeSearchByEnergy version=\"0\"><MinBranchRatio>" + min_br + "</MinBranchRatio><MinHalfLife>"
               + min_hl + "</MinHalfLife><NextSearchEnergy>0</NextSearchEnergy><CategoryIndex>"
               + std::to_string(category) + "</CategoryIndex><SearchEnergies>";
  for( const double energy : energies )
    xml += "<SearchEnergy><Energy>" + std::to_string(energy) + "</Energy><Window>5</Window></SearchEnergy>";
  return xml + "</SearchEnergies></IsotopeSearchByEnergy>";
}//nuclide_search_xml(...)
}//namespace


// The category and limits of the Nuclide Search tool are restored when InterSpec is started again.
BOOST_FIXTURE_TEST_CASE( NuclideSearchAfterRestart, StateFixture )
{
  show( "fore.n42", {1} );
  UserPreferences::setPreferenceValue<bool>( "LoadPrevStateOnStart", true, m_interspec );

  const int medical = 5;
  BOOST_REQUIRE_EQUAL( m_interspec->nuclideSearch()->search_categories().at( medical ).key(),
                       IsotopeSearchByEnergy::sm_medical_category_key );
  string xml = nuclide_search_xml( "0.1", "10 d", medical, { 661.66 } );
  m_interspec->nuclideSearch()->deSerialize( xml, false );
  m_interspec->saveStateForEndOfSession();

  // Start again
  const string app_root = SpecUtils::lexically_normalize_path( SpecUtils::append_path( InterSpec::staticDataDirectory(), ".." ) );
  m_lock.reset();
  m_env.reset();
  m_env.reset( new Wt::Test::WTestEnvironment( "", "", Wt::EntryPointType::Application ) );
  m_env->setAppRoot( app_root );
  m_app = new InterSpecApp( *m_env );
  m_lock.reset( new Wt::WApplication::UpdateLock( m_app ) );
  m_interspec = m_app->viewer();
  BOOST_REQUIRE( m_interspec && foreground() );
  IsotopeSearchByEnergy * const search = m_interspec->nuclideSearch();
  BOOST_REQUIRE( search );
  NuclideSearch::initCategories( search );

  BOOST_REQUIRE_EQUAL( search->searches().size(), 1 );
  BOOST_CHECK_CLOSE( search->searches()[0]->energy(), 661.66, 1.0E-4 );
  BOOST_CHECK_EQUAL( NuclideSearch::category( search ), medical );
  BOOST_CHECK_EQUAL( NuclideSearch::halfLifeText( search ), "10 d" );
  BOOST_CHECK_CLOSE( NuclideSearch::minHalfLife( search ), 10.0*PhysicalUnits::day, 1.0E-4 );
  BOOST_CHECK_CLOSE( NuclideSearch::minBranchRatio( search ), 0.1, 1.0E-4 );

  // The results come once the tool is shown
  const shared_ptr<Wt::WAbstractItemModel> results = NuclideSearch::results( search )->model();
  BOOST_CHECK_EQUAL( results->rowCount(), 0 );
  ToolTabs::showNuclideSearch( m_interspec );
  BOOST_CHECK( run_posted( [&results](){ return (results->rowCount() > 0); }, 60000 ) );
  UserPreferences::setPreferenceValue<bool>( "LoadPrevStateOnStart", false, m_interspec );
}//NuclideSearchAfterRestart


// The Nuclide Search tool searches with the limits of the state loaded, and shows nothing of the previous search.
BOOST_FIXTURE_TEST_CASE( NuclideSearchState, StateFixture )
{
  show( "fore.n42", {1} );
  IsotopeSearchByEnergy * const search = m_interspec->nuclideSearch();
  ReferencePhotopeakDisplay * const lines = m_interspec->referenceLinesWidget();
  BOOST_REQUIRE( search && lines );
  search->search_categories();
  const shared_ptr<Wt::WAbstractItemModel> results = NuclideSearch::results( search )->model();

  const auto search_and_select = [&](){
    string xml = nuclide_search_xml( "0", "6000 s", 0, { 661.66 } );
    search->deSerialize( xml, true );
    BOOST_REQUIRE( run_posted( [&results](){ return (results->rowCount() > 0); }, 60000 ) );
    NuclideSearch::results( search )->setSelectedIndexes( { results->index(0, 0) } );
    BOOST_REQUIRE( lines->currentlyShowingNuclide().m_validity == ReferenceLineInfo::InputValidity::Valid );
  };

  // The limits are the ones displayed; if they are not valid, the defaults of the category are used and displayed
  string xml = nuclide_search_xml( "0.1", "10 d", 0, { 661.66 } );
  search->deSerialize( xml, true );
  BOOST_CHECK_CLOSE( NuclideSearch::minHalfLife( search ), 10.0*PhysicalUnits::day, 1.0E-4 );
  BOOST_CHECK_CLOSE( NuclideSearch::minBranchRatio( search ), 0.1, 1.0E-4 );
  xml = nuclide_search_xml( "0", "10 jours", 0, { 661.66 } );
  search->deSerialize( xml, true );
  BOOST_CHECK_CLOSE( NuclideSearch::minHalfLife( search ), 6000.0*PhysicalUnits::second, 1.0E-4 );
  BOOST_CHECK_EQUAL( NuclideSearch::halfLifeText( search ), "100.0 m" );

  // The half-life is saved in English, so a state can be loaded in another language
  m_app->setLocale( Wt::WLocale( "fr" ) );
  xml = nuclide_search_xml( "0", "10 jours", 0, { 661.66 } );
  search->deSerialize( xml, true );
  BOOST_CHECK_CLOSE( NuclideSearch::minHalfLife( search ), 10.0*PhysicalUnits::day, 1.0E-4 );
  string saved_xml;
  search->serialize( saved_xml );
  m_app->setLocale( Wt::WLocale( "en" ) );
  search->deSerialize( saved_xml, true );
  BOOST_CHECK_CLOSE( NuclideSearch::minHalfLife( search ), 10.0*PhysicalUnits::day, 1.0E-4 );

  // Load states without an energy, and with another energy, while the tool is, and isnt, showing
  for( const bool showing : { true, false } )
  {
    search_and_select();
    xml = nuclide_search_xml( "0", "6000 s", 0, {} );
    search->deSerialize( xml, showing );
    BOOST_REQUIRE_EQUAL( search->searches().size(), 1 );
    BOOST_CHECK_EQUAL( search->searches()[0]->energy(), 0.0 );
    BOOST_CHECK_EQUAL( search->searches()[0]->window(), 10.0 );
    BOOST_CHECK( !run_posted( [&results](){ return (results->rowCount() > 0); }, 1000 ) );
    // Any reference lines are restored before the search is
    BOOST_CHECK( lines->currentlyShowingNuclide().m_validity == ReferenceLineInfo::InputValidity::Valid );
  }//for( const bool showing : { true, false } )

  // A search with two energies, whose results arrive only after a state was loaded
  search_and_select();
  xml = nuclide_search_xml( "0", "6000 s", 0, { 1173.23, 1332.49 } );
  search->deSerialize( xml, true );
  xml = nuclide_search_xml( "0", "6000 s", 0, { 59.54 } );
  search->deSerialize( xml, false );
  BOOST_CHECK( !run_posted( [&results](){ return (results->rowCount() > 0); }, 3000 ) );
  BOOST_REQUIRE_EQUAL( search->searches().size(), 1 );
  BOOST_CHECK_CLOSE( search->searches()[0]->energy(), 59.54, 1.0E-4 );
}//NuclideSearchState


// A state holds what was searched for, but not the results, so these are searched for again once the tool shows.
BOOST_FIXTURE_TEST_CASE( NuclideSearchResultsAfterLoad, StateFixture )
{
  show( "fore.n42", {1} );
  IsotopeSearchByEnergy * const search = m_interspec->nuclideSearch();
  ReferencePhotopeakDisplay * const lines = m_interspec->referenceLinesWidget();
  BOOST_REQUIRE( search && lines );
  search->search_categories();
  const shared_ptr<Wt::WAbstractItemModel> results = NuclideSearch::results( search )->model();
  const auto have_results = [&results](){ return (results->rowCount() > 0); };
  const auto lines_txt = [lines]() -> string {
    const ReferenceLineInfo &info = lines->currentlyShowingNuclide();
    return (info.m_validity == ReferenceLineInfo::InputValidity::Valid) ? info.m_input.m_input_txt : string();
  };

  // Search, and select a result
  ToolTabs::showNuclideSearch( m_interspec );
  BOOST_REQUIRE( ToolTabs::nuclideSearchShowing( m_interspec ) );
  search->searches().at( 0 )->setWindow( 5.0 );
  search->setNextSearchEnergy( 661.66 );
  BOOST_REQUIRE( run_posted( have_results, 60000 ) );
  const int nresults = results->rowCount();
  NuclideSearch::results( search )->setSelectedIndexes( { results->index(0, 0) } );
  const string selected = lines_txt();
  BOOST_REQUIRE( !selected.empty() );

  const long long int showing = storeAs( "Search showing" );
  ToolTabs::showPeaks( m_interspec );
  BOOST_REQUIRE( !ToolTabs::nuclideSearchShowing( m_interspec ) );
  const long long int notShowing = storeAs( "Search not showing" );

  // Load each, over its own results, and over the ones of another search
  for( const long long int id : { notShowing, showing } )
  {
    for( const bool other_search : { false, true } )
    {
      if( other_search )
      {
        ToolTabs::showNuclideSearch( m_interspec );
        search->setNextSearchEnergy( 1332.49 );
        BOOST_REQUIRE( run_posted( [&](){ return have_results() && (results->rowCount() != nresults); }, 60000 ) );
        BOOST_CHECK_EQUAL( lines_txt(), "" ); //they were of the previous search
      }

      load( id );
      BOOST_CHECK_EQUAL( ToolTabs::nuclideSearchShowing( m_interspec ), (id == showing) );
      ToolTabs::showNuclideSearch( m_interspec );
      BOOST_REQUIRE_EQUAL( search->searches().size(), 1 );
      BOOST_CHECK_CLOSE( search->searches()[0]->energy(), 661.66, 1.0E-4 );
      BOOST_CHECK( run_posted( have_results, 60000 ) );
      BOOST_CHECK_EQUAL( results->rowCount(), nresults );
      BOOST_CHECK_EQUAL( lines_txt(), selected );
    }//for( const bool other_search : { false, true } )
  }//for( const long long int id : { notShowing, showing } )

  // States saved on a phone dont say which tab was showing, so the one showing now stays
  Wt::Dbo::ptr<UserState> state = stateById( notShowing );
  {
    DataBaseUtils::DbTransaction transaction( *m_interspec->sql() );
    state.modify()->currentTab = UserState::kNoTabs;
    transaction.commit();
  }
  load( notShowing );
  BOOST_CHECK( ToolTabs::nuclideSearchShowing( m_interspec ) );
  BOOST_CHECK( run_posted( have_results, 60000 ) );
  BOOST_CHECK_EQUAL( lines_txt(), selected );
}//NuclideSearchResultsAfterLoad


// If the connected state is deleted (e.g., from another window), saving work must still work, and
//  "Store As..." can create a new state.
BOOST_FIXTURE_TEST_CASE( DeletedConnectedState, StateFixture )
{
  show( "fore.n42", {1} );
  const long long int state = storeAs( "Stored" );
  tag( "Tag" );
  show( "other.n42", {1} );
  load( state );

  {
    std::shared_ptr<DataBaseUtils::DbSession> sql = m_interspec->sql();
    BOOST_REQUIRE_NO_THROW( UserState::removeFromDatabase( stateById( state ), *sql ) );
  }
  BOOST_CHECK( snapshot().states.empty() );

  const string uuid = foreground()->uuid();
  addPeak( 554.3 );
  BOOST_CHECK_NO_THROW( m_interspec->saveStateAtForegroundChange( false ) );

  DbSnapshot snap = snapshot();
  BOOST_CHECK( snap.states.empty() );
  BOOST_CHECK_EQUAL( snap.numStandaloneFilesWithUuid( uuid ), 1 );

  m_interspec->stateSave(); // Not connected to anything, so should do nothing besides show a dialog
  BOOST_CHECK( snapshot().states.empty() );

  storeAs( "New" );
  snap = snapshot();
  BOOST_CHECK_EQUAL( snap.topLevelUserStates().size(), 1 );
  check_invariants( snap );
}//DeletedConnectedState


// Historical bugs could leave two states sharing a spectrum row; storing one of them must not
//  modify the other.
BOOST_FIXTURE_TEST_CASE( LegacySharedRowIsSplitOnStore, StateFixture )
{
  show( "fore.n42", {1} );
  const long long int state1 = storeAs( "One" );
  m_interspec->changeDisplayedSampleNums( {2}, SpecUtils::SpectrumType::Foreground );
  const long long int state2 = storeAs( "Two" );

  DbSnapshot snap = snapshot();
  const int sharedRow = snap.states.at(state1).fg;
  const int ownRow2 = snap.states.at(state2).fg;
  const vector<unsigned char> data1 = snap.files.at(sharedRow).data;

  {// Simulate the legacy corruption, through the apps session (states use optimistic locking)
    std::shared_ptr<DataBaseUtils::DbSession> sql = m_interspec->sql();
    DataBaseUtils::DbTransaction transaction( *sql );
    Wt::Dbo::ptr<UserState> st2 = sql->session()->find<UserState>().where( "id = ?" ).bind( state2 ).resultValue();
    st2.modify()->foregroundId = sharedRow;
    Wt::Dbo::ptr<UserFileInDb> own = sql->session()->find<UserFileInDb>().where( "id = ?" ).bind( ownRow2 ).resultValue();
    own.remove();
    transaction.commit();
  }

  BOOST_REQUIRE_EQUAL( link(), state2 );
  addPeak( 554.3 );
  m_interspec->stateSave();

  snap = snapshot();
  BOOST_CHECK_EQUAL( snap.states.at(state1).fg, sharedRow );
  BOOST_CHECK( snap.states.at(state2).fg != sharedRow );
  BOOST_CHECK( snap.files.at(sharedRow).data == data1 );
  check_invariants( snap );
}//LegacySharedRowIsSplitOnStore


// Switching the foreground to another file and back reconnects to the state; and the connection
//  survives the file being removed from memory and re-read.
BOOST_FIXTURE_TEST_CASE( SwitchAwayAndBackReconnects, StateFixture )
{
  const shared_ptr<SpecMeas> fore = show( "fore.n42", {1} );
  const long long int state = storeAs( "Stored" );

  show( "other.n42", {1} );
  BOOST_CHECK_EQUAL( link(), -1 );

  m_interspec->setSpectrum( fore, {2}, SpecUtils::SpectrumType::Foreground, {} );
  BOOST_CHECK_EQUAL( link(), state );

  // A file written to disk when removed from memory, then parsed back in, keeps its connection
  const shared_ptr<SpectraFileHeader> header = make_shared<SpectraFileHeader>( false, m_interspec );
  shared_ptr<SpecMeas> meas = make_file( "evicted.n42" );
  header->setFile( meas->filename(), meas );
  meas->setDbStateId( 42 );
  const weak_ptr<SpecMeas> weak = meas;
  meas.reset();
  BOOST_REQUIRE( weak.expired() );
  const shared_ptr<SpecMeas> reread = header->parseFile();
  BOOST_REQUIRE( reread );
  BOOST_CHECK_EQUAL( reread->dbStateId(), 42 );

  // But a copy of a file is a different file, so isnt connected
  SpecMeas copy;
  copy.uniqueCopyContents( *reread );
  BOOST_CHECK_EQUAL( copy.dbStateId(), -1 );
}//SwitchAwayAndBackReconnects


// Open a state from the database, switch the foreground to a different file, then back using the
//  "Spectrum Files" tab: we should be re-connected to the state (with the samples we were last
//  looking at), and "Store" should update it.  Also when the file was removed from memory meanwhile.
BOOST_FIXTURE_TEST_CASE( ReconnectAfterSwitchingViaFileManager, StateFixture )
{
  show( "fore.n42", {1, 2} );
  const long long int state = storeAs( "Stored" );
  show( "temp.n42", {1} );
  load( state ); // the foreground now comes from the database
  BOOST_REQUIRE_EQUAL( link(), state );

  shared_ptr<SpecMeas> fromState = foreground();
  const shared_ptr<SpectraFileHeader> stateHeader = m_manager->model()->fileHeader( fromState );
  BOOST_REQUIRE( stateHeader );

  // Some unsaved work
  m_interspec->changeDisplayedSampleNums( {2}, SpecUtils::SpectrumType::Foreground );
  addPeak( 554.3 );

  // Switch to a different file.  (In the app, `setSpectrum` first auto-saves the outgoing work; the
  //  unit-test build skips that, so we do it here.)
  const shared_ptr<SpecMeas> other = make_file( "other.n42" );
  const shared_ptr<SpectraFileHeader> otherHeader = m_manager->addFile( other->filename(), other );
  m_interspec->saveStateAtForegroundChange( false );
  displayViaFileManager( otherHeader );
  BOOST_REQUIRE( foreground() == other );
  BOOST_CHECK_EQUAL( link(), -1 );
  BOOST_CHECK_EQUAL( snapshot().children( state, UserState::kUserStateAutoSavedWork ).size(), 1 );

  // And back
  displayViaFileManager( stateHeader );
  BOOST_REQUIRE( foreground() == fromState );
  BOOST_CHECK_EQUAL( link(), state );
  BOOST_CHECK( (m_interspec->displayedSamples( SpecUtils::SpectrumType::Foreground ) == set<int>{2}) );
  BOOST_CHECK_EQUAL( npeaks(), 1 );

  m_interspec->stateSave();
  DbSnapshot snap = snapshot();
  BOOST_CHECK_EQUAL( snap.topLevelUserStates().size(), 1 );
  BOOST_CHECK_EQUAL( snap.states.at(state).fgSamples, "2" );
  BOOST_CHECK( snap.children( state, UserState::kUserStateAutoSavedWork ).empty() );
  check_invariants( snap );

  // Now switch away again, and have the file removed from memory (written to a temporary file),
  //  before switching back.
  displayViaFileManager( otherHeader );
  BOOST_REQUIRE( foreground() == other );
  m_manager->removeFromSpectrumInfoCache( fromState, false );
  const weak_ptr<SpecMeas> weakFromState = fromState;
  fromState.reset();
  // The background work displaying it started (e.g., looking up its detector response) may hold it a moment longer.
  for( int i = 0; (i < 5000) && !weakFromState.expired(); ++i )
    std::this_thread::sleep_for( std::chrono::milliseconds( 1 ) );
  BOOST_REQUIRE_MESSAGE( weakFromState.expired(), "File from state is still referenced elsewhere" );

  displayViaFileManager( stateHeader );
  BOOST_CHECK( foreground() && (foreground() != other) );
  BOOST_CHECK_EQUAL( link(), state );
  BOOST_CHECK( (m_interspec->displayedSamples( SpecUtils::SpectrumType::Foreground ) == set<int>{2}) );
  BOOST_CHECK_EQUAL( npeaks(), 1 );
}//ReconnectAfterSwitchingViaFileManager


// A failed save (here, a file too large to store in the database) must not leave anything behind -
//  not even once the apps database session is used again - nor change the stored state.
BOOST_FIXTURE_TEST_CASE( FailedSavesLeaveNothingBehind, StateFixture )
{
  const shared_ptr<SpecMeas> big = make_large_file( "big.n42" );
  m_manager->addFile( big->filename(), big );
  m_interspec->setSpectrum( big, {1}, SpecUtils::SpectrumType::Foreground, {} );
  BOOST_REQUIRE( foreground() == big );

  m_interspec->finishStoreStateInDb( "TooBig", "", Wt::Dbo::ptr<UserState>() );
  BOOST_CHECK_EQUAL( link(), -1 );
  touchAppSession();
  DbSnapshot snap = snapshot();
  BOOST_CHECK( snap.states.empty() );
  check_invariants( snap );

  // Now a stored state, whose auto-saving (and "Store") fails because of a too-large background
  show( "fore.n42", {1} );
  const long long int state = storeAs( "Small" );
  const DbSnapshot stored = snapshot();
  m_interspec->setSpectrum( big, {1}, SpecUtils::SpectrumType::Background, {} );
  BOOST_REQUIRE( m_interspec->measurment( SpecUtils::SpectrumType::Background ) == big );
  addPeak( 554.3 );

  m_interspec->saveStateAtForegroundChange( false );
  touchAppSession();
  snap = snapshot();
  BOOST_CHECK( snap.children( state, UserState::kUserStateAutoSavedWork ).empty() );
  BOOST_CHECK( foreground()->modified() ); // The work is still unsaved
  check_same_states( stored, snap );

  m_interspec->stateSave();
  touchAppSession();
  snap = snapshot();
  check_same_states( stored, snap );
  BOOST_CHECK_EQUAL( link(), state );
  check_invariants( snap );
}//FailedSavesLeaveNothingBehind


// Each time an (unconnected) end-of-session state is resumed and worked on, the files work is saved
//  to a standalone database entry; this should reuse the files entry, not add a new one each session.
BOOST_FIXTURE_TEST_CASE( ResumingEndOfSessionDoesntAccumulateRows, StateFixture )
{
  show( "resumed.n42", {1} );
  const string uuid = foreground()->uuid();

  for( size_t session = 0; session < 3; ++session )
  {
    addPeak( 500.0 + 50.0*session );

    // Like the end of a session: auto-save the work, then save the end-of-session state
    m_interspec->saveStateAtForegroundChange( false );
    m_interspec->saveStateForEndOfSession();

    // Like starting the next session: resume the end-of-session state
    const vector<StateRow> eos = snapshot().children( -1, UserState::kEndOfSessionTemp );
    BOOST_REQUIRE_EQUAL( eos.size(), 1 );
    load( eos.front().id );
    BOOST_CHECK_EQUAL( link(), -1 );
    BOOST_CHECK_EQUAL( npeaks(), session + 1 );
  }//for( size_t session = 0; session < 3; ++session )

  const DbSnapshot snap = snapshot();
  BOOST_CHECK_EQUAL( snap.numStandaloneFilesWithUuid( uuid ), 1 );
  check_invariants( snap );
}//ResumingEndOfSessionDoesntAccumulateRows


// The generic file saving (e.g., when a file is removed from memory) must not hide unsaved work
//  from the connected state, so it still gets auto-saved.
BOOST_FIXTURE_TEST_CASE( GenericSaveKeepsWorkUnsavedForState, StateFixture )
{
  show( "fore.n42", {1} );
  const long long int state = storeAs( "Stored" );
  addPeak( 554.3 );

  const shared_ptr<SpectraFileHeader> header = m_manager->model()->fileHeader( foreground() );
  BOOST_REQUIRE( header );
  header->saveToDatabase( foreground() );
  BOOST_CHECK( foreground()->modified() );

  m_interspec->saveStateAtForegroundChange( false );
  BOOST_CHECK_EQUAL( snapshot().children( state, UserState::kUserStateAutoSavedWork ).size(), 1 );
  check_invariants( snapshot() );
}//GenericSaveKeepsWorkUnsavedForState


// Legacy databases may have rows whose `SnapshotParent` is a files standalone entry; deleting that
//  entry would cascade-delete them, so it must be treated as owned.
BOOST_FIXTURE_TEST_CASE( LegacySnapshotParentRowsAreProtected, StateFixture )
{
  const shared_ptr<SpecMeas> fore = show( "fore.n42", {1} );
  const shared_ptr<SpectraFileHeader> header = m_manager->model()->fileHeader( fore );
  BOOST_REQUIRE( header );
  header->saveToDatabase( fore ); // creates the files standalone entry
  BOOST_REQUIRE( header->dbEntry() );
  const long long int parentId = header->dbEntry().id();

  std::shared_ptr<DataBaseUtils::DbSession> sql = m_interspec->sql();
  long long int childId = -1;
  {
    DataBaseUtils::DbTransaction transaction( *sql );
    std::unique_ptr<UserFileInDb> child = std::make_unique<UserFileInDb>();
    child->user = m_interspec->user();
    child->uuid = "legacy-child";
    child->snapshotParent = header->dbEntry();
    Wt::Dbo::ptr<UserFileInDb> childPtr = sql->session()->add( std::move(child) );
    sql->session()->flush();
    childId = childPtr.id();
    BOOST_CHECK( UserFileInDb::isOwnedByState( header->dbEntry(), *sql->session() ) );
    transaction.commit();
  }

  // Re-pointing the header at a different entry must not delete the parent row
  std::unique_ptr<UserFileInDb> replacement = std::make_unique<UserFileInDb>();
  replacement->user = m_interspec->user();
  header->setDbEntry( Wt::Dbo::ptr<UserFileInDb>( std::move(replacement) ) );

  const DbSnapshot snap = snapshot();
  BOOST_CHECK( snap.files.count( parentId ) );
  BOOST_CHECK( snap.files.count( childId ) );
}//LegacySnapshotParentRowsAreProtected


// After the auto-saved state we loaded from is removed (by storing), the file header that referred to
//  its rows must not hand out the deleted row.
BOOST_FIXTURE_TEST_CASE( DeletedRowsArentHandedOut, StateFixture )
{
  show( "fore.n42", {1} );
  const long long int state = storeAs( "Stored" );
  addPeak( 554.3 );
  m_interspec->saveStateAtForegroundChange( false );
  show( "other.n42", {1} );
  load( state );
  m_interspec->loadNewestAutoSavedWork( state );
  BOOST_REQUIRE_EQUAL( npeaks(), 1 );

  m_interspec->stateSave(); // removes the auto-saved state, and its rows
  BOOST_CHECK( snapshot().children( state, UserState::kUserStateAutoSavedWork ).empty() );

  const Wt::Dbo::ptr<UserFileInDb> fromDb
                 = m_interspec->measurementFromDb( SpecUtils::SpectrumType::Foreground, false );
  BOOST_CHECK( !fromDb || !fromDb.isTransient() );
  check_invariants( snapshot() );
}//DeletedRowsArentHandedOut


// The background-subtract display option is restored.
BOOST_FIXTURE_TEST_CASE( BackgroundSubtractRoundTrip, StateFixture )
{
  show( "fore.n42", {1} );
  show( "back.n42", {1}, SpecUtils::SpectrumType::Background );
  m_interspec->setBackgroundSub( true );
  const long long int state1 = storeAs( "WithSub" );
  BOOST_CHECK_EQUAL( snapshot().states.at(state1).bgSubMode, UserState::kBackgorundSubtract );

  m_interspec->setBackgroundSub( false );
  show( "other.n42", {1} );
  load( state1 );
  const long long int state2 = storeAs( "Resaved" );
  BOOST_CHECK_EQUAL( snapshot().states.at(state2).bgSubMode, UserState::kBackgorundSubtract );

  check_invariants( snapshot() );
}//BackgroundSubtractRoundTrip


// Loading a stored state that has newer auto-saved work: the link in the notification loads the work.
BOOST_FIXTURE_TEST_CASE( LoadNewestAutoSavedWork, StateFixture )
{
  show( "fore.n42", {1} );
  const long long int state = storeAs( "Stored" );
  addPeak( 554.3 );
  m_interspec->saveStateAtForegroundChange( false );
  BOOST_REQUIRE_EQUAL( snapshot().children( state, UserState::kUserStateAutoSavedWork ).size(), 1 );

  show( "other.n42", {1} );
  load( state );
  BOOST_CHECK_EQUAL( npeaks(), 0 );

  m_interspec->loadNewestAutoSavedWork( state );
  BOOST_CHECK_EQUAL( npeaks(), 1 );
  BOOST_CHECK_EQUAL( link(), state );

  check_invariants( snapshot() );
}//LoadNewestAutoSavedWork


// ---------------------------------------------------------------------------------------------
//  Other files: files open, but not displayed, saved with a state (`UserState::otherFiles`)
// ---------------------------------------------------------------------------------------------

// "Store As..." with other files saves them with the state; loading the state brings them back into
//  memory, not displayed, and every file of the state belongs to it.
BOOST_FIXTURE_TEST_CASE( OtherFilesRoundTrip, StateFixture )
{
  show( "fore.n42", {1} );
  show( "back.n42", {1}, SpecUtils::SpectrumType::Background );
  const shared_ptr<SpectraFileHeader> effA = open( "effA.n42" );
  const shared_ptr<SpectraFileHeader> effB = open( "effB.n42" );
  const shared_ptr<SpectraFileHeader> notSaved = open( "not_saved.n42" );
  BOOST_CHECK_EQUAL( m_interspec->nonDisplayedFiles().size(), 3 );

  const long long int state = storeAs( "Efficiency", { effA, effB } );
  DbSnapshot snap = snapshot();
  check_invariants( snap );
  BOOST_CHECK( (snap.otherFileUuids( state ) == set<string>{ "effA.n42-uuid", "effB.n42-uuid" }) );
  BOOST_CHECK_EQUAL( effA->dbStateId(), state );
  BOOST_CHECK_EQUAL( effB->dbStateId(), state );
  BOOST_CHECK_EQUAL( m_interspec->measurment( SpecUtils::SpectrumType::Background )->dbStateId(), state );
  BOOST_CHECK_EQUAL( notSaved->dbStateId(), -1 );

  show( "other.n42", {1} );
  BOOST_CHECK_EQUAL( link(), -1 );

  const DbSnapshot beforeLoad = snapshot();
  load( state );
  check_same_states( beforeLoad, snapshot() ); // Loading a state doesnt change the database
  BOOST_CHECK_EQUAL( link(), state );
  BOOST_CHECK_EQUAL( m_manager->model()->rowCount(), 4 );
  BOOST_CHECK( (nonDisplayedUuids() == set<string>{ "effA.n42-uuid", "effB.n42-uuid" }) );
  for( const shared_ptr<SpectraFileHeader> &header : m_interspec->nonDisplayedFiles() )
    BOOST_CHECK_EQUAL( header->dbStateId(), state );
  BOOST_CHECK_EQUAL( m_interspec->stateMemberFiles( state ).size(), 2 );

  // Order of the other files is kept
  const vector<shared_ptr<SpectraFileHeader>> others = m_interspec->nonDisplayedFiles();
  BOOST_REQUIRE_EQUAL( others.size(), 2 );
  BOOST_CHECK_EQUAL( others[0]->m_uuid, "effA.n42-uuid" );
  BOOST_CHECK_EQUAL( others[1]->m_uuid, "effB.n42-uuid" );

  // Opening one of the other files finds the state it is part of (the "resume your previous work" prompt)
  BOOST_CHECK_EQUAL( SnapshotBrowser::num_saved_states( m_interspec, m_interspec->sql(), others[1] ), 1 );
  BOOST_CHECK_EQUAL( SnapshotBrowser::num_saved_states( m_interspec, m_interspec->sql(), notSaved ), 0 );

  check_invariants( snapshot() );
}//OtherFilesRoundTrip


// "Store" saves the states other files that are open, rewriting their rows in place; one the user closed
//  is no longer part of the state, and a newly opened file isnt added to it.
BOOST_FIXTURE_TEST_CASE( StoreDropsRemovedMember, StateFixture )
{
  show( "fore.n42", {1} );
  const long long int state = storeAs( "Group", { open( "effA.n42" ), open( "effB.n42" ) } );
  show( "other.n42", {1} );
  load( state );

  DbSnapshot snap = snapshot();
  map<string,long long int> rowOfUuid;
  for( const FileRow &f : snap.otherFiles( state ) )
    rowOfUuid[f.uuid] = f.id;
  BOOST_REQUIRE_EQUAL( rowOfUuid.size(), 2 );

  m_manager->removeFile( headerWithUuid( "effB.n42-uuid" ), false );
  open( "new.n42" );
  BOOST_CHECK_EQUAL( link(), state );
  m_interspec->stateSave();

  snap = snapshot();
  check_invariants( snap );
  const vector<FileRow> others = snap.otherFiles( state );
  BOOST_REQUIRE_EQUAL( others.size(), 1 );
  BOOST_CHECK_EQUAL( others[0].uuid, "effA.n42-uuid" );
  BOOST_CHECK_EQUAL( others[0].id, rowOfUuid["effA.n42-uuid"] );    // Rewritten in place
  BOOST_CHECK( !snap.files.count( rowOfUuid["effB.n42-uuid"] ) );   // The closed files row is gone
  BOOST_CHECK_EQUAL( headerWithUuid( "new.n42-uuid" )->dbStateId(), -1 );
}//StoreDropsRemovedMember


// Making one of the states other files the foreground keeps us connected; "Store" then saves it as the
//  foreground, and the previous foreground as an other file - each file keeping its own row.
BOOST_FIXTURE_TEST_CASE( MemberAsForegroundStaysConnected, StateFixture )
{
  show( "fore.n42", {1} );
  const long long int state = storeAs( "Group", { open( "effA.n42" ) } );
  show( "other.n42", {1} );
  load( state );

  DbSnapshot snap = snapshot();
  const int foreRow = snap.states.at(state).fg;
  BOOST_REQUIRE_EQUAL( snap.otherFiles( state ).size(), 1 );
  const long long int effRow = snap.otherFiles( state ).front().id;

  const shared_ptr<SpectraFileHeader> effHeader = headerWithUuid( "effA.n42-uuid" );
  BOOST_REQUIRE( effHeader );
  m_interspec->saveStateAtForegroundChange( false );
  displayViaFileManager( effHeader );
  BOOST_CHECK_EQUAL( foreground()->uuid(), "effA.n42-uuid" );
  BOOST_CHECK_EQUAL( link(), state );
  BOOST_CHECK( (nonDisplayedUuids() == set<string>{ "fore.n42-uuid" }) );

  addPeak( 554.3 );
  m_interspec->stateSave();

  snap = snapshot();
  check_invariants( snap );
  BOOST_CHECK_EQUAL( snap.states.at(state).fg, effRow );
  BOOST_CHECK_EQUAL( snap.files.at( effRow ).uuid, "effA.n42-uuid" );
  BOOST_REQUIRE_EQUAL( snap.otherFiles( state ).size(), 1 );
  BOOST_CHECK_EQUAL( snap.otherFiles( state ).front().id, foreRow );
  BOOST_CHECK_EQUAL( snap.files.at( foreRow ).uuid, "fore.n42-uuid" );
  BOOST_CHECK( snap.children( state, UserState::kUserStateAutoSavedWork ).empty() );

  show( "temp.n42", {1} );
  load( state );
  BOOST_CHECK_EQUAL( foreground()->uuid(), "effA.n42-uuid" );
  BOOST_CHECK_EQUAL( npeaks(), 1 );
  BOOST_CHECK( (nonDisplayedUuids() == set<string>{ "fore.n42-uuid" }) );
}//MemberAsForegroundStaysConnected


// "Store As..." with only some of the connected states other files: the files not saved no longer belong
//  to the old state (so they cant re-connect to it, and shrink it on "Store").
BOOST_FIXTURE_TEST_CASE( StoreAsSubsetDisconnectsUnselected, StateFixture )
{
  show( "fore.n42", {1} );
  const long long int stateX = storeAs( "X", { open( "D.n42" ), open( "E.n42" ) } );
  const DbSnapshot storedX = snapshot();

  const long long int stateY = storeAs( "Y", { headerWithUuid( "D.n42-uuid" ) } );
  BOOST_CHECK( stateY != stateX );
  BOOST_CHECK_EQUAL( link(), stateY );
  BOOST_CHECK_EQUAL( headerWithUuid( "D.n42-uuid" )->dbStateId(), stateY );
  BOOST_CHECK_EQUAL( headerWithUuid( "E.n42-uuid" )->dbStateId(), -1 );
  BOOST_CHECK( (m_interspec->stateMemberFiles( stateY ).size() == 1) );

  DbSnapshot snap = snapshot();
  check_invariants( snap );
  BOOST_CHECK( (snap.otherFileUuids( stateX ) == set<string>{ "D.n42-uuid", "E.n42-uuid" }) );
  BOOST_CHECK( (snap.otherFileUuids( stateY ) == set<string>{ "D.n42-uuid" }) );

  // Now from an unconnected foreground, saving D with a new state takes it from Y; so Y's remaining file
  //  (fore.n42, not displayed now) no longer belongs to Y either.
  show( "C.n42", {1} );
  BOOST_CHECK_EQUAL( link(), -1 );
  const long long int stateZ = storeAs( "Z", { headerWithUuid( "D.n42-uuid" ) } );
  BOOST_CHECK_EQUAL( headerWithUuid( "D.n42-uuid" )->dbStateId(), stateZ );
  BOOST_CHECK_EQUAL( headerWithUuid( "fore.n42-uuid" )->dbStateId(), -1 );

  snap = snapshot();
  check_invariants( snap );
  BOOST_CHECK( (snap.otherFileUuids( stateY ) == set<string>{ "D.n42-uuid" }) ); // Y is untouched

  // And X is untouched by all of this
  BOOST_CHECK_EQUAL( snap.states.at(stateX).fg, storedX.states.at(stateX).fg );
  BOOST_CHECK_EQUAL( snap.otherFiles( stateX ).size(), storedX.otherFiles( stateX ).size() );
  for( const FileRow &f : storedX.otherFiles( stateX ) )
    BOOST_CHECK( snap.files.count( f.id ) && (snap.files.at( f.id ).data == f.data) && (snap.files.at( f.id ).otherOf == stateX) );
}//StoreAsSubsetDisconnectsUnselected


// A tag, and auto-saved work, get their own copies of the states other files; explicitly storing removes
//  the auto-saved work, including its other files.
BOOST_FIXTURE_TEST_CASE( TagAndAutoSavedWorkCopyMembers, StateFixture )
{
  show( "fore.n42", {1} );
  const long long int state = storeAs( "Group", { open( "effA.n42" ), open( "effB.n42" ) } );

  tag( "Tag" );
  DbSnapshot snap = snapshot();
  check_invariants( snap );
  const vector<StateRow> tags = snap.children( state, UserState::kUserSaved );
  BOOST_REQUIRE_EQUAL( tags.size(), 1 );
  BOOST_CHECK( (snap.otherFileUuids( tags[0].id ) == set<string>{ "effA.n42-uuid", "effB.n42-uuid" }) );
  for( const FileRow &f : snap.otherFiles( tags[0].id ) )
  {
    for( const FileRow &g : snap.otherFiles( state ) )
    {
      BOOST_CHECK( f.id != g.id );
      if( f.uuid == g.uuid )  //The same file, written at a different time
        BOOST_CHECK( without_write_time( f.data ) == without_write_time( g.data ) );
    }
  }//for( loop over the tags other files )
  BOOST_CHECK_EQUAL( headerWithUuid( "effA.n42-uuid" )->dbStateId(), state ); // Still the parents

  addPeak( 554.3 );
  m_interspec->saveStateAtForegroundChange( false );
  snap = snapshot();
  check_invariants( snap );
  const vector<StateRow> autoSaved = snap.children( state, UserState::kUserStateAutoSavedWork );
  BOOST_REQUIRE_EQUAL( autoSaved.size(), 1 );
  BOOST_CHECK_EQUAL( snap.otherFiles( autoSaved[0].id ).size(), 2 );

  // Load the auto-saved work (so the file headers refer to its rows), then store: the auto-saved work, and
  //  its rows, are removed, and the headers dont hand out the removed rows.
  show( "other.n42", {1} );
  load( autoSaved[0].id );
  BOOST_CHECK_EQUAL( link(), state );
  BOOST_CHECK_EQUAL( m_interspec->stateMemberFiles( state ).size(), 2 );
  m_interspec->stateSave();

  snap = snapshot();
  check_invariants( snap );
  BOOST_CHECK( snap.children( state, UserState::kUserStateAutoSavedWork ).empty() );
  BOOST_CHECK_EQUAL( snap.otherFiles( state ).size(), 2 );
  for( const shared_ptr<SpectraFileHeader> &header : m_interspec->stateMemberFiles( state ) )
  {
    // The header must not hold on to a row that no longer exists (a deleted row becomes transient)
    const Wt::Dbo::ptr<UserFileInDb> row = header->dbEntry();
    BOOST_CHECK( !row || row.isTransient() || snap.files.count( row.id() ) );
    BOOST_CHECK_NO_THROW( header->saveToDatabase( header->parseFile() ) );
  }
  check_invariants( snapshot() );
}//TagAndAutoSavedWorkCopyMembers


// Changes to one of the states other files (e.g., made while it was the foreground) are auto-saved; just
//  loading a state with other files isnt a change.
BOOST_FIXTURE_TEST_CASE( ModifiedMemberTriggersAutoSave, StateFixture )
{
  show( "fore.n42", {1} );
  const long long int state = storeAs( "Group", { open( "effA.n42" ) } );
  show( "other.n42", {1} );
  load( state );

  m_interspec->saveStateAtForegroundChange( false );
  BOOST_CHECK( snapshot().children( state, UserState::kUserStateAutoSavedWork ).empty() );

  const shared_ptr<SpecMeas> member = headerWithUuid( "effA.n42-uuid" )->parseFile();
  BOOST_REQUIRE( member && !member->modified() );
  member->setModified();
  m_interspec->saveStateAtForegroundChange( false );

  const DbSnapshot snap = snapshot();
  const vector<StateRow> autoSaved = snap.children( state, UserState::kUserStateAutoSavedWork );
  BOOST_REQUIRE_EQUAL( autoSaved.size(), 1 );
  BOOST_CHECK( (snap.otherFileUuids( autoSaved[0].id ) == set<string>{ "effA.n42-uuid" }) );
  BOOST_CHECK( !member->modified() ); // Its work has been saved
  check_invariants( snap );
}//ModifiedMemberTriggersAutoSave


// End-of-session states: when connected, they include the states other open files (which come back, still
//  belonging to the state, when resumed); when not connected, they dont include other open files.
BOOST_FIXTURE_TEST_CASE( EndOfSessionWithOtherFiles, StateFixture )
{
  show( "unconnected.n42", {1} );
  open( "loose.n42" );
  m_interspec->saveStateForEndOfSession();
  DbSnapshot snap = snapshot();
  vector<StateRow> eos = snap.children( -1, UserState::kEndOfSessionTemp );
  BOOST_REQUIRE_EQUAL( eos.size(), 1 );
  BOOST_CHECK( snap.otherFiles( eos[0].id ).empty() );

  show( "fore.n42", {1} );
  const long long int state = storeAs( "Group", { open( "effA.n42" ) } );
  m_interspec->saveStateForEndOfSession();
  snap = snapshot();
  check_invariants( snap );
  eos = snap.children( state, UserState::kEndOfSessionTemp );
  BOOST_REQUIRE_EQUAL( eos.size(), 1 );
  BOOST_CHECK( (snap.otherFileUuids( eos[0].id ) == set<string>{ "effA.n42-uuid" }) );

  show( "other.n42", {1} );
  load( eos[0].id );
  BOOST_CHECK_EQUAL( link(), state );
  BOOST_CHECK( (nonDisplayedUuids() == set<string>{ "effA.n42-uuid" }) );
  BOOST_CHECK_EQUAL( headerWithUuid( "effA.n42-uuid" )->dbStateId(), state );
}//EndOfSessionWithOtherFiles


// One of the states other files that has been removed from memory (written to a temporary file) still
//  belongs to the state, and is saved with it.
BOOST_FIXTURE_TEST_CASE( EvictedMemberIsSaved, StateFixture )
{
  show( "fore.n42", {1} );
  const shared_ptr<SpectraFileHeader> effHeader = open( "effA.n42" );
  const long long int state = storeAs( "Group", { effHeader } );

  {
    shared_ptr<SpecMeas> meas = effHeader->measurementIfInMemory();
    BOOST_REQUIRE( meas );
    m_manager->removeFromSpectrumInfoCache( meas, false );
    const weak_ptr<SpecMeas> weak = meas;
    meas.reset();
    for( int i = 0; (i < 5000) && !weak.expired(); ++i )
      std::this_thread::sleep_for( std::chrono::milliseconds( 1 ) );
    BOOST_REQUIRE_MESSAGE( weak.expired(), "Other file is still referenced elsewhere" );
  }
  BOOST_REQUIRE( !effHeader->measurementIfInMemory() );
  BOOST_CHECK_EQUAL( effHeader->dbStateId(), state );
  BOOST_CHECK_EQUAL( m_interspec->stateMemberFiles( state ).size(), 1 );

  m_interspec->stateSave();
  const DbSnapshot snap = snapshot();
  check_invariants( snap );
  BOOST_CHECK( (snap.otherFileUuids( state ) == set<string>{ "effA.n42-uuid" }) );
  BOOST_CHECK_EQUAL( effHeader->dbStateId(), state );

  // Read back in from its temporary file, it keeps its own name (not the temporary files path)
  BOOST_REQUIRE_EQUAL( snap.otherFiles( state ).size(), 1 );
  BOOST_CHECK_EQUAL( snap.otherFiles( state ).front().filename, "effA.n42" );
  BOOST_CHECK_EQUAL( effHeader->parseFile()->filename(), "effA.n42" );
}//EvictedMemberIsSaved


// Deleting a state (through another database session, like the "Previous..." window) removes its other
//  files; the open files that referred to those rows still save to the database fine.
BOOST_FIXTURE_TEST_CASE( DeletingStateRemovesOtherRows, StateFixture )
{
  show( "fore.n42", {1} );
  const long long int state = storeAs( "Group", { open( "effA.n42" ), open( "effB.n42" ) } );
  tag( "Tag" );
  show( "other.n42", {1} );
  load( state );
  BOOST_REQUIRE_EQUAL( snapshot().otherFiles( state ).size(), 2 );

  {
    DataBaseUtils::DbSession other;
    Wt::Dbo::ptr<UserState> dbstate;
    {
      DataBaseUtils::DbTransaction transaction( other );
      dbstate = other.session()->find<UserState>().where( "id = ?" ).bind( state ).resultValue();
      transaction.commit();
    }
    BOOST_REQUIRE( dbstate );
    BOOST_REQUIRE_NO_THROW( UserState::removeFromDatabase( dbstate, other ) );
  }

  DbSnapshot snap = snapshot();
  BOOST_CHECK( snap.states.empty() );
  for( const auto &id_file : snap.files )
    BOOST_CHECK_MESSAGE( !id_file.second.partOfState, "State file " << id_file.first << " left behind" );
  check_invariants( snap );

  for( const string uuid : { "effA.n42-uuid", "effB.n42-uuid" } )
  {
    const shared_ptr<SpectraFileHeader> header = headerWithUuid( uuid );
    BOOST_REQUIRE( header );
    const shared_ptr<SpecMeas> meas = header->parseFile();
    meas->setModified();
    BOOST_CHECK_NO_THROW( header->saveToDatabase( meas ) );
  }

  snap = snapshot();
  BOOST_CHECK_EQUAL( snap.numStandaloneFilesWithUuid( "effA.n42-uuid" ), 1 );
  check_invariants( snap );
}//DeletingStateRemovesOtherRows


// If a state can not be removed, e.g., as the database is locked, the user is told so, and it is not removed later on, with
//  whatever is stored next.
BOOST_FIXTURE_TEST_CASE( FailedRemovalRemovesNothing, StateFixture )
{
  show( "fore.n42", {1} );
  const long long int state = storeAs( "Group", { open( "effA.n42" ) } );
  tag( "Tag" );
  const DbSnapshot before = snapshot();
  BOOST_REQUIRE_EQUAL( before.states.size(), 2 );

  for( const string table : { "UserState", "UserFileInDb" } )
  {
    BOOST_TEST_CONTEXT( "Can not remove from " << table )
    {
      const Wt::Dbo::ptr<UserState> dbstate = stateById( state );
      executeInOtherSession( "CREATE TRIGGER NoRemoval BEFORE DELETE ON " + table
                             + " BEGIN SELECT RAISE(ABORT,'database is locked'); END" );
      BOOST_CHECK_THROW( UserState::removeFromDatabase( dbstate, *m_interspec->sql() ), std::exception );
      executeInOtherSession( "DROP TRIGGER NoRemoval" );

      BOOST_CHECK_NO_THROW( touchAppSession() );
      const DbSnapshot snap = snapshot();
      check_same_states( before, snap );
      BOOST_CHECK_EQUAL( snap.files.size(), before.files.size() );
      check_invariants( snap );
    }//BOOST_TEST_CONTEXT
  }//for( loop over tables )

  BOOST_CHECK_NO_THROW( UserState::removeFromDatabase( stateById( state ), *m_interspec->sql() ) );
  BOOST_CHECK( snapshot().states.empty() );
}//FailedRemovalRemovesNothing


/** Lets a test edit a state as the user does in the "Previous..." window. */
struct EditableBrowser : public SnapshotBrowser
{
  EditableBrowser( SpecMeasManager *manager, InterSpec *viewer )
    : SnapshotBrowser( manager, viewer, nullptr )
  {
  }

  /** Opens the window to edit the state, and returns the edits for its name. */
  Wt::WLineEdit *edit( const long long int state )
  {
    for( const auto &node_state : m_UserStateLookup )
    {
      if( node_state.second.id() == state )
        m_snapshotTable->select( node_state.first );
    }
    selectionChanged();
    startEditSelected();
    return m_editWindow ? child<Wt::WLineEdit>( m_editWindow.get() ) : nullptr;
  }

  void accept()
  {
    BOOST_REQUIRE( m_editWindow );
    for( Wt::WWidget * const w : m_editWindow->footer()->children() )
    {
      Wt::WPushButton * const button = dynamic_cast<Wt::WPushButton *>( w );
      if( button && (button->text().key() == "Accept") )
        return button->clicked().emit( Wt::WMouseEvent() );
    }
    BOOST_ERROR( "No button to accept the edit" );
  }

  void store_something()
  {
    DataBaseUtils::DbTransaction transaction( *m_session );
    m_session->session()->find<UserState>().resultList().size();
    transaction.commit();
  }

  template<class T>
  static T *child( Wt::WWidget *parent )
  {
    if( T * const w = dynamic_cast<T *>( parent ) )
      return w;
    for( Wt::WWidget * const w : parent->children() )
    {
      if( T * const found = child<T>( w ) )
        return found;
    }
    return nullptr;
  }
};//struct EditableBrowser


// If a new name for a state can not be stored, the user is told that it was not changed, and it is not stored later either.
BOOST_FIXTURE_TEST_CASE( FailedRenameKeepsName, StateFixture )
{
  show( "fore.n42", {1} );
  const long long int state = storeAs( "Stored" );
  const auto stored_name = [this,state]() -> string {
    DataBaseUtils::DbSession other;
    DataBaseUtils::DbTransaction transaction( other );
    const Wt::Dbo::ptr<UserState> row = other.session()->find<UserState>().where( "id = ?" ).bind( state ).resultValue();
    const string name = row ? row->name.toUTF8() : string( "no state" );
    transaction.commit();
    return name;
  };

  EditableBrowser browser( m_manager, m_interspec );
  Wt::WLineEdit *name = browser.edit( state );
  BOOST_REQUIRE( name );
  BOOST_CHECK_EQUAL( name->text().toUTF8(), "Stored" );
  name->setText( "Not stored" );
  executeInOtherSession( "CREATE TRIGGER NoUpdates BEFORE UPDATE ON UserState BEGIN SELECT RAISE(ABORT,'database is locked'); END" );
  browser.accept();
  executeInOtherSession( "DROP TRIGGER NoUpdates" );

  browser.store_something();
  touchAppSession();
  BOOST_CHECK_EQUAL( stored_name(), "Stored" );

  // It can be tried again
  BOOST_REQUIRE_NO_THROW( name = browser.edit( state ) );
  BOOST_REQUIRE( name );
  BOOST_CHECK_EQUAL( name->text().toUTF8(), "Stored" );
  name->setText( "New name" );
  browser.accept();
  BOOST_CHECK_EQUAL( stored_name(), "New name" );
}//FailedRenameKeepsName


// An Activity/Shielding setup that can not be stored is not stored later either, with whatever is stored next.
BOOST_FIXTURE_TEST_CASE( FailedModelSaveStoresNothing, StateFixture )
{
  show( "fore.n42", {1} );
  ShieldingSourceDisplay * const display = m_interspec->shieldingSourceFit();
  BOOST_REQUIRE( display );
  const auto stored_names = []() -> string {
    DataBaseUtils::DbSession other;
    DataBaseUtils::DbTransaction transaction( other );
    string names;
    for( const Wt::Dbo::ptr<ShieldingSourceModel> &model : other.session()->find<ShieldingSourceModel>().resultList() )
      names += model->name.toUTF8() + ";";
    transaction.commit();
    return names;
  };

  for( const string action : { "INSERT", "UPDATE" } )
  {
    executeInOtherSession( "CREATE TRIGGER NoModels BEFORE " + action
                           + " ON ShieldingSourceModel BEGIN SELECT RAISE(ABORT,'database is locked'); END" );
    BOOST_CHECK( !display->finishSaveModelToDatabase( "Not stored", "" ) );
    executeInOtherSession( "DROP TRIGGER NoModels" );
    touchAppSession();
    BOOST_CHECK_EQUAL( stored_names(), (action == "INSERT") ? "" : "Stored;" );

    if( action == "INSERT" )
      BOOST_CHECK( display->finishSaveModelToDatabase( "Stored", "" ) );
  }//for( loop over a new, and an already stored model )

  // Trying again, as the user can in the window for the name, changes the stored setup, instead of adding another one
  BOOST_REQUIRE_NO_THROW( display->startSaveModelToDatabase( true ) );
  Wt::WLineEdit name, description;
  name.setText( "Renamed" );
  display->finishGuiSaveModelToDatabase( &name, &description );
  BOOST_CHECK_EQUAL( stored_names(), "Renamed;" );

  // The same if the copy that "Clone" makes could not be stored
  executeInOtherSession( "CREATE TRIGGER NoModels BEFORE INSERT ON ShieldingSourceModel BEGIN SELECT RAISE(ABORT,'database is locked'); END" );
  display->saveCloneModelToDatabase();
  executeInOtherSession( "DROP TRIGGER NoModels" );
  touchAppSession();
  BOOST_CHECK_EQUAL( stored_names(), "Renamed;" );
  display->saveCloneModelToDatabase();
  display->closeSaveModelToDatabaseWindow();
  BOOST_CHECK_EQUAL( stored_names(), "Renamed;Renamed Clone;" );

  // If the setup was removed in the meantime, it is stored as a new one, after an error
  executeInOtherSession( "DELETE FROM ShieldingSourceModel" );
  bool stored = false;
  for( int i = 0; !stored && (i < 3); ++i )
    stored = display->finishSaveModelToDatabase( "New", "" );
  BOOST_CHECK( stored );
  BOOST_CHECK_EQUAL( stored_names(), "New;" );
}//FailedModelSaveStoresNothing


// The usual case, that the foreground is stored in the database as well: the setup is then linked to it, which must not
//  keep the setup from being saved again, nor the copy that "Clone" makes from getting its name.
BOOST_FIXTURE_TEST_CASE( SaveModelAgainWithStoredForeground, StateFixture )
{
  executeInOtherSession( "DELETE FROM ShieldingSourceModel" );  //those of other tests
  showAndSaveUnstored( "fore.n42", 1 );
  ShieldingSourceDisplay * const display = m_interspec->shieldingSourceFit();
  BOOST_REQUIRE( display );
  const auto stored = []() -> string {  //the names, each with the number of spectra it is linked to
    DataBaseUtils::DbSession other;
    DataBaseUtils::DbTransaction transaction( other );
    string answer;
    for( const Wt::Dbo::ptr<ShieldingSourceModel> &model : other.session()->find<ShieldingSourceModel>().resultList() )
      answer += model->name.toUTF8() + ":" + to_string( model->filesUsedWith.size() ) + ";";
    transaction.commit();
    return answer;
  };

  // If only the link can not be stored, nothing is
  executeInOtherSession( "CREATE TRIGGER NoLinks BEFORE INSERT ON shielding_source_model BEGIN SELECT RAISE(ABORT,'database is locked'); END" );
  BOOST_CHECK( !display->finishSaveModelToDatabase( "Not stored", "" ) );
  executeInOtherSession( "DROP TRIGGER NoLinks" );
  touchAppSession();
  BOOST_CHECK_EQUAL( stored(), "" );

  for( const string name : { "First", "Second", "Third" } )
  {
    BOOST_CHECK( display->finishSaveModelToDatabase( name, "" ) );
    BOOST_CHECK_EQUAL( stored(), name + ":1;" );
  }

  // Trying again after a failure
  executeInOtherSession( "CREATE TRIGGER NoModels BEFORE UPDATE ON ShieldingSourceModel BEGIN SELECT RAISE(ABORT,'database is locked'); END" );
  BOOST_CHECK( !display->finishSaveModelToDatabase( "Not stored", "" ) );
  executeInOtherSession( "DROP TRIGGER NoModels" );
  touchAppSession();
  BOOST_CHECK_EQUAL( stored(), "Third:1;" );
  BOOST_CHECK( display->finishSaveModelToDatabase( "Again", "" ) );
  BOOST_CHECK_EQUAL( stored(), "Again:1;" );

  // "Clone" stores the copy, and then opens the window to name it
  display->saveCloneModelToDatabase();
  BOOST_CHECK_EQUAL( stored(), "Again:1;Again Clone:1;" );
  Wt::WLineEdit name, description;
  name.setText( "Named" );
  display->finishGuiSaveModelToDatabase( &name, &description );
  BOOST_CHECK_EQUAL( stored(), "Again:1;Named:1;" );
  display->closeSaveModelToDatabaseWindow();
}//SaveModelAgainWithStoredForeground


/** Deletes the setup with this name, as the "Delete" button of the window to open setups does. */
void deleteModelAsInGui( InterSpec *interspec, ShieldingSourceDisplay *display, const string &name )
{
  typedef Wt::Dbo::QueryModel<Wt::Dbo::ptr<ShieldingSourceModel>> Model_t;
  const shared_ptr<Model_t> model = make_shared<Model_t>();
  Wt::WSelectionBox box;
  {
    DataBaseUtils::DbTransaction transaction( *interspec->sql() );
    model->setQuery( interspec->user()->shieldSrcModels().find().where( "Name = ?" ).bind( name ) );
    model->addColumn( "Name" );
    box.setModel( model );
    box.setModelColumn( 0 );
    BOOST_REQUIRE_EQUAL( box.count(), 1 );
    box.setCurrentIndex( 0 );
    transaction.commit();
  }
  display->removeModelFromDb( &box, nullptr );
}//deleteModelAsInGui(...)


/** Names of the stored Activity/Shielding setups, each with the number of spectra it is linked to. */
string storedModels()
{
  DataBaseUtils::DbSession other;
  DataBaseUtils::DbTransaction transaction( other );
  string answer;
  for( const Wt::Dbo::ptr<ShieldingSourceModel> &model : other.session()->find<ShieldingSourceModel>().resultList() )
    answer += model->name.toUTF8() + ":" + to_string( model->filesUsedWith.size() ) + ";";
  transaction.commit();
  return answer;
}//storedModels()


// A setup that was deleted in this session is stored as a new one when it is saved again, instead of not being stored, which
//  was said to have worked.
BOOST_FIXTURE_TEST_CASE( SaveModelAgainAfterDeletingIt, StateFixture )
{
  executeInOtherSession( "DELETE FROM ShieldingSourceModel" );  //those of other tests
  show( "fore.n42", {1} );
  ShieldingSourceDisplay * const display = m_interspec->shieldingSourceFit();
  BOOST_REQUIRE( display );

  BOOST_REQUIRE( display->finishSaveModelToDatabase( "First", "" ) );
  BOOST_CHECK_EQUAL( storedModels(), "First:0;" );
  deleteModelAsInGui( m_interspec, display, "First" );
  BOOST_CHECK_EQUAL( storedModels(), "" );

  // Closing the tool saves the setup if it is in the database, which it is not any more
  BOOST_CHECK_NO_THROW( display->saveModelIfAlreadyInDatabase() );
  BOOST_CHECK_EQUAL( storedModels(), "" );

  BOOST_CHECK( display->finishSaveModelToDatabase( "Second", "" ) );
  BOOST_CHECK_EQUAL( storedModels(), "Second:0;" );
  BOOST_CHECK( display->finishSaveModelToDatabase( "Third", "" ) );
  BOOST_CHECK_EQUAL( storedModels(), "Third:0;" );
}//SaveModelAgainAfterDeletingIt


// The same with a foreground that is stored in the database too, which the setup is linked to.
BOOST_FIXTURE_TEST_CASE( SaveModelAgainAfterDeletingItWithStoredForeground, StateFixture )
{
  executeInOtherSession( "DELETE FROM ShieldingSourceModel" );
  showAndSaveUnstored( "fore.n42", 1 );
  ShieldingSourceDisplay * const display = m_interspec->shieldingSourceFit();
  BOOST_REQUIRE( display );

  BOOST_REQUIRE( display->finishSaveModelToDatabase( "First", "" ) );
  BOOST_CHECK_EQUAL( storedModels(), "First:1;" );
  deleteModelAsInGui( m_interspec, display, "First" );
  BOOST_CHECK_EQUAL( storedModels(), "" );

  bool stored = false;
  BOOST_REQUIRE_NO_THROW( stored = display->finishSaveModelToDatabase( "Second", "" ) );
  BOOST_CHECK( stored );
  BOOST_CHECK_EQUAL( storedModels(), "Second:1;" );
}//SaveModelAgainAfterDeletingItWithStoredForeground


// "Save To Database..." of the menu, which does not ask for a name if the setup is stored already.
BOOST_FIXTURE_TEST_CASE( SaveToDatabaseMenuItem, StateFixture )
{
  executeInOtherSession( "DELETE FROM ShieldingSourceModel" );
  show( "fore.n42", {1} );
  ShieldingSourceDisplay * const display = m_interspec->shieldingSourceFit();
  BOOST_REQUIRE( display );
  const auto stored_xml_size = []() -> size_t {
    DataBaseUtils::DbSession other;
    DataBaseUtils::DbTransaction transaction( other );
    size_t answer = 0;
    for( const Wt::Dbo::ptr<ShieldingSourceModel> &model : other.session()->find<ShieldingSourceModel>().resultList() )
      answer += model->xmlData.size();
    transaction.commit();
    return answer;
  };

  Wt::WLineEdit name, description;
  name.setText( "First" );
  display->startSaveModelToDatabase( false );  //asks for a name, as the setup is not stored yet
  display->finishGuiSaveModelToDatabase( &name, &description );
  BOOST_REQUIRE_EQUAL( storedModels(), "First:0;" );

  // A changed setup is stored with the name it has
  const size_t size_before = stored_xml_size();
  display->addShielding( nullptr, false );
  display->startSaveModelToDatabase( false );
  BOOST_CHECK_EQUAL( storedModels(), "First:0;" );
  BOOST_CHECK_MESSAGE( stored_xml_size() > size_before, "The changed setup was not stored" );

  // After it was deleted, it can be stored again, with a new name
  deleteModelAsInGui( m_interspec, display, "First" );
  BOOST_REQUIRE_EQUAL( storedModels(), "" );
  display->startSaveModelToDatabase( false );
  name.setText( "Second" );
  display->finishGuiSaveModelToDatabase( &name, &description );
  BOOST_CHECK_EQUAL( storedModels(), "Second:0;" );
  display->closeSaveModelToDatabaseWindow();
}//SaveToDatabaseMenuItem


// After another setup is opened, or imported, saving or closing the tool does not store it in the entry of the previous one.
BOOST_FIXTURE_TEST_CASE( OpeningOtherModelKeepsStoredOne, StateFixture )
{
  executeInOtherSession( "DELETE FROM ShieldingSourceModel" );
  show( "fore.n42", {1} );

  // Names of the stored setups, each with its number of shieldings
  const auto stored = []() -> string {
    DataBaseUtils::DbSession other;
    DataBaseUtils::DbTransaction transaction( other );
    string answer;
    for( const Wt::Dbo::ptr<ShieldingSourceModel> &model : other.session()->find<ShieldingSourceModel>().resultList() )
    {
      size_t count = 0;
      for( size_t pos = model->xmlData.find( "<Shielding " ); pos != string::npos; pos = model->xmlData.find( "<Shielding ", pos + 1 ) )
        ++count;
      answer += model->name.toUTF8() + ":" + to_string( count ) + ";";
    }
    transaction.commit();
    return answer;
  };//stored lambda

  const auto entry = [this]( const string &name ) -> Wt::Dbo::ptr<ShieldingSourceModel> {
    DataBaseUtils::DbTransaction transaction( *m_interspec->sql() );
    const Wt::Dbo::ptr<ShieldingSourceModel> answer
                         = m_interspec->user()->shieldSrcModels().find().where( "Name = ?" ).bind( name ).resultValue();
    transaction.commit();
    BOOST_REQUIRE( answer );
    return answer;
  };//entry lambda

  ShieldingSourceDisplay *display = m_interspec->shieldingSourceFit();
  BOOST_REQUIRE( display );
  BOOST_REQUIRE( display->finishSaveModelToDatabase( "A", "" ) );
  display->saveCloneModelToDatabase();
  display->closeSaveModelToDatabaseWindow();
  display->addShielding( nullptr, false );
  display->addShielding( nullptr, false );
  BOOST_REQUIRE( display->finishSaveModelToDatabase( "B", "" ) );
  BOOST_REQUIRE_EQUAL( stored(), "A:0;B:2;" );

  // Opening the entry the setup is stored in, or one that can not be read, does not change where it is stored
  BOOST_CHECK( display->loadModelFromDb( entry( "B" ) ) );
  display->addShielding( nullptr, false );
  display->saveModelIfAlreadyInDatabase();
  BOOST_CHECK_EQUAL( stored(), "A:0;B:3;" );
  {
    Wt::Dbo::ptr<ShieldingSourceModel> unreadable;
    DataBaseUtils::DbTransaction transaction( *m_interspec->sql() );
    unreadable = m_interspec->sql()->session()->add( std::make_unique<ShieldingSourceModel>() );
    unreadable.modify()->user = m_interspec->user();
    unreadable.modify()->xmlData = "<NotASetup/>";
    transaction.commit();
    BOOST_CHECK( !display->loadModelFromDb( unreadable ) );
  }
  executeInOtherSession( "DELETE FROM ShieldingSourceModel WHERE XmlData = '<NotASetup/>'" );
  display->addShielding( nullptr, false );
  display->saveModelIfAlreadyInDatabase();
  BOOST_CHECK_EQUAL( stored(), "A:0;B:4;" );

  BOOST_CHECK( display->loadModelFromDb( entry( "A" ) ) );
  m_interspec->closeShieldingSourceFit();
  BOOST_CHECK_EQUAL( stored(), "A:0;B:4;" );

  // The same for importing a setup, like from a file
  display = m_interspec->shieldingSourceFit();
  BOOST_REQUIRE( display );
  BOOST_REQUIRE( display->loadModelFromDb( entry( "B" ) ) );
  BOOST_REQUIRE( display->finishSaveModelToDatabase( "C", "" ) );  //a new entry, as this setup was only opened
  BOOST_CHECK_EQUAL( stored(), "A:0;B:4;C:4;" );
  {
    string xml = entry( "A" )->xmlData;
    rapidxml::xml_document<char> doc;
    doc.parse<rapidxml::parse_normalize_whitespace | rapidxml::parse_trim_whitespace>( &(xml[0]) );
    display->deSerialize( doc.first_node(), ShieldingSourceDisplay::DeserializeOptions::UpdatePeaksUseForFittingFromState );
  }
  display->saveModelIfAlreadyInDatabase();
  BOOST_CHECK_EQUAL( stored(), "A:0;B:4;C:4;" );

  // And for a file that is dropped on InterSpec, which asks whether to use it
  BOOST_REQUIRE( display->loadModelFromDb( entry( "B" ) ) );
  BOOST_REQUIRE( display->finishSaveModelToDatabase( "D", "" ) );
  BOOST_CHECK_EQUAL( stored(), "A:0;B:4;C:4;D:4;" );
  const string path = SpecUtils::temp_file_name( "dropped_setup", SpecUtils::temp_dir() ) + ".act.shield.xml";
  {
    ofstream out( path.c_str(), ios::binary | ios::out );
    out << entry( "A" )->xmlData;
  }
  BOOST_REQUIRE( m_manager->handleNonSpectrumFile( "dropped.act.shield.xml", path, SpecUtils::SpectrumType::Foreground ) );
  SpecUtils::remove_file( path );

  Wt::WPushButton *yes = nullptr;
  for( Wt::WWidget * const widget : m_app->domRoot()->children() )
  {
    SimpleDialog * const dialog = dynamic_cast<SimpleDialog *>( widget );
    for( Wt::WWidget * const w : (dialog ? dialog->footer()->children() : vector<Wt::WWidget *>()) )
    {
      Wt::WPushButton * const button = dynamic_cast<Wt::WPushButton *>( w );
      yes = (button && (button->text().toUTF8() == "Yes")) ? button : yes;
    }
  }
  BOOST_REQUIRE_MESSAGE( yes, "No dialog asking to use the setup" );
  yes->clicked().emit( Wt::WMouseEvent() );
  m_interspec->closeShieldingSourceFit();
  BOOST_CHECK_EQUAL( stored(), "A:0;B:4;C:4;D:4;" );
}//OpeningOtherModelKeepsStoredOne


// An other file too large for the database fails "Store As..." (leaving nothing behind), but is just left
//  out of auto-saved work.
BOOST_FIXTURE_TEST_CASE( TooLargeMember, StateFixture )
{
  show( "fore.n42", {1} );
  const shared_ptr<SpecMeas> big = make_large_file( "big.n42" );
  const shared_ptr<SpectraFileHeader> bigHeader = m_manager->addFile( big->filename(), big );
  BOOST_REQUIRE( bigHeader );

  m_interspec->finishStoreStateInDb( "TooBig", "", Wt::Dbo::ptr<UserState>(), { bigHeader, open( "effA.n42" ) } );
  BOOST_CHECK_EQUAL( link(), -1 );
  BOOST_CHECK_EQUAL( bigHeader->dbStateId(), -1 );
  touchAppSession();
  DbSnapshot snap = snapshot();
  BOOST_CHECK( snap.states.empty() );
  check_invariants( snap );

  // A file of the state, that has become too large (simulated by just marking it as part of the state)
  const long long int state = storeAs( "Small", { headerWithUuid( "effA.n42-uuid" ) } );
  big->setDbStateId( state );
  addPeak( 554.3 );
  m_interspec->saveStateAtForegroundChange( false );
  touchAppSession();
  snap = snapshot();
  check_invariants( snap );
  const vector<StateRow> autoSaved = snap.children( state, UserState::kUserStateAutoSavedWork );
  BOOST_REQUIRE_EQUAL( autoSaved.size(), 1 );
  BOOST_CHECK( (snap.otherFileUuids( autoSaved[0].id ) == set<string>{ "effA.n42-uuid" }) );

  // But "Store" fails, and changes nothing
  const DbSnapshot stored = snapshot();
  addPeak( 776.5 );
  m_interspec->stateSave();
  touchAppSession();
  snap = snapshot();
  check_same_states( stored, snap );
  BOOST_CHECK_EQUAL( link(), state );
  check_invariants( snap );
}//TooLargeMember


// A file of the state that failed to load isnt "removed" by the user, so "Store" keeps its stored copy
//  (rather than silently dropping it); only files the user removed are dropped.
BOOST_FIXTURE_TEST_CASE( StoreKeepsMemberThatFailedToLoad, StateFixture )
{
  show( "fore.n42", {1} );
  const long long int state = storeAs( "Group", { open( "effA.n42" ), open( "effB.n42" ) } );
  show( "other.n42", {1} );

  // Corrupt effB's stored data, so it cant be loaded
  long long int bad_row = -1;
  for( const FileRow &f : snapshot().otherFiles( state ) )
  {
    if( f.uuid == "effB.n42-uuid" )
      bad_row = f.id;
  }
  BOOST_REQUIRE( bad_row >= 0 );
  {
    std::shared_ptr<DataBaseUtils::DbSession> sql = m_interspec->sql();
    DataBaseUtils::DbTransaction transaction( *sql );
    sql->session()->execute( "UPDATE UserFileInDbData SET fileData = ? WHERE UserFileInDb_id = ?" )
      .bind( std::vector<unsigned char>{ 'b', 'a', 'd', 0 } ).bind( bad_row );
    transaction.commit();
  }
  const vector<unsigned char> bad_data = snapshot().files.at( bad_row ).data;

  load( state );  // Loads, but without effB
  BOOST_CHECK_EQUAL( link(), state );
  BOOST_CHECK( (nonDisplayedUuids() == set<string>{ "effA.n42-uuid" }) );

  addPeak( 554.3 );
  m_interspec->stateSave();

  DbSnapshot snap = snapshot();
  check_invariants( snap );
  BOOST_CHECK( (snap.otherFileUuids( state ) == set<string>{ "effA.n42-uuid", "effB.n42-uuid" }) );
  BOOST_REQUIRE( snap.files.count( bad_row ) );
  BOOST_CHECK( snap.files.at( bad_row ).data == bad_data );  // Kept as it was

  // Removing effA (by the user), then storing, drops it - and still keeps effB
  m_manager->removeFile( headerWithUuid( "effA.n42-uuid" ), false );
  m_interspec->stateSave();
  snap = snapshot();
  check_invariants( snap );
  BOOST_CHECK( (snap.otherFileUuids( state ) == set<string>{ "effB.n42-uuid" }) );
}//StoreKeepsMemberThatFailedToLoad


// An end-of-session state leaves out a file of the state it cant save (here, one whose temporary file has
//  gone); resuming that end-of-session state, and then storing, keeps the states copy of the file.
BOOST_FIXTURE_TEST_CASE( StoreAfterResumingPartialEndOfSessionKeepsFiles, StateFixture )
{
  show( "fore.n42", {1} );
  const shared_ptr<SpectraFileHeader> effHeader = open( "effA.n42" );
  const long long int state = storeAs( "Group", { effHeader, open( "effB.n42" ) } );

  {// Remove effA from memory, and then its temporary file
    shared_ptr<SpecMeas> meas = effHeader->measurementIfInMemory();
    BOOST_REQUIRE( meas );
    m_manager->removeFromSpectrumInfoCache( meas, false );
    const weak_ptr<SpecMeas> weak = meas;
    meas.reset();
    for( int i = 0; (i < 5000) && !weak.expired(); ++i )
      std::this_thread::sleep_for( std::chrono::milliseconds( 1 ) );
    BOOST_REQUIRE( weak.expired() );
    for( int i = 0; (i < 5000) && !SpecUtils::is_file( effHeader->m_fileSystemLocation ); ++i )
      std::this_thread::sleep_for( std::chrono::milliseconds( 1 ) );  //(written on another thread)
    BOOST_REQUIRE( SpecUtils::is_file( effHeader->m_fileSystemLocation ) );
    SpecUtils::remove_file( effHeader->m_fileSystemLocation );
  }
  BOOST_CHECK_EQUAL( effHeader->dbStateId(), state );

  m_interspec->saveStateForEndOfSession();
  DbSnapshot snap = snapshot();
  vector<StateRow> eos = snap.children( state, UserState::kEndOfSessionTemp );
  BOOST_REQUIRE_EQUAL( eos.size(), 1 );
  BOOST_CHECK( (snap.otherFileUuids( eos[0].id ) == set<string>{ "effB.n42-uuid" }) );  // effA couldnt be read

  show( "other.n42", {1} );
  load( eos[0].id );
  BOOST_CHECK_EQUAL( link(), state );
  m_interspec->stateSave();

  snap = snapshot();
  check_invariants( snap );
  BOOST_CHECK( (snap.otherFileUuids( state ) == set<string>{ "effA.n42-uuid", "effB.n42-uuid" }) );
}//StoreAfterResumingPartialEndOfSessionKeepsFiles


// Storing after loading a tag, made after a file was removed (but the state not stored), keeps the states
//  copy of that file: the removal was never stored.
BOOST_FIXTURE_TEST_CASE( StoreAfterLoadingTagKeepsUnstoredRemoval, StateFixture )
{
  show( "fore.n42", {1} );
  const long long int state = storeAs( "Group", { open( "effA.n42" ), open( "effB.n42" ) } );
  m_manager->removeFile( headerWithUuid( "effB.n42-uuid" ), false );
  tag( "Without effB" );

  const vector<StateRow> tags = snapshot().children( state, UserState::kUserSaved );
  BOOST_REQUIRE_EQUAL( tags.size(), 1 );
  BOOST_CHECK( (snapshot().otherFileUuids( tags[0].id ) == set<string>{ "effA.n42-uuid" }) );

  show( "other.n42", {1} );
  load( tags[0].id );
  BOOST_CHECK_EQUAL( link(), state );
  m_interspec->stateSave();

  const DbSnapshot snap = snapshot();
  check_invariants( snap );
  BOOST_CHECK( (snap.otherFileUuids( state ) == set<string>{ "effA.n42-uuid", "effB.n42-uuid" }) );

  load( state );
  BOOST_CHECK( (nonDisplayedUuids() == set<string>{ "effA.n42-uuid", "effB.n42-uuid" }) );
}//StoreAfterLoadingTagKeepsUnstoredRemoval


// Two open copies of the same file (same UUID) are each saved, and each keeps its own row on "Store".
BOOST_FIXTURE_TEST_CASE( TwoCopiesOfAFileAsOtherFiles, StateFixture )
{
  show( "fore.n42", {1} );
  const shared_ptr<SpectraFileHeader> copy1 = open( "eff.n42" );
  const shared_ptr<SpectraFileHeader> copy2 = open( "eff.n42" );
  BOOST_REQUIRE( copy1 != copy2 );
  const long long int state = storeAs( "Group", { copy1, copy2 } );

  DbSnapshot snap = snapshot();
  vector<FileRow> others = snap.otherFiles( state );
  BOOST_REQUIRE_EQUAL( others.size(), 2 );
  const set<long long int> rows{ others[0].id, others[1].id };

  m_interspec->stateSave();
  snap = snapshot();
  check_invariants( snap );
  others = snap.otherFiles( state );
  BOOST_REQUIRE_EQUAL( others.size(), 2 );
  BOOST_CHECK( (set<long long int>{ others[0].id, others[1].id } == rows) );  // Rewritten in place

  show( "other.n42", {1} );
  load( state );
  BOOST_CHECK_EQUAL( m_interspec->nonDisplayedFiles().size(), 2 );
}//TwoCopiesOfAFileAsOtherFiles


// ---------------------------------------------------------------------------------------------
//  Exporting saved states to a package, and importing them (UserStatePackage)
// ---------------------------------------------------------------------------------------------
namespace
{
  /** Unzips a package into a new temporary folder, and returns the folder. */
  string unzip_to_temp( const string &zip_data, const string &tag )
  {
    const string dir = SpecUtils::append_path( SpecUtils::temp_dir(),
                                               "StatePkgTest_" + tag + "_" + UserLibrary::newUuid().substr( 0, 8 ) );
    std::filesystem::remove_all( dir );
    std::filesystem::create_directories( dir );

    std::istringstream in( zip_data );
    const ZipArchive::FilenameToZipHeaderMap entries = ZipArchive::open_zip_file( in );
    ZipArchive::ExtractionLimits limits;
    limits.max_uncompressed_bytes = 64*1024*1024;
    limits.max_compression_ratio = 5000;
    for( const auto &entry : entries )
    {
      const string path = SpecUtils::append_path( dir, entry.first );
      std::filesystem::create_directories( SpecUtils::parent_path( path ) );
      std::ofstream out( path.c_str(), ios::out | ios::binary | ios::trunc );
      ZipArchive::read_file_from_zip( in, entry.second, out, limits );
    }
    return dir;
  }//unzip_to_temp(...)


  string read_text_file( const string &path )
  {
    std::ifstream in( path.c_str(), ios::in | ios::binary );
    std::ostringstream strm;
    strm << in.rdbuf();
    return strm.str();
  }


  void write_text_file( const string &path, const string &contents )
  {
    std::ofstream out( path.c_str(), ios::out | ios::binary | ios::trunc );
    out << contents;
    BOOST_REQUIRE( out.good() );
  }


  /** A "state.xml" without its <Provenance> line (which an import adds to). */
  string without_provenance( const string &xml )
  {
    string answer;
    std::istringstream input( xml );
    for( string line; std::getline( input, line ); )
    {
      if( line.find( "<Provenance" ) == string::npos )
        answer += line + "\n";
    }
    return answer;
  }//without_provenance(...)

  /** Checks two states' package files (state.xml - every exported column, of the state and its spectrum
   files - and the spectra) are identical; `ignoreProvenance` for an imported copy of a state.
   */
  void check_same_package_files( const UserStatePackage::StateFiles &lhs, const UserStatePackage::StateFiles &rhs,
                                 const bool ignoreProvenance = false )
  {
    BOOST_CHECK_EQUAL( lhs.name, rhs.name );
    BOOST_REQUIRE_EQUAL( lhs.files.size(), rhs.files.size() );
    for( size_t i = 0; i < lhs.files.size(); ++i )
    {
      BOOST_CHECK_EQUAL( lhs.files[i].first, rhs.files[i].first );
      BOOST_REQUIRE( lhs.files[i].second && rhs.files[i].second );
      const bool is_xml = SpecUtils::iends_with( lhs.files[i].first, ".xml" );
      const string lhs_contents = (is_xml && ignoreProvenance) ? without_provenance( *lhs.files[i].second ) : *lhs.files[i].second;
      const string rhs_contents = (is_xml && ignoreProvenance) ? without_provenance( *rhs.files[i].second ) : *rhs.files[i].second;
      BOOST_CHECK_MESSAGE( lhs_contents == rhs_contents, "Contents of '" << lhs.files[i].first << "' differ" );
      if( is_xml && (lhs_contents != rhs_contents) )
        BOOST_TEST_MESSAGE( "Was:\n" << lhs_contents << "\nNow:\n" << rhs_contents );
    }
  }//check_same_package_files(...)


  /** The events of a states provenance (`UserState::provenance`); empty if it has none. */
  nlohmann::json provenance_of( DataBaseUtils::DbSession &dbsession, const long long stateId )
  {
    DataBaseUtils::DbTransaction transaction( dbsession );
    const Wt::Dbo::ptr<UserState> state = dbsession.session()->find<UserState>().where( "id = ?" ).bind( stateId ).resultValue();
    transaction.commit();
    BOOST_REQUIRE( state );
    return state->provenance.empty() ? nlohmann::json::array() : nlohmann::json::parse( state->provenance );
  }//provenance_of(...)
}//namespace


// A state, with its tag and auto-saved work, exported and imported again, is the same in every field
//  "state.xml" carries (and its spectra are byte-for-byte the same), and loads the same.
BOOST_FIXTURE_TEST_CASE( ExportImportRoundTrip, StateFixture )
{
  const shared_ptr<SpecMeas> meas = show( "fore_and_back.n42", {1, 2} );
  m_interspec->setSpectrum( meas, {3}, SpecUtils::SpectrumType::Background, {} );
  show( "second.n42", {2, 3}, SpecUtils::SpectrumType::SecondForeground );
  addPeak( 554.3 );

  // XML-special and non-ASCII characters, and a multi-line description.
  const string name = "Round <trip> & \"quotes\" \xC3\xA9";
  const long long int state = storeAs( name );
  {
    std::shared_ptr<DataBaseUtils::DbSession> sql = m_interspec->sql();
    DataBaseUtils::DbTransaction transaction( *sql );
    stateById( state ).modify()->description = Wt::WString::fromUTF8( "Line one\n  line two & <three>" );
    transaction.commit();
  }

  addPeak( 776.5 );
  tag( "Tag one" );
  addPeak( 619.1 );
  m_interspec->saveStateAtForegroundChange( false );  //auto-saved work

  const DbSnapshot before = snapshot();
  check_invariants( before );
  BOOST_REQUIRE_EQUAL( before.children( state, UserState::kUserSaved ).size(), 1 );
  BOOST_REQUIRE_EQUAL( before.children( state, UserState::kUserStateAutoSavedWork ).size(), 1 );

  const long long user_id = m_interspec->user().id();
  DataBaseUtils::DbSession dbsession;

  // Sizes: the state carries its own, its tag's, and its auto-saved work's spectra.
  {
    DataBaseUtils::DbTransaction transaction( dbsession );
    const map<long long,size_t> file_bytes = UserStatePackage::spectrumFileBytes( *dbsession.session(), user_id );
    const map<long long,size_t> state_bytes = UserStatePackage::stateBytes( *dbsession.session(), user_id, file_bytes );
    transaction.commit();
    BOOST_REQUIRE( state_bytes.count( state ) );
    const UserStatePackage::StateFiles files = UserStatePackage::stateFiles( dbsession, user_id, state );
    size_t spectra_bytes = 0;
    for( const auto &f : files.files )
      spectra_bytes += SpecUtils::iends_with( f.first, ".n42" ) ? (f.second->size() + 1) : 0;  //the database copy is null-terminated
    BOOST_CHECK_EQUAL( state_bytes.at( state ), spectra_bytes );
  }

  std::ostringstream zip;
  BOOST_REQUIRE_NO_THROW( UserStatePackage::writePackage( dbsession, user_id, { state }, zip ) );

  const string dir = unzip_to_temp( zip.str(), "roundtrip" );
  BOOST_REQUIRE( SpecUtils::is_file( SpecUtils::append_path( dir, UserLibrary::ManifestFileName ) ) );
  const UserLibrary::Manifest manifest
                  = UserLibrary::Manifest::fromJson( read_text_file( SpecUtils::append_path( dir, UserLibrary::ManifestFileName ) ) );
  BOOST_REQUIRE_EQUAL( manifest.items.size(), 1 );
  BOOST_CHECK_EQUAL( manifest.items[0].type, UserStatePackage::TypeId );
  BOOST_CHECK_EQUAL( manifest.name, name );

  const string folder = SpecUtils::append_path( dir, manifest.items[0].path );
  UserLibrary::FoundItem found;
  found.path = folder;
  found.isFolder = true;
  BOOST_CHECK_EQUAL( UserLibrary::sha256OfItem( found ), manifest.items[0].sha256 );

  UserStatePackage::StateInfo info;
  BOOST_REQUIRE_NO_THROW( info = UserStatePackage::readStateFolder( folder, true ) );
  BOOST_CHECK_EQUAL( info.state.name.toUTF8(), name );
  BOOST_CHECK_EQUAL( info.state.description.toUTF8(), "Line one\n  line two & <three>" );
  BOOST_CHECK_EQUAL( info.foregroundFile, info.backgroundFile );  //the same file, in both roles, written once
  BOOST_CHECK_EQUAL( info.files.size(), 2 );
  BOOST_REQUIRE_EQUAL( info.children.size(), 2 );
  BOOST_CHECK( info.children[0].state.stateType == UserState::kUserSaved );
  BOOST_CHECK_EQUAL( info.children[0].state.name.toUTF8(), "Tag one" );
  BOOST_CHECK( info.children[1].state.stateType == UserState::kUserStateAutoSavedWork );

  {
    DataBaseUtils::DbTransaction transaction( dbsession );
    BOOST_CHECK( UserStatePackage::findLocalCopy( info, *dbsession.session(), user_id ).changes
                 == UserStatePackage::LocalCopy::Changes::Same );
    transaction.commit();
  }

  const UserStatePackage::StateFiles original = UserStatePackage::stateFiles( dbsession, user_id, state );

  BOOST_CHECK( info.state.provenance.empty() );  //made here

  UserStatePackage::ImportSource source;
  source.packageFile = "roundtrip.state.ispkg";
  source.packageId = manifest.id;
  source.packageName = manifest.name;
  source.packageSha256 = "0123abcd";
  source.packageCreated = manifest.created;
  source.packageCreatedWith = manifest.createdWith;

  vector<long long> imported;
  BOOST_REQUIRE_NO_THROW( imported = UserStatePackage::importStates( { info }, dbsession, user_id, "test-session", source ) );
  BOOST_REQUIRE_EQUAL( imported.size(), 1 );
  BOOST_CHECK( imported[0] != state );

  const DbSnapshot after = snapshot();
  check_invariants( after );
  BOOST_CHECK_EQUAL( after.children( imported[0], UserState::kUserSaved ).size(), 1 );
  BOOST_CHECK_EQUAL( after.children( imported[0], UserState::kUserStateAutoSavedWork ).size(), 1 );
  BOOST_CHECK_EQUAL( after.states.size(), 2*before.states.size() );

  // The original is untouched, and every exported field (bar provenance), and every spectrum, of the copy is
  //  the same.
  check_same_package_files( original, UserStatePackage::stateFiles( dbsession, user_id, state ) );
  check_same_package_files( original, UserStatePackage::stateFiles( dbsession, user_id, imported[0] ), true );

  // The copy, and its tag and auto-saved work, record where they came from; the original records nothing.
  BOOST_CHECK( provenance_of( dbsession, state ).empty() );
  vector<long long> imported_states{ imported[0] };
  for( const StateRow &kid : after.children( imported[0], UserState::kUserSaved ) )
    imported_states.push_back( kid.id );
  for( const StateRow &kid : after.children( imported[0], UserState::kUserStateAutoSavedWork ) )
    imported_states.push_back( kid.id );
  BOOST_REQUIRE_EQUAL( imported_states.size(), 3 );
  for( const long long id : imported_states )
  {
    const nlohmann::json events = provenance_of( dbsession, id );
    BOOST_REQUIRE_EQUAL( events.size(), 1 );
    BOOST_CHECK_EQUAL( events[0].value( "event", "" ), "imported" );
    BOOST_CHECK_EQUAL( events[0].value( "package_file", "" ), "roundtrip.state.ispkg" );
    BOOST_CHECK_EQUAL( events[0].value( "package_id", "" ), manifest.id );
    BOOST_CHECK_EQUAL( events[0].value( "package_name", "" ), name );
    BOOST_CHECK_EQUAL( events[0].value( "package_sha256", "" ), "0123abcd" );
    BOOST_CHECK_EQUAL( events[0].value( "exported_utc", "" ), manifest.created );
    BOOST_CHECK_EQUAL( events[0].value( "exported_with", "" ), manifest.createdWith );
    BOOST_CHECK( !events[0].value( "imported_with", "" ).empty() );
    BOOST_CHECK( !events[0].value( "utc", "" ).empty() );
  }

  // Exported again, the provenance goes along, and importing that adds to it.
  {
    std::ostringstream zip2;
    BOOST_REQUIRE_NO_THROW( UserStatePackage::writePackage( dbsession, user_id, { imported[0] }, zip2 ) );
    const string dir2 = unzip_to_temp( zip2.str(), "roundtrip2" );
    const UserLibrary::Manifest manifest2
                  = UserLibrary::Manifest::fromJson( read_text_file( SpecUtils::append_path( dir2, UserLibrary::ManifestFileName ) ) );
    BOOST_REQUIRE_EQUAL( manifest2.items.size(), 1 );
    const UserStatePackage::StateInfo info2
                  = UserStatePackage::readStateFolder( SpecUtils::append_path( dir2, manifest2.items[0].path ), true );
    BOOST_CHECK_EQUAL( nlohmann::json::parse( info2.state.provenance ), provenance_of( dbsession, imported[0] ) );

    const vector<long long> again = UserStatePackage::importStates( { info2 }, dbsession, user_id, "test-session" );
    BOOST_REQUIRE_EQUAL( again.size(), 1 );
    const nlohmann::json events = provenance_of( dbsession, again[0] );
    BOOST_REQUIRE_EQUAL( events.size(), 2 );
    BOOST_CHECK_EQUAL( events[0].value( "package_file", "" ), "roundtrip.state.ispkg" );
    BOOST_CHECK_EQUAL( events[1].value( "event", "" ), "imported" );

    {
      std::shared_ptr<DataBaseUtils::DbSession> sql = m_interspec->sql();
      DataBaseUtils::DbTransaction transaction( *sql );
      UserState::removeFromDatabase( stateById( again[0] ), *sql );
      transaction.commit();
    }
    std::filesystem::remove_all( dir2 );
  }

  // And it loads the same.
  load( state );
  const set<int> fg = m_interspec->displayedSamples( SpecUtils::SpectrumType::Foreground );
  const set<int> bg = m_interspec->displayedSamples( SpecUtils::SpectrumType::Background );
  const set<int> sec = m_interspec->displayedSamples( SpecUtils::SpectrumType::SecondForeground );
  const size_t npeak = npeaks();
  BOOST_CHECK_EQUAL( npeak, 1 );

  load( imported[0] );
  BOOST_CHECK( m_interspec->displayedSamples( SpecUtils::SpectrumType::Foreground ) == fg );
  BOOST_CHECK( m_interspec->displayedSamples( SpecUtils::SpectrumType::Background ) == bg );
  BOOST_CHECK( m_interspec->displayedSamples( SpecUtils::SpectrumType::SecondForeground ) == sec );
  BOOST_CHECK_EQUAL( npeaks(), npeak );
  BOOST_CHECK_EQUAL( link(), imported[0] );
  BOOST_CHECK_EQUAL( foreground()->filename(), "fore_and_back.n42" );

  check_invariants( snapshot() );
  std::filesystem::remove_all( dir );
}//ExportImportRoundTrip


// A states other files (and those of its tag) are exported, and imported back as other files.
BOOST_FIXTURE_TEST_CASE( ExportImportRoundTripWithOtherFiles, StateFixture )
{
  show( "fore.n42", {1} );
  const long long int state = storeAs( "Group", { open( "effA.n42" ), open( "effB.n42" ) } );
  tag( "Tag" );

  const long long user_id = m_interspec->user().id();
  DataBaseUtils::DbSession dbsession;

  // The sizes include the other files
  {
    DataBaseUtils::DbTransaction transaction( dbsession );
    const map<long long,size_t> file_bytes = UserStatePackage::spectrumFileBytes( *dbsession.session(), user_id );
    const map<long long,size_t> state_bytes = UserStatePackage::stateBytes( *dbsession.session(), user_id, file_bytes );
    transaction.commit();
    const UserStatePackage::StateFiles files = UserStatePackage::stateFiles( dbsession, user_id, state );
    size_t spectra_bytes = 0, num_spectra = 0;
    for( const auto &f : files.files )
    {
      if( SpecUtils::iends_with( f.first, ".n42" ) )
      {
        spectra_bytes += f.second->size() + 1;  //the database copy is null-terminated
        num_spectra += 1;
      }
    }//for( const auto &f : files.files )
    BOOST_CHECK_EQUAL( num_spectra, 6 );  //3 for the state, and 3 for its tag
    BOOST_REQUIRE( state_bytes.count( state ) );
    BOOST_CHECK_EQUAL( state_bytes.at( state ), spectra_bytes );
  }

  std::ostringstream zip;
  BOOST_REQUIRE_NO_THROW( UserStatePackage::writePackage( dbsession, user_id, { state }, zip ) );
  const string dir = unzip_to_temp( zip.str(), "otherfiles" );
  const UserLibrary::Manifest manifest
                  = UserLibrary::Manifest::fromJson( read_text_file( SpecUtils::append_path( dir, UserLibrary::ManifestFileName ) ) );
  BOOST_REQUIRE_EQUAL( manifest.items.size(), 1 );
  const string folder = SpecUtils::append_path( dir, manifest.items[0].path );

  UserStatePackage::StateInfo info;
  BOOST_REQUIRE_NO_THROW( info = UserStatePackage::readStateFolder( folder, true ) );
  BOOST_CHECK_EQUAL( info.files.size(), 3 );
  BOOST_CHECK_EQUAL( info.otherFiles.size(), 2 );
  BOOST_REQUIRE_EQUAL( info.children.size(), 1 );
  BOOST_CHECK_EQUAL( info.children[0].otherFiles.size(), 2 );

  UserStatePackage::ImportSource source;
  source.packageFile = "otherfiles.state.ispkg";
  source.packageId = manifest.id;
  source.packageName = manifest.name;
  vector<long long> imported;
  BOOST_REQUIRE_NO_THROW( imported = UserStatePackage::importStates( { info }, dbsession, user_id, "test-session", source ) );
  BOOST_REQUIRE_EQUAL( imported.size(), 1 );

  const DbSnapshot snap = snapshot();
  check_invariants( snap );
  BOOST_CHECK( (snap.otherFileUuids( imported[0] ) == set<string>{ "effA.n42-uuid", "effB.n42-uuid" }) );
  const vector<StateRow> tags = snap.children( imported[0], UserState::kUserSaved );
  BOOST_REQUIRE_EQUAL( tags.size(), 1 );
  BOOST_CHECK_EQUAL( snap.otherFiles( tags[0].id ).size(), 2 );
  check_same_package_files( UserStatePackage::stateFiles( dbsession, user_id, state ),
                            UserStatePackage::stateFiles( dbsession, user_id, imported[0] ), true );

  // Loading the imported copy brings back its other files
  show( "other.n42", {1} );
  load( imported[0] );
  BOOST_CHECK_EQUAL( link(), imported[0] );
  BOOST_CHECK( (nonDisplayedUuids() == set<string>{ "effA.n42-uuid", "effB.n42-uuid" }) );

  std::filesystem::remove_all( dir );
}//ExportImportRoundTripWithOtherFiles


// Whether the user already has a state is by name and times; removing the original makes it new again.
BOOST_FIXTURE_TEST_CASE( ImportDetectsAlreadyPresent, StateFixture )
{
  show( "fore.n42", {1} );
  const long long int state = storeAs( "Already" );
  show( "other.n42", {1} );
  const long long int other = storeAs( "Other" );

  const long long user_id = m_interspec->user().id();
  DataBaseUtils::DbSession dbsession;

  std::ostringstream zip;
  UserStatePackage::writePackage( dbsession, user_id, { state, other }, zip );
  const string dir = unzip_to_temp( zip.str(), "already" );
  const UserLibrary::Manifest manifest
                  = UserLibrary::Manifest::fromJson( read_text_file( SpecUtils::append_path( dir, UserLibrary::ManifestFileName ) ) );
  BOOST_REQUIRE_EQUAL( manifest.items.size(), 2 );

  // One state's package is named after it; several states' after the date.
  BOOST_CHECK_EQUAL( UserStatePackage::packageFileName( { "Already" } ), "Already.state.ispkg" );
  const string several = UserStatePackage::packageFileName( { "Already", "Other" } );
  BOOST_CHECK_MESSAGE( SpecUtils::starts_with( several, "user_states_" ) && SpecUtils::iends_with( several, "_InterSpec.ispkg" )
                       && (several.size() == string( "user_states_20261124_InterSpec.ispkg" ).size()),
                       "Unexpected package name '" << several << "'" );

  const UserStatePackage::StateInfo info
                  = UserStatePackage::readStateFolder( SpecUtils::append_path( dir, manifest.items[0].path ), true );
  BOOST_REQUIRE_EQUAL( info.state.name.toUTF8(), "Already" );

  using Changes = UserStatePackage::LocalCopy::Changes;
  const auto copy_of = [&]( const UserStatePackage::StateInfo &incoming ){
    DataBaseUtils::DbTransaction transaction( dbsession );
    const UserStatePackage::LocalCopy copy = UserStatePackage::findLocalCopy( incoming, *dbsession.session(), user_id );
    transaction.commit();
    return copy;
  };

  // A copy is found by when it was made, whatever it is called (in the package, or here).
  UserStatePackage::StateInfo renamed = info;
  renamed.state.name = "Renamed";
  BOOST_CHECK( copy_of( info ).changes == Changes::Same );
  BOOST_CHECK_EQUAL( copy_of( info ).localId, state );
  BOOST_CHECK( copy_of( renamed ).changes == Changes::Same );
  BOOST_CHECK_EQUAL( copy_of( renamed ).localName, "Already" );

  // ... but not one made at another time, even of the same name.
  UserStatePackage::StateInfo other_time = info;
  other_time.state.creationTime = info.state.creationTime.addSecs( 60 );
  BOOST_CHECK( copy_of( other_time ).changes == Changes::NoCopy );

  m_interspec->resetCurrentAppStateDbId();
  UserState::removeFromDatabase( stateById( state ), *m_interspec->sql() );
  BOOST_CHECK( copy_of( info ).changes == Changes::NoCopy );

  UserStatePackage::importStates( { info }, dbsession, user_id, "test-session" );
  BOOST_CHECK( copy_of( info ).changes == Changes::Same );

  check_invariants( snapshot() );
  std::filesystem::remove_all( dir );
}//ImportDetectsAlreadyPresent


// How a state being imported compares with the user's copy: the same, or which copy changed since they were
//  last the same (known from the saved time an import records), or which was saved later (when not known);
//  and tags only one copy has.
BOOST_FIXTURE_TEST_CASE( ImportComparesWithYourCopy, StateFixture )
{
  show( "fore.n42", {1} );
  addPeak( 554.3 );
  const long long int state = storeAs( "Mine" );
  tag( "Mine tag" );

  const long long user_id = m_interspec->user().id();
  DataBaseUtils::DbSession dbsession;

  std::ostringstream zip;
  UserStatePackage::writePackage( dbsession, user_id, { state }, zip );
  const string dir = unzip_to_temp( zip.str(), "copies" );
  const UserLibrary::Manifest manifest
                  = UserLibrary::Manifest::fromJson( read_text_file( SpecUtils::append_path( dir, UserLibrary::ManifestFileName ) ) );
  BOOST_REQUIRE_EQUAL( manifest.items.size(), 1 );
  const UserStatePackage::StateInfo incoming
                  = UserStatePackage::readStateFolder( SpecUtils::append_path( dir, manifest.items[0].path ), true );
  BOOST_REQUIRE_EQUAL( incoming.children.size(), 1 );
  const Wt::WDateTime t0 = incoming.state.serializeTime;
  BOOST_REQUIRE( t0.isValid() );

  using Changes = UserStatePackage::LocalCopy::Changes;
  const auto copy_of = [&]( const UserStatePackage::StateInfo &in ){
    DataBaseUtils::DbTransaction transaction( dbsession );
    const UserStatePackage::LocalCopy copy = UserStatePackage::findLocalCopy( in, *dbsession.session(), user_id );
    transaction.commit();
    return copy;
  };
  const auto set_local_saved = [&]( const Wt::WDateTime &t ){
    std::shared_ptr<DataBaseUtils::DbSession> sql = m_interspec->sql();
    DataBaseUtils::DbTransaction transaction( *sql );
    stateById( state ).modify()->serializeTime = t;
    transaction.commit();
  };
  // The provenance of a copy imported from here, when this state was saved at `saved`.
  const auto imported_when_saved = []( const Wt::WDateTime &saved ){
    string provenance;
    const auto tp = std::chrono::time_point_cast<std::chrono::microseconds>( saved.toTimePoint() );
    UserState::addProvenanceEvent( provenance, "imported", { { "state_saved_utc", SpecUtils::to_extended_iso_string( tp ) + "Z" } } );
    return provenance;
  };

  {
    const UserStatePackage::LocalCopy copy = copy_of( incoming );
    BOOST_CHECK( copy.changes == Changes::Same );
    BOOST_CHECK_EQUAL( copy.localId, state );
    BOOST_CHECK_EQUAL( copy.tagsOnlyIncoming + copy.tagsOnlyLocal, 0 );
  }

  // Saved at different times, with no record of when they were last the same: which was saved later.
  {
    UserStatePackage::StateInfo older = incoming, newer = incoming;
    older.state.serializeTime = t0.addSecs( -3600 );
    newer.state.serializeTime = t0.addSecs( 3600 );
    BOOST_CHECK( copy_of( older ).changes == Changes::Unknown );
    BOOST_CHECK( copy_of( older ).localSavedLater );
    BOOST_CHECK( copy_of( newer ).changes == Changes::Unknown );
    BOOST_CHECK( !copy_of( newer ).localSavedLater );
  }

  // The package's copy was imported from here when this state was saved at t0.
  {
    UserStatePackage::StateInfo theirs = incoming;
    theirs.state.provenance = imported_when_saved( t0 );
    BOOST_CHECK( copy_of( theirs ).changes == Changes::Same );

    theirs.state.serializeTime = t0.addSecs( 3600 );   // they changed it
    BOOST_CHECK( copy_of( theirs ).changes == Changes::Incoming );

    set_local_saved( t0.addSecs( 7200 ) );             // and so did we
    BOOST_CHECK( copy_of( theirs ).changes == Changes::Both );

    theirs.state.serializeTime = t0;                   // only we did
    BOOST_CHECK( copy_of( theirs ).changes == Changes::Local );
    set_local_saved( t0 );
  }

  // Tags only one copy has.
  {
    UserStatePackage::StateInfo more_tags = incoming;
    UserStatePackage::StateInfo extra = incoming.children[0];
    extra.state.creationTime = incoming.children[0].state.creationTime.addSecs( 600 );
    extra.state.name = "Their tag";
    more_tags.children.push_back( extra );
    const UserStatePackage::LocalCopy more = copy_of( more_tags );
    BOOST_CHECK_EQUAL( more.tagsOnlyIncoming, 1 );
    BOOST_CHECK_EQUAL( more.tagsOnlyLocal, 0 );
    BOOST_CHECK( more.changes == Changes::Incoming );

    UserStatePackage::StateInfo fewer_tags = incoming;
    fewer_tags.children.clear();
    const UserStatePackage::LocalCopy fewer = copy_of( fewer_tags );
    BOOST_CHECK_EQUAL( fewer.tagsOnlyLocal, 1 );
    BOOST_CHECK( fewer.changes == Changes::Local );
  }

  // Importing records when the state was saved, so the copies can be compared later; with two copies here,
  //  an exact one is the one compared with.
  {
    const vector<long long> imported = UserStatePackage::importStates( { incoming }, dbsession, user_id, "test-session" );
    BOOST_REQUIRE_EQUAL( imported.size(), 1 );
    const nlohmann::json events = provenance_of( dbsession, imported[0] );
    BOOST_REQUIRE_EQUAL( events.size(), 1 );
    const auto tp = std::chrono::time_point_cast<std::chrono::microseconds>( t0.toTimePoint() );
    BOOST_CHECK_EQUAL( events[0].value( "state_saved_utc", "" ), SpecUtils::to_extended_iso_string( tp ) + "Z" );

    set_local_saved( t0.addSecs( 3600 ) );  // the original changes; the imported copy is still the same
    const UserStatePackage::LocalCopy copy = copy_of( incoming );
    BOOST_CHECK( copy.changes == Changes::Same );
    BOOST_CHECK_EQUAL( copy.localId, imported[0] );

    // Without the exact copy, the original is compared with - and the import record says it changed.
    {
      std::shared_ptr<DataBaseUtils::DbSession> sql = m_interspec->sql();
      DataBaseUtils::DbTransaction transaction( *sql );
      UserState::removeFromDatabase( stateById( imported[0] ), *sql );
      transaction.commit();
    }
    UserStatePackage::StateInfo theirs = incoming;
    theirs.state.provenance = imported_when_saved( t0 );
    BOOST_CHECK( copy_of( theirs ).changes == Changes::Local );
  }

  check_invariants( snapshot() );
  std::filesystem::remove_all( dir );
}//ImportComparesWithYourCopy


// Each state of an import is added in a transaction of its own; if one fails, those already added are removed,
//  so a failed import adds nothing.
BOOST_FIXTURE_TEST_CASE( FailedImportAddsNothing, StateFixture )
{
  show( "fore.n42", {1} );
  addPeak( 554.3 );
  const long long int state = storeAs( "Good" );
  tag( "Good tag" );

  const long long user_id = m_interspec->user().id();
  DataBaseUtils::DbSession dbsession;

  std::ostringstream zip;
  UserStatePackage::writePackage( dbsession, user_id, { state }, zip );
  const string dir = unzip_to_temp( zip.str(), "failed_import" );
  const UserLibrary::Manifest manifest
                  = UserLibrary::Manifest::fromJson( read_text_file( SpecUtils::append_path( dir, UserLibrary::ManifestFileName ) ) );
  BOOST_REQUIRE_EQUAL( manifest.items.size(), 1 );
  const string folder = SpecUtils::append_path( dir, manifest.items[0].path );
  const UserStatePackage::StateInfo good = UserStatePackage::readStateFolder( folder, true );

  UserStatePackage::StateInfo broken = good;
  BOOST_REQUIRE( !broken.files.empty() );
  broken.files[0].data.reset();  // as if it could not be read

  const DbSnapshot before = snapshot();
  BOOST_CHECK_THROW( UserStatePackage::importStates( { good, good, broken }, dbsession, user_id, "test-session" ),
                     std::exception );
  DbSnapshot after = snapshot();
  BOOST_CHECK_EQUAL( after.states.size(), before.states.size() );
  BOOST_CHECK_EQUAL( after.files.size(), before.files.size() );
  check_invariants( after );

  // The same reading the folders one at a time (as the import dialog does): the second is not there.
  BOOST_CHECK_THROW( UserStatePackage::importStateFolders( { folder, SpecUtils::append_path( dir, "app_states/missing" ) },
                                                           dbsession, user_id, "test-session" ), std::exception );
  after = snapshot();
  BOOST_CHECK_EQUAL( after.states.size(), before.states.size() );
  BOOST_CHECK_EQUAL( after.files.size(), before.files.size() );

  // And one that works, adds it.
  vector<long long> added;
  BOOST_REQUIRE_NO_THROW( added = UserStatePackage::importStateFolders( { folder }, dbsession, user_id, "test-session" ) );
  BOOST_CHECK_EQUAL( added.size(), 1 );
  after = snapshot();
  BOOST_CHECK_EQUAL( after.topLevelUserStates().size(), before.topLevelUserStates().size() + 1 );
  check_invariants( after );

  std::filesystem::remove_all( dir );
}//FailedImportAddsNothing


// Every database column of a state, and of its spectrum files, is either carried by "state.xml", or
//  deliberately left out - so a column added later (a new DB_SCHEMA_VERSION) can not be silently dropped
//  from exports.
BOOST_AUTO_TEST_CASE( ExportedFieldsCoverSchema )
{
  set_test_data_dir();

  DataBaseUtils::DbSession probe;
  DataBaseUtils::DbTransaction transaction( probe );

  const auto check_columns = []( const vector<Wt::Dbo::FieldInfo> &fields, const vector<string> &exported,
                                 const vector<string> &not_exported, const char *table ){
    set<string> known( begin(exported), end(exported) );
    known.insert( begin(not_exported), end(not_exported) );
    set<string> columns;
    for( const Wt::Dbo::FieldInfo &f : fields )
    {
      columns.insert( f.name() );
      BOOST_CHECK_MESSAGE( known.count( f.name() ), table << " column '" << f.name()
                           << "' is neither exported nor listed as not exported (UserStatePackage)" );
    }
    for( const string &c : exported )
      BOOST_CHECK_MESSAGE( columns.count( c ), table << " has no column '" << c << "'" );
  };

  vector<Wt::Dbo::FieldInfo> state_fields, file_fields;
  Wt::Dbo::query_result_traits<Wt::Dbo::ptr<UserState>>::getFields( *probe.session(), nullptr, state_fields );
  Wt::Dbo::query_result_traits<Wt::Dbo::ptr<UserFileInDb>>::getFields( *probe.session(), nullptr, file_fields );
  BOOST_REQUIRE( !state_fields.empty() && !file_fields.empty() );
  check_columns( state_fields, UserStatePackage::stateColumnsExported(), UserStatePackage::stateColumnsNotExported(), "UserState" );
  check_columns( file_fields, UserStatePackage::fileColumnsExported(), UserStatePackage::fileColumnsNotExported(), "UserFileInDb" );
  transaction.commit();

  // "state.xml" really has an element for each exported column.
  UserStatePackage::StateInfo info;
  info.state.stateType = UserState::kUserSaved;
  UserStatePackage::SpectrumFile file, other;
  file.path = "spectra/a.n42";
  other.path = "spectra/b.n42";
  info.files.push_back( file );
  info.files.push_back( other );
  info.foregroundFile = info.backgroundFile = info.secondForegroundFile = file.path;
  info.otherFiles.push_back( other.path );
  const string xml = UserStatePackage::toStateXml( info );
  BOOST_CHECK( xml.find( "<OtherFile>spectra/b.n42</OtherFile>" ) != string::npos );
  for( const string &c : UserStatePackage::stateColumnsExported() )
  {
    const string elem = SpecUtils::iends_with( c, "Id" ) ? c.substr( 0, c.size() - 2 ) + "File" : c;  //ForegroundId -> ForegroundFile
    BOOST_CHECK_MESSAGE( (xml.find( "<" + elem + ">" ) != string::npos) || (xml.find( "<" + elem + "/>" ) != string::npos),
                         "state.xml has no <" << elem << ">" );
  }
  for( const string &c : UserStatePackage::fileColumnsExported() )
    BOOST_CHECK_MESSAGE( (xml.find( "<" + c + ">" ) != string::npos) || (xml.find( "<" + c + "/>" ) != string::npos),
                         "state.xml has no <" << c << "> for a spectrum file" );

  // And reads back to the same.
  const UserStatePackage::StateInfo back = UserStatePackage::fromStateXml( xml );
  BOOST_CHECK_EQUAL( UserStatePackage::toStateXml( back ), xml );
  BOOST_CHECK( (back.otherFiles == vector<string>{ other.path }) );
}//ExportedFieldsCoverSchema


// A package of states goes through the same checking and unpacking as any package (as when dropped onto
//  InterSpec): its states validate (with matching hashes), are added to the database, and nothing of them
//  is installed as files; other items in the same package install as usual.  Bad state folders are caught.
BOOST_FIXTURE_TEST_CASE( StatePackageThroughUserLibrary, StateFixture )
{
  string previous_user_dir;
  try
  {
    previous_user_dir = InterSpec::writableDataDirectory();
  }catch( std::exception & )
  {
  }

  const string user_dir = SpecUtils::append_path( SpecUtils::temp_dir(), "StatePkgUser_" + UserLibrary::newUuid().substr( 0, 8 ) );
  std::filesystem::create_directories( user_dir );
  InterSpec::setWritableDataDirectory( user_dir );
  UserLibrary::notifyChanged();
  BOOST_REQUIRE( UserLibrary::available() );

  show( "fore.n42", {1, 2} );
  addPeak( 554.3 );
  const long long int state = storeAs( "Through the library" );
  tag( "A tag" );

  const long long user_id = m_interspec->user().id();
  DataBaseUtils::DbSession dbsession;

  // 1) As exported from the "Previous..." window.
  {
    const string pkg = SpecUtils::append_path( user_dir, "exported" + string( UserStatePackage::FileExtension ) );
    {
      std::ofstream out( pkg.c_str(), ios::out | ios::binary | ios::trunc );
      UserStatePackage::writePackage( dbsession, user_id, { state }, out );
    }
    BOOST_CHECK( UserLibraryPackage::looksLikePackage( SpecUtils::filename( pkg ), pkg ) );

    const shared_ptr<UserLibraryPackage::Inspection> insp = UserLibraryPackage::inspect( pkg, SpecUtils::filename( pkg ) );
    BOOST_REQUIRE( insp );
    BOOST_REQUIRE_MESSAGE( insp->error.empty(), insp->error );
    BOOST_REQUIRE_EQUAL( insp->items.size(), 1 );
    const UserLibraryPackage::IncomingItem &item = insp->items[0];
    BOOST_CHECK_EQUAL( item.typeId, UserStatePackage::TypeId );
    BOOST_CHECK( item.validation.status == UserLibrary::Status::Ok );
    BOOST_CHECK( !item.hashMismatch );
    BOOST_CHECK( item.state == UserLibraryPackage::ItemState::New );
    BOOST_CHECK( insp->skipped.empty() );

    const UserStatePackage::StateInfo info = UserStatePackage::readStateFolder( item.found.path, true );
    UserStatePackage::importStates( { info }, dbsession, user_id, "test-session" );

    const string item_path = item.found.path;  //`removeDatabaseItems(...)` replaces the list `item` is in
    BOOST_CHECK( !UserLibraryPackage::removeDatabaseItems( *insp ) );  //nothing else to install
    BOOST_CHECK( !SpecUtils::is_directory( item_path ) );
    UserLibraryPackage::discard( *insp );
    BOOST_CHECK( UserLibrary::installedPackages().empty() );
    BOOST_CHECK( UserLibrary::items( UserStatePackage::TypeId, true ).empty() );
  }

  // 2) Made on the Packages window's "Create" page, along with a colour theme.
  {
    UserLibraryPackage::CreateRequest request;
    request.manifest.name = "States and a theme";
    request.manifest.version = "1";

    const UserStatePackage::StateFiles files = UserStatePackage::stateFiles( dbsession, user_id, state );
    UserLibraryPackage::CreateItem state_item;
    state_item.item.typeId = UserStatePackage::TypeId;
    state_item.item.source.kind = UserLibrary::SourceKind::User;
    state_item.item.names.push_back( files.name );
    state_item.generatedName = files.folderName;
    state_item.generatedFiles = files.files;
    state_item.sourceKey = "database-state:" + std::to_string( state );
    request.items.push_back( state_item );

    UserLibraryPackage::CreateItem theme_item;
    theme_item.item.typeId = "color_theme";
    theme_item.item.source.kind = UserLibrary::SourceKind::User;
    theme_item.item.names.push_back( "Test Theme" );
    theme_item.generatedName = "Test Theme.json";
    theme_item.generatedData = make_shared<const string>( R"({"name":"Test Theme","description":"","spectrum":{}})" );
    theme_item.sourceKey = "database-theme:1";
    request.items.push_back( theme_item );

    for( const UserLibraryPackage::PreflightIssue &issue : UserLibraryPackage::preflight( request ) )
      BOOST_CHECK_MESSAGE( !issue.blocking, "Blocking preflight issue: " << issue.message );

    const string pkg = SpecUtils::append_path( user_dir, "created.ispkg" );
    {
      std::ofstream out( pkg.c_str(), ios::out | ios::binary | ios::trunc );
      UserLibraryPackage::create( request, out );
    }

    const shared_ptr<UserLibraryPackage::Inspection> insp = UserLibraryPackage::inspect( pkg, SpecUtils::filename( pkg ) );
    BOOST_REQUIRE( insp && insp->error.empty() );
    BOOST_REQUIRE_EQUAL( insp->items.size(), 2 );
    const UserLibraryPackage::IncomingItem *state_found = nullptr;
    for( const UserLibraryPackage::IncomingItem &item : insp->items )
      state_found = (item.typeId == UserStatePackage::TypeId) ? &item : state_found;
    BOOST_REQUIRE( state_found );
    BOOST_CHECK( state_found->validation.status == UserLibrary::Status::Ok );
    BOOST_CHECK( !state_found->hashMismatch );

    // The state goes to the database; the theme installs as a package that does not mention the state.
    BOOST_CHECK( UserLibraryPackage::removeDatabaseItems( *insp ) );
    BOOST_REQUIRE_EQUAL( insp->items.size(), 1 );
    BOOST_CHECK_EQUAL( insp->items[0].typeId, "color_theme" );
    BOOST_REQUIRE_NO_THROW( UserLibraryPackage::install( *insp, {} ) );

    const vector<UserLibrary::Package> installed = UserLibrary::installedPackages();
    BOOST_REQUIRE_EQUAL( installed.size(), 1 );
    BOOST_CHECK( !SpecUtils::is_directory( SpecUtils::append_path( installed[0].path, UserStatePackage::PackageFolder ) ) );
    for( const UserLibrary::ManifestItem &mi : installed[0].manifest.items )
      BOOST_CHECK_MESSAGE( mi.type != UserStatePackage::TypeId, "Installed manifest still lists " << mi.path );
    BOOST_CHECK( UserLibrary::items( UserStatePackage::TypeId, true ).empty() );
    UserLibraryPackage::uninstall( installed[0].id );
  }

  // 3) Bad state folders: written by a newer InterSpec, a path out of the folder, a missing spectrum.
  {
    const UserStatePackage::StateFiles files = UserStatePackage::stateFiles( dbsession, user_id, state );
    string state_xml;
    vector<pair<string,string>> entries;
    for( const auto &f : files.files )
    {
      if( f.first == UserStatePackage::StateFileName )
        state_xml = *f.second;
    }
    BOOST_REQUIRE( !state_xml.empty() );

    const auto make_package = [&]( const string &tag, const string &xml, const bool with_spectra ) -> string {
      const string pkg = SpecUtils::append_path( user_dir, tag + ".ispkg" );
      std::ofstream out( pkg.c_str(), ios::out | ios::binary | ios::trunc );
      ZipArchive::ZipWriter zip( out );
      zip.add_file( UserLibrary::ManifestFileName,
                    R"({"format_version":1,"id":")" + tag + R"(","name":")" + tag + R"(","version":"1"})" );
      for( const auto &f : files.files )
      {
        const string path = string( UserStatePackage::PackageFolder ) + "/s/" + f.first;
        if( f.first == UserStatePackage::StateFileName )
          zip.add_file( path, xml );
        else if( with_spectra || SpecUtils::istarts_with( f.first, "tags/" ) )
          zip.add_file( path, *f.second );
      }
      zip.finish();
      return pkg;
    };

    const auto status_of = [&]( const string &pkg ) -> UserLibrary::Status {
      const shared_ptr<UserLibraryPackage::Inspection> insp = UserLibraryPackage::inspect( pkg, SpecUtils::filename( pkg ) );
      BOOST_REQUIRE( insp && insp->error.empty() );
      BOOST_REQUIRE_EQUAL( insp->items.size(), 1 );
      const UserLibrary::Status status = insp->items[0].validation.status;
      UserLibraryPackage::discard( *insp );
      return status;
    };

    BOOST_CHECK( status_of( make_package( "good", state_xml, true ) ) == UserLibrary::Status::Ok );

    string newer = state_xml;
    SpecUtils::ireplace_all( newer, "InterSpecSavedState version=\"1\"", "InterSpecSavedState version=\"99\"" );
    BOOST_REQUIRE( newer != state_xml );
    BOOST_CHECK( status_of( make_package( "newer", newer, true ) ) == UserLibrary::Status::NeedsNewer );

    string escape = state_xml;
    const size_t pos = escape.find( "path=\"spectra/" );
    BOOST_REQUIRE( pos != string::npos );
    escape.replace( pos, 14, "path=\"../spectra/" );
    BOOST_CHECK( status_of( make_package( "escape", escape, true ) ) == UserLibrary::Status::Unreadable );

    BOOST_CHECK( status_of( make_package( "missing", state_xml, false ) ) == UserLibrary::Status::Unreadable );
  }

  m_interspec->resetCurrentAppStateDbId();
  if( !previous_user_dir.empty() )
    InterSpec::setWritableDataDirectory( previous_user_dir );
  UserLibrary::notifyChanged();
  std::filesystem::remove_all( user_dir );
}//StatePackageThroughUserLibrary


// Spectrum files that are not part of a state ("Spectra opened, but not explicitly stored"), exported and
//  imported again, are the same in every field "spectrum.xml" carries (and byte-for-byte the same spectra),
//  and are again not part of a state.
BOOST_FIXTURE_TEST_CASE( UnstoredSpectraExportImportRoundTrip, StateFixture )
{
  // XML-special and non-ASCII characters in the name.
  const string name_one = "loose <one> & \xC3\xA9.n42", name_two = "loose_two.n42";
  const long long int first = showAndSaveUnstored( name_one, 1 );
  const long long int second = showAndSaveUnstored( name_two, 2 );
  BOOST_REQUIRE( first != second );

  const DbSnapshot before = snapshot();
  check_invariants( before );
  BOOST_REQUIRE( before.files.count( first ) && before.files.count( second ) );
  BOOST_REQUIRE( !before.files.at( first ).partOfState && !before.files.at( second ).partOfState );

  const long long user_id = m_interspec->user().id();
  DataBaseUtils::DbSession dbsession;

  std::ostringstream zip;
  BOOST_REQUIRE_NO_THROW( UserStatePackage::writePackage( dbsession, user_id, {}, { first, second }, zip ) );

  const string dir = unzip_to_temp( zip.str(), "unstored" );
  const UserLibrary::Manifest manifest
                  = UserLibrary::Manifest::fromJson( read_text_file( SpecUtils::append_path( dir, UserLibrary::ManifestFileName ) ) );
  BOOST_REQUIRE_EQUAL( manifest.items.size(), 2 );
  BOOST_CHECK_EQUAL( manifest.name, "Spectra (2)" );

  vector<string> folders;
  for( const UserLibrary::ManifestItem &item : manifest.items )
  {
    BOOST_CHECK_EQUAL( item.type, UserStatePackage::SpectrumTypeId );
    BOOST_CHECK( SpecUtils::starts_with( item.path, (string( UserStatePackage::SpectrumPackageFolder ) + "/").c_str() ) );

    UserLibrary::FoundItem found;
    found.path = SpecUtils::append_path( dir, item.path );
    found.isFolder = true;
    BOOST_CHECK_EQUAL( UserLibrary::sha256OfItem( found ), item.sha256 );
    folders.push_back( found.path );
  }

  UserStatePackage::SpectrumFile file_one, file_two;
  BOOST_REQUIRE_NO_THROW( file_one = UserStatePackage::readSpectrumFolder( folders[0], true ) );
  BOOST_REQUIRE_NO_THROW( file_two = UserStatePackage::readSpectrumFolder( folders[1], true ) );
  BOOST_CHECK_EQUAL( file_one.info.filename, name_one );
  BOOST_CHECK_EQUAL( file_one.info.uuid, name_one + "-uuid" );
  BOOST_CHECK_EQUAL( file_two.info.filename, name_two );
  BOOST_REQUIRE( file_one.data && file_two.data );
  BOOST_CHECK_EQUAL( UserStatePackage::spectrumName( SpecUtils::append_path( folders[0], UserStatePackage::SpectrumFileName ) ),
                     name_one );

  // The XML form round-trips
  BOOST_CHECK_EQUAL( UserStatePackage::toSpectrumXml( UserStatePackage::fromSpectrumXml( UserStatePackage::toSpectrumXml( file_one ) ) ),
                     UserStatePackage::toSpectrumXml( file_one ) );

  const UserStatePackage::StateFiles original_one = UserStatePackage::spectrumFiles( dbsession, user_id, first );
  const UserStatePackage::StateFiles original_two = UserStatePackage::spectrumFiles( dbsession, user_id, second );
  BOOST_CHECK_EQUAL( original_one.name, name_one );

  vector<long long> imported;
  BOOST_REQUIRE_NO_THROW( imported = UserStatePackage::importSpectrumFolders( folders, dbsession, user_id ) );
  BOOST_REQUIRE_EQUAL( imported.size(), 2 );
  BOOST_CHECK( (imported[0] != first) && (imported[1] != second) && (imported[0] != imported[1]) );

  // New rows, again not part of any state; no state was added.
  const DbSnapshot after = snapshot();
  check_invariants( after );
  BOOST_CHECK_EQUAL( after.files.size(), before.files.size() + 2 );
  BOOST_CHECK_EQUAL( after.states.size(), before.states.size() );
  for( size_t i = 0; i < imported.size(); ++i )
  {
    BOOST_REQUIRE( after.files.count( imported[i] ) );
    const FileRow &row = after.files.at( imported[i] );
    BOOST_CHECK( !row.partOfState && !row.hasSnapshotParent && (row.otherOf < 0) );
    BOOST_CHECK_EQUAL( row.uuid, after.files.at( i ? second : first ).uuid );
    BOOST_CHECK_EQUAL( row.filename, i ? name_two : name_one );
  }
  BOOST_CHECK_EQUAL( after.numStandaloneFilesWithUuid( name_one + "-uuid" ), 2 );

  // The originals are untouched, and every exported field (including when it was last saved), and the
  //  spectrum, of each copy is the same.
  check_same_package_files( original_one, UserStatePackage::spectrumFiles( dbsession, user_id, first ) );
  check_same_package_files( original_one, UserStatePackage::spectrumFiles( dbsession, user_id, imported[0] ) );
  check_same_package_files( original_two, UserStatePackage::spectrumFiles( dbsession, user_id, imported[1] ) );

  // The copy has the work done on the original.
  {
    DataBaseUtils::DbTransaction transaction( dbsession );
    const Wt::Dbo::ptr<UserFileInDb> row = dbsession.session()->find<UserFileInDb>()
                                             .where( "id = ?" ).bind( imported[1] ).resultValue();
    BOOST_REQUIRE( row && !row->filedata.empty() );
    const shared_ptr<SpecMeas> meas = row->filedata.front()->decodeSpectrum();
    transaction.commit();
    BOOST_REQUIRE( meas );
    BOOST_REQUIRE( meas->peaks( {1} ) );
    BOOST_CHECK_EQUAL( meas->peaks( {1} )->size(), 2 );
  }

  // Exported with the originals: spectra of the same name each get a folder of their own, and a copy is
  //  the same item as its original.
  {
    std::ostringstream zip2;
    BOOST_REQUIRE_NO_THROW( UserStatePackage::writePackage( dbsession, user_id, {},
                                                            { first, second, imported[0], imported[1] }, zip2 ) );
    const string dir2 = unzip_to_temp( zip2.str(), "unstored2" );
    const UserLibrary::Manifest manifest2
                  = UserLibrary::Manifest::fromJson( read_text_file( SpecUtils::append_path( dir2, UserLibrary::ManifestFileName ) ) );
    BOOST_REQUIRE_EQUAL( manifest2.items.size(), 4 );
    set<string> paths;
    for( const UserLibrary::ManifestItem &item : manifest2.items )
    {
      paths.insert( UserLibrary::collisionKey( item.path ) );
      BOOST_CHECK_NO_THROW( UserStatePackage::readSpectrumFolder( SpecUtils::append_path( dir2, item.path ), true ) );
    }
    BOOST_CHECK_EQUAL( paths.size(), 4 );
    BOOST_CHECK_EQUAL( manifest2.items[0].sha256, manifest.items[0].sha256 );
    BOOST_CHECK_EQUAL( manifest2.items[2].sha256, manifest.items[0].sha256 );
    BOOST_CHECK_EQUAL( manifest2.items[3].sha256, manifest.items[1].sha256 );
    std::filesystem::remove_all( dir2 );
  }

  // If one can not be added, none is.
  BOOST_CHECK_THROW( UserStatePackage::importSpectrumFolders(
                       { folders[0], SpecUtils::append_path( dir, string( UserStatePackage::SpectrumPackageFolder ) + "/missing" ) },
                       dbsession, user_id ),
                     std::exception );
  BOOST_CHECK_EQUAL( snapshot().files.size(), after.files.size() );

  // One spectrum: the package, and its file, are named after it.
  {
    std::ostringstream zip3;
    BOOST_REQUIRE_NO_THROW( UserStatePackage::writePackage( dbsession, user_id, {}, { second }, zip3 ) );
    const string dir3 = unzip_to_temp( zip3.str(), "unstored3" );
    const UserLibrary::Manifest manifest3
                  = UserLibrary::Manifest::fromJson( read_text_file( SpecUtils::append_path( dir3, UserLibrary::ManifestFileName ) ) );
    BOOST_CHECK_EQUAL( manifest3.name, name_two );
    std::filesystem::remove_all( dir3 );
  }

  BOOST_CHECK_EQUAL( UserStatePackage::packageFileName( {}, { "Ba133.n42" } ), "Ba133.spectrum.ispkg" );
  const string several = UserStatePackage::packageFileName( {}, { "Ba133.n42", "Co60.spe" } );
  BOOST_CHECK_MESSAGE( SpecUtils::starts_with( several, "user_spectra_" ) && SpecUtils::iends_with( several, "_InterSpec.ispkg" ), several );
  const string mixed = UserStatePackage::packageFileName( { "A state" }, { "Ba133.n42" } );
  BOOST_CHECK_MESSAGE( SpecUtils::starts_with( mixed, "user_states_" ) && SpecUtils::iends_with( mixed, "_InterSpec.ispkg" ), mixed );

  std::filesystem::remove_all( dir );
}//UnstoredSpectraExportImportRoundTrip


// A spectrum file from a package is recognised as one the user already has - a spectrum, not part of a
//  state, made from the same file - and whether theirs was saved at the same time.
BOOST_FIXTURE_TEST_CASE( UnstoredSpectrumComparesWithYourCopy, StateFixture )
{
  const long long int mine = showAndSaveUnstored( "mine.n42", 1 );

  const long long user_id = m_interspec->user().id();
  DataBaseUtils::DbSession dbsession;

  std::ostringstream zip;
  UserStatePackage::writePackage( dbsession, user_id, {}, { mine }, zip );
  const string dir = unzip_to_temp( zip.str(), "unstored_copies" );
  const UserLibrary::Manifest manifest
                  = UserLibrary::Manifest::fromJson( read_text_file( SpecUtils::append_path( dir, UserLibrary::ManifestFileName ) ) );
  BOOST_REQUIRE_EQUAL( manifest.items.size(), 1 );
  const string folder = SpecUtils::append_path( dir, manifest.items[0].path );
  const UserStatePackage::SpectrumFile incoming = UserStatePackage::readSpectrumFolder( folder, false );

  const auto local_copy = [&]( const UserStatePackage::SpectrumFile &file ) -> UserStatePackage::LocalCopy {
    DataBaseUtils::DbTransaction transaction( dbsession );
    const UserStatePackage::LocalCopy copy = UserStatePackage::findLocalSpectrumCopy( file, *dbsession.session(), user_id );
    transaction.commit();
    return copy;
  };

  typedef UserStatePackage::LocalCopy::Changes Changes;

  // Just exported: the same.
  UserStatePackage::LocalCopy copy = local_copy( incoming );
  BOOST_CHECK( copy.changes == Changes::Same );
  BOOST_CHECK_EQUAL( copy.localId, mine );
  BOOST_CHECK_EQUAL( copy.localName, "mine.n42" );
  BOOST_CHECK( !copy.localSavedLater );

  // The user works on theirs some more: it was saved later.
  std::this_thread::sleep_for( std::chrono::milliseconds( 20 ) );
  addPeak( 776.5 );
  const shared_ptr<SpectraFileHeader> header = m_manager->model()->fileHeader( foreground() );
  BOOST_REQUIRE( header );
  header->saveToDatabase( foreground() );
  BOOST_REQUIRE( header->dbEntry() );
  BOOST_CHECK_EQUAL( header->dbEntry().id(), mine );

  copy = local_copy( incoming );
  BOOST_CHECK( copy.changes == Changes::Unknown );
  BOOST_CHECK( copy.localSavedLater );
  BOOST_CHECK_EQUAL( copy.localId, mine );

  // Imported anyway, it is another entry, and that exact copy is then the one found.
  const vector<long long> imported = UserStatePackage::importSpectrumFolders( { folder }, dbsession, user_id );
  BOOST_REQUIRE_EQUAL( imported.size(), 1 );
  copy = local_copy( incoming );
  BOOST_CHECK( copy.changes == Changes::Same );
  BOOST_CHECK_EQUAL( copy.localId, imported[0] );

  // A spectrum made from another file is not a copy; nor is one with no UUID.
  UserStatePackage::SpectrumFile other = incoming;
  other.info.uuid = "some-other-uuid";
  BOOST_CHECK( local_copy( other ).changes == Changes::NoCopy );
  other.info.uuid.clear();
  BOOST_CHECK( local_copy( other ).changes == Changes::NoCopy );

  // A saved state's file is not either: a state made from the same file is found through the state.
  show( "in_state.n42", {1} );
  addPeak( 554.3 );
  storeAs( "State of another file" );
  BOOST_REQUIRE_EQUAL( snapshot().numStandaloneFilesWithUuid( "in_state.n42-uuid" ), 0 );
  other.info.uuid = "in_state.n42-uuid";
  BOOST_CHECK( local_copy( other ).changes == Changes::NoCopy );

  std::filesystem::remove_all( dir );
}//UnstoredSpectrumComparesWithYourCopy


// Saving work on a saved state's copy of a spectrum file writes to that file's own spectrum that is not part of
//  a state (so working from a state does not keep adding rows) - but never to one imported from a package, which
//  holds work from elsewhere the user has not chosen to carry on from.
BOOST_FIXTURE_TEST_CASE( ImportedUnstoredSpectrumIsNotOverwritten, StateFixture )
{
  // Someone's work on a spectrum file (two peaks), as a package ...
  const long long int theirs = showAndSaveUnstored( "shared.n42", 2 );

  const long long user_id = m_interspec->user().id();
  DataBaseUtils::DbSession dbsession;

  std::ostringstream zip;
  UserStatePackage::writePackage( dbsession, user_id, {}, { theirs }, zip );
  const string dir = unzip_to_temp( zip.str(), "not_overwritten" );
  const UserLibrary::Manifest manifest
                  = UserLibrary::Manifest::fromJson( read_text_file( SpecUtils::append_path( dir, UserLibrary::ManifestFileName ) ) );
  BOOST_REQUIRE_EQUAL( manifest.items.size(), 1 );
  const string folder = SpecUtils::append_path( dir, manifest.items[0].path );

  // ... and the user's own saved state of the same file (the same UUID), which they have no spectrum of that is
  //  not part of a state.
  const string uuid = "in_state.n42-uuid";
  show( "in_state.n42", {1} );
  addPeak( 554.3 );
  const long long int state = storeAs( "Mine" );
  BOOST_REQUIRE_EQUAL( snapshot().numStandaloneFilesWithUuid( uuid ), 0 );

  const string xml_path = SpecUtils::append_path( folder, UserStatePackage::SpectrumFileName );
  string xml = read_text_file( xml_path );
  SpecUtils::ireplace_all( xml, "<UUID>shared.n42-uuid</UUID>", ("<UUID>" + uuid + "</UUID>").c_str() );
  BOOST_REQUIRE( xml.find( uuid ) != string::npos );
  write_text_file( xml_path, xml );

  const vector<long long> imported = UserStatePackage::importSpectrumFolders( { folder }, dbsession, user_id );
  BOOST_REQUIRE_EQUAL( imported.size(), 1 );

  const auto session_id_of = []( const long long id ) -> string {
    DataBaseUtils::DbSession probe;
    DataBaseUtils::DbTransaction transaction( probe );
    const Wt::Dbo::ptr<UserFileInDb> row = probe.session()->find<UserFileInDb>().where( "id = ?" ).bind( id ).resultValue();
    const string answer = row ? row->sessionID : string( "(no such row)" );
    transaction.commit();
    return answer;
  };
  BOOST_CHECK_EQUAL( session_id_of( imported[0] ), UserFileInDb::sm_importedSessionId );

  const DbSnapshot before = snapshot();
  BOOST_REQUIRE( before.files.count( imported[0] ) );
  BOOST_REQUIRE_EQUAL( before.numStandaloneFilesWithUuid( uuid ), 1 );  //the imported one
  const vector<unsigned char> imported_data = before.files.at( imported[0] ).data;
  const int state_row = before.states.at( state ).fg;

  // The user works from their state, and that work is saved: to a new row, not into the imported one.
  load( state );
  const shared_ptr<SpecMeas> fg = foreground();
  const shared_ptr<SpectraFileHeader> header = m_manager->model()->fileHeader( fg );
  BOOST_REQUIRE( header && header->dbEntry() );
  BOOST_CHECK_EQUAL( header->dbEntry().id(), state_row );

  addPeak( 776.5 );
  header->saveToDatabase( fg );

  DbSnapshot after = snapshot();
  BOOST_REQUIRE( after.files.count( imported[0] ) );
  BOOST_CHECK( after.files.at( imported[0] ).data == imported_data );
  BOOST_REQUIRE( header->dbEntry() );
  const long long int own = header->dbEntry().id();
  BOOST_CHECK( own != imported[0] );
  BOOST_CHECK( own != state_row );  //(never the state's row either)
  BOOST_CHECK_EQUAL( after.numStandaloneFilesWithUuid( uuid ), 2 );
  BOOST_CHECK( session_id_of( own ) != UserFileInDb::sm_importedSessionId );

  // Working from the state again reuses the user's own row (rows do not pile up), and still not the imported one.
  load( state );
  const shared_ptr<SpecMeas> again = foreground();
  const shared_ptr<SpectraFileHeader> again_header = m_manager->model()->fileHeader( again );
  BOOST_REQUIRE( again_header );
  addPeak( 911.2 );
  again_header->saveToDatabase( again );

  after = snapshot();
  BOOST_CHECK_EQUAL( after.numStandaloneFilesWithUuid( uuid ), 2 );
  BOOST_REQUIRE( again_header->dbEntry() );
  BOOST_CHECK_EQUAL( again_header->dbEntry().id(), own );
  BOOST_CHECK( after.files.at( imported[0] ).data == imported_data );

  check_invariants( after );
  std::filesystem::remove_all( dir );
}//ImportedUnstoredSpectrumIsNotOverwritten


// A spectrum file's name can be any bytes, and a "spectrum.xml" from elsewhere can lack, or overdo, its fields:
//  such a spectrum still exports on its own (its name is then the package's, in the JSON manifest and as the
//  file name), and what is read from a package is something that can be listed.
BOOST_FIXTURE_TEST_CASE( UnstoredSpectrumAwkwardNamesAndFields, StateFixture )
{
  // Not valid UTF-8, with a DEL; and the name of a folder the importer keeps private.
  const string odd_name = "InterSpecUserData\x7f\xff.n42", private_name = "Packages";
  const long long int odd = showAndSaveUnstored( odd_name, 1 );
  const long long int priv = showAndSaveUnstored( private_name, 1 );

  const long long user_id = m_interspec->user().id();
  DataBaseUtils::DbSession dbsession;

  // Throws if `text` is not valid UTF-8 (as writing it to JSON does).
  const auto check_utf8 = []( const string &text ){
    BOOST_CHECK_NO_THROW( nlohmann::json( text ).dump() );
  };

  for( const long long int id : { odd, priv } )
  {
    const string &name = (id == odd) ? odd_name : private_name;

    std::ostringstream zip;
    BOOST_REQUIRE_NO_THROW( UserStatePackage::writePackage( dbsession, user_id, {}, { id }, zip ) );
    const string dir = unzip_to_temp( zip.str(), "awkward" );

    UserLibrary::Manifest manifest;
    BOOST_REQUIRE_NO_THROW( manifest = UserLibrary::Manifest::fromJson(
                                         read_text_file( SpecUtils::append_path( dir, UserLibrary::ManifestFileName ) ) ) );
    BOOST_REQUIRE_EQUAL( manifest.items.size(), 1 );
    BOOST_CHECK( !manifest.name.empty() );

    // Its folder is one the importer takes, and its own name comes back exactly.
    const string xml_path = manifest.items[0].path + "/" + UserStatePackage::SpectrumFileName;
    BOOST_CHECK_NO_THROW( UserLibraryPackage::checkEntryName( xml_path, UserLibraryPackage::Limits() ) );
    BOOST_CHECK( !UserLibrary::isSecretPath( xml_path ) );

    const string folder = SpecUtils::append_path( dir, manifest.items[0].path );
    UserStatePackage::SpectrumFile file;
    BOOST_REQUIRE_NO_THROW( file = UserStatePackage::readSpectrumFolder( folder, true ) );
    BOOST_CHECK( file.info.filename == name );
    check_utf8( UserStatePackage::spectrumName( SpecUtils::append_path( dir, xml_path ) ) );  //as shown when importing
    check_utf8( UserStatePackage::packageFileName( {}, { name } ) );

    vector<long long> imported;
    BOOST_REQUIRE_NO_THROW( imported = UserStatePackage::importSpectrumFolders( { folder }, dbsession, user_id ) );
    BOOST_REQUIRE_EQUAL( imported.size(), 1 );
    BOOST_CHECK( snapshot().files.at( imported[0] ).filename == name );

    std::filesystem::remove_all( dir );
  }//for( loop over the awkwardly named spectra )

  // A "spectrum.xml" InterSpec did not write: no file name, over-long text, and far too large.
  {
    std::ostringstream zip;
    BOOST_REQUIRE_NO_THROW( UserStatePackage::writePackage( dbsession, user_id, {}, { priv }, zip ) );
    const string dir = unzip_to_temp( zip.str(), "awkward_fields" );
    const UserLibrary::Manifest manifest
                  = UserLibrary::Manifest::fromJson( read_text_file( SpecUtils::append_path( dir, UserLibrary::ManifestFileName ) ) );
    BOOST_REQUIRE_EQUAL( manifest.items.size(), 1 );
    const string folder = SpecUtils::append_path( dir, manifest.items[0].path );
    const string xml_path = SpecUtils::append_path( folder, UserStatePackage::SpectrumFileName );
    const string xml = read_text_file( xml_path );

    const string name_open = "<Filename>", name_close = "</Filename>", no_description = "<Description/>";
    const size_t start = xml.find( name_open ), stop = xml.find( name_close );
    BOOST_REQUIRE( (start != string::npos) && (stop != string::npos) && (stop > start) );
    BOOST_REQUIRE( xml.find( no_description ) != string::npos );

    // Without a name, it is listed by its file's.
    string no_name = xml;
    no_name.erase( start, stop + name_close.size() - start );
    write_text_file( xml_path, no_name );
    UserStatePackage::SpectrumFile file;
    BOOST_REQUIRE_NO_THROW( file = UserStatePackage::readSpectrumFolder( folder, false ) );
    BOOST_CHECK( !file.info.filename.empty() );
    BOOST_CHECK_EQUAL( file.info.filename, SpecUtils::filename( file.path ) );

    // Text shown wherever the file is listed is bounded.
    string long_text = xml;
    long_text.replace( start + name_open.size(), stop - (start + name_open.size()), string( 100000, 'x' ) );
    SpecUtils::ireplace_all( long_text, no_description.c_str(), ("<Description>" + string( 100000, 'y' ) + "</Description>").c_str() );
    write_text_file( xml_path, long_text );
    BOOST_REQUIRE_NO_THROW( file = UserStatePackage::readSpectrumFolder( folder, false ) );
    BOOST_CHECK_EQUAL( file.info.filename.size(), 255 );
    BOOST_CHECK_EQUAL( file.info.description.size(), 4096 );

    // And a file this large is not one spectrum's fields.
    write_text_file( xml_path, xml + "<!--" + string( 2*1024*1024, ' ' ) + "-->" );
    BOOST_CHECK_THROW( UserStatePackage::readSpectrumFolder( folder, false ), std::exception );

    write_text_file( xml_path, xml );
    BOOST_CHECK_NO_THROW( UserStatePackage::readSpectrumFolder( folder, true ) );
    std::filesystem::remove_all( dir );
  }
}//UnstoredSpectrumAwkwardNamesAndFields


// A spectrum file without a measurement time comes back from a package without one - also when it was stored, or
//  exported, by an earlier version, which took the missing time to be the start of 1970.
BOOST_FIXTURE_TEST_CASE( UndatedSpectrumExportImport, StateFixture )
{
  const shared_ptr<SpecMeas> meas = make_file( "undated.n42" );
  for( const shared_ptr<const SpecUtils::Measurement> &m : meas->measurements() )
    meas->set_start_time( SpecUtils::time_point_t{}, m );

  const shared_ptr<SpectraFileHeader> header = m_manager->addFile( meas->filename(), meas );
  BOOST_REQUIRE( header );
  BOOST_CHECK( !header->spectrumTime().isValid() );
  header->saveToDatabase( meas );
  BOOST_REQUIRE( header->dbEntry() );
  const long long int id = header->dbEntry().id();
  const long long user_id = m_interspec->user().id();

  for( const string stored_by : { "this version", "an earlier version", "an earlier version, and exported by it" } )
  {
    BOOST_TEST_CONTEXT( "Stored by " << stored_by )
    {
      if( stored_by != "this version" )
      {
        std::shared_ptr<DataBaseUtils::DbSession> sql = m_interspec->sql();
        DataBaseUtils::DbTransaction transaction( *sql );
        Wt::Dbo::ptr<UserFileInDb> entry = sql->session()->find<UserFileInDb>().where( "id = ?" ).bind( id ).resultValue();
        BOOST_REQUIRE( entry );
        entry.modify()->measurementsStartTime = Wt::WDateTime::fromTime_t( 0 );
        transaction.commit();
      }

      DataBaseUtils::DbSession dbsession;
      std::ostringstream zip;
      BOOST_REQUIRE_NO_THROW( UserStatePackage::writePackage( dbsession, user_id, {}, { id }, zip ) );
      const string dir = unzip_to_temp( zip.str(), "undated" );
      const UserLibrary::Manifest manifest
                    = UserLibrary::Manifest::fromJson( read_text_file( SpecUtils::append_path( dir, UserLibrary::ManifestFileName ) ) );
      BOOST_REQUIRE_EQUAL( manifest.items.size(), 1 );
      const string folder = SpecUtils::append_path( dir, manifest.items[0].path );

      if( stored_by == "an earlier version, and exported by it" )
      {
        const string xml_path = SpecUtils::append_path( folder, UserStatePackage::SpectrumFileName );
        const string no_time = "<MeasurementsStartTime/>";
        string xml = read_text_file( xml_path );
        const size_t pos = xml.find( no_time );
        BOOST_REQUIRE( pos != string::npos );
        xml.replace( pos, no_time.size(), "<MeasurementsStartTime>not-a-date-timeZ</MeasurementsStartTime>" );
        write_text_file( xml_path, xml );
      }

      UserStatePackage::SpectrumFile file;
      BOOST_CHECK_NO_THROW( file = UserStatePackage::readSpectrumFolder( folder, true ) );
      BOOST_CHECK_EQUAL( file.info.filename, "undated.n42" );
      BOOST_CHECK( !file.info.measurementsStartTime.isValid() );
      std::filesystem::remove_all( dir );
    }//BOOST_TEST_CONTEXT
  }//for( loop over who stored it )
}//UndatedSpectrumExportImport


// A spectrum file that is no longer in memory is stored from its temporary file; if that fails, what is already stored
//  is kept.
BOOST_FIXTURE_TEST_CASE( SaveFromTempFile, StateFixture )
{
  const shared_ptr<SpectraFileHeader> header = open( "temp.n42" );
  header->saveToDatabase( header->measurementIfInMemory() );
  BOOST_REQUIRE( header->dbEntry() );
  const long long int id = header->dbEntry().id();

  {
    shared_ptr<SpecMeas> meas = header->measurementIfInMemory();
    BOOST_REQUIRE( meas );
    meas->add_remark( "Changed since stored" );
    m_manager->removeFromSpectrumInfoCache( meas, false );
    const weak_ptr<SpecMeas> weak = meas;
    meas.reset();
    for( int i = 0; (i < 5000) && !weak.expired(); ++i )
      std::this_thread::sleep_for( std::chrono::milliseconds( 1 ) );
    BOOST_REQUIRE( weak.expired() && !header->measurementIfInMemory() );
  }
  BOOST_REQUIRE( SpecUtils::is_file( header->m_fileSystemLocation ) );

  const auto has_change = []( const FileRow &row ) -> bool {
    return string( begin(row.data), end(row.data) ).find( "Changed since stored" ) != string::npos;
  };

  const DbSnapshot before = snapshot();
  BOOST_REQUIRE( before.files.count( id ) );
  BOOST_CHECK( !has_change( before.files.at( id ) ) );

  BOOST_REQUIRE_NO_THROW( header->saveToDatabaseFromTempFile() );
  const DbSnapshot saved = snapshot();
  BOOST_CHECK_EQUAL( saved.files.size(), before.files.size() );
  BOOST_REQUIRE( saved.files.count( id ) );
  BOOST_CHECK( has_change( saved.files.at( id ) ) );

  // Another window of the user changes the stored copy after this one has read it; the error is handled, and the user is told
  Wt::Dbo::ptr<UserFileInDbData> as_read;
  {
    DataBaseUtils::DbTransaction transaction( *m_interspec->sql() );
    as_read = header->dbEntry()->filedata.front();
    BOOST_REQUIRE( as_read && !as_read->fileData.empty() );
    transaction.commit();
  }
  executeInOtherSession( "UPDATE UserFileInDbData SET FileData = X'00', version = version + 1"
                         " WHERE UserFileInDb_id = " + std::to_string( id ) );
  BOOST_REQUIRE( !has_change( snapshot().files.at( id ) ) );
  header->saveToDatabaseFromTempFileWorker();
  BOOST_CHECK_NO_THROW( touchAppSession() );
  BOOST_CHECK( has_change( snapshot().files.at( id ) ) );

  // A temporary file that can not be read
  BOOST_REQUIRE( SpecUtils::remove_file( header->m_fileSystemLocation ) );
  BOOST_CHECK_THROW( header->saveToDatabaseFromTempFile(), std::exception );
  const DbSnapshot failed = snapshot();
  BOOST_CHECK_EQUAL( failed.files.size(), saved.files.size() );
  BOOST_REQUIRE( failed.files.count( id ) );
  BOOST_CHECK( failed.files.at( id ).data == saved.files.at( id ).data );
}//SaveFromTempFile


// If the stored copy of a spectrum in memory can not be updated, the copy that was stored before is kept, and the session can
//  go on using the database.
BOOST_FIXTURE_TEST_CASE( FailedUpdateKeepsStoredCopy, StateFixture )
{
  const shared_ptr<SpectraFileHeader> header = open( "update.n42" );
  const shared_ptr<SpecMeas> meas = header->measurementIfInMemory();
  BOOST_REQUIRE( meas );
  BOOST_REQUIRE_NO_THROW( header->saveToDatabase( meas ) );
  BOOST_REQUIRE( header->dbEntry() );
  const long long int id = header->dbEntry().id();
  const DbSnapshot before = snapshot();
  BOOST_REQUIRE( before.files.count( id ) );

  meas->add_remark( "Changed since stored" );
  BOOST_REQUIRE( meas->modified() );
  executeInOtherSession( "CREATE TRIGGER NoUpdates BEFORE UPDATE ON UserFileInDbData BEGIN SELECT RAISE(ABORT,'database is locked'); END" );
  BOOST_CHECK_THROW( header->saveToDatabase( meas ), std::exception );
  executeInOtherSession( "DROP TRIGGER NoUpdates" );

  DbSnapshot snap = snapshot();
  BOOST_CHECK_EQUAL( snap.files.size(), before.files.size() );
  BOOST_REQUIRE_MESSAGE( snap.files.count( id ), "The copy stored before was deleted" );
  BOOST_CHECK( snap.files.at( id ).data == before.files.at( id ).data );
  BOOST_CHECK( meas->modified() );  //still to be stored

  // The next times the database is used, e.g. for a preference, or a state
  BOOST_CHECK_NO_THROW( touchAppSession() );
  BOOST_CHECK_NO_THROW( touchAppSession() );
  BOOST_CHECK_NO_THROW( header->saveToDatabase( meas ) );
  snap = snapshot();
  BOOST_CHECK_EQUAL( snap.files.size(), before.files.size() );
  BOOST_REQUIRE_MESSAGE( snap.files.count( id ), "The copy stored before was deleted after all" );
  const vector<unsigned char> &data = snap.files.at( id ).data;
  BOOST_CHECK( string( begin(data), end(data) ).find( "Changed since stored" ) != string::npos );

  m_interspec->setSpectrum( meas, {1}, SpecUtils::SpectrumType::Foreground, {} );
  m_interspec->finishStoreStateInDb( "After failure", "", Wt::Dbo::ptr<UserState>() );
  BOOST_CHECK_MESSAGE( link() >= 0, "Could not store a state afterwards" );
}//FailedUpdateKeepsStoredCopy


// After the stored copy could not be updated, the same file can be opened again (which looks at the stored entry).
BOOST_FIXTURE_TEST_CASE( OpenAgainAfterFailedUpdate, StateFixture )
{
  const shared_ptr<SpectraFileHeader> header = open( "again.n42" );
  const shared_ptr<SpecMeas> meas = header->measurementIfInMemory();
  BOOST_REQUIRE( meas );
  BOOST_REQUIRE_NO_THROW( header->saveToDatabase( meas ) );

  meas->add_remark( "Changed since stored" );
  executeInOtherSession( "CREATE TRIGGER NoUpdates BEFORE UPDATE ON UserFileInDbData"
                         " BEGIN SELECT RAISE(ABORT,'database is locked'); END" );
  BOOST_CHECK_THROW( header->saveToDatabase( meas ), std::exception );
  executeInOtherSession( "DROP TRIGGER NoUpdates" );
  BOOST_REQUIRE( header->dbEntry() );

  const shared_ptr<SpecMeas> same = make_file( "again.n42" );
  const int row = m_manager->model()->rowCount();
  m_manager->addFile( same->filename(), same );
  BOOST_CHECK_NO_THROW( m_manager->displayFile( row, same, SpecUtils::SpectrumType::Foreground, true, false,
                                                SpecMeasManager::VariantChecksToDo::None ) );
  BOOST_CHECK( foreground() );
}//OpenAgainAfterFailedUpdate


// A file that could not be stored the first time, e.g., as the database was locked, can be the next time.
BOOST_FIXTURE_TEST_CASE( StoreAfterFailedFirstStore, StateFixture )
{
  for( const string table : { "UserFileInDb", "UserFileInDbData" } )
  {
    BOOST_TEST_CONTEXT( "Can not write to " << table )
    {
      const shared_ptr<SpectraFileHeader> header = open( "first_" + table + ".n42" );
      const shared_ptr<SpecMeas> meas = header->measurementIfInMemory();
      BOOST_REQUIRE( meas );
      const size_t num_before = snapshot().files.size();

      executeInOtherSession( "CREATE TRIGGER NoInserts BEFORE INSERT ON " + table
                             + " BEGIN SELECT RAISE(ABORT,'database is locked'); END" );
      BOOST_CHECK_THROW( header->saveToDatabase( meas ), std::exception );
      executeInOtherSession( "DROP TRIGGER NoInserts" );

      BOOST_CHECK_NO_THROW( header->saveToDatabase( meas ) );
      BOOST_CHECK( header->dbEntry() );
      BOOST_CHECK_NO_THROW( touchAppSession() );
      BOOST_CHECK_EQUAL( snapshot().files.size(), num_before + 1 );
    }//BOOST_TEST_CONTEXT
  }//for( loop over tables )
}//StoreAfterFailedFirstStore


// Another window of the user has changed the stored copy of the same file; the work of this one is still stored, and it can go
//  on using the database.
BOOST_FIXTURE_TEST_CASE( StoredCopyChangedByOtherWindow, StateFixture )
{
  const shared_ptr<SpectraFileHeader> header = open( "two_windows.n42" );
  const shared_ptr<SpecMeas> meas = header->measurementIfInMemory();
  BOOST_REQUIRE( meas );
  BOOST_REQUIRE_NO_THROW( header->saveToDatabase( meas ) );
  BOOST_REQUIRE( header->dbEntry() );
  const long long int id = header->dbEntry().id();

  {
    DataBaseUtils::DbSession other;
    DataBaseUtils::DbTransaction transaction( other );
    Wt::Dbo::ptr<UserFileInDb> entry = other.session()->find<UserFileInDb>().where( "id = ?" ).bind( id ).resultValue();
    BOOST_REQUIRE( entry && (entry->filedata.size() == 1) );
    Wt::Dbo::ptr<UserFileInDbData> data = entry->filedata.front();
    UserFileInDbData copy = *data;
    copy.setFileData( meas, UserFileInDbData::sm_defaultSerializationFormat );
    (*data.modify()) = copy;
    entry.modify()->serializeTime = Wt::WDateTime::currentDateTime();
    transaction.commit();
  }

  meas->add_remark( "Changed since stored" );
  SpectraFileHeader::saveToDatabaseWorker( meas, header );  //handles the errors, and tells the user
  BOOST_CHECK_NO_THROW( touchAppSession() );

  bool stored = false;
  for( const auto &id_file : snapshot().files )
  {
    const vector<unsigned char> &data = id_file.second.data;
    stored = stored || (string( begin(data), end(data) ).find( "Changed since stored" ) != string::npos);
  }
  BOOST_CHECK_MESSAGE( stored, "The work of this window was not stored" );

  m_interspec->setSpectrum( meas, {1}, SpecUtils::SpectrumType::Foreground, {} );
  m_interspec->finishStoreStateInDb( "After conflict", "", Wt::Dbo::ptr<UserState>() );
  BOOST_CHECK_MESSAGE( link() >= 0, "Could not store a state afterwards" );
}//StoredCopyChangedByOtherWindow


// A package with a saved state and a spectrum file that is not part of one goes through the package importer:
//  both are items for the database, and bad spectrum folders are refused.
BOOST_FIXTURE_TEST_CASE( StatesAndUnstoredSpectraThroughUserLibrary, StateFixture )
{
  string previous_user_dir;
  try
  {
    previous_user_dir = InterSpec::writableDataDirectory();
  }catch( std::exception & )
  {
  }

  const string user_dir = SpecUtils::append_path( SpecUtils::temp_dir(), "SpecPkgUser_" + UserLibrary::newUuid().substr( 0, 8 ) );
  std::filesystem::create_directories( user_dir );
  InterSpec::setWritableDataDirectory( user_dir );
  UserLibrary::notifyChanged();
  BOOST_REQUIRE( UserLibrary::available() );

  const long long int loose = showAndSaveUnstored( "loose.n42", 1 );
  show( "in_state.n42", {1, 2} );
  addPeak( 554.3 );
  const long long int state = storeAs( "A state" );

  const long long user_id = m_interspec->user().id();
  DataBaseUtils::DbSession dbsession;

  // 1) As exported from the "Previous..." window, with both checked.
  {
    const string pkg = SpecUtils::append_path( user_dir, "mixed.ispkg" );
    {
      std::ofstream out( pkg.c_str(), ios::out | ios::binary | ios::trunc );
      UserStatePackage::writePackage( dbsession, user_id, { state }, { loose }, out );
    }
    BOOST_CHECK( UserLibraryPackage::looksLikePackage( SpecUtils::filename( pkg ), pkg ) );

    const shared_ptr<UserLibraryPackage::Inspection> insp = UserLibraryPackage::inspect( pkg, SpecUtils::filename( pkg ) );
    BOOST_REQUIRE( insp );
    BOOST_REQUIRE_MESSAGE( insp->error.empty(), insp->error );
    BOOST_CHECK_EQUAL( insp->manifest.name, "Saved states (1), and spectra (1)" );
    BOOST_REQUIRE_EQUAL( insp->items.size(), 2 );
    BOOST_CHECK( insp->skipped.empty() );

    string state_folder, spectrum_folder;
    for( const UserLibraryPackage::IncomingItem &item : insp->items )
    {
      BOOST_CHECK( item.validation.status == UserLibrary::Status::Ok );
      BOOST_CHECK( !item.hashMismatch );
      BOOST_CHECK( item.state == UserLibraryPackage::ItemState::New );
      BOOST_CHECK( item.conflicts.empty() );
      if( item.typeId == UserStatePackage::SpectrumTypeId )
      {
        spectrum_folder = item.found.path;
        BOOST_REQUIRE_EQUAL( item.validation.names.size(), 1 );
        BOOST_CHECK_EQUAL( item.validation.names[0], "loose.n42" );
      }else
      {
        BOOST_CHECK_EQUAL( item.typeId, UserStatePackage::TypeId );
        state_folder = item.found.path;
      }
    }//for( loop over items )
    BOOST_REQUIRE( !state_folder.empty() && !spectrum_folder.empty() );

    const DbSnapshot before = snapshot();
    BOOST_CHECK_EQUAL( UserStatePackage::importStateFolders( { state_folder }, dbsession, user_id, "test-session" ).size(), 1 );
    const vector<long long> spectra = UserStatePackage::importSpectrumFolders( { spectrum_folder }, dbsession, user_id );
    BOOST_REQUIRE_EQUAL( spectra.size(), 1 );

    const DbSnapshot after = snapshot();
    check_invariants( after );
    BOOST_CHECK_EQUAL( after.topLevelUserStates().size(), before.topLevelUserStates().size() + 1 );
    BOOST_REQUIRE( after.files.count( spectra[0] ) );
    BOOST_CHECK( !after.files.at( spectra[0] ).partOfState );
    BOOST_CHECK_EQUAL( after.numStandaloneFilesWithUuid( "loose.n42-uuid" ), 2 );

    // Neither is installed as files.
    BOOST_CHECK( !UserLibraryPackage::removeDatabaseItems( *insp ) );
    BOOST_CHECK( !SpecUtils::is_directory( state_folder ) && !SpecUtils::is_directory( spectrum_folder ) );
    UserLibraryPackage::discard( *insp );
    BOOST_CHECK( UserLibrary::installedPackages().empty() );
    BOOST_CHECK( UserLibrary::items( UserStatePackage::SpectrumTypeId, true ).empty() );
  }

  // 2) A state's spectrum file is exported with its state, never on its own; nor is another user's, or nothing.
  {
    const int state_file = snapshot().states.at( state ).fg;
    BOOST_REQUIRE( state_file >= 0 );
    BOOST_CHECK_THROW( UserStatePackage::spectrumFiles( dbsession, user_id, state_file ), std::exception );
    BOOST_CHECK_THROW( UserStatePackage::spectrumFiles( dbsession, user_id + 1000, loose ), std::exception );
    BOOST_CHECK_THROW( UserStatePackage::spectrumFiles( dbsession, user_id, -1 ), std::exception );

    std::ostringstream out;
    BOOST_CHECK_THROW( UserStatePackage::writePackage( dbsession, user_id, {}, { loose, state_file }, out ), std::exception );
    BOOST_CHECK_THROW( UserStatePackage::writePackage( dbsession, user_id, {}, {}, out ), std::exception );
    BOOST_CHECK( out.str().empty() );

    // What the "Previous..." window lists (not part of a state, and no snapshot parent) is what can be
    //  exported - even a row a state points to some other way, so no row it lets be checked stops an export.
    //  (Checked through a session that has not already read the row.)
    {
      DataBaseUtils::DbTransaction transaction( dbsession );
      dbsession.session()->execute( "UPDATE UserFileInDb SET OtherFileOfState_id = ? WHERE id = ?" )
        .bind( state ).bind( loose );
      transaction.commit();
    }
    {
      DataBaseUtils::DbSession fresh;
      BOOST_CHECK_NO_THROW( UserStatePackage::spectrumFiles( fresh, user_id, loose ) );
    }
    {
      DataBaseUtils::DbTransaction transaction( dbsession );
      dbsession.session()->execute( "UPDATE UserFileInDb SET OtherFileOfState_id = NULL WHERE id = ?" ).bind( loose );
      transaction.commit();
    }
  }

  // 3) Bad spectrum folders: written by a newer InterSpec, a path out of the folder, two spectra, a missing one.
  {
    const UserStatePackage::StateFiles files = UserStatePackage::spectrumFiles( dbsession, user_id, loose );
    string spectrum_xml;
    for( const auto &f : files.files )
    {
      if( f.first == UserStatePackage::SpectrumFileName )
        spectrum_xml = *f.second;
    }
    BOOST_REQUIRE( !spectrum_xml.empty() );

    const auto make_package = [&]( const string &tag, const string &xml, const bool with_spectrum ) -> string {
      const string pkg = SpecUtils::append_path( user_dir, tag + ".ispkg" );
      std::ofstream out( pkg.c_str(), ios::out | ios::binary | ios::trunc );
      ZipArchive::ZipWriter zip( out );
      zip.add_file( UserLibrary::ManifestFileName,
                    R"({"format_version":1,"id":")" + tag + R"(","name":")" + tag + R"(","version":"1"})" );
      for( const auto &f : files.files )
      {
        const string path = string( UserStatePackage::SpectrumPackageFolder ) + "/s/" + f.first;
        if( f.first == UserStatePackage::SpectrumFileName )
          zip.add_file( path, xml );
        else if( with_spectrum )
          zip.add_file( path, *f.second );
      }
      zip.finish();
      return pkg;
    };

    const auto status_of = [&]( const string &pkg ) -> UserLibrary::Status {
      const shared_ptr<UserLibraryPackage::Inspection> insp = UserLibraryPackage::inspect( pkg, SpecUtils::filename( pkg ) );
      BOOST_REQUIRE( insp && insp->error.empty() );
      BOOST_REQUIRE_EQUAL( insp->items.size(), 1 );
      BOOST_CHECK_EQUAL( insp->items[0].typeId, UserStatePackage::SpectrumTypeId );
      const UserLibrary::Status status = insp->items[0].validation.status;
      UserLibraryPackage::discard( *insp );
      return status;
    };

    BOOST_CHECK( status_of( make_package( "good", spectrum_xml, true ) ) == UserLibrary::Status::Ok );

    string newer = spectrum_xml;
    SpecUtils::ireplace_all( newer, "InterSpecStoredSpectrum version=\"1\"", "InterSpecStoredSpectrum version=\"99\"" );
    BOOST_REQUIRE( newer != spectrum_xml );
    BOOST_CHECK( status_of( make_package( "newer", newer, true ) ) == UserLibrary::Status::NeedsNewer );

    string escape = spectrum_xml;
    const size_t pos = escape.find( "path=\"" );
    BOOST_REQUIRE( pos != string::npos );
    escape.replace( pos, 6, "path=\"../" );
    BOOST_CHECK( status_of( make_package( "escape", escape, true ) ) == UserLibrary::Status::Unreadable );

    string two = spectrum_xml;
    const size_t file_start = two.find( "<SpectrumFile" ), file_end = two.find( "</SpectrumFile>" );
    BOOST_REQUIRE( (file_start != string::npos) && (file_end != string::npos) && (file_end > file_start) );
    two.insert( file_start, two.substr( file_start, file_end + 15 - file_start ) );
    BOOST_CHECK( status_of( make_package( "two", two, true ) ) == UserLibrary::Status::Unreadable );

    BOOST_CHECK( status_of( make_package( "missing", spectrum_xml, false ) ) == UserLibrary::Status::Unreadable );
  }

  m_interspec->resetCurrentAppStateDbId();
  if( !previous_user_dir.empty() && SpecUtils::is_directory( previous_user_dir ) )  //(an earlier test's, removed, if not)
    InterSpec::setWritableDataDirectory( previous_user_dir );
  UserLibrary::notifyChanged();
  std::filesystem::remove_all( user_dir );
}//StatesAndUnstoredSpectraThroughUserLibrary


// Names the importer would refuse ("Packages" and the like are private folders to it; DEL, invalid UTF-8) are
//  given other names on export, so the package imports; and preferences that only mean something in the
//  exporting database (a theme by row id, or by a file path) are not carried into the importer's states.
BOOST_FIXTURE_TEST_CASE( ExportNamesAndPreferencesTheImporterTakes, StateFixture )
{
  string previous_user_dir;
  try
  {
    previous_user_dir = InterSpec::writableDataDirectory();
  }catch( std::exception & )
  {
  }

  const string user_dir = SpecUtils::append_path( SpecUtils::temp_dir(), "StatePkgNames_" + UserLibrary::newUuid().substr( 0, 8 ) );
  std::filesystem::create_directories( user_dir );
  InterSpec::setWritableDataDirectory( user_dir );
  UserLibrary::notifyChanged();
  BOOST_REQUIRE( UserLibrary::available() );

  show( "InterSpecUserData\x7f\xff.n42", {1} );
  addPeak( 554.3 );
  const long long int state = storeAs( "Packages" );
  tag( "test_datasets" );

  // Theme preferences as another computer would have them.
  {
    std::shared_ptr<DataBaseUtils::DbSession> sql = m_interspec->sql();
    DataBaseUtils::DbTransaction transaction( *sql );
    Wt::Dbo::ptr<UserState> st = stateById( state );
    nlohmann::json options = nlohmann::json::parse( st->userOptionsJson );
    BOOST_REQUIRE( options.is_array() );
    for( nlohmann::json &opt : options )
    {
      if( opt.value( "name", "" ) == "ColorThemeIndex" )
        opt["value"] = 7;
      else if( opt.value( "name", "" ) == "ColorThemeFile" )
        opt["value"] = "../../theme.json";
    }
    st.modify()->userOptionsJson = options.dump();
    transaction.commit();
  }

  const long long user_id = m_interspec->user().id();
  DataBaseUtils::DbSession dbsession;

  const string pkg = SpecUtils::append_path( user_dir, "names" + string( UserStatePackage::FileExtension ) );
  {
    std::ofstream out( pkg.c_str(), ios::out | ios::binary | ios::trunc );
    BOOST_REQUIRE_NO_THROW( UserStatePackage::writePackage( dbsession, user_id, { state }, out ) );
  }

  const shared_ptr<UserLibraryPackage::Inspection> insp = UserLibraryPackage::inspect( pkg, SpecUtils::filename( pkg ) );
  BOOST_REQUIRE( insp );
  BOOST_REQUIRE_MESSAGE( insp->error.empty(), insp->error );
  BOOST_CHECK( insp->skipped.empty() );
  BOOST_REQUIRE_EQUAL( insp->items.size(), 1 );
  BOOST_CHECK( insp->items[0].validation.status == UserLibrary::Status::Ok );

  UserStatePackage::StateInfo info;
  BOOST_REQUIRE_NO_THROW( info = UserStatePackage::readStateFolder( insp->items[0].found.path, true ) );
  BOOST_CHECK_EQUAL( info.state.name.toUTF8(), "Packages" );  //only the folder name changes
  BOOST_REQUIRE_EQUAL( info.children.size(), 1 );
  BOOST_CHECK_EQUAL( info.children[0].state.name.toUTF8(), "test_datasets" );
  BOOST_REQUIRE_EQUAL( info.files.size(), 1 );
  BOOST_CHECK_EQUAL( info.files[0].info.filename, "InterSpecUserData\x7f\xff.n42" );

  vector<long long> imported;
  BOOST_REQUIRE_NO_THROW( imported = UserStatePackage::importStates( { info }, dbsession, user_id, "test-session" ) );
  BOOST_REQUIRE_EQUAL( imported.size(), 1 );
  UserLibraryPackage::discard( *insp );

  const auto option_names = [this]( const long long id ){
    set<string> names;
    for( const nlohmann::json &opt : nlohmann::json::parse( stateById( id )->userOptionsJson ) )
      names.insert( opt.value( "name", "" ) );
    return names;
  };
  const set<string> original_names = option_names( state ), imported_names = option_names( imported[0] );
  BOOST_CHECK( original_names.count( "ColorThemeIndex" ) && original_names.count( "ColorThemeFile" ) );
  BOOST_CHECK( !imported_names.count( "ColorThemeIndex" ) && !imported_names.count( "ColorThemeFile" ) );
  BOOST_CHECK_EQUAL( imported_names.size() + 2, original_names.size() );
  BOOST_CHECK_EQUAL( stateById( imported[0] )->colorThemeJson, stateById( state )->colorThemeJson );

  // A spectrum file missing from the database fails the export, rather than leaving the state without it.
  {
    std::shared_ptr<DataBaseUtils::DbSession> sql = m_interspec->sql();
    DataBaseUtils::DbTransaction transaction( *sql );
    Wt::Dbo::ptr<UserState> st = stateById( state );
    const int fg = st->foregroundId;
    st.modify()->foregroundId = 987654;
    transaction.commit();

    BOOST_CHECK_THROW( UserStatePackage::stateFiles( dbsession, user_id, state ), std::exception );

    DataBaseUtils::DbTransaction restore( *sql );
    stateById( state ).modify()->foregroundId = fg;
    restore.commit();
  }

  m_interspec->resetCurrentAppStateDbId();
  if( !previous_user_dir.empty() && SpecUtils::is_directory( previous_user_dir ) )
    InterSpec::setWritableDataDirectory( previous_user_dir );
  UserLibrary::notifyChanged();
  std::filesystem::remove_all( user_dir );
}//ExportNamesAndPreferencesTheImporterTakes


// A hand-made "state.xml": a reference resolves to the file as listed (whatever its case), a file nothing refers
//  to is left out (it would be in the database where nothing could show or remove it), and a tag listed twice
//  is refused.
BOOST_AUTO_TEST_CASE( StateXmlReferencesAndChildren )
{
  UserStatePackage::StateInfo info;
  info.state.stateType = UserState::kUserSaved;
  info.state.name = "Hand made";
  UserStatePackage::SpectrumFile fore, extra, other;
  fore.path = "spectra/Fore.n42";
  fore.info.filename = "Fore.n42";
  extra.path = "spectra/extra.n42";
  extra.info.filename = "extra.n42";
  other.path = "spectra/other.n42";
  other.info.filename = "other.n42";
  info.files = { fore, extra, other };
  info.foregroundFile = fore.path;
  info.otherFiles = { other.path };
  UserStatePackage::StateInfo tag;
  tag.folder = "tags/A";
  info.children = { tag };

  string xml = UserStatePackage::toStateXml( info );
  SpecUtils::ireplace_all( xml, "<ForegroundFile>spectra/Fore.n42</ForegroundFile>", "<ForegroundFile>SPECTRA/fore.N42</ForegroundFile>" );
  BOOST_REQUIRE( xml.find( "SPECTRA/fore.N42" ) != string::npos );

  const UserStatePackage::StateInfo read = UserStatePackage::fromStateXml( xml );
  BOOST_CHECK_EQUAL( read.foregroundFile, "spectra/Fore.n42" );
  BOOST_REQUIRE_EQUAL( read.files.size(), 2 );  //The unreferenced "extra" file is dropped; the other file kept
  BOOST_CHECK_EQUAL( read.files[0].path, "spectra/Fore.n42" );
  BOOST_CHECK_EQUAL( read.files[1].path, "spectra/other.n42" );
  BOOST_CHECK( (read.otherFiles == vector<string>{ "spectra/other.n42" }) );
  BOOST_REQUIRE_EQUAL( read.children.size(), 1 );

  // An other file must be one of the state's files, listed once, and not also a displayed file
  const string other_elem = "<OtherFile>spectra/other.n42</OtherFile>";
  BOOST_REQUIRE( xml.find( other_elem ) != string::npos );
  for( const string &bad : { string( "<OtherFile>spectra/missing.n42</OtherFile>" ),
                             other_elem + "<OtherFile>SPECTRA/Other.n42</OtherFile>",
                             other_elem + "<OtherFile>spectra/Fore.n42</OtherFile>" } )
  {
    string bad_xml = xml;
    SpecUtils::ireplace_all( bad_xml, other_elem.c_str(), bad.c_str() );
    BOOST_CHECK_THROW( UserStatePackage::fromStateXml( bad_xml ), std::exception );
  }

  string twice = xml;
  SpecUtils::ireplace_all( twice, "<Child>tags/A</Child>", "<Child>tags/A</Child><Child>TAGS/a</Child>" );
  BOOST_REQUIRE( twice.find( "TAGS/a" ) != string::npos );
  BOOST_CHECK_THROW( UserStatePackage::fromStateXml( twice ), std::exception );

  // Hostile nesting is refused before parsing (rapidxml recurses).
  string deep = "<InterSpecSavedState version=\"1\">";
  for( int i = 0; i < 100000; ++i )
    deep += "<a>";
  BOOST_CHECK_THROW( UserStatePackage::fromStateXml( deep ), std::runtime_error );

  // The check for that takes no more than an instant, even if there are many tags, and only the last is closed.
  string unclosed = "<InterSpecSavedState version=\"1\">";
  for( int i = 0; i < 1000000; ++i )
    unclosed += "<a ";
  unclosed += "/>";
  const std::clock_t start = std::clock();
  BOOST_CHECK_THROW( UserStatePackage::fromStateXml( unclosed ), std::runtime_error );
  BOOST_CHECK_LT( double(std::clock() - start) / CLOCKS_PER_SEC, 5.0 );
}//StateXmlReferencesAndChildren

#else

BOOST_AUTO_TEST_CASE( NoDatabase )
{
  BOOST_TEST_MESSAGE( "USE_DB_TO_STORE_SPECTRA is off; nothing to test." );
}

#endif //#if( USE_DB_TO_STORE_SPECTRA )
