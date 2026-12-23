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

#if !defined(_WIN32)
  #include <signal.h>
  #include <sys/resource.h>
#endif

#include <set>
#include <deque>
#include <mutex>
#include <atomic>
#include <chrono>
#include <future>
#include <string>
#include <memory>
#include <thread>
#include <vector>
#include <algorithm>
#include <stdexcept>

#define BOOST_TEST_MODULE TestSpecMeasManager
#include <boost/test/included/unit_test.hpp>

#include <Wt/WAny.h>
#include <Wt/WApplication.h>
#include <Wt/WModelIndex.h>
#include <Wt/Test/WTestEnvironment.h>

#include "SpecUtils/SpecFile.h"
#include "SpecUtils/Filesystem.h"
#include "SpecUtils/StringAlgo.h"

#include "InterSpec/PeakDef.h"
#include "InterSpec/SpecMeas.h"
#include "InterSpec/InterSpec.h"
#include "InterSpec/InterSpecApp.h"
#include "InterSpec/UserPreferences.h"
#include "InterSpec/SpecMeasManager.h"
#include "InterSpec/UndoRedoManager.h"
#include "InterSpec/SpectraFileModel.h"
#include "InterSpec/RowStretchTreeView.h"

using namespace std;

/** Tests of how the "Spectrum Manager" (SpecMeasManager) and its file model track the displayed
 spectrum files, and of its sum / selection handling.

 The "Spectrum Files" tab finds the displayed files by looking them up in the file model, so the
 central invariant checked here is that every displayed SpecMeas is in the model.
 */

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


/** A minimal InterSpec session. */
class SessionFixture
{
public:
  std::unique_ptr<Wt::Test::WTestEnvironment> m_env;
  InterSpecApp *m_app = nullptr;
  std::unique_ptr<Wt::WApplication::UpdateLock> m_lock;
  InterSpec *m_interspec = nullptr;
  SpecMeasManager *m_manager = nullptr;

  SessionFixture()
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
    BOOST_REQUIRE( m_manager && m_manager->model() && m_manager->treeView() );
  }

  ~SessionFixture()
  {
    // `m_app` is owned by the environment
    m_lock.reset();
    m_env.reset();
  }

  /** A file of three records (sample numbers 1, 2, 3; the third marked as a background), each a
   copy of a reference spectrum, so tests dont depend on a particular multi-record test file.
   */
  static shared_ptr<SpecMeas> make_three_record_file( const string &filename )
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
      m->set_source_type( (sample == 3) ? SpecUtils::SourceType::Background
                                        : SpecUtils::SourceType::Foreground );
      meas->add_measurement( m, false );
    }

    meas->cleanup_after_load( SpecUtils::SpecFile::CleanupAfterLoadFlags::StandardCleanup
                             | SpecUtils::SpecFile::CleanupAfterLoadFlags::DontChangeOrReorderSamples );
    meas->set_filename( filename );
    BOOST_REQUIRE( (meas->sample_numbers() == set<int>{1, 2, 3}) );

    return meas;
  }//make_three_record_file(...)
  
  /** A file with a single record (a copy of the first record of #make_three_record_file). */
  static shared_ptr<SpecMeas> make_one_record_file( const string &filename )
  {
    const shared_ptr<SpecMeas> three = make_three_record_file( filename );
    auto m = make_shared<SpecUtils::Measurement>( *three->measurement( 1, three->detector_names().front() ) );
    auto meas = make_shared<SpecMeas>();
    meas->add_measurement( m, true );
    meas->set_filename( filename );
    BOOST_REQUIRE_EQUAL( meas->sample_numbers().size(), 1 );
    return meas;
  }//make_one_record_file(...)
  
  static string title_of( const shared_ptr<const SpecMeas> &meas, const int sample )
  {
    const shared_ptr<const SpecUtils::Measurement> m = meas->measurement( sample, meas->detector_names().front() );
    BOOST_REQUIRE( m );
    return m->title();
  }
  
  static string cell_text( const Wt::WModelIndex &index, const Wt::ItemDataRole role = Wt::ItemDataRole::Display )
  {
    return Wt::asString( index.data( role ) ).toUTF8();
  }
};//class SessionFixture
}//namespace


// `setSpectrum` should tell listeners the samples it actually displays (here, the files valid
//  foreground records), not the empty set it was asked for; the "Spectrum Files" tab and undo/redo
//  both use what it emits.  And a displayed file that isnt in the file model gets added to it.
BOOST_FIXTURE_TEST_CASE( SetSpectrumEmitsDisplayedSamplesAndAddsToModel, SessionFixture )
{
  const shared_ptr<SpecMeas> meas = make_three_record_file( "three_records.txt" );
  BOOST_REQUIRE( !m_manager->model()->index( meas ).isValid() );

  set<int> emitted_samples;
  shared_ptr<SpecMeas> emitted_meas;
  Wt::Signals::connection conn = m_interspec->displayedSpectrumChanged().connect(
      [&]( SpecUtils::SpectrumType type, shared_ptr<SpecMeas> m, set<int> samples, vector<string> ){
        if( type == SpecUtils::SpectrumType::Foreground )
        {
          emitted_meas = m;
          emitted_samples = samples;
        }
      } );

  m_interspec->setSpectrum( meas, {}, SpecUtils::SpectrumType::Foreground, {} );
  conn.disconnect();

  const set<int> &displayed = m_interspec->displayedSamples( SpecUtils::SpectrumType::Foreground );
  BOOST_CHECK( emitted_meas == meas );
  BOOST_CHECK( !displayed.empty() );
  BOOST_CHECK( (emitted_samples == displayed) );
  BOOST_CHECK( (displayed == set<int>{1, 2}) ); // the background record isnt a valid foreground

  BOOST_CHECK_MESSAGE( m_manager->model()->index( meas ).isValid(),
                       "The displayed file was not added to the file model" );
}//SetSpectrumEmitsDisplayedSamplesAndAddsToModel


// Removing a file from the Spectrum Manager should un-display it from every spectrum type.
BOOST_FIXTURE_TEST_CASE( RemovingAFileUndisplaysItEverywhere, SessionFixture )
{
  const shared_ptr<SpecMeas> meas = make_three_record_file( "fore_and_back.txt" );
  m_manager->addFile( meas->filename(), meas );

  m_interspec->setSpectrum( meas, {1}, SpecUtils::SpectrumType::Foreground, {} );
  m_interspec->setSpectrum( meas, {3}, SpecUtils::SpectrumType::Background, {} );
  BOOST_REQUIRE( m_interspec->measurment(SpecUtils::SpectrumType::Background) == meas );

  m_manager->removeSpecMeas( meas, true );

  BOOST_CHECK( !m_interspec->measurment(SpecUtils::SpectrumType::Foreground) );
  BOOST_CHECK( !m_interspec->measurment(SpecUtils::SpectrumType::Background) );
  BOOST_CHECK( !m_manager->model()->index( meas ).isValid() );

  // And `addFile` of a file already in the model returns its existing row, rather than adding one.
  const shared_ptr<SpecMeas> other = make_three_record_file( "other.txt" );
  const shared_ptr<SpectraFileHeader> header = m_manager->addFile( other->filename(), other );
  const int nrows = m_manager->model()->rowCount();
  BOOST_CHECK( m_manager->addFile( other->filename(), other ) == header );
  BOOST_CHECK_EQUAL( m_manager->model()->rowCount(), nrows );
}//RemovingAFileUndisplaysItEverywhere


// A selected file row means all its records, unless some of its records are also selected (e.g.,
//  the user selected the file, then de-selected a record); in which case only those records.
BOOST_FIXTURE_TEST_CASE( SelectionHonorsSelectedRecords, SessionFixture )
{
  const shared_ptr<SpecMeas> meas = make_three_record_file( "selection.txt" );
  const shared_ptr<SpectraFileHeader> header = m_manager->addFile( meas->filename(), meas );
  const Wt::WModelIndex file_index = m_manager->model()->index( header );
  BOOST_REQUIRE( file_index.isValid() );
  BOOST_REQUIRE_EQUAL( m_manager->model()->rowCount( file_index ), 3 );

  RowStretchTreeView * const table = m_manager->treeView();

  table->setSelectedIndexes( { file_index } );
  BOOST_CHECK( (m_manager->selectedSampleNumbers() == set<int>{1, 2, 3}) );
  BOOST_CHECK( m_manager->selectedFile() == header );

  table->setSelectedIndexes( { file_index, file_index.child(0, 0), file_index.child(2, 0) } );
  BOOST_CHECK( (m_manager->selectedSampleNumbers() == set<int>{1, 3}) );

  // Just records, without the file row
  table->setSelectedIndexes( { file_index.child(1, 0) } );
  BOOST_CHECK( (m_manager->selectedSampleNumbers() == set<int>{2}) );
  BOOST_CHECK( m_manager->selectedFile() == header );

  // Records from two files is not a single-file selection
  const shared_ptr<SpecMeas> other = make_three_record_file( "selection_other.txt" );
  const shared_ptr<SpectraFileHeader> other_header = m_manager->addFile( other->filename(), other );
  const Wt::WModelIndex other_index = m_manager->model()->index( other_header );
  table->setSelectedIndexes( { file_index, other_index } );
  BOOST_CHECK( !m_manager->selectedFile() );
  BOOST_CHECK( m_manager->selectedSampleNumbers().empty() );

  // ...and asking to display such a selection shouldnt un-load whats currently displayed.
  m_interspec->setSpectrum( meas, {1}, SpecUtils::SpectrumType::Foreground, {} );
  m_manager->loadSelected( SpecUtils::SpectrumType::Foreground, false );
  BOOST_CHECK( m_interspec->measurment(SpecUtils::SpectrumType::Foreground) == meas );
}//SelectionHonorsSelectedRecords


// Summing a whole file gives a new one-record file, which must not keep the source files peaks,
//  displayed sample numbers, etc. (which are keyed by the source files sample numbers).
BOOST_FIXTURE_TEST_CASE( SumOfWholeFileDropsPerSampleState, SessionFixture )
{
  const shared_ptr<SpecMeas> meas = make_three_record_file( "to_sum.txt" );
  const shared_ptr<SpectraFileHeader> header = m_manager->addFile( meas->filename(), meas );

  // Displaying record 2 records {2} as the files displayed samples.
  m_interspec->setSpectrum( meas, {2}, SpecUtils::SpectrumType::Foreground, {} );
  BOOST_REQUIRE( (meas->displayedSampleNumbers() == set<int>{2}) );

  // A peak fit to record 1 only
  const deque<shared_ptr<const PeakDef>> peaks{ make_shared<const PeakDef>( 776.5, 1.5, 1000.0 ) };
  meas->setPeaks( peaks, {1} );

  const float single_live_time = meas->measurement( 1, meas->detector_names().front() )->live_time();

  const int nrows_before = m_manager->model()->rowCount();
  m_manager->treeView()->setSelectedIndexes( { m_manager->model()->index( header ) } );
  m_manager->sumSelectedSpectra();
  BOOST_REQUIRE_EQUAL( m_manager->model()->rowCount(), nrows_before + 1 );

  const shared_ptr<SpectraFileHeader> sum_header = m_manager->model()->fileHeader( nrows_before );
  BOOST_REQUIRE( sum_header );
  const shared_ptr<const SpecMeas> sum = sum_header->parseFile();
  BOOST_REQUIRE( sum && (sum != meas) );

  BOOST_CHECK_EQUAL( sum->num_measurements(), 1 );
  BOOST_REQUIRE_EQUAL( sum->sample_numbers().size(), 1 );
  BOOST_CHECK_CLOSE( sum->gamma_live_time(), 3.0f*single_live_time, 1.0E-3 );

  const set<int> sum_samples = sum->sample_numbers();
  const auto sum_peaks = sum->peaks( sum_samples );
  BOOST_CHECK_MESSAGE( !sum_peaks || sum_peaks->empty(),
                       "The sum picked up the peaks of a record of the source file" );
  BOOST_CHECK_MESSAGE( sum->displayedSampleNumbers().empty(),
                       "The sum kept the source files displayed sample numbers" );

  // The source file is untouched
  const auto src_peaks = std::const_pointer_cast<const SpecMeas>( meas )->peaks( {1} );
  BOOST_CHECK( src_peaks && (src_peaks->size() == 1) );
}//SumOfWholeFileDropsPerSampleState


// `displayFile` shows a files first foreground record as the foreground, and loads its single
//  background record as the background.
BOOST_FIXTURE_TEST_CASE( DisplayFilePicksForegroundAndBackgroundRecords, SessionFixture )
{
  const shared_ptr<SpecMeas> meas = make_three_record_file( "display_file.txt" );
  const shared_ptr<SpectraFileHeader> header = m_manager->addFile( meas->filename(), meas );
  const int row = m_manager->model()->index( header ).row();
  BOOST_REQUIRE( row >= 0 );

  m_manager->displayFile( row, meas, SpecUtils::SpectrumType::Foreground, false, false,
                          SpecMeasManager::VariantChecksToDo::None );

  BOOST_CHECK( m_interspec->measurment(SpecUtils::SpectrumType::Foreground) == meas );
  BOOST_CHECK( (m_interspec->displayedSamples(SpecUtils::SpectrumType::Foreground) == set<int>{1}) );
  BOOST_CHECK( m_interspec->measurment(SpecUtils::SpectrumType::Background) == meas );
  BOOST_CHECK( (m_interspec->displayedSamples(SpecUtils::SpectrumType::Background) == set<int>{3}) );
}//DisplayFilePicksForegroundAndBackgroundRecords


// When a file is replaced by another version of itself (e.g., "resume previous work"), the new
//  version takes its place everywhere it is displayed, so removing the old one un-displays nothing.
BOOST_FIXTURE_TEST_CASE( ReplacedFileTakesItsPlaceEverywhere, SessionFixture )
{
  const shared_ptr<SpecMeas> original = make_three_record_file( "original.txt" );
  const shared_ptr<SpecMeas> resumed = make_three_record_file( "resumed.txt" );
  m_manager->addFile( original->filename(), original );
  m_manager->addFile( resumed->filename(), resumed );

  m_interspec->setSpectrum( original, {2}, SpecUtils::SpectrumType::Foreground, {} );
  m_interspec->setSpectrum( original, {3}, SpecUtils::SpectrumType::Background, {} );

  m_manager->displayInPlaceOf( original, resumed );
  m_manager->removeSpecMeas( original, true );

  BOOST_CHECK( m_interspec->measurment(SpecUtils::SpectrumType::Foreground) == resumed );
  BOOST_CHECK( (m_interspec->displayedSamples(SpecUtils::SpectrumType::Foreground) == set<int>{2}) );
  BOOST_CHECK( m_interspec->measurment(SpecUtils::SpectrumType::Background) == resumed );
  BOOST_CHECK( (m_interspec->displayedSamples(SpecUtils::SpectrumType::Background) == set<int>{3}) );
  BOOST_CHECK( !m_manager->model()->index( original ).isValid() );
  BOOST_CHECK( m_manager->model()->index( resumed ).isValid() );
}//ReplacedFileTakesItsPlaceEverywhere


// Renaming a file, and setting a samples title, update the file and the table, and are undoable.
BOOST_FIXTURE_TEST_CASE( RenameAndTitleEditsAreUndoable, SessionFixture )
{
  const shared_ptr<SpecMeas> meas = make_three_record_file( "rename_me.txt" );
  const shared_ptr<SpectraFileHeader> header = m_manager->addFile( meas->filename(), meas );
  m_interspec->setSpectrum( meas, {1}, SpecUtils::SpectrumType::Foreground, {} );
  
  UndoRedoManager * const undo = m_interspec->undoRedoManager();
  BOOST_REQUIRE( undo && undo->canAddUndoRedoNow() );
  
  const Wt::WModelIndex file_index = m_manager->model()->index( header );
  BOOST_REQUIRE( file_index.isValid() );
  const string title1 = title_of( meas, 1 ), title2 = title_of( meas, 2 );
  
  BOOST_CHECK( m_manager->setFileName( meas, "  My Sum  " ) );
  BOOST_CHECK_EQUAL( meas->filename(), "My Sum" );
  BOOST_CHECK_EQUAL( cell_text( file_index ), "My Sum" );
  BOOST_CHECK( !m_manager->setFileName( meas, "   " ) );   // an empty name is rejected
  BOOST_CHECK( !m_manager->setFileName( meas, "My Sum" ) ); // as is no change
  BOOST_CHECK_EQUAL( meas->filename(), "My Sum" );
  
  BOOST_CHECK( m_manager->setSampleTitle( meas, 2, "Second record" ) );
  BOOST_CHECK_EQUAL( title_of( meas, 2 ), "Second record" );
  BOOST_CHECK_EQUAL( title_of( meas, 1 ), title1 );
  BOOST_CHECK_EQUAL( cell_text( file_index.child( 1, SpectraFileModel::kTitle ) ), "Second record" );
  
  undo->executeUndo();
  BOOST_CHECK_EQUAL( title_of( meas, 2 ), title2 );
  BOOST_CHECK_EQUAL( meas->filename(), "My Sum" );
  
  undo->executeUndo();
  BOOST_CHECK_EQUAL( meas->filename(), "rename_me.txt" );
  BOOST_CHECK_EQUAL( cell_text( file_index ), "rename_me.txt" );
  
  undo->executeRedo();
  BOOST_CHECK_EQUAL( meas->filename(), "My Sum" );
  
  undo->executeRedo();
  BOOST_CHECK_EQUAL( title_of( meas, 2 ), "Second record" );
}//RenameAndTitleEditsAreUndoable


// The table lets the user edit file names, the titles of samples, and the title of single-sample
//  files (but not of multi-sample files, as titles are per-sample); edits go through the model.
BOOST_FIXTURE_TEST_CASE( TableEditsNamesAndTitles, SessionFixture )
{
  SpectraFileModel * const model = m_manager->model();
  
  const shared_ptr<SpecMeas> multi = make_three_record_file( "multi.txt" );
  const Wt::WModelIndex multi_index = model->index( m_manager->addFile( multi->filename(), multi ) );
  const shared_ptr<SpecMeas> single = make_one_record_file( "single.txt" );
  const Wt::WModelIndex single_index = model->index( m_manager->addFile( single->filename(), single ) );
  BOOST_REQUIRE( multi_index.isValid() && single_index.isValid() );
  BOOST_REQUIRE_EQUAL( model->rowCount( multi_index ), 3 );
  BOOST_REQUIRE_EQUAL( model->rowCount( single_index ), 0 );
  
  const auto editable = [model]( const Wt::WModelIndex &index ) -> bool {
    return index.isValid() && model->flags( index ).test( Wt::ItemFlag::Editable );
  };
  
  const int title_col = SpectraFileModel::kTitle;
  BOOST_CHECK( editable( multi_index ) );
  BOOST_CHECK( !editable( model->index( multi_index.row(), title_col ) ) );
  BOOST_CHECK( editable( multi_index.child( 0, title_col ) ) );
  BOOST_CHECK( !editable( multi_index.child( 0, SpectraFileModel::kDisplayName ) ) );
  BOOST_CHECK( !editable( model->index( multi_index.row(), SpectraFileModel::kLiveTime ) ) );
  BOOST_CHECK( editable( model->index( single_index.row(), title_col ) ) );
  
  BOOST_CHECK( model->setData( multi_index, Wt::cpp17::any( Wt::WString("Renamed multi") ), Wt::ItemDataRole::Edit ) );
  BOOST_CHECK_EQUAL( multi->filename(), "Renamed multi" );
  BOOST_CHECK_EQUAL( cell_text( multi_index, Wt::ItemDataRole::Edit ), "Renamed multi" );
  
  // Not editable, so not changed
  BOOST_CHECK( !model->setData( model->index( multi_index.row(), SpectraFileModel::kLiveTime ),
                                Wt::cpp17::any( Wt::WString("5") ), Wt::ItemDataRole::Edit ) );
  
  // A sample row sets that samples title
  BOOST_CHECK( model->setData( multi_index.child( 1, title_col ), Wt::cpp17::any( Wt::WString("Rec 2") ),
                               Wt::ItemDataRole::Edit ) );
  BOOST_CHECK_EQUAL( title_of( multi, 2 ), "Rec 2" );
  BOOST_CHECK_EQUAL( cell_text( multi_index.child( 1, title_col ) ), "Rec 2" );
  
  // The file row of a multi-sample file only shows a title all its records share
  for( const int row : {0, 2} )
    BOOST_CHECK( model->setData( multi_index.child( row, title_col ), Wt::cpp17::any( Wt::WString("Rec 2") ),
                                 Wt::ItemDataRole::Edit ) );
  BOOST_CHECK_EQUAL( cell_text( model->index( multi_index.row(), title_col ) ), "Rec 2" );
  BOOST_CHECK( model->setData( multi_index.child( 0, title_col ), Wt::cpp17::any( Wt::WString("Rec 1") ),
                               Wt::ItemDataRole::Edit ) );
  BOOST_CHECK_EQUAL( cell_text( model->index( multi_index.row(), title_col ) ), "" );
  
  // A single-sample files title, from the file row
  BOOST_CHECK( model->setData( model->index( single_index.row(), title_col ),
                               Wt::cpp17::any( Wt::WString("Only record") ), Wt::ItemDataRole::Edit ) );
  BOOST_CHECK_EQUAL( title_of( single, *single->sample_numbers().begin() ), "Only record" );
  BOOST_CHECK_EQUAL( cell_text( model->index( single_index.row(), title_col ) ), "Only record" );
}//TableEditsNamesAndTitles


// While the (modal) Spectrum Manager is showing, a `BlockGuiUndoRedo` is active, which drops undo
//  steps; edits made in it must still be undoable once it closes.
BOOST_FIXTURE_TEST_CASE( EditWhileGuiBlockedIsUndoableAfter, SessionFixture )
{
  const shared_ptr<SpecMeas> meas = make_three_record_file( "blocked.txt" );
  m_manager->addFile( meas->filename(), meas );
  m_interspec->setSpectrum( meas, {1}, SpecUtils::SpectrumType::Foreground, {} );
  
  UndoRedoManager * const undo = m_interspec->undoRedoManager();
  BOOST_REQUIRE( undo && undo->canAddUndoRedoNow() );
  
  {
    UndoRedoManager::BlockGuiUndoRedo blocker;
    BOOST_REQUIRE( !undo->canAddUndoRedoNow() );
    BOOST_CHECK( m_manager->setFileName( meas, "Renamed while blocked" ) );
    BOOST_CHECK_EQUAL( meas->filename(), "Renamed while blocked" );
  }
  
  BOOST_REQUIRE( undo->canUndo() );
  undo->executeUndo();
  BOOST_CHECK_EQUAL( meas->filename(), "blocked.txt" );
  undo->executeRedo();
  BOOST_CHECK_EQUAL( meas->filename(), "Renamed while blocked" );
}//EditWhileGuiBlockedIsUndoableAfter


// An undo step for a file that has since been unloaded is skipped, rather than using up an undo.
BOOST_FIXTURE_TEST_CASE( UndoSkipsStepsOfUnloadedFiles, SessionFixture )
{
  const shared_ptr<SpecMeas> fore = make_three_record_file( "fore.txt" );
  m_manager->addFile( fore->filename(), fore );
  m_interspec->setSpectrum( fore, {1}, SpecUtils::SpectrumType::Foreground, {} );
  
  UndoRedoManager * const undo = m_interspec->undoRedoManager();
  BOOST_REQUIRE( undo && undo->canAddUndoRedoNow() );
  
  shared_ptr<SpecMeas> other = make_three_record_file( "other.txt" );
  m_manager->addFile( other->filename(), other );
  
  BOOST_CHECK( m_manager->setFileName( fore, "Fore renamed" ) );
  BOOST_CHECK( m_manager->setFileName( other, "Other renamed" ) ); // goes in the foregrounds history
  
  m_manager->removeSpecMeas( other, true );
  const weak_ptr<SpecMeas> weak_other = other;
  other.reset();
  BOOST_REQUIRE_MESSAGE( weak_other.expired(), "Something still holds the removed file" );
  
  undo->executeUndo();
  BOOST_CHECK_EQUAL( fore->filename(), "fore.txt" );
}//UndoSkipsStepsOfUnloadedFiles


// Files not being displayed are written to disk and released from memory when the Spectrum Manager
//  closes; edits to them must still be undoable (the file is re-read from its Spectrum Manager entry).
BOOST_FIXTURE_TEST_CASE( UndoEditOfFileReleasedFromMemory, SessionFixture )
{
  const shared_ptr<SpecMeas> fore = make_three_record_file( "displayed.txt" );
  m_manager->addFile( fore->filename(), fore );
  m_interspec->setSpectrum( fore, {1}, SpecUtils::SpectrumType::Foreground, {} );
  
  UndoRedoManager * const undo = m_interspec->undoRedoManager();
  BOOST_REQUIRE( undo && undo->canAddUndoRedoNow() );
  
  shared_ptr<SpecMeas> other = make_three_record_file( "not_displayed.txt" );
  const shared_ptr<SpectraFileHeader> header = m_manager->addFile( other->filename(), other );
  BOOST_CHECK( m_manager->setFileName( other, "Renamed, then released" ) );
  
  // Simulate the file being released and later re-read from disk (the real release writes the file
  //  on a server thread, which doesnt run in this test environment): the entry gets a new SpecMeas.
  const shared_ptr<SpecMeas> reread = make_shared<SpecMeas>();
  reread->uniqueCopyContents( *other );
  header->setMeasurmentInfo( reread );
  const weak_ptr<SpecMeas> weak_other = other;
  other.reset();
  m_manager->clearTempSpectrumInfoCache();
  BOOST_REQUIRE_MESSAGE( weak_other.expired(), "The original file object was not released" );
  BOOST_REQUIRE( m_manager->model()->index( header ).isValid() );
  BOOST_REQUIRE_EQUAL( reread->filename(), "Renamed, then released" );
  
  undo->executeUndo();
  BOOST_CHECK_EQUAL( reread->filename(), "not_displayed.txt" );
  BOOST_CHECK_EQUAL( header->displayName().toUTF8(), "not_displayed.txt" );
  
  undo->executeRedo();
  BOOST_CHECK_EQUAL( reread->filename(), "Renamed, then released" );
  BOOST_CHECK_EQUAL( header->displayName().toUTF8(), "Renamed, then released" );
}//UndoEditOfFileReleasedFromMemory


// Opening and leaving an editor without changes must not edit the file: browsers drop line breaks
//  from text inputs, and a sample's records (detectors) may have different titles.
BOOST_FIXTURE_TEST_CASE( UnchangedEditsLeaveTitlesAlone, SessionFixture )
{
  const shared_ptr<SpecMeas> three = make_three_record_file( "two_dets.txt" );
  const shared_ptr<const SpecUtils::Measurement> base = three->measurement( 1, three->detector_names().front() );
  BOOST_REQUIRE( base );
  
  // One sample, two detectors: one with a title (with a trailing line break), one without.
  const shared_ptr<SpecMeas> meas = make_shared<SpecMeas>();
  for( const string det : { "Aa1", "Ba1" } )
  {
    auto m = make_shared<SpecUtils::Measurement>( *base );
    m->set_detector_name( det );
    m->set_title( (det == string("Aa1")) ? "Cs137 @ 25 cm \n" : "" );
    meas->add_measurement( m, false );
  }
  meas->cleanup_after_load( SpecUtils::SpecFile::CleanupAfterLoadFlags::DontChangeOrReorderSamples );
  meas->set_filename( "two_dets.txt\n" );
  BOOST_REQUIRE_EQUAL( meas->sample_numbers().size(), 1 );
  BOOST_REQUIRE_EQUAL( meas->num_measurements(), 2 );
  
  const int sample = *meas->sample_numbers().begin();
  const auto titles = [&meas, sample]() -> vector<string> {
    vector<string> answer;
    for( const auto &m : meas->sample_measurements( sample ) )
      answer.push_back( m->title() );
    return answer;
  };
  const vector<string> original = titles();
  
  const Wt::WModelIndex index = m_manager->model()->index( m_manager->addFile( meas->filename(), meas ) );
  BOOST_REQUIRE( index.isValid() );
  const Wt::WModelIndex title_index = m_manager->model()->index( index.row(), SpectraFileModel::kTitle );
  
  // What an <input> would give back for the shown title, and file name
  BOOST_CHECK( !m_manager->setSampleTitle( meas, sample, "Cs137 @ 25 cm" ) );
  BOOST_CHECK( !m_manager->model()->setData( title_index, Wt::cpp17::any( Wt::WString("Cs137 @ 25 cm ") ),
                                             Wt::ItemDataRole::Edit ) );
  BOOST_CHECK( !m_manager->setFileName( meas, "two_dets.txt" ) );
  BOOST_CHECK( titles() == original );
  BOOST_CHECK_EQUAL( meas->filename(), "two_dets.txt\n" );
  
  // A real edit sets every records title
  BOOST_CHECK( m_manager->setSampleTitle( meas, sample, "Cs137 @ 50 cm" ) );
  BOOST_CHECK( (titles() == vector<string>{ "Cs137 @ 50 cm", "Cs137 @ 50 cm" }) );
}//UnchangedEditsLeaveTitlesAlone


// Edits held while the (modal) Spectrum Manager blocks undo/redo are separate user actions, so each
//  must become its own undo step - not be combined by the event loop they are released in.
BOOST_FIXTURE_TEST_CASE( HeldEditsAreSeparateUndoSteps, SessionFixture )
{
  const shared_ptr<SpecMeas> meas = make_three_record_file( "held.txt" );
  m_manager->addFile( meas->filename(), meas );
  m_interspec->setSpectrum( meas, {1}, SpecUtils::SpectrumType::Foreground, {} );
  
  UndoRedoManager * const undo = m_interspec->undoRedoManager();
  BOOST_REQUIRE( undo && undo->canAddUndoRedoNow() );
  
  {
    UndoRedoManager::EventLoopSentry loop; // as `InterSpecApp::notify(...)` does
    {
      UndoRedoManager::BlockGuiUndoRedo blocker;
      BOOST_CHECK( m_manager->setFileName( meas, "First" ) );
      BOOST_CHECK( m_manager->setFileName( meas, "Second" ) );
    }
    // Something else done in the same event loop as releasing the block (e.g., closing the dialog)
    BOOST_CHECK( m_manager->setSampleTitle( meas, 1, "Title in same loop" ) );
  }
  
  BOOST_CHECK_EQUAL( meas->filename(), "Second" );
  undo->executeUndo();
  BOOST_CHECK_EQUAL( meas->filename(), "Second" ); //only the title step
  undo->executeUndo();
  BOOST_CHECK_EQUAL( meas->filename(), "First" );
  undo->executeUndo();
  BOOST_CHECK_EQUAL( meas->filename(), "held.txt" );
}//HeldEditsAreSeparateUndoSteps


// A file not being displayed is written to a temporary file named after it; as the user can now
//  easily rename files, the name may contain path separators, which must not break the write.
BOOST_FIXTURE_TEST_CASE( TempFileForRenamedFile, SessionFixture )
{
  const shared_ptr<SpecMeas> meas = make_three_record_file( "plain.txt" );
  const shared_ptr<SpectraFileHeader> header = m_manager->addFile( meas->filename(), meas );
  BOOST_REQUIRE( m_manager->setFileName( meas, "../U/Pu: mix \"A\"" ) );
  
  header->saveToFileSystemImmediately( meas.get() );
  const string location = header->m_fileSystemLocation;
  BOOST_REQUIRE_MESSAGE( !location.empty(), "No temporary file location" );
  BOOST_CHECK_MESSAGE( SpecUtils::is_file( location ), "Temporary file not written: '" << location << "'" );
  
  const auto normalized_dir = []( const string &dir ) -> string {
    string answer = SpecUtils::lexically_normalize_path( dir );
    while( (answer.size() > 1) && ((answer.back() == '/') || (answer.back() == '\\')) )
      answer.pop_back();
    return answer;
  };
  BOOST_CHECK_EQUAL( normalized_dir( SpecUtils::parent_path( location ) ),
                     normalized_dir( InterSpecApp::tempDirectory() ) );
  
  SpecMeas reread;
  BOOST_CHECK( reread.load_file( location, SpecUtils::ParserType::N42_2012 ) );
  BOOST_CHECK_EQUAL( reread.num_measurements(), meas->num_measurements() );
}//TempFileForRenamedFile


namespace
{
/** A file that can be made to throw while being written, standing in for any problem creating the N42. */
class ThrowingSpecMeas : public SpecMeas
{
public:
  std::atomic<bool> m_throw{ false };
  /** If valid, writing sets `m_started`, and then waits on this. */
  std::shared_future<void> m_gate;
  mutable std::promise<void> m_started;

  virtual std::shared_ptr< ::rapidxml::xml_document<char> > create_2012_N42_xml() const override
  {
    if( m_gate.valid() )
    {
      m_started.set_value();
      m_gate.wait();
    }

    if( m_throw )
      throw runtime_error( "Test exception while writing N42" );

    return SpecMeas::create_2012_N42_xml();
  }

  static shared_ptr<ThrowingSpecMeas> make( const string &filename )
  {
    auto meas = make_shared<ThrowingSpecMeas>();
    meas->uniqueCopyContents( *SessionFixture::make_three_record_file( filename ) );
    return meas;
  }
};//class ThrowingSpecMeas


/** Waits, for up to 20 seconds, for something done on another thread. */
template<class Predicate>
bool wait_for( Predicate pred )
{
  for( int i = 0; (i < 20000) && !pred(); ++i )
    std::this_thread::sleep_for( std::chrono::milliseconds( 1 ) );
  return pred();
}


/** A file name no other test, or previous run of this one, will have made a temporary file for. */
string unique_name( const string &base )
{
  return SpecUtils::filename( SpecUtils::temp_file_name( base, InterSpecApp::tempDirectory() ) );
}


/** The temporary files currently on disk for the file `name`; `SpectraFileHeader` starts their names with it. */
set<string> temp_files( const string &name )
{
  const auto matches = []( const string &path, void *stem ) -> bool {
    return SpecUtils::starts_with( SpecUtils::filename(path), static_cast<const string *>(stem)->c_str() );
  };
  
  set<string> answer;
  string stem = name;
  for( const string &path : SpecUtils::ls_files_in_directory( InterSpecApp::tempDirectory(), matches, &stem ) )
    answer.insert( SpecUtils::filename( path ) );
  return answer;
}


string temp_location( const shared_ptr<const SpectraFileHeader> &header )
{
  std::lock_guard<std::recursive_mutex> lock( header->m_mutex );
  return header->m_fileSystemLocation;
}
}//namespace


// An exception while writing a file on the WServer's threads must be treated like any other failed write,
//  as nothing there would catch it.  And as `SpectraFileHeader` locks its own mutex, and then the
//  SpecMeas's, the error callback must not be called with the SpecMeas locked.
BOOST_FIXTURE_TEST_CASE( ThrowWhileSavingInClientThread, SessionFixture )
{
  const shared_ptr<ThrowingSpecMeas> meas = ThrowingSpecMeas::make( "client_thread_throw.n42" );
  meas->m_throw = true;

  const string filename = SpecUtils::temp_file_name( "client_thread_throw", InterSpecApp::tempDirectory() );

  std::promise<bool> called_unlocked;
  std::future<bool> result = called_unlocked.get_future();
  SpecMeas::save2012N42FileInClientThread( meas, filename, [&called_unlocked, meas](){
    const bool unlocked = std::async( std::launch::async, [meas]() -> bool {
      std::unique_lock<std::recursive_mutex> lock( meas->mutex(), std::try_to_lock );
      return lock.owns_lock();
    } ).get();
    called_unlocked.set_value( unlocked );
  } );

  BOOST_REQUIRE( result.wait_for( std::chrono::seconds(20) ) == std::future_status::ready );
  BOOST_CHECK_MESSAGE( result.get(), "Error callback was called with the SpecMeas locked" );

  SpecUtils::remove_file( filename );
}//ThrowWhileSavingInClientThread


// When a temporary file cant be written, the previous one must be kept, no partial file left behind, and
//  the SpecMeas - the only up to date copy of the users work - kept in memory.
BOOST_FIXTURE_TEST_CASE( FailedTempFileSaveKeepsWork, SessionFixture )
{
  const string name = unique_name( "failed_temp_save" );
  shared_ptr<ThrowingSpecMeas> meas = ThrowingSpecMeas::make( name );
  const auto header = make_shared<SpectraFileHeader>( false, m_interspec );
  header->setFile( name, meas );

  header->saveToFileSystem( meas );
  BOOST_REQUIRE( wait_for( [&](){ return SpecUtils::is_file( temp_location(header) ); } ) );
  const string first = temp_location( header );
  BOOST_REQUIRE( wait_for( [&](){ return meas.use_count() == 1; } ) );  //the write is completely done
  BOOST_CHECK( !header->m_cachedMeasurement );

  meas->set_remarks( { "An edit" } );
  meas->m_throw = true;
  header->saveToFileSystem( meas );
  BOOST_REQUIRE( wait_for( [&](){
    std::lock_guard<std::recursive_mutex> lock( header->m_mutex );
    return header->m_cachedMeasurement == meas;
  } ) );
  BOOST_REQUIRE( wait_for( [&](){ return meas.use_count() == 2; } ) );

  BOOST_CHECK_EQUAL( temp_location( header ), first );
  BOOST_CHECK( (temp_files( name ) == set<string>{ SpecUtils::filename(first) }) );

  // The user goes back to the file, with nothing else having kept it in memory
  const SpecMeas * const raw = meas.get();
  meas.reset();
  shared_ptr<SpecMeas> reopened = header->parseFile();
  BOOST_CHECK( reopened.get() == raw );
  BOOST_REQUIRE_EQUAL( reopened->remarks().size(), 1 );
  BOOST_CHECK_EQUAL( reopened->remarks()[0], "An edit" );

  // Once writing works again, the previous file is replaced
  dynamic_cast<ThrowingSpecMeas &>( *reopened ).m_throw = false;
  header->saveToFileSystem( reopened );
  BOOST_REQUIRE( wait_for( [&](){ return temp_location( header ) != first; } ) );
  BOOST_REQUIRE( wait_for( [&](){ return reopened.use_count() == 2; } ) );
  BOOST_CHECK( (temp_files( name ) == set<string>{ SpecUtils::filename( temp_location( header ) ) }) );

  SpecMeas reread;
  BOOST_REQUIRE( reread.load_file( temp_location( header ), SpecUtils::ParserType::N42_2012 ) );
  const vector<string> &remarks = reread.remarks();  //Will also have some about the file being created by InterSpec
  BOOST_CHECK( std::count( begin(remarks), end(remarks), "An edit" ) == 1 );
}//FailedTempFileSaveKeepsWork


// The header may be removed, or given a different SpecMeas, while the previous one is still being written;
//  the result of that write - good or bad - must then be ignored, and its file removed.
BOOST_FIXTURE_TEST_CASE( HeaderChangesDuringTempFileSave, SessionFixture )
{
  for( const bool do_throw : { true, false } )
  {
    for( const bool remove_header : { true, false } )
    {
      BOOST_TEST_CONTEXT( "do_throw=" << do_throw << ", remove_header=" << remove_header )
      {
        const string name = unique_name( "header_changes" );
        shared_ptr<ThrowingSpecMeas> meas = ThrowingSpecMeas::make( name );
        auto header = make_shared<SpectraFileHeader>( false, m_interspec );
        header->setFile( name, meas );

        std::promise<void> gate;
        meas->m_gate = gate.get_future().share();
        meas->m_throw = do_throw;
        std::future<void> started = meas->m_started.get_future();

        header->saveToFileSystem( meas );
        const bool did_start = (started.wait_for( std::chrono::seconds(20) ) == std::future_status::ready);

        const shared_ptr<SpecMeas> other = make_three_record_file( "header_changes_other.n42" );
        if( remove_header )
          header.reset();
        else
          header->setMeasurmentInfo( other );

        gate.set_value();
        BOOST_REQUIRE( did_start );
        BOOST_REQUIRE( wait_for( [&](){ return meas.use_count() == 1; } ) );

        BOOST_CHECK( temp_files( name ).empty() );
        if( header )
        {
          BOOST_CHECK( header->measurementIfInMemory() == other );
          BOOST_CHECK( header->parseFile() == other );
          BOOST_CHECK_EQUAL( temp_location( header ), "" );
        }
      }
    }//for( remove_header )
  }//for( do_throw )
}//HeaderChangesDuringTempFileSave


// When a SpecMeas is being destructed it cant be kept in memory, so if writing it fails, any changes since
//  the previous temporary file are lost: that file must be kept, and the user told.
BOOST_FIXTURE_TEST_CASE( FailedImmediateTempFileSaveTellsUser, SessionFixture )
{
  const string name = unique_name( "failed_immediate_save" );
  const shared_ptr<ThrowingSpecMeas> meas = ThrowingSpecMeas::make( name );
  const auto header = make_shared<SpectraFileHeader>( false, m_interspec );
  header->setFile( name, meas );

  header->saveToFileSystemImmediately( meas.get() );
  const string first = temp_location( header );
  BOOST_REQUIRE( SpecUtils::is_file( first ) );

  std::mutex messages_mutex;
  vector<string> messages;
  Wt::Signals::connection conn = m_interspec->messageLogged().connect( [&]( Wt::WString msg, int ){
    std::lock_guard<std::mutex> lock( messages_mutex );
    messages.push_back( msg.toUTF8() );
  } );

  meas->m_throw = true;
  BOOST_CHECK_NO_THROW( header->saveToFileSystemImmediately( meas.get() ) );
  BOOST_CHECK_EQUAL( temp_location( header ), first );
  BOOST_CHECK( (temp_files( name ) == set<string>{ SpecUtils::filename(first) }) );

  // Let the session run whats been posted to it
  const auto have_message = [&]() -> bool {
    std::lock_guard<std::mutex> lock( messages_mutex );
    for( const string &msg : messages )
    {
      if( msg.find( name ) != string::npos )
        return true;
    }
    return false;
  };
  m_lock.reset();
  m_env->endRequest();
  const bool told_user = wait_for( have_message );
  m_env->startRequest();
  m_lock.reset( new Wt::WApplication::UpdateLock(m_app) );
  conn.disconnect();

  BOOST_CHECK_MESSAGE( told_user, "User was not told changes may be lost" );
}//FailedImmediateTempFileSaveTellsUser


#if !defined(_WIN32)
// `write_2012_N42(...)` only says if the document could be created, so running out of disk space must also
//  be checked for, or else the previous temporary file would be replaced by a truncated one.
BOOST_FIXTURE_TEST_CASE( FullDiskIsAFailedSave, SessionFixture )
{
  const string name = unique_name( "full_disk" );
  const shared_ptr<SpecMeas> meas = make_three_record_file( name );
  const auto header = make_shared<SpectraFileHeader>( false, m_interspec );
  header->setFile( name, meas );
  header->saveToFileSystemImmediately( meas.get() );
  const string first = temp_location( header );
  BOOST_REQUIRE( SpecUtils::is_file( first ) );
  BOOST_REQUIRE( SpecUtils::file_size( first ) > 8192 );

  // Limiting the size of files gives the same failed `write(...)` as a full disk does
  struct rlimit orig_limit;
  BOOST_REQUIRE_EQUAL( getrlimit( RLIMIT_FSIZE, &orig_limit ), 0 );
  const auto orig_handler = signal( SIGXFSZ, SIG_IGN );
  struct rlimit limit = orig_limit;
  limit.rlim_cur = 8192;
  const int limited = setrlimit( RLIMIT_FSIZE, &limit );

  const string direct = SpecUtils::temp_file_name( name, InterSpecApp::tempDirectory() );
  const bool saved = meas->save2012N42File( direct );
  header->saveToFileSystemImmediately( meas.get() );

  setrlimit( RLIMIT_FSIZE, &orig_limit );
  signal( SIGXFSZ, orig_handler );
  SpecUtils::remove_file( direct );

  BOOST_REQUIRE_EQUAL( limited, 0 );
  BOOST_CHECK( !saved );
  BOOST_CHECK_EQUAL( temp_location( header ), first );
  BOOST_CHECK( (temp_files( name ) == set<string>{ SpecUtils::filename(first) }) );
}//FullDiskIsAFailedSave
#endif //#if !defined(_WIN32)


// Which columns are shown is stored as a comma-separated list of stable keys.
BOOST_AUTO_TEST_CASE( ColumnPreferenceString )
{
  typedef SpectraFileModel SFM;
  
  const vector<bool> parsed = SFM::visibleColumnsFromString( " Title, NotAColumn,GammaCps ,File" );
  BOOST_REQUIRE_EQUAL( parsed.size(), static_cast<size_t>(SFM::NumDisplayFields) );
  BOOST_CHECK( parsed[SFM::kDisplayName] );  // always shown
  BOOST_CHECK( parsed[SFM::kTitle] );
  BOOST_CHECK( parsed[SFM::kGammaCps] );
  BOOST_CHECK( !parsed[SFM::kLiveTime] );
  BOOST_CHECK_EQUAL( SFM::visibleColumnsToString( parsed ), "Title,GammaCps" );
  
  BOOST_CHECK( SFM::visibleColumnsFromString( "" )[SFM::kDisplayName] );
  
  // Every column has a unique key, and all of them round-trip
  set<string> keys;
  for( int i = 0; i < SFM::NumDisplayFields; ++i )
    keys.insert( SFM::columnKey( SFM::DisplayFields(i) ) );
  BOOST_CHECK_EQUAL( keys.size(), static_cast<size_t>(SFM::NumDisplayFields) );
  
  const vector<bool> all( SFM::NumDisplayFields, true );
  BOOST_CHECK( SFM::visibleColumnsFromString( SFM::visibleColumnsToString( all ) ) == all );
}//ColumnPreferenceString


// The default preference shows the title and the columns shown before the column menu existed.
BOOST_FIXTURE_TEST_CASE( DefaultColumnPreference, SessionFixture )
{
  typedef SpectraFileModel SFM;
  
  const string pref = UserPreferences::preferenceValue<std::string>( "SpecMgrColumns", m_interspec );
  const vector<bool> shown = SFM::visibleColumnsFromString( pref );
  for( const SFM::DisplayFields f : { SFM::kDisplayName, SFM::kTitle, SFM::kNumMeasurements, SFM::kLiveTime,
                                      SFM::kRealTime, SFM::kGammaCounts, SFM::kNeutronCounts, SFM::kSpectrumTime,
                                      SFM::kNumDetectors, SFM::kRiidResult, SFM::kUploadTime } )
    BOOST_CHECK_MESSAGE( shown[f], "Column " << SFM::columnKey(f) << " not shown by default" );
  
  for( const SFM::DisplayFields f : { SFM::kGammaCps, SFM::kNeutronCps, SFM::kSourceType, SFM::kNumChannels,
                                      SFM::kInstrument, SFM::kSerialNumber, SFM::kLocationName } )
    BOOST_CHECK_MESSAGE( !shown[f], "Column " << SFM::columnKey(f) << " shown by default" );
}//DefaultColumnPreference
