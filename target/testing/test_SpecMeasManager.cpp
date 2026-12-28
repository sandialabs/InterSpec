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
#include <cmath>
#include <deque>
#include <mutex>
#include <atomic>
#include <cctype>
#include <chrono>
#include <future>
#include <string>
#include <memory>
#include <thread>
#include <vector>
#include <fstream>
#include <sstream>
#include <algorithm>
#include <stdexcept>
#include <filesystem>
#include <functional>

#include <Wt/WEvent.h>
#include <Wt/WLineEdit.h>
#include <Wt/WTextArea.h>
#include <Wt/WPushButton.h>
#include <Wt/WContainerWidget.h>

#include "InterSpec/SwitchCheckbox.h"
#include "InterSpec/MoreNuclideInfo.h"
#include "InterSpec/SpecFileSummary.h"
#include "InterSpec/SimpleActivityCalc.h"
#include "InterSpec/MoreNuclideInfoDisplay.h"

#define BOOST_TEST_MODULE TestSpecMeasManager
#include <boost/test/included/unit_test.hpp>

#include <zlib.h>

#include <Wt/Utils.h>
#include <Wt/WAny.h>
#include <Wt/WText.h>
#include <Wt/WLineEdit.h>
#include <Wt/WEvent.h>
#include <Wt/WTextArea.h>
#include <Wt/WServer.h>
#include <Wt/WTreeView.h>
#include <Wt/WIOService.h>
#include <Wt/WFileUpload.h>
#include <Wt/WPushButton.h>
#include <Wt/WApplication.h>
#include <Wt/WModelIndex.h>
#include <Wt/Http/Request.h>
#include <Wt/Test/WTestEnvironment.h>

#include "rapidxml/rapidxml.hpp"
#include "rapidxml/rapidxml_print.hpp"

#include <nlohmann/json.hpp>

#include "SpecUtils/SpecFile.h"
#include "SpecUtils/Filesystem.h"
#include "SpecUtils/ParseUtils.h"
#include "SpecUtils/StringAlgo.h"
#include "SpecUtils/UriSpectrum.h"
#include "SpecUtils/EnergyCalibration.h"
#include "SpecUtils/UriLossySpectrum.h"

#include "InterSpec/PeakDef.h"
#include "InterSpec/DoseCalcWidget.h"
#include "InterSpec/SpecMeas.h"
#include "InterSpec/InterSpec.h"
#include "InterSpec/DecayWindow.h"
#include "InterSpec/ColorTheme.h"
#include "InterSpec/ZipArchive.h"
#include "InterSpec/InterSpecApp.h"
#include "InterSpec/SimpleDialog.h"
#include "InterSpec/UserPreferences.h"
#include "InterSpec/SpecMeasManager.h"
#include "InterSpec/SwitchCheckbox.h"
#include "InterSpec/PeakFitDetPrefs.h"
#include "InterSpec/SpecFileSummary.h"
#include "InterSpec/UseInfoWindow.h"
#include "InterSpec/ColorThemeWindow.h"
#include "InterSpec/InterSpecServer.h"
#include "InterSpec/UndoRedoManager.h"
#include "InterSpec/SpectraFileModel.h"
#include "InterSpec/DetectorPeakResponse.h"
#include "InterSpec/RowStretchTreeView.h"
#include "InterSpec/FileDragUploadResource.h"
#if( USE_BATCH_GUI_TOOLS )
#include "InterSpec/BatchGuiWidget.h"
#include "InterSpec/BatchGuiInputFile.h"
#endif
#include "InterSpec/DetectorPeakResponse.h"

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
  vector<string> m_dropped_files;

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
    for( const string &path : m_dropped_files )
      SpecUtils::remove_file( path );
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

  static string widget_text( Wt::WWidget * const widget )
  {
    const Wt::WText * const text = dynamic_cast<Wt::WText *>( widget );
    string answer = text ? (text->text().toUTF8() + "\n") : string();
    for( Wt::WWidget * const child : widget->children() )
      answer += widget_text( child );
    return answer;
  }

  /** All widgets of a type within `widget`. */
  template<class T>
  static vector<T *> widgets_of_type( Wt::WWidget * const widget )
  {
    vector<T *> answer;
    if( T * const w = dynamic_cast<T *>( widget ) )
      answer.push_back( w );
    for( Wt::WWidget * const child : widget->children() )
    {
      const vector<T *> below = widgets_of_type<T>( child );
      answer.insert( end(answer), begin(below), end(below) );
    }
    return answer;
  }

  /** The text of all open dialogs, except of the ones whose ids are in `ignore`. */
  string dialog_text( const set<string> &ignore = {} ) const
  {
    string answer;
    for( Wt::WWidget * const widget : m_app->domRoot()->children() )
      answer += (dynamic_cast<SimpleDialog *>( widget ) && !ignore.count( widget->id() )) ? widget_text( widget ) : string();
    return answer;
  }

  /** The first widget, within `widget`, that has the style class. */
  static Wt::WWidget *find_by_class( Wt::WWidget * const widget, const string &style_class )
  {
    if( widget->hasStyleClass( style_class ) )
      return widget;
    for( Wt::WWidget * const child : widget->children() )
    {
      if( Wt::WWidget * const found = find_by_class( child, style_class ) )
        return found;
    }
    return nullptr;
  }

  /** Opens a file with the given contents, as if it was dropped on the app, and returns what the user is told: the text of any
   new dialog, and all messages.
   */
  string drop_file( const string &name, const string &contents )
  {
    const string path = SpecUtils::temp_file_name( "dropped", InterSpecApp::tempDirectory() );
    m_dropped_files.push_back( path );  // the chooser of a file within a ZIP file needs the file later
    {
      ofstream output( path.c_str(), ios::out | ios::binary );
      output << contents;
    }

    string messages;
    Wt::Signals::connection conn = m_interspec->messageLogged().connect( [&messages]( Wt::WString msg, int ){
      messages += msg.toUTF8() + "\n";
    } );
    set<string> previous;
    for( Wt::WWidget * const widget : m_app->domRoot()->children() )
      previous.insert( widget->id() );
    m_manager->handleFileDropWorker( name, path, SpecUtils::SpectrumType::Foreground, m_app );
    conn.disconnect();

    return dialog_text( previous ) + messages;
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


// The "Enter URL" window takes links to every tool that has links, also when they have a web address in front.
BOOST_FIXTURE_TEST_CASE( EnterUrlOfEachTool, SessionFixture )
{
  function<void(Wt::WWidget *, const function<void(Wt::WWidget *)> &)> for_each_widget
    = [&for_each_widget]( Wt::WWidget *widget, const function<void(Wt::WWidget *)> &fcn ){
    fcn( widget );
    for( Wt::WWidget * const child : widget->children() )
      for_each_widget( child, fcn );
  };

  const string simple_activity = "simple-activity/?V=1&E=185.678635&N=U235&AGE=20.00 y&DIST=1.23 m&GEOM=Point";
  for( const string prefix : { "interspec://", "https://interspec.example.com/?_=/" } )
  {
    set<string> previous;
    for( Wt::WWidget * const widget : m_app->domRoot()->children() )
      previous.insert( widget->id() );

    SimpleDialog * const window = m_interspec->makeEnterAppUrlWindow();
    BOOST_REQUIRE( window );
    previous.insert( window->id() );

    Wt::WPushButton *okay = nullptr;
    for_each_widget( window, [&]( Wt::WWidget *w ){
      if( Wt::WTextArea * const text = dynamic_cast<Wt::WTextArea *>( w ) )
        text->setText( prefix + simple_activity );
      Wt::WPushButton * const button = dynamic_cast<Wt::WPushButton *>( w );
      okay = (button && (button->text().toUTF8() == "Okay")) ? button : okay;
    } );
    BOOST_REQUIRE( okay );
    okay->clicked().emit( Wt::WMouseEvent() );

    string error;
    for( Wt::WWidget * const widget : m_app->domRoot()->children() )
    {
      if( !dynamic_cast<SimpleDialog *>( widget ) || previous.count( widget->id() ) )
        continue;
      for_each_widget( widget, [&error]( Wt::WWidget *w ){
        const Wt::WText * const text = dynamic_cast<Wt::WText *>( w );
        error += text ? (text->text().toUTF8() + " ") : string();
      } );
    }
    BOOST_CHECK_MESSAGE( error.empty(), prefix << simple_activity << " gave: " << error );

    // This opens the tool, if the link did not
    SimpleActivityCalcWindow * const tool = m_interspec->showSimpleActivityCalcWindow();
    BOOST_REQUIRE( tool && tool->tool() );
    const string state = tool->tool()->encodeStateToUrl();
    BOOST_CHECK_MESSAGE( state.find( "1.23 m" ) != string::npos, prefix << simple_activity << " gave the state " << state );
    tool->tool()->handleAppUrl( "V=1&DIST=1 m&GEOM=Point" );
  }//for( loop over prefixes )
}//EnterUrlOfEachTool


// In the "File Meta-Info" tool, the "s" of "degrees" used to be taken as South, so the sign was reversed.
BOOST_FIXTURE_TEST_CASE( CoordinatesWithTheWordDegrees, SessionFixture )
{
  const shared_ptr<SpecMeas> meas = make_one_record_file( "degrees.txt" );
  m_interspec->setSpectrum( meas, {1}, SpecUtils::SpectrumType::Foreground, {} );
  SpecFileSummary * const tool = m_interspec->showFileMetaInfoTool( SpecUtils::SpectrumType::Foreground );
  BOOST_REQUIRE( tool );

  Wt::WLineEdit *latitude = nullptr, *longitude = nullptr;
  const function<void(Wt::WWidget *, bool)> visit = [&]( Wt::WWidget *widget, const bool find_edits ){
    SwitchCheckbox * const edit_switch = dynamic_cast<SwitchCheckbox *>( widget );
    if( edit_switch && !find_edits )
      edit_switch->checked().emit();
    Wt::WLineEdit * const edit = find_edits ? dynamic_cast<Wt::WLineEdit *>( widget ) : nullptr;
    if( edit && (edit->placeholderText().key() == "sfs-latitude-empty-text") )
      latitude = edit;
    if( edit && (edit->placeholderText().key() == "sfs-longitude-empty-text") )
      longitude = edit;
    for( Wt::WWidget * const child : widget->children() )
      visit( child, find_edits );
  };
  visit( tool, false );
  visit( tool, true );
  BOOST_REQUIRE( latitude && longitude );

  const double previous = 1.5;  //stays when the text is refused
  struct Case{ bool is_latitude; string text; double value; };
  const vector<Case> cases = {
    { true, "35.5", 35.5 }, { true, "35.5 deg", 35.5 }, { true, "35.5 degree", 35.5 }, { true, "35.5 deg S", -35.5 },
    { true, "35.5 degree S", -35.5 }, { true, "35.5\xC2\xB0 S", -35.5 }, { false, "106.62 deg W", -106.62 },
    { true, "35.5 degrees", 35.5 }, { true, "35.5 Degrees", 35.5 }, { true, "35.5degrees", 35.5 }, { true, "-35.5 degrees", -35.5 },
    { true, "35.5 degrees N", 35.5 }, { true, "35.5 degrees S", -35.5 }, { false, "106.62 degrees", 106.62 },
    { false, "-106.62 degrees", -106.62 }, { false, "106.62 degrees E", 106.62 }, { false, "106.62 degrees W", -106.62 },
    { true, "35 degrees 7' 24\"", 35.123333 }, { true, "35 degrees 7' 24\" S", -35.123333 },
    { true, "35.5 degs", 35.5 }, { true, "35.5degs", 35.5 }, { true, "35.5 degs.", 35.5 }, { true, "35.5 degs N", 35.5 },
    { true, "35.5 degs S", -35.5 }, { false, "106.62 degs", 106.62 }, { false, "106.62 degs W", -106.62 },
    { true, "35 degs 7 24", 35.123333 }, { true, "35.5 DEGREES", 35.5 }, { true, "35.5 DEGS N", 35.5 }, { true, "35.5 DEGS S", -35.5 },
    // Without a space, a capital "S" is South; all in capitals it could also be the plural, so it is refused
    { true, "35.5degS", -35.5 }, { true, "35.5DegS", -35.5 }, { true, "35.5degreeS", -35.5 }, { true, "35.5degN", 35.5 },
    { true, "35.5 deg s", -35.5 }, { true, "35.5DEGS", previous }
  };

  for( const Case &c : cases )
  {
    meas->set_position( previous, previous, {}, meas->measurements().at( 0 ) );
    Wt::WLineEdit * const edit = c.is_latitude ? latitude : longitude;
    edit->setText( Wt::WString::fromUTF8( c.text ) );
    edit->changed().emit();

    const shared_ptr<const SpecUtils::Measurement> record = meas->measurements().at( 0 );
    const double value = c.is_latitude ? record->latitude() : record->longitude();
    BOOST_CHECK_MESSAGE( fabs( value - c.value ) < 1.0E-5, "'" << c.text << "' gave "
                         << ((value == previous) ? string("an error") : std::to_string(value)) );
  }//for( loop over cases )
}//CoordinatesWithTheWordDegrees


// Coordinates of MicroRaider and Aram files; the "s" of "seconds" was taken as South, and text with "degrees" or "minutes" ignored.
BOOST_AUTO_TEST_CASE( CoordinatesOfFilesWithWords )
{
  struct Case{ string text; bool valid; double latitude, longitude; };
  const vector<Case> cases = {
    { "25\xC2\xB0" "47\"17.820' N / 80\xC2\xB0" "19\"25.500' W", true, 25.788283, -80.323750 },
    { "39deg 18min 15.2sec N / 124deg 13min 51.8sec W", true, 39.304222, -124.231056 },
    { "25 degree 47 minute 17.82 second N / 80 degree 19 minute 25.5 second W", true, 25.788283, -80.323750 },
    { "25 deg 47 min 17.82 sec S / 80 deg 19 min 25.5 sec E", true, -25.788283, 80.323750 },
    { "25deg 47min 17.82secS / 80deg 19min 25.5secE", true, -25.788283, 80.323750 },
    { "25 deg 47 min 17.82 sec South / 80 deg 19 min 25.5 sec East", true, -25.788283, 80.323750 },
    { "25 deg 47 min 17.82 seconds N / 80 deg 19 min 25.5 seconds E", true, 25.788283, 80.323750 },
    { "25 deg 47 min 17.82 secs N / 80 deg 19 min 25.5 secs E", true, 25.788283, 80.323750 },
    { "25 deg 47 min 17.82 seconds S / 80 deg 19 min 25.5 seconds W", true, -25.788283, -80.323750 },
    { "25 degrees 47 minutes 17.82 seconds N / 80 degrees 19 minutes 25.5 seconds E", true, 25.788283, 80.323750 },
    { "25 Degrees 47 Minutes 17.82 Seconds S / 80 Degrees 19 Minutes 25.5 Seconds W", true, -25.788283, -80.323750 },
    { "25 degs 47 mins 17.82 secs N / 80 degs 19 mins 25.5 secs W", true, 25.788283, -80.323750 },
    // Without a direction the sign is not known
    { "25 deg 47 min 17.82 sec / 80 deg 19 min 25.5 sec", false, 0.0, 0.0 },
    { "25 deg 47 min 17.82 seconds / 80 deg 19 min 25.5 seconds", false, 0.0, 0.0 }
  };

  for( const Case &c : cases )
  {
    double latitude = 0.0, longitude = 0.0;
    const bool valid = SpecUtils::parse_deg_min_sec_lat_lon( c.text.c_str(), c.text.size(), latitude, longitude );
    BOOST_CHECK_MESSAGE( valid == c.valid, "'" << c.text << "' was " << (valid ? "read" : "not read") );
    if( valid )
      BOOST_CHECK_MESSAGE( !c.valid || ((fabs(latitude - c.latitude) < 1.0E-5) && (fabs(longitude - c.longitude) < 1.0E-5)),
                           "'" << c.text << "' gave " << latitude << ", " << longitude );
  }//for( const Case &c : cases )
}//CoordinatesOfFilesWithWords


// Which of the two coordinates is the latitude is known from their direction letters, and not from their order.
BOOST_AUTO_TEST_CASE( CoordinatesOfFilesByDirection )
{
  struct Case{ string text; bool valid; double latitude, longitude; };
  const vector<Case> cases = {
    { "39deg 18min 15.2sec N / 80deg 13min 51.8sec W", true, 39.304222, -80.231056 },
    { "80deg 13min 51.8sec W / 39deg 18min 15.2sec N", true, 39.304222, -80.231056 },
    { "124deg 13min 51.8sec W / 39deg 18min 15.2sec N", true, 39.304222, -124.231056 },
    { "80\xC2\xB0" "19\"25.500' E / 25\xC2\xB0" "47\"17.820' S", true, -25.788283, 80.323750 },
    { "80 deg 19 min 25.5 seconds East / 25 deg 47 min 17.82 seconds South", true, -25.788283, 80.323750 },
    // Two latitudes, or two longitudes, are not a position
    { "39deg 18min 15.2sec N / 80deg 13min 51.8sec N", false, 0.0, 0.0 },
    { "39deg 18min 15.2sec W / 80deg 13min 51.8sec W", false, 0.0, 0.0 }
  };

  for( const Case &c : cases )
  {
    double latitude = 0.0, longitude = 0.0;
    const bool valid = SpecUtils::parse_deg_min_sec_lat_lon( c.text.c_str(), c.text.size(), latitude, longitude );
    BOOST_CHECK_MESSAGE( valid == c.valid, "'" << c.text << "' was " << (valid ? "read" : "not read") );
    if( valid )
      BOOST_CHECK_MESSAGE( !c.valid || ((fabs(latitude - c.latitude) < 1.0E-5) && (fabs(longitude - c.longitude) < 1.0E-5)),
                           "'" << c.text << "' gave " << latitude << ", " << longitude );
  }//for( const Case &c : cases )
}//CoordinatesOfFilesByDirection


// Aram files have been seen with the latitude after "Site Longitude:", and the longitude after "Site Latitude:"; but they may also be right.
BOOST_AUTO_TEST_CASE( CoordinatesOfAramFile )
{
  string channels;
  for( int i = 0; i < 1024; ++i )
    channels += " " + std::to_string( 10 + (i % 7) );
  const string event = "<event monitor_type=\"ARAM\" start_iso8601=\"2015-09-30T16:53:41.286Z\">\n"
    "<detectors><gamma type=\"mca\"><sample><channels size=\"1024\" realtime=\"22418\" livetime=\"21675\">"
    + channels + "</channels></sample></gamma></detectors>\n</event>\n";

  for( const string longitude : { "80deg 13min 51.8sec W", "124deg 13min 51.8sec W" } )
  {
    const string latitude = "39deg 18min 15.2sec N";
    const double expected_longitude = SpecUtils::istarts_with( longitude, "80" ) ? -80.231056 : -124.231056;
    for( const bool right_labels : { false, true } )
    {
      BOOST_TEST_CONTEXT( longitude << (right_labels ? ", with the right labels" : ", with exchanged labels") )
      {
        const string header = "20150930  09:24:12\nSite Name: Somewhere\nSite Longitude: " + (right_labels ? longitude : latitude)
                              + "\nSite Latitude: " + (right_labels ? latitude : longitude) + "\n";
        SpecUtils::SpecFile file;
        istringstream input( header + event );
        BOOST_REQUIRE( file.load_from_aram( input ) );
        BOOST_REQUIRE_EQUAL( file.num_measurements(), 1 );
        const shared_ptr<const SpecUtils::Measurement> record = file.measurements().at( 0 );
        BOOST_CHECK_MESSAGE( record->has_gps_info(), "The file has no position" );
        BOOST_CHECK_CLOSE( record->latitude(), 39.304222, 1.0E-3 );
        BOOST_CHECK_CLOSE( record->longitude(), expected_longitude, 1.0E-3 );
      }//BOOST_TEST_CONTEXT
    }//for( loop over whether the labels are right )
  }//for( loop over longitudes )
}//CoordinatesOfAramFile


// SPC files, text and binary, with the latitude and longitude in the usual order, or exchanged.
BOOST_FIXTURE_TEST_CASE( CoordinatesOfSpcFiles, SessionFixture )
{
  const shared_ptr<SpecMeas> meas = make_one_record_file( "gps.spc" );
  meas->set_position( -80.23, 39.31, {}, meas->measurements().at( 0 ) );

  const vector<int> &det_numbers = meas->detector_numbers();
  const set<int> dets( begin(det_numbers), end(det_numbers) );
  stringstream text_file, binary_file;
  BOOST_REQUIRE( meas->write_ascii_spc( text_file, meas->sample_numbers(), dets ) );
  BOOST_REQUIRE( meas->write_binary_spc( binary_file, SpecUtils::SpecFile::IntegerSpcType, meas->sample_numbers(), dets ) );

  const auto check_position = []( const SpecUtils::SpecFile &file, const string &text, const double tolerance ){
    BOOST_REQUIRE_EQUAL( file.num_measurements(), 1 );
    const shared_ptr<const SpecUtils::Measurement> record = file.measurements().at( 0 );
    BOOST_CHECK_MESSAGE( (fabs(record->latitude() - 39.31) < tolerance) && (fabs(record->longitude() + 80.23) < tolerance),
                         "'" << text << "' gave " << record->latitude() << ", " << record->longitude() );
  };//check_position

  for( const string gps : { "39 18 36.0 N / 80 13 48.0 W", "80 13 48.0 W / 39 18 36.0 N" } )
  {
    string contents = text_file.str();
    const size_t start = contents.find( "GPS  " );
    BOOST_REQUIRE( start != string::npos );
    contents.replace( start, contents.find( '\r', start ) - start, "GPS                   : " + gps );
    SpecUtils::SpecFile file;
    istringstream input( contents );
    BOOST_REQUIRE( file.load_from_iaea_spc( input ) );
    check_position( file, gps, 1.0E-4 );
  }//for( loop over orders in a text file )

  for( const bool exchange : { false, true } )
  {
    string contents = binary_file.str();
    const size_t lat_pos = contents.find( "Latitude 39 18 " ), lon_pos = contents.find( "Longitude 80 13 " );
    BOOST_REQUIRE( (lat_pos != string::npos) && (lon_pos != string::npos) );
    if( exchange )
    {
      const string latitude = contents.substr( lat_pos + 9, 10 ), longitude = contents.substr( lon_pos + 10, 10 );
      contents.replace( lat_pos + 9, 10, longitude );
      contents.replace( lon_pos + 10, 10, latitude );
    }
    SpecUtils::SpecFile file;
    istringstream input( contents );
    BOOST_REQUIRE( file.load_from_binary_spc( input ) );
    check_position( file, exchange ? "exchanged labels" : "usual labels", 1.0E-3 );
  }//for( loop over whether the two are exchanged in a binary file )
}//CoordinatesOfSpcFiles


// Every reference in the notes about a nuclide, like "[GNRIM]", or a web address, is listed below them.
BOOST_FIXTURE_TEST_CASE( ReferencesOfNuclideNotes, SessionFixture )
{
  const shared_ptr<const MoreNuclideInfo::MoreNucInfoDb> db = MoreNuclideInfo::MoreNucInfoDb::instance();
  BOOST_REQUIRE( db );

  m_env->setDocRoot( SpecUtils::lexically_normalize_path( SpecUtils::append_path( InterSpec::staticDataDirectory(), ".." ) ) );
  MoreNuclideInfoDisplay * const display = m_app->root()->addNew<MoreNuclideInfoDisplay>( nullptr, false );
  size_t num_with_address = 0;
  for( const auto &nuc_info : db->m_nuc_infos )
  {
    const string &notes = nuc_info.second.m_notes;
    if( notes.find( '[' ) == string::npos )
      continue;
    display->setNuclide( nuc_info.first, {} );
    ostringstream html;
    display->resolveString( "more-info", {}, html );
    BOOST_CHECK_MESSAGE( html.str().find( "not found" ) == string::npos, nuc_info.first->symbol << ": " << html.str() );

    const size_t pos = notes.find( "[http" );
    if( pos == string::npos )
      continue;
    num_with_address += 1;
    const string address = notes.substr( pos + 1, notes.find( ']', pos ) - pos - 1 );
    BOOST_CHECK_MESSAGE( html.str().find( "href=\"" + address + "\"" ) != string::npos,
                         nuc_info.first->symbol << " does not have a link to " << address );
  }//for( loop over nuclides with notes )
  BOOST_TEST_MESSAGE( num_with_address << " notes have a web address as a reference" );
}//ReferencesOfNuclideNotes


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


// When a detector efficiency file with an error is dropped on the app, the user is told what is wrong with it, instead of
//  only that it isn't a spectrum file.
BOOST_FIXTURE_TEST_CASE( InvalidDrfFileSaysWhatIsWrong, SessionFixture )
{
  const auto open_file = [&]( const string &contents ) -> string {
    const string path = SpecUtils::temp_file_name( "invalid_drf", InterSpecApp::tempDirectory() );
    {
      ofstream output( path.c_str(), ios::out | ios::binary );
      output << contents;
    }
    const string before = dialog_text();
    BOOST_CHECK( !m_manager->loadFromFileSystem( path, SpecUtils::SpectrumType::Foreground ) );
    SpecUtils::remove_file( path );

    string after = dialog_text();
    SpecUtils::ireplace_all( after, before.c_str(), "" );
    return after;
  };

  // The efficiency on line 8 is missing.  The text of the file is shown, so must be escaped.
  const string rows = "60,0.40\n122,0.60\n344,0.30\n662,0.15\n1173,0.09\n1332,0.08\n";
  const string comments = "# Efficiencies of a detector, for a point source that is 25 cm from the center of its face\n";
  string text = open_file( "Energy (keV),Efficiency\n" + rows + "1408,,<b>\n" + comments );
  BOOST_CHECK_MESSAGE( SpecUtils::contains( text, "line 8 ('1408,,&lt;b&gt;')" ), text );

  const string ecc_path = SpecUtils::append_path( InterSpec::staticDataDirectory(),
                                          "../target/testing/test_data/det_eff/Detective-X_in-situ.ecc" );
  vector<char> ecc_data;
  BOOST_REQUIRE_NO_THROW( SpecUtils::load_file_data( ecc_path.c_str(), ecc_data ) );
  string ecc( ecc_data.data() );
  BOOST_REQUIRE( SpecUtils::contains( ecc, "1.83227e-7" ) );
  SpecUtils::ireplace_all( ecc, "1.83227e-7", "**********" );
  text = open_file( ecc );
  BOOST_CHECK_MESSAGE( SpecUtils::contains( text, "7 numbers" ), text );

  // Other files give the message of the spectrum reader
  text = open_file( "This is not a spectrum, nor anything else.\n" + comments + comments );
  BOOST_CHECK_MESSAGE( SpecUtils::contains( text, "valid spectrum file" ), text );
  BOOST_CHECK_MESSAGE( !SpecUtils::contains( text, "detector efficiency file" ), text );
}//InvalidDrfFileSaysWhatIsWrong


// The same for tables of detectors and GammaQuant files, if none of their detectors can be read.
BOOST_FIXTURE_TEST_CASE( InvalidDrfTableSaysWhatIsWrong, SessionFixture )
{
  // The text of all open dialogs
  const function<string(Wt::WWidget *)> text_of = [&text_of]( Wt::WWidget *widget ) -> string {
    const Wt::WText * const text = dynamic_cast<Wt::WText *>( widget );
    string answer = text ? (text->text().toUTF8() + "\n") : string();
    for( Wt::WWidget * const child : widget->children() )
      answer += text_of( child );
    return answer;
  };

  const auto dialog_text = [&]() -> string {
    string answer;
    for( Wt::WWidget * const widget : m_app->domRoot()->children() )
      answer += dynamic_cast<SimpleDialog *>( widget ) ? text_of( widget ) : string();
    return answer;
  };

  const auto open_file = [&]( const string &contents ) -> string {
    const string path = SpecUtils::temp_file_name( "invalid_drf", InterSpecApp::tempDirectory() );
    {
      ofstream output( path.c_str(), ios::out | ios::binary );
      output << contents;
    }
    const string before = dialog_text();
    BOOST_CHECK( !m_manager->loadFromFileSystem( path, SpecUtils::SpectrumType::Foreground ) );
    SpecUtils::remove_file( path );

    string after = dialog_text();
    SpecUtils::ireplace_all( after, before.c_str(), "" );
    return after;
  };

  // The only detector of a table has a negative radius
  const string titles = "#Name\tRelative Eff\teff.c name\tc0\tc1\tc2\tc3\tc4\tc5\tc6\tc7\tp0\tp1\tp2\tCalib Distance\tRadius (cm)\tG factor\n";
  string text = open_file( titles + "Det\t\t3x3 NaI\t-9.20\t-0.66\t-0.096\t0\t0\t0\t0\t0\t0\t0\t0\t100\t-3.81\t0\n" );
  BOOST_CHECK_MESSAGE( SpecUtils::contains( text, "radius" ), text );
  BOOST_CHECK_MESSAGE( SpecUtils::contains( text, "detector efficiency file" ), text );

  // A row of a GammaQuant file has a cell less than the others
  text = open_file( "Detector ID,Det 0,Det 1\nCalibration Geometry,Point,Point\nComments,A comment,B comment\n"
                    "Far-Field Point Source Eff Cal?,Yes\n,,\nDetector Radius - a (cm),3.2,3.2\n"
                    "Source to Detector Face - d (cm),25,25\nSource Radius - r (cm),0,0\nDetector Setback (cm),0.5,0.5\n" );
  BOOST_CHECK_MESSAGE( SpecUtils::contains( text, "number of columns" ), text );
  BOOST_CHECK_MESSAGE( SpecUtils::contains( text, "detector efficiency file" ), text );

  // Text that only happens to have the words these files are recognized by is still not said to be a detector
  text = open_file( "A log of measurements, not a detector.\n Relative Efficiency was not measured, and Detector ID is not known.\n"
                    "The rest of this file is only here to make it longer than what is taken to be an empty file.\n" );
  BOOST_CHECK_MESSAGE( SpecUtils::contains( text, "valid spectrum file" ), text );
  BOOST_CHECK_MESSAGE( !SpecUtils::contains( text, "detector efficiency file" ), text );

  // A detector in an XML file, and a Make Detector Response CSV file, with a value that is not a number
  DetectorPeakResponse drf( "Det", "" );
  drf.fromExpOfLogPowerSeries( { -1.5f, -0.6f, -0.05f }, {}, 0.0, 76.2f, 1000.0f, 50.0f, 3000.0f,
                               DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic );
  rapidxml::xml_document<char> doc;
  drf.toXml( &doc, &doc );
  rapidxml::xml_node<char> * const node = doc.first_node( "DetectorPeakResponse" );
  BOOST_REQUIRE( node && node->first_node( "DetectorDiameter" ) );
  node->first_node( "DetectorDiameter" )->value( "abc" );
  string xml;
  rapidxml::print( std::back_inserter(xml), doc, 0 );
  text = open_file( xml );
  BOOST_CHECK_MESSAGE( SpecUtils::contains( text, "detector efficiency file" ), text );

  text = open_file( "# Detector Response Function generated by InterSpec 20260930T120000\n# Name,Det\n"
                    "# where x is energy in MeV\n"
                    "# Name,Relative Eff,eff.c name,c0,c1,c2,c3,c4,c5,c6,c7,p0,p1,p2,Calib Distance,Radius (cm),G factor,GeometryType\n"
                    "Det Intrinsic,50%,,-1.5,abc,-0.05,,,,,,,,,0.0,3.3,0.5,FarField\n" );
  BOOST_CHECK_MESSAGE( SpecUtils::contains( text, "detector efficiency file" ), text );

  // One that can be read, but without its covariance, which the user is told
  text = open_file( "# Detector Response Function generated by InterSpec 20260930T120000\n# Name,Det\n"
                    "# where x is energy in MeV\n"
                    "# Name,Relative Eff,eff.c name,c0,c1,c2,c3,c4,c5,c6,c7,p0,p1,p2,Calib Distance,Radius (cm),G factor,GeometryType\n"
                    "Det Intrinsic,50%,,-1.5,-0.6,-0.05,,,,,,,,,0.0,3.3,0.5,FarField\n"
                    "# 1 sigma Uncertainties,,,0.1,0.1,0.1\n# Cov row 0,0.01,abc,0\n" );
  BOOST_CHECK_MESSAGE( SpecUtils::contains( text, "covariance" ), text );
}//InvalidDrfTableSaysWhatIsWrong


// When a CSV of the Make Detector Response tool is dropped on the app, the user is told if a part of it could not be used, the
//  same as on the Import page, and as for a dropped file with a table of detectors.
BOOST_FIXTURE_TEST_CASE( DroppedMakeDrfCsvSaysWhatIsLeftOut, SessionFixture )
{
  const string csv =
    "# Detector Response Function generated by InterSpec 20260930T120000\r\n"
    "# Name,DroppedDet\r\n"
    "# where x is energy in keV\r\n"
    "# Name,Relative Eff @ 1332 keV,eff.c name,c0,c1,c2,c3,c4,c5,c6,c7,p0,p1,p2,Calib Distance,Radius (cm),G factor,GeometryType\r\n"
    "DroppedDet Intrinsic,50%,,-20,5,-0.5,,,,,,,,,0.0,3.81,0.5,FarField\r\n"
    "# Full width half maximum (FWHM) follows equation: FWHM = sqrt( A0 + A1*energy + A2/energy )\r\n"
    "# Energy in keV\r\n"
    "# ,A0,A1,A2\r\n"
    "Values,1.5,0.002,3\r\n"
    "Valid energy range: 50 keV to 3000 keV.\r\n";

  string text = drop_file( "good_drf.csv", csv );
  BOOST_CHECK_MESSAGE( SpecUtils::icontains( text, "Detector Response Function" ), text );
  BOOST_CHECK_MESSAGE( !SpecUtils::icontains( text, "not used" ), text );

  string bad = csv;
  SpecUtils::ireplace_all( bad, "Values,1.5,", "Values,#N/A," );
  text = drop_file( "bad_drf.csv", bad );
  BOOST_CHECK_MESSAGE( SpecUtils::icontains( text, "Detector Response Function" ), text );
  BOOST_CHECK_MESSAGE( SpecUtils::icontains( text, "FWHM was not used" ), text );

  // The text of the file is not taken as HTML
  bad = csv;
  SpecUtils::ireplace_all( bad, "Values,1.5,", "Values,<i>1.5</i>," );
  text = drop_file( "html_drf.csv", bad );
  BOOST_CHECK_MESSAGE( SpecUtils::contains( text, "&lt;i&gt;" ) && !SpecUtils::contains( text, "<i>" ), text );
}//DroppedMakeDrfCsvSaysWhatIsLeftOut


namespace
{
/** A one-record spectrum file with few counts, spread over many channels. */
shared_ptr<SpecMeas> make_low_count_file( const string &title, const size_t num_channel )
{
  auto counts = make_shared<vector<float>>( num_channel, 0.0f );
  for( size_t i = 0; i < 20; ++i )
  {
    (*counts)[100 + 37*i] = 1.0f;
    (*counts)[num_channel - 1 - i] = static_cast<float>( i % 7 );
  }

  auto cal = make_shared<SpecUtils::EnergyCalibration>();
  cal->set_polynomial( num_channel, {0.0f, 3000.0f/num_channel}, {} );

  auto m = make_shared<SpecUtils::Measurement>();
  m->set_gamma_counts( counts, 1.0f, 1.0f );
  m->set_energy_calibration( cal );
  m->set_title( title );

  auto meas = make_shared<SpecMeas>();
  meas->add_measurement( m, true );
  return meas;
}//make_low_count_file(...)


string pcf_of( const shared_ptr<const SpecMeas> &meas )
{
  stringstream strm;
  BOOST_REQUIRE( meas->write_pcf( strm ) );
  return strm.str();
}


string zip_of( const vector<pair<string,string>> &files, const bool compress = true )
{
  stringstream strm;
  ZipArchive::ZipWriter writer( strm );
  for( const pair<string,string> &file : files )
    writer.add_file( file.first, file.second, compress );
  writer.finish();
  return strm.str();
}
}//namespace


// Spectra with few counts compress hundreds of times.
BOOST_FIXTURE_TEST_CASE( LowCountSpectrumInZip, SessionFixture )
{
  const string data = pcf_of( make_low_count_file( "few", 16320 ) );
  string compressed( data.size(), '\0' );
  z_stream strm = {};
  BOOST_REQUIRE_EQUAL( deflateInit2( &strm, Z_DEFAULT_COMPRESSION, Z_DEFLATED, -MAX_WBITS, 8, Z_DEFAULT_STRATEGY ), Z_OK );
  strm.next_in = reinterpret_cast<Bytef *>( const_cast<char *>( data.data() ) );
  strm.avail_in = static_cast<uInt>( data.size() );
  strm.next_out = reinterpret_cast<Bytef *>( &compressed[0] );
  strm.avail_out = static_cast<uInt>( compressed.size() );
  BOOST_REQUIRE_EQUAL( deflate( &strm, Z_FINISH ), Z_STREAM_END );
  compressed.resize( strm.total_out );
  deflateEnd( &strm );
  BOOST_REQUIRE_GT( data.size(), 100*compressed.size() );

  // `ZipWriter` does not compress data that compresses this well, so have it write the already compressed data, and then
  //  correct the two headers of the file.
  string zip = zip_of( { {"low_counts.pcf", compressed} }, false );
  const uint32_t crc = static_cast<uint32_t>( crc32( 0L, reinterpret_cast<const Bytef *>( data.data() ),
                                                     static_cast<uInt>( data.size() ) ) );
  for( const size_t version_pos : { size_t(4), zip.find( "PK\x01\x02" ) + 6 } )
  {
    zip[version_pos + 4] = 8;  // DEFLATE
    for( size_t i = 0; i < 4; ++i )
    {
      zip[version_pos + 10 + i] = static_cast<char>( (crc >> 8*i) & 0xFF );
      zip[version_pos + 18 + i] = static_cast<char>( (data.size() >> 8*i) & 0xFF );
    }
  }

  const string msg = drop_file( "low_counts.zip", zip );
  const shared_ptr<const SpecUtils::Measurement> displayed
                              = m_interspec->displayedHistogram( SpecUtils::SpectrumType::Foreground );
  BOOST_REQUIRE_MESSAGE( displayed, "Not opened: " << msg );
  BOOST_CHECK_EQUAL( displayed->num_gamma_channels(), 16320 );
  BOOST_CHECK_EQUAL( displayed->gamma_count_sum(), 77.0 );
}//LowCountSpectrumInZip


// The user is told if it is the size of the contents that keeps a ZIP file from being opened.
BOOST_FIXTURE_TEST_CASE( TooLargeZipSaysSo, SessionFixture )
{
  string zip = zip_of( { {"spectrum.pcf", pcf_of( make_low_count_file( "few", 1024 ) )} } );
  const size_t entry_pos = zip.find( "PK\x01\x02" );  // the entry of the central directory
  BOOST_REQUIRE( entry_pos != string::npos );
  for( size_t i = 0; i < 4; ++i )
    zip[entry_pos + 24 + i] = '\xF0';

  const string msg = drop_file( "large.zip", zip );
  BOOST_CHECK( !m_interspec->displayedHistogram( SpecUtils::SpectrumType::Foreground ) );
  BOOST_CHECK_MESSAGE( SpecUtils::icontains( msg, "uncompressed size limit" ), msg );
  BOOST_CHECK_MESSAGE( !SpecUtils::icontains( msg, "invalid ZIP" ), msg );
}//TooLargeZipSaysSo


// Double-clicking either column of the list of files in a ZIP file opens that file, and nested ZIP files are not listed.
BOOST_FIXTURE_TEST_CASE( ChoosingFileInZip, SessionFixture )
{
  const string first = pcf_of( make_low_count_file( "first", 1024 ) );
  const string second = pcf_of( make_low_count_file( "second", 2048 ) );

  const auto displayed_channels = [this]() -> size_t {
    const shared_ptr<const SpecUtils::Measurement> hist
                              = m_interspec->displayedHistogram( SpecUtils::SpectrumType::Foreground );
    return hist ? hist->num_gamma_channels() : size_t(0);
  };

  drop_file( "two_files.zip", zip_of( { {"a.zip", "nested"}, {"b.pcf", first}, {"c.pcf", second} } ) );

  Wt::WTreeView * const table = dynamic_cast<Wt::WTreeView *>( find_by_class( m_app->domRoot(), "FilesInZipTable" ) );
  BOOST_REQUIRE( table );
  const shared_ptr<Wt::WAbstractItemModel> model = table->model();
  BOOST_REQUIRE_EQUAL( model->rowCount(), 2 );
  BOOST_CHECK_EQUAL( cell_text( model->index( 0, 0 ) ), "b.pcf" );
  BOOST_CHECK_EQUAL( cell_text( model->index( 1, 0 ) ), "c.pcf" );

  table->doubleClicked().emit( model->index( 1, 1 ), Wt::WMouseEvent() );
  BOOST_CHECK_EQUAL( displayed_channels(), 2048 );

  // With only one file that can be opened, there is nothing to choose
  drop_file( "one_file.zip", zip_of( { {"a.zip", "nested"}, {"b.pcf", first} } ) );
  BOOST_CHECK_EQUAL( displayed_channels(), 1024 );
}//ChoosingFileInZip


// The folders of a ZIP file are not files the user could open.
BOOST_FIXTURE_TEST_CASE( FolderInZip, SessionFixture )
{
  const string first = pcf_of( make_low_count_file( "first", 1024 ) );
  const string second = pcf_of( make_low_count_file( "second", 2048 ) );

  // With only one file, there is nothing to choose
  drop_file( "one_file.zip", zip_of( { {"spectra/", ""}, {"spectra/b.pcf", first}, {"__MACOSX/spectra/._b.pcf", "x"} } ) );
  const shared_ptr<const SpecUtils::Measurement> displayed
                              = m_interspec->displayedHistogram( SpecUtils::SpectrumType::Foreground );
  BOOST_CHECK( displayed && (displayed->num_gamma_channels() == 1024) );
  BOOST_CHECK( !find_by_class( m_app->domRoot(), "FilesInZipTable" ) );

  set<Wt::WWidget *> previous;
  for( Wt::WTreeView * const view : widgets_of_type<Wt::WTreeView>( m_app->domRoot() ) )
    previous.insert( view );
  drop_file( "two_files.zip", zip_of( { {"spectra/", ""}, {"spectra/b.pcf", first}, {"spectra/more/", ""},
                                        {"spectra/more/c.pcf", second} } ) );
  Wt::WTreeView *table = nullptr;
  for( Wt::WTreeView * const view : widgets_of_type<Wt::WTreeView>( m_app->domRoot() ) )
    table = (view->hasStyleClass( "FilesInZipTable" ) && !previous.count( view )) ? view : table;
  BOOST_REQUIRE( table );
  vector<string> names;
  for( int row = 0; row < table->model()->rowCount(); ++row )
    names.push_back( cell_text( table->model()->index( row, 0 ) ) );
  BOOST_CHECK_MESSAGE( (names == vector<string>{ "spectra/b.pcf", "spectra/more/c.pcf" }), names.size() << " entries" );

  const string msg = drop_file( "no_files.zip", zip_of( { {"spectra/", ""} } ) );
  BOOST_CHECK_MESSAGE( SpecUtils::icontains( msg, "invalid ZIP" ), msg );
}//FolderInZip


// macOS leaves a hidden ".DS_Store" file in many folders, which then ends up in ZIP files; it is not for the user to open.
BOOST_FIXTURE_TEST_CASE( HiddenMacFileInZip, SessionFixture )
{
  const string first = pcf_of( make_low_count_file( "first", 1024 ) );
  const string second = pcf_of( make_low_count_file( "second", 2048 ) );
  const auto displayed_channels = [this]() -> size_t {
    const shared_ptr<const SpecUtils::Measurement> hist
                              = m_interspec->displayedHistogram( SpecUtils::SpectrumType::Foreground );
    return hist ? hist->num_gamma_channels() : size_t(0);
  };

  // With only one file that can be opened, there is nothing to choose
  drop_file( "one_file.zip", zip_of( { {"s/", ""}, {"s/.DS_Store", string( 6148, 'x' )}, {"s/b.pcf", first},
                                       {"s/._b.pcf", "x"}, {"s/Thumbs.db", "x"}, {"desktop.ini", "x"} } ) );
  BOOST_CHECK_EQUAL( displayed_channels(), 1024 );
  BOOST_CHECK( !find_by_class( m_app->domRoot(), "FilesInZipTable" ) );

  set<Wt::WWidget *> previous;
  for( Wt::WTreeView * const view : widgets_of_type<Wt::WTreeView>( m_app->domRoot() ) )
    previous.insert( view );
  // Other files whose names start with a dot can be spectra
  drop_file( "two_files.zip", zip_of( { {".DS_Store", string( 6148, 'x' )}, {"s/.b.pcf", first}, {"s/c.pcf", second} } ) );
  Wt::WTreeView *table = nullptr;
  for( Wt::WTreeView * const view : widgets_of_type<Wt::WTreeView>( m_app->domRoot() ) )
    table = (view->hasStyleClass( "FilesInZipTable" ) && !previous.count( view )) ? view : table;
  BOOST_REQUIRE( table );
  string names;
  for( int row = 0; row < table->model()->rowCount(); ++row )
    names += cell_text( table->model()->index( row, 0 ) ) + ";";
  BOOST_CHECK_EQUAL( names, "s/.b.pcf;s/c.pcf;" );
}//HiddenMacFileInZip


// The copy of a dropped file, kept for a while so opening it can be redone, does not hold up closing InterSpec.
BOOST_AUTO_TEST_CASE( CloseAfterLargeNonSpectrumFile )
{
  // Drops a file on a new session, and gives the seconds it takes to close it.  This waits for all timers of the server, as
  //  is so for the apps; if it takes more than 15 seconds, the waiting is ended.
  const auto seconds_to_close = []( const size_t num_bytes ) -> double {
    auto session = make_unique<SessionFixture>();
    string contents = "%PDF-1.4\n";
    contents.resize( num_bytes, 'x' );
    const string msg = session->drop_file( "report.pdf", contents );
    BOOST_CHECK_MESSAGE( SpecUtils::icontains( msg, "document file" ), "The user was told '" << msg << "'" );

    boost::asio::io_context &io = Wt::WServer::instance()->ioService();
    promise<void> closed;
    thread watchdog( [&io, is_closed = closed.get_future()](){
      if( is_closed.wait_for( chrono::seconds(15) ) == future_status::timeout )
        io.stop();
    } );

    const auto start = chrono::steady_clock::now();
    session.reset();
    const chrono::duration<double> elapsed = chrono::steady_clock::now() - start;
    closed.set_value();
    watchdog.join();
    return elapsed.count();
  };//seconds_to_close

  BOOST_CHECK_LT( seconds_to_close( 60*1024 ), 10.0 );
  BOOST_CHECK_LT( seconds_to_close( 70*1024 ), 10.0 );
}//CloseAfterLargeNonSpectrumFile


// A ZIP file chosen in the "Open File..." dialog is handled like one that is dropped.  The uploaded files get deleted once they
//  are not needed any more, which for a ZIP file is when the user is done choosing from it.
BOOST_FIXTURE_TEST_CASE( ZipFromOpenFileDialog, SessionFixture )
{
  const string first = pcf_of( make_low_count_file( "first", 1024 ) );
  const string second = pcf_of( make_low_count_file( "second", 2048 ) );

  const auto open = [this]( const string &name, const string &contents ) {
    m_dropped_files.push_back( SpecUtils::temp_file_name( "uploaded", InterSpecApp::tempDirectory() ) );
    ofstream( m_dropped_files.back().c_str(), ios::out | ios::binary ) << contents;

    m_manager->startQuickUpload();
    const vector<Wt::WFileUpload *> uploads = widgets_of_type<Wt::WFileUpload>( m_app->domRoot() );
    BOOST_REQUIRE( !uploads.empty() );
    // As if the browser had sent the file; `Wt` deletes it together with the dialog
    const_cast<vector<Wt::Http::UploadedFile> &>( uploads.back()->uploadedFiles() )
                                .push_back( Wt::Http::UploadedFile( m_dropped_files.back(), name, "" ) );
    uploads.back()->uploaded().emit();
  };
  const auto displayed_channels = [this]() -> size_t {
    const shared_ptr<const SpecUtils::Measurement> hist
                              = m_interspec->displayedHistogram( SpecUtils::SpectrumType::Foreground );
    return hist ? hist->num_gamma_channels() : size_t(0);
  };

  const auto on_disk = [this](){ return SpecUtils::is_file( m_dropped_files.back() ); };

  open( "spectrum.pcf", second );
  BOOST_CHECK_EQUAL( displayed_channels(), 2048 );
  BOOST_CHECK( !on_disk() );

  open( "one_file.zip", zip_of( { {"b.pcf", first} } ) );
  BOOST_CHECK_EQUAL( displayed_channels(), 1024 );
  BOOST_CHECK( !on_disk() );
  BOOST_CHECK_MESSAGE( !SpecUtils::icontains( dialog_text(), "invalid ZIP" ), dialog_text() );

  open( "two_files.zip", zip_of( { {"b.pcf", first}, {"c.pcf", second} } ) );
  Wt::WTreeView * const table = dynamic_cast<Wt::WTreeView *>( find_by_class( m_app->domRoot(), "FilesInZipTable" ) );
  BOOST_REQUIRE( table );
  BOOST_CHECK( on_disk() );
  table->doubleClicked().emit( table->model()->index( 1, 0 ), Wt::WMouseEvent() );
  BOOST_CHECK_EQUAL( displayed_channels(), 2048 );
  BOOST_CHECK( !on_disk() );

  // The user cancels, instead of choosing a file
  open( "two_files.zip", zip_of( { {"b.pcf", first}, {"c.pcf", second} } ) );
  Wt::WWidget *window = find_by_class( m_app->domRoot(), "FilesInZipTable" );
  while( window && !dynamic_cast<AuxWindow *>( window ) )
    window = window->parent();
  BOOST_REQUIRE( window );
  BOOST_CHECK( on_disk() );
  AuxWindow::deleteAuxWindow( dynamic_cast<AuxWindow *>( window ) );
  BOOST_CHECK( !on_disk() );
  BOOST_CHECK_EQUAL( displayed_channels(), 2048 );

  open( "damaged.zip", "PK\x03\x04 is how a ZIP file starts" );
  BOOST_CHECK_MESSAGE( SpecUtils::icontains( dialog_text(), "invalid ZIP" ), dialog_text() );
  BOOST_CHECK_EQUAL( displayed_channels(), 2048 );
  BOOST_CHECK( !on_disk() );
}//ZipFromOpenFileDialog


// The desktop apps give the path of a dropped file, instead of uploading a copy of it; that is the users file, so stays.
BOOST_FIXTURE_TEST_CASE( DroppedUsersOwnFileIsKept, SessionFixture )
{
  const string first = pcf_of( make_low_count_file( "first", 1024 ) );
  const string second = pcf_of( make_low_count_file( "second", 2048 ) );
  FileDragUploadResource * const resource = m_manager->foregroundDragNDrop();

  const auto drop_own_file = [&]( const string &contents ){
    m_dropped_files.push_back( SpecUtils::temp_file_name( "own", InterSpecApp::tempDirectory() ) + ".zip" );
    ofstream( m_dropped_files.back().c_str(), ios::out | ios::binary ) << contents;
    resource->addLocalFiles( { m_dropped_files.back() } );
    BOOST_CHECK( resource->spooledFiles().empty() );
  };

  drop_own_file( zip_of( { {"b.pcf", first} } ) );
  BOOST_REQUIRE( m_interspec->displayedHistogram( SpecUtils::SpectrumType::Foreground ) );
  BOOST_CHECK_EQUAL( m_interspec->displayedHistogram( SpecUtils::SpectrumType::Foreground )->num_gamma_channels(), 1024 );
  BOOST_CHECK( SpecUtils::is_file( m_dropped_files.back() ) );

  drop_own_file( zip_of( { {"b.pcf", first}, {"c.pcf", second} } ) );
  Wt::WTreeView * const table = dynamic_cast<Wt::WTreeView *>( find_by_class( m_app->domRoot(), "FilesInZipTable" ) );
  BOOST_REQUIRE( table );
  table->doubleClicked().emit( table->model()->index( 1, 0 ), Wt::WMouseEvent() );
  BOOST_CHECK_EQUAL( m_interspec->displayedHistogram( SpecUtils::SpectrumType::Foreground )->num_gamma_channels(), 2048 );
  BOOST_CHECK( SpecUtils::is_file( m_dropped_files.back() ) );
}//DroppedUsersOwnFileIsKept


// Files chosen in the "Import Spectrum Files" dialog of the Spectrum Manager are handled the same way, and one that is not a
//  spectrum doesnt take the displayed foreground off the screen.
BOOST_FIXTURE_TEST_CASE( ImportSpectrumFilesDialog, SessionFixture )
{
  m_interspec->setSpectrum( make_low_count_file( "fore", 1024 ), {}, SpecUtils::SpectrumType::Foreground, {} );
  const auto num_channels = [this]( const SpecUtils::SpectrumType type ) -> size_t {
    const shared_ptr<const SpecUtils::Measurement> hist = m_interspec->displayedHistogram( type );
    return hist ? hist->num_gamma_channels() : size_t(0);
  };

  m_manager->uploadSpectrum();
  const vector<Wt::WFileUpload *> uploads = widgets_of_type<Wt::WFileUpload>( m_app->domRoot() );
  BOOST_REQUIRE_EQUAL( uploads.size(), 3 );  // foreground, background, and secondary
  const auto open = [&,this]( Wt::WFileUpload * const upload, const string &name, const string &contents ) {
    m_dropped_files.push_back( SpecUtils::temp_file_name( "uploaded", InterSpecApp::tempDirectory() ) );
    ofstream( m_dropped_files.back().c_str(), ios::out | ios::binary ) << contents;
    vector<Wt::Http::UploadedFile> &files = const_cast<vector<Wt::Http::UploadedFile> &>( upload->uploadedFiles() );
    files.assign( 1, Wt::Http::UploadedFile( m_dropped_files.back(), name, "" ) );
    upload->uploaded().emit();
  };

  open( uploads[0], "notes.txt", string( 200, 'x' ) );
  BOOST_CHECK_EQUAL( num_channels( SpecUtils::SpectrumType::Foreground ), 1024 );

  open( uploads[1], "back.zip", zip_of( { {"b.pcf", pcf_of( make_low_count_file( "back", 1024 ) )} } ) );
  BOOST_CHECK_EQUAL( num_channels( SpecUtils::SpectrumType::Background ), 1024 );

  open( uploads[0], "fore.pcf", pcf_of( make_low_count_file( "new", 2048 ) ) );
  BOOST_CHECK_EQUAL( num_channels( SpecUtils::SpectrumType::Foreground ), 2048 );
}//ImportSpectrumFilesDialog


// A ZIP file opened by the operating system ("open with", the Dock icon, ...) is handled like one that is dropped.
BOOST_FIXTURE_TEST_CASE( ZipOpenedByOperatingSystem, SessionFixture )
{
  const string first = pcf_of( make_low_count_file( "first", 1024 ) );
  const string second = pcf_of( make_low_count_file( "second", 2048 ) );

  const auto open = [this]( const string &name, const string &contents ) -> bool {
    m_dropped_files.push_back( SpecUtils::temp_file_name( "opened", InterSpecApp::tempDirectory() ) );
    ofstream( m_dropped_files.back().c_str(), ios::out | ios::binary ) << contents;
    return m_interspec->userOpenFileFromFilesystem( m_dropped_files.back(), name );
  };
  const auto displayed_channels = [this]() -> size_t {
    const shared_ptr<const SpecUtils::Measurement> hist
                              = m_interspec->displayedHistogram( SpecUtils::SpectrumType::Foreground );
    return hist ? hist->num_gamma_channels() : size_t(0);
  };

  // No spectrum is opened until the user chooses one
  BOOST_CHECK( !open( "two_files.zip", zip_of( { {"b.pcf", first}, {"c.pcf", second} } ) ) );
  BOOST_CHECK_EQUAL( dialog_text(), "" );
  Wt::WTreeView * const table = dynamic_cast<Wt::WTreeView *>( find_by_class( m_app->domRoot(), "FilesInZipTable" ) );
  BOOST_REQUIRE( table );
  BOOST_CHECK_EQUAL( displayed_channels(), 0 );
  table->doubleClicked().emit( table->model()->index( 1, 0 ), Wt::WMouseEvent() );
  BOOST_CHECK_EQUAL( displayed_channels(), 2048 );

  // The only file is opened right away, whatever the file is named
  BOOST_CHECK( open( "one_file.tmp", zip_of( { {"b.pcf", first} } ) ) );
  BOOST_CHECK_EQUAL( displayed_channels(), 1024 );
  BOOST_CHECK_EQUAL( dialog_text(), "" );

  BOOST_CHECK( !open( "damaged.zip", zip_of( { {"b.pcf", first} } ).substr( 0, 200 ) ) );
  BOOST_CHECK_MESSAGE( SpecUtils::icontains( dialog_text(), "invalid ZIP" ), dialog_text() );
}//ZipOpenedByOperatingSystem


// The session a file is opened in when the app is started by opening it stays the primary one, and keeps the file.
BOOST_AUTO_TEST_CASE( FileOpenedAtLaunch )
{
  set_test_data_dir();

  const string path = SpecUtils::temp_file_name( "at_launch", InterSpecApp::tempDirectory() );
  ofstream( path.c_str(), ios::out | ios::binary ) << zip_of( { {"b.pcf", pcf_of( make_low_count_file( "first", 1024 ) )} } );

  const string token = "opened-at-launch";
  BOOST_REQUIRE_EQUAL( InterSpecServer::add_allowed_session_token( token.c_str(),
                                                    InterSpecServer::SessionType::PrimaryAppInstance ), 0 );
  InterSpecServer::set_file_to_open_on_load( token.c_str(), path );

  Wt::Test::WTestEnvironment env( "", "", Wt::EntryPointType::Application );
  env.setAppRoot( SpecUtils::lexically_normalize_path( SpecUtils::append_path( InterSpec::staticDataDirectory(), ".." ) ) );
  env.setParameterMap( { {"apptoken", {token}} } );
  InterSpecApp * const app = new InterSpecApp( env );  // owned by `env`
  {
    Wt::WApplication::UpdateLock lock( app );
    const auto displayed = [app]() {
      return app->viewer()->displayedHistogram( SpecUtils::SpectrumType::Foreground );
    };

    BOOST_REQUIRE( app->viewer() && displayed() );
    BOOST_CHECK_EQUAL( displayed()->num_gamma_channels(), 1024 );
    BOOST_CHECK_EQUAL( InterSpecServer::session_status( token.c_str() ), 2 );
    BOOST_CHECK( InterSpecApp::isPrimaryWindowInstance() );

    app->clearSession();
    BOOST_CHECK( app->viewer() && !displayed() );
    BOOST_CHECK( InterSpecApp::isPrimaryWindowInstance() );
  }

  SpecUtils::remove_file( path );
}//FileOpenedAtLaunch


// Files and links given to a session that has not started yet are opened once it has.
BOOST_AUTO_TEST_CASE( FilesOpenedWhileStarting )
{
  set_test_data_dir();

  // The name has characters that need escaping in JSON
  const string dir = SpecUtils::temp_file_name( "while_starting", InterSpecApp::tempDirectory() );
  BOOST_REQUIRE_EQUAL( SpecUtils::create_directory( dir ), 1 );
#ifdef _WIN32
  const string first = SpecUtils::append_path( dir, "first.pcf" );
#else
  const string first = SpecUtils::append_path( dir, "5\" \\ first.pcf" );
#endif
  const string second = SpecUtils::append_path( dir, "second.pcf" );
  ofstream( first.c_str(), ios::out | ios::binary ) << pcf_of( make_low_count_file( "first", 1024 ) );
  ofstream( second.c_str(), ios::out | ios::binary ) << pcf_of( make_low_count_file( "second", 2048 ) );

  const string token = "opened-while-starting";
  BOOST_REQUIRE_EQUAL( InterSpecServer::add_allowed_session_token( token.c_str(),
                                                    InterSpecServer::SessionType::PrimaryAppInstance ), 0 );
  const auto open = [&token]( const string &path ) -> int {
    return InterSpecServer::open_file_in_session( token.c_str(), nlohmann::json::array( { path } ).dump().c_str() );
  };
  BOOST_CHECK_EQUAL( open( first ), 1 );
  BOOST_CHECK_EQUAL( open( second ), 1 );
  BOOST_CHECK( InterSpecServer::pass_app_url_to_session( token.c_str(), "interspec://dose/dose" ) );

  Wt::Test::WTestEnvironment env( "", "", Wt::EntryPointType::Application );
  env.setAppRoot( SpecUtils::lexically_normalize_path( SpecUtils::append_path( InterSpec::staticDataDirectory(), ".." ) ) );
  env.setParameterMap( { {"apptoken", {token}} } );
  InterSpecApp * const app = new InterSpecApp( env );  // owned by `env`
  {
    Wt::WApplication::UpdateLock lock( app );
    BOOST_REQUIRE( app->viewer() );

    const SpectraFileModel * const files = app->viewer()->fileManager()->model();
    const auto displayed_file = [app]() -> string {
      const shared_ptr<const SpecMeas> meas = app->viewer()->measurment( SpecUtils::SpectrumType::Foreground );
      return meas ? meas->filename() : string();
    };

    BOOST_CHECK_EQUAL( files->rowCount(), 2 );
    BOOST_CHECK_EQUAL( displayed_file(), SpecUtils::filename( second ) );
  }

  // From now on, files are opened right away, and the earlier ones are not opened again.  Like the native launchers do it, from
  //  a thread that is not in a session, and waits for this one.
  std::atomic<bool> done{ false };
  int num_opened = -100, not_a_session = -100;
  std::thread launcher( [&](){
    num_opened = open( first );
    not_a_session = InterSpecServer::open_file_in_session( "not-a-session", "[]" );
    done = true;
  } );
  env.endRequest();
  for( size_t i = 0; !done && (i < 3000); ++i )
    std::this_thread::sleep_for( std::chrono::milliseconds(20) );
  env.startRequest();
  BOOST_REQUIRE_MESSAGE( done, "The session did not open the file" );
  launcher.join();
  BOOST_CHECK_EQUAL( num_opened, 1 );
  BOOST_CHECK_EQUAL( not_a_session, -2 );

  {
    Wt::WApplication::UpdateLock lock( app );
    BOOST_CHECK_EQUAL( app->viewer()->fileManager()->model()->rowCount(), 2 );  //this file was open already
    const shared_ptr<const SpecMeas> meas = app->viewer()->measurment( SpecUtils::SpectrumType::Foreground );
    BOOST_REQUIRE( meas );
    BOOST_CHECK_EQUAL( meas->filename(), SpecUtils::filename( first ) );
  }

  SpecUtils::remove_file( first );
  SpecUtils::remove_file( second );
  SpecUtils::remove_file( dir );
}//FilesOpenedWhileStarting


#if( USE_BATCH_GUI_TOOLS )
/** A session as a native launcher (wxWidgets, Electron, macOS) starts it, and some files of the user to open in it.

 The files are the user's own, and not temporary copies, so they must always stay as they are.
 */
class LaunchedSession
{
public:
  const string m_token, m_dir;
  vector<pair<string,string>> m_files;  //path, and contents
  std::unique_ptr<Wt::Test::WTestEnvironment> m_env;
  InterSpecApp *m_app = nullptr;
  std::unique_ptr<Wt::WApplication::UpdateLock> m_lock;

  explicit LaunchedSession( const string &token )
  : m_token( token ),
    m_dir( SpecUtils::temp_file_name( token, InterSpecApp::tempDirectory() ) )
  {
    set_test_data_dir();
    BOOST_REQUIRE_EQUAL( SpecUtils::create_directory( m_dir ), 1 );
    BOOST_REQUIRE_EQUAL( InterSpecServer::add_allowed_session_token( m_token.c_str(),
                                                    InterSpecServer::SessionType::PrimaryAppInstance ), 0 );
  }

  ~LaunchedSession()
  {
    end();
    std::error_code ec;
#ifdef _WIN32
    std::filesystem::remove_all( std::filesystem::path( SpecUtils::convert_from_utf8_to_utf16( m_dir ) ), ec );
#else
    std::filesystem::remove_all( std::filesystem::path( m_dir ), ec );
#endif
  }

  void start()
  {
    m_env.reset( new Wt::Test::WTestEnvironment( "", "", Wt::EntryPointType::Application ) );
    m_env->setAppRoot( SpecUtils::lexically_normalize_path( SpecUtils::append_path( InterSpec::staticDataDirectory(), ".." ) ) );
    m_env->setParameterMap( { {"apptoken", {m_token}} } );
    m_app = new InterSpecApp( *m_env );  // owned by `m_env`
    m_lock.reset( new Wt::WApplication::UpdateLock( m_app ) );
    BOOST_REQUIRE( m_app->viewer() );
    pump( 200 );
  }

  void end()
  {
    m_lock.reset();
    m_env.reset();
    m_app = nullptr;
  }

  /** Lets the session run what other threads post to it, for `milliseconds`, or until `done`. */
  void pump( const int milliseconds, const std::function<bool()> &done = nullptr )
  {
    for( int i = 0; (i < milliseconds/20) && !(done && done()); ++i )
    {
      m_lock.reset();
      m_env->endRequest();
      std::this_thread::sleep_for( std::chrono::milliseconds(20) );
      m_env->startRequest();
      m_lock.reset( new Wt::WApplication::UpdateLock( m_app ) );
    }
  }

  string add_file( const string &name, const string &contents )
  {
    const string path = SpecUtils::append_path( m_dir, name );
    if( !SpecUtils::is_directory( SpecUtils::parent_path( path ) ) )
      BOOST_REQUIRE_EQUAL( SpecUtils::create_directory( SpecUtils::parent_path( path ) ), 1 );
    ofstream( path.c_str(), ios::out | ios::binary ) << contents;
    m_files.push_back( { path, contents } );
    return path;
  }

  string add_spectrum( const string &name )
  {
    return add_file( name, pcf_of( make_low_count_file( SpecUtils::filename(name), 1024 ) ) );
  }

  string add_color_theme( const string &name )
  {
    ColorTheme theme;
    theme.theme_name = "A theme from a file";
    return add_file( name, ColorTheme::toJson( theme ) );
  }

  /** Gives all of the files, and links, to the session at once.  A session that has started does this while we wait. */
  int open( const vector<string> &files )
  {
    const string json = nlohmann::json( files ).dump();
    if( !m_app )
      return InterSpecServer::open_file_in_session( m_token.c_str(), json.c_str() );

    std::atomic<int> answer{ -100 };
    std::thread launcher( [&](){ answer = InterSpecServer::open_file_in_session( m_token.c_str(), json.c_str() ); } );
    pump( 60*1000, [&answer](){ return (answer != -100); } );
    BOOST_REQUIRE_MESSAGE( answer != -100, "The session did not open the files" );
    launcher.join();
    pump( 200 );  //the batch tool adds its files a little later
    return answer;
  }

  vector<BatchGuiDialog *> batch_tools() const
  {
    return SessionFixture::widgets_of_type<BatchGuiDialog>( m_app->domRoot() );
  }

  /** The files in the batch tool: the names shown, and the paths. */
  vector<pair<string,string>> batch_files() const
  {
    vector<pair<string,string>> answer;
    for( BatchGuiInputSpectrumFile * const file : SessionFixture::widgets_of_type<BatchGuiInputSpectrumFile>( m_app->domRoot() ) )
      answer.push_back( { file->display_name(), file->path_to_file() } );
    return answer;
  }

  static vector<pair<string,string>> names_and_paths( const vector<string> &paths )
  {
    vector<pair<string,string>> answer;
    for( const string &path : paths )
      answer.push_back( { SpecUtils::filename( path ), path } );
    return answer;
  }

  /** The number of files opened in the "Spectrum Manager". */
  int num_opened() const
  {
    return m_app->viewer()->fileManager()->model()->rowCount();
  }

  string foreground() const
  {
    const shared_ptr<const SpecMeas> meas = m_app->viewer()->measurment( SpecUtils::SpectrumType::Foreground );
    return meas ? meas->filename() : string();
  }

  size_t num_theme_windows() const
  {
    return SessionFixture::widgets_of_type<ColorThemeWindow>( m_app->domRoot() ).size();
  }

  /** The list of files of the window that asks what to open from a ZIP file; null if there is no such window. */
  Wt::WWidget *zip_table() const
  {
    for( Wt::WTreeView * const view : SessionFixture::widgets_of_type<Wt::WTreeView>( m_app->domRoot() ) )
    {
      if( view->hasStyleClass( "FilesInZipTable" ) )
        return view;
    }
    return nullptr;
  }

  /** If Wt accepts clicks, etc., on a widget; only the modal window that was opened last gets them. */
  bool reacts( Wt::WWidget * const widget ) const
  {
    struct Access : public Wt::WApplication
    {
      static bool is_exposed( const Wt::WApplication * const app, Wt::WWidget * const w )
      {
        return (app->*(&Access::isExposed))( w );
      }
    };
    return widget && Access::is_exposed( m_app, widget );
  }

  /** Clicks on "Close" of the batch tool, if it reacts to that. */
  void close_batch_tool()
  {
    for( Wt::WPushButton * const button : SessionFixture::widgets_of_type<Wt::WPushButton>( batch_tools().at(0)->footer() ) )
    {
      if( (button->text().toUTF8() == "Close") && reacts( button ) )
      {
        button->clicked().emit( Wt::WMouseEvent() );
        break;
      }
    }
    pump( 200 );
  }

  void check_files_untouched( const string &when ) const
  {
    for( const pair<string,string> &file : m_files )
    {
      BOOST_REQUIRE_MESSAGE( SpecUtils::is_file( file.first ), "'" << file.first << "' was deleted " << when );
      ifstream input( file.first.c_str(), ios::in | ios::binary );
      const string contents( (std::istreambuf_iterator<char>( input )), std::istreambuf_iterator<char>() );
      BOOST_CHECK_MESSAGE( contents == file.second, "'" << file.first << "' was changed " << when );
    }
  }
};//class LaunchedSession


// Which files are taken to be spectra, and so count towards the four that open the batch tool, goes by their names.
BOOST_AUTO_TEST_CASE( FilesForBatchTool )
{
  LaunchedSession session( "files_for_batch_tool" );
  const string contents( 256, ' ' );
  vector<string> spectra, others;
  for( const char * const name : { "a.n42", "b.PCF", "c.csv", "d.xml", "e.txt", "f.lis", "g h.spc" } )
    spectra.push_back( session.add_file( name, contents ) );
  for( const char * const name : { "My det.drf.xml", "drfinfo.csv", "Efficiency.csv", "Detector.dat", "fit.act.shield.xml",
                                   "nuclides_releff.xml", "cal.CALp", "mine.ispkg", "theme.json", "det.ecc", "photo.jpg", "all.zip" } )
    others.push_back( session.add_file( name, contents ) );
  others.push_back( "interspec://decay/chain?nuclide=U238" );
  others.push_back( SpecUtils::append_path( session.m_dir, "not_there.n42" ) );

  vector<string> given = others;
  given.insert( begin(given) + 3, begin(spectra), end(spectra) );
  BOOST_CHECK( InterSpecApp::filesForBatchTool( given ) == spectra );

  given = others;
  given.insert( end(given), begin(spectra), begin(spectra) + 3 );
  BOOST_CHECK( InterSpecApp::filesForBatchTool( given ).empty() );
  given.push_back( spectra[3] );
  BOOST_CHECK_EQUAL( InterSpecApp::filesForBatchTool( given ).size(), 4 );
}//FilesForBatchTool


// Four or more spectrum files opened at once by the operating system ("open with", the Dock icon, ...) start the batch tool with
//  these files, like dropping them does; the files are the user's own, so they are neither deleted nor changed.
BOOST_AUTO_TEST_CASE( FourSpectraOpenBatchTool )
{
  LaunchedSession session( "four_spectra" );
  const vector<string> files{ session.add_spectrum( "one.pcf" ), session.add_spectrum( "two.n42" ),
                              session.add_spectrum( "a_folder/one.pcf" ), session.add_spectrum( "UPPER.SPC" ) };
  session.start();
  BOOST_CHECK( session.batch_tools().empty() );

  BOOST_CHECK_EQUAL( session.open( files ), 4 );
  BOOST_REQUIRE_MESSAGE( session.batch_tools().size() == 1, "The batch tool is not open" );
  BOOST_CHECK( session.batch_files() == LaunchedSession::names_and_paths( files ) );
  BOOST_CHECK_EQUAL( session.num_opened(), 0 );
  session.check_files_untouched( "by opening the batch tool" );

  // While the tool is open, more files are added to it, as when they are dropped on it
  const vector<string> more{ session.add_spectrum( "5.pcf" ), session.add_spectrum( "6.pcf" ), session.add_spectrum( "7.pcf" ),
                             session.add_spectrum( "8.pcf" ), session.add_spectrum( "9.pcf" ) };
  BOOST_CHECK_EQUAL( session.open( more ), 5 );
  BOOST_REQUIRE_EQUAL( session.batch_tools().size(), 1 );
  vector<string> all = files;
  all.insert( end(all), begin(more), end(more) );
  BOOST_CHECK( session.batch_files() == LaunchedSession::names_and_paths( all ) );

  // Once the files are read, they can be analyzed
  const auto num_read = [&session]() -> size_t {
    return session.batch_tools().at(0)->widget()->currentInputSpecMeas().size();
  };
  session.pump( 20*1000, [&](){ return (num_read() == all.size()); } );
  BOOST_CHECK_EQUAL( num_read(), all.size() );

  // The user removes a file from the list, then closes the tool, and later ends the session
  vector<BatchGuiInputSpectrumFile *> inputs = SessionFixture::widgets_of_type<BatchGuiInputSpectrumFile>( session.m_app->domRoot() );
  BOOST_REQUIRE( !inputs.empty() );
  inputs[0]->requestRemoveSelf();
  session.pump( 100 );
  BOOST_CHECK_EQUAL( session.batch_files().size(), all.size() - 1 );
  session.check_files_untouched( "by removing one from the list" );

  session.batch_tools().at(0)->reject();
  session.pump( 200 );
  BOOST_CHECK( session.batch_tools().empty() );
  session.check_files_untouched( "by closing the batch tool" );

  // It starts anew the next time, and is still open when the session ends
  BOOST_CHECK_EQUAL( session.open( files ), 4 );
  BOOST_REQUIRE_EQUAL( session.batch_tools().size(), 1 );
  BOOST_CHECK( session.batch_files() == LaunchedSession::names_and_paths( files ) );
  session.end();
  session.check_files_untouched( "by ending the session" );
}//FourSpectraOpenBatchTool


// The same for files that are given to a session that is still starting.
BOOST_AUTO_TEST_CASE( FourSpectraWhileStartingOpenBatchTool )
{
  LaunchedSession session( "four_spectra_starting" );
  const vector<string> files{ session.add_spectrum( "one.pcf" ), session.add_spectrum( "two.pcf" ),
                              session.add_spectrum( "three.pcf" ), session.add_spectrum( "four.pcf" ) };
  BOOST_CHECK_EQUAL( session.open( files ), 4 );
  session.start();
  BOOST_REQUIRE_MESSAGE( session.batch_tools().size() == 1, "The batch tool is not open" );
  BOOST_CHECK( session.batch_files() == LaunchedSession::names_and_paths( files ) );
  BOOST_CHECK_EQUAL( session.num_opened(), 0 );

  // The browser asks for the "Welcome" window a little after the start; it would keep the batch tool from being used
  InterSpec * const viewer = session.m_app->viewer();
  UserPreferences::setPreferenceValue<bool>( "ShowSplashScreen", true, viewer );
  const auto num_welcome = [&session]() -> size_t {
    return SessionFixture::widgets_of_type<UseInfoWindow>( session.m_app->domRoot() ).size();
  };
  viewer->showWelcomeDialog( false );
  session.pump( 200 );
  BOOST_CHECK_EQUAL( num_welcome(), 0 );

  session.batch_tools().at(0)->reject();
  session.pump( 200 );
  viewer->showWelcomeDialog( false );
  session.pump( 200 );
  BOOST_CHECK_EQUAL( num_welcome(), 1 );

  session.end();
  session.check_files_untouched( "by the batch tool" );
}//FourSpectraWhileStartingOpenBatchTool


// Files of another kind, and links, among four or more spectrum files are opened as always, and dont get into the batch tool.
//  Some open a modal window, which must not keep the batch tool from being used, and closed.
BOOST_AUTO_TEST_CASE( FourSpectraAndOthersOpenBatchTool )
{
  for( const bool zip : { false, true } )
  {
    for( const bool while_starting : { false, true } )
    {
      BOOST_TEST_CONTEXT( (zip ? "With a ZIP file" : "With a color theme") << (while_starting ? ", while starting" : "") )
      {
        LaunchedSession session( string("four_spectra_and_") + (zip ? "zip" : "theme") + (while_starting ? "_starting" : "") );
        const vector<string> spectra{ session.add_spectrum( "one.pcf" ), session.add_spectrum( "two.pcf" ),
                                      session.add_spectrum( "three.pcf" ), session.add_spectrum( "four.pcf" ) };
        vector<string> files = spectra;
        const string spectrum = pcf_of( make_low_count_file( "in_zip", 1024 ) );
        files.insert( begin(files) + 1, zip ? session.add_file( "two.zip", zip_of( { {"a.pcf", spectrum}, {"b.pcf", spectrum} } ) )
                                            : session.add_color_theme( "theme.json" ) );
        files.push_back( "interspec://decay/chain?nuclide=U238" );
        if( !while_starting )
          session.start();
        session.open( files );
        if( while_starting )
          session.start();

        BOOST_REQUIRE_MESSAGE( session.batch_tools().size() == 1, "The batch tool is not open" );
        BOOST_CHECK( session.batch_files() == LaunchedSession::names_and_paths( spectra ) );
        BOOST_CHECK_EQUAL( session.num_opened(), 0 );
        BOOST_CHECK_EQUAL( session.num_theme_windows(), (zip ? 0 : 1) );
        BOOST_CHECK_EQUAL( !!session.zip_table(), zip );
        BOOST_CHECK_EQUAL( SessionFixture::widgets_of_type<DecayWindow>( session.m_app->domRoot() ).size(), 1 );

        // The user can use the batch tool, and once it is closed, the other window
        BOOST_CHECK_MESSAGE( session.reacts( session.batch_tools()[0]->widget() ), "The batch tool ignores all clicks" );
        session.close_batch_tool();
        BOOST_CHECK( session.batch_tools().empty() );
        BOOST_CHECK( !session.m_app->viewer()->fileManager()->isBatchDialogShown() );
        if( zip )
          BOOST_CHECK( session.reacts( session.zip_table() ) );

        BOOST_CHECK_EQUAL( session.open( spectra ), 4 );
        BOOST_REQUIRE_MESSAGE( session.batch_tools().size() == 1, "The batch tool does not open again" );
        BOOST_CHECK( session.reacts( session.batch_tools()[0]->widget() ) );
        BOOST_CHECK( session.batch_files() == LaunchedSession::names_and_paths( spectra ) );
        session.end();
        session.check_files_untouched( "by the batch tool" );
      }//BOOST_TEST_CONTEXT
    }//for( const bool while_starting : { false, true } )
  }//for( const bool zip : { false, true } )
}//FourSpectraAndOthersOpenBatchTool


// InterSpec doesnt know the size of its window when it is started with the files; the batch tool must fit once it does, or its
//  buttons cant be reached.
BOOST_AUTO_TEST_CASE( BatchToolFitsWindow )
{
  LaunchedSession session( "batch_tool_fits_window" );
  BOOST_CHECK_EQUAL( session.open( { session.add_spectrum( "one.pcf" ), session.add_spectrum( "two.pcf" ),
                                     session.add_spectrum( "three.pcf" ), session.add_spectrum( "four.pcf" ) } ), 4 );
  session.start();
  BOOST_REQUIRE_EQUAL( session.batch_tools().size(), 1 );
  BatchGuiDialog * const dialog = session.batch_tools()[0];
  InterSpec * const viewer = session.m_app->viewer();

  // The dialog takes up to 95% of the height of the window; its padding and buttons need about 90 pixels
  for( const pair<int,double> height : { make_pair(580, 461.0), make_pair(850, 560.0), make_pair(600, 480.0) } )
  {
    viewer->layoutSizeChanged( 1280, height.first );
    BOOST_CHECK_CLOSE( dialog->widget()->height().toPixels(), height.second, 0.1 );
    BOOST_CHECK_CLOSE( dialog->widget()->minimumHeight().toPixels(), height.second, 0.1 );
    BOOST_CHECK_CLOSE( dialog->widget()->maximumHeight().toPixels(), height.second, 0.1 );
    BOOST_CHECK_CLOSE( dialog->widget()->width().toPixels(), 720.0, 0.1 );
  }
}//BatchToolFitsWindow


// Fewer than four spectrum files are opened one after the other, whatever else is opened with them.
BOOST_AUTO_TEST_CASE( FewSpectraDontOpenBatchTool )
{
  {
    LaunchedSession session( "three_spectra" );
    const vector<string> files{ session.add_spectrum( "one.pcf" ), session.add_spectrum( "two.pcf" ), session.add_spectrum( "three.pcf" ) };
    session.start();
    BOOST_CHECK_EQUAL( session.open( files ), 3 );
    BOOST_CHECK( session.batch_tools().empty() );
    BOOST_CHECK_EQUAL( session.num_opened(), 3 );
    BOOST_CHECK_EQUAL( session.foreground(), "three.pcf" );
    session.check_files_untouched( "by opening them" );
  }

  {
    LaunchedSession session( "three_spectra_and_others" );
    const vector<string> files{ session.add_spectrum( "one.pcf" ), session.add_color_theme( "theme.json" ), session.add_spectrum( "two.pcf" ),
                                session.add_spectrum( "three.pcf" ), "interspec://decay/chain?nuclide=U238" };
    session.start();
    BOOST_CHECK_EQUAL( session.open( files ), 4 );  //the theme is not counted
    BOOST_CHECK( session.batch_tools().empty() );
    BOOST_CHECK_EQUAL( session.num_opened(), 3 );
    BOOST_CHECK_EQUAL( session.foreground(), "three.pcf" );
    BOOST_CHECK_EQUAL( session.num_theme_windows(), 1 );
    BOOST_CHECK_EQUAL( SessionFixture::widgets_of_type<DecayWindow>( session.m_app->domRoot() ).size(), 1 );
  }

  {
    LaunchedSession session( "three_spectra_while_starting" );
    BOOST_CHECK_EQUAL( session.open( { session.add_spectrum( "one.pcf" ), session.add_spectrum( "two.pcf" ), session.add_spectrum( "three.pcf" ) } ), 3 );
    session.start();
    BOOST_CHECK( session.batch_tools().empty() );
    BOOST_CHECK_EQUAL( session.num_opened(), 3 );
    BOOST_CHECK_EQUAL( session.foreground(), "three.pcf" );
  }

  // Files that come one by one, however many and however soon after each other, are not opened "at once"
  for( const bool while_starting : { true, false } )
  {
    LaunchedSession session( while_starting ? "separate_requests_starting" : "separate_requests" );
    if( !while_starting )
      session.start();
    for( const char * const name : { "1.pcf", "2.pcf", "3.pcf", "4.pcf", "5.pcf" } )
      BOOST_CHECK_EQUAL( session.open( { session.add_spectrum( name ) } ), 1 );
    if( while_starting )
      session.start();
    BOOST_CHECK( session.batch_tools().empty() );
    if( while_starting )  //otherwise the user is asked how to open the second one
    {
      BOOST_CHECK_EQUAL( session.num_opened(), 5 );
      BOOST_CHECK_EQUAL( session.foreground(), "5.pcf" );
    }
  }

  {
    LaunchedSession session( "no_spectra" );
    vector<string> files;
    for( const char * const name : { "a.json", "b.json", "c.json", "d.json" } )
      files.push_back( session.add_color_theme( name ) );
    session.start();
    BOOST_CHECK_EQUAL( session.open( files ), 0 );
    BOOST_CHECK( session.batch_tools().empty() );
    BOOST_CHECK_EQUAL( session.num_theme_windows(), 1 );
  }
}//FewSpectraDontOpenBatchTool
#endif  //USE_BATCH_GUI_TOOLS


BOOST_FIXTURE_TEST_CASE( TarIsUnsupportedArchive, SessionFixture )
{
  // The header of a tar file: the name of its first file, and then "ustar" at byte 257
  string tar( 512, '\0' );
  const string name = "Centroid,Net_Area,FWHM.txt";
  tar.replace( 0, name.size(), name );
  tar.replace( 257, 5, "ustar" );
  tar += string( 1024, 'a' );

  const string msg = drop_file( "files.tar", tar );
  BOOST_CHECK_MESSAGE( SpecUtils::icontains( msg, "looks to be an archive file" ), msg );
}//TarIsUnsupportedArchive


// XML editors add a declaration to files InterSpec writes without one.
BOOST_FIXTURE_TEST_CASE( XmlFilesWithDeclaration, SessionFixture )
{
  DetectorPeakResponse drf( "Some detector", "" );
  drf.setIntrinsicEfficiencyFormula( "0.5", 5.0f, 1.0f, 0.0f, 3000.0f, DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic );
  rapidxml::xml_document<char> drf_doc, prefs_doc;
  drf.toXml( &drf_doc, &drf_doc );
  PeakFitDetPrefs().toXml( &prefs_doc, &prefs_doc );
  string drf_xml, prefs_xml;
  rapidxml::print( std::back_inserter(drf_xml), drf_doc, 0 );
  rapidxml::print( std::back_inserter(prefs_xml), prefs_doc, 0 );
  BOOST_REQUIRE( SpecUtils::starts_with( drf_xml, "<DetectorPeakResponse" ) );
  BOOST_REQUIRE( SpecUtils::starts_with( prefs_xml, "<PeakFitDetPrefs" ) );

  const string bom = "\xEF\xBB\xBF";
  for( const string &prolog : { string(), bom, string("<?xml version=\"1.0\"?>\n"),
                                bom + "<?xml version=\"1.0\" encoding=\"utf-8\"?>\r\n<!-- My <best> detector -->\r\n" } )
  {
    const string msg = drop_file( "detector.xml", prolog + drf_xml );
    BOOST_CHECK_MESSAGE( SpecUtils::icontains( msg, "Detector Response Function" ), "'" << prolog << "': " << msg );

    const string prefs_msg = drop_file( "prefs.xml", prolog + prefs_xml );
    BOOST_CHECK_MESSAGE( SpecUtils::icontains( prefs_msg, "applying peak fitting preferences" ),
                         "'" << prolog << "': " << prefs_msg );
  }

  // A detector within some other file is still not enough
  const string msg = drop_file( "other.xml", "<?xml version=\"1.0\"?><Other>" + drf_xml + "</Other>" );
  BOOST_CHECK_MESSAGE( !SpecUtils::icontains( msg, "Detector Response Function" ), msg );
}//XmlFilesWithDeclaration


BOOST_FIXTURE_TEST_CASE( ShortFiles, SessionFixture )
{
  m_interspec->setSpectrum( make_low_count_file( "fore", 1024 ), {}, SpecUtils::SpectrumType::Foreground, {} );

  const string calp = "#PeakEasy CALp File Ver:  4.00\r\nOffset (keV)  :  1.5\r\nGain (keV / Chan) :  3.0\r\n#END\r\n";
  BOOST_REQUIRE_LT( calp.size(), 128 );
  string msg = drop_file( "short.CALp", calp );
  BOOST_CHECK_MESSAGE( SpecUtils::icontains( msg, "contain an energy calibration" ), msg );
  BOOST_CHECK_MESSAGE( SpecUtils::icontains( msg, "Polynomial: 1.5, 3<" ), msg );
  BOOST_CHECK_MESSAGE( !SpecUtils::icontains( msg, "empty file" ), msg );

  // Notes after the calibration are ignored, also if they look a little like a part of one
  string with_pairs = calp;
  SpecUtils::ireplace_all( with_pairs, "#END", "Deviation Pairs        :  2\r\n7.7e+01 -1.0e+00\r\n2.614e+03  0.0e+00\r\n#END" );
  msg = drop_file( "notes.CALp", with_pairs + "Calibrated 2026-09-30 with Ba133, Cs137\r\nNotes: none\r\n" );
  BOOST_CHECK_MESSAGE( SpecUtils::icontains( msg, "Polynomial: 1.5, 3<" ), msg );
  BOOST_CHECK_MESSAGE( SpecUtils::icontains( msg, "Plus 2 deviation pairs" ), msg );

  for( const char * const notes : { "Gain: adjusted by hand\r\n",
                                    "\r\nThis CALp file was made with: InterSpec\r\n" } )
  {
    msg = drop_file( "notes.CALp", calp + notes );
    BOOST_CHECK_MESSAGE( SpecUtils::icontains( msg, "Polynomial: 1.5, 3<" ), "'" << notes << "': " << msg );
  }

  for( const char * const contents : { "", " \r\n \r\n", "nothing" } )
  {
    msg = drop_file( "short.txt", contents );
    BOOST_CHECK_MESSAGE( SpecUtils::icontains( msg, "empty file" ), "'" << contents << "': " << msg );
  }
}//ShortFiles


// Without a foreground, the user is told that this is why a file is not used.
BOOST_FIXTURE_TEST_CASE( CALpWithoutForeground, SessionFixture )
{
  string msg = drop_file( "cal.CALp", "#PeakEasy CALp File Ver:  4.00\r\nOffset (keV)  :  1.5\r\n"
                                            "Gain (keV / Chan) :  3.0\r\n#END\r\n" );
  BOOST_CHECK_MESSAGE( SpecUtils::icontains( msg, "No currently displayed foreground" ), msg );
  BOOST_CHECK_MESSAGE( !SpecUtils::icontains( msg, "interspec@sandia.gov" ), msg );

  msg = drop_file( "peaks.csv", "Centroid,  Net_Area,   Net_Area,      Peak, FWHM\r\n     keV,    Counts, Uncertainty,       CPS,  keV\r\n"
                                "  661.66,    1000.0,        40.0,   3.3e+00, 1.70\r\n" );
  BOOST_CHECK_MESSAGE( SpecUtils::icontains( msg, "load a foreground" ), msg );

#if( USE_REL_ACT_TOOL )
  msg = drop_file( "isotopics.xml", "<RelActCalcAuto version=\"0\"></RelActCalcAuto>" );
  BOOST_CHECK_MESSAGE( SpecUtils::icontains( msg, "load a foreground" ), msg );
#endif
}//CALpWithoutForeground


// A part of a CALp file that can not be read must not be left out silently, together with all that follows it.
BOOST_FIXTURE_TEST_CASE( CALpLineWithoutColon, SessionFixture )
{
  m_interspec->setSpectrum( make_low_count_file( "fore", 1024 ), {}, SpecUtils::SpectrumType::Foreground, {} );

  const string start = "#PeakEasy CALp File Ver:  4.00\r\nOffset (keV)  :  1.5\r\nGain (keV / Chan) :  3.0\r\n";
  const string pairs = "Deviation Pairs        :  2\r\n7.7e+01 -1.0e+00\r\n2.614e+03  0.0e+00\r\n";

  string msg = drop_file( "good.CALp", start + "2nd Order Coef  :  1e-5\r\n" + pairs + "#END\r\n" );
  BOOST_CHECK_MESSAGE( SpecUtils::icontains( msg, "Polynomial: 1.5, 3, 1" ), msg );
  BOOST_CHECK_MESSAGE( SpecUtils::icontains( msg, "Plus 2 deviation pairs" ), msg );

  // A missing colon, and more deviation pairs than the file says it has
  for( const string &bad : { "2nd Order Coef  1e-5\r\n" + pairs,
                             "Deviation Pairs        :  1\r\n7.7e+01 -1.0e+00\r\n2.614e+03  0.0e+00\r\n" + string("2nd Order Coef  :  1e-5\r\n") } )
  {
    msg = drop_file( "bad.CALp", start + bad + "#END\r\n" );
    BOOST_CHECK_MESSAGE( SpecUtils::icontains( msg, "calibration number 1" ), msg );
    BOOST_CHECK_MESSAGE( !SpecUtils::icontains( msg, "Polynomial: 1.5, 3<" ), msg );
  }
}//CALpLineWithoutColon


// If the "#END" of a calibration is missing, it must not be mixed with the one after it.
BOOST_FIXTURE_TEST_CASE( CALpWithoutEnd, SessionFixture )
{
  auto meas = make_shared<SpecMeas>();
  for( const char * const det : { "Aa1", "Ba1" } )
  {
    auto cal = make_shared<SpecUtils::EnergyCalibration>();
    cal->set_polynomial( 1024, {0.0f, 2.0f}, {} );
    auto m = make_shared<SpecUtils::Measurement>();
    m->set_sample_number( 1 );
    m->set_detector_name( det );
    m->set_gamma_counts( make_shared<vector<float>>( 1024, 5.0f ), 1.0f, 1.0f );
    m->set_energy_calibration( cal );
    meas->add_measurement( m, false );
  }
  meas->cleanup_after_load( SpecUtils::SpecFile::CleanupAfterLoadFlags::DontChangeOrReorderSamples );
  m_interspec->setSpectrum( meas, {1}, SpecUtils::SpectrumType::Foreground, {} );

  const string header = "#PeakEasy CALp File Ver:  4.00\r\n";
  const string first = header + "Offset (keV) : 1\r\nGain (keV / Chan) : 3\r\n2nd Order Coef : 1e-4\r\n"
                                "Deviation Pairs : 1\r\n661 -20\r\nDetector Name : Aa1\r\n";
  const string second = header + "Offset (keV) : 0\r\nGain (keV / Chan) : 2.5\r\nDetector Name : Ba1\r\n#END\r\n";

  SimpleDialog * const dialog = SimpleDialog::make();
  stringstream strm( first + second );
  BOOST_CHECK( m_manager->handleCALpFile( strm, dialog, true ) );
  const string msg = widget_text( dialog );
  dialog->accept();

  // Either each detector gets its own calibration, or the file is refused.
  typedef vector<float> coefs;
  const shared_ptr<const SpecUtils::EnergyCalibration> a = meas->measurement( 1, "Aa1" )->energy_calibration();
  const shared_ptr<const SpecUtils::EnergyCalibration> b = meas->measurement( 1, "Ba1" )->energy_calibration();
  const bool applied = (a->coefficients() == coefs{1.0f, 3.0f, 1.0E-4f}) && (a->deviation_pairs().size() == 1)
                       && (b->coefficients() == coefs{0.0f, 2.5f}) && b->deviation_pairs().empty();
  const bool refused = (a->coefficients() == coefs{0.0f, 2.0f}) && (b->coefficients() == coefs{0.0f, 2.0f})
                       && SpecUtils::icontains( msg, "calibration number" );
  const auto describe = []( const SpecUtils::EnergyCalibration &cal ) -> string {
    string answer;
    for( const float c : cal.coefficients() )
      answer += SpecUtils::printCompact( c, 5 ) + " ";
    return answer + "with " + std::to_string( cal.deviation_pairs().size() ) + " deviation pairs";
  };
  BOOST_CHECK_MESSAGE( applied || refused, "Aa1: " << describe( *a ) << "; Ba1: " << describe( *b ) << "; " << msg );
}//CALpWithoutEnd


// Each calibration in a CALp file is for the number of channels of its own detector, and if one cannot be read, none are used.
BOOST_FIXTURE_TEST_CASE( MultiDetectorCALp, SessionFixture )
{
  typedef shared_ptr<const SpecUtils::EnergyCalibration> cal_ptr;

  // Channel energies that are different for each detector
  const auto exact_cal = []( const size_t num_channel, const float scale ) -> cal_ptr {
    vector<float> energies( num_channel + 1 );
    for( size_t i = 0; i <= num_channel; ++i )
      energies[i] = scale * (i + 0.0001f*i*i);
    auto cal = make_shared<SpecUtils::EnergyCalibration>();
    cal->set_lower_channel_energy( num_channel, energies );
    return cal;
  };

  const auto calp_of = []( const cal_ptr &cal, const string &name ) -> string {
    stringstream strm;
    BOOST_REQUIRE( SpecUtils::write_CALp_file( strm, cal, name ) );
    return strm.str();
  };

  auto meas = make_shared<SpecMeas>();
  for( const pair<string,size_t> &det : { pair<string,size_t>{"Aa1", 1024}, pair<string,size_t>{"Ba1", 512} } )
  {
    auto m = make_shared<SpecUtils::Measurement>();
    m->set_sample_number( 1 );
    m->set_detector_name( det.first );
    m->set_gamma_counts( make_shared<vector<float>>( det.second, 5.0f ), 1.0f, 1.0f );
    m->set_energy_calibration( exact_cal( det.second, 2.0f ) );
    meas->add_measurement( m, false );
  }
  meas->cleanup_after_load( SpecUtils::SpecFile::CleanupAfterLoadFlags::DontChangeOrReorderSamples );
  m_interspec->setSpectrum( meas, {1}, SpecUtils::SpectrumType::Foreground, {} );

  // The upper energy of each detector
  const auto upper_energies = [&meas]() -> pair<int,int> {
    return { static_cast<int>( std::round( meas->measurement( 1, "Aa1" )->gamma_channel_lower( 1023 ) ) ),
             static_cast<int>( std::round( meas->measurement( 1, "Ba1" )->gamma_channel_lower( 511 ) ) ) };
  };

  // Returns what the user is told
  const auto apply = [&]( const string &calp ) -> string {
    SimpleDialog * const dialog = SimpleDialog::make();
    stringstream strm( calp );
    BOOST_CHECK( m_manager->handleCALpFile( strm, dialog, true ) );
    const string text = widget_text( dialog );
    dialog->accept();
    return text;
  };

  const auto expected = [&]( const float a_scale, const float b_scale ) -> pair<int,int> {
    return { static_cast<int>( std::round( exact_cal( 1024, a_scale )->energy_for_channel( 1023 ) ) ),
             static_cast<int>( std::round( exact_cal( 512, b_scale )->energy_for_channel( 511 ) ) ) };
  };

  BOOST_REQUIRE( upper_energies() == expected( 2.0f, 2.0f ) );

  // In either order
  const string extra = calp_of( exact_cal( 256, 1.0f ), "Ca1" );  //A detector the data doesnt have
  apply( calp_of( exact_cal( 1024, 1.0f ), "Aa1" ) + calp_of( exact_cal( 512, 1.5f ), "Ba1" ) );
  BOOST_CHECK( upper_energies() == expected( 1.0f, 1.5f ) );
  apply( calp_of( exact_cal( 512, 2.5f ), "Ba1" ) + extra + "# A comment\r\n" + calp_of( exact_cal( 1024, 3.0f ), "Aa1" ) + "Made today\r\n" );
  BOOST_CHECK( upper_energies() == expected( 3.0f, 2.5f ) );

  // The number of channels of a detector the data doesnt have doesnt matter
  const string large_extra = calp_of( exact_cal( 2048, 1.0f ), "Ca1" );
  apply( calp_of( exact_cal( 512, 1.5f ), "Ba1" ) + large_extra + calp_of( exact_cal( 1024, 2.0f ), "Aa1" ) + "Notes: none\r\n" );
  BOOST_CHECK( upper_energies() == expected( 2.0f, 1.5f ) );

  // A single calibration is for the displayed data, which has 1024 channels
  for( const string &single : { large_extra, calp_of( exact_cal( 2048, 1.0f ), "" ) } )
  {
    const string msg = apply( single );
    BOOST_CHECK_MESSAGE( SpecUtils::icontains( msg, "calibration number 1" ) && SpecUtils::icontains( msg, "(2048)" )
                         && SpecUtils::icontains( msg, "(1024)" ), msg );
    BOOST_CHECK( upper_energies() == expected( 2.0f, 1.5f ) );
  }

  // Problems with the second calibration: a mistyped number, or first line, no colons, a decimal comma, and too few, or too
  //  many, channels
  const string first = calp_of( exact_cal( 1024, 1.0f ), "Aa1" ), second = calp_of( exact_cal( 512, 1.0f ), "Ba1" );
  string bad_number = second, bad_header = second, no_colons = second;
  SpecUtils::ireplace_all( bad_number, "Exact Energies         :  512\r\n", "Exact Energies         :  512\r\nzero\r\n" );
  SpecUtils::ireplace_all( bad_header, "CALp File", "CAL File" );
  SpecUtils::ireplace_all( no_colons, ":", "" );
  BOOST_REQUIRE( (bad_number != second) && (bad_header != second) && (no_colons != second) );
  const string decimal_comma = "#PeakEasy CALp File Ver:  4.00\r\nOffset (keV)  :  1.5\r\nGain (keV / Chan) :  3,05\r\n"
                               "Detector Name  :  Ba1\r\n#END\r\n";
  for( const string &bad : { bad_number, bad_header, no_colons, decimal_comma, calp_of( exact_cal( 256, 1.0f ), "Ba1" ),
                             calp_of( exact_cal( 1024, 1.0f ), "Ba1" ) } )
  {
    const string msg = apply( first + bad );
    BOOST_CHECK_MESSAGE( SpecUtils::icontains( msg, "calibration number 2" ), msg );
    BOOST_CHECK( upper_energies() == expected( 2.0f, 1.5f ) );
  }
}//MultiDetectorCALp


#if( USE_REL_ACT_TOOL )
// The user is shown where the problem in an isotopics configuration is.
BOOST_FIXTURE_TEST_CASE( MalformedIsotopicsXml, SessionFixture )
{
  m_interspec->setSpectrum( make_low_count_file( "fore", 1024 ), {}, SpecUtils::SpectrumType::Foreground, {} );

  const string msg = drop_file( "isotopics.xml", "<RelActCalcAuto version=\"0\"><RoiRangeList><Roi <LowerEnergy>100</LowerEnergy>"
                                                 "</Roi></RoiRangeList></RelActCalcAuto>" );
  BOOST_CHECK_MESSAGE( SpecUtils::icontains( msg, "expected &gt;" ), msg );
  BOOST_CHECK_MESSAGE( SpecUtils::icontains( msg, "At: &lt;LowerEnergy&gt;100&lt;/LowerEnergy&gt;" ), msg );
}//MalformedIsotopicsXml
#endif


#if( USE_QR_CODES )
// A spectrum URI may be part of an email link.
BOOST_FIXTURE_TEST_CASE( SpectrumUriWithinMailTo, SessionFixture )
{
  SpecUtils::UrlSpectrum spec;
  spec.m_title = "From email";
  spec.m_source_type = SpecUtils::SourceType::Foreground;
  spec.m_energy_cal_coeffs = { 0.0f, 3.0f };
  spec.m_live_time = spec.m_real_time = 300;
  spec.m_channel_data.resize( 1024, 2 );

  const string plain = SpecUtils::url_encode_spectra( {spec}, 0, 1 ).at( 0 );
  const string mailto = SpecUtils::url_encode_spectra( {spec}, SpecUtils::EncodeOptions::AsMailToUri, 1 ).at( 0 );
  BOOST_REQUIRE( SpecUtils::istarts_with( mailto, "mailto:" ) );

  shared_ptr<const SpecMeas> previous;
  for( const string &uri : { "mailto:user@example.com?subject=spectrum&body=" + plain, mailto } )
  {
    m_interspec->handleAppUrl( uri );
    const shared_ptr<const SpecMeas> foreground = m_interspec->measurment( SpecUtils::SpectrumType::Foreground );
    BOOST_REQUIRE_MESSAGE( foreground && (foreground != previous), dialog_text() );
    BOOST_CHECK_EQUAL( foreground->num_gamma_channels(), 1024 );
    previous = foreground;
  }
}//SpectrumUriWithinMailTo


// Text in front of the part of a link that is for InterSpec, like the address of a web server, has to be left out by redo too.
BOOST_FIXTURE_TEST_CASE( RedoOfEnteredUrl, SessionFixture )
{
  m_interspec->setSpectrum( make_one_record_file( "foreground.txt" ), {1}, SpecUtils::SpectrumType::Foreground, {} );
  UndoRedoManager * const undo = m_interspec->undoRedoManager();
  BOOST_REQUIRE( undo && undo->canAddUndoRedoNow() );

  string messages;
  m_interspec->messageLogged().connect( [&messages]( Wt::WString msg, int ){ messages += msg.toUTF8() + "\n"; } );

  for( const string prefix : { "interspec:/", "https://interspec.example.com/?_=" } )
  {
    SimpleDialog * const window = m_interspec->makeEnterAppUrlWindow();
    BOOST_REQUIRE( window );
    const vector<Wt::WTextArea *> text = widgets_of_type<Wt::WTextArea>( window );
    BOOST_REQUIRE_EQUAL( text.size(), 1 );
    text[0]->setText( prefix + "/dose/dose?VER=1&NUC=Cs137&AGE=20 y&DIST=123 cm" );
    for( Wt::WPushButton * const button : widgets_of_type<Wt::WPushButton>( window ) )
    {
      if( button->text().toUTF8() == "Okay" )
      {
        button->clicked().emit( Wt::WMouseEvent() );
        break;
      }
    }
    BOOST_CHECK_MESSAGE( dialog_text().find( "Error" ) == string::npos, dialog_text() );
    const string state = m_interspec->showDoseTool()->tool()->encodeStateToUrl();
    BOOST_CHECK_MESSAGE( state.find( "DIST=123 cm" ) != string::npos, state );

    while( undo->canUndo() )
      undo->executeUndo();
    while( undo->canRedo() )
      undo->executeRedo();
    BOOST_CHECK_EQUAL( messages, "" );
    BOOST_CHECK_EQUAL( m_interspec->showDoseTool()->tool()->encodeStateToUrl(), state );
  }
}//RedoOfEnteredUrl


// Latitudes and longitudes typed into the "File Meta-Info" tool
BOOST_FIXTURE_TEST_CASE( TypedInCoordinates, SessionFixture )
{
  const shared_ptr<SpecMeas> meas = make_one_record_file( "coordinates.txt" );
  m_interspec->setSpectrum( meas, {1}, SpecUtils::SpectrumType::Foreground, {} );
  SpecFileSummary * const tool = m_interspec->showFileMetaInfoTool( SpecUtils::SpectrumType::Foreground );
  BOOST_REQUIRE( tool );
  for( SwitchCheckbox * const edit : widgets_of_type<SwitchCheckbox>( tool ) )
    edit->checked().emit();

  Wt::WLineEdit *latitude = nullptr, *longitude = nullptr;
  for( Wt::WLineEdit * const edit : widgets_of_type<Wt::WLineEdit>( tool ) )
  {
    latitude = (edit->placeholderText().key() == "sfs-latitude-empty-text") ? edit : latitude;
    longitude = (edit->placeholderText().key() == "sfs-longitude-empty-text") ? edit : longitude;
  }
  BOOST_REQUIRE( latitude && longitude );

  string messages;
  m_interspec->messageLogged().connect( [&messages]( Wt::WString msg, int ){ messages += msg.toUTF8() + "\n"; } );

  const double refused = -999.0;
  struct Case{ bool is_latitude; string text; double value; };
  const vector<Case> cases = {
    // The forms the tool asks for
    {true, "35.1234", 35.1234}, {true, "-35.1234", -35.1234}, {true, "35 7' 24\" N", 35.123333}, {true, "35 7' 24\" S", -35.123333},
    {false, "-106.62", -106.62}, {false, "106.62 W", -106.62}, {false, "106.62W", -106.62}, {false, "106.62 E", 106.62},
    {false, "106 37 12 w", -106.62}, {false, "-106 37 12", -106.62}, {true, "35 deg 7' 24\" N", 35.123333}, {true, "0 7 12 S", -0.12},
    {false, "-0 7 12", -0.12},
    // Dashes between the degrees, minutes, and seconds
    {true, "35-07-24 N", 35.123333}, {true, "35-07-24", 35.123333}, {false, "106-37-12W", -106.62}, {false, "-106-37-12", -106.62},
    {false, "106-37-12.0 E", 106.62},
    // Both a minus sign and a direction, when they agree
    {false, "-106.62 E", -106.62},
    // Text that isnt a coordinate
    {false, "-106.62 W", refused}, {true, "-35.1 S", refused}, {false, "-106-37-12 W", refused}, {false, "-0.5 W", refused},
    {true, "35.1.2", refused}, {true, "35-07", refused}, {true, "35-", refused}, {true, "--35", refused}, {true, "35 -7 24", refused},
    {true, "35 7 -24", refused}, {true, "35 7.1.2 24", refused}, {true, "95", refused}, {true, "35 7", refused}, {true, "N", refused},
    // The direction of the other one of the two
    {true, "35.5 W", refused}, {true, "35 7 24 E", refused}, {false, "35.5 N", refused}, {false, "80 13 51 S", refused}
  };

  for( const Case &c : cases )
  {
    const double previous = 1.5;
    meas->set_position( previous, previous, {}, meas->measurements().at( 0 ) );
    messages.clear();
    Wt::WLineEdit * const edit = c.is_latitude ? latitude : longitude;
    edit->setText( c.text );
    edit->changed().emit();

    const shared_ptr<const SpecUtils::Measurement> record = meas->measurements().at( 0 );
    const double value = c.is_latitude ? record->latitude() : record->longitude();
    const bool okay = (c.value != refused);
    BOOST_CHECK_MESSAGE( fabs( value - (okay ? c.value : previous) ) < 1.0E-5, "'" << c.text << "' gave " << value );
    BOOST_CHECK_MESSAGE( messages.empty() == okay, "'" << c.text << "' gave the message '" << messages << "'" );
  }
}//TypedInCoordinates


// Real and live times typed into the "File Meta-Info" tool; "1,500" was refused, while "1,500 s" was not
BOOST_FIXTURE_TEST_CASE( TypedInTimes, SessionFixture )
{
  const shared_ptr<SpecMeas> meas = make_one_record_file( "times.txt" );
  meas->set_live_time( 211.0f, meas->measurements().at( 0 ) );
  meas->set_real_time( 222.0f, meas->measurements().at( 0 ) );
  m_interspec->setSpectrum( meas, {1}, SpecUtils::SpectrumType::Foreground, {} );
  SpecFileSummary * const tool = m_interspec->showFileMetaInfoTool( SpecUtils::SpectrumType::Foreground );
  BOOST_REQUIRE( tool );
  for( SwitchCheckbox * const edit : widgets_of_type<SwitchCheckbox>( tool ) )
    edit->checked().emit();

  Wt::WLineEdit *live_time = nullptr, *real_time = nullptr;
  for( Wt::WLineEdit * const edit : widgets_of_type<Wt::WLineEdit>( tool ) )
  {
    live_time = SpecUtils::istarts_with( edit->text().toUTF8(), "211" ) ? edit : live_time;
    real_time = SpecUtils::istarts_with( edit->text().toUTF8(), "222" ) ? edit : real_time;
  }
  BOOST_REQUIRE( live_time && real_time );

  string messages;
  m_interspec->messageLogged().connect( [&messages]( Wt::WString msg, int ){ messages += msg.toUTF8() + "\n"; } );

  const float refused = -1.0f, previous = 5.0f;
  struct Case{ string text; float value; float value_with_decimal_commas; };
  const vector<Case> cases = {
    { "1500", 1500.0f, 1500.0f }, { "1500 s", 1500.0f, 1500.0f }, { "25 min", 1500.0f, 1500.0f }, { "1500.5", 1500.5f, 1500.5f },
    { "1,500", 1500.0f, refused }, { " 1,500 ", 1500.0f, refused }, { "1,500 s", 1500.0f, refused }, { "1,500.5", 1500.5f, refused },
    { "86,400", 86400.0f, refused }, { "1,500 min", 90000.0f, refused },
    { "1,5", refused, refused }, { "1,50", refused, refused }, { "0,500", refused, refused }, { "1,5000", refused, refused },
    { "1,500 x", refused, refused }, { ",", refused, refused }, { "", refused, refused }
  };

  for( const string browser : { "en-US", "de-DE" } )
  {
    m_env->setLocale( Wt::WLocale( browser ) );
    for( const Case &c : cases )
    {
      for( const bool is_live : { true, false } )
      {
        meas->set_live_time( previous, meas->measurements().at( 0 ) );
        meas->set_real_time( previous, meas->measurements().at( 0 ) );
        messages.clear();
        Wt::WLineEdit * const edit = is_live ? live_time : real_time;
        edit->setText( c.text );
        edit->changed().emit();

        const shared_ptr<const SpecUtils::Measurement> record = meas->measurements().at( 0 );
        const float value = is_live ? record->live_time() : record->real_time();
        const float expected = (browser == "en-US") ? c.value : c.value_with_decimal_commas;
        BOOST_CHECK_MESSAGE( fabs( value - ((expected == refused) ? previous : expected) ) < 1.0E-3, "'" << c.text << "' gave " << value << " s with the browser in " << browser );
        BOOST_CHECK_MESSAGE( messages.empty() == (expected != refused), "'" << c.text << "' gave the message '" << messages << "' with the browser in " << browser );
      }
    }//for( loop over cases )
  }//for( loop over languages )
}//TypedInTimes


// The QR code of a "lossy" spectrum holds the URI without percent-encoding, so the text a scanner app gives may have '%' and
//  '+' characters that are data.  The copied text is percent-encoded.
BOOST_FIXTURE_TEST_CASE( TextOfLossyQrCode, SessionFixture )
{
  SpecUtils::UrlSpectrum spec;
  spec.m_title = "Lossy";
  spec.m_source_type = SpecUtils::SourceType::Foreground;
  spec.m_energy_cal_coeffs = { 0.0f, 3.0f };
  spec.m_live_time = spec.m_real_time = 300;
  for( size_t i = 0; i < 1024; ++i )
    spec.m_channel_data.push_back( static_cast<uint32_t>( 500*std::exp(-i/200.0) + (i % 7)
                                                          + 900*std::exp( -0.5*std::pow((i - 220.0)/6.0, 2.0) ) ) );

  shared_ptr<const SpecMeas> previous;
  size_t num_altered_by_decoding = 0;
  for( const size_t max_chars : { size_t(600), size_t(970), size_t(1853) } )
  {
    const string encoded = SpecUtils::url_encode_spectra_lossy( {spec}, 0, 1, max_chars ).m_urls.at( 0 );
    const string qr_text = Wt::Utils::urlDecode( encoded );
    num_altered_by_decoding += (Wt::Utils::urlDecode( qr_text ) != qr_text);

    // The link iOS and macOS make of the text: "%20" for a space, "%25" for a '%' that isnt followed by two hex
    //  digits, and everything else as it is.
    string link;
    for( size_t i = 0; i < qr_text.size(); ++i )
    {
      const bool is_escape = (qr_text[i] == '%') && ((i + 2) < qr_text.size())
                             && std::isxdigit( static_cast<unsigned char>(qr_text[i+1]) )
                             && std::isxdigit( static_cast<unsigned char>(qr_text[i+2]) );
      link += (qr_text[i] == ' ') ? string("%20") : string(1, qr_text[i]);
      if( (qr_text[i] == '%') && !is_escape )
        link += "25";
    }//for( loop over characters of qr_text )

    for( const string &uri : { encoded, qr_text, Wt::Utils::urlEncode( encoded ), link } )
    {
      m_interspec->handleAppUrl( uri );
      const shared_ptr<const SpecMeas> foreground = m_interspec->measurment( SpecUtils::SpectrumType::Foreground );
      BOOST_REQUIRE_MESSAGE( foreground && (foreground != previous), dialog_text() );
      BOOST_CHECK_EQUAL( foreground->num_gamma_channels(), 1024 );
      previous = foreground;
    }
  }
  BOOST_CHECK_GT( num_altered_by_decoding, 0 );

  // The user is told about a URI that isnt valid, however many times it is decoded
  m_interspec->handleAppUrl( "RADDATA://G0/000/THIS+IS%20NOT%A SPECTRUM" );
  BOOST_CHECK( m_interspec->measurment( SpecUtils::SpectrumType::Foreground ) == previous );
  BOOST_CHECK( !dialog_text().empty() );
}//TextOfLossyQrCode
#endif


// Text that isnt understood must not select just the samples given before it.
BOOST_FIXTURE_TEST_CASE( SampleNumbersOfSpectrumFilesTab, SessionFixture )
{
  m_interspec->setSpectrum( make_three_record_file( "three.n42" ), {1}, SpecUtils::SpectrumType::Foreground, {} );
  Wt::WLineEdit * const edit = dynamic_cast<Wt::WLineEdit *>( find_by_class( m_app->domRoot(), "SampleNumInput" ) );
  BOOST_REQUIRE( edit );
  BOOST_REQUIRE_EQUAL( edit->text().toUTF8(), "1" );

  string messages;
  Wt::Signals::connection conn = m_interspec->messageLogged().connect( [&messages]( Wt::WString msg, int ){
    messages += msg.toUTF8() + "\n";
  } );
  const auto enter = [edit, &messages, this]( const string &text ) -> set<int> {
    messages.clear();
    edit->setText( Wt::WString::fromUTF8( text ) );
    edit->enterPressed().emit();
    return m_interspec->displayedSamples( SpecUtils::SpectrumType::Foreground );
  };

  BOOST_CHECK( enter( "2-3" ) == set<int>({2, 3}) );
  BOOST_CHECK( enter( "1, 3" ) == set<int>({1, 3}) );
  BOOST_CHECK_EQUAL( messages, "" );
  for( const string bad : { "1-2;3", "2 thru 3", "2\xE2\x80\x93""3" } )
  {
    BOOST_CHECK_MESSAGE( enter( bad ) == set<int>({1, 3}), "'" << bad << "' changed the displayed samples" );
    BOOST_CHECK_MESSAGE( messages.find( bad ) != string::npos, "'" << bad << "' gave message '" << messages << "'" );
    BOOST_CHECK_EQUAL( edit->text().toUTF8(), "1,3" );
  }
  conn.disconnect();
}//SampleNumbersOfSpectrumFilesTab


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
