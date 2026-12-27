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

/** The table of the "Peak Manager" tab, and the other tables whose cells may gain or lose a check box: after a change, the
 row must have each cell in its own column, and show the same as when the table is drawn from new.
 */

#include "InterSpec_config.h"

#include <set>
#include <cmath>
#include <tuple>
#include <chrono>
#include <memory>
#include <string>
#include <thread>
#include <vector>
#include <sstream>
#include <algorithm>
#include <functional>

#include <Wt/WAny.h>
#include <Wt/WText.h>
#include <Wt/WCheckBox.h>
#include <Wt/WComboBox.h>
#include <Wt/WEvent.h>
#include <Wt/WLineEdit.h>
#include <Wt/WTreeView.h>
#include <Wt/WPushButton.h>
#include <Wt/WSplitButton.h>
#include <Wt/WApplication.h>
#include <Wt/WContainerWidget.h>
#include <Wt/Test/WTestEnvironment.h>

#ifdef _WIN32
#include "winsock2.h"
#include "Windows.h"
#endif

#define BOOST_TEST_MODULE PeakInfoDisplay_suite
#include <boost/test/included/unit_test.hpp>

#include "SpecUtils/SpecFile.h"
#include "SpecUtils/Filesystem.h"
#include "SpecUtils/StringAlgo.h"
#include "SpecUtils/EnergyCalibration.h"

#include "InterSpec/PeakDef.h"
#include "InterSpec/PeakEdit.h"
#include "InterSpec/SpecMeas.h"
#include "InterSpec/InterSpec.h"
#include "InterSpec/PeakModel.h"
#include "InterSpec/InterSpecApp.h"
#include "InterSpec/EnergyCalTool.h"
#include "InterSpec/PeakInfoDisplay.h"
#include "InterSpec/RelActManualGui.h"
#include "InterSpec/ExportSpecFileCAM.h"
#include "InterSpec/ReferenceLineInfo.h"
#include "InterSpec/ExternalRidResult.h"
#include "InterSpec/RowStretchTreeView.h"
#include "InterSpec/DecayDataBaseServer.h"
#include "InterSpec/ShieldingSourceDisplay.h"

using namespace std;

namespace
{
  // The energy calibration is way off: the 661.7 keV peak of Cs137 is at 600 keV, and the lines of Co60 at 1050 and 1200
  const vector<double> ns_peak_means = { 600.0, 1050.0, 1200.0 };

  void set_data_dir()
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

    BOOST_REQUIRE_MESSAGE( SpecUtils::is_file( SpecUtils::append_path(datadir, "sandia.decay.xml") ),
                           "sandia.decay.xml not in '" << datadir << "'; pass --datadir=" );
    DecayDataBaseServer::setDecayXmlFile( SpecUtils::append_path(datadir, "sandia.decay.xml") );
    InterSpec::setStaticDataDirectory( datadir );
  }//void set_data_dir()


  /** 100 counts per channel of 3 keV, with peaks at `ns_peak_means`; and `other_counts`, starting at `first_channel`. */
  shared_ptr<SpecMeas> make_spectrum( const size_t first_channel = 0, const vector<float> &other_counts = {} )
  {
    auto cal = make_shared<SpecUtils::EnergyCalibration>();
    cal->set_polynomial( 1024, {0.0f, 3.0f}, {} );

    auto counts = make_shared<vector<float>>( 1024, 100.0f );
    for( const double mean : ns_peak_means )
    {
      const double peak_channel = cal->channel_for_energy( mean );
      for( int channel = 0; channel < 1024; ++channel )
      {
        const double x = (channel + 0.5) - peak_channel;
        if( fabs(x) < 20 )
          (*counts)[channel] += static_cast<float>( 1000.0*exp(-0.5*x*x/4.0) );
      }
    }//for( const double mean : ns_peak_means )
    std::copy( begin(other_counts), end(other_counts), begin(*counts) + first_channel );

    auto m = make_shared<SpecUtils::Measurement>();
    m->set_gamma_counts( counts, 100.0f, 101.0f );
    m->set_energy_calibration( cal );
    m->set_sample_number( 1 );
    m->set_detector_name( "Aa1" );

    auto meas = make_shared<SpecMeas>();
    meas->add_measurement( m, false );
    meas->cleanup_after_load( SpecUtils::SpecFile::DontChangeOrReorderSamples );
    return meas;
  }//make_spectrum()


  /** A peak without a nuclide. */
  PeakDef make_peak( const double mean )
  {
    auto continuum = make_shared<PeakContinuum>();
    continuum->setType( PeakContinuum::OffsetType::Linear );
    continuum->setRange( mean - 30.0, mean + 30.0 );
    continuum->setParameters( mean, {33.3, 0.0}, {} );

    PeakDef peak( mean, 6.0, 5000.0 );
    peak.setContinuum( continuum );
    return peak;
  }//make_peak(...)


  /** All the widgets below `parent`, that are a `T`. */
  template<class T>
  void find_widgets( Wt::WWidget * const parent, vector<T *> &answer )
  {
    if( !parent )
      return;
    if( T * const w = dynamic_cast<T *>( parent ) )
      answer.push_back( w );
    for( Wt::WWidget * const child : parent->children() )
      find_widgets<T>( child, answer );
  }//find_widgets(...)


  /** What the user sees in the cell. */
  string cell_text( Wt::WWidget * const cell )
  {
    if( !cell )
      return "<no cell>";

    vector<Wt::WLineEdit *> edits;
    find_widgets<Wt::WLineEdit>( cell, edits );
    if( !edits.empty() )
      return "<edit>" + edits[0]->text().toUTF8();

    string answer;
    vector<Wt::WCheckBox *> checkboxes;
    find_widgets<Wt::WCheckBox>( cell, checkboxes );
    for( const Wt::WCheckBox * const cb : checkboxes )
      answer += cb->isChecked() ? "[x]" : "[ ]";

    vector<Wt::WText *> texts;
    find_widgets<Wt::WText>( cell, texts );
    for( const Wt::WText * const txt : texts )
      answer += txt->text().toUTF8();
    return answer;
  }//cell_text(...)


  /** The CSS class that gives the cell the width of its column, and hides it if the column is hidden. */
  string column_class( const Wt::WWidget * const cell )
  {
    const string classes = cell ? cell->styleClass().toUTF8() : string("<no cell>");
    return classes.substr( 0, classes.find(' ') );
  }//column_class(...)


  /** A headless InterSpec session, with peaks without a nuclide, and one of the tables of peaks. */
  class PeakTableFixture
  {
  public:
    std::unique_ptr<Wt::Test::WTestEnvironment> m_env;
    InterSpecApp *m_app = nullptr;
    std::unique_ptr<Wt::WApplication::UpdateLock> m_lock;
    InterSpec *m_interspec = nullptr;
    shared_ptr<PeakModel> m_model;
    RowStretchTreeView *m_view = nullptr;

    /** The CSS class of each column, before anything was edited. */
    vector<string> m_classes;

    PeakTableFixture()
    {
      set_data_dir();

      const string app_root = SpecUtils::append_path( InterSpec::staticDataDirectory(), ".." );
      m_env.reset( new Wt::Test::WTestEnvironment( "", "", Wt::EntryPointType::Application ) );
      m_env->setAppRoot( SpecUtils::lexically_normalize_path( app_root ) );
      m_app = new InterSpecApp( *m_env );
      m_lock.reset( new Wt::WApplication::UpdateLock(m_app) );
      m_interspec = m_app->viewer();
      BOOST_REQUIRE( m_interspec );
      m_interspec->setToolTabsVisible( true );
      m_interspec->setSpectrum( make_spectrum(), {1}, SpecUtils::SpectrumType::Foreground, {} );

      m_model = m_interspec->peakModel();
      BOOST_REQUIRE( m_model );
      for( const double mean : ns_peak_means )
        m_model->addNewPeak( make_peak(mean) );
      BOOST_REQUIRE_EQUAL( m_model->rowCount(), static_cast<int>(ns_peak_means.size()) );
    }//PeakTableFixture()

    ~PeakTableFixture()
    {
      // `m_app` is owned by the environment
      m_lock.reset();
      m_env.reset();
    }//~PeakTableFixture()


    /** Uses the table of peaks in `tool`. */
    void use_table_of( Wt::WWidget * const tool )
    {
      BOOST_REQUIRE( tool );
      vector<RowStretchTreeView *> views;
      find_widgets<RowStretchTreeView>( tool, views );
      m_view = nullptr;
      for( RowStretchTreeView * const v : views )
      {
        if( v->model() == m_model )
          m_view = v;
      }
      BOOST_REQUIRE( m_view );

      draw();
      m_classes.clear();
      for( int col = 0; col < m_model->columnCount(); ++col )
      {
        m_classes.push_back( column_class( cell(0,col) ) );
        BOOST_REQUIRE( !m_classes.back().empty() );
      }
    }//void use_table_of( Wt::WWidget * const tool )


    /** Makes the widgets of the rows, as is done when the browser is sent an update. */
    void draw()
    {
      stringstream html;
      m_view->htmlText( html );
    }


    Wt::WWidget *cell( const int row, const int col ) const
    {
      return m_view->itemWidget( m_model->index(row,col) );
    }


    vector<string> row_texts( const int row ) const
    {
      vector<string> answer;
      for( int col = 0; col < m_model->columnCount(); ++col )
        answer.push_back( cell_text( cell(row,col) ) );
      return answer;
    }//row_texts(...)


    /** Checks that each row has one cell for each column, in order; and that what the cells that are not hidden show, is the
     same as when the table is drawn from new.

     The text of the columns in `skip` is not checked.
     */
    void check_rows( const string &when, const set<int> &skip = {} )
    {
      draw();

      const int ncol = m_model->columnCount();
      const int nrow = m_model->rowCount();
      const int first_other = 1; //The cell of column 0 is not together with the others

      vector<vector<string>> shown;
      for( int row = 0; row < nrow; ++row )
      {
        Wt::WWidget * const first_cell = cell( row, first_other );
        BOOST_REQUIRE( first_cell );
        const Wt::WContainerWidget * const others = dynamic_cast<const Wt::WContainerWidget *>( first_cell->parent() );
        BOOST_REQUIRE( others );
        BOOST_CHECK_MESSAGE( others->count() == (ncol - first_other),
                             when << ": row " << row << " has " << (others->count() + first_other) << " cells, not " << ncol );

        for( int col = 0; col < ncol; ++col )
        {
          const string cls = column_class( cell(row,col) );
          BOOST_CHECK_MESSAGE( cls == m_classes[col],
                               when << ": the cell of row " << row << " in the place of column " << col
                               << " has CSS class '" << cls << "', not '" << m_classes[col] << "'" );
        }//for( int col = 0; col < ncol; ++col )

        shown.push_back( row_texts( row ) );
      }//for( int row = 0; row < nrow; ++row )

      m_model->layoutAboutToBeChanged().emit();
      m_model->layoutChanged().emit();
      draw();

      for( int row = 0; row < nrow; ++row )
      {
        const vector<string> expected = row_texts( row );
        for( int col = 0; col < ncol; ++col )
        {
          if( m_view->isColumnHidden(col) || skip.count(col) )
            continue;
          BOOST_CHECK_MESSAGE( shown[row][col] == expected[col],
                               when << ": row " << row << ", column " << col << " showed '" << shown[row][col]
                               << "', and not '" << expected[col] << "'" );
        }
      }//for( int row = 0; row < nrow; ++row )
    }//void check_rows(...)


    /** Clicks on a cell, types the text, and presses enter. */
    void type_in_cell( const int row, const int col, const string &text )
    {
      m_view->edit( m_model->index(row,col) );

      vector<Wt::WLineEdit *> edits;
      find_widgets<Wt::WLineEdit>( cell(row,col), edits );
      BOOST_REQUIRE_MESSAGE( edits.size() == 1, "No editor in row " << row << ", column " << col );

      edits[0]->setText( Wt::WString::fromUTF8(text) );
      edits[0]->enterPressed().emit();
      BOOST_CHECK( !m_view->isEditing( m_model->index(row,col) ) );
    }//void type_in_cell(...)


    /** Lets the session do, for a little while, what was scheduled for it. */
    void run_posted()
    {
      m_lock.reset();
      m_env->endRequest();
      std::this_thread::sleep_for( std::chrono::milliseconds(50) );
      m_env->startRequest();
      m_lock.reset( new Wt::WApplication::UpdateLock(m_app) );
    }


    /** What the Peak Manager does when the user changes a cell; to see what it does to the tables of other tools. */
    void set_cell( const int row, const int col, const string &text )
    {
      BOOST_CHECK( m_model->setData( m_model->index(row,col), Wt::cpp17::any( Wt::WString::fromUTF8(text) ) ) );
    }


    string source( const int row ) const
    {
      const shared_ptr<const PeakDef> peak = m_model->peak( m_model->index(row,0) );
      BOOST_REQUIRE( peak );
      return peak->sourceName();
    }


    double source_energy( const int row ) const
    {
      const shared_ptr<const PeakDef> peak = m_model->peak( m_model->index(row,0) );
      BOOST_REQUIRE( peak && peak->hasSourceGammaAssigned() );
      return peak->gammaParticleEnergy();
    }
  };//class PeakTableFixture
}//namespace


// Nuclide, and then photopeak energy, typed in for a peak that had no nuclide; the energy calibration is way off, so the
//  nuclide does not get the right photopeak by itself.
BOOST_AUTO_TEST_CASE( PeakManagerNuclideThenEnergy )
{
  for( int row = 0; row < static_cast<int>(ns_peak_means.size()); ++row )
  {
    PeakTableFixture table;
    table.use_table_of( table.m_interspec->peakInfoDisplay() );
    table.check_rows( "Before editing" );

    table.type_in_cell( row, PeakModel::kIsotope, "Eu152" );
    BOOST_CHECK_EQUAL( table.source(row), "Eu152" );
    table.type_in_cell( row, PeakModel::kPhotoPeakEnergy, "1408.01 keV" );
    BOOST_CHECK_EQUAL( table.source(row), "Eu152" );
    BOOST_CHECK_CLOSE( table.source_energy(row), 1408.01, 0.01 );
    table.check_rows( "Nuclide and photopeak typed in row " + to_string(row) );
  }//for( loop over rows )
}//BOOST_AUTO_TEST_CASE( PeakManagerNuclideThenEnergy )


// The same, looking at the row after each step
BOOST_AUTO_TEST_CASE( PeakManagerEachStep )
{
  PeakTableFixture table;
  table.use_table_of( table.m_interspec->peakInfoDisplay() );

  table.type_in_cell( 1, PeakModel::kIsotope, "Co60" );
  BOOST_CHECK_EQUAL( table.source(1), "Co60" );
  table.check_rows( "Nuclide typed" );

  table.type_in_cell( 1, PeakModel::kPhotoPeakEnergy, "1332.49 keV" );
  BOOST_CHECK_CLOSE( table.source_energy(1), 1332.49, 0.01 );
  table.check_rows( "Photopeak energy typed" );

  // A single escape peak has no check boxes
  table.type_in_cell( 1, PeakModel::kPhotoPeakEnergy, "S.E. 1332.49 keV" );
  table.check_rows( "Changed to a single escape peak" );

  table.type_in_cell( 1, PeakModel::kPhotoPeakEnergy, "1173.23 keV" );
  table.check_rows( "Changed to the 1173 keV line" );

  table.type_in_cell( 1, PeakModel::kIsotope, "" );
  BOOST_CHECK_EQUAL( table.source(1), "" );
  table.check_rows( "Nuclide erased" );

  table.type_in_cell( 1, PeakModel::kIsotope, "Pb xray" );
  table.check_rows( "X-ray of an element typed" );
}//BOOST_AUTO_TEST_CASE( PeakManagerEachStep )


// The columns that do not change what else is shown
BOOST_AUTO_TEST_CASE( PeakManagerOtherColumns )
{
  PeakTableFixture table;
  table.use_table_of( table.m_interspec->peakInfoDisplay() );

  table.type_in_cell( 1, PeakModel::kMean, "1052.00" );
  table.check_rows( "Mean typed" );
  table.type_in_cell( 1, PeakModel::kFwhm, "15.00" );
  table.check_rows( "FWHM typed" );
  table.type_in_cell( 1, PeakModel::kAmplitude, "4000" );
  table.check_rows( "Area typed" );
  table.type_in_cell( 1, PeakModel::kUserLabel, "A label" );
  table.check_rows( "Label typed" );
}//BOOST_AUTO_TEST_CASE( PeakManagerOtherColumns )


// Clicking on another cell while editing one, saves what was typed, the same as clicking elsewhere does
BOOST_AUTO_TEST_CASE( PeakManagerClickOtherCell )
{
  // The text that is entered, if the peak then has it, and if it was pasted with the mouse, so without pressing a key
  const vector<tuple<PeakModel::Columns,string,std::function<bool(const PeakDef &)>,bool>> cases{
    { PeakModel::kFwhm, "15.00", []( const PeakDef &p ){ return fabs(p.fwhm() - 15.0) < 0.001; }, false },
    { PeakModel::kFwhm, "15.00", []( const PeakDef &p ){ return fabs(p.fwhm() - 15.0) < 0.001; }, true },
    { PeakModel::kIsotope, "Eu152", []( const PeakDef &p ){ return p.sourceName() == "Eu152"; }, false },
    { PeakModel::kPhotoPeakEnergy, "1332.49 keV", []( const PeakDef &p ){ return fabs(p.gammaParticleEnergy() - 1332.49) < 0.1; }, false },
    { PeakModel::kAmplitude, "4000", []( const PeakDef &p ){ return fabs(p.amplitude() - 4000.0) < 0.1; }, false },
    { PeakModel::kUserLabel, "A label", []( const PeakDef &p ){ return p.userLabel() == "A label"; }, false }
  };

  for( const tuple<PeakModel::Columns,string,std::function<bool(const PeakDef &)>,bool> &c : cases )
  {
    const PeakModel::Columns col = get<0>(c);
    const PeakModel::Columns other_col = (col == PeakModel::kFwhm) ? PeakModel::kUserLabel : PeakModel::kFwhm;
    for( const int other_row : { 1, 2 } )
    {
      PeakTableFixture table;
      table.use_table_of( table.m_interspec->peakInfoDisplay() );
      if( col == PeakModel::kPhotoPeakEnergy )
        table.type_in_cell( 1, PeakModel::kIsotope, "Co60" );
      table.draw();

      const auto editor = [&]( const int row, const int column ) -> Wt::WLineEdit * {
        vector<Wt::WLineEdit *> edits;
        find_widgets<Wt::WLineEdit>( table.cell(row,column), edits );
        BOOST_REQUIRE_MESSAGE( edits.size() == 1, "No editor in row " << row << ", column " << column );
        return edits[0];
      };

      table.m_view->edit( table.m_model->index(1,col) );
      table.draw();

      // What the browser sends when the user types, and then clicks on another cell: first that the editor lost the focus
      Wt::WLineEdit * const edit = editor( 1, col );
      if( !get<3>(c) )
        edit->keyWentDown().emit( Wt::WKeyEvent() );
      edit->setText( Wt::WString::fromUTF8( get<1>(c) ) );
      edit->blurred().emit();
      table.m_view->edit( table.m_model->index(other_row,other_col) );
      table.draw();

      // An editor may save a little later
      for( size_t i = 0; i < 10; ++i )
        table.run_posted();

      const string what = "Column " + to_string(static_cast<int>(col)) + (get<3>(c) ? " (pasted)" : "") + ", then clicking row " + to_string(other_row);
      BOOST_CHECK_MESSAGE( get<2>(c)( *table.m_model->peak( table.m_model->index(1,0) ) ), what << ": '" << get<1>(c) << "' was not saved" );
      BOOST_CHECK_MESSAGE( table.m_view->isEditing( table.m_model->index(other_row,other_col) ), what << ": is not editing the cell that was clicked" );
    }//for( const int other_row : { 1, 2 } )
  }//for( loop over cases )
}//BOOST_AUTO_TEST_CASE( PeakManagerClickOtherCell )


// What leaving an editor without a change, or with Escape, does to the peak: nothing.  Text that was deleted is only saved for
//  the label; and in the tables of other tools, a changed mean is saved too.
BOOST_AUTO_TEST_CASE( PeakTableLeaveEditor )
{
  PeakTableFixture table;
  const auto open_editor = [&table]( const int column ) -> Wt::WLineEdit * {
    table.m_view->edit( table.m_model->index(1,column) );
    table.draw();
    vector<Wt::WLineEdit *> edits;
    find_widgets<Wt::WLineEdit>( table.cell(1,column), edits );
    BOOST_REQUIRE_EQUAL( edits.size(), size_t(1) );
    return edits[0];
  };//open_editor lambda

  table.use_table_of( table.m_interspec->peakInfoDisplay() );
  table.set_cell( 1, PeakModel::kIsotope, "Co60" );
  table.set_cell( 1, PeakModel::kUserLabel, "A label" );
  const shared_ptr<SpecMeas> meas = table.m_interspec->measurment( SpecUtils::SpectrumType::Foreground );
  for( const int column : { PeakModel::kMean, PeakModel::kFwhm, PeakModel::kAmplitude, PeakModel::kIsotope,
                            PeakModel::kPhotoPeakEnergy, PeakModel::kUserLabel, PeakModel::kLowerX, PeakModel::kUpperX } )
  {
    const shared_ptr<const PeakDef> peak = table.m_model->peak( table.m_model->index(1,0) );
    meas->reset_modified();
    open_editor( column )->blurred().emit();
    BOOST_CHECK( !table.m_view->isEditing() );

    Wt::WLineEdit * const edit = open_editor( column );
    edit->setText( "77" );
    edit->escapePressed().emit();
    BOOST_CHECK( !table.m_view->isEditing() );

    if( column != PeakModel::kUserLabel )
    {
      Wt::WLineEdit * const emptied = open_editor( column );
      emptied->setText( "" );
      emptied->blurred().emit();
    }
    BOOST_CHECK_MESSAGE( table.m_model->peak( table.m_model->index(1,0) ) == peak, "Column " << column << " changed the peak" );
    BOOST_CHECK_MESSAGE( !meas->modified(), "Column " << column << " marked the file as modified" );
  }//for( loop over columns )

  Wt::WLineEdit * const label = open_editor( PeakModel::kUserLabel );
  label->setText( "" );
  label->blurred().emit();
  BOOST_CHECK_EQUAL( table.m_model->peak( table.m_model->index(1,0) )->userLabel(), "" );

  table.use_table_of( table.m_interspec->energyCalTool() );
  Wt::WLineEdit * const mean = open_editor( PeakModel::kMean );
  mean->setText( "1051.5" );
  mean->blurred().emit();
  BOOST_CHECK_CLOSE( table.m_model->peak( table.m_model->index(1,0) )->mean(), 1051.5, 1.0E-6 );
}//BOOST_AUTO_TEST_CASE( PeakTableLeaveEditor )


// The "Difference" column is the mean minus the energy of the photopeak, so changes with the mean
BOOST_AUTO_TEST_CASE( EnergyCalibrationDifferenceAfterMean )
{
  for( const string src : { "Co60", "H(n,g)", "Pb xray" } )
  {
    for( const int sort_column : { static_cast<int>(PeakModel::kMean), static_cast<int>(PeakModel::kIsotope) } )
    {
      PeakTableFixture table;
      table.use_table_of( table.m_interspec->energyCalTool() );
      table.type_in_cell( 1, PeakModel::kIsotope, src );
      BOOST_REQUIRE_EQUAL( table.source(1), (src == "Pb xray") ? string("Pb") : src );
      table.m_view->sortByColumn( sort_column, Wt::SortOrder::Ascending );
      int row = -1;
      for( int i = 0; i < table.m_model->rowCount(); ++i )
        row = table.source(i).empty() ? row : i;
      BOOST_REQUIRE( row >= 0 );
      table.draw();
      const string before = cell_text( table.cell(row,PeakModel::kDifference) );
      table.type_in_cell( row, PeakModel::kMean, "1060" );
      table.draw();
      BOOST_CHECK_MESSAGE( cell_text( table.cell(row,PeakModel::kDifference) ) != before,
                           src << ", sorted by column " << sort_column << ": the difference still is " << before );
      table.check_rows( src + ", mean typed, sorted by column " + to_string(sort_column), { PeakModel::kUseForCalibration } );
    }
  }//for( loop over sources )
}//BOOST_AUTO_TEST_CASE( EnergyCalibrationDifferenceAfterMean )


// The same column in the Peak Manager, where a peak that shares its ROI with another one is changed in place
BOOST_AUTO_TEST_CASE( PeakManagerDifferenceAfterMean )
{
  PeakTableFixture table;
  PeakDef other = make_peak( 1060.0 );
  other.setContinuum( std::const_pointer_cast<PeakContinuum>( table.m_model->peak( table.m_model->index(1,0) )->continuum() ) );
  table.m_model->addNewPeak( other );
  table.use_table_of( table.m_interspec->peakInfoDisplay() );
  table.type_in_cell( 1, PeakModel::kIsotope, "Co60" );
  table.m_view->sortByColumn( PeakModel::kIsotope, Wt::SortOrder::Ascending );
  int row = -1;
  for( int i = 0; i < table.m_model->rowCount(); ++i )
    row = table.source(i).empty() ? row : i;
  BOOST_REQUIRE( row >= 0 );
  table.draw();
  table.type_in_cell( row, PeakModel::kMean, "1045" );
  BOOST_CHECK_CLOSE( table.m_model->peak( table.m_model->index(row,0) )->mean(), 1045.0, 1.0E-3 );
  table.check_rows( "Mean typed" );
}//BOOST_AUTO_TEST_CASE( PeakManagerDifferenceAfterMean )


// In the Peak Editor, a mean outside of the spectrum is refused with a message; it used to end the session with "Apply", and to
//  remove the peak if the ROI was changed too.
BOOST_AUTO_TEST_CASE( PeakEditorMeanOutsideOfSpectrum )
{
  PeakTableFixture table;
  const shared_ptr<const PeakDef> peak = table.m_model->peak( table.m_model->index(1,0) );
  PeakEditWindow * const window = AuxWindow::make<PeakEditWindow>( peak->mean(), table.m_model, table.m_interspec );
  BOOST_REQUIRE( window );

  vector<Wt::WLineEdit *> edits;
  find_widgets<Wt::WLineEdit>( window->contents(), edits );
  const auto set_text = [&edits]( const double old_value, const string &text ){
    for( Wt::WLineEdit * const edit : edits )
    {
      double value = 0.0;
      if( (stringstream( edit->text().toUTF8() ) >> value) && (fabs(value - old_value) < 0.001) )
      {
        edit->setText( text );
        edit->textInput().emit();
        return;
      }
    }//for( Wt::WLineEdit * const edit : edits )
    BOOST_REQUIRE_MESSAGE( false, "No field with value " << old_value );
  };//set_text lambda
  set_text( peak->upperX(), "6000" );
  set_text( peak->mean(), "5000" );

  int num_messages = 0;
  table.m_interspec->messageLogged().connect( [&num_messages]( const Wt::WString &, int ){ num_messages += 1; } );
  vector<Wt::WPushButton *> buttons;
  find_widgets<Wt::WPushButton>( window->footer(), buttons );
  for( Wt::WPushButton * const button : buttons )
  {
    if( button->text() == Wt::WString::tr("Apply") )
      BOOST_CHECK_NO_THROW( button->clicked().emit( Wt::WMouseEvent() ) );
  }
  BOOST_CHECK_EQUAL( num_messages, 1 );
  BOOST_REQUIRE_EQUAL( table.m_model->rowCount(), static_cast<int>(ns_peak_means.size()) );
  BOOST_CHECK_CLOSE( table.m_model->peak( table.m_model->index(1,0) )->mean(), peak->mean(), 1.0E-6 );
  BOOST_CHECK_CLOSE( table.m_model->peak( table.m_model->index(1,0) )->upperX(), peak->upperX(), 1.0E-6 );
  AuxWindow::deleteAuxWindow( window );
}//BOOST_AUTO_TEST_CASE( PeakEditorMeanOutsideOfSpectrum )


namespace
{
  /** The Peak Editor, opened for the peak at `energy`. */
  struct PeakEditorFixture : public PeakTableFixture
  {
    PeakEditWindow *m_window = nullptr;

    ~PeakEditorFixture()
    {
      if( m_window )
        AuxWindow::deleteAuxWindow( m_window );
    }

    /** Opens the editor for a region peak, which is the only peak of the displayed spectrum, over the 100 counts per channel
     there are next to the peaks; or over `continuum_per_keV`.
     */
    void open_for_region( const double lower, const double upper, const double continuum_per_keV = 100.0/3.0 )
    {
      const double mean = 0.5*(lower + upper);
      const shared_ptr<PeakDef> region = make_shared<PeakDef>( mean, 6.0, 1.0 );
      region->m_type = PeakDef::DataDefined;
      region->continuum()->setType( PeakContinuum::Linear );
      region->continuum()->setRange( lower, upper );
      region->continuum()->setParameters( mean, vector<double>{ continuum_per_keV, 0.0 }, vector<double>{} );
      region->setAreaFromData( data() );
      m_model->setPeaks( vector<shared_ptr<const PeakDef>>{ region } );
      open( mean );
    }//void open_for_region(...)

    void open( const double energy )
    {
      m_window = AuxWindow::make<PeakEditWindow>( energy, m_model, m_interspec );
      BOOST_REQUIRE( m_window );
    }

    shared_ptr<const SpecUtils::Measurement> data() const
    {
      return m_interspec->displayedHistogram( SpecUtils::SpectrumType::Foreground );
    }

    /** Types `text` into the field that shows `old_value`. */
    void set_text( const double old_value, const string &text )
    {
      vector<Wt::WLineEdit *> edits;
      find_widgets<Wt::WLineEdit>( m_window->contents(), edits );
      for( Wt::WLineEdit * const edit : edits )
      {
        double value = 0.0;
        if( (stringstream( edit->text().toUTF8() ) >> value) && (fabs(value - old_value) < 0.001) )
        {
          edit->setText( text );
          edit->textInput().emit();
          return;
        }
      }//for( Wt::WLineEdit * const edit : edits )
      BOOST_REQUIRE_MESSAGE( false, "No field with value " << old_value );
    }//void set_text(...)

    /** Chooses `item` in the drop-down that has it. */
    void choose( const Wt::WString &item )
    {
      vector<Wt::WComboBox *> combos;
      find_widgets<Wt::WComboBox>( m_window->contents(), combos );
      for( Wt::WComboBox * const combo : combos )
      {
        const int index = combo->findText( item );
        if( index >= 0 )
        {
          combo->setCurrentIndex( index );
          combo->activated().emit( index );
          return;
        }
      }//for( Wt::WComboBox * const combo : combos )
      BOOST_REQUIRE_MESSAGE( false, "No drop-down with '" << item.toUTF8() << "'" );
    }//void choose(...)

    void apply()
    {
      vector<Wt::WPushButton *> buttons;
      find_widgets<Wt::WPushButton>( m_window->footer(), buttons );
      for( Wt::WPushButton * const button : buttons )
      {
        if( button->text() == Wt::WString::tr("Apply") )
          BOOST_CHECK_NO_THROW( button->clicked().emit( Wt::WMouseEvent() ) );
      }
    }//void apply()

    /** The only peak, which has to be a region peak. */
    shared_ptr<const PeakDef> region_peak() const
    {
      BOOST_REQUIRE_EQUAL( m_model->rowCount(), 1 );
      const shared_ptr<const PeakDef> peak = m_model->peak( m_model->index(0,0) );
      BOOST_REQUIRE( peak && (peak->type() == PeakDef::DataDefined) );
      return peak;
    }
  };//struct PeakEditorFixture
}//namespace


// The area of a region peak is the counts over its continuum, both as they are after the change that is made in the Peak Editor
BOOST_AUTO_TEST_CASE( PeakEditorRegionPeakAreaAfterChange )
{
  const Wt::WString no_continuum = Wt::WString::tr( PeakContinuum::offset_type_label_tr(PeakContinuum::NoOffset) );
  for( const string change : { "nothing", "upper limit", "lower limit", "both limits", "coefficient", "continuum type" } )
  {
    BOOST_TEST_CONTEXT( "Changed: " << change )
    {
      // The peak at 1050 keV has 5013 counts, over 33.33 counts per keV
      PeakEditorFixture editor;
      editor.open_for_region( 1020.0, 1080.0 );
      BOOST_CHECK_CLOSE( editor.region_peak()->peakArea(), 5013.0, 0.5 );

      double lower = 1020.0, upper = 1080.0, continuum_per_keV = 100.0/3.0;
      if( (change == "upper limit") || (change == "both limits") )
      {
        upper = 1059.0;
        editor.set_text( 1080.0, "1059" );
      }
      if( (change == "lower limit") || (change == "both limits") )
      {
        lower = 1041.0;
        editor.set_text( 1020.0, "1041" );
      }
      if( change == "coefficient" )
      {
        continuum_per_keV = 30.0;
        editor.set_text( 100.0/3.0, "30" );
      }
      if( change == "continuum type" )
      {
        continuum_per_keV = 0.0;
        editor.choose( no_continuum );
      }
      editor.apply();

      const shared_ptr<const PeakDef> peak = editor.region_peak();
      BOOST_CHECK_CLOSE( peak->lowerX(), lower, 1.0E-6 );
      BOOST_CHECK_CLOSE( peak->upperX(), upper, 1.0E-6 );
      const double counts = editor.data()->gamma_integral( lower, upper );
      BOOST_CHECK_CLOSE( peak->peakArea(), counts - continuum_per_keV*(upper - lower), 0.1 );
      if( change != "nothing" )
        BOOST_CHECK_CLOSE( peak->peakAreaUncert(), std::sqrt(counts), 0.1 );
    }//BOOST_TEST_CONTEXT
  }//for( const string change : ... )
}//BOOST_AUTO_TEST_CASE( PeakEditorRegionPeakAreaAfterChange )


// A Gaussian peak that is made a region peak in the Peak Editor, at the same time as its region is changed
BOOST_AUTO_TEST_CASE( PeakEditorGaussianToRegionPeak )
{
  PeakEditorFixture editor;
  PeakDef gaus = make_peak( 1050.0 );  //1020 to 1080 keV
  gaus.continuum()->setParameters( 1050.0, vector<double>{ 100.0/3.0, 0.0 }, vector<double>{} );
  editor.m_model->setPeaks( vector<PeakDef>{ gaus } );
  editor.open( 1050.0 );
  editor.choose( Wt::WString::tr("pe-peak-model-data") );
  editor.set_text( 1080.0, "1059" );
  editor.apply();

  const double counts = editor.data()->gamma_integral( 1020.0, 1059.0 );
  BOOST_CHECK_CLOSE( editor.region_peak()->upperX(), 1059.0, 1.0E-6 );
  BOOST_CHECK_CLOSE( editor.region_peak()->peakArea(), counts - (100.0/3.0)*39.0, 0.1 );
}//BOOST_AUTO_TEST_CASE( PeakEditorGaussianToRegionPeak )


// If a Gaussian peak that shares its region with a region peak is edited, the area of the region peak is calculated again
BOOST_AUTO_TEST_CASE( PeakEditorSharedRegionPeakArea )
{
  PeakEditorFixture editor;
  const shared_ptr<PeakDef> gaus = make_shared<PeakDef>( make_peak( 1050.0 ) );  //1020 to 1080 keV
  gaus->continuum()->setParameters( 1050.0, vector<double>{ 100.0/3.0, 0.0 }, vector<double>{} );
  const shared_ptr<PeakDef> region = make_shared<PeakDef>( 1057.0, 6.0, 1.0 );
  region->m_type = PeakDef::DataDefined;
  region->setContinuum( gaus->continuum() );
  region->setAreaFromData( editor.data() );
  editor.m_model->setPeaks( vector<shared_ptr<const PeakDef>>{ gaus, region } );
  editor.open( 1050.0 );
  editor.set_text( 1080.0, "1062" );
  editor.apply();

  const deque<shared_ptr<const PeakDef>> peaks = *editor.m_model->peaks();
  BOOST_REQUIRE_EQUAL( peaks.size(), size_t(2) );
  BOOST_CHECK( peaks[0]->continuum() == peaks[1]->continuum() );
  BOOST_CHECK_CLOSE( peaks[0]->peakArea(), 5000.0, 1.0E-6 );
  BOOST_REQUIRE( peaks[1]->type() == PeakDef::DataDefined );
  BOOST_CHECK_CLOSE( peaks[1]->upperX(), 1062.0, 1.0E-6 );
  const double counts = editor.data()->gamma_integral( 1020.0, 1062.0 );
  BOOST_CHECK_CLOSE( peaks[1]->peakArea(), counts - (100.0/3.0)*42.0, 0.1 );
}//BOOST_AUTO_TEST_CASE( PeakEditorSharedRegionPeakArea )


// Such a Gaussian peak can be fit again in the Peak Editor; the region peak gets the continuum of the fit, and its area for it
BOOST_AUTO_TEST_CASE( PeakEditorRefitSharedRegionPeak )
{
  PeakEditorFixture editor;
  const shared_ptr<PeakDef> gaus = make_shared<PeakDef>( make_peak( 1050.0 ) );  //1020 to 1080 keV
  gaus->setPeakArea( 3000.0 );
  gaus->continuum()->setParameters( 1050.0, vector<double>{ 50.0, 0.0 }, vector<double>{} );
  const shared_ptr<PeakDef> region = make_shared<PeakDef>( 1057.0, 6.0, 1.0 );
  region->m_type = PeakDef::DataDefined;
  region->setContinuum( gaus->continuum() );
  editor.m_model->setPeaks( vector<shared_ptr<const PeakDef>>{ gaus, region } );
  editor.open( 1050.0 );

  vector<Wt::WSplitButton *> buttons;
  find_widgets<Wt::WSplitButton>( editor.m_window->footer(), buttons );
  BOOST_REQUIRE_EQUAL( buttons.size(), size_t(1) );
  buttons[0]->actionButton()->clicked().emit( Wt::WMouseEvent() );

  const deque<shared_ptr<const PeakDef>> peaks = *editor.m_model->peaks();
  BOOST_REQUIRE_EQUAL( peaks.size(), size_t(2) );
  BOOST_CHECK( peaks[0]->continuum() == peaks[1]->continuum() );
  BOOST_CHECK( peaks[0]->gausPeak() && !peaks[1]->gausPeak() );
  BOOST_CHECK_CLOSE( peaks[0]->peakArea(), 5013.0, 1.0 );
  BOOST_CHECK_CLOSE( peaks[1]->peakArea(), 5013.0, 1.0 );
}//BOOST_AUTO_TEST_CASE( PeakEditorRefitSharedRegionPeak )


// The button that estimates the continuum from the data also changes the area, and not the peak that undo brings back
BOOST_AUTO_TEST_CASE( PeakEditorEstimateContinuum )
{
  PeakEditorFixture editor;
  editor.open_for_region( 1020.0, 1080.0, 10.0 );
  const shared_ptr<const PeakDef> before = editor.region_peak();
  const double counts = editor.data()->gamma_integral( 1020.0, 1080.0 );
  BOOST_CHECK_CLOSE( before->peakArea(), counts - 600.0, 0.1 );

  vector<Wt::WPushButton *> buttons;
  find_widgets<Wt::WPushButton>( editor.m_window->contents(), buttons );
  for( Wt::WPushButton * const button : buttons )
  {
    if( button->text() == Wt::WString::tr("pe-btn-cont-to-linear") )
      button->clicked().emit( Wt::WMouseEvent() );
  }

  const shared_ptr<const PeakDef> after = editor.region_peak();
  BOOST_CHECK_CLOSE( after->continuum()->parameters().at(0), 100.0/3.0, 0.5 );
  BOOST_CHECK_CLOSE( after->peakArea(), counts - 2000.0, 0.5 );
  BOOST_CHECK_CLOSE( before->continuum()->parameters().at(0), 10.0, 1.0E-6 );
  BOOST_CHECK_CLOSE( before->peakArea(), counts - 600.0, 0.1 );
}//BOOST_AUTO_TEST_CASE( PeakEditorEstimateContinuum )


// The editor shows the area of a region peak as its amplitude, and not the counts of the region; there is no width to show
BOOST_AUTO_TEST_CASE( PeakEditorShowsRegionPeakArea )
{
  PeakEditorFixture editor;
  editor.open_for_region( 1020.0, 1080.0 );
  const double area = editor.region_peak()->peakArea(), counts = editor.data()->gamma_integral( 1020.0, 1080.0 );

  vector<Wt::WLineEdit *> edits;
  find_widgets<Wt::WLineEdit>( editor.m_window->contents(), edits );
  size_t num_area = 0, num_counts = 0;
  for( Wt::WLineEdit * const edit : edits )
  {
    double value = 0.0;
    if( stringstream( edit->text().toUTF8() ) >> value )
    {
      num_area += (fabs(value - area) < 0.01);
      num_counts += (fabs(value - counts) < 150.0);
    }
  }//for( Wt::WLineEdit * const edit : edits )
  BOOST_CHECK_EQUAL( num_area, size_t(1) );
  BOOST_CHECK_EQUAL( num_counts, size_t(0) );
}//BOOST_AUTO_TEST_CASE( PeakEditorShowsRegionPeakArea )


// Counts below the continuum are subtracted too: noise around the continuum, from 1500 to 1590 keV, is not an area.  The channel
//  that is added to the region has as many counts as the continuum.
BOOST_AUTO_TEST_CASE( PeakEditorRegionPeakAreaOfNoise )
{
  vector<float> noise;
  for( size_t i = 0; i < 30; ++i )
    noise.push_back( (i % 2) ? 120.0f : 80.0f );

  PeakEditorFixture editor;
  editor.m_interspec->setSpectrum( make_spectrum( 500, noise ), {1}, SpecUtils::SpectrumType::Foreground, {} );
  editor.open_for_region( 1500.0, 1590.0 );
  BOOST_CHECK_SMALL( editor.region_peak()->peakArea(), 0.1 );
  editor.set_text( 1590.0, "1593" );
  editor.apply();

  BOOST_CHECK_CLOSE( editor.region_peak()->upperX(), 1593.0, 1.0E-6 );
  BOOST_CHECK_SMALL( editor.region_peak()->peakArea(), 0.1 );
  const Wt::cpp17::any shown = editor.m_model->data( editor.m_model->index( 0, PeakModel::kAmplitude ), Wt::ItemDataRole::Display );
  BOOST_CHECK_SMALL( Wt::asNumber( shown ) - editor.region_peak()->peakArea(), 0.1 );  //what the Peak Manager shows
}//BOOST_AUTO_TEST_CASE( PeakEditorRegionPeakAreaOfNoise )


// The peaks table of the energy calibration tab. Fixing the mean of a peak takes away its check box for the calibration.
BOOST_AUTO_TEST_CASE( EnergyCalibrationTable )
{
  PeakTableFixture table;
  table.use_table_of( table.m_interspec->energyCalTool() );
  table.check_rows( "Before editing" );

  // If the check box for the calibration is right is tested by `EnergyCalibrationCheckBox`
  const set<int> skip{ PeakModel::kUseForCalibration };
  table.type_in_cell( 1, PeakModel::kIsotope, "Co60" );
  table.check_rows( "Nuclide typed", skip );
  table.type_in_cell( 1, PeakModel::kPhotoPeakEnergy, "1332.49 keV" );
  table.check_rows( "Photopeak energy typed", skip );

  table.m_model->setPeakFitFor( table.m_model->index(1,0), PeakDef::Mean, false );
  table.check_rows( "Mean of the peak fixed" );
  table.m_model->setPeakFitFor( table.m_model->index(1,0), PeakDef::Mean, true );
  table.check_rows( "Mean of the peak fit again" );
}//BOOST_AUTO_TEST_CASE( EnergyCalibrationTable )


// A peak can be used for the energy calibration once it has a nuclide; the check box must then say so.
BOOST_AUTO_TEST_CASE( EnergyCalibrationCheckBox )
{
  PeakTableFixture table;
  table.use_table_of( table.m_interspec->energyCalTool() );
  table.type_in_cell( 1, PeakModel::kIsotope, "Co60" );
  table.draw();

  const shared_ptr<const PeakDef> peak = table.m_model->peak( table.m_model->index(1,0) );
  BOOST_REQUIRE( peak );
  BOOST_CHECK( peak->useForEnergyCalibration() );
  vector<Wt::WCheckBox *> boxes;
  find_widgets<Wt::WCheckBox>( table.cell(1,PeakModel::kUseForCalibration), boxes );
  BOOST_REQUIRE_EQUAL( boxes.size(), 1 );
  BOOST_CHECK_EQUAL( boxes[0]->isChecked(), peak->useForEnergyCalibration() );

  // The user un-checks it
  boxes[0]->setChecked( false );
  boxes[0]->changed().emit();
  BOOST_CHECK( !table.m_model->peak( table.m_model->index(1,0) )->useForEnergyCalibration() );
}//BOOST_AUTO_TEST_CASE( EnergyCalibrationCheckBox )


#if( USE_REL_ACT_TOOL )
// "Isotopics from peaks" shows if a peak is used just before its mean
BOOST_AUTO_TEST_CASE( IsotopicsFromPeaksTable )
{
  PeakTableFixture table;
  table.use_table_of( table.m_interspec->relActManualWidget( true ) );
  table.check_rows( "Before editing" );
  table.set_cell( 1, PeakModel::kIsotope, "Co60" );
  table.check_rows( "Nuclide set" );
  table.set_cell( 1, PeakModel::kPhotoPeakEnergy, "S.E. 1332.49 keV" );
  table.check_rows( "Changed to a single escape peak" );
  table.set_cell( 1, PeakModel::kIsotope, "" );
  table.check_rows( "Nuclide erased" );

  // An escape peak has no check box, also if the peak was not used before
  table.set_cell( 1, PeakModel::kIsotope, "Co60" );
  const Wt::WModelIndex use_index = table.m_model->index( 1, PeakModel::kUseForManualRelEff );
  const Wt::WModelIndex use_shield_index = table.m_model->index( 1, PeakModel::kUseForShieldingSourceFit );
  table.m_model->setData( use_index, Wt::cpp17::any(false), Wt::ItemDataRole::Checked );
  table.m_model->setData( use_shield_index, Wt::cpp17::any(false), Wt::ItemDataRole::Checked );
  table.check_rows( "Peak not used" );
  table.set_cell( 1, PeakModel::kPhotoPeakEnergy, "S.E. 1332.49 keV" );
  table.check_rows( "Peak that is not used, changed to a single escape peak" );

  // For a reaction too
  table.set_cell( 1, PeakModel::kIsotope, "H(n,g)" );
  BOOST_REQUIRE_EQUAL( table.source(1), "H(n,g)" );
  table.m_model->setData( use_index, Wt::cpp17::any(true), Wt::ItemDataRole::Checked );
  table.check_rows( "Reaction set" );
  table.set_cell( 1, PeakModel::kPhotoPeakEnergy, "S.E. 2223.25 keV" );
  table.check_rows( "Reaction changed to a single escape peak" );
}//BOOST_AUTO_TEST_CASE( IsotopicsFromPeaksTable )
#endif //USE_REL_ACT_TOOL


BOOST_AUTO_TEST_CASE( ActivityShieldingFitTable )
{
  PeakTableFixture table;
  table.use_table_of( table.m_interspec->shieldingSourceFit() );
  table.check_rows( "Before editing" );
  table.set_cell( 1, PeakModel::kIsotope, "Co60" );
  table.check_rows( "Nuclide set" );
  table.set_cell( 1, PeakModel::kPhotoPeakEnergy, "S.E. 1332.49 keV" );
  table.check_rows( "Changed to a single escape peak" );
}//BOOST_AUTO_TEST_CASE( ActivityShieldingFitTable )


// The lines of the nuclide library of the CNF export: only a line that is written has a check box for being the key line
BOOST_AUTO_TEST_CASE( CnfLibraryTable )
{
  using ExportSpecFileCAM::GenieLibraryModel;

  PeakTableFixture session;
  ExportSpecFileCAM::GenieLibrarySource source;
  source.name = "Co-60";
  for( const float energy : { 347.1f, 1173.2f, 1332.5f } )
  {
    ExportSpecFileCAM::GenieLibraryLine line;
    line.energy = energy;
    line.yield = 1.0E-4f*energy;
    source.lines.push_back( line );
  }

  const shared_ptr<GenieLibraryModel> model = make_shared<GenieLibraryModel>();
  model->setSources( { source } );
  RowStretchTreeView * const view = session.m_app->root()->addNew<RowStretchTreeView>();
  view->setModel( model );
  const Wt::WModelIndex source_index = model->index( 0, 0 );
  view->expand( source_index );
  stringstream html;
  view->htmlText( html );

  const int key_col = static_cast<int>( GenieLibraryModel::Column::Key );
  const int include_col = static_cast<int>( GenieLibraryModel::Column::Include );
  BOOST_CHECK( model->setData( model->index(0,include_col,source_index), Wt::cpp17::any(false), Wt::ItemDataRole::Checked ) );
  BOOST_CHECK( model->setData( model->index(1,key_col,source_index), Wt::cpp17::any(true), Wt::ItemDataRole::Checked ) );
  view->htmlText( html );

  for( int row = 0; row < 3; ++row )
  {
    Wt::WWidget * const cell = view->itemWidget( model->index(row,include_col,source_index) );
    vector<Wt::WCheckBox *> boxes;
    find_widgets<Wt::WCheckBox>( cell, boxes );
    BOOST_CHECK_MESSAGE( boxes.size() == 1, "The check box for if line " << row << " is written is gone" );
  }

  // Line 0 is not written, so it has no key line check box; it gets one when it is written again, and loses it when not
  for( const bool include : { true, false } )
  {
    BOOST_CHECK( model->setData( model->index(0,include_col,source_index), Wt::cpp17::any(include), Wt::ItemDataRole::Checked ) );
    view->htmlText( html );
    vector<Wt::WCheckBox *> boxes;
    find_widgets<Wt::WCheckBox>( view->itemWidget( model->index(0,key_col,source_index) ), boxes );
    BOOST_CHECK_EQUAL( boxes.size(), (include ? 1 : 0) );
  }
}//BOOST_AUTO_TEST_CASE( CnfLibraryTable )
