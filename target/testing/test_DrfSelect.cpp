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

/* Tests of the Detector Efficiency dialog: the form that makes a detector from a formula, or from coefficients
 (which can be pasted from a spreadsheet), detectors in "interspec://drf/..." URLs, and finding a detector from its
 name, or in a GADRAS folder.
 */

// Must be defined before Windows.h (or any header that includes it) is included
#ifdef _WIN32
  #define WIN32_LEAN_AND_MEAN
  #include <winsock2.h>
  #include <windows.h>
#endif

#include "InterSpec_config.h"

#define BOOST_TEST_MODULE TestDrfSelect
#include <boost/test/included/unit_test.hpp>

#include <cmath>
#include <memory>
#include <string>
#include <vector>
#include <fstream>
#include <sstream>
#include <filesystem>

#include <Wt/WText.h>
#include <Wt/WComboBox.h>
#include <Wt/WLineEdit.h>
#include <Wt/WTextArea.h>
#include <Wt/WPushButton.h>
#include <Wt/WButtonGroup.h>
#include <Wt/WApplication.h>
#include <Wt/WRadioButton.h>
#include <Wt/WContainerWidget.h>
#include <Wt/Test/WTestEnvironment.h>

#include "rapidxml/rapidxml.hpp"
#include "rapidxml/rapidxml_print.hpp"

#include "SpecUtils/SpecFile.h"
#include "SpecUtils/StringAlgo.h"
#include "SpecUtils/Filesystem.h"

#include "InterSpec/SpecMeas.h"
#include "InterSpec/InterSpec.h"
#include "InterSpec/DrfSelect.h"
#include "InterSpec/SimpleDialog.h"
#include "InterSpec/InterSpecApp.h"
#include "InterSpec/BatchActivity.h"
#include "InterSpec/PhysicalUnits.h"
#include "InterSpec/DecayDataBaseServer.h"
#include "InterSpec/DetectorPeakResponse.h"

using namespace std;

namespace
{
using GeomType = DetectorPeakResponse::EffGeometryType;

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
  BOOST_REQUIRE_NO_THROW( InterSpec::setStaticDataDirectory( datadir ) );
  DecayDataBaseServer::setDecayXmlFile( SpecUtils::append_path( datadir, "sandia.decay.xml" ) );
}//set_data_dir()


class SessionFixture
{
public:
  std::unique_ptr<Wt::Test::WTestEnvironment> m_env;
  InterSpecApp *m_app = nullptr;
  std::unique_ptr<Wt::WApplication::UpdateLock> m_lock;
  InterSpec *m_interspec = nullptr;

  SessionFixture()
  {
    set_data_dir();

    string app_root = SpecUtils::append_path( InterSpec::staticDataDirectory(), ".." );
    app_root = SpecUtils::lexically_normalize_path( app_root );

    m_env.reset( new Wt::Test::WTestEnvironment( "", "", Wt::EntryPointType::Application ) );
    m_env->setAppRoot( app_root );
    m_app = new InterSpecApp( *m_env );
    m_lock.reset( new Wt::WApplication::UpdateLock(m_app) );
    m_interspec = m_app->viewer();
    BOOST_REQUIRE( m_interspec );
  }

  ~SessionFixture()
  {
    // `m_app` is owned by the environment
    m_lock.reset();
    m_env.reset();
  }
};//class SessionFixture


/** All widgets of a type in `parent`, in the order they are on the page. */
template<class T>
vector<T *> widgets_of_type( Wt::WWidget *parent )
{
  vector<T *> answer;
  for( Wt::WWidget * const child : parent->children() )
  {
    if( T * const widget = dynamic_cast<T *>( child ) )
      answer.push_back( widget );
    const vector<T *> below = widgets_of_type<T>( child );
    answer.insert( end(answer), begin(below), end(below) );
  }
  return answer;
}//widgets_of_type(...)


template<class T>
T *widget_with_class( Wt::WWidget *parent, const string &style_class )
{
  for( T * const widget : widgets_of_type<T>( parent ) )
  {
    if( widget->hasStyleClass( style_class ) )
      return widget;
  }
  BOOST_REQUIRE_MESSAGE( false, "No widget with style class " << style_class );
  return nullptr;
}//widget_with_class(...)


/** The Detector Efficiency dialog, at Import, From a formula. */
class FormulaFixture : public SessionFixture
{
public:
  DrfSelect *m_select = nullptr;
  Wt::WTextArea *m_text = nullptr;
  Wt::WText *m_check = nullptr;
  Wt::WComboBox *m_type = nullptr;
  Wt::WRadioButton *m_kev = nullptr, *m_mev = nullptr;
  Wt::WLineEdit *m_name = nullptr, *m_diameter = nullptr, *m_setback = nullptr, *m_distance = nullptr;
  Wt::WLineEdit *m_min_energy = nullptr, *m_max_energy = nullptr;
  Wt::WContainerWidget *m_form = nullptr;

  FormulaFixture()
    : SessionFixture()
  {
    DrfSelectWindow * const window = m_interspec->showDrfSelectWindow();
    BOOST_REQUIRE( window && window->widget() );
    m_select = window->widget();

    click( m_select, "dsl-tab-import" );
    click( m_select, "dsl-from-formula" );

    m_form = widget_with_class<Wt::WContainerWidget>( m_select, "DrfFormulaForm" );
    m_check = widget_with_class<Wt::WText>( m_form, "DrfFormCheck" );

    const vector<Wt::WTextArea *> texts = widgets_of_type<Wt::WTextArea>( m_form );
    const vector<Wt::WComboBox *> combos = widgets_of_type<Wt::WComboBox>( m_form );
    const vector<Wt::WRadioButton *> radios = widgets_of_type<Wt::WRadioButton>( m_form );
    const vector<Wt::WLineEdit *> edits = widgets_of_type<Wt::WLineEdit>( m_form );
    BOOST_REQUIRE_EQUAL( texts.size(), 1u );
    BOOST_REQUIRE_EQUAL( combos.size(), 1u );
    BOOST_REQUIRE_EQUAL( radios.size(), 2u );
    BOOST_REQUIRE_EQUAL( edits.size(), 7u );
    m_text = texts[0];
    m_type = combos[0];
    m_kev = radios[0];
    m_mev = radios[1];
    m_name = edits[0];
    m_diameter = edits[1];
    m_setback = edits[2];
    m_distance = edits[4];
    m_min_energy = edits[5];
    m_max_energy = edits[6];
  }//FormulaFixture()


  /** Clicks the button with the text of `key`. */
  static void click( Wt::WWidget *parent, const string &key )
  {
    for( Wt::WPushButton * const button : widgets_of_type<Wt::WPushButton>( parent ) )
    {
      if( button->text().key() == key )
      {
        button->clicked().emit( Wt::WMouseEvent() );
        return;
      }
    }
    BOOST_REQUIRE_MESSAGE( false, "No button " << key );
  }//click(...)


  /** Changes the text of a field, as the user would. */
  template<class T>
  static void enter( T *edit, const string &text )
  {
    edit->setText( Wt::WString::fromUTF8( text ) );
    edit->textInput().emit();
  }


  void set_type( const int index )
  {
    m_type->setCurrentIndex( index );
    m_type->activated().emit( index );
  }


  void set_mev( const bool mev )
  {
    Wt::WRadioButton * const button = mev ? m_mev : m_kev;
    button->group()->setCheckedButton( button );
    button->group()->checkedChanged().emit( button );
  }


  /** The detector the form has now; null if it does not have one, and then a message is shown to the user. */
  shared_ptr<const DetectorPeakResponse> drf() const
  {
    const shared_ptr<const DetectorPeakResponse> answer = m_select->previewedDetector();
    BOOST_CHECK_EQUAL( !answer, m_check->hasStyleClass( "Bad" ) );
    return answer;
  }


  string message() const { return m_check->text().toUTF8(); }


  /** What the form has after `text` is pasted in: the message, the name, and the other fields the text can fill. */
  vector<string> fields_after( const string &text )
  {
    enter( m_text, "" );
    enter( m_text, text );
    vector<string> answer = { message(), to_string( m_type->currentIndex() ) };
    for( const Wt::WFormWidget *edit : { m_name, m_diameter, m_distance, m_setback, m_min_energy, m_max_energy } )
      answer.push_back( edit->valueText().toUTF8() );
    return answer;
  }
};//class FormulaFixture


/** The value of exp( c0 + c1*log(x) + ... ) */
double exp_log_series( const vector<double> &coefs, const double x )
{
  double exponent = 0.0;
  for( size_t i = 0; i < coefs.size(); ++i )
    exponent += coefs[i] * std::pow( std::log(x), static_cast<double>(i) );
  return std::exp( exponent );
}
}//namespace


// First, since nothing else has loaded the text of the Detector Efficiency dialog in the session
BOOST_FIXTURE_TEST_CASE( InvalidDetectorUrl, SessionFixture )
{
  string message;
  try
  {
    m_interspec->handleAppUrl( "interspec://drf/specify?VER=99&junk=1" );
  }catch( std::exception &e )
  {
    message = e.what();
  }

  BOOST_CHECK_MESSAGE( !message.empty() && !SpecUtils::contains( message, "??" ), message );
  BOOST_CHECK_MESSAGE( SpecUtils::contains( message, "'VER'" ), message );
}//InvalidDetectorUrl


// A row of the spreadsheet that detectors are characterized in has the detector's size, the distance, and so on.
BOOST_FIXTURE_TEST_CASE( PastedSpreadsheetRow, FormulaFixture )
{
  const vector<double> coefs = { -6.21, -1.12, -0.23, 0.05 };
  const string default_name = m_name->text().toUTF8();
  const string coef_cells = "MeV\t-6.21\t-1.12\t-0.23\t0.05\t0\t0";
  const string row = "Yes\tDetX\tCs137 cal\tcomment\tYes\t2.5\t25\t0.2\t0.5\t19.6\t25.5\t50\t3000\t" + coef_cells;

  enter( m_text, row );
  shared_ptr<const DetectorPeakResponse> det = drf();
  BOOST_REQUIRE_MESSAGE( det, message() );
  BOOST_CHECK_EQUAL( det->name(), "DetX" );
  BOOST_CHECK( !det->isFixedGeometry() );
  BOOST_CHECK_CLOSE( det->detectorDiameter(), 5.0*PhysicalUnits::cm, 1.0E-3 );
  BOOST_CHECK_CLOSE( det->detectorSetback(), 0.5*PhysicalUnits::cm, 1.0E-3 );
  BOOST_CHECK_CLOSE( det->lowerEnergy(), 50.0, 1.0E-3 );
  BOOST_CHECK_CLOSE( det->upperEnergy(), 3000.0, 1.0E-3 );

  // The coefficients are of the absolute efficiency at 25 cm
  const double absolute = exp_log_series( coefs, 0.6617 );
  BOOST_CHECK_CLOSE( det->efficiency( 661.7f, 25.0*PhysicalUnits::cm ), absolute, 0.01 );

  // What was used is shown to the user
  BOOST_CHECK_EQUAL( m_name->text().toUTF8(), "DetX" );
  BOOST_CHECK_EQUAL( m_setback->text().toUTF8(), "0.5 cm" );
  BOOST_CHECK_EQUAL( m_distance->text().toUTF8(), "25 cm" );
  BOOST_CHECK_EQUAL( m_type->currentIndex(), 1 );
  BOOST_CHECK( m_mev->isChecked() );
  BOOST_CHECK( !m_distance->isHidden() && !m_distance->parent()->parent()->isHidden() );

  // Another row replaces the values of the first, except where the user made a change
  enter( m_setback, "1 cm" );
  const string row2 = "No\tDetY\tcal\tcomment\tYes\t4\t100\t0.2\t0.75\t50.3\t100.75\t60\t2000\t" + coef_cells;
  enter( m_text, row2 );
  det = drf();
  BOOST_REQUIRE_MESSAGE( det, message() );
  BOOST_CHECK_EQUAL( det->name(), "DetY" );
  BOOST_CHECK_CLOSE( det->detectorDiameter(), 8.0*PhysicalUnits::cm, 1.0E-3 );
  BOOST_CHECK_CLOSE( det->detectorSetback(), 1.0*PhysicalUnits::cm, 1.0E-3 );
  BOOST_CHECK_CLOSE( det->upperEnergy(), 2000.0, 1.0E-3 );
  BOOST_CHECK_CLOSE( det->efficiency( 661.7f, 100.0*PhysicalUnits::cm ), absolute, 0.01 );

  // The user can change what the row gave
  enter( m_diameter, "7 cm" );
  set_type( 0 );
  det = drf();
  BOOST_REQUIRE_MESSAGE( det, message() );
  BOOST_CHECK_CLOSE( det->detectorDiameter(), 7.0*PhysicalUnits::cm, 1.0E-3 );
  BOOST_CHECK_CLOSE( det->farFieldIntrinsicEfficiency( 661.7f ), absolute, 0.01 );
  enter( m_diameter, "8 cm" );
  enter( m_setback, "0.75 cm" );
  set_type( 1 );

  // With only coefficients, the values of the last row are not kept
  enter( m_text, "-6.21 -1.12 -0.23" );
  BOOST_CHECK_EQUAL( m_name->text().toUTF8(), default_name );
  BOOST_CHECK_EQUAL( m_type->currentIndex(), 0 );
  BOOST_CHECK_EQUAL( m_distance->text().toUTF8(), "" );
  BOOST_CHECK_EQUAL( m_max_energy->text().toUTF8(), "" );
  BOOST_CHECK( m_kev->isChecked() );
}//PastedSpreadsheetRow


// Cells can be empty, or have spaces, commas, "No" or "keV" in them
BOOST_FIXTURE_TEST_CASE( PastedSpreadsheetCells, FormulaFixture )
{
  const double absolute = exp_log_series( { -6.21, -1.12, -0.23 }, 0.6617 );
  const string coef_cells = "MeV\t-6.21\t-1.12\t-0.23";

  const vector<string> far_field = {
    "Yes\tMy HPGe, 40%\tcal at 662 keV\tNo shield, see log\tYes\t2.5\t25\t0\t0.5\t19.6\t25.5\t40\t50\t3000\t" + coef_cells,
    "\tMy HPGe, 40%\tcal at 662 keV\tNo\tYes\t2.5\t25\t\t0.5\t\t25.5\t40\t50\t3000\t" + coef_cells,  //no source radius or area
    "Yes\tMy HPGe, 40%\t\t\tYes\t2.5\t\t0\t0.5\t19.6\t25.5\t\t50\t3000\t" + coef_cells,  //only the distance to the crystal
    "Yes;My HPGe, 40%;cal;comment;Yes;2,5;25;0;0,5;19,6;25,5;50;3000;MeV;-6,21;-1,12;-0,23",
    // A column
    "My HPGe, 40%\nPoint\nA comment\nYes\n\n2.5\n25\n0\n0.5\n19.6\n25.5\n40\n\n\n50\n3000\n\n\nMeV\n-6.21\n-1.12\n-0.23\n0\n"
  };
  for( const string &row : far_field )
  {
    BOOST_TEST_CONTEXT( row )
    {
      enter( m_text, row );
      const shared_ptr<const DetectorPeakResponse> det = drf();
      BOOST_CHECK_MESSAGE( det, message() );
      if( !det )
        continue;
      BOOST_CHECK_EQUAL( det->name(), "My HPGe, 40%" );
      BOOST_CHECK_CLOSE( det->detectorDiameter(), 5.0*PhysicalUnits::cm, 1.0E-3 );
      BOOST_CHECK_CLOSE( det->detectorSetback(), 0.5*PhysicalUnits::cm, 1.0E-3 );
      BOOST_CHECK_CLOSE( det->lowerEnergy(), 50.0, 1.0E-3 );
      BOOST_CHECK_CLOSE( det->upperEnergy(), 3000.0, 1.0E-3 );
      BOOST_CHECK_CLOSE( det->efficiency( 661.7f, 25.0*PhysicalUnits::cm ), absolute, 0.01 );
    }//BOOST_TEST_CONTEXT
  }//for( const string &row : far_field )

  // Efficiencies of a fixed geometry
  const vector<pair<string,GeomType>> fixed = {
    { "Contamination", GeomType::FixedGeomActPerCm2 }, { "OnContact", GeomType::FixedGeomTotalAct },
    { "Soil Bq-g", GeomType::FixedGeomActPerGram }
  };
  for( const pair<string,GeomType> &name_type : fixed )
  {
    enter( m_text, "Yes\t" + name_type.first + "\tcal\tcomment\tNo\t2.5\t0\t10\t0.5\t19.6\t0.5\t50\t3000\t" + coef_cells );
    const shared_ptr<const DetectorPeakResponse> det = drf();
    BOOST_REQUIRE_MESSAGE( det, message() );
    BOOST_CHECK( det->geometryType() == name_type.second );
    BOOST_CHECK_CLOSE( det->farFieldIntrinsicEfficiency( 661.7f ), absolute, 0.01 );
  }

  // A cell without the radius does not shift the others (it has to be entered then), and a column does not need the energies
  enter( m_text, "Yes\tDetX\tcal\tcomment\tYes\t\t25\t0\t0.5\t19.6\t25.5\t40\t50\t3000\t" + coef_cells );
  BOOST_CHECK_EQUAL( m_diameter->text().toUTF8(), "" );
  BOOST_CHECK_EQUAL( m_distance->text().toUTF8(), "25 cm" );
  BOOST_CHECK_EQUAL( m_setback->text().toUTF8(), "0.5 cm" );
  enter( m_text, "DetX\nPoint\n\nYes\n\n2.5\n25\n0\n0.5\n19.6\n25.5\n40\n\n\n\n\n\n\nMeV\n-6.21\n-1.12\n-0.23" );
  BOOST_CHECK_EQUAL( m_diameter->text().toUTF8(), "5 cm" );
  BOOST_CHECK_EQUAL( m_distance->text().toUTF8(), "25 cm" );
  BOOST_CHECK_EQUAL( m_max_energy->text().toUTF8(), "" );
  BOOST_CHECK( drf() );

  // Words, with more than one space between some
  enter( m_text, "DetX  cal comment Yes 2.5   25 0 0.5 19.6 25.5 50 3000 MeV  -6.21 -1.12 -0.23" );
  BOOST_CHECK_EQUAL( m_name->text().toUTF8(), "DetX" );
  BOOST_CHECK_EQUAL( m_diameter->text().toUTF8(), "5 cm" );
  BOOST_CHECK_EQUAL( m_distance->text().toUTF8(), "25 cm" );
  BOOST_CHECK( drf() );

  // Commas in the numbers can be decimal points, or separate the cells, whatever else separates the cells
  const vector<string> comma_rows = {
    "Yes DetX cal comment Yes 2,5 25 0 0 19 25 50 3000 MeV -6,21 -1,12 -0,23",
    "Yes DetX cal comment Yes 2,5 25 0 0,5 19 25 50 3000 MeV -6,21 -1,12 -0,23",
    "Yes DetX cal comment Yes 2,5 25 0 0,5 19,6 25,5 40,5 50 3000 MeV -6,21 -1,12 -0,23",
    "Yes\tDetX\tcal\tcomment\tYes\t2,5\t25\t0\t0\t19\t25\t50\t3000 MeV -6,21 -1,12 -0,23",
    "Yes, DetX, cal, comment, Yes, 2,5, 25, 0, 0, 19, 25, 50, 3000, MeV, -6,21, -1,12, -0,23",
    "Yes, DetX, cal, comment, Yes, 2,5, 25, 0, 0, 19, 25, 50, 3000 MeV -6,21, -1,12, -0,23",
    "Yes, DetX, cal, comment, Yes, 2.5, 25, 0, 0, 19.6, 25, 50, 3000, MeV, -6.21, -1.12, -0.23",
    "Yes, DetX, cal, comment, Yes, 2.5, 25, 0, 0, 19.6, 25, 50, 3000 MeV -6.21, -1.12, -0.23",
    "Yes,DetX,cal,comment,Yes,2.5,25,0,0,19.6,25,50,3000,MeV,-6.21,-1.12,-0.23",
    "Yes,DetX,cal,comment,Yes,2.5,25,0,0,19.6,25,50,3000 MeV -6.21,-1.12,-0.23",
    // Some cells are blank
    "Yes,DetX,cal,comment,Yes,2.5,,,0.5,,25.5,,50,3000,MeV,-6.21,-1.12,-0.23",
    "Yes,DetX,cal,comment,Yes,2.5,25, , ,19.6, , ,50,3000,MeV,-6.21,-1.12,-0.23",
    "Yes,DetX,cal,comment,Yes,,2.5,,0,0.5,19.6,25.5,,,,50,3000,,,MeV,-6.21,-1.12,-0.23",
    "Yes, DetX, cal, comment, Yes, 2,5, , , 0,5, , 25,5, , 50, 3000, MeV, -6,21, -1,12, -0,23"
  };
  for( const string &row : comma_rows )
  {
    BOOST_TEST_CONTEXT( row )
    {
      enter( m_text, row );
      const shared_ptr<const DetectorPeakResponse> det = drf();
      BOOST_CHECK_MESSAGE( det, message() );
      BOOST_CHECK_EQUAL( m_name->text().toUTF8(), "DetX" );
      BOOST_CHECK_EQUAL( m_diameter->text().toUTF8(), "5 cm" );
      BOOST_CHECK_EQUAL( m_distance->text().toUTF8(), "25 cm" );
      BOOST_CHECK_EQUAL( m_min_energy->text().toUTF8(), "50" );
      if( det )
        BOOST_CHECK_CLOSE( det->efficiency( 661.7f, 25.0*PhysicalUnits::cm ), absolute, 0.01 );
    }//BOOST_TEST_CONTEXT
  }//for( const string &row : comma_rows )

  // Whichever cells are blank, a row with only commas between its cells gives the same as one with tabs; also with the
  //  cells that are always blank in the spreadsheet
  const vector<vector<string>> layouts = {
    { "2.5", "25", "0", "0.5", "19.6", "25.5", "40", "50", "3000" },
    { "", "2.5", "25", "0", "0.5", "19.6", "25.5", "40", "", "", "50", "3000", "", "" }
  };
  for( const vector<string> &dims : layouts )
  {
    for( size_t blanks = 0; blanks < (size_t(1) << 9); ++blanks )
    {
      string row = "Yes\tDetX\tcal\tcomment\tYes\t";
      size_t number = 0;
      for( const string &dim : dims )
        row += ((!dim.empty() && (blanks & (size_t(1) << number++))) ? string() : dim) + "\t";
      row += coef_cells;

      vector<string> values[2];
      for( vector<string> &result : values )
      {
        enter( m_text, row );
        result = { message(), to_string( m_type->currentIndex() ) };
        for( const Wt::WFormWidget *edit : { m_diameter, m_distance, m_setback, m_min_energy, m_max_energy } )
          result.push_back( edit->valueText().toUTF8() );
        SpecUtils::ireplace_all( row, "\t", "," );
      }
      BOOST_CHECK_MESSAGE( values[0] == values[1], row << ": " << values[1][0] );
    }//for( loop over which cells are blank )
  }//for( const vector<string> &dims : layouts )

  // If the coefficients have decimal points, a comma in another number is not one, and does not shift the cells
  enter( m_text, "Yes DetX cal comment Yes 2,5 25 0 0 19 25 50 3000 MeV -6.21 -1.12 -0.23" );
  BOOST_CHECK( !drf() );
  BOOST_CHECK_MESSAGE( SpecUtils::contains( message(), "2,5" ), message() );
  enter( m_text, "Yes DetX cal comment Yes 2.5 25 0 0.5 19.6 25.5 50 3,000 MeV -6.21 -1.12 -0.23" );
  BOOST_CHECK( !drf() );
  BOOST_CHECK_MESSAGE( SpecUtils::contains( message(), "3,000" ), message() );
  enter( m_text, "Yes, DetX, cal, comment, Yes, 2,5, 25, , 0,5, , 25,5, , , , MeV, -6.21, -1.12, -0.23" );
  BOOST_CHECK( !drf() );
  BOOST_CHECK_MESSAGE( SpecUtils::contains( message(), "2,5" ), message() );

  // A number that can not be read is not replaced by the default
  enter( m_text, "Yes\tDetX\tcal\tcomment\tYes\t2.5 in\t25\t0\t0.5\t19.6\t25.5\t50\t3000\t" + coef_cells );
  BOOST_CHECK( !drf() );
  BOOST_CHECK_MESSAGE( SpecUtils::contains( message(), "2.5 in" ), message() );
}//PastedSpreadsheetCells


// The coefficients can be separated by something else than the cells before them; blank cells are still cells then
BOOST_FIXTURE_TEST_CASE( PastedRowOtherCoefficientSeparator, FormulaFixture )
{
  const vector<string> rows = {
    "Yes\tMy HPGe, 40%\tcal\ta comment\tYes\t2.5\t25\t0\t0.5\t19.6\t25.5\t40\t50\t3000\t",
    "Yes\tMy HPGe, 40%\tcal\ta comment\tYes\t2.5\t\t0\t0.5\t19.6\t25.5\t40\t50\t3000\t",
    "Yes\tMy HPGe, 40%\tcal\ta comment\tYes\t2.5\t\t0\t0.5\t19.6\t25.5\t50\t3000\t",
    "Yes\tDetX\tcal\tcomment\tYes\t\t2.5\t\t0\t0.5\t19.6\t25.5\t40\t\t\t50\t3000\t\t\t"
  };

  for( const string &row : rows )
  {
    const vector<string> expected = fields_after( row + "MeV\t-6.21\t-1.12\t-0.23" );
    BOOST_CHECK_EQUAL( expected[3], "5 cm" );
    BOOST_CHECK_EQUAL( m_setback->text().toUTF8(), "0.5 cm" );

    for( const string delim : { "\t", ";", "," } )
    {
      if( (delim == ",") && SpecUtils::contains( row, "," ) )
        continue;

      string other = row;
      SpecUtils::ireplace_all( other, "\t", delim.c_str() );
      for( const string coefs : { "MeV -6.21 -1.12 -0.23", "MeV  -6.21, -1.12, -0.23" } )
      {
        const vector<string> values = fields_after( other + coefs );
        BOOST_CHECK_EQUAL_COLLECTIONS( begin(values), end(values), begin(expected), end(expected) );
      }
    }//for( loop over what separates the cells )
  }//for( const string &row : rows )
}//PastedRowOtherCoefficientSeparator


// The size, distance, or energies of a row that is not complete are not dropped without telling the user
BOOST_FIXTURE_TEST_CASE( PastedRowWithWrongCells, FormulaFixture )
{
  const string coef_cells = "MeV\t-6.21\t-1.12\t-0.23\t0.05";
  const vector<string> rows = {
    "2.5\t25\t0.2\t0.5\t19.6\t25.5\t50\t3000\t",  //from the radius on
    "Yes\tDetX\tcal\tcomment\tYes\t2.5\t25\t0.2\t0.5\t19.6\t25.5\t3000\t",  //one cell less
    "Yes\tDetX\tcal\tcomment\tYes\t2.5\t25\t0.2\t0.5\t19.6\t25.5\t40\t7\t50\t3000\t",  //one more
    "Yes\tDetX\tcal\tcomment\t2.5\t25\t0.2\t0.5\t19.6\t25.5\t50\t3000\t",  //without far-field or fixed-geometry
    "Yes\tOnContact\tcal\tcomment\tNo\t2.5\t0\t10\t0.5\t19.6\t50\t3000\t"
  };
  for( const string &row : rows )
  {
    enter( m_text, row + coef_cells );
    const shared_ptr<const DetectorPeakResponse> det = drf();
    // Either all of the numbers can be used, or the user is told that they can not
    const bool used = det && (det->upperEnergy() == 3000.0)
                      && (det->isFixedGeometry() || (fabs(det->detectorDiameter() - 5.0*PhysicalUnits::cm) < 1.0E-3));
    BOOST_CHECK_MESSAGE( !det || used, row << ": " << message() << ", for a diameter of " << m_diameter->text().toUTF8() );
    BOOST_CHECK_MESSAGE( !message().empty() && !SpecUtils::contains( message(), "??" ), message() );
  }

  // Numbers on both sides of the unit
  enter( m_text, "-6.21 -1.12 -0.23 MeV 0.05 0.1 0.2" );
  BOOST_CHECK_MESSAGE( !drf(), message() );

  // A blank cell that can not be seen, and a decimal comma in a row with a cell less, would shift the other numbers
  for( const string text : { "Yes DetX cal comment Yes 2.5  0 0.5 19.6 25.5 40 50 3000 MeV -6.21 -1.12 -0.23",
                             "Yes, DetX, cal, comment, Yes, 2,5, 25, 0, 0, 19, 25, 3000, MeV, -6.21, -1.12, -0.23" } )
  {
    enter( m_text, text );
    BOOST_CHECK_MESSAGE( !drf(), text << ": " << message() );
    BOOST_CHECK_EQUAL( message(), Wt::WString::tr("dsl-f-err-row").toUTF8() );
  }

  // The efficiency of a far-field row is for the distance, so it is needed, and can not be negative
  const string start = "Yes\tDetX\tcal\tcomment\tYes\t2.5\t", energies = "\t50\t3000\t";
  for( const string cells : { "\t0.2\t0.5\t19.6\t", "-25\t0.2\t0.5\t19.6\t25.5", "25\t0.2\t-0.5\t19.6\t24.5" } )
  {
    enter( m_text, start + cells + energies + coef_cells );
    BOOST_CHECK_MESSAGE( !drf(), cells << ": " << message() );
  }
  enter( m_text, start + "\t0.2\t0.5\t19.6\t" + energies + coef_cells );
  BOOST_CHECK_EQUAL( message(), Wt::WString::tr("ds-err-det-dist-pos").toUTF8() );
  enter( m_distance, "25 cm" );
  BOOST_CHECK_MESSAGE( drf(), message() );
  enter( m_distance, "" );

  // A word before the unit is fine
  enter( m_text, "DetX\t" + coef_cells );
  BOOST_CHECK_MESSAGE( drf(), message() );
}//PastedRowWithWrongCells


// The energy range of a row has the same rules as the fields for it
BOOST_FIXTURE_TEST_CASE( PastedRowEnergyRange, FormulaFixture )
{
  const string row = "Yes\tDetX\tcal\tcomment\tYes\t2.5\t25\t0\t0.5\t19.6\t25.5\t";
  const string coef_cells = "\tMeV\t-6.21\t-1.12\t-0.23";

  for( const string energies : { "50\t", "3000\t50", "50\t50" } )
  {
    enter( m_text, row + energies + coef_cells );
    BOOST_CHECK_MESSAGE( !drf(), "'" << energies << "' was accepted, with the range '" << m_min_energy->text().toUTF8()
                                 << "' to '" << m_max_energy->text().toUTF8() << "'" );
    BOOST_CHECK_MESSAGE( !message().empty() && !SpecUtils::contains( message(), "??" ), message() );
  }

  // In a column, a blank cell is not taken for one of the cells that are always blank next to it
  const string column = "DetX\nPoint\n\nYes\n\n2.5\n25\n0\n0.5\n19.6\n25.5\n40\n\n\n50\n3000\n\n\nMeV\n-6.21\n-1.12\n-0.23";
  enter( m_text, column );
  BOOST_CHECK_MESSAGE( drf(), message() );
  string no_high = column, no_radius = column;
  SpecUtils::ireplace_all( no_high, "\n3000\n", "\n\n" );
  enter( m_text, no_high );
  BOOST_CHECK_MESSAGE( !drf(), message() );
  SpecUtils::ireplace_all( no_radius, "\n2.5\n", "\n\n" );
  enter( m_text, no_radius );
  BOOST_CHECK_EQUAL( m_distance->text().toUTF8(), "25 cm" );
  BOOST_CHECK_EQUAL( m_setback->text().toUTF8(), "0.5 cm" );

  // Without either there is no range, and without the lowest one it is from zero
  enter( m_text, row + "\t" + coef_cells );
  shared_ptr<const DetectorPeakResponse> det = drf();
  BOOST_REQUIRE_MESSAGE( det, message() );
  BOOST_CHECK_EQUAL( det->upperEnergy(), 0.0 );
  enter( m_text, row + "\t3000" + coef_cells );
  det = drf();
  BOOST_REQUIRE_MESSAGE( det, message() );
  BOOST_CHECK_EQUAL( det->lowerEnergy(), 0.0 );
  BOOST_CHECK_CLOSE( det->upperEnergy(), 3000.0, 1.0E-3 );
}//PastedRowEnergyRange


// As at the end of PastedSpreadsheetCells, but with whole numbers written like "25.", or a space before an energy
BOOST_FIXTURE_TEST_CASE( PastedRowOnlyCommas, FormulaFixture )
{
  const vector<vector<string>> layouts = {
    { "2.5", "25", "0", "0.5", "19.6", "25.5", "40", "50", "3000" },
    { "", "2.5", "25", "0", "0.5", "19.6", "25.5", "40", "", "", "50", "3000", "", "" },
    { "2.5", "25", "0", "0.5", "19.6", "25.5", "50", "3000" }
  };
  // What is before and after a whole number, for all of them, and for the lowest and the highest energy
  const vector<vector<string>> formats = {
    { "", ".", "", ".", "", "." }, { "", "", "", ".", "", "." }, { "", "", "", "", " ", "" }, { "", "", " ", "", "", "" },
    { "", "", " ", "", " ", "" }
  };

  for( const vector<string> &format : formats )
  {
    for( const vector<string> &dims : layouts )
    {
      const size_t num_numbers = dims.size() - std::count( begin(dims), end(dims), string() );
      size_t num_different = 0;
      string example;
      for( size_t blanks = 0; blanks < (size_t(1) << num_numbers); ++blanks )
      {
        string tabs = "Yes\tDetX\tcal\tcomment\tYes\t", commas = "Yes,DetX,cal,comment,Yes,";
        size_t number = 0;
        for( const string &dim : dims )
        {
          if( !dim.empty() && !(blanks & (size_t(1) << number++)) )
          {
            const size_t pos = (dim == "50") ? 2 : ((dim == "3000") ? 4 : 0);
            const bool whole = !SpecUtils::contains( dim, "." );
            tabs += dim;
            commas += whole ? (format[pos] + dim + format[pos+1]) : dim;
          }
          tabs += "\t";
          commas += ",";
        }//for( const string &dim : dims )

        const vector<string> expected = fields_after( tabs + "MeV\t-6.21\t-1.12\t-0.23" );
        const vector<string> values = fields_after( commas + "MeV,-6.21,-1.12,-0.23" );
        num_different += (values != expected);
        if( example.empty() && (values != expected) )
          example = commas + ": " + values[0];
      }//for( loop over which cells are blank )
      BOOST_CHECK_MESSAGE( num_different == 0, num_different << " rows differ from those with tabs, e.g. " << example );
    }//for( const vector<string> &dims : layouts )
  }//for( const vector<string> &format : formats )
}//PastedRowOnlyCommas


// The text of two detectors is not taken as one of them, or as a mix of both
BOOST_FIXTURE_TEST_CASE( PastedTwoDetectors, FormulaFixture )
{
  const string row_1 = "Yes\tDet One\tcal\tcomment\tYes\t2.5\t25\t0\t0.5\t19.6\t25.5\t40\t50\t3000\tMeV\t-6.21\t-1.12\t-0.23";
  const string row_2 = "Yes\tDet Two\tcal\tcomment\tYes\t3.5\t100\t0\t0.5\t38.5\t100.5\t80\t60\t2800\tMeV\t-7.5\t-1.02\t-0.13";
  const string column = "My HPGe\nPoint\nA comment\nYes\n\n2.5\n25\n0\n0.5\n19.6\n25.5\n40\n\n\n50\n3000\n\n\nMeV\n-6.21\n-1.12\n-0.23";

  // The two columns next to each other, as they are copied from a spreadsheet
  string columns, line;
  istringstream column_lines( column );
  while( std::getline( column_lines, line ) )
    columns += (columns.empty() ? "" : "\n") + line + "\t" + line;

  vector<string> texts = {
    row_1 + "\n" + row_2, row_1 + "\r\n" + row_2 + "\r\n", row_1 + row_2, row_1 + "\n" + row_1,
    row_1 + "\n" + row_2 + "\n" + row_1, column + "\n" + column, columns,
    "MeV\tMeV\n-6.21\t-7.5\n-1.12\t-1.02\n-0.23\t-0.13", "MeV MeV\n-6.21 -7.5\n-1.12 -1.02\n-0.23 -0.13",
    "DetA MeV -6.21 -1.12 -0.23\nDetB MeV -7.5 -1.02 -0.13", "DetA MeV -6.21 -1.12 -0.23; DetB MeV -7.5 -1.02 -0.13",
    "DetA, MeV, -6.21, -1.12, -0.23\nDetB, MeV, -7.5, -1.02, -0.13", "DetA\tMeV\t-6.21\t-1.12\t-0.23\nDetB\tMeV\t-7.5\t-1.02\t-0.13",
    "MeV -6.21 -1.12 -0.23\nMeV -7.5 -1.02 -0.13", "DetA MeV -6.21 -1.12 -0.23\nMeV -7.5 -1.02 -0.13",
    "DetA MeV -6.21 -1.12 -0.23\nkeV -7.5 -1.02 -0.13",
    "MeV -6.21 -1.12 -0.23" + row_2,
    // The first one does not have coefficients
    "Yes\tDet One\tcal\tcomment\tYes\t2.5\t25\t0\t0.5\t19.6\t25.5\t40\t50\t3000\tMeV\t\t\t\n" + row_2
  };

  // The rows with other separators, for the cells and for the coefficients
  for( const string delim : { ",", ", ", ";", " " } )
  {
    string rows = row_1 + "\n" + row_2, with_spaces = rows;
    SpecUtils::ireplace_all( rows, "\t", delim.c_str() );
    texts.push_back( rows );
    for( const string cell : { "\t-6.21\t-1.12\t-0.23", "\t-7.5\t-1.02\t-0.13" } )
    {
      string coefs = cell;
      SpecUtils::ireplace_all( coefs, "\t", " " );
      SpecUtils::ireplace_all( with_spaces, cell.c_str(), coefs.c_str() );
    }
    string word_unit = with_spaces;
    SpecUtils::ireplace_all( word_unit, "\tMeV", " MeV" );
    for( string text : { with_spaces, word_unit } )
    {
      SpecUtils::ireplace_all( text, "\t", delim.c_str() );
      texts.push_back( text );
    }
  }//for( loop over separators )

  const string default_name = m_name->text().toUTF8(), default_diameter = m_diameter->text().toUTF8();
  for( const string &text : texts )
  {
    BOOST_TEST_CONTEXT( text )
    {
      enter( m_text, text );
      BOOST_CHECK_MESSAGE( !drf(), "Accepted, for '" << m_name->text().toUTF8() << "', with a diameter of "
                                   << m_diameter->text().toUTF8() );
      BOOST_CHECK_EQUAL( message(), Wt::WString::tr("dsl-f-err-several").toUTF8() );
      BOOST_CHECK( !SpecUtils::contains( message(), "??" ) );
      BOOST_CHECK_EQUAL( m_name->text().toUTF8(), default_name );
      BOOST_CHECK_EQUAL( m_diameter->text().toUTF8(), default_diameter );
    }//BOOST_TEST_CONTEXT
  }//for( const string &text : texts )

  // The unit can be in the name, or in a comment, also with numbers after it
  const string dims = "\tYes\t2.5\t25\t0\t0.5\t19.6\t25.5\t40\t50\t3000\tMeV\t-6.21\t-1.12\t-0.23";
  for( const string start : { "HPGe to 3 MeV\tcal\tcomment", "HPGe\tcal at 60 keV, 662, 1173, 1332\tcomment",
                              "HPGe\tto 3 MeV 2019\tcal at 662 keV", "MeV HPGe\tenergies in keV, MeV, or eV\tcomment" } )
  {
    string as_column = "\n" + start + dims, space_coefs = "Yes\t" + start + dims;
    SpecUtils::ireplace_all( as_column, "\t", "\n" );
    SpecUtils::ireplace_all( space_coefs, "\t-", " -" );
    for( const string &text : { "Yes\t" + start + dims, "\t" + start + dims, as_column, space_coefs } )
    {
      enter( m_text, text );
      BOOST_CHECK_MESSAGE( drf(), text << ": " << message() );
      BOOST_CHECK_EQUAL( m_name->text().toUTF8(), start.substr( 0, start.find( '\t' ) ) );
      BOOST_CHECK_EQUAL( m_diameter->text().toUTF8(), "5 cm" );
      BOOST_CHECK_EQUAL( m_distance->text().toUTF8(), "25 cm" );
    }
  }//for( loop over names and comments )

  for( const string text : { "HPGe to 3 MeV\tMeV\t-6.21\t-1.12\t-0.23", "HPGe in MeV MeV -6.21 -1.12 -0.23",
                             "HPGe\ncal at 60 keV, 662, 1173\nMeV\n-6.21\n-1.12\n-0.23", "HPGe to 3 MeV 2019\nMeV -6.21 -1.12 -0.23",
                             "HPGe\tcal at 60 keV, 662, 1173\tMeV\t-6.21\t-1.12\t-0.23" } )
  {
    enter( m_text, text );
    BOOST_CHECK_MESSAGE( drf(), text << ": " << message() );
    BOOST_CHECK( m_mev->isChecked() );
  }
}//PastedTwoDetectors


// A blank cell between the coefficients is not skipped, as then the ones after it would be of the wrong terms
BOOST_FIXTURE_TEST_CASE( PastedBlankCoefficient, FormulaFixture )
{
  set_mev( true );
  const string row = "Yes\tDetX\tcal\tcomment\tYes\t2.5\t25\t0\t0.5\t19.6\t25.5\t40\t50\t3000\t";
  const string column = "DetX\nPoint\n\nYes\n\n2.5\n25\n0\n0.5\n19.6\n25.5\n40\n\n\n50\n3000\n\n\n";

  // The cells of the coefficients, and what they are if a blank one is zero
  const vector<pair<string,vector<double>>> blanks = {
    { "-6.21\t\t-0.23\t0.05", { -6.21, 0, -0.23, 0.05 } }, { "-6.21\t\t-0.23", { -6.21, 0, -0.23 } },
    { "-6.21\t-1.12\t\t0.05", { -6.21, -1.12, 0, 0.05 } }, { "\t-1.12\t-0.23\t0.05", { 0, -1.12, -0.23, 0.05 } }
  };
  for( const pair<string,vector<double>> &cells : blanks )
  {
    const double x = 0.6617, gfactor = DetectorPeakResponse::fractionalSolidAngle( 5.0*PhysicalUnits::cm, 25.5*PhysicalUnits::cm );
    const double expected = exp_log_series( cells.second, x );
    vector<pair<string,double>> texts = { { row + "MeV\t" + cells.first, expected/gfactor } };
    for( const string delim : { ",", ";" } )
    {
      string other = texts[0].first;
      SpecUtils::ireplace_all( other, "\t", delim.c_str() );
      texts.push_back( { other, expected/gfactor } );
    }
    string column_coefs = cells.first;
    SpecUtils::ireplace_all( column_coefs, "\t", "\n" );
    texts.push_back( { column + "MeV\n" + column_coefs, expected/gfactor } );
    texts.push_back( { "MeV\t" + cells.first, expected } );
    if( cells.first[0] != '\t' )
      texts.push_back( { cells.first, expected } );

    // Either it is refused, as when a file with detectors is read, or the blank one is zero
    for( const pair<string,double> &text : texts )
    {
      enter( m_text, "" );
      enter( m_text, text.first );
      const shared_ptr<const DetectorPeakResponse> det = drf();
      if( det )
        BOOST_CHECK_MESSAGE( fabs( det->farFieldIntrinsicEfficiency( 661.7f ) - text.second ) < 1.0E-3*text.second,
                             text.first << ": the efficiency is " << det->efficiencyFormula() );
      else
        BOOST_CHECK_MESSAGE( !message().empty() && !SpecUtils::contains( message(), "??" ), message() );
    }
  }//for( const pair<string,vector<double>> &cells : blanks )

  // Blank cells after the last one are fine, and more than one space, or a blank line, is not a blank cell
  const double expected = exp_log_series( { -6.21, -1.12, -0.23 }, 0.6617 );
  for( const string text : { "MeV\t-6.21\t-1.12\t-0.23\t\t\t", "MeV,-6.21,-1.12,-0.23,,", "MeV  -6.21   -1.12  -0.23", "-6.21,  -1.12,  -0.23",
                             "-6.21\t-1.12\t-0.23\n", "-6.21\n\n-1.12\n\n-0.23" } )
  {
    enter( m_text, text );
    const shared_ptr<const DetectorPeakResponse> det = drf();
    BOOST_CHECK_MESSAGE( det, text << ": " << message() );
    if( det )
      BOOST_CHECK_CLOSE( det->farFieldIntrinsicEfficiency( 661.7f ), expected, 0.01 );
    set_mev( true );
  }
}//PastedBlankCoefficient


// If the titles of the spreadsheet are pasted together with a row, the first title is not the name of the detector
BOOST_FIXTURE_TEST_CASE( PastedRowWithHeader, FormulaFixture )
{
  const string row = "Yes\tDetX\tcal\tcomment\tYes\t2.5\t25\t0\t0.5\t19.6\t25.5\t40\t50\t3000\tMeV\t-6.21\t-1.12\t-0.23";
  const vector<string> headers = {
    "Visible\tName\tCal\tComment\tFar-field\tRadius\tDistance\tSource radius\tSetback\tArea\tCrystal distance\tRel. eff.\tLower\tUpper\tUnits\ta\tb\tc",
    "Visible\tDetector Name\tCalibration Geometry\tComments\tFar-Field Point Source Eff Cal?\tDetector Radius - a (cm)\t"
      "Source to Detector Face - d (cm)\tSource Radius - r (cm)\tDetector Setback (cm)\tDetector Area - (cm2)\tSource to Crystal Face - d (cm)\t"
      "Relative Efficiency (%)\tLower Energy Cutoff (keV)\tUpper Energy Cutoff (keV)\tkeV or MeV\tCoefficient a\tCoefficient b\tCoefficient c",
    "My detectors"
  };
  for( const string &header : headers )
  {
    for( const string delim : { "\t", ",", ";", " " } )
    {
      string text = header + "\n" + row;
      SpecUtils::ireplace_all( text, "\t", delim.c_str() );
      enter( m_text, "" );
      enter( m_text, text );
      const shared_ptr<const DetectorPeakResponse> det = drf();
      BOOST_CHECK_MESSAGE( !message().empty() && !SpecUtils::contains( message(), "??" ), message() );
      if( det )  //else the user was told why not
        BOOST_CHECK_MESSAGE( det->name() == "DetX", text << ": the name is '" << det->name() << "'" );
    }
  }//for( const string &header : headers )

  // A blank line before the row is fine; and so is a new line in a cell, which a spreadsheet puts in quotes
  string with_lines = row;
  SpecUtils::ireplace_all( with_lines, "\tcomment\t", "\t\"comment\nwith two lines\"\t" );
  string no_quotes = with_lines;
  SpecUtils::ireplace_all( no_quotes, "\"", "" );
  for( const string &text : { "\n" + row, "\t\t\t\n" + row, with_lines, no_quotes, headers[0] + "\n" + with_lines, headers[0] + "\r\n" + no_quotes,
                              headers[0] + "\n" + row.substr( 4 ), headers[0] + "\n" + row.substr( 3 ) } )  //also without the "Yes" for visible
  {
    enter( m_text, "" );
    enter( m_text, text );
    BOOST_CHECK_MESSAGE( drf(), text << ": " << message() );
    BOOST_CHECK_EQUAL( m_name->text().toUTF8(), "DetX" );
    BOOST_CHECK_EQUAL( m_diameter->text().toUTF8(), "5 cm" );
  }

  // Also if it is in the name
  for( const string name : { "Det\nX", "\"Det\nX\"" } )
  {
    string text = headers[0] + "\n" + row;
    SpecUtils::ireplace_all( text, "DetX", name.c_str() );
    enter( m_text, "" );
    enter( m_text, text );
    BOOST_CHECK_MESSAGE( drf(), text << ": " << message() );
    BOOST_CHECK_EQUAL( m_name->text().toUTF8(), name );
  }

  // A new line in double quotes does not start a row, also if several commas or semicolons are after it
  const string numbers = "Yes,2.5,25,0,0.5,19.6,25.5,40,50,3000,MeV,-6.21,-1.12,-0.23";
  for( const string &start : { "Yes,DetX,cal,\"a\nb, c, d, e\",", "DetX,cal,\"a\nb, c, d\",", "Yes,DetX,cal,\"3\"\" x 3\"\", a\nYes, c, d, e\",",
                               "Titles,b,c,d\nYes,DetX,cal,\"a\nb, c, d, e\",", "\"Two\nTitles\",b,c,d\nDetX,cal,\"a\nb, c, d\"," } )
  {
    for( const string delim : { ",", ";" } )
    {
      string text = start + numbers;
      SpecUtils::ireplace_all( text, ",", delim.c_str() );
      enter( m_text, "" );
      enter( m_text, text );
      BOOST_CHECK_MESSAGE( drf(), text << ": " << message() );
      BOOST_CHECK_MESSAGE( m_name->text().toUTF8() == "DetX", text << ": the name is '" << m_name->text().toUTF8() << "'" );
      BOOST_CHECK_EQUAL( m_diameter->text().toUTF8(), "5 cm" );
    }
  }//for( const string &start : ... )

  // The kind of a fixed geometry is not taken from the lines before the row
  enter( m_text, "" );
  enter( m_text, "Soil in Bq-g\nYes\tDetX\tcal\tcomment\tNo\t2.5\t0\t10\t0.5\t19.6\t0.5\t50\t3000\tMeV\t-6.21\t-1.12\t-0.23" );
  const shared_ptr<const DetectorPeakResponse> det = drf();
  BOOST_REQUIRE_MESSAGE( det, message() );
  BOOST_CHECK( det->geometryType() == GeomType::FixedGeomActPerCm2 );
}//PastedRowWithHeader


// Two rows are also not a mix of both detectors if the first one does not have an energy unit
BOOST_FIXTURE_TEST_CASE( PastedTwoDetectorsNoUnit, FormulaFixture )
{
  const string row_1 = "Yes\tDet One\tcal\tcomment\tYes\t2.5\t25\t0\t0.5\t19.6\t25.5\t40\t50\t3000";
  const string row_2 = "Yes\tDet Two\tcal\tcomment\tYes\t3.5\t100\t0\t0.5\t38.5\t100.5\t80\t60\t2800\tMeV\t-7.5\t-1.02\t-0.13";
  const string column_1 = "Det One\nPoint\nA comment\nYes\n\n2.5\n25\n0\n0.5\n19.6\n25.5\n40\n\n\n50\n3000\n\n\n\n-6.21\n-1.12\n-0.23";
  const string column_2 = "Det Two\nPoint\nA comment\nYes\n\n3.5\n100\n0\n0.5\n38.5\n100.5\n80\n\n\n60\n2800\n\n\nMeV\n-7.5\n-1.02\n-0.13";

  vector<string> texts = { column_1 + "\n" + column_2 };
  for( const string &first : { row_1 + "\t\t-6.21\t-1.12\t-0.23", row_1, row_1 + "\t\t-6.21\t-1.12\t-0.23\n" + row_1 } )
  {
    for( const string delim : { "\t", ",", ";", " " } )
    {
      string text = first + "\n" + row_2;
      SpecUtils::ireplace_all( text, "\t", delim.c_str() );
      texts.push_back( text );
    }
  }

  // Rows that end after the comment, or the radius
  texts.push_back( "Yes\tDet One\tcal\tcomment\n" + row_2 );
  texts.push_back( "Yes\tDet One\tcal\tcomment\tYes\t2.5\n" + row_2 );

  // Rows that start with the name, where the first only has a few numbers, as for a fixed geometry with only the energies
  const string fixed_2 = "Soil Two\tcal\tcomment\tNo\t\t\t\t\t\t\t\t50\t3000\tMeV\t-7.5\t-1.02\t-0.13";
  for( const string &text : { "Soil Bq-g\tcal\tcomment\tNo\t\t\t\t\t\t\t\t50\t3000\n" + fixed_2, "Det One\tcal\tcomment\tYes\t2.5\n" + row_2.substr( 4 ),
                              "Det One\tcal\t\"two\nlines\"\tYes\t2.5\t25\t0\n" + row_2.substr( 4 ), "Yes\tDet One\tcal\tcomment\tYes\t2.5\n" + row_2.substr( 4 ),
                              "\"HPGe\" 40%\tcal\tcomment\tYes\t2.5\n\"HPGe\" 50%\tcal\t\"b\"" + row_2.substr( row_2.find( "\tYes\t" ) ) } )
  {
    texts.push_back( text );
    for( const string delim : { ",", ";" } )
    {
      texts.push_back( text );
      SpecUtils::ireplace_all( texts.back(), "\t", delim.c_str() );
    }
  }//for( const string &text : ... )
  texts.push_back( "Soil Bq-g\ncal\ncomment\nNo\n\n\n\n\n\n\n\n\n\n\n50\n3000\n\n\n" + column_2 );

  for( const string &text : texts )
  {
    enter( m_text, "" );
    enter( m_text, text );
    BOOST_CHECK_MESSAGE( !drf(), text << ": accepted, for '" << m_name->text().toUTF8() << "', with a diameter of "
                                 << m_diameter->text().toUTF8() );
    BOOST_CHECK_EQUAL( message(), Wt::WString::tr("dsl-f-err-several").toUTF8() );
  }
}//PastedTwoDetectorsNoUnit


// The default diameter is not used for a row without the radius, unless the user enters it
BOOST_FIXTURE_TEST_CASE( PastedRowWithoutRadius, FormulaFixture )
{
  const string start = "Yes\tDetX\tcal\tcomment\t", coef_cells = "MeV\t-6.21\t-1.12\t-0.23";
  const vector<string> texts = {
    start + "Yes\t\t25\t0\t0.5\t19.6\t25.5\t50\t3000\t" + coef_cells, start + "Yes\t\t25\t0\t0.5\t19.6\t25.5\t40\t50\t3000\t" + coef_cells,
    "Yes,DetX,cal,comment,Yes,,25,0,0.5,19.6,25.5,50,3000,MeV,-6.21,-1.12,-0.23",
    "DetX\nPoint\n\nYes\n\n\n25\n0\n0.5\n19.6\n25.5\n40\n\n\n50\n3000\n\n\nMeV\n-6.21\n-1.12\n-0.23"
  };
  for( const string &text : texts )
  {
    enter( m_text, "" );
    enter( m_text, text );
    BOOST_CHECK_MESSAGE( !drf(), text << ": accepted, with a diameter of " << m_diameter->text().toUTF8() );
    BOOST_CHECK_MESSAGE( !message().empty() && !SpecUtils::contains( message(), "??" ), message() );

    // The rest of the row is used
    BOOST_CHECK_EQUAL( m_distance->text().toUTF8(), "25 cm" );
    BOOST_CHECK_EQUAL( m_setback->text().toUTF8(), "0.5 cm" );
  }

  enter( m_diameter, "5 cm" );
  shared_ptr<const DetectorPeakResponse> det = drf();
  BOOST_REQUIRE_MESSAGE( det, message() );
  BOOST_CHECK_CLOSE( det->detectorDiameter(), 5.0*PhysicalUnits::cm, 1.0E-3 );

  // The size is not used for a fixed geometry
  enter( m_text, start + "No\t\t0\t10\t0.5\t\t0.5\t50\t3000\t" + coef_cells );
  det = drf();
  BOOST_REQUIRE_MESSAGE( det, message() );
  BOOST_CHECK( det->isFixedGeometry() );
}//PastedRowWithoutRadius


BOOST_FIXTURE_TEST_CASE( CoefficientSeparators, FormulaFixture )
{
  set_mev( true );
  const vector<string> same = {
    "-6.21 -1.12 -0.23", "-6.21, -1.12, -0.23", "-6.21,-1.12,-0.23", "-6.21\t-1.12\t-0.23", "-6.21; -1.12;\n-0.23, 0",
    "MeV -6.21 -1.12 -0.23", "MeV, -6.21, -1.12, -0.23",
    // Commas as decimal points
    "-6,21; -1,12; -0,23", "-6,21\t-1,12\t-0,23", "-6,21 -1,12 -0,23", "-6,21\n-1,12\n-0,23", "-6,21, -1,12, -0,23",
    // The unit after the numbers
    "-6.21 -1.12 -0.23 MeV", "-6.21, -1.12, -0.23, MeV", "-6,21; -1,12; -0,23; MeV", "-6,21, -1,12, -0,23, MeV"
  };

  const double expected = exp_log_series( { -6.21, -1.12, -0.23 }, 0.6617 );
  for( const string &text : same )
  {
    BOOST_TEST_CONTEXT( text )
    {
      enter( m_text, text );
      const shared_ptr<const DetectorPeakResponse> det = drf();
      BOOST_CHECK_MESSAGE( det, message() );
      if( det )
        BOOST_CHECK_CLOSE( det->farFieldIntrinsicEfficiency( 661.7f ), expected, 0.01 );
    }
  }//for( const string &text : same )

  // Commas that are not decimal points
  enter( m_text, "-6,-1 0.5" );
  shared_ptr<const DetectorPeakResponse> det = drf();
  BOOST_REQUIRE_MESSAGE( det, message() );
  BOOST_CHECK_CLOSE( det->farFieldIntrinsicEfficiency( 661.7f ), exp_log_series( { -6, -1, 0.5 }, 0.6617 ), 0.01 );
  enter( m_text, "-6, -1, 1" );
  det = drf();
  BOOST_REQUIRE_MESSAGE( det, message() );
  BOOST_CHECK_CLOSE( det->farFieldIntrinsicEfficiency( 661.7f ), exp_log_series( { -6, -1, 1 }, 0.6617 ), 0.01 );
}//CoefficientSeparators


// If the user says they are entering coefficients, there can be one or two of them
BOOST_FIXTURE_TEST_CASE( FewCoefficients, FormulaFixture )
{
  // As a formula, this is not valid
  enter( m_text, "-6.21 -1.12" );
  BOOST_CHECK( !drf() );

  click( m_form, "dsl-f-coefs" );
  set_mev( true );
  const vector<pair<string,vector<double>>> inputs = {
    { "-6.21 -1.12", { -6.21, -1.12 } }, { "-6,21 -1,12", { -6.21, -1.12 } }, { "-6.21", { -6.21 } },
    { "-6.21 0 0", { -6.21 } }, { "0 1.5", { 0, 1.5 } }, { "0", { 0 } }, { "-6.21 -1.12 MeV", { -6.21, -1.12 } }
  };
  for( const pair<string,vector<double>> &input : inputs )
  {
    BOOST_TEST_CONTEXT( input.first )
    {
      enter( m_text, input.first );
      const shared_ptr<const DetectorPeakResponse> det = drf();
      BOOST_CHECK_MESSAGE( det, message() );
      if( det )
        BOOST_CHECK_CLOSE( det->farFieldIntrinsicEfficiency( 661.7f ), exp_log_series( input.second, 0.6617 ), 0.01 );
    }
  }//for( const pair<string,vector<double>> &input : inputs )

  // Not all of these numbers can be the coefficients
  for( const string text : { "-6.21 -1.12 MeV 0.05", "-6.21 abc", "-6.21 nan", "MeV" } )
  {
    enter( m_text, text );
    BOOST_CHECK_MESSAGE( !drf(), text );
    BOOST_CHECK_EQUAL( message(), Wt::WString::tr("dsl-f-err-coefs").toUTF8() );
  }
}//FewCoefficients


BOOST_FIXTURE_TEST_CASE( ValidEnergyFields, FormulaFixture )
{
  enter( m_text, "exp(-6.21 - 1.12*log(x/1000))" );
  BOOST_REQUIRE( drf() );

  enter( m_min_energy, "50" );
  for( const string text : { "3 MeV", "3,000", "nan", "inf", "1E300", "3000 4000", "-3000", "40", "50", "" } )
  {
    enter( m_max_energy, text );
    BOOST_CHECK_MESSAGE( !drf(), "'" << text << "' was accepted" );
    BOOST_CHECK_MESSAGE( !message().empty() && !SpecUtils::contains( message(), "??" ), message() );
  }

  for( const string text : { "3000", " 3.0E3 " } )
  {
    enter( m_max_energy, text );
    const shared_ptr<const DetectorPeakResponse> det = drf();
    BOOST_REQUIRE_MESSAGE( det, message() );
    BOOST_CHECK_CLOSE( det->lowerEnergy(), 50.0, 1.0E-3 );
    BOOST_CHECK_CLOSE( det->upperEnergy(), 3000.0, 1.0E-3 );
  }

  enter( m_min_energy, "" );
  shared_ptr<const DetectorPeakResponse> det = drf();
  BOOST_REQUIRE_MESSAGE( det, message() );
  BOOST_CHECK_CLOSE( det->upperEnergy(), 3000.0, 1.0E-3 );

  enter( m_max_energy, "" );
  det = drf();
  BOOST_REQUIRE_MESSAGE( det, message() );
  BOOST_CHECK_EQUAL( det->upperEnergy(), 0.0 );
}//ValidEnergyFields


// A size or distance without a unit is in cm: the detector is there while it is typed, and the unit is shown once the field is left
BOOST_FIXTURE_TEST_CASE( PlainNumberDistanceFields, FormulaFixture )
{
  enter( m_text, "exp(-6.21 - 1.12*log(x/1000))" );
  set_type( 1 );  //absolute efficiency at a distance
  enter( m_diameter, "7 cm" );
  enter( m_setback, "0.5 cm" );
  enter( m_distance, "30 cm" );
  const shared_ptr<const DetectorPeakResponse> expected = drf();
  BOOST_REQUIRE_MESSAGE( expected, message() );

  for( Wt::WLineEdit * const edit : { m_diameter, m_setback, m_distance } )
  {
    const string with_unit = edit->text().toUTF8(), number = with_unit.substr( 0, with_unit.find( ' ' ) );
    enter( edit, number );
    const shared_ptr<const DetectorPeakResponse> det = drf();
    BOOST_CHECK_MESSAGE( det, "'" << number << "' was refused: " << message() );
    if( det )
    {
      BOOST_CHECK_CLOSE( det->detectorDiameter(), expected->detectorDiameter(), 1.0E-3 );
      BOOST_CHECK_CLOSE( det->detectorSetback(), expected->detectorSetback(), 1.0E-3 );
      BOOST_CHECK_CLOSE( det->farFieldIntrinsicEfficiency( 661.7f ), expected->farFieldIntrinsicEfficiency( 661.7f ), 1.0E-3 );
    }

    for( const bool with_enter : { false, true } )
    {
      enter( edit, number );
      (with_enter ? edit->enterPressed() : edit->changed()).emit();
      BOOST_CHECK_EQUAL( edit->text().toUTF8(), with_unit );
    }
    enter( edit, with_unit );
  }//for( loop over the distance fields )

  // These are still not valid
  for( Wt::WLineEdit * const edit : { m_diameter, m_distance } )
  {
    const string valid = edit->text().toUTF8();
    for( const string text : { "", "0", "7 foo", "abc" } )
    {
      enter( edit, text );
      BOOST_CHECK_MESSAGE( !drf(), "'" << text << "' was accepted" );
    }
    enter( edit, valid );
  }

  // No setback is fine
  enter( m_setback, "" );
  m_setback->changed().emit();
  BOOST_CHECK_EQUAL( m_setback->text().toUTF8(), "" );
  BOOST_CHECK_MESSAGE( drf(), message() );

  // The energies are not distances
  enter( m_min_energy, "50" );
  enter( m_max_energy, "3000" );
  m_max_energy->changed().emit();
  BOOST_CHECK_EQUAL( m_max_energy->text().toUTF8(), "3000" );
}//PlainNumberDistanceFields


// The message for an invalid formula marks where the error is, using HTML
BOOST_FIXTURE_TEST_CASE( InvalidFormulaMessage, FormulaFixture )
{
  for( const string text : { "0.1 x", "0.1*<b>x", "exp(-6.21 & 3)" } )
  {
    enter( m_text, text );
    BOOST_CHECK( !drf() );
    BOOST_CHECK_MESSAGE( SpecUtils::contains( message(), "<span" ), message() );
    BOOST_CHECK_MESSAGE( !SpecUtils::contains( message(), "<b>" ), message() );
    BOOST_CHECK( m_check->textFormat() == Wt::TextFormat::XHTML );  //would be Plain, if the HTML was not valid
  }
}//InvalidFormulaMessage


// The name given for a batch analysis
BOOST_AUTO_TEST_CASE( DetectorByName )
{
  set_data_dir();

  // All detectors that come with InterSpec are found by their name
  vector<string> credits;
  vector<shared_ptr<DetectorPeakResponse>> dets;
  ifstream input( SpecUtils::append_path( InterSpec::staticDataDirectory(), "common_drfs.tsv" ).c_str(), ios::binary );
  DetectorPeakResponse::parseMultipleRelEffDrfCsv( input, credits, dets );
  BOOST_REQUIRE( dets.size() > 50 );

  const auto check_name = []( const string &name, const string &expected ) -> shared_ptr<DetectorPeakResponse> {
    shared_ptr<DetectorPeakResponse> det;
    BOOST_CHECK_NO_THROW( det = BatchActivity::init_drf_from_name( "", name ) );
    if( det )
      BOOST_CHECK_MESSAGE( det->name() == expected, "'" << name << "' gave '" << det->name() << "'" );
    return det;
  };

  for( const shared_ptr<DetectorPeakResponse> &expected : dets )
  {
    const shared_ptr<DetectorPeakResponse> det = check_name( expected->name(), expected->name() );
    if( det )
      BOOST_CHECK_EQUAL( det->farFieldIntrinsicEfficiency( 661.7f ), expected->farFieldIntrinsicEfficiency( 661.7f ) );
  }

  // The relative efficiency can be left out, and punctuation and capitals do not matter
  check_name( "ORTEC Detective EX-100", "ORTEC Detective EX-100 (50%)" );
  check_name( "ORTEC Micro Detective", "ORTEC Micro Detective (9%)" );
  check_name( "ortec detective ex100", "ORTEC Detective EX-100 (50%)" );
  check_name( "BNC Sam-935", "BNC Sam-935 (11%)" );
  check_name( "GR135", "GR135 (9%)" );
  check_name( "IdentiFINDER", "IdentiFINDER (3%)" );

  // A part of the name, if only one detector has it
  check_name( "Falcon5000", "Canberra Falcon5000_LANL_025cm (18%)" );
  check_name( "D3S", "Kromek D3S" );

  // If more than one detector could be meant, the user is told which
  const auto check_error = []( const string &name, const vector<string> &expected ) {
    string message;
    try
    {
      BatchActivity::init_drf_from_name( "", name );
    }catch( std::exception &e )
    {
      message = e.what();
    }
    BOOST_CHECK_MESSAGE( SpecUtils::contains( message, ("'" + name + "'").c_str() ), "'" << name << "' gave: " << message );
    for( const string &text : expected )
      BOOST_CHECK_MESSAGE( SpecUtils::contains( message, text.c_str() ), "'" << name << "' gave: " << message );
  };
  check_error( "NaI", { "2x4x16 NaI Log (932%)", "RadSeeker-NaI" } );
  check_error( "GR1", { "GR130 (11%)", "GR135 (9%)", "Kromek GR1" } );
  check_error( "HPGe", { "2.5x1.5 Planar HPGe", "HPGe 40%" } );
  check_error( "Not a detector", {} );
  check_error( "--", {} );
}//DetectorByName


// The help of the batch analyses says that the name can be of a built-in detector, which the generic GADRAS ones are too
BOOST_AUTO_TEST_CASE( BuiltInGadrasDetectorByName )
{
  set_data_dir();

  const string base = SpecUtils::append_path( InterSpec::staticDataDirectory(), "GenericGadrasDetectors" );
  size_t num_tested = 0;
  for( const string &path : SpecUtils::ls_directories_in_directory( base ) )
  {
    const string name = SpecUtils::filename( path );
    shared_ptr<DetectorPeakResponse> expected, det;
    BOOST_REQUIRE_NO_THROW( expected = DrfSelect::initAGadrasDetector( name, base ) );
    BOOST_REQUIRE( expected );
    string message;
    try
    {
      det = BatchActivity::init_drf_from_name( "", name );
    }catch( std::exception &e )
    {
      message = e.what();
    }
    BOOST_CHECK_MESSAGE( det, "'" << name << "' gave: " << message );
    if( det )
    {
      BOOST_CHECK_EQUAL( det->name(), name );
      BOOST_CHECK_EQUAL( det->farFieldIntrinsicEfficiency( 661.7f ), expected->farFieldIntrinsicEfficiency( 661.7f ) );
    }
    ++num_tested;
  }//for( loop over the generic GADRAS detectors )
  BOOST_CHECK( num_tested > 10 );
}//BuiltInGadrasDetectorByName


// Detectors that the user has kept in the data folder, but not in a table
BOOST_AUTO_TEST_CASE( KeptDetectorByName )
{
  set_data_dir();

  const string base = SpecUtils::temp_file_name( "InterSpec_user_data", SpecUtils::temp_dir() );
  const string drfs_dir = SpecUtils::append_path( base, "drfs" );
  std::filesystem::create_directories( drfs_dir );

  // A GADRAS folder, and a XML file, whose name is not the one of the detector
  const string source = SpecUtils::append_path( InterSpec::staticDataDirectory(), "GenericGadrasDetectors/HPGe 20%" );
  std::filesystem::copy( source, SpecUtils::append_path( drfs_dir, "Our Detector" ) );
  DetectorPeakResponse drf( "Lab HPGe", "A test" );
  drf.setIntrinsicEfficiencyFormula( "exp(-6.21 - 1.12*log(x))", 5.0f*static_cast<float>(PhysicalUnits::cm),
                                     static_cast<float>(PhysicalUnits::MeV), 0.0f, 0.0f, GeomType::FarFieldIntrinsic );
  {
    rapidxml::xml_document<char> doc;
    drf.toXml( &doc, &doc );
    ofstream output( SpecUtils::append_path( drfs_dir, "kept.xml" ).c_str(), ios::binary );
    rapidxml::print( static_cast<std::basic_ostream<char> &>( output ), doc, 0 );
  }

  InterSpec::setWritableDataDirectory( base );
  for( const string name : { "Our Detector", "Lab HPGe", "lab hpge" } )
  {
    shared_ptr<DetectorPeakResponse> det;
    BOOST_CHECK_NO_THROW( det = BatchActivity::init_drf_from_name( "", name ) );
    BOOST_CHECK_MESSAGE( det && SpecUtils::iequals_ascii( det->name(), name ), "'" << name << "' was not found" );
  }
  InterSpec::setWritableDataDirectory( "" );
  BOOST_CHECK_THROW( BatchActivity::init_drf_from_name( "", "Lab HPGe" ), std::exception );

  std::filesystem::remove_all( base );
}//KeptDetectorByName


// A detector of the user goes before one that comes with InterSpec and has the same name, whatever kinds of files they are in
BOOST_AUTO_TEST_CASE( KeptDetectorWithNameOfBuiltIn )
{
  set_data_dir();

  const string base = SpecUtils::temp_file_name( "InterSpec_user_data", SpecUtils::temp_dir() );
  const string drfs_dir = SpecUtils::append_path( base, "drfs" );
  std::filesystem::create_directories( drfs_dir );

  // The first is in the built-in table, and the second one of the generic GADRAS detectors
  const vector<string> names = { "GR135 (9%)", "HPGe 40%" };
  for( size_t i = 0; i < names.size(); ++i )
  {
    DetectorPeakResponse drf( names[i], "Of the user" );
    drf.setIntrinsicEfficiencyFormula( "0.123", 5.0f*static_cast<float>(PhysicalUnits::cm), static_cast<float>(PhysicalUnits::MeV),
                                       0.0f, 0.0f, GeomType::FarFieldIntrinsic );
    rapidxml::xml_document<char> doc;
    drf.toXml( &doc, &doc );
    ofstream output( SpecUtils::append_path( drfs_dir, "kept_" + std::to_string(i) + ".xml" ).c_str(), ios::binary );
    rapidxml::print( static_cast<std::basic_ostream<char> &>( output ), doc, 0 );
  }

  for( const bool have_user_dir : { true, false } )
  {
    InterSpec::setWritableDataDirectory( have_user_dir ? base : string() );
    for( const string &name : names )
    {
      shared_ptr<DetectorPeakResponse> det;
      BOOST_CHECK_NO_THROW( det = BatchActivity::init_drf_from_name( "", name ) );
      BOOST_REQUIRE( det );
      BOOST_CHECK_EQUAL( det->name(), name );
      BOOST_CHECK_MESSAGE( (det->description() == "Of the user") == have_user_dir, "With" << (have_user_dir ? "" : "out")
                           << " a detector of the user, '" << name << "' gave the one with the description '" << det->description() << "'" );
    }
  }//for( const bool have_user_dir : { true, false } )

  // If the user's detector can not be used, the error gives the reason
  InterSpec::setWritableDataDirectory( base );
  {
    ofstream output( SpecUtils::append_path( drfs_dir, "site.tsv" ).c_str(), ios::binary );
    output << "#Name\tRelative Eff\nSite det\t40%\tHPGe\t-9.2\t-0.66\t-0.1\t0\t0\t0\t0\t0\t0\t0\t0\t100\t-3.81\t0\n";
  }
  BOOST_CHECK_EXCEPTION( BatchActivity::init_drf_from_name( "", "Site det (40%)" ), std::exception, []( const std::exception &e ){
    return SpecUtils::contains( e.what(), "the radius is not larger than zero" );
  } );
  InterSpec::setWritableDataDirectory( "" );

  std::filesystem::remove_all( base );
}//KeptDetectorWithNameOfBuiltIn


// When a file with more than one detector is opened, what is shown, and used, is for the detector the menu shows
BOOST_FIXTURE_TEST_CASE( ChooseDrfDialogUsesDetectorOfMenu, SessionFixture )
{
  const auto check_dialog = [this]( const int expected_index ) {
    vector<shared_ptr<DetectorPeakResponse>> drfs;
    for( const string name : { "Det A", "Det B", "Detective-X C", "Det D" } )
    {
      drfs.push_back( make_shared<DetectorPeakResponse>( name, "About " + name ) );
      drfs.back()->setIntrinsicEfficiencyFormula( "exp(-6.21 - 1.12*log(x))", 5.0f*static_cast<float>(PhysicalUnits::cm),
                                         static_cast<float>(PhysicalUnits::MeV), 0.0f, 0.0f, GeomType::FarFieldIntrinsic );
    }

    // The dialog is the newest one
    DrfSelect::createChooseDrfDialog( drfs, "Some detectors", "" );
    SimpleDialog *dialog = nullptr;
    for( Wt::WWidget * const widget : m_app->domRoot()->children() )
    {
      SimpleDialog * const candidate = dynamic_cast<SimpleDialog *>( widget );
      dialog = (candidate && candidate->hasStyleClass( "DrfFileSelectDialog" )) ? candidate : dialog;
    }
    BOOST_REQUIRE( dialog );

    Wt::WComboBox * const menu = widget_with_class<Wt::WComboBox>( dialog, "DrfFileSelectCombo" );
    Wt::WText * const description = widget_with_class<Wt::WText>( dialog, "DrfFileSelectDrfDesc" );
    BOOST_CHECK_EQUAL( menu->currentIndex(), expected_index );
    const string shown = menu->currentText().toUTF8();
    BOOST_CHECK_MESSAGE( SpecUtils::contains( description->text().toUTF8(), ("About " + shown).c_str() ),
                         "The menu shows '" << shown << "', but the description is '" << description->text().toUTF8() << "'" );

    shared_ptr<DetectorPeakResponse> used;
    Wt::Signals::connection connection = m_interspec->detectorChanged().connect( [&used]( shared_ptr<DetectorPeakResponse> det ){
      used = det;
    } );
    for( Wt::WPushButton * const button : widgets_of_type<Wt::WPushButton>( dialog ) )
    {
      if( button->text().key() == "Accept" )
      {
        button->clicked().emit( Wt::WMouseEvent() );
        break;
      }
    }
    connection.disconnect();
    BOOST_REQUIRE( used );
    BOOST_CHECK_MESSAGE( used->name() == shown, "The menu shows '" << shown << "', but '" << used->name() << "' is used" );
  };//check_dialog

  // Without a spectrum there is nothing to guess the detector from
  check_dialog( 0 );

  const string path = SpecUtils::append_path( InterSpec::staticDataDirectory(),
                                    "reference_spectra/Common_Field_Nuclides/Detective X/Br82_Unshielded.txt" );
  const shared_ptr<SpecMeas> meas = make_shared<SpecMeas>();
  BOOST_REQUIRE( meas->load_file( path, SpecUtils::ParserType::Auto, path ) );
  meas->set_detector_type( SpecUtils::DetectorType::Unknown );
  meas->set_instrument_model( "Detective-X" );
  m_interspec->setSpectrum( meas, {}, SpecUtils::SpectrumType::Foreground, {} );
  check_dialog( 2 );
}//ChooseDrfDialogUsesDetectorOfMenu


// macOS puts files whose names start with "._" on disks of other computers
BOOST_AUTO_TEST_CASE( GadrasFolderWithOtherFiles )
{
  set_data_dir();

  const string source = SpecUtils::append_path( InterSpec::staticDataDirectory(), "GenericGadrasDetectors/HPGe 20%" );
  const string base = SpecUtils::temp_file_name( "InterSpec_gadras", SpecUtils::temp_dir() );
  const string dir = SpecUtils::append_path( base, "MyDet" );
  std::filesystem::create_directories( dir );

  const auto write_file = [&dir]( const string &name, const string &contents ){
    ofstream output( SpecUtils::append_path( dir, name ).c_str(), ios::binary );
    output << contents;
  };

  for( const string name : { "Detector.dat", "Efficiency.csv" } )
  {
    vector<char> data;
    BOOST_REQUIRE_NO_THROW( SpecUtils::load_file_data( SpecUtils::append_path( source, name ).c_str(), data ) );
    data.pop_back();  //the terminating null

    // The order files are listed in is not specified
    for( const string prefix : { "._", ".", "0_", "Old_", "a", "z" } )
      write_file( prefix + name, string( "\x00\x05\x16\x07\x00\x02\x00\x00Mac OS X", 16 ) );

    // GADRAS has some of the names in upper case
    string upper = name;
    SpecUtils::to_upper_ascii( upper );
    write_file( upper, string( begin(data), end(data) ) );
  }//for( both files of a detector )

  DetectorPeakResponse expected;
  BOOST_REQUIRE_NO_THROW( expected.fromGadrasDirectory( source, false ) );

  shared_ptr<DetectorPeakResponse> from_dir, from_name;
  BOOST_CHECK_NO_THROW( from_dir = DrfSelect::initAGadrasDetectorFromDirectory( dir ) );
  BOOST_CHECK_NO_THROW( from_name = DrfSelect::initAGadrasDetector( "MyDet", base ) );
  for( const shared_ptr<DetectorPeakResponse> &det : { from_dir, from_name } )
  {
    BOOST_CHECK( det );
    if( !det )
      continue;
    BOOST_CHECK_EQUAL( det->name(), "MyDet" );
    BOOST_CHECK_EQUAL( det->farFieldIntrinsicEfficiency( 661.7f ), expected.farFieldIntrinsicEfficiency( 661.7f ) );
  }

  std::filesystem::remove_all( base );
}//GadrasFolderWithOtherFiles
