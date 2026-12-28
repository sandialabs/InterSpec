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

/** Tests of the options of the batch analysis window, in a real session. */

// Must be defined before Windows.h (or any header that includes it) is included.
#ifdef _WIN32
  #define WIN32_LEAN_AND_MEAN
  #include <winsock2.h>
  #include <windows.h>
#endif

#include "InterSpec_config.h"

#include <memory>
#include <string>
#include <vector>
#include <fstream>
#include <sstream>
#include <utility>
#include <algorithm>
#include <functional>

#include <Wt/WText.h>
#include <Wt/WCheckBox.h>
#include <Wt/WLineEdit.h>
#include <Wt/Http/Request.h>
#include <Wt/WApplication.h>
#include <Wt/WContainerWidget.h>
#include <Wt/Test/WTestEnvironment.h>

#define BOOST_TEST_MODULE BatchGuiAnaWidget_suite
#include <boost/test/included/unit_test.hpp>

#include "SpecUtils/Filesystem.h"
#include "SpecUtils/StringAlgo.h"

#include "InterSpec/GroupBox.h"
#include "InterSpec/SpecMeas.h"
#include "InterSpec/BatchPeak.h"
#include "InterSpec/InterSpec.h"
#include "InterSpec/MaterialDB.h"
#include "InterSpec/InterSpecApp.h"
#include "InterSpec/SimpleDialog.h"
#include "InterSpec/BatchGuiAnaWidget.h"
#include "InterSpec/DetectorPeakResponse.h"
#include "InterSpec/FileDragUploadResource.h"

using namespace std;

namespace
{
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
  BOOST_REQUIRE_MESSAGE( SpecUtils::is_file( SpecUtils::append_path(datadir, "sandia.decay.xml") ),
                         "sandia.decay.xml not in '" << datadir << "'" );
  BOOST_REQUIRE_NO_THROW( InterSpec::setStaticDataDirectory( datadir ) );
  BOOST_REQUIRE_NO_THROW( MaterialDB::initialize() );
}//void set_data_dir()


/** Lets a test use the check boxes of the peak fit options. */
struct PeakFitAccess : public BatchGuiPeakFitWidget
{
  static Wt::WCheckBox *fit_all( BatchGuiPeakFitWidget &w ){ return w.*(&PeakFitAccess::m_fit_all_peaks); }
  static Wt::WCheckBox *use_current_background( BatchGuiPeakFitWidget &w ){ return w.*(&PeakFitAccess::m_use_current_background); }
  static bool background_choices_shown( BatchGuiPeakFitWidget &w ){ return !(w.*(&PeakFitAccess::m_background_input))->isHidden(); }
};//struct PeakFitAccess


void set_checked( Wt::WCheckBox * const cb, const bool checked )
{
  cb->setChecked( checked );
  (checked ? cb->checked() : cb->unChecked()).emit();
}


/** A session with a spectrum, that is displayed as foreground and as background. */
class BatchFixture
{
public:
  unique_ptr<Wt::Test::WTestEnvironment> m_env;
  unique_ptr<Wt::WApplication::UpdateLock> m_lock;
  BatchGuiPeakFitWidget *m_widget = nullptr;

  BatchFixture()
  {
    set_data_dir();
    m_env = make_unique<Wt::Test::WTestEnvironment>( "", "", Wt::EntryPointType::Application );
    m_env->setAppRoot( SpecUtils::lexically_normalize_path( SpecUtils::append_path( InterSpec::staticDataDirectory(), ".." ) ) );
    InterSpecApp * const app = new InterSpecApp( *m_env );  //owned by `m_env`
    m_lock = make_unique<Wt::WApplication::UpdateLock>( app );
    InterSpec * const viewer = app->viewer();
    BOOST_REQUIRE( viewer );

    const string path = SpecUtils::append_path( InterSpec::staticDataDirectory(),
                                "reference_spectra/Common_Field_Nuclides/Detective X/Br82_Unshielded.txt" );
    for( const SpecUtils::SpectrumType type : { SpecUtils::SpectrumType::Foreground, SpecUtils::SpectrumType::Background } )
    {
      auto meas = make_shared<SpecMeas>();
      BOOST_REQUIRE_MESSAGE( meas->load_file( path, SpecUtils::ParserType::Auto, path ), "Could not load '" << path << "'" );
      viewer->setSpectrum( meas, { *begin(meas->sample_numbers()) }, type, {} );
      BOOST_REQUIRE( viewer->displayedHistogram( type ) );
    }
    m_widget = app->root()->addNew<BatchGuiPeakFitWidget>();
  }

  ~BatchFixture()
  {
    m_lock.reset();
    m_env.reset();
  }
};//class BatchFixture
}//namespace


/** The background must not be subtracted, nor asked for, while its options are hidden. */
BOOST_AUTO_TEST_CASE( FitAllPeaksBackground )
{
  BatchFixture fixture;
  BatchGuiPeakFitWidget &widget = *fixture.m_widget;

  const auto subtracts_background = [&widget]() -> bool {
    const BatchPeak::BatchPeakFitOptions options = widget.getPeakFitOptions();
    return options.cached_background_subtract_spec || !options.background_subtract_file.empty();
  };

  // The displayed background is used by default
  BOOST_CHECK( PeakFitAccess::background_choices_shown( widget ) );
  BOOST_CHECK( subtracts_background() );

  set_checked( PeakFitAccess::fit_all( widget ), true );
  BOOST_CHECK_MESSAGE( PeakFitAccess::background_choices_shown( widget ) || !subtracts_background(),
                       "The background is subtracted, but the choices for it are hidden" );
  BOOST_CHECK( widget.canDoAnalysis().first );

  // Without the displayed background, a file has to be given, so there must be a place to do that
  set_checked( PeakFitAccess::fit_all( widget ), false );
  set_checked( PeakFitAccess::use_current_background( widget ), false );
  set_checked( PeakFitAccess::fit_all( widget ), true );
  const pair<bool,Wt::WString> status = widget.canDoAnalysis();
  BOOST_CHECK_MESSAGE( PeakFitAccess::background_choices_shown( widget ) || status.first,
                       "Can not do the analysis ('" << status.second.toUTF8() << "'), but the choices for the background are hidden" );
}//BOOST_AUTO_TEST_CASE( FitAllPeaksBackground )


namespace
{
/** Lets a test give a detector file to the analyses that take one. */
struct ActShieldAccess : public BatchGuiActShieldAnaWidget
{
  static Wt::WCheckBox *use_own( BatchGuiActShieldAnaWidget &w ){ return w.*(&ActShieldAccess::m_use_detector_override); }
  static FileDragUploadResource *upload( BatchGuiActShieldAnaWidget &w ){ return w.*(&ActShieldAccess::m_detector_file_resource); }
  static Wt::WLineEdit *distance( BatchGuiActShieldAnaWidget &w ){ return w.*(&ActShieldAccess::m_distance_edit); }
};//struct ActShieldAccess

#if( USE_REL_ACT_TOOL )
struct IsotopicsAccess : public BatchGuiIsotopicsByNuclidesWidget
{
  static Wt::WCheckBox *use_own( BatchGuiIsotopicsByNuclidesWidget &w ){ return w.*(&IsotopicsAccess::m_use_detector_override); }
  static FileDragUploadResource *upload( BatchGuiIsotopicsByNuclidesWidget &w ){ return w.*(&IsotopicsAccess::m_detector_file_resource); }
  static Wt::WCheckBox *use_own_config( BatchGuiIsotopicsByNuclidesWidget &w ){ return w.*(&IsotopicsAccess::m_use_rel_eff_config_override); }
  static FileDragUploadResource *upload_config( BatchGuiIsotopicsByNuclidesWidget &w ){ return w.*(&IsotopicsAccess::m_rel_eff_config_file_resource); }
};//struct IsotopicsAccess
#endif


/** All text of a widget, including its tool-tips. */
string text_of( Wt::WWidget * const widget )
{
  const Wt::WText * const text = dynamic_cast<Wt::WText *>( widget );
  string answer = (text ? text->text().toUTF8() : string()) + "\n" + widget->toolTip().toUTF8() + "\n";
  for( Wt::WWidget * const child : widget->children() )
    answer += text_of( child );
  return answer;
}//text_of(...)


/** Drops a file on the place for the detector, and gives what the user then sees: in the tool, in new dialogs, and as messages. */
string drop_detector( Wt::WContainerWidget * const tool, FileDragUploadResource * const upload,
                      const string &name, const string &contents )
{
  Wt::WApplication * const app = Wt::WApplication::instance();
  BOOST_REQUIRE( app && InterSpec::instance() );

  const vector<Wt::WWidget *> before = app->domRoot()->children();
  string messages;
  Wt::Signals::connection conn = InterSpec::instance()->messageLogged().connect( [&messages]( const Wt::WString &msg, int ){
    messages += msg.toUTF8() + "\n";
  } );

  const string spool_name = SpecUtils::temp_file_name( "batch_gui_drf", SpecUtils::temp_dir() );
  ofstream( spool_name.c_str(), ios::out | ios::binary ) << contents;
  Wt::Http::UploadedFileMap files;
  files.insert( { "file", Wt::Http::UploadedFile( spool_name, name, "" ) } );
  std::stringstream strm;
  upload->write( strm, Wt::Http::ParameterMap(), files );
  conn.disconnect();

  for( Wt::WWidget * const widget : app->domRoot()->children() )
  {
    const bool is_new = (std::find( begin(before), end(before), widget ) == end(before));
    messages += (is_new && dynamic_cast<SimpleDialog *>( widget )) ? text_of( widget ) : string();
  }
  return messages + text_of( tool );
}//drop_detector(...)
}//namespace


/** If a part of a detector file can not be used, the user is told, the same as when it is dropped on the main window. */
BOOST_AUTO_TEST_CASE( DetectorFileSaysWhatIsLeftOut )
{
  BatchFixture fixture;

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
    "Detector setback = 2.5 cm.\r\n"
    "Valid energy range: 50 keV to 3000 keV.\r\n";
  string no_fwhm = csv, no_setback = csv;
  SpecUtils::ireplace_all( no_fwhm, "Values,1.5,", "Values,#N/A," );
  SpecUtils::ireplace_all( no_setback, "2.5 cm", "2.5 parsec" );

  const auto check = [&]( const string &tool_name, Wt::WContainerWidget * const tool, FileDragUploadResource * const upload,
                          const std::function<shared_ptr<const DetectorPeakResponse>()> &detector ){
    BOOST_TEST_CONTEXT( tool_name )
    {
      BOOST_REQUIRE( upload );
      string text = drop_detector( tool, upload, "good_drf.csv", csv );
      BOOST_CHECK_MESSAGE( SpecUtils::contains( text, "good_drf.csv" ), text );
      BOOST_CHECK_MESSAGE( !SpecUtils::icontains( text, "not used" ), text );
      BOOST_REQUIRE( detector() );
      BOOST_CHECK( detector()->hasResolutionInfo() );
      BOOST_CHECK_CLOSE( detector()->detectorSetback(), 25.0, 1.0E-4 );

      text = drop_detector( tool, upload, "bad_values.csv", no_fwhm );
      BOOST_CHECK_MESSAGE( SpecUtils::contains( text, "bad_values.csv" ), text );
      BOOST_REQUIRE( detector() );
      BOOST_CHECK( !detector()->hasResolutionInfo() );
      BOOST_CHECK_MESSAGE( SpecUtils::icontains( text, "FWHM was not used" ), "The user is not told that the FWHM is not used" );

      text = drop_detector( tool, upload, "bad_cm.csv", no_setback );
      BOOST_CHECK_MESSAGE( SpecUtils::contains( text, "bad_cm.csv" ), text );
      BOOST_REQUIRE( detector() );
      BOOST_CHECK_EQUAL( detector()->detectorSetback(), 0.0 );
      BOOST_CHECK_MESSAGE( SpecUtils::icontains( text, "setback was not used" ), "The user is not told that the setback is not used" );
    }//BOOST_TEST_CONTEXT
  };//check

  Wt::WContainerWidget * const root = Wt::WApplication::instance()->root();

  BatchGuiActShieldAnaWidget * const act = root->addNew<BatchGuiActShieldAnaWidget>();
  set_checked( ActShieldAccess::use_own( *act ), true );
  check( "Activity/shielding", act, ActShieldAccess::upload( *act ), [act](){ return act->detector(); } );

#if( USE_REL_ACT_TOOL )
  BatchGuiIsotopicsByNuclidesWidget * const iso = root->addNew<BatchGuiIsotopicsByNuclidesWidget>();
  set_checked( IsotopicsAccess::use_own( *iso ), true );
  check( "Isotopics", iso, IsotopicsAccess::upload( *iso ), [iso](){ return iso->detector(); } );
#endif
}//BOOST_AUTO_TEST_CASE( DetectorFileSaysWhatIsLeftOut )


/** If a detector file can not be used at all, the analysis would be done with the detector of the spectrum, so the user must be told. */
BOOST_AUTO_TEST_CASE( UnusableDetectorFile )
{
  BatchFixture fixture;

  const string values = "\t-9.2\t-0.66\t-0.1\t0\t0\t0\t0\t0\t0\t0\t0\t100\t3.81\t5.6E-05\n";
  const string table = "#Name\tRelative Eff\nOne\t10%\tNaI" + values + "Two\t20%\tHPGe" + values;
  string bad_radius = "#Name\tRelative Eff\nOne\t10%\tNaI" + values;
  SpecUtils::ireplace_all( bad_radius, "\t3.81\t", "\t-3.81\t" );

  // The name and contents of files, and what the message has to mention
  const vector<vector<string>> files = {
    { "two_detectors.tsv", table, "Two (20%)" },
    { "bad_radius.tsv", bad_radius, "the radius is not larger than zero" },
    { "text.txt", "Not a detector\n", "text.txt" }
  };

  const auto check = [&files]( const string &tool_name, Wt::WContainerWidget * const tool, FileDragUploadResource * const upload ){
    BOOST_REQUIRE( upload );
    for( const vector<string> &file : files )
    {
      const string text = drop_detector( tool, upload, file[0], file[1] );
      BOOST_CHECK_MESSAGE( SpecUtils::contains( text, file[2].c_str() ), tool_name << ": the user is not told that '" << file[0] << "' is not used" );
    }
  };//check

  Wt::WContainerWidget * const root = Wt::WApplication::instance()->root();

  BatchGuiActShieldAnaWidget * const act = root->addNew<BatchGuiActShieldAnaWidget>();
  set_checked( ActShieldAccess::use_own( *act ), true );
  check( "Activity/shielding", act, ActShieldAccess::upload( *act ) );

#if( USE_REL_ACT_TOOL )
  BatchGuiIsotopicsByNuclidesWidget * const iso = root->addNew<BatchGuiIsotopicsByNuclidesWidget>();
  set_checked( IsotopicsAccess::use_own( *iso ), true );
  check( "Isotopics", iso, IsotopicsAccess::upload( *iso ) );

  // The same for the configuration of the analysis
  set_checked( IsotopicsAccess::use_own_config( *iso ), true );
  const string text = drop_detector( iso, IsotopicsAccess::upload_config( *iso ), "config.xml", "<Other><b>1</b></Other>" );
  BOOST_CHECK_MESSAGE( SpecUtils::contains( text, "config.xml" ) && SpecUtils::contains( text, "<RelActCalcAuto>" ),
                       "The user is not told that the configuration is not used: " << text );
#endif
}//BOOST_AUTO_TEST_CASE( UnusableDetectorFile )


/** The distance for all files is in cm if it is entered without a unit, which is then shown. */
BOOST_AUTO_TEST_CASE( OverrideDistanceWithoutUnit )
{
  BatchFixture fixture;
  BatchGuiActShieldAnaWidget * const act = Wt::WApplication::instance()->root()->addNew<BatchGuiActShieldAnaWidget>();
  Wt::WLineEdit * const edit = ActShieldAccess::distance( *act );
  for( const pair<string,string> &c : vector<pair<string,string>>{ {"25", "25 cm"}, {"0.5 m", "0.5 m"}, {"0", "0 cm"}, {"", ""}, {"abc", ""} } )
  {
    edit->setText( c.first );
    BOOST_CHECK_EQUAL( (edit->validate() == Wt::ValidationState::Valid), (c.first != "abc") );
    edit->changed().emit();
    BOOST_CHECK_EQUAL( edit->text().toUTF8(), c.second );
    edit->enterPressed().emit();
    BOOST_CHECK_EQUAL( edit->text().toUTF8(), c.second );
  }
}//BOOST_AUTO_TEST_CASE( OverrideDistanceWithoutUnit )
