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

// Tests the External RID tool, with a script standing in for the FullSpectrum executable.

#include "InterSpec_config.h"

#include <chrono>
#include <memory>
#include <string>
#include <thread>
#include <vector>
#include <fstream>
#include <filesystem>

#include <Wt/WMenu.h>
#include <Wt/WText.h>
#include <Wt/Utils.h>
#include <Wt/WLineEdit.h>
#include <Wt/WComboBox.h>
#include <Wt/WPushButton.h>
#include <Wt/WApplication.h>
#include <Wt/WStackedWidget.h>
#include <Wt/WAbstractItemView.h>
#include <Wt/WAbstractItemModel.h>
#include <Wt/Test/WTestEnvironment.h>

#ifdef _WIN32
#include "winsock2.h"
#include "Windows.h"
#else
#include <signal.h>
#include <sys/stat.h>
#endif

#define BOOST_TEST_MODULE RemoteRid_suite
#include <boost/test/included/unit_test.hpp>

#include "SpecUtils/SpecFile.h"
#include "SpecUtils/Filesystem.h"
#include "SpecUtils/StringAlgo.h"

#include "InterSpec/SpecMeas.h"
#include "InterSpec/AuxWindow.h"
#include "InterSpec/InterSpec.h"
#include "InterSpec/RemoteRid.h"
#include "InterSpec/InterSpecApp.h"
#include "InterSpec/SimpleDialog.h"
#include "InterSpec/WarningWidget.h"
#include "InterSpec/UserPreferences.h"
#include "InterSpec/DecayDataBaseServer.h"

using namespace std;

namespace
{
  void set_data_dir()
  {
    static bool s_have_set = false;
    if( s_have_set )
      return;
    s_have_set = true;

    string datadir;
    for( int i = 1; i < boost::unit_test::framework::master_test_suite().argc; ++i )
    {
      const string arg = boost::unit_test::framework::master_test_suite().argv[i];
      if( SpecUtils::istarts_with( arg, "--datadir=" ) )
        datadir = arg.substr( 10 );
    }
    SpecUtils::ireplace_all( datadir, "%20", " " );

    const string decay_file = SpecUtils::append_path( datadir, "sandia.decay.xml" );
    BOOST_REQUIRE_MESSAGE( SpecUtils::is_file( decay_file ), "No '" << decay_file << "'; pass --datadir=" );
    DecayDataBaseServer::setDecayXmlFile( decay_file );
    InterSpec::setStaticDataDirectory( datadir );
  }//void set_data_dir()


  template<class T>
  void find_all( Wt::WWidget *parent, const string &style_class, vector<T *> &found )
  {
    for( Wt::WWidget * const child : parent->children() )
    {
      T * const widget = dynamic_cast<T *>( child );
      if( widget && (style_class.empty() || child->hasStyleClass(style_class)) )
        found.push_back( widget );
      find_all( child, style_class, found );
    }
  }//find_all(...)


  /** A headless InterSpec session, with a spectrum displayed. */
  class RidFixture
  {
  public:
    std::unique_ptr<Wt::Test::WTestEnvironment> m_env;
    InterSpecApp *m_app = nullptr;
    InterSpec *m_interspec = nullptr;
    string m_dir;

    RidFixture()
    {
      set_data_dir();

      const string app_root = SpecUtils::append_path( InterSpec::staticDataDirectory(), ".." );
      m_env.reset( new Wt::Test::WTestEnvironment( "", "", Wt::EntryPointType::Application ) );
      m_env->setAppRoot( SpecUtils::lexically_normalize_path( app_root ) );
      m_app = new InterSpecApp( *m_env );
      m_interspec = m_app->viewer();
      BOOST_REQUIRE( m_interspec );
      m_interspec->useMessageResourceBundle( "RemoteRid" );
      m_interspec->warningWidget()->createContent();

      set_pref( "AlwaysCallExternalRid", 0 );
      set_pref( "ExternalRidUrl", string() );
      set_pref( "ExternalRidExe", string() );

      auto m = make_shared<SpecUtils::Measurement>();
      m->set_gamma_counts( make_shared<vector<float>>( 1024, 10.0f ), 60.0f, 61.0f );
      m->set_sample_number( 1 );
      auto meas = make_shared<SpecMeas>();
      meas->add_measurement( m, true );
      m_interspec->setSpectrum( meas, {1}, SpecUtils::SpectrumType::Foreground, {} );
      BOOST_REQUIRE( m_interspec->displayedHistogram( SpecUtils::SpectrumType::Foreground ) );

      m_dir = SpecUtils::temp_file_name( "remote_rid_test", SpecUtils::temp_dir() );
      BOOST_REQUIRE( SpecUtils::create_directory( m_dir ) == 1 );
    }//RidFixture()

    ~RidFixture()
    {
      m_env.reset();  //also owns `m_app`
      std::error_code ec;
      std::filesystem::remove_all( m_dir, ec );
    }//~RidFixture()


    template<class T>
    void set_pref( const char * const name, const T &value )
    {
      UserPreferences::setPreferenceValue( name, value, m_interspec );
    }

    string pref( const char * const name )
    {
      return UserPreferences::preferenceValue<string>( name, m_interspec );
    }


    /** Waits up to 30 seconds for something that another thread, or what it posts to the session, does. */
    template<class Predicate>
    bool wait_for( Predicate pred )
    {
      for( int i = 0; (i < 600) && !pred(); ++i )
      {
        m_env->endRequest();
        std::this_thread::sleep_for( std::chrono::milliseconds(50) );
        m_env->startRequest();
      }
      return pred();
    }//bool wait_for( Predicate pred )


    /** The messages that have been shown to the user as notifications, without their buttons. */
    vector<string> messages()
    {
      vector<Wt::WAbstractItemView *> views;
      find_all( m_interspec->warningWidget(), "", views );
      BOOST_REQUIRE_EQUAL( views.size(), 1 );
      const shared_ptr<Wt::WAbstractItemModel> model = views[0]->model();
      vector<string> answer;
      for( int row = 0; row < model->rowCount(); ++row )
        answer.push_back( Wt::asString( model->data( row, 2 ) ).toUTF8() );
      return answer;
    }//vector<string> messages()


    vector<SimpleDialog *> dialogs()
    {
      vector<SimpleDialog *> answer;
      for( Wt::WWidget * const widget : m_app->domRoot()->children() )
      {
        if( SimpleDialog * const dialog = dynamic_cast<SimpleDialog *>( widget ) )
          answer.push_back( dialog );
      }
      return answer;
    }//vector<SimpleDialog *> dialogs()


#ifndef _WIN32
    /** Makes an executable script, in the folder `dir` of the test's temporary directory. */
    string make_executable( const string &body, const string &dir = "bin" )
    {
      const string path = SpecUtils::append_path( SpecUtils::append_path( m_dir, dir ), "full-spec" );
      SpecUtils::create_directory( SpecUtils::parent_path( path ) );
      {
        ofstream script( path.c_str() );
        script << "#!/bin/sh\necho $$ > '" << m_dir << "/pid'\n" << body << "\n";
        BOOST_REQUIRE( script.good() );
      }
      BOOST_REQUIRE( chmod( path.c_str(), S_IRWXU ) == 0 );
      return path;
    }//string make_executable(...)


    /** Runs the analysis as when a spectrum is loaded, and returns the notification that is shown, or "dialog" if
     the results are shown in one. */
    string automatic_analysis( const string &script_body, const bool show_dialog )
    {
      set_pref( "ExternalRidExe", make_executable( script_body ) );
      set_pref( "AlwaysCallExternalRid", show_dialog ? 4 : 2 );
      const size_t num_messages = messages().size(), num_dialogs = dialogs().size();

      RemoteRid::startAutomatedOnLoadAnalysis( m_interspec );
      const bool finished = wait_for( [&](){
        return (messages().size() > num_messages) || (dialogs().size() > num_dialogs);
      } );

      if( !finished )
      {
        // The script is stuck; stop it, or the server thread waiting for it would never end
        int pid = 0;
        if( (ifstream( m_dir + "/pid" ) >> pid) && (pid > 1) )
          kill( pid, SIGKILL );
        wait_for( [&](){ return messages().size() > num_messages; } );
        return "The analysis did not finish";
      }//if( !finished )

      if( dialogs().size() > num_dialogs )
        return "dialog";
      return messages().back();
    }//string automatic_analysis(...)
#endif
  };//class RidFixture


  /** The part of the External RID tool for a URL (index 0), or for an executable (index 1). */
  struct ToolPage
  {
    RemoteRid *m_tool = nullptr;
    Wt::WContainerWidget *m_page = nullptr;
    Wt::WLineEdit *m_url = nullptr;
    int m_index = 0;

    ToolPage( InterSpec *interspec, const size_t index )
    : m_index( static_cast<int>(index) )
    {
      m_tool = RemoteRid::createDialog( interspec ).second;
      vector<Wt::WContainerWidget *> pages;
      find_all( m_tool, "ExternalRidWidget", pages );
      BOOST_REQUIRE_GT( pages.size(), index );
      m_page = pages[index];

      vector<Wt::WLineEdit *> edits;
      find_all( m_page, "", edits );
      BOOST_REQUIRE( !edits.empty() );
      m_url = edits[0];
    }//ToolPage constructor

    /** Shows this part of the tool, as its menu does. */
    void select()
    {
      vector<Wt::WMenu *> menus;
      find_all( m_tool, "SideMenu", menus );
      BOOST_REQUIRE_EQUAL( menus.size(), 1 );
      menus[0]->select( m_index );
    }

    string url() const{ return m_url->text().toUTF8(); }

    void enter_url( const string &url )
    {
      m_url->setText( Wt::WString::fromUTF8(url) );
      m_url->changed().emit();
    }

    void submit()
    {
      vector<Wt::WPushButton *> buttons;
      find_all( m_page, "", buttons );
      for( Wt::WPushButton * const button : buttons )
      {
        if( button->text().toUTF8() == "Submit Analysis" )
          return button->clicked().emit( Wt::WMouseEvent() );
      }
      BOOST_FAIL( "No submit button" );
    }//void submit()

    /** Clicks the button that asks the program for its detectors. */
    void retrieve_detectors()
    {
      vector<Wt::WStackedWidget *> stacks;
      find_all( m_page, "DrfStack", stacks );
      BOOST_REQUIRE_EQUAL( stacks.size(), 1 );
      vector<Wt::WPushButton *> buttons;
      find_all( stacks[0], "", buttons );
      BOOST_REQUIRE_EQUAL( buttons.size(), 1 );
      BOOST_REQUIRE( buttons[0]->isEnabled() );
      buttons[0]->clicked().emit( Wt::WMouseEvent() );
    }//void retrieve_detectors()

    /** The detectors to choose from, separated by commas. */
    string detectors() const
    {
      vector<Wt::WComboBox *> selects;
      find_all( m_page, "", selects );
      BOOST_REQUIRE_EQUAL( selects.size(), 1 );
      string answer;
      for( int i = 0; i < selects[0]->count(); ++i )
        answer += (i ? "," : "") + selects[0]->itemText(i).toUTF8();
      return answer;
    }//string detectors() const

    /** The one of the status, error, and result texts that is showing. */
    Wt::WText *showing() const
    {
      vector<Wt::WStackedWidget *> stacks;
      find_all( m_page, "RestRidInfoStack", stacks );
      BOOST_REQUIRE_EQUAL( stacks.size(), 1 );
      return dynamic_cast<Wt::WText *>( stacks[0]->currentWidget() );
    }//showing()
  };//struct ToolPage


  void click_button( SimpleDialog *dialog, const string &text )
  {
    vector<Wt::WPushButton *> buttons;
    find_all( dialog, "", buttons );
    for( Wt::WPushButton * const button : buttons )
    {
      if( button->text().toUTF8() == text )
        return button->clicked().emit( Wt::WMouseEvent() );
    }
    BOOST_FAIL( "No '" << text << "' button" );
  }//void click_button(...)
}//namespace


#ifndef _WIN32
BOOST_FIXTURE_TEST_CASE( AutomaticAnalysis, RidFixture )
{
  // With "Show dialog" checked, only results are shown in one
  const string cs137 = "\"isotopeString\":\"Cs137 (H)\",\"isotopes\":[{\"name\":\"Cs137\",\"confidenceStr\":\"H\"}]";
  BOOST_CHECK_EQUAL( automatic_analysis( "echo '{\"code\":0," + cs137 + "}'", true ), "dialog" );
  BOOST_CHECK_EQUAL( automatic_analysis( "echo '{\"code\":0," + cs137 + "}'", false ), "GADRAS RID: Cs137 (H)" );

  BOOST_CHECK_EQUAL( automatic_analysis( "echo '{\"code\":0,\"isotopeString\":\"\",\"isotopes\":[]}'", false ),
                     "GADRAS RID: nothing identified" );
  BOOST_CHECK_EQUAL( automatic_analysis( "echo '{\"code\":0,\"isotopeString\":\"\",\"isotopes\":[]}'", true ),
                     "GADRAS RID: nothing identified" );

  // The arrays may be null
  BOOST_CHECK_EQUAL( automatic_analysis( "echo '{\"code\":0,\"isotopeString\":\"Cs137 (H)\",\"analysisWarnings\":null,"
                                         "\"isotopes\":null}'", false ), "GADRAS RID: Cs137 (H)" );

  // What is not a result must not be shown as "None Found"
  for( const char * const reply : { "Could not find the DRF", "{\"error\":\"Unknown DRF\"}",
                                    "{\"code\":0,\"isotopeString\":\"Cs137 (H)\",\"chi2\":\"1.2\",\"isotopes\":[]}" } )
  {
    BOOST_CHECK_EQUAL( automatic_analysis( "echo '" + string(reply) + "'", true ), "Failed to parse GADRAS RID results." );
    BOOST_CHECK_EQUAL( automatic_analysis( "echo '" + string(reply) + "'", false ), "Failed to parse GADRAS RID results." );
  }

  BOOST_CHECK_EQUAL( automatic_analysis( "printf 'No license' >&2; exit 3", false ), "No license" );
}//BOOST_AUTO_TEST_CASE( AutomaticAnalysis )


// Much more output than a pipe holds, to both stderr and stdout, must not block the program
BOOST_FIXTURE_TEST_CASE( LargeOutput, RidFixture )
{
  const string fill = "head -c 300000 /dev/zero | tr '\\0' 'x'";
  BOOST_CHECK_EQUAL( automatic_analysis( fill + " >&2\n"
                                         "printf '{\"code\":0,\"isotopeString\":\"Co60 (H)\",\"foregroundTitle\":\"'\n"
                                         + fill + "\n"
                                         "echo '\"}'", false ), "GADRAS RID: Co60 (H)" );
}//BOOST_AUTO_TEST_CASE( LargeOutput )


BOOST_FIXTURE_TEST_CASE( SubmitFromTool, RidFixture )
{
  int num_results = 0;
  m_interspec->externalRidResultsRecieved().connect( [&num_results]( shared_ptr<const ExternalRidResults> ){ ++num_results; } );

  ToolPage exe( m_interspec, 1 );
  const auto submit = [&]( const string &script_body ) -> Wt::WText * {
    exe.enter_url( make_executable( script_body ) );
    exe.submit();
    BOOST_REQUIRE( exe.showing() && exe.showing()->hasStyleClass( "RestRidStatus" ) );
    BOOST_REQUIRE( wait_for( [&](){ return !exe.showing()->hasStyleClass( "RestRidStatus" ); } ) );
    return exe.showing();
  };

  const Wt::WText *text = submit( "echo '{\"code\":0,\"isotopeString\":\"\",\"isotopes\":[]}'" );
  BOOST_CHECK( text->hasStyleClass( "RestRidResult" ) );
  BOOST_CHECK( SpecUtils::contains( text->text().toUTF8(), "None Found" ) );
  BOOST_CHECK_EQUAL( num_results, 1 );

  text = submit( "echo 'Could not find the DRF'" );
  BOOST_CHECK( text->hasStyleClass( "RestRidError" ) );
  BOOST_CHECK_MESSAGE( SpecUtils::starts_with( text->text().toUTF8(), "Error parsing analysis results: " )
                       && !SpecUtils::contains( text->text().toUTF8(), "code&gt;" ), text->text().toUTF8() );
  BOOST_CHECK_EQUAL( num_results, 1 );
}//BOOST_AUTO_TEST_CASE( SubmitFromTool )


BOOST_FIXTURE_TEST_CASE( ExecutablePathFromAppUrl, RidFixture )
{
  const auto app_url = []( const string &path ) -> string {
    return "ver=1&path=" + Wt::Utils::urlEncode( path );
  };

  // The characters can be in the names of folders, and all of the path must be used
  const string path = make_executable( "echo", "R&D; C++ {tools} $1" );
  RemoteRid::handleAppUrl( app_url( path ) );
  BOOST_REQUIRE_EQUAL( dialogs().size(), 1 );
  click_button( dialogs()[0], "Yes" );
  BOOST_CHECK_EQUAL( ToolPage( m_interspec, 1 ).url(), path );

  for( const char * const name : { "a|b", "a`b`", "a>b", "a\"b" } )
  {
    BOOST_CHECK_EXCEPTION( RemoteRid::handleAppUrl( app_url( m_dir + "/" + name ) ), std::exception,
                           []( const std::exception &e ){ return SpecUtils::contains( e.what(), "invalid characters" ); } );
  }
}//BOOST_AUTO_TEST_CASE( ExecutablePathFromAppUrl )


// Folders and programs can have "http" in their name; only a URL is not a path
BOOST_FIXTURE_TEST_CASE( ExecutablePathWithHttp, RidFixture )
{
  for( const char * const url : { "http://localhost/full-spec", "https://localhost/full-spec" } )
    BOOST_CHECK_THROW( RemoteRid::handleAppUrl( "ver=1&path=" + Wt::Utils::urlEncode( url ) ), std::exception );

  const string path = make_executable( "echo", "http_tools" );
  string state;
  {
    ToolPage exe( m_interspec, 1 );
    exe.select();
    exe.enter_url( path );
    state = exe.m_tool->encodeStateToUrl();
  }
  BOOST_REQUIRE_EQUAL( state, "ver=1&path=" + Wt::Utils::urlEncode( path ) );
  set_pref( "ExternalRidExe", string() );

  BOOST_REQUIRE_NO_THROW( RemoteRid::handleAppUrl( state ) );
  BOOST_REQUIRE_EQUAL( dialogs().size(), 1 );
  click_button( dialogs()[0], "Yes" );
  BOOST_CHECK_EQUAL( pref( "ExternalRidExe" ), path );
}//BOOST_AUTO_TEST_CASE( ExecutablePathWithHttp )
#endif  //#ifndef _WIN32


BOOST_FIXTURE_TEST_CASE( FileThatIsNotExecutable, RidFixture )
{
  ToolPage exe( m_interspec, 1 );
  exe.select();
  const auto is_accepted = [&exe]( const string &path ) -> bool {
    exe.enter_url( "" );
    exe.enter_url( path );
    const bool marked_invalid = exe.m_url->hasStyleClass( "Wt-invalid" );
    BOOST_CHECK_EQUAL( marked_invalid, exe.m_tool->encodeStateToUrl() == "ver=1&none=1" );
    return !marked_invalid;
  };

  const string notes = SpecUtils::append_path( m_dir, "notes.txt" );
  {
    ofstream file( notes.c_str() );
    file << "Not a program\n";
    BOOST_REQUIRE( file.good() );
  }

#ifndef _WIN32
  BOOST_REQUIRE( chmod( notes.c_str(), 0600 ) == 0 );
  BOOST_CHECK( !is_accepted( notes ) );

  // It is enough if anyone can run it
  const string program = make_executable( "echo" );
  for( const mode_t mode : { 0700, 0755, 0610, 0601 } )
  {
    BOOST_REQUIRE( chmod( program.c_str(), mode ) == 0 );
    BOOST_CHECK_MESSAGE( is_accepted( program ), "Mode " << mode );
  }

  BOOST_REQUIRE( chmod( notes.c_str(), 0644 ) == 0 );
#endif
  BOOST_CHECK( !is_accepted( notes ) );
  BOOST_CHECK_EQUAL( exe.showing()->text().toUTF8(), Wt::WString::tr( "rr-invalid-exe-path" ).toUTF8() );

  // Nor should it be accepted from a link
  BOOST_CHECK_EXCEPTION( RemoteRid::handleAppUrl( "ver=1&path=" + Wt::Utils::urlEncode( notes ) ), std::exception,
                         []( const std::exception &e ){ return SpecUtils::contains( e.what(), "not an executable" ); } );
  BOOST_CHECK( dialogs().empty() );
}//BOOST_AUTO_TEST_CASE( FileThatIsNotExecutable )


BOOST_FIXTURE_TEST_CASE( RememberedUrls, RidFixture )
{
  const string with_semi = "http://localhost:9/api;v=2;w", other = "http://localhost:9/other";

  ToolPage( m_interspec, 0 ).enter_url( with_semi );
  BOOST_CHECK_EQUAL( ToolPage( m_interspec, 0 ).url(), with_semi );
  ToolPage( m_interspec, 0 ).enter_url( other );
  BOOST_CHECK_EQUAL( ToolPage( m_interspec, 0 ).url(), other );
  BOOST_CHECK_EQUAL( pref( "ExternalRidUrl" ), other + ";http://localhost:9/api\\;v=2\\;w" );
  ToolPage( m_interspec, 0 ).enter_url( with_semi );
  BOOST_CHECK_EQUAL( pref( "ExternalRidUrl" ), "http://localhost:9/api\\;v=2\\;w;" + other );

  // As saved by previous versions
  set_pref( "ExternalRidUrl", string("http://localhost:9/a;http://localhost:9/b") );
  BOOST_CHECK_EQUAL( ToolPage( m_interspec, 0 ).url(), "http://localhost:9/a" );
  set_pref( "ExternalRidExe", string("C:\\Program Files\\GADRAS\\full-spec.exe;D:\\b.exe") );
  BOOST_CHECK_EQUAL( ToolPage( m_interspec, 1 ).url(), "C:\\Program Files\\GADRAS\\full-spec.exe" );

  RemoteRid::handleAppUrl( "ver=1&url=" + Wt::Utils::urlEncode( with_semi ) );
  BOOST_REQUIRE_EQUAL( dialogs().size(), 1 );
  click_button( dialogs()[0], "Yes" );
  BOOST_CHECK_EQUAL( ToolPage( m_interspec, 0 ).url(), with_semi );
}//BOOST_AUTO_TEST_CASE( RememberedUrls )


// The QR code of the tool, when no valid URL or executable is entered, offers to reset the preferences
BOOST_FIXTURE_TEST_CASE( NoneAppUrl, RidFixture )
{
  set_pref( "ExternalRidUrl", string("http://localhost:9/a") );
  ToolPage tool( m_interspec, 0 );
  tool.enter_url( "" );
  const string state = tool.m_tool->encodeStateToUrl();
  BOOST_CHECK_EQUAL( state, "ver=1&none=1" );

  BOOST_REQUIRE_NO_THROW( m_interspec->handleAppUrl( "interspec://remoterid/?" + Wt::Utils::urlEncode( state ) ) );
  BOOST_REQUIRE_EQUAL( dialogs().size(), 1 );
  click_button( dialogs()[0], "Continue" );
  BOOST_CHECK_EQUAL( pref( "ExternalRidUrl" ), "" );

  BOOST_CHECK_THROW( RemoteRid::handleAppUrl( "ver=1" ), std::exception );
}//BOOST_AUTO_TEST_CASE( NoneAppUrl )


#ifndef _WIN32
// The user asks a program for its detectors, but enters another program before it has answered: the answer, or error, is
//  not of the program that is entered now.
BOOST_FIXTURE_TEST_CASE( DetectorsOfPreviousProgram, RidFixture )
{
  const string done = m_dir + "/done";
  const auto wait_until_answered = [&](){
    BOOST_REQUIRE( wait_for( [&](){ return SpecUtils::is_file( done ); } ) );
    int num = 0;
    wait_for( [&num](){ return (++num > 10); } ); //the answer is given to the session after the program is done
    SpecUtils::remove_file( done );
  };

  // Waits for the program to start too, since one that is started at the same moment can hold up the answer of the other
  const auto ask = [&]( ToolPage &tool, const string &path ){
    SpecUtils::remove_file( m_dir + "/pid" );
    tool.enter_url( path );
    tool.retrieve_detectors();
    BOOST_REQUIRE( wait_for( [&](){ return SpecUtils::file_size( m_dir + "/pid" ) > 0; } ) );
  };

  const string other = make_executable( "echo '[\"auto\",\"OtherDet\"]'", "other" );
  for( const char * const slow_body : { "echo '[\"auto\",\"SlowDet\"]'", "echo 'No license' >&2; false" } )
  {
    const string slow = make_executable( string("sleep 2; ") + "touch '" + done + "'; " + slow_body, "slow" );
    BOOST_TEST_CONTEXT( slow_body )
    {
      ToolPage exe( m_interspec, 1 );
      exe.select();
      ask( exe, slow );
      exe.enter_url( other );
      const string status = exe.showing()->text().toUTF8();
      wait_until_answered();
      BOOST_CHECK_EQUAL( exe.detectors(), "" );
      BOOST_CHECK_EQUAL( exe.showing()->text().toUTF8(), status );

      // The same if the other program has answered already
      ask( exe, slow );
      ask( exe, other );
      wait_for( [&](){ return !exe.detectors().empty(); } );
      BOOST_CHECK_EQUAL( exe.detectors(), "auto,OtherDet" );
      wait_until_answered();
      BOOST_CHECK_EQUAL( exe.detectors(), "auto,OtherDet" );

      // The answer of the program that is entered is used
      ask( exe, slow );
      wait_until_answered();
      const bool is_error = !SpecUtils::contains( slow_body, "SlowDet" );
      BOOST_CHECK_EQUAL( exe.detectors(), is_error ? "" : "auto,SlowDet" );
      BOOST_CHECK_EQUAL( exe.showing()->hasStyleClass( "RestRidError" ), is_error );
    }
  }//for( const char * const slow_body : ... )
}//BOOST_AUTO_TEST_CASE( DetectorsOfPreviousProgram )


// The user turns off the automatic analysis while one is running: its result is then not wanted anymore
BOOST_FIXTURE_TEST_CASE( AutomaticAnalysisTurnedOff, RidFixture )
{
  const string done = m_dir + "/done";
  set_pref( "ExternalRidExe", make_executable( "sleep 1; touch '" + done + "'\n"
                 "echo '{\"code\":0,\"isotopeString\":\"Cs137 (H)\",\"isotopes\":[]}'" ) );
  for( const int pref_value : { 2, 4 } )
  {
    set_pref( "AlwaysCallExternalRid", pref_value );
    const size_t num_messages = messages().size(), num_dialogs = dialogs().size();
    RemoteRid::startAutomatedOnLoadAnalysis( m_interspec );
    RemoteRid::disableAutoRemoteRid( m_interspec );  //what the "Disable Remote RID" button of a notification does
    BOOST_REQUIRE( wait_for( [&](){ return SpecUtils::is_file( done ); } ) );
    int num = 0;
    wait_for( [&num](){ return (++num > 10); } ); //the result is given to the session after the program is done
    SpecUtils::remove_file( done );
    BOOST_CHECK_EQUAL( messages().size(), num_messages );
    BOOST_CHECK_EQUAL( dialogs().size(), num_dialogs );
  }
}//BOOST_AUTO_TEST_CASE( AutomaticAnalysisTurnedOff )
#endif  //#ifndef _WIN32
