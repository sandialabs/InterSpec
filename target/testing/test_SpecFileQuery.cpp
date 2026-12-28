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

/** Tests of the File Query tool: what is read from a file, the tests on it, and that the cache of
 parsed files gives the same answers as the files.
 */

// Must be defined before Windows.h (or any header that includes it) is included.
#ifdef _WIN32
  #define WIN32_LEAN_AND_MEAN
  #include <winsock2.h>
  #include <windows.h>
#endif

#include "InterSpec_config.h"

#include <set>
#include <regex>
#include <atomic>
#include <chrono>
#include <memory>
#include <string>
#include <thread>
#include <vector>
#include <fstream>
#include <sstream>
#include <iostream>
#include <algorithm>
#include <functional>
#include <filesystem>

#include <Wt/WText.h>
#include <Wt/WLogger.h>
#include <Wt/WServer.h>
#include <Wt/WSpinBox.h>
#include <Wt/WCheckBox.h>
#include <Wt/WPushButton.h>
#include <Wt/WLocale.h>
#include <Wt/WApplication.h>
#include <Wt/WAbstractItemModel.h>
#include <Wt/WContainerWidget.h>
#include <Wt/Test/WTestEnvironment.h>

#define BOOST_TEST_MODULE SpecFileQuery_suite
#include <boost/test/included/unit_test.hpp>

#include "SpecUtils/SpecFile.h"
#include "SpecUtils/Filesystem.h"
#include "SpecUtils/ParseUtils.h"
#include "SpecUtils/StringAlgo.h"
#include "SpecUtils/EnergyCalibration.h"

#include "InterSpec/InterSpec.h"
#include "InterSpec/InterSpecApp.h"
#include "InterSpec/PhysicalUnits.h"
#include "InterSpec/PhysicalUnitsLocalized.h"
#include "InterSpec/SpecFileQuery.h"
#include "InterSpec/UserPreferences.h"
#include "InterSpec/DirectorySelector.h"
#include "InterSpec/RowStretchTreeView.h"
#include "InterSpec/SpecFileQueryWidget.h"
#include "InterSpec/SpecFileQueryDbCache.h"

#include "external_libs/SpecUtils/3rdparty/nlohmann/json.hpp"

using namespace std;
using namespace SpecFileQuery;
using namespace boost::unit_test;

namespace
{
const set<string> sm_remarks{
  "Operator: Smith, John at 10 cm",
  "Original file: C:\\Users\\bob\\data.pcf",
  "Shielding: \"lead\", 2 cm",
  "Two\nlines",
  "Zeta remark"
};
// SpecUtils::split_to_floats reads this real time as 16777.4551, instead of 16777.457
const float sm_live_time = 12345.678f, sm_real_time = 16777.458f;


/** A directory with one spectrum file, that is deleted when this goes out of scope. */
struct TestDir
{
  const string m_dir, m_file;

  TestDir()
    : m_dir( SpecUtils::append_path( SpecUtils::temp_file_name( "file_query_test", SpecUtils::temp_dir() ),
                                     "CampaignA" ) ),
      m_file( SpecUtils::append_path( m_dir, "a.n42" ) )
  {
    filesystem::create_directories( m_dir );

    auto cal = make_shared<SpecUtils::EnergyCalibration>();
    cal->set_polynomial( 1024, {0.0f, 2.937f}, {} );

    auto meas = make_shared<SpecUtils::Measurement>();
    meas->set_gamma_counts( make_shared<vector<float>>( 1024, 3.0f ), sm_live_time, sm_real_time );
    meas->set_energy_calibration( cal );
    meas->set_remarks( vector<string>( begin(sm_remarks), end(sm_remarks) ) );

    SpecUtils::SpecFile spec;
    spec.add_measurement( meas, true );
    BOOST_REQUIRE_NO_THROW( spec.write_to_file( m_file, SpecUtils::SaveSpectrumAsType::N42_2012 ) );
  }

  ~TestDir()
  {
    std::error_code ec;
    filesystem::remove_all( filesystem::path(m_dir).parent_path(), ec );
  }

  void write_event_xml( const string &name, const string &type ) const
  {
    ofstream output( SpecUtils::append_path( m_dir, "event.xml" ).c_str() );
    output << "<event><name>" << name << "</name><type code=\"" << type << "\">DRILL</type>"
              "<description>" << string( 120, 'x' ) << "</description></event>";
    BOOST_REQUIRE( output.good() );
  }
};//struct TestDir


bool test( const SpecFileInfoToQuery &info, const FileDataField field, const string &txt, const TextFieldSearchType type )
{
  SpecTest t;
  t.set_test( field, txt, type );
  return t.test( info );
}


vector<EventXmlFilterInfo> event_filters( const vector<pair<string,string>> &label_and_xpath )
{
  string json = "[{\"base_node_test\":\"event\"}";
  for( const pair<string,string> &filter : label_and_xpath )
    json += ",{\"label\":\"" + filter.first + "\",\"type\":\"text\",\"xpath\":\"" + filter.second + "\",\"operators\":[\"contains\"]}";
  return EventXmlFilterInfo::parseJsonString( json + "]" );
}


/** The values, separated by semicolons, for an Event XML filter. */
string event_value( const SpecFileInfoToQuery &info, const string &label )
{
  string answer;
  const auto pos = info.event_xml_filter_values.find( label );
  if( pos != end(info.event_xml_filter_values) )
  {
    for( const string &val : pos->second )
      answer += (answer.empty() ? "" : ";") + val;
  }
  return answer;
}


/** The value of a command line argument, like "--datadir=" (with "%20" in place of spaces). */
string command_line_arg( const string &name )
{
  for( int i = 1; i < framework::master_test_suite().argc; ++i )
  {
    string arg = framework::master_test_suite().argv[i];
    if( SpecUtils::istarts_with( arg, name.c_str() ) )
    {
      arg = arg.substr( name.size() );
      SpecUtils::ireplace_all( arg, "%20", " " );
      return arg;
    }
  }
  return "";
}


/** Sets the static data directory, so the decay data can be found. */
void set_data_dir()
{
  static bool s_have_set = false;
  if( s_have_set )
    return;
  s_have_set = true;

  const string datadir = command_line_arg( "--datadir=" );
  BOOST_REQUIRE_MESSAGE( SpecUtils::is_file( SpecUtils::append_path( datadir, "sandia.decay.xml" ) ), "Need --datadir=... after the '--'" );
  BOOST_REQUIRE_NO_THROW( InterSpec::setStaticDataDirectory( datadir ) );
}//set_data_dir()


/** Lets a test use the tool like the JavaScript and the user do. */
struct QueryAccess : public SpecFileQueryWidget
{
  using SpecFileQueryWidget::queryFromJson;
  using SpecFileQueryWidget::eventXmlFiltersToJson;

  static void search( SpecFileQueryWidget &tool, const string &json ){ (tool.*(&QueryAccess::searchRequestedCallback))( json ); }
  static void cancel( SpecFileQueryWidget &tool ){ (tool.*(&QueryAccess::cancelUpdate))(); }
  static bool searching( SpecFileQueryWidget &tool ){ return (tool.*(&QueryAccess::m_update))->isHidden(); }
  static DirectorySelector *base_path( SpecFileQueryWidget &tool ){ return tool.*(&QueryAccess::m_baseLocation); }
  static Wt::WSpinBox *max_size( SpecFileQueryWidget &tool ){ return tool.*(&QueryAccess::m_maxFileSize); }
  static bool filter_unique( SpecFileQueryWidget &tool ){ return (tool.*(&QueryAccess::m_filterUnique))->isChecked(); }
  static Wt::WCheckBox *filter_unique_cb( SpecFileQueryWidget &tool ){ return tool.*(&QueryAccess::m_filterUnique); }
  static string status_text( SpecFileQueryWidget &tool ){ return (tool.*(&QueryAccess::m_numberResults))->text().toUTF8(); }
  static shared_ptr<Wt::WAbstractItemModel> results( SpecFileQueryWidget &tool ){ return (tool.*(&QueryAccess::m_resultview))->model(); }

  /** What the session runs once the search is done, or has been canceled. */
  static void finish( SpecFileQueryWidget &tool, const bool canceled )
  {
    (tool.*(&QueryAccess::finishUpdate))( make_shared<vector<vector<string>>>(), "", 1.0, 0, canceled, make_shared<atomic<bool>>(false) );
  }
};//struct QueryAccess


/** What is stored in the cache of a directory. */
struct CacheAccess : public SpecFileQueryDbCache
{
  /** The sizes of a file for each row there is for it. */
  static vector<long long> stored_sizes( SpecFileQueryDbCache &cache, const string &path )
  {
    Wt::Dbo::Session &session = *(cache.*(&CacheAccess::m_db_session));
    Wt::Dbo::Transaction trans( session );
    vector<long long> answer;
    for( const auto &row : session.find<SpecFileInfoToQuery>().where( "file_path = ?" ).bind( path ).resultList() )
      answer.push_back( row->file_size );
    return answer;
  }
};//struct CacheAccess


/** The JSON the JavaScript makes of a query with a single condition. */
string query_json( const string &field, const string &op, const string &value )
{
  const nlohmann::json rule = { {"id", field}, {"field", field}, {"type", "string"}, {"input", "text"}, {"operator", op}, {"value", value} };
  return nlohmann::json{ {"condition", "AND"}, {"rules", nlohmann::json::array( {rule} )}, {"valid", true} }.dump();
}


/** Writes a N42 file, with a spectrum for each of the given number of channels. */
void write_n42( const string &path, const vector<size_t> &num_channels, const float live_time )
{
  SpecUtils::SpecFile spec;
  for( const size_t nchan : num_channels )
  {
    const auto cal = make_shared<SpecUtils::EnergyCalibration>();
    cal->set_polynomial( nchan, {0.0f, 3000.0f/nchan}, {} );
    const auto meas = make_shared<SpecUtils::Measurement>();
    meas->set_gamma_counts( make_shared<vector<float>>( nchan, 3.0f ), live_time, live_time );
    meas->set_energy_calibration( cal );
    spec.add_measurement( meas, false );
  }
  spec.cleanup_after_load();
  BOOST_REQUIRE_NO_THROW( spec.write_to_file( path, SpecUtils::SaveSpectrumAsType::N42_2012 ) );
}


/** Writes a valid PCF file, that has a single spectrum, but is larger than 2 GB (it takes hardly any space on disk).

 Returns false if the file system can not do this.
 */
bool write_large_pcf( const string &path, const float live_time )
{
  const size_t nchan = 512;
  const auto cal = make_shared<SpecUtils::EnergyCalibration>();
  cal->set_polynomial( nchan, {0.0f, 3000.0f/nchan}, {} );
  const auto meas = make_shared<SpecUtils::Measurement>();
  meas->set_gamma_counts( make_shared<vector<float>>( nchan, 3.0f ), live_time, live_time );
  meas->set_energy_calibration( cal );
  SpecUtils::SpecFile spec;
  spec.add_measurement( meas, true );
  BOOST_REQUIRE_NO_THROW( spec.write_to_file( path, SpecUtils::SaveSpectrumAsType::Pcf ) );

  {// The file starts with the size of each record, in units of 256 bytes; make them as large as possible
    fstream file( path.c_str(), ios::in | ios::out | ios::binary );
    file.write( "\xFF\xFF", 2 );
    BOOST_REQUIRE( file.good() );
  }

  std::error_code ec;
  filesystem::resize_file( path, uintmax_t(130)*65535*256, ec );
  return !ec;
}//write_large_pcf(...)


/** A session to use the tool in. */
class ToolSession
{
public:
  unique_ptr<Wt::Test::WTestEnvironment> m_env;
  unique_ptr<Wt::WApplication::UpdateLock> m_lock;
  InterSpecApp *m_app = nullptr;  //owned by `m_env`
  InterSpec *m_viewer = nullptr;

  ToolSession()
  {
    set_data_dir();
    m_env = make_unique<Wt::Test::WTestEnvironment>( "", "", Wt::EntryPointType::Application );
    m_env->setAppRoot( SpecUtils::lexically_normalize_path( SpecUtils::append_path( InterSpec::staticDataDirectory(), ".." ) ) );
    m_app = new InterSpecApp( *m_env );
    m_lock = make_unique<Wt::WApplication::UpdateLock>( m_app );
    m_viewer = m_app->viewer();
    BOOST_REQUIRE( m_viewer );
  }

  ~ToolSession()
  {
    m_lock.reset();
    m_env.reset();
  }

  SpecFileQueryWidget *open_tool(){ return m_app->root()->addNew<SpecFileQueryWidget>( m_viewer ); }
  void close_tool( SpecFileQueryWidget *tool ){ m_app->root()->removeWidget( tool ); }

  /** Performs a search, and waits for it to be done. */
  void search( SpecFileQueryWidget &tool, const string &json )
  {
    QueryAccess::search( tool, json );
    for( size_t i = 0; (i < 1200) && QueryAccess::searching( tool ); ++i )
    {
      m_lock.reset();
      m_env->endRequest();
      std::this_thread::sleep_for( std::chrono::milliseconds(50) );
      m_env->startRequest();
      m_lock = make_unique<Wt::WApplication::UpdateLock>( m_app );
    }
    BOOST_REQUIRE( !QueryAccess::searching( tool ) );
  }
};//class ToolSession
}//namespace


BOOST_AUTO_TEST_CASE( CachedFileSameAsParsed )
{
  const TestDir dir;

  SpecFileInfoToQuery parsed;
  parsed.fill_info_from_file( dir.m_file );
  BOOST_REQUIRE( parsed.is_spectrum_file );
  BOOST_CHECK_EQUAL( parsed.individual_spectrum_live_time.count( sm_live_time ), 1 );
  for( const string &remark : sm_remarks )
    BOOST_CHECK_MESSAGE( parsed.record_remarks.count( remark ), "File does not have the remark '" << remark << "'" );

  SpecFileQueryDbCache db( true, dir.m_dir, {} );
  BOOST_REQUIRE( db.caching_enabled() );
  db.spec_file_info( dir.m_file ); //puts it in the database
  const unique_ptr<SpecFileInfoToQuery> cached = db.spec_file_info( dir.m_file );
  BOOST_REQUIRE( cached );

  const auto check_same = []( const auto &lhs, const auto &rhs ){
    BOOST_CHECK_EQUAL_COLLECTIONS( begin(lhs), end(lhs), begin(rhs), end(rhs) );
  };

  check_same( cached->file_remarks, parsed.file_remarks );
  check_same( cached->record_remarks, parsed.record_remarks );
  check_same( cached->detector_names, parsed.detector_names );
  check_same( cached->individual_spectrum_live_time, parsed.individual_spectrum_live_time );
  check_same( cached->individual_spectrum_real_time, parsed.individual_spectrum_real_time );
  check_same( cached->max_gamma_energy, parsed.max_gamma_energy );
  check_same( cached->gamma_count_rate, parsed.gamma_count_rate );
  check_same( cached->neutron_count_rate, parsed.neutron_count_rate );
  check_same( cached->number_of_gamma_channels, parsed.number_of_gamma_channels );
  check_same( cached->start_times, parsed.start_times );

  for( const SpecFileInfoToQuery * const info : { &parsed, cached.get() } )
  {
    for( const string txt : { "Smith, John", "bob", "lead", "10 cm", "Zeta" } )
      BOOST_CHECK_MESSAGE( test( *info, Remark, txt, TextIsContained ), "No remark contains '" << txt << "'" );

    SpecTest live_time;
    live_time.set_numeric_test( IndividualSpectrumLiveTime, 12345.678, ValueIsExact );
    BOOST_CHECK( live_time.test( *info ) );

    SpecTest real_time;
    real_time.set_numeric_test( IndividualSpectrumRealTime, 16777.458, ValueIsExact );
    BOOST_CHECK( real_time.test( *info ) );
  }
}//BOOST_AUTO_TEST_CASE( CachedFileSameAsParsed )


BOOST_AUTO_TEST_CASE( FilenameIncludesPath )
{
  const TestDir dir;

  for( const bool use_cache : { false, true } )
  {
    SpecFileQueryDbCache db( use_cache, dir.m_dir, {} );
    for( int i = 0; i < 2; ++i ) //second time is from the cache
    {
      const unique_ptr<SpecFileInfoToQuery> info = db.spec_file_info( dir.m_file );
      BOOST_REQUIRE( info );

      BOOST_CHECK( test( *info, Filename, "CampaignA", TextIsContained ) );
      BOOST_CHECK( !test( *info, Filename, "CampaignA", TextDoesNotContain ) );
      BOOST_CHECK( test( *info, Filename, dir.m_file, TextIsExact ) );
      BOOST_CHECK( test( *info, Filename, "a.n42", TextEndsWith ) );
      BOOST_CHECK( !test( *info, Filename, "CampaignB", TextIsContained ) );

      BOOST_CHECK( test( *info, ParentPath, "CampaignA", TextEndsWith ) );
      BOOST_CHECK( !test( *info, ParentPath, "a.n42", TextIsContained ) );
    }
  }//for( const bool use_cache : { false, true } )
}//BOOST_AUTO_TEST_CASE( FilenameIncludesPath )


BOOST_AUTO_TEST_CASE( EventXmlValues )
{
  const TestDir dir;
  dir.write_event_xml( "TE-1", "zz" );

  SpecFileInfoToQuery info;
  info.fill_event_xml_filter_values( dir.m_file, event_filters( { {"Name", "//event/name"},
                                                                  {"Name Text", "//event/name/text()"},
                                                                  {"Type Code", "//event/type/@code"},
                                                                  {"Not There", "//event/type/@nope"} } ) );
  BOOST_CHECK_EQUAL( event_value( info, "Name" ), "TE-1" );
  BOOST_CHECK_EQUAL( event_value( info, "Name Text" ), "TE-1" );
  BOOST_CHECK_EQUAL( event_value( info, "Type Code" ), "zz" );
  BOOST_CHECK_EQUAL( info.event_xml_filter_values.count( "Not There" ), 0 );
}//BOOST_AUTO_TEST_CASE( EventXmlValues )


// The values of the Event XML filters must be those of the current filters, and Event XML file, also when
//  the information about the spectrum file is from a cache of an earlier session.
BOOST_AUTO_TEST_CASE( PersistedCacheEventXml )
{
  const TestDir dir;
  const vector<EventXmlFilterInfo> one_filter = event_filters( { {"Name", "//event/name"} } );
  const vector<EventXmlFilterInfo> two_filters = event_filters( { {"Name", "//event/type"}, {"Code", "//event/type/@code"} } );

  {
    SpecFileQueryDbCache db( true, dir.m_dir, one_filter );
    BOOST_REQUIRE_NO_THROW( db.set_persist( true ) );
    BOOST_CHECK_EQUAL( event_value( *db.spec_file_info( dir.m_file ), "Name" ), "" );  //no Event XML file yet
  }

  dir.write_event_xml( "TE-1", "zz" );

  {
    SpecFileQueryDbCache db( true, dir.m_dir, one_filter );
    BOOST_REQUIRE( db.is_persistand() );
    db.cache_results( { dir.m_file } );

    for( int i = 0; i < 2; ++i )
    {
      const unique_ptr<SpecFileInfoToQuery> info = db.spec_file_info( dir.m_file );
      BOOST_CHECK_EQUAL( event_value( *info, "Name" ), "TE-1" );
      BOOST_CHECK_EQUAL( info->individual_spectrum_live_time.count( sm_live_time ), 1 );
    }

    // Selecting the directory again reads the Event XML again
    dir.write_event_xml( "TE-2", "yy" );
    db.stop_caching();
    db.allow_start_caching();
    BOOST_CHECK_EQUAL( event_value( *db.spec_file_info( dir.m_file ), "Name" ), "TE-2" );
  }

  {
    SpecFileQueryDbCache db( true, dir.m_dir, two_filters );
    BOOST_REQUIRE( db.is_persistand() );
    const unique_ptr<SpecFileInfoToQuery> info = db.spec_file_info( dir.m_file );
    BOOST_CHECK_EQUAL( event_value( *info, "Name" ), "DRILL" );
    BOOST_CHECK_EQUAL( event_value( *info, "Code" ), "yy" );
  }
}//BOOST_AUTO_TEST_CASE( PersistedCacheEventXml )


// A file that was changed after it was stored has to be read again once, and must not keep other files from being stored.
BOOST_AUTO_TEST_CASE( FileChangedSinceCached )
{
  for( const bool persist : { false, true } )
  {
    const TestDir dir;
    const string changed = dir.m_file, before = SpecUtils::append_path( dir.m_dir, "before.n42" ),
                 after = SpecUtils::append_path( dir.m_dir, "after.n42" );
    write_n42( before, { 512 }, 100.0f );
    write_n42( after, { 512 }, 200.0f );

    auto cache = make_unique<SpecFileQueryDbCache>( true, dir.m_dir, vector<EventXmlFilterInfo>{} );
    BOOST_REQUIRE( cache->caching_enabled() );
    if( persist )
    {
      BOOST_REQUIRE_NO_THROW( cache->set_persist( true ) );
    }
    cache->spec_file_info( before );
    cache->spec_file_info( changed );
    const vector<long long> old_size{ static_cast<long long>( SpecUtils::file_size( changed ) ) };
    BOOST_REQUIRE( CacheAccess::stored_sizes( *cache, changed ) == old_size );

    // The user changes the file, and searches again, perhaps in another session
    SpecUtils::remove_file( changed );
    write_n42( changed, { 1024, 2048 }, 60.0f );
    const vector<long long> new_size{ static_cast<long long>( SpecUtils::file_size( changed ) ) };
    BOOST_REQUIRE( new_size != old_size );
    if( persist )
    {
      cache.reset();
      cache = make_unique<SpecFileQueryDbCache>( true, dir.m_dir, vector<EventXmlFilterInfo>{} );
      BOOST_REQUIRE( cache->is_persistand() );
    }

    for( int i = 0; i < 2; ++i )
    {
      const unique_ptr<SpecFileInfoToQuery> info = cache->spec_file_info( changed );
      BOOST_REQUIRE( info );
      BOOST_CHECK_EQUAL( info->individual_spectrum_live_time.count( 60.0f ), 1 );
      BOOST_CHECK_EQUAL( info->number_of_gamma_channels.size(), 2 );
    }
    cache->spec_file_info( after );

    const auto check_stored = [&cache]( const string &path ){
      vector<long long> sizes;
      BOOST_CHECK_NO_THROW( sizes = CacheAccess::stored_sizes( *cache, path ) );
      const vector<long long> expected( 1, static_cast<long long>( SpecUtils::file_size( path ) ) );
      BOOST_CHECK_MESSAGE( sizes == expected, SpecUtils::filename( path ) << ": " << sizes.size() << " rows, first of size "
                           << (sizes.empty() ? -1 : sizes.front()) << " instead of one of size " << expected.front() );
    };
    check_stored( changed );
    check_stored( before );
    check_stored( after );
  }//for( const bool persist : { false, true } )
}//BOOST_AUTO_TEST_CASE( FileChangedSinceCached )


// The JavaScript that makes the query gives the names of the fields, which must be the ones the C++ knows.
BOOST_AUTO_TEST_CASE( JavaScriptFieldNames )
{
  const string testfiledir = command_line_arg( "--testfiledir=" );
  BOOST_REQUIRE_MESSAGE( !testfiledir.empty(), "Need --testfiledir=... after the '--'" );

  const string path = SpecUtils::append_path( testfiledir, "../../../src/js_inline/SpecFileQueryWidget.js" );
  ifstream input( path.c_str() );
  BOOST_REQUIRE_MESSAGE( input.is_open(), "Could not open '" << path << "'" );

  size_t num_fields = 0;
  string line;
  while( SpecUtils::safe_get_line( input, line ) )
  {
    SpecUtils::trim( line );
    if( !SpecUtils::starts_with( line, "id: '" ) || (line.find( "'", 5 ) == string::npos) )
      continue;

    ++num_fields;
    const string name = line.substr( 5, line.find( "'", 5 ) - 5 );
    FileDataField field;
    BOOST_CHECK_MESSAGE( from_string( name, field ), "'" << name << "' is not a field that can be tested" );
  }//while( more lines )

  BOOST_CHECK_GT( num_fields, 25 );
}//BOOST_AUTO_TEST_CASE( JavaScriptFieldNames )


/** Time durations must be used with the units they were entered with. */
BOOST_AUTO_TEST_CASE( TimeDurations )
{
  const vector<pair<string,double>> durations{
    {"300s", 300.0}, {"10 min", 600.0}, {"1h 5 min 8 sec", 3908.0}, {"01:14:16", 4456.0}, {"00:05:00", 300.0}, {"3h 47m", 13620.0},
    {"12:43:12.32", 45792.32}, {"1.5 hours", 5400.0}, {"2 days", 172800.0}, {"1 y", PhysicalUnits::year}, {"500 ms", 0.5}
  };
  for( const char *field : { "Sum live time", "Sum real time", "Spectrum live time", "Spectrum real time" } )
  {
    for( const auto &[txt, seconds] : durations )
    {
      const SpecLogicTest less = QueryAccess::queryFromJson( query_json( field, "less", txt ), {} );
      for( const double factor : { 0.99, 1.01 } )
      {
        SpecFileInfoToQuery info;
        const float time = static_cast<float>( factor * seconds );
        info.is_file = info.is_spectrum_file = true;
        info.total_livetime = info.total_realtime = time;
        info.individual_spectrum_live_time = info.individual_spectrum_real_time = { time };
        BOOST_CHECK_MESSAGE( less.test( info ) == (factor < 1.0), "'" << field << "' of " << time << " s, less than '" << txt << "'" );
      }
    }//for( loop over durations )

    for( const char *txt : { "garbage", "", "300", "10 min and more" } )
      BOOST_CHECK_THROW( QueryAccess::queryFromJson( query_json( field, "less", txt ), {} ), std::runtime_error );
  }//for( loop over fields )
}//BOOST_AUTO_TEST_CASE( TimeDurations )


/** Weeks can be used in the time fields, where the browser and the search both check the text. */
BOOST_AUTO_TEST_CASE( TimeDurationsInWeeks )
{
  for( const auto &[txt, days] : vector<pair<string,double>>{ {"1 week", 7.0}, {"2 weeks 3 days", 17.0}, {"1.5 wk", 10.5}, {"3 wks", 21.0} } )
  {
    SpecLogicTest less;
    BOOST_CHECK_NO_THROW( less = QueryAccess::queryFromJson( query_json( "Sum real time", "less", txt ), {} ) );
    for( const double factor : { 0.99, 1.01 } )
    {
      SpecFileInfoToQuery info;
      info.is_file = info.is_spectrum_file = true;
      info.total_livetime = info.total_realtime = static_cast<float>( factor * days * PhysicalUnits::day );
      bool passes = false;
      BOOST_CHECK_NO_THROW( passes = less.test( info ) );
      BOOST_CHECK_MESSAGE( passes == (factor < 1.0), factor*days << " days, less than '" << txt << "'" );
    }
  }//for( loop over durations )
}//BOOST_AUTO_TEST_CASE( TimeDurationsInWeeks )


/** The regular expression in SpecFileQueryWidget.js, that the browser checks the time fields with. */
string javascript_time_expression()
{
  const string testfiledir = command_line_arg( "--testfiledir=" );
  BOOST_REQUIRE_MESSAGE( !testfiledir.empty(), "Need --testfiledir=... after the '--'" );
  const string path = SpecUtils::append_path( testfiledir, "../../../src/js_inline/SpecFileQueryWidget.js" );
  ifstream input( path.c_str() );
  BOOST_REQUIRE_MESSAGE( input.is_open(), "Could not open '" << path << "'" );

  string line, expression;
  while( expression.empty() && SpecUtils::safe_get_line( input, line ) )
  {
    SpecUtils::trim( line );
    if( SpecUtils::starts_with( line, "format: /" ) )
      expression = line.substr( 9, line.rfind( '/' ) - 9 );
  }
  BOOST_REQUIRE( !expression.empty() );
  SpecUtils::ireplace_all( expression, "\\\\", "\\" );  //the file is included as a C++ string
  return expression;
}//javascript_time_expression()


/** The times can also be entered with the units of the user's language, as in the other tools; the English ones stay valid. */
BOOST_AUTO_TEST_CASE( TimeDurationsInOtherLanguage )
{
  ToolSession session;
  session.m_app->setLocale( Wt::WLocale( "fr" ) );
  for( const auto &[txt, days] : vector<pair<string,double>>{ {"2 days", 2.0}, {"36 h", 1.5}, {"12:00:00", 0.5}, {"2 jours", 2.0}, {"2 semaines", 14.0} } )
  {
    SpecLogicTest less;
    BOOST_CHECK_NO_THROW( less = QueryAccess::queryFromJson( query_json( "Sum real time", "less", txt ), {} ) );
    for( const double factor : { 0.99, 1.01 } )
    {
      SpecFileInfoToQuery info;
      info.is_file = info.is_spectrum_file = true;
      info.total_livetime = info.total_realtime = static_cast<float>( factor * days * PhysicalUnits::day );
      bool passes = false;
      BOOST_CHECK_NO_THROW( passes = less.test( info ) );
      BOOST_CHECK_MESSAGE( passes == (factor < 1.0), factor*days << " days, less than '" << txt << "'" );
    }
  }//for( loop over durations )
  BOOST_CHECK_THROW( QueryAccess::queryFromJson( query_json( "Sum real time", "less", "2 foos" ), {} ), std::runtime_error );

  // SpecFileQueryWidget.js puts these units before the English ones
  string expression = javascript_time_expression();
  const size_t pos = expression.find( "(year|" );
  BOOST_REQUIRE( pos != string::npos );
  expression.insert( pos + 1, PhysicalUnitsLocalized::timeUnitsRegex() + "|" );
  const std::regex duration( expression, std::regex::icase );
  for( const string txt : { "2 jours", "2 semaines", "3 h 10 min", "2 days", "1 an" } )
    BOOST_CHECK_MESSAGE( std::regex_search( txt, duration ), "'" << txt << "' is refused" );
  for( const string txt : { "2 foos", "2", "jours" } )
    BOOST_CHECK_MESSAGE( !std::regex_search( txt, duration ), "'" << txt << "' is accepted" );
}//BOOST_AUTO_TEST_CASE( TimeDurationsInOtherLanguage )


/** What the browser refuses does not get to the search. */
BOOST_AUTO_TEST_CASE( JavaScriptTimeDurations )
{
  const std::regex duration( javascript_time_expression() );

  for( const string txt : { "300s", "10 min", "1h 5 min 8 sec", "3h 47m", "12:43:12.32", "1.5 hours", "2 days", "36 hr", "30 mins",
                            "1 week", "2 weeks", "1.5 wk", "3 wks", "2 weeks 3 days" } )
    BOOST_CHECK_MESSAGE( std::regex_search( txt, duration ), "'" << txt << "' is refused" );
  for( const string txt : { "", "300", "garbage", "week" } )
    BOOST_CHECK_MESSAGE( !std::regex_search( txt, duration ), "'" << txt << "' is accepted" );
}//BOOST_AUTO_TEST_CASE( JavaScriptTimeDurations )


/** Event XML filters with special characters must give valid JavaScript, and be recognized in the query. */
BOOST_AUTO_TEST_CASE( EventXmlFilterCharacters )
{
  const string label = "R&D's <\"b\">\\", label_html = "R&amp;D's &lt;&quot;b&quot;&gt;\\";
  const nlohmann::json filters_json = nlohmann::json::array( { nlohmann::json::object( {{"base_node_test", "event"}} ),
    { {"label", label}, {"type", "text"}, {"xpath", "//event/name"}, {"placeholder", "it's \"a\"\nb\\"}, {"operators", nlohmann::json::array( {"contains"} )} },
    { {"label", "Kind"}, {"type", "select"}, {"xpath", "//event/type"}, {"operators", nlohmann::json::array( {"equal"} )},
      {"discreet_options", nlohmann::json::array( {"R&D", "it's", "\"x\""} )} },
    { {"label", "When"}, {"type", "date"}, {"xpath", "//event/date"}, {"operators", nlohmann::json::array( {"less", "greater"} )} }
  } );
  // (a new line is what is left of a comment at the start of the file)
  const vector<EventXmlFilterInfo> filters = EventXmlFilterInfo::parseJsonString( "\n" + filters_json.dump() );
  BOOST_REQUIRE_EQUAL( filters.size(), 3u );

  // The query builder puts the labels, placeholders, and options in its HTML, and gives back the field as it is.
  nlohmann::json js;
  BOOST_REQUIRE_NO_THROW( js = nlohmann::json::parse( QueryAccess::eventXmlFiltersToJson( filters ) ) );
  BOOST_REQUIRE_EQUAL( js.size(), 3u );
  BOOST_CHECK_EQUAL( js[0]["field"].get<string>(), label );
  BOOST_CHECK_EQUAL( js[0]["label"].get<string>(), label_html );
  BOOST_CHECK_EQUAL( js[0]["placeholder"].get<string>(), "it's &quot;a&quot;\nb\\" );
  BOOST_CHECK( js[1]["values"] == nlohmann::json::array( {"R&amp;D", "it's", "&quot;x&quot;"} ) );
  BOOST_CHECK_EQUAL( js[1]["input"].get<string>(), "select" );
  BOOST_CHECK( js[2]["operators"] == nlohmann::json::array( {"less", "greater"} ) );
  set<string> ids;
  for( const nlohmann::json &filter : js )
  {
    const string id = filter["id"].get<string>();
    BOOST_CHECK( ids.insert( id ).second );
    BOOST_CHECK_MESSAGE( id.find_first_of( "&<>\"'\\ " ) == string::npos, "'" << id << "' has characters special to HTML" );
  }

  SpecFileInfoToQuery info;
  info.is_file = info.is_spectrum_file = true;
  info.event_xml_filter_values[label] = { "some name" };
  info.event_xml_filter_values["Kind"] = { "R&D" };
  BOOST_CHECK( QueryAccess::queryFromJson( query_json( label, "contains", "name" ), filters ).test( info ) );
  BOOST_CHECK( !QueryAccess::queryFromJson( query_json( label, "contains", "other" ), filters ).test( info ) );
  BOOST_CHECK( QueryAccess::queryFromJson( query_json( "Kind", "equal", "R&D" ), filters ).test( info ) );
}//BOOST_AUTO_TEST_CASE( EventXmlFilterCharacters )


/** Text that is not a date must not be used as January 1st, 1970; neither from the Event XML, nor from the user. */
BOOST_AUTO_TEST_CASE( EventXmlDates )
{
  const vector<EventXmlFilterInfo> filters = EventXmlFilterInfo::parseJsonString( R"([{"base_node_test": "event"},
    {"label": "When", "type": "date", "xpath": "//event/date", "operators": ["less", "greater", "equal", "not_equal"]}])" );

  const auto matches = [&filters]( const string &op, const string &value, const string &date_in_xml ) -> bool {
    SpecFileInfoToQuery info;
    info.is_file = info.is_spectrum_file = true;
    info.event_xml_filter_values["When"] = { date_in_xml };
    return QueryAccess::queryFromJson( query_json( "When", op, value ), filters ).test( info );
  };//matches

  for( const char *op : { "less", "greater", "equal", "not_equal" } )
  {
    for( const char *not_date : { "pending", "unknown", "13/45/2020 garbage" } )
    {
      BOOST_CHECK_MESSAGE( !matches( op, "2015/01/01", not_date ), "'" << not_date << "' is " << op << " 2015/01/01" );
      BOOST_CHECK_THROW( matches( op, not_date, "2015/01/01" ), std::runtime_error );
    }
  }//for( loop over operators )

  BOOST_CHECK( matches( "less", "2015/01/01", "2014-06-01T12:00:00" ) );
  BOOST_CHECK( !matches( "less", "2015/01/01", "2016-06-01T12:00:00" ) );
  BOOST_CHECK( matches( "greater", "2015/01/01 10:00:00", "2015-01-01T12:00:00" ) );
  BOOST_CHECK( matches( "equal", "2015/01/01", "2015-01-01T12:00:00" ) );
  BOOST_CHECK( matches( "not_equal", "2015/01/01", "2014-06-01T12:00:00" ) );
}//BOOST_AUTO_TEST_CASE( EventXmlDates )


/** Each entry of a comma separated list of nuclides is searched for, whether or not it is a nuclide. */
BOOST_AUTO_TEST_CASE( RiidNuclideLists )
{
  set_data_dir();

  const auto matches = []( const string &riid_nuclide, const string &query ) -> bool {
    SpecFileInfoToQuery info;
    info.is_file = info.is_spectrum_file = info.has_riid_analysis = true;
    SpecUtils::DetectorAnalysisResult result;
    result.nuclide_ = riid_nuclide;
    info.riid_ana.results_.push_back( result );
    const bool contains = test( info, AnalysisResultNuclide, query, TextIsContained );
    BOOST_CHECK_EQUAL( test( info, AnalysisResultNuclide, query, TextDoesNotContain ), !contains );
    return contains;
  };//matches

  for( const char *query : { "HEU", "heu", "HEU,Pu239", "Pu239,HEU", "HEU;WGPu", "WGPu, HEU", " HEU ,", "Cs137, HEU, Co60" } )
    BOOST_CHECK_MESSAGE( matches( "HEU", query ), "'" << query << "' does not find HEU" );
  for( const char *query : { "Cs137", "Co60, Cs137", "HEU, Cs137", "Cs137, " } )
    BOOST_CHECK_MESSAGE( matches( "Cs-137", query ), "'" << query << "' does not find Cs-137" );
  for( const char *query : { "WGPu", "WGPu,Pu239", "Cs137, ", ", WGPu", "WGPu,,Pu239", "," } )
    BOOST_CHECK_MESSAGE( !matches( "HEU", query ), "'" << query << "' finds HEU" );
}//BOOST_AUTO_TEST_CASE( RiidNuclideLists )


/** An Event XML condition that can not be tested is refused, instead of giving no results. */
BOOST_AUTO_TEST_CASE( InvalidEventXmlConditions )
{
  const vector<EventXmlFilterInfo> filters = EventXmlFilterInfo::parseJsonString( R"([{"base_node_test": "event"},
    {"label": "Event Name", "type": "text", "xpath": "//event/name", "operators": ["contains", "regex"]}])" );

  SpecFileInfoToQuery info;
  info.is_file = info.is_spectrum_file = true;
  info.manufacturer = "acme";
  info.event_xml_filter_values["Event Name"] = { "TE-1" };

  // The condition by itself, or in a group with one the file passes
  const auto make_query = [&filters]( const string &op, const string &value, const bool in_group ) -> SpecLogicTest {
    nlohmann::json query = nlohmann::json::parse( query_json( "Event Name", op, value ) );
    if( in_group )
    {
      query["condition"] = "OR";
      query["rules"].push_back( nlohmann::json::parse( query_json( "Manufacturer", "contains", "acme" ) )["rules"][0] );
    }
    return QueryAccess::queryFromJson( query.dump(), filters );
  };//make_query

  for( const bool in_group : { false, true } )
  {
    BOOST_CHECK( make_query( "regex", "TE-.*", in_group ).test( info ) );
    BOOST_CHECK_EQUAL( make_query( "regex", "XX-.*", in_group ).test( info ), in_group );
    BOOST_CHECK_EQUAL( make_query( "contains", "TE-(", in_group ).test( info ), in_group );
    BOOST_CHECK_THROW( make_query( "regex", "TE-(", in_group ), std::runtime_error );
    BOOST_CHECK_THROW( make_query( "regex", "", in_group ), std::runtime_error );
    BOOST_CHECK_THROW( make_query( "contains", "", in_group ), std::runtime_error );
  }//for( const bool in_group : { false, true } )
}//BOOST_AUTO_TEST_CASE( InvalidEventXmlConditions )


/** Every expression that is accepted can be evaluated. */
BOOST_AUTO_TEST_CASE( LogicExpressions )
{
  // 'T' is a condition the file passes, and 'F' one it does not
  const auto expression = []( const string &txt ) -> SpecLogicTest {
    SpecLogicTest logic;
    for( const char c : txt )
    {
      SpecTest condition;
      condition.set_test( Manufacturer, ((c == 'T') ? "acme" : "other"), TextIsContained );
      switch( c )
      {
        case '&': logic.addLogic( LogicalAnd );        break;
        case '|': logic.addLogic( LogicalOr );         break;
        case '!': logic.addLogic( LogicalNot );        break;
        case '(': logic.addLogic( LogicalOpenParan );  break;
        case ')': logic.addLogic( LogicalCloseParan ); break;
        default:  logic.addCondition( condition );     break;
      }
    }
    return logic;
  };//expression

  SpecFileInfoToQuery info;
  info.is_file = info.is_spectrum_file = true;
  info.manufacturer = "acme";

  const vector<pair<string,bool>> valid{
    {"T", true}, {"F", false}, {"!T", false}, {"!!T", true}, {"!!!T", false}, {"T|F", true}, {"T&F", false}, {"T&!F", true},
    {"!F&!!T", true}, {"F|F|T", true}, {"!(T|F)", false}, {"!!(T&F)", false}, {"!(T&F)|F", true}, {"T|(F&F)", true},
    {"(T|F)&F", false}, {"((F|T)&T)", true}, {"(T|F)&(F|!T)", false}
  };
  for( const auto &[txt, passes] : valid )
  {
    SpecLogicTest logic = expression( txt );
    BOOST_CHECK_NO_THROW( logic.isvalid() );
    bool result = !passes;
    BOOST_CHECK_NO_THROW( result = logic.test( info ) );
    BOOST_CHECK_MESSAGE( result == passes, txt << " gives " << result );
  }

  for( const char *txt : { "&T", "|T", "(&T)", "T&", "T!", "TT", "T&|T", "T|F&F", "T&F|T", "(T|F&T)", "(T|F)|T&T", "(T", "T)", ")T(" } )
    BOOST_CHECK_THROW( expression( txt ).isvalid(), std::runtime_error );
}//BOOST_AUTO_TEST_CASE( LogicExpressions )


/** The search is described in the CSV file of the results; only the times are given as a time. */
BOOST_AUTO_TEST_CASE( NumericSummaries )
{
  const vector<tuple<FileDataField,double,string>> conditions{
    {TotalLiveTime, 300.0, "Sum live time is greater than 5.00 m"}, {MaximumGammaEnergy, 5000.0, "Max Gamma Energy is greater than 5000 keV"},
    {NumberOfGammaChannels, 1024.0, "Num Gamma Channels is greater than 1024"}, {Latitude, 35.123456, "Latitude is greater than 35.123456"},
    {Longitude, -106.5, "Longitude is greater than -106.5"}, {NumberOfSamples, 2.0, "Num. Time Samples is greater than 2"},
    {NumberOfRecords, 65536.0, "Num. Records is greater than 65536"}, {GammaCountRate, 1234.5, "Gamma CPS is greater than 1234.5"},
    {NeutronCountRate, 0.25, "Neutron CPS is greater than 0.25"}
  };
  for( const auto &[field, value, expected] : conditions )
  {
    SpecTest condition;
    condition.set_numeric_test( field, value, ValueIsGreaterThan );
    BOOST_CHECK_EQUAL( condition.summary(), expected );
  }
}//BOOST_AUTO_TEST_CASE( NumericSummaries )


/** The table of results, and the saved options, of the tool. */
BOOST_AUTO_TEST_CASE( ToolResults )
{
  const string datadir = command_line_arg( "--datadir=" );
  set_data_dir();

  const string dir = SpecUtils::temp_file_name( "file_query_results", SpecUtils::temp_dir() );
  const string sub_dir = SpecUtils::append_path( dir, "run 1, near" );
  filesystem::create_directories( sub_dir );
#ifdef _WIN32
  const string special_name = "Cs137, 10cm.n42";
#else
  const string special_name = "Cs137, \"10cm\".n42";
#endif
  write_n42( SpecUtils::append_path( sub_dir, special_name ), { 512, 1024 }, 299.0f );
  write_n42( SpecUtils::append_path( dir, "a.n42" ), { 16384 }, 298.0f );
  write_n42( SpecUtils::append_path( dir, "b.n42" ), { 4096 }, 297.0f );
  write_n42( SpecUtils::append_path( dir, "c.n42" ), { 4096 }, 296.0f );
  write_n42( SpecUtils::append_path( dir, "long.n42" ), { 1024 }, 1000.0f );

  {//begin session
    Wt::Test::WTestEnvironment env( "", "", Wt::EntryPointType::Application );
    env.setAppRoot( SpecUtils::lexically_normalize_path( SpecUtils::append_path( datadir, ".." ) ) );
    InterSpecApp * const app = new InterSpecApp( env );  //owned by `env`
    auto update_lock = make_unique<Wt::WApplication::UpdateLock>( app );
    InterSpec * const viewer = app->viewer();
    BOOST_REQUIRE( viewer );
    UserPreferences::setPreferenceValue( "SpecFileQueryFilter", false, viewer );

    const auto set_max_size = []( SpecFileQueryWidget &tool, const int megabytes ){
      QueryAccess::max_size( tool )->setValue( megabytes );
      QueryAccess::max_size( tool )->valueChanged().emit( megabytes );
    };

    const auto search = [&]( SpecFileQueryWidget &tool, const string &json ){
      QueryAccess::search( tool, json );
      for( size_t i = 0; (i < 1200) && QueryAccess::searching( tool ); ++i )
      {
        update_lock.reset();
        env.endRequest();
        std::this_thread::sleep_for( std::chrono::milliseconds(50) );
        env.startRequest();
        update_lock = make_unique<Wt::WApplication::UpdateLock>( app );
      }
      BOOST_REQUIRE( !QueryAccess::searching( tool ) );
    };

    // The options are remembered, also if no directory has been selected; zero is for no limit
    for( const int megabytes : { 64, 2048, 0, 1 } )
    {
      SpecFileQueryWidget * const no_path_tool = app->root()->addNew<SpecFileQueryWidget>( viewer );
      BOOST_REQUIRE( QueryAccess::base_path( *no_path_tool )->path().empty() );
      BOOST_CHECK( QueryAccess::filter_unique( *no_path_tool ) );  //is not the same option as "SpecFileQueryFilter"
      set_max_size( *no_path_tool, megabytes );
      app->root()->removeWidget( no_path_tool );
      BOOST_CHECK_EQUAL( UserPreferences::preferenceValue<int>( "SpecFileQueryMaxSize", viewer ), megabytes );
      BOOST_CHECK_EQUAL( UserPreferences::preferenceValue<bool>( "SpecFileQueryFilter", viewer ), false );
      BOOST_CHECK_EQUAL( UserPreferences::preferenceValue<bool>( "SpecFileQueryUnique", viewer ), true );
      BOOST_CHECK_EQUAL( UserPreferences::preferenceValue<string>( "SpecFileQueryPath", viewer ), "None" );
    }

    SpecFileQueryWidget * const tool = app->root()->addNew<SpecFileQueryWidget>( viewer );
    BOOST_CHECK_EQUAL( QueryAccess::max_size( *tool )->value(), 1 );
    set_max_size( *tool, 0 );
    QueryAccess::base_path( *tool )->setPath( dir );
    search( *tool, query_json( "Spectrum live time", "less", "300s" ) );

    const shared_ptr<Wt::WAbstractItemModel> results = QueryAccess::results( *tool );
    BOOST_REQUIRE_EQUAL( results->rowCount(), 4 );  //all but "long.n42"

    const auto cell = [&results]( const int row, const FileDataField field, const Wt::ItemDataRole role ) -> string {
      return Wt::asString( results->data( results->index( row, field ), role ) ).toUTF8();
    };

    // "b.n42" and "c.n42" are equal, so must stay in the same order
    results->sort( FileDataField::Filename, Wt::SortOrder::Descending );
    results->sort( FileDataField::NumberOfGammaChannels, Wt::SortOrder::Ascending );
    const vector<string> expected{ special_name, "c.n42", "b.n42", "a.n42" };
    for( int row = 0; row < 4; ++row )
    {
      const string name = cell( row, FileDataField::Filename, Wt::ItemDataRole::Display );
      BOOST_CHECK_EQUAL( name, expected[row] );
      const string path = cell( row, FileDataField::Filename, Wt::ItemDataRole::User );
      BOOST_CHECK_MESSAGE( SpecUtils::is_file( path ), "The result '" << path << "' is not a file" );
    }
    BOOST_CHECK_EQUAL( cell( 0, FileDataField::NumberOfGammaChannels, Wt::ItemDataRole::Display ), "512;1024" );

    results->sort( FileDataField::NumberOfGammaChannels, Wt::SortOrder::Descending );
    string names;
    for( int row = 0; row < 4; ++row )
      names += cell( row, FileDataField::Filename, Wt::ItemDataRole::Display ) + ";";
    BOOST_CHECK_EQUAL( names, "a.n42;c.n42;b.n42;" + special_name + ";" );

    // "c.n42": 4096 channels with 3 counts, in 296 s
    BOOST_CHECK_EQUAL( cell( 1, FileDataField::GammaCountRate, Wt::ItemDataRole::Display ), "41.51" );

#ifndef _WIN32  //there the file would take all of its size on disk
    const string large_dir = SpecUtils::append_path( dir, "large" );
    const string large_file = SpecUtils::append_path( large_dir, "large.pcf" );
    filesystem::create_directories( large_dir );
    if( write_large_pcf( large_file, 500.0f ) )
    {
      BOOST_REQUIRE_GT( SpecUtils::file_size( large_file ), size_t(2048)*1024*1024 );
      UserPreferences::setPreferenceValue( "SpecFileQueryCacheParse", false, viewer );
      SpecFileQueryWidget * const large_tool = app->root()->addNew<SpecFileQueryWidget>( viewer );
      QueryAccess::base_path( *large_tool )->setPath( large_dir );
      const vector<pair<int,int>> sizes_and_num_results{ {0, 1}, {2048, 1}, {2047, 0} };
      for( const pair<int,int> &size_and_num_result : sizes_and_num_results )
      {
        set_max_size( *large_tool, size_and_num_result.first );
        search( *large_tool, query_json( "Spectrum live time", "greater", "10 s" ) );
        BOOST_CHECK_MESSAGE( QueryAccess::results( *large_tool )->rowCount() == size_and_num_result.second,
                             "Got " << QueryAccess::results( *large_tool )->rowCount() << " results for a maximum size of "
                             << size_and_num_result.first << " MB" );
      }
    }else
    {
      BOOST_TEST_MESSAGE( "Could not make a file larger than 2 GB, so not testing searching it" );
    }
#endif

    update_lock.reset();
  }//end session

  std::error_code ec;
  filesystem::remove_all( dir, ec );
}//BOOST_AUTO_TEST_CASE( ToolResults )


/** Count rates have at most six significant digits, and two decimals, but one that is not zero is not shown as zero. */
BOOST_AUTO_TEST_CASE( CountRateDigits )
{
  const string datadir = command_line_arg( "--datadir=" );
  set_data_dir();

  // The live times that give these rates, and how the rates are to be given
  const vector<pair<double,string>> rates{ {1234.5, "1234.5"}, {12.346, "12.35"}, {12.341, "12.34"}, {12.344, "12.34"}, {123456.7, "123457"}, {1000.0, "1000"}, {200.0, "200"},
    {99.996, "100"}, {0.5, "0.5"}, {0.126, "0.13"}, {0.0341, "0.034"}, {0.001234, "0.0012"} };

  const string dir = SpecUtils::temp_file_name( "file_query_rates", SpecUtils::temp_dir() );
  filesystem::create_directories( dir );
  for( size_t i = 0; i < rates.size(); ++i )
    write_n42( SpecUtils::append_path( dir, string(1, static_cast<char>('a' + i)) + ".n42" ), { 4096 }, static_cast<float>( 3.0*4096/rates[i].first ) );

  {//begin session
    Wt::Test::WTestEnvironment env( "", "", Wt::EntryPointType::Application );
    env.setAppRoot( SpecUtils::lexically_normalize_path( SpecUtils::append_path( datadir, ".." ) ) );
    InterSpecApp * const app = new InterSpecApp( env );  //owned by `env`
    auto update_lock = make_unique<Wt::WApplication::UpdateLock>( app );
    BOOST_REQUIRE( app->viewer() );

    SpecFileQueryWidget * const tool = app->root()->addNew<SpecFileQueryWidget>( app->viewer() );
    const auto search = [&]( const string &json ) -> shared_ptr<Wt::WAbstractItemModel> {
      QueryAccess::search( *tool, json );
      for( size_t i = 0; (i < 1200) && QueryAccess::searching( *tool ); ++i )
      {
        update_lock.reset();
        env.endRequest();
        std::this_thread::sleep_for( std::chrono::milliseconds(50) );
        env.startRequest();
        update_lock = make_unique<Wt::WApplication::UpdateLock>( app );
      }
      BOOST_REQUIRE( !QueryAccess::searching( *tool ) );
      return QueryAccess::results( *tool );
    };//search

    QueryAccess::base_path( *tool )->setPath( dir );
    shared_ptr<Wt::WAbstractItemModel> results = search( query_json( "Spectrum live time", "greater", "0.001s" ) );
    BOOST_REQUIRE_EQUAL( results->rowCount(), static_cast<int>(rates.size()) );
    const auto cell = [&results]( const int row, const FileDataField field ) -> string {
      return Wt::asString( results->data( results->index( row, field ), Wt::ItemDataRole::Display ) ).toUTF8();
    };

    // Also after sorting, which is by the rate, and not by the digits that are shown ("12.341" and "12.344" are both "12.34")
    vector<size_t> order( rates.size() );
    for( size_t i = 0; i < order.size(); ++i )
      order[i] = i;
    std::sort( begin(order), end(order), [&rates]( const size_t a, const size_t b ){ return rates[a].first < rates[b].first; } );
    results->sort( FileDataField::Filename, Wt::SortOrder::Descending );
    results->sort( FileDataField::GammaCountRate, Wt::SortOrder::Ascending );
    for( size_t row = 0; row < order.size(); ++row )
    {
      const string name( 1, static_cast<char>('a' + order[row]) );
      BOOST_CHECK_EQUAL( cell( static_cast<int>(row), FileDataField::Filename ), name + ".n42" );
    }
    for( int row = 0; row < results->rowCount(); ++row )
    {
      const size_t index = static_cast<size_t>( cell( row, FileDataField::Filename ).at( 0 ) - 'a' );
      BOOST_REQUIRE_LT( index, rates.size() );
      BOOST_CHECK_MESSAGE( cell( row, FileDataField::GammaCountRate ) == rates[index].second, rates[index].first << " counts per second are given as '"
                           << cell( row, FileDataField::GammaCountRate ) << "', not '" << rates[index].second << "'" );
    }

    // The search uses all the digits
    nlohmann::json rate_query = nlohmann::json::parse( query_json( "Gamma CPS", "greater", "" ) );
    rate_query["rules"][0]["value"] = 12.3425;  //the JavaScript gives a number
    results = search( rate_query.dump() );
    const auto is_larger = []( const pair<double,string> &rate ){ return rate.first > 12.3425; };
    BOOST_CHECK_EQUAL( results->rowCount(), static_cast<int>( std::count_if( begin(rates), end(rates), is_larger ) ) );

    update_lock.reset();
  }//end session

  std::error_code ec;
  filesystem::remove_all( dir, ec );
}//BOOST_AUTO_TEST_CASE( CountRateDigits )


/** The query builder puts the placeholders between double quotes in its HTML, so they can not have any. */
BOOST_AUTO_TEST_CASE( JavaScriptPlaceholders )
{
  const string testfiledir = command_line_arg( "--testfiledir=" );
  BOOST_REQUIRE_MESSAGE( !testfiledir.empty(), "Need --testfiledir=... after the '--'" );
  const string path = SpecUtils::append_path( testfiledir, "../../../src/js_inline/SpecFileQueryWidget.js" );
  ifstream input( path.c_str() );
  BOOST_REQUIRE_MESSAGE( input.is_open(), "Could not open '" << path << "'" );

  size_t num_placeholders = 0;
  string line;
  while( SpecUtils::safe_get_line( input, line ) )
  {
    SpecUtils::trim( line );
    if( !SpecUtils::starts_with( line, "placeholder: '" ) )
      continue;

    ++num_placeholders;
    const string shown = line.substr( 14, line.find( '"' ) - 14 );
    BOOST_CHECK_MESSAGE( line.find( '"' ) == string::npos, "Only '" << shown << "' is shown of: " << line );
  }//while( more lines )

  BOOST_CHECK_GT( num_placeholders, 10 );
}//BOOST_AUTO_TEST_CASE( JavaScriptPlaceholders )


/** The directory that was searched last is selected when the tool is opened again. */
BOOST_AUTO_TEST_CASE( BasePathIsRemembered )
{
  const TestDir dir;
  ToolSession session;

  SpecFileQueryWidget *tool = session.open_tool();
  QueryAccess::base_path( *tool )->setPath( dir.m_dir );
  session.close_tool( tool );
  BOOST_REQUIRE_EQUAL( UserPreferences::preferenceValue<string>( "SpecFileQueryPath", session.m_viewer ), dir.m_dir );

  tool = session.open_tool();
  BOOST_CHECK_EQUAL( QueryAccess::base_path( *tool )->path(), dir.m_dir );
  BOOST_CHECK_NE( QueryAccess::status_text( *tool ), "Not a valid base directory" );
  session.close_tool( tool );

  // A directory that does not exist any more, is not used
  UserPreferences::setPreferenceValue( "SpecFileQueryPath", dir.m_dir + "_not_there", session.m_viewer );
  tool = session.open_tool();
  BOOST_CHECK_EQUAL( QueryAccess::base_path( *tool )->path(), "" );
}//BOOST_AUTO_TEST_CASE( BasePathIsRemembered )


/** "filter duplicate files" is remembered, without having to change something else too. */
BOOST_AUTO_TEST_CASE( FilterDuplicatesIsRemembered )
{
  ToolSession session;
  UserPreferences::setPreferenceValue( "SpecFileQueryUnique", true, session.m_viewer );

  for( const bool filter : { false, true } )
  {
    SpecFileQueryWidget *tool = session.open_tool();
    Wt::WCheckBox * const cb = QueryAccess::filter_unique_cb( *tool );
    BOOST_CHECK_EQUAL( cb->isChecked(), !filter );
    cb->setChecked( filter );
    (filter ? cb->checked() : cb->unChecked()).emit();
    session.close_tool( tool );

    BOOST_CHECK_EQUAL( UserPreferences::preferenceValue<bool>( "SpecFileQueryUnique", session.m_viewer ), filter );
    tool = session.open_tool();
    BOOST_CHECK_EQUAL( QueryAccess::filter_unique( *tool ), filter );
    session.close_tool( tool );
    UserPreferences::setPreferenceValue( "SpecFileQueryUnique", filter, session.m_viewer );
  }//for( const bool filter : { false, true } )
}//BOOST_AUTO_TEST_CASE( FilterDuplicatesIsRemembered )


/** A maximum size over the largest value of the option (2048 MB) is no limit, also after opening the tool again. */
BOOST_AUTO_TEST_CASE( MaxSizeOverRange )
{
  ToolSession session;

  SpecFileQueryWidget *tool = session.open_tool();
  QueryAccess::max_size( *tool )->setValue( 5000 );
  QueryAccess::max_size( *tool )->valueChanged().emit( 5000 );
  session.close_tool( tool );

  tool = session.open_tool();
  const int megabytes = QueryAccess::max_size( *tool )->value();
  BOOST_CHECK_MESSAGE( (megabytes == 0) || (megabytes >= 2048), "5000 MB became " << megabytes << " MB" );
}//BOOST_AUTO_TEST_CASE( MaxSizeOverRange )


/** The descriptions of the conditions that are a choice are readable. */
BOOST_AUTO_TEST_CASE( ChoiceSummaries )
{
  const vector<pair<FileDataField,int>> conditions{
    {HasRIIDAnalysis, 0}, {HasRIIDAnalysis, 1}, {ContainedNuetronDetector, 0}, {ContainedNuetronDetector, 1},
    {ContainedDeviationPairs, 0}, {ContainedDeviationPairs, 1}, {HasGps, 0}, {HasGps, 1}, {SearchMode, 0}, {SearchMode, 1},
    {DetectionSystemType, static_cast<int>(SpecUtils::DetectorType::Falcon5000)},
    {EnergyCalibrationType, static_cast<int>(SpecUtils::EnergyCalType::Polynomial)}
  };
  for( const auto &[field, value] : conditions )
  {
    SpecTest condition;
    condition.set_discreet_test( field, value );
    const string summary = condition.summary(), name = to_string( field );
    BOOST_REQUIRE( SpecUtils::starts_with( summary, name.c_str() ) && (summary.size() > name.size()) );
    BOOST_CHECK_MESSAGE( !isalnum( static_cast<unsigned char>( summary[name.size()] ) ), "Words run together: '" << summary << "'" );
    BOOST_CHECK_MESSAGE( summary.find( "  " ) == string::npos, "Two spaces: '" << summary << "'" );
  }
}//BOOST_AUTO_TEST_CASE( ChoiceSummaries )


/** If a file can not be tested, as the regular expression is too complex for it, the user must be told. */
BOOST_AUTO_TEST_CASE( TooComplexRegex )
{
  // Boost gives up on this for most longer paths, whether or not they match; it is fine for short ones
  const string regex = ".*[/\\\\](\\w+_?)+\\.n42";
  SpecLogicTest regex_test;
  BOOST_REQUIRE_NO_THROW( regex_test = QueryAccess::queryFromJson( query_json( "Filename", "regex", regex ), {} ) );
  SpecFileInfoToQuery info;
  info.is_file = info.is_spectrum_file = true;
  info.file_path = "/data/a.n42";
  BOOST_CHECK( regex_test.test( info ) );

  const string dir = SpecUtils::temp_file_name( "file_query_regex", SpecUtils::temp_dir() );
  filesystem::create_directories( dir );
  write_n42( SpecUtils::append_path( dir, "20200101_Cs137_10cm_lead.n42" ), { 1024 }, 299.0f );
  write_n42( SpecUtils::append_path( dir, "20200101_Cs137_10cm_lead_shield.txt" ), { 1024 }, 298.0f );

  {//begin session
    ToolSession session;
    UserPreferences::setPreferenceValue( "SpecFileQueryFilter", false, session.m_viewer );
    SpecFileQueryWidget * const tool = session.open_tool();
    QueryAccess::base_path( *tool )->setPath( dir );

    for( const bool in_group : { false, true } )
    {
      nlohmann::json query = nlohmann::json::parse( query_json( "Filename", "regex", regex ) );
      if( in_group ) //with a condition that both files pass
      {
        query["condition"] = "OR";
        query["rules"].push_back( nlohmann::json::parse( query_json( "Spectrum live time", "less", "300 s" ) )["rules"][0] );
      }

      session.search( *tool, query.dump() );
      const int num_results = QueryAccess::results( *tool )->rowCount(), num_expected = (in_group ? 2 : 1);
      const string status = QueryAccess::status_text( *tool );
      const bool told = (status.find( " files could not be checked" ) != string::npos);
      BOOST_CHECK_MESSAGE( told || (num_results == num_expected),
                           (in_group ? "OR" : "Single condition") << ": " << num_results << " of the " << num_expected
                           << " matching files found, and told '" << status << "'" );
    }//for( const bool in_group : { false, true } )
  }//end session

  std::error_code ec;
  filesystem::remove_all( dir, ec );
}//BOOST_AUTO_TEST_CASE( TooComplexRegex )


/** With "filter duplicate files", a copy of a file must be found, if only the copy passes the conditions of the search. */
BOOST_AUTO_TEST_CASE( DuplicatesOfFilesNotPassing )
{
  const int num_files = 20;
  const string dir = SpecUtils::temp_file_name( "file_query_copies", SpecUtils::temp_dir() );
  filesystem::create_directories( dir );
  for( int i = 0; i < num_files; ++i )
  {
    const string name = "Cs137_" + std::to_string(i) + ".n42";
    write_n42( SpecUtils::append_path( dir, name ), { 1024 }, 100.0f + i );
    filesystem::copy_file( SpecUtils::append_path( dir, name ), SpecUtils::append_path( dir, "a_copy_" + std::to_string(i) + ".n42" ) );
  }

  {//begin session
    ToolSession session;
    UserPreferences::setPreferenceValue( "SpecFileQueryUnique", true, session.m_viewer );
    SpecFileQueryWidget * const tool = session.open_tool();
    QueryAccess::base_path( *tool )->setPath( dir );

    for( const string name : { "Cs137_", "a_copy_", ".n42" } )  //the last one is for all of them, so each file passes twice
    {
      session.search( *tool, query_json( "Filename", "contains", name ) );
      BOOST_CHECK_MESSAGE( QueryAccess::results( *tool )->rowCount() == num_files, "Found " << QueryAccess::results( *tool )->rowCount()
                           << " of the " << num_files << " different files with '" << name << "' in their name" );
    }
  }//end session

  std::error_code ec;
  filesystem::remove_all( dir, ec );
}//BOOST_AUTO_TEST_CASE( DuplicatesOfFilesNotPassing )


/** When a search is canceled, some files are still being tested; this must end well too. */
BOOST_AUTO_TEST_CASE( CancelSearch )
{
  const string datadir = command_line_arg( "--datadir=" );
  set_data_dir();

  const string dir = SpecUtils::temp_file_name( "file_query_cancel", SpecUtils::temp_dir() );
  filesystem::create_directories( dir );
  const string first_file = SpecUtils::append_path( dir, "0.n42" );
  write_n42( first_file, { 16384 }, 299.0f );
  for( int i = 1; i < 2000; ++i )
    filesystem::copy_file( first_file, SpecUtils::append_path( dir, to_string(i) + ".n42" ) );

  {//begin session
    Wt::Test::WTestEnvironment env( "", "", Wt::EntryPointType::Application );
    env.setAppRoot( SpecUtils::lexically_normalize_path( SpecUtils::append_path( datadir, ".." ) ) );
    InterSpecApp * const app = new InterSpecApp( env );  //owned by `env`
    auto update_lock = make_unique<Wt::WApplication::UpdateLock>( app );
    InterSpec * const viewer = app->viewer();
    BOOST_REQUIRE( viewer );
    UserPreferences::setPreferenceValue( "SpecFileQueryUnique", false, viewer );
    UserPreferences::setPreferenceValue( "SpecFileQueryCacheParse", false, viewer );
    SpecFileQueryWidget * const tool = app->root()->addNew<SpecFileQueryWidget>( viewer );
    QueryAccess::base_path( *tool )->setPath( dir );

    for( int i = 0; i < 5; ++i )
    {
      QueryAccess::search( *tool, query_json( "Spectrum live time", "less", "300s" ) );
      BOOST_CHECK( QueryAccess::searching( *tool ) );
      std::this_thread::sleep_for( std::chrono::milliseconds( 50 + 10*i ) );
      QueryAccess::cancel( *tool );
      for( size_t j = 0; (j < 1200) && QueryAccess::searching( *tool ); ++j )
      {
        update_lock.reset();
        env.endRequest();
        std::this_thread::sleep_for( std::chrono::milliseconds(50) );
        env.startRequest();
        update_lock = make_unique<Wt::WApplication::UpdateLock>( app );
      }
      BOOST_CHECK( !QueryAccess::searching( *tool ) );
      BOOST_CHECK_LT( QueryAccess::results( *tool )->rowCount(), 2000 );
    }

    update_lock.reset();
  }//end session

  std::error_code ec;
  filesystem::remove_all( dir, ec );
}//BOOST_AUTO_TEST_CASE( CancelSearch )


/** When the files that are still being tested are done after a search was canceled, the browser has to be told, without the
 user doing something else first. */
BOOST_AUTO_TEST_CASE( CanceledSearchIsShown )
{
  ToolSession session;
  SpecFileQueryWidget * const tool = session.open_tool();

  // Wt gives a warning when an update for the browser is asked for while these are not enabled, which is what is looked for
  while( session.m_app->updatesEnabled() )
    session.m_app->enableUpdates( false );
  const auto asks_for_update = [&]( const bool canceled ) -> bool {
    stringstream log;
    Wt::WServer::instance()->logger().setStream( log );
    QueryAccess::finish( *tool, canceled );
    Wt::WServer::instance()->logger().setStream( cerr );
    return SpecUtils::contains( log.str(), "triggerUpdate()" );
  };

  BOOST_CHECK( asks_for_update( false ) );
  BOOST_CHECK( asks_for_update( true ) );
  BOOST_CHECK( !QueryAccess::searching( *tool ) );
  BOOST_CHECK_EQUAL( QueryAccess::status_text( *tool ), "Search Canceled" );
}//BOOST_AUTO_TEST_CASE( CanceledSearchIsShown )
