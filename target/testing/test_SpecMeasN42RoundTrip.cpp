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
#include <array>
#include <cmath>
#include <deque>
#include <tuple>
#include <chrono>
#include <limits>
#include <memory>
#include <string>
#include <vector>
#include <fstream>
#include <sstream>
#include <iostream>
#include <algorithm>

#define BOOST_TEST_MODULE SpecMeasN42RoundTrip_suite
#include <boost/test/included/unit_test.hpp>

#include "rapidxml/rapidxml.hpp"
#include "rapidxml/rapidxml_print.hpp"

#include "SpecUtils/SpecFile.h"
#include "SpecUtils/Filesystem.h"
#include "SpecUtils/StringAlgo.h"
#include "SpecUtils/RapidXmlUtils.hpp"
#include "SpecUtils/EnergyCalibration.h"

#include "InterSpec/PeakDef.h"
#include "InterSpec/SpecMeas.h"
#include "InterSpec/InterSpec.h"
#include "InterSpec/InterSpecUser.h"
#include "InterSpec/ReactionGamma.h"
#include "InterSpec/DecayDataBaseServer.h"

#if( USE_LLM_INTERFACE )
#include "InterSpec/LlmConversationHistory.h"
#endif

/* Checks that the sample numbers of a file InterSpec writes to N42-2012 survive being read back in,
 along with everything InterSpec keys by sample number (peaks, auto-search peaks, displayed samples,
 LLM conversations).  Search-mode / portal files whose first sample is a long background are the
 interesting case: SpecUtils writes their <RadMeasurement> ids positionally ("Background",
 "Survey<i>"), which used to shift every sample number down by one on reload.
 */

using namespace std;
using namespace boost::unit_test;

std::string g_test_file_dir;
std::string g_data_dir;


void set_data_dir()
{
  static bool s_have_set = false;
  if( s_have_set )
    return;

  s_have_set = true;

  const int argc = boost::unit_test::framework::master_test_suite().argc;
  char ** const argv = boost::unit_test::framework::master_test_suite().argv;

  for( int i = 1; i < argc; ++i )
  {
    const string arg = argv[i];
    if( SpecUtils::istarts_with( arg, "--datadir=" ) )
      g_data_dir = arg.substr( 10 );

    if( SpecUtils::istarts_with( arg, "--testfiledir=" ) )
      g_test_file_dir = arg.substr( 14 );
  }

  SpecUtils::ireplace_all( g_data_dir, "%20", " " );
  SpecUtils::ireplace_all( g_test_file_dir, "%20", " " );

  if( g_data_dir.empty() )
  {
    for( const char *d : { "data", "../data", "../../data", "../../../data" } )
    {
      if( SpecUtils::is_file( SpecUtils::append_path(d, "sandia.decay.xml") ) )
      {
        g_data_dir = d;
        break;
      }
    }
  }//if( g_data_dir.empty() )

  if( g_test_file_dir.empty() )
  {
    for( const char *d : { "test_data", "../test_data", "target/testing/test_data",
                           "../target/testing/test_data", "../../target/testing/test_data" } )
    {
      if( SpecUtils::is_directory(d) )
      {
        g_test_file_dir = d;
        break;
      }
    }
  }//if( g_test_file_dir.empty() )

  if( g_data_dir.empty() )
    throw runtime_error( "Could not find data directory" );

  if( g_test_file_dir.empty() )
    throw runtime_error( "Could not find test file directory" );

  DecayDataBaseServer::setDecayXmlFile( SpecUtils::append_path(g_data_dir, "sandia.decay.xml") );
  InterSpec::setStaticDataDirectory( g_data_dir );
}//void set_data_dir()


namespace
{
const SpecUtils::SourceType sm_fore = SpecUtils::SourceType::Foreground;
const SpecUtils::SourceType sm_back = SpecUtils::SourceType::Background;


/** One sample of a synthetic file. */
struct SynthSample
{
  int sample_number;
  SpecUtils::SourceType source_type;
  float real_time;
};//struct SynthSample


/** Search-mode layout: a 300 s background, then `num_fore` 4 s foreground samples, numbered by
 `sample_numbers` (background first).
 */
vector<SynthSample> search_mode_layout( const vector<int> &sample_numbers, const float fore_real_time = 4.0f )
{
  vector<SynthSample> samples;
  for( size_t i = 0; i < sample_numbers.size(); ++i )
    samples.push_back( SynthSample{ sample_numbers[i], (i ? sm_fore : sm_back), (i ? fore_real_time : 300.0f) } );
  return samples;
}


vector<int> range_inclusive( const int first, const int last )
{
  vector<int> answer;
  for( int i = first; i <= last; ++i )
    answer.push_back( i );
  return answer;
}


/** Creates a SpecMeas from the sample descriptions: 512 channels at 3 keV/channel, a flat
 continuum whose level is unique to each sample (so each sample can be told apart by its gamma
 sum), and a Cs-137-like bump at 661.7 keV on the sixth record only.  The second detector, if
 any, also has neutron counts, so neutron <GrossCounts> ids get written.
 */
shared_ptr<SpecMeas> create_file( const vector<SynthSample> &samples, const size_t num_dets = 1 )
{
  const size_t nchannel = 512;
  auto cal = make_shared<SpecUtils::EnergyCalibration>();
  cal->set_polynomial( nchannel, {0.0f, 3.0f}, {} );

  const SpecUtils::time_point_t start = chrono::time_point_cast<chrono::microseconds>(
                                         chrono::system_clock::from_time_t( 1760000000 ) );
  double elapsed = 0.0;

  auto meas = make_shared<SpecMeas>();
  for( size_t index = 0; index < samples.size(); ++index )
  {
    const SynthSample &sample = samples[index];
    for( size_t det = 0; det < num_dets; ++det )
    {
      auto counts = make_shared<vector<float>>( nchannel, static_cast<float>(1 + index + 20*det) );
      if( index == 5 )
      {
        for( size_t ch = 210; ch < 232; ++ch )
        {
          const double x = (ch + 0.5) - 220.57;
          (*counts)[ch] += static_cast<float>( std::round( 2000.0 * std::exp( -0.5*x*x/4.0 ) ) );
        }
      }//if( the "Cs-137" record )

      auto m = make_shared<SpecUtils::Measurement>();
      m->set_gamma_counts( counts, 0.98f*sample.real_time, sample.real_time );
      m->set_energy_calibration( cal );
      m->set_sample_number( sample.sample_number );
      m->set_detector_name( "Aa" + std::to_string(det + 1) );
      m->set_source_type( sample.source_type );
      m->set_start_time( start + chrono::microseconds( static_cast<int64_t>(1.0E6*elapsed) ) );
      if( det == 1 )
        m->set_neutron_counts( { static_cast<float>(3 + index) }, 0.98f*sample.real_time );
      meas->add_measurement( m, false );
    }//for( loop over detectors )

    elapsed += sample.real_time;
  }//for( loop over samples )

  meas->cleanup_after_load( SpecUtils::SpecFile::DontChangeOrReorderSamples );

  return meas;
}//create_file(...)


deque<shared_ptr<const PeakDef>> make_peaks( const double mean, const double amplitude )
{
  auto cont = make_shared<PeakContinuum>();
  cont->setType( PeakContinuum::OffsetType::Linear );
  cont->setRange( mean - 30.0, mean + 30.0 );

  auto peak = make_shared<PeakDef>( mean, 6.0, amplitude );
  peak->setContinuum( cont );

  return deque<shared_ptr<const PeakDef>>{ peak };
}//make_peaks(...)


#if( USE_LLM_INTERFACE )
/** A one-conversation LLM history, whose question is `question`. */
shared_ptr<vector<shared_ptr<LlmInteraction>>> make_history( const string &question )
{
  LlmConversationHistory history;
  history.addUserMessageToMainConversation( question );
  return make_shared<vector<shared_ptr<LlmInteraction>>>( history.getConversations() );
}


/** Checks the LLM conversations stored under `key` are the same in both files. */
void check_history( const SpecMeas &orig, const SpecMeas &reloaded, const set<int> &key, const string &label )
{
  const string key_str = "{" + SpecUtils::sequencesToBriefString( key ) + "}";
  const shared_ptr<vector<shared_ptr<LlmInteraction>>> before = orig.llmConversationHistory( key );
  const shared_ptr<vector<shared_ptr<LlmInteraction>>> after = reloaded.llmConversationHistory( key );
  BOOST_REQUIRE_MESSAGE( before && !before->empty(), label << ": no LLM history on " << key_str << " to start with" );
  BOOST_REQUIRE_MESSAGE( after, label << ": LLM history on " << key_str << " was lost" );
  BOOST_REQUIRE_EQUAL( before->size(), after->size() );

  for( size_t i = 0; i < before->size(); ++i )
  {
    const LlmInteraction &lhs = *(*before)[i];
    const LlmInteraction &rhs = *(*after)[i];
    BOOST_CHECK_EQUAL( lhs.conversationId, rhs.conversationId );
    BOOST_REQUIRE( !lhs.responses.empty() && !rhs.responses.empty() );

    const LlmInteractionInitialRequest * const lhs_request
                  = dynamic_cast<const LlmInteractionInitialRequest *>( lhs.responses.front().get() );
    const LlmInteractionInitialRequest * const rhs_request
                  = dynamic_cast<const LlmInteractionInitialRequest *>( rhs.responses.front().get() );
    BOOST_REQUIRE( lhs_request && rhs_request );
    BOOST_CHECK_EQUAL( lhs_request->content(), rhs_request->content() );
  }//for( loop over conversations )
}//check_history(...)


/** Whether any of the file's parse warnings are about the LLM conversation history. */
bool has_llm_history_warning( const SpecMeas &meas )
{
  for( const string &warning : meas.parse_warnings() )
  {
    if( SpecUtils::icontains( warning, "LLM conversation" ) )
      return true;
  }
  return false;
}//has_llm_history_warning(...)
#endif //#if( USE_LLM_INTERFACE )


/** Attaches state to `meas`: user peaks on `single` and on `summed`, auto-search peaks on
 `single`, `summed` as the displayed foreground, and an LLM conversation on `single`.  The peak
 amplitudes identify which set they were put on.
 */
void add_state( const shared_ptr<SpecMeas> &meas, const set<int> &single, const set<int> &summed )
{
  meas->setPeaks( make_peaks( 661.7, 1000.0 ), single );
  meas->setPeaks( make_peaks( 661.7, 2000.0 ), summed );
  meas->setAutomatedSearchPeaks( single, make_shared<deque<shared_ptr<const PeakDef>>>( make_peaks( 661.7, 3000.0 ) ) );
  meas->displayedSpectrumChangedCallback( SpecUtils::SpectrumType::Foreground, meas, summed, meas->detector_names() );

#if( USE_LLM_INTERFACE )
  meas->setLlmConversationHistory( single,
                     make_history( "What is in sample " + SpecUtils::sequencesToBriefString(single) + "?" ) );
#endif
}//add_state(...)


/** Sample number -> (gamma sum, neutron sum, source type) - what identifies each time slice. */
struct SampleFingerprint
{
  double gamma_sum = 0.0;
  double neutron_sum = 0.0;
  int source_type = -1;

  bool operator==( const SampleFingerprint &rhs ) const
  {
    return (fabs(gamma_sum - rhs.gamma_sum) < 1.0E-6*std::max(1.0, gamma_sum))
           && (fabs(neutron_sum - rhs.neutron_sum) < 1.0E-6*std::max(1.0, neutron_sum))
           && (source_type == rhs.source_type);
  }
};//struct SampleFingerprint


std::ostream &operator<<( std::ostream &os, const SampleFingerprint &f )
{
  return os << "{gamma=" << f.gamma_sum << ", neut=" << f.neutron_sum << ", type=" << f.source_type << "}";
}


map<int,SampleFingerprint> fingerprints( const SpecUtils::SpecFile &spec )
{
  map<int,SampleFingerprint> answer;
  for( const shared_ptr<const SpecUtils::Measurement> &m : spec.measurements() )
  {
    SampleFingerprint &f = answer[m->sample_number()];
    f.gamma_sum += m->gamma_count_sum();
    f.neutron_sum += m->neutron_counts_sum();
    f.source_type = std::max( f.source_type, static_cast<int>(m->source_type()) );
  }
  return answer;
}//fingerprints(...)


void check_same_samples( const SpecUtils::SpecFile &orig, const SpecUtils::SpecFile &reloaded, const string &label )
{
  BOOST_CHECK_MESSAGE( orig.sample_numbers() == reloaded.sample_numbers(),
                       label << ": sample numbers changed from {"
                       << SpecUtils::sequencesToBriefString(orig.sample_numbers()) << "} to {"
                       << SpecUtils::sequencesToBriefString(reloaded.sample_numbers()) << "}" );

  const map<int,SampleFingerprint> before = fingerprints( orig ), after = fingerprints( reloaded );
  for( const auto &sample_fp : before )
  {
    const auto pos = after.find( sample_fp.first );
    BOOST_CHECK_MESSAGE( (pos != end(after)) && (pos->second == sample_fp.second),
                         label << ": sample " << sample_fp.first << " was " << sample_fp.second
                         << " but after reload is "
                         << ((pos == end(after)) ? string("missing") : [&pos](){
                              stringstream s; s << pos->second; return s.str(); }()) );
  }
}//check_same_samples(...)


/** Amplitudes of the peaks stored for each sample-number set. */
map<set<int>,vector<double>> peak_amplitudes( const SpecMeas &meas, const bool auto_search )
{
  map<set<int>,vector<double>> answer;
  const set<set<int>> sample_sets = auto_search ? meas.sampleNumsWithAutomatedSearchPeaks()
                                                : meas.sampleNumsWithPeaks();
  for( const set<int> &samples : sample_sets )
  {
    const shared_ptr<const SpecMeas::PeakDeque> peaks = auto_search ? meas.automatedSearchPeaks( samples )
                                                                    : meas.peaks( samples );
    vector<double> &amps = answer[samples];
    if( peaks )
    {
      for( const shared_ptr<const PeakDef> &p : *peaks )
        amps.push_back( p->amplitude() );
    }
  }//for( loop over sample sets )

  return answer;
}//peak_amplitudes(...)


void check_same_state( const SpecMeas &orig, const SpecMeas &reloaded, const string &label )
{
  BOOST_CHECK_MESSAGE( peak_amplitudes( orig, false ) == peak_amplitudes( reloaded, false ),
                       label << ": user peaks are not on the same sample numbers after reload" );
  BOOST_CHECK_MESSAGE( peak_amplitudes( orig, true ) == peak_amplitudes( reloaded, true ),
                       label << ": auto-search peaks are not on the same sample numbers after reload" );
  BOOST_CHECK_MESSAGE( orig.displayedSampleNumbers() == reloaded.displayedSampleNumbers(),
                       label << ": displayed samples were {"
                       << SpecUtils::sequencesToBriefString(orig.displayedSampleNumbers()) << "}, after reload {"
                       << SpecUtils::sequencesToBriefString(reloaded.displayedSampleNumbers()) << "}" );
#if( USE_LLM_INTERFACE )
  BOOST_CHECK_MESSAGE( orig.sampleNumsWithLlmHistory() == reloaded.sampleNumsWithLlmHistory(),
                       label << ": LLM history is not on the same sample numbers after reload" );
#endif
}//check_same_state(...)


string write_n42( const SpecMeas &meas )
{
  stringstream strm;
  BOOST_REQUIRE( meas.write_2012_N42( strm ) );
  return strm.str();
}


shared_ptr<SpecMeas> load_n42( string data )
{
  auto meas = make_shared<SpecMeas>();
  BOOST_REQUIRE( !data.empty() );
  BOOST_REQUIRE( meas->load_N42_from_data( &data[0], &data[0] + data.size() ) );
  return meas;
}


/** The "id" attributes of the given element, in document order, anywhere in the document. */
vector<string> ids_of( const string &xml, const string &element )
{
  vector<string> answer;
  const string tag = "<" + element + " ";
  for( size_t pos = xml.find( tag ); pos != string::npos; pos = xml.find( tag, pos + 1 ) )
  {
    const size_t end_pos = xml.find( '>', pos );
    const size_t id_pos = xml.find( " id=\"", pos );
    if( (id_pos == string::npos) || (id_pos > end_pos) )
      continue;
    const size_t value_start = id_pos + 5;
    answer.push_back( xml.substr( value_start, xml.find( '"', value_start ) - value_start ) );
  }
  return answer;
}//ids_of(...)


/** Writes, reloads and compares a file and its state; returns the written XML. */
string check_round_trip( const shared_ptr<SpecMeas> &meas, const string &label )
{
  const string xml = write_n42( *meas );
  const shared_ptr<SpecMeas> reloaded = load_n42( xml );
  check_same_samples( *meas, *reloaded, label );
  check_same_state( *meas, *reloaded, label );
  return xml;
}//check_round_trip(...)


/** The legacy fixture: written by the N42 writer from before sample numbers were preserved for
 search-mode files (positional Spectrum ids, no <AllSampleNumbers>).  Created by this test if
 missing, so it must be (re)created by running this test against the old code; the test checks it
 really has the old form.
 */
string legacy_fixture_path()
{
  set_data_dir();
  const string dir = SpecUtils::append_path( g_test_file_dir, "SpecMeasN42RoundTrip" );
  if( !SpecUtils::is_directory(dir) )
    BOOST_REQUIRE_EQUAL( SpecUtils::create_directory(dir), 1 );
  return SpecUtils::append_path( dir, "legacy_v2_search_bg_peaks.n42" );
}


shared_ptr<SpecMeas> legacy_fixture_source()
{
  shared_ptr<SpecMeas> meas = create_file( search_mode_layout( range_inclusive( 1, 11 ) ) );
  add_state( meas, {6}, {2,3,4,5,6,7,8,9,10,11} );
  return meas;
}


string read_file( const string &path )
{
  ifstream input( path.c_str(), ios::binary );
  BOOST_REQUIRE_MESSAGE( input.is_open(), "Could not open " << path );
  stringstream strm;
  strm << input.rdbuf();
  return strm.str();
}
/** A stand-in tool state: a document whose root node is named `name`, with value `tag`. */
unique_ptr<rapidxml::xml_document<char>> make_tool_doc( const string &tag, const char *name = "ShieldingSourceFit" )
{
  auto doc = make_unique<rapidxml::xml_document<char>>();
  rapidxml::xml_node<char> *node = doc->allocate_node( rapidxml::node_element, name, doc->allocate_string( tag.c_str() ) );
  doc->append_node( node );
  return doc;
}


/** The tag `make_tool_doc` gave the document, or "" if none. */
string tool_doc_tag( const SampleKeyedToolStates::DocPtr &doc )
{
  return (doc && doc->first_node()) ? SpecUtils::xml_value_str( doc->first_node() ) : string();
}


/** The keys of the tool states, most recently used first. */
vector<set<int>> tool_state_keys( const SampleKeyedToolStates &states )
{
  vector<set<int>> keys;
  for( const SampleKeyedToolStates::Entry &entry : states.entries() )
    keys.push_back( entry.samples );
  return keys;
}

}//namespace


BOOST_AUTO_TEST_CASE( SearchModeLeadingBackgroundFromOne )
{
  set_data_dir();

  // Make sure the legacy fixture exists before anything else (see `legacy_fixture_path()`).
  const string legacy_path = legacy_fixture_path();
  if( !SpecUtils::is_file( legacy_path ) )
  {
    ofstream out( legacy_path.c_str(), ios::binary );
    BOOST_REQUIRE( out.is_open() );
    BOOST_REQUIRE( legacy_fixture_source()->write_2012_N42( out ) );
  }

  const shared_ptr<SpecMeas> meas = create_file( search_mode_layout( range_inclusive( 1, 11 ) ) );
  BOOST_REQUIRE( meas->passthrough() );
  add_state( meas, {6}, {2,3,4,5,6,7,8,9,10,11} );

  const string xml = check_round_trip( meas, "search-mode 1..11" );

  // The RadMeasurement ids GADRAS relies on are unchanged...
  vector<string> expected_meas_ids{ "Background" };
  for( int i = 1; i <= 10; ++i )
    expected_meas_ids.push_back( "Survey" + std::to_string(i) );
  const vector<string> meas_ids = ids_of( xml, "RadMeasurement" );
  BOOST_CHECK_EQUAL_COLLECTIONS( begin(expected_meas_ids), end(expected_meas_ids),
                                 begin(meas_ids), end(meas_ids) );

  // ... but the Spectrum ids carry the real sample numbers.
  vector<string> expected_spec_ids;
  for( int i = 1; i <= 11; ++i )
    expected_spec_ids.push_back( "Sample" + std::to_string(i) + "Det0Spectrum" );
  const vector<string> spec_ids = ids_of( xml, "Spectrum" );
  BOOST_CHECK_EQUAL_COLLECTIONS( begin(expected_spec_ids), end(expected_spec_ids),
                                 begin(spec_ids), end(spec_ids) );
}//BOOST_AUTO_TEST_CASE( SearchModeLeadingBackgroundFromOne )


BOOST_AUTO_TEST_CASE( SearchModeOtherNumberings )
{
  set_data_dir();

  {// Numbered from 5
    const shared_ptr<SpecMeas> meas = create_file( search_mode_layout( range_inclusive( 5, 15 ) ) );
    BOOST_REQUIRE( meas->passthrough() );
    add_state( meas, {10}, {6,7,8,9,10,11,12,13,14,15} );
    check_round_trip( meas, "search-mode 5..15" );
  }

  {// Gaps in the numbering
    const shared_ptr<SpecMeas> meas = create_file( search_mode_layout( {1, 2, 3, 4, 7, 8, 9, 10, 12, 13, 14} ) );
    BOOST_REQUIRE( meas->passthrough() );
    add_state( meas, {8}, {2,3,4,7,8,9,10,12,13,14} );
    check_round_trip( meas, "search-mode with gaps" );
  }

  {// Two detectors, the second with neutrons (exercises the neutron <GrossCounts> ids)
    const shared_ptr<SpecMeas> meas = create_file( search_mode_layout( range_inclusive( 1, 11 ) ), 2 );
    BOOST_REQUIRE( meas->passthrough() );
    add_state( meas, {6}, {2,3,4,5,6,7,8,9,10,11} );
    check_round_trip( meas, "search-mode 2 detectors with neutrons" );
  }
}//BOOST_AUTO_TEST_CASE( SearchModeOtherNumberings )


BOOST_AUTO_TEST_CASE( NotSearchModeControl )
{
  set_data_dir();

  // Same layout with 60 s samples, so not search-mode: always round-tripped correctly.
  const shared_ptr<SpecMeas> meas = create_file( search_mode_layout( range_inclusive( 1, 11 ), 60.0f ) );
  BOOST_REQUIRE( !meas->passthrough() );
  add_state( meas, {6}, {2,3,4,5,6,7,8,9,10,11} );
  const string xml = check_round_trip( meas, "60 s samples" );

  const vector<string> meas_ids = ids_of( xml, "RadMeasurement" );
  BOOST_REQUIRE( !meas_ids.empty() );
  BOOST_CHECK_EQUAL( meas_ids.front(), "Sample1" );
}//BOOST_AUTO_TEST_CASE( NotSearchModeControl )


BOOST_AUTO_TEST_CASE( LegacyFileFromBeforeFix )
{
  set_data_dir();

  const string legacy_path = legacy_fixture_path();
  BOOST_REQUIRE_MESSAGE( SpecUtils::is_file( legacy_path ),
                         "Missing " << legacy_path << " - run SearchModeLeadingBackgroundFromOne first" );

  const string xml = read_file( legacy_path );

  // Make sure the fixture really was written by the old writer.
  const vector<string> spec_ids = ids_of( xml, "Spectrum" );
  BOOST_REQUIRE( !spec_ids.empty() );
  BOOST_REQUIRE_MESSAGE( spec_ids.front() == "BackgroundDet0Spectrum",
                         "Fixture does not have the old positional Spectrum ids; delete it and"
                         " re-create it by running this test against the old code" );
  BOOST_REQUIRE( xml.find( "<AllSampleNumbers>" ) == string::npos );

  const shared_ptr<SpecMeas> orig = legacy_fixture_source();
  const shared_ptr<SpecMeas> reloaded = load_n42( xml );
  check_same_samples( *orig, *reloaded, "legacy fixture" );
  check_same_state( *orig, *reloaded, "legacy fixture" );
}//BOOST_AUTO_TEST_CASE( LegacyFileFromBeforeFix )


BOOST_AUTO_TEST_CASE( StoredSampleNumbersReconcile )
{
  set_data_dir();

  const shared_ptr<SpecMeas> meas = create_file( search_mode_layout( range_inclusive( 1, 11 ) ) );
  add_state( meas, {6}, {2,3,4,5,6,7,8,9,10,11} );
  const string xml = write_n42( *meas );
  BOOST_REQUIRE( xml.find( "<AllSampleNumbers>1 2 3 4 5 6 7 8 9 10 11</AllSampleNumbers>" ) != string::npos );

  // Put the old positional Spectrum ids back, as if SpecUtils changed its naming: the
  //  <AllSampleNumbers> InterSpec stores must still restore the original numbers.
  {
    string positional = xml;
    SpecUtils::ireplace_all( positional, "id=\"Sample1Det0Spectrum\"", "id=\"BackgroundDet0Spectrum\"" );
    for( int i = 2; i <= 11; ++i )
      SpecUtils::ireplace_all( positional, ("id=\"Sample" + std::to_string(i) + "Det0Spectrum\"").c_str(),
                               ("id=\"Survey" + std::to_string(i - 1) + "Det0Spectrum\"").c_str() );
    BOOST_REQUIRE( positional != xml );

    const shared_ptr<SpecMeas> reloaded = load_n42( positional );
    check_same_samples( *meas, *reloaded, "positional ids + AllSampleNumbers" );
    check_same_state( *meas, *reloaded, "positional ids + AllSampleNumbers" );
  }

  // Same, but also drop <AllSampleNumbers> and mark it as the previous version: the legacy
  //  handling must kick in.
  {
    string legacy = xml;
    SpecUtils::ireplace_all( legacy, "id=\"Sample1Det0Spectrum\"", "id=\"BackgroundDet0Spectrum\"" );
    for( int i = 2; i <= 11; ++i )
      SpecUtils::ireplace_all( legacy, ("id=\"Sample" + std::to_string(i) + "Det0Spectrum\"").c_str(),
                               ("id=\"Survey" + std::to_string(i - 1) + "Det0Spectrum\"").c_str() );
    SpecUtils::ireplace_all( legacy, "<AllSampleNumbers>1 2 3 4 5 6 7 8 9 10 11</AllSampleNumbers>", "" );
    BOOST_REQUIRE( legacy.find( "<AllSampleNumbers>" ) == string::npos );

    const shared_ptr<SpecMeas> reloaded = load_n42( legacy );
    check_same_samples( *meas, *reloaded, "synthesized legacy" );
    check_same_state( *meas, *reloaded, "synthesized legacy" );
  }

  // A stored list that can't be matched up: keep what was parsed, and warn.
  {
    string mismatched = xml;
    SpecUtils::ireplace_all( mismatched, "<AllSampleNumbers>1 2 3", "<AllSampleNumbers>0 1 2 3" );
    const shared_ptr<SpecMeas> reloaded = load_n42( mismatched );
    BOOST_CHECK( reloaded->sample_numbers() == meas->sample_numbers() );

    bool warned = false;
    for( const string &warning : reloaded->parse_warnings() )
      warned |= SpecUtils::icontains( warning, "sample numbers" );
    BOOST_CHECK_MESSAGE( warned, "No parse warning for mismatched <AllSampleNumbers>" );
  }
}//BOOST_AUTO_TEST_CASE( StoredSampleNumbersReconcile )


BOOST_AUTO_TEST_CASE( ChangeSampleNumbersRemapsState )
{
  set_data_dir();

  const shared_ptr<SpecMeas> meas = create_file( search_mode_layout( range_inclusive( 1, 11 ) ) );
  add_state( meas, {6}, {2,3,4,5,6,7,8,9,10,11} );

  // Shift every sample up by 10 (overlapping from/to ranges are fine).
  vector<pair<int,int>> from_to;
  for( const int sample : meas->sample_numbers() )
    from_to.emplace_back( sample, sample + 10 );
  meas->change_sample_numbers( from_to );

  BOOST_CHECK( meas->sample_numbers() == set<int>( {11,12,13,14,15,16,17,18,19,20,21} ) );
  BOOST_CHECK( meas->sampleNumsWithPeaks() == set<set<int>>( { {16}, {12,13,14,15,16,17,18,19,20,21} } ) );
  BOOST_CHECK( meas->sampleNumsWithAutomatedSearchPeaks() == set<set<int>>( { {16} } ) );
  BOOST_CHECK( meas->displayedSampleNumbers() == set<int>( {12,13,14,15,16,17,18,19,20,21} ) );
#if( USE_LLM_INTERFACE )
  BOOST_CHECK( meas->sampleNumsWithLlmHistory() == set<set<int>>( { {16} } ) );
#endif
}//BOOST_AUTO_TEST_CASE( ChangeSampleNumbersRemapsState )


#if( USE_LLM_INTERFACE )
/* For search-mode data the LLM Assistant keys its conversation by the empty set of sample numbers (so
 it persists as the user changes the time range), which is written as <LlmConversationHistory samples="">.
 */
BOOST_AUTO_TEST_CASE( SearchModeConversationKeyedByEmptySet )
{
  set_data_dir();

  const set<int> search_mode_key;

  {// As the app writes it: the only conversation is on the empty set
    const shared_ptr<SpecMeas> meas = create_file( search_mode_layout( range_inclusive( 1, 11 ) ) );
    BOOST_REQUIRE( meas->passthrough() );
    meas->setLlmConversationHistory( search_mode_key, make_history( "What is in this search?" ) );

    const string xml = write_n42( *meas );
    BOOST_CHECK( xml.find( "<LlmConversationHistory samples=\"\">" ) != string::npos );

    const shared_ptr<SpecMeas> reloaded = load_n42( xml );
    BOOST_REQUIRE( reloaded->passthrough() );
    BOOST_CHECK( !has_llm_history_warning( *reloaded ) );
    BOOST_CHECK( reloaded->sampleNumsWithLlmHistory() == set<set<int>>{ search_mode_key } );
    check_history( *meas, *reloaded, search_mode_key, "search-mode conversation" );

#if( PERFORM_DEVELOPER_CHECKS )
    // The developer check compares conversations by content, so accepts a file read back in.
    try
    {
      SpecMeas::equalEnough( *meas, *reloaded );
    }catch( std::exception &e )
    {
      BOOST_ERROR( "SpecMeas::equalEnough rejected the reloaded file: " << e.what() );
    }
#endif

    // The stream reader, which app states saved in the database are read back with.
    {
      const shared_ptr<SpecMeas> from_stream = make_shared<SpecMeas>();
      stringstream strm( xml );
      BOOST_REQUIRE( from_stream->load_from_N42( strm ) );
      check_history( *meas, *from_stream, search_mode_key, "search-mode conversation, from stream" );
    }

    // And it stays put when the reloaded file is saved again.
    const shared_ptr<SpecMeas> reloaded_twice = load_n42( write_n42( *reloaded ) );
    check_history( *meas, *reloaded_twice, search_mode_key, "search-mode conversation, saved twice" );
  }

  {// Alongside a conversation keyed by sample numbers
    const shared_ptr<SpecMeas> meas = create_file( search_mode_layout( range_inclusive( 1, 11 ) ) );
    BOOST_REQUIRE( meas->passthrough() );
    add_state( meas, {6}, {2,3,4,5,6,7,8,9,10,11} );
    meas->setLlmConversationHistory( search_mode_key, make_history( "What is in this search?" ) );

    const shared_ptr<SpecMeas> reloaded = load_n42( check_round_trip( meas, "search-mode, both conversation keys" ) );
    BOOST_CHECK( reloaded->sampleNumsWithLlmHistory() == set<set<int>>( { search_mode_key, {6} } ) );
    check_history( *meas, *reloaded, search_mode_key, "both conversation keys, empty set" );
    check_history( *meas, *reloaded, {6}, "both conversation keys, sample 6" );
  }
}//BOOST_AUTO_TEST_CASE( SearchModeConversationKeyedByEmptySet )


/* A missing or garbled `samples` attribute is still skipped (with a warning), rather than being taken
 as the search-mode (empty set) key.
 */
BOOST_AUTO_TEST_CASE( MalformedLlmHistorySamplesSkipped )
{
  set_data_dir();

  const shared_ptr<SpecMeas> meas = create_file( search_mode_layout( range_inclusive( 1, 11 ) ) );
  meas->setLlmConversationHistory( set<int>{}, make_history( "What is in this search?" ) );
  const string xml = write_n42( *meas );
  const string written_tag = "<LlmConversationHistory samples=\"\">";
  BOOST_REQUIRE( xml.find( written_tag ) != string::npos );

  const vector<string> replacements{ "<LlmConversationHistory>",
                                     "<LlmConversationHistory samples=\"abc\">",
                                     "<LlmConversationHistory samples=\"6 x\">" };
  for( const string &replacement : replacements )
  {
    string garbled = xml;
    SpecUtils::ireplace_all( garbled, written_tag.c_str(), replacement.c_str() );
    BOOST_REQUIRE( garbled != xml );

    const shared_ptr<SpecMeas> reloaded = load_n42( garbled );
    BOOST_CHECK_MESSAGE( reloaded->sampleNumsWithLlmHistory().empty(), "History with " << replacement << " was not skipped" );
    BOOST_CHECK_MESSAGE( has_llm_history_warning( *reloaded ), "No parse warning for " << replacement );
  }
}//BOOST_AUTO_TEST_CASE( MalformedLlmHistorySamplesSkipped )
#endif //#if( USE_LLM_INTERFACE )


BOOST_AUTO_TEST_CASE( RealFilesRoundTrip )
{
  set_data_dir();

  string data_dir = g_data_dir;
  BOOST_REQUIRE( SpecUtils::make_canonical_path( data_dir ) );
  const string repo_root = SpecUtils::parent_path( data_dir );
  vector<string> files{ SpecUtils::append_path( repo_root, "example_spectra/passthrough.n42" ) };
  const string time_history_dir = SpecUtils::append_path( g_test_file_dir, "llm_time_history" );
  for( const string &f : SpecUtils::recursive_ls( time_history_dir ) )
    files.push_back( f );

  BOOST_REQUIRE( files.size() > 1 );

  for( const string &path : files )
  {
    BOOST_TEST_MESSAGE( "Round-tripping " << path );
    auto meas = make_shared<SpecMeas>();
    BOOST_REQUIRE_MESSAGE( meas->load_file( path, SpecUtils::ParserType::Auto, path ), "Failed to load " << path );

    const set<int> &samples = meas->sample_numbers();
    BOOST_REQUIRE( !samples.empty() );
    const int middle = *std::next( begin(samples), samples.size()/2 );
    add_state( meas, {middle}, samples );

    check_round_trip( meas, SpecUtils::filename(path) );
  }//for( const string &path : files )
}//BOOST_AUTO_TEST_CASE( RealFilesRoundTrip )


/* Tool states (Activity/Shielding, Isotopics) are kept per foreground sample-number set, most
 recently used first; samples without one of their own inherit the most recently used one.
 */
BOOST_AUTO_TEST_CASE( ToolStateContainerSemantics )
{
  SampleKeyedToolStates states;
  BOOST_CHECK( !states.mostRecent() );

  // The legacy un-keyed state is only there to inherit from...
  BOOST_CHECK( states.set( {}, make_tool_doc( "legacy" ) ) );
  bool is_exact = true;
  BOOST_CHECK_EQUAL( tool_doc_tag( states.forSamples( {3}, &is_exact ) ), "legacy" );
  BOOST_CHECK( !is_exact );

  // ...and goes away as soon as a state is saved for actual sample numbers.
  BOOST_CHECK( states.set( {1}, make_tool_doc( "one" ) ) );
  BOOST_CHECK( tool_state_keys( states ) == vector<set<int>>( { {1} } ) );

  BOOST_CHECK( states.set( {2,3}, make_tool_doc( "two-three" ) ) );
  BOOST_CHECK( tool_state_keys( states ) == vector<set<int>>( { {2,3}, {1} } ) );
  BOOST_CHECK_EQUAL( tool_doc_tag( states.exact( {1} ) ), "one" );
  BOOST_CHECK( !states.exact( {2} ) );
  BOOST_CHECK_EQUAL( tool_doc_tag( states.forSamples( {2,3}, &is_exact ) ), "two-three" );
  BOOST_CHECK( is_exact );
  BOOST_CHECK_EQUAL( tool_doc_tag( states.forSamples( {4}, &is_exact ) ), "two-three" );
  BOOST_CHECK( !is_exact );

  // Using a state makes it the one others inherit, without changing any content.
  states.markUsed( {1} );
  BOOST_CHECK( tool_state_keys( states ) == vector<set<int>>( { {1}, {2,3} } ) );
  BOOST_CHECK_EQUAL( tool_doc_tag( states.forSamples( {4} ) ), "one" );

  // Re-saving identical content is not a change; saving different content is.
  BOOST_CHECK( !states.set( {2,3}, make_tool_doc( "two-three" ) ) );
  BOOST_CHECK( tool_state_keys( states ) == vector<set<int>>( { {2,3}, {1} } ) );
  BOOST_CHECK( states.set( {1}, make_tool_doc( "one-b" ) ) );

  // When re-keying merges keys, the more recently used state wins.
  states.transformKeys( []( const set<int> & ) -> std::optional<set<int>> { return set<int>{9}; } );
  BOOST_CHECK( tool_state_keys( states ) == vector<set<int>>( { {9} } ) );
  BOOST_CHECK_EQUAL( tool_doc_tag( states.mostRecent() ), "one-b" );

  BOOST_CHECK( states.remove( {9} ) );
  BOOST_CHECK( states.empty() );

  // If re-keying drops the most recently used state (e.g., its samples werent exported), it is kept as
  //  the un-keyed state, so samples without a state of their own still get it.
  states.set( {1}, make_tool_doc( "one" ) );
  states.set( {}, make_tool_doc( "old-legacy" ) );
  states.set( {2}, make_tool_doc( "two" ) );
  states.set( {}, make_tool_doc( "legacy" ) );
  states.set( {3}, make_tool_doc( "three" ) );
  BOOST_CHECK( tool_state_keys( states ) == vector<set<int>>( { {3}, {2}, {1} } ) );
  states.transformKeys( []( const set<int> &key ) -> std::optional<set<int>> {
    return key.count( 3 ) ? std::nullopt : std::optional<set<int>>( key );
  } );
  BOOST_CHECK( tool_state_keys( states ) == vector<set<int>>( { {}, {2}, {1} } ) );
  BOOST_CHECK_EQUAL( tool_doc_tag( states.forSamples( {5} ) ), "three" );

  // Dropping a state that isnt the most recently used one just drops it.
  states.transformKeys( []( const set<int> &key ) -> std::optional<set<int>> {
    return key.count( 1 ) ? std::nullopt : std::optional<set<int>>( key );
  } );
  BOOST_CHECK( tool_state_keys( states ) == vector<set<int>>( { {}, {2} } ) );
}//BOOST_AUTO_TEST_CASE( ToolStateContainerSemantics )


BOOST_AUTO_TEST_CASE( ToolStatesMultiSampleRoundTrip )
{
  set_data_dir();

  const SpecMeas::ToolState act_shield = SpecMeas::ToolState::ShieldingSourceFit;
  const SpecMeas::ToolState rel_manual = SpecMeas::ToolState::RelActManual;

  const shared_ptr<SpecMeas> meas = create_file( search_mode_layout( range_inclusive( 1, 11 ) ) );
  meas->setToolState( act_shield, {2}, make_tool_doc( "two" ) );
  meas->setToolState( act_shield, {3,4}, make_tool_doc( "three-four" ) );
  meas->setToolState( rel_manual, {5}, make_tool_doc( "five", "RelActManualGui" ) );
  meas->markToolStateUsed( act_shield, {2} );

  const string xml = write_n42( *meas );

  // Most recently used first, so older InterSpec versions - which only read the first - get it.
  const size_t first_pos = xml.find( "<ShieldingSourceFit samples=\"2\"" );
  const size_t second_pos = xml.find( "<ShieldingSourceFit samples=\"3 4\"" );
  BOOST_REQUIRE( (first_pos != string::npos) && (second_pos != string::npos) );
  BOOST_CHECK( first_pos < second_pos );

  const shared_ptr<SpecMeas> reloaded = load_n42( xml );
  BOOST_CHECK( tool_state_keys( reloaded->toolStates( act_shield ) ) == vector<set<int>>( { {2}, {3,4} } ) );
  BOOST_CHECK_EQUAL( tool_doc_tag( reloaded->toolState( act_shield, {3,4} ) ), "three-four" );
  BOOST_CHECK_EQUAL( tool_doc_tag( reloaded->toolState( act_shield, {7} ) ), "two" );
  BOOST_CHECK_EQUAL( tool_doc_tag( reloaded->toolState( rel_manual, {5} ) ), "five" );
  BOOST_CHECK( reloaded->toolStates( SpecMeas::ToolState::RelActAuto ).empty() );

  // The `samples` key lives in memory, not in the stored document.
  const SampleKeyedToolStates::DocPtr doc = reloaded->toolState( act_shield, {2} );
  BOOST_REQUIRE( doc && doc->first_node() );
  BOOST_CHECK( !doc->first_node()->first_attribute( "samples" ) );

  // Changing sample numbers moves the keys along.
  vector<pair<int,int>> from_to;
  for( const int sample : reloaded->sample_numbers() )
    from_to.emplace_back( sample, sample + 10 );
  reloaded->change_sample_numbers( from_to );
  BOOST_CHECK( tool_state_keys( reloaded->toolStates( act_shield ) ) == vector<set<int>>( { {12}, {13,14} } ) );
  BOOST_CHECK( tool_state_keys( reloaded->toolStates( rel_manual ) ) == vector<set<int>>( { {15} } ) );

  // States for samples that are no longer in the file are dropped (as are peaks, etc).
  vector<shared_ptr<const SpecUtils::Measurement>> to_remove = reloaded->sample_measurements( 14 );
  reloaded->remove_measurements( to_remove );
  reloaded->cleanup_orphaned_info();
  BOOST_CHECK( tool_state_keys( reloaded->toolStates( act_shield ) ) == vector<set<int>>( { {12} } ) );
}//BOOST_AUTO_TEST_CASE( ToolStatesMultiSampleRoundTrip )


/* A file with a single sample is written as before tool states were keyed by sample number. */
BOOST_AUTO_TEST_CASE( ToolStatesSingleSampleFile )
{
  set_data_dir();

  const shared_ptr<SpecMeas> meas = create_file( { SynthSample{ 1, sm_fore, 300.0f } } );
  meas->setToolState( SpecMeas::ToolState::ShieldingSourceFit, {1}, make_tool_doc( "only" ) );

  const string xml = write_n42( *meas );
  BOOST_CHECK( xml.find( "<ShieldingSourceFit>" ) != string::npos );
  BOOST_CHECK( xml.find( "<ShieldingSourceFit samples" ) == string::npos );

  // Read back, the un-keyed state belongs to the files only sample.
  const shared_ptr<SpecMeas> reloaded = load_n42( xml );
  bool is_exact = false;
  BOOST_CHECK_EQUAL( tool_doc_tag( reloaded->toolState( SpecMeas::ToolState::ShieldingSourceFit, {1}, &is_exact ) ), "only" );
  BOOST_CHECK( is_exact );

  // When the sample has a state of its own, that is the one written - even if an un-keyed (inherited)
  //  state was used more recently.
  meas->setToolState( SpecMeas::ToolState::ShieldingSourceFit, {}, make_tool_doc( "inherited" ) );
  BOOST_REQUIRE( tool_state_keys( meas->toolStates( SpecMeas::ToolState::ShieldingSourceFit ) )
                 == vector<set<int>>( { {}, {1} } ) );
  const string xml2 = write_n42( *meas );
  BOOST_CHECK( xml2.find( ">only</ShieldingSourceFit>" ) != string::npos );
  BOOST_CHECK( xml2.find( ">inherited</ShieldingSourceFit>" ) == string::npos );
}//BOOST_AUTO_TEST_CASE( ToolStatesSingleSampleFile )


/* A multi-sample file from before tool states were keyed by sample number: its one state is
 inherited by every sample, until a state is saved for actual sample numbers.
 */
BOOST_AUTO_TEST_CASE( ToolStatesLegacyMultiSampleFile )
{
  set_data_dir();

  const shared_ptr<SpecMeas> meas = create_file( search_mode_layout( range_inclusive( 1, 11 ) ) );
  meas->setToolState( SpecMeas::ToolState::ShieldingSourceFit, {6}, make_tool_doc( "old" ) );

  string xml = write_n42( *meas );
  SpecUtils::ireplace_all( xml, "<ShieldingSourceFit samples=\"6\">", "<ShieldingSourceFit>" );
  BOOST_REQUIRE( xml.find( "<ShieldingSourceFit>" ) != string::npos );

  const shared_ptr<SpecMeas> reloaded = load_n42( xml );
  const SpecMeas::ToolState type = SpecMeas::ToolState::ShieldingSourceFit;
  BOOST_CHECK( tool_state_keys( reloaded->toolStates( type ) ) == vector<set<int>>( { {} } ) );

  bool is_exact = true;
  BOOST_CHECK_EQUAL( tool_doc_tag( reloaded->toolState( type, {6}, &is_exact ) ), "old" );
  BOOST_CHECK( !is_exact );

  reloaded->setToolState( type, {3}, make_tool_doc( "new" ) );
  BOOST_CHECK( tool_state_keys( reloaded->toolStates( type ) ) == vector<set<int>>( { {3} } ) );
  BOOST_CHECK_EQUAL( tool_doc_tag( reloaded->toolState( type, {6} ) ), "new" );
}//BOOST_AUTO_TEST_CASE( ToolStatesLegacyMultiSampleFile )


/* Replacing some samples by their sum: what was for exactly those samples goes with the sum, what was
 for only some of them doesnt apply anymore, and everything else is left alone.
 */
BOOST_AUTO_TEST_CASE( RekeySampleKeyedInfoForSum )
{
  set_data_dir();

  const SpecMeas::ToolState type = SpecMeas::ToolState::ShieldingSourceFit;
  const shared_ptr<SpecMeas> meas = create_file( search_mode_layout( range_inclusive( 1, 11 ) ) );
  meas->setPeaks( make_peaks( 661.7, 1000.0 ), {3,4,5} );
  meas->setPeaks( make_peaks( 661.7, 2000.0 ), {3} );
  meas->setPeaks( make_peaks( 661.7, 3000.0 ), {7} );
  meas->setToolState( type, {3,4,5}, make_tool_doc( "summed" ) );
  meas->setToolState( type, {4}, make_tool_doc( "partial" ) );
  meas->setToolState( type, {7}, make_tool_doc( "other" ) );
  meas->displayedSpectrumChangedCallback( SpecUtils::SpectrumType::Foreground, meas, {3,4,5}, meas->detector_names() );

  meas->rekeySampleKeyedInfoForSum( {3,4,5}, 3 );

  BOOST_CHECK( meas->sampleNumsWithPeaks() == set<set<int>>( { {3}, {7} } ) );
  const SpecMeas &const_meas = *meas;
  BOOST_REQUIRE( const_meas.peaks( {3} ) && (const_meas.peaks( {3} )->size() == 1) );
  BOOST_CHECK_CLOSE( const_meas.peaks( {3} )->front()->amplitude(), 1000.0, 1.0E-6 );
  BOOST_CHECK( tool_state_keys( meas->toolStates( type ) ) == vector<set<int>>( { {7}, {3} } ) );
  BOOST_CHECK_EQUAL( tool_doc_tag( meas->toolState( type, {3} ) ), "summed" );
  BOOST_CHECK( meas->displayedSampleNumbers() == set<int>( {3} ) );
}//BOOST_AUTO_TEST_CASE( RekeySampleKeyedInfoForSum )


namespace
{
const size_t sm_num_external_channels = 1024;

shared_ptr<SpecUtils::EnergyCalibration> make_external_cal( const vector<pair<float,float>> &dev_pairs )
{
  auto cal = make_shared<SpecUtils::EnergyCalibration>();
  cal->set_polynomial( sm_num_external_channels, {-3.1234567f, 2.9345678f, 1.2345678E-5f}, dev_pairs );
  return cal;
}//make_external_cal(...)


/** A falling spectrum to use as the "Global Cont." (i.e., `External`) continuum of ROIs, with the things
 SpecUtils writes before, and in, its 2006 N42 <Spectrum> element.
 */
shared_ptr<SpecUtils::Measurement> make_external_continuum( const shared_ptr<const SpecUtils::EnergyCalibration> &cal )
{
  const size_t nchannel = sm_num_external_channels;
  auto counts = make_shared<vector<float>>( nchannel, 0.0f );
  for( size_t i = 10; i < nchannel; ++i )  //the leading zeros check the zero-compression
    (*counts)[i] = static_cast<float>( 5000.0 * std::exp( -0.004 * i ) );

  auto m = make_shared<SpecUtils::Measurement>();
  m->set_gamma_counts( counts, 295.25f, 300.5f );
  m->set_neutron_counts( {12.0f}, 300.5f );
  m->set_energy_calibration( cal );
  m->set_title( "Continuum <of> \"A & B\"" );
  return m;
}//make_external_continuum()


/** Two ROIs that share an external continuum (the second with two peaks), and one with a linear continuum. */
deque<shared_ptr<const PeakDef>> make_external_continuum_peaks( const shared_ptr<const SpecUtils::Measurement> &external )
{
  deque<shared_ptr<const PeakDef>> peaks = make_peaks( 300.0, 500.0 );

  const auto add_roi = [&peaks,&external]( const double lower, const double upper, const vector<double> &means ){
    auto cont = make_shared<PeakContinuum>();
    cont->setType( PeakContinuum::OffsetType::External );
    cont->setExternalContinuum( external );
    cont->setRange( lower, upper );
    for( const double mean : means )
    {
      auto peak = make_shared<PeakDef>( mean, 8.0, 1000.0*(1 + peaks.size()) );
      peak->setContinuum( cont );
      peaks.push_back( peak );
    }
  };//add_roi lambda

  add_roi( 620.0, 700.0, {661.7} );
  add_roi( 1120.0, 1390.0, {1173.2, 1332.5} );

  return peaks;
}//make_external_continuum_peaks(...)


void check_same_continuum_area( const PeakContinuum &orig, const PeakContinuum &reloaded )
{
  const double lower = orig.lowerEnergy(), upper = orig.upperEnergy();
  const double area = orig.offset_integral( lower, upper, nullptr, nullptr, 0 );
  BOOST_CHECK_GT( area, 100.0 );
  BOOST_CHECK_CLOSE( area, reloaded.offset_integral( lower, upper, nullptr, nullptr, 0 ), 0.001 );
}//check_same_continuum_area(...)
}//namespace


/* `PeakContinuum::toXml` used to throw for a continuum with an external spectrum, as it expected a
 <Measurement> element around the <Spectrum> that `Measurement::write_2006_N42_xml` doesnt write.
 */
BOOST_AUTO_TEST_CASE( ExternalContinuumXml )
{
  set_data_dir();

  // The 2006 N42 calibration SpecUtils writes doesnt have deviation pairs, or the energies of a calibration
  //  that is by channel energies; losing them puts the continuum at the wrong energies.
  const shared_ptr<SpecUtils::EnergyCalibration> dev_pair_cal
                                     = make_external_cal( {{0.0f,0.0f}, {661.0f,-15.0f}, {1460.0f,-30.0f}, {2614.0f,0.0f}} );
  auto channel_energy_cal = make_shared<SpecUtils::EnergyCalibration>();
  channel_energy_cal->set_lower_channel_energy( sm_num_external_channels, *dev_pair_cal->channel_energies() );

  const vector<pair<string,shared_ptr<const SpecUtils::EnergyCalibration>>> cals{
    { "polynomial", make_external_cal( {} ) },
    { "deviation pairs", dev_pair_cal },
    { "channel energies", channel_energy_cal }
  };

  for( const pair<string,shared_ptr<const SpecUtils::EnergyCalibration>> &name_cal : cals )
  {
    BOOST_TEST_CONTEXT( "Calibration: " << name_cal.first )
    {
      const deque<shared_ptr<const PeakDef>> peaks = make_external_continuum_peaks( make_external_continuum( name_cal.second ) );
      const shared_ptr<const PeakDef> orig = peaks[1];
      BOOST_REQUIRE( orig->continuum()->type() == PeakContinuum::OffsetType::External );

      rapidxml::xml_document<char> doc;
      rapidxml::xml_node<char> * const peaks_node = doc.allocate_node( rapidxml::node_element, "Peaks" );
      doc.append_node( peaks_node );
      map<shared_ptr<PeakContinuum>,int> written_continua;
      BOOST_REQUIRE_NO_THROW( orig->toXml( peaks_node, peaks_node, written_continua ) );
      BOOST_CHECK_EQUAL( written_continua.size(), 1 );

      string xml;
      rapidxml::print( std::back_inserter(xml), doc, 0 );

      // Read from the text, to not depend on anything of the document it was written to
      rapidxml::xml_document<char> read_doc;
      BOOST_REQUIRE_NO_THROW( read_doc.parse<rapidxml::parse_trim_whitespace>( &(xml[0]) ) );
      const rapidxml::xml_node<char> * const read_peaks = read_doc.first_node( "Peaks" );
      BOOST_REQUIRE( read_peaks && read_peaks->first_node( "PeakContinuum" ) && read_peaks->first_node( "Peak" ) );

      int cont_id = -1;
      auto continuum = make_shared<PeakContinuum>();
      BOOST_REQUIRE_NO_THROW( continuum->fromXml( read_peaks->first_node( "PeakContinuum" ), cont_id ) );
      PeakDef reloaded;
      BOOST_REQUIRE_NO_THROW( reloaded.fromXml( read_peaks->first_node( "Peak" ), {{cont_id, continuum}} ) );

      BOOST_CHECK( reloaded.continuum()->type() == PeakContinuum::OffsetType::External );
      BOOST_REQUIRE( reloaded.continuum()->externalContinuum() );
      BOOST_CHECK_EQUAL( reloaded.continuum()->externalContinuum()->title(), "Continuum <of> \"A & B\"" );
      BOOST_CHECK_CLOSE( reloaded.continuum()->externalContinuum()->live_time(), 295.25, 0.001 );
      check_same_continuum_area( *orig->continuum(), *reloaded.continuum() );

      const shared_ptr<const SpecUtils::EnergyCalibration> read_cal
                                       = reloaded.continuum()->externalContinuum()->energy_calibration();
      BOOST_REQUIRE( read_cal && read_cal->channel_energies() );
      const vector<float> &orig_energies = *name_cal.second->channel_energies(), &energies = *read_cal->channel_energies();
      BOOST_REQUIRE_EQUAL( energies.size(), orig_energies.size() );
      double max_diff = 0.0;
      for( size_t i = 0; i < energies.size(); ++i )
        max_diff = std::max( max_diff, static_cast<double>( fabs(energies[i] - orig_energies[i]) ) );
      BOOST_CHECK_SMALL( max_diff, 0.01 );
    }//BOOST_TEST_CONTEXT
  }//for( loop over calibrations )
}//BOOST_AUTO_TEST_CASE( ExternalContinuumXml )


/* A single ROI with an external continuum used to keep the whole file, with all of its peaks, from being
 written to N42-2012; including to the database, which is how app states and auto-saves are stored.
 */
BOOST_AUTO_TEST_CASE( ExternalContinuumRoundTrip )
{
  set_data_dir();

  const set<int> samples{ 6 };
  const shared_ptr<SpecMeas> meas = create_file( search_mode_layout( range_inclusive( 1, 11 ) ) );
  const deque<shared_ptr<const PeakDef>> orig_peaks = make_external_continuum_peaks( make_external_continuum( make_external_cal( {} ) ) );
  meas->setPeaks( orig_peaks, samples );

  const auto check_reloaded = [&]( const SpecMeas &reloaded, const string &label ){
    check_same_samples( *meas, reloaded, label );
    check_same_state( *meas, reloaded, label );
    const shared_ptr<const SpecMeas::PeakDeque> peaks = reloaded.peaks( samples );
    BOOST_REQUIRE_MESSAGE( peaks && (peaks->size() == orig_peaks.size()), label << ": peaks were lost" );
    for( size_t i = 0; i < peaks->size(); ++i )
    {
      const PeakContinuum &orig = *orig_peaks[i]->continuum(), &cont = *(*peaks)[i]->continuum();
      BOOST_CHECK_EQUAL( static_cast<int>(cont.type()), static_cast<int>(orig.type()) );
      if( orig.type() == PeakContinuum::OffsetType::External )
        check_same_continuum_area( orig, cont );
    }
    BOOST_CHECK( (*peaks)[2]->continuum() == (*peaks)[3]->continuum() );
  };//check_reloaded lambda

  string xml;
  BOOST_REQUIRE_NO_THROW( xml = write_n42( *meas ) );
  const shared_ptr<SpecMeas> reloaded = load_n42( xml );
  check_reloaded( *reloaded, "N42" );

  UserFileInDbData db_data;
  BOOST_REQUIRE_NO_THROW( db_data.setFileData( meas, UserFileInDbData::sm_defaultSerializationFormat ) );
  shared_ptr<SpecMeas> from_db;
  BOOST_REQUIRE_NO_THROW( from_db = db_data.decodeSpectrum() );
  check_reloaded( *from_db, "Database" );
}//BOOST_AUTO_TEST_CASE( ExternalContinuumRoundTrip )


namespace
{
/** Replaces what is in the first `<tag>` element after `after` (which must be in `xml`). */
string replace_element( const string &xml, const string &after, const string &tag, const string &value )
{
  const size_t start = xml.find( "<" + tag, xml.find( after ) );
  BOOST_REQUIRE_MESSAGE( start != string::npos, "No <" << tag << "> after '" << after << "'" );
  const size_t begin = xml.find( '>', start ) + 1, end = xml.find( "</" + tag + ">", begin );
  BOOST_REQUIRE( (begin != string::npos + 1) && (end != string::npos) );
  return xml.substr( 0, begin ) + value + xml.substr( end );
}//replace_element(...)


size_t num_peak_warnings( const SpecMeas &meas, const string &txt )
{
  const vector<string> &warnings = meas.parse_warnings();
  return std::count_if( begin(warnings), end(warnings), [&txt]( const string &w ){ return w.find( txt ) != string::npos; } );
}
}//namespace


/* A peak that can not be read - it is damaged, or was written by a newer InterSpec - used to take all the other
 peaks with it; and numbers that are not finite were accepted, and then broke the drawing of the spectrum.
 */
BOOST_AUTO_TEST_CASE( UnreadablePeakLeavesOthers )
{
  set_data_dir();

  const set<int> samples{ 6 };
  const shared_ptr<SpecMeas> meas = create_file( search_mode_layout( range_inclusive( 1, 11 ) ) );

  // The first peak is the one that will be damaged; it also is an auto-search peak
  deque<shared_ptr<const PeakDef>> peaks;
  for( const double mean : { 300.0, 661.7, 1173.2 } )
  {
    auto cont = make_shared<PeakContinuum>();
    cont->setType( PeakContinuum::OffsetType::Linear );
    cont->setRange( mean - 30.0, mean + 30.0 );
    cont->setParameters( mean, { 5.0, 0.01 }, { 1.0, 0.1 } );
    auto peak = make_shared<PeakDef>( mean, 6.0, 500.0 );
    peak->setContinuum( cont );
    peak->setSkewType( PeakDef::SkewType::Bortel );
    peak->set_coefficient( 0.5, PeakDef::SkewPar0 );
    peaks.push_back( peak );
  }//for( const double mean : ... )
  meas->setPeaks( peaks, samples );
  auto auto_peaks = make_shared<deque<shared_ptr<const PeakDef>>>( peaks );
  meas->setAutomatedSearchPeaks( samples, auto_peaks );

  const string xml = write_n42( *meas );

  // {element, value, if the peak can still be used}
  const vector<tuple<string,string,string>> bad_values{
    { "<PeakContinuum", "Values", "nan 0.01" }, { "<PeakContinuum", "Values", "5.0 inf" }, { "<PeakContinuum", "Values", "1.0e39 0.01" },
    { "<PeakContinuum", "LowerEnergy", "nan" }, { "<PeakContinuum", "UpperEnergy", "inf" },
    { "<PeakContinuum", "ReferenceEnergy", "nan" }, { "<PeakContinuum", "Type", "FutureStep" },
    { "<Peak ", "Centroid", "nan 0.1" }, { "<Peak ", "Width", "nan 0.1" }, { "<Peak ", "Width", "0 0.1" }, { "<Peak ", "Width", "-5 0.1" },
    { "<Peak ", "Amplitude", "inf 1" }, { "<Peak ", "Skew0", "nan 1" }, { "<Peak ", "Skew", "FutureSkew" }
  };

  for( const tuple<string,string,string> &bad : bad_values )
  {
    BOOST_TEST_CONTEXT( get<1>(bad) << "=" << get<2>(bad) )
    {
      const shared_ptr<const SpecMeas> reloaded = load_n42( replace_element( xml, get<0>(bad), get<1>(bad), get<2>(bad) ) );
      const shared_ptr<const deque<shared_ptr<const PeakDef>>> read = reloaded->peaks( samples );
      BOOST_REQUIRE( read );
      BOOST_REQUIRE_EQUAL( read->size(), 2 );
      BOOST_CHECK_CLOSE( (*read)[0]->mean(), 661.7, 1.0E-4 );
      BOOST_CHECK_CLOSE( (*read)[1]->mean(), 1173.2, 1.0E-4 );
      BOOST_CHECK_EQUAL( num_peak_warnings( *reloaded, "1 of the InterSpec peaks" ), 1 );
      BOOST_CHECK_MESSAGE( !reloaded->automatedSearchPeaks( samples ), "An incomplete search result was kept" );
    }//BOOST_TEST_CONTEXT
  }//for( loop over bad_values )

  // The spectrum of a global continuum, which is written for each ROI; the first with one has a single peak
  meas->setPeaks( make_external_continuum_peaks( make_external_continuum( make_external_cal( {} ) ) ), samples );
  const string external_xml = write_n42( *meas );
  for( const string value : { "nan", "inf", "1.0e39" } )
  {
    string counts;
    for( size_t i = 0; i < sm_num_external_channels; ++i )
      counts += value + " ";
    const shared_ptr<const SpecMeas> reloaded = load_n42( replace_element( external_xml, "<ExternalContinuum", "ChannelData", counts ) );
    BOOST_REQUIRE( reloaded->peaks( samples ) );
    BOOST_CHECK_EQUAL( reloaded->peaks( samples )->size(), 3 );
    BOOST_CHECK_EQUAL( num_peak_warnings( *reloaded, "1 of the InterSpec peaks" ), 1 );
  }//for( const string value : ... )

  // Uncertainties, and the chi2, of a usable peak may not be finite
  for( const pair<string,string> &ok : vector<pair<string,string>>{ {"Amplitude", "500.0 inf"}, {"Centroid", "300 nan"}, {"Chi2", "inf"} } )
  {
    BOOST_TEST_CONTEXT( ok.first << "=" << ok.second )
    {
      const shared_ptr<const SpecMeas> reloaded = load_n42( replace_element( xml, "<Peak ", ok.first, ok.second ) );
      BOOST_REQUIRE( reloaded->peaks( samples ) );
      BOOST_CHECK_EQUAL( reloaded->peaks( samples )->size(), 3 );
      BOOST_CHECK( reloaded->automatedSearchPeaks( samples ) );
      BOOST_CHECK_EQUAL( num_peak_warnings( *reloaded, "InterSpec peaks" ), 0 );
    }
  }//for( loop over values that are fine )

  // The oldest form of the XML has the peaks in the <PeakSet>
  string old_xml = xml;
  const size_t peaks_pos = old_xml.find( "<Peaks version=\"2\"" );
  BOOST_REQUIRE( peaks_pos != string::npos );
  old_xml.replace( peaks_pos, 18, "<Peaks version=\"1\"" );
  string peak_xml;
  for( size_t pos = old_xml.find( "<Peak " ); pos != string::npos; pos = old_xml.find( "<Peak " ) )
  {
    const size_t end_pos = old_xml.find( "</Peak>", pos ) + 7;
    peak_xml += old_xml.substr( pos, end_pos - pos );
    old_xml.erase( pos, end_pos - pos );
  }
  old_xml.insert( old_xml.find( "</PeakSet>" ), peak_xml );
  old_xml.erase( old_xml.rfind( "<PeakSet" ), old_xml.rfind( "</PeakSet>" ) + 10 - old_xml.rfind( "<PeakSet" ) );
  for( const string width : { "6.0 0.1", "0 0.1" } )
  {
    const bool is_ok = (width == "6.0 0.1");
    string this_xml = replace_element( old_xml, "<Peak ", "Width", width );
    this_xml = replace_element( this_xml, "<PeakSet", "SampleNumbers", "20240115" );
    const shared_ptr<const SpecMeas> reloaded = load_n42( this_xml );
    const shared_ptr<const deque<shared_ptr<const PeakDef>>> read = reloaded->peaks( {20240115} );
    BOOST_REQUIRE( read );
    BOOST_CHECK_EQUAL( read->size(), (is_ok ? 3 : 2) );
    BOOST_CHECK_EQUAL( num_peak_warnings( *reloaded, "1 of the InterSpec peaks" ), (is_ok ? 0 : 1) );
  }
}//BOOST_AUTO_TEST_CASE( UnreadablePeakLeavesOthers )


// A region with its upper energy below its lower one can not be drawn, and with a step in its continuum ended the program
BOOST_AUTO_TEST_CASE( PeakWithReversedRoi )
{
  set_data_dir();

  const set<int> samples{ 6 };
  for( const PeakContinuum::OffsetType type : { PeakContinuum::OffsetType::Linear, PeakContinuum::OffsetType::FlatStep } )
  {
    const shared_ptr<SpecMeas> meas = create_file( search_mode_layout( range_inclusive( 1, 11 ) ) );
    deque<shared_ptr<const PeakDef>> peaks;
    for( const double mean : { 661.7, 1173.2 } )
    {
      auto cont = make_shared<PeakContinuum>();
      cont->setType( type );
      cont->setRange( mean - 30.0, mean + 30.0 );
      cont->setParameters( mean, vector<double>( PeakContinuum::num_parameters(type), 0.01 ), {} );
      auto peak = make_shared<PeakDef>( mean, 6.0, 500.0 );
      peak->setContinuum( cont );
      peaks.push_back( peak );
    }//for( const double mean : ... )
    meas->setPeaks( peaks, samples );

    const string xml = write_n42( *meas );
    for( const string upper : { "631.6", "625.0", "500.0", "-10.0" } )
    {
      BOOST_TEST_CONTEXT( PeakContinuum::offset_type_str(type) << ", ROI from 631.7 to " << upper << " keV" )
      {
        const shared_ptr<const SpecMeas> reloaded = load_n42( replace_element( xml, "<PeakContinuum", "UpperEnergy", upper ) );
        const shared_ptr<const deque<shared_ptr<const PeakDef>>> read = reloaded->peaks( samples );
        BOOST_REQUIRE( read );
        BOOST_CHECK_EQUAL( read->size(), 1 );
        BOOST_CHECK_EQUAL( num_peak_warnings( *reloaded, "1 of the InterSpec peaks" ), 1 );
        for( const shared_ptr<const PeakDef> &p : *read )
          BOOST_CHECK_MESSAGE( p->lowerX() <= p->upperX(), "The ROI is from " << p->lowerX() << " to " << p->upperX() << " keV" );
      }//BOOST_TEST_CONTEXT
    }//for( loop over upper energies )
  }//for( loop over continuum types )
}//BOOST_AUTO_TEST_CASE( PeakWithReversedRoi )


// A skew value for which the shape of the peak is not defined (a developer build stops, others give a negative or undefined
//  area) does not get into a peak; one at the limits of a fit does, also when it was rounded
BOOST_AUTO_TEST_CASE( PeakSkewOutOfRange )
{
  set_data_dir();

  const set<int> samples{ 6 };
  for( PeakDef::SkewType type = PeakDef::SkewType::Bortel; type < PeakDef::SkewType::NumSkewType; type = PeakDef::SkewType(type + 1) )
  {
    const shared_ptr<SpecMeas> meas = create_file( search_mode_layout( range_inclusive( 1, 11 ) ) );
    const size_t num_pars = PeakDef::num_skew_parameters( type );
    vector<std::array<double,2>> ranges( num_pars );
    deque<shared_ptr<const PeakDef>> peaks;
    for( const double mean : { 661.7, 1173.2 } )
    {
      auto peak = make_shared<PeakDef>( mean, 6.0, 500.0 );
      peak->continuum()->setType( PeakContinuum::OffsetType::Linear );
      peak->continuum()->setRange( mean - 30.0, mean + 30.0 );
      peak->setSkewType( type );
      for( size_t i = 0; i < num_pars; ++i )
      {
        const PeakDef::CoefficientType coef = PeakDef::CoefficientType( PeakDef::SkewPar0 + i );
        double starting = 0.0, step = 0.0;
        BOOST_REQUIRE( PeakDef::skew_parameter_range( type, coef, ranges[i][0], ranges[i][1], starting, step ) );
        peak->set_coefficient( starting, coef );
      }
      peaks.push_back( peak );
    }//for( const double mean : ... )
    meas->setPeaks( peaks, samples );
    const string xml = write_n42( *meas );

    for( size_t i = 0; i < num_pars; ++i )
    {
      const PeakDef::CoefficientType coef = PeakDef::CoefficientType( PeakDef::SkewPar0 + i );
      const double lower = ranges[i][0], upper = ranges[i][1], tolerance = 1.0E-6*std::max( fabs(lower), fabs(upper) );
      for( const double value : { lower, upper, lower - 1.0, lower - 1.0E6, upper + 1.0E6 } )
      {
        BOOST_TEST_CONTEXT( PeakDef::to_string(type) << ", " << PeakDef::to_string(coef) << "=" << value )
        {
          char text[64];
          snprintf( text, sizeof(text), "%.7g 0.1", value );
          const shared_ptr<const SpecMeas> reloaded = load_n42( replace_element( xml, "<Peak ", PeakDef::to_string(coef), text ) );
          const shared_ptr<const deque<shared_ptr<const PeakDef>>> read = reloaded->peaks( samples );
          BOOST_REQUIRE( read );
          const bool is_ok = (value >= lower) && (value <= upper);
          BOOST_CHECK( (read->size() == 2) || (!is_ok && (read->size() == 1)) );
          BOOST_CHECK_EQUAL( num_peak_warnings( *reloaded, "1 of the InterSpec peaks" ), 2 - read->size() );
          for( const shared_ptr<const PeakDef> &p : *read )
          {
            const double val = p->coefficient( coef );
            BOOST_CHECK_MESSAGE( (val >= (lower - tolerance)) && (val <= (upper + tolerance)), "The peak at " << p->mean() << " keV has " << val );
          }
        }//BOOST_TEST_CONTEXT
      }//for( loop over values )
    }//for( loop over skew parameters )
  }//for( loop over skew types )
}//BOOST_AUTO_TEST_CASE( PeakSkewOutOfRange )


// InterSpec gives x-rays with a Lorentzian width the tail of the other peaks of the spectrum: none, which is a tau of 0, or
//  the one of a Bortel skew, which has a larger range.  These have to be read back.
BOOST_AUTO_TEST_CASE( LorentzianXrayPeakSkew )
{
  set_data_dir();

  const set<int> samples{ 6 };
  for( const std::array<double,3> &pars : { std::array<double,3>{0.05, 0.0, 0.0}, std::array<double,3>{0.05, 0.4, 14.0} } )
  {
    const shared_ptr<SpecMeas> meas = create_file( search_mode_layout( range_inclusive( 1, 11 ) ) );
    const auto peak = make_shared<PeakDef>( 98.4, 0.5, 500.0 );
    peak->continuum()->setType( PeakContinuum::OffsetType::Linear );
    peak->continuum()->setRange( 95.0, 102.0 );
    peak->setSkewType( PeakDef::SkewType::VoigtPlusBortel );
    for( size_t i = 0; i < pars.size(); ++i )
      peak->set_coefficient( pars[i], PeakDef::CoefficientType( PeakDef::SkewPar0 + i ) );
    meas->setPeaks( { peak }, samples );

    const shared_ptr<const SpecMeas> reloaded = load_n42( write_n42( *meas ) );
    const shared_ptr<const deque<shared_ptr<const PeakDef>>> read = reloaded->peaks( samples );
    BOOST_REQUIRE( read );
    BOOST_REQUIRE_EQUAL( read->size(), 1 );
    for( size_t i = 0; i < pars.size(); ++i )
      BOOST_CHECK_SMALL( read->front()->coefficient( PeakDef::CoefficientType( PeakDef::SkewPar0 + i ) ) - pars[i], 1.0E-5 );
  }//for( loop over skew parameters )
}//BOOST_AUTO_TEST_CASE( LorentzianXrayPeakSkew )


// A ROI that can not be drawn is left out, and does not keep the others from being drawn
BOOST_AUTO_TEST_CASE( PeakJsonWithInvalidRoi )
{
  set_data_dir();

  vector<shared_ptr<const PeakDef>> peaks;
  for( const double mean : { 300.0, 661.7, 1173.2 } )
    peaks.push_back( make_peaks( mean, 500.0 ).front() );
  const shared_ptr<PeakContinuum> bad = std::const_pointer_cast<PeakContinuum>( peaks[1]->continuum() );
  bad->setParameters( 661.7, { std::numeric_limits<double>::quiet_NaN(), 0.0 }, {} );

  const shared_ptr<const SpecUtils::Measurement> data
                                          = create_file( search_mode_layout( range_inclusive( 1, 2 ) ) )->measurements().front();
  string json;
  BOOST_REQUIRE_NO_THROW( json = PeakDef::peak_json( peaks, data, Wt::WColor(), 255 ) );
  BOOST_CHECK( json.find( "nan" ) == string::npos );
  BOOST_CHECK( json.find( "[300," ) != string::npos );
  BOOST_CHECK( json.find( "[1173.2," ) != string::npos );
  BOOST_CHECK( json.find( "[661.7," ) == string::npos );
  BOOST_CHECK( json.find( ",," ) == string::npos );
}//BOOST_AUTO_TEST_CASE( PeakJsonWithInvalidRoi )


// Sample numbers can be, e.g., a date, that a `float` can not hold
BOOST_AUTO_TEST_CASE( PeaksOfLargeSampleNumbers )
{
  set_data_dir();

  const shared_ptr<SpecMeas> meas = create_file( { {20240115, sm_fore, 60.0f}, {20240116, sm_fore, 60.0f} } );
  meas->setPeaks( make_peaks( 661.7, 500.0 ), {20240115} );
  meas->setPeaks( make_peaks( 300.0, 200.0 ), {20240116} );

  const shared_ptr<const SpecMeas> reloaded = load_n42( write_n42( *meas ) );
  for( const pair<int,double> &expected : vector<pair<int,double>>{ {20240115, 661.7}, {20240116, 300.0} } )
  {
    const shared_ptr<const deque<shared_ptr<const PeakDef>>> peaks = reloaded->peaks( {expected.first} );
    BOOST_REQUIRE_MESSAGE( peaks && (peaks->size() == 1), "Peak of sample " << expected.first << " is missing" );
    BOOST_CHECK_CLOSE( peaks->front()->mean(), expected.second, 1.0E-4 );
  }
}//BOOST_AUTO_TEST_CASE( PeaksOfLargeSampleNumbers )


// An unknown <DecayParent> used to be a null pointer dereference
BOOST_AUTO_TEST_CASE( PeakSourceNotInDecayDatabase )
{
  set_data_dir();

  const SandiaDecay::Nuclide * const cs137 = DecayDataBaseServer::database()->nuclide( "Cs137" );
  BOOST_REQUIRE( cs137 );
  auto peak = make_shared<PeakDef>( *make_peaks( 661.7, 500.0 ).front() );
  size_t transition_index = 0;
  const SandiaDecay::Transition *transition = nullptr;
  PeakDef::SourceGammaType gamma_type;
  PeakDef::findNearestPhotopeak( cs137, 661.7, 1.0, false, -1.0, transition, transition_index, gamma_type );
  BOOST_REQUIRE( transition );
  peak->setNuclearTransition( cs137, transition, static_cast<int>(transition_index), gamma_type );

  const set<int> samples{ 2 };
  const shared_ptr<SpecMeas> meas = create_file( search_mode_layout( range_inclusive( 1, 3 ) ) );
  meas->setPeaks( { peak }, samples );
  const string xml = write_n42( *meas );

  for( const string parent : { "Ba137m", "", "Xx99" } )
  {
    BOOST_TEST_CONTEXT( "DecayParent '" << parent << "'" )
    {
      const shared_ptr<const SpecMeas> reloaded = load_n42( replace_element( xml, "<Peak ", "DecayParent", parent ) );
      BOOST_REQUIRE( reloaded->peaks( samples ) && (reloaded->peaks( samples )->size() == 1) );
      const PeakDef &read = *reloaded->peaks( samples )->front();
      BOOST_CHECK_CLOSE( read.mean(), 661.7, 1.0E-4 );
      BOOST_CHECK_EQUAL( read.hasSourceGammaAssigned(), (parent == "Ba137m") );
      BOOST_CHECK( read.parentNuclide() == ((parent == "Ba137m") ? cs137 : nullptr) );
    }
  }//for( const string parent : ... )
}//BOOST_AUTO_TEST_CASE( PeakSourceNotInDecayDatabase )


// Peaks saved with a line that was removed from the reaction data (December 2026) are given the line that is now
//  thought to be behind them, and the user is told.
BOOST_AUTO_TEST_CASE( PeakOfRemovedReactionLine )
{
  set_data_dir();

  const ReactionGamma * const reactions = ReactionGammaServer::database();
  BOOST_REQUIRE( reactions );
  const ReactionGamma::Reaction * const hydrogen = reactions->reaction( "H(n,g)" );

  const set<int> samples{ 2 }, other_samples{ 3 };
  const shared_ptr<SpecMeas> meas = create_file( search_mode_layout( range_inclusive( 1, 3 ) ) );
  auto peak = make_shared<PeakDef>( *make_peaks( 661.7, 500.0 ).front() );
  peak->setReaction( hydrogen, 2223.25f, PeakDef::NormalGamma );
  meas->setPeaks( { peak }, samples );
  const string xml = write_n42( *meas );

  // Loads `file_xml` with its first peak saved as the given line
  const auto load_as = []( const string &file_xml, const string &name, const double energy, const string &type ){
    string this_xml = replace_element( file_xml, "<Reaction>", "Name", name );
    this_xml = replace_element( this_xml, "<Reaction>", "Energy", std::to_string(energy) );
    return load_n42( replace_element( this_xml, "<Reaction>", "Type", type ) );
  };//load_as

  struct Reassigned
  {
    const char *old_name;
    double old_energy;
    const char *new_name;  //nullptr if the peak is to lose its source
    double new_energy;
    PeakDef::SourceGammaType new_type;
  };//struct Reassigned

  const PeakDef::SourceGammaType normal = PeakDef::NormalGamma, single = PeakDef::SingleEscapeGamma,
                                 dbl = PeakDef::DoubleEscapeGamma;
  const vector<Reassigned> lines = {
    { "O(a,n)", 870.7, "N(a,p)", 870.73, normal },     { "O(a,n)", 2789.5, "O(a,n)", 2787.87, normal },
    { "F(a,n)", 109.9, "F(a,a)", 109.9, normal },      { "F(a,n)", 197.1, "F(a,a)", 197.1, normal },
    { "F(a,n)", 1235.8, "F(a,a)", 1235.8, normal },    { "F(a,n)", 1261.6, "F(a,a)", 1261.6, normal },
    { "F(a,n)", 1348.8, "F(a,a)", 1348.8, normal },    { "F(a,n)", 1356.9, "F(a,a)", 1356.9, normal },
    { "F(a,n)", 1458.7, "F(a,a)", 1458.7, normal },    { "F(a,n)", 1274.5, "F(a,p)", 1274.357, normal },
    { "F(a,n)", 1274.51, "F(a,p)", 1274.357, normal }, { "F(a,n)", 2081.7, "F(a,p)", 2082.6, normal },
    { "F(a,n)", 3181.8, "F(a,p)", 3181.4, normal },    { "F(a,n)", 511.0, "Annihilation", 510.9989, normal },
    { "F(a,n)", 87.3, nullptr, 0.0, normal },
    { "B(a,n)", 1291.0, "B(a,n)", 2312.59, dbl },      { "B(a,n)", 1802.0, "B(a,n)", 2312.59, single },
    { "Mg(a,n)", 2328.0, "Mg(a,n)", 2838.7, single },
    { "Si(a,p)", 1213.0, "Si(a,a)", 2235.23, dbl },    { "Si(a,p)", 1724.0, "Si(a,a)", 2235.23, single },
    { "B(a,p)", 2662.0, "B(a,p)", 3683.92, dbl },      { "B(a,p)", 3173.0, "B(a,p)", 3683.92, single },
    { "B(a,p)", 2832.0, "B(a,p)", 3853.17, dbl },      { "B(a,p)", 3343.0, "B(a,p)", 3853.17, single },
    { "B(a,p)", 768.0, "B(a,p)", 764.316, normal },    { "B(a,p)", 3086.0, "B(a,p)", 3089.05, normal },
    { "B(a,p)", 2313.0, "B(a,n)", 2312.59, normal },
    { "Cl(a,p)", 1146.0, "Cl(a,p)", 2167.405, dbl },   { "Cl(a,p)", 1657.0, "Cl(a,p)", 2167.405, single },
    { "F(a,p)", 1570.0, "F(a,p)", 2082.6, single },    { "F(a,p)", 2160.0, "F(a,p)", 3181.4, dbl },
    { "F(a,p)", 2671.0, "F(a,p)", 3181.4, single },
    { "Na(a,p)", 787.0, "Na(a,p)", 1808.68, dbl },     { "Na(a,p)", 1298.0, "Na(a,p)", 1808.68, single },
    { "Na(a,p)", 1916.0, "Na(a,p)", 2938.16, dbl },    { "Na(a,p)", 2427.0, "Na(a,p)", 2938.16, single },
    { "Mo(a,a)", 786.0, "Mo(a,a)", 787.37, normal },   { "Re(a,a)", 167.0, "Re(a,a)", 168.5, normal },
    { "Re(a,a)", 301.0, "Re(a,a)", 303.0, normal },
    { "Fe(a,a)", 1238.0, nullptr, 0.0, normal },       { "Fe(a,a)", 1811.0, nullptr, 0.0, normal },
    { "Fe(a,a)", 2658.0, nullptr, 0.0, normal },       { "Pd(a,a)", 440.0, nullptr, 0.0, normal },
    { "Zr(a,a)", 1594.0, nullptr, 0.0, normal },
    // Not a line there ever was, but within 2 keV of one
    { "N(a,p)", 872.2, "N(a,p)", 870.73, normal },     { "N(a,p)", 873.5, nullptr, 0.0, normal }
  };

  for( const Reassigned &line : lines )
  {
    BOOST_TEST_CONTEXT( line.old_name << " " << line.old_energy )
    {
      const shared_ptr<const SpecMeas> reloaded = load_as( xml, line.old_name, line.old_energy, "NormalGamma" );
      BOOST_REQUIRE( reloaded->peaks( samples ) && (reloaded->peaks( samples )->size() == 1) );
      const PeakDef &read = *reloaded->peaks( samples )->front();
      BOOST_CHECK_CLOSE( read.mean(), 661.7, 1.0E-4 );
      BOOST_CHECK_EQUAL( num_peak_warnings( *reloaded, " keV is now " ), (line.new_name ? 1 : 0) );
      BOOST_CHECK_EQUAL( read.hasSourceGammaAssigned(), (line.new_name != nullptr) );
      if( line.new_name )
      {
        BOOST_REQUIRE( read.reaction() );
        BOOST_CHECK_EQUAL( read.reaction()->name(), line.new_name );
        BOOST_CHECK_CLOSE( read.reactionEnergy(), line.new_energy, 1.0E-3 );
        BOOST_CHECK( read.sourceGammaType() == line.new_type );
      }
    }//BOOST_TEST_CONTEXT
  }//for( const Reassigned &line : lines )

  // A line that is still there, within 1 keV, is left as it was saved
  for( const pair<const char *,double> &line : { make_pair("O(a,n)",350.272), make_pair("O(a,n)",1633.8),
                                                 make_pair("Mg(a,n)",1273.0), make_pair("F(a,n)",890.5) } )
  {
    const shared_ptr<const SpecMeas> reloaded = load_as( xml, line.first, line.second, "NormalGamma" );
    BOOST_REQUIRE( reloaded->peaks( samples ) && (reloaded->peaks( samples )->size() == 1) );
    const PeakDef &read = *reloaded->peaks( samples )->front();
    BOOST_REQUIRE( read.reaction() );
    BOOST_CHECK_EQUAL( read.reaction()->name(), line.first );
    BOOST_CHECK_CLOSE( read.reactionEnergy(), line.second, 1.0E-4 );
    BOOST_CHECK( reloaded->parse_warnings() == load_n42( xml )->parse_warnings() );
  }//for( loop over lines that are still there )

  // An escape peak stays one, but is not made an escape peak of an escape peak
  shared_ptr<const SpecMeas> reloaded = load_as( xml, "O(a,n)", 870.7, "SingleEscapeGamma" );
  BOOST_REQUIRE( reloaded->peaks( samples ) && (reloaded->peaks( samples )->size() == 1) );
  BOOST_REQUIRE( reloaded->peaks( samples )->front()->reaction() );
  BOOST_CHECK_EQUAL( reloaded->peaks( samples )->front()->reaction()->name(), "N(a,p)" );
  BOOST_CHECK( reloaded->peaks( samples )->front()->sourceGammaType() == PeakDef::SingleEscapeGamma );
  reloaded = load_as( xml, "B(a,n)", 1802.0, "SingleEscapeGamma" );
  BOOST_REQUIRE( reloaded->peaks( samples ) && (reloaded->peaks( samples )->size() == 1) );
  BOOST_CHECK( !reloaded->peaks( samples )->front()->hasSourceGammaAssigned() );

  // Two peaks with the same change are one message, that says each change once
  const SpecMeas::PeakDeque two_peaks{ make_shared<PeakDef>( *peak ), make_shared<PeakDef>( *peak ) };
  meas->setPeaks( two_peaks, other_samples );
  meas->setPeaks( {}, samples );
  string two_xml = write_n42( *meas );
  for( size_t pos = two_xml.find( "H(n,g)" ); pos != string::npos; pos = two_xml.find( "H(n,g)" ) )
    two_xml.replace( pos, 6, "O(a,n)" );
  for( size_t pos = two_xml.find( "2.22325" ); pos != string::npos; pos = two_xml.find( "2.22325" ) )
    two_xml.replace( two_xml.rfind( '>', pos ) + 1, two_xml.find( '<', pos ) - two_xml.rfind( '>', pos ) - 1, "870.7" );
  reloaded = load_n42( two_xml );
  BOOST_REQUIRE( reloaded->peaks( other_samples ) && (reloaded->peaks( other_samples )->size() == 2) );
  for( const shared_ptr<const PeakDef> &p : *reloaded->peaks( other_samples ) )
    BOOST_CHECK( p->reaction() && (p->reaction()->name() == "N(a,p)") );
  BOOST_CHECK_EQUAL( num_peak_warnings( *reloaded, " updated: O(a,n) 870.7 keV is now N(a,p) 870.73 keV." ), 1 );

  // Once the file was saved with the new sources, there is nothing to tell any more
  reloaded = load_n42( write_n42( *reloaded ) );
  BOOST_REQUIRE( reloaded->peaks( other_samples ) && (reloaded->peaks( other_samples )->size() == 2) );
  BOOST_CHECK_EQUAL( num_peak_warnings( *reloaded, " updated: " ), 0 );
}//BOOST_AUTO_TEST_CASE( PeakOfRemovedReactionLine )


BOOST_AUTO_TEST_CASE( PeakColorRoundTrip )
{
  set_data_dir();

  const set<int> samples{ 2 };
  for( const string color : { "red", "#f00", "#ff0000", "darkred", "rgb(1,2,3)" } )
  {
    auto peak = make_shared<PeakDef>( *make_peaks( 661.7, 500.0 ).front() );
    peak->setLineColor( Wt::WColor(color) );
    const shared_ptr<SpecMeas> meas = create_file( search_mode_layout( range_inclusive( 1, 3 ) ) );
    meas->setPeaks( { peak }, samples );
    const shared_ptr<const SpecMeas> reloaded = load_n42( write_n42( *meas ) );
    BOOST_REQUIRE( reloaded->peaks( samples ) && (reloaded->peaks( samples )->size() == 1) );
    BOOST_CHECK_EQUAL( reloaded->peaks( samples )->front()->lineColor().cssText(), color );
  }
}//BOOST_AUTO_TEST_CASE( PeakColorRoundTrip )


/* When the continuum type in the peak CSV of a SPE file is not known, the continuum is left as a line that is
 estimated from the data; writing this to N42 used to read past the end of its (missing) uncertainties.
 */
BOOST_AUTO_TEST_CASE( SpeWithUnknownContinuumType )
{
  set_data_dir();

  const shared_ptr<SpecMeas> meas = create_file( { {1, sm_fore, 60.0f} } );
  meas->setPeaks( make_peaks( 661.7, 500.0 ), {1} );
  stringstream spe_strm;
  BOOST_REQUIRE( meas->write_iaea_spe( spe_strm, {1}, set<int>{} ) );
  const string spe = spe_strm.str();
  const size_t type_pos = spe.find( "Linear", spe.find( "$PEAK_INFO_CSV" ) );
  BOOST_REQUIRE( type_pos != string::npos );

  for( const string type : { "Linear", "FutureStep(v4)", "" } )
  {
    BOOST_TEST_CONTEXT( "Continuum type '" << type << "'" )
    {
      stringstream input( spe.substr( 0, type_pos ) + type + spe.substr( type_pos + 6 ) );
      SpecMeas read;
      BOOST_REQUIRE( read.load_from_iaea( input ) );
      const auto peaks = static_cast<const SpecMeas &>(read).peaks( read.sample_numbers() );
      BOOST_REQUIRE( peaks && (peaks->size() == 1) );
      const PeakContinuum &cont = *peaks->front()->continuum();
      BOOST_CHECK( cont.type() == PeakContinuum::OffsetType::Linear );
      BOOST_REQUIRE_EQUAL( cont.parameters().size(), 2 );
      BOOST_REQUIRE_EQUAL( cont.uncertainties().size(), 2 );

      const shared_ptr<const SpecMeas> reloaded = load_n42( write_n42( read ) );
      BOOST_REQUIRE( reloaded->peaks( {1} ) );
      BOOST_CHECK_EQUAL( reloaded->peaks( {1} )->size(), 1 );
    }
  }//for( const string type : ... )
}//BOOST_AUTO_TEST_CASE( SpeWithUnknownContinuumType )
