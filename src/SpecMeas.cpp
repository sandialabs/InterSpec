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

#include <deque>
#include <cmath>
#include <cctype>
#include <memory>
#include <string>
#include <vector>
#include <limits>
#include <locale>
#include <fstream>
#include <sstream>
#include <algorithm>
#include <functional>

#include "external_libs/SpecUtils/3rdparty/rapidxml/rapidxml.hpp"
#include "external_libs/SpecUtils/3rdparty/rapidxml/rapidxml_utils.hpp"
#include "external_libs/SpecUtils/3rdparty/rapidxml/rapidxml_print.hpp"

#include <Wt/WServer.h>
#include <Wt/WIOService.h>
#include <Wt/WApplication.h>

#include "SandiaDecay/SandiaDecay.h"

#include "SpecUtils/CAMIO.h"
#include "SpecUtils/SpecFile.h"
#include "SpecUtils/Filesystem.h"
#include "SpecUtils/ParseUtils.h"
#include "SpecUtils/StringAlgo.h"
#include "SpecUtils/RapidXmlUtils.hpp"
#include "SpecUtils/EnergyCalibration.h"

#include "io/DetectorResponse.h"

#include "InterSpec/PeakDef.h"
#include "InterSpec/SpecMeas.h"
#include "InterSpec/CeeLoUtils.h"

#if( USE_LLM_INTERFACE )
#include "InterSpec/LlmConversationHistory.h"
#endif
#include "InterSpec/PeakModel.h"
#include "InterSpec/PhysicalUnits.h"
#include "InterSpec/PeakFitDetPrefs.h"
#include "InterSpec/RelActCalcAuto.h"
#include "InterSpec/DetectorEfficiency.h"
#include "InterSpec/DecayDataBaseServer.h"
#include "InterSpec/DetectorPeakResponse.h"

using namespace Wt;
using namespace std;

const int SpecMeas::sm_specMeasSerializationVersion = 4;
const int SpecMeas::sm_peakXmlSerializationVersion = 2;

static_assert( PERFORM_DEVELOPER_CHECKS == SpecUtils_ENABLE_EQUALITY_CHECKS,
              "PERFORM_DEVELOPER_CHECKS must have same value as SpecUtils_ENABLE_EQUALITY_CHECKS" );

namespace
{


  /** The sample number of a `<RadMeasurement>` of an N42-2012 document SpecUtils wrote; false if it
   cant be told.  The ids of its `<Spectrum>` and `<GrossCounts>` always start with the sample
   number, while its own may instead be a position in the file (see SpecUtils).
   */
  bool rad_measurement_sample_number( const rapidxml::xml_node<char> * const meas, int &sample )
  {
    const auto from_id = [&sample]( const rapidxml::xml_node<char> * const node ) -> bool {
      const std::string id = node ? SpecUtils::xml_value_str( XML_FIRST_ATTRIB(node, "id") ) : std::string();
      return (sscanf( id.c_str(), "Sample%d", &sample ) == 1)  //%d: "Sample010" is 10, not octal 8
             || (sscanf( id.c_str(), "Survey%d", &sample ) == 1);
    };//from_id lambda

    return from_id( XML_FIRST_NODE(meas, "Spectrum") )
           || from_id( XML_FIRST_NODE(meas, "GrossCounts") )
           || from_id( meas );
  }//rad_measurement_sample_number(...)


  /** Whether `child` is the only kind of child element `parent` has, at most once. */
  bool only_children( const rapidxml::xml_node<char> * const parent,
                      const std::vector<std::string> &names )
  {
    for( const rapidxml::xml_node<char> *child = parent->first_node(); child; child = child->next_sibling() )
    {
      const std::string name = SpecUtils::xml_name_str( child );
      if( std::find( begin(names), end(names), name ) == end(names) )
        return false;
    }
    return true;
  }//only_children(...)


  /** Whether a `<RadItemState>` holds no more than a SpecMeas::RadItemState does of where an item
   was: a distance, and a description of where it is from.  SpecUtils reads the first one of a
   measurement as that measurement's location, and writes it back without its item reference. */
  bool is_plain_item_distance( const rapidxml::xml_node<char> * const state )
  {
    if( XML_FIRST_ATTRIB(state, "radItemInformationReference") || !only_children( state, {"StateVector"} ) )
      return false;

    const rapidxml::xml_node<char> * const vec = XML_FIRST_NODE(state, "StateVector");
    if( !vec || !only_children( vec, {"RelativeLocation"} ) )
      return false;

    const rapidxml::xml_node<char> * const loc = XML_FIRST_NODE(vec, "RelativeLocation");
    if( !loc || !only_children( loc, {"DistanceValue", "Origin"} ) )
      return false;

    const rapidxml::xml_node<char> * const origin = XML_FIRST_NODE(loc, "Origin");
    return !origin || only_children( origin, {"OriginDescription"} );
  }//is_plain_item_distance(...)


  /** A characteristic's value as the standard's `NonBlankStringSimpleType` allows it: punctuation
   may only be in one of its space-separated words, so a value with it in more ("Dry soil (5% H2O)",
   "1.5 2.5") has its spaces made no-break spaces, which count as part of a word.
   #from_n42_non_blank puts the spaces back. */
  std::string to_n42_non_blank( std::string value )
  {
    // The ASCII characters the pattern's \w leaves out as punctuation (symbols, as + and =, are in
    //  it).  What is not ASCII (a dash, a quote, or a letter, of more than a byte) is taken to be.
    const auto is_punctuation = []( const char c ) -> bool {
      return ((strchr( "!\"#%&'()*,-./:;?@[\\]_{}", c ) != nullptr) && (c != '\0'))
             || (static_cast<unsigned char>( c ) >= 0x80);
    };

    for( char &c : value )
      c = ((c == '\t') || (c == '\n') || (c == '\r')) ? ' ' : c;

    size_t words_with_punctuation = 0;
    bool in_word_with_punctuation = false;
    for( const char c : value )
    {
      if( c == ' ' )
      {
        in_word_with_punctuation = false;
      }else if( is_punctuation( c ) && !in_word_with_punctuation )
      {
        in_word_with_punctuation = true;
        ++words_with_punctuation;
      }
    }//for( const char c : value )

    if( words_with_punctuation > 1 )
      SpecUtils::ireplace_all( value, " ", "\xC2\xA0" );

    return value;
  }//to_n42_non_blank(...)


  std::string from_n42_non_blank( std::string value )
  {
    SpecUtils::ireplace_all( value, "\xC2\xA0", " " );
    return value;
  }//from_n42_non_blank(...)


  /** The characteristic a SpecMeas::RadItemState::backgroundSample is written as. */
  const char * const sm_background_sample_characteristic = "BackgroundSampleNumber";


  /** Appends the `<Characteristic>` elements of `parent`, and of its `<CharacteristicGroup>`s. */
  void read_characteristics( const rapidxml::xml_node<char> * const parent,
                             std::vector<SpecMeas::N42Characteristic> &characteristics )
  {
    XML_FOREACH_CHILD( node, parent, "Characteristic" )
    {
      SpecMeas::N42Characteristic c;
      c.name = SpecUtils::xml_value_str( XML_FIRST_NODE(node, "CharacteristicName") );
      c.value = from_n42_non_blank( SpecUtils::xml_value_str( XML_FIRST_NODE(node, "CharacteristicValue") ) );
      c.units = SpecUtils::xml_value_str( XML_FIRST_NODE(node, "CharacteristicValueUnits") );
      c.dataClass = SpecUtils::xml_value_str( XML_FIRST_NODE(node, "CharacteristicValueDataClassCode") );
      if( !c.name.empty() )
        characteristics.push_back( std::move(c) );
    }//for( loop over <Characteristic> )

    XML_FOREACH_CHILD( group, parent, "CharacteristicGroup" )
      read_characteristics( group, characteristics );
  }//read_characteristics(...)


#if( USE_LLM_INTERFACE )
  /** Returns independent copies of the conversations, of what is written to files; made by writing and reading them.
   The user's images are always kept, as `LlmConversationHistory::saveUserImages()` is for when a file is written.
   */
  std::shared_ptr<std::vector<std::shared_ptr<LlmInteraction>>> copy_conversations(
                          const std::shared_ptr<std::vector<std::shared_ptr<LlmInteraction>>> &conversations )
  {
    if( !conversations )
      return nullptr;

    rapidxml::xml_document<char> doc;
    LlmConversationHistory::toXml( *conversations, &doc, &doc, !BUILD_AS_MCP_HTTP_SERVER, true );

    auto copies = std::make_shared<std::vector<std::shared_ptr<LlmInteraction>>>();
    LlmConversationHistory::fromXml( &doc, *copies );
    return copies;
  }//copy_conversations(...)
#endif //#if( USE_LLM_INTERFACE )

}//namespace


bool SpecMeas::N42Characteristic::operator==( const N42Characteristic &rhs ) const
{
  return (name == rhs.name) && (value == rhs.value) && (units == rhs.units)
         && (dataClass == rhs.dataClass);
}


const std::string *SpecMeas::RadItemInfo::characteristic( const std::string &name ) const
{
  for( const N42Characteristic &c : characteristics )
  {
    if( c.name == name )
      return &c.value;
  }
  return nullptr;
}//RadItemInfo::characteristic(...)


bool SpecMeas::RadItemInfo::operator==( const RadItemInfo &rhs ) const
{
  return (id == rhs.id) && (description == rhs.description) && (quantity == rhs.quantity)
         && (quantityUncert == rhs.quantityUncert) && (quantityUnits == rhs.quantityUnits)
         && (geometryDescription == rhs.geometryDescription)
         && (characteristics == rhs.characteristics);
}


const std::string *SpecMeas::RadItemState::characteristic( const std::string &name ) const
{
  for( const N42Characteristic &c : characteristics )
  {
    if( c.name == name )
      return &c.value;
  }
  return nullptr;
}//RadItemState::characteristic(...)


bool SpecMeas::RadItemState::operator==( const RadItemState &rhs ) const
{
  return (itemId == rhs.itemId) && (distance == rhs.distance)
         && (originDescription == rhs.originDescription)
         && (backgroundSample == rhs.backgroundSample)
         && (characteristics == rhs.characteristics);
}

SpecMeas::SpecMeas()
  : SpecUtils::SpecFile()
{
  m_peaks = std::make_shared<SampleNumsToPeakMap>();
  
//  m_detector.reset( new DetectorPeakResponse() );
  m_displayType = make_shared<SpecUtils::SpectrumType>(SpecUtils::SpectrumType::Foreground);
  m_displayedSampleNumbers = make_shared<set<int>>();
  m_displayedDetectors = make_shared<vector<string>>();
  
  m_fileWasFromInterSpec = false;
  m_dbStateId = -1;
}


#if( PERFORM_DEVELOPER_CHECKS )

namespace
{
typedef std::deque< std::shared_ptr<const PeakDef> > PeakDeque;
typedef std::shared_ptr< PeakDeque >                 PeakDequeShrdPtr;
typedef std::map<std::set<int>, PeakDequeShrdPtr >     SampleNumsToPeakMap;


void testPeakMapEqual( const SampleNumsToPeakMap &orig_lhsmap,
                       const SampleNumsToPeakMap &orig_rhsmap )
{
  char buffer[1024];
  
  SampleNumsToPeakMap lhsmap = orig_lhsmap;
  SampleNumsToPeakMap rhsmap = orig_rhsmap;
  
  //Lets get rid of sets with no peaks
  vector< std::set<int> > lhstoremove, rhstoremove;
  for( auto i : lhsmap )
    if( !i.second || i.second->empty() )
      lhstoremove.push_back( i.first );
  for( auto i : rhsmap )
    if( !i.second || i.second->empty() )
      rhstoremove.push_back( i.first );
  for( auto i : lhstoremove )
    lhsmap.erase( lhsmap.find(i) );
  for( auto i : rhstoremove )
    rhsmap.erase( rhsmap.find(i) );
  
  if( lhsmap.size() != rhsmap.size() )
  {
    snprintf( buffer, sizeof(buffer),
             "SpecMeas: Number of sets of peaks for LHS (%i) doesnt match RHS (%i)",
             int(lhsmap.size()), int(rhsmap.size()) );
    throw runtime_error( buffer );
  }

  std::map<std::set<int>, PeakDequeShrdPtr >::const_iterator lhsiter, rhsiter;
  int peakset = 0;
  for( lhsiter = lhsmap.begin(), rhsiter = rhsmap.begin();
      lhsiter != lhsmap.end(); ++lhsiter, ++rhsiter, ++peakset )
  {
    const set<int> &lhsset = lhsiter->first;
    const set<int> &rhsset = rhsiter->first;
    if( lhsset != rhsset )
    {
      stringstream msg;
      msg << "SpecMeas: Sample numbers for peak set " << peakset << " dont match; rhs={";
      for( int t : lhsset )
        msg << t << ", ";
      msg << "}, rhs={";
      for( int t : rhsset )
        msg << t << ", ";
      msg << "}";
      throw runtime_error( msg.str() );
    }
    
    std::shared_ptr< const deque< std::shared_ptr<const PeakDef> > > lhspeaks = lhsiter->second;
    std::shared_ptr< const deque< std::shared_ptr<const PeakDef> > > rhspeaks = rhsiter->second;
    
    if( (!lhspeaks) != (!rhspeaks) )
    {
      snprintf( buffer, sizeof(buffer), "SpecMeas: Peaks for set %i avaialblity for LHS (%s)"
               " doesnt match RHS (%s)",
               peakset,
               (!lhspeaks?"missing":"available"),
               (!rhspeaks?"missing":"available") );
      throw runtime_error(buffer);
    }
    
    if( !!lhspeaks )
    {
      if( lhspeaks->size() != rhspeaks->size() )
      {
        snprintf( buffer, sizeof(buffer),
                 "SpecMeas: Number of peaks for set %i for LHS (%i) doesnt match RHS (%i)",
                 peakset, int(lhspeaks->size()), int(rhspeaks->size()) );
        throw runtime_error( buffer );
      }
      
      deque< std::shared_ptr<const PeakDef> >::const_iterator lhspeakiter, rhspeakiter;
      
      int peakn = 0;
      for( lhspeakiter = lhspeaks->begin(), rhspeakiter = rhspeaks->begin();
          lhspeakiter != lhspeaks->end(); ++lhspeakiter, ++rhspeakiter, ++peakn )
      {
        std::shared_ptr<const PeakDef> lpeak = *lhspeakiter;
        std::shared_ptr<const PeakDef> rpeak = *rhspeakiter;
        
        try
        {
          if( !lpeak )
            throw runtime_error( "Invalid LHS peak pts" );
          if( !rpeak )
            throw runtime_error( "Invalid RHS peak pts" );
          
          PeakDef::equalEnough( *lpeak, *rpeak );
        }catch( std::exception &e )
        {
          stringstream msg;
          msg << "SpecMeas: For peak " << peakn << " of peak set " << peakset << ": "
          << e.what();
          throw runtime_error( msg.str() );
        }//try / catch
      }//for( loop over peaks )
    }//if( !!lhspeaks )
  }//for( loop over sets of peaks )
}//void testPeakMapEqual( const SampleNumsToPeakMap &lhs, const SampleNumsToPeakMap &rhs )
}


void SpecMeas::equalEnough( const SpecMeas &lhs, const SpecMeas &rhs )
{
  SpecFile::equal_enough( lhs, rhs );
  
  char buffer[1024];
  if( (!lhs.m_peaks) != (!rhs.m_peaks) )
  {
    snprintf( buffer, sizeof(buffer), "SpecMeas: Peaks avaialblity for LHS (%s)"
             " doesnt match RHS (%s)",
             (!lhs.m_peaks?"missing":"available"),
             (!rhs.m_peaks?"missing":"available") );
    throw runtime_error(buffer);
  }
  
  if( !!lhs.m_peaks )
  {
    const map<set<int>, PeakDequeShrdPtr > &lhsmap = *lhs.m_peaks;
    const map<set<int>, PeakDequeShrdPtr > &rhsmap = *rhs.m_peaks;
    try
    {
      testPeakMapEqual( lhsmap, rhsmap );
    }catch( std::exception &e )
    {
      throw runtime_error( string(e.what()) + string(", for m_peaks") );
    }
  }//if( !!lhs.m_peaks )
  
  try
  {
    testPeakMapEqual( lhs.m_autoSearchPeaks, rhs.m_autoSearchPeaks );
  }catch( std::exception &e )
  {
    throw runtime_error( string(e.what()) + string(", for m_autoSearchPeaks") );
  }
  
//  try
//  {
//    testPeakMapEqual( lhs.m_autoSearchInitialPeaks, rhs.m_autoSearchInitialPeaks );
//  }catch( std::exception &e )
//  {
//    throw runtime_error( string(e.what()) + string(", for m_autoSearchInitialPeaks") );
//  }
  
  
  if( !!lhs.m_detector != !!rhs.m_detector)
  {
    snprintf( buffer, sizeof(buffer), "SpecMeas: Detector avaialblity for LHS (%s)"
             " doesnt match RHS (%s)",
             (!lhs.m_detector?"missing":"available"),
             (!rhs.m_detector?"missing":"available") );
    throw runtime_error(buffer);
  }
  
  if( !!lhs.m_detector )
    DetectorPeakResponse::equalEnough( *lhs.m_detector, *rhs.m_detector );
  
  if( !!lhs.m_displayType != !!rhs.m_displayType )
  {
    snprintf( buffer, sizeof(buffer), "SpecMeas: display type avaialblity for LHS (%s)"
             " doesnt match RHS (%s)",
             (!lhs.m_displayType?"missing":"available"),
             (!rhs.m_displayType?"missing":"available") );
    throw runtime_error(buffer);
  }
  
  if( !!lhs.m_displayType && ( (*lhs.m_displayType) != (*rhs.m_displayType) ) )
  {
    snprintf( buffer, sizeof(buffer), "SpecMeas: display type for LHS (%i)"
             " doesnt match RHS (%i)",
             int(*lhs.m_displayType), int(*rhs.m_displayType) );
    throw runtime_error(buffer);
  }

  if( !!lhs.m_displayedSampleNumbers != !!rhs.m_displayedSampleNumbers )
  {
    snprintf( buffer, sizeof(buffer), "SpecMeas: displayed sample numbers avaialblity for LHS (%s)"
             " doesnt match RHS (%s)",
             (!lhs.m_displayedSampleNumbers?"missing":"available"),
             (!rhs.m_displayedSampleNumbers?"missing":"available") );
    throw runtime_error(buffer);
  }
  
  
  if( !!lhs.m_displayedSampleNumbers && ( (*lhs.m_displayedSampleNumbers) != (*rhs.m_displayedSampleNumbers) ) )
  {
    stringstream msg;
    msg << "SpecMeas: diplayed sample numbers of LHS ({";
    for( int i : (*lhs.m_displayedSampleNumbers) )
      msg << i << ",";
    msg << "}) doesnt match RHS ({";
    for( int i : (*rhs.m_displayedSampleNumbers) )
      msg << i << ",";
    msg << "})";
    throw runtime_error( msg.str() );
  }
  
  if( !!lhs.m_displayedDetectors != !!rhs.m_displayedDetectors )
  {
    snprintf( buffer, sizeof(buffer), "SpecMeas: displayed detectors availability for LHS (%s)"
             " doesnt match RHS (%s)",
             (!lhs.m_displayedDetectors?"missing":"available"),
             (!rhs.m_displayedDetectors?"missing":"available") );
    throw runtime_error(buffer);
  }
  
  if( lhs.m_displayedDetectors )
  {
    auto lhsv = *lhs.m_displayedDetectors;
    auto rhsv = *rhs.m_displayedDetectors;
    std::sort( begin(lhsv), end(lhsv) );
    std::sort( begin(rhsv), end(rhsv) );
    
    if( lhsv != rhsv )
    {
      stringstream msg;
      msg << "SpecMeas: diplayed detectors of LHS ({";
      for( string i : lhsv )
        msg << i << ",";
      msg << "}) doesnt match RHS ({";
      for( string i : rhsv )
        msg << i << ",";
      msg << "})";
      throw runtime_error( msg.str() );
    }
  }//if( lhs.m_displayedDetectors )
  
  
  for( int i = 0; i < static_cast<int>(ToolState::NumToolStates); ++i )
  {
    try
    {
      SampleKeyedToolStates::equalEnough( lhs.m_toolStates[i], rhs.m_toolStates[i] );
    }catch( std::exception &e )
    {
      throw runtime_error( "SpecMeas: " + string( toolStateXmlName( static_cast<ToolState>(i) ) )
                           + " states of LHS and RHS differ: " + string( e.what() ) );
    }
  }//for( loop over tool types )

  // A distance is written in meters, so is read back to within rounding of what it was
  bool same_item_states = (lhs.m_radItemStates.size() == rhs.m_radItemStates.size());
  for( const std::pair<const int,std::vector<RadItemState>> &sample_states : lhs.m_radItemStates )
  {
    const std::map<int,std::vector<RadItemState>>::const_iterator pos = rhs.m_radItemStates.find( sample_states.first );
    same_item_states = same_item_states && (pos != end(rhs.m_radItemStates))
                       && (pos->second.size() == sample_states.second.size());
    for( size_t i = 0; same_item_states && (i < sample_states.second.size()); ++i )
    {
      RadItemState lhs_state = sample_states.second[i];
      const RadItemState &rhs_state = pos->second[i];
      if( fabs( lhs_state.distance - rhs_state.distance ) <= 1.0E-9*std::max( fabs(lhs_state.distance), fabs(rhs_state.distance) ) )
        lhs_state.distance = rhs_state.distance;
      same_item_states = (lhs_state == rhs_state);
    }
  }//for( loop over the samples with item states )
  
  if( (lhs.m_radItems != rhs.m_radItems) || !same_item_states )
    throw runtime_error( "SpecMeas: the measured items (RadItemInformation), or their states, of"
                         " the LHS (" + std::to_string(lhs.m_radItems.size()) + " items) dont"
                         " match the RHS (" + std::to_string(rhs.m_radItems.size()) + " items)" );
  
#if( USE_LLM_INTERFACE )
  // Compare by content, not pointer, so a file read back in can match; the conversation IDs are
  //  written to file, but timestamps are only kept to the second, so arent compared.
  if( lhs.sampleNumsWithLlmHistory() != rhs.sampleNumsWithLlmHistory() )
  {
    stringstream msg;
    msg << "The LlmConversationHistory of the LHS does not exactly match RHS;"
    " LHS has " << lhs.m_llmConversationHistory.size() << " sample sets with history,"
    " RHS has " << rhs.m_llmConversationHistory.size() << " sample sets with history";
    throw runtime_error( msg.str() );
  }

  const auto conversation_ids = []( const shared_ptr<vector<shared_ptr<LlmInteraction>>> &convos ) -> vector<string> {
    vector<string> ids;
    if( convos )
    {
      for( const shared_ptr<LlmInteraction> &convo : *convos )
        ids.push_back( convo ? convo->conversationId : string() );
    }
    return ids;
  };//conversation_ids lambda

  for( const auto &samples_history : lhs.m_llmConversationHistory )
  {
    const vector<string> lhs_ids = conversation_ids( samples_history.second );
    const vector<string> rhs_ids = conversation_ids( rhs.m_llmConversationHistory.at( samples_history.first ) );
    if( lhs_ids != rhs_ids )
    {
      stringstream msg;
      msg << "The LlmConversationHistory of the LHS does not exactly match RHS;"
      " for samples {" << SpecUtils::sequencesToBriefString( samples_history.first ) << "}"
      " LHS has " << lhs_ids.size() << " conversations, RHS has " << rhs_ids.size()
      << ", or their conversation IDs differ";
      throw runtime_error( msg.str() );
    }
  }//for( loop over LLM histories )
#endif //#if( USE_LLM_INTERFACE )
}//void SpecMeas::equalEnough( const SpecMeas &lhs, const SpecMeas &rhs )
#endif //#if( PERFORM_DEVELOPER_CHECKS )



void SpecMeas::uniqueCopyContents( const SpecMeas &rhs )
{
  std::lock( mutex_, rhs.mutex_ );
  std::lock_guard<std::recursive_mutex> lhs_lock( mutex_, std::adopt_lock_t() );
  std::lock_guard<std::recursive_mutex> rhs_lock( rhs.mutex_, std::adopt_lock_t() );

  if( &rhs == this )
    return;

  SpecFile::operator=( rhs );

  if( !m_peaks )
    m_peaks = std::make_shared<SampleNumsToPeakMap>();
  else
    m_peaks->clear();
  m_autoSearchPeaks.clear();
//  m_autoSearchInitialPeaks.clear();

  typedef std::shared_ptr<const PeakDef> PeakShrdPtr;
  if( rhs.m_peaks )
  {
    for( const SampleNumsToPeakMap::value_type &vt : *(rhs.m_peaks) )
    {
      (*m_peaks)[vt.first] = std::make_shared<PeakDeque>();
      for( PeakShrdPtr peak : *(vt.second) )
        (*m_peaks)[vt.first]->push_back( peak );
    }//for( const SampleNumsToPeakMap::value_type &vt : *(rhs.m_peaks) )
  }//if( rhs.m_peaks )
  
  for( const SampleNumsToPeakMap::value_type &vt : rhs.m_autoSearchPeaks )
  {
    m_autoSearchPeaks[vt.first] = std::make_shared<PeakDeque>();
    if( vt.second )
    {
      for( PeakShrdPtr peak : *(vt.second) )
        m_autoSearchPeaks[vt.first]->push_back( peak );
    }
  }//for( const SampleNumsToPeakMap::value_type &vt : rhs.m_autoSearchPeaks )
  
//  for( const SampleNumsToPeakMap::value_type &vt : m_autoSearchInitialPeaks )
//  {
//    m_autoSearchPeaks[vt.first] = std::make_shared<PeakDeque>();
//    for( PeakShrdPtr peak : *(vt.second) )
//      m_autoSearchPeaks[vt.first]->push_back( peak );
//  }//for( const SampleNumsToPeakMap::value_type &vt : *(rhs.m_peaks) )

  if( m_detector != rhs.m_detector )
  {
    if( !!rhs.m_detector )
    {
      m_detector.reset( new DetectorPeakResponse() );
      *m_detector = *rhs.m_detector;
    }else
    {
      m_detector.reset();
    }
  }//if( m_detector != rhs.m_detector )

  m_detectorFromFile = rhs.m_detectorFromFile;  //immutable, so the pointer can be shared

  // PeakFitDetPrefs is shared_ptr<const>, so just copy the pointer
  m_peakFitDetPrefs = rhs.m_peakFitDetPrefs;

  *m_displayType = *rhs.m_displayType;
  *m_displayedSampleNumbers = *rhs.m_displayedSampleNumbers;
  *m_displayedDetectors = *rhs.m_displayedDetectors;
  
  // The stored documents are never modified, so can be shared.
  m_toolStates = rhs.m_toolStates;

#if( USE_LLM_INTERFACE )
  m_llmConversationHistory = rhs.m_llmConversationHistory;
  m_llmHistoryCopies = rhs.m_llmHistoryCopies;
  if( WApplication::instance() )
    updateLlmHistoryCopies();  //`*this` may be for another thread, like that of a batch analysis
#endif
  
  m_radItems = rhs.m_radItems;
  m_radItemStates = rhs.m_radItemStates;
  
  m_fileWasFromInterSpec = rhs.m_fileWasFromInterSpec;
  
  // A copy is a different file, so must not be connected to the database state of the original
  m_dbStateId = -1;
}//void uniqueCopyContents( const SpecMeas &rhs )


SpecMeas::~SpecMeas()
{
  // Signal any in-flight peak search workers that they should abort on their
  //  next cooperative check.  The workers hold their own shared_ptr to the
  //  atomic, so flipping it here is safe even though `this` is being destroyed.
  cancel_in_progress_peak_search();

  std::lock_guard<std::recursive_mutex> scoped_lock( mutex_ );

//  cerr << "About to delete " << filename()
//       << ", connected=" << m_aboutToBeDeleted.isConnected()
//       << endl;

  m_aboutToBeDeleted.emit();

//  bool has_unique = false;
//  for( const std::shared_ptr<SpecUtils::Measurement> &p : measurements_ )
//  {
//    if( p && p->gamma_counts_ && p->gamma_counts_.unique() )
//    {
//      has_unique = true;
//      break;
//    }//if( the gamma_counts is unique )
//  }//if( measurements_.size() && measurements_[0] )

//  if( has_unique )
//    cerr << "\nSpecMeas destructing unique copy of '" << filename_ << "'" << endl;
}//SpecMeas destructor


std::shared_ptr<std::atomic<bool>> SpecMeas::peak_search_cancel_flag() const
{
  std::lock_guard<std::mutex> lock( m_peakSearchCanceledMutex );
  if( !m_peakSearchCanceled )
    m_peakSearchCanceled = std::make_shared<std::atomic<bool>>( false );
  return m_peakSearchCanceled;
}//peak_search_cancel_flag()


void SpecMeas::cancel_with_peak_search( const std::shared_ptr<std::atomic<bool>> &flag ) const
{
  if( !flag )
    return;

  const std::shared_ptr<std::atomic<bool>> search_flag = peak_search_cancel_flag();

  std::lock_guard<std::mutex> lock( m_peakSearchCanceledMutex );
  if( search_flag->load() )
    flag->store( true );

  // Work that has ended has let go of its flag
  m_cancelWithPeakSearch.erase( std::remove_if( begin(m_cancelWithPeakSearch), end(m_cancelWithPeakSearch),
    []( const std::weak_ptr<std::atomic<bool>> &f ){ return f.expired(); } ), end(m_cancelWithPeakSearch) );
  m_cancelWithPeakSearch.push_back( flag );
}//cancel_with_peak_search(...)


void SpecMeas::cancel_in_progress_peak_search()
{
  std::lock_guard<std::mutex> lock( m_peakSearchCanceledMutex );
  if( m_peakSearchCanceled )
    m_peakSearchCanceled->store( true, std::memory_order_release );

  for( const std::weak_ptr<std::atomic<bool>> &weak_flag : m_cancelWithPeakSearch )
  {
    if( const std::shared_ptr<std::atomic<bool>> flag = weak_flag.lock() )
      flag->store( true, std::memory_order_release );
  }
  m_cancelWithPeakSearch.clear();
}//cancel_in_progress_peak_search()


void SpecMeas::save2012N42FileInClientThread( std::shared_ptr<SpecMeas> info,
                                         const std::string filename,
                                         std::function<void()> error_callback,
                                         std::function<void()> success_callback )
{
  if( !info )
  {
    if( error_callback )
      error_callback();
    return;
  }//if( !info )
  
  const std::shared_ptr<SampleNumsToPeakMap> peaks = std::make_shared<SampleNumsToPeakMap>();
  if( info->m_peaks )
  {
    for( const SampleNumsToPeakMap::value_type &samples_peaks : *info->m_peaks )
    {
      if( samples_peaks.second )
        (*peaks)[samples_peaks.first] = std::make_shared<PeakDeque>( *samples_peaks.second );
    }
  }//if( info->m_peaks )
  
#if( USE_LLM_INTERFACE )
  info->updateLlmHistoryCopies();
#endif
  
  std::function<void()> worker = [info, peaks, filename, error_callback, success_callback](){
    if( info->save2012N42File( filename, error_callback, peaks ) && success_callback )
      success_callback();
  };

  WServer *server = WServer::instance();  //can this ever be NULL?
  if( server )
  {
    // Qualified call bypasses WIOService::post()'s internal strand (which would
    // otherwise serialize all background work).  See WIOService::schedule().
    boost::asio::post( server->ioService(), worker );
  }else
  {
    //Probably wont ever get here - but just incase
    cerr << "SpecMeas::save2012N42FileInClientThread(...)\n\tWarning: couldnt get WServer - not good" << endl << endl;
    worker();
  }//if( server ) / else
}//save2012N42FileInClientThread(...)


bool SpecMeas::save2012N42File( const std::string &filename )
{
  std::lock_guard<std::recursive_mutex> scoped_lock( mutex_ );
  
#ifdef _WIN32
  const std::wstring wfilename = SpecUtils::convert_from_utf8_to_utf16(filename);
  ofstream ofs( wfilename.c_str(), ios::binary|ios::out );
#else
  ofstream ofs( filename.c_str(), ios::binary|ios::out );
#endif

  // `write_2012_N42` only says if the contents could be created, not if they all made it to disk (e.g., disk full)
  return ofs.is_open() && write_2012_N42( ofs ) && ofs.flush();
}//bool save2012N42File( const std::string &filename );


bool SpecMeas::save2012N42File( const std::string &filename,
                              std::function<void()> error_callback,
                              std::shared_ptr<const SampleNumsToPeakMap> peaks )
{
  bool status = false;
  
  {
    std::lock_guard<std::recursive_mutex> scoped_lock( mutex_ );
    m_peaksToWrite = peaks;
    
    try
    {
      status = save2012N42File( filename );
    }catch( const std::exception &e )
    {
      cerr << "SpecMeas::save2012N42File(...)\n\tCaught: " << e.what() << endl;
    }catch( ... )
    {
      cerr << "SpecMeas::save2012N42File(...)\n\tCaught unknown exception" << endl;
    }
    
    m_peaksToWrite = nullptr;
  }
  
  // `mutex_` must not be locked here; `SpectraFileHeader` locks its own mutex, and then ours, so its callback
  //  locking them in the opposite order could deadlock.
  if( !status && error_callback )
    error_callback();
  
  return status;
}//bool save2012N42File(...)


const char *SpecMeas::toString( const XmlPeakSource source )
{
  switch( source )
  {
    case UserPeaks:                   return "UserPeaks";
    case AutomatedSearchPeaks:        return "AutomatedSearchPeaks";
//    case AutomatedSearchInitialPeaks: return "AutomatedSearchInitialPeaks";
  }//switch( source )
  
  assert( 0 );
  return "";
}

SpecMeas::XmlPeakSource SpecMeas::xmlPeakSourceFromString( const string &val )
{
  if( val == "UserPeaks" )
    return UserPeaks;
//  if( val == "AutomatedSearchPeaks" )
//    return AutomatedSearchPeaks;
  if( val != "AutomatedSearchPeaks" )
    throw runtime_error( string(val) + " is not a valid SpecMeas::XmlPeakSource" );
  return AutomatedSearchPeaks;
  
//  if( val != "AutomatedSearchInitialPeaks" )
//    throw runtime_error( string(val) + " is not a valid SpecMeas::XmlPeakSource" );
  
//  return AutomatedSearchPeaks;
}//xmlPeakSourceFromString


void SpecMeas::addPeaksToXmlHelper( const SpecMeas::SampleNumsToPeakMap &inpeaks,
                    const SpecMeas::XmlPeakSource source,
                    rapidxml::xml_node<char> *peaksnode,
                    std::map<std::shared_ptr<PeakContinuum>,int> &continuums,
                    std::map<std::shared_ptr<const PeakDef>,int> &peakids )
{
  using namespace rapidxml;
  
  /* ToDo: use N42 MeasurementGroupReferences to match peaks up to their
           respective sample numbers (and also for analysis results and source
           shielding model), so we can a) be more N42 compliant, but b) use a
           a construct that isnt as fragile as sample number (which isnt really
           a thing in N42 files).
   */
  
  rapidxml::xml_document<char> *doc = peaksnode->document();
  
  const char *typeval = toString( source );
  
  
  for( SampleNumsToPeakMap::const_iterator iter = inpeaks.begin();
      iter != inpeaks.end(); ++iter )
  {
    const std::set<int> &nums = iter->first;
    const PeakDequeShrdPtr &peaks = iter->second;
    if( !peaks || peaks->empty() )
      continue;
    
    vector<int> thesepeakids;
    for( PeakDeque::const_iterator i = peaks->begin(); i != peaks->end(); ++i )
    {
      std::map<std::shared_ptr<const PeakDef>,int>::const_iterator pos;
      pos = peakids.find( *i );
      if( pos != peakids.end() )
      {
        thesepeakids.push_back( pos->second );
      }else
      {
        const int index = static_cast<int>( peakids.size() + 1 );
        peakids[*i] = index;
        thesepeakids.push_back( index );
        rapidxml::xml_node<char> *node = (*i)->toXml( peaksnode, peaksnode, continuums );
        
        if( node )
        {
          const string idstr = std::to_string( index );
          const char *value = doc->allocate_string( idstr.c_str() );
          xml_attribute<char> *attr = doc->allocate_attribute( "id", value );
          node->append_attribute( attr );
        }//if( node )
      }//
    }//for( PeakDeque::const_iterator i = peaks->begin(); i != peaks->end(); ++i )
    
    assert( thesepeakids.size() == peaks->size() );
    
    xml_node<char> *peaksset = doc->allocate_node( node_element, "PeakSet" );
    peaksnode->append_node( peaksset );
    
    xml_attribute<char> *typeatt = doc->allocate_attribute( "source", typeval );
    peaksset->append_attribute( typeatt );
    
    stringstream samples, thesepeakidstr;
    for( set<int>::const_iterator i = nums.begin(); i != nums.end(); ++i )
      samples << (i==nums.begin()?"": " ") << *i;
    
    for( vector<int>::const_iterator i = thesepeakids.begin(); i != thesepeakids.end(); ++i )
      thesepeakidstr << (i==thesepeakids.begin()?"": " ") << *i;
    
    const char *val = doc->allocate_string( samples.str().c_str() );
    xml_node<char> *samplenode = doc->allocate_node( node_element, "SampleNumbers", val );
    peaksset->append_node( samplenode );
    
    val = doc->allocate_string( thesepeakidstr.str().c_str() );
    xml_node<char> *peakidnode = doc->allocate_node( node_element, "PeakIds", val );
    peaksset->append_node( peakidnode );
  }//for( iterate over peaks
}//void addPeaksToXmlHelper(...)


std::shared_ptr<const SpecMeas::SampleNumsToPeakMap> SpecMeas::peaksToWrite() const
{
  if( m_peaksToWrite )
    return m_peaksToWrite;
  return m_peaks;
}


void SpecMeas::addPeaksToXml( rapidxml::xml_node<char> *peaksnode ) const
{
  std::lock_guard<std::recursive_mutex> scoped_lock( mutex_ );
  
  const std::shared_ptr<const SampleNumsToPeakMap> user_peaks = peaksToWrite();
  if( !user_peaks )
    return;
  
  rapidxml::xml_document<char> *doc = peaksnode->document();
  
  rapidxml::xml_attribute<char> *versionatt = peaksnode->first_attribute( "version", 7 );
  char peakxmlverstr[12];
  snprintf( peakxmlverstr, sizeof(peakxmlverstr), "%i", sm_peakXmlSerializationVersion );
  
  if( !versionatt )
  {
    const char *value = doc->allocate_string( peakxmlverstr );
    versionatt = doc->allocate_attribute( "version", value );
    peaksnode->append_attribute( versionatt );
  }else
  {
    if( SpecUtils::xml_value_str(versionatt) != peakxmlverstr )
      throw runtime_error( "SpecMeas::addPeaksToXml: Invalid peak XML version" );
  }
  
  std::map<std::shared_ptr<const PeakDef>,int> peakids;
  std::map<std::shared_ptr<PeakContinuum>,int> continuumids;
  addPeaksToXmlHelper( *user_peaks, UserPeaks, peaksnode, continuumids, peakids );
  addPeaksToXmlHelper( m_autoSearchPeaks, AutomatedSearchPeaks, peaksnode, continuumids, peakids );
//  addPeaksToXmlHelper( m_autoSearchInitialPeaks, AutomatedSearchInitialPeaks, peaksnode, continuumids, peakids );
}//void addPeaksToXml(...)



void SpecMeas::addPeaksFromXml( const ::rapidxml::xml_node<char> *peaksnode )
{
  using namespace rapidxml;
  std::lock_guard<std::recursive_mutex> scoped_lock( mutex_ );
  
  if( !m_peaks )
    m_peaks = std::make_shared<SampleNumsToPeakMap>();
  
  int version = 1;
  const xml_attribute<char> *version_att = peaksnode->first_attribute("version",7);
  const std::string versionstr = SpecUtils::xml_value_str( version_att );
  if( versionstr.size() )
  {
    if( !(stringstream(versionstr) >> version) )
      cerr << "Failed to extract integer version from Peak element; '"
           << versionstr << "' is not an integer.  Assuming version 1" << endl;
  }//if( versionstr.size() )
  
  // A peak, or continuum, that can not be read (e.g., of a type added by a newer InterSpec) is left out, so
  //  the other peaks are still loaded.
  size_t num_unread_peaks = 0;
  string first_error;
  vector<string> source_updates;
  const auto note_error = [&first_error]( const std::exception &e ){
    if( first_error.empty() )
      first_error = e.what();
  };//note_error lambda
  
  std::map<int,std::shared_ptr<PeakContinuum> > continuums;
  for( const xml_node<char> *node = peaksnode->first_node("PeakContinuum",13);
      node; node = node->next_sibling("PeakContinuum",13) )
  {
    try
    {
      std::shared_ptr<PeakContinuum> continuum( new PeakContinuum() );
      int contId;
      continuum->fromXml( node, contId );
      continuums[contId] = continuum;
    }catch( std::exception &e )
    {
      note_error( e );  //reading its peaks will fail, as they wont have a continuum
    }
  }//for( loop over PeakContinuum nodes )
  
  if( version < 2 )
  {
    if( peaksnode->first_node("Peak") )
      throw runtime_error( "There can not be any Peak nodes under the Peaks"
                           " node for version 1 (or unversioned) XML." );
    
    for( const xml_node<char> *node = peaksnode->first_node("PeakSet",7);
         node; node = node->next_sibling("PeakSet",7) )
    {
      xml_node<char> *samples_node = node->first_node( "SampleNumbers", 13 );
      if( !samples_node || !samples_node->value() )
        throw runtime_error( "Did not find SampleNumbers under PeakSet" );
    
      std::vector<int> samplenumvec;
      if( !SpecUtils::split_to_ints( samples_node->value(), samples_node->value_size(), samplenumvec ) )
        throw runtime_error( "PeakSet has invalid SampleNumbers" );
      const set<int> samplenums( begin(samplenumvec), end(samplenumvec) );
    
      PeakDequeShrdPtr peaks = std::make_shared<PeakDeque>();
    
      for( const xml_node<char> *peak_node = node->first_node("Peak",4);
          peak_node; peak_node = peak_node->next_sibling("Peak",4) )
      {
        try
        {
          std::shared_ptr<PeakDef> peak( new PeakDef() );
          peak->fromXml( peak_node, continuums, &source_updates );
          peaks->push_back( peak );
        }catch( std::exception &e )
        {
          num_unread_peaks += 1;
          note_error( e );
        }
      }//for( loop over Peak nodes )
    
      (*m_peaks)[samplenums] = peaks;
    }//for( loop over PeakSet nodes )
  }else if( version < 3 )
  {
    std::map<int,std::shared_ptr<const PeakDef> > id_to_peak;
    
    //Go through and read in all peaks and continuums
    for( const xml_node<char> *peak_node = peaksnode->first_node("Peak",4);
        peak_node; peak_node = peak_node->next_sibling("Peak",4) )
    {
      try
      {
        std::shared_ptr<PeakDef> peak( new PeakDef() );
        peak->fromXml( peak_node, continuums, &source_updates );
      
        const xml_attribute<char> *idatt = peak_node->first_attribute( "id" );
        const string peakidstr = SpecUtils::xml_value_str( idatt );
      
        if( peakidstr.empty() )
          throw runtime_error( "Peak elements must have a \"id\" attribute." );
      
        int peakid;
        if( !(stringstream(peakidstr) >> peakid) )
          throw runtime_error( "Peak \"id\" attribute must be numerical: '"
                               + peakidstr + "' invalid" );
        if( id_to_peak.count(peakid) )
          throw runtime_error( "Peak elements \"id\" attribute must have a unique value: " + peakidstr );
      
        id_to_peak[peakid] = peak;
      }catch( std::exception &e )
      {
        num_unread_peaks += 1;
        note_error( e );
      }
    }//for( loop over Peak nodes )
    
    
    for( const xml_node<char> *node = peaksnode->first_node("PeakSet",7);
        node; node = node->next_sibling("PeakSet",7) )
    {
      PeakDequeShrdPtr peaks = std::make_shared<PeakDeque>();
      const string srcstr = SpecUtils::xml_value_str( node->first_attribute( "source", 6 ) );
      const XmlPeakSource source = xmlPeakSourceFromString( srcstr );
      
      xml_node<char> *samples_node = node->first_node( "SampleNumbers", 13 );
      if( !samples_node || !samples_node->value() )
        throw runtime_error( "Did not find SampleNumbers under PeakSet" );
      
      xml_node<char> *peakid_node = node->first_node( "PeakIds", 7 );
      if( !peakid_node || !peakid_node->value_size() )
        throw runtime_error( "Did not find PeakIds under PeakSet" );
      
      std::vector<int> samplenumvec, peakids;
      SpecUtils::split_to_ints( samples_node->value(), samples_node->value_size(), samplenumvec );
      SpecUtils::split_to_ints( peakid_node->value(), peakid_node->value_size(), peakids );
      const set<int> samplenums( begin(samplenumvec), end(samplenumvec) );
      
      for( const int peakid : peakids )
      {
        const map<int,std::shared_ptr<const PeakDef> >::const_iterator iter
                                                    = id_to_peak.find( peakid );
        if( iter != id_to_peak.end() )
          peaks->push_back( iter->second );
        else if( !num_unread_peaks )
          throw runtime_error( "Could not find peak with id '"
                               + std::to_string(peakid)
                               + "' in the XML for sample numbers '"
                               + SpecUtils::xml_value_str(samples_node) );
      }//for( const int peakid : peakids )
      
      //The problem here is that the sample numbers can change; what we need to
      //  do is create a <RadMeasurementGroup> and use this to associate peaks
      //  with measurements.  We should also do the same for analysis, and also
      //  dispalyed sample numbers
      
      switch( source )
      {
        case UserPeaks:
          (*m_peaks)[samplenums] = peaks;
        break;
          
        case AutomatedSearchPeaks:
          // Without an entry, the search will be done again
          if( peaks->size() == peakids.size() )
            m_autoSearchPeaks[samplenums] = peaks;
        break;
          
//        case AutomatedSearchInitialPeaks:
//          m_autoSearchInitialPeaks[samplenums] = peaks;
//        break;
      }//switch( source )
    }//for( loop over peaksets )
    
  }else
  {
    throw runtime_error( "Invalid version attribute for the Peak element" );
  }
  
  if( num_unread_peaks )
    parse_warnings_.push_back( std::to_string(num_unread_peaks) + " of the InterSpec peaks in the N42 file could not"
                               " be read, and will not be shown: " + first_error );
  
  // The message of an earlier time is saved with the file
  const string updates_msg_start = "The gammas listed for some reactions have been corrected since the peaks in this file were"
                                   " saved, so the sources of some peaks were updated: ";
  parse_warnings_.erase( std::remove_if( begin(parse_warnings_), end(parse_warnings_),
                                         [&updates_msg_start]( const string &msg ) -> bool {
                                           return SpecUtils::starts_with( msg, updates_msg_start.c_str() );
                                         } ), end(parse_warnings_) );
  
  if( !source_updates.empty() )
  {
    // Peaks of different samples usually share their sources; say each update once
    const set<string> unique_updates( begin(source_updates), end(source_updates) );
    string msg = updates_msg_start;
    for( const string &update : unique_updates )
      msg += ((update == *begin(unique_updates)) ? "" : "; ") + update;
    parse_warnings_.push_back( msg + "." );
  }//if( !source_updates.empty() )
}//void addPeaksFromXml( ::rapidxml::xml_node<char> *peaksnode );


const char *SpecMeas::toolStateXmlName( const ToolState type )
{
  switch( type )
  {
    case ToolState::ShieldingSourceFit: return "ShieldingSourceFit";
    case ToolState::RelActManual:       return "RelActManualGui";
    case ToolState::RelActAuto:         return "RelActCalcAuto";
    case ToolState::NumToolStates:      break;
  }//switch( type )

  assert( 0 );
  throw std::logic_error( "SpecMeas::toolStateXmlName: invalid type" );
}//const char *toolStateXmlName( const ToolState type )


std::shared_ptr<const rapidxml::xml_document<char>> SpecMeas::toolState( const ToolState type,
                                                                        const std::set<int> &samples,
                                                                        bool *is_exact ) const
{
  std::lock_guard<std::recursive_mutex> scoped_lock( mutex_ );
  return m_toolStates.at( static_cast<size_t>(type) ).forSamples( samples, is_exact );
}


std::shared_ptr<const rapidxml::xml_document<char>> SpecMeas::toolState( const ToolState type ) const
{
  std::lock_guard<std::recursive_mutex> scoped_lock( mutex_ );
  return m_toolStates.at( static_cast<size_t>(type) ).mostRecent();
}


void SpecMeas::setToolState( const ToolState type, const std::set<int> &samples,
                             std::unique_ptr<rapidxml::xml_document<char>> &&doc )
{
  std::lock_guard<std::recursive_mutex> scoped_lock( mutex_ );

  SampleKeyedToolStates &states = m_toolStates.at( static_cast<size_t>(type) );
  const bool changed = states.set( samples, SampleKeyedToolStates::DocPtr( std::move(doc) ) );
  if( changed )
    modified_ = modifiedSinceDecode_ = true;
}//void setToolState(...)


void SpecMeas::markToolStateUsed( const ToolState type, const std::set<int> &samples )
{
  std::lock_guard<std::recursive_mutex> scoped_lock( mutex_ );
  m_toolStates.at( static_cast<size_t>(type) ).markUsed( samples );
}


const SampleKeyedToolStates &SpecMeas::toolStates( const ToolState type ) const
{
  std::lock_guard<std::recursive_mutex> scoped_lock( mutex_ );
  return m_toolStates.at( static_cast<size_t>(type) );
}


void SpecMeas::setToolStates( const ToolState type, const SampleKeyedToolStates &states )
{
  std::lock_guard<std::recursive_mutex> scoped_lock( mutex_ );
  m_toolStates.at( static_cast<size_t>(type) ) = states;
  modified_ = modifiedSinceDecode_ = true;
}


void SpecMeas::clearToolStates( const ToolState type )
{
  std::lock_guard<std::recursive_mutex> scoped_lock( mutex_ );

  SampleKeyedToolStates &states = m_toolStates.at( static_cast<size_t>(type) );
  if( !states.empty() )
  {
    states.clear();
    modified_ = modifiedSinceDecode_ = true;
  }
}//void clearToolStates( const ToolState type )


std::shared_ptr<const rapidxml::xml_document<char>> SpecMeas::shieldingSourceModel( const std::set<int> &samples,
                                                                                   bool *is_exact ) const
{
  return toolState( ToolState::ShieldingSourceFit, samples, is_exact );
}


std::shared_ptr<const rapidxml::xml_document<char>> SpecMeas::shieldingSourceModel() const
{
  return toolState( ToolState::ShieldingSourceFit );
}


#if( USE_REL_ACT_TOOL )
namespace
{
  std::unique_ptr<RelActCalcAuto::RelActAutoGuiState>
    rel_act_auto_state_from_doc( const std::shared_ptr<const rapidxml::xml_document<char>> &doc )
  {
    const rapidxml::xml_node<char> *base_node = doc ? doc->first_node( "RelActCalcAuto" ) : nullptr;
    if( !base_node )
      return nullptr;

    std::unique_ptr<RelActCalcAuto::RelActAutoGuiState> state = std::make_unique<RelActCalcAuto::RelActAutoGuiState>();
    try
    {
      state->deSerialize( base_node );
    }catch( std::exception &e )
    {
      // Log error but don't throw - return nullptr to indicate failure
      cerr << "SpecMeas::getRelActAutoGuiState(): Error deserializing state: " << e.what() << endl;
      return nullptr;
    }

    return state;
  }//rel_act_auto_state_from_doc(...)
}//namespace


std::unique_ptr<RelActCalcAuto::RelActAutoGuiState> SpecMeas::getRelActAutoGuiState( const std::set<int> &samples,
                                                                                      bool *is_exact ) const
{
  return rel_act_auto_state_from_doc( toolState( ToolState::RelActAuto, samples, is_exact ) );
}


std::unique_ptr<RelActCalcAuto::RelActAutoGuiState> SpecMeas::getRelActAutoGuiState() const
{
  return rel_act_auto_state_from_doc( toolState( ToolState::RelActAuto ) );
}


void SpecMeas::setRelActAutoGuiState( const std::set<int> &samples, const RelActCalcAuto::RelActAutoGuiState *state )
{
  std::unique_ptr<rapidxml::xml_document<char>> doc;
  if( state )
  {
    doc = std::make_unique<rapidxml::xml_document<char>>();
    state->serialize( doc.get() );  //May throw
  }

  setToolState( ToolState::RelActAuto, samples, std::move(doc) );
}//void setRelActAutoGuiState( const std::set<int> &samples, const RelActCalcAuto::RelActAutoGuiState *state )
#endif //#if( USE_REL_ACT_TOOL )


#if( USE_LLM_INTERFACE )
std::shared_ptr<std::vector<std::shared_ptr<LlmInteraction>>> SpecMeas::llmConversationHistory( const std::set<int> &samplenums ) const
{
  std::lock_guard<std::recursive_mutex> scoped_lock( mutex_ );

  auto pos = m_llmConversationHistory.find( samplenums );
  if( pos != m_llmConversationHistory.end() )
    return pos->second;

  return nullptr;
}


void SpecMeas::setLlmConversationHistory( const std::set<int> &samplenums, std::shared_ptr<std::vector<std::shared_ptr<LlmInteraction>>> history )
{
  std::lock_guard<std::recursive_mutex> scoped_lock( mutex_ );
  
  bool is_diff = true;
  
  auto pos = m_llmConversationHistory.find( samplenums );
  if( pos != m_llmConversationHistory.end() && !modified_ )
  {
    // Check if the history is actually different
    is_diff = (pos->second != history);
  }
  
  m_llmConversationHistory[samplenums] = history;
  m_llmHistoryCopies[samplenums] = copy_conversations( history );
  
  if( is_diff )
    modified_ = modifiedSinceDecode_ = true;
}


void SpecMeas::removeLlmConversationHistory( const std::set<int> &samplenums )
{
  std::lock_guard<std::recursive_mutex> scoped_lock( mutex_ );
  
  auto pos = m_llmConversationHistory.find( samplenums );
  if( pos != m_llmConversationHistory.end() )
  {
    m_llmConversationHistory.erase( pos );
    m_llmHistoryCopies.erase( samplenums );
    modified_ = modifiedSinceDecode_ = true;
  }
}


std::set<std::set<int>> SpecMeas::sampleNumsWithLlmHistory() const
{
  std::lock_guard<std::recursive_mutex> scoped_lock( mutex_ );
  
  std::set<std::set<int>> sample_sets;
  for( const auto &entry : m_llmConversationHistory )
    sample_sets.insert( entry.first );
  
  return sample_sets;
}


void SpecMeas::removeAllLlmConversationHistory()
{
  std::lock_guard<std::recursive_mutex> scoped_lock( mutex_ );
  
  if( !m_llmConversationHistory.empty() )
  {
    m_llmConversationHistory.clear();
    m_llmHistoryCopies.clear();
    modified_ = modifiedSinceDecode_ = true;
  }
}


void SpecMeas::updateLlmHistoryCopies()
{
  std::lock_guard<std::recursive_mutex> scoped_lock( mutex_ );
  
  m_llmHistoryCopies.clear();
  for( const SampleNumsToLlmHistoryMap::value_type &samples_history : m_llmConversationHistory )
    m_llmHistoryCopies[samples_history.first] = copy_conversations( samples_history.second );
}//void updateLlmHistoryCopies()
#endif //#if( USE_LLM_INTERFACE )

bool SpecMeas::write_2006_N42( std::ostream &ostr ) const
{
  std::lock_guard<std::recursive_mutex> scoped_lock( mutex_ );
  
  {
    stringstream temporary;
    SpecFile::write_2006_N42( temporary );
    string content = temporary.str();
    size_t pos = content.find( "</N42InstrumentData>" );
    if( pos == string::npos )
    {
      cerr << "Failed to find N42InstrumentData closing tag" << endl;
      ostr << content;
      return false;
    }
    
    ostr << content.substr( 0, pos );
  }
  
  
  {//begin codeblock to write SpecMeas specific stuff
    using namespace rapidxml;
    xml_document<char> doc;
    
    xml_node<char> *peaksnode = doc.allocate_node( node_element, "Peaks" );
    doc.append_node( peaksnode );
    
    xml_node<char> *interspecnode = appendSpecMeasStuffToXml( &doc );

    string data;
    rapidxml::print( std::back_inserter(data), *interspecnode, 0 );
    
    ostr << data << "\r\n";
  }//end codeblock to write SpecMeas specific stuff
  
  ostr << "</N42InstrumentData>" << "\r\n";
  
  return !ostr.bad();
}//bool write_2006_N42( std::ostream &ostr ) const




bool SpecMeas::write_iaea_spe( std::ostream &output,
                            std::set<int> sample_nums,
                            const std::set<int> &det_nums ) const
{
  std::lock_guard<std::recursive_mutex> scoped_lock( mutex_ );
  
  map<set<int>, PeakDequeShrdPtr>::const_iterator peakiter;
  
  if( m_peaks )
    peakiter = m_peaks->find(sample_nums);
  
  //If we dont have additional peak information to write to the file, we can
  //  just call SpecUtils::SpecFile's version of this function and return.
  if( !m_peaks || peakiter == m_peaks->end() || !peakiter->second || peakiter->second->empty() )
    return SpecFile::write_iaea_spe( output, sample_nums, det_nums );
  
  
  //To convert from peak energy to channel number, we need the same energy
  //  calibration as the spectrum uses
  if( sample_nums.empty() )
    sample_nums = sample_numbers_;
  
  vector<string> detnames;
  assert( detector_numbers_.size() == detector_names_.size() );
  
  if( det_nums.empty() )
  {
    detnames = detector_names_;
  }else
  {
    for( const int detnum : det_nums )
    {
      const auto pos = std::find( begin(detector_numbers_), end(detector_numbers_), detnum );
      if( pos != end(detector_numbers_) )
        detnames.push_back( detector_names_[pos - begin(detector_numbers_)] );
      else
        throw runtime_error( "write_iaea_spe: invalid detector number (" + to_string(detnum) +")" );
    }//for( const int detnum : det_nums )
  }//if( we want all detectors ) / else
  
  
  std::shared_ptr<SpecUtils::Measurement> summed = sum_measurements( sample_nums, detnames, nullptr );
  if( !summed )
    return SpecFile::write_iaea_spe( output, sample_nums, det_nums );
  
  
  //Call SpecUtils::SpecFile's version of this function, and get rid of last line,
  //  then append peak information.
  stringstream strm;
  if( !SpecFile::write_iaea_spe( strm, sample_nums, det_nums ) )
    return false;
  
  //Lets get rid of the trailing: "$ENDRECORD:\r\n"
  //const stringstream::pos_type pos = strm.tellg();  //seems to give zero
  string str = strm.str();
  if( str.size() > 13 )
    str = str.substr( 0, str.size() - 13 );
  output << str;
  
  const deque< std::shared_ptr<const PeakDef> > &peaks = *peakiter->second;
  
  // I think PEAKLABELS is a PeakEasy specific addition, and we do not read them back in.
  // PEAK_INFO_CSV is a InterSpec specific addition we will read back in
  if( !peaks.empty() )
  {
    output << "$PEAKLABELS:\r\n";
    
    for( deque< std::shared_ptr<const PeakDef> >::const_iterator iter = peaks.begin();
        iter != peaks.end(); ++iter )
    {
      const PeakDef &peak = **iter;
      
      if( peak.userLabel().size() || peak.hasSourceGammaAssigned() )
      {
        // The channel should be a floating point number
        double channel = 0.0;
        const shared_ptr<const SpecUtils::EnergyCalibration> energycal = summed->energy_calibration();
        try
        {
          if( energycal && (energycal->type() != SpecUtils::EnergyCalType::InvalidEquationType) )
          {
            try
            {
              if( peak.xrayElement() || peak.nuclearTransition() || peak.reaction() )
                channel = energycal->channel_for_energy( peak.gammaParticleEnergy() );
              else
                channel = energycal->channel_for_energy( peak.mean() );
            }catch(...)
            {
              channel = energycal->channel_for_energy( peak.mean() );
            }
          }//if( we have energy calibration info - which we should )
        }catch(...)
        {
          // We probably shouldnt really get to here unless the peak is outside of reasonable range
          //  of the energy calibration
          continue;
        }
        
        string label = peak.userLabel();
        if( peak.parentNuclide() )
          label += " " + peak.parentNuclide()->symbol;
        if( peak.xrayElement() )
          label += " " + peak.xrayElement()->symbol + " xray";
        if( peak.reaction() )
          label += " " + peak.reaction()->name();
        if( peak.isSumPeak() && !peak.sourceName().empty() )
          label += " " + peak.sourceName();
        
        switch( peak.sourceGammaType() )
        {
          case PeakDef::NormalGamma:                            break;
          case PeakDef::AnnihilationGamma: label += " annih."; break;
          case PeakDef::SingleEscapeGamma: label += " s.e.";   break;
          case PeakDef::DoubleEscapeGamma: label += " d.e.";   break;
          case PeakDef::XrayGamma:         label += " xray";   break;
          case PeakDef::SumPeak:           label += " sum";    break;
        }//switch( peak.sourceGammaType() )
        
        SpecUtils::ireplace_all( label, "\r\n", " " );
        SpecUtils::ireplace_all( label, "\r", " " );
        SpecUtils::ireplace_all( label, "\n", " " );
        SpecUtils::ireplace_all( label, "\"", "&quot;" );
        SpecUtils::ireplace_all( label, "  ", " " );
        
        if( label.size() && label[0]==' ' )
          label = label.substr( 1, label.size() - 1 );
        
        if( label.size() )
          output << channel << ", \"" << label << "\"\r\n";
      }//if( there is a label for the peak )
    }//for( loop over peaks )
    
    // Now add PEAK_INFO_CSV
    shared_ptr<const SpecUtils::Measurement> summed;
    if( measurements_.size() == 1 )
      summed = measurements_[0];
    else
      summed = sum_measurements( sample_nums, detnames, nullptr );
    
    
    if( summed )
    {
      stringstream peak_csv;
      PeakModel::write_peak_csv( peak_csv, filename(), PeakModel::PeakCsvType::Full, peaks, summed );
      
      // Just in case, remove all $ and : characters (should only come from peak labels),
      //  to not confuse parsers
      string peak_csv_str = peak_csv.str();
      SpecUtils::ireplace_all(peak_csv_str, "$", " ");
      SpecUtils::ireplace_all(peak_csv_str, ":", " ");
      SpecUtils::ireplace_all(peak_csv_str, "\t", " ");
      
      // Now write info to file
      output << "$PEAK_INFO_CSV:\r\n" << peak_csv_str << "\r\n";
    }//if( summed )
  }//if( !peaks.empty() )
  
   //$ROI: This group contains the regions of interest marked in the spectrum.
   //      The first line the number of regions, the following lines contain the
   //      start and stop channels for each region.
  
  output << "$ENDRECORD:\r\n";
  
  return true;
}//write_iaea_spe...


bool SpecMeas::load_from_iaea( std::istream &istr )
{
  const size_t start_pos = istr.tellg();
  if( !SpecUtils::SpecFile::load_from_iaea(istr) )
    return false;
  
  const size_t end_pos = istr.tellg();
  const ios::iostate end_state = istr.rdstate();
  istr.clear();
  istr.seekg( start_pos );
  
  string line;
  while( SpecUtils::safe_get_line(istr, line) && (istr.tellg() < end_pos) )
  {
    SpecUtils::trim(line);
    if( !SpecUtils::istarts_with( line, "$PEAK_INFO_CSV:") )
      continue;
    
    stringstream csv;
    while( SpecUtils::safe_get_line(istr, line) && (istr.tellg() < end_pos) )
    {
      SpecUtils::trim(line);
      if( SpecUtils::istarts_with( line, "$") )
        break;
      csv << line << "\r\n";
    }
    
    try 
    {
      shared_ptr<const SpecUtils::Measurement> summed;
      if( measurements_.size() == 1 )
        summed = measurements_[0];
      else
        summed = sum_measurements( sample_numbers_, detector_names_, nullptr );
      
      if( !summed )
        throw runtime_error( "Failed to sum measurement for detector" );
      
      const vector<PeakDef> peaks = PeakModel::csv_to_candidate_fit_peaks( summed, csv );
      
      deque<shared_ptr<const PeakDef>> peakdeque;
      for( const PeakDef &p : peaks )
        peakdeque.push_back( make_shared<PeakDef>(p) );
      
      setPeaks( peakdeque, sample_numbers_ );
      
      break;
    }catch( std::exception &e )
    {
      parse_warnings_.push_back( "IAEA format file contained peaks, but error reading them in: "
                                + string(e.what()) );
    }//try / catch
  }//while( loop over file, looking for "$PEAK_INFO_CSV:" )
  
  istr.seekg( end_pos );
  istr.clear( end_state );
  
  return true;
}//bool SpecMeas::load_from_iaea( std::istream &istr )


void SpecMeas::load_cnf_using_reader( CAMInputOutput::CAMIO &reader )
{
  SpecUtils::SpecFile::load_cnf_using_reader( reader );

  if( measurements_.empty() )
    return;

  assert( measurements_.size() == 1 );
  std::shared_ptr<SpecUtils::Measurement> &meas = measurements_[0];
  assert( meas );

  const shared_ptr<const SpecUtils::EnergyCalibration> cal = meas->energy_calibration();
  const bool valid_cal = (cal && cal->valid()
                          && (cal->type() != SpecUtils::EnergyCalType::UnspecifiedUsingDefaultPolynomial));

  const int sample_num = meas->sample_number_; //This will be 1.

  std::vector<float> fileEneCal;

  shared_ptr<DetectorPeakResponse> det;
  try
  {
    const vector<CAMInputOutput::EfficiencyPoint> &points = reader.GetEfficiencyPoints();

    vector<DetectorPeakResponse::EnergyEffPoint> eff_points;

    for( const CAMInputOutput::EfficiencyPoint &p : points )
    {
      DetectorPeakResponse::EnergyEffPoint ep;
      ep.energy = p.Energy;
      ep.efficiency = p.Efficiency;
      ep.efficiencyUncert = p.EfficiencyUncertainty;
      eff_points.push_back( std::move(ep) );
    }//for( const CAMInputOutput::EfficiencyPoint &p : points )

    if( eff_points.size() > 2 )
    {
      //const CAMInputOutput::CAMIO::EfficiencyModel eff_model = reader.GetEfficiencyModel(); //
      // In principle, depending on `eff_model`, we could instead use `MakeDrfFit::performEfficiencyFit(...)`...

      det = make_shared<DetectorPeakResponse>();
      const float detDiameter = 0.0f;
      // I'm not actually sure how to, or if we can, know what type of efficiency this is
      const DetectorPeakResponse::EffGeometryType geom_type = DetectorPeakResponse::EffGeometryType::FixedGeomTotalAct;
      det->setEfficiencyPoints( eff_points, detDiameter, -1.0, geom_type );
      m_detector = det;
    }//if( eff_points.size() > 2 )
  }catch( std::exception & )
  {
    det.reset();
  }//try / catch to get efficiency

  // If we have efficiency, try to get shape info
  if( det )
  {
    cout << "Got shape cal: [";  //[0.872247, 0.0260896, 0, 0, ]
    try
    {
      // The FWHM is `B0 + B1*sqrt(energy)`; the third and fourth values are for the peaks low tail
      vector<float> coeffs = reader.GetShapeCalibration();
      if( coeffs.size() > 2 )
        coeffs.resize( 2 );
      while( !coeffs.empty() && (coeffs.back() == 0.0f) )
        coeffs.pop_back();

      if( coeffs.size() == 2 )
        det->setFwhmCoefficients( coeffs, DetectorPeakResponse::ResolutionFnctForm::kConstantPlusSqrtEnergy );
    }catch( std::exception & )
    {
      cout << "none";
    }
    cout << "]" << endl;

    m_detectorFromFile = make_shared<const DetectorPeakResponse>( *det );
  }//if( det )


  
  try
  {
    deque<shared_ptr<const PeakDef>> peaks_from_file;

    map<pair<int,int>,shared_ptr<PeakContinuum>> channels_to_roi;

    const vector<CAMInputOutput::Peak> &peaks = reader.GetPeaks();
    for( const CAMInputOutput::Peak &p : peaks )
    {
      if( p.Energy < 1.0 )
        continue;
      
      try
      {
        auto peak = make_shared<PeakDef>( p.Energy, p.FullWidthAtHalfMaximum/2.35482, p.Area );

        if( (p.Centroid > 0.0) && (p.CentroidUncertainty > 0.0) )
          peak->setMeanUncert( p.Energy * p.CentroidUncertainty / p.Centroid );
        if( p.AreaUncertainty > 0.0 )
          peak->setPeakAreaUncert( p.AreaUncertainty );

        // Genie's low tail is the same "Gaussian core stitched to an exponential" function as
        //  InterSpec's GaussExp skew, with Genie's `T` equal to the GaussExp shape parameter
        //  times sigma (see `CAMInputOutput::Peak::LowTail`).  Genie stores an
        //  effectively-infinite `T` to mean "no tail", so only take it when it converts to a
        //  shape parameter InterSpec considers meaningful.
        const double peak_sigma = p.FullWidthAtHalfMaximum / 2.35482;
        if( (p.LowTail > 0.0f) && (peak_sigma > 0.0) )
        {
          const double skew = p.LowTail / peak_sigma;

          double lower_val, upper_val, start_val, step_size;
          const bool has_range = PeakDef::skew_parameter_range( PeakDef::SkewType::GaussExp,
                                          PeakDef::CoefficientType::SkewPar0,
                                          lower_val, upper_val, start_val, step_size );

          if( has_range && (skew >= lower_val) && (skew <= upper_val) )
          {
            peak->setSkewType( PeakDef::SkewType::GaussExp );
            peak->set_coefficient( skew, PeakDef::CoefficientType::SkewPar0 );
          }
        }//if( there might be a real low tail )


        double lower_energy, upper_energy;
        if( valid_cal )
        {
          lower_energy = cal->energy_for_channel(p.LeftChannel);
          upper_energy = cal->energy_for_channel(p.RightChannel + 1);
        }else
        {
          lower_energy = p.Energy - ((p.Centroid - p.LeftChannel) * (p.Energy / p.Centroid));
          upper_energy = p.Energy + ((p.RightChannel - p.Centroid) * (p.Energy / p.Centroid));
        }//if( valid_cal ) / else

        const pair<int,int> channel_pair( p.LeftChannel, p.RightChannel );
        const auto pos = channels_to_roi.find( channel_pair );
        if( pos != end(channels_to_roi) )
        {
          peak->setContinuum( pos->second );
        }else
        {
          // We may be able to parse a little more out of the peak continuum in the future.
          auto cont = make_shared<PeakContinuum>();
          cont->setRange( p.Energy - p.FullWidthAtHalfMaximum, p.Energy + p.FullWidthAtHalfMaximum );
          cont->setType(PeakContinuum::OffsetType::Linear);
          cont->calc_linear_continuum_eqn( measurements_[0], p.Energy, lower_energy, upper_energy, 3, 3 );

          channels_to_roi[channel_pair] = cont;

          peak->setContinuum( cont );
        }//if( pos != end ) / else

/*
        try
        {
          const vector<CAMInputOutput::Line> &lines = reader.GetLines();
          const vector<CAMInputOutput::Nuclide> &nucs = reader.GetNuclides();

          for( const CAMInputOutput::Line &line : lines )
          {
            const CAMInputOutput::Nuclide *cam_nuc = nullptr;
            for( const CAMInputOutput::Nuclide &nuc : nucs )
            {
              if( (nuc.Index >= 0) && (nuc.Index == line.NuclideIndex) )
              {
                cam_nuc = &nuc;
                break;
              }
            }

            if( (fabs(line.Energy - p.Energy) < 0.25*p.FullWidthAtHalfMaximum) && cam_nuc )
            {
              string nuc = cam_nuc->Name;
              SpecUtils::trim( nuc );

              const SandiaDecay::SandiaDecayDataBase *db = DecayDataBaseServer::database();
              const SandiaDecay::Nuclide * nuclide = db ? db->nuclide(nuc) : nullptr;
              if( db && !nuclide && SpecUtils::icontains(nuc, "dau") )
              {
                SpecUtils::ireplace_all(nuc, "dau", "");
                nuclide = db->nuclide(nuc);
              }

              if( nuclide )
              {
                const double window_width = 0.25*p.FullWidthAtHalfMaximum;
                PeakModel::setNuclide( *peak, PeakDef::SourceGammaType::NormalGamma, nuclide, line.Energy, window_width );
              }
            }
          }//for( const CAMInputOutput::Line &line : lines )

        }catch( std::exception & )
        {
          //cerr << "Failed to get lines or nucs: " << e.what() << endl;
        }
 */


        peaks_from_file.push_back( peak );
      }catch( std::exception & )
      {
        //cerr << "Failed to add peak from CNF file: " << e.what() << endl;
      }
    }//for( const CAMInputOutput::Peak &p : peaks )


    if( !peaks_from_file.empty() )
      setPeaks( peaks_from_file, set<int>{sample_num} );
  }catch ( std::exception & )
  {
  }

  try
  {
    cout << "DetInfo.Type=" << reader.GetDetectorInfo().Type
    << ", DetInfo.Name=" << reader.GetDetectorInfo().Name
    << ", DetInfo.SerialNo=" << reader.GetDetectorInfo().SerialNo
    << ", DetInfo.MCAType=" << reader.GetDetectorInfo().MCAType
    << endl;
  }catch ( std::exception & )
  {
    cout << "No detector info" << endl;
  }
}//virtual void load_cnf_using_reader( CAMInputOutput::CAMIO &reader )


void SpecMeas::reconcileSampleNumbersWithInterSpecXml( const rapidxml::xml_node<char> *RadInstrumentData,
                                                       const rapidxml::xml_node<char> *interspec_node )
{
  if( !RadInstrumentData || !interspec_node || sample_numbers_.empty() )
    return;
  
  const rapidxml::xml_node<char> *samples_node = XML_FIRST_NODE( interspec_node, "AllSampleNumbers" );
  if( samples_node )
  {
    vector<int> written_vec;
    SpecUtils::split_to_ints( samples_node->value(), samples_node->value_size(), written_vec );
    const set<int> written( begin(written_vec), end(written_vec) );
    
    if( written == sample_numbers_ )
      return;
    
    if( written.size() != sample_numbers_.size() )
    {
      const string msg = "The sample numbers read from the file ({"
                         + SpecUtils::sequencesToBriefString( sample_numbers_ )
                         + "}) don't match the ones InterSpec saved its information for ({"
                         + SpecUtils::sequencesToBriefString( written )
                         + "}), so peaks and other analysis results may be on the wrong samples.";
      parse_warnings_.push_back( msg );
#if( PERFORM_DEVELOPER_CHECKS )
      log_developer_error( __func__, msg.c_str() );
#endif
      return;
    }//if( written.size() != sample_numbers_.size() )
    
    // Writing and parsing the N42 keeps the samples in order, so match them up by position.
    vector<pair<int,int>> from_to_sample_nums;
    set<int>::const_iterator written_iter = begin( written );
    for( const int parsed : sample_numbers_ )
    {
      if( parsed != *written_iter )
        from_to_sample_nums.emplace_back( parsed, *written_iter );
      ++written_iter;
    }
    
    SpecFile::change_sample_numbers( from_to_sample_nums );
    return;
  }//if( samples_node )
  
  
  // Files written before <AllSampleNumbers> was added (InterSpec <= v1.0.14): search-mode files
  //  whose first sample was a long background had positional <Spectrum> ids ("BackgroundDet0Spectrum",
  //  "Survey<index>Det0Spectrum"), so they parse with sample numbers 0, 1, 2...  InterSpec <= v1.0.13
  //  then (inadvertently) ran the standard cleanup on them as well, which renumbers to 1, 2, 3...,
  //  and so matched the <DHS:InterSpec> information for files numbered from 1 - which is the norm,
  //  since SpecUtils numbers files InterSpec didn't write from 1.  So do the same here.  Files whose
  //  numbering didn't start at 1 can't be recovered, and are read as InterSpec v1.0.13 read them.
  if( (*begin(sample_numbers_)) != 0 )
    return;
  
  const rapidxml::xml_node<char> *first_meas = XML_FIRST_NODE( RadInstrumentData, "RadMeasurement" );
  const string first_meas_id = first_meas ? SpecUtils::xml_value_str( XML_FIRST_ATTRIB(first_meas, "id") ) : string();
  if( !SpecUtils::iequals_ascii( first_meas_id, "Background" ) )
    return;
  
  const rapidxml::xml_node<char> *first_child = XML_FIRST_NODE( first_meas, "Spectrum" );
  if( !first_child )
    first_child = XML_FIRST_NODE( first_meas, "GrossCounts" );
  const string first_child_id = first_child ? SpecUtils::xml_value_str( XML_FIRST_ATTRIB(first_child, "id") ) : string();
  if( !SpecUtils::istarts_with( first_child_id, "Background" ) )
    return;
  
  SpecFile::cleanup_after_load( SpecFile::StandardCleanup );
}//void reconcileSampleNumbersWithInterSpecXml(...)


void SpecMeas::decodeSpecMeasStuffFromXml( const ::rapidxml::xml_node<char> *interspecnode )
{
  using namespace rapidxml;
  using ::rapidxml::internal::compare;
  
  if( !interspecnode || !interspecnode->value() 
     || !compare( interspecnode->name(), interspecnode->name_size(), "DHS:InterSpec", 13, false ) )
     throw std::logic_error( "SpecMeas::decodeSpecMeasStuffFromXml(...): invalid input" );
  
  int xmlversion = 0;
  rapidxml::xml_attribute<char> *versionatt = XML_FIRST_ATTRIB(interspecnode,"version");
  if( versionatt && versionatt->value_size() )
  {
    if( !SpecUtils::parse_int( versionatt->value(), versionatt->value_size(), xmlversion ) )
      throw std::logic_error( "SpecMeas::decodeSpecMeasStuffFromXml: invalid version in XML: '"
                              + SpecUtils::xml_value_str(versionatt) + "'" );
  }//if( versionatt )
  
  
  m_displayedSampleNumbers = make_shared<set<int>>();
  const xml_node<char> *node = node = interspecnode->first_node( "DisplayedSampleNumbers", 22 );
  if( node && node->value() )
  {
    try
    {
      std::vector<int> contents;
      if( !SpecUtils::split_to_ints( node->value(), node->value_size(), contents ) )
        throw runtime_error( "Invalid list of sample numbers" );
      
      for( const int t : contents )
      {
        if( sample_numbers_.count(t) ) //make sure to not insert any invalid sample numbers
          m_displayedSampleNumbers->insert( t );
      }
    }catch( std::exception &e )
    {
      m_displayedSampleNumbers->clear();
      parse_warnings_.push_back( "Could not decode InterSpec specific sample numbers"
                                 " to display in N42 file: " + std::string(e.what()) );
    }
  }//if( node )
  
  m_displayedDetectors = make_shared<vector<string>>();
  node = XML_FIRST_NODE(interspecnode,"DisplayedDetectors");
  if( node )
  {
    for( auto d = XML_FIRST_NODE(node,"DetectorName"); d; d = XML_NEXT_TWIN(d) )
    {
      string name = SpecUtils::xml_value_str(d);
      
      //When serializing we put a quote on either side of the name to make sure we dont have issues
      //  with empty names or leading/trailing spaces that would get discarded by the XML parser.
      //Will make these quotes optional, but this isnt really good.
      if( name.length() && name.front() == '\"' )
        name = name.substr(1);
      if( name.length() && name.back() == '\"' )
        name = name.substr( 0, name.length()-1 );
      
      m_displayedDetectors->push_back( name );
    }
  }//if( node )
  
  //For previous versions assume was using all detectors
  if( xmlversion < 1 )
    *m_displayedDetectors = detector_names_;
  
  m_displayType.reset( new SpecUtils::SpectrumType(SpecUtils::SpectrumType::Foreground) );
  node = interspecnode->first_node( "DisplayType", 11 );
  if( node && node->value() )
  {
    for( SpecUtils::SpectrumType t = SpecUtils::SpectrumType(0); 
         t <= SpecUtils::SpectrumType::Background;
         t = SpecUtils::SpectrumType(static_cast<int>(t)+1) )
    {
      const char *val = descriptionText( t );
      const size_t len = strlen( val );
      if( compare( node->value(), node->value_size(), val, len, false ) )
      {
        *m_displayType = t;
        break;
      }
    }//for( loop over SpecUtils::SpectrumType );   
  }//if( node && node->value() )
  
  
  node = interspecnode->first_node( "Peaks", 5 );
  if( node )
  {
    try
    {
      addPeaksFromXml( node );
    }catch( std::exception &e )
    {
      parse_warnings_.push_back( "Could not decode InterSpec specific peaks in N42 file: " + std::string(e.what()) );
    }
  }//if( node )

  
  node = interspecnode->first_node( "DetectorPeakResponse", 20 );
  if( node )
  {
    try
    {
      m_detector.reset( new DetectorPeakResponse() );
      m_detector->fromXml( node );
      m_detectorFromFile = make_shared<const DetectorPeakResponse>( *m_detector );
    }catch( std::exception &e )
    {
      m_detector.reset();
      m_detectorFromFile.reset();
      parse_warnings_.push_back( "Could not decode InterSpec specific detector response function in N42 file: "
                                 + std::string(e.what()) );
      
      string drf_xml;
      rapidxml::print( std::back_inserter(drf_xml), *node, 2 );
      cerr << "Failed to decode DRF:\n" << drf_xml << endl;
      
      cerr << endl;
    }// try / catch
  }else
  {
    m_detector.reset();
    m_detectorFromFile.reset();
  }

  node = interspecnode->first_node( "PeakFitDetPrefs", 15 );
  if( node )
  {
    try
    {
      auto prefs = std::make_shared<PeakFitDetPrefs>();
      prefs->fromXml( node );
      m_peakFitDetPrefs = prefs;
    }catch( std::exception &e )
    {
      m_peakFitDetPrefs.reset();
      parse_warnings_.push_back( "Could not decode PeakFitDetPrefs in N42 file: "
                                 + std::string( e.what() ) );
    }// try / catch
  }else
  {
    m_peakFitDetPrefs.reset();
  }

  // Tool states; sample numbers have already been reconciled with what the file was written with
  //  (see reconcileSampleNumbersWithInterSpecXml), so the keys are valid as-is.
  for( int i = 0; i < static_cast<int>(ToolState::NumToolStates); ++i )
  {
    const char *name = toolStateXmlName( static_cast<ToolState>(i) );
    m_toolStates[i].fromXml( interspecnode, name, sample_numbers_, parse_warnings_ );
  }

#if( USE_LLM_INTERFACE )
  // Clear any existing LLM history
  m_llmConversationHistory.clear();
  m_llmHistoryCopies.clear();
  
  // Look for all LlmConversationHistory nodes
  XML_FOREACH_CHILD(node, interspecnode, "LlmConversationHistory")
  {
    try
    {
      // Get sample numbers from attribute
      const rapidxml::xml_attribute<char> * const samplesAttr = XML_FIRST_ATTRIB( node, "samples" );
      if( !samplesAttr )
      {
        parse_warnings_.push_back( "Found LLM conversation history with no sample numbers - skipping" );
        continue;
      }

      // An empty list is the key for search-mode/passthrough data, whose conversation is kept as
      //  the user changes the time range (see InterSpec::syncLlmHistoryToSpecMeas()).
      std::set<int> samplenums;
      const std::string samplesStr = SpecUtils::trim_copy( SpecUtils::xml_value_str( samplesAttr ) );
      if( !samplesStr.empty() )
      {
        std::vector<int> sampleVec;
        if( !SpecUtils::split_to_ints( samplesStr.c_str(), samplesStr.size(), sampleVec ) || sampleVec.empty() )
        {
          parse_warnings_.push_back( "Found LLM conversation history with invalid sample numbers ('"
                                     + samplesStr + "') - skipping" );
          continue;
        }

        samplenums.insert( sampleVec.begin(), sampleVec.end() );
      }//if( !samplesStr.empty() )
      
      // Parse conversations for this sample set
      std::vector<std::shared_ptr<LlmInteraction>> conversations;

      // Use the static fromXml function from LlmConversationHistory
      LlmConversationHistory::fromXml( node, conversations );

      if( !conversations.empty() )
        m_llmConversationHistory[samplenums] = make_shared<vector<shared_ptr<LlmInteraction>>>( conversations );
    }catch( std::exception &e )
    {
      parse_warnings_.push_back( "Could not decode InterSpec specific LLM conversation history in N42 file: "
                                + std::string(e.what()) );
    }
  }
#endif

  node = interspecnode->first_node( "FileName", 8 );
  if( node )
  {
    const string filename = SpecUtils::xml_value_str(node);
    if( !filename.empty() )
      filename_ = filename;
  }//if( !filename_.empty() )
  
  
  // The database state id is never read from file (a file loaded from the filesystem must not be
  //  connected to a stored state); it is set when loading a state from the database.
  m_dbStateId = -1;
}//void decodeSpecMeasStuffFromXml( ::rapidxml::xml_node<char> *parent )


::rapidxml::xml_node<char> *SpecMeas::appendSampleNumbersToXml(
                                    ::rapidxml::xml_node<char> *interspec_node ) const
{
  using namespace rapidxml;
  
  rapidxml::xml_document<char> *doc = interspec_node->document();
  
  if( m_displayedSampleNumbers )
  {
    vector<int> samples( m_displayedSampleNumbers->begin(), m_displayedSampleNumbers->end() );
    stringstream dispSamples;
    for( size_t i = 0; i < samples.size(); ++i )
      dispSamples << (i?" ":"") << samples[i];
    
    const char *val = doc->allocate_string( dispSamples.str().c_str() );
    xml_node<char> *node = doc->allocate_node( node_element, "DisplayedSampleNumbers", val );
    interspec_node->append_node( node );
    
    return node;
  }//if( m_displayedSampleNumbers )
  
  return 0;
}//appendSampleNumbersToXml(...)


rapidxml::xml_node<char> *SpecMeas::appendDisplayedDetectorsToXml(
                                        rapidxml::xml_node<char> *interspec_node ) const
{
  using namespace rapidxml;
  
  if( !m_displayedDetectors )
    return nullptr;
  
  rapidxml::xml_document<char> *doc = interspec_node->document();
  xml_node<char> *node = doc->allocate_node( node_element, "DisplayedDetectors" );
  interspec_node->append_node( node );
  
  for( string name : *m_displayedDetectors )
  {
    //We will avoid issues with blank names, or names starting/ending with spaces the parser may
    // dicard, by always having names start/end with quotes (maybe not bullet-proof).
    name = "\"" + name + "\"";
    auto *value = doc->allocate_string( name.c_str(), name.size() + 1 );
    auto detnode = doc->allocate_node( node_element, "DetectorName", value, 12, name.size() );
    node->append_node( detnode );
  }//for( loop over m_displayedDetectors )
    
  return node;
}//appendDisplayedDetectorsToXml(...)


::rapidxml::xml_node<char> *SpecMeas::appendSpecMeasStuffToXml( 
                                    ::rapidxml::xml_node<char> *RadInstrumentData ) const
{
  using namespace rapidxml;
  rapidxml::xml_document<char> *doc = RadInstrumentData->document();

  // Declare the "DHS" namespace prefix used by the <DHS:InterSpec> extension node below.
  //  Without this declaration strict XML parsers (e.g. lxml/libxml2) reject the exported
  //  N42 file with "Namespace prefix DHS on InterSpec is not defined".  The URI is an
  //  opaque identifier (never network-resolved) and does not affect reading the file back.
  RadInstrumentData->append_attribute(
      doc->allocate_attribute( "xmlns:DHS", "https://github.com/sandialabs/InterSpec" ) );

  xml_node<char> *interspec_node = doc->allocate_node( node_element, "DHS:InterSpec" );
  RadInstrumentData->append_node( interspec_node );
  
  
  const std::string xmlvrsnstr = std::to_string(sm_specMeasSerializationVersion);
  const char *vrsntxt = doc->allocate_string( xmlvrsnstr.c_str(), xmlvrsnstr.size()+1 );
  xml_attribute<char> *versionattrib = doc->allocate_attribute("version", vrsntxt );
  interspec_node->append_attribute( versionattrib );
  
  // Everything below is keyed by sample number, so record the sample numbers it refers to; the
  //  N42 itself may not give them back exactly (see reconcileSampleNumbersWithInterSpecXml(...)).
  if( !sample_numbers_.empty() )
  {
    string all_samples;
    for( const int sample : sample_numbers_ )
      all_samples += (all_samples.empty() ? "" : " ") + std::to_string( sample );
    const char *val = doc->allocate_string( all_samples.c_str(), all_samples.size() + 1 );
    interspec_node->append_node( doc->allocate_node( node_element, "AllSampleNumbers", val ) );
  }//if( !sample_numbers_.empty() )
  
  appendSampleNumbersToXml( interspec_node );
  appendDisplayedDetectorsToXml( interspec_node );
  
  
  
  if( !!m_displayType )
  {
    const char *val = descriptionText( *m_displayType );
    xml_node<char> *node = doc->allocate_node( node_element, "DisplayType", val );
    interspec_node->append_node( node );
  }
  
  
  const std::shared_ptr<const SampleNumsToPeakMap> user_peaks = peaksToWrite();
  if( user_peaks && user_peaks->size() )
  {
    std::map<std::shared_ptr<PeakContinuum>,int> continuums;
    xml_node<char> *peaksnode = doc->allocate_node( node_element, "Peaks" );
    interspec_node->append_node( peaksnode );
    
    addPeaksToXml( peaksnode );
  }//if( there are user peaks )
  
  if( !!m_detector && m_detector->isValid() )
    m_detector->toXml( interspec_node, doc );

  if( m_peakFitDetPrefs )
    m_peakFitDetPrefs->toXml( interspec_node, doc );

  // Tool states (Shielding/Source fit, Rel. Act. tools) - if applicable.
  for( int i = 0; i < static_cast<int>(ToolState::NumToolStates); ++i )
    m_toolStates[i].toXml( interspec_node, toolStateXmlName( static_cast<ToolState>(i) ), sample_numbers_ );

#if( USE_LLM_INTERFACE )
  if( !m_llmConversationHistory.empty() )
  {
    // Serialize LLM conversation history for each set of sample numbers
    for( const auto &entry : m_llmConversationHistory )
    {
      const std::set<int> &samplenums = entry.first;
      std::shared_ptr<std::vector<std::shared_ptr<LlmInteraction>>> conversations = entry.second;

      // Without the session, the conversations may be changing while they are written; see `m_llmHistoryCopies`
      const auto copy_pos = m_llmHistoryCopies.find( samplenums );
      if( (copy_pos != end(m_llmHistoryCopies)) && !WApplication::instance() )
        conversations = copy_pos->second;

      if( conversations->empty() )
        continue;

      // Create a container node for this sample set's history
      auto sampleHistoryNode = doc->allocate_node( node_element, "LlmConversationHistory" );
      interspec_node->append_node( sampleHistoryNode );

      // Add sample numbers as an attribute
      stringstream samplesStream;
      bool first = true;
      for( int sample : samplenums )
      {
        if( !first ) samplesStream << " ";
        samplesStream << sample;
        first = false;
      }
      const string samplesStr = samplesStream.str();
      const char *samplesAttr = doc->allocate_string( samplesStr.c_str() );
      auto samplesAttribute = doc->allocate_attribute( "samples", samplesAttr );
      sampleHistoryNode->append_attribute( samplesAttribute );

      // Use the static toXml function from LlmConversationHistory.  The MCP agent server's files
      //  go to its clients' users, so they leave out the raw LLM API requests (with the system
      //  prompt) - which also grow with the square of the number of turns.
      LlmConversationHistory::toXml( *conversations, sampleHistoryNode, doc, !BUILD_AS_MCP_HTTP_SERVER );
    }
  }
#endif

  if( !filename_.empty() )
  {
    const char *val = doc->allocate_string( filename_.c_str(), filename_.size()+1 );
    xml_node<char> *node = doc->allocate_node( node_element, "FileName", val );
    interspec_node->append_node( node );
  }//if( !filename_.empty() )
  
  return interspec_node;
}//appendSpecMeasStuffToXml(...);


std::string SpecMeas::exactDoubleString( const double value )
{
  char buffer[64] = { '\0' };
  for( int precision = 15; precision <= 17; ++precision )
  {
    snprintf( buffer, sizeof(buffer), "%.*g", precision, value );
    double check = 0.0;
    if( parseExactDouble( buffer, check ) && (check == value) )
      break;
  }
  return buffer;
}//exactDoubleString(...)


bool SpecMeas::parseExactDouble( const std::string &text, double &value )
{
  // The standard library rounds correctly, which the faster SpecUtils::parse_double does not
  //  always, to the last digit; and the classic locale has '.' as the decimal point, whatever the
  //  global locale is.
  std::istringstream strm( SpecUtils::trim_copy( text ) );
  strm.imbue( std::locale::classic() );
  double answer = 0.0;
  if( !(strm >> answer) || !std::isfinite( answer ) )
    return false;

  strm >> std::ws;
  if( !strm.eof() )
    return false;

  value = answer;
  return true;
}//parseExactDouble(...)


const std::vector<SpecMeas::RadItemInfo> &SpecMeas::radItems() const
{
  return m_radItems;
}


const SpecMeas::RadItemInfo *SpecMeas::radItem( const std::string &id ) const
{
  for( const RadItemInfo &item : m_radItems )
  {
    if( item.id == id )
      return &item;
  }
  return nullptr;
}//radItem(...)


const std::map<int,std::vector<SpecMeas::RadItemState>> &SpecMeas::radItemStates() const
{
  return m_radItemStates;
}


const std::vector<SpecMeas::RadItemState> &SpecMeas::radItemStates( const int sample_number ) const
{
  static const std::vector<RadItemState> none;
  const std::map<int,std::vector<RadItemState>>::const_iterator pos = m_radItemStates.find( sample_number );
  return (pos == end(m_radItemStates)) ? none : pos->second;
}//radItemStates(...)


void SpecMeas::setRadItems( std::vector<RadItemInfo> items,
                            std::map<int,std::vector<RadItemState>> states )
{
  std::lock_guard<std::recursive_mutex> scoped_lock( mutex_ );
  
  for( std::map<int,std::vector<RadItemState>>::iterator iter = begin(states); iter != end(states); )
  {
    std::vector<RadItemState> &sample_states = iter->second;
    sample_states.erase( std::remove_if( begin(sample_states), end(sample_states),
      [&items]( const RadItemState &state ) -> bool {
        return std::none_of( begin(items), end(items),
                             [&state]( const RadItemInfo &item ){ return item.id == state.itemId; } );
      } ), end(sample_states) );
    
    iter = sample_states.empty() ? states.erase( iter ) : std::next( iter );
  }//for( loop over the samples with states )
  
  if( (items == m_radItems) && (states == m_radItemStates) )
    return;
  
  m_radItems = std::move( items );
  m_radItemStates = std::move( states );
  modified_ = modifiedSinceDecode_ = true;
}//setRadItems(...)


void SpecMeas::addRadItemsToN42( ::rapidxml::xml_node<char> *RadInstrumentData ) const
{
  using namespace rapidxml;
  
  if( !RadInstrumentData || m_radItems.empty() )
    return;
  
  xml_document<char> * const doc = RadInstrumentData->document();
  
  const auto add_child = [doc]( xml_node<char> * const parent, const char * const name,
                                const string &value ) -> xml_node<char> * {
    const char * const val = doc->allocate_string( value.c_str(), value.size() + 1 );
    xml_node<char> * const node = doc->allocate_node( node_element, name, val, 0, value.size() );
    parent->append_node( node );
    return node;
  };//add_child lambda
  
  const auto add_attribute = [doc]( xml_node<char> * const node, const char * const name,
                                    const string &value ){
    const char * const val = doc->allocate_string( value.c_str(), value.size() + 1 );
    node->append_attribute( doc->allocate_attribute( name, val, 0, value.size() ) );
  };//add_attribute lambda
  
  const auto add_characteristics = [&add_child,doc]( xml_node<char> * const parent,
                                                 const vector<N42Characteristic> &characteristics ){
    xml_node<char> *holder = nullptr;
    for( const N42Characteristic &c : characteristics )
    {
      if( SpecUtils::trim_copy(c.name).empty() || SpecUtils::trim_copy(c.value).empty() )
        continue;  //the standard doesnt allow either to be blank
      
      if( !holder )
      {
        holder = doc->allocate_node( node_element, "RadItemCharacteristics" );
        parent->append_node( holder );
      }
      
      xml_node<char> * const node = doc->allocate_node( node_element, "Characteristic" );
      holder->append_node( node );
      add_child( node, "CharacteristicName", c.name );
      add_child( node, "CharacteristicValue", to_n42_non_blank( c.value ) );
      add_child( node, "CharacteristicValueUnits", c.units.empty() ? string("unit-less") : c.units );
      add_child( node, "CharacteristicValueDataClassCode", c.dataClass.empty() ? string("string") : c.dataClass );
    }//for( const N42Characteristic &c : characteristics )
  };//add_characteristics lambda
  
  
  // The ids already in the document, which the items' must not repeat
  set<string> used_ids;
  for( const xml_node<char> *node = RadInstrumentData->first_node(); node; node = node->next_sibling() )
  {
    used_ids.insert( SpecUtils::xml_value_str( XML_FIRST_ATTRIB(node, "id") ) );
    for( const xml_node<char> *child = node->first_node(); child; child = child->next_sibling() )
      used_ids.insert( SpecUtils::xml_value_str( XML_FIRST_ATTRIB(child, "id") ) );
  }
  
  // <RadItemInformation> elements follow the <RadDetectorInformation> ones
  xml_node<char> *insert_before = nullptr;
  for( xml_node<char> *node = RadInstrumentData->first_node(); node; node = node->next_sibling() )
  {
    const string name = SpecUtils::xml_name_str( node );
    if( (name == "RadInstrumentInformation") || (name == "RadDetectorInformation")
        || (name == "RadInstrumentDataCreatorName") || (name == "Remark") )
      insert_before = node->next_sibling();
  }
  
  map<string,string> written_ids;
  for( const RadItemInfo &item : m_radItems )
  {
    // An XML id: a letter or underscore, then letters, digits, and ".-_"
    string id = item.id;
    for( char &c : id )
      c = (isalnum( static_cast<unsigned char>(c) ) || (c == '.') || (c == '-') || (c == '_')) ? c : '_';
    if( id.empty() || !(isalpha( static_cast<unsigned char>(id[0]) ) || (id[0] == '_')) )
      id = "RadItem" + id;
    const string base_id = id;
    for( int n = 2; used_ids.count( id ); ++n )
      id = base_id + "_" + std::to_string( n );
    used_ids.insert( id );
    written_ids[item.id] = id;
    
    xml_node<char> * const node = doc->allocate_node( node_element, "RadItemInformation" );
    RadInstrumentData->insert_node( insert_before, node );
    add_attribute( node, "id", id );
    
    if( !item.description.empty() )
      add_child( node, "RadItemDescription", item.description );
    
    if( (item.quantity > 0.0) && !SpecUtils::trim_copy(item.quantityUnits).empty() )
    {
      xml_node<char> * const quantity = doc->allocate_node( node_element, "RadItemQuantity" );
      node->append_node( quantity );
      add_child( quantity, "RadItemQuantityValue", exactDoubleString( item.quantity ) );
      if( item.quantityUncert > 0.0 )
        add_child( quantity, "RadItemQuantityUncertaintyValue", exactDoubleString( item.quantityUncert ) );
      add_child( quantity, "RadItemQuantityUnits", item.quantityUnits );
    }//if( there is a quantity )
    
    if( !item.geometryDescription.empty() )
      add_child( node, "RadItemMeasurementGeometryDescription", item.geometryDescription );
    
    add_characteristics( node, item.characteristics );
  }//for( const RadItemInfo &item : m_radItems )
  
  
  // The detector response as the standard's tables, for a detector characterization file: one with
  //  a source of known activity among its items, and a response that has the measured points it was
  //  made from - not any file that has items, and whatever response is being used with it.  The
  //  tables go ahead of the measurements; they, and the measurements, may be in any order.
  string eff_cal_id, fwhm_cal_id;
  const bool has_source_item = std::any_of( begin(m_radItems), end(m_radItems),
        []( const RadItemInfo &item ){ return (item.quantity > 0.0) && (item.quantityUnits == "Bq"); } );
  const shared_ptr<const MeasuredDrfPoints> measured_points = m_detector ? m_detector->measuredPoints() : nullptr;
  if( has_source_item && m_detector && m_detector->isValid() && measured_points && !measured_points->empty()
      && (m_detector->geometryType() == DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic) )
  {
    try
    {
      double lower_energy = m_detector->lowerEnergy(), upper_energy = m_detector->upperEnergy();
      if( !(lower_energy > 0.0) || !(upper_energy > lower_energy) )
      {
        lower_energy = 50.0;
        upper_energy = 3000.0;
      }
      
      const size_t num_energies = 48;
      string energies, effs, eff_uncerts, fwhms;
      bool have_eff_uncerts = false, have_fwhm = m_detector->hasResolutionInfo();
      for( size_t i = 0; i < num_energies; ++i )
      {
        const double frac = static_cast<double>(i) / (num_energies - 1);
        const float energy = static_cast<float>( lower_energy * std::pow( upper_energy/lower_energy, frac ) );
        const DetectorPeakResponse::EffEval eff = m_detector->intrinsicEfficiencyEval( energy );
        if( !(eff.value >= 0.0) || !std::isfinite(eff.value) )
          throw runtime_error( "invalid efficiency" );
        
        const char * const sep = i ? " " : "";
        energies += sep + SpecUtils::printCompact( energy, 7 );
        effs += sep + SpecUtils::printCompact( eff.value, 6 );
        const bool has_uncert = ((eff.sigma > 0.0) && std::isfinite(eff.sigma));
        have_eff_uncerts = (have_eff_uncerts || has_uncert);
        eff_uncerts += sep + SpecUtils::printCompact( has_uncert ? eff.sigma : 0.0, 4 );
        
        if( have_fwhm )
        {
          const float fwhm = m_detector->peakResolutionFWHM( energy );
          have_fwhm = ((fwhm > 0.0f) && std::isfinite(fwhm));
          fwhms += sep + SpecUtils::printCompact( fwhm, 6 );
        }
      }//for( size_t i = 0; i < num_energies; ++i )
      
      xml_node<char> *first_meas = XML_FIRST_NODE(RadInstrumentData, "RadMeasurement");
      
      const auto unused_id = [&used_ids]( const string &base ) -> string {
        string id = base;
        for( int n = 2; used_ids.count( id ); ++n )
          id = base + "_" + std::to_string( n );
        used_ids.insert( id );
        return id;
      };//unused_id lambda
      
      eff_cal_id = unused_id( "IntrinsicEfficiencyCal" );
      xml_node<char> * const eff_node = doc->allocate_node( node_element, "IntrinsicFullEnergyPeakEfficiencyCalibration" );
      RadInstrumentData->insert_node( first_meas, eff_node );
      add_attribute( eff_node, "id", eff_cal_id );
      // The disk the table is per photon on: an attached response's active crystal face (which
      //  intrinsicEfficiencyEval evaluates against, whatever diameter a saved DRF states), else the
      //  stated diameter
      const shared_ptr<const ceelo::DetectorResponse> table_resp = m_detector->ceeloResponse();
      const double table_diameter = table_resp
                  ? (2.0 * CeeLoUtils::activeFaceRadius( table_resp->descriptor ) * PhysicalUnits::cm)
                  : static_cast<double>( m_detector->detectorDiameter() );
      add_child( eff_node, "Remark", "Detector response '" + m_detector->name() + "': the efficiency"
                 " for photons incident on a " + PhysicalUnits::printToBestLengthUnits( table_diameter, 4 )
                 + " diameter detector face.  A table of the response InterSpec keeps in full." );
      add_child( eff_node, "EnergyValues", energies );
      add_child( eff_node, "EfficiencyValues", effs );
      if( have_eff_uncerts )
        add_child( eff_node, "EfficiencyUncertaintyValues", eff_uncerts );
      
      if( have_fwhm )
      {
        fwhm_cal_id = unused_id( "FwhmCal" );
        xml_node<char> * const fwhm_node = doc->allocate_node( node_element, "FWHMCalibration" );
        RadInstrumentData->insert_node( first_meas, fwhm_node );
        add_attribute( fwhm_node, "id", fwhm_cal_id );
        add_child( fwhm_node, "EnergyValues", energies );
        add_child( fwhm_node, "FWHMValues", fwhms );
      }//if( have_fwhm )
    }catch( std::exception &e )
    {
      eff_cal_id.clear();
      fwhm_cal_id.clear();
#if( PERFORM_DEVELOPER_CHECKS )
      log_developer_error( __func__, ("Not writing efficiency tables to N42: " + string(e.what())).c_str() );
#endif
    }//try / catch
  }//if( there is a detector response to write as tables )
  
  
  set<int> samples_written;
  for( xml_node<char> *meas = XML_FIRST_NODE(RadInstrumentData, "RadMeasurement");
       meas; meas = meas->next_sibling( "RadMeasurement", 14 ) )
  {
    // Each gamma spectrum says which calibrations go with it
    for( xml_node<char> *spec = XML_FIRST_NODE(meas, "Spectrum"); spec; spec = spec->next_sibling( "Spectrum", 8 ) )
    {
      if( !eff_cal_id.empty() )
        add_attribute( spec, "intrinsicFullEnergyPeakEfficiencyCalibrationReference", eff_cal_id );
      if( !fwhm_cal_id.empty() )
        add_attribute( spec, "FWHMCalibrationReference", fwhm_cal_id );
    }
    
    // The states of a sample's items go in its first measurement: SpecUtils writes the detectors
    //  of a sample as measurements of their own when their times differ
    int sample = 0;
    if( !rad_measurement_sample_number( meas, sample ) || !samples_written.insert( sample ).second )
      continue;
    
    const map<int,vector<RadItemState>>::const_iterator pos = m_radItemStates.find( sample );
    if( pos == end(m_radItemStates) )
      continue;
    
    // What SpecUtils wrote of where an item was is the first state below, read back (see
    //  #is_plain_item_distance)
    for( xml_node<char> *state = XML_FIRST_NODE(meas, "RadItemState"); state; )
    {
      xml_node<char> * const next = state->next_sibling( "RadItemState", 12 );
      if( is_plain_item_distance( state ) )
        meas->remove_node( state );
      state = next;
    }
    
    // <RadItemState> elements go ahead of these, and after everything else
    xml_node<char> *states_before = XML_FIRST_NODE(meas, "OccupancyIndicator");
    if( !states_before )
      states_before = XML_FIRST_NODE(meas, "RadMeasurementExtension");
    
    for( const RadItemState &state : pos->second )
    {
      const map<string,string>::const_iterator id_pos = written_ids.find( state.itemId );
      if( id_pos == end(written_ids) )
        continue;
      
      xml_node<char> * const node = doc->allocate_node( node_element, "RadItemState" );
      meas->insert_node( states_before, node );
      add_attribute( node, "radItemInformationReference", id_pos->second );
      
      if( (state.distance >= 0.0) || !state.originDescription.empty() )
      {
        xml_node<char> * const vec = doc->allocate_node( node_element, "StateVector" );
        node->append_node( vec );
        xml_node<char> * const loc = doc->allocate_node( node_element, "RelativeLocation" );
        vec->append_node( loc );
        if( state.distance >= 0.0 )
        {
          xml_node<char> * const dist = add_child( loc, "DistanceValue",
                                                   exactDoubleString( state.distance / PhysicalUnits::m ) );
          add_attribute( dist, "units", "m" );
        }
        xml_node<char> * const origin = doc->allocate_node( node_element, "Origin" );
        loc->append_node( origin );
        if( !state.originDescription.empty() )
          add_child( origin, "OriginDescription", state.originDescription );
      }//if( the item has a location )
      
      vector<N42Characteristic> characteristics = state.characteristics;
      if( (state.backgroundSample >= 0) && sample_numbers_.count( state.backgroundSample ) )
      {
        N42Characteristic background;
        background.name = sm_background_sample_characteristic;
        background.value = std::to_string( state.backgroundSample );
        background.dataClass = "int";
        characteristics.push_back( std::move(background) );
      }
      
      add_characteristics( node, characteristics );
    }//for( const RadItemState &state : pos->second )
  }//for( loop over <RadMeasurement> )
}//addRadItemsToN42(...)


void SpecMeas::setRadItemsFromN42( const ::rapidxml::xml_node<char> *RadInstrumentData )
{
  m_radItems.clear();
  m_radItemStates.clear();
  
  if( !RadInstrumentData )
    return;
  
  try
  {
    set<string> item_ids;
    XML_FOREACH_CHILD( node, RadInstrumentData, "RadItemInformation" )
    {
      RadItemInfo item;
      item.id = SpecUtils::xml_value_str( XML_FIRST_ATTRIB(node, "id") );
      if( item.id.empty() || !item_ids.insert( item.id ).second )
        continue;
      
      item.description = SpecUtils::xml_value_str( XML_FIRST_NODE(node, "RadItemDescription") );
      item.geometryDescription = SpecUtils::xml_value_str( XML_FIRST_NODE(node, "RadItemMeasurementGeometryDescription") );
      
      if( const rapidxml::xml_node<char> * const quantity = XML_FIRST_NODE(node, "RadItemQuantity") )
      {
        const string value = SpecUtils::xml_value_str( XML_FIRST_NODE(quantity, "RadItemQuantityValue") );
        const string uncert = SpecUtils::xml_value_str( XML_FIRST_NODE(quantity, "RadItemQuantityUncertaintyValue") );
        if( !parseExactDouble( value, item.quantity ) )
          item.quantity = 0.0;
        if( !parseExactDouble( uncert, item.quantityUncert ) )
          item.quantityUncert = 0.0;
        item.quantityUnits = SpecUtils::xml_value_str( XML_FIRST_NODE(quantity, "RadItemQuantityUnits") );
      }//if( <RadItemQuantity> )
      
      XML_FOREACH_CHILD( characteristics, node, "RadItemCharacteristics" )
        read_characteristics( characteristics, item.characteristics );
      
      m_radItems.push_back( std::move(item) );
    }//for( loop over <RadItemInformation> )
    
    if( m_radItems.empty() )
      return;
    
    // The states, by the sample number the ids of each measurement give
    set<int> id_samples;
    map<int,vector<RadItemState>> states_by_id;
    XML_FOREACH_CHILD( meas, RadInstrumentData, "RadMeasurement" )
    {
      // Only the first measurement of a sample has its states (see #addRadItemsToN42)
      int sample = 0;
      const bool has_sample = rad_measurement_sample_number( meas, sample );
      if( has_sample && !id_samples.insert( sample ).second )
        continue;
      
      XML_FOREACH_CHILD( node, meas, "RadItemState" )
      {
        RadItemState state;
        state.itemId = SpecUtils::xml_value_str( XML_FIRST_ATTRIB(node, "radItemInformationReference") );
        if( !item_ids.count( state.itemId ) )
          continue;
        
        // A measurement that does not say which sample it is: not one InterSpec, or SpecUtils, wrote
        if( !has_sample )
          continue;
        
        const rapidxml::xml_node<char> * const vec = XML_FIRST_NODE(node, "StateVector");
        const rapidxml::xml_node<char> * const loc = vec ? XML_FIRST_NODE(vec, "RelativeLocation") : nullptr;
        if( loc )
        {
          // The standard has distances in meters
          double meters = 0.0;
          const string dist = SpecUtils::xml_value_str( XML_FIRST_NODE(loc, "DistanceValue") );
          if( parseExactDouble( dist, meters ) && (meters >= 0.0) )
            state.distance = meters * PhysicalUnits::m;
          
          const rapidxml::xml_node<char> * const origin = XML_FIRST_NODE(loc, "Origin");
          if( origin )
            state.originDescription = SpecUtils::xml_value_str( XML_FIRST_NODE(origin, "OriginDescription") );
        }//if( loc )
        
        XML_FOREACH_CHILD( characteristics, node, "RadItemCharacteristics" )
          read_characteristics( characteristics, state.characteristics );
        
        // The background's sample number is a member of the state, so it can follow the sample
        for( size_t i = 0; i < state.characteristics.size(); ++i )
        {
          if( state.characteristics[i].name != sm_background_sample_characteristic )
            continue;
          
          double value = -1.0;
          if( parseExactDouble( state.characteristics[i].value, value ) && (value >= 0.0) && (value < 1.0E9) )
            state.backgroundSample = static_cast<int>( std::lround( value ) );
          state.characteristics.erase( begin(state.characteristics) + static_cast<std::ptrdiff_t>( i ) );
          break;
        }//for( loop over the characteristics read )
        
        states_by_id[sample].push_back( std::move(state) );
      }//for( loop over <RadItemState> )
    }//for( loop over <RadMeasurement> )
    
    // A file InterSpec wrote has the sample numbers its ids give (see
    //  reconcileSampleNumbersWithInterSpecXml).  A state whose id names no sample of the file is
    //  dropped, rather than given to a spectrum by position - samples may have been reordered as the
    //  file was read - and quietly: it is nothing the user can act on.
    for( std::pair<const int,vector<RadItemState>> &sample_states : states_by_id )
    {
      if( !sample_numbers_.count( sample_states.first ) )
        continue;

      for( RadItemState &state : sample_states.second )
      {
        if( !sample_numbers_.count( state.backgroundSample ) )
          state.backgroundSample = -1;
      }

      m_radItemStates[sample_states.first] = std::move( sample_states.second );
    }//for( loop over the states read )
  }catch( std::exception &e )
  {
    m_radItems.clear();
    m_radItemStates.clear();
    parse_warnings_.push_back( "Could not read the measured items (RadItemInformation) of the N42 file: "
                               + string(e.what()) );
  }//try / catch
}//setRadItemsFromN42(...)


std::shared_ptr< ::rapidxml::xml_document<char> > SpecMeas::create_2012_N42_xml() const
{
  using namespace rapidxml;
  std::lock_guard<std::recursive_mutex> scoped_lock( mutex_ );
  
  std::shared_ptr< xml_document<char> > doc = SpecFile::create_2012_N42_xml();
  
  if( !doc )
    return doc;
  
  xml_node<char> *RadInstrumentData = doc->first_node( "RadInstrumentData", 17 );
  
  if( !RadInstrumentData )
    throw std::logic_error( "SpecMeas::create_2012_N42_xml failed to get RadInstrumentData node" );
  
  addRadItemsToN42( RadInstrumentData );
  appendSpecMeasStuffToXml( RadInstrumentData );
  
  return doc;
}//create_2012_N42_xml() const


bool SpecMeas::load_from_N42( std::istream &input )
{
  std::lock_guard<std::recursive_mutex> scoped_lock( mutex_ );
  
  try
  {
    ::rapidxml::file<char> input_file( input );
    
    return SpecMeas::load_N42_from_data( input_file.data(), input_file.data()+input_file.size() );
  }catch( std::exception & )
  {    
    reset();
    return false;
  }//try/catch
  
  return true;
}//bool load_from_N42( char *data )


bool SpecMeas::load_N42_file( const std::string &filename )
{
  std::lock_guard<std::recursive_mutex> scoped_lock( mutex_ );
  
  try
  {
    std::vector<char> data;
    SpecUtils::load_file_data( filename.c_str(), data );
    
    const bool loaded = SpecMeas::load_N42_from_data( &data.front(), (&data.front()) + data.size() );
    
    if( !loaded )
      throw runtime_error( "!loaded" );
    
    filename_ = filename;
  }catch( std::exception & )
  {
    reset();
    return false;
  }//try/catch

  return true;
}//bool load_N42_file( const std::string &filename )


void SpecMeas::load_N42_from_doc( rapidxml::xml_document<char> &doc )
{
  const rapidxml::xml_node<char> *document_node = doc.first_node();
  const rapidxml::xml_node<char> *interspecnode = document_node ? document_node->first_node( "DHS:InterSpec", 13 ) : nullptr;
  
  //See notes for m_fileWasFromInterSpec.
  m_fileWasFromInterSpec = !!interspecnode;
  
  const bool parsed = load_from_N42_document( document_node );
  
  if( !parsed )
    throw runtime_error( "Couldnt Parse" );
  
  if( interspecnode )
  {
    try
    {
      reconcileSampleNumbersWithInterSpecXml( document_node, interspecnode );
      decodeSpecMeasStuffFromXml( interspecnode );
    }catch( std::exception &e )
    {
      parse_warnings_.push_back( "Could not decode InterSpec specific information in N42 file: "
                                 + std::string(e.what()) );
    }
  }//if( interspecnode )
  
  // Once the sample numbers are final: the item states are kept by them
  setRadItemsFromN42( document_node );
}//void load_N42_from_doc( rapidxml::xml_document<char> &doc )


bool SpecMeas::load_N42_from_data( char *data )
{
  std::lock_guard<std::recursive_mutex> scoped_lock( mutex_ );
  
  reset();
  
  if( !SpecUtils::is_candidate_n42_file(data) )
    return false;
  
  try
  {
    rapidxml::xml_document<char> doc;
    const int flags = rapidxml::parse_trim_whitespace | rapidxml::allow_sloppy_parse; //rapidxml::parse_normalize_whitespace
    doc.parse<flags>( data );
    load_N42_from_doc( doc );
  }catch( rapidxml::parse_error &e )
  {
    ptrdiff_t predatalen = e.where<char>() - data;
    if( predatalen < 0 )
      predatalen = 0;
    if( predatalen > 256 )
      predatalen = 256;
    const size_t postlen = strnlen( e.where<char>(), 256 );
    
    m_fileWasFromInterSpec = false;
    
    const string predata( e.where<char>() - predatalen, e.where<char>() + 1 );
    const string postdata( e.where<char>(), e.where<char>() + postlen );
    
    if( (e.where<char>()-data) > 0 )
    {
      cerr << "SpecMeas::load_N42_from_data() caught parse_error: " << e.what()
      << " at location " << (e.where<char>()-data)
      << ", and pre-text: " << predata<< "\n\nAnd post text: " << postdata
      << endl << endl;
    }//if( (e.where<char>()-data) > 0 )
    
    reset();
    return false;
  }catch( std::exception & )
  {
    m_fileWasFromInterSpec = false;
    //cerr << "SpecMeas::load_N42_from_data() caught: " << e.what() << endl;
    
    reset();
    return false;
  }//try/catch
  
  return true;
}//bool load_N42_from_data( char *data )



bool SpecMeas::load_N42_from_data( char *data, char *data_end )
{
  std::lock_guard<std::recursive_mutex> scoped_lock( mutex_ );
  reset();
  
  data_end = SpecUtils::convert_n42_utf16_xml_to_utf8( data, data_end );
  SpecUtils::rsi_portal_xml_to_n42_hack( data, data_end );

  // Some times a bunch of null characters can get appended to the end
  //  of the file - lets remove them, or rapidxml::parse will fail.
  //  TODO: better yet, we should look for the last '>' character, or even better, the last valid closing tag
  while( ((data_end - data) > 2) && ((*(data_end - 1)) == '\0') )
    --data_end;

  if( !SpecUtils::is_candidate_n42_file(data,data_end) )
  {
    return false;
  }
  
  rapidxml::xml_document<char> doc;
  try
  {
    const int flags = rapidxml::parse_trim_whitespace | rapidxml::allow_sloppy_parse; //rapidxml::parse_normalize_whitespace
    doc.parse<flags>( data, data_end );
    
    load_N42_from_doc( doc );
  }catch( rapidxml::parse_error &e )
  {
    ptrdiff_t predatalen = e.where<char>() - data;
    if( predatalen < 0 )
      predatalen = 0;
    if( predatalen > 256 )
      predatalen = 256;
    const size_t postlen = std::min( static_cast<size_t>(data_end - e.where<char>()), static_cast<size_t>(256) );
    
    m_fileWasFromInterSpec = false;
    
    const string predata( e.where<char>() - predatalen, e.where<char>() + 1 );
    const string postdata( e.where<char>(), e.where<char>() + postlen );
    
    if( (e.where<char>()-data) > 0 )
    {
      cerr << "SpecMeas::load_N42_from_data() caught parse_error: " << e.what()
      << " at location " << (e.where<char>()-data)
      << ", and pre-text: " << predata<< "\n\nAnd post text: " << postdata
      << endl << endl;
    }//if( (e.where<char>()-data) > 0 )
    
    reset();
    return false;
  }catch( std::exception &e )
  {
    // rapidxml::print( cout, doc, 0 );
    
    cerr << "Caught: " << e.what() << endl;
    
    m_fileWasFromInterSpec = false;
    
    reset();
    return false;
  }//try/catch
  
  return true;
}//bool load_N42_from_data( char *data )

      

std::shared_ptr<DetectorPeakResponse> SpecMeas::detector()
{
  return m_detector;
}

std::shared_ptr<const DetectorPeakResponse> SpecMeas::detector() const
{
  return m_detector;
}


std::shared_ptr<const DetectorPeakResponse> SpecMeas::detectorFromFile() const
{
  return m_detectorFromFile;
}

void SpecMeas::setDetector( std::shared_ptr<DetectorPeakResponse> det )
{
  std::lock_guard<std::recursive_mutex> scoped_lock( mutex_ );

  if( det != m_detector )
    modified_ = modifiedSinceDecode_ = true;

  m_detector = det;
}//void setDetector( std::shared_ptr<const DetectorPeakResponse> );


shared_ptr<const PeakFitDetPrefs> SpecMeas::peakFitDetPrefs() const
{
  std::lock_guard<std::recursive_mutex> scoped_lock( mutex_ );
  return m_peakFitDetPrefs;
}//peakFitDetPrefs()


void SpecMeas::setPeakFitDetPrefs( shared_ptr<const PeakFitDetPrefs> prefs )
{
  std::lock_guard<std::recursive_mutex> scoped_lock( mutex_ );

  if( prefs != m_peakFitDetPrefs )
    modified_ = modifiedSinceDecode_ = true;

  m_peakFitDetPrefs = prefs;
}//setPeakFitDetPrefs(...)


SpecUtils::SpectrumType SpecMeas::displayType() const
{
  if( !m_displayType )
  {
    cerr << "SpecMeas::displayType()\n\tThere is a serious error here - definetly need"
         << " investigating!!!" << endl;
    return SpecUtils::SpectrumType::Foreground;
  }
  return *m_displayType;
}


const std::set<int> &SpecMeas::displayedSampleNumbers() const
{
  static const set<int> emptySet;
  if( !m_displayedSampleNumbers )
    return emptySet;
  
  // Protect against returning invalid sample numbers
  for( const int sn : *m_displayedSampleNumbers )
    if( !sample_numbers_.count(sn) )
      return emptySet;
  
  return *m_displayedSampleNumbers;
}

void SpecMeas::detectorChangedCallback( std::shared_ptr<DetectorPeakResponse> det )
{
//  m_detector = det;
  setDetector( det );
}

std::set<std::set<int> > SpecMeas::sampleNumsWithPeaks() const
{
  std::set<std::set<int> > answer;
  if( !m_peaks )
    return answer;
  for( const SampleNumsToPeakMap::value_type &t : *m_peaks )
  {
    if( t.second && !t.second->empty() )
      answer.insert( t.first );
  }
  return answer;
}//sampleNumsWithPeaks() const


void SpecMeas::removeAllPeaks()
{
  if( !!m_peaks )
    m_peaks->clear();
}//void removeAllPeaks()


void SpecMeas::setPeaks( const std::deque< std::shared_ptr<const PeakDef> > &peakdeque,
              const std::set<int> &samplenums )
{
  if( !m_peaks )
    m_peaks.reset( new SampleNumsToPeakMap() );
  
  shared_ptr<deque<shared_ptr<const PeakDef>>> &deque = (*m_peaks)[samplenums];
  if( deque )
  {
    deque->clear();
    deque->insert( begin(*deque), begin(peakdeque), end(peakdeque) );
  }else
  {
    deque.reset( new std::deque<shared_ptr<const PeakDef>>( peakdeque ) );
  }
}//void setPeaks(...)


void SpecMeas::removePeaks( const std::set<int> &samplenums )
{
  if( !m_peaks )
    return;
  
  auto pos = m_peaks->find(samplenums);
  if( pos == end(*m_peaks) )
    return;
  m_peaks->erase( pos );
}//void removePeaks( const std::set<int> &samplenums )


std::shared_ptr< const SpecMeas::PeakDeque > SpecMeas::automatedSearchPeaks( const std::set<int> &samplenums ) const
{
  std::lock_guard<std::recursive_mutex> scoped_lock( mutex_ );
  
  SampleNumsToPeakMap::const_iterator pos = m_autoSearchPeaks.find( samplenums );
  if( pos != m_autoSearchPeaks.end() )
    return pos->second;
  return std::shared_ptr< const SpecMeas::PeakDeque >();
}


//std::shared_ptr< const SpecMeas::PeakDeque > SpecMeas::automatedSearchInitialPeaks( const std::set<int> &samplenums )
//{
//  std::lock_guard<std::recursive_mutex> scoped_lock( mutex_ );
//
//  SampleNumsToPeakMap::const_iterator pos = m_autoSearchInitialPeaks.find( samplenums );
//  if( pos != m_autoSearchPeaks.end() )
//    return pos->second;
//  return std::shared_ptr< const SpecMeas::PeakDeque >();
//}


void SpecMeas::setAutomatedSearchPeaks( const std::set<int> &samplenums,
                                       std::shared_ptr< PeakDeque > peaks
                                      /*, std::shared_ptr< PeakDeque > intitalPeaks*/ )
{
  std::lock_guard<std::recursive_mutex> scoped_lock( mutex_ );
  
#if( PERFORM_DEVELOPER_CHECKS )
  for( const int samplenum : samplenums )
  {
    if( !sample_numbers_.count(samplenum) )
    {
      char msg[512];
      snprintf( msg, sizeof(msg),
                "sample %i is not a valid sample number", samplenum );
      log_developer_error( __func__, msg );
    }//if( invalid sample number )
  }//for( const int samplenum : samplenums )
#endif
  
  m_autoSearchPeaks[samplenums] = peaks;
//  m_autoSearchInitialPeaks;[samplenums] = intitalPeaks;
  
// We dont want to mark this spectrum file as modified just because we've set automated
// peak search peaks - we only want to capture user-modifications (this way we dont get
// "previous work" popup even on spectra that we just opened up, and didnt do anything with.
//  setModified();
}//setAutomatedSearchPeaks(...)


std::set<std::set<int>> SpecMeas::sampleNumsWithAutomatedSearchPeaks() const
{
  std::set<std::set<int>> answer;
  for( const SampleNumsToPeakMap::value_type &t : m_autoSearchPeaks )
  {
    if( t.second && !t.second->empty() )
      answer.insert( t.first );
  }
  return answer;
}//std::set<std::set<int> > sampleNumsWithAutomatedSearchPeaks() const


SpecMeas::AutoSearchPeaksFuture
SpecMeas::reserveAutomatedSearchPeaks( const std::set<int> &samplenums,
                                       std::shared_ptr<AutoSearchPeaksPromise> &out_promise )
{
  out_promise = nullptr;

  std::lock_guard<std::mutex> lock( m_autoSearchMutex );

  // (a) Cache hit -> a ready future.  Note automatedSearchPeaks() locks the inherited mutex_,
  //     giving the lock order m_autoSearchMutex -> mutex_ (this is the ONLY place both are held,
  //     and never in the reverse order, so no deadlock cycle can form).
  const std::shared_ptr<const PeakDeque> cached = automatedSearchPeaks( samplenums );
  if( cached )
  {
    AutoSearchPeaksPromise ready;
    ready.set_value( cached );
    return ready.get_future().share();
  }

  // (b) A search is already in-flight for these sample numbers -> coalesce onto it.
  const std::map<std::set<int>, AutoSearchPeaksFuture>::const_iterator pos
                                                = m_autoSearchInFlight.find( samplenums );
  if( pos != m_autoSearchInFlight.end() )
    return pos->second;

  // (c) Nothing cached or running -> register a new in-flight entry; caller must fulfill it.
  out_promise = std::make_shared<AutoSearchPeaksPromise>();
  const AutoSearchPeaksFuture fut = out_promise->get_future().share();
  m_autoSearchInFlight[samplenums] = fut;

  return fut;
}//reserveAutomatedSearchPeaks(...)


void SpecMeas::clearInFlightAutomatedSearch( const std::set<int> &samplenums )
{
  std::lock_guard<std::mutex> lock( m_autoSearchMutex );
  m_autoSearchInFlight.erase( samplenums );
}//clearInFlightAutomatedSearch(...)


bool SpecMeas::hasRecoveredBackgroundForForeground( const std::set<int> &foreground_samplenums,
                                                    const std::set<int> &background_samplenums ) const
{
  std::lock_guard<std::mutex> lock( m_autoSearchMutex );
  return (m_bgRecoveredForForeground.count( std::make_pair(foreground_samplenums, background_samplenums) ) > 0);
}//hasRecoveredBackgroundForForeground(...)


void SpecMeas::markBackgroundRecoveredForForeground( const std::set<int> &foreground_samplenums,
                                                     const std::set<int> &background_samplenums )
{
  std::lock_guard<std::mutex> lock( m_autoSearchMutex );
  m_bgRecoveredForForeground.insert( std::make_pair(foreground_samplenums, background_samplenums) );
}//markBackgroundRecoveredForForeground(...)


std::shared_ptr< std::deque< std::shared_ptr<const PeakDef> > >
                             SpecMeas::peaks( const std::set<int> &samplenums )
{
  if( !m_peaks )
    throw runtime_error( "SpecMeas::peaks(...): serious logic error" );
  
  if( m_peaks->find(samplenums) == m_peaks->end() )
    (*m_peaks)[samplenums].reset( new deque< std::shared_ptr<const PeakDef> >() );

//  cerr << "\nThere are " << (*m_peaks).size() << " sets of peaks; this set has "
//       << (*m_peaks)[samplenums]->size() << " peaks" << endl;
  
  return (*m_peaks)[samplenums];
}//PeakDequeShrdPtr peaks( const std::set<int> samplenums )


std::shared_ptr<const std::deque< std::shared_ptr<const PeakDef> > >
                        SpecMeas::peaks( const std::set<int> &samplenums ) const
{
  if( !m_peaks )
    throw runtime_error( "SpecMeas::peaks(...): serious logic error" );
  
  SampleNumsToPeakMap::const_iterator pos = m_peaks->find(samplenums);
  if( pos == m_peaks->end() )
    return PeakDequeShrdPtr();
  return pos->second;
}//PeakDequeShrdPtr peaks( const std::set<int> samplenums )


void SpecMeas::displayedSpectrumChangedCallback( SpecUtils::SpectrumType type,
                                       std::shared_ptr<SpecMeas> measurment,
                                       std::set<int> sample_numbers,
                                       std::vector<std::string> detectors )
{
  if( measurment.get() != this )
    return;

  std::lock_guard<std::recursive_mutex> scoped_lock( mutex_ );  //another thread may be writing this file
  
  if( ((*m_displayType) == type)
      && (((*m_displayedSampleNumbers) != sample_numbers) || (*m_displayedDetectors != detectors)) )
  {
    modified_ = true;
    *m_displayedSampleNumbers = sample_numbers;
    *m_displayType = type;
    *m_displayedDetectors = detectors;
  }
}


void SpecMeas::set_energy_calibration( const std::shared_ptr<const SpecUtils::EnergyCalibration> &cal,
                                    const std::shared_ptr<const SpecUtils::Measurement> &meas )
{
  const shared_ptr<const SpecUtils::EnergyCalibration> oldcal = meas ? meas->energy_calibration() : nullptr;
  
  SpecFile::set_energy_calibration( cal, meas );
  
  if( (oldcal != cal) && oldcal && cal && ((*oldcal) != (*cal)) )
    setModified();
}//set_energy_calibration(...)


bool SpecMeas::is_derived_sample_data( const SpecUtils::Measurement &m )
{
  typedef SpecUtils::Measurement::DerivedDataProperties DerivedProps;
  const uint32_t props = m.derived_data_properties();
  return props && !(props & static_cast<uint32_t>(DerivedProps::SumOfOtherDetectors));
}//bool is_derived_sample_data( const SpecUtils::Measurement &m )


bool SpecMeas::contains_derived_sample_data( const SpecUtils::SpecFile &file )
{
  if( !file.contains_derived_data() )
    return false;
  
  for( const shared_ptr<const SpecUtils::Measurement> &m : file.measurements() )
  {
    if( m && is_derived_sample_data( *m ) )
      return true;
  }
  
  return false;
}//bool contains_derived_sample_data( const SpecUtils::SpecFile &file )


map<string,string> SpecMeas::summed_detectors( const SpecUtils::SpecFile &file )
{
  typedef SpecUtils::Measurement::DerivedDataProperties DerivedProps;
  
  map<string,string> answer;
  if( !file.contains_derived_data() )
    return answer;
  
  for( const shared_ptr<const SpecUtils::Measurement> &m : file.measurements() )
  {
    if( !m || answer.count( m->detector_name() )
       || !(m->derived_data_properties() & static_cast<uint32_t>(DerivedProps::SumOfOtherDetectors)) )
      continue;
    
    // SpecUtils adds a remark like "Sum of VD1 + VD2 (determined from channel counts)."
    string parts;
    for( const string &remark : m->remarks() )
    {
      const string prefix = "Sum of ", postfix = " (determined from channel counts).";
      if( SpecUtils::starts_with( remark, prefix.c_str() ) && SpecUtils::iends_with( remark, postfix ) )
        parts = remark.substr( prefix.size(), remark.size() - prefix.size() - postfix.size() );
    }
    
    answer[m->detector_name()] = parts;
  }//for( loop over measurements )
  
  return answer;
}//map<string,string> summed_detectors( const SpecUtils::SpecFile &file )


namespace
{
  /** The length, in bytes, of the Unicode space or invisible character (no-break or wide space, zero-width
   character, byte order mark, ...) that starts at `pos` of UTF-8 `s`, or 0 if there isn't one there.
   */
  size_t invisible_char_len( const std::string &s, const size_t pos )
  {
    const auto byte = [&s]( const size_t i ) -> unsigned {
      return (i < s.size()) ? static_cast<unsigned char>( s[i] ) : 0u;
    };
    const unsigned b0 = byte( pos ), b1 = byte( pos + 1 ), b2 = byte( pos + 2 );
    
    if( (b0 == 0xC2) && (b1 == 0xA0) )  // U+00A0
      return 2;
    if( (b0 == 0xE2) && (b1 == 0x80) && (((b2 >= 0x80) && (b2 <= 0x8F)) || ((b2 >= 0xA8) && (b2 <= 0xAF))) )
      return 3;                         // U+2000 to U+200F, U+2028 to U+202F
    if( (b0 == 0xE2) && (b1 == 0x81) && (b2 >= 0x9F) && (b2 <= 0xA4) )  // U+205F to U+2064
      return 3;
    if( ((b0 == 0xE3) && (b1 == 0x80) && (b2 == 0x80))     // U+3000
        || ((b0 == 0xEF) && (b1 == 0xBB) && (b2 == 0xBF)) ) // U+FEFF
      return 3;
    return 0;
  }//invisible_char_len(...)
}//namespace


bool SpecMeas::isGenericTitle( std::string title )
{
  SpecUtils::trim( title );
  SpecUtils::to_lower_ascii( title );
  
  // No letters or numbers; any other non-ASCII character counts as a letter
  bool hasContent = false;
  for( size_t i = 0; !hasContent && (i < title.size()); )
  {
    const size_t ninvisible = invisible_char_len( title, i );
    const unsigned char c = static_cast<unsigned char>( title[i] );
    hasContent = !ninvisible && ((c >= 0x80) || std::isalnum( c ));
    i += (ninvisible ? ninvisible : 1);
  }
  if( !hasContent )
    return true;
  
  // Placeholders only; a role word like "Background" is a real title (e.g., a PCF's background record)
  static const char * const generic_titles[] = {
    "title", "spectrum", "untitled", "no title", "none", "n/a", "na", "null", "unknown", "sample",
    "measurement", "default", "gamma"
  };
  
  for( const char *generic : generic_titles )
  {
    if( title == generic )
      return true;
  }
  
  return false;
}//bool isGenericTitle( std::string title )


namespace
{
  string trimmed_title( const SpecUtils::Measurement &m )
  {
    string title = m.title();
    SpecUtils::trim( title );
    return title;
  }
}//namespace


std::string SpecMeas::meaningfulTitle( const std::set<int> &samples,
                                       const std::vector<std::string> &detectors ) const
{
  set<string> titles;
  for( const shared_ptr<const SpecUtils::Measurement> &m : measurements() )
  {
    if( !m || !samples.count( m->sample_number() ) )
      continue;
    
    if( !detectors.empty()
        && (std::find( begin(detectors), end(detectors), m->detector_name() ) == end(detectors)) )
      continue;
    
    string title = trimmed_title( *m );
    if( !isGenericTitle( title ) )
      titles.insert( std::move(title) );
  }//for( loop over measurements )
  
  return (titles.size() == 1) ? *begin(titles) : string();
}//std::string meaningfulTitle(...) const


std::string SpecMeas::briefSampleNumbers( const std::set<int> &samples, const size_t max_chars )
{
  string answer = SpecUtils::sequencesToBriefString( samples );  // only ASCII, so any cut is valid UTF-8
  if( answer.size() > max_chars )
  {
    const size_t pos = answer.rfind( ',', max_chars );
    answer = answer.substr( 0, (pos == string::npos) ? max_chars : pos ) + ",\xE2\x80\xA6";  // ",…"
  }
  return answer;
}//std::string briefSampleNumbers( const std::set<int> &samples, const size_t max_chars )


std::string SpecMeas::displayLabel( const std::set<int> &samples,
                                    const std::vector<std::string> &detectors ) const
{
  // A title is used as is; the sample numbers are in the legend's tooltip
  const string title = meaningfulTitle( samples, detectors );
  if( !title.empty() )
    return title;
  
  // No title, or a sum of differently-titled records: use the file name, and which samples are shown
  const string fname = SpecUtils::filename( filename() );
  if( fname.empty() )
    return "";
  
  const bool multipleSamples = (sample_numbers().size() > 1);
  if( !multipleSamples || samples.empty() )
    return fname;
  
  return fname + ", " + briefSampleNumbers( samples, 60 );
}//std::string displayLabel( const std::set<int> &, const std::vector<std::string> & ) const


SpecUtils::DetectorType SpecMeas::guessDetectorTypeFromFileName( std::string name )
{
  SpecUtils::to_lower_ascii( name );
  const bool detective = SpecUtils::contains( name, "detective" );
  const bool ex = (SpecUtils::contains( name, "detectiveex" )
                      || SpecUtils::contains( name, "detective-ex" )
                      || SpecUtils::contains( name, "detective ex" ) );
  const bool oneHundred = SpecUtils::contains( name, "100" );
  const bool ex100 = SpecUtils::contains( name, "ex-100" );
  const bool micro = SpecUtils::contains( name, "micro" );
  
  if( (detective && oneHundred) || ex100 )
    return SpecUtils::DetectorType::DetectiveEx100;
  if( detective && ex )
    return SpecUtils::DetectorType::DetectiveEx;
  if( detective && micro )
    return SpecUtils::DetectorType::MicroDetective;
  if( detective )
    return SpecUtils::DetectorType::DetectiveUnknown;
  
  //Note: identiFINDER-NG are much more common that first generation
  //      identiFINDERs, so well just always assume the its an NG
  if( SpecUtils::contains( name, "identifinder" ) )
  {
    if( SpecUtils::contains( name, "labr" ) )
      return SpecUtils::DetectorType::IdentiFinderLaBr3;
    return SpecUtils::DetectorType::IdentiFinderNG; //kIdentiFinderDetector;
  }//if( SpecUtils::contains( name, "identifinder" ) )
  
//  if( SpecUtils::contains( name, "identifinder" )
//      && SpecUtils::contains( name, "ng" ) )
//    return IdentiFinderNG;
  
  if( SpecUtils::contains( name, "gr135" )
     || SpecUtils::contains( name, "gr-135" ) )
    return SpecUtils::DetectorType::Exploranium;
  
  if( SpecUtils::contains( name, "falcon" ) )
     return SpecUtils::DetectorType::Falcon5000;
  
  
  return SpecUtils::DetectorType::Unknown;
}

void SpecMeas::setModified()
{
  modified_ = modifiedSinceDecode_ = true;
}


long long int SpecMeas::dbStateId() const
{
  return m_dbStateId;
}//long long int dbStateId() const


void SpecMeas::setDbStateId( const long long int db_id )
{
  m_dbStateId = (db_id < 0) ? -1 : db_id;
}//void setDbStateId( const long long int db_id )


void SpecMeas::cleanup_after_load( const unsigned int flags )
{
  // Check for any of the SpecMeas specific things keyed by sample number (see
  //  change_sample_numbers_spec_meas_stuff(...)).
  bool has_specific_info = (m_displayedSampleNumbers && !m_displayedSampleNumbers->empty());
  has_specific_info = has_specific_info || !m_radItemStates.empty();
#if( USE_LLM_INTERFACE )
  has_specific_info = has_specific_info || !m_llmConversationHistory.empty();
#endif
  for( const SampleKeyedToolStates &states : m_toolStates )
    has_specific_info = has_specific_info || !states.empty();
  
  if( !has_specific_info && m_peaks )
  {
    for( auto iter = begin(*m_peaks); !has_specific_info && (iter != end(*m_peaks)); ++iter )
      has_specific_info = (iter->second && !iter->second->empty());
  }//if( m_peaks )

  if( !has_specific_info && !m_autoSearchPeaks.empty() )
  {
    for( auto iter = begin(m_autoSearchPeaks); !has_specific_info && (iter != end(m_autoSearchPeaks)); ++iter )
      has_specific_info = (iter->second && !iter->second->empty());
  }//if( !has_specific_info && m_autoSearchPeaks )


  // For files InterSpec previously wrote, keep the sample numbers as-is (unless explicitly
  //  asked to reorder by time): the InterSpec-specific info (peaks, etc) is keyed off sample
  //  numbers, and may not have been parsed from the file yet when this cleanup runs.
  //  Note: prior to 20260714 a missing `else` here caused a second, non-sample-number-preserving
  //  cleanup to also run, so InterSpec-written N42s with sample numbers not starting near 1
  //  got renumbered while their peaks stayed keyed to the original sample numbers (orphaning
  //  the peaks, and causing exceptions when those sample numbers were used).  That bug also
  //  meant `DontChangeOrReorderSamples` never actually took effect for these files, so note
  //  the trade-off it brings: `SpecFile::cleanup_after_load` uses that same flag to gate
  //  `merge_neutron_meas_into_gamma_meas()`, so neutron-only records in an InterSpec-written
  //  N42 will no longer be merged into their gamma records.  This is accepted: the file we
  //  wrote was itself already merged (or merging had bailed), so the exposure is limited,
  //  and preserving sample numbers - hence the users peaks - matters more.
  const unsigned int use_flags = (m_fileWasFromInterSpec && !(flags & SpecFile::ReorderSamplesByTime))
                                  ? (flags | SpecFile::DontChangeOrReorderSamples)
                                  : flags;

  if( has_specific_info )
  {
    // Grab a mapping from Measurement* to sample numbers.
    vector<pair<int,shared_ptr<const SpecUtils::Measurement>>> orig_sample_nums;
    orig_sample_nums.reserve( measurements_.size() );
    for( const std::shared_ptr<SpecUtils::Measurement> &m : measurements_ )
      orig_sample_nums.emplace_back( m->sample_number_, m );

    // Do cleanup - which _could_ change some of the Measurements sample numbers
    SpecFile::cleanup_after_load( use_flags );

    // Now fixup m_peaks, m_autoSearchPeaks, etc. to use the newly assigned sample numbers
    vector<pair<int,int>> from_to_sample_nums;
    for( const pair<int,shared_ptr<const SpecUtils::Measurement>> &samplenum_meas : orig_sample_nums )
    {
      if( samplenum_meas.first != samplenum_meas.second->sample_number() )
        from_to_sample_nums.emplace_back( samplenum_meas.first, samplenum_meas.second->sample_number() );
    }

    if( !from_to_sample_nums.empty() )
      change_sample_numbers_spec_meas_stuff( from_to_sample_nums );
  }else
  {
    SpecFile::cleanup_after_load( use_flags );
  }
}//void SpecMeas::cleanup_after_load()



void SpecMeas::cleanup_orphaned_info()
{
  std::lock_guard<std::recursive_mutex> scoped_lock( mutex_ );

  // Drop anything keyed by a sample number that no longer exists (the empty key is always kept).
  const set<int> &valid_samples = sample_numbers_;
  transformSampleKeyedInfo( [&valid_samples]( const set<int> &samples ) -> std::optional<set<int>> {
    const bool all_present = std::includes( begin(valid_samples), end(valid_samples),
                                            begin(samples), end(samples) );
    return all_present ? std::optional<set<int>>( samples ) : std::nullopt;
  } );
  
  
  if( m_displayedDetectors )
  {
    bool missing_det = false;
    for( const string &det_name : *m_displayedDetectors )
    {
      const auto pos = std::find( begin(detector_names_), end(detector_names_), det_name );
      if( pos == end(detector_names_) )
        missing_det = true;
    }
      
    if( missing_det )
      m_displayedDetectors->clear();
  }//if( m_displayedDetectors )
  
  // The states of items in samples that are gone - and the items that then are in no sample
  set<string> orphaned_items;
  for( std::map<int,std::vector<RadItemState>>::iterator iter = begin(m_radItemStates); iter != end(m_radItemStates); )
  {
    if( sample_numbers_.count( iter->first ) )
    {
      ++iter;
      continue;
    }
    
    for( const RadItemState &state : iter->second )
      orphaned_items.insert( state.itemId );
    iter = m_radItemStates.erase( iter );
  }//for( loop over the samples with item states )
  
  for( std::pair<const int,std::vector<RadItemState>> &sample_states : m_radItemStates )
  {
    for( RadItemState &state : sample_states.second )
    {
      orphaned_items.erase( state.itemId );
      if( !sample_numbers_.count( state.backgroundSample ) )
        state.backgroundSample = -1;
    }
  }
  
  m_radItems.erase( std::remove_if( begin(m_radItems), end(m_radItems),
    [&orphaned_items]( const RadItemInfo &item ){ return orphaned_items.count( item.id ) != 0; } ),
    end(m_radItems) );
  
  setModified();
}//void cleanup_orphaned_info()


void SpecMeas::change_sample_numbers( const vector<pair<int,int>> &from_to_sample_nums )
{
  SpecFile::change_sample_numbers( from_to_sample_nums );
  change_sample_numbers_spec_meas_stuff( from_to_sample_nums );
}


void SpecMeas::change_sample_numbers_spec_meas_stuff( const std::vector<std::pair<int,int>> &from_to_sample_nums )
{
  // What is keyed by sample numbers goes through transformSampleKeyedInfo (peaks, tool states,
  //  displayed samples, LLM history); the measured-item states, keyed by single samples and
  //  naming a background sample, follow their own rule below.
  //  The runtime-only m_autoSearchInFlight and m_bgRecoveredForForeground are left alone: they are
  //  empty while a file is being loaded or copied (when sample numbers get changed), and this
  //  function may be called with `mutex_` held, so taking `m_autoSearchMutex` here would invert
  //  the required lock order.
  //  (The RelActCalcAuto state also records the sample numbers it was computed for, but only
  //  informationally, so isnt updated here.)
  if( from_to_sample_nums.empty() )
    return;
  
  transformSampleKeyedInfo( [&from_to_sample_nums]( const set<int> &orig_samples ) -> std::optional<set<int>> {
    set<int> answer;
    for( const int orig_sample : orig_samples )
    {
      const auto pos = std::find_if( begin(from_to_sample_nums), end(from_to_sample_nums),
                  [orig_sample]( const pair<int,int> &val ){ return val.first == orig_sample;} );
      answer.insert( (pos == end(from_to_sample_nums)) ? orig_sample : pos->second );
    }
    return answer;
  } );
  
  // The states of the measured items: those of a sample that keeps its number, or gets another.
  //  The states of a number that a renumbered sample now has, but that no sample came from, are
  //  of a sample that was removed.  (Two samples made into one - a sample renumbered onto another
  //  that keeps its number - are not told from that: the states of the one that kept it are
  //  dropped, where the peaks keep one of the two sets.  Nothing renumbers so at present.)
  if( !m_radItemStates.empty() )
  {
    std::map<int,std::vector<RadItemState>> item_states;
    for( std::pair<const int,std::vector<RadItemState>> &sample_states : m_radItemStates )
    {
      const int orig_sample = sample_states.first;
      const auto from_pos = std::find_if( begin(from_to_sample_nums), end(from_to_sample_nums),
                  [orig_sample]( const pair<int,int> &val ){ return val.first == orig_sample; } );
      const bool is_taken = std::any_of( begin(from_to_sample_nums), end(from_to_sample_nums),
                  [orig_sample]( const pair<int,int> &val ){ return val.second == orig_sample; } );
      
      if( from_pos != end(from_to_sample_nums) )
        item_states[from_pos->second] = std::move( sample_states.second );
      else if( !is_taken )
        item_states[orig_sample] = std::move( sample_states.second );
    }//for( loop over the samples with item states )
    
    // The background a state is of goes by the same rule
    for( std::pair<const int,std::vector<RadItemState>> &sample_states : item_states )
    {
      for( RadItemState &state : sample_states.second )
      {
        const int orig_background = state.backgroundSample;
        if( orig_background < 0 )
          continue;
        
        const auto from_pos = std::find_if( begin(from_to_sample_nums), end(from_to_sample_nums),
                  [orig_background]( const pair<int,int> &val ){ return val.first == orig_background; } );
        const bool is_taken = std::any_of( begin(from_to_sample_nums), end(from_to_sample_nums),
                  [orig_background]( const pair<int,int> &val ){ return val.second == orig_background; } );
        if( from_pos != end(from_to_sample_nums) )
          state.backgroundSample = from_pos->second;
        else if( is_taken )
          state.backgroundSample = -1;
      }//for( loop over the states of a sample )
    }//for( loop over the samples with item states )
    
    m_radItemStates = std::move( item_states );
  }//if( !m_radItemStates.empty() )
}//void change_sample_numbers( const std::vector<std::pair<int,int>> &from_to_sample_nums );


void SpecMeas::transformSampleKeyedInfo(
                const std::function<std::optional<std::set<int>>(const std::set<int> &)> &new_key )
{
  std::lock_guard<std::recursive_mutex> scoped_lock( mutex_ );

  // The first entry (in map order) re-keyed to a given key keeps it; `insert` wont overwrite.
  const auto transform_map = [&new_key]( auto &sample_keyed_map ){
    std::remove_reference_t<decltype(sample_keyed_map)> new_map;
    for( const auto &samples_value : sample_keyed_map )
    {
      const std::optional<set<int>> key = new_key( samples_value.first );
      if( key )
        new_map.insert( std::make_pair( *key, samples_value.second ) );
    }
    sample_keyed_map = std::move( new_map );
  };//transform_map lambda
  
  if( m_peaks )
    transform_map( *m_peaks );
  
  transform_map( m_autoSearchPeaks );
  
#if( USE_LLM_INTERFACE )
  transform_map( m_llmConversationHistory );
  transform_map( m_llmHistoryCopies );
#endif

  for( SampleKeyedToolStates &states : m_toolStates )
    states.transformKeys( new_key );
  
  if( m_displayedSampleNumbers )
  {
    const std::optional<set<int>> displayed = new_key( *m_displayedSampleNumbers );
    if( displayed )
      *m_displayedSampleNumbers = *displayed;
    else
      m_displayedSampleNumbers->clear();
  }//if( m_displayedSampleNumbers )
}//void transformSampleKeyedInfo(...)


void SpecMeas::rekeySampleKeyedInfoForSum( const std::set<int> &summed, const int new_sample )
{
  if( summed.empty() )
    return;
  
  transformSampleKeyedInfo( [&summed, new_sample]( const set<int> &samples ) -> std::optional<set<int>> {
    if( samples == summed )
      return set<int>{ new_sample };
    
    const bool overlaps = std::any_of( begin(samples), end(samples),
                                       [&summed]( const int sample ){ return summed.count(sample) > 0; } );
    return overlaps ? std::nullopt : std::optional<set<int>>( samples );
  } );
}//void rekeySampleKeyedInfoForSum( const std::set<int> &summed, const int new_sample )


Wt::Signal<> &SpecMeas::aboutToBeDeleted()
{
  return m_aboutToBeDeleted;
}


/*
void shiftPeaksHelper( std::map<std::set<int>, std::shared_ptr< std::deque< std::shared_ptr<const PeakDef> > > > &input,
                       map< std::shared_ptr<const PeakDef>, std::shared_ptr<const PeakDef> > &shiftedPeaks,
                       set< std::shared_ptr<const PeakContinuum> > &shiftedContinuums,
                       const std::vector<float> &old_pars,
                       const std::vector< std::pair<float,float> > &old_devpairs,
                       const SpecUtils::EnergyCalType old_eqn_type,
                       const std::vector<float> &new_pars,
                       const std::vector< std::pair<float,float> > &new_devpairs,
                       const SpecUtils::EnergyCalType new_eqn_type,
                       const size_t nbins )
{
  typedef std::shared_ptr<const PeakDef> PeakPtr;
  typedef std::deque< std::shared_ptr<const PeakDef> > PeakDeque;
  typedef std::shared_ptr< PeakDeque >                 PeakDequeShrdPtr;
  typedef std::map<std::set<int>, PeakDequeShrdPtr > SampleNumsToPeakMap;
  
  for( SampleNumsToPeakMap::value_type &vt : input )
  {
    PeakDequeShrdPtr peakdeque = vt.second;
    if( !peakdeque )
      continue;
    
    PeakDeque newpeaks;
    
    for( PeakPtr peak : *peakdeque )
    {
      if( !peak )
        continue;
      
      const map< PeakPtr, PeakPtr >::iterator pos = shiftedPeaks.find( peak );
      if( pos != shiftedPeaks.end() )
      {
        newpeaks.push_back( pos->second );
        continue;
      }
      
      auto newpeak = std::make_shared<PeakDef>( *peak );
      
      const bool shiftCont = !shiftedContinuums.count( newpeak->continuum() );
      shiftedContinuums.insert( newpeak->continuum() );
      
      SpecMeas::translatePeakForCalibrationChange( *newpeak, old_pars, old_devpairs,
                                        old_eqn_type, new_pars, new_devpairs,
                                        new_eqn_type, nbins, shiftCont );
      
      shiftedPeaks[peak] = newpeak;
      newpeaks.push_back( newpeak );
    }//for( PeakPtr peak : *peakdeque )
    
    peakdeque->swap( newpeaks );
  }//for( SampleNumsToPeakMap::value_type : *m_peaks )
}//shiftPeaksHelper
*/






