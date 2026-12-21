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

#include <string>
#include <cassert>
#include <cstring>
#include <iterator>
#include <algorithm>
#include <stdexcept>

#include "external_libs/SpecUtils/3rdparty/rapidxml/rapidxml.hpp"
#include "external_libs/SpecUtils/3rdparty/rapidxml/rapidxml_print.hpp"

#include "SpecUtils/ParseUtils.h"
#include "SpecUtils/StringAlgo.h"
#include "SpecUtils/RapidXmlUtils.hpp"

#include "InterSpec/SampleKeyedToolStates.h"

using namespace std;

namespace
{
  /** Makes `target` a deep copy of `source` - names, values, and attributes are copied into the
   memory of the document `target` is part of (rapidxml's own `clone_node` would share them).
   */
  void clone_node_deep( const rapidxml::xml_node<char> *source, rapidxml::xml_node<char> *target )
  {
    using namespace rapidxml;

    assert( source && target && target->document() );
    xml_document<char> *doc = target->document();

    // Copies are null-terminated, as some deserializers read values as C-strings.
    const auto copy_str = [doc]( const char *str, const size_t len ) -> char * {
      char *answer = doc->allocate_string( nullptr, len + 1 );
      if( len )
        std::memcpy( answer, str, len );
      answer[len] = '\0';
      return answer;
    };

    target->remove_all_nodes();
    target->remove_all_attributes();
    target->type( source->type() );

    target->name( copy_str( source->name(), source->name_size() ), source->name_size() );
    target->value( copy_str( source->value(), source->value_size() ), source->value_size() );

    for( const xml_attribute<char> *attr = source->first_attribute(); attr; attr = attr->next_attribute() )
    {
      const char *name = copy_str( attr->name(), attr->name_size() );
      const char *value = copy_str( attr->value(), attr->value_size() );
      target->append_attribute( doc->allocate_attribute( name, value, attr->name_size(), attr->value_size() ) );
    }

    for( const xml_node<char> *child = source->first_node(); child; child = child->next_sibling() )
    {
      xml_node<char> *cloned_child = doc->allocate_node( child->type() );
      target->append_node( cloned_child );
      clone_node_deep( child, cloned_child );
    }
  }//void clone_node_deep(...)


  string to_string( const set<int> &samples )
  {
    string answer;
    for( const int sample : samples )
      answer += (answer.empty() ? "" : " ") + std::to_string( sample );
    return answer;
  }//string to_string( const set<int> &samples )
}//namespace


SampleKeyedToolStates::DocPtr SampleKeyedToolStates::exact( const std::set<int> &samples ) const
{
  for( const Entry &entry : m_entries )
  {
    if( entry.samples == samples )
      return entry.doc;
  }
  return nullptr;
}//DocPtr exact( const std::set<int> &samples ) const


SampleKeyedToolStates::DocPtr SampleKeyedToolStates::forSamples( const std::set<int> &samples,
                                                                  bool *is_exact ) const
{
  const DocPtr doc = exact( samples );
  if( is_exact )
    *is_exact = !!doc;

  return doc ? doc : mostRecent();
}//DocPtr forSamples(...) const


SampleKeyedToolStates::DocPtr SampleKeyedToolStates::mostRecent() const
{
  return m_entries.empty() ? nullptr : m_entries.front().doc;
}


bool SampleKeyedToolStates::set( const std::set<int> &samples, DocPtr doc )
{
  if( !doc )
    return remove( samples );

  bool changed = true;
  const vector<Entry>::iterator pos = std::find_if( begin(m_entries), end(m_entries),
                                    [&samples]( const Entry &e ){ return e.samples == samples; } );
  if( pos != end(m_entries) )
  {
    changed = !sameContent( pos->doc.get(), doc.get() );
    m_entries.erase( pos );
  }

  m_entries.insert( begin(m_entries), Entry{ samples, std::move(doc) } );

  // The legacy state is superseded as soon as the user saves a state for actual sample numbers.
  if( !samples.empty() )
    changed |= remove( std::set<int>{} );

  return changed;
}//bool set( const std::set<int> &samples, DocPtr doc )


bool SampleKeyedToolStates::remove( const std::set<int> &samples )
{
  const vector<Entry>::iterator pos = std::find_if( begin(m_entries), end(m_entries),
                                    [&samples]( const Entry &e ){ return e.samples == samples; } );
  if( pos == end(m_entries) )
    return false;

  m_entries.erase( pos );
  return true;
}//bool remove( const std::set<int> &samples )


void SampleKeyedToolStates::markUsed( const std::set<int> &samples )
{
  const vector<Entry>::iterator pos = std::find_if( begin(m_entries), end(m_entries),
                                    [&samples]( const Entry &e ){ return e.samples == samples; } );
  if( pos != end(m_entries) )
    std::rotate( begin(m_entries), pos, pos + 1 );
}//void markUsed( const std::set<int> &samples )


bool SampleKeyedToolStates::transformKeys(
                const std::function<std::optional<std::set<int>>(const std::set<int> &)> &new_key )
{
  bool changed = false;
  DocPtr dropped_most_recent;
  vector<Entry> new_entries;
  for( size_t i = 0; i < m_entries.size(); ++i )
  {
    const Entry &entry = m_entries[i];
    const std::optional<std::set<int>> key = new_key( entry.samples );
    const bool already_have = key && std::any_of( begin(new_entries), end(new_entries),
                                       [&key]( const Entry &e ){ return e.samples == *key; } );
    if( !key || already_have )
    {
      changed = true;
      if( i == 0 )
        dropped_most_recent = entry.doc;
      continue;
    }

    changed |= (*key != entry.samples);
    new_entries.push_back( Entry{ *key, entry.doc } );
  }//for( size_t i = 0; i < m_entries.size(); ++i )

  // Samples without a state of their own inherit the most recently used one; if its samples are
  //  gone, keep it as the un-keyed state, so they still do.
  if( dropped_most_recent )
  {
    new_entries.erase( std::remove_if( begin(new_entries), end(new_entries),
                                       []( const Entry &e ){ return e.samples.empty(); } ),
                       end(new_entries) );
    new_entries.insert( begin(new_entries), Entry{ std::set<int>{}, dropped_most_recent } );
  }//if( dropped_most_recent )

  m_entries = std::move( new_entries );
  return changed;
}//bool transformKeys(...)


const std::vector<SampleKeyedToolStates::Entry> &SampleKeyedToolStates::entries() const
{
  return m_entries;
}


bool SampleKeyedToolStates::empty() const
{
  return m_entries.empty();
}


void SampleKeyedToolStates::clear()
{
  m_entries.clear();
}


void SampleKeyedToolStates::toXml( rapidxml::xml_node<char> *parent, const char *node_name,
                                   const std::set<int> &file_samples ) const
{
  assert( parent && parent->document() && node_name );
  rapidxml::xml_document<char> *doc = parent->document();
  const bool single_sample_file = (file_samples.size() <= 1);

  // A single-sample file gets the one state its sample uses: its own, else the most recently used.
  const DocPtr single_sample_doc = single_sample_file ? exact( file_samples ) : nullptr;

  for( const Entry &entry : m_entries )
  {
    if( single_sample_doc && (entry.doc != single_sample_doc) )
      continue;

    const rapidxml::xml_node<char> *source = entry.doc ? entry.doc->first_node() : nullptr;
    if( !source )
      continue;

    assert( rapidxml::internal::compare( source->name(), source->name_size(), node_name, std::strlen(node_name), true ) );

    const bool in_file = std::includes( begin(file_samples), end(file_samples),
                                        begin(entry.samples), end(entry.samples) );
    if( !in_file )
      continue;

    rapidxml::xml_node<char> *node = doc->allocate_node( rapidxml::node_element );
    parent->append_node( node );
    clone_node_deep( source, node );

    if( single_sample_file )
      break;  // Written the same as before states were keyed by sample number: one node, no `samples`.

    if( !entry.samples.empty() )
    {
      const char *value = doc->allocate_string( to_string( entry.samples ).c_str() );
      node->append_attribute( doc->allocate_attribute( "samples", value ) );
    }
  }//for( const Entry &entry : m_entries )
}//void toXml(...)


void SampleKeyedToolStates::fromXml( const rapidxml::xml_node<char> *parent, const char *node_name,
                                     const std::set<int> &file_samples, std::vector<std::string> &warnings )
{
  m_entries.clear();
  if( !parent )
    return;

  for( const rapidxml::xml_node<char> *node = parent->first_node( node_name );
      node;
      node = node->next_sibling( node_name ) )
  {
    try
    {
      std::set<int> samples;
      const rapidxml::xml_attribute<char> *samples_attr = node->first_attribute( "samples" );
      if( samples_attr )
      {
        const string samples_str = SpecUtils::trim_copy( SpecUtils::xml_value_str( samples_attr ) );
        vector<int> sample_vec;
        if( !samples_str.empty()
           && (!SpecUtils::split_to_ints( samples_str.c_str(), samples_str.size(), sample_vec ) || sample_vec.empty()) )
          throw runtime_error( "invalid sample numbers ('" + samples_str + "')" );
        samples.insert( begin(sample_vec), end(sample_vec) );
      }else if( file_samples.size() == 1 )
      {
        samples = file_samples;
      }

      if( exact( samples ) )
      {
        warnings.push_back( string(node_name) + " state for samples {" + to_string(samples)
                            + "} appeared more than once; using the first." );
        continue;
      }

      unique_ptr<rapidxml::xml_document<char>> doc = cloneToDoc( node );

      // The key lives in memory, not in the document - remove the attribute from the copy.
      rapidxml::xml_node<char> *root = doc->first_node();
      if( rapidxml::xml_attribute<char> *attr = root->first_attribute( "samples" ) )
        root->remove_attribute( attr );

      m_entries.push_back( Entry{ samples, DocPtr( std::move(doc) ) } );
    }catch( std::exception &e )
    {
      warnings.push_back( "Could not decode InterSpec " + string(node_name) + " state in N42 file: "
                          + string( e.what() ) );
    }//try / catch
  }//for( loop over nodes named node_name )
}//void fromXml(...)


std::unique_ptr<rapidxml::xml_document<char>> SampleKeyedToolStates::cloneToDoc( const rapidxml::xml_node<char> *source )
{
  if( !source )
    throw runtime_error( "SampleKeyedToolStates::cloneToDoc: null source." );

  unique_ptr<rapidxml::xml_document<char>> doc = make_unique<rapidxml::xml_document<char>>();
  rapidxml::xml_node<char> *node = doc->allocate_node( rapidxml::node_element );
  doc->append_node( node );
  clone_node_deep( source, node );

  return doc;
}//cloneToDoc(...)


bool SampleKeyedToolStates::sameContent( const rapidxml::xml_document<char> *lhs, const rapidxml::xml_document<char> *rhs )
{
  if( !lhs || !rhs )
    return (lhs == rhs);

  string lhsdata, rhsdata;
  rapidxml::print( std::back_inserter(lhsdata), *lhs, 0 );
  rapidxml::print( std::back_inserter(rhsdata), *rhs, 0 );

  return (lhsdata == rhsdata);
}//bool sameContent(...)


#if( PERFORM_DEVELOPER_CHECKS )
void SampleKeyedToolStates::equalEnough( const SampleKeyedToolStates &lhs, const SampleKeyedToolStates &rhs )
{
  if( lhs.m_entries.size() != rhs.m_entries.size() )
    throw runtime_error( "Number of tool states differ: LHS has " + std::to_string(lhs.m_entries.size())
                         + ", RHS has " + std::to_string(rhs.m_entries.size()) );

  for( size_t i = 0; i < lhs.m_entries.size(); ++i )
  {
    const Entry &l = lhs.m_entries[i], &r = rhs.m_entries[i];
    if( l.samples != r.samples )
      throw runtime_error( "Tool state " + std::to_string(i) + " is for samples {" + to_string(l.samples)
                           + "} in LHS, but {" + to_string(r.samples) + "} in RHS" );

    if( !sameContent( l.doc.get(), r.doc.get() ) )
    {
      string lhsdata, rhsdata;
      if( l.doc )
        rapidxml::print( std::back_inserter(lhsdata), *l.doc, 0 );
      if( r.doc )
        rapidxml::print( std::back_inserter(rhsdata), *r.doc, 0 );
      throw runtime_error( "Tool state for samples {" + to_string(l.samples) + "} differs:\n\tLHS="
                           + lhsdata + "\n\tRHS=" + rhsdata );
    }
  }//for( size_t i = 0; i < lhs.m_entries.size(); ++i )
}//void equalEnough(...)
#endif //#if( PERFORM_DEVELOPER_CHECKS )
