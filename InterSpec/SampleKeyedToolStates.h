#ifndef SampleKeyedToolStates_h
#define SampleKeyedToolStates_h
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

#include <set>
#include <memory>
#include <string>
#include <vector>
#include <optional>
#include <functional>

namespace rapidxml
{
  template<class Ch> class xml_node;
  template<class Ch> class xml_document;
}


/** The saved GUI states of one analysis tool (e.g., the Activity/Shielding Fit tool) for a spectrum
 file, each keyed by the set of foreground sample numbers it was made for.

 States are kept in most-recently-used (MRU) order, so that sample numbers without a state of their
 own can inherit the state the user last used, via #forSamples.

 The empty set is the key of a state of unknown provenance - a state read from a multi-sample file
 written before tool states were keyed by sample number.  It is only ever used to inherit from, and is
 dropped as soon as a state is saved for actual sample numbers.

 Stored documents are never modified, so they may be shared between copies.
 */
class SampleKeyedToolStates
{
public:
  typedef std::shared_ptr<const rapidxml::xml_document<char>> DocPtr;

  struct Entry
  {
    std::set<int> samples;
    DocPtr doc;
  };//struct Entry

  /** Returns the state saved for exactly these sample numbers, or nullptr. */
  DocPtr exact( const std::set<int> &samples ) const;

  /** Returns the state for these sample numbers: the one saved for them, else the most recently used
   one (which they inherit), else nullptr.

   \param is_exact If non-null, set to whether the returned state was saved for exactly `samples`.
   */
  DocPtr forSamples( const std::set<int> &samples, bool *is_exact = nullptr ) const;

  /** Returns the most recently used state, or nullptr if there are none. */
  DocPtr mostRecent() const;

  /** Saves `doc` for `samples`, making it the most recently used state.

   Saving for non-empty sample numbers also removes the empty-set legacy state, if any.
   Passing a nullptr `doc` is the same as calling #remove.

   \returns If the stored content changed - not just the MRU order.
   */
  bool set( const std::set<int> &samples, DocPtr doc );

  /** Removes the state for exactly these sample numbers; returns if one was removed. */
  bool remove( const std::set<int> &samples );

  /** Makes the state for exactly these sample numbers the most recently used; no-op if there isnt one. */
  void markUsed( const std::set<int> &samples );

  /** Changes the key of every state: `new_key` returns the new sample numbers for a key, or
   std::nullopt to drop that state.  If two states end up with the same key, the more recently used
   one is kept.  The MRU order is otherwise kept.

   If the most recently used state is dropped, it is kept as the un-keyed state (replacing any
   other), so that samples without a state of their own still inherit it.

   \returns If any state was dropped or re-keyed.
   */
  bool transformKeys( const std::function<std::optional<std::set<int>>(const std::set<int> &)> &new_key );

  /** All states, most recently used first. */
  const std::vector<Entry> &entries() const;

  bool empty() const;
  void clear();

  /** Adds the states as children of `parent`, each being a deep copy of its document's root node
   (e.g., <ShieldingSourceFit>), with a `samples="1 2 3"` attribute, most recently used first.
   Because older versions of InterSpec only look at the first such node, they get the most recently
   used state.

   States whose sample numbers are not all in `file_samples` are skipped.
   The un-keyed (empty-set) state is written without a `samples` attribute.
   If the file has at most one sample number, only the state that sample uses is written (its own,
   else the most recently used), without a `samples` attribute - the same as before states were
   keyed by sample number.

   \param parent The <DHS:InterSpec> node; must be part of a document.
   \param node_name The name of the root node of the tool states; only used for validation.
   \param file_samples All the sample numbers of the spectrum file.
   */
  void toXml( rapidxml::xml_node<char> *parent, const char *node_name,
              const std::set<int> &file_samples ) const;

  /** Reads all children of `parent` named `node_name`, replacing current contents.

   A node with a `samples` attribute is keyed by those sample numbers.  A node without one is keyed by
   the file's sample number, if the file has exactly one, otherwise by the empty set (legacy).
   Document order is taken as the MRU order.  The first node for a given key wins.

   \param warnings Messages for nodes that could not be read are appended to this.
   */
  void fromXml( const rapidxml::xml_node<char> *parent, const char *node_name,
                const std::set<int> &file_samples, std::vector<std::string> &warnings );

  /** Returns a new document with a deep copy of `source` as its root node. */
  static std::unique_ptr<rapidxml::xml_document<char>> cloneToDoc( const rapidxml::xml_node<char> *source );

  /** Returns if the two documents print to identical XML. */
  static bool sameContent( const rapidxml::xml_document<char> *lhs, const rapidxml::xml_document<char> *rhs );

#if( PERFORM_DEVELOPER_CHECKS )
  /** Throws an exception describing the first difference, if the keys, MRU order, or document content
   differ.
   */
  static void equalEnough( const SampleKeyedToolStates &lhs, const SampleKeyedToolStates &rhs );
#endif

private:
  /** Index 0 is the most recently used; keys are unique.  There are only ever a modest number of
   states, so a linear search is fine.
   */
  std::vector<Entry> m_entries;
};//class SampleKeyedToolStates

#endif //SampleKeyedToolStates_h
