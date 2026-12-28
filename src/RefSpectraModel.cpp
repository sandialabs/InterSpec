#include "InterSpec/RefSpectraModel.h"
#include <Wt/WModelIndex.h>

#include <algorithm>
#include <iostream>
#include <filesystem>

#include "SpecUtils/Filesystem.h"
#include "SpecUtils/StringAlgo.h"

#include "InterSpec/DecayDataBaseServer.h"

using namespace std;
namespace fs = std::filesystem;

RefSpectraModel::RefSpectraModel()
  : Wt::WAbstractItemModel()
{
}


RefSpectraModel::~RefSpectraModel()
{
}


int RefSpectraModel::columnCount( const Wt::WModelIndex &parent ) const
{
  return 1;  // We only need one column for the file/directory name
}//int columnCount( const Wt::WModelIndex &parent ) const


int RefSpectraModel::rowCount( const Wt::WModelIndex &parent ) const
{
  if( !parent.isValid() )
    return static_cast<int>( m_rootNodes.size() );
  
  Node *node = getNode( parent );
  if( !node )
    return 0;
  
  return static_cast<int>( node->children.size() );
}//int rowCount( const Wt::WModelIndex &parent ) const


Wt::WModelIndex RefSpectraModel::parent( const Wt::WModelIndex &index ) const
{
  if( !index.isValid() )
    return Wt::WModelIndex();
  
  Node *node = getNode( index );
  if( !node || !node->parent )
    return Wt::WModelIndex();
  
  // Find the row of this node in its parent's children
  const auto &siblings = node->parent->parent ? node->parent->parent->children : m_rootNodes;
  auto it = std::find_if( siblings.begin(), siblings.end(),
                         [node]( const auto &n ) { return n.get() == node->parent; } );
  
  if( it == siblings.end() )
    return Wt::WModelIndex();
  
  return createIndex( static_cast<int>(std::distance(begin(siblings), it)), 0, node->parent );
}//Wt::WModelIndex parent( const Wt::WModelIndex &index ) const


Wt::WModelIndex RefSpectraModel::index( int row, int column, const Wt::WModelIndex &parent ) const
{
  if( row < 0 || column != 0 )
    return Wt::WModelIndex();
  
  if( !parent.isValid() )
  {
    if( row >= static_cast<int>(m_rootNodes.size()) )
      return Wt::WModelIndex();
    return createIndex( row, column, m_rootNodes[row].get() );
  }
  
  Node *parentNode = getNode( parent );
  if( !parentNode || row >= static_cast<int>(parentNode->children.size()) )
    return Wt::WModelIndex();
  
  return createIndex( row, column, parentNode->children[row].get() );
}//Wt::WModelIndex index(...) const


Wt::cpp17::any RefSpectraModel::data( const Wt::WModelIndex &index, Wt::ItemDataRole role ) const
{
  if( !index.isValid() )
    return Wt::cpp17::any();
  
  Node *node = getNode( index );
  if( !node )
    return Wt::cpp17::any();
  
  if( role == Wt::ItemDataRole::Display )
    return Wt::cpp17::any( node->name );
  
  return Wt::cpp17::any();
}//Wt::cpp17::any data(...) const


Wt::cpp17::any RefSpectraModel::headerData( int section, Wt::Orientation orientation, Wt::ItemDataRole role ) const
{
  if( orientation == Wt::Orientation::Horizontal && role == Wt::ItemDataRole::Display ) {
    return Wt::cpp17::any( Wt::WString::tr("rs-dialog-title") );
  }
  
  return Wt::cpp17::any();
}//Wt::cpp17::any headerData(...) const


void RefSpectraModel::Node::sort_children( Wt::SortOrder order )
{
  std::sort( begin(children), end(children), [order]( const std::unique_ptr<Node> &a, const std::unique_ptr<Node> &b ) {
    return (order == Wt::SortOrder::Ascending) ? (a->name < b->name) : (b->name < a->name);
  } );

  for( const std::unique_ptr<Node> &child : children )
    child->sort_children( order );
}//void sort( Wt::SortOrder order );


void RefSpectraModel::sort( int column, Wt::SortOrder order )
{
  layoutAboutToBeChanged().emit();

  std::sort( m_rootNodes.begin(), m_rootNodes.end(), [order]( const std::unique_ptr<Node> &a, const std::unique_ptr<Node> &b ) {
    return (order == Wt::SortOrder::Ascending) ? (a->name < b->name) : (b->name < a->name);
  } );

  for( const std::unique_ptr<Node> &node : m_rootNodes )
    node->sort_children( order );

  layoutChanged().emit();
}//void sort(...)


Wt::WModelIndex RefSpectraModel::addBaseDirectory( const std::string &path, const std::string &displayName )
{
  try 
  {
    if( !SpecUtils::is_directory( path ) )
      return Wt::WModelIndex();

    std::string name = displayName;
    if( name.empty() )
    {
      name = SpecUtils::filename( path );
      SpecUtils::ireplace_all( name, "_", " " ); // Replace underscores with spaces
    }
    
    std::unique_ptr<Node> node = std::make_unique<Node>( name, path, true );
    
    //We wont populate child nodes until we actually want to access their data, incase the
    //  directory is some really tons of files.
    //populateNode( node.get() );
    
    // Notify that we've added a new root node
    beginInsertRows( Wt::WModelIndex(), static_cast<int>(m_rootNodes.size()), static_cast<int>(m_rootNodes.size()) );
    m_rootNodes.push_back( std::move(node) );
    endInsertRows();

    return createIndex( static_cast<int>(m_rootNodes.size() - 1), 0, m_rootNodes.back().get() );
  }catch( const std::exception &e )
  {
    std::cerr << "Error adding base directory " << path << ": " << e.what() << std::endl;
  }

  return Wt::WModelIndex();
}//Wt::WModelIndex addBaseDirectory( const std::string &path )


void RefSpectraModel::removeBaseDirectory( const std::string &path )
{
  auto it = std::find_if( m_rootNodes.begin(), m_rootNodes.end(),
                         [&path]( const auto &node ) -> bool { 
    try
    { 
      const std::string normed_node_path = SpecUtils::lexically_normalize_path( node->fullPath );
      const std::string normed_path = SpecUtils::lexically_normalize_path( path );
      return normed_node_path == normed_path; 
    }catch( const std::exception &e )
    {
      std::cerr << "RefSpectraModel::removeBaseDirectory() - Invalid directory: '" << path << "'" << std::endl;
      return node->fullPath == path; 
    }
  } );
  
  if( it != m_rootNodes.end() ) {
    int row = static_cast<int>( std::distance( begin(m_rootNodes), it ) );
    beginRemoveRows( Wt::WModelIndex(), row, row );
    m_rootNodes.erase( it );
    endRemoveRows();
  }
}//void removeBaseDirectory( const std::string &path )


void RefSpectraModel::refresh()
{
  // Store the current paths
  std::vector<std::string> paths;
  for( const auto &node : m_rootNodes ) {
    paths.push_back( node->fullPath );
  }
  
  // Clear the model
  const bool nonEmpty = !m_rootNodes.empty(); 
  if( nonEmpty )
  {
    beginRemoveRows( Wt::WModelIndex(), 0, static_cast<int>(m_rootNodes.size()) - 1 );
    m_rootNodes.clear();
    endRemoveRows();
  }
  
  // Re-add all directories
  for( const auto &path : paths )
    addBaseDirectory( path );
}//void refresh()


std::string RefSpectraModel::getFilePath( const Wt::WModelIndex &index ) const
{
  Node *node = getNode( index );
  return node ? node->fullPath : "";
}//std::string getFilePath( const Wt::WModelIndex &index ) const


std::string RefSpectraModel::getDisplayName( const Wt::WModelIndex &index ) const
{
  Node *node = getNode( index );
  return node ? node->name : "";
}//std::string getDisplayName( const Wt::WModelIndex &index ) const


bool RefSpectraModel::isDirectory( const Wt::WModelIndex &index ) const
{
  Node *node = getNode( index );
  return node ? node->isDirectory : false;
}//bool isDirectory( const Wt::WModelIndex &index ) const


Wt::WModelIndex RefSpectraModel::indexForDisplayName( const std::string &displayName, const Wt::WModelIndex &parent ) const
{
  if( !parent.isValid() )
  {
    for( size_t i = 0; i < m_rootNodes.size(); ++i )
    {
      if( m_rootNodes[i]->name == displayName )
        return createIndex( static_cast<int>(i), 0, m_rootNodes[i].get() );
    }

    return Wt::WModelIndex();
  }//if( !parent.isValid() )

  Node *node = getNode( parent );
  if( !node )
    return Wt::WModelIndex();
  
  for( size_t i = 0; i < node->children.size(); ++i )
  {
    if( node->children[i]->name == displayName )
      return createIndex( static_cast<int>(i), 0, node->children[i].get() );
  }

  return Wt::WModelIndex();
}//Wt::WModelIndex indexForDisplayName(...) const


void RefSpectraModel::setHiddenPaths( const std::set<std::string> &paths )
{
  m_hiddenPaths = paths;
}//setHiddenPaths(...)


std::vector<std::pair<std::string,bool>> RefSpectraModel::folderContents( const std::string &path )
{
  // On Windows, converting between a fs::path and a std::string uses the computer's code page, and throws
  //  for characters not in it, so convert to and from UTF-8 through wide strings.
#ifdef _WIN32
  const fs::path folder( SpecUtils::convert_from_utf8_to_utf16( path ) );
#else
  const fs::path folder( path );
#endif

  std::vector<std::pair<std::string,bool>> contents;
  for( const fs::directory_entry &entry : fs::directory_iterator( folder ) )
  {
#ifdef _WIN32
    const std::string entry_path = SpecUtils::convert_from_utf16_to_utf8( entry.path().wstring() );
#else
    const std::string entry_path = entry.path().string();
#endif

    std::error_code ec; // So an entry we cant get the status of doesnt keep us from the others
    contents.emplace_back( entry_path, entry.is_directory( ec ) );
  }

  return contents;
}//std::vector<std::pair<std::string,bool>> folderContents( const std::string &path )


void RefSpectraModel::populateNode( Node *node ) const
{
  try 
  {
    const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
    assert( db );

    vector<tuple<std::string,std::string,bool,const SandiaDecay::Nuclide *>> dir_entries;
    for( const std::pair<std::string,bool> &entry : folderContents(node->fullPath) )
    {
      const std::string &entryPathStr = entry.first;
      const bool isDir = entry.second;
      const std::string entryName = SpecUtils::filename( entryPathStr );

      if( entryName.empty() || entryName.front() == '.' )
        continue;

      if( !m_hiddenPaths.empty() && m_hiddenPaths.count( SpecUtils::lexically_normalize_path( entryPathStr ) ) )
        continue;

      if( !isDir && (SpecUtils::iequals_ascii( entryName, "readme.txt" )
                     || SpecUtils::iequals_ascii( entryName, "readme.xml" ) ) )
      {
        continue;
      }

      const std::string::size_type underscore_pos = entryName.find( '_' );
      const SandiaDecay::Nuclide * const nuc = ((underscore_pos != string::npos) && !isDir)
                                                  ? db->nuclide(entryName.substr(0,underscore_pos))
                                                  : nullptr;

      dir_entries.emplace_back( entryName, entryPathStr, isDir, nuc );
    }//for( loop over folderContents(node->fullPath) )



    std::sort( begin(dir_entries), end(dir_entries), [db]( const auto &lhs, const auto &rhs ) -> bool {
      const string &lhs_name = std::get<0>(lhs);
      const string &rhs_name = std::get<0>(rhs);

      const bool lhs_is_dir = std::get<2>(lhs);
      const bool rhs_is_dir = std::get<2>(rhs);

      // Put directories before files
      if( lhs_is_dir != rhs_is_dir )
          return lhs_is_dir;

      // Sort directories by alphabetical name
      if( lhs_is_dir && rhs_is_dir )
        return lhs_name < rhs_name;

      const bool lhs_is_back = SpecUtils::istarts_with(lhs_name, "background");
      const bool rhs_is_back = SpecUtils::istarts_with(rhs_name, "background");
      if( lhs_is_back || rhs_is_back )
        return lhs_is_back > rhs_is_back;

      //If the name is like "U238_Sh_raw_...", try to extract the nuclide
      //  We could use a bit more sophisticated of a regex to extract Nuclide name, but for now we'll just try
      //  whatever comes before the first underscore.
      const SandiaDecay::Nuclide * const lhs_nuc = std::get<3>(lhs);
      const SandiaDecay::Nuclide * const rhs_nuc = std::get<3>(rhs);

      if( !lhs_nuc && !rhs_nuc )
        return lhs_name < rhs_name;

      // We'll list non-nuclide first
      if( !lhs_nuc )
        return false;

      if( !rhs_nuc )
        return true;

      if( lhs_nuc->atomicNumber != rhs_nuc->atomicNumber )
        return (lhs_nuc->atomicNumber < rhs_nuc->atomicNumber);

      if( lhs_nuc->massNumber != rhs_nuc->massNumber )
        return (lhs_nuc->massNumber < rhs_nuc->massNumber);

      return (lhs_nuc->isomerNumber < rhs_nuc->isomerNumber);
    } );


    for( const tuple<std::string,std::string,bool,const SandiaDecay::Nuclide *> &entry : dir_entries )
    {
      std::string entryName = std::get<0>(entry);
      const std::string entryPathStr = std::get<1>(entry);
      const bool isDir = std::get<2>(entry);

      // If not a directory, remove extension and replace all underscores with spaces.
      if( !isDir )
      {
        const std::string ext = SpecUtils::file_extension( entryName );
        if( !ext.empty() )
          entryName = entryName.substr( 0, entryName.size() - ext.size() );
      }//if( !isDir )

      SpecUtils::ireplace_all( entryName, "_", " " ); // Replace underscores with spaces

      std::unique_ptr<Node> child = std::make_unique<Node>( entryName, entryPathStr, isDir, node );
      
      //We will not populate child directories yet - we'll wait until that data is actually
      //  requested - this saves us recursively iterating over tons of files we wont actually use.
      //if( isDir )
      //  populateNode( child.get() );
      
      node->children.push_back( std::move(child) );
    }
  } catch( const std::exception &e ) {
    std::cerr << "Error reading directory " << node->fullPath << ": " << e.what() << std::endl;
  }
}//void RefSpectraModel::populateNode( Node *node )


RefSpectraModel::Node *RefSpectraModel::getNode( const Wt::WModelIndex &index ) const
{
  Node *node = static_cast<Node *>(index.internalPointer());
  
  // We dont populate directory child nodes until we need the data, so we'll check for this
  //  before returning the node, and populate if necessary.
  //  We only access nodes through this function.
  if( node && node->isDirectory && node->children.empty() )
    populateNode( node );
  
  return node;
}//RefSpectraModel::Node *getNode(...) const


Wt::WModelIndex RefSpectraModel::createIndex( int row, int column, Node *node ) const
{
  return WAbstractItemModel::createIndex( row, column, (void *)node );
}//Wt::WModelIndex createIndex(...) const
