#ifndef RefSpectraModel_h
#define RefSpectraModel_h

#include <Wt/WModelIndex.h>
#include <Wt/WAbstractItemModel.h>

#include <memory>
#include <set>
#include <string>
#include <vector>
#include <utility>


#include <Wt/WAny.h>


class RefSpectraModel : public Wt::WAbstractItemModel
{
public:
  RefSpectraModel();
  virtual ~RefSpectraModel();

  // Required WAbstractItemModel overrides
  virtual int columnCount( const Wt::WModelIndex &parent = Wt::WModelIndex() ) const override;
  virtual int rowCount( const Wt::WModelIndex &parent = Wt::WModelIndex() ) const override;
  virtual Wt::WModelIndex parent( const Wt::WModelIndex &index ) const override;
  virtual Wt::WModelIndex index( int row, int column, const Wt::WModelIndex &parent = Wt::WModelIndex() ) const override;
  virtual Wt::cpp17::any data( const Wt::WModelIndex &index, Wt::ItemDataRole role = Wt::ItemDataRole::Display ) const override;
  virtual Wt::cpp17::any headerData( int section, Wt::Orientation orientation = Wt::Orientation::Horizontal, Wt::ItemDataRole role = Wt::ItemDataRole::Display ) const override;

  virtual void sort(int column, Wt::SortOrder order = Wt::SortOrder::Ascending );

  // Custom methods for managing the filesystem data

  /** Add a base directory to the model.  Returns the index of the new root node. */
  /** Adds a top-level folder, shown as `displayName` (or, if empty, the folder's name with '_' as ' '). */
  Wt::WModelIndex addBaseDirectory( const std::string &path, const std::string &displayName = "" );
  /** Remove a base directory from the model. */
  void removeBaseDirectory( const std::string &path );
  /** Folders (or files) not to list anywhere in the tree, e.g. reference-spectra sets the user disabled
   in the user library; paths as SpecUtils::lexically_normalize_path gives them.  Set before adding the
   base directories they are under.
   */
  void setHiddenPaths( const std::set<std::string> &paths );
  void refresh();
  std::string getFilePath( const Wt::WModelIndex &index ) const;
  std::string getDisplayName( const Wt::WModelIndex &index ) const;
  bool isDirectory( const Wt::WModelIndex &index ) const;

  Wt::WModelIndex indexForDisplayName( const std::string &displayName, const Wt::WModelIndex &parent ) const;

  /** The full paths of the files and folders in a folder, each with whether it is a folder.
   Paths are UTF-8, on Windows too.  Throws exception if the folder can not be read.
   */
  static std::vector<std::pair<std::string,bool>> folderContents( const std::string &path );
private:
  struct Node {
    std::string name;
    std::string fullPath;
    bool isDirectory;
    std::vector<std::unique_ptr<Node>> children;
    Node *parent;
    
    Node( const std::string &n, const std::string &p, bool isDir, Node *par = nullptr )
      : name(n), fullPath(p), isDirectory(isDir), parent(par) {}
    
    void sort_children( Wt::SortOrder order );
  };

  std::vector<std::unique_ptr<Node>> m_rootNodes;
  std::set<std::string> m_hiddenPaths;
  
  void populateNode( Node *node ) const;
  Node* getNode( const Wt::WModelIndex &index ) const;
  Wt::WModelIndex createIndex( int row, int column, Node *node ) const;
};

#endif // RefSpectraModel_h 
