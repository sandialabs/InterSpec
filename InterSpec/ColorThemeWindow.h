#ifndef ColorThemeWindow_h
#define ColorThemeWindow_h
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

#include <memory>
#include <string>
#include <vector>

#include <Wt/WContainerWidget.h>
#include <Wt/Core/observing_ptr.hpp>

#include "InterSpec/AuxWindow.h"


//Forward declarations
namespace Wt
{
  class WMenu;
  class WMenuItem;
  class WPushButton;
}//namespace Wt

class InterSpec;
struct ColorTheme;
class SimpleDialog;
class ColorThemeWidget;

/** This widget is a window that displays the default and database saved color
 themes in a menu and allows the user to select between them, to allow editing
 and applying for use within the app.
 A #ColorThemeWidget handles displaying and editing a single color theme, but
 this widget, #ColorThemeWindow, handles displaying available color themes
 (either default in the app, or that the user has saved to a database), allowing
 the user to select the different themes, or if they edit a theme save to the
 database.  It also handles the logic for adding/removing themes from database
 as well as applying the actual theme to the app.
 */
class ColorThemeWindow : public AuxWindow
{
  friend class AuxWindow;

public:
  virtual ~ColorThemeWindow();
  
  /** Called when the user selects a new theme.  If the theme shown until then has unsaved edits, it stays
   selected until the user has answered whether to save them.
   */
  void themeSelected(Wt::WMenuItem *item);
  
  /** Saves the passed in color theme to the database, returning a pointer
      loaded from the DB, or nullptr if error
   */
  std::unique_ptr<ColorTheme> saveThemeToDb( const ColorTheme *theme );
  
  /** Returns title/name for current theme. */
  std::string currentThemeTitle();
  
  /** Returns JSON for current theme. */
  std::string currentThemeJson();
  
  /** Opens a modal dialog previewing `theme` and asking the user if they want to import it; if they
   do, it is saved to the database and selected in this window.  Used when a color theme JSON file
   is drag-n-dropped (or otherwise opened) onto the app.
   */
  void confirmThemeImport( std::shared_ptr<ColorTheme> theme );
  
  /** If closing this window left a "Save changes?" prompt pending, removes it, so the window can be
   shown again (the edits are kept, so the next close will ask again).  Without this, answering the
   stale prompt would delete the window out from under the user.
   */
  void dismissSaveChangesPrompt();

#if( USE_USER_LIBRARY )
  /** A colour theme from a file the user library knows (a package's, or one in the user data folder's
   `color_themes/`), given relative to the user data folder - as the "ColorThemeFile" preference
   holds it.  Null if the file is gone, disabled, or unreadable.  Such themes are used as they are
   (not copied into the database), so a package update changes them; "make a copy" gives an
   editable one.
   */
  static std::shared_ptr<ColorTheme> themeFromFile( const std::string &userRelativePath );
#endif
  
protected:
  // Constructor is protected; use AuxWindow::make<ColorThemeWindow>() to create.
  /** ColorThemeWindow constructor
   \param interspec Pointer to the owning InterSpec instance for this widget.
          Must be valid.
   */
  ColorThemeWindow( InterSpec *interspec );

  /** Called when the user edits the current theme. */
  void themEditedCallback();
  
  /** Retrieves the users previously saved themes from the database. */
  std::vector<std::unique_ptr<ColorTheme>> userDbThemes();
  
  /** Called when the dialog is closed, and checks to see if the user
   should be prompted to save anything.
   */
  void checkForSavesAndCleanUp();
  
  /** Asks whether to save the edits to the theme being shown (unless the user is already being asked), and
   then selects the theme of `next`, or if that is null, deletes this window.
   */
  void askToSaveEdits( Wt::WMenuItem *next );
  
  /** Saves the edits and deletes this window; if they can not be saved, shows this window again instead. */
  void saveAndDelete();
  
  void saveCallback();
  void applyCallback();
  
  void cloneThemeCallback();
  void removeThemeCallback();
  void uploadThemeCallback();

  /** Adds a theme the user can edit (one in the database): before the themes from packages and
   files, if any are listed, so the user's own stay together.
   */
  Wt::WMenuItem *addEditableItem( std::unique_ptr<Wt::WMenuItem> item );

  /** Hides #m_fileThemesSeparator when no database themes are above it (it would follow the
   built-in themes' separator directly).
   */
  void updateFileThemesSeparator();
  
  /** Adds the import preview, and a "Yes" button that saves the theme to the database and selects
   it, to `window`; renames `theme` first if its name is already in use.
   */
  void populateImportConfirm( AuxWindow *window, std::shared_ptr<ColorTheme> theme );
  
  /** Returns `name` if no listed theme has it, otherwise "{name} (imported)", "{name} (imported 2)", ... */
  Wt::WString uniqueThemeName( const Wt::WString &name ) const;
  
  /** To work around Wt (at least <=3.3.4) bug where user had to click on the
   text of the menu item; this fixes to anywhere on the menu item.
   */
  void selectItem( Wt::WMenuItem *item );
  
  void showOrHideApplyButton();
  
private:
  InterSpec        *m_interspec;
  Wt::WMenu        *m_menu;
  ColorThemeWidget *m_edit;
  
  /** The item of `m_menu` whose theme `m_edit` shows. */
  Wt::WMenuItem    *m_shownItem;
  
  Wt::WContainerWidget *m_removeIcn;
  Wt::WContainerWidget *m_addIcn;
  
  /** Shown above the editor for themes that cant be edited (built-in, or from a package or file),
   pointing users to cloning; `m_readOnlyText` says which of those it is. */
  Wt::WContainerWidget *m_readOnlyNote;
  Wt::WText *m_readOnlyText;

  /** The separator above the themes from packages and files; nullptr if there are none. */
  Wt::WMenuItem *m_fileThemesSeparator;
  
  /** The upload, import-confirm, and delete-confirm dialogs this window opened; they are owned by
   wApp, so we delete any still open when this window goes away, or their buttons would act on a
   deleted window.
   */
  std::vector<Wt::Core::observing_ptr<AuxWindow>> m_childDialogs;
  
  /** The "Save changes?" prompt shown when closing, or selecting another theme, with unsaved edits, while it
   is pending. */
  Wt::Core::observing_ptr<SimpleDialog> m_savePrompt;
  
  Wt::WPushButton  *m_close;
  Wt::WPushButton  *m_save;
  Wt::WPushButton  *m_apply;
};//class ColorThemeWindow


#endif
