#ifndef WidgetUtils_h
#define WidgetUtils_h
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
#include <memory>

namespace Wt
{
  class WDate;
  class WDialog;
  class WString;
  class WWidget;
  class WDateEdit;
  class WLineEdit;
  class WFormWidget;
  class WPushButton;
  class WContainerWidget;
}//namespace Wt


/** Helpers for destroying widgets under Wt 4 ownership rules.

 In Wt 4 a widget's parent owns it through a `std::unique_ptr` (either in
 `WObject::children_`, or in a `WWidgetItem` when a layout manages it), so the Wt 3
 idiom of `delete widget;` is a double-free: `~WWebWidget` calls `removeFromParent()`,
 which hands the still-owning `unique_ptr` back, and that temporary destroys the object
 a second time.  Use these helpers (or the parent's own `removeWidget()`) instead.
 */
namespace WidgetUtils
{
  /** Detach `child` from its parent and destroy it immediately.

   The Wt 4 replacement for a plain `delete child;`.  Safe to call with a null `child`.  Do NOT use
   this while the widget being removed is emitting a signal that the current call stack is inside of
   - use #removeWidgetLater.

   IMPORTANT - these rely on `WWidget::removeFromParent()`, which returns null (i.e. destroys
   NOTHING, silently) for three parent shapes.  Asserts catch them in a developer build:
     - the widget has no *widget* parent, e.g. it is owned only through `WObject::addChild`.  The
       tool-tab widgets are in that state whenever the tab strip is hidden: they are detached from
       the strip and parked on the `InterSpec` instance until something docks them again.  Use
       `owner->removeChild(w)` instead.
     - the widget is a *global* widget - anything deriving from `WPopupWidget` (`WDialog`,
       `AuxWindow`, `SimpleDialog`, `WSuggestionPopup`) or a `WPopupMenu`.  `addGlobalWidget()`
       leaves it parented to `domRoot_` but hands ownership back, so this would unparent it
       without destroying it.  Use `AuxWindow::deleteAuxWindow()` / the owning `removeChild()`.
     - the widget was added with `addWidget`/`addNew` to a container that has a *layout*; the
       layout does not manage it, so `WContainerWidget::removeWidget` finds nothing to return.
   */
  void removeWidgetNow( Wt::WWidget *child );

  /** Detach `child` from its parent now, but destroy it on the NEXT event-loop iteration.

   Required when a widget is removed in response to its OWN signal (e.g. a rows "remove"
   button): destroying it synchronously would free the emitting signal while Wt is still
   emitting it, which is a use-after-free.  Detaching immediately keeps the model/UI in
   sync; the application keeps the widget (see `InterSpecApp::widgetsToDestroy`) until a posted task
   destroys it, once the emit has unwound, or until the session ends.
   */
  void removeWidgetLater( Wt::WWidget *child );

  /** Same as #removeWidgetLater, for when the parent is conveniently in scope. */
  void removeWidgetLater( Wt::WContainerWidget *parent, Wt::WWidget *child );

  /** Take ownership of an ALREADY-DETACHED widget and destroy it on the next event-loop iteration.

   For the APIs that hand you a `unique_ptr` directly - `WMenu::removeItem()`,
   `WTabWidget::removeTab()`, `WContainerWidget::removeWidget()` - when the removal happens inside
   the removed widget's own signal emission.  Do NOT simply capture the `unique_ptr`/`shared_ptr`
   into a `WServer::post` lambda and let the lambda's destructor free it: asio destroys the task
   handler on an io-service thread, so `~WWidget` would run there.
   */
  void destroyLater( std::unique_ptr<Wt::WWidget> widget );


  /** A handle to a widget that is safe to capture into a callback which crosses a thread boundary.

   `Wt::Core::observing_ptr` (and `observable::bindSafe`) must NOT be used for this:
   `Wt::Core::observable::observers_` is a bare `std::vector` with no mutex or atomic anywhere in
   `Wt/Core/observable.cpp`, and every copy/move/destroy of an `observing_ptr` mutates it.  Since
   `Wt::WServer::post()` takes its task by const-ref and **copy-constructs** the `std::function`
   (see `WebController.h`'s `ApplicationEvent`), a completion that captures an `observing_ptr` gets
   that observer list mutated from the worker thread - racing the session thread's `~observable`.

   This handle instead stores only the widget's DOM id - an inert `std::string` - and looks the
   widget back up when it is used.

   **Do not use this for a widget that can be detached from the widget tree**, i.e. one that ends up
   owned only through `WObject::addChild` with no *widget* parent.  The tool-tab widgets
   (`m_nuclideSearch`, `m_energyCalTool`, `m_referencePhotopeakLines`, ...) are in that state
   whenever the tool tabs are hidden - they are parked on the `InterSpec` instance until re-docked.
   #resolve is `WApplication::findById`, which only walks `domRoot_`/`domRoot2_`, so for a parked
   widget it silently returns null and your callback quietly stops running.

   For those, and for plain `WObject`s that are not widgets at all, reach the target through its
   owner instead (e.g. `InterSpec::instance()->nuclideSearch()`) - and additionally pin the specific
   *instance* with something unique to it, such as a member `shared_ptr`'s identity or a
   `shared_ptr<atomic<bool>>` "deleted" flag (see `SpecFileQueryWidget`).  That second step matters
   because "Clear Session..." destroys the `InterSpec` and builds a new one inside the *same* Wt
   session, so a bare accessor lookup would hand you the replacement object rather than nothing.
   */
  class WidgetHandle
  {
  public:
    /** Construct from a widget (may be null).  Must be called on the session thread. */
    explicit WidgetHandle( Wt::WWidget *widget );

    /** Resolve back to the widget, or null if it no longer exists.

     **Must be called on the session thread** (i.e. from inside a `WServer::post(sessionId, …)`
     continuation, which holds the `WApplication::UpdateLock`).
     */
    Wt::WWidget *resolve() const;

    /** #resolve, dynamic_cast to `T`; null if the widget is gone or is not a `T`. */
    template<class T>
    T *resolve_as() const { return dynamic_cast<T *>( resolve() ); }

  private:
    std::string m_id;
  };//class WidgetHandle


  /** Record `dialog` with the current `InterSpec` so it cannot outlive the session's viewer.

   Called by `AuxWindow::make()` and `SimpleDialog::make()`; you should not need to call it yourself.

   Both factories give ownership to `wApp`, and `WPopupWidget` parents the dialog under `domRoot_` -
   neither of which `InterSpecApp::setupWidgets()` touches when it does `root()->clear()` for
   "Clear Session...".  Windows held in an `InterSpec` member are torn down explicitly by
   `~InterSpec`, but the many dialogs created *locally* (no member holds them) have no such owner,
   and their button handlers routinely capture an `InterSpec *` - clicking one after Clear Session
   is a use-after-free.  This registration lets `~InterSpec` sweep up whatever is left.

   No-op when there is no current `InterSpec` (e.g. early startup, unit tests) or `dialog` is null.
   Must be called on the session thread.
   */
  void trackSessionDialog( Wt::WDialog *dialog );


  /** What a dialog button *means*.

   The role fixes both the buttons emphasis and where it sits in the footer.  Position is applied as
   a CSS `order` (see the `.DialogFooter` rules in InterSpec.css), so it does not depend on the order
   buttons were added in - which is what it used to depend on, and why the app had no consistent
   affirm/dismiss ordering.  Platforms that want the affirming action first (Windows) only need the
   one `.IsWindows` override, rather than every call site re-ordering itself.
   */
  enum class ButtonRole
  {
    /** The action the dialog is asking for: "Okay", "Yes", "Save", "Accept".  Also the right answer
     for a single-button dialog that just needs acknowledging. */
    Affirm,

    /** Backing out without doing the thing: "Cancel", "No", "Close", "Back". */
    Dismiss,

    /** A third choice that is neither of the above, e.g. "Further Options" or "Use Anyway".  Held
     between the two ends, so it stays put when the ends swap by platform. */
    Neutral,

    /** An affirming action that destroys data: "Remove", "Delete", "Discard".  Sits where #Affirm
     sits, but is coloured with the error token instead of the accent one. */
    Destructive
  };//enum class ButtonRole


  /** Add the style class that gives `button` its role emphasis and footer position.

   Additive - call sites routinely set other classes (`LightButton`, `LinkBtn`, ...) as well.
   Safe to call with a null `button`.
   */
  void applyButtonRole( Wt::WPushButton *button, ButtonRole role );


  /** Marks (or clears the mark on) an input whose text is well-formed, but whose value cannot be
   used - a negative distance, a required field left blank, an assay date after the measurement.

   Uses the "InputValueError" style class, which InterSpec.css styles the same as Wt's own
   "Wt-invalid".  It is a separate class so that Wt's client-side validation (which only knows the
   regex, and re-evaluates on every keystroke) does not clear a mark the server set.  Also sets
   `aria-invalid`.  Safe to call with a null `w`.
   */
  void setInputValueError( Wt::WFormWidget *w, const bool error );

  /** Brings an input into view and gives it focus: expands every collapsed WPanel it is inside
   (Wt ignores events for hidden widgets, so this has to come first), then scrolls it to the
   middle of its scroll area and focuses it.  Safe to call with a null `w`.
   */
  void revealAndFocus( Wt::WFormWidget *w );

  /** The text of a distance the user entered, with " cm" added if it is a number without a unit; any other text is given back as it is. */
  std::string distanceWithUnit( const std::string &text );

  /** Makes an input of a distance add " cm" to a number the user enters without a unit, which
   PhysicalUnits::sm_distanceUnitOptionalRegex allows, but PhysicalUnits::stringToDistance does not.
   Call before connecting what reads the input to its signals.
   */
  void addMissingDistanceUnit( Wt::WLineEdit *edit );

  /** Lets the user separate thousands by commas in the numbers of an input, as in "1,500 cm", unless the comma may be a decimal one
   where they are (see #PhysicalUnitsLocalized::typedCommaMayBeThousands); then such a number is still refused.

   The field shows what was typed, but the browser checks it, and sends it, without these commas.  So WLineEdit::text(), and what
   is saved from it, does not have them.  Call after setting the validator, if there is one.
   */
  void acceptThousandsCommas( Wt::WLineEdit *edit );

  /** Makes the inputs there are already follow the rule for commas of the current language; call after the language is changed.

   A number that was read without its commas is shown without them from then on: "1,500 cm" may mean 1.5 cm in the new language.
   */
  void updateThousandsCommas();

  /** For a container whose WGridLayout has a resizable row, when built against Wt < 4.13.3: Wt's
   layout reserves 10px for each row-resize handle but positions with 5px, leaking 5px out of the
   bottom of the layout (fixed by Wt #14527).  This sets the `wtGetPS` JS member that lets the
   stretching row absorb it.  Does nothing for newer Wt.
   */
  void compensateRowHandleLeak( Wt::WContainerWidget *layoutOwner );


  /** How #parseLenientDate classified some text. */
  enum class DateParse
  {
    Valid,      ///< A real date, in an unambiguous form.
    Empty,      ///< Only whitespace.
    Ambiguous,  ///< Day and month could be either way around (e.g. "1/5/2019"), or a 2-digit year.
    Invalid     ///< Not a date (or not a real one, e.g. 2019-02-30).
  };//enum class DateParse

  /** Parses a date the way a person is likely to type it, rather than only in `format`.

   Accepted, in order: an exact match of `format` (a WDate format, e.g. "yyyy-MM-dd" or
   "MM/dd/yyyy"); numbers in the order `format` gives, with 1 or 2 digit day and month
   ("2019-1-5"); year-first numbers with any of '-', '/', '.' or ' ' between them ("2019/1/5");
   "yyyyMMdd"; and a month name with a 4-digit year and a day, in any order ("5 Jan 2019",
   "January 5, 2019", "2019-Jan-05").  A trailing time ("2019-01-05T13:00") is ignored.
   Numeric forms with a 2-digit year, or whose day and month order disagrees with `format` and is
   not year-first, are `Ambiguous` - never guessed.

   `result` is only set when `Valid` is returned.
   */
  DateParse parseLenientDate( const std::string &text, const std::string &format, Wt::WDate &result );

  /** Sets a WDateEdit to `format` (kept through WDateEdit::refresh()), with the format, lower-cased,
   as the placeholder, and with the range limited to years 1900 to 2200.
   */
  void setupDateEdit( Wt::WDateEdit *edit, const Wt::WString &format );

  /** Re-writes the text of a WDateEdit into its own format, if #parseLenientDate can read it -
   call when the user has finished editing (the `changed()` signal).  Returns the classification.
   */
  DateParse normalizeDateEdit( Wt::WDateEdit *edit );
}//namespace WidgetUtils

#endif //WidgetUtils_h
