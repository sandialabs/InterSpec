#ifndef ColorSelect_h
#define ColorSelect_h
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

#include <Wt/WColor.h>
#include <Wt/WFormWidget.h>

/** Simple class to allow the user to select a color.

    Uses the Coloris (https://github.com/mdbassit/Coloris) JavaScript color
    picker, which is lazy-loaded on first user click.
    Currently alpha is not supported, but Coloris does support it for future use.

    Note: Wt's event handling causes a couple non-fatal "Illegal invocation"
    console errors during the initial Coloris lazy-load.  See the comment in
    ColorSelect::loadColoris() for details and the proper fix (prepending a
    try/catch wrapper to coloris.min.js).
 */
class ColorSelect : public Wt::WFormWidget
{
public:
  enum ColorSelectOptions
  {
    /** If selected, a native HTML5 color chooser will be used, if the client
     supports it; if not the Coloris JS color picker will be used.
     */
    PrefferNative = 0x01,

    /** Allows user to select no color at all.  This option is not supported by
     native color choosers, so will be ignored in those cases.
     */
    AllowNoColor = 0x02,
  };

  /** Constructor: If a native color picker is used, or AllowNoColor is not
   specified, color defaults to #000000 (black).  If non-native and AllowNoColor
   is specified, defaults to no color.
   */
  ColorSelect( Wt::WFlags<ColorSelectOptions> options );

  virtual ~ColorSelect();

  /** */
  Wt::WColor color() const;

  /** */
  void setColor( const Wt::WColor &c );

  /** */
  virtual void setDisabled( bool disabled );

  /** Signal emmitted whenever the user selects a new color.  The argument has
      its red, green and blue filled in, and its text is like '#ff9900', or
      'rgb(255, 153, 0)'; or it is the default color, if the user cleared it.
   */
  Wt::Signal<Wt::WColor> &cssColorChanged();

  /** The current color. Ex. '#000000' */
  virtual WT_USTRING valueText() const;

  /** Sets the color of the select.  Value must be in seven-character
      hexadecimal notation, meaning the "#" character followed by two digits
      each representing red, green, and blue, like this: "#rrggbb", or else
      exception is thrown.
  */
  virtual void setValueText( const WT_USTRING &value );

  /** Returns Wt::DomElement_INPUT so this element will be something like:
      <input type="color" value="#000000"></input> (for native HTML5 picker)
   */
  virtual Wt::DomElementType domElementType() const;

  /** Returns whether a native HTML5 color picker will be used, or Coloris
    (a js library) color picker will be used.
    This is useful to know when you are inserting the color picker inside of a
    WLayout, because when it is *not* a native color picker, you need to wrap
    this widget in a WContainerWidget so it will be positioned correctly.

   ToDo: possibly take care of this wrapping using domElementType() and such
   */
  static bool willUseNativeColorPicker();

protected:
  /** Function that gets called by the JSignal to update the 'value' attribute
      in c++ land.
   */
  void colorSetCallback( const std::string &val );

  /** Called on first click to lazy-load Coloris JS/CSS and initialize the
      color picker for all ColorSelect widgets on the page.
   */
  void loadColoris();

  /** Initializes this specific widget with Coloris when Coloris is already loaded.
      Called from the constructor when a previous ColorSelect has already loaded Coloris.
   */
  void initColorisForWidget();

protected:
  bool m_hasBeenSet;
  const bool m_usingNative;
  const bool m_allowNoColor;
  Wt::JSignal<std::string> m_userSelectedColor;
  Wt::JSignal<> m_requestColorisLoad;
  Wt::Signal<Wt::WColor> m_cssColorChanged;
};//class ColorSelect

#endif //ColorSelect_h
