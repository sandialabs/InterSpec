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

#include <Wt/WText.h>
#include <Wt/WPoint.h>
#include <Wt/WLabel.h>
#include <Wt/WString.h>
#include <Wt/WAnchor.h>
#include <Wt/WCheckBox.h>
#include <Wt/WJavaScript.h>
#include <Wt/WPushButton.h>
#include <Wt/WEnvironment.h>
#include <Wt/WApplication.h>
#include <Wt/WContainerWidget.h>

#include "InterSpec/PopupDiv.h"
#include "InterSpec/InterSpec.h"
#include "SpecUtils/StringAlgo.h"
#include "SpecUtils/Filesystem.h"
#include "InterSpec/InterSpecApp.h"

#if(USE_OSX_NATIVE_MENU)
#include "target/macos/NativeMenu.h"
#endif

#if( USING_ELECTRON_NATIVE_MENU )
#include "target/electron/NativeMenu.h"
#endif

using namespace Wt;
using namespace std;

#include <Wt/WPopupWidget.h>

#define INLINE_JAVASCRIPT(...) #__VA_ARGS__



WT_DECLARE_WT_MEMBER
(BringAboveDialogs, Wt::JavaScriptFunction, "BringAboveDialogs",
 function( id )
 {
   var target = document.getElementById(id);
   if( !target )
     return;

   /* Wt 4 positions popups with CSS `position-anchor`, which the browser only honours if the anchor
      is laid out before the popup.  A menu created before the dialog holding its button (e.g., a
      tool built, then put in its AuxWindow) sits earlier in the DOM root, so its anchor is ignored
      and it lands off-screen; moving the popup to the end of the DOM root fixes that. */
   const parent = target.parentNode;
   if( parent && parent.classList && parent.classList.contains('Wt-domRoot')
       && (parent.lastElementChild !== target) )
     parent.appendChild( target );

   /* bring above all dialogs and popup menus
     getComputedStyle(el).zIndex returns either a number as a string, or the string "auto"
    */

   let z = 0;
   document.querySelectorAll('.Wt-dialog, .Wt-popup').forEach( function(v){
       const popz = Number( parseInt(getComputedStyle(v).zIndex) || 0 );
       if( (v.id !== id) && !isNaN(popz) )
         z = Math.max( z, popz );
   });

   if( z === 0 )
     return;

   const dialz = Number( parseInt(getComputedStyle(target).zIndex) || 0 );
   if( isNaN(dialz) || (z >= dialz) ){
     target.style.zIndex = z+1;
   }
});


WT_DECLARE_WT_MEMBER
(ShowPhone, Wt::JavaScriptFunction, "ShowPhone",
 function( id )
 {
   var w = Wt.WT.getElement(id);
   if(!w) return;

   //The menu may have been hidden client-side only (see SetupHideOverlay), in
   //  which case the server doesnt know to re-render it - so force it showing.
   w.style.display = 'block';

   var t0 = (new Date()).valueOf();
   var width = w.offsetWidth;
   w.style['top'] = '0px';
   (function slidein(){
     var t = (new Date()).valueOf();
     var pos = Math.min(0,(((t-t0)/250) - 1)*width);
     w.style['left'] = pos + 'px';
     if(pos<0)
       setTimeout(slidein,1);
  })();


   var z = 0;
   var wEl = document.getElementById(id);
   document.querySelectorAll('.Wt-dialog').forEach(function(v){z=Math.max(z,parseInt(getComputedStyle(v).zIndex)||0);});
   document.querySelectorAll('.MobileMenuButton').forEach(function(v){z=Math.max(z,parseInt(getComputedStyle(v).zIndex)||0);});
   var elZ = wEl ? (parseInt(getComputedStyle(wEl).zIndex)||0) : 0;
   if( z > elZ )
   {
     //if menu is below dialogs and the hamburger button, raise it above them
     if(wEl) wEl.style.zIndex = z+2;
     elZ = z+2;
   }

   //Keep the dimming overlay just below the lowest visible phone menu, so the
   //  root menu stays usable after navigating into, and back out of, a
   //  sub-menu (which has a higher z-index than the root menu).
   var minZ = elZ;
   document.querySelectorAll('.PopupDivMenuPhone').forEach(function(v){
     if( getComputedStyle(v).display !== 'none' )
     {
       var vz = parseInt(getComputedStyle(v).zIndex) || 0;
       if( (vz > 0) && (vz < minZ) )
         minZ = vz;
     }
   });
   var overlay = document.querySelector('.mobilePopupMenuOverlay');
   if( overlay && (minZ > 0) )
     overlay.style.zIndex = minZ - 1;

   //Immediately make sure none of items for this menu have the active class
   w.querySelectorAll(':scope > .active').forEach(function(ch){ ch.classList.remove("active"); });

   //make sure none of the items for any menu have the active class, but only
   //  after all the animations have occurred
   setTimeout( function(){
     document.querySelectorAll('.PopupDivMenuPhone').forEach( function(el){
       el.querySelectorAll(':scope > .active').forEach(function(ch){ ch.classList.remove("active"); });
     } );
   }, 500 );
 });

WT_DECLARE_WT_MEMBER(SetupHideOverlay, Wt::JavaScriptFunction, "SetupHideOverlay", function()
{
  function hideverything(e)
  {
    var menus = document.querySelectorAll('.PopupDivMenuPhone');
    var targetInMenu = false;
    menus.forEach(function(m){
      if( m === e.target || m.contains(e.target) )
        targetInMenu = true;
    });
    if( !targetInMenu )
    {
      //slide menus out to the left and then hide
      menus.forEach( function( el ){
        el.querySelectorAll(':scope > .active').forEach(function(ch){ ch.classList.remove("active"); });
        if( el.offsetParent === null ) return;

        //Scroll back to the top of the menu
        el.scrollTop = 0;

        var a = -el.offsetWidth - 10;
        el.style.transition = 'left 255ms linear';
        el.style.left = a + 'px';
        var onEnd = function(){
          el.style.display = 'none';
          el.style.removeProperty('transition');
          el.removeEventListener('transitionend', onEnd);
        };
        el.addEventListener('transitionend', onEnd);
      });

      var overlay = document.querySelector('.mobilePopupMenuOverlay');
      if( overlay ) overlay.style.display = 'none';
      // Abort the touchstart listener
      if( window._IS && window._IS._mobileOverlayCtrl ){
        window._IS._mobileOverlayCtrl.abort();
        window._IS._mobileOverlayCtrl = null;
      }
    } //if( !targetInMenu )
  }//function hideverything(e)

  // Abort any previous listeners, then set up new ones via AbortController.
  //  Bind both touch and mouse, so clicking the overlay also dismisses the
  //  menus when a mouse is in use (e.g., desktop browser emulating a phone).
  if( !window._IS ) window._IS = {};
  if( window._IS._mobileOverlayCtrl ) window._IS._mobileOverlayCtrl.abort();
  window._IS._mobileOverlayCtrl = new AbortController();
  document.addEventListener("touchstart", hideverything, {signal: window._IS._mobileOverlayCtrl.signal});
  document.addEventListener("click", hideverything, {signal: window._IS._mobileOverlayCtrl.signal});
});

//XXX - this is a hack!  The Wt JavaScript function fitToWindow(...) doesnt
//  make it so the sub menu will always start with the top located at >=0px,
//  so we'll fix this when this happens.  Note we have to do the actual
//  repositioning in a timeout since fitToWindow(...) et al will do their
//  work after the mouseWentOver() signal is emitted.  Note I tried
//  placing this javascript into the overiden PopupDivMenu::setHidden(...)
//  function, but it didnt work (presumably for same reason we need a timeout
//  function here).
WT_DECLARE_WT_MEMBER
(AdjustTopPos, Wt::JavaScriptFunction, "AdjustTopPos",
 function( id )
 {
   var w = Wt.WT.getElement(id);
   if(!w)
     return;
  
   var fcn = function()
   {
     if( Wt.WT.widgetPageCoordinates(w).y < 0 )
     {
       w.style['bottom'] = 'auto';
       w.style['top'] = '2px';
     }
     
     if( Wt.WT.widgetPageCoordinates(w).x < 0 )
     {
       w.style['right'] = 'auto';
       w.style['left'] = '2px';
     }
   };
   setTimeout( fcn, 50 );
 });

WT_DECLARE_WT_MEMBER
 (ParentMouseWentOver, Wt::JavaScriptFunction, "ParentMouseWentOver",
  function( elId, btnId, wtapp )
{
  const el = document.getElementById(elId);
  const btn = document.getElementById(btnId);
  
  if( !el || !btn || !wtapp )
    return; //shouldnt ever happen
  
  let obj = el.wtObj;
  if( !obj ) console.log('parentMouseWentOver: !obj' );

  if( document.querySelectorAll('.PopupMenuParentButton.active').length === 0 ){
    if(obj) obj.setHidden(1); //do cleanup from the c++ popup( WPoint(....) ); call
    return; // No menus are showing, so dont do anything
  }

  // Check if we are going from the menu, back to parent button (I think this is the only case
  // where the button has active class, and yet mouse is entering the parent button
  const showing = btn.classList.contains('active');

  if( showing ){
    // Fixup 'popup( WPoint(-10000,-10000) );' call from C++  ...
    if (obj) obj.setHidden(0); //jic
    wtapp.positionAtWidget(el.id,btn.id,wtapp.Vertical);
    Wt.WT.BringAboveDialogs(el.id);
    return; //Nothing more to do
  }

  //remove "active" class from all other buttons with style class "PopupMenuParentButton"
  //  The C++ aboutToHide() callback would do this anyway, but lets be a little more snappy
  document.querySelectorAll('.PopupMenuParentButton.active').forEach(function(b){
    b.classList.remove('active');
  });

  document.querySelectorAll('.PopupDivMenu.AppMenu.current').forEach(function(m){
    m.classList.remove('current');
    let thisobj = m.wtObj;
    if(!thisobj)
      console.log( 'ParentMouseWentOver: !thisobj' );

    if(thisobj)
      thisobj.setHidden(1);
    
    // Hide the menu, and emit the 'cancel' signal so the C++ will
    m.style.display = 'none';
    Wt.emit(m.id, 'cancel');
  });
  
  el.classList.add('current');
  btn.classList.add('active');
  if(obj) obj.setHidden(0);
  wtapp.positionAtWidget(el.id,btn.id,wtapp.Vertical);
  Wt.WT.BringAboveDialogs(el.id);
});


WT_DECLARE_WT_MEMBER
(ParentClickedCleanupFromCpp, Wt::JavaScriptFunction, "ParentClickedCleanupFromCpp",
  function(elId, btnId, wtapp)
{
  const el = document.getElementById(elId);
  let obj = el.wtObj;
  if (!obj) console.error("ParentClickedCleanupFromCpp: !obj");

  const showing = el.classList.contains("current");
  if (showing && obj) {
    obj.setHidden(0);
    wtapp.positionAtWidget(el.id, btnId, wtapp.Vertical);
    Wt.WT.BringAboveDialogs(el.id);
    //console.log("Was SHowing");
  }
  else
  {
    //console.log("Not Showing");
    if (obj) obj.setHidden(1);
  }
});


WT_DECLARE_WT_MEMBER
 (ParentClicked, Wt::JavaScriptFunction, "ParentClicked",
  function( elId, btnId, wtapp )
{
  const el = document.getElementById(elId);
  const btn = document.getElementById(btnId);
  
  if( !el || !btn || !wtapp )
    return; //shouldnt ever happen
  
  let obj = el.wtObj;
  if( !obj ) console.error('ParentClicked: !obj');

  if( !window._IS ) window._IS = {};

  const showing = btn.classList.contains('active');  //el.style.display !== 'block'
  if( !showing ){
    //remove "active" class from all other buttons with style class "PopupMenuParentButton"
    document.querySelectorAll('.PopupMenuParentButton.active').forEach(function(b){
      b.classList.remove('active');
    });

    document.querySelectorAll('.PopupDivMenu.AppMenu.current').forEach(function(m){
      m.classList.remove('current');
    });

    el.classList.add('current');
    btn.classList.add('active');

    // This next call (defined in WPopupMenu.js) binds signals to hide the menu on document mouse
    //  click or escape presses, as well as sets the menus display to 'block'
    if(obj) obj.setHidden(0);

    wtapp.positionAtWidget(el.id,btn.id,wtapp.Vertical);

    Wt.WT.BringAboveDialogs(el.id);

    // Wt's WPopupMenu doHide() (triggered by escape or clicking outside) hides the menu
    //  and emits 'cancel' to the C++ server directly - but doesnt clear our .active/.current
    //  classes.  We bind our own one-shot cleanup handlers to clear those immediately in JS,
    //  rather than waiting for the C++ aboutToHide() server round-trip.
    function menuDismissCleanup(){
      if( window._IS._menuCleanupCtrl ){
        window._IS._menuCleanupCtrl.abort();
        window._IS._menuCleanupCtrl = null;
      }
      // Only clean up if Wt's doHide already hid the menu
      if( el.style.display !== 'block' ){
        el.classList.remove('current');
        document.querySelectorAll('.PopupMenuParentButton.active').forEach(function(b){ b.classList.remove('active'); });
        Wt.WT._kbSubMenu = null;
      }
    }
    setTimeout(function(){
      if( window._IS._menuCleanupCtrl ) window._IS._menuCleanupCtrl.abort();
      window._IS._menuCleanupCtrl = new AbortController();
      var sig = window._IS._menuCleanupCtrl.signal;
      document.addEventListener('click', function(){
        setTimeout(menuDismissCleanup, 1);
      }, {signal: sig});
      document.addEventListener('keydown', function(evt){
        if( evt.keyCode === 27 )
          setTimeout(menuDismissCleanup, 1);
      }, {signal: sig});
    }, 0);
  }else{
    el.classList.remove('current');
    btn.classList.remove('active');
    Wt.WT._kbSubMenu = null;

    // This next call unbinds the document mouse click and escape press, and sets menu display to ''
    if(obj) obj.setHidden(1);
    if( window._IS._menuCleanupCtrl ){
      window._IS._menuCleanupCtrl.abort();
      window._IS._menuCleanupCtrl = null;
    }
  }
});


// Returns the navigable <li> children of a menu (skipping separators, hidden, disabled)
WT_DECLARE_WT_MEMBER
(MenuNavGetItems, Wt::JavaScriptFunction, "MenuNavGetItems",
  function( menuEl )
{
  var items = [];
  var children = menuEl.children;
  for( var i = 0; i < children.length; i++ )
  {
    var li = children[i];
    if( li.tagName !== 'LI' )
      continue;
    if( li.classList.contains('Wt-separator') )
      continue;
    if( li.offsetParent === null || li.style.display === 'none' )
      continue;
    if( li.classList.contains('Wt-disabled') )
      continue;
    items.push(li);
  }
  return items;
});


// Handles arrow key and Enter navigation for app-level menus, entirely in JS.
// Uses Wt's own .active class on <li> elements for consistent highlight styling.
// Tracks the active keyboard-navigated submenu via a module-level variable to
// avoid unreliable DOM selector lookups.
// keyCode: 37=Left, 38=Up, 39=Right, 40=Down, 13=Enter, 32=Space
WT_DECLARE_WT_MEMBER
(MenuArrowNav, Wt::JavaScriptFunction, "MenuArrowNav",
  function( keyCode, wtapp )
{
  var LEFT = 37, UP = 38, RIGHT = 39, DOWN = 40, ENTER = 13, SPACE = 32;

  var activeBtn = document.querySelector('.PopupMenuParentButton.active');
  if( !activeBtn )
  {
    Wt.WT._kbSubMenu = null;
    return;
  }

  var currentMenu = document.querySelector('.PopupDivMenu.AppMenu.current');
  if( !currentMenu )
  {
    Wt.WT._kbSubMenu = null;
    return;
  }

  // Get the Wt popup menu JS object for a menu element
  const getObj = function( menuEl ){
    return menuEl.wtObj || null;
  };

  // Get the submenu <ul> for a menu item <li>, using Wt's cached subMenu property,
  // or by searching children for a UL element (may not be lastChild in all cases).
  // Also checks if the submenu was already moved out of the <li> by Wt's showSubmenu
  // (which reparents it to el.parentNode) by looking at the parentItem back-reference.
  const getSubmenu = function( li ){
    if( li.subMenu )
      return li.subMenu;

    // Check children for a UL element
    var children = li.childNodes;
    for( var i = children.length - 1; i >= 0; i-- )
    {
      if( children[i].tagName === 'UL' )
      {
        li.subMenu = children[i];
        children[i].parentItem = li;
        return children[i];
      }
    }

    return null;
  };

  // The active keyboard-navigated submenu, tracked as a variable
  var kbSub = Wt.WT._kbSubMenu || null;

  // Helper: close the keyboard-tracked submenu
  const closeKbSub = function(){
    if( kbSub )
    {
      kbSub.querySelectorAll(':scope > li.active').forEach(function(li){ li.classList.remove('active'); });
      kbSub.style.display = 'none';
      Wt.WT._kbSubMenu = null;
      kbSub = null;
    }
  };

  // Helper: open a submenu for the given <li>, track it, highlight first item
  const openKbSub = function( li ){
    var sm = getSubmenu(li);
    if( !sm )
      return false;

    // Close any previously open keyboard submenu
    closeKbSub();

    sm.style.display = 'block';
    if( sm.parentNode === li )
    {
      li.removeChild(sm);
      currentMenu.parentNode.appendChild(sm);
    }
    sm.parentItem = li;
    // wtapp is Wt.WT which has px(), positionAtWidget(), Horizontal, etc.
    var margin = wtapp.px(sm, 'paddingTop') + wtapp.px(sm, 'borderTopWidth');
    wtapp.positionAtWidget(sm.id, li.id, wtapp.Horizontal, -margin);
    Wt.WT.BringAboveDialogs(sm.id);
    Wt.WT.AdjustTopPos(sm.id);

    sm.querySelectorAll(':scope > li.active').forEach(function(li){ li.classList.remove('active'); });
    var subItems = Wt.WT.MenuNavGetItems(sm);
    if( subItems.length > 0 )
      subItems[0].classList.add('active');

    Wt.WT._kbSubMenu = sm;
    kbSub = sm;
    return true;
  };

  // Helper: close a menu and its button, notifying C++ via cancel signal
  const closeMenu = function( menuEl ){
    closeKbSub();

    var obj = getObj(menuEl);
    if( obj ) obj.setHidden(1);

    menuEl.classList.remove('current');
    var btnId = menuEl.getAttribute('data-btn-id');
    if( btnId ){
      var btnEl = document.getElementById(btnId);
      if( btnEl ) btnEl.classList.remove('active');
    }

    menuEl.style.display = 'none';
    Wt.emit(menuEl.id, 'cancel');
  };

  const inSubMenu = (kbSub !== null);

  if( keyCode === LEFT || keyCode === RIGHT )
  {
    // If in a submenu and LEFT pressed, close submenu and return to parent
    if( keyCode === LEFT && inSubMenu )
    {
      closeKbSub();
      return;
    }

    // If RIGHT pressed on a highlighted item that has a submenu, open it
    if( keyCode === RIGHT )
    {
      var navMenu = inSubMenu ? kbSub : currentMenu;
      var hl = navMenu.querySelector(':scope > li.active');
      if( hl && getSubmenu(hl) )
      {
        openKbSub(hl);
        return;
      }
    }

    // Switch to next/prev top-level menu
    closeKbSub();

    // Use Wt's setOthersInactive to fully clear the old menu (removes all .active)
    var oldObj = getObj(currentMenu);
    if( oldObj ) oldObj.setHidden(1);
    currentMenu.style.display = 'none';

    var allBtns = Array.from(document.querySelectorAll('.PopupMenuParentButton'));
    var currentIdx = allBtns.indexOf(activeBtn);
    var nextIdx;
    if( keyCode === LEFT )
      nextIdx = (currentIdx - 1 + allBtns.length) % allBtns.length;
    else
      nextIdx = (currentIdx + 1) % allBtns.length;

    var nextBtn = allBtns[nextIdx];
    var nextMenuId = nextBtn.getAttribute('data-menu-id');

    if( nextMenuId )
      Wt.WT.ParentMouseWentOver( nextMenuId, nextBtn.id, wtapp );
    return;
  }

  if( keyCode === UP || keyCode === DOWN )
  {
    var navMenu = inSubMenu ? kbSub : currentMenu;
    var items = Wt.WT.MenuNavGetItems(navMenu);
    if( items.length === 0 )
      return;

    // Find currently highlighted item
    var activeLis = Array.from(navMenu.querySelectorAll(':scope > li.active'));
    var curIdx = -1;
    for( var i = 0; i < items.length; i++ )
    {
      if( activeLis.indexOf(items[i]) >= 0 )
      {
        curIdx = i;
        break;
      }
    }

    // Remove highlight from all items in this menu
    activeLis.forEach(function(li){ li.classList.remove('active'); });

    // If navigating in parent menu and a keyboard submenu is open, close it
    if( !inSubMenu )
      closeKbSub();

    var nextIdx;
    if( keyCode === DOWN )
      nextIdx = (curIdx < 0) ? 0 : ((curIdx + 1) % items.length);
    else
      nextIdx = (curIdx <= 0) ? (items.length - 1) : (curIdx - 1);

    items[nextIdx].classList.add('active');

    // Scroll into view if needed
    if( items[nextIdx].scrollIntoView )
      items[nextIdx].scrollIntoView({block:'nearest'});
    return;
  }

  if( keyCode === ENTER || keyCode === SPACE )
  {
    var navMenu = inSubMenu ? kbSub : currentMenu;
    var hl = navMenu.querySelector(':scope > li.active');
    if( !hl )
      return;

    // If the item has a submenu, open it (same as RIGHT arrow)
    if( keyCode === ENTER && getSubmenu(hl) )
    {
      openKbSub(hl);
      return;
    }

    // Check if this item contains a checkbox input
    var cb = hl.querySelector('input[type="checkbox"]');
    if( cb )
    {
      // Toggle the checkbox; dont close the menu
      cb.click();
      return;
    }

    // For non-checkbox items: close the menu, then activate
    if( keyCode === ENTER )
    {
      closeMenu( currentMenu );

      var anch = hl.querySelector('a');
      if( anch )
        anch.click();
      else
        hl.click();
    }
  }
});


PopupDivMenu::PopupDivMenu( const PopupDivMenu::MenuType menutype )
: WPopupMenu(),
  m_parentItem( nullptr ),
  m_menuParent( nullptr ),
  m_menuParentID(),
#if(USE_OSX_NATIVE_MENU)
  m_nsmenu( nullptr ),
#endif
#if( USING_ELECTRON_NATIVE_MENU )
  m_electronMenu(),
#endif
  m_mobile( false ),
  m_type( menutype )
{
  InterSpec *viewer = InterSpec::instance();
  m_mobile = (viewer && viewer->isMobile());

  if( m_mobile )
  {
    addStyleClass( "PopupDivMenuPhone" );
    LOAD_JAVASCRIPT(wApp, "PopupDiv.cpp", "ShowPhone", wtjsShowPhone);
    LOAD_JAVASCRIPT(wApp, "PopupDiv.cpp", "SetupHideOverlay", wtjsSetupHideOverlay);

    // On phones sub-menus are shown *over* their parent (they are separate top-level menus - see
    //  addPopupMenuItem), so selecting the item that opens one must not collapse the parent.  That
    //  is exactly what `hideOnSelect` controls in `WPopupMenu::done()`.  Closing menus on activation
    //  is done by us instead, through mobileHideMenuAndParents()/mobileDoHide().
    //  (This replaces an `isHidden()` override that used to return true unconditionally on mobile;
    //   that made `done()` take its early-out, which silently killed aboutToHide(), triggered(),
    //   cancel(), and every `isHidden()` query on a phone menu.)
    setHideOnSelect( false );
  }else
  {
    addStyleClass( "PopupDivMenu" );
    LOAD_JAVASCRIPT(wApp, "PopupDiv.cpp", "PopupDivMenu", wtjsAdjustTopPos);
  }//if( mobile ) / else

  // BringAboveDialogs is invoked unconditionally from setupAsTransientMenu()/setupAsButtonOwnedMenu()
  //  and the popup paths (for both desktop and mobile menus), so it must be loaded in either mode.
  //  It used to be loaded only in the desktop branch above, so tapping any transient PopupDivMenu on
  //  a phone threw "Wt.WT.BringAboveDialogs is not a function", which tore down the whole session.
  LOAD_JAVASCRIPT(wApp, "PopupDiv.cpp", "PopupDivMenu", wtjsBringAboveDialogs);
}//PopupDivMenu( constructor )


void PopupDivMenu::setupAsTransientMenu( Wt::WPushButton *button )
{
  assert( button );
  m_menuParent = button;
  m_menuParentID = button->id();

  button->clicked().connect( this, [this](){
    popup( m_menuParent, Wt::Orientation::Vertical );
    doJavaScript( "Wt.WT.BringAboveDialogs('" + id() + "');" );
  });

  setAutoHide( true, 500 );
}//void setupAsTransientMenu(...)


PopupDivMenu *PopupDivMenu::setupAsButtonOwnedMenu( std::unique_ptr<PopupDivMenu> menu,
                                                     Wt::WPushButton *button )
{
  assert( menu && button );
  PopupDivMenu *ptr = menu.get();

  ptr->m_menuParent = button;
  ptr->m_menuParentID = button->id();

  const string js = "function(){"
    "Wt.WT.BringAboveDialogs('" + ptr->id() + "');"
  "}";
  button->clicked().connect( js );

  button->setMenu( std::unique_ptr<WPopupMenu>( std::move(menu) ) );

  return ptr;
}//PopupDivMenu *setupAsButtonOwnedMenu(...)


void PopupDivMenu::setupAsAppMenu( Wt::WPushButton *button )
{
  assert( button );
  m_menuParent = button;
  m_menuParentID = button->id();

#if( USE_OSX_NATIVE_MENU )
  if( InterSpecApp::isPrimaryWindowInstance() )
  {
    const string buttontxt = button->text().toUTF8();
    if( buttontxt.length() )
      m_nsmenu = addOsxMenu( this, buttontxt.c_str() );
  }else
#elif( USING_ELECTRON_NATIVE_MENU )
  if( InterSpecApp::isPrimaryWindowInstance() )
  {
    const string buttontxt = button->text().toUTF8();
    if( buttontxt.length() )
      m_electronMenu = addElectronMenu( this, buttontxt.c_str() );
  }else
#endif
  {
    setupDesktopMenuStuff();
  }
}//void setupAsAppMenu(...)


void PopupDivMenu::setupAsMobileMenu( Wt::WPushButton *button )
{
  m_menuParent = button;
  m_menuParentID = button ? button->id() : string();

  if( button )
  {
    addPhoneBackItem( nullptr );
    button->clicked().connect( this, &PopupDivMenu::showMobile );
  }
}//void setupAsMobileMenu(...)


void syncNativeMenuCheckBox( Wt::WCheckBox *cb )
{
#if( USING_ELECTRON_NATIVE_MENU )
  if( !cb )
    return;

  for( WWidget *w = cb->parent(); w; w = w->parent() )
  {
    PopupDivMenuItem * const item = dynamic_cast<PopupDivMenuItem *>( w );
    if( !item )
      continue;

    const string &id = item->nativeMenuItemId();
    if( !id.empty() )
    {
      setElectronMenuItemChecked( id, cb->isChecked() );
      setElectronMenuItemEnabled( id, cb->isEnabled() );
    }

    return;
  }//for( walk up to the enclosing menu item )
#endif //USING_ELECTRON_NATIVE_MENU
}//void syncNativeMenuCheckBox( Wt::WCheckBox *cb )


PopupDivMenu *makeAppLevelMenu( Wt::WPushButton *button )
{
  assert( button );

  auto menu = std::make_unique<PopupDivMenu>( PopupDivMenu::AppLevelMenu );

  if( menu->isMobile() )
    menu->setupAsMobileMenu( button );
  else
    menu->setupAsAppMenu( button );

  return button->addChild( std::move(menu) );
}//PopupDivMenu *makeAppLevelMenu(...)


PopupDivMenu *makePopupMenu( Wt::WPushButton *button )
{
  assert( button );

  auto menu = std::make_unique<PopupDivMenu>();
  menu->setupAsTransientMenu( button );

  return button->addChild( std::move(menu) );
}//PopupDivMenu *makePopupMenu(...)


PopupDivMenu *makeButtonOwnedPopupMenu( Wt::WPushButton *button )
{
  assert( button );
  if( !button )
    return nullptr;

  auto menu = std::make_unique<PopupDivMenu>();
  menu->setAutoHide( true, 500 );

  // Note: deliberately no `button->clicked()` connection here (see header) - the caller pops the
  //  menu up from its own click handler.
  return button->addChild( std::move(menu) );
}//PopupDivMenu *makeButtonOwnedPopupMenu(...)



PopupDivMenu::~PopupDivMenu()
{
#if( USE_OSX_NATIVE_MENU )
//  if( m_nsmenu )
//    removeOsxMenu( m_nsmenu );
#endif
}

#if( APP_MENU_STATELESS_FIX )
void PopupDivMenu::pre_render( PopupDivMenu *menu )
{
  if( menu && !menu->m_mobile )
    menu->popup(WPoint(-10000, -10000));

  /*
  // This next loop doesnt seem to do anything
  for (WMenuItem* item : menu->items())
  {
    auto submenu = dynamic_cast<PopupDivMenu*>(item->menu());
    assert(!item->menu() || submenu);
    if (submenu)
    {
      submenu->popup(WPoint(-10000, -10000));
      submenu->doJavaScript("Wt.WT.BringAboveDialogs('" + submenu->id() + "')");
    }
  }
  */
}//void pre_render(PopupDivMenu* menu)
#endif


Wt::WMenuItem *PopupDivMenu::addSeparatorAt( int index )
{
  WMenuItem *item = WPopupMenu::addSeparator();
  
  if( (index >= 0) && (indexOf(item) != index) )
  {
    // In Wt4, removeItem returns unique_ptr; insertItem takes unique_ptr
    auto itemPtr = removeItem( item );
    WMenu::insertItem( index, std::move(itemPtr) );
  }
  
#if( USE_OSX_NATIVE_MENU )
  if( m_nsmenu )
  {
    if( index < 0 )
      index = indexOf( item );  //For some reason the "InterSpec" menu needs this, the other ones dont...
    void *macItem = addOsxSeparatorAt( index, m_nsmenu );
    item->setData( macItem );
  }
#endif
  
#if( USING_ELECTRON_NATIVE_MENU )
  // A separator is a plain WMenuItem, so its id() is all the handle we need - nothing to stash in
  //  setData(), and nothing to preserve when Wt destroys it.
  if( !m_electronMenu.empty() )
    addElectronSeparatorAt( index, m_electronMenu, item->id() );
#endif
  
  return item;
}


bool PopupDivMenu::removeSeperator( Wt::WMenuItem *sepertor )
{
  if( !sepertor )
    return false;
  
  int index = indexOf( sepertor );
  if( index < 0 )
  {
    cerr << "PopupDivMenu::removeSeperator: !Couldnt find sepertor" << endl;
    return false;
  }

#if( USE_OSX_NATIVE_MENU )
  // removeItem() destroys the returned unique_ptr when it is discarded, so preserve the opaque
  // native pointer before removing the Wt item.
  void *nativeSepertor = sepertor->data();
#endif

#if( USING_ELECTRON_NATIVE_MENU )
  // Separators are plain WMenuItems, so unlike ordinary items nothing tells the native menu about
  //  them going away - do it here, before removeItem() frees the widget we get the id from.
  const string electronSepertor = m_electronMenu.empty() ? string() : sepertor->id();
#endif

  removeItem( sepertor );
  
#if( USE_OSX_NATIVE_MENU )
  if( m_nsmenu )
    removeOsxSeparator( m_nsmenu, nativeSepertor );
#endif

#if( USING_ELECTRON_NATIVE_MENU )
  removeElectronMenuItem( electronSepertor );
#endif

  return true;
}//bool removeSeperator( Wt::WMenuItem *sepertor )


Wt::WMenuItem *PopupDivMenu::addSeparator()
{
  return addSeparatorAt( -1 );
}//void PopupDivMenu::addSeparator(void)


#if( USING_ELECTRON_NATIVE_MENU )
void PopupDivMenu::setNativeMenuRole( const char *role )
{
  setElectronMenuRole( m_electronMenu, role );
}//void setNativeMenuRole( const char *role )

#endif //USING_ELECTRON_NATIVE_MENU


void PopupDivMenu::setHidden( bool hidden, const Wt::WAnimation &animation )
{
  //WPopupMenu sets some javascript stuff I'de rather not meddle with for the
  //  phone version of the menus
  if( m_mobile )
  {
    if( hidden )
    {
      if( hasStyleClass("Root") )
      {
        doJavaScript("{var o=document.querySelector('.mobilePopupMenuOverlay');if(o)o.style.display='none';}");
        doJavaScript("if(window._IS&&window._IS._mobileOverlayCtrl){window._IS._mobileOverlayCtrl.abort();window._IS._mobileOverlayCtrl=null;}"); //unbind event listener
      }//hasStyleClass("Root") -- is the top parent
    }else
    {
      doJavaScript("{var o=document.querySelector('.mobilePopupMenuOverlay');if(o)o.style.display='';}");
    }//if( hidden ) / else
    
    WCompositeWidget::setHidden(hidden, animation);
  }else if( m_type == PopupDivMenu::MenuType::TransientMenu )
  {
    WPopupMenu::setHidden( hidden, animation );
    if( !hidden )
      doJavaScript( "Wt.WT.BringAboveDialogs('" + id() + "');" );
  }else
  {
    WPopupMenu::setHidden( hidden, animation );
  }//if( m_mobile ) / else
}//setHidden()


void PopupDivMenu::showMobile()
{
  if( m_menuParent )
    popup( m_menuParent, Wt::Orientation::Vertical );
  else
    popup( {0,0} );
  
  if( m_mobile )
  {
    doJavaScript("{var o=document.querySelector('.mobilePopupMenuOverlay');if(o)o.style.display='';}");
    doJavaScript( "Wt.WT.ShowPhone('" + id() + "');" );
    doJavaScript( "Wt.WT.SetupHideOverlay();" );
  }//if( m_mobile )
}//void doShow()




void PopupDivMenu::parentClicked()
{
  if( !m_menuParent )
    return;
  
  // We need this function to be ~stateless, so we'll always popup the menu, even if we actually
  //  want to close it, and then we'll use the JS to close the menu if we dont actually want it open
  popup(WPoint(-10000, -10000));

#if( APP_MENU_STATELESS_FIX )
  // All this stuff and JS still seemingly gets executed on the client side, even though
  //  we `implementJavaScript(...)` for this function (maybe Wt is catching that its not
  //  stateless somewhere?)
  
  doJavaScript("Wt.WT.ParentClickedCleanupFromCpp('" + id() + "','" + m_menuParentID + "'," WT_CLASS ");");
#else
  doJavaScript("Wt.WT.ParentClicked('" + id() + "','" + m_menuParentID + "'," WT_CLASS ");");
#endif
}//void parentClicked()



void PopupDivMenu::parentMouseWentOver()
{
#if( APP_MENU_STATELESS_FIX )
  show();
#else
  popup( WPoint(-10000,-10000) );
  doJavaScript("Wt.WT.ParentMouseWentOver('" + id() + "','" + m_menuParentID + "'," WT_CLASS ");");
#endif
}//void parentHoveredOver()



void PopupDivMenu::parentTouchStarted()
{
  if( !m_menuParent )
    return;
    
  popup( WPoint( -10000, -10000 ) );
    
  const string parent_clicked_js =
    "var btn = document.getElementById('" + m_menuParentID + "');"
    "var wasActive = btn ? btn.classList.contains('active') : false;"
    "Wt.WT.ParentMouseWentOver('" + id() + "','" + m_menuParentID + "'," WT_CLASS ");"
    "if( !wasActive && btn) btn.classList.remove('active');"
    "Wt.WT.ParentClicked('" + id() + "','" + m_menuParentID + "'," WT_CLASS ");"
    ;
  doJavaScript( parent_clicked_js );
}


bool PopupDivMenu::isMobile() const
{
  return m_mobile;
}


Wt::WPushButton *PopupDivMenu::parentButton()
{
  return m_menuParent;
}


void PopupDivMenu::setupDesktopMenuStuff()
{
  /* Goals:
   - When menu parent button is clicked, open menu immediately from JS without delay of going to
     server
   - When a menu is already opened, and another parent button is moused over, close original menu,
     and open new one, again without delay of going to server
   - When menu parent button of an already opened menu is clicked, close that menu
   - When application is clicked anywhere else, or escape hit, close all app menus
   
   TODO:
     - [x] Implement mouse-over parent buttons opening up other menus
     - [x] Make so bulk of work is in static JS function to minimize how much JS there is
           e.g., use LOAD_JAVASCRIPT(...)
     - [ ] Have a fade out when disappearing because you clicked the parent button
     - [x] add in drop shadow, more space between items, and styling to make look native
     - [ ] Position sub -menu a few more pixels to the right, probably by abusing the AdjustTopPos JS function
     - [ ] Make menu-bar taller, and match electron
     - [ ] add timeout so that if mouse leaves parent button, but without going to menu, then menu will
       be closed - or really, check if Windows Electron version closes menu if mouse goes out, and
       make it function like that (e.g., maybe no timeout at all)
     - [ ] See https://css-tricks.com/in-praise-of-the-unambiguous-click-menu/#building-click-menus
     - [x] Check behaviour of mousing over parent button when no menus are open, for Electron build, and mirror that
     - [x] Enable using arrows to change menus, and go up/down in the menu, with enter selecting an element
          - Implemented via MenuArrowNav JS function; button-to-menu link via data-menu-id/data-btn-id attributes
     - [ ] When you hit Alt (on windows at least), it underlines the first leter of each menu button, and also maybe 
           select the menu, so you can use the arrows to select and display menus
     
     
   Electron titlebar notes:
     - macOS height 22px, Windows height 30px
     - Drop shadow styling `0 2px 1px -1px rgba(0, 0, 0, .2), 0 1px 1px 0 rgba(0, 0, 0, .14), 0 1px 3px 0 rgba(0, 0, 0, .12)`;
     - To make fullscreen: https://www.w3schools.com/howto/howto_js_fullscreen.asp, and https://developer.mozilla.org/en-US/docs/Web/API/Fullscreen_API
     - Watch for window 'blur' and 'focus' events and update titlebar color based on that; see https://developer.mozilla.org/en-US/docs/Web/API/Page_Visibility_API
       (see using onblur and onfocus events to detect when the window goes into the background)
     - Styling from
   https://github.com/Treverix/custom-electron-titlebar/blob/master/static/theme/common.css
   https://github.com/Treverix/custom-electron-titlebar/blob/master/static/theme/win.css
   */
  
  assert( m_menuParent );
  
#if( USE_OSX_NATIVE_MENU )
  const bool useNativeMenu = InterSpecApp::isPrimaryWindowInstance();
#else
  const bool useNativeMenu = false;
#endif
  
  LOAD_JAVASCRIPT(wApp, "PopupDiv.cpp", "PopupDivMenu", wtjsParentMouseWentOver);
  LOAD_JAVASCRIPT(wApp, "PopupDiv.cpp", "PopupDivMenu", wtjsParentClicked);
  LOAD_JAVASCRIPT(wApp, "PopupDiv.cpp", "PopupDivMenu", wtjsParentClickedCleanupFromCpp);
  LOAD_JAVASCRIPT(wApp, "PopupDiv.cpp", "PopupDivMenu", wtjsMenuNavGetItems);
  if( !useNativeMenu )
    LOAD_JAVASCRIPT(wApp, "PopupDiv.cpp", "PopupDivMenu", wtjsMenuArrowNav);
  
  
  //menuParent->setMenu( this );  //adds/removes active class to menuParent, etc
  
  addStyleClass( "AppMenu" );
  m_menuParent->addStyleClass("dropdown-toggle");
  m_menuParent->addStyleClass( "PopupMenuParentButton" );

  // Link button and menu via data attributes, so JS can discover the relationship
  m_menuParent->setAttributeValue( "data-menu-id", id() );
  setAttributeValue( "data-btn-id", m_menuParentID );
  
  //setAutoHide( true, 500 );
  
  // Calling preventPropagation() and preventDefaultAction() seems to help remove glitches, although
  //  its a little unclear all around since the glitches are a little rare, and mostly *just* after
  //  page load (so perhaps before all the loading JS is executed?)
  m_menuParent->clicked().preventPropagation();
  m_menuParent->clicked().preventDefaultAction();
  

#if( APP_MENU_STATELESS_FIX )
  // We could probably directly do the following JS from the clicked().connect( js here ), but the
  //  below seems to work, so I'll leave it alone for them moment
  implementJavaScript(&PopupDivMenu::parentClicked, "Wt.WT.ParentClicked('" + id() + "','" + m_menuParentID + "'," WT_CLASS ");");
  implementJavaScript(&PopupDivMenu::parentMouseWentOver, "Wt.WT.ParentMouseWentOver('" + id() + "','" + m_menuParentID + "'," WT_CLASS ");");

  // We need to 'popup' this menu before the user opens it, so the menu will be fully loaded
  // and jsObj set and stuff - however, we dont want to just call 'popup' now, because then
  // sub-menus wont work (the JS will miss setting them up, so we have to wait until after
  // all the sub-menus are set to call 'popup').
  // We could do something like the below, but instead we are currently just having
  // the InterSpec class constructor call `PopupDivMenu::pre_render(...)`.
  //auto fcn = wApp->bind(boost::bind(&PopupDivMenu::popup, this, WPoint(-10000, -10000))); //need to trigger update, etc
  //WServer::instance()->schedule(500, wApp->sessionId(), fcn);
#endif

  m_menuParent->clicked().connect( this, &PopupDivMenu::parentClicked );
  m_menuParent->mouseWentOver().connect( this, &PopupDivMenu::parentMouseWentOver );
  
  m_menuParent->touchStarted().preventPropagation();
  m_menuParent->touchStarted().preventDefaultAction();
  m_menuParent->touchStarted().connect( this, &PopupDivMenu::parentTouchStarted );

  
  // TODO: see if we can connect to the 'cancel' signal in JS, so we can just do this there
  //       (but for the moment I dont see how to do this since WPopupMenu::cancel_ is private and
  //        JSlot and friends is a bit to deep for me to comprehend or figure out how to fake
  //        hooking the JS in 'desktopDoHide' without going through Wt)
  aboutToHide().connect( this, &PopupDivMenu::desktopDoHide );
}//setupDesktopMenuStuff()





void PopupDivMenu::mobileDoHide()
{
  assert( m_mobile );
  if( m_mobile )
    setHidden(true, WAnimation(AnimationEffect::SlideInFromLeft,TimingFunction::Linear,200));
}//void mobileDoHide()


PopupDivMenuItem *PopupDivMenu::addWidget( Wt::WWidget *widget,
                                           const bool closeMenuOnClick )
{
  PopupDivMenuItem *item = addMenuItem( "", "", false );

  if( !closeMenuOnClick )
  {
    WInteractWidget *w = dynamic_cast<WInteractWidget *>( widget );
    if( w )
      w->clicked().preventPropagation();
    item->clicked().preventPropagation();
    item->setSelectable( false );
  }
  
  if( !dynamic_cast<WCheckBox *>(widget) )
    item->addStyleClass( "PopupDivMenuWidget" );
  
  item->addWidget( std::unique_ptr<WWidget>(widget) );
  
  // We could `item->anchor()->hide();`, but we dont appear to need to.
  
#if( USE_OSX_NATIVE_MENU )
  if( m_nsmenu )
  {
    WCheckBox *cb = static_cast<WCheckBox *>( widget );
    if( cb )
    {
      // The ordinary native item is removed asynchronously. Invalidate and release its Target
      //  bridge before losing our pointer so neither an AppKit action nor a queued Wt callback can
      //  act on this item while it is being converted to a checkable native item.
      if( item->m_nsmenuitemtarget )
      {
        invalidateOsxMenuItemTarget( item->m_nsmenuitemtarget );
        item->m_nsmenuitemtarget = nullptr;
      }
      removeOsxMenuItem( item->m_nsmenuitem, m_nsmenu );
      item->m_nsmenuitem = nullptr;
      item->m_nsmenuitem = addOsxCheckableMenuItem( m_nsmenu, cb, item,
                                                    &item->m_nsmenuitemtarget );
    }else
    {
      cerr << "PopupDivMenu::addWidget: Unsuppored Widget type on OS X" << endl;
    }
  }//if( m_nsmenu )
#endif
  
#if( USING_ELECTRON_NATIVE_MENU )
  if( !item->m_electronItem.empty() )
  {
    // The macOS path has to destroy and re-create the native item to make it checkable; Electron
    //  lets us change the template node in place.
    WCheckBox * const cb = dynamic_cast<WCheckBox *>( widget );
    if( cb )
    {
      makeElectronMenuItemCheckable( item->m_electronItem, cb );
      
      // WCheckBox::setChecked() emits nothing, so this only catches changes made through the
      //  signals (which is what the undo/redo steps use) - see the limitations in PopupDiv.h.
      const string itemid = item->m_electronItem;
      cb->checked().connect( cb, [itemid](){ setElectronMenuItemChecked( itemid, true ); } );
      cb->unChecked().connect( cb, [itemid](){ setElectronMenuItemChecked( itemid, false ); } );
    }else
      cerr << "PopupDivMenu::addWidget: Unsupported Widget type for the Electron native menu" << endl;
  }//if( item has a native counterpart )
#endif
  
  return item;
}//PopupDivMenuItem *addWidget( WWidget *widget, const bool closeMenuOnClick )


namespace
{
  void doTriggeredEmit( PopupDivMenuItem *item )
  {
    item->triggered().emit(item);
  }
}

PopupDivMenuItem *PopupDivMenu::addMenuItem( const Wt::WString &text,
                                             const std::string &iconPath,
                                            const bool closeMenuOnActivation )
{
  return insertMenuItem( -1, text, iconPath, closeMenuOnActivation );
}//addMenuItem(...)



PopupDivMenuItem *PopupDivMenu::insertMenuItem( const int index,
                                     const Wt::WString &text,
                                     const std::string &iconPath,
                                     const bool closeMenuOnActivation )
{
  PopupDivMenuItem *item = new PopupDivMenuItem( text, iconPath );
  
  if( !closeMenuOnActivation )
  {
    item->setSelectable( false );
    item->clicked().connect( item, [item](){ doTriggeredEmit( item ); } );
    item->clicked().preventPropagation();
    Wt::WAnchor *a = item->anchor();
    if( a )
    {
      item->anchor()->clicked().preventPropagation();
      item->anchor()->clicked().connect( item, [item](){ doTriggeredEmit( item ); } );
    }
  }
  

  // In Wt4, insertItem takes unique_ptr; item raw pointer remains valid after ownership transfer
  WMenu::insertItem( ((index >= 0) ? index : count()), std::unique_ptr<WMenuItem>(item) );

  //addItem( item );
  
  if( m_mobile && closeMenuOnActivation )
    item->triggered().connect( this, &PopupDivMenu::mobileHideMenuAndParents );
  
#if(USE_OSX_NATIVE_MENU)
  if( m_nsmenu )
  {
    item->m_nsmenuitem = insertOsxMenuItem( m_nsmenu, item, index,
                                           &item->m_nsmenuitemtarget );
    item->m_nsmenu = m_nsmenu;
    item->setData( item->m_nsmenuitem );
  }
#endif
  
#if( USING_ELECTRON_NATIVE_MENU )
  if( !m_electronMenu.empty() )
  {
    item->m_electronItem = insertElectronMenuItem( m_electronMenu, item, index );
    item->m_electronMenu = m_electronMenu;
  }
#endif
  
  return item;
}//

Wt::WMenuItem *PopupDivMenu::parentItem()
{
  return m_parentItem;
}//Wt::WMenuItem *PopupDivMenu::parentItem()


void PopupDivMenu::desktopDoHide()
{
  assert( m_menuParent );
  
  string js = "{var e=document.getElementById('" + id() + "');if(e)e.classList.remove('current');}";
  if( !m_menuParentID.empty() )
    js += "{var e=document.getElementById('" + m_menuParentID + "');if(e)e.classList.remove('active');}";

  doJavaScript( js );
}//void PopupDivMenu::desktopDoHide()


void PopupDivMenu::mobileHideMenuAndParents()
{
  mobileDoHide();
  
  if( m_parentItem )
  {
    PopupDivMenu *p = dynamic_cast<PopupDivMenu *>( m_parentItem->parentMenu() );
    if( p )
      p->mobileHideMenuAndParents();
  }
}//void mobileHideMenuAndParents()


PopupDivMenuItem *PopupDivMenu::addPhoneBackItem( PopupDivMenu *parent )
{
  const char *txt = parent ? "Previous" : "Close";
  const char *icon = parent ? "InterSpec_resources/images/back-alt-16.png" : "InterSpec_resources/images/menuclose.png";
  PopupDivMenuItem *backitem = new PopupDivMenuItem( txt, icon );

  // In Wt4, addItem takes unique_ptr; raw pointer remains valid after ownership transfer
  addItem( std::unique_ptr<WMenuItem>(backitem) );
  
  if( parent )
  {
    backitem->triggered().connect( this, &PopupDivMenu::mobileDoHide );
    backitem->addStyleClass( "PhoneMenuBack" );
  }else
  {
    backitem->triggered().connect( this, &PopupDivMenu::mobileDoHide );
    backitem->clicked().connect( this, &PopupDivMenu::mobileDoHide );
    
    backitem->addStyleClass( "PhoneMenuClose" );
    addStyleClass("Root");
  }
  
  return backitem;
}//PopupDivMenuItem *addPhoneBackItem()


PopupDivMenu *PopupDivMenu::addPopupMenuItem( const Wt::WString &text,
                                              const std::string &iconPath )
{
  PopupDivMenu* menu = new PopupDivMenu( m_type );

  if( m_mobile )
  {
    // On phones the sub-menu is shown *over* its parent, so it is a separate top-level menu rather
    //  than a Wt sub-menu (no addMenu(), hence nothing takes ownership of it below).  A WPopupMenu
    //  parents itself to domRoot_ through addGlobalWidget() but that hands ownership straight back,
    //  so without this addChild() the menu would never be freed.
    addChild( std::unique_ptr<PopupDivMenu>(menu) );

    menu->m_menuParent = m_menuParent;
    menu->m_menuParentID = (m_menuParent ? m_menuParent->id() : string());
    menu->m_parentItem = addItem( text );
    menu->m_parentItem->clicked().preventPropagation();
    menu->m_parentItem->clicked().preventDefaultAction();
    menu->m_parentItem->setStyleClass( "submenu" );
    menu->m_parentItem->setMargin(10,Wt::Side::Right);
    menu->m_parentItem->triggered().connect( menu, &PopupDivMenu::showMobile );
    menu->addPhoneBackItem( this );
  }else
  {
    if( hasStyleClass( "AppMenu" ) || hasStyleClass( "AppSubMenu" ) )
    {
      // TODO: it would be nice to move the sub-menu to the right by a couple pixels, but the Wt.fitToWindow JS function clobers any CSS rule, so maybe try adding a few pixels to the right position in AdjustTopPos(...)
      menu->addStyleClass( "AppSubMenu" );
    }else
    {
      menu->addStyleClass( "ContextSubMenu" );
    }
    
#if( BUILD_AS_ELECTRON_APP )
    menu->setMargin( 25, Wt::Side::Top );
#endif
    
#if( USING_ELECTRON_NATIVE_MENU )
    // Build the sub-menu's parent as a PopupDivMenuItem rather than the plain WMenuItem
    //  WMenu::addMenu() would give us, so that hiding or disabling the sub-menu reaches the native
    //  menu - InterSpec disables the "Detectors" sub-menu until a file is loaded.  WMenu::addMenu()
    //  is itself just addItem() followed by setMenu(), so this is the same thing done by hand.
    menu->m_parentItem = insertMenuItem( -1, text, iconPath, true );
    menu->m_parentItem->setMenu( std::unique_ptr<WMenu>(menu) );
#else
    // In Wt4, addMenu takes unique_ptr<WMenu>; raw pointer `menu` remains valid after transfer
    menu->m_parentItem = addMenu( iconPath, text, std::unique_ptr<WMenu>(menu) );
#endif
    
    menu->m_parentItem->clicked().preventPropagation();
    menu->m_parentItem->clicked().preventDefaultAction();

    string js;
    js = "function(){Wt.WT.BringAboveDialogs('" + menu->id() + "');"
         "Wt.WT.AdjustTopPos('" + menu->id() + "');}";
    menu->m_parentItem->mouseWentOver().connect( js );

#if(USE_OSX_NATIVE_MENU)
    PopupDivMenu *p = parentItem() ? dynamic_cast<PopupDivMenu *>(parentItem()->menu()) : nullptr;
    if( m_nsmenu && (!p || p->m_type==PopupDivMenu::AppLevelMenu) )
      menu->m_nsmenu = addOsxSubMenu( m_nsmenu, menu, text.toUTF8().c_str() );
#endif

#if( USING_ELECTRON_NATIVE_MENU )
    // Electron has no one-level-deep restriction, so unlike the macOS path any sub-menu of a menu
    //  that has a native counterpart gets one too.  State changes (hide/disable) address the parent
    //  item, while items added to the sub-menu address the sub-menu itself.
    if( !m_electronMenu.empty() )
      menu->m_electronMenu = addElectronSubMenu( m_electronMenu, menu, text.toUTF8().c_str(),
                                                 menu->m_parentItem->id() );
#endif
  }//if( m_mobile ) / else
  
  return menu;
}//addPopupMenuItem( const Wt::WString &text, const std::string iconPath )



PopupDivMenuItem::PopupDivMenuItem( const Wt::WString &text,
                                    const std::string &iconPath )
  : WMenuItem( iconPath, text, nullptr, ContentLoading::Lazy )
#if( USE_OSX_NATIVE_MENU )
   , m_nsmenu( 0 )
   , m_nsmenuitem( 0 )
   , m_nsmenuitemtarget( 0 )
#endif
#if( USING_ELECTRON_NATIVE_MENU )
   , m_electronMenu()
   , m_electronItem()
#endif
{
  // In Wt 3, preventPropagation() on the anchor was needed to prevent double-firing.
  //  In Wt 4, this prevents the click from reaching the WPopupMenu item selection logic,
  //  so menu items with icons (PopupDivMenuItem) never trigger. Remove it for Wt 4.
  //  The nonAnchorClickHack is also no longer needed since Wt 4 handles this properly.
  // WAnchor *a = anchor();
  // if( a )
  // {
  //   a->clicked().preventPropagation();
  //   clicked().connect( this, &PopupDivMenuItem::nonAnchorClickHack );
  // }//if( a )
}//PopupDivMenuItem constructor


PopupDivMenuItem::~PopupDivMenuItem()
{
#if( USE_OSX_NATIVE_MENU )
  // Invalidate and release the native Target's Wt-bound callbacks synchronously, before the Wt
  //  observable base classes begin destruction. The NSMenuItem association retains Target until
  //  asynchronous AppKit removal finishes.
  if( m_nsmenuitemtarget )
  {
    invalidateOsxMenuItemTarget( m_nsmenuitemtarget );
    m_nsmenuitemtarget = nullptr;
  }
  if( m_nsmenu && m_nsmenuitem )
    removeOsxMenuItem( m_nsmenuitem, m_nsmenu );
#endif

#if( USING_ELECTRON_NATIVE_MENU )
  // Drops the click registration as well, so nothing can route back to this item once it is gone.
  removeElectronMenuItem( m_electronItem );
#endif
}//~PopupDivMenuItem()


void PopupDivMenuItem::nonAnchorClickHack()
{
  if( !isCheckable() )
    select();
}//void PopupDivMenuItem::nonAnchorClickHack()



#if( USE_OSX_NATIVE_MENU )
void *PopupDivMenuItem::getNsMenuItem()
{
  return m_nsmenuitem;
}

void PopupDivMenuItem::setHidden( bool hidden, const Wt::WAnimation &animation )
{
  WMenuItem::setHidden( hidden, animation );
  if( m_nsmenuitem )
    setOsxMenuItemHidden( m_nsmenuitem, hidden );
}

void PopupDivMenuItem::setDisabled( bool disabled )
{
  WMenuItem::setDisabled( disabled );
  // Push the new enabled state to the native menu item's Target so validateMenuItem (AppKit thread)
  //  reflects it without having to dereference this widget.
  if( m_nsmenuitemtarget )
    setOsxMenuItemTargetEnabled( m_nsmenuitemtarget, isEnabled() );
}

void PopupDivMenuItem::propagateSetEnabled( bool enabled )
{
  WMenuItem::propagateSetEnabled( enabled );
  if( m_nsmenuitemtarget )
    setOsxMenuItemTargetEnabled( m_nsmenuitemtarget, isEnabled() );
}
#endif //USE_OSX_NATIVE_MENU


#if( USING_ELECTRON_NATIVE_MENU )
const std::string &PopupDivMenuItem::nativeMenuItemId() const
{
  return m_electronItem;
}

void PopupDivMenuItem::setHidden( bool hidden, const Wt::WAnimation &animation )
{
  WMenuItem::setHidden( hidden, animation );
  setElectronMenuItemHidden( m_electronItem, hidden );
}

void PopupDivMenuItem::setDisabled( bool disabled )
{
  WMenuItem::setDisabled( disabled );
  setElectronMenuItemEnabled( m_electronItem, isEnabled() );
}

void PopupDivMenuItem::propagateSetEnabled( bool enabled )
{
  WMenuItem::propagateSetEnabled( enabled );
  setElectronMenuItemEnabled( m_electronItem, isEnabled() );
}
#endif //USING_ELECTRON_NATIVE_MENU


void PopupDivMenuItem::setNativeAccelerator( const std::string &accelerator )
{
  m_accelerator = accelerator;
  
#if( USING_ELECTRON_NATIVE_MENU )
  // MenuItem.accelerator is read-only once a Menu is built, so main.js treats this as a structural
  //  change and re-builds - which is why this may be called after the item is in a menu.
  if( !m_electronItem.empty() )
    setElectronMenuItemAccelerator( m_electronItem, accelerator );
#endif
}


const std::string &PopupDivMenuItem::nativeAccelerator() const
{
  return m_accelerator;
}


void PopupDivMenuItem::setMenuText( const Wt::WString &text )
{
  setText( text );
  
#if( USING_ELECTRON_NATIVE_MENU )
  setElectronMenuItemLabel( m_electronItem, SpecUtils::trim_copy( text.toUTF8() ) );
#endif
}//void setMenuText( const Wt::WString &text )


void PopupDivMenuItem::makeTextXHTML()
{
  WAnchor *a = anchor();
  if( a )
  {
    const int nkid = a->count();
    for( int i = 0; i < nkid; ++i )
    {
      WLabel *label = dynamic_cast<WLabel *>(a->widget(i));
      if( label )
      {
        label->setTextFormat( Wt::TextFormat::XHTML );
        return;
      }
    }
  }//if( a )
  
#if( PERFORM_DEVELOPER_CHECKS )
  //Making text XHTML is kinda a hack that could be Wt version specific/brittle.
  char buffer[512];
  snprintf( buffer, sizeof(buffer), "Unable to set menu item to XHTMLText."
           " Text='%s'.", text().toUTF8().c_str() );
  log_developer_error( __func__, buffer );
#endif
}//void makeTextXHTML()


Wt::WCheckBox *PopupDivMenuItem::checkBox()
{
  if( !isCheckable() )
  {
    //check if the user passed in a WCheckbox to PopupDivMenu::addWidget(...)
    const int nchild = count();
    for( int i = 0; i < nchild; ++i )
    {
      WCheckBox *cb = dynamic_cast<WCheckBox *>( widget(i) );
      if( cb )
        return cb;
    }//for( int i = 0; i < nchild; ++i )
    
    return 0;
  }//if( !isCheckable() )
  
  for (int i = 0; i < count(); ++i)
  {
    WAnchor *anchor = dynamic_cast<WAnchor *>(widget(i));
    if( anchor && anchor->children().size() )
      return dynamic_cast<WCheckBox *>(anchor->widget(0));
  }//for (int i = 0; i < count(); ++i)
  
  throw runtime_error( "Serious logic error in PopupDivMenuItem::checkBox()" );
  return 0;
}//checkBox()


Wt::WAnchor *PopupDivMenuItem::anchor()
{
  for (int i = 0; i < count(); ++i) {
    WAnchor *result = dynamic_cast<WAnchor *>(widget(i));
    if( result )
      return result;
  }

  return 0;
}//Wt::WAnchor *PopupDivMenuItem::anchor()

