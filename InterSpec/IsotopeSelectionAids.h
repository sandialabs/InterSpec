#ifndef IsotopeSelectionAids_h
#define IsotopeSelectionAids_h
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

#include <vector>
#include <string>

#include <Wt/WAny.h>

#include <Wt/WModelIndex.h>
#include <Wt/WContainerWidget.h>
#include <Wt/WItemDelegate.h>
#include <Wt/WAbstractItemModel.h>
#include <Wt/WAbstractItemDelegate.h>

#include "InterSpec/PeakDef.h"

namespace Wt
{
  class WObject;
  class WWidget;
  class WSuggestionPopup;
  class WAbstractItemModel;
}//namespace Wt



namespace SandiaDecay
{
  struct Nuclide;
  struct Element;
  struct EnergyRatePair;
  class SandiaDecayDataBase;
}//namespace SandiaDecay


//  - Another issue is right now it is not immediately obvious to the user that
//    the isotope name field is editable.
//  - Client side highlighting of matching text does not properly handle
//    meta-stable states (e.g. <b>Co</b><b>60</b>m when user entered co60m)


namespace IsotopeSelectionAids
{
//If nuclide can obtain secular equilibrium, returns that half life, else if
//  prompt equilibrium that, and if not, the normal half life.
double halfLife( const SandiaDecay::Nuclide *nuclide );


struct NearGammaInfo
{
  /*! Abs value of distance from energy (subtracts 511/1022 for S.E./D.E. before 
      computing). 
   */
  float distance;
    
  /*! Photopeak energy (will not have 511/1022 subtracted for S.E./D.E. peaks.*/
  float gamma_energy;
    
  /*! Intensity relative to largest photopeak (parent intensity for S.E./D.E., 
      not detectors)
   */
  float relative_intensity;
    
  /*! source gamma type */
  PeakDef::SourceGammaType gamma_type;
};//struct NearGammaInfo
  
std::vector< NearGammaInfo >
  equilibriumGammasByNearestEnergy( const SandiaDecay::Nuclide *nuclide,
                                    const double energy,
                                    const double minRelativeBr,
                                    const bool includeEscapePeaks,
                                    const bool includeXrays );
}//namespace IsotopeSelectionAids


/** Delegate for the cells of a table of peaks that are edited as text.  If the text was changed, it is also saved when the
 editor loses the focus, e.g., by clicking on another cell; with the stock delegate it is lost then, unless the user presses
 Enter.  Pressing Escape leaves the peak as it was.
 */
class SaveChangedOnBlurDelegate : public Wt::WItemDelegate
{
public:
  /** @param saveEmpty If text that was deleted is also saved when the focus is lost, and not only when pressing Enter. */
  explicit SaveChangedOnBlurDelegate( const bool saveEmpty = false );

protected:
  virtual std::unique_ptr<Wt::WWidget> createEditor( const Wt::WModelIndex &index,
                                                     Wt::WFlags<Wt::ViewItemRenderFlag> flags ) const override;

  const bool m_saveEmpty;
};//class SaveChangedOnBlurDelegate


class PhotopeakDelegate : public Wt::WItemDelegate
{
public:
  enum DelegateType
  {
    NuclideDelegate, GammaEnergyDelegate
  };

  class EditWidget : public Wt::WContainerWidget
  {
  public:
    EditWidget( const Wt::WModelIndex& index,
                const Wt::WFlags<Wt::ViewItemRenderFlag> flags,
                const bool closeOnBlur,
                const DelegateType delegateType,
                PhotopeakDelegate *parent );
    virtual ~EditWidget();

    Wt::WLineEdit *edit();

    void handleBlur();
    void handleBlurWorker( std::function<void()> worker );

    //Called when a suggestion is committed (Enter or click).  Closes the editor for terminal
    //  selections (nuclide/x-ray/reaction/energy) so a single Enter accepts, while leaving it open
    //  for a bare element symbol so the element->isotope drill-down still works.  'row' is the
    //  activated suggestion's row in the popup model.
    void handleSuggestionActivated( const int row );
    
    static void replacerJs( std::string &js );
    static void nuclideNameMatcherJs( std::string &js );
    static void gammaEnergyMatcherJs( std::string &js );

  protected:
    PhotopeakDelegate *m_parent;
    Wt::WLineEdit *m_edit;
    Wt::WSuggestionPopup *m_suggestions;
  };//class EditWidget

public:
  PhotopeakDelegate( DelegateType delegateType, bool closeOnBlur );
  virtual ~PhotopeakDelegate();

protected:

  // We derive from WItemDelegate (rather than hand-rolling update()) so cells are rendered as the
  //  IndexText widgets the stock delegate expects; we only supply the custom editor via
  //  createEditor().  Hand-rolling update() and naming a bare WText "t" broke Wt4's
  //  WItemDelegate::textWidget() dynamic_cast<IndexText*> contract and could null-deref on re-render.
  virtual std::unique_ptr<Wt::WWidget> createEditor( const Wt::WModelIndex &index,
                               Wt::WFlags< Wt::ViewItemRenderFlag > flags ) const override;

  //If the editor is closed because of blurring (another field gets selcted or
  //  something), than we dont want to save the edit results if the field is
  //  blank (this can happen if the user just clicks on the field to edit it,
  //  but doesnt actually type anything).  If the field is blank and the user
  //  presses enter, than we do want to save the result
  virtual void doCloseEditor( Wt::WWidget *editor, bool save, bool isBlurr ) const;

  virtual Wt::cpp17::any editState( Wt::WWidget *editor, const Wt::WModelIndex &index ) const override;
  virtual void setEditState( Wt::WWidget *editor, const Wt::WModelIndex &index, const Wt::cpp17::any &value ) const override;
  void setModelData( const Wt::cpp17::any &editState,
                     Wt::WAbstractItemModel *model,
                     const Wt::WModelIndex &index ) const;

  bool m_closeOnBlur;
  DelegateType m_delegateType;
  Wt::WSuggestionPopup *m_suggestionPopup;
};//class PhotopeakDelegate



class PeakIsotopeNameFilterModel : public  Wt::WAbstractItemModel
{
public:
  PeakIsotopeNameFilterModel( const std::shared_ptr<const PeakDef> &peak );
  virtual ~PeakIsotopeNameFilterModel();

  virtual Wt::WModelIndex index( int row, int column,
                                 const Wt::WModelIndex &parent = Wt::WModelIndex() ) const;

  virtual Wt::WModelIndex parent( const Wt::WModelIndex &index ) const;

  virtual int rowCount( const Wt::WModelIndex & parent = Wt::WModelIndex() ) const;
  virtual int columnCount( const Wt::WModelIndex & parent = Wt::WModelIndex() ) const;

  virtual Wt::cpp17::any data( const Wt::WModelIndex &index, Wt::ItemDataRole role = Wt::ItemDataRole::Display ) const;

  
  static Wt::WString displayText( const SandiaDecay::Nuclide *txt,
                                  double mean, PeakDef::SourceGammaType type,
                                  Wt::ItemDataRole role );
  static Wt::WString displayText( const SandiaDecay::Element *el,
                                  Wt::ItemDataRole role, double minHalfLife );
  
  //determineAndRemoveIsoLevel(...) looks for patterns such as 'Co60m', 'Co60meta',
  //  'Co 60 m', etc. to determine if the user is inputting a metts stable state.
  //  The function returns the iso level (right no just 0, 1, or 2), and
  //  removes the portion of the text indicating the meta level, from the input.
  static int determineAndRemoveIsoLevel( std::string &label );

  //All returned alpha strings will be lowercase
  //  See IsotopeNameFilterModel for a different implementation
  static void getAlphaAndNumericSubStrs( std::string label,
                                         std::vector<std::string> &alphastrs,
                                         std::vector<std::string> &numericstrs );

  //TODO: filter(...) is very poorly coded (it's a mess!) and probably quite
  //      inefficient - this should be cleaned up at some point.
  //      On my MacbookPro 2.3 GHz Intel Core i7 execution time was always
  //      less than 0.001 seconds wall time (debug compilation) on 20120607.
  //XXX - only takes into account PeakDef::CandidateNuclide::nuclide,
  //      and not PeakDef::CandidateNuclide::transition->parent
  void filter( const Wt::WString &text );
//  Wt::WFlags<Wt::ItemFlag> flags( const Wt::WModelIndex & index ) const;

  //setPeak(...): sets m_peak, and calls filter( m_filter ) - untested as of 20130509
  void setPeak( const std::shared_ptr<const PeakDef> &peak );

protected:
  const double m_minHalfLife; //seconds
  Wt::WString m_filter;
  std::shared_ptr<const PeakDef> m_peak;
  std::vector<Wt::WString> m_displayData, m_userData;
};//class PeakIsotopeNameFilterModel


#endif  //#ifndef( IsotopeSelectionAids_h )
