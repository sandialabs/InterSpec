#ifndef ShieldingSourceDisplay_h
#define ShieldingSourceDisplay_h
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

#include <map>
#include <mutex>
#include <future>
#include <functional>
#include <utility>
#include <string>
#include <vector>
#include <optional>

#if( INCLUDE_ANALYSIS_TEST_SUITE )
#include <tuple>

#include <boost/optional.hpp>
#endif

#include <Wt/WModelIndex.h>
#include <Wt/WContainerWidget.h>
#include <Wt/WAbstractItemModel.h>
#include <Wt/Core/observing_ptr.hpp>

#include "InterSpec/InterSpecUser.h"
#include "InterSpec/DetectorPeakResponse.h"
#include "InterSpec/ShieldingSourceFitPlot.h"
#include "InterSpec/ShieldingSourceFitCalc.h"

//Forward declarations
class PeakDef;
struct Material;
class PeakModel;
class AuxWindow;
class GroupBox;
class InjaLogDialog;
class ShieldingDiagramDialog;
class MaterialDB;
struct ColorTheme;
class PopupDivMenu;
class SwitchCheckbox;
class DetectorDisplay;
class PopupDivMenuItem;
#if( INCLUDE_ANALYSIS_TEST_SUITE )
class SpectrumViewerTester;
#endif

namespace SandiaDecay
{
  struct Nuclide;
  struct Element;
}//namespace SandiaDecay

//A Forward declaration
namespace rapidxml
{
  template<class Ch> class xml_node;
  template<class Ch> class xml_document;
}//namespace rapidxml

namespace Wt
{
  class WText;
  class WTimer;
  class WLabel;
  class WMenuItem;
  class WAnchor;
  class WResource;
  class WCheckBox;
  class WLineEdit;
  class WTreeView;
  class WComboBox;
  class WGridLayout;
  class WFileUpload;
  class WPushButton;
  class WSplitButton;
  class WSelectionBox;
  class WSuggestionPopup;
}//namespace Wt


namespace GammaInteractionCalc
{
  enum class GeometryType : int;
  enum class ModelSourceType : int;
  class ShieldingSourceChi2Fcn;
  struct SourceFitDef;
  struct PeakDetail;
  struct ShieldSourceConfig;
}//namespace GammaInteractionCalc

namespace ShieldSourcePullTrend
{
  struct TrendResult;
}//namespace ShieldSourcePullTrend

namespace CeeLoUtils{ struct McUseNeeds; }

class InterSpec;
class SourceFitModel;
class ShieldingSelect;
class NativeFloatSpinBox;
class ShieldingSourceDisplay;
class SourceFitNuclideDisplay;


/*
class ShieldingSourceConstraint : public Wt::WContainerWidget
{
public:
  enum Type
  {
    Undefined,
    ActivityToActivity,
    MassToMass,
    ShieldingThickness
  };//enum typedef


protected:
};//class ShieldingSourceConstraint : public Wt::WContainerWidget
*/







class SourceFitModel: public Wt::WAbstractItemModel
{
public:
  enum Columns
  {
    kIsotope, kFitActivity, kFitAge, kActivity, kAge, kIsotopeMass,
    kActivityUncertainty, kAgeUncertainty,
#if( INCLUDE_ANALYSIS_TEST_SUITE )
    kTruthActivity, kTruthActivityTolerance, kTruthAge, kTruthAgeTolerance,
#endif
    kNumColumns
  };//enum Columns


  //SourceFitModel constructor: the peakModel must be valid.
  //  'sameAgeIsotopes' specifies whether isotopes of the same element should be
  //  forced to have the same age.
  SourceFitModel( std::shared_ptr<PeakModel> peakModel,
                  const bool sameAgeIsotopes );
  virtual ~SourceFitModel();

  //numNuclides(): returns same as rowCount()
  int numNuclides() const;

  //row(...): get the row cooresponfding to the nuclide passed in.  Returns -1
  //  if the nuclide is not in this model, or is invalid
  int row( const SandiaDecay::Nuclide *nuclide ) const;

  //Accessor functions all taking row number according to currently sorted order
  //  All of the below will throw std::runtime_error if invald index.
  const SandiaDecay::Nuclide *nuclide( int nuc ) const;
  double activity( int nuc ) const;
  double activityUncert( int nuc ) const;
  
  /** Returns m_nuclides[nuc].fitActivity for point and trace sources, and always false for self-atten sources; note that
   this is different than data( {row,kFitActivity} ) which only returns a non-empty value for point sources..
   For trace sources if activity/volume is fixed (e.g., fit checkbox not checked), but volume is being fit, will return false.
   */
  bool fitActivity( int nuc ) const;
  
  //age(): returns SourceFitDef::age, which is marked age for this nuclide,
  //  which if there is a defining age nuclide set for this nuclide, you should
  //  get the age for that nuclide. See ageDefiningNuclide(...) for this case.
  double age( int nuc ) const;
  double ageUncert( int nuc ) const;

#if( INCLUDE_ANALYSIS_TEST_SUITE )
  boost::optional<double> truthActivity( int nuc ) const;
  boost::optional<double> truthActivityTolerance( int nuc ) const;
  boost::optional<double> truthAge( int nuc ) const;
  boost::optional<double> truthAgeTolerance( int nuc ) const;
#endif
  
  //fitAge(): returns SourceFitDef::fitAge, which is if it is marked to fit age
  //  for this nuclide, not if you should fit for the age of this nuclide since
  //  it may have another defining age nuclide that controlls the age, see
  //  ageDefiningNuclide(...) for this case
  bool fitAge( int nuc ) const;
  
  
  ShieldingSourceFitCalc::ModelSourceType sourceType( int nuc ) const;
  
  /** Returns true if a shielding determined source, or a trace source. */
  bool isVolumetricSource( int nuc ) const;
  
  int nuclideIndex( const SandiaDecay::Nuclide *nuc ) const;
 
  //setSharedAgeNuclide(): in order to make it so all isotopes of an element
  //  can be made to have the same age, we'll have it so one of the isotopes
  //  controls the age (and if it can be fit) for all of them in a nuclide.
  //The dependantNucs' age will be controlled by definingNuc.  Setting the definingNuc
  //  to NULL (or to same value as dependantNuc) will disable having another nuclide
  //  control this age.
  //If dependantNuc->atomicNumber != definingNuc->atomicNumber, an exception will
  //  be thrown
  void setSharedAgeNuclide( const SandiaDecay::Nuclide *dependantNuc,
                             const SandiaDecay::Nuclide *definingNuc );
  
  //ageDefiningNuclide(...): returns the nuclide that controlls the age for the
  //  passed in nuclide.  If the passed in nuclide does not have another nuclide
  //  that controls its age, it returns the same nuclide that was passed in.
  const SandiaDecay::Nuclide *ageDefiningNuclide( const SandiaDecay::Nuclide *dependantNuc ) const;
  bool ageIsSettable( const ShieldingSourceFitCalc::SourceFitDef &iso ) const;

  /** How well the peaks currently used for the fit determine the age that the nuclide at `row` defines
   (it, and the nuclides sharing its age).  Cheap enough to call while rendering. */
  AgeSensitivity::AgeConstraint ageConstraint( int row ) const;

  /** True if `row` defines its own age, the age can be set, and the peaks used can constrain it;
   i.e., if the option to fit age should be shown. */
  bool ageFitPossible( int row ) const;

  /** The lower limit of the fitted age of the nuclide at `row` (of its age-defining nuclide), if the
   last fit could only determine a lower limit. */
  std::optional<double> ageLowerLimit( int row ) const;

  /** Sets the photopeak clustering width (in peak sigmas) used to attribute lines to peaks when
   judging if the age can be fit; see `ShieldingSourceFitCalc::ShieldingSourceFitOptions::photopeak_cluster_sigma`. */
  void setPhotopeakClusterSigma( const double sigma );
  
  
  /** Sets the source type for a nuclide.
   Sources default to ShieldingSourceFitCalc::ModelSourceType::Point, which lets the user edit the activity and whether or not to fit the activity in the table.
   
   For ShieldingSourceFitCalc::ModelSourceType::Intrinsic or ShieldingSourceFitCalc::ModelSourceType::Trace the activity field in the table will become non-editable, and the option to
   fit this quantity will become non-visible, as the ShieldingSelect controls this option via fitting for thickness and/or trace activity.
   */
  void setSourceType( const SandiaDecay::Nuclide *nuc, ShieldingSourceFitCalc::ModelSourceType type );

  void peakModelRowsInsertedCallback( Wt::WModelIndex index,
                                      int firstRow, int lastRow );
  void peakModelRowsRemovedCallback( Wt::WModelIndex index,
                                     int firstRow, int lastRow );

  //peakModelDataChangedCallback(...): will throw std::runtime_error if
  //  firstRow != lastRow
  void peakModelDataChangedCallback( Wt::WModelIndex topLeft,
                                     Wt::WModelIndex bottomRight );
  void peakModelResetCallback();

  //insertPeak(...): Will not insert peak if isotope is already accounted for
  void insertPeak( const std::shared_ptr<const PeakDef> peak );

  //repopulateIsotopes(): go through and and sync this models isotopes with
  // its parent m_peakModel
  void repopulateIsotopes();

  //setUseSameAgeForIsotopes(...): sets whether isotopes of an element should
  //  all share the same age
  void setUseSameAgeForIsotopes( bool useSame );
  
  /** Makes the isotopes of each element share the age of the youngest; an element whose isotopes already share an age is
   left as it is.  Done when the option is turned on with `setUseSameAgeForIsotopes(...)`, so only needed if the sources
   were set to have separate ages after that. */
  void shareAgesOfIsotopes();
  
  //index(...): a shorthand method of getting an index for a specfici nuclide.
  //  Returns invalid index if nuclide passed in is not in this model
  Wt::WModelIndex index( const SandiaDecay::Nuclide *n, Columns column ) const;

  //index(...): a shorthand method of getting an index for a specfici nuclide.
  //  Returns invalid index if nuclide passed in is not in this model
  Wt::WModelIndex index( const std::string &nuclide, Columns column ) const;

  //Functions defined Wt::WAbstractItemModel that this class customizes
  virtual int columnCount( const Wt::WModelIndex &p = Wt::WModelIndex() ) const;
  virtual int rowCount( const Wt::WModelIndex &p = Wt::WModelIndex() ) const;
  virtual Wt::WFlags<Wt::ItemFlag> flags( const Wt::WModelIndex &index ) const;
  virtual Wt::WModelIndex parent( const Wt::WModelIndex &index ) const;
  virtual Wt::cpp17::any data( const Wt::WModelIndex &index,
                           Wt::ItemDataRole role = Wt::ItemDataRole::Display ) const;
  Wt::cpp17::any headerData( int section,
                         Wt::Orientation orientation,
                         Wt::ItemDataRole role = Wt::ItemDataRole::Display ) const;
  virtual Wt::WModelIndex index( int row, int column,
                      const Wt::WModelIndex &parent = Wt::WModelIndex() ) const;

  //setData(...) note that if activity or age is set, then the associated
  //  uncertainty for that quantity will be reset as well.
  virtual bool setData( const Wt::WModelIndex &index,
                        const Wt::cpp17::any &value,
                        Wt::ItemDataRole role = Wt::ItemDataRole::Edit );
  virtual void sort( int column, Wt::SortOrder order = Wt::SortOrder::Ascending );


  //compare(...): function to compare SourceFitDef according to relevant Column;
  //  functions similar to operator<
  static bool compare( const ShieldingSourceFitCalc::SourceFitDef &lhs,
                      const ShieldingSourceFitCalc::SourceFitDef &rhs,
                       Columns sortColumn, Wt::SortOrder order );

  void displayUnitsChanged( bool displayBq );

  /** Whether activities are currently displayed in curies (true) or becquerel (false).
   Used by the custom nuclide-card display to format derived quantities consistently. */
  bool displayCuries() const{ return m_displayCuries; }

  const std::vector<ShieldingSourceFitCalc::SourceFitDef> &underlyingData() const;
  
  void setUnderlyingData( const std::vector<ShieldingSourceFitCalc::SourceFitDef> &data );
  
  /** Set the DetectorPeakResponse::EffGeometryType, so correct label for activity can be shown.
   */
  void setDetectorType( const DetectorPeakResponse::EffGeometryType det_type );
  DetectorPeakResponse::EffGeometryType detType() const;
  
protected:
  /** Emits `dataChanged()` for the age columns of all rows; call when the peaks used change, as that
   can change whether the age can be fit. */
  void emitAgeColumnsChanged();

  /** Removes a nuclide; if it defined the age of others, one of those takes over the shared age. */
  void removeNuclideRow( const int row );

  Wt::SortOrder m_sortOrder;
  Columns m_sortColumn;
  bool m_displayCuries;
  std::shared_ptr<PeakModel> m_peakModel;
  std::vector<ShieldingSourceFitCalc::SourceFitDef> m_nuclides;
  bool m_sameAgeForIsotopes;
  DetectorPeakResponse::EffGeometryType m_det_type;
  double m_photopeak_cluster_sigma;
  
  //m_previousResults: when a isotope gets removed from this model, we'll cache
  //  its current value, since it will often times get added again and be
  //  intended to be the same value
  std::map<const SandiaDecay::Nuclide *, ShieldingSourceFitCalc::SourceFitDef> m_previousResults;
  
  friend class ShieldingSourceDisplay;
};//class SourceFitModel


class ShieldingSourceDisplay : public Wt::WContainerWidget
{
public:
  ShieldingSourceDisplay( std::shared_ptr<PeakModel> peakModel,
                          InterSpec *specViewer );
  
  /** The widest #createWindow will open the window at, in pixels.

   Only the initial size is capped; the user can still resize the window wider.  On a wide monitor
   the previous purely proportional size stranded the tool's content across the dialog.
   */
  static const double sm_maxInitialWindowWidth;

  /** Creates a AuxWindow with a ShieldingSourceDisplay in it.
   
   @returns the created ShieldingSourceDisplay and AuxWindow. If for some reason there was an issue
   making the widgets, the returned pair will be nullptr's (and also an error message will be
   displayed to the user).
   */
  static std::pair<ShieldingSourceDisplay *,AuxWindow *> createWindow( InterSpec *viewer  );
  
  virtual ~ShieldingSourceDisplay() noexcept(true);

#if( INCLUDE_ANALYSIS_TEST_SUITE )
  /** Creates a window that lets you enter truth-values and tolerances for all the quantities
   currently marked to be fit for.
   */
  void showInputTruthValuesWindow();
  
  /** Sets activitities to like 1mCi, and thicknesses to 1 cm, so this was test fits wont be
   starting at an already correct value.
   */
  void setFitQuantitiesToDefaultValues();
  
  /** Returns <num values specified, num fit values, is valid> */
  std::tuple<int,int,bool> numTruthValuesForFitValues();

  /** Tests the current values, for all quantities being fit for, against truth-level values.
   
   @returns <IfTestSuccesful,NumCorrect,NumTested,TextInfoLines>
   */
  std::tuple<bool,int,int,std::vector<std::string>> testCurrentFitAgainstTruth();
#endif
  
  //add generic shielding
  void addGenericShielding();
  
  /** Creates a new shielding, and hooks up all the necessary signals.
   
   @param before If nullptr, the shielding will be added after the last ShieldingSelect; if non-null, the new ShieldingSelect will be added
                before the specified ShieldingSelect.
   @param addUndoRedo If true, an undo/redo point will be added.
  */
  ShieldingSelect *addShielding( ShieldingSelect *before, const bool addUndoRedo );
  
  //doAddShielding(), doAddShieldingBefore(), doAddShieldingAfter:
  //  convience functions that calls addShielding(...) appropriately.
  void doAddShielding();
  void doAddShieldingBefore( ShieldingSelect *select );
  void doAddShieldingAfter( ShieldingSelect *select );
  size_t numberShieldings() const;
  
  void removeShielding( ShieldingSelect *select );
  void materialModifiedCallback( ShieldingSelect *select );
  void materialChangedCallback( ShieldingSelect *select );
  void updateActivityOfShieldingIsotope( ShieldingSelect *select,
                                         const SandiaDecay::Nuclide *nuc );
  void isotopeIsBecomingVolumetricSourceCallback( ShieldingSelect *select,
                                           const SandiaDecay::Nuclide *nuc,
                                           const ShieldingSourceFitCalc::ModelSourceType type );
  void isotopeRemovedAsVolumetricSourceCallback( ShieldingSelect *select,
                                             const SandiaDecay::Nuclide *nuc,
                                             const ShieldingSourceFitCalc::ModelSourceType type );
  
  /** Function called whenever a ShieldingSelect is changed by the user.
   
   This function is not called when values are changed programmatically (e.g., as a side-effect of another setting being changed).
   
   Storing the XML for the ShieldingSelect, as apposed to the whole ShieldingSourceDisplay, takes up only about 3% as much
   memmory, but at the cost of not currently getting things exactly right for trace and self-atten sources.
   
   @param select The ShieldingSelect that was changed.
   @param prev_state The XML representation of the ShieldingSelect before it was changed.
   @param current_state The XML representation of the updated ShieldingSelect state.
   */
  void handleShieldingUndoRedoPoint( const ShieldingSelect * const select,
                                    const std::shared_ptr<const std::string> &prev_state,
                                    const std::shared_ptr<const std::string> &current_state );
  
  /** Performs the actual fit of shielding, activities, and ages;
   called when user clicks "Perform Model Fit" button.
   
   @param fitInBackground If true, the fit is performed in the background, and function will return
          immediately (i.e., before fit is performed).  If false, function will not return until
          fit is finished (i.e., blocking).
   @returns A pointer to the fitting results; will be nullptr if fit was not started.  Note that
            if fitting is being performed in the background, the returned object will be updated as
            fitting is being performed (use m_mutex to ensure safe access).
   */
  std::shared_ptr<ShieldingSourceFitCalc::ModelFitResults> doModelFit( const bool fitInBackground,
                                                                      const bool checkForMissingBackPeaks,
                                                                      const bool autoTriggered = false );

  /** The message showing above the "Perform Model Fit" button, such as why #doModelFit did not start a fit; empty if none. */
  Wt::WString fitMessage() const;

  /** Returns whether "live"/auto-fit mode is enabled (the app-level AutoActShieldFit preference). */
  bool autoFitEnabled() const;

  /** Single entry point called whenever the user changes something that affects the fit result.
   In auto mode it (re)starts the debounced auto-fit; in manual mode it flags the fit button as
   needing an update. */
  void markModelChanged();

  /** Debounce-timer slot: cancels any in-flight fit and launches a fresh auto-triggered fit. */
  void startAutoFit();

  /** Updates the fit split-button's text/style for the current mode + fit state (manual
   "Perform Model Fit"/needs-update, or auto "Up to date"/"Updating…"). */
  void updateFitButtonState();

  /** Reacts to the AutoActShieldFit preference changing (menu selection or elsewhere). */
  void handleAutoFitPrefChanged( bool enabled );

  /** Cancels the current model fit happening */
  void cancelModelFit();
  
  /** Cancels the current model fit happening, and will make it so the `gui_updater` argument of
   `ShieldingSourceFitCalc::fit_model` will not be called, but the GUI will be put back into
   a state that the user can use it.
   
   This method is intended for the undo/redo mechanism, in case a user hits undo while a fit is happening.
   */
  void cancelModelFitWithNoUpdate();
  
  /** Function that must be called from within the main Wt event loop thread,
   that updates the GUI with the fit progress.
   */
  void updateGuiWithModelFitProgress( std::shared_ptr<ShieldingSourceFitCalc::ModelFitProgress> progress );
  
  /** Function that must be called from within the main Wt event loop thread,
      that updates the GUI with the fit results.
   */
  void updateGuiWithModelFitResults( std::shared_ptr<ShieldingSourceFitCalc::ModelFitResults> results );

  /** Writes the best-so-far values of the running fit (sources, fit dimensions, trace activities, and
   the chi chart) into the GUI, styled as in-progress.  Remembers what they replaced (see
   #m_provisional), so #restorePreFitValues can put it back.
   */
  void showProvisionalFitValues( const std::shared_ptr<const ShieldingSourceFitCalc::ModelFitResults> &prov );

  /** Puts back the values #showProvisionalFitValues replaced - each only if it still shows the value
   written, so user edits survive - and removes the in-progress styling.  Called before any fit
   result is applied, and before a new fit reads the GUI, so in-progress values never become fit
   inputs or undo states.  No-op if none are shown.
   */
  void restorePreFitValues();

  /** The user clicked, typed or focused in the tool (not the chi chart) while in-progress values were
   shown: puts the original values back, and shows no more for this fit, so the edit and its undo
   step see real values.  The fit keeps running, and its results are applied as usual.
   */
  void stopProvisionalDisplay();
  
  //initialSizeHint(...) gives the initial hint about the size so which widgets
  //  should be shown can be decided on.  Furthermore, calling this function
  //  resets m_nResizeSinceHint, so that the next 4 calls to
  //  layoutSizeChanged(...) will be ignored, since this is how many times this
  //  function typically gets called when creating an AuxWindow with a
  //  ShieldingSourceDisplay as its main widget.
  void initialSizeHint( int width, int height );
  
  void handleUserDistanceChange();

  /** Handles the user changing one of the source off-axis offset fields; validates
   (offsets may be negative), adds an undo/redo step, and updates the chi2 chart.
   */
  void handleUserOffsetChange();

  /** Handles the user toggling the "Offset" checkbox: shows/hides the offset
   input row(s), adds an undo/redo step, and updates the chi2 chart.
   */
  void handleOffsetCheckChange();

  /** Description of one offset input field for a given geometry: the label and
   tool-tip to show.  Returned in display order; entry 0 corresponds to
   #m_offsetEdit1 (source_offsets[0]) and entry 1 to #m_offsetEdit2 (source_offsets[1]).
   */
  struct OffsetFieldSpec
  {
    Wt::WString label;     //!< label text (already localized)
    const char *toolTip;   //!< i18n key for the tool-tip
  };

  /** Returns the 1 or 2 offset fields used for `geom`, in display (and slot) order:
   Spherical -> {Offset}; CylinderEndOn -> {Radial}; CylinderSideOn -> {Radial, Axial};
   Rectangular -> {Width, Height}.  A 1-element result means source_offsets[1] is unused.
   */
  std::vector<OffsetFieldSpec> offsetFieldsForGeometry( GammaInteractionCalc::GeometryType geom ) const;

  /** Sets the per-geometry labels/tool-tips on the offset edits and shows/hides
   the offset checkbox and row(s) according to fixed-geometry, the checkbox state,
   and the current geometry's field count.  The single place offset visibility is set.
   */
  void updateOffsetVisibility();

  /** The current source off-axis offsets, parsed from the GUI, in the
   source_offsets[2] convention (dx==source_offsets[0], dy==source_offsets[1]).
   Returns {0,0} when the offset checkbox is unchecked or geometry is fixed.
   For 1-field geometries the unused slot is zero.
   */
  void sourceOffsets( double &dx, double &dy ) const;

  GammaInteractionCalc::GeometryType geometry() const;
  void handleGeometryTypeChange();
  
  //checkAndWarnZeroMassFraction(): makes sure the user hasnt asked to use
  //  a shielding as a source, but specified a zero mass fraction.  Throws
  //  std::exception on error, with a message approprtiate for output to user.
  void checkAndWarnZeroMassFraction();
  
  /** Called when doing a model fit, the geometry changes, or when updating the Chi2 chart due to dimension or
   shielding/material changes (this update happens during the `Wt::render(...)` call), to make sure radius of
   outer shielding is less than the detector distance, and other characteristics of the shielding are consistent with the
   model.
   This function also updates the fit model activities of for volumetric sources.
   
   Note: this function should only be called when the whole GUI state is completely setup.
   For example, if you first set shielding thicknesses, then call this function, then set detector distance, you
   could have caused the shielding thicknesses to have been changed based on the old detector distances.
   This also applies to other properties like which thicknesses are allowed to be fit.
   */
  void checkDistanceAndThicknessConsistent();

  /** Checks to see if fitting for more than one atomic number of generic shielding.
   TODO: Could probably tighten things up a bit to avoid degeneracies
   */
  void checkForMultipleGenericMaterials();
  
  void handleShieldingChange();
  
  void handleDetectorChanged( std::shared_ptr<DetectorPeakResponse> new_det );

  void updateChi2Chart();

  /** Callback for when the user toggles between Chi and Mult display modes in the chart */
  void handleChi2ChartDisplayModeChanged( bool showChi );

  /** Callback for when the user clicks a data point in the chart; toggles whether the peak with
   that mean is used in the fit (see SHIELD_SOURCE_FIT_SHOW_UNUSED_SRC_PEAKS).
   */
  void handleChi2ChartPeakClicked( const double peak_mean );
  
  /** Kind of message shown in the dedicated inline message area (#m_fitMessage). */
  enum class FitMsgType{ None, Info, Warning, Error };

  /** Shows a message in the dedicated inline area above "Perform Model Fit"
   (replaces toast-style notifications for this tool).  Passing FitMsgType::None
   or an empty message hides the area. */
  void setFitMessage( const Wt::WString &msg, const FitMsgType type );

  /** Convenience: hides the inline message area. */
  void clearFitMessage();

  void showCalcLog();
  void closeCalcLogWindow();

  void showShieldSourceDiagram();
  void closeShieldSourceDiagram();
  void handleShieldSourceDiagramClosed();

  /** Answers the diagram's request for integration lines at `energy` (keV; <= 0 for the default),
   from a fit function built for the current model. */
  void handleDiagramLinesRequested( const double energy );
  
  /** Returns the inner ShieldingSelect of the one passed in; e.g., returns the ShieldingSelect that is contained by the one passed in.
   
   Returns nullptr if the inner-most shielding.
   
   Will throw exception if the ShieldingSelect is not a valid pointer owned by this ShieldingSourceDisplay.
   */
  const ShieldingSelect *innerShielding( const ShieldingSelect * const select ) const;
  
  
  struct ShieldingSourceDisplayState
  {
    struct Peak
    {
      bool use;
      std::string nuclideSymbol;
      double energy;

      bool operator==( const Peak &rhs ) const;
    };
    
    struct Chi2EvalPoint
    {
      double energy;
      double chi;
      double scale;
      std::string colorCss;
      double scaleUncert;

      bool operator==( const Chi2EvalPoint &rhs ) const;
    };
    
    struct Chi2Elements
    {
      double chi2;
      unsigned int numParametersFit;
      std::vector<Chi2EvalPoint> evalPoints;

      bool operator==( const Chi2Elements &rhs ) const;
    };
    
    int versionMajor;
    int versionMinor;
    bool showChiOnChart;
    std::shared_ptr<const GammaInteractionCalc::ShieldSourceConfig> config;
    std::vector<Peak> peaks;
    std::optional<Chi2Elements> chi2Elements;
    
    ShieldingSourceDisplayState();
    ::rapidxml::xml_node<char> *serialize( ::rapidxml::xml_node<char> *parent_node ) const;
    void deSerialize( const ::rapidxml::xml_node<char> *base_node );

    /** Creates the state representing the results of a model fit, so it can be serialized to XML,
     and for example stored into a `SpecMeas` using `SpecMeas::setToolState(...)`, all
     without needing a GUI (e.g., from batch analysis).

     The fitted values (activities, ages, shielding dimensions, mass fractions) become the models
     current values - i.e., equivalent to what the GUI holds after `updateGuiWithModelFitResults(...)`,
     and then serializes.  Note that shielding dimension uncertainties are not represented in the
     XML, although activity and age uncertainties are - see `SourceFitDef::serialize(...)`.
     */
    static ShieldingSourceDisplayState fromFitResults( const ShieldingSourceFitCalc::ModelFitResults &results );

    bool operator==( const ShieldingSourceDisplayState &rhs ) const;
  };
  
  //serialize(): creates (and returns) a node "ShieldingSourceFit" under
  //  'parent' which contains the XML for this object.
  ::rapidxml::xml_node<char> *serialize( ::rapidxml::xml_node<char> *parent, const bool include_chi2 = true );
  
  /** Returns the ShieldingSourceDisplayState object directly.

   \param include_chi2 Whether to fill in `ShieldingSourceDisplayState::chi2Elements`, from the chart.
          They are filled in only when the chart shows the model as it is now - not while its
          evaluation is running, for example - as computing them here would build the chi2 function
          on the calling thread (seconds, for some models with cascade summing).  They are
          informational only (#deSerialize does not use them), so undo/redo states, and other callers
          that only want the model, leave them out.
   */
  ShieldingSourceDisplayState serialize( const bool include_chi2 = true );
  
  /** Options for deserializing from state. */
  enum DeserializeOptions
  {
    /** The `ShieldingSourceDisplayState` has a list of peaks that was used when the state was created, however, if you are working on
     a different spectrum than the state was created with, your peaks may not be marked the same, so specifying this option will cause the
     `deSerializePeaksToUse(...)` function to be called during deserialization, which will try to set the peaks to be the same as the
     `ShieldingSourceDisplayState` specifies.
     
     Note InterSpec v1.0.13 and before always used this option - now it is only used when loading state that is loaded via a XML file or the DB.
     */
    UpdatePeaksUseForFittingFromState
  };//enum DeserializeOptions
  
  //deSerialize(): takes in a "ShieldingSourceFit" node and sets the state of
  //  this object to match the XML.
  //Throws when it runs into an unexpected situation, or invalid parent_node
  void deSerialize( const ::rapidxml::xml_node<char> *parent_node, const Wt::WFlags<DeserializeOptions> &flags );
  
  //deSerialize(): takes in a ShieldingSourceDisplayState object and sets the state of
  //  this object to match it.
  void deSerialize( const ShieldingSourceDisplayState &state, const Wt::WFlags<DeserializeOptions> &flags );
  
  //some helper functions for deserialization:
  void deSerializePeaksToUse( const std::vector<ShieldingSourceDisplayState::Peak> &peaks );
  void deSerializeSourcesToFitFor( const std::vector<ShieldingSourceFitCalc::SourceFitDef> &sources );
  void deSerializeShieldings( const std::vector<ShieldingSourceFitCalc::ShieldingInfo> &shieldings );
  
  /** Puts back what the sources were before their shieldings were set from a saved state.
   
   Setting the shieldings does what is wanted when the user changes one: activities are calculated from the dimensions, and their
   uncertainties are removed.  It also can briefly make a trace source of a nuclide that is not one.
   */
  void restoreSourceValues( const std::vector<ShieldingSourceFitCalc::SourceFitDef> &sources );
  
  void startModelUpload();

  /** Lists the setups the footer "Preset" menu offers - the user's own (`act_shield_setups/` in the
   user data folder), those from installed packages, and those saved in the database - and hides the
   menu when there are none.
   */
  void refreshPresets();

  /** Loads the setup chosen in the "Preset" menu (an undo/redo step). */
  void presetSelected();

  /** Asks for a name, and saves the current setup as `<user data>/act_shield_setups/<name>.act.shield.xml`. */
  void startSavePreset();

  /** Writes the current setup to a preset file; asks first (when `overwrite` is false) if one of that
   name exists.
   */
  void savePreset( const std::string &name, const bool overwrite );

  /** Loads a setup from an XML file, as an upload does; an undo/redo step.  On error the setup is
   left as it was, and the user told.  Returns success.
   */
  bool loadModelFromFile( const std::string &path, const std::string &undo_label );
  void modelUploadError( const ::int64_t size_tried );
  void finishModelUpload( Wt::WFileUpload *upload );
  void closeModelUploadWindow();
  
#if( USE_DB_TO_STORE_SPECTRA )
  void startSaveModelToDatabase( bool promptNewTitleOnExistingEntry );
  void closeSaveModelToDatabaseWindow();
  
  //finishSaveModelToDatabase(...): Wont throw exception, and instead returns
  //  the success status.
  //  Will set m_modelInDb to the result.  If saving fails, m_modelInDb still
  //  is the entry that was stored before, unchanged, so trying again does not
  //  add another one; it is NULL if there was none, or it is gone.
  bool finishSaveModelToDatabase( const Wt::WString &name,
                                  const Wt::WString &desc );
  void finishGuiSaveModelToDatabase( Wt::WLineEdit *name_edit,
                                  Wt::WLineEdit *desc_edit );
  void saveCloneModelToDatabase();
  
  /** Sets #m_modelInDb, the database entry that saving the setup changes; if NULL, saving stores a new entry. */
  void setModelInDb( const Wt::Dbo::ptr<ShieldingSourceModel> &entry );
  
  //saveModelIfAlreadyInDatabase(...): wont throw, but may silently fail
  void saveModelIfAlreadyInDatabase();
#endif //#if( USE_DB_TO_STORE_SPECTRA )
  
  std::string defaultModelName() const;
  std::string defaultModelDescription() const;
  
#if( USE_DB_TO_STORE_SPECTRA )
  void startBrowseDatabaseModels();
  void closeBrowseDatabaseModelsWindow();
  void finishLoadModelFromDatabase( Wt::WSelectionBox *selected,
                                    Wt::WSelectionBox *other_select );
  
  //loadModelFromDb(...):  deserializes the model passed in.
  //  Will not throw, but may fail to load the passed in entry, in which
  //  case it will attempt to not make any changes (although not strictly
  //  garunteed) to current model, and inform user of the error and return
  //  the state of loading the passed in entry.
  bool loadModelFromDb( Wt::Dbo::ptr<ShieldingSourceModel> entry );
  
  void removeModelFromDb( Wt::WSelectionBox *selec1,
                          Wt::WSelectionBox *selec2 );
  
  //modelInDb(): will resave m_modelInDb (if valid) and return it.  Otherwise
  //  if m_modelInDb is not valid, and it appears the current model is
  //  non-empty, the current model will be saved (with default name/description)
  //  and returned.
  //  Shouldnt throw.
  Wt::Dbo::ptr<ShieldingSourceModel> modelInDb();
#endif //#if( USE_DB_TO_STORE_SPECTRA )
  
  //reset(): removes all shielding and sources; removes all peaks from fit
  void reset( const bool set_use_peaks_false );

  /** Resets per-foreground transient state (e.g., the background-peak check), for when a new
   foreground file is loaded.
   */
  void newForegroundSet();
  
  /** Returns if the user has changed the model (an edit, an explicit fit, or loading a
   model/preset) since #markStateSaved was last called.  Automatic fits, and peaks changing because
   other sample numbers are displayed, do not count.

   Used so the model is only saved to the foreground `SpecMeas`, for the displayed sample numbers,
   when the user actually did something with it; see `InterSpec::saveShieldingSourceModelToForegroundSpecMeas()`.
   */
  bool stateNeedsSaving() const;

  /** Marks the current model as saved to (or just loaded from) the foreground `SpecMeas`. */
  void markStateSaved();
  
  //addSourceIsotopesToShieldings(): called _after_ an isotope is added to
  //  m_sourceModel
  void addSourceIsotopesToShieldings( Wt::WModelIndex,
                                      int firstRow, int lastRow );

  //removeSourceIsotopesFromShieldings(): called _before_ the isotopes is
  //  removed from m_sourceModel
  void removeSourceIsotopesFromShieldings( Wt::WModelIndex,
                                           int firstRow, int lastRow );

  void multiNucsPerPeakChanged();
  void clusterWidthChanged();
  void attenuateForAirChanged();
  void backgroundPeakSubChanged();

  /** Checks if background spectrum is missing peaks at energies where
   foreground fit-peaks exist but auto-search suggests real background peaks.
   Shows a dialog if missing peaks are found - see
   PeakSearchGuiUtils::prompt_to_add_missing_background_peaks.

   @param triggeredFromFit If true, the model fit should proceed after dialog
          interaction completes.
   @returns true if a dialog was shown (caller should not proceed), false
            if no missing peaks found (caller can continue).
   */
  bool checkForMissingBackgroundPeaks( const bool triggeredFromFit );
  
  void setSkipBackgroundPeakCheckAndOrDoFit( const std::optional<bool> setSkip, const std::optional<bool> diFit );

  void sameIsotopesAgeChanged();
  void decayCorrectChanged();
  /** Handler for the detector-efficiency-uncertainty method combo (None / ErrorPropagation /
   Likelihood); records undo/redo and refits the chart. */
  void drfUncertMethodChanged();
  /** Handler for the "include assumed" efficiency-uncertainty checkbox; records undo/redo and refits
   the chart. */
  void drfUncertAssumedChanged();
  void correctForCascadeChanged();

  /** Handler for the volumetric-efficiency method combo; records undo/redo and refits the chart. */
  void volEffMethodChanged();

  /** Handler for the random-summing row (checkbox, resolving time, "fit"): reads the widgets into
   #m_randomSumSpec, records undo/redo, and re-fits the chart. */
  void randomSumInputChanged();

  /** Sets #m_randomSumSpec and the random-summing widgets to `spec`; does not add an undo/redo step. */
  void setRandomSumSpec( const ShieldingSourceFitCalc::RandomSumSpec &spec );

  /** Updates the random-summing row: which widgets are enabled, the status text (how many sum peaks
   are marked for the fit, or the fit result), and whether to offer marking likely sum peaks. */
  void updateRandomSumDisplay();

  /** Marks the peaks SumPeakUtils::find_sum_peaks finds, among those with no source, as sum peaks;
   with undo/redo. */
  void assignSumPeaks();

  /** Handler for the "Back decay" checkbox and value entry: reads the widgets into #m_backDecaySpec,
   records undo/redo, and updates the shown back-decay values.  Does not re-fit, as back-decay does
   not affect the fit. */
  void backDecayInputChanged();

  /** Handler for the back-decay mode combo; converts the entered value to the new mode when it can
   (e.g., a duration to the date/time it corresponds to), then as #backDecayInputChanged. */
  void backDecayModeChanged();

  /** Sets #m_backDecaySpec and the back-decay widgets to `spec`, and updates what is shown; does
   not add an undo/redo step. */
  void setBackDecaySpec( const ShieldingSourceFitCalc::BackDecaySpec &spec );

  /** Updates the back-decay widgets visibility and status text, the nuclide cards act(T_ref), and
   the back-decay results of #m_lastFitResults (so the calc log reflects the current setting). */
  void updateBackDecayDisplay();

  /** Back-decay results for the sources as currently in the model (so they reflect manual edits);
   nullptr when back-decay is not enabled, or the entered value is not valid. */
  std::shared_ptr<const ShieldingSourceFitCalc::BackDecayResults> currentBackDecayResults() const;

  /** A back-decay duration as (localized) text, e.g. "3.5 d" - without the trailing zeros
   PhysicalUnitsLocalized::printToBestTimeUnits pads to its number of decimals. */
  static std::string backDecayDurationText( const double duration );

  /** Enables the volumetric-efficiency method combo only when a volumetric (trace / self-attenuating)
   source exists and the DRF is not fixed-geometry; enables the MC / EFFTRAN items per-DRF, and sets
   the status text to the resolved active method.  Called on detector / geometry / source changes. */
  void updateVolEffMethodAvailability();

  /** Sets #m_volEffMethodCombo to a VolumetricEffMethod index, listing the on-demand
   "Imported efficiency grid" item first if needed (undo/redo and state restore). */
  void setVolEffMethodIndex( const int index );

  /** Updates the detector-efficiency-uncertainty row against the current DRF and distance (via
   DrfModifyCalc::uncertSummary): shows the "include assumed" checkbox only when what the DRF reports
   is assumed, and sets the status text to what the fit will use.  On the first invocation, if the DRF has no uncertainty, defaults
   the selection to `None` (see #m_drfUncertMethodDefaultApplied).  Called from #updateChi2Chart and
   on state restore. */
  void updateDrfUncertMethodAvailability();

  /** "Create MC Eff" (link beside the "Shielding" caption): runs CeeLo over the current scene
   (worker thread) and switches to the resulting fixed-geometry DRF, which
   embeds the scene (displayed read-only afterwards).  Only available when no
   shielding dimension is being fit and the DRF has a CeeLo detector model.
   */
  void computeFixedGeomDrfRequested();
  void updateFixedGeomMcAvailability();

  /** Why "Create MC Eff" can't run right now (the link is then hidden), as an i18n key; empty if it can.
   The single rule both #updateFixedGeomMcAvailability and #computeFixedGeomDrfRequested use. */
  std::string fixedGeomMcBlockReason() const;

  /** Enables/disables the cascade-summing checkbox: enabled when the DRF has
   usable total-efficiency info AND the predicted maximum summing magnitude
   (solid angle x total intrinsic efficiency) is at least ~0.3% (always
   enabled for fixed-geometry DRFs with the info).  Disabling unchecks it.
   Called on detector / distance / geometry changes.
   */
  void updateCascadeAvailability();
  void showGraphicTypeChanged();
  

  std::pair<std::shared_ptr<GammaInteractionCalc::ShieldingSourceChi2Fcn>,
            ShieldingSourceFitCalc::FitParameters> shieldingFitnessFcn();

  /** Reads the model as the GUI has it (so call on the session thread), and returns a function that
   builds the chi2 function for it - #shieldingFitnessFcn is the two together.  Building can take
   seconds (the cascade-summing scatter correction for a dense source), so the returned function is
   for a worker thread; it does not touch this widget.  Throws as #shieldingFitnessFcn does for what
   it can tell from the GUI (e.g., no peaks, an unparsable distance).
   */
  std::function<std::pair<std::shared_ptr<GammaInteractionCalc::ShieldingSourceChi2Fcn>,
                          ShieldingSourceFitCalc::FitParameters>()> shieldingFitnessFcnBuilder();
  

  //toggle checkbox/chart
  void toggleUseAll(Wt::WCheckBox* button);
  void updateAllPeaksCheckBox(  Wt::WCheckBox *but);
    
  virtual void render( Wt::WFlags<Wt::RenderFlag> flags ) override;

  
  SourceFitModel *sourceFitModel();
  
  ShieldingSourceFitCalc::ShieldingSourceFitOptions fitOptions() const;

  /** What the fit, as currently entered, asks of the detector's Monte-Carlo characterization
   (GammaInteractionCalc::detector_use_needs, from the distance, offsets and material shieldings):
   so the Detector Response Modify dialog can offer what the detector lacks.  Total efficiency when
   correcting for cascade summing.  No needs for a fixed geometry or a distance that does not parse.
   */
  CeeLoUtils::McUseNeeds detectorUseNeeds() const;
protected:
  /** Sets the widget state for a fit that is starting (shows progress/cancel, sets the fit
   button to its "Updating…" state).  When `autoTriggered` is false (manual fit) the rest of
   the UI is disabled; when true (auto/live fit) the UI stays interactive so the user can keep
   editing (which will cancel-and-relaunch the fit). */
  void setWidgetStateForFitStarting( const bool autoTriggered );
  
  /** Undoes the changes from #setWidgetStateForFitStarting */
  void setWidgetStateForFitBeingDone();
  
  /** If results are passed in, and they are final, will use those to set the peak chart information and such, 
   or else evaluates the model as entered - on a worker thread (#m_chartQueue), with the chart marked as
   calculating until it lands, so it never shows values for a model that is no longer entered.
   
   Does not take a lock on `results->m_mutex`, so if there is a chance anywhere else is using the results,
   take a lock on it before calling this function
   */
  void updateChi2ChartActual( std::shared_ptr<const ShieldingSourceFitCalc::ModelFitResults> results );

  /** Runs work on the server's thread pool one item at a time; see its definition. */
  class SerialWorkQueue;

  /** An evaluation of the model for the chart (#updateChi2ChartActual). */
  struct ChartEval;

  /** A fit launched by #doModelFit: shared with the fit's worker thread, which builds the fit's chi2
   function, so it can be cancelled before that function exists. */
  struct FitLaunch;

  /** Shows a finished chart evaluation, unless the chart has since been asked for something newer. */
  void chartEvalFinished( const std::shared_ptr<const ChartEval> &eval );

  /** Something other than an evaluation of the model as entered is going on the chart (fit results,
   in-progress fit values, nothing): an evaluation now running, or waiting, must not replace it. */
  void supersedeChartEval();

  /** The chart's evaluation, if it is of the model as it is now; else null. */
  std::shared_ptr<const ChartEval> currentChartEval() const;

  /** Updates the passive `m_trendTxt` from a pull-trend result; hides it when there is no
   conclusion (or when `from_completed_fit` is false, i.e. the model is stale / mid-edit and the
   interpretation would be misleading).  The reports get the same conclusion from
   `ModelFitResults::pull_trend`, via `BatchInfoLog::shield_src_fit_results_to_json(...)`.
   */
  void updateTrendMessage( const std::shared_ptr<const ShieldSourcePullTrend::TrendResult> &trend,
                           const bool from_completed_fit );

  virtual void layoutSizeChanged( int width, int height ) override;
  
protected:
  class Chi2Graphic;  //forward declaration

  bool m_chi2ChartNeedsUpdating;
  
  int m_width, m_height, m_nResizeSinceHint;

  /** If the user has changed the model since it was last saved to, or loaded from, the foreground
   `SpecMeas`; see #stateNeedsSaving.
   */
  bool m_stateNeedsSaving;

  std::shared_ptr<PeakModel> m_peakModel;       //the main model owned by m_specViewer; co-owned here
  InterSpec *m_specViewer;
  SourceFitModel *m_sourceModel;

  Wt::WTreeView *m_peakView;
  /** Custom per-nuclide card display (replaces the old MVC tree-view of m_sourceModel). */
  SourceFitNuclideDisplay *m_nuclideDisplay;

  DetectorDisplay *m_detectorDisplay;
  
  Wt::WLabel *m_distanceLabel;
  /** Is set after validating a user entered distance string.  If user entered
   *  string is invalid, then this value is used to go back to.
   */
  std::string m_prevDistStr;
  Wt::WLineEdit *m_distanceEdit;

  /** Off-axis source offsets - see #GammaInteractionCalc::ShieldSourceConfig::source_offsets.
   The whole offset row(s) are gated behind #m_useOffsetCheck; the number of edits
   shown and their labels depend on geometry (see #offsetFieldsForGeometry):
   Spherical/CylEndOn use only #m_offsetEdit1; CylSideOn/Rectangular use both.
   #m_offsetEdit1 and #m_offsetEdit2 always map to source_offsets[0] and [1]
   respectively, except the display order/labels are set per geometry.
   */
  Wt::WCheckBox *m_useOffsetCheck;
  Wt::WLabel *m_offsetLabel1;
  Wt::WLabel *m_offsetLabel2;
  std::string m_prevOffset1Str;
  std::string m_prevOffset2Str;
  Wt::WLineEdit *m_offsetEdit1;
  Wt::WLineEdit *m_offsetEdit2;

  /** "+" add-shielding button (always adds material; the user can toggle to generic).
   Replaces the old separate Material/Generic push-buttons. */
  Wt::WPushButton *m_addShieldingBtn;
  /** "Show Diagram" link in the shielding add-footer; only shown when there is >=1 shielding. */
  Wt::WPushButton *m_showDiagramBtn;

  Wt::WGridLayout *m_layout;

  /** Footer model import/export controls + the download resource they link to
   (replaces the old upper-right "..." menu's Import/Export items). */
  Wt::WPushButton *m_importModelBtn;
  Wt::WInteractWidget *m_exportModelBtn;  ///< a button, or on macOS/iOS an anchor (their web views need one to download)
  /** The XML model download resource (the concrete type is file-local in the .cpp, so it
   is held here as its Wt::WResource base; the footer "Export Model" link uses its url()). */
  Wt::WResource *m_xmlDownloadResource;

#if( USE_DB_TO_STORE_SPECTRA )
  /** Footer database button + menu (Open / Save / Clone): only where there is no user data folder
   for preset files (e.g., web deployments); elsewhere setups are saved as presets (#m_presetSelect).
   */
  Wt::WPushButton *m_dbButton;
  PopupDivMenu *m_dbMenu;
  PopupDivMenuItem *m_saveAsNewModelInDb;
#endif

  /** Footer "Save as preset..." button; null where there is no user data folder. */
  Wt::WPushButton *m_savePresetBtn;

  /** Footer "Preset" label + menu; hidden when there are no presets. */
  Wt::WContainerWidget *m_presetRow;
  Wt::WComboBox *m_presetSelect;

  /** What each #m_presetSelect entry loads (index 0 is the "choose" placeholder): a file, or a setup
   saved in the database (`dbId`; read until a database upgrade writes them out as files).
   */
  struct PresetChoice
  {
    std::string path;
    long long dbId = -1;
  };
  std::vector<PresetChoice> m_presetChoices;

  Wt::Dbo::ptr<ShieldingSourceModel> m_modelInDb;

  //m_shieldingSelects: contains objects of class ShieldingSelect
  Wt::WContainerWidget *m_shieldingSelects;

  Wt::WLabel *m_geometryLabel;
  GammaInteractionCalc::GeometryType m_prevGeometry;
  Wt::WComboBox *m_geometrySelect;

  Wt::WText *m_fixedGeometryTxt;
  
  Wt::WText *m_showChi2Text;
  ShieldingSourceFitPlot *m_chi2Plot;

  /** Passive text under the chart giving the pull-trend interpretation (too much/little
   shielding, wrong effective atomic number).  Hidden when there is no conclusion.
   */
  Wt::WText *m_trendTxt;


  Wt::WCheckBox  *m_multiIsoPerPeak;
  NativeFloatSpinBox *m_clusterWidth;
  Wt::WCheckBox  *m_attenForAir;
  Wt::WCheckBox  *m_backgroundPeakSub;
  Wt::WCheckBox  *m_sameIsotopesAge;
  Wt::WCheckBox  *m_decayCorrect;
  Wt::WCheckBox  *m_correctForCascade = nullptr;

  /** How the detector-efficiency uncertainty is used by the fit: None / ErrorPropagation (default) /
   Likelihood; index maps 1:1 onto ShieldingSourceFitCalc::DrfUncertaintyMethod.  Kept in its own row
   (#m_drfUncertMethodRow), always visible and enabled - #m_drfUncertStatus says what is used. */
  Wt::WComboBox *m_drfUncertMethodCombo = nullptr;

  /** ShieldingSourceFitOptions::drf_uncert_include_assumed; only shown for a DRF that states no
   efficiency uncertainty of its own, but reports an assumed one. */
  Wt::WCheckBox *m_drfUncertAssumedCb = nullptr;

  /** Says what efficiency uncertainty the fit will use - see #updateDrfUncertMethodAvailability. */
  Wt::WText *m_drfUncertStatus = nullptr;

  /** The row holding #m_drfUncertMethodCombo, #m_drfUncertAssumedCb and #m_drfUncertStatus. */
  Wt::WContainerWidget *m_drfUncertMethodRow = nullptr;

  /** The combo index before the most recent #drfUncertMethodChanged, for undo/redo. */
  int m_lastDrfUncertMethodIndex = 1;

  /** Set once #handleDetectorChanged has applied the first-load default (None when the initial DRF
   carries no efficiency uncertainty); guards against clobbering the user's selection on later DRF
   swaps. */
  bool m_drfUncertMethodDefaultApplied = false;

  /** Volumetric-source detector-efficiency method override (Auto / Monte Carlo / EFFTRAN /
   Flat-disk / Imported efficiency grid); the last is listed per-DRF by #updateVolEffMethodAvailability.  Maps to
   ShieldingSourceFitOptions::volumetric_eff_method. */
  Wt::WComboBox *m_volEffMethodCombo = nullptr;

  /** Shows the resolved active method for volumetric sources (e.g. "Auto -> EFFTRAN"); reflects
   what the fit will actually use, given the current DRF. */
  Wt::WText *m_volEffMethodStatus = nullptr;

  /** The combo index before the most recent #volEffMethodChanged, for undo/redo. */
  int m_lastVolEffMethodIndex = 0;

  /** The "Back decay" option row: enable checkbox, mode (duration before meas. or date/time), the
   value entry, and a status text saying what is wrong with the entered value (on phones, also what
   it means; on desktop the nuclides' footer shows that - see SourceFitNuclideDisplay). */
  Wt::WCheckBox *m_backDecayCb = nullptr;
  Wt::WComboBox *m_backDecayMode = nullptr;
  Wt::WLineEdit *m_backDecayEdit = nullptr;
  Wt::WText *m_backDecayStatus = nullptr;

  /** The back-decay option; the source of truth for #fitOptions.  Holds the last valid entered
   values, so an invalid entry does not lose them. */
  ShieldingSourceFitCalc::BackDecaySpec m_backDecaySpec;

  /** Non-empty when the value currently in #m_backDecayEdit could not be used; shown as the status. */
  Wt::WString m_backDecayInputError;

  /** The random-summing (pile-up) option row: enable checkbox, the resolving time (us), whether to
   fit it, a status text, and a button to mark likely sum peaks. */
  Wt::WCheckBox *m_randomSumCb = nullptr;
  Wt::WLineEdit *m_randomSumTimeEdit = nullptr;
  Wt::WCheckBox *m_randomSumFitCb = nullptr;
  Wt::WText *m_randomSumStatus = nullptr;
  Wt::WPushButton *m_randomSumAssignBtn = nullptr;

  /** The random-summing option; the source of truth for #fitOptions. */
  ShieldingSourceFitCalc::RandomSumSpec m_randomSumSpec;

  /** What the last fit found for random summing (e.g., "fit 0.62 +- 0.01 us, 1.0% loss"), shown in
   #m_randomSumStatus until the option is changed; empty if the last fit did not use it. */
  Wt::WString m_randomSumLastResultTxt;

  /** Set when the peaks change, so the random-summing row (whose likely-sum-peak search is not
   cheap) is updated once, at the next render, rather than on every peak-model signal. */
  bool m_randomSumDisplayNeedsUpdate = false;

  /** Whether random summing is on and a sum peak marked for the fit may be partly a cascade sum
   (see #updateRandomSumDisplay), which keeps cascade summing correction available. */
  bool m_randomSumCascadePeaks = false;

  Wt::WPushButton *m_fixedGeomMcBtn = nullptr;
  Wt::WText *m_fixedGeomLockedNote;

  /** The scene (MakeFixedGeomResponse::Setup XML) embedded in the current fixed-geometry DRF, or
   empty.  While set, no shielding layers are in #m_shieldingSelects (the scene is already in the
   DRF's curves; it is only summarized in #m_fixedGeomLockedNote), and switching to a non-fixed DRF
   restores the scene from it.
   */
  std::string m_embeddedSetupXml;
  SwitchCheckbox *m_showChiOnChart;
  GroupBox *m_optionsDiv;
  /** This variable should be set to the same value as `m_clusterWidth`, but is around for undo/redo support. */
  double m_photopeak_cluster_sigma;
  bool m_multithread_computation;

  /** When true, skip the check for missing background peaks when the user
   checks the background-subtract checkbox or clicks "Perform Model Fit".
   Reset to false when foreground changes or background-subtract is unchecked.
   */
  bool m_skipBackgroundPeakCheck;

  /** "calc. log" link shown to the left of the Perform Model Fit button; only
   visible once a fit has produced results.  (Was a menu item.) */
  Wt::WPushButton *m_showLog;

  InjaLogDialog *m_logDiv;
  ShieldingDiagramDialog *m_diagramDialog;
  std::shared_ptr<ShieldingSourceFitCalc::ModelFitResults> m_lastFitResults;
  
  Wt::Core::observing_ptr<AuxWindow> m_modelUploadWindow;
#if( USE_DB_TO_STORE_SPECTRA )
  Wt::Core::observing_ptr<AuxWindow> m_modelDbBrowseWindow;
  Wt::Core::observing_ptr<AuxWindow> m_modelDbSaveWindow;
#endif
  


  /** Dedicated inline message area shown above "Perform Model Fit"; replaces the
   transient toast for this tool's own fit warnings/errors.  Hidden when empty. */
  Wt::WText *m_fitMessage;

  /** Informational notice produced by checkDistanceAndThicknessConsistent() (currently only that
   shielding was scaled to fit inside the detector distance).  Set on each call to that function
   (cleared if nothing to report) and surfaced by callers in #m_fitMessage / the end-of-fit
   warnings, rather than as a toast.  UTF-8 (joins the English worker warnings list). */
  std::string m_dimConsistencyMsg;

  /** The fit control is a split button: the action half performs/shows the fit; the dropdown
   half opens a menu to choose Live (auto) vs Manual fitting.  m_fitModelButton is kept pointing
   at the action half so existing call-sites (clicked(), show/hide) still work. */
  Wt::WSplitButton *m_fitSplitButton;
  Wt::WPushButton *m_fitModelButton;
  /** Checkable "Live (auto-update)" / "Manual update" items in the split-button's WPopupMenu. */
  Wt::WMenuItem *m_autoFitItem;
  Wt::WMenuItem *m_manualFitItem;
  Wt::WText *m_fitProgressTxt;
  Wt::WPushButton *m_cancelfitModelButton;

  // ---- Phone-only bottom status/fit bar (built in the isPhone() layout branch) ----
  /** The sticky bottom bar; null on desktop. */
  Wt::WContainerWidget *m_phoneFitBar;
  /** Tappable distance chip (left); jumps to the Physical tab + focuses #m_distanceEdit. */
  Wt::WPushButton *m_phoneDistChip;
  /** Horizontally-scrollable strip of fitted-activity chips (tap -> results sheet); stays visible
   during a fit (the footer split-button shows the "working" state). */
  Wt::WContainerWidget *m_phoneActStrip;
  /** Amber "N ⚠" warning pill, shown when the last fit had warnings or a large deviation. */
  Wt::WPushButton *m_phoneWarnPill;
  /** The phone tab strip, so the distance chip can switch to the Physical tab. */
  Wt::WTabWidget *m_phoneTabs;
  /** Index of the Physical tab within #m_phoneTabs (the distance chip targets it). */
  int m_phonePhysicalTabIndex;

  /** Builds the sticky bottom status/fit bar used in the phone layout and returns it (the caller
   adds it to the layout).  Wires the distance chip, activity strip, warning pill, and Live/Fit
   control to their handlers. */
  Wt::WContainerWidget *createPhoneFitBar();

  /** Refreshes the phone bottom bar (distance chip, activity strip, spinner, warning pill,
   Live/Fit control) from current state.  No-op on desktop. */
  void updatePhoneFitBar();
  /** Shows the phone fit-results sheet (a table of nuclide / activity±uncert / age + warnings). */
  void showPhoneFitResults();
  /** Switches to the Physical tab and focuses the distance input (phone distance-chip tap). */
  void showPhoneDistanceInput();

  /** Debounce timer for live/auto fitting (single-shot; restarted on each change). */
  Wt::WTimer *m_autoFitTimer;
  /** Bumped on every fit launch; a background fit's result is discarded if the epoch has moved
   on (i.e., a newer fit superseded it) - prevents stale results clobbering newer user edits. */
  std::size_t m_autoFitEpoch;
  /** True while a fit is running (drives the split-button "Updating…" state). */
  bool m_fitInProgress;
  /** (Manual mode) true when the model changed since the last fit, so the button hints a re-fit. */
  bool m_modelNeedsFit;
  /** Guard: true while applying fit results (so the resulting setData()'s don't re-trigger auto-fit). */
  bool m_applyingFitResults;
  /** False during construction/deserialization so programmatic changes don't trigger auto-fit. */
  bool m_autoFitArmed;
  /** Whether the in-flight fit was auto-triggered (used to suppress its undo/redo step). */
  bool m_lastFitWasAuto;

  /** The in-progress values written into the GUI, and what they replaced; null if none shown. */
  struct ProvisionalFitDisplay;
  std::unique_ptr<ProvisionalFitDisplay> m_provisional;

  /** Set when the user changes the model while a fit runs; that fit then shows no more in-progress
   values, and for a live fit its results are not applied, as a relaunch is already pending. */
  bool m_modelChangedDuringFit;

  /** Set by #stopProvisionalDisplay; reset when a fit starts. */
  bool m_provisionalStopped;

  /** Emitted from the client at the first user interaction while in-progress values are shown. */
  std::unique_ptr<Wt::JSignal<>> m_provisionalInteractionJS;

  std::mutex m_currentFitFcnMutex;  //protects the shared_ptr only, not the object it points to
  /** The chi2 function of the fit being shown or applied.  For a fit in the background it is set when
   its results arrive, as it is built on the fit's thread; #m_currentFitLaunch is the fit in flight. */
  std::shared_ptr<GammaInteractionCalc::ShieldingSourceChi2Fcn> m_currentFitFcn;

  /** The fit in flight (waiting, building its chi2 function, or fitting); null if none.  Session thread. */
  std::shared_ptr<FitLaunch> m_currentFitLaunch;

  /** Background fits, including building their chi2 functions: one runs at a time, and a newer fit
   replaces one still waiting.  The destructor waits for the one running, so the worker on
   `WServer::ioService()` has returned before this widget's memory is freed: `cancelFit()` only
   signals the chi2 function to throw at its next `DoEval`, and without the wait the worker may still
   be unwinding the fit and posting completion callbacks, which can keep `WServer::stop()` from
   draining on shutdown.
   */
  std::shared_ptr<SerialWorkQueue> m_fitQueue;

  /** The chart's evaluations of the model as entered (#updateChi2ChartActual), one at a time. */
  std::shared_ptr<SerialWorkQueue> m_chartQueue;

  /** Lines for the shielding diagram (#handleDiagramLinesRequested), one at a time. */
  std::shared_ptr<SerialWorkQueue> m_diagramQueue;

  /** Bumped by every request for diagram lines, and when the diagram closes: lines are shown only
   if nothing newer was asked for since. */
  std::size_t m_diagramLinesGeneration;

  /** Bumped by every chart evaluation asked for, and by #supersedeChartEval: an evaluation is shown
   only if nothing newer was asked of the chart since. */
  std::size_t m_chartEvalGeneration;

  /** The evaluation the chart shows (also from fit results); reset when one is asked for, as the
   model it was of is then no longer the one entered. */
  std::shared_ptr<const ChartEval> m_chartEval;
  
  //A class to draw the chi2 distribution of the fit to activity/shielding.
  static const int sm_xmlSerializationMajorVersion;
  static const int sm_xmlSerializationMinorVersion;

  /** The minor version written when the XML does not use back-decay (i.e., the version before it). */
  static const int sm_preBackDecayMinorVersion;

#if( INCLUDE_ANALYSIS_TEST_SUITE )
  // So the tester can call updateChi2ChartActual
  friend class SpectrumViewerTester;
#endif
};//class ShieldingSourceDisplay



#endif //ifndef ShieldingSourceDisplay_h
