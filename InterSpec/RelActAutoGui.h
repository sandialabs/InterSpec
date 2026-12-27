#ifndef RelActAutoGui_h
#define RelActAutoGui_h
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
#include <atomic>
#include <memory>
#include <vector>
#include <utility>

#include <Wt/WContainerWidget.h>
#include <Wt/Core/observing_ptr.hpp>

#include "InterSpec/RelActCalcAuto.h"


class PeakDef;
class SpecMeas;
class PeakModel;
class AuxWindow;
class InterSpec;
class RelEffChart;
class SkewParamsGrid;
class PopupDivMenu;
class PopupDivMenuItem;
class RelActTxtResults;
class RelEffShieldWidget;
class DetectorPeakResponse;
class D3SpectrumDisplayDiv;
class NativeFloatSpinBox;
class RelActAutoGuiNuclide;
class RelActAutoGuiEnergyRange;
class RelActAutoGuiRelEffOptions;

namespace SpecUtils
{
  class Measurement;
  enum class SpectrumType : int;
}//namespace SpecUtils

namespace RelActCalcAuto
{
  struct RelActAutoSolution;
}//namespace RelActCalcAuto

namespace Wt
{
  class WMenu;
  class WText;
  class WTimer;
  class WCheckBox;
  class WComboBox;
  class WInPlaceEdit;
}//namespace Wt

namespace rapidxml
{
  template<class Ch> class xml_node;
  template<class Ch> class xml_document;
}//namespace rapidxml



class RelActAutoGui : public Wt::WContainerWidget
{
public:
  enum class AddUncert : int
  {
    StatOnly, OneHundrethPercent, OneTenthPercent, OnePercent, FivePercent, TenPercent, 
    TwentyFivePercent, FiftyPercent, SeventyFivePercent, OneHundredPercent, NumAddUncert
  };//enum class AddUncert
  
  static const char *to_str( const AddUncert val );
  
  /** The fractional uncertainty a choice stands for (e.g., 0.01 for `OnePercent`). */
  static double add_uncert_value( const AddUncert val );
  
public:
  RelActAutoGui( InterSpec *viewer );
  
  ~RelActAutoGui();
  
  static std::pair<RelActAutoGui *,AuxWindow *> createWindow( InterSpec *viewer  );
  
  void updateDuringRenderForSpectrumChange();
  void updateSpectrumToDefaultEnergyRange();
  void updateDuringRenderForNuclideChange();

  /** Pushes each nuclide's force-profile checkbox state (enabled, and the reason when not) from
   the assembled options; see the implementation for why this belongs to the render cycle. */
  void updateProfileEligibility();
  void updateDuringRenderForRefGammaLineChange();
  void updateDuringRenderForEnergyRangeChange();
  void updateDuringRenderForFreePeakChange();
  void updateDuringRenderForShowHideBackground();
  void updateDuringRenderForXRaysInRois();

  /** Marks the nuclides whose age can't be determined from the lines in the current energy ranges
   (the same test the solver uses to turn off fitting their age). */
  void updateDuringRenderForAgeDeterminable();

  /** Returns true if any nuclide or element emits x-rays within any ROI energy range. */
  bool hasXraysInRois() const;

  void startUpdatingCalculation();
  void updateFromCalc( std::shared_ptr<RelActCalcAuto::RelActAutoSolution> answer,
                      std::shared_ptr<std::atomic_bool> cancel_flag,
                      const size_t calc_number );
  void handleCalcException( std::shared_ptr<std::string> message,
                           std::shared_ptr<std::atomic_bool> cancel_flag );

  /** Shows the latest progress of the running calculation in `m_status_indicator`, and any new in-progress
   snapshot of its fit; called by `m_progress_timer`. */
  void updateCalcProgressText();

  /** Shows an in-progress snapshot of the fit on the Spec. and Rel. Eff. tabs, and its enrichment in
   `m_fit_chi2_msg`, marked as provisional (see `setProvisionalShown`).  Nothing shown is an input, and
   `m_solution` is untouched, so the calculation finishing (or failing) replaces all of it.

   @param fit_is_back_sub Whether the calculation is of background-subtracted data.
   */
  void showProvisionalSolution( const RelActCalcAuto::ProvisionalSolution &prov, const bool fit_is_back_sub );

  /** Adds or removes the CSS class that marks the Spec. and Rel. Eff. tabs as showing a fit in progress. */
  void setProvisionalShown( const bool shown );
  
  
  void handleDisplayedSpectrumChange( SpecUtils::SpectrumType );
  void handlePresetChange();
  void handleRelEffEqnTypeChanged( RelActAutoGuiRelEffOptions *rel_eff_curve_gui );
  void handleSameCorrFcnOnAllCurvesChanged( RelActAutoGuiRelEffOptions *rel_eff_curve_gui );
  void handleSameExtShieldingOnAllCurvesChanged( RelActAutoGuiRelEffOptions *rel_eff_curve_gui );
  void handleShieldedByOtherCurvesChanged( RelActAutoGuiRelEffOptions *rel_eff_curve_gui );
  void handleShieldingCurveToggled( RelActAutoGuiRelEffOptions *rel_eff_curve_gui,
                                    const RelActAutoGuiRelEffOptions *shielding_curve,
                                    const bool is_shielding );
  void handleRelEffEqnOrderChanged();
  void handleFwhmFormChanged();
  void handleFwhmEstimationMethodChanged();
  
  /** Helper function to get the current FwhmForm from the combo box model data. */
  RelActCalcAuto::FwhmForm getFwhmFormFromCombo() const;
  
  /** Helper function to set the FwhmForm in the combo box by finding the matching model data. */
  void setFwhmFormFromCombo( const RelActCalcAuto::FwhmForm form );
  void handleUserNoteChanged();
  void handleFitEnergyCalChanged();
  void handleBackgroundSubtractChanged();
  void handleSameAgeChanged();
  void handlePuByCorrelationChanged();
  void handleSkewTypeChanged();
  void handleSkewSourceChanged();
  void handleSkewParamsChanged();
  void handleUseFitSkewValues();
  void handleLorentzianXraysChanged();
  void handlePeakFitDetPrefsChanged();
  void populateSkewTypeComboBox( const bool lorentzian_mode );
  PeakDef::SkewType currentSkewType() const;
  void setCurrentSkewType( const PeakDef::SkewType skew_type );

  /** If the skew comes from the peak-fit preferences (rather than being custom to this tool). */
  bool skewFromPeakFitPrefs() const;

  /** Shows, in the "Peak Skew" box, the skew the peak-fit preferences give (if there are preferences). */
  void showInheritedSkew();

  /** Sets the skew type and parameter grid from the skew of `options`. */
  void setSkewGuiFromOptions( const RelActCalcAuto::Options &options );

  /** Enables or disables the "Peak Skew" controls, for whether the skew is custom. */
  void updateSkewControlsEnabled();

  /** Shows the fit skew parameter values of `m_solution` (if it is for the shown skew type). */
  void updateSkewFitResults();
  void handleNucDataSrcChanged();
  void handleAddNuclideForCurrentRelEffCurve();
  /** Will return nullptr of invalid `rel_eff_index` passed in; otherwise retuns created widget. */
  RelActAutoGuiNuclide *addNuclideForRelEffCurve( const int rel_eff_index );
  void handleAddEnergy();
  void handleSortEnergyRanges();
  void handleClearAllEnergyRanges();
  void handleShowFreePeaks();
  void handleHideFreePeaks();
  void handleAddFreePeak( const double energy,
                          const bool constrain_fwhm,
                          const bool apply_energy_cal );
  void handleRemoveEnergy( Wt::WWidget *w );
  void handleRemoveNuclide( Wt::WWidget *w );
  void handleRemoveFreePeak( Wt::WWidget *w );
  void handleRemovePartOfEnergyRange( Wt::WWidget *energy_range,
                                      double lower_energy,
                                     double upper_energy );
  void handleSplitEnergyRange( Wt::WWidget *energy_range, const double energy );
  
  void handleConvertEnergyRangeToIndividuals( Wt::WWidget *energy_range );
  

  /** Called when a nuclide is added or removed (or changed from one to another) */
  void handleNuclidesChanged();

  /** Called when a nuclide's fit age is changed. */
  void handleNuclideFitAgeChanged( RelActAutoGuiNuclide *nuc, bool fit_age );

  void handleNuclideAgeChanged( RelActAutoGuiNuclide *nuc );

  /** Puts the age, as a string into the `agestr` argument

   Returns true if an age was succefully suggested based on currently displayed nuclides and user options
   */
  bool suggestInitialNuclideAge( const int rel_eff_index,
                                const SandiaDecay::Nuclide * const nuc,
                                std::string &agestr,
                                bool &fit_age,
                                std::string &fit_lower_age,
                                std::string &fit_upper_age );

  /** Returns the Relative Efficiency curve index that a give `RelActAutoGuiNuclide` is in.

   Throws exception if none of the rel eff curves have the provided widget in them, and there is one than one Rel. Eff. curve defined.
   */
  int relEffCurveIndex( const RelActAutoGuiNuclide * const src );

  /** Called when energy ranges are added, removed, or edited. */
  void handleEnergyRangeChange();
  
  /** Called when free peaks are added, removed, or edited. */
  void handleFreePeakChange();
  
  void handleAdditionalUncertChanged();
  /** Removes the choice for the value in #m_other_add_uncert, if there is one. */
  void removeOtherAddUncert();
  void handleAutoSimplifyChanged();

  /** The coarse resolution type of the foreground's detector (from its peak-fit preferences, or
   else the spectrum), which the fit and the ROI extent defaults are based on. */
  PeakFitUtils::CoarseResolutionType currentDetType() const;

  void setOptionsForNoSolution();
  void setOptionsForValidSolution();
  void makeZeroAmplitudeRoisToChart();

  /** The ROI rows that are not empty; in order, these are the ROIs the calculation is given. */
  std::vector<RelActAutoGuiEnergyRange *> nonEmptyRoiRows() const;

  /** Whether `solution` is a fit of the current ROI rows, so the ROIs it fit can be related to the
   rows (through `RelActAutoSolution::m_final_roi_info`). */
  bool isFitOfCurrentRois( const std::shared_ptr<const RelActCalcAuto::RelActAutoSolution> &solution ) const;

  /** Replaces `rows` with a row for each of `ranges`, placed where the first of `rows` was. */
  void replaceRoiRows( const std::vector<RelActAutoGuiEnergyRange *> &rows,
                       const std::vector<RelActCalcAuto::RoiRange> &ranges );
  
  /** Checks if the m_presets is in a "custom" state, and if not, puts it there
   
   @param force_create if true, will create a new state, even if in a user created/modified state,
          if false, will only create a new state if not already in a custom state.
   
   TODO: save the previous user to allow going back to them
   */
  void checkIfInUserConfigOrCreateOne( const bool force_create );
  
  virtual void render( Wt::WFlags<Wt::RenderFlag> flags ) override;
  
  ::rapidxml::xml_node<char> *serialize( ::rapidxml::xml_node<char> *parent ) const;
  void deSerialize( const rapidxml::xml_node<char> *base_node );

  std::unique_ptr<rapidxml::xml_document<char>> guiStateToXml() const;

  /** Sets the GUI state from XML.

   @param doc The document to load; must contain a &lt;RelActCalcAuto&gt; node.
   @param undo_description If non-empty, an undo/redo step with this description is added for the
          change.  Pass a description for user-initiated programmatic loads (drag-n-drop of a
          config file, LLM tool calls), so the user can get back to their previous configuration.
   */
  void setGuiStateFromXml( const rapidxml::xml_document<char> *doc,
                           const std::string &undo_description = "" );

  /** Serializes the GUI state to a RelActAutoGuiState struct. */
  void serialize( RelActCalcAuto::RelActAutoGuiState &state ) const;

  /** Deserializes a RelActAutoGuiState struct into the GUI.

   Note: does not create an undo/redo step - see #deSerializeWithUndo.
   */
  void deSerialize( const RelActCalcAuto::RelActAutoGuiState &state );

  /** Same as #deSerialize, but also adds an undo/redo step for the change, so the user can get
   back to the configuration that was displayed before the call.

   Use this for programmatic loads the user initiated from outside this widget; #deSerialize is
   for restoring state the user should not be able to "undo past" (initial window creation,
   the undo/redo steps themselves).
   */
  void deSerializeWithUndo( const RelActCalcAuto::RelActAutoGuiState &state,
                            const std::string &undo_description );

  /** Returns if the user has changed the configuration (an edit, undo/redo of one, or a
   user-initiated load like a preset or an LLM tool call) since #markStateSaved was last called -
   including an edit whose render is still pending.  Re-calculating because other samples are
   displayed does not count.

   Used so the configuration is only saved to the foreground `SpecMeas`, for the displayed sample
   numbers, when the user actually did something with it; see
   `InterSpec::saveRelActAutoStateToForegroundSpecMeas()`.
   */
  bool stateNeedsSaving() const;

  /** Marks the current configuration as saved to (or just loaded from) the foreground `SpecMeas`. */
  void markStateSaved();

  /** For after a state saved with the spectrum file was loaded with #deSerialize: makes the presets
   selector show "Custom" (re-using that entry if it is already selected), rather than the name of a
   preset the loaded state may have nothing to do with.
   */
  void showLoadedStateAsCustom();

  /** Sets the displayed energy range of this tools chart, keeping the undo/redo baseline in sync.

   Always use this instead of calling `m_spectrum->setXAxisRange(...)` directly: the chart does not
   emit `xRangeChanged()` for programmatic changes, so #handleChartXRangeChange would not run, and
   the undo baseline would be left thinking the chart is still showing the old range.
   */
  void setChartEnergyRange( const double lower_energy, const double upper_energy );

  void setCalcOptionsGui( const RelActCalcAuto::Options &options );

  /** Copies the options that there are no inputs for in this GUI; does not include the ones that belong to a nuclide, shield,
   or curve, as the widgets for these keep them.
   */
  static void copyOptionsWithoutInput( const RelActCalcAuto::Options &from, RelActCalcAuto::Options &to );
  

  RelActCalcAuto::Options getCalcOptions() const;
  std::vector<RelActCalcAuto::NucInputInfo> getNucInputInfo( const int rel_eff_curve_index ) const;
  std::vector<RelActCalcAuto::RelEffCurveInput::ActRatioConstraint> getActRatioConstraints( const int rel_eff_curve_index ) const;
  std::vector<RelActCalcAuto::RelEffCurveInput::MassFractionConstraint> getMassFractionConstraints( const int rel_eff_curve_index ) const;

  std::vector<RelActCalcAuto::RoiRange> getRoiRanges() const;
  std::vector<RelActCalcAuto::FloatingPeak> getFloatingPeaks() const;
  
  
  std::shared_ptr<const RelActCalcAuto::RelActAutoSolution> getCurrentSolution() const;
  
  /** Update the UI to show/hide shared settings controls based on the number of physical model curves */
  void updateMultiPhysicalModelUI( RelActAutoGuiRelEffOptions *changed_opts, RelActAutoGuiRelEffOptions *added_opts );

  /** Which curves shield each Rel. Eff. curve in the GUI, by curve index; i.e., the
   `RelEffCurveInput::shielded_by_other_phys_model_curve_shieldings` for each curve.
   */
  std::vector<std::set<size_t>> guiShieldingCurves() const;

  /** Sets which curves shield each Rel. Eff. curve in the GUI, ignoring invalid entries (self-shielding, out of range,
   or non-physical-model curves).  Call `updateMultiPhysicalModelUI(...)` first, if curves were added/removed/changed.
   */
  void setGuiShieldingCurves( const std::vector<std::set<size_t>> &shielded_by );

  /** Gives the Rel. Eff. curve options room for the per-curve "shielded by" checkboxes, if any curve is showing them. */
  void updateShieldingCurvesLayout();

protected:
  void handleRoiDrag( double new_roi_lower_energy,
                     double new_roi_upper_energy,
                     double new_roi_px,
                     const double original_roi_lower_energy,
                     std::string spectrum_type,
                     const bool is_final_range );
  
  void handleCreateRoiDrag( const double lower_energy,
                            const double upper_energy,
                            const int num_peaks_to_force,
                           const bool is_final_range );
  
  void handleShiftDrag( const double lower_energy, const double upper_energy );

  /** Called when the user zooms/pans this tools chart; adds a lightweight undo/redo step that
   carries just the old and new energy ranges (rather than a whole GUI state), and keeps
   #m_currentGuiState in sync with the chart so the zoom does not also get folded into the undo
   step of whatever the user edits next.
   */
  void handleChartXRangeChange( const double xmin, const double xmax,
                                const double oldXmin, const double oldXmax,
                                const bool user_interaction );

  /** Callback for when user double-clicks on the spectrum - currently only energy argument is used. */
  void handleDoubleLeftClick( const double energy, const double counts,
                             const std::string &ref_line_name,
                             const Wt::WFlags<Wt::KeyboardModifier> modifiers );


  void handleRightClick( const double energy, const double counts,
                        const int page_x_px, const int page_y_px );
  
  void handleToggleForceFullRange( Wt::WWidget *w );
  
  /** Combines the two RelActAutoGuiEnergyRange's into a single range, and returns the resulting RelActAutoGuiEnergyRange.
   
   Will only return nullptr if one/both of the inputs is not a RelActAutoGuiEnergyRange, or not in #m_energy_ranges.
   */
  Wt::WWidget *handleCombineRoi( Wt::WWidget *left_roi, Wt::WWidget *right_roi );
  
  void removeAllEnergyRanges();
  void startApplyFitEnergyCalToSpecFile();
  void applyFitEnergyCalToSpecFile();
  void handleShowRefLines( const bool show );
  void handleShowBackground( const bool show );
  void setPeaksToForeground();
  
  void handleRelEffModelOptionsChanged( RelActAutoGuiRelEffOptions *curve );
  void handleDetectorChange();

  void handleAddRelEffCurve();

  void handleDelRelEffCurve( RelActAutoGuiRelEffOptions *curve );
  void handleRelEffCurveNameChanged( RelActAutoGuiRelEffOptions *curve, const Wt::WString &name );

  void handleRelEffCurveOptionsSelected();
  void handleRelEffNuclidesSelected();

  protected:
  RelActAutoGuiRelEffOptions *getRelEffCurveOptions( const int index );
  const RelActAutoGuiRelEffOptions *getRelEffCurveOptions( const int index ) const;
  std::vector<RelActAutoGuiNuclide *> getNuclideDisplays( const int rel_eff_curve_index );
  std::vector<const RelActAutoGuiNuclide *> getNuclideDisplays( const int rel_eff_curve_index ) const;

  /** Calculation has been started. */
  Wt::Signal<> &calculationStarted();
  
  /** Calculation finished and the solution is valid. */
  Wt::Signal<> &calculationSuccessful();
  
  /** Calculation failed, and m_solution is nullptr. */
  Wt::Signal<> &calculationFailed();
  
  /** Calculation is finished. */
  Wt::Signal< std::shared_ptr<const RelActCalcAuto::RelActAutoSolution> > &solutionUpdated();
  
  void addDownloadAndUploadLinks( Wt::WContainerWidget *parent );
  void handleRequestToUploadXmlConfig();

  /** Everything needed to put this tool back to a previous point, for undo/redo.

   The preset-selector information is kept here, rather than in `RelActCalcAuto::RelActAutoGuiState`,
   because that struct is persisted into the `SpecMeas` and consumed by headless code
   (`BatchRelActAuto`, `LlmIsotopicsTool`), where a GUI widget index has no meaning.
   */
  struct GuiUndoState
  {
    /** The analysis configuration; null means "no state captured yet". */
    std::shared_ptr<const RelActCalcAuto::RelActAutoGuiState> state;

    /** Value of #m_current_preset_index; negative means "dont restore the preset selector". */
    int preset_index = -1;

    /** The full contents of #m_presets.  Only the trailing "Custom"/"User Created"/"Modified ..."
     entries can vary, since the built-in presets are added once, at construction. */
    std::vector<Wt::WString> preset_items;
  };//struct GuiUndoState

  /** Registers an undo/redo step if #m_currentGuiState differs from `baseline`.

   `baseline` must be the value #m_currentGuiState had at the START of the render, before any
   `updateDuringRender*` work - some of that work mutates #m_currentGuiState itself (see
   #setChartEnergyRange), and the step has to revert to what the user was looking at when they
   acted.  Call after #captureGuiStateForUndo, so #m_currentGuiState is the settled GUI.
   */
  void addUndoRedoStep( const GuiUndoState &baseline );

  /** Adds an undo/redo step that moves this tool between the two given states.

   Static, and goes through `InterSpec::relActAutoWindow(true)`, so the step remains valid after
   this widget has been destroyed (e.g. the user closed the tool, then hit undo).
   */
  static void addUndoRedoStep( const GuiUndoState &prev, const GuiUndoState &next,
                               const std::string &description );

  /** Re-serializes the current GUI into #m_currentGuiState - the baseline #addUndoRedoStep diffs
   against.

   Called at the end of every render so that the paths which mutate serialized state without
   emitting a step (fit results being written back into the GUI, foreground change, energy
   calibration being applied, #deSerialize) do not leave a stale baseline behind for the *next*
   user edit to diff against - if they did, a single undo would revert all of it at once.

   Serialization failures are logged, and leave the previous baseline in place.
   */
  void captureGuiStateForUndo();

  /** Captures the current GUI state and preset selection; throws if serialization fails. */
  GuiUndoState currentUndoState() const;

  /** Puts the GUI back to `undo_state`; the body of the undo/redo lambdas. */
  void restoreUndoState( const GuiUndoState &undo_state );

  /** Restores #m_presets and #m_current_preset_index from `undo_state`; no-op if
   `undo_state.preset_index` is negative. */
  void setPresetSelection( const GuiUndoState &undo_state );

protected:

  enum RenderActions
  {
    UpdateSpectra         = 0x0001,
    UpdateNuclidesPresent = 0x0002,
    UpdateEnergyRanges    = 0x0004,
    UpdateCalculations    = 0x0008,
    ChartToDefaultRange   = 0x0010,
    UpdateFreePeaks       = 0x0020,
    UpdateFitEnergyCal    = 0x0040,
    UpdateRefGammaLines   = 0x0080,
    UpdateShowHideBack    = 0x0100,
    UpdateXRaysInRois     = 0x0200,
    AddUndoRedoStep       = 0x0400
  };//enum D3RenderActions

  Wt::WFlags<RenderActions> m_render_flags;

  /** The GUI state as of the last render (see #captureGuiStateForUndo); the baseline that
   #addUndoRedoStep diffs the current GUI against to decide if, and what, to record.
   `m_currentGuiState.state` is null only before the first render. */
  GuiUndoState m_currentGuiState;
  
  std::string m_default_par_sets_dir;
  std::string m_user_par_sets_dir;
  
  InterSpec *m_interspec;
  std::shared_ptr<const SpecUtils::Measurement> m_foreground;
  std::shared_ptr<const SpecUtils::Measurement> m_background;
  double m_background_sf;

  /** Background subtracted forground - only non-null when the `m_background_subtract` option is checked, and after the
   computation of answer (e.g., this variable is set by the solution).  It is not upldated with every solution, and has the energy calibration
   as `m_foreground`.
   */
  std::shared_ptr<const SpecUtils::Measurement> m_back_sub_foreground;

  
  Wt::WText *m_status_indicator;

  /** Latest progress of the running calculation; written by the calculation thread, so is shared with it. */
  struct CalcProgress;
  std::shared_ptr<CalcProgress> m_calc_progress;

  /** Updates `m_status_indicator` from `m_calc_progress` while calculating. */
  Wt::WTimer *m_progress_timer;
  
  D3SpectrumDisplayDiv *m_spectrum;
  std::shared_ptr<PeakModel> m_peak_model;
  RelEffChart *m_rel_eff_chart;
  RelActTxtResults *m_txt_results;
  Wt::WMenu *m_upper_menu;
  
  /** The paths to XML files representing user-selectable states; both ones that come with
   InterSpec, and ones in the users data directory..  Initialized during widget construction,
   and the very first entry will be blank.
   */
  std::vector<std::string> m_preset_paths;
  
  /** A selecter for user states (i.e. states from XML) - currently the "preset" name is out
   of date and a new name for gui state needs to be decided on.
   */
  Wt::WComboBox *m_presets;
  
  /** A flag to indicate if we are currently loading state from XML; it is set to true in
   #deSerialize, and then false at the end of render.
   #checkIfInUserConfigOrCreateOne will check this flag, and if true, it will not create
   a new config.
   */
  bool m_loading_preset;

  /** See #stateNeedsSaving. */
  bool m_state_needs_saving;

  /** Set by #markStateSaved when an edit was still waiting to be rendered, so the next #render
   doesnt flag that (already saved) edit as needing to be saved again.
   */
  bool m_pending_edit_saved;
  
  /** The currently selected preset index; we keep this around to compare the new index
   to when #m_preset gets changed.
   */
  int m_current_preset_index;
  
  /** When the user selects a new state, we'll save thier old ones in this variable, so
   they can go back to it. The map index corresponds to the #m_preset index for the state.
   */
  std::map<int,std::unique_ptr<rapidxml::xml_document<char>>> m_previous_presets;

  /** This is a note next to the presets drop-down for the user to make notes about a setup. */
  Wt::WInPlaceEdit *m_user_note;

  /** The place to indicate errors in calculation, when calc is not successful. */
  Wt::WText *m_error_msg;
  /* The place to give a summary of the fit, so like "chi2 = 123", or "Chi2 = 123, Uranium Enrichment 23.2%" */
  Wt::WText *m_fit_chi2_msg;

  Wt::WMenu *m_rel_eff_opts_menu;
  Wt::WStackedWidget *m_rel_eff_opts_stack;

  Wt::WComboBox *m_fwhm_eqn_form;
  Wt::WComboBox *m_fwhm_estimation_method;

  Wt::WComboBox *m_fit_energy_cal;
  Wt::WCheckBox *m_background_subtract;

  /** The background file background subtraction was last turned on (or left as a loaded state had
   it) for; a newly loaded background file turns it on (see #updateDuringRenderForSpectrumChange). */
  std::weak_ptr<const SpecMeas> m_back_sub_background_file;

  /** This variable should always match the visibility state of `m_same_z_age`, but is necassary since we cant use
   the visibility state of the widget to track validity of this settings, because `isVisisble()` will return false when we
   are saving the state while closiing the RelActAuto tool.
   */
  bool m_same_z_age_enabled;
  Wt::WCheckBox *m_same_z_age;
  
  
  Wt::WComboBox *m_skew_type;
  /** Has the `AddUncert` choices, and after them, while it is used, one more if the configuration has another value. */
  Wt::WComboBox *m_add_uncert;
  /** The value of the choice at index `AddUncert::NumAddUncert` of #m_add_uncert, if it has it. */
  double m_other_add_uncert;

  /** Tracks whether m_lorentzian_xrays checkbox should be visible/valid.
   * Similar pattern to m_same_z_age_enabled - needed because isVisible() returns
   * false when saving state while closing the RelActAuto tool.
   */
  bool m_lorentzian_xrays_enabled;
  Wt::WCheckBox *m_lorentzian_xrays;

  /** The options that were loaded, for the ones there are no inputs for in this GUI (all else in it is not set); they are
   kept so the fit uses them, and they are not lost when saving.  \sa copyOptionsWithoutInput
   */
  RelActCalcAuto::Options m_options_without_input;

  /** The `RelActCalcAuto::RelActAutoGuiState::description` that was loaded; not shown in this GUI. */
  std::string m_description;

  /** Whether the skew comes from the peak-fit preferences (index 0), or is custom (index 1). */
  Wt::WComboBox *m_skew_source;

  /** The skew parameter values, and whether to fit them; read-only when from the peak-fit prefs. */
  SkewParamsGrid *m_skew_params;

  /** Note shown when the peak-fit preferences only give the skew type (ROI-independent skew). */
  Wt::WText *m_skew_note;

  /** Link to make the skew custom, using the values from the last fit. */
  Wt::WText *m_skew_use_fit;

  /** The detector type the ROI rows' default extents were last shown for; when it changes, the
   defaults (and the extents of ROIs that are not fixed ranges) change. */
  PeakFitUtils::CoarseResolutionType m_edge_defaults_det_type;

  /** Auto-simplify model: when checked, the solver greedily removes redundant degrees of freedom (see
   `RelActCalcAuto::Options::auto_simplify_model`).  Checking it reveals `m_auto_simplify_dchi2_div`, which
   holds the chi2-increase tolerance (`auto_simplify_max_dchi2`, default 1). */
  Wt::WCheckBox *m_auto_simplify;
  Wt::WContainerWidget *m_auto_simplify_dchi2_div;
  NativeFloatSpinBox *m_auto_simplify_max_dchi2;

  /** Automatically profile mass fractions whose local covariance is weak or unusable. */
  Wt::WCheckBox *m_auto_profile_weak_mass_fractions;
  Wt::WCheckBox *m_robust_solve;

  // Wt::WComboBox *m_u_pu_data_source;
  Wt::Core::observing_ptr<PopupDivMenu> m_more_options_menu;
  Wt::Core::observing_ptr<PopupDivMenuItem> m_apply_energy_cal_item;
  Wt::Core::observing_ptr<PopupDivMenuItem> m_show_ref_lines_item;
  Wt::Core::observing_ptr<PopupDivMenuItem> m_hide_ref_lines_item;
  Wt::Core::observing_ptr<PopupDivMenuItem> m_set_peaks_foreground;
  Wt::Core::observing_ptr<PopupDivMenuItem> m_show_background;
  Wt::Core::observing_ptr<PopupDivMenuItem> m_hide_background;
  bool m_showing_background;

  /** The per-right-click ROI context menu created in `handleRoiRightClick()`, so the next
   right-click can drop it.  Its normal teardown is its own `aboutToHide()`, but that signal does not
   fire for every dismissal path (see the creation site), which would leak one menu per right-click.
   */
  Wt::Core::observing_ptr<PopupDivMenu> m_roiRightClickMenu;

  /** If the user wants to show reference gamma lines, we'll use a #ReferencePhotopeakDisplay
   widget to calculate them and load them to m_spectrum; this is primarily for code re-use
   until I bother to refactor #ReferencePhotopeakDisplay to more easily generate reference
   lines.
   This #ReferencePhotopeakDisplay wont be inserted into the Wt widget hierarchy.
   */
  std::unique_ptr<ReferencePhotopeakDisplay> m_photopeak_widget;

  
  Wt::WPushButton *m_clear_energy_ranges;
  Wt::WPushButton *m_sort_energy_ranges;
  Wt::WPushButton *m_show_free_peak;
  Wt::WContainerWidget *m_free_peaks_container;
  
  Wt::WMenu *m_rel_eff_nuclides_menu;
  Wt::WStackedWidget *m_rel_eff_nuclides_stack;
  
  Wt::WContainerWidget *m_energy_ranges;
  Wt::WContainerWidget *m_free_peaks;
  
  // For the future
  // - Free peaks
  // - Load peaks to foreground
  // - Additional uncertainty
  // - Export to XML setup
  // - HTML Report
  
  
  bool m_is_calculating;
  
  /** Incremented each time analysis is posted to update things; */
  size_t m_calc_number;
  
  /** If currently posted analysis should fill out the GUI.  Will be set to false if a new analysis was posted - which indicates whouldnt update
   the GUI with the associated results.  A new object is allocated for each new analysis, and then this variable is set, so things can be canceled
   if a new analysis is posted.
   */
  std::shared_ptr<std::atomic_bool> m_cancel_calc;
  
  std::shared_ptr<RelActCalcAuto::RelActAutoSolution> m_solution;
  
  /** A good amount of calculation time is spent determining all the "auto-searched" peaks
   and consequently the FWHM DRF, so we will cache these so we only compute them
   */
  std::shared_ptr<const DetectorPeakResponse> m_cached_drf;
  std::vector<std::shared_ptr<const PeakDef>> m_cached_all_peaks;
  
  /** Emitted when a new calculation is started, even if there was already one running. */
  Wt::Signal<> m_calc_started;
  
  /** Calculation finished and the solution is valid. */
  Wt::Signal<> m_calc_successful;
  
  /** Emitted when calculation failed (m_solution is nullptr), or failed to find solution. */
  Wt::Signal<> m_calc_failed;
  
  /** Emitted whenever m_solution is set. */
  Wt::Signal< std::shared_ptr<const RelActCalcAuto::RelActAutoSolution> > m_solution_updated;
  
  std::shared_ptr<Wt::WResource> m_html_download_rsc;
  
  std::shared_ptr<Wt::WResource> m_xml_download_rsc;
};//class RelActAutoGui


#endif //RelActAutoGui_h
