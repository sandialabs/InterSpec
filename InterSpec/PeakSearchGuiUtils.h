#ifndef AssignPeaksToRefLine_h
#define AssignPeaksToRefLine_h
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
#include <deque>
#include <tuple>
#include <atomic>
#include <future>
#include <memory>
#include <vector>
#include <string>
#include <functional>

#include <boost/function.hpp>


//Forward declarations
class SpecMeas;
class PeakDef;
class PeakModel;
class InterSpec;
struct ColorTheme;
class SpectrumChart;
struct PeakFitDetPrefs;
struct ReferenceLineInfo;
class DetectorPeakResponse;
class ReferencePhotopeakDisplay;

namespace SpecUtils{
  enum class SpectrumType : int;
  class Measurement;
}

namespace Wt{
  class WObject;
  class WSvgImage;
};

namespace SandiaDecay{
  struct Nuclide;
}

/** Functions in this header/source are kinda go between of the GUI and the
 numerical code (although of course, separation is never as clean as one would
 like).
 */
namespace PeakSearchGuiUtils
{
  
/** Renders the selected energy range of the measurement to a SVG image.
 @param measurement What to plot.  Must be non-null pointer.
 @param peaks Peaks to include on the histogram.  May be empty.
 @param reflines Reference lines to show on the chart. May be empty
 @param lower_energy The lower energy to plot.  If equal to upper_energy than
        full energy range will be plotted.
 @param upper_energy The upper energy to plot.
 @param width_px Width of the SVG in pixels; used to decide re-binning and such.
 @param height_px Height of the SVG in pixels.
 @param theme The color theme of plot.  May be nullptr.
 @param compact Whether to plot the chart to maximize plot area.
 */
std::shared_ptr<Wt::WSvgImage> renderChartToSvg( std::shared_ptr<const SpecUtils::Measurement> measurement,
                                                std::shared_ptr<const std::deque<std::shared_ptr<const PeakDef> > > peaks,
                                                const std::vector<std::shared_ptr<const ReferenceLineInfo>> &reflines,
                                              double lower_energy, double upper_energy,
                                              const int width_px, const int height_px,
                                              std::shared_ptr<const ColorTheme> theme,
                                                const bool compact );

/** Same as `renderChartToSvg(...)`, but returns  a `SpectrumChart` that may be painted in a <canvas/> element,
 or whatever.
 (note: Wt 3.7.1 seems to have a issue in rendering to SVG, where sometimes there will be lines and artifacts, so this is a workaround)
 */
SpectrumChart *createFixedSpectrumDisplay( std::shared_ptr<const SpecUtils::Measurement> inmeas,
                            std::shared_ptr<const std::deque<std::shared_ptr<const PeakDef> > > peaks,
                            const std::vector<std::shared_ptr<const ReferenceLineInfo>> &displayed,
                            double lowx, double upperx,
                            const int width, const int height,
                            std::shared_ptr<const ColorTheme> theme );
  
/** If the files say that a displayed background or secondary is from another detector than the foreground, so the type of
 detector of the foreground is not that of this spectrum.  This compares the same as InterSpec::determinePeakFitDetPrefs does for a
 new foreground, but a file that does not say what it is from is taken to be from the detector of the foreground.
 */
bool is_from_other_detector( InterSpec *interspec, const SpecUtils::SpectrumType type );


/** If a displayed background or secondary #is_from_other_detector, and that detector is of another kind than the one of the foreground
 (e.g., NaI and HPGe), so the peak-fit preferences and detector response of the foreground are not for this spectrum.

 If the kind of either is not known, they are taken to be the same.
 */
bool is_from_other_detector_kind( InterSpec *interspec, const SpecUtils::SpectrumType type );


/** The peak-fit preferences of a displayed spectrum.

 Only the foreground is given some when it is loaded, so if the background or secondary has none of its own, those of the foreground are
 used; or if it #is_from_other_detector_kind, those of its detector response, or the defaults for its detector.
 */
std::shared_ptr<const PeakFitDetPrefs> displayed_peak_fit_prefs( InterSpec *interspec, const SpecUtils::SpectrumType type );


/** Function that is called when the user double-left-clicks on the spectrum.

 @param det The detector response of the foreground; if the peak is for a spectrum from another kind of detector, that of this spectrum
        is used instead.
 */
void fit_peak_from_double_click( InterSpec *interspec,
                                const double energy_clicked,
                                const double pixel_per_keV,
                                std::shared_ptr<const DetectorPeakResponse> det,
                                std::string ref_line_name,
                                const SpecUtils::SpectrumType spec_type );
  
  
/** Performs the automated search for peaks - setting the results to the GUI. */
void automated_search_for_peaks( InterSpec *interspec, const bool keep_old_peaks );


/** Shared, de-duplicated accessor for a `SpecMeas`'s automated-search peaks.

 Guarantees that exactly one automated peak search runs per (`SpecMeas`, `sample_nums`):
   - if the peaks are already cached, returns a ready future,
   - if a search for these sample numbers is already in-flight, returns that same
     shared_future (the caller blocks on `.get()`; it does NOT launch its own search),
   - otherwise launches exactly one search on a dedicated thread, registers its
     shared_future as in-flight, caches the result via `SpecMeas::setAutomatedSearchPeaks`,
     and returns the future.

 The search runs on its OWN `std::thread` (not the Wt ioService pool), so a caller may block
 on `.get()` from ANY thread - including an ioService worker - without risk of deadlock, and
 the accessor works headless (no `WServer`, e.g. unit tests / batch).  The future's value is
 null on cancellation (`SpecMeas::peak_search_cancel_flag()`) or fit failure, so waiters never
 hang.

 @param fitPrefs The peak-fit preferences (detector resolution type, skew, ...) to search with.
        If null, falls back to `meas->peakFitDetPrefs()`, and then to `drf->peakFitDetPrefs()`.
 @param origpeaks Existing peaks to seed the search with (the canonical value is a copy of the
        user peaks for `sample_nums`).  If null, a copy of `meas->peaks(sample_nums)` is taken -
        which MUST be done on the main/GUI thread (see the caution on `SpecMeas::peaks`); callers
        running off the GUI thread must supply their own pre-made copy.
 */
std::shared_future<std::shared_ptr<const std::deque<std::shared_ptr<const PeakDef>>>>
get_or_launch_automated_search_peaks(
    const std::shared_ptr<SpecMeas> &meas,
    const std::set<int> &sample_nums,
    const std::shared_ptr<const SpecUtils::Measurement> &spectrum,
    const std::shared_ptr<const DetectorPeakResponse> &drf,
    std::shared_ptr<const PeakFitDetPrefs> fitPrefs,
    std::shared_ptr<const std::deque<std::shared_ptr<const PeakDef>>> origpeaks = nullptr );


/** Ensures the background `SpecMeas`'s cached automated-search peaks have been augmented with
 any real peaks recovered underneath the foreground peaks (background-peak recovery), so that
 non-elevated NORM lines are not mis-flagged as elevated above background.

 Obtains both foreground and background automated-search peaks via
 `get_or_launch_automated_search_peaks(...)` (blocking on `.get()`), runs
 `recover_background_peaks_under_foreground(...)`, and - if anything was recovered - persists the
 augmented set via `SpecMeas::setAutomatedSearchPeaks`.  Guarded to run at most once per
 (foreground sample numbers) pairing via `SpecMeas::hasRecoveredBackgroundForForeground`.

 May block (it calls `.get()` and fits peaks), so call it either synchronously where blocking is
 already acceptable (e.g. the analyst/LLM elevation path) or from a worker thread (the proactive
 on-load path).  Safe to call when either spectrum is missing (it just returns).

 @returns true if the background cache was augmented by this call.
 */
bool ensure_background_peaks_recovered(
    const std::shared_ptr<SpecMeas> &foreground_meas,
    const std::set<int> &foreground_samples,
    const std::shared_ptr<const SpecUtils::Measurement> &foreground_spectrum,
    const std::shared_ptr<SpecMeas> &background_meas,
    const std::set<int> &background_samples,
    const std::shared_ptr<const SpecUtils::Measurement> &background_spectrum,
    std::shared_ptr<const PeakFitDetPrefs> fitPrefs );

/** For each of `fore_peaks` that has no background user peak within
 GammaInteractionCalc::sm_background_peak_nsigma_near sigma (the same tolerance background-peak
 subtraction uses, so a peak this calls covered is one that gets subtracted), the closest of
 `back_auto_peaks` within one FWHM of it - unless a background user peak is already within that
 candidates FWHM (so would not be added anyway).

 A candidate shared by several foreground peaks is only returned once.  Pure; no GUI.
 */
std::vector<std::shared_ptr<const PeakDef>> missing_background_peak_candidates(
    const std::vector<std::shared_ptr<const PeakDef>> &fore_peaks,
    const std::deque<std::shared_ptr<const PeakDef>> &back_user_peaks,
    const std::deque<std::shared_ptr<const PeakDef>> &back_auto_peaks );


/** How #prompt_to_add_missing_background_peaks ended. */
enum class MissingBackPeaksOutcome
{
  /** The user said not to add the peaks. */
  Declined,

  /** Peaks were added to the background. */
  Added,

  /** Nothing was added: nothing new could be fit, or the user rejected the preview. */
  NoneAdded,

  /** The background spectrum went away before the peaks could be fit. */
  NoBackground,

  /** Adding the peaks failed (the user has been told why). */
  Error
};//enum class MissingBackPeaksOutcome


/** Offers to fit, and add to the background, the background peaks under foreground peaks the user
 has not fit in the background, but that the backgrounds automated peak search found
 (see #missing_background_peak_candidates).

 If there are any, a dialog asks the user whether to add them; on yes, the candidates are re-fit
 to the background and previewed, and on accepting the preview added with InterSpec::setPeaks
 (so the change can be undone).

 Gets the automated-search peaks with #get_or_launch_automated_search_peaks, waiting for a search
 still in progress.

 @param viewer The session.
 @param fore_peaks The foreground peaks that matter to the caller.
 @param tracker The object the dialogs button handlers are tied to; if it is deleted before the
        user answers, `on_done` is not called.  Must not be null.
 @param on_done Called once the user has finished with the dialogs (not called if no dialog is
        shown).
 @returns true if a dialog was shown, false if there was nothing to offer.
 */
bool prompt_to_add_missing_background_peaks( InterSpec *viewer,
    const std::vector<std::shared_ptr<const PeakDef>> &fore_peaks,
    const Wt::WObject *tracker,
    std::function<void(MissingBackPeaksOutcome)> on_done );


/** Uses the currently displayed foreground to estimate the expected FWHM for the wanted energy.
 
 Value returned, is the first successful one of:
 - Interpolate between user-fit peaks
 - Use FWHM function of current detector efficiency function
 - Interpolate between auto-search peaks
 - sqrt(energy) interpolate from a single peak
 - Use a generic HPGe or NaI detector
 - return 0.0f - shouldnt happen.
 */
float estimate_FWHM_of_foreground( const float energy );

/** For all peaks currently fit for, this function attempts to assign them a source
 based on currently showing reference lines.
 
 @param only_peaks_with_no_src If true, only consider peaks that do not currently have an assigned nuclide/x-ray/reaction.
 @param only_current_ref_lines If true, then only use the current (e.g., top-most) reference lines, and not the "persisted" lines.
*/
void assign_peak_nuclides_from_reference_lines( InterSpec *viewer,
                                               const bool only_peaks_with_no_src,
                                               const bool only_current_ref_lines );
  
/** Attempts to assign a nuclide/xray/reaction from the currently displayed
   reference gamma lines.  This is called for instance when you are showing
   the reference lines for a nuclide and double click to create a peak.
   This function may change assignments for neighboring peaks in the PeakModel
   if it finds a better match given that there is a new peak in the region.
  */
void assign_nuclide_from_reference_lines( PeakDef &peak,
                                          const std::shared_ptr<PeakModel> &peakModel,
                                          const std::shared_ptr<const SpecUtils::Measurement> &data,
                                          const ReferencePhotopeakDisplay *refLineDisp,
                                          const bool colorPeaksBasedOnReferenceLines,
                                          const bool showingEscapePeakFeature
                                         );
 
  
  
//searchForPeaksWorker(...): performs the actual search for peaks of the
//  entire spectrum.  Once search is done, results are placed into
//  'resultpeaks'  (which presumamble 'callback' also has a copy of) and
//  'callback' is posted to the WServer thread pool to be executed inside the
//  main event loop thread, and is done regardless of succesfulness of the
//  peak search.  'callback' is intended to be a bound function call to
//  setPeaksFromSearch(...) or setHintPeaks(...).
void search_for_peaks_worker( std::weak_ptr<const SpecUtils::Measurement> weak_data,
                             std::shared_ptr<const DetectorPeakResponse> drf,
                             std::shared_ptr<const std::deque< std::shared_ptr<const PeakDef> > > existingPeaks,
                               const std::vector<ReferenceLineInfo> displayed,
                               const bool setColorFromRefLine,
                               std::shared_ptr<std::vector<std::shared_ptr<const PeakDef> > > resultpeaks,
                               std::function<void(void)> callback,
                               const std::string sessionID,
                               const bool singleThread,
                               std::shared_ptr<const PeakFitDetPrefs> fitPrefs,
                               std::shared_ptr<const std::atomic<bool>> cancel_flag = nullptr );
  
/** Assigns peak nuclides/xrays/reactions from the reference photopeak lines by
   modifying the peaks passed in.  
 
 @param only_peaks_with_no_src If false, If a peak already has a nuclide set, it wont be changed unless a new peak is a
        better candidate for it, and there is another ref line that explains it.  If true, peaks with any nuclide/x-ray-reaction assigned
        will be skipped.
 */
std::vector<std::shared_ptr<const PeakDef>> assign_srcs_from_ref_lines( const std::shared_ptr<const SpecUtils::Measurement> &data,
                                 const std::vector<std::shared_ptr<const PeakDef>> &input_peaks,
                                const std::vector<ReferenceLineInfo> &displayed,
                                 const bool setColor,
                                const bool showingEscapePeakFeature,
                                const bool only_peaks_with_no_src );
  
/** A convenience function for the above */
std::vector<std::shared_ptr<const PeakDef>> assign_srcs_from_ref_lines( const std::shared_ptr<const SpecUtils::Measurement> &data,
                                   const std::vector<std::shared_ptr<const PeakDef>> &input_peaks,
                                   const ReferencePhotopeakDisplay * const refwidget,
                                   const bool setColor,
                                   const bool showingEscapePeakFeature,
                                   const bool only_peaks_with_no_src );

/** Assigns the passed in peak to a reference line if reasonable.  If this
 assignment would cause one of the already existing peaks to change assignment
 (most likely if two peaks of diff amp, but same nuc, are right next to each
 other) then the peak that should be changed, along with the string of the
 assignment it should be changed to.

 TODO: I dont think the return value is what is claimed, or at least not handled correctly; this should all be improved
 */
std::unique_ptr<std::pair<std::shared_ptr<const PeakDef>,std::string>>
      assign_nuc_from_ref_lines( PeakDef &peak,
                                 std::shared_ptr<const std::deque<std::shared_ptr<const PeakDef>>> previouspeaks,
                                 const std::shared_ptr<const SpecUtils::Measurement> &data,
                                 const std::vector<ReferenceLineInfo> &displayed,
                                 const bool colorPeaksBasedOnReferenceLines,
                                const bool showingEscapePeakFeature );

/** Enum to tell #refit_peaks_from_right_click what type of refit to do.
 */
enum class RefitPeakType : int
{
  /** Standard peak fit where amplitude, FWHM, and continuum coefficients are unconstrained by previous values. 
   If multiple peaks are in the ROI, all will be refitted, and the FWHM will be linearly tied together.

  No #PeakFitLM::PeakFitLMOptions options are applied.
  */
  Standard,
  
  /** Delicate peak fit where amplitude, FWHM, and continuum coefficients are constrained by previous values. 
   
   #PeakFitLM::PeakFitLMOptions::DoNotPunishForBeingToClose is applied.
  */
  Delicate,

  /** Sets the peak FWHM to what the detector response function predicts, and then refits the peak. 
   
   The FWHM from DRF is used, with the FWHM fixed to that - then no further #PeakFitLM::PeakFitLMOptions are applied.
  */
  WithDrfFwhm,
  
  /** Refits the ROI, including the peak, to the data. 
   
   #PeakFitLM::PeakFitLMOptions::AllPeakFwhmIndependent is applied.
  */
  RoiAgressive,
};

/** Refits the peaks from a right-click refit request.
 Assumes you are in the Wt app primary thread.
 */
void refit_peaks_from_right_click( InterSpec * const interspec, const double rightClickEnergy, const RefitPeakType type );

/** The same, for peaks in any PeakModel - e.g., of a chart other than the main one.

 @param model The peaks to refit are in, and get set back to.
 @param data The spectrum the peaks are of.
 @param prefsMeas Where the detector response and peak-fit preferences come from; when those
        preferences dont give the detector resolution type, it is guessed from `data` and this file.
        Need not be the file `data` is of (e.g., the displayed foreground, for a related spectrum).
 @param type Must not be #RefitPeakType::WithDrfFwhm (see #refit_peaks_with_drf_fwhm).
 */
void refit_peaks_from_right_click( const std::shared_ptr<PeakModel> &model,
                                   const std::shared_ptr<const SpecUtils::Measurement> &data,
                                   const std::shared_ptr<const SpecMeas> &prefsMeas,
                                   const double rightClickEnergy,
                                   const RefitPeakType type );

/** Sets all peaks in the ROI pointed to by the passed in energy, to the FWHM specified by the DRF, then refits the peaks.
 
 Assumes you are in the Wt app primary thread.
 */
void refit_peaks_with_drf_fwhm( InterSpec * const interspec, const double rightClickEnergy );
  
/** Returns the energy of its assigned source gamma line, or if the peak doesnt have assigned gamma line,
 then will use `ref_line_hint` to look for matching displayed or dynamic reference lines, and finally
 will look for displayed referfence lines.
 
 Returns a negative value if none can be found
 */
float source_or_reference_line_near_peak_energy( InterSpec * const interspec,
                                                const PeakDef &peak,
                                                const std::string &ref_line_hint );
  
/** Returns the reference line info, and index for the specific reference line
 
 @param only_nuclide If true, then only lines with a parent nuclide, who are a gamma or xray, will be considered
 @param ref_line_hint If non-empty, will be the prefered reference line, or if dynamic reference lines are active, will look through those for this source.
 
 Example usage:
 ```
 auto refline = reference_line_near_peak( interspec, peak, false, "" );
 if( refline.first )
 {
   ReferenceLineInfo::RefLine &line = refline.first->m_ref_lines[refline.second];
   ...
 }else
 {
   // No line found
 }
 ```
 */
std::pair<std::unique_ptr<ReferenceLineInfo>,int> reference_line_near_peak( 
                                                                  InterSpec * const interspec,
                                                                  const PeakDef &peak,
                                                                  const bool only_nuclide,
                                                                  const std::string &ref_line_hint );
  
/** Returns the reference line nuclide and energy near the given energy, that the user probably intends.
   
  Intended to be called with the energy of a users click - takes into account detectors resolution and nuclide yields.
  Must be called from the main Wt application thread.
 
  @param viewer The InterSpec instance the click is from.
  @param energy The energy of the click
  @param hint_parent If non-empty, this ref-line (or dynamic reference line) will be the prefered source.
   
  @returns The nuclide, its age, and energy of the reference line.  If not near a line, or no reference line, or a non-nuc reference
          line is showing, will return {nullptr, 0.0, 0.0f}.
   
  \sa PeakSearchGuiUtils::source_or_reference_line_near_peak_energy
*/
std::tuple<const SandiaDecay::Nuclide *, double /* age */, float /* energy */>
  nuclide_reference_line_near( InterSpec *viewer, const float energy, const std::string &hint_parent );
  
  
/** Set the peak nearest `rightClickEnergy` to preferably its assigned gamma energy, or if none assigned, to
 nearest showing reference photopeak energy, and then refits peak.
 */
void refit_peak_with_photopeak_mean( InterSpec * const interspec,
                                    const double rightClickEnergy,
                                    const std::string &ref_line_hint );
  
/** Changes the continuum type and causes a refit of ROI.
 
 @param interspec The InterSpec instance to work with - it is assumed this function is being called from that apps primary thread.
 @param rightClickEnergy Energy used to identify a peak, that will in turn identify the ROI.
 @param continuum_type the #PeakContinuum::OffsetType
 */
void change_continuum_type_from_right_click( InterSpec * const interspec,
                                            const double rightClickEnergy,
                                            const int continuum_type );

/** The same, for peaks in any PeakModel; see #refit_peaks_from_right_click for `data` and
 `prefsMeas`.  Must be called from the Wt app primary thread.
 */
void change_continuum_type_from_right_click( const std::shared_ptr<PeakModel> &model,
                                             const std::shared_ptr<const SpecUtils::Measurement> &data,
                                             const std::shared_ptr<const SpecMeas> &prefsMeas,
                                             const double rightClickEnergy,
                                             const int continuum_type );

/** Changes the continuum type of a ROI, and does a refit.
 @param interspec The InterSpec instance to work with - it is assumed this function is being called from that apps primary thread.
 @param rightClickEnergy Energy used to identify a peak, that will in turn identify the ROI.
 @param skew_type the #PeakDef::SkewType
*/
void change_skew_type_from_right_click( InterSpec * const interspec,
                                       const double rightClickEnergy,
                                       const int skew_type );

/** The same, for peaks in any PeakModel; see #refit_peaks_from_right_click for `data` and
 `prefsMeas`.  Must be called from the Wt app primary thread.
 */
void change_skew_type_from_right_click( const std::shared_ptr<PeakModel> &model,
                                        const std::shared_ptr<const SpecUtils::Measurement> &data,
                                        const std::shared_ptr<const SpecMeas> &prefsMeas,
                                        const double rightClickEnergy,
                                        const int skew_type );

/** Makes the continuum of `peak` a line through the data on either side of its ROI.

 The peak may be from another spectrum, or program, so only the part of its ROI that is in the range of `data`
 is kept.  Returns false, without changing the peak, if its mean, or all of its ROI, is outside of this range.
 */
bool estimate_linear_continuum( PeakDef &peak, const std::shared_ptr<const SpecUtils::Measurement> &data );

/** Enum to tell #fit_template_peaks where the candidate peaks to fit are
   comming from.  This info will be propagated through to the GUI and influence
   what the user can do and see.
 */
enum class PeakTemplateFitSrc
{
  PreviousSpectrum,
  CsvFile
};//enum class PeakTemplateFitSrc
  

/** Fits the template peaks to the passed in data, and then will open a dialog
  to allow the user to select what peaks they want to keep.

 Performs the (CPU-bound) fitting on the calling thread; results are then posted to
 the session given by \p sessionid via `WServer::post`, where the dialog is constructed.
 The session-thread post resolves the live `InterSpec *` via `InterSpec::instance()`,
 so this function does not take or capture an `InterSpec` pointer.  This makes the
 pointer's lifetime explicit: it is only ever read on the main Wt thread.

 @param data The gamma spectrum to fit the peaks to.  Must be valid spectrum.
 @param template_peaks Candidate peaks to fit.  The peak continuum and amplitude
        will be estimated based off of the data before fitting incase they are
        way off.  The continuum order, source nuclide, color, ROI extent, etc.,
        will all be directly preserved, except the part of a ROI outside of the
        range of the data is cut off, and peaks with a mean outside of this
        range are not used.  The FWHM will be fit for within some
        small range (so input peaks should be reasonably close), the amplitude
        and continuum coefficients will be freely fit for.
 @param original_peaks The original peaks in the spectrum.  These wont be
        altered.  These are the peaks in the spectrum before fitting for the
        template peaks.
 @param fitsrc The source of the template peaks.  Either from a previous
        spectrum or a peak CSV file.  Effects how results are displayed.
 @param sessionid The WApplication session ID to post to, to display results.

 As of 20191028 not particularly well tested.
 */
void fit_template_peaks( std::shared_ptr<const SpecUtils::Measurement> data,
                         std::vector<PeakDef> template_peaks,
                         std::vector<PeakDef> original_peaks,
                         const PeakTemplateFitSrc fitsrc,
                         std::shared_ptr<const PeakFitDetPrefs> fitPrefs,
                         const std::string sessionid );

void prepare_and_add_gadras_peaks(
                        std::shared_ptr<const SpecUtils::Measurement> data,
                        std::vector<PeakDef> gadras_peaks,
                        std::vector<PeakDef> original_peaks,
                        std::shared_ptr<const PeakFitDetPrefs> fitPrefs,
                        std::shared_ptr<const DetectorPeakResponse> drf,
                        const std::string sessionid );

/** Adds a new peak to an existing ROI based on right-click energy.
 * This function handles splitting an existing peak into two peaks at the right-click energy,
 * and refitting the peaks in the ROI.
 * 
 * @param interspec The InterSpec instance to operate on
 * @param rightClickEnergy The energy where the user right-clicked
 * @param ref_line_hint The reference line info from the client-side from the click (may be empty, a user displayed ref line, or kinematic ref line).
 */
void add_peak_from_right_click( InterSpec * const interspec,
                               const double rightClickEnergy,
                               const std::string &ref_line_hint );

}//namespace PeakSearchGuiUtils
#endif //AssignPeaksToRefLine_h
