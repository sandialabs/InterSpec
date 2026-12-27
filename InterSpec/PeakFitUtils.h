#ifndef PeakFitUtils_h
#define PeakFitUtils_h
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

#include <deque>
#include <memory>
#include <string>
#include <vector>

// Forward declarations
class PeakDef;
class SpecMeas;
class InterSpec;
struct PeakFitDetPrefs;
namespace SpecUtils
{
  class Measurement;
  struct EnergyCalibration;
  enum class DetectorType : int;
}


namespace PeakFitUtils
{

/** Gives approximate nominal FWHM for a CsI or NaI detector */
float nai_fwhm_fcn( const float energy );

/** Gives approximate nominal FWHM for a LaBr3 detector */
float labr_fwhm_fcn( const float energy );

/** Gives approximate nominal FWHM for a CZT detector */
float czt_fwhm_fcn( const float energy );

/** Gives approximate nominal FWHM for a HPGe detector */
float hpge_fwhm_fcn( const float energy );

/** The narrowest FWHM, in keV, a semiconductor peak at `energy` (keV) can physically have: the Fano-limited
 charge-carrier statistics of germanium, 2.355*sqrt(F*w*E) with w = 2.96 eV per pair and F = 0.05 (below
 every measured Fano factor of Ge).  Ge has the smallest F*w of any semiconductor (Si, CdTe and CZT are
 larger), so a fitted width below this is a statistical fluctuation, not the detector's resolution.
 */
double ge_fano_limited_fwhm( const double energy );


/** Energies below a photon's own at which its NaI (or CsI) iodine K x-ray escape peaks sit: the
 intensity-weighted K-alpha (28.61/28.32 keV) and K-beta (32.2/33.0 keV) lines.
 */
constexpr double sm_iodine_kalpha_escape_kev = 28.51;
constexpr double sm_iodine_kbeta_escape_kev = 32.35;

/** Iodine K x-ray escape in NaI/CsI: the area of a photon's K-alpha and K-beta escape peaks, each as
 a fraction of that photon's full-energy peak area.  Zero below the iodine K edge (33.17 keV) and
 above 250 keV, where the escape is under 0.4 % of the line and lost in its Compton continuum.  The
 escape is a surface effect, so the fractions barely depend on crystal size; the values follow the
 GADRAS NaI model (K-alpha 9 % at 60 keV, 1.6 % at 122 keV, 0.4 % at 200 keV; K-beta 0.30 of K-alpha).
 */
void nai_iodine_escape_fractions( const double energy, double &kalpha_fraction, double &kbeta_fraction );

/** Escape peaks are modelled only for lines with at least this fraction of their source's strongest
 line's yield; the weak lines of an actinide would otherwise triple the peaks every ROI carries. */
constexpr double sm_iodine_escape_min_relative_yield = 1.0E-3;


enum class CoarseResolutionType : int
{
  /** NaI, CsI */
  Low,

  /** LaBr3 */
  LaBr,

  /** CZT */
  CZT,

  /** Generic medium resolution (CZT or LaBr3) */
  MedRes,

  /** Not HPGe, but could be NaI, CsI, LaBr, or CZT.
   Returned by the FWHM-based classifier when it can distinguish HPGe from non-HPGe,
   but cannot further resolve which non-HPGe type.
   */
  LowOrMedRes,

  /** HPGe */
  High,

  /** Unknown */
  Unknown
};//enum class CoarseResolutionType

  
/** Guesses the detector class from the widths of fitted peaks, each voting with its significance.  With
 `data` (the spectrum the peaks were fit to) a peak's significance is its chi2-weighted detection
 significance (see `PeakFitLM::peak_detection_significance`), otherwise its area over the area uncertainty.
 */
CoarseResolutionType coarse_resolution_from_peaks( const std::vector<std::shared_ptr<const PeakDef>> &peaks,
                                                   const std::shared_ptr<const SpecUtils::Measurement> &data = nullptr );

/** Convenience function */
CoarseResolutionType coarse_resolution_from_peaks( const std::deque<std::shared_ptr<const PeakDef>> &peaks,
                                                   const std::shared_ptr<const SpecUtils::Measurement> &data = nullptr );

/** For a spectrum of an unknown detector: `coarse_resolution_from_peaks`, except that a detector whose peaks are too wide for
 any HPGe, if nearer to HPGe's than to a usual CZT's widths, is a CZT (an H3D M400).  Only if the spectrum itself
 (`PeakFitSpec::initial_lowres_highres_classify`) does not say HPGe either. */
CoarseResolutionType guess_type_from_search_peaks( const std::deque<std::shared_ptr<const PeakDef>> &peaks,
                                                   const std::shared_ptr<const SpecUtils::Measurement> &data );
  
  
/** Tries to guess if the passed in spectrum is from a high-resolution system (i.e., HPGe), or a lower resolution system.

 Primarily intended to determine defaults for peak-fitting.

 Currently looks at number of channels and/or average channel width, but may look at actual spectrum features for ambiguous cases
 in the future.

 For a more detailed classification, see \c classify_det_type or \c coarse_det_type.
 */
bool is_high_res( const std::shared_ptr<const SpecUtils::Measurement> &meas );


/** Tries to determine if the current foreground spectrum is from a high-resolution system (i.e., HPGe), or a lower resolution system.
 Must only be called from the Wt application thread.

 For a more detailed classification, see \c classify_det_type or \c coarse_det_type.
 */
bool is_likely_high_res( InterSpec *viewer );


/** Classifies a spectrum's detector type based on peak FWHMs and optionally spectrum metadata.

 Uses GA-optimized parameters to compare measured peak widths against reference FWHM curves
 for each detector type, with relative distance weighting and confidence thresholds.

 @param peaks Candidate or fitted peaks to classify from
 @param spectrum Optional spectrum for supplementary metadata analysis (channel count, keV/channel).
                 If null, only FWHM-based classification is performed.
 @return The classified detector resolution type
 */
CoarseResolutionType classify_det_type(
  const std::vector<PeakDef> &peaks,
  const std::shared_ptr<const SpecUtils::Measurement> &spectrum = nullptr );


/** The resolution class a parsed `SpecUtils::DetectorType` implies, or `Unknown` when the model
 does not pin one down (an ambiguous or unrecognised type).

 Split out of #coarse_det_type's first tier so that callers holding a detector *model* - rather
 than a spectrum - can use the same mapping instead of keeping a second list of model names.
 */
CoarseResolutionType coarse_type_for_detector_type( const SpecUtils::DetectorType type );


/** For a `SpecUtils::DetectorType` whose units come with different crystals, the class other than
 #coarse_type_for_detector_type's: LaBr for an identiFINDER of unknown model, an Exploranium (GR-135
 is NaI, GR-130 LaBr3), an RSI system, a SAM 940 or a SAIC unit; NaI for the FLIR units SpecUtils
 types as Interceptor (the R440 and R700 have NaI).  Unknown for a type with one crystal.
 */
CoarseResolutionType alternate_type_for_detector_type( const SpecUtils::DetectorType type );


/** Whether `text` contains `keyword` as a whole word (case-insensitive), where a word boundary is
 any non-letter character.  E.g., "NaI" is found in "3x3 NaI(Tl)" and "3x3NaI", but not "Original".

 Used by #coarse_det_type to search spectrum-file metadata for detector-type keywords.
 */
bool contains_keyword( const std::string &text, const std::string &keyword );


/** The FWHM of the fitted peaks between 250 and 2000 keV, scaled to 662 keV as sqrt(E), in percent
 of 662 keV: the median of the peaks, each weighted by its detection significance (as for
 #coarse_resolution_from_peaks, capped at 20; peaks under 4 sigma are not used).  Above 250 keV the
 widths separate the crystals much better than lower down, where x-ray blends and, for LaBr3, its own
 Ba x-rays look wide.  Returns a negative value if no peak qualifies.
 */
double fwhm_percent_at_662( const std::vector<std::shared_ptr<const PeakDef>> &peaks,
                            const std::shared_ptr<const SpecUtils::Measurement> &data );


/** Where #guess_detector_class got its answer. */
enum class DetectorClassBasis : int
{
  /** The parsed `SpecUtils::DetectorType` is a model with one crystal. */
  FileDetectorType,

  /** Instrument or detector strings in the file name the crystal (e.g., "LaBr3", "Kind: NaI", "H3D"). */
  Metadata,

  /** The widths of the peaks; for a detector type whose units have different crystals (see
   #alternate_type_for_detector_type), the widths chose between them. */
  PeakWidths,

  /** No usable peaks, but more channels than a scintillator spectrum has. */
  ChannelCount,

  /** Could not tell. */
  None
};//enum class DetectorClassBasis

/** E.g., "file detector type", "metadata", "peak widths". */
const char *to_str( const DetectorClassBasis basis );


struct DetectorClassGuess
{
  CoarseResolutionType type = CoarseResolutionType::Unknown;
  DetectorClassBasis basis = DetectorClassBasis::None;
};//struct DetectorClassGuess


/** Guesses the detector class (crystal), for choosing a stand-in detector response when a spectrum
 has none.  Does not change #coarse_det_type, which sets peak-fit preferences app-wide; this one uses
 more of the file metadata, and peak widths that tell NaI, LaBr3 and CZT apart:
 1. A `SpecUtils::DetectorType` with one crystal.
 2. Crystal names in any metadata string (instrument, detector descriptions and names, remarks,
    titles) and model names in the manufacturer/model/type strings (e.g., "Detective", "LGH", "H3D").
 3. For a detector type whose units have different crystals, the one of them the widths agree with
    (#fwhm_percent_at_662; the type's own class if there are no usable peaks).
 4. The widths alone, or with no usable peaks, a channel count only HPGe spectra have.
 Widths that cannot be told apart (CZT or LaBr3; pixelated CZT or HPGe in a spectrum with up to 4096
 channels), or scintillator widths in a spectrum binned like an HPGe one, give MedRes or Unknown.

 The thresholds were measured on ~18,000 field and lab spectra (NaI, LaBr3, CZT, HPGe).
 Touches no session state, so may be called from any thread.

 @param meas  The spectrum the peaks were fit to (for peak significances and the channel count).
 @param spec  The file (detector type and metadata); may be null.
 @param peaks The peaks to measure widths from, e.g., the automated-search peaks.
 */
DetectorClassGuess guess_detector_class( const std::shared_ptr<const SpecUtils::Measurement> &meas,
                                         const std::shared_ptr<const SpecMeas> &spec,
                                         const std::vector<std::shared_ptr<const PeakDef>> &peaks );


/** Determines the coarse detector resolution type using a three-tier approach:
 1. Check SpecUtils::DetectorType from file parsing (most reliable)
 2. Search instrument metadata strings for detector-type keywords
 3. Use GA-optimized FWHM-based classification on candidate peaks

 @param meas The spectrum measurement to classify
 @param spec The SpecMeas file (for detector_type, instrument strings, etc.)
 @return The classified detector resolution type
 */
CoarseResolutionType coarse_det_type(
  const std::shared_ptr<const SpecUtils::Measurement> &meas,
  const std::shared_ptr<const SpecMeas> &spec );


/** Returns the effective detector resolution type for use in peak fitting.

 Returns `prefs->m_det_type` when `prefs` is non-null and has a known (non-Unknown) det_type.
 Otherwise (null prefs, or prefs with `m_det_type == Unknown`) classifies from the spectrum
 data via `coarse_det_type(meas, spec)`.

 Use this at peak-fit entry points (double-click, ctrl-drag, refit, etc.) so that loaded
 files with no detector metadata (e.g. CSV) don't carry `Unknown` all the way into the
 fitter — which would have it use generic low-res defaults and reject narrow HPGe peaks.

 @param prefs The (possibly null) PeakFitDetPrefs from the SpecMeas / DRF.
 @param meas  The displayed gamma measurement (for FWHM-based fallback classification).
 @param spec  The SpecMeas (for detector_type/instrument-string-based classification).
 */
CoarseResolutionType effective_det_type(
  const std::shared_ptr<const PeakFitDetPrefs> &prefs,
  const std::shared_ptr<const SpecUtils::Measurement> &meas,
  const std::shared_ptr<const SpecMeas> &spec );


/** Returns `prefs` when it has a known det_type; otherwise a copy of it (or default prefs, if null)
 with `m_det_type` set from `effective_det_type(...)`.

 For handing prefs to fitters that read `m_det_type` themselves (e.g.,
 `FitPeaksForNuclides::fit_peaks_for_nuclides`), so they and the caller agree on the type.
 */
std::shared_ptr<const PeakFitDetPrefs> prefs_with_effective_det_type(
  const std::shared_ptr<const PeakFitDetPrefs> &prefs,
  const std::shared_ptr<const SpecUtils::Measurement> &meas,
  const std::shared_ptr<const SpecMeas> &spec );


/** Finds the channel range over which the spectrum holds actual spectroscopic data.

 Below the lower extent is electronic-noise / low-energy junk; above the upper extent the
 spectrum has run out of counts.  The lower extent uses a resolution-aware, statistically
 thresholded second-derivative estimator (see the implementation comment); the upper extent
 walks down from the top until the counts per channel stay above a floor.

 Requires a valid energy calibration and at least 7 channels.

 @param meas          The spectrum to examine.
 @param lower_channel Set to the first channel of real spectroscopic data.
 @param upper_channel Set to the last channel of real spectroscopic data.
 @returns Whether an extent could be determined; `lower_channel`/`upper_channel` are only
          meaningful when this returns true.
 */
bool find_spectroscopic_extent( std::shared_ptr<const SpecUtils::Measurement> meas,
                               size_t &lower_channel,
                               size_t &upper_channel );


/** The channel of an energy, for the limits of a ROI, which can be at, or past, an end of the spectrum.

 `EnergyCalibration::channel_for_energy(...)` throws for these if the calibration is given by its channel edges, so they are
 put at the end of the spectrum then; the other types of calibration extrapolate, which is left as it is.
 */
double channel_for_energy_in_spectrum( const SpecUtils::EnergyCalibration &cal, const double energy );
}//namespace PeakFitUtils

#endif //PeakFitUtils_h
