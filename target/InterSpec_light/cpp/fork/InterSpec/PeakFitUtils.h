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
namespace SpecUtils{ class SpecFile; }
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

  
CoarseResolutionType coarse_resolution_from_peaks( const std::vector<std::shared_ptr<const PeakDef>> &peaks );

/** Convenience function */
CoarseResolutionType coarse_resolution_from_peaks( const std::deque<std::shared_ptr<const PeakDef>> &peaks );
  
  
/** Tries to guess if the passed in spectrum is from a high-resolution system (i.e., HPGe), or a lower resolution system.

 Primarily intended to determine defaults for peak-fitting.

 Currently looks at number of channels and/or average channel width, but may look at actual spectrum features for ambiguous cases
 in the future.

 For a more detailed classification, see \c classify_det_type or \c coarse_det_type.
 */
bool is_high_res( const std::shared_ptr<const SpecUtils::Measurement> &meas );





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


/** Whether `text` contains `keyword` as a whole word (case-insensitive), where a word boundary is
 any non-letter character.  E.g., "NaI" is found in "3x3 NaI(Tl)" and "3x3NaI", but not "Original".

 Used by #coarse_det_type to search spectrum-file metadata for detector-type keywords.
 */
bool contains_keyword( const std::string &text, const std::string &keyword );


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
  const std::shared_ptr<const SpecUtils::SpecFile> &spec );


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
  const std::shared_ptr<const SpecUtils::SpecFile> &spec );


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
