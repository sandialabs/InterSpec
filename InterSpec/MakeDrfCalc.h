#ifndef MakeDrfCalc_h
#define MakeDrfCalc_h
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
#include <cmath>
#include <atomic>
#include <chrono>
#include <iosfwd>
#include <limits>
#include <memory>
#include <string>
#include <vector>
#include <utility>
#include <optional>
#include <functional>

#include "SpecUtils/SpecFile.h"

#include "InterSpec/PeakDef.h"
#include "InterSpec/MakeDrfFit.h"
#include "InterSpec/DetectorEfficiency.h"
#include "InterSpec/DetectorPeakResponse.h"

class PeakDef;
class SpecMeas;
struct Material;
struct PeakFitDetPrefs;
class MeasuredDrfPoints;
namespace SandiaDecay{ struct Nuclide; }
namespace ceelo{ struct GeometryDescriptor; class DetectorResponse; }

/** The non-GUI core of the "Create Detector Response Function" tool: turning measured peak
 efficiency points into the points the efficiency equation is fit to, and assembling the DRF from
 the fit results.  Kept free of Wt so it can be exercised (and validated against Monte Carlo) in
 unit tests.
 */
namespace MakeDrfCalc
{
  /** How the user described the detector. */
  struct GeometryChoice
  {
    /** The full detector geometry when the user entered one; null for the flat-disk description
     (just a diameter, and optionally a setback). */
    std::shared_ptr<const ceelo::GeometryDescriptor> geometry;

    /** The diameter the efficiency curve is quoted against, PhysicalUnits - the DRF's stated
     detector diameter: the one entered for a plain flat disk, the active crystal face's
     (2*CeeLoUtils::activeFaceRadius) for Make Detector Response's geometry mode.  Used by the
     flat-disk model, as the far-field footing of the kernel factor (see #intrinsicFitPoints), and
     recorded on the DRF either way. */
    double diameter = 0.0;

    /** Distance from the detector face to the (active) crystal, PhysicalUnits; flat-disk model only
     (with a full geometry it follows from the layers and front dead layer -
     CeeLoUtils::activeFaceSetback). */
    double setback = 0.0;

    /** True for the fixed-geometry (e.g. activity per area) efficiency types: the measured points
     already are what the equation describes, no source geometry is divided out. */
    bool fixedGeometry = false;

    /** The number of identical detector elements, combined into one spectrum (one live time), that the
     geometry (or diameter) is one of, or an empirical scale - DetectorPeakResponse::efficiencyMultiple.
     Not detectors recorded as separate spectra: InterSpec sums those with their live times, which
     leaves one detector's efficiency.  The measured points are the
     whole detector's, so #intrinsicFitPoints divides it out and the fitted equation is per element. */
    double efficiencyMultiple = 1.0;
  };//struct GeometryChoice


  /** A gamma line counts toward the nearest fit peak in its spectrum when within this many of the
   peak's sigma - the rule the Activity/Shielding fit uses. */
  constexpr double sm_photopeakClusterSigma = 1.25;

  /** A source's decay during the measurement is corrected for when the measurement's real time
   exceeds this fraction of its half-life - the Activity/Shielding fit's default rule. */
  constexpr double sm_decayDuringMeasFraction = 0.005;


  /** A calibration source in one source spectrum, as the user described it. */
  struct CalSource
  {
    /** Null for a source given only by its activity: each of its peaks then carries the branching
     ratio the user entered (#SamplePeak::userBr). */
    const SandiaDecay::Nuclide *nuclide = nullptr;

    /** Activity at the start of the measurement (PhysicalUnits), and its fractional 1-sigma
     uncertainty. */
    double activity = 0.0;
    double fracActivityUncert = 0.0;

    /** Age at the start of the measurement, PhysicalUnits; only used with a nuclide. */
    double age = 0.0;

    /** Source to detector face, and its 1-sigma uncertainty, PhysicalUnits; air attenuation uses
     the distance.  Negative for the fixed-geometry efficiency types. */
    double distance = -1.0;
    double distanceUncert = 0.0;

    /** Shielding around the source: a named material and its thickness (PhysicalUnits) or, with no
     material, an atomic number and areal density (PhysicalUnits); an atomic number below 1 or a
     zero areal density is no shielding. */
    std::shared_ptr<const Material> shieldMaterial;
    double shieldThickness = 0.0;
    double shieldAtomicNumber = 0.0;
    double shieldArealDensity = 0.0;

    /** False when the inputs have a problem.  Then the source's own peaks are left out, and so are
     peaks of the other sources its lines would add more than a trace to (that can't be corrected for
     without knowing its activity). */
    bool usable = true;
  };//struct CalSource


  /** A fit peak in a source spectrum. */
  struct SamplePeak
  {
    std::shared_ptr<const PeakDef> peak;

    /** Index into #SampleInput::sources of the source this peak's efficiency is for; negative when
     the peak is not used for the efficiency.  Unused peaks still matter: each gamma line counts
     toward the nearest of ALL the spectrum's peaks. */
    int source = -1;

    /** For a peak of a source without a nuclide: the branching ratio the user entered; negative if
     none (or it isn't valid). */
    double userBr = -1.0;
  };//struct SamplePeak


  /** A fit peak in a background spectrum. */
  struct BackgroundPeak
  {
    std::shared_ptr<const PeakDef> peak;

    /** Live time of the background spectrum the peak is in, seconds. */
    double liveTime = 0.0;

    /** Identifies that background spectrum: its live time counts once however many of its peaks
     match a source peak (e.g., a doublet). */
    size_t spectrum = 0;
  };//struct BackgroundPeak


  /** A source spectrum (one or more samples of a file, summed), with its peaks and sources. */
  struct SampleInput
  {
    std::vector<CalSource> sources;
    std::vector<SamplePeak> peaks;

    /** Live and real time, seconds; decay during the measurement is computed over the real time. */
    double liveTime = 0.0;
    double realTime = 0.0;
  };//struct SampleInput


  /** What one of the peaks used for the efficiency gave. */
  struct PeakPoint
  {
    enum class Status
    {
      /** #measured holds the efficiency point. */
      Used,

      /** The peak's source has no nuclide, and no branching ratio was entered for the peak. */
      NoUserBranchRatio,

      /** An unusable source (#interferer) would add more than a trace of gammas to the peak. */
      NeedsUnusableSource,

      /** The sources put no gammas into the peak (e.g., a short-lived source decayed away by the
       dates entered, or no line of the nuclide is near the peak). */
      NoSourceGammas,

      /** Nothing is left of the peak after subtracting the background. */
      NoNetArea
    };//enum class Status

    /** Index of the peak in #SampleInput::peaks. */
    size_t peak = 0;

    Status status = Status::Used;

    /** For NeedsUnusableSource: index of the unusable source in #SampleInput::sources. */
    int interferer = -1;

    /** keV: the energy of the gamma assigned to the peak, else (no source assigned) its mean. */
    double energy = 0.0;

    /** Gammas per second from all the spectrum's sources that land in the peak, after their
     shielding and the air, but before the source geometry - and its fractional 1-sigma uncertainty
     from the source activities. */
    double sourceRate = 0.0;
    double fracSourceUncert = 0.0;

    /** Peak area after any background subtraction, and its 1-sigma uncertainty. */
    double peakArea = 0.0;
    double peakAreaUncert = 0.0;

    /** Summed area of the matching background peaks, and the summed live time of the background
     spectra they are in; zero when there is no background to subtract. */
    double bkgArea = 0.0;
    double bkgLiveTime = 0.0;

    /** Whether the FWHM fit uses the peak: not a data-defined peak, which has no width, nor 511 keV
     annihilation photons, which are Doppler broadened whatever made the positron. */
    bool useForFwhm = false;

    /** For a Used peak, the absolute-efficiency point with its provenance, but for the caller's
     identity strings (sourceKey, fileName, sampleNumbers). */
    MeasuredEffPoint measured;
  };//struct PeakPoint


  /** The efficiency the peaks of one source spectrum give. */
  struct SampleResult
  {
    /** One entry per peak with a source, other than those of unusable sources, in peak order. */
    std::vector<PeakPoint> points;

    /** Sources found unusable while computing (index into #SampleInput::sources, and why); they act
     as if marked unusable. */
    std::vector<std::pair<size_t,std::string>> sourceErrors;
  };//struct SampleResult


  /** The absolute efficiency each of a source spectrum's peaks gives: its net area over the gammas
   the spectrum's sources put into it during the measurement.

   - Each gamma line of a source counts toward the nearest of the spectrum's peaks, if within
     #sm_photopeakClusterSigma of its sigma (as the Activity/Shielding fit does), so a line between
     two peaks counts once, and every source's lines in a peak are counted.
   - The decay during the measurement is corrected for when the real time exceeds
     #sm_decayDuringMeasFraction of the source's half-life.
   - The source's shielding, and the air (if `airAttenuation`) over its distance, are divided out.
   - Background peaks within 1.5 sigma (or assigned the same gamma) are subtracted, as the rate of
     their summed area over the summed live time of the spectra they are in.
   */
  SampleResult samplePoints( const SampleInput &sample,
                             const std::vector<BackgroundPeak> &background,
                             const bool airAttenuation );


  /** The number of efficiency or FWHM equation terms offered by default for `npoints` points: two
   fewer than the points (one, with three points), so chi2/dof says something about the curve; at
   least min(npoints,2), and at most `maxTerms`.  Zero with no points. */
  int defaultEquationTerms( const int npoints, const int maxTerms );


  /** Same, for the efficiency equation: but points at the same energy, from the same source at other distances, do not say more
   about the shape of the curve between the energies.  So it is also at most two fewer than the different energies, or one
   fewer, with three or four of them (with one or two, as many). */
  int defaultEfficiencyTerms( const std::vector<MakeDrfFit::EffFitPoint> &points, const int maxTerms );


  /** The far-field intrinsic efficiency each absolute measured point corresponds to, ready to be
   fit: absolute efficiency divided by the geometric factor of its own source distance - the
   flat-disk solid angle fraction, or with a full geometry the kernel factor of
   CeeLoUtils::GeometryKernel::intrinsicFactor quoted against `geom.diameter` (so points taken at
   different distances land on one curve, near-field effects included, that the DRF's flat-disk
   model reads back in the far field).  A point's distance uncertainty becomes a fractional
   efficiency uncertainty through the factor's distance slope, correlated within its source.

   Energies are keV, or MeV when `inMeV`.  Points without a distance are skipped unless
   `geom.fixedGeometry`.  Throws std::runtime_error when the geometry is unusable.
   */
  std::vector<MakeDrfFit::EffFitPoint> intrinsicFitPoints( const MeasuredDrfPoints &points,
                                                           const GeometryChoice &geom,
                                                           const bool inMeV );


  /** How one measured efficiency point compares with the fitted curve.  Computed once, by
   #efficiencyResiduals, so the charts, the reference sheet, and any tool all show the same numbers.
   Fields are NaN when not computed (e.g., before there is a fitted curve).
   */
  struct EffResidual
  {
    /** The point's efficiency and the curve's, on the footing the curve was fit on (see
     #intrinsicFitPoints): per element, and intrinsic for a far-field DRF. */
    double measured = std::numeric_limits<double>::quiet_NaN();
    double fit = std::numeric_limits<double>::quiet_NaN();

    /** The point's total fractional 1-sigma: statistical, certificate, and distance combined. */
    double measFracUncert = std::numeric_limits<double>::quiet_NaN();

    /** The curve's fractional 1-sigma at the point's energy, from the coefficient covariance as
     stored (Birge scaled, as the chart's band is); NaN when there is no usable covariance. */
    double fitFracUncert = std::numeric_limits<double>::quiet_NaN();

    /** measured/fit - 1: what the residual strip plots (as a percent). */
    double relative = std::numeric_limits<double>::quiet_NaN();

    /** The error bar of #relative, from the measurement alone: (measured/fit)*measFracUncert. */
    double relativeUncert = std::numeric_limits<double>::quiet_NaN();

    /** (measured - fit) in units of its own 1-sigma; see #efficiencyResiduals. */
    double pull = std::numeric_limits<double>::quiet_NaN();

    /** Whether the point was one the curve was fit to. */
    bool usedInFit = true;

    bool valid() const { return std::isfinite( relative ); }
  };//struct EffResidual


  /** The fractional 1-sigma of the fitted curve at `energy` (in the fit's energy units), linearly
   propagated from the coefficient covariance as stored (so Birge scaled); negative when there is no
   usable covariance, or no curve.
   */
  double efficiencyFracUncert( const double energy, const MakeDrfFit::EffFitResult &fit );


  /** How each of `points` (as given to the fit: the fit's energy units, see #intrinsicFitPoints)
   compares with `fit`'s curve; one entry per point, in order.  `usedInFit`, if not empty, is
   parallel to `points` and says which the curve was fit to (all, if empty).

   The pull of a point the curve was fit to is (m - f)/sqrt(sigma_m^2 - sigma_f^2): the curve was
   pulled toward the point, so their difference varies less than the point does (for a linear
   least-squares fit with the data covariance V, Var(y - yhat) = V - X (X'V^-1 X)^-1 X', exactly).
   sigma_f here is from the covariance without the Birge scale, so a pull is in units of the stated
   uncertainties - scatter beyond them shows as large pulls, rather than being scaled away.  When
   that difference is not positive (rounding, or a curve with as many terms as points), it falls
   back to the form for a point not fit to: (m - f)/sqrt(sigma_m^2 + sigma_f^2), with the stored
   (Birge-scaled) sigma_f, as the band shows.
   */
  std::vector<EffResidual> efficiencyResiduals( const std::vector<MakeDrfFit::EffFitPoint> &points,
                                                const MakeDrfFit::EffFitResult &fit,
                                                const std::vector<bool> &usedInFit = {} );


  /** A peak's efficiency point as the efficiency charts (and their images) draw it: what the point
   was computed from, and how it compares with the curve.  Free of Wt, so tools can build chart
   input without a GUI.
   */
  struct EffDataPoint
  {
    /** Energy, in keV, of peak. */
    float energy = 0.0f;

    /** Live time, in seconds, of spectrum peak belongs to. */
    float livetime = 0.0f;

    /** Fit counts in the peak; does not include continuum area. */
    float peak_area = 0.0f;

    /** Uncertainty in peak counts; e.g. usually ~sqrt(counts_in_peak).
        If you background subtracted, make sure to include background error to.
     */
    float peak_area_uncertainty = 0.0f;

    /** Full width at half maximum (eg 2.35*gaus_sigma), in keV, of the peak. */
    float peak_fwhm = 0.0f;

    /** Uncertainty, in keV, of FWHM.  Zero or less means dont use. */
    float peak_fwhm_uncertainty = 0.0f;

    /** The gammas emmitted into 4pi by the source at the energy (or at least
        that contribute to the peak).
     */
    float source_count_rate = 0.0f;

    /** Source assay uncert, in CPS. Zero or less means dont use. */
    float source_count_rate_uncertainty = 0.0f;

    /** Distance from source to detector face. */
    float distance = 0.0f;

    /** Tooltip for data point about the source, ex. "22 uCi Cs137 @ 1.2m" */
    std::string source_information;

    /** CSS color of the peak for this data point; empty for the default. */
    std::string peak_color;

    /** If zero or negative, then background subtraction was not done.
       Otherwise the background peak area is indicated here.
     */
    float background_peak_area = 0.0f;

    /** Must be >0 for background peak subtraction to be done. */
    float background_peak_live_time = 0.0f;

    /** What divides this point's absolute efficiency to give the intrinsic efficiency the curve
     describes; zero or negative for the flat-disk solid angle of the chart's detector diameter and
     setback.  A full-geometry fit divides by CeeLoUtils::GeometryKernel::intrinsicFactor instead
     (see MakeDrfCalc::intrinsicFitPoints), and its points belong under the curve on that footing.
     */
    double geometric_factor = -1.0;

    /** Whether the FWHM fit uses this point's peak: false for a data-defined peak, which has no
     width, and for 511 keV annihilation photons, which are Doppler broadened. */
    bool use_for_fwhm_fit = true;

    /** Whether the efficiency curve was fit to this point; points that were not are drawn hollow,
     for comparison only. */
    bool used_in_fit = true;

    /** The coincidence-summing factor this point's efficiency is divided by, and its cascade and
     pile-up parts (see MeasuredEffPoint::summingFactor); all 1 when it was not corrected. */
    double summing_factor = 1.0;
    double cascade_factor = 1.0;
    double pileup_loss = 1.0;

    /** How the point compares with the curve; not valid until there is one. */
    EffResidual residual;
  };//struct EffDataPoint

  /** Everything #assembleDrf needs besides the points and geometry. */
  struct FitResults
  {
    /** Efficiency equation fit (energy units per `effInMeV`). */
    MakeDrfFit::EffFitResult eff;
    bool effInMeV = true;

    /** Energy range (keV) the equation is valid over - normally the lowest/highest peak used. */
    float lowerEnergy = 0.0f, upperEnergy = 0.0f;

    /** FWHM fit; `fwhm.coefs` empty when there is none. */
    MakeDrfFit::FwhmFitResult fwhm;
    DetectorPeakResponse::ResolutionFnctForm fwhmForm = DetectorPeakResponse::kNumResolutionFnctForm;

    DetectorPeakResponse::EffGeometryType geometryType = DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic;

    std::shared_ptr<const PeakFitDetPrefs> peakFitPrefs;

    /** The pile-up resolving time the points were corrected for summing with (see MakeDrfSumming.h),
     which the DRF then carries (DetectorPeakResponse::pileupResolvingTime); empty if none. */
    std::optional<DetectorPeakResponse::PileupResolvingTime> pileupResolvingTime;
  };//struct FitResults


  /** Builds the DRF: the fitted equation with its full coefficient covariance, the FWHM equation
   with its uncertainties, the raw measured points (and source table) for provenance, the geometry,
   and a CeeLo response - `mcResponse` grounded to the raw points when one was generated, else
   (with a full geometry) the instant curve-transfer response anchored on the fitted curve with its
   covariance (CeeLoUtils::curveAnchorWithCovarianceForDrf).  A flat-disk description gets no
   response.

   Throws std::runtime_error when the fit results cannot make a valid DRF.
   */
  std::shared_ptr<DetectorPeakResponse> assembleDrf( const std::string &name,
                                                     const std::string &description,
                                                     const MeasuredDrfPoints &points,
                                                     const GeometryChoice &geom,
                                                     const FitResults &fit,
                                                     std::shared_ptr<ceelo::DetectorResponse> mcResponse );


  /** The instant curve-transfer response #assembleDrf gives a DRF with a full geometry and no Monte
   Carlo response: `drf`'s fitted curve carried to every position through `geometry`, anchored on
   that curve with its covariance (CeeLoUtils::curveAnchorWithCovarianceForDrf).  `drf` should carry
   no response (a total efficiency would be taken from it).  Throws std::runtime_error on failure.
   */
  std::shared_ptr<ceelo::DetectorResponse> curveTransferResponse( const std::shared_ptr<const DetectorPeakResponse> &drf,
                                                                  const ceelo::GeometryDescriptor &geometry );


  /** The geometry `drf` describes itself with, ready to hand to #intrinsicFitPoints or
   #refitEfficiencyFromPoints: its geometry descriptor (when it has one and is far-field), diameter,
   setback, and whether it is a fixed-geometry type.
   */
  GeometryChoice geometryChoiceForDrf( const DetectorPeakResponse &drf );


  /** Re-fits `drf`'s efficiency equation to `points` and installs the result: the equation, its
   coefficient covariance (the authoritative uncertainty of an equation curve), the block covariance
   the points imply (kept as the fallback for other representations), the points themselves, and the
   energy range they span.

   This is the ONLY way the measured points and the curve are allowed to change together outside the
   Create-DRF tool - editing the points and re-interpolating them as the curve would silently swap an
   intrinsic curve for absolute measurements, and editing them without re-fitting would leave the
   refit source describing a curve nobody would get back.

   Everything else about the DRF is left exactly as it was: geometry, diameter, setback, geometry
   type, flags, FWHM, DRF source, timestamps, and any attached CeeLo response (which the caller is
   responsible for regenerating or detaching - it answers every query while attached).

   @param nterms Number of equation terms; <= 0 keeps however many the current curve has.
   @param warnings Receives the fit's non-fatal warnings, if any.
   Throws std::runtime_error (leaving `drf` untouched) when the points cannot be fit.
   */
  void refitEfficiencyFromPoints( DetectorPeakResponse &drf,
                                  const MeasuredDrfPoints &points,
                                  const int nterms,
                                  std::string &warnings );


  /** Live and real time, in seconds, of a set of samples of a spectrum file. */
  struct SampleTimes
  {
    double liveTime = 0.0;
    double realTime = 0.0;
  };//struct SampleTimes

  /** The live and real time the efficiency of a spectrum summed from `samples` and `detectors` of
   `file` is computed with: the live time summed over the samples and detectors, and the real time
   summed over the samples - the detectors of a sample count at the same time, so the longest of
   theirs is the sample's.  Detectors with no spectrum (five or fewer channels) do not count.
   */
  SampleTimes sampleTimes( const SpecUtils::SpecFile &file, const std::set<int> &samples,
                           const std::vector<std::string> &detectors );


  /** The activity (of `nuclide` itself, PhysicalUnits) `elapsedSeconds` after it was `activity` -
   e.g., a certificate's activity brought to the start of a measurement. */
  double decayedActivity( const SandiaDecay::Nuclide * const nuclide, const double activity,
                          const double elapsedSeconds );


  /** The energy a peak's gammas are attributed at: its assigned gamma's, or - with no source
   assigned, or none resolved - its mean; keV. */
  double peakGammaEnergy( const PeakDef &peak );


  /** The age offered for a source whose spectrum changes as it ages, when only its assay date is
   known: old enough for its progeny to have grown in, but at most 20 years; PhysicalUnits. */
  double typicalAgeAtAssay( const SandiaDecay::Nuclide * const nuclide );


  /** The chart/CSV description of a peak #samplePoints gave a point for (`pt` is from `input`):
   everything but #EffDataPoint::source_information, which is user-facing text, and the residual. */
  EffDataPoint effDataPoint( const PeakPoint &pt, const SampleInput &input );


  /** The DRF's provenance record of a calibration source. */
  MeasuredSourceInfo measuredSourceInfo( const CalSource &source, const std::string &sourceKey,
                                         const std::string &assayInfo );


  /** A calibration source, as it was described - e.g., by its certificate.  What a characterization
   file records of a source (see #assembleCalFile), so the work can be picked up again from it. */
  struct SourceSpec
  {
    const SandiaDecay::Nuclide *nuclide = nullptr;

    /** The activity (PhysicalUnits) at `referenceTime`; at the start of the measurement, if there
     is no reference time. */
    double activity = 0.0;

    /** The uncertainty of `activity` as it was stated - a fraction of the activity if
     `activityUncertIsFraction` (it was given as a percentage), else an activity (PhysicalUnits) -
     and the coverage factor (k) it was stated at.  Not positive when no uncertainty was given. */
    double activityUncert = 0.0;
    bool activityUncertIsFraction = false;
    double coverageFactor = 1.0;

    /** When the source had `activity`. */
    std::optional<SpecUtils::time_point_t> referenceTime;

    /** Whether `referenceTime` has a time of day.  If not, whole days are counted to the day of the
     measurement, as Make Detector Response does; if so, the time elapsed to its start. */
    bool referenceHasTimeOfDay = false;

    /** The age of the source at `referenceTime` (or at the start of the measurement, with no
     reference time), PhysicalUnits; negative if not given.  Only matters for a nuclide whose
     spectrum changes as it ages. */
    double ageAtReference = -1.0;

    /** Source to detector face, and its 1-sigma uncertainty, PhysicalUnits; a distance that is not
     positive is none (the fixed-geometry efficiency types). */
    double distance = -1.0;
    double distanceUncert = 0.0;

    /** Shielding around the source: a material (a MaterialDB name) and its thickness, or - with no
     material - an atomic number and an areal density; all PhysicalUnits. */
    std::string shieldMaterial;
    double shieldThickness = 0.0;
    double shieldAtomicNumber = 0.0;
    double shieldArealDensity = 0.0;

    /** Where the values are from: a certificate or serial number, who said so, ... */
    std::string note;

    /** The fractional 1-sigma uncertainty of the activity; zero if none was given. */
    double fracActivityUncert() const;
  };//struct SourceSpec


  /** The source-to-detector distance a spectrum title gives after an "@" (e.g., "U-232 @ 100 cm,
   H=100 cm", "60Co,58.599uCi @ 100cm H=83.5cm", "Cs137@1m 50cm"), PhysicalUnits; negative when it
   has none.  The thickness of a shield after it is not part of it: "Cs137 @ 1 m 2 cm Pb" is 1 m. */
  double distanceFromSpectrumTitle( const std::string &title );


  /** The value of a "key=value" that is within other text - e.g., the 50 cm of "West Rad Lab, Distance = 50 cm, 3 mm Al".

   \param keys The spellings of the key, in lower case; the text may have any case, but the key must be a whole word.
   \param convert Converts text that is only the value, and throws an exception for anything else (e.g.,
          #distanceInText).  Other text may follow the value, but the value does not end within a word or
          number: the "2 m" of "2 months" is not a value.
   \param separators The characters that may be between the key and the value.
   \returns Nothing if the text does not have the key, or there is no value at the first ten places the key is at.
   */
  std::optional<double> keyedValue( const std::string &text, const std::vector<std::string> &keys,
                                    const std::function<double(const std::string &)> &convert,
                                    const std::string &separators = "=" );


  /** As PhysicalUnits::stringToActivity, but for a number that is within other text, so may have something else than its unit
   after it: with a space between them, only the name of a unit is accepted - e.g., "5 uCi" or "5 kBq", but not "5 Cu backing",
   "5 Cubicles", or "5 C", which PhysicalUnits::stringToActivity takes as curie.

   Throws exception if the text is not an activity.
   */
  double activityInText( const std::string &text );


  /** As PhysicalUnits::stringToDistance, but for a distance that is within other text, so may have another length after it - e.g.,
   the "5 mm" of "50 cm 5 mm Pb".  So a second length is only accepted in the unit usually used for the rest of the first one:
   centimeters after meters, or inches after feet.

   Throws exception if the text is not a distance.
   */
  double distanceInText( const std::string &text );


  /** What a GADRAS-style source string says about a calibration source. */
  struct SourceRemarkInput
  {
    const SandiaDecay::Nuclide *nuclide = nullptr;

    /** Activity at the start of the measurement, PhysicalUnits; printed in curies if `useCurie`. */
    double activity = 0.0;
    bool useCurie = true;

    /** Shielding around the source, as an atomic number and areal density (PhysicalUnits). */
    bool hasShielding = false;
    double shieldAtomicNumber = 14.0;
    double shieldArealDensity = 0.0;

    /** The source's age at the start of the measurement, already as text (the GUI localizes it);
     empty to leave the age out (e.g., a nuclide whose spectrum does not change with age). */
    std::string ageText;

    /** Source to detector face, and its uncertainty, PhysicalUnits; not positive to leave out. */
    double distance = 0.0;
    double distanceUncert = 0.0;
  };//struct SourceRemarkInput

  /** The nuclide with the given name, or nullptr if there is none.  Also reads a metastable state that is written with its "m"
   after the element, as GADRAS and #gadrasLikeSourceString do (e.g., "166Hom", or "242Amm2"), which SandiaDecay does not. */
  const SandiaDecay::Nuclide *nuclideWithName( const std::string &name );


  /** A source in the form GADRAS puts in spectrum titles/remarks, plus the distance - e.g.
   "137Cs,10.0 uCi{26.000000,10.000000} Age=2.5 y Distance=25 cm DistanceUncert=1 mm".  What a
   "Source: ..." remark of a calibration file holds, and Make Detector Response reads back.
   */
  std::string gadrasLikeSourceString( const SourceRemarkInput &source );


  /** Reads a source back from the text #gadrasLikeSourceString makes (what follows "Source:" in a
   remark): the nuclide, its activity and age at the measurement, generic shielding, and the
   distance and its uncertainty - each as far as it is there.  Nothing when no nuclide and activity
   can be made of it. */
  std::optional<SourceSpec> sourceFromGadrasLikeString( const std::string &text );


  /** What the title of a spectrum, or a "Source: ..." remark, says of a source; see #sourceFromTitle. */
  struct TitleSource
  {
    /** The nuclide, its activity and age at the measurement, generic shielding, and the distance if given as "Distance=..." -
     each as far as it is there. */
    SourceSpec spec;

    /** The text with the name the source may have in a Source.lib file (e.g., "137CS_A12"); empty if there is none. */
    std::string libraryName;

    /** The parts of the text that should be one of the above, but could not be read. */
    std::vector<std::string> unread;

    /** The one of #unread that is for the activity, or empty; it is not needed if there is a source with the #libraryName. */
    std::string unreadActivity;
  };//struct TitleSource

  /** Reads what a person, or another program, wrote about a source of `nuclide` - e.g., "137Cs,100uC{26,10} Age=2 y, on the
   bench", or "137CS_A12 @ 25 cm".  So less strict than #sourceFromGadrasLikeString, which is for text InterSpec wrote.
   If the text names several nuclides together (e.g., "Cs137 and Co60, 10 uCi, Age=2 y"), only the age and distance are read, as
   it is not known which of them the rest is of.  An activity after another nuclide (e.g., "137Cs, Co60, 5 uCi") is put in
   TitleSource::unread for the same reason.

   \param isRemark If the text is what follows "Source:" in a remark; a number after the comma is then an activity, while in
          a title it may be something else (e.g., "137Cs, 25 cm, 300 s"), so is not put in TitleSource::unread, unless only
          the separators of the number, or what is before it, keep it from being an activity (e.g., "137Cs, 1,500 uCi",
          "137Cs 2,5 uCi", or "137Cs, 10 - 20 uCi"; or "137Cs @ 25 cm, 22C", which may be a temperature).
   \returns Nothing if the text is not of `nuclide`.
   */
  std::optional<TitleSource> sourceFromTitle( const std::string &text, const SandiaDecay::Nuclide *nuclide,
                                              const bool isRemark );


  /** A source of a spectrum of a characterization file. */
  struct CalFileSource
  {
    SourceSpec spec;

    /** Its activity at the start of the spectrum, PhysicalUnits - what the efficiencies were
     computed with; negative if not known.  Written for other readers of the file; not read back,
     since it follows from `spec`. */
    double activityAtMeasurement = -1.0;

    /** The energies (keV, as #peakGammaEnergy gives them) of its peaks that are candidates for the
     efficiency, but that the curve was not fit to: left out, or giving no efficiency (the source
     could not be used, say).  In the file those peaks are, as any other peak not fit to, not
     marked for the efficiency (PeakDef::useForDrfIntrinsicEffFit), so Make Detector Response opens
     the file with the same points in its fit; this tells them from the peaks that were never
     candidates. */
    std::vector<double> peaksNotFitTo;
  };//struct CalFileSource


  /** One spectrum of a characterization file (see #assembleCalFile). */
  struct CalFileSample
  {
    /** The spectrum (summed over the samples/detectors it stands for, if need be); the file gets a
     copy. */
    std::shared_ptr<const SpecUtils::Measurement> spectrum;

    bool isBackground = false;

    /** The spectrum's fit peaks, each with whether it is used for the efficiency. */
    std::vector<std::pair<std::shared_ptr<const PeakDef>,bool>> peaks;

    /** Remarks describing the sources (e.g., "Source: ..."), in the order to write them; they
     replace any remark of the spectrum that contains "Source:".  Other programs (GADRAS) read
     them; InterSpec reads `sources` back, which hold everything. */
    std::vector<std::string> sourceRemarks;

    /** The spectrum's sources, recorded as N42 items (see #assembleCalFile). */
    std::vector<CalFileSource> sources;

    /** Index, in CalFileInput::samples, of the background this spectrum's peaks had subtracted;
     negative when there was none - or when, as in Make Detector Response, the backgrounds are not
     each of a particular spectrum. */
    int background = -1;

    /** False for a spectrum that was left out of the fit as a whole - compared with the curve, but
     neither its points nor its peak widths fit to. */
    bool inFit = true;

    /** Source to detector-face distance, PhysicalUnits, to note in the spectrum's title; not
     positive for none. */
    double titleDistance = -1.0;

    /** Instrument information of the file the spectrum is from; the last sample's is the file's. */
    std::string manufacturer, instrumentId, instrumentType, instrumentModel;
    SpecUtils::DetectorType detectorType = SpecUtils::DetectorType::Unknown;
  };//struct CalFileSample


  struct CalFileInput
  {
    std::vector<CalFileSample> samples;

    /** True for the fixed-geometry efficiency types: spectrum titles then say so, rather than
     giving a distance. */
    bool fixedGeometry = false;

    /** The DRF to embed, if any. */
    std::shared_ptr<DetectorPeakResponse> drf;

    /** Whether the air between each source and the detector was corrected for. */
    bool airAttenuation = true;
  };//struct CalFileInput


  /** Assembles the spectrum file that records a detector characterization: one spectrum per sample
   given, each with its peaks (flagged with whether they were used) and its sources, and the DRF
   embedded - so written as N42-2012 the file is the complete record of the work.

   The sources are recorded as measured items (SpecMeas::radItems), which an N42-2012 file holds in
   the standard's own elements: a source is a `RadItemInformation` - its activity (Bq, with its
   1-sigma uncertainty) the item's quantity, its note the item's description, and its nuclide,
   reference date, the uncertainty as it was stated, age, and shielding the item's characteristics -
   and each spectrum it is in has
   a `RadItemState` giving its distance from the detector face, with the distance uncertainty, the
   activity and age at the start of the spectrum, and how the spectrum was used as that state's
   characteristics.  A source measured unchanged in several spectra is one item.  #parseCalFile is
   the inverse.

   The spectra keep their sample numbers where each then has one of its own (as SpecUtils makes
   them, e.g. for spectra with different start times); otherwise they are numbered in the order
   given, as peaks are kept by sample number.

   Returns nullptr when there is nothing to write.  Throws on error.
   */
  std::shared_ptr<SpecMeas> assembleCalFile( const CalFileInput &input );


  /** What a characterization file (see #assembleCalFile) holds. */
  struct CalFileContents
  {
    struct Sample
    {
      int sampleNumber = 0;

      /** The spectrum of the sample (summed over its detectors, if it has more than one). */
      std::shared_ptr<const SpecUtils::Measurement> spectrum;
      bool isBackground = false;

      /** Its peaks; PeakDef::useForDrfIntrinsicEffFit says which the curve was fit to. */
      std::vector<std::shared_ptr<const PeakDef>> peaks;

      std::vector<CalFileSource> sources;

      /** Index, in #samples, of its background; negative when the file does not say. */
      int background = -1;

      /** False if the file says the spectrum was left out of the fit as a whole. */
      bool inFit = true;
    };//struct Sample

    /** The samples that have a spectrum, in sample number order. */
    std::vector<Sample> samples;

    /** The response the file itself has (SpecMeas::detectorFromFile) - not one chosen for it since. */
    std::shared_ptr<const DetectorPeakResponse> drf;

    /** Instrument information of the file. */
    std::string manufacturer, instrumentId, instrumentType, instrumentModel;
    SpecUtils::DetectorType detectorType = SpecUtils::DetectorType::Unknown;

    /** Whether the air was corrected for, if the file says.  Its item records say so only when it was
     not: absent, it was (or the geometry is fixed, where there is no air to correct for). */
    std::optional<bool> airAttenuation;

    /** Whether the sources are from the file's item records - else from its "Source: ..." remarks
     and spectrum titles (files of before the items were written), which hold less: the activity
     at the measurement, with no uncertainty. */
    bool sourcesFromItems = false;

    /** What could not be made sense of. */
    std::vector<std::string> warnings;
  };//struct CalFileContents

  /** Reads back what #assembleCalFile recorded. */
  CalFileContents parseCalFile( const SpecMeas &file );


  /** The sources the item records of `file` give for the spectrum of `samples` (see
   #assembleCalFile); empty when it has none. */
  std::vector<CalFileSource> calFileSources( const SpecMeas &file, const std::set<int> &samples );


  /** A spectrum, and its peaks, of #fitSharedSkew. */
  struct SkewFitSpectrum
  {
    std::shared_ptr<const SpecUtils::Measurement> spectrum;

    /** Every peak of the spectrum: all are refit with the skew that is found. */
    std::vector<std::shared_ptr<const PeakDef>> peaks;

    /** Those of #peaks the skew is fit to - whole ROIs.  Empty for a spectrum whose peaks are only
     refit (e.g., a background). */
    std::vector<std::shared_ptr<const PeakDef>> fitPeaks;

    /** Whether its peaks are given the skew, and refit with it; if not, they are left as they are
     (a spectrum the skew is only fit to). */
    bool refit = true;
  };//struct SkewFitSpectrum


  /** What #fitSharedSkew gives. */
  struct SkewFit
  {
    /** Why there is no fit; empty if there is one. */
    std::string error;

    /** The preferences that were given, with the skew type, and its values, that were fit: peaks
     fit with these (e.g., with a DRF that has them) get this skew, held. */
    std::shared_ptr<const PeakFitDetPrefs> prefs;

    /** For each spectrum, in the order given, each of its peaks (in their order) with the skew:
     refit with it held - or, where its ROI could not be refit, as it was but for the skew.  The
     peaks of a spectrum that was not to be refit are as they were given. */
    std::vector<std::vector<std::shared_ptr<const PeakDef>>> peaks;

    /** The peaks whose ROI could not be refit with the skew held, as {spectrum, peak} indices. */
    std::vector<std::pair<size_t,size_t>> notRefit;

    /** What the skew was fit to. */
    size_t numSpectraFit = 0;
    size_t numRoisFit = 0;
    size_t numPeaksFit = 0;

    /** The mean, over the ROIs the skew was fit to, of each one's chi2 per channel against its
     spectrum: as the peaks were given, and as they are now. */
    double chi2DofBefore = 0.0;
    double chi2DofAfter = 0.0;

    /** False if the skew values were still moving when the fit - a refinement, made again from
     where it got to - had been made as many times as it is. */
    bool converged = true;

    /** True if the spectra do not all span the same energies.  The energy-dependent skew values of
     #prefs are taken to be at the ends of whichever spectrum they are used with, so they then give
     each spectrum's peaks a somewhat different skew than was fit. */
    bool energyRangesDiffer = false;

    /** For each skew parameter of the type, whether it was fit (else held). */
    std::vector<bool> parametersFit;

    /** The ROIs that were given values of their own (see SkewFitOptions::fitForEachRoi). */
    size_t numRoisWithOwnValues = 0;
  };//struct SkewFit


  /** How #fitSharedSkew fits. */
  struct SkewFitOptions
  {
    /** Fit every skew value; otherwise those not fit by default (the GADRAS extents, and powers
     unless the peaks span 100 keV or more) are held. */
    bool fitAllParameters = false;

    /** Skew values (indexed from SkewPar0; may be empty) that, once the shared shape is fit, are fit
     again for each ROI with a strong peak - the rest of the shape held - so that, e.g., the GADRAS
     tail amplitudes can follow a count rate.  A ROI keeps its own values only if they describe the
     data better, without an area moving more than #eachRoiMaxAreaChange.  The preferences
     (SkewFit::prefs) keep the shared values. */
    std::vector<bool> fitForEachRoi;

    /** The significance (area over its uncertainty) a ROI's strongest peak needs to have values of
     its own: its tails must be seen. */
    double eachRoiMinSignificance = 100.0;

    /** The most, as a fraction, a peak's area may change (or three of its uncertainties, if more)
     for its ROI to keep values of its own.  A long tail is near degenerate with the continuum
     below a peak: free, its amplitude can take up a scatter shelf as peak area. */
    double eachRoiMaxAreaChange = 0.03;
  };//struct SkewFitOptions


  /** Fits one peak shape - skew of type `skewType` - to the peaks of several spectra together (the
   calibration spectra of a detector), and refits every peak with it held: as Make Detector
   Response's skew tool does (FitSkewParamsTool), so even a weak peak has the shape the strong ones
   show.  The skew values that are a function of energy are linear in it.

   `startPrefs` (may be null) gives the detector type, and whatever of the preferences is not the
   skew - and, if it has this skew type, the values the fit starts from.  Never throws: a fit that
   could not be made, or was cancelled, has SkewFit::error set.  The energy-dependent skew values of
   SkewFit::prefs are at the lowest and highest energies of the first spectrum, which is what
   PeakFitDetPrefs takes them to be at.

   The skew values not fit by default (the powers and extents of the GADRAS tails) are held at
   what `startPrefs` has for them - else their defaults; except that, as in the skew
   tool, the GADRAS powers are fit when the peaks span 100 keV or more (their energy dependence is
   then seen); see #SkewFitOptions for fitting them all, and for values fit for each ROI.
   */
  SkewFit fitSharedSkew( const std::vector<SkewFitSpectrum> &spectra,
                         const PeakDef::SkewType skewType,
                         const std::shared_ptr<const PeakFitDetPrefs> &startPrefs,
                         const SkewFitOptions &options = SkewFitOptions(),
                         const std::shared_ptr<const std::atomic<bool>> &cancel = nullptr );


  /** Everything #writeCsvSummary writes. */
  struct CsvSummaryInput
  {
    std::string name, description;

    FitResults fit;

    /** The peaks used, as charted (see #effDataPoint), and the raw points and sources they gave. */
    std::vector<EffDataPoint> dataPoints;
    MeasuredDrfPoints measured;

    /** The efficiency multiple `fit` was made with (see GeometryChoice::efficiencyMultiple). */
    double efficiencyMultiple = 1.0;

    /** The detector diameter and setback, PhysicalUnits.  `diameterError`, when set, says why there
     is no diameter - which, for a far-field DRF, is all that then gets written. */
    double diameter = 0.0;
    std::optional<std::string> diameterError;
    double setback = 0.0;

    /** The full detector geometry, when there is one. */
    std::shared_ptr<const ceelo::GeometryDescriptor> geometry;

    /** The assembled DRF, for its IEEE 325 relative efficiency; may be null. */
    std::shared_ptr<const DetectorPeakResponse> drf;

    /** Why there is no fit; written (one per line) only when there are no efficiency coefficients. */
    std::vector<std::string> problems;

    /** Offset of the user's time zone from UTC, for the time the file says it was written. */
    std::chrono::minutes tzOffset{ 0 };

    /** The time the file says it was written (UTC); the current time if not set. */
    std::optional<std::chrono::system_clock::time_point> now;
  };//struct CsvSummaryInput


  /** Writes the fit parameters and input data as a CSV-style summary a user can reference later,
   and that the Detector Response Select tool can import the DRF from.
   */
  void writeCsvSummary( std::ostream &output, const CsvSummaryInput &input );
}//namespace MakeDrfCalc

#endif //MakeDrfCalc_h
