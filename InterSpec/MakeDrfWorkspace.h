#ifndef MakeDrfWorkspace_h
#define MakeDrfWorkspace_h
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
#include <memory>
#include <string>
#include <vector>
#include <cstdint>
#include <utility>
#include <optional>

#include "SpecUtils/SpecFile.h"

#include "InterSpec/MakeDrfFit.h"
#include "InterSpec/MakeDrfCalc.h"
#include "InterSpec/PeakFitUtils.h"
#include "InterSpec/MakeDrfSumming.h"
#include "InterSpec/DetectorGeometryState.h"

class PeakDef;
struct PeakFitDetPrefs;
class DetectorPeakResponse;
namespace SandiaDecay{ struct Nuclide; }
namespace ceelo{ struct GeometryDescriptor; class DetectorResponse; }

/** A detector characterization being put together one spectrum at a time: the calibration-source
 spectra added so far (each with its peaks and its sources as they were described), how the detector
 was described, and the efficiency and FWHM fit to them.

 It is the non-GUI counterpart of the "Make Detector Response" tool's state, built on the same
 computation (MakeDrfCalc), for tools that add spectra as they are looked at rather than reading
 every loaded file at once.  It keeps the inputs, not just the efficiency points they gave, so a
 corrected activity, date, or distance is recomputed without the spectrum being loaded again.

 No Wt, and no JSON.  Not thread safe: use it from the session it belongs to.
 */
class MakeDrfWorkspace
{
public:
  /** A calibration source, as it was described - e.g., by its certificate. */
  using SourceSpec = MakeDrfCalc::SourceSpec;


  /** What a SourceSpec amounts to at the start of a measurement. */
  struct SourceAtMeasurement
  {
    MakeDrfCalc::CalSource source;

    /** The time the source decayed over, seconds, and whether that was counted in whole days. */
    double elapsedSeconds = 0.0;
    bool wholeDays = false;

    /** True if the age was not given, for a nuclide it matters for: a typical age was used. */
    bool ageAssumed = false;

    /** A one line record of the reference values, for the DRF's source table. */
    std::string assayInfo;
  };//struct SourceAtMeasurement

  /** Brings a source to the start of a measurement: its activity decayed from the reference time,
   its age, and its shielding material looked up.  `spec`'s problems come back as
   CalSource::usable false, with why in `error` (if not null) - e.g., a reference time after the
   measurement, no start time to decay to, or an unknown shielding material.
   */
  static SourceAtMeasurement sourceAtMeasurement( const SourceSpec &spec,
                                                  const SpecUtils::time_point_t &measurementStart,
                                                  std::string *error = nullptr );


  /** A background peak the workspace fit, at the energy of a source peak. */
  struct BackgroundPeakFit
  {
    /** The energy of the source peak it was fit at, keV, and the nuclide the peak is assigned to
     (empty if none). */
    double energy = 0.0;
    std::string nuclide;

    /** The fit area, and its uncertainty; both zero if the fit failed. */
    double area = 0.0;
    double areaUncert = 0.0;

    /** How many of its own sigma the area is from zero, with the shape held. */
    double significance = 0.0;

    /** How far the peak sits from the source peak's energy in the background, keV: zero unless the
     peak was clear enough for its position to be fit (a background taken with a calibration that
     had drifted would otherwise have its peak cut into by a shape held in the wrong place). */
    double meanShift = 0.0;

    /** Whether it is subtracted: significant, and positive. */
    bool kept = false;

    /** Empty, or why there is no fit. */
    std::string error;

    /** The peak (the source peak's shape and source assignment, the background's area and
     continuum); null if the fit failed. */
    std::shared_ptr<const PeakDef> peak;
  };//struct BackgroundPeakFit


  /** Fits `background` for a peak at each of `sourcePeaks`' energies, each with the mean, width, and
   skew of the source peak held, so only its area and the continuum under it are fit - the
   background of a calibration source's lines, which the efficiency needs taken out, without a
   peak search having to find them (they are usually small, or not there at all).

   Source peaks that share a continuum are fit together, along with any of `allForegroundPeaks`
   that share it (neighbors, whose shape is held too).  One result per source peak, in order.
   A background peak is `kept` when its significance is at least `minSignificance`.  The peaks of
   a ROI with one of five sigma or more are then fit again with their positions free (by at most
   half a sigma).  Never throws.
   */
  static std::vector<BackgroundPeakFit> fitBackgroundPeaks(
                                const std::vector<std::shared_ptr<const PeakDef>> &sourcePeaks,
                                const std::vector<std::shared_ptr<const PeakDef>> &allForegroundPeaks,
                                const std::shared_ptr<const SpecUtils::Measurement> &background,
                                const PeakFitUtils::CoarseResolutionType detType,
                                const double minSignificance );


  /** The background spectrum of one or more entries.  What it has at an entry's source peaks is
   with the entry (Entry::backgroundFits): the same background is fit for different peaks, with
   different shapes, for each entry that uses it. */
  struct Background
  {
    int id = -1;

    /** What identifies it (see #spectrumKey), and what to call it. */
    std::string key;
    std::string fileName, sampleNumbers;

    std::shared_ptr<const SpecUtils::Measurement> spectrum;
    double liveTime = 0.0;
  };//struct Background


  /** A calibration-source spectrum. */
  struct Entry
  {
    /** Assigned when added; kept when the same spectrum is added again. */
    int id = -1;

    /** What identifies the spectrum (see #spectrumKey), and what to call it. */
    std::string key;
    std::string fileName, sampleNumbers;
    std::vector<std::string> detectorNames;

    /** The spectrum - summed over its samples and detectors - with its times in seconds. */
    std::shared_ptr<const SpecUtils::Measurement> spectrum;
    double liveTime = 0.0;
    double realTime = 0.0;
    SpecUtils::time_point_t startTime{};

    /** Instrument information of the file. */
    std::string manufacturer, instrumentId, instrumentType, instrumentModel;
    SpecUtils::DetectorType detectorType = SpecUtils::DetectorType::Unknown;

    /** Every fit peak of the spectrum - not just the sources': each gamma line counts toward the
     nearest of them. */
    std::vector<std::shared_ptr<const PeakDef>> peaks;

    std::vector<SourceSpec> sources;

    /** Sources a characterization file records for the spectrum, but that its fit did not use:
     none of their peaks were used, while other sources' were (Make Detector Response hides such a
     source - e.g. the default one it made for an impurity peaks were assigned to - and only fits
     with the sources of used peaks).  Not part of any fit here either - their lines would add to
     the other sources' peaks - but written back with the entry (see #calFileInput), as Make
     Detector Response does.  A source of #sources, set later, replaces the one of its nuclide.
     (One that can not be used as recorded is loaded instead, to be corrected, unless its lines would
     leave out a peak the fit used - then it is held too, with the reason in the load's warning.) */
    std::vector<MakeDrfCalc::CalFileSource> heldSources;

    /** How the peaks were fit (the detector type, and peak shape preferences); recorded on the DRF. */
    std::shared_ptr<const PeakFitDetPrefs> peakFitPrefs;

    /** Whether the peaks have a shape (skew) that is this spectrum's alone - fit to it (see
     #peakShapeJob), or just not the detector's (#peakShapePrefs) - which #peakFitPrefs, being what
     the DRF records, then does not describe. */
    bool ownPeakShape = false;

    /** The #Background to subtract; negative for none.  And what was fit in it for this entry's
     source peaks (see #fitBackgroundPeaks); those `kept` are subtracted - the ones at least
     `backgroundMinSignificance` of their own sigma from zero. */
    int backgroundId = -1;
    std::vector<BackgroundPeakFit> backgroundFits;
    double backgroundMinSignificance = 2.0;

    /** The detector type the background peaks were fit with (by the spectrum's peak fit preferences,
     else how the session classified it), so a refit of them, after a peak shape fit, uses the same;
     Unknown for an entry read from a file (the refit then classifies the spectrum). */
    PeakFitUtils::CoarseResolutionType backgroundDetType = PeakFitUtils::CoarseResolutionType::Unknown;
  };//struct Entry


  /** Whether `peak` is one used for the efficiency of a source of `nuclide`, as Make Detector
   Response decides by default: assigned to one of its gammas, and not marked as not for it. */
  static bool isSourcePeak( const PeakDef &peak, const SandiaDecay::Nuclide * const nuclide );


  /** What identifies a spectrum: its file, and the samples and detectors summed. */
  static std::string spectrumKey( const std::string &fileUuid, const std::set<int> &samples,
                                  const std::vector<std::string> &detectors );


  /** How the detector is described. */
  struct Geometry
  {
    /** The full geometry; null for just a diameter (and setback). */
    std::shared_ptr<const ceelo::GeometryDescriptor> descriptor;

    /** Without a full geometry: the crystal diameter, and its distance behind the detector face;
     PhysicalUnits. */
    double diameter = 0.0;
    double setback = 0.0;

    /** See MakeDrfCalc::GeometryChoice::efficiencyMultiple. */
    double efficiencyMultiple = 1.0;

    /** One of the values the description is made of, and where it is from - so what was given can
     be told from what was assumed. */
    struct Field
    {
      std::string name, value;

      /** "given", "assumed_default", or "seeded" (from #seededFrom). */
      std::string origin;
    };//struct Field

    std::vector<Field> fields;
    std::string seededFrom;
    std::vector<std::string> notes;

    bool defined() const;
  };//struct Geometry


  /** The choices of a fit. */
  struct FitOptions
  {
    /** The number of efficiency equation terms; not positive for the default for the number of
     points (MakeDrfCalc::defaultEquationTerms). */
    int efficiencyTerms = 0;

    /** Whether the efficiency equation is in MeV (else keV). */
    bool efficiencyInMeV = true;

    DetectorPeakResponse::ResolutionFnctForm fwhmForm = DetectorPeakResponse::kGadrasResolutionFcn;

    /** For DetectorPeakResponse::kSqrtPolynomial: the number of terms; not positive for the default. */
    int sqrtTerms = 0;

    /** Whether the air between each source and the detector is corrected for. */
    bool airAttenuation = true;

    /** If set, the curve is fit only to these entries - an entry added later is then not fit to. */
    std::optional<std::set<int>> onlyEntries;

    /** Entries whose points the curve is not fit to. */
    std::set<int> excludedEntries;

    /** Whether the points of entry `id` are fit to, by the two above. */
    bool entryInFit( const int id ) const;

    /** Single points the curve is not fit to. */
    struct ExcludedPoint
    {
      int entry = -1;
      double energy = 0.0;  //keV; the point of the entry nearest it, if within 0.5 keV
    };//struct ExcludedPoint

    std::vector<ExcludedPoint> excludedPoints;

    /** Whether, and with what resolving time, the points are corrected for coincidence summing in
     their spectra (see MakeDrfSumming.h); off by default. */
    MakeDrfCalc::SummingOptions summing;
  };//struct FitOptions


  /** A source of an entry, at its measurement. */
  struct EntrySource
  {
    SourceAtMeasurement atMeasurement;

    /** Why it can not be used; empty if it can. */
    std::string error;

    /** What its points are keyed with in the fit and the DRF (e.g. "Cs137#2"); empty until one of
     its peaks gives a point. */
    std::string sourceKey;
  };//struct EntrySource


  /** A peak of a declared source, and the efficiency it gave. */
  struct Point
  {
    int entry = -1;

    /** Index of its source in Entry::sources, and of its peak in Entry::peaks. */
    size_t source = 0;
    size_t peak = 0;

    MakeDrfCalc::PeakPoint point;

    /** For a point that gave an efficiency (PeakPoint::Status::Used): its chart description, with
     the residual once there is a fit, and whether the curve was fit to it. */
    MakeDrfCalc::EffDataPoint data;
    bool inFit = false;

    /** Why it was left out of the fit, if it was. */
    std::string excludedWhy;

    /** Its coincidence-summing correction, when the fit makes one (FitOptions::summing); its
     efficiency (point.measured) has then been divided by it. */
    MakeDrfCalc::SummingFactor summing;
  };//struct Point


  /** What the entries give, before any fit. */
  struct Computed
  {
    /** Parallel to the entries, each parallel to its Entry::sources. */
    std::vector<std::vector<EntrySource>> sources;

    /** One per peak of a declared, usable source; in entry, then peak, order. */
    std::vector<Point> points;
  };//struct Computed


  /** A fit. */
  struct Fit
  {
    FitOptions options;
    MakeDrfCalc::GeometryChoice geometry;

    /** The efficiency and FWHM fits, and the energy range of the points fit to. */
    MakeDrfCalc::FitResults results;

    Computed computed;

    /** The number of efficiency points the curve was, and was not, fit to. */
    size_t numFitPoints = 0;
    size_t numOtherPoints = 0;

    /** The points the curve was fit to, and their sources: what the DRF records. */
    MeasuredDrfPoints measured;

    /** The FitOptions::excludedPoints that are no point's. */
    std::vector<FitOptions::ExcludedPoint> unmatchedExclusions;

    /** The coincidence-summing correction, when FitOptions::summing has it made: the resolving time,
     the factors' range, and what could not be done.  The factors themselves are each point's. */
    std::optional<MakeDrfCalc::SummingResult> summing;

    std::vector<std::string> warnings;
  };//struct Fit


  MakeDrfWorkspace();
  ~MakeDrfWorkspace();

  /** Changes whenever the workspace is emptied or replaced as a whole, so work started for an
   earlier one can tell it is no longer wanted. */
  std::uint64_t epoch() const { return m_epoch; }

  /** Removes everything: entries, backgrounds, the geometry, and the fit. */
  void clear();

  const std::vector<Entry> &entries() const { return m_entries; }
  const Entry *entry( const int id ) const;
  const Entry *entryForKey( const std::string &key ) const;

  const std::vector<Background> &backgrounds() const { return m_backgrounds; }
  const Background *background( const int id ) const;

  /** Adds `entry`, or - when there already is one with its key - replaces that one, keeping its id.
   `entry.id` is ignored.  Returns the id; `replaced` (if not null) says which happened. */
  int addOrReplaceEntry( Entry entry, bool *replaced = nullptr );

  /** Adds a background, or finds the one already there with `background.key`.  Returns its id,
   for the entry it is for (Entry::backgroundId): a background is kept only while an entry uses it,
   so add it just before its entry. */
  int addBackground( Background background );

  /** Removes an entry, and a background nothing uses any more.  Returns false if there is none. */
  bool removeEntry( const int id );

  /** Replaces the sources of an entry.  Returns false if there is no such entry. */
  bool setSources( const int id, std::vector<SourceSpec> sources );


  /** What fitting one peak shape (skew) across the entries computes with: copies of what it needs
   of them, so it can be done off the session's thread (MakeDrfCalc::fitSharedSkew), and its
   result taken with #applyPeakShape. */
  struct PeakShapeJob
  {
    /** The workspace the job is of. */
    std::uint64_t epoch = 0;

    PeakDef::SkewType skewType = PeakDef::NoSkew;

    /** The peak fit preferences the skew is put in: the first there is of the entries. */
    std::shared_ptr<const PeakFitDetPrefs> startPrefs;

    /** Every entry, and - in the same order - its spectrum and peaks. */
    std::vector<int> entryIds;
    std::vector<MakeDrfCalc::SkewFitSpectrum> spectra;

    /** The ROIs the skew could have been fit to, of which the strongest are (see #peakShapeJob). */
    size_t numCandidateRois = 0;

    /** Whether the shape is for every entry - and so the detector's - or only some of them. */
    bool forAllEntries = true;
  };//struct PeakShapeJob

  /** The most ROIs a peak shape is fit to by default: the time the fit takes goes about as the
   square of their number (some tens of seconds for this many). */
  static const size_t sm_defaultPeakShapeRois = 40;

  /** The job of fitting a skew of `skewType` to the peaks of `fitEntries` (all entries, if not
   set), and refitting every peak of every entry with it.  With `onlySourceRois` the skew is fit to
   ROIs that have a peak of one of the entry's sources - the peaks the efficiency is from;
   otherwise to those of any peak.

   Of those ROIs the skew is fit to the `maxRois` whose peaks are the most significant - it is the
   strong peaks that show a shape - taken from across the energy range, so that how the shape
   changes with energy is seen.

   With `applyEntries` only those entries have their peaks refit with the shape, which is then
   theirs alone (a spectrum taken at a high count rate has longer tails than the detector's own;
   Entry::ownPeakShape); otherwise every entry does, and the shape becomes the detector's
   (#peakShapePrefs).

   Throws std::runtime_error if there is no peak to fit to. */
  PeakShapeJob peakShapeJob( const PeakDef::SkewType skewType, const bool onlySourceRois,
                             const std::optional<std::set<int>> &fitEntries,
                             const size_t maxRois = sm_defaultPeakShapeRois,
                             const std::optional<std::set<int>> &applyEntries = std::nullopt ) const;

  /** What #applyPeakShape changed, for each entry. */
  struct PeakShapeChange
  {
    int entry = -1;
    size_t numPeaks = 0;

    /** Of the peaks of the entry's sources: how many, the mean and the largest fractional change
     of their areas, and the energy (keV) of the peak with the largest. */
    size_t numSourcePeaks = 0;
    double meanAreaChange = 0.0;
    double largestAreaChange = 0.0;
    double largestAreaChangeEnergy = 0.0;
  };//struct PeakShapeChange

  /** Takes the result of MakeDrfCalc::fitSharedSkew for `job`: each entry's peaks become the ones
   refit with the skew, and what its background has at its source peaks is fit again with the new
   shapes.  A skew for every entry also becomes each one's peak fit preferences (so the DRF made
   of the entries records it, and peaks later fit with that DRF get it); one for only some of them
   is theirs alone, and leaves the preferences as they are.

   Throws std::runtime_error, leaving the workspace as it was, if the fit failed, or the entries
   are no longer what they were when `job` was made. */
  std::vector<PeakShapeChange> applyPeakShape( const PeakShapeJob &job, const MakeDrfCalc::SkewFit &fit );

  /** The peak fit preferences with the detector's peak shape - a skew fit to, and applied to, all
   the entries (#applyPeakShape), or that of the file the workspace was loaded from - which the DRF
   records; null if there is none (no skew, or a skew type with no values: one fit for each ROI). */
  std::shared_ptr<const PeakFitDetPrefs> peakShapePrefs() const;

  /** Whether the (Gaussian) peaks all have the skew that `prefs` gives peaks of `spectrum`. */
  static bool peaksHaveShape( const std::vector<std::shared_ptr<const PeakDef>> &peaks,
                              const std::shared_ptr<const SpecUtils::Measurement> &spectrum,
                              const PeakFitDetPrefs &prefs );

  const Geometry &geometry() const { return m_geometry; }

  /** Sets how the detector is described.  A Monte Carlo response (#mcResponse) made for another
   full geometry than `geometry`'s is dropped: it describes some other detector. */
  void setGeometry( Geometry geometry );


  /** A Monte Carlo response of the detector, generated from its full geometry. */
  struct McResponse
  {
    /** As it was generated: corrected to measured points (grounded) or not.  The DRF made of it
     is corrected to the points of the fit it is made from, if this one was to any. */
    std::shared_ptr<ceelo::DetectorResponse> response;

    /** How it was made, in words - e.g. "quick (on-axis energies, 3 off-axis angles), 0.3% per node". */
    std::string madeWith;
  };//struct McResponse

  /** The Monte Carlo response for the geometry, or null: #assembleDrf then gives the DRF the
   instant response carried from the fitted curve instead. */
  const McResponse *mcResponse() const { return m_mcResponse.get(); }

  /** Sets the Monte Carlo response.  Throws std::runtime_error if there is no full geometry, or
   `response` is of another one.  When the fit corrects for summing, whose factors use the response's
   total efficiency, the last fit is then out of date. */
  void setMcResponse( McResponse response );

  /** The geometry, as the fit takes it.  Throws std::runtime_error if none has been set. */
  MakeDrfCalc::GeometryChoice geometryChoice() const;

  /** The efficiency point each source peak of each entry gives. */
  Computed compute( const bool airAttenuation ) const;

  /** Fits the efficiency and FWHM, and keeps the result as #lastFit.

   With FitOptions::summing enabled, the efficiency is fit twice: to the points as measured, giving
   the DRF (with the Monte Carlo response, if there is one) the summing factors are computed with
   (MakeDrfCalc::summingFactors, for every entry's points, fit to or not); then to the points with
   their factors divided out.

   Throws std::runtime_error when there is no geometry, or nothing to fit, or the summing correction
   is asked for and the detector has no total efficiency (no Monte Carlo response) - leaving the last
   fit, and its options, as they were. */
  const Fit &fit( const FitOptions &options );

  /** The last fit, if nothing has changed since; else null. */
  const Fit *lastFit() const;

  /** The options of the last fit made - even one since made out of date. */
  const FitOptions &fitOptions() const { return m_fitOptions; }

  /** Sets the options #currentFit next fits with; the last fit is then out of date. */
  void setFitOptions( const FitOptions &options );

  /** The last fit; made again, with its options, if something changed since (`refit`, if not null,
   says whether it was).  Throws as #fit does. */
  const Fit &currentFit( bool *refit = nullptr );

  /** The DRF of #currentFit: the curve, the points it was fit to with their sources, the FWHM, the
   geometry, and - with a full geometry - its response: #mcResponse, corrected to the points fit
   to if it was generated corrected, else the instant one carried from the fitted curve.
   Throws std::runtime_error if it can not be made. */
  std::shared_ptr<DetectorPeakResponse> assembleDrf( const std::string &name,
                                                     const std::string &description );

  /** The record of the characterization, for MakeDrfCalc::assembleCalFile to make a spectrum file
   of: each entry's spectrum with its peaks (marked for the efficiency if the curve of #currentFit
   was fit to them) and sources, each background with the peaks that were subtracted, and `drf`.
   Peaks subtracted for more than one entry from the same background are in it once - the first
   entry's fit of them - with a warning added to `warnings` (if not null).
   Throws as #currentFit does. */
  MakeDrfCalc::CalFileInput calFileInput( std::shared_ptr<DetectorPeakResponse> drf,
                                          std::vector<std::string> *warnings = nullptr );

  /** What MakeDrfCalc::writeCsvSummary writes, of #currentFit. */
  MakeDrfCalc::CsvSummaryInput csvSummaryInput( const std::string &name, const std::string &description,
                                                std::shared_ptr<const DetectorPeakResponse> drf );

  /** Replaces the entries, backgrounds, and fit options with what a characterization file holds
   (see #calFileInput).  The geometry, and any Monte Carlo response, are cleared: they are for the
   caller to set, from `contents.drf`.

   `fileKey` identifies the file (see #spectrumKey), and `fileName` is what to call it.  Returns
   what was not as expected.  Throws std::runtime_error - leaving the workspace as it was - when
   the file has no spectrum with both sources and peaks.
   */
  std::vector<std::string> loadCalFile( const MakeDrfCalc::CalFileContents &contents,
                                        const std::string &fileKey, const std::string &fileName );

protected:
  /** Of #fit: puts every point that gave an efficiency on the curve's footing, fits the curve to
   those in the fit, and sets their residuals, the counts of points, the energy range, and what the
   DRF records (Fit::measured).  May be called again, after the points' efficiencies changed. */
  void fitEfficiency( Fit &fit ) const;

  /** Of #fit: computes the summing factors with the DRF of `fit` as it is, divides them out of its
   points, and fits the curve again (#fitEfficiency). */
  void correctForSumming( Fit &fit ) const;

  /** The sources of `entry`, at its measurement. */
  static std::vector<EntrySource> entrySources( const Entry &entry );

  /** The sample `entry` is, as MakeDrfCalc::samplePoints takes it: all its peaks, each of a
   declared source's (see Entry::sources) assigned to it. */
  static MakeDrfCalc::SampleInput sampleInput( const Entry &entry,
                                               const std::vector<EntrySource> &sources );

  std::uint64_t m_epoch;
  int m_nextEntryId;
  int m_nextBackgroundId;

  std::vector<Entry> m_entries;
  std::vector<Background> m_backgrounds;
  Geometry m_geometry;

  /** See #peakShapePrefs. */
  std::shared_ptr<const PeakFitDetPrefs> m_peakShapePrefs;

  FitOptions m_fitOptions;
  std::unique_ptr<Fit> m_fit;  //null when out of date

  std::unique_ptr<McResponse> m_mcResponse;
};//class MakeDrfWorkspace

#endif //MakeDrfWorkspace_h
