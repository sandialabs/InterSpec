#ifndef MakeDrfSumming_h
#define MakeDrfSumming_h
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

#include <memory>
#include <string>
#include <vector>

#include "InterSpec/MakeDrfCalc.h"

class DetectorPeakResponse;
struct MeasuredEffPoint;
namespace SpecUtils{ class Measurement; }

/** Make Detector Response's optional correction of its efficiency points for coincidence summing in
 the calibration spectra.

 A calibration line's peak is changed by true-coincidence (cascade) summing - its gammas lost to
 summing with others of the same decay, and other pairs summing into it - and by random (pile-up)
 summing at the spectrum's count rate.  Uncorrected, the efficiency fit to the peaks absorbs that.
 With the correction, each point's measured efficiency is divided by
     F = c_net x L + S/U = c_net x L / (1 - S/A)
 where c_net (= summing out + summing in) is from InterSpec's cascade engine, L = exp(-2 tau n) is the
 fraction of events not lost to pile-up (n the true pulse rate), S/U is the random sum-in counts S
 over what the line alone would give, U, and A = U c_net L + S the peak's area.  c_net is what the
 Activity/Shielding fit computes for its expected peak counts, and is taken from it: each
 calibration spectrum is fit as a point source of its nuclides (activities free), and each line's
 c_net read from the fit's per-peak calculation (GammaInteractionCalc::PeakDetail).  L and S = tau
 f(tau n) K are computed as that fit computes them (SumPeakUtils), K from the observed peaks - so F
 does not depend on the fitted activities, and can be redone exactly for another resolving time
 (#recorrectForResolvingTime).

 c_net needs the detector's total efficiency (CascadeSummingCalc::drfHasNeededInfo), which in Make
 Detector Response only a Monte Carlo response of the full geometry gives (the instant curve-transfer
 response deliberately has none): the DRF the factors are computed with is the one fit to the
 uncorrected points, with that response corrected to them (#summingDrf).  The efficiency enters c_net
 only to second order (a 0.5% change in it moves F by ~5e-5), so one pass is usually enough; when the
 correction is large, a second is made with the corrected fit's DRF (#summingSecondPassWanted).
 */
namespace MakeDrfCalc
{
  /** Whether, and how, the efficiency points are corrected for summing.  Off by default. */
  struct SummingOptions
  {
    bool enabled = false;

    /** One pile-up resolving time is used for the detector: if this is true and any calibration
     spectrum has sum peaks (PeakDef::isSumPeak), it is fit to them - the inverse-variance weighted
     mean of each such spectrum's fit value; otherwise #resolvingTime is.  (Default as
     ShieldingSourceFitCalc::RandomSumSpec::fit_time.) */
    bool fitResolvingTime = true;

    /** The entered resolving time, PhysicalUnits; zero (or less) for none, in which case random
     summing is corrected for only if the time is fit. */
    double resolvingTime = 0.0;

    bool operator==( const SummingOptions &rhs ) const;
    bool operator!=( const SummingOptions &rhs ) const { return !(*this == rhs); }
  };//struct SummingOptions


  /** A calibration spectrum, for #summingFactors. */
  struct SummingSpectrum
  {
    /** Its sources and peaks, as given to #samplePoints. */
    SampleInput input;

    /** The spectrum (summed over its samples and detectors): its live and real time, and the total
     counts that set the pile-up rate. */
    std::shared_ptr<const SpecUtils::Measurement> spectrum;

    /** What to call it in messages, e.g. "Eu152 @ 20.5 cm (file.n42, sample 5)". */
    std::string label;

    /** Parallel to SampleInput::peaks, or shorter: the area each peak's efficiency point was computed
     from (MeasuredEffPoint::peakArea, after any background subtraction); zero, or missing, for the
     peak's own area. */
    std::vector<double> netAreas;
  };//struct SummingSpectrum


  /** The summing correction of one efficiency point: the measured efficiency is the true one times
   #factor. */
  struct SummingFactor
  {
    /** Whether the point has a correction (else every value below is its "no correction" default). */
    bool computed = false;

    /** Whether the cascade part was computed; false for a peak of a source without a nuclide, or of a
     spectrum the fit could not be made for - then only the pile-up loss is corrected for. */
    bool cascadeComputed = false;

    double cascadeOut = 1.0;   ///< Fraction of the line's own counts left after summing out
    double cascadeIn = 0.0;    ///< Counts summed in from cascades, as a fraction of the line's own
    double pileupLoss = 1.0;   ///< L = exp(-2 tau n)
    double randomSumIn = 0.0;  ///< Random sum-in counts, as a fraction of the line's own (S/U)

    /** F = (cascadeOut + cascadeIn) x pileupLoss + randomSumIn */
    double factor = 1.0;

    /** What the random-summing parts are computed from, kept so they can be redone for another
     resolving time (see MeasuredEffPoint::pileupRate): the spectrum's recorded count rate - set for
     every source peak of a spectrum with a live time, even when nothing else is - and the random
     sum-in counts per unit resolving time over the peak's area, K/A, which gives
     factor = cascadeFactor() x pileupLoss / (1 - tau x SumPeakUtils::pileup_sum_in_factor(x) x K/A). */
    double pileupRate = 0.0;
    double randomSumInPerTau = 0.0;

    double cascadeFactor() const { return cascadeOut + cascadeIn; }
  };//struct SummingFactor


  /** What #summingFactors gives. */
  struct SummingResult
  {
    /** Parallel to the spectra given, each parallel to its SampleInput::peaks.  A peak without a source
     (SamplePeak::source < 0), or of an unusable source, has no correction. */
    std::vector<std::vector<SummingFactor>> factors;

    /** The resolving time used, PhysicalUnits (zero if random summing was not corrected for: the time
     is optional, and without one only cascade summing is), its
     1-sigma uncertainty (zero if not known), whether it was fit to sum peaks, and if so how many in
     how many spectra. */
    double resolvingTime = 0.0;
    double resolvingTimeUncert = 0.0;
    bool resolvingTimeFit = false;
    size_t numSumPeaks = 0;
    size_t numSumPeakSpectra = 0;

    /** The range of the factors given (both 1 if none). */
    double minFactor = 1.0, maxFactor = 1.0;

    /** What could not be done, or should be looked at (each prefixed by its spectrum's label). */
    std::vector<std::string> warnings;
  };//struct SummingResult


  /** The summing correction of every source peak of each spectrum; see the namespace comment.

   Throws std::runtime_error if `drf` is null, is fixed-geometry, or has no total-efficiency
   information.  Anything that goes wrong for one spectrum is a warning, and its peaks get only the
   pile-up loss (or nothing, if random summing is not corrected for).  A spectrum whose nuclide
   sources are at different distances, or have different shielding, can not be fit as one point
   source, and gets the same.  Does not need a WApplication, so may run on a worker thread.
   */
  SummingResult summingFactors( const std::vector<SummingSpectrum> &spectra,
                                const std::shared_ptr<const DetectorPeakResponse> &drf,
                                const SummingOptions &options,
                                const bool airAttenuation );


  /** The DRF to compute summing factors with: as #assembleDrf makes it from the fit to the points as
   measured, with `mcResponse` - which, if it is not corrected to measured points (the background
   Monte Carlo of Make Detector Response, or one generated so), is first grounded to `points`, so the
   total efficiency cascade summing goes by has that correction too.  `mcResponse` is not changed.
   Throws std::runtime_error as #assembleDrf does.
   */
  std::shared_ptr<const DetectorPeakResponse> summingDrf( const MeasuredDrfPoints &points,
                                                          const GeometryChoice &geom,
                                                          const FitResults &fit,
                                                          const std::shared_ptr<const ceelo::DetectorResponse> &mcResponse );


  /** Whether the factors are large enough to be worth computing again with the DRF of the fit to the
   points they correct.  The cascade part goes by the detector's total efficiency, which the
   correction itself changes - by about |1 - F| (the response is corrected to the points) - so a
   factor computed with the uncorrected fit's DRF is off by about (1 - cascadeOut) x |1 - F|: under
   1e-4 for typical calibrations, but ~3e-3 for a 6% correction.  True when that is above 1e-4; a
   second pass leaves ~(1 - cascadeOut) of it.
   */
  bool summingSecondPassWanted( const SummingResult &result );


  /** Divides `point`'s efficiency by `factor`, and records it (MeasuredEffPoint::summingFactor and
   parts).  For a factor that was not computed only the count rate and random sum-in are recorded (so
   a later resolving time can still be applied, see #recorrectForResolvingTime). */
  void applySummingFactor( MeasuredEffPoint &point, const SummingFactor &factor );


  /** Redoes the random-summing part of the summing correction of `points` for the resolving time
   `tau` (PhysicalUnits; zero for none): each point corrected for summing gets the factor F' its
   correction would have had with that time (see MeasuredEffPoint::pileupRate), and its efficiency
   multiplied by F/F'.  The random-summing part is then exactly what #summingFactors would give; the
   cascade part is kept - which goes by the efficiency, so for a correction large enough to have had a
   second pass (#summingSecondPassWanted) differs from a fresh one by about (1 - cascadeFactor) x the
   change in F (a 6% correction redone for 4% more pile-up: ~0.2%; at typical calibration rates,
   ~1e-5).  Points not corrected for summing are left as they are.

   Throws std::runtime_error, leaving `points` unchanged, if a corrected point has no recorded count
   rate, or a factor would not be positive.  Returns the number of points corrected for summing.
   */
  size_t recorrectForResolvingTime( std::vector<MeasuredEffPoint> &points, const double tau );


  /** Why `drf` can not be used to compute summing corrections, or empty if it can. */
  std::string whyNoSummingCorrection( const std::shared_ptr<const DetectorPeakResponse> &drf );
}//namespace MakeDrfCalc

#endif //MakeDrfSumming_h
