#ifndef DetectorEfficiency_h
#define DetectorEfficiency_h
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
#include <memory>
#include <string>
#include <vector>
#include <cstddef>
#include <functional>

#include "InterSpec/DetectorPeakResponse.h"

namespace rapidxml
{
  template<class Ch> class xml_node;
  template<class Ch> class xml_document;
}//namespace rapidxml

namespace ceelo
{
  class ContentHasher;
}//namespace ceelo


/** Optional uncertainty description for a detector efficiency curve.

 Holds an optional node covariance: the canonical, rigorous form - a set of
 energy nodes {E_j} plus a covariance matrix C of the *fractional* efficiency
 error at those nodes.  The fractional error at any other energy is *defined*
 as the linear (in log-energy) interpolation of the node errors, with constant
 extrapolation beyond the first/last node.  So the covariance among any
 requested energies is L*C*L^T (L being the interpolation operator), which
 is positive-semidefinite by construction whenever C is.

 The node covariance is independent of the functional form of the efficiency
 curve, so it can be populated from a MakeDrf fit (via the fit-coefficient
 covariance, which may optionally be retained alongside as provenance), from
 ANGLE/ISOCS style per-point uncertainties, or from external evaluations.

 Instances are held as `shared_ptr<const DetectorEfficiencyUncert>` and treated as
 immutable once attached to a DetectorPeakResponse - replace, dont mutate.

 All energies passed to/from this class are in keV (PhysicalUnits keV = 1.0),
 regardless of the energy units of the efficiency curve it describes.
 */
class DetectorEfficiencyUncert
{
public:
  DetectorEfficiencyUncert();

  bool hasNodeCovariance() const;
  bool isEmpty() const;

  /** Covariance of the fractional efficiency error among `energies` (keV),
   from the node-covariance component only (no piecewise band contribution).

   Computed as L*C*L^T where L linearly interpolates, in log-energy, the node
   errors to the requested energies (constant extrapolation outside the node
   range).  Returned row-major, with size energies.size()*energies.size().

   Returns all zeros if no node covariance is defined.
   */
  std::vector<double> nodeFracCovariance( const std::vector<double> &energies ) const;

  /** Total fractional-efficiency-error covariance among `energies` (keV);
   currently identical to nodeFracCovariance(...).
   */
  std::vector<double> efficiencyFracCovariance( const std::vector<double> &energies ) const;

  /** Square root of the diagonal of efficiencyFracCovariance(...) - the
   1-sigma fractional uncertainty envelope at each requested energy (keV).
   */
  std::vector<double> fracUncertainties( const std::vector<double> &energies ) const;

  /** Builds a node covariance from per-point fractional uncertainties, using
   a Gaussian log-energy correlation model:
     rho(E1,E2) = exp( -0.5 * pow( (log(E1) - log(E2))/corrLength, 2.0 ) )
   so C[j][k] = u_j * u_k * rho(E_j,E_k); this kernel is positive-semidefinite
   for any corrLength > 0.

   @param energies Node energies in keV; will be sorted (and exact duplicates
          removed, keeping the first).  All must be > 0.  If there are more than
          #sm_maxCovarianceNodes, those closest to each other are merged.
   @param fracUncerts Fractional 1-sigma uncertainties (>= 0), one per energy.
   @param corrLength Correlation length in natural-log-energy units.  A value
          <= 0 gives an uncorrelated (diagonal) covariance; very large values
          approach 100% correlation.

   Throws std::runtime_error on invalid input.
   */
  static std::shared_ptr<DetectorEfficiencyUncert> fromPointUncerts(
                              const std::vector<float> &energies,
                              const std::vector<float> &fracUncerts,
                              const double corrLength = sm_defaultLogEnergyCorrLength );

  /** Builds a node covariance from a *correlated* per-point fractional
   uncertainty plus an optional *uncorrelated* (diagonal) per-point fractional
   uncertainty:
     C[j][k] = correlatedFrac_j * correlatedFrac_k * rho(E_j,E_k)
               + delta_jk * uncorrelatedFrac_j^2
   with the same Gaussian log-energy kernel as #fromPointUncerts.

   This models ISOCS .ecc uncertainties, whose baseline (%err) component is
   correlated across energy, while the Monte-Carlo convergence (%cnvrg)
   component is an independent per-energy estimate.

   @param energies Node energies in keV; sorted (exact duplicates removed), and
          merged if there are too many, as for #fromPointUncerts.
   @param correlatedFrac Correlated fractional 1-sigma uncertainties (>= 0),
          one per energy.
   @param uncorrelatedFrac Uncorrelated (diagonal) fractional 1-sigma
          uncertainties (>= 0); either empty or one per energy.
   @param corrLength Correlation length in natural-log-energy units for the
          correlated part.  A value <= 0 makes the correlated part diagonal;
          #sm_fullyCorrelatedLength makes it ~100% correlated.

   Throws std::runtime_error on invalid input.
   */
  static std::shared_ptr<DetectorEfficiencyUncert> fromCorrelatedPlusDiagonal(
                              const std::vector<float> &energies,
                              const std::vector<float> &correlatedFrac,
                              const std::vector<float> &uncorrelatedFrac,
                              const double corrLength );

  /** Sets the node covariance.

   @param energies Node energies in keV, strictly increasing, all > 0;
          at most #sm_maxCovarianceNodes entries.
   @param covRowMajor Row-major N*N covariance of fractional efficiency error
          at the nodes.  Must be symmetric (to within small numerical error -
          it is symmetrized on storage), with non-negative diagonal.

   Throws std::runtime_error on invalid input.
   */
  void setNodeCovariance( const std::vector<float> &energies,
                          const std::vector<float> &covRowMajor );

  /** Sets the (optional) M*M row-major covariance of the efficiency-equation fit coefficients, or
   empty to clear it.

   For a `kExpOfLogPowerSeries` curve this is the authoritative uncertainty: see
   #DetectorEfficiencyCurve::fracCovariance, which propagates it to a fractional-efficiency
   covariance.  Nothing in this class uses it - it is the curve that knows the representation, and
   hence which of the two stores applies.

   @param covRowMajor The covariance of the coefficients that the equation has with energies in
          `energyUnits`.
   @param energyUnits Need not be the units of the equation itself, and for a fitted equation should
          be MeV: in keV the terms of the propagated variance are up to 1E15 times their sum, so even
          the rounding of a double matters with seven or more terms (and that of a float with five).
          The covariance in MeV of an equation in keV gives the uncertainty without such a loss.

   A matrix that is not a possible set of errors (asymmetric, or not positive semi-definite - see
   #covarianceIsUsable) is REFUSED rather than stored: for an equation curve it would silently win
   over a usable node covariance, and an impossible covariance propagates to *less* apparent
   uncertainty (the fit's Cholesky whitening fails and falls back to counting statistics alone).
   Throws std::runtime_error, naming the problem.
   */
  void setCoefficientCovariance( const std::vector<double> &covRowMajor, const double energyUnits );

  /** The covariance of the coefficients that an equation, whose coefficients have the covariance `covRowMajor` when its
   energies are in `fromUnits`, has when its energies are in `toUnits`. */
  static std::vector<double> coefCovarianceInUnits( const std::vector<double> &covRowMajor,
                                                    const double fromUnits, const double toUnits );

  /** Whether `covRowMajor` (row-major, size N*N) describes a possible set of errors: square,
   symmetric to within rounding, and positive semi-definite to within `1.0E-6 * max(diagonal)`.

   That tolerance is not arbitrary, and it must not be tightened without measuring first.  A real
   `MakeDrfFit::performEfficiencyFit` covariance is badly conditioned, and earlier versions saved it
   as floats: measured over an 11-energy calibration set, its smallest eigenvalue relative to the
   matrix scale is -2.2E-10 at 6 terms but -1.45E-8 at 7, so a 1.0E-8 tolerance would start silently
   dropping the coefficient covariance of every 7-term DRF.  A hand-entered impossible correlation set is negative
   by of order 0.1 to 1 of the scale, which is four orders away from either.

   `why`, when given, receives a short explanation when the answer is false.  An empty matrix is
   usable (it just says "no covariance").
   */
  static bool covarianceIsUsable( const std::vector<double> &covRowMajor,
                                  std::string *why = nullptr );

  /** For a coefficient covariance that was read from a file: whether it still has the uncertainty of the efficiency in it.
   For an equation in keV, what was rounded off can be more than the whole variance; see #setCoefficientCovariance.

   Earlier versions saved the matrix as floats, with nine digits.  The values of such a matrix are set to exactly those
   floats, so the detector keeps its hash.  If they had read the detector from a URL, the matrix was rounded much more than
   that before, to four digits of its Cholesky factor, which can be told from its values.
   */
  static bool checkCoefCovarianceRounding( std::vector<double> &covRowMajor, const double energyUnits );

  /** Sets the (optional) per-node correlated / uncorrelated fractional 1-sigma
   components the node covariance was built from - retained as provenance so a
   UI can show and re-edit the split, never used in any calculation here.

   Must be called AFTER #setNodeCovariance, which clears the split (a directly
   set covariance has none).

   @param correlatedFrac Either empty, or one entry per covariance node energy.
   @param uncorrelatedFrac Either empty, or one entry per covariance node energy.

   Throws std::runtime_error if a non-empty vector does not match the number of
   node energies, or holds a negative / non-finite value.
   */
  void setComponentSplit( const std::vector<float> &correlatedFrac,
                          const std::vector<float> &uncorrelatedFrac );

  /** Whether a per-node correlated/uncorrelated split is retained; false for a
   covariance set directly, or restored from a URL/QR (which does not carry it).
   */
  bool hasComponentSplit() const;

  const std::vector<float> &covarianceEnergies() const;

  /** Row-major N*N node covariance matrix; empty if not defined. */
  const std::vector<float> &covarianceMatrix() const;

  /** Row-major M*M fit-coefficient covariance, for energies in #coefficientCovarianceUnits; empty if
   not defined. */
  const std::vector<double> &coefficientCovariance() const;

  /** See #setCoefficientCovariance. */
  double coefficientCovarianceUnits() const;

  /** Per-node correlated fractional 1-sigma component; empty if not defined.
   See #setComponentSplit.
   */
  const std::vector<float> &correlatedComponent() const;

  /** Per-node uncorrelated (diagonal) fractional 1-sigma component; empty if
   not defined, or if the covariance was built without one.
   */
  const std::vector<float> &uncorrelatedComponent() const;

  /** Log-energy correlation length used to construct the node covariance from
   per-point uncertainties; <= 0 if the covariance was not built that way.
   */
  double correlationLength() const;

  /** Appends a "EfficiencyUncert" node under `parent`.

   A coefficient covariance for other energy units than the ones of the curve is written as "CoefCovMatrixMeV", which
   earlier versions ignore, instead of as "CoefCovMatrix".

   @param energyUnits The energy units of the curve this is the uncertainty of; see #DetectorEfficiencyCurve::energyUnits.
   */
  void toXml( ::rapidxml::xml_node<char> *parent, ::rapidxml::xml_document<char> *doc, const double energyUnits ) const;

  /** Parses a "EfficiencyUncert" node; throws std::runtime_error on error.  See #toXml for `energyUnits`. */
  void fromXml( const ::rapidxml::xml_node<char> *node, const double energyUnits );

  /** Appends url query-string entries to `parts`:
   - prefix+"EFUE" / prefix+"EFUC" / prefix+"EFUL": the node covariance - node energies, the upper
     triangle (including diagonal, N*(N+1)/2 values) of the matrix, and the correlation length.
   - prefix+"EFCC": the coefficient covariance, as the LOWER-TRIANGULAR CHOLESKY FACTOR L (column
     by column, M*(M+1)/2 values), so what is read back is `L*L^T` - positive semi-definite by
     construction, and perturbed smoothly by the rounding, where rounding the raw entries of a
     strongly anti-correlated fit matrix can blow up the propagated variance through cancellation.
     For an equation curve this is the authoritative uncertainty (see
     #DetectorEfficiencyCurve::fracCovariance), and at 5 significant figures it costs about a third
     of what the node covariance does.  Equations with many terms, at low energies, get more digits.
   - prefix+"EFCM": written instead of "EFCC" for an equation that is not in MeV: the same, but of the
     covariance for energies in MeV (see #setCoefficientCovariance).

   The correlated/uncorrelated split is still not written (it is editing provenance only, and the
   covariance it describes round-trips without it).

   @param energyUnits The energy units of the curve this is the uncertainty of; see
          #DetectorEfficiencyCurve::energyUnits.
   */
  void toUrlParts( std::map<std::string,std::string> &parts, const std::string &prefix,
                   const double energyUnits ) const;

  /** Creates an instance from url query-string entries; returns nullptr if no
   relevant keys present.  Throws std::runtime_error on malformed entries.
   See #toUrlParts for the arguments.

   Earlier versions wrote "EFCC" for the energy units of the equation, with four digits.  For an
   equation in keV with five or more terms that is mostly too few; such a matrix is left out, so the
   node covariance, if the URL has it, is used.
   */
  static std::shared_ptr<DetectorEfficiencyUncert> fromUrlParts(
                              const std::map<std::string,std::string> &parts,
                              const std::string &prefix,
                              const double energyUnits );

  /** Feeds all defined content to `hasher` (for the hash of a detector with content newer than v1.0.14). */
  void appendToHash( ceelo::ContentHasher &hasher ) const;

  /** Exact (bitwise) comparison of all members. */
  bool operator==( const DetectorEfficiencyUncert &rhs ) const;

#if( PERFORM_DEVELOPER_CHECKS )
  /** Tests whether the two objects are equal to within small numerical
   rounding (e.g., after a serialization round-trip, where float parsing may
   be off in the last ULP).  Throws std::runtime_error with a brief
   explanation when an issue is found.
   */
  static void equalEnough( const DetectorEfficiencyUncert &lhs,
                           const DetectorEfficiencyUncert &rhs );
#endif

  /** Default log-energy correlation length used when ingesting per-point
   uncertainties (ANGLE .outx, efficiency CSVs).  A value of 0.5 in ln(E)
   means: energies 20% apart have correlation ~0.94, while energies a factor
   of e (~2.72) apart have correlation exp(-2) ~ 0.14.

   These per-point uncertainties typically come from transfer/MC calculations
   whose errors are dominated by smooth, systematic model/geometry effects, so
   nearby energies are strongly correlated - treating them as independent
   would badly overestimate the freedom of the efficiency curve.

   The value actually used is serialized with the covariance, so changing this
   default will not alter previously stored DRFs.
   */
  static const double sm_defaultLogEnergyCorrLength;

  /** Default log-energy correlation length pre-filled in the ISOCS .ecc import
   UI (Gaussian mode).  Kept separate from #sm_defaultLogEnergyCorrLength so the
   .ecc default can differ from the ANGLE/CSV default without changing them.
   */
  static const double sm_defaultEccCorrLength;

  /** A log-energy correlation length large enough that all node pairs across a
   realistic energy span have rho ~ 1, i.e. "fully correlated".  Used instead of
   an infinite length so it serializes cleanly as a positive double.
   */
  static const double sm_fullyCorrelatedLength;

  /** Maximum number of covariance node energies accepted. */
  static const size_t sm_maxCovarianceNodes;

private:
  /** Node energies in keV; sorted ascending. */
  std::vector<float> m_covEnergies;

  /** Row-major N*N covariance of fractional efficiency error at the nodes. */
  std::vector<float> m_covMatrix;

  /** Optional provenance: row-major M*M covariance of efficiency-equation fit
   coefficients.
   */
  std::vector<double> m_coefCovMatrix;

  /** The energy units #m_coefCovMatrix is for; see #setCoefficientCovariance. */
  double m_coefCovUnits;

  /** Optional provenance: the per-node correlated (common-mode across energy)
   fractional 1-sigma component the node covariance was built from; empty when
   the covariance was set directly.  Same size as #m_covEnergies when set.
   */
  std::vector<float> m_corrComponent;

  /** Optional provenance: the per-node uncorrelated (diagonal) fractional
   1-sigma component; empty when there was none, or when the covariance was set
   directly.  Same size as #m_covEnergies when set.
   */
  std::vector<float> m_uncorrComponent;

  /** Log-energy correlation length used by #fromPointUncerts; <= 0 if the
   node covariance was set directly.
   */
  double m_corrLength;
};//class DetectorEfficiencyUncert


/** One raw measured full-energy-peak efficiency point, as fitted by the
 "Make Detector Response" tool (or sampled from an imported curve).

 The statistical part (peak-area fit, branching ratio) is independent between
 points; the certificate part (source activity uncertainty) is 100% correlated
 among all points sharing the same #sourceKey - that block structure is what
 lets a later grounding fit (e.g. of a Monte-Carlo-parameterized response)
 treat each calibration source's activity error as a common-mode scale.
 */
struct MeasuredEffPoint
{
  /** Gamma energy, keV. */
  float energy = 0.0f;

  /** Measured absolute full-energy-peak efficiency at the measurement
   geometry (counts per source gamma), i.e. NOT intrinsic.
   */
  float efficiency = 0.0f;

  /** Fractional 1-sigma statistical uncertainty (peak area, BR) -
   independent between points.
   */
  float fracStatUncert = 0.0f;

  /** Fractional 1-sigma source-certificate (activity) uncertainty - fully
   correlated among points with the same #sourceKey.
   */
  float fracCertUncert = 0.0f;

  /** Identity of the calibration source this point came from,
   e.g. "Eu152/SRS-1234".
   */
  std::string sourceKey;

  /** Source-to-detector-face distance, in PhysicalUnits; < 0 if unknown or
   fixed geometry.
   */
  float distance = -1.0f;

  // Optional provenance, so the functional fit can be redone from the DRF alone.  All default
  //  (absent) for points recorded before these existed; serialized and hashed only when set.

  /** Net peak area (counts) the efficiency came from, after any background subtraction, and its
   1-sigma uncertainty; 0 if unknown. */
  float peakArea = 0.0f;
  float peakAreaUncert = 0.0f;

  /** Live time, in seconds, of the spectrum the peak was fit in; 0 if unknown. */
  float liveTime = 0.0f;

  /** 1-sigma uncertainty of #distance, PhysicalUnits; 0 if none/unknown. */
  float distanceUncert = 0.0f;

  /** Background peak area that was subtracted (already scaled to this spectrums live time) and
   its 1-sigma uncertainty; < 0 if no background subtraction was done. */
  float bkgPeakArea = -1.0f;
  float bkgPeakAreaUncert = 0.0f;

  /** Spectrum file name and sample numbers (e.g. "1,2,5-9") the peak came from - hints for a
   human reader only, never dereferenced. */
  std::string fileName;
  std::string sampleNumbers;

  /** The coincidence-summing correction #efficiency has had divided out (Make Detector Response's
   optional summing correction): the measured efficiency over the true one, F = cascadeFactor x
   pileupLoss + (random sum-in counts over the counts the line alone would give).  So the efficiency
   as measured, peakArea over the gammas emitted, is efficiency x F.  All three at their defaults
   (1) when the point was not corrected. */
  float summingFactor = 1.0f;

  /** Of #summingFactor: the true-coincidence (cascade) part - summing out plus summing in - and the
   fraction of the line's events not lost to random summing (pile-up). */
  float cascadeFactor = 1.0f;
  float pileupLoss = 1.0f;

  /** What the random-summing parts of #summingFactor were computed from, so they can be redone for
   another resolving time tau (MakeDrfCalc::recorrectForResolvingTime): the recorded count rate R of
   the spectrum (counts per live second), and the random sum-in counts per unit tau over the peak's
   area (K/A, per second; K from SumPeakUtils::random_sum_k).  With x = tau n
   (SumPeakUtils::pileup_tau_true_rate of tau R), #pileupLoss is exp(-2x) and #summingFactor =
   #cascadeFactor x #pileupLoss / (1 - tau x SumPeakUtils::pileup_sum_in_factor(x) x
   #randomSumInPerTau).  Both 0 for a point not corrected for summing; R is recorded for every point
   of a corrected set, even with no resolving time. */
  float pileupRate = 0.0f;
  float randomSumInPerTau = 0.0f;

  /** True if the point is of a set corrected for summing (see #summingFactor), even if its factor
   came out as 1. */
  bool summingCorrected() const;

  /** True if any of the optional provenance fields is set. */
  bool hasProvenance() const;

  bool operator==( const MeasuredEffPoint &rhs ) const;
};//struct MeasuredEffPoint


/** A calibration source the measured points came from, keyed by #MeasuredEffPoint::sourceKey.

 Together with the per-point provenance this is what a later re-fit of the efficiency curve
 needs; spectra themselves are deliberately not kept in the DRF (the N42 export carries those).
 */
struct MeasuredSourceInfo
{
  /** Matches #MeasuredEffPoint::sourceKey. */
  std::string sourceKey;

  /** SandiaDecay nuclide symbol (e.g. "Eu152"); empty for a user-branching-ratio source. */
  std::string nuclide;

  /** Activity at the time of the characterization spectrum, PhysicalUnits. */
  double activity = 0.0;

  /** Fractional 1-sigma (certificate) activity uncertainty. */
  float fracActivityUncert = 0.0f;

  /** Source age at the time of the spectrum, PhysicalUnits; < 0 if not applicable. */
  double age = -1.0;

  /** Source-to-detector-face distance and its 1-sigma uncertainty, PhysicalUnits;
   distance < 0 if unknown / fixed geometry. */
  float distance = -1.0f;
  float distanceUncert = 0.0f;

  /** Generic shielding around the source (0 if none), or a named material. */
  float shieldAtomicNumber = 0.0f;
  float shieldArealDensity = 0.0f;
  std::string shieldMaterial;

  /** Free text: assay date and activity, certificate/serial number, Source.lib line, ... */
  std::string assayInfo;

  bool operator==( const MeasuredSourceInfo &rhs ) const;
};//struct MeasuredSourceInfo


/** The raw per-peak efficiency points a DRF was characterized from.

 Persisted with the DRF (see DetectorPeakResponse::measuredPoints) for
 provenance and later re-grounding: fitting a smooth curve and discarding the
 points loses the per-point sigmas and the per-source covariance structure
 that a Monte-Carlo-response grounding fit needs (grounding must use the RAW
 points - a pre-fit curve injects its lack-of-fit into every prediction).

 Instances are held as `shared_ptr<const MeasuredDrfPoints>` and treated as
 immutable once attached to a DetectorPeakResponse - replace, dont mutate.
 */
class MeasuredDrfPoints
{
public:
  MeasuredDrfPoints();

  bool empty() const;
  const std::vector<MeasuredEffPoint> &points() const;

  /** Sets the points; sorts by energy.  Throws std::runtime_error if any
   point has a non-positive energy or negative uncertainty.
   */
  void setPoints( std::vector<MeasuredEffPoint> points );

  /** The calibration sources the points came from; may be empty for points recorded before
   source information was kept. */
  const std::vector<MeasuredSourceInfo> &sources() const;
  void setSources( std::vector<MeasuredSourceInfo> sources );

  /** The source with the given key, or nullptr. */
  const MeasuredSourceInfo *sourceForKey( const std::string &key ) const;

  /** True if any point carries provenance beyond the original six fields, or a source table is
   present - i.e., the XML needs the serialization version that carries them. */
  bool hasProvenance() const;

  /** Builds the rich efficiency uncertainty implied by these points: node
   covariance C[i][j] = delta_ij*stat_i^2 + cert_i*cert_j*[same sourceKey].
   Points with (nearly) duplicate energies are merged (inverse-variance
   weighted stat part; largest cert kept) - as are, when there are more
   energies than DetectorEfficiencyUncert::sm_maxCovarianceNodes, those nearest
   each other, until there are not.

   Returns nullptr if there are fewer than two distinct energies.
   */
  std::shared_ptr<DetectorEfficiencyUncert> toEfficiencyUncert() const;

  /** Appends a "MeasuredEffPoints" node under `parent`. */
  void toXml( ::rapidxml::xml_node<char> *parent, ::rapidxml::xml_document<char> *doc ) const;

  /** Parses a "MeasuredEffPoints" node; throws std::runtime_error on error. */
  void fromXml( const ::rapidxml::xml_node<char> *node );

  /** Feeds all content to `hasher` (for the hash of a detector with content newer than v1.0.14). */
  void appendToHash( ceelo::ContentHasher &hasher ) const;

  bool operator==( const MeasuredDrfPoints &rhs ) const;

#if( PERFORM_DEVELOPER_CHECKS )
  /** Tests equality to within serialization rounding; throws
   std::runtime_error with a brief explanation when an issue is found.
   */
  static void equalEnough( const MeasuredDrfPoints &lhs,
                           const MeasuredDrfPoints &rhs );
#endif

private:
  /** Sorted by energy. */
  std::vector<MeasuredEffPoint> m_points;

  /** See #sources. */
  std::vector<MeasuredSourceInfo> m_sources;
};//class MeasuredDrfPoints


/** A reusable efficiency-curve, mirroring the three efficiency
 representations DetectorPeakResponse supports (energy/efficiency pairs,
 formula string, exp-of-log-power-series), plus an optional uncertainty.

 Currently used to optionally store the *total* efficiency of a detector
 (the probability an incident gamma deposits *any* energy - not just its
 full energy), to allow accounting for cascade-summing effects.

 Evaluation delegates to the same static helpers the full-energy efficiency
 of DetectorPeakResponse uses, so no logic is duplicated.

 Instances are held as `shared_ptr<const DetectorEfficiencyCurve>` and treated as
 immutable once attached to a DetectorPeakResponse - replace, dont mutate.
 */
class DetectorEfficiencyCurve
{
public:
  DetectorEfficiencyCurve();

  /** Returns true if an efficiency representation has been set. */
  bool isValid() const;

  /** Evaluates the efficiency at `energy` (in keV, PhysicalUnits).

   The interpretation (intrinsic vs per-decay) follows the geometry type of
   the owning DetectorPeakResponse; no absolute-to-intrinsic or solid angle
   corrections are applied here.

   Throws std::runtime_error if !isValid().
   */
  float efficiency( const float energy ) const;

  /** Sets from energy/efficiency pairs.
   @param pairs At least two entries; will be sorted by energy.  Energies in
          units of `energyUnits`; efficiencies must be >= 0.
   @param energyUnits The PhysicalUnits energy unit of the pair energies
          (e.g. 1.0 for keV, 1000.0 for MeV).
   Throws std::runtime_error on invalid input.
   */
  void setFromPairs( const std::vector<DetectorPeakResponse::EnergyEfficiencyPair> &pairs,
                     const float energyUnits );

  /** Sets from a formula string with energy as 'x'; see
   DetectorPeakResponse::setIntrinsicEfficiencyFormula for syntax.
   Throws std::runtime_error if the formula is invalid.
   */
  void setFromFormula( const std::string &formula, const float energyUnits );

  /** Sets from exp(A0 + A1*log(x) + A2*log(x)^2 + ...) coefficients, with
   energy evaluated in units of `energyUnits`.

   @param uncerts Optional per-coefficient 1-sigma uncertainties; must be
          empty or the same size as `coefs`.

   Throws std::runtime_error on empty coefficients or mismatched uncerts.
   */
  void setFromExpOfLogPowerSeries( const std::vector<float> &coefs,
                                   const std::vector<float> &uncerts,
                                   const float energyUnits );

  /** Clears to an invalid/empty curve. */
  void reset();

  /** Sets the representation directly from the raw fields used by
   DetectorPeakResponse serialization (database columns, XML, app-url).

   Tolerates `form == kNumEfficiencyFnctForms` (yields an invalid curve);
   rebuilds the parsed formula function when `form == kFunctialEfficienyForm`.
   Does NOT touch the (separately serialized) rich uncertainty.

   Throws std::runtime_error on inconsistent input (e.g. a non-empty formula
   that fails to parse, or uncerts whose size doesnt match the coefficients).
   */
  void setRawFields( const DetectorPeakResponse::EfficiencyFnctForm form,
                     const float energyUnits,
                     const std::vector<DetectorPeakResponse::EnergyEfficiencyPair> &pairs,
                     const std::string &formula,
                     const std::vector<float> &coefs,
                     const std::vector<float> &coefUncerts );

  DetectorPeakResponse::EfficiencyFnctForm form() const;
  float energyUnits() const;
  const std::vector<DetectorPeakResponse::EnergyEfficiencyPair> &energyEfficiencies() const;
  const std::string &formula() const;
  const std::function<float(float)> &efficiencyFcn() const;
  const std::vector<float> &expOfLogPowerSeriesCoeffs() const;

  /** Per-coefficient 1-sigma uncertainties for the exp-of-log form; empty if
   not set.  (This is the legacy diagonal uncertainty, distinct from the rich
   #DetectorEfficiencyUncert returned by #uncertainty.)
   */
  const std::vector<float> &expOfLogPowerSeriesUncerts() const;

  /** The fractional-efficiency-error covariance among `energies` (keV), row-major N*N; empty when
   this curve carries no usable uncertainty.

   Which of #DetectorEfficiencyUncert's two stores is authoritative is decided by the
   representation, so an equation and a set of measured efficiencies each use the description that
   actually belongs to them:
     - `kExpOfLogPowerSeries` - the M*M coefficient covariance, propagated analytically.  With
       `eff(E) = exp( sum_k a_k * L^k )` and `L = ln(E/energyUnits)`, `d ln(eff)/d a_k = L^k`, so the
       fractional covariance is exactly `J*Sigma*J^T` for `J[i][k] = L_i^k` - no fitting, and it
       correctly keeps the strong correlation between fitted coefficients.
     - every other form - the energy-node covariance, which is what points-derived uncertainties
       (and hand-authored ones) populate.
   Each falls back to the other store when the authoritative one is absent or does not match the
   curve (e.g. a coefficient covariance whose rank no longer matches the coefficient count), so a
   detector made before its fit covariance was retained keeps working.

   Note the two are never combined: for a fitted equation they describe overlapping information (the
   node covariance being the raw input points, the coefficient covariance the curve fitted through
   them), so adding them would double count.
   */
  std::vector<double> fracCovariance( const std::vector<double> &energies ) const;

  /** Square root of the diagonal of #fracCovariance - the 1-sigma fractional uncertainty at each
   requested energy (keV).  Empty when there is no usable uncertainty.
   */
  std::vector<double> fracUncertainties( const std::vector<double> &energies ) const;

  std::shared_ptr<const DetectorEfficiencyUncert> uncertainty() const;
  void setUncertainty( std::shared_ptr<const DetectorEfficiencyUncert> uncert );

  /** Returns a copy of this curve with every efficiency value multiplied by
   the energy-independent constant `factor` (> 0).

   For pairs the efficiencies are scaled; for exp-of-log the constant term is
   shifted by log(factor); a formula becomes "factor*(formula)", since its text
   is what gets saved.  The (fractional) uncertainty is carried across unchanged.

   Throws std::runtime_error if the curve is invalid or factor is not > 0.
   */
  DetectorEfficiencyCurve scaledByConstant( const double factor ) const;

  /** Appends a node named `node_name` under `parent`. */
  void toXml( ::rapidxml::xml_node<char> *parent, ::rapidxml::xml_document<char> *doc,
              const char *node_name ) const;

  /** Parses a node previously written by #toXml; throws on error. */
  void fromXml( const ::rapidxml::xml_node<char> *node );

  /** Appends url query-string entries, keys prefixed by `prefix` (e.g.,
   prefix "T" gives "TEFT", "TEFX", "TEFY", "TEFE", "TEFC", "TEUNIT", and
   "TEFUE"/"TEFUC"/"TEFUL" for the uncertainty).
   */
  void toUrlParts( std::map<std::string,std::string> &parts, const std::string &prefix ) const;

  /** Creates an instance from url query-string entries; returns nullptr if no
   relevant keys present.  Throws std::runtime_error on malformed entries.
   */
  static std::shared_ptr<DetectorEfficiencyCurve> fromUrlParts(
                              const std::map<std::string,std::string> &parts,
                              const std::string &prefix );

  /** Feeds all defined content to `hasher` (for the hash of a detector with content newer than v1.0.14). */
  void appendToHash( ceelo::ContentHasher &hasher ) const;

  /** Exact (bitwise) comparison of all members (availability-only for the
   parsed formula function).
   */
  bool operator==( const DetectorEfficiencyCurve &rhs ) const;

#if( PERFORM_DEVELOPER_CHECKS )
  /** Tests whether the two curves are equal to within small numerical
   rounding; throws std::runtime_error with a brief explanation when an
   issue is found.
   */
  static void equalEnough( const DetectorEfficiencyCurve &lhs,
                           const DetectorEfficiencyCurve &rhs );
#endif

private:
  DetectorPeakResponse::EfficiencyFnctForm m_form;

  /** PhysicalUnits energy unit the representation expects (keV == 1.0). */
  float m_energyUnits;

  /** Only filled for kEnergyEfficiencyPairs. */
  std::vector<DetectorPeakResponse::EnergyEfficiencyPair> m_energyEfficiencies;

  /** Only filled for kFunctialEfficienyForm. */
  std::string m_formula;

  /** Parsed formula; rebuilt on deserialization, not compared or hashed
   beyond availability.
   */
  std::function<float(float)> m_fcn;

  /** Only filled for kExpOfLogPowerSeries. */
  std::vector<float> m_expOfLogCoeffs;

  /** Legacy per-coefficient 1-sigma uncertainties for kExpOfLogPowerSeries;
   empty or same size as m_expOfLogCoeffs.
   */
  std::vector<float> m_expOfLogCoeffUncerts;

  /** Optional uncertainty of this curve. */
  std::shared_ptr<const DetectorEfficiencyUncert> m_uncert;
};//class DetectorEfficiencyCurve

#endif  //DetectorEfficiency_h
