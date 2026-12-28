#ifndef PeakModel_h
#define PeakModel_h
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
#include <limits>
#include <string>
#include <vector>
#include <memory>
#include <iosfwd>

#include <Wt/WModelIndex.h>
#include <Wt/Chart/WDataSeries.h>
#include <Wt/WAbstractItemModel.h>

#include <Wt/WAny.h>

#include "InterSpec/PeakDef.h"

class SpecMeas;

namespace SpecUtils
{
  class Measurement;
  enum class SpectrumType : int;
}

namespace SandiaDecay
{
  struct Nuclide;
  struct Element;
  struct Transition;
  struct EnergyIntensityPair;
}//namespace SandiaDecay


class PeakModel: public Wt::WAbstractItemModel
{
  /**
   This class stores the peaks of of the currently displayed foreground spectrum.
   
   Each 'row' is a peak whose parent index is always the default index.
   That is, the row specifies the peak, and the column represents
   various peak values, as specified by the 'Columns' enum.
   
   All functions refer to the foreground, except `peaks(SpectrumType)` and `measurement(SpectrumType)` - which just returns what
   `setPeakFromSpecMeas(...)` was last called for the type (currently only the main InterSpec class do anything other than for foreground).
   
   Incomplete TODO list:
   - add a `replacePeaks(orig,newer)` function to allow updating peak quanitites in one step
   - Or allow setting kLowerX/kUpperX columns in setData(...) function
  */

public:
  enum Columns
  {
    kIsotope,           //The isotope to display as the isotope responsible for this gamma line
    kUseForCalibration,
    kUseForManualRelEff,
    kMean, kFwhm, kAmplitude,
    kCps,
    kPhotoPeakEnergy,
    kDifference,  //calculate the difference
    kUseForShieldingSourceFit,
    // kCandidateIsotopes appears to be deprecated and not used
    kCandidateIsotopes,
    kPeakLineColor,
    kUserLabel,
    kHasSkew, kSkewAmount,
    kType, kLowerX, kUpperX, kRoiCounts, kContinuumType,
    kNumColumns
  };//enum Columns
  
  typedef std::shared_ptr<const PeakDef> PeakShrdPtr;

public:
  /** Factory for `PeakModel`.

   `PeakModel` is always owned via `std::shared_ptr` (the constructor is private), so it can be shared
   without ownership ambiguity between the spectrum chart(s), the peak table view, and the various tools
   that display peaks.  Whatever is handed a model (e.g. a chart via `setPeakModel`) co-owns it for as
   long as it references it, which eliminates the dangling-`PeakModel*` footgun of the old raw-pointer
   ownership.
   */
  static std::shared_ptr<PeakModel> create();

  virtual ~PeakModel();

  /** Sets the foreground spectrum - necessary for stepped continua. */
  void setForeground( std::shared_ptr<const SpecUtils::Measurement> spec );

  //setPeakFromSpecMeas(...): when the primary spectrum is changed (either file,
  //  or the displayed sample numbers), then this function should be called to
  //  update the m_peaks pointer to be from the appropriate SpecMeas object.
  void setPeakFromSpecMeas( std::shared_ptr<SpecMeas> meas,
                            const std::set<int> &samplenums,
                            const SpecUtils::SpectrumType specType );

  /** Normally we keep the peaks added/removed up to date with the #SpecMeas passed into
   #setPeakFromSpecMeas (i.e., the #SpecMeas "owns" the peaks), but if you dont want to do
   this (i.e., you dont want the #SpecMeas to "own", or even know about the peaks), you
   can call this function.
   */
  void setNoSpecMeasBacking();
  
  
  //recommendUseForFit(...): determines whether or not the specified photopeak
  //  should be used for activity/shielding fit.
  static bool recommendUseForFit( const SandiaDecay::Nuclide *n,
                                 const float energy );

  /** Returns a niave suggestion of if a peak should be used for the manual relative efficiency
   calculations.
   
   Currently uses some hard-coded values for uranium, and otherwise returns true if above 90 keV
   (roughly above the Pb absorption edge)
   */
  static bool recommendUseForManualRelEff( const SandiaDecay::Nuclide *n, const float energy );
  
  //Functions add/delete/access peaks from - from these functions peaks will
  //  always be sorted by mean, in an increasing fashion
  size_t npeaks() const;
  const PeakDef &peak( const size_t peakn ) const;  //throws if invalid peak numbers
  PeakModel::PeakShrdPtr peakPtr( const size_t peakn ) const;  //throws if invalid peak numbers
  
  //nearestPeak(...): returns the nearest peak in energy.  If no peaks will
  //  return a null pointer
  PeakModel::PeakShrdPtr nearestPeak( double energy ) const;
  
  //indexOfPeak(): returns index of peak passed in; an invalid index if peak
  //  pointed to by 'peak' isnt in this model.  Note that comparison is done
  //  using the PeakDef memory location, not the PeakDef attributes.
  Wt::WModelIndex indexOfPeak( const PeakShrdPtr &peak ) const;
  
  std::shared_ptr<const std::deque< PeakModel::PeakShrdPtr > > peaks() const;
  std::vector<PeakDef> peakVec() const;
  
  const std::deque<std::shared_ptr<const PeakDef>> &sortedPeaks() const;

  /** Get the currently set peaks - this requires that `setPeakFromSpecMeas(spec, samples, type)`
   has been called to set these - currently the only place that does this for anything besides the foreground is the main InterSpec class.
   
   All other functions in this class refer to foreground peaks, except `peaks(SpectrumType)` and `measurement(SpectrumType)`.
   */
  std::shared_ptr<const std::deque<std::shared_ptr<const PeakDef>>> peaks( const SpecUtils::SpectrumType type ) const;
  
  std::weak_ptr<SpecMeas> measurement( const SpecUtils::SpectrumType type );
  
  Wt::Signal<> &backgroundPeaksChanged();
  Wt::Signal<> &secondaryPeaksChanged();
  
  
  /** Get the currently set secondary peaks - this requires that `setPeakFromSpecMeas(back, backSamples, SpectrumType::SecondaryForeground)`
   has been called to set these - currently the only place that does this is the main InterSpec class.
   
   All other functions in this class refer to foregorund peaks, except `backgroundPeaks()` and `secondaryPeaks()`.
   */
  std::shared_ptr<const std::deque<std::shared_ptr<const PeakDef>>> secondaryPeaks() const;
  
  //definePeakXRangeAndChi2(...): Inorder to save cpu (and mostly memorry access
  //  time) later on, this function will define the lower and upper energy range
  //  of peaks that have a polynomial continum defined, and have not already had
  //  the lower and upper energy values defined.  Chi2 is always computed. This
  //  function is called for all peaks in addPeaks, addPeak, and setPeaks.
  void definePeakXRange( PeakDef &peak );
  
  //addNewPeak(...): adds peak to the model, and returns index of added peak.
  //  Note that if you want the added peak to be assigned to be from the
  //  currently showing reference gamma lines, you should call
  //  InterSpec::addPeak(...)
  Wt::WModelIndex addNewPeak( const PeakDef &peak );
  
  //addPeaks(...): adds multiple peaks to the model.
  //  Does not assign currently showing reference gamma lines to peaks
  void addPeaks( const std::vector<PeakDef> &peaks );
  void addPeaks( const std::vector<std::shared_ptr<const PeakDef>> &peaks );
  
  //setPeaks(...): removes all old peaks and adds peaks passed in
  void setPeaks( std::vector<PeakDef> peaks );

  
  //setPeaks(...): a convience function that calls the setPeaks(vector<PeakDef>)
  //  function.
  //  Note, the PeakDef objects pointed to in 'peaks' are not what are added
  //  to the model, but rather copies of them.
  //void setPeaks( const std::vector<std::shared_ptr<const PeakDef> > &peaks );
  
  /** Sets the models current peaks to what is passed in, trying to not make a copy of the peaks.
   
   If a peak (or rather its PeakContinuum), doesnt have energy range defined, then a copy of the peak will
   be made, and energy range defined.
   */
  void setPeaks( std::vector<std::shared_ptr<const PeakDef>> peaks );
  
  /** Sets the peaks of the spectrum displayed as `type`.
   
   If the same spectrum is displayed as more than one type, then those types share the same list of peaks, and all of
   them are updated (including the rows of this model, if one of them is the foreground).
   */
  void setPeaks( const std::deque<std::shared_ptr<const PeakDef>> &peakdeque, const SpecUtils::SpectrumType type );
  
  //removePeak( size_t ):  removes the specified `peakn`, where the peakn refers
  //  to the peak at position `peakn` when sorted by peak means (similar
  //  behavior as all other functions which refer to peaks by index).
  //  Throws if invalid peak numbers.
  void removePeak( const size_t peakn );
  
  //removePeak( WModelIndex ): removed peak at specified index.
  //  Throws if invalid peak index.
  void removePeak( Wt::WModelIndex index );
  
  //removePeak( PeakShrdPtr ): remove peak passed in
  //  Throws if the model does not contain a pointer == to the one passed in.
  void removePeak( PeakModel::PeakShrdPtr peak );
  
  /** Removes all the passed in peaks.
   
   Prefer this function call over #removePeak whenever there is more than one peak, to allow (future) undo/redo implementation.
   
   Will throw runtime exception if and of the peaks are not owned by this model.
   */
  void removePeaks( const std::vector<PeakModel::PeakShrdPtr> &peak );
  
  //removeAllPeaks(): removes all peaks
  void removeAllPeaks();
  
  
  /** Returns all peaks owned by this model that share a continuum with the peak passed in, including the peak passed in.
   
   Throws exception if peak passed in is non-null and not owned by this model.
   */
  std::vector<std::shared_ptr<const PeakDef>> peaksSharingRoi( const std::shared_ptr<const PeakDef> &peak );
  
  /** Returns all peaks owned by this model that DO NOT share a continuum with the peak passed in.
   
   Throws exception if peak passed in is non-null and not owned by this model.
   */
  std::vector<std::shared_ptr<const PeakDef>> peaksNotSharingRoi( const std::shared_ptr<const PeakDef> &peak );
  
  /** Removes the passed in 'originalPeak', then creates a new peak with values of 'newPeak'.
   
   Causes the removeRow() followed by the rowsInserted() signals to be emitted.
   
   Throws exception if peak passed in is non-null and not owned by this model.
   */
  void updatePeak( const std::shared_ptr<const PeakDef> &originalPeak, const PeakDef &newPeak );

  /** Similar to #updatePeak, but for multiple peaks.
   
   Original and new peaks do not have to be the same size.
   Will potentially cause multiple removeRow() and rowsInserted() signals to be emitted.
   
   Throws exception if and original peaks passed are not owned by this model.
   */
  void updatePeaks( const std::vector<std::shared_ptr<const PeakDef>> &originalPeaks,
                   const std::vector<PeakDef> &newPeaks );
  
  
  //setPeakFitFor(...): sets wether the specified coefficient should be fit for.
  //  The original peak is released from memory (assuming nowhere else has a
  //  shared pointer to it), and replaced with a new one, but with the
  //  m_fitFor[coef] value changed.  No changed/removed/added signals are
  //  emmitted, and nothing else is done.
  //  Note that this function is kinda against the philosphy of this class,
  //  but is used as an optimization to keep from updating the chart and every
  //  where else when the fitFor value is changed since it is only changed from
  //  the PeakEdit widget, and also only used in the PeakEdit widget.  If
  //  anything ever will be effected by changing the fitFor value, then this
  //  approach should be changed/reconsidered.
  //Throws runtime_error when an invalid index is passed in, or there is no
  //  spectrum loaded
  void setPeakFitFor( const Wt::WModelIndex index,
                      const PeakDef::CoefficientType coef,
                      const bool fitfor );
  
  /** As #setPeakFitFor, for whether `peak` is used for a detector efficiency
   (PeakDef::useForDrfIntrinsicEffFit), which nothing displayed shows: the peak is replaced in place,
   with no rows removed or added, so an editor open on it and what follows the peaks are undisturbed.
   Returns the peak that replaced it (or `peak`, if it already had that value); throws if `peak` is
   not one of this model's.
   */
  PeakShrdPtr setPeakUseForDrfIntrinsicEff( const PeakShrdPtr &peak, const bool use );

  //setContinuumPolynomialFitFor(...): analagous to setPeakFitFor(...), but for
  //  the continuum polynomial coefficients.
  void setContinuumPolynomialFitFor( const Wt::WModelIndex index,
                                     size_t polyCoefNum,
                                     const bool fitfor );

  //setAllPeaksUseForShieldingSourceFit(...): sets useForShieldingSourceFit on every peak that
  //  has a parent nuclide, in a single batch, emitting exactly one model refresh.  This avoids
  //  the per-peak re-sort/dataChanged storm (from calling setData once per peak) that leaves the
  //  tree view's "use" checkboxes visually stale.  Returns the number of peaks changed.
  size_t setAllPeaksUseForShieldingSourceFit( const bool use );


  //Functions for the Wt::WAbstractItemModel interface - from these functions
  //  peaks will be sorted according to m_sortColumn and m_sortOrder
  const PeakShrdPtr &peak( const Wt::WModelIndex &index ) const;
  
  virtual int rowCount( const Wt::WModelIndex &parent = Wt::WModelIndex() ) const;
  virtual int columnCount( const Wt::WModelIndex &parent = Wt::WModelIndex() ) const;
  virtual Wt::WModelIndex parent( const Wt::WModelIndex &index ) const;
  virtual Wt::cpp17::any data( const Wt::WModelIndex &index, Wt::ItemDataRole role = Wt::ItemDataRole::Display ) const;
  virtual Wt::WModelIndex index( int row, int column, const
                                 Wt::WModelIndex &parent = Wt::WModelIndex() ) const;
  virtual Wt::cpp17::any headerData( int section,
                                 Wt::Orientation orientation = Wt::Orientation::Horizontal,
                                 Wt::ItemDataRole role = Wt::ItemDataRole::Display ) const;

  virtual bool removeRows( int row, int last,
                             const Wt::WModelIndex &parent = Wt::WModelIndex() );
  //removeColumns(...) should not be used and will throw std::runtime_error
  //  if called - after testing, can remove this function
  virtual bool removeColumns( int row, int count,
                              const Wt::WModelIndex &parent = Wt::WModelIndex() );

  virtual Wt::WFlags<Wt::ItemFlag> flags( const Wt::WModelIndex &index ) const;
  virtual bool setData( const Wt::WModelIndex &index, const Wt::cpp17::any &value,
                        Wt::ItemDataRole role = Wt::ItemDataRole::Edit );

  /** Reads a number the user typed into the peak table; all of the text must be the number, so that "12,34" is not
   taken as 12.  A comma may separate thousands, as in "12,345"; see PhysicalUnitsLocalized::typedCommaMayBeThousands.
   
   \param txt The text the user typed.
   \param is_energy If the text may end in "eV", "keV", or "MeV"; without a unit it is in keV.
   \param value Set to the number (for an energy, in keV), only if true is returned.
   \returns If the text is a (finite) number.
   */
  static bool read_table_number( std::string txt, const bool is_energy, double &value );

  /** Reads a number that may have an uncertainty, like "1332.5 +- 0.4 keV" (or with the plus-minus sign).  A unit after
   only one of the two numbers is for both.

   \param uncert Set to the uncertainty, or to -1 if there is none, only if true is returned.
   \returns If both are numbers, and the uncertainty is not negative.
   */
  static bool read_table_number( const std::string &txt, const bool is_energy, double &value, double &uncert );

  /** What to tell the user when a mean they entered (in keV) is refused, for not being in the spectrum. */
  static Wt::WString mean_outside_spectrum_msg( const double mean, const SpecUtils::Measurement &spectrum );

  
  enum class SetGammaSource
  {
    /** New source matched old source. */
    NoSourceChange,
    
    /** Source changes, but its use for shielding/source fit didnt. */
    SourceChange,
    
    /** Source changes and use shielding/source fit changed. */
    SourceAndUseChanged,
    
    /** Faield to set the source - invalid specification.  The peak is not changed. */
    FailedSourceChange
  };//enum class SetGammaSource
  
  /** Sets the nuclide for the given peak.
   \param peak Peak to set nuclide for
   \param src_type The source type (normal, xray, single escape, double escape, annih.) for this peak.
   \param nuclide The nuclide to set for the peak; may be nullptr.
   \param ref_energy The energy of the photopeak from the nuclide that should be associated with the peak.  Note, you must give
          this value; i.e.,  the \p peak mean will not be used.  If you are setting peak as a S.E. or D.E., you should pass in the
          full-energy gamma value (i.e., for the 2103 and 1592 keV S.E. and D.E. peaks you would pass in a value of 2614 keV.
   \param window_width The relative width to use for weighting amplitude against closeness in energy.  If zero or less, no weighting
          will be used (i.e., closest gamma in energy will be used)
   */
  static SetGammaSource setNuclide( PeakDef &peak,
                                    const PeakDef::SourceGammaType src_type,
                                    const SandiaDecay::Nuclide * const nuclide,
                                    const double ref_energy,
                                    const double window_width = 0.0 );
  static SetGammaSource setXray( PeakDef &peak,
                                   const SandiaDecay::Element * const element,
                                   const double ref_energy );
  /** Similar to #setNuclide, but for a reaction, given by its name, and with \p window_width in keV.
   \param max_delta_e Only the lines within this many keV of \p ref_energy are weighted by amplitude; if there are none,
          the closest line is used.
   */
  static SetGammaSource setReaction( PeakDef &peak,
                                    std::string reaction_name,
                                    const PeakDef::SourceGammaType src_type,
                                    const double ref_energy,
                                    const double window_width = 0.0,
                                    const double max_delta_e = std::numeric_limits<double>::max() );

  /** Marks the peak as a sum peak of photons with energies \p energy_a and \p energy_b (keV).
   \param label Optional source label for both photons: a nuclide ("Co60"), an element ("Pb", or
          "Pb xray"), or a reaction; empty for none (e.g., a random sum of two sources' lines).
   A peak newly marked as a sum peak is flagged for the Activity/Shielding fit (used only when the
   fit corrects for random summing), and not for "Isotopics from peaks".
   Returns FailedSourceChange if the label is not recognized.
   */
  static SetGammaSource setSumPeak( PeakDef &peak, const float energy_a, const float energy_b,
                                    std::string label );
  
  
/** Associates the peak with a given nuclide, x-ray, or reaction, specified using a string.
 
 Example input strings are:
  \c "Th232 2614 keV D.E."
  \c "H(n,g) 2223.248 keV"
  \c "Pb xray 84.9 kev"
  \c "Th232 D.E."
  \c "Co60 1173.23+1332.49 keV" (a sum peak; see PeakDef::sumPeakFromUserInput)
  \c "none"
 Where for the first three examples, the energies given in the string will be used to associate the gamma with the peak, and for the
 fourth example that doesn't given an energy will use the peaks mean (with 1022 keV added since its a D.E.).  The sixth example of "none"
 makes it so the peak is not associated with any nuclide/x-ray/reaction.
 
 \param peak The peak to make the association for.
 \param txt The string specifying the nuclide, reaction, or x-ray, as well as optionally the energy to use, an if its a x-ray, S.E., or D.E.
 \param window_width The relative width to use for weighting amplitude against closeness in energy.  If zero or less, no weighting
        will be used (i.e., closest gamma in energy will be used).  Only applicable for nuclides and reaction (i.e., not x-rays). A value of
        4.0 yields good results for when the user clicks on a on a reasonably isolated peak, but can fail  when identifying a small
        intensity photo-peak near a much larger intensity peak thats already been identified.
        If the string gives an energy, then this only matters by being larger than zero: the line is then the most intense
        one that the energy may have been rounded, or cut off, from (e.g., within 1 keV of "186 keV", but within 0.01 keV
        of "383.85 keV"), or else the closest one.
 
 \returns the status of the change.
 
 \sa setNuclide
 \sa setXray
 \sa setReaction
 \sa PeakDef::extract_energy_from_peak_source_string
 */
  static SetGammaSource setNuclideXrayReaction( PeakDef &peak, std::string txt,
                                                const double window_width );
  
  
  

  virtual void sort( int column, Wt::SortOrder order = Wt::SortOrder::Ascending );
  static bool compare( const PeakShrdPtr &lhs, const PeakShrdPtr &rhs,
                       Columns column, Wt::SortOrder order,
                       const std::shared_ptr<const SpecUtils::Measurement> &data );

  //isWithinRange(...) makes sure the peak mean is inside of the x-axis range
  bool isWithinRange( const PeakDef &peak ) const;
  bool isOutOfRange( const PeakDef &peak ) const;  //conveinience function

  /** Writes the current foreground peaks (in display sort order), with the displayed background peaks
   if present, as CSV to the given stream - the same format produced by `write_peak_csv` /
   `write_for_and_back_peak_csv` and parsed by `csv_to_candidate_fit_peaks`.

   This is the data side of the peak CSV download; the thin `WResource`/HTTP shell that exposes it lives
   with its only consumer in `PeakInfoDisplay`, so this model header stays free of any `WResource`
   dependency.
   */
  void writePeaksCsv( std::ostream &out ) const;

  //notifySpecMeasOfPeakChange(): The SpecMeas which the m_peaks actually
  //  belongs to needs to be notified when peaks are added/removed/modified, so
  //  it can mark itself as modified; this function does that notification.
  //  It also emits the signals for the background and secondary, if these share
  //  their peaks with the foreground, so call it after making the change.
  void notifySpecMeasOfPeakChange();
  
  /** Reads a CSV file generated by PeakCsvResource to peaks that are suitable
   as starting values to fit those peaks.

   Currently slightly forgiving that the CSV doesnt exactly match the output
   from this class, but flexible input is not a goal of this function (at this
   time - maybe in the future).

   The peak CSV has no file-level version field.  Where a continuum type's coefficients have changed
   meaning, the `Continuum_Type` cell instead carries a trailing `"(vN)"` - e.g.
   `"BiLinearStepCDF(v3)"` - naming the `PeakContinuum::sm_xmlSerializationVersion` its coefficients
   follow; no suffix means version 2, which is all InterSpec v1.0.14 and earlier ever wrote.  Such
   coefficients are converted on read (see `PeakContinuum::convert_legacy_bilinear_step_cdf`).
   An older InterSpec meeting a tagged type simply fails to match it, and falls back to the
   continuum it derived from the data - which is why the tag goes on the type rather than in a
   comment line an older reader would silently skip.

   Throws exception if inputs are invalid, or no peaks present in the file.
   */
  static std::vector<PeakDef> csv_to_candidate_fit_peaks(
                                                         std::shared_ptr<const SpecUtils::Measurement> meas,
                                                         std::istream &csv );
  
  /** Parses either CSV from InterSpec/PeakEasy, or from GADRAS, and returns fairly raw values from
   the CSV file.  I.e., each peak is its own ROI, there is no continuum defined, and source nuclides
   are not included into the peak.
   
   Despite the name should parse either InterSpec/PeakEasy format, or GADRAS format peaks (but has
   only been tested on GADRAS peaks).
   
   Peaks outside of the energy range of `meas`, or without a positive FWHM, are left out.
   
   Throws exception if inputs are invalid, or no peaks present in the file.
   */
  static std::vector<PeakDef> gadras_peak_csv_to_peaks( std::shared_ptr<const SpecUtils::Measurement> meas,
                                                         std::istream &csv );
  
  enum class PeakCsvType
  {
    Full,
    NoHeader,
    Compact,
    FullHtml,
    NoHeaderHtml,
    CompactHtml
  };
  
  /** Writes the peaks to a CSV file output - e.g., what the user gets when they click on the CSV download on the "Peak Manager" tab.

   See `csv_to_candidate_fit_peaks` for how the `Continuum_Type` cell carries the coefficient
   convention of the types that have changed one.
   */
  static void write_peak_csv( std::ostream &outstrm,
                             std::string specfilename,
                             const PeakCsvType type,
                             const std::deque<std::shared_ptr<const PeakDef>> &peaks,
                             const std::shared_ptr<const SpecUtils::Measurement> &data );
  
  
  static void write_for_and_back_peak_csv( std::ostream &outstrm,
                             std::string specfilename,
                             const PeakCsvType type,
                             const std::deque<std::shared_ptr<const PeakDef>> &peaks,
                             const std::shared_ptr<const SpecUtils::Measurement> &data,
                             std::string background_specfilename,
                             const std::deque<std::shared_ptr<const PeakDef>> *background_peaks,
                             const std::shared_ptr<const SpecUtils::Measurement> &background );

private:
  /** Private constructor - `PeakModel` is always created via `PeakModel::create()` so it is owned by a
   `std::shared_ptr`.  See the factory for rationale. */
  PeakModel();

protected:
  
  /** Adds a new peak to the model, returning the inserted peak and its index.
   
   Causes the rowsInserted() signal to be emitted.
   
   In the future this function will not modify undo/redo history.
   */
  std::pair<std::shared_ptr<const PeakDef>,Wt::WModelIndex> addNewPeakInternal( const PeakDef &peak );
  
  /** Removes a peak from the model.
   
   Causes the rowsRemoved() signal to be emitted.
   
   Throws exception if passed in peak is not owned by this model.
   
   In the future this function will not modify undo/redo history.
   */
  void removePeakInternal( std::shared_ptr<const PeakDef> peak );
  
  
  std::shared_ptr<const SpecUtils::Measurement> m_foreground;

  //m_peaks and m_sortedPeaks contain the same peaks, they just differ in how
  //  they are sorted.

  //Peaks are stored sorted according to peak.mean, since some of the algorithms
  //  that work on the peaks need them to be sorted by mean
  std::shared_ptr< std::deque< std::shared_ptr<const PeakDef> > > m_peaks;
  std::weak_ptr<SpecMeas> m_measurment; //Foreground
  
  std::shared_ptr<std::deque<std::shared_ptr<const PeakDef>>> m_background_peaks;
  std::weak_ptr<SpecMeas> m_background;
  Wt::Signal<> m_backgroundPeaksChanged;
  
  std::shared_ptr<std::deque<std::shared_ptr<const PeakDef>>> m_secondary_peaks;
  std::weak_ptr<SpecMeas> m_secondary;
  Wt::Signal<> m_secondaryPeaksChanged;
  
  Columns m_sortColumn;
  Wt::SortOrder m_sortOrder;
  //peaks in m_sortedPeaks are sorted according to m_sortOrder and m_sortColumn
  //  for user visualization purposes
  std::deque< PeakShrdPtr > m_sortedPeaks;

};//class PeakModel

#endif //PeakModel_h
