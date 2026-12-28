#ifndef SpecMeas_h
#define SpecMeas_h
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
#include <map>
#include <array>
#include <deque>
#include <mutex>
#include <future>
#include <atomic>
#include <memory>
#include <optional>
#include <functional>

#include <Wt/WSignal.h>

#include "SpecUtils/SpecFile.h"
#include "SpecUtils/EnergyCalibration.h"

#include "InterSpec/SampleKeyedToolStates.h"



class PeakDef;
class PeakModel;
class MaterialDB;
struct PeakContinuum;
struct PeakFitDetPrefs;
class DetectorPeakResponse;
#if( USE_LLM_INTERFACE )
struct LlmInteraction;
#endif

namespace RelActCalcAuto
{
  struct RelActAutoGuiState;
}

namespace rapidxml
{
  template<class Ch> class xml_document;
}

class SpecMeas : public SpecUtils::SpecFile
{
/*
  This SpecMeas class is the class which hold not just the SpecUtils::SpecFile
  information via inheritance (the SpecUtils::SpecFile holds all info that comes
  from a measurment file, sucha as a PCF or N42 file), but all the user
  'value added' information, such as peak information, highlighted regions,
  etc.

  I do have a bit intrepidation about integrating this class so tightly with
  all the other classes in this project.
*/
  
public:
  typedef std::deque< std::shared_ptr<const PeakDef> > PeakDeque;
  typedef std::shared_ptr< PeakDeque >                 PeakDequeShrdPtr;
  // TODO: going from sample numbers to peaks isnt great; the peaks can get confused, or
  //       mis-assigned when/if sample numbers change, and also, if you change displayed detectors
  //       the peaks used dont change; so instead should use set<weak_ptr<const Measurement>> to
  //       track peak ownership.
  typedef std::map<std::set<int>, PeakDequeShrdPtr >     SampleNumsToPeakMap;

  /** Shared future/promise types for the de-duplicated automated-search-peak accessor.
   The value is the found peaks (may be null on cancel/failure).  See
   `PeakSearchGuiUtils::get_or_launch_automated_search_peaks(...)` and
   `reserveAutomatedSearchPeaks(...)`.
   */
  using AutoSearchPeaksFuture  = std::shared_future<std::shared_ptr<const PeakDeque>>;
  using AutoSearchPeaksPromise = std::promise<std::shared_ptr<const PeakDeque>>;

#if( USE_LLM_INTERFACE )
  // Forward declaration for LLM conversation history
  typedef std::map<std::set<int>, std::shared_ptr<std::vector<std::shared_ptr<LlmInteraction>>>> SampleNumsToLlmHistoryMap;
#endif
  
  //
  //typedef std::map<std::pair<std::set<int>,std::set<std::string>>, PeakDequeShrdPtr >     SampleNumsToPeakMap;
  
public:
  //Default constructor for this class
  SpecMeas();

  // Get rid of copy constructor and assignment operators.
  //  Note: this is an artifact of the development history, and can probably be implemented at some
  //        point, but we probably dont want the default constructor that would just blindly copy
  //        pointers to various things.
  SpecMeas( const SpecMeas &rhs ) = delete;
  const SpecMeas &operator=( const SpecMeas &meas ) = delete;
  
  
  //uniqueCopyContents(...):  makes *this a copy copy of 'rhs'.  this->m_peaks,
  //  this->m_detector, etc. will not point to the objects owned by 'rhs', but
  //  rather unique copies of those objects.
  //
  //  Note: this function is an artifact of development history, and should probably become
  //        operator= now; also need to check that it properly copies all member functions/
  void uniqueCopyContents( const SpecMeas &rhs );

  //~SpecMeas(): will emit the aboutToBeDeleted() signal
  virtual ~SpecMeas();
  
  //load_N42_file(...): similar to MeasurmentInfo::load_from_N42(...),
  //  but also tries to read peak info (see also SpecMeas::write_2006_N42(...))
  virtual bool load_N42_file( const std::string &filename );
  
  //load_from_N42: loads spectrum from the raw XML data. The data must be
  //  null terminated.
  virtual bool load_from_N42( std::istream &input );
  
  //load_N42_from_data(...): raw xml file data - must be 0 terminated
  virtual bool load_N42_from_data( char *data );
  
  /** Loads N42 file from raw XML file data specified by begin and end of data
      (does not need to be null terminated)
   */
  virtual bool load_N42_from_data( char *data, char *data_end );
  
  virtual void load_N42_from_doc( rapidxml::xml_document<char> &doc );
  
  /** Writes an N42-2012 file, returning if successful; an exception may be thrown if creating its contents fails. */
  virtual bool save2012N42File( const std::string &filename );
  
  /** Same as above, but an exception is treated as any other failed write, so this can be used from threads where
   nothing would catch it.
   
   If the write fails, `error_callback` (may be null) is called in the current thread, without this object being
   locked.  A partially written file may be left behind.
   
   If `peaks` is not null, they are written as the user's peaks, instead of the ones this object has.
   */
  virtual bool save2012N42File( const std::string &filename,
                              std::function<void()> error_callback,
                              std::shared_ptr<const SampleNumsToPeakMap> peaks = nullptr );
  
  //write_2006_N42(...): writes a 2006 N42 simple spectrometer file (similar to
  //  Cambio, see SpectrumInfo::write_2006_N42(...)), but with the addition of
  //  m_peaks information.
  //  Should also consider adding: m_detector, m_continuum, m_continuumVisible,
  //                               m_displayType, m_displayedSampleNumbers;
  virtual bool write_2006_N42( std::ostream &ostr ) const;

  /** Writes ascii IAEA SPE file; calls `SpecUtils::SpecFile::write_iaea_spe(...)`, and then adds
   peak information.
   */
  virtual bool write_iaea_spe( std::ostream &output,
                               std::set<int> sample_nums,
                               const std::set<int> &det_nums ) const;
  /** Adds reading back in peak information (only from InterSpec exported SPE files though). */
  virtual bool load_from_iaea( std::istream &istr );

  virtual void load_cnf_using_reader( CAMInputOutput::CAMIO &reader );

  virtual std::shared_ptr< ::rapidxml::xml_document<char> > create_2012_N42_xml() const;

  /** Same as #SpecFile::set_energy_calibration, but marks this SpecMeas as modified. */
  virtual void set_energy_calibration( const std::shared_ptr<const SpecUtils::EnergyCalibration> &cal,
                                      const std::shared_ptr<const SpecUtils::Measurement> &measurement );
  
  //guessDetectorTypeFromFileName(...): not called by default
  static SpecUtils::DetectorType guessDetectorTypeFromFileName( std::string name );
  
  /** Returns if `m` is "derived data" that is separate from the raw data, like N42-2012
   <DerivedData>, and so shouldnt be used along with the raw data.
   
   Spectra that are just the sum of other detectors in the same sample (e.g., an RSI "VD3" that is
   VD1 + VD2; see SpecUtils::Measurement::DerivedDataProperties::SumOfOtherDetectors) are not
   counted, as these are handled as a choice of which detectors to display.
   */
  static bool is_derived_sample_data( const SpecUtils::Measurement &m );
  
  /** Returns if any measurement in `file` is #is_derived_sample_data. */
  static bool contains_derived_sample_data( const SpecUtils::SpecFile &file );
  
  /** Returns the gamma detectors that are sums of other detectors, mapped to a description of
   their parts (e.g., {"VD3", "VD1 + VD2"}).
   */
  static std::map<std::string,std::string> summed_detectors( const SpecUtils::SpecFile &file );
  
  /** The sample numbers, as a range string (e.g., "1-5,8"), shortened at a comma and ended with ",…" if
   longer than `max_chars`.
   */
  static std::string briefSampleNumbers( const std::set<int> &samples, size_t max_chars );
  
  /** Returns if a spectrum title says nothing about the spectrum: empty, no letters or numbers (Unicode spaces
   and invisible characters don't count), or a placeholder like "Title", "Spectrum" or "Untitled".  A role like "Background" is not generic, since a
   file's record titled that way (e.g., in a PCF) tells which record it is.
   */
  static bool isGenericTitle( std::string title );
  
  /** The (trimmed) title shared by the records of the given samples and detectors, if they have exactly
   one title that isn't #isGenericTitle; otherwise an empty string.
   
   An empty `detectors` means all detectors.
   */
  std::string meaningfulTitle( const std::set<int> &samples, const std::vector<std::string> &detectors ) const;
  
  /** A short label for the given samples and detectors of this file, for the spectrum legend.
   
   It is the #meaningfulTitle of the records, if they have one.  Otherwise it is the leaf filename,
   followed by the displayed sample numbers (e.g., ", 1-15") if the file has more than one sample number.
   Returns an empty string if there is no usable title or filename.
   
   An empty `detectors` means all detectors.
   */
  std::string displayLabel( const std::set<int> &samples, const std::vector<std::string> &detectors ) const;
  
  std::shared_ptr<DetectorPeakResponse> detector();
  std::shared_ptr<const DetectorPeakResponse> detector() const;


  /** A named value of an item (an N42-2012 `Characteristic`). */
  struct N42Characteristic
  {
    std::string name, value;

    /** E.g. "Bq", "m", "s"; "unit-less" (what the standard's examples use) when there are none. */
    std::string units = "unit-less";

    /** One of the N42-2012 `ValueDataClassCode` values: "string", "double", "date", "dateTime",
     "boolean", "DoubleList", ... */
    std::string dataClass = "string";

    bool operator==( const N42Characteristic &rhs ) const;
  };//struct N42Characteristic


  /** Something that was measured (an N42-2012 `RadItemInformation`): e.g., a calibration source,
   with its activity.  What an item is, and so what its quantity and characteristics mean, is up to
   whoever puts it here (see MakeDrfCalc::assembleCalFile); SpecMeas only carries it to and from
   N42 files.
   */
  struct RadItemInfo
  {
    /** What its states refer to it by; unique in the file.  Made a valid XML id when written. */
    std::string id;

    std::string description;

    /** How much of it there is, the 1-sigma uncertainty of that, and the units of both (e.g., an
     activity in "Bq").  A quantity that is not positive is not written, nor such an uncertainty. */
    double quantity = 0.0;
    double quantityUncert = 0.0;
    std::string quantityUnits;

    /** Free text on how it was measured: its shape, what was around it, ... */
    std::string geometryDescription;

    std::vector<N42Characteristic> characteristics;

    /** The value of the characteristic named `name`, or nullptr. */
    const std::string *characteristic( const std::string &name ) const;

    bool operator==( const RadItemInfo &rhs ) const;
  };//struct RadItemInfo


  /** An item during the measurement of one sample (an N42-2012 `RadItemState`). */
  struct RadItemState
  {
    /** The RadItemInfo::id of the item. */
    std::string itemId;

    /** Its distance from the origin described, PhysicalUnits; negative when there is none. */
    double distance = -1.0;
    std::string originDescription;

    /** The sample number of the background spectrum that goes with this measurement of the item;
     negative when there is none.  It follows that sample when the file's sample numbers are
     changed, and is written as a characteristic of the state ("BackgroundSampleNumber"). */
    int backgroundSample = -1;

    std::vector<N42Characteristic> characteristics;

    const std::string *characteristic( const std::string &name ) const;

    bool operator==( const RadItemState &rhs ) const;
  };//struct RadItemState


  /** The items measured, and for each sample number the states of the items it measured. */
  const std::vector<RadItemInfo> &radItems() const;
  const RadItemInfo *radItem( const std::string &id ) const;
  const std::map<int,std::vector<RadItemState>> &radItemStates() const;
  const std::vector<RadItemState> &radItemStates( const int sample_number ) const;

  /** Replaces the items and their states; states of items not in `items` are dropped. */
  void setRadItems( std::vector<RadItemInfo> items, std::map<int,std::vector<RadItemState>> states );

  /** The shortest text that reads back (with #parseExactDouble) as exactly `value`: how a number
   is best put in a N42Characteristic::value. */
  static std::string exactDoubleString( const double value );

  /** Reads a number, rounded correctly - so what #exactDoubleString wrote is what is read.  False if
   `text` is not just a number. */
  static bool parseExactDouble( const std::string &text, double &value );

  /** The detector response as it was read from the spectrum file - an InterSpec N42's own
   `<DetectorPeakResponse>`, or a CNF file's efficiency - or null.

   Unlike #detector, this does not change when the user picks another detector, and it is not
   written back out: it lets the detector dialog offer the file's own detector again.
   */
  std::shared_ptr<const DetectorPeakResponse> detectorFromFile() const;

  std::shared_ptr<const PeakFitDetPrefs> peakFitDetPrefs() const;
  void setPeakFitDetPrefs( std::shared_ptr<const PeakFitDetPrefs> prefs );

  /**
  \deprecated Not consistently used if SpecMeas is used for foreground and background or whatever.
  */
  SpecUtils::SpectrumType displayType() const;
  
  /**
   \deprecated Not consistently used if SpecMeas is used for foreground and background or whatever.
   */
  const std::set<int> &displayedSampleNumbers() const;

  //aboutToBeDeleted(): signal emitted right before object destructions - useful
  //  if you want to serialize changes to disk
  Wt::Signal<> &aboutToBeDeleted();

  /** Returns the cancellation token for any peak searches launched on this
   `SpecMeas`.  The token is created lazily on first call (initial value `false`)
   and is shared by every concurrent peak-search worker for this object - a
   single call to `cancel_in_progress_peak_search()` aborts all of them.

   Convention: `*token == true` means "cancel".  The token is one-way: once
   flipped to true it stays true, which is fine because we only ever flip it
   when this `SpecMeas` (or the `InterSpec` it is loaded into) is being torn
   down.
   */
  std::shared_ptr<std::atomic<bool>> peak_search_cancel_flag() const;

  /** Also sets `flag` when the peak searches are cancelled; for work that has a cancel flag of its own (e.g., a tool call of
   the assistant, that may be given up on).  If they already are, `flag` is set right away.
   */
  void cancel_with_peak_search( const std::shared_ptr<std::atomic<bool>> &flag ) const;

  /** If a cancel token has been created, sets `*m_peakSearchCanceled = true`, and the flags of `cancel_with_peak_search(...)`.
   Any in-flight peak search worker that holds a `shared_ptr` to the same token
   will observe the change at its next cooperative check point and return.
   Safe to call multiple times.
   */
  void cancel_in_progress_peak_search();

  
  /** Calls `info->save2012N42File( filename, error_callback )` from one of the WServer's threads, and then
   `success_callback` if the write succeeded.
   
   The user's peaks, and conversations with the assistant, written are the ones there are when this function is called,
   which must be by the session `info` is used in, as changing them does not lock `info` (see `PeakModel`).

   Either callback may be null.  They are called from the WServer's thread, so must make sure what they use
   is still alive.
   */
  static void save2012N42FileInClientThread( std::shared_ptr<SpecMeas> info,
                                            const std::string filename,
                                            std::function<void()> error_callback,
                                            std::function<void()> success_callback = nullptr );

  //setDetector(): set not only the detector of *this, but also of all of its
  //  observers, so they all point to the same object in memory
  void setDetector( std::shared_ptr<DetectorPeakResponse> det );

  //detectorChangedCallback(): right now just calls setDetector(), but may
  //  change in the future or be removed.
  void detectorChangedCallback( std::shared_ptr<DetectorPeakResponse> det );


  void displayedSpectrumChangedCallback( SpecUtils::SpectrumType type,
                                         std::shared_ptr<SpecMeas> measurment,
                                         std::set<int> sample_numbers,
                                         std::vector<std::string> detectors  );
  virtual void cleanup_after_load( const unsigned int flags
                                         = SpecFile::StandardCleanup );
  
  /** Removes peaks, LLM history, tool states, displayed sample numbers, and similar if any of the
   sample numbers or detectors referencing the information are no longer present in the SpecMeas
   object.  Information keyed by the empty set of sample numbers is kept.
   
   This function is primarily useful if you remove some sample numbers.
   */
  void cleanup_orphaned_info();

  /** overrides the `SpecFile::change_sample_numbers` by first calling that function, and then fixing the SpecMeas
   specific stuff up for any chnages, by calling `SpecMeas::change_sample_numbers_spec_meas_stuff(...)`.
   */
  virtual void change_sample_numbers( const std::vector<std::pair<int,int>> &from_to_sample_nums );

  /** Re-keys all the information this SpecMeas keys by sample numbers - user and automated-search
   peaks, LLM conversation history, tool states, and the displayed sample numbers - using `new_key`,
   which returns the new sample numbers for a key, or std::nullopt to drop that information.

   If two keys map to the same new key, the information already under the new key is kept (for tool
   states, the more recently used is kept).  Does not change the sample numbers of the
   `SpecUtils::Measurement`s, and does not mark this file as modified.
   */
  void transformSampleKeyedInfo( const std::function<std::optional<std::set<int>>(const std::set<int> &)> &new_key );

  /** For when the measurements of `summed` are being replaced by their sum, with sample number
   `new_sample`: information keyed by exactly `summed` is moved to `{new_sample}`, information keyed
   by sample numbers that only partly overlap `summed` is dropped, and everything else is left alone.
   */
  void rekeySampleKeyedInfoForSum( const std::set<int> &summed, const int new_sample );

  /** CAUTION: returns the live deque stored in the peak map - it is the same deque
   `setPeaks(...)` clears in-place, and the same deque PeakModel mutates as the user
   edits peaks.  Also, if no entry exists for `samplenums`, this non-const overload
   INSERTS an empty entry into the map.  If you need a stable snapshot (e.g., before
   calling `setPeaks(...)` or `removePeaks(...)`), copy the deque by value first, or
   use the const overload, which has no insert side-effect.
   */
  std::shared_ptr< std::deque< std::shared_ptr<const PeakDef> > >
                                 peaks( const std::set<int> &samplenums );
  /** CAUTION: the returned deque may be modified elsewhere in the app, if for
   example the user adds or removes a peak.  However, the individual peaks will
   not be modified.  So if you plan to use the returned deque from outside of
   the main thread, you should make a new deque and fill it with pointers to the
   peaks.
   ToDo: I fixed one place I ran into the above issue, however this function
         should be rewritten to return a unique deque, instead of a pointer to
         a shared one.
   */
  std::shared_ptr<const std::deque< std::shared_ptr<const PeakDef> > >
                                 peaks( const std::set<int> &samplenums ) const;
  
  std::set<std::set<int> > sampleNumsWithPeaks() const;
  
  //removeAllPeaks(): removes all peaks for all samplenumbers.
  //  Note: does not notify PeakModel, or anywhere else.
  void removeAllPeaks();
  
  //setPeaks(): sets peaks for the specified sample numbers, getting rid of
  //  any peaks that may have existed for those sample numbers previously.
  //  The peaks stored by *this will be same pointers to peaks as passed in,
  //  but the deque will be different than passed in.
  //  Note: does not notify PeakModel, or anywhere else.
  //  CAUTION: if an entry already exists for `samplenums`, its deque is cleared and
  //  re-filled IN-PLACE, so any deque previously obtained from the non-const
  //  `peaks(...)` for these sample numbers will see its contents replaced (PeakModel
  //  relies on this aliasing; other callers have been bitten by it - copy the deque
  //  by value first if you need the old contents).  To remove an entry without
  //  touching the shared deque, use `removePeaks(...)` instead of setting empty peaks.
  void setPeaks( const std::deque< std::shared_ptr<const PeakDef> > &peakdeque,
                 const std::set<int> &samplenums );
  
  /** Removes the peaks for the given sample numbers. */
  void removePeaks( const std::set<int> &samplenums );
  
  std::shared_ptr< const PeakDeque > automatedSearchPeaks(
                                        const std::set<int> &samplenums ) const;
//  std::shared_ptr< const PeakDeque > automatedSearchInitialPeaks(
//                                            const std::set<int> &samplenums );
  
  void setAutomatedSearchPeaks( const std::set<int> &samplenums,
                                std::shared_ptr< PeakDeque > foundPeaks
                                /*, std::shared_ptr< PeakDeque > intitalPeaks*/ );
  
  std::set<std::set<int> > sampleNumsWithAutomatedSearchPeaks() const;

  /** Reserves/coalesces an automated-search-peak computation for `samplenums`.

   Atomically (under `m_autoSearchMutex`) does one of:
     - cache hit: returns a ready future holding the cached peaks; `out_promise` is null.
     - a search is already in-flight for these sample numbers: returns that same
       shared_future; `out_promise` is null.
     - nothing cached or in-flight: registers a new in-flight entry, returns its
       (not-yet-ready) shared_future AND sets `out_promise` to the promise the caller MUST
       fulfill once the search finishes.

   Only `PeakSearchGuiUtils::get_or_launch_automated_search_peaks(...)` is expected to call
   this; other code should go through that coordinating function.
   */
  AutoSearchPeaksFuture reserveAutomatedSearchPeaks(
          const std::set<int> &samplenums,
          std::shared_ptr<AutoSearchPeaksPromise> &out_promise );

  /** Removes the in-flight entry for `samplenums` (call on search completion, AFTER
   `setAutomatedSearchPeaks(...)`).  No-op if there is no entry.
   */
  void clearInFlightAutomatedSearch( const std::set<int> &samplenums );

  /** Run-once guard for background-peak recovery (see
   `recover_background_peaks_under_foreground(...)`).  `markBackgroundRecoveredForForeground`
   records that this (background) `SpecMeas`, for the given background sample numbers, has had its
   auto-search peaks augmented against a foreground identified by its displayed sample numbers;
   `hasRecoveredBackgroundForForeground` queries it.  Keyed by BOTH sample-number sets so that a
   change to either the displayed foreground or background samples re-enables recovery.  Guarded by
   `m_autoSearchMutex`.
   */
  bool hasRecoveredBackgroundForForeground( const std::set<int> &foreground_samplenums,
                                            const std::set<int> &background_samplenums ) const;
  void markBackgroundRecoveredForForeground( const std::set<int> &foreground_samplenums,
                                             const std::set<int> &background_samplenums );

  //peaksHaveBeenAdded(): marks this SpecUtils::SpecFile object as
  void setModified();

  /** The database UserState table id of the top-level user-saved state this file belongs to (i.e., the
   state the "Store" menu item will update when this file is the foreground), or -1 if not part of a state.

   Every file of a state (its foreground, background, secondary, and other not-displayed files) holds the
   states id, whether or not it is currently displayed; the app is connected to the state whenever one of
   them is the foreground.  The connection is to the file, regardless of which sample numbers are displayed.
   This quantity is set when the user loads or saves the application state; it is not written to N42 files,
   and is not copied by #uniqueCopyContents.
   */
  long long int dbStateId() const;
  
  /** Sets the database UserState table id this file is connected to; a value less than zero disconnects. */
  void setDbStateId( const long long int db_id );
  
  //shiftPeaksForRecalibration: shift the peaks for when you apply a
  //  recalibration to the spectrum, for instance after calling
  //  SpecFile::recalibrate_by_eqn(...).  Note that the PeakModel is not
  //  notified of the changes, and the shift is applied to all peaks of the
  //  SpecMeas object.
  //void shiftPeaksForRecalibration( std::vector<float> old_pars,
  //                  const std::vector< std::pair<float,float> > &old_devpairs,
  //                  SpecUtils::EnergyCalType old_eqn_type,
  //                  std::vector<float> new_pars,
  //                  const std::vector< std::pair<float,float> > &new_devpairs,
  //                  SpecUtils::EnergyCalType new_eqn_type );
  
  //translatePeakForCalibrationChange(...): translates a peaks definition from
  //  one calibration to another.
  //  XXX - Currently does not translate skew values (also, uncertainties may
  //        not be handled correctly either)!
  //
  //ToDo: Only handles polynomial or full range fraction calibration type;
  //      should handle lower channel energy.
  //static void translatePeakForCalibrationChange( PeakDef &peak,
  //                  std::vector<float> old_pars,
  //                  const std::vector< std::pair<float,float> > &old_devpairs,
  //                  SpecUtils::EnergyCalType old_eqn_type,
  //                  std::vector<float> new_pars,
  //                  const std::vector< std::pair<float,float> > &new_devpairs,
  //                  SpecUtils::EnergyCalType new_eqn_type,
  //                  const size_t nbins,
  //                  const bool translate_continuum );
  
  //appenSpecMeasStuffToXml(...): Adds the SpecMeas specific stuff (detector, 
  //  peaks, etc) to a node named <DHS:InterSpec> under 'parent'.
  //  Returns the node appended to parent.
  ::rapidxml::xml_node<char> *appendSpecMeasStuffToXml( 
                                ::rapidxml::xml_node<char> *parent ) const;
  
  
  //appendSampleNumbersToXml(...): appends sample number XML to parent, returns
  //  appended node (or null if !m_displayedSampleNumbers )
  ::rapidxml::xml_node<char> *appendSampleNumbersToXml(
                                    ::rapidxml::xml_node<char> *parent ) const;
  
  //appendDisplayedDetectorsToXml(...): appends displayed detector names XML to parent, returns
  //  appended node (or null if !m_displayedSampleNumbers )
  ::rapidxml::xml_node<char> *appendDisplayedDetectorsToXml(
                                    ::rapidxml::xml_node<char> *parent ) const;
  
  
  //decodeSpecMeasStuffFromXml(...): Parent node should be named "DHS:InterSpec"
  //Throws on error.
  void decodeSpecMeasStuffFromXml( const ::rapidxml::xml_node<char> *parent );

  /** Writes #radItems and #radItemStates into an N42-2012 document as the standard's
   `RadItemInformation` and `RadItemState` elements, and - for a detector characterization file,
   i.e. one with an item whose quantity is an activity and a detector response that has the
   measured points it was made from - that response as the standard's
   `IntrinsicFullEnergyPeakEfficiencyCalibration` and `FWHMCalibration` tables, for other programs
   (InterSpec reads its own, complete, record of the response).

   A characteristic's value is written with no-break spaces in place of its spaces when it has
   punctuation in more than one of its words - all the standard's `NonBlankString` allows it then
   - and read back with spaces.

   \param RadInstrumentData The document's root, with its measurements already in it.
   */
  void addRadItemsToN42( ::rapidxml::xml_node<char> *RadInstrumentData ) const;

  /** Reads #radItems and #radItemStates from an N42-2012 document, once its measurements have
   their final sample numbers; never throws.  States are read from measurements whose ids give
   their sample ("Sample3", "Survey3", as InterSpec and many instruments write them). */
  void setRadItemsFromN42( const ::rapidxml::xml_node<char> *RadInstrumentData );

  /** Makes the sample numbers of a just-parsed N42 file InterSpec wrote match the ones its
   <DHS:InterSpec> information is keyed by; must be called before #decodeSpecMeasStuffFromXml.

   Uses the <AllSampleNumbers> written with the file.  For files written before it existed, which
   for search-mode data starting with a long background read back numbered from 0, restores the
   numbering InterSpec used to read these files with.

   \param RadInstrumentData The parsed N42-2012 <RadInstrumentData> node.
   \param interspec_node The <DHS:InterSpec> child of `RadInstrumentData`.
   */
  void reconcileSampleNumbersWithInterSpecXml( const ::rapidxml::xml_node<char> *RadInstrumentData,
                                               const ::rapidxml::xml_node<char> *interspec_node );
  
  
  void addPeaksToXml( ::rapidxml::xml_node<char> *peaksnode ) const;
  void addPeaksFromXml( const ::rapidxml::xml_node<char> *peaksnode );
  
#if( PERFORM_DEVELOPER_CHECKS )
  //equalEnough(...): tests whether the passed in Measurement objects are
  //  equal, for most intents and purposes.  Allows some small numerical
  //  rounding to occur.
  //Throws an std::exception with a brief explanaition when an issue is found.
  static void equalEnough( const SpecMeas &lhs, const SpecMeas &rhs );
#endif
  
  
  /** The analysis tools whose GUI state is saved with the spectrum file. */
  enum class ToolState : int
  {
    /** The "Activity/Shielding Fit" tool (`ShieldingSourceDisplay`); root node <ShieldingSourceFit>. */
    ShieldingSourceFit,

    /** The "Isotopics from peaks" tool (`RelActManualGui`); root node <RelActManualGui>. */
    RelActManual,

    /** The "Isotopics by nuclides" tool (`RelActAutoGui`); root node <RelActCalcAuto>. */
    RelActAuto,

    NumToolStates
  };//enum class ToolState

  /** The name of the root XML node of a tool's state. */
  static const char *toolStateXmlName( const ToolState type );

  /** Returns the tool state to use for the given foreground sample numbers: the one saved for exactly
   these sample numbers, else the most recently used one (which these samples inherit), else nullptr.

   Tool states are keyed by the foreground sample numbers displayed when they were saved; see
   `SampleKeyedToolStates`.

   \param is_exact If non-null, set to whether the returned state was saved for exactly `samples`.
   */
  std::shared_ptr<const rapidxml::xml_document<char>> toolState( const ToolState type,
                                                                const std::set<int> &samples,
                                                                bool *is_exact = nullptr ) const;

  /** Returns the most recently used state of the tool, or nullptr.  For uses where there are no
   displayed sample numbers to key by (e.g., batch exemplars, tests).
   */
  std::shared_ptr<const rapidxml::xml_document<char>> toolState( const ToolState type ) const;

  /** Saves a tool state for the given foreground sample numbers, making it the most recently used.
   Passing a nullptr `doc` removes the state for exactly these sample numbers.
   Marks this file as modified, if the content changed.
   */
  void setToolState( const ToolState type, const std::set<int> &samples,
                     std::unique_ptr<rapidxml::xml_document<char>> &&doc );

  /** Makes the state saved for exactly these sample numbers the most recently used one, if there is
   one.  Does not mark this file as modified.
   */
  void markToolStateUsed( const ToolState type, const std::set<int> &samples );

  /** All of a tool's saved states.  Be careful about holding the reference while other threads may
   modify this SpecMeas.
   */
  const SampleKeyedToolStates &toolStates( const ToolState type ) const;

  /** Replaces all of a tool's saved states; marks this file as modified. */
  void setToolStates( const ToolState type, const SampleKeyedToolStates &states );

  /** Removes all of a tool's saved states; marks this file as modified if there were any. */
  void clearToolStates( const ToolState type );

  /** Shorthand for `toolState( ToolState::ShieldingSourceFit, ... )`. */
  std::shared_ptr<const rapidxml::xml_document<char>> shieldingSourceModel( const std::set<int> &samples,
                                                                           bool *is_exact = nullptr ) const;
  /** Shorthand for `toolState( ToolState::ShieldingSourceFit )`, the most recently used state. */
  std::shared_ptr<const rapidxml::xml_document<char>> shieldingSourceModel() const;

#if( USE_REL_ACT_TOOL )
  /** Gets the RelActAuto state to use for the given foreground sample numbers (see #toolState) as a
   struct.  Returns nullptr if there is no state, or it could not be parsed.
   */
  std::unique_ptr<RelActCalcAuto::RelActAutoGuiState> getRelActAutoGuiState( const std::set<int> &samples,
                                                                              bool *is_exact = nullptr ) const;

  /** Gets the most recently used RelActAuto state as a struct, or nullptr. */
  std::unique_ptr<RelActCalcAuto::RelActAutoGuiState> getRelActAutoGuiState() const;

  /** Saves the RelActAuto state for the given foreground sample numbers.  Pass nullptr to remove the
   state for exactly these sample numbers (they will then inherit the most recently used state).
   */
  void setRelActAutoGuiState( const std::set<int> &samples, const RelActCalcAuto::RelActAutoGuiState *state );
#endif //#if( USE_REL_ACT_TOOL )

#if( USE_LLM_INTERFACE )
  /** Gets the LLM conversation history for the specified sample numbers. */
  std::shared_ptr<std::vector<std::shared_ptr<LlmInteraction>>> llmConversationHistory( const std::set<int> &samplenums ) const;

  /** Sets the LLM conversation history for the specified sample numbers. */
  void setLlmConversationHistory( const std::set<int> &samplenums, std::shared_ptr<std::vector<std::shared_ptr<LlmInteraction>>> history );
  
  /** Removes LLM conversation history for the specified sample numbers. */
  void removeLlmConversationHistory( const std::set<int> &samplenums );
  
  /** Gets all sample number sets that have LLM conversation history. */
  std::set<std::set<int>> sampleNumsWithLlmHistory() const;
  
  /** Removes all LLM conversation history. */
  void removeAllLlmConversationHistory();
#endif //#if( USE_LLM_INTERFACE )

protected:
  /** Changes all instances of the first sample number, to the second sample number in `m_peaks`, `m_autoSearchPeaks`,
   `m_displayedSampleNumbers`, `m_llmConversationHistory`, and `m_toolStates`.  DOES NOT change the
   sample numbers of `SpecUtils::Measurement` - see `change_sample_numbers` for that.
   */
  void change_sample_numbers_spec_meas_stuff( const std::vector<std::pair<int,int>> &from_to_sample_nums );

  //m_peaks: is only accessed by the PeakModel class for the foreground spectrum - it shouldnt be set or
  //         modified anywhere else. When a new primary spectrum is loaded in
  //         InterSpec::setSpectrum(...), the m_peaks variable is passed
  //         to the PeakModel class, so it then controls inserting or removing
  //         peaks.  There are some places where the peaks for background/secondary are modified, but as of
  //         20250802, this isnt carefully controlled, or the UI isnt updated from this.
  
  enum XmlPeakSource{ UserPeaks, AutomatedSearchPeaks /*, AutomatedSearchInitialPeaks */ };
  static const char *toString( const XmlPeakSource source );
  static XmlPeakSource xmlPeakSourceFromString( const std::string &val );
  
  /** Returns `m_peaksToWrite` if it is set, or else `m_peaks`. */
  std::shared_ptr<const SampleNumsToPeakMap> peaksToWrite() const;
  
  static void addPeaksToXmlHelper(
                  const SpecMeas::SampleNumsToPeakMap &peaks,
                  const XmlPeakSource source,
                  rapidxml::xml_node<char> *peaksnode,
                  std::map<std::shared_ptr<PeakContinuum>,int> &continuumids,
                  std::map<std::shared_ptr<const PeakDef>,int> &peakids );

  
  //Note that if the user select many permutaions of display sample numbers for
  //  a single spetrum file, the memmorry usage could kinda grow (but I expect
  //  a PeakDeque to be relatively small in size, in general)
  std::shared_ptr< SampleNumsToPeakMap > m_peaks;

  /** If not null, what is written to N42 files instead of `m_peaks`; only set, with `mutex_` locked, during
   `save2012N42File(...)`.
   */
  std::shared_ptr<const SampleNumsToPeakMap> m_peaksToWrite;

  std::shared_ptr<DetectorPeakResponse> m_detector;

  /** See #detectorFromFile. */
  std::shared_ptr<const DetectorPeakResponse> m_detectorFromFile;

  /** Peak fitting preferences (coarse detector type, default skew, skew params).
   If null, no preferences have been determined yet.
   */
  std::shared_ptr<const PeakFitDetPrefs> m_peakFitDetPrefs;

  /** \TODO: Currently m_displayType, m_displayedSampleNumbers, and m_displayedDetectors track
   foreground, or background, or secondary, but this doesnt cover case where this SpecMeas is
   being used for two of these catagories... Should upgrade this mechanism to track all of these
   cases, or get rid of it totally.
   */
  std::shared_ptr<SpecUtils::SpectrumType> m_displayType;
  std::shared_ptr<std::set<int> > m_displayedSampleNumbers;
  std::shared_ptr<std::vector<std::string> > m_displayedDetectors;

  
  SampleNumsToPeakMap m_autoSearchPeaks;
//  SampleNumsToPeakMap m_autoSearchInitialPeaks;

  /** In-flight automated-search-peak computations, keyed by sample numbers, so that
   concurrent callers coalesce onto a single search instead of each launching their own.
   Guarded by `m_autoSearchMutex`.  See `reserveAutomatedSearchPeaks(...)`.

   Note the lock ordering invariant: `m_autoSearchMutex` is always acquired BEFORE the
   inherited `mutex_` (which guards `m_autoSearchPeaks`), never the reverse.
   */
  std::map<std::set<int>, AutoSearchPeaksFuture> m_autoSearchInFlight;

  /** (foreground sample numbers, background sample numbers) pairings this (background) `SpecMeas`
   has already had its auto-search peaks recovered/augmented for; the run-once guard for
   background-peak recovery.  Guarded by `m_autoSearchMutex`.
   */
  std::set<std::pair<std::set<int>,std::set<int>>> m_bgRecoveredForForeground;

  /** Guards `m_autoSearchInFlight` and `m_bgRecoveredForForeground`. */
  mutable std::mutex m_autoSearchMutex;
  
  /** The GUI states of the analysis tools, indexed by `ToolState`, each keyed by foreground sample
   numbers.  Kept even if the tool isnt compiled in, so they arent lost when the file is re-saved.
   */
  std::array<SampleKeyedToolStates,static_cast<size_t>(ToolState::NumToolStates)> m_toolStates;

  /** See #radItems and #radItemStates. */
  std::vector<RadItemInfo> m_radItems;
  std::map<int,std::vector<RadItemState>> m_radItemStates;

#if( USE_LLM_INTERFACE )
  /** Makes `m_llmHistoryCopies` the same as `m_llmConversationHistory` is now; only to be called by the session. */
  void updateLlmHistoryCopies();

  SampleNumsToLlmHistoryMap m_llmConversationHistory;

  /** Copies of the conversations in `m_llmConversationHistory`, which are what other threads than the session's write to N42
   files, as the assistant may be adding to the conversations themselves, without locking anything.

   They are of when the session last set the conversations, or last gave this file to another thread.  Conversations without
   a copy are as they were read from a file.  The copies are never modified, so can be shared.
   */
  SampleNumsToLlmHistoryMap m_llmHistoryCopies;
#endif
  
  Wt::Signal<> m_aboutToBeDeleted;

  /** Cancellation token shared with any in-flight peak search workers.
   `nullptr` until the first call to `peak_search_cancel_flag()`.  Convention is
   `true` = cancel.  Protected by `m_peakSearchCanceledMutex` for thread-safe
   lazy creation; the atomic itself takes care of concurrent reads/writes once
   created.
   */
  mutable std::shared_ptr<std::atomic<bool>> m_peakSearchCanceled;

  /** The flags given to `cancel_with_peak_search(...)`.  Also protected by `m_peakSearchCanceledMutex`. */
  mutable std::vector<std::weak_ptr<std::atomic<bool>>> m_cancelWithPeakSearch;
  mutable std::mutex m_peakSearchCanceledMutex;
  
  /** ToDo/hack: we are currently using sample numbers to match peaks fit by
   InterSpec up to specific Measurement's.  This variable tells us if we need
   to strictly enforce the sample numbers found in the N42 file attributes
   (which is a non-standard thing we are doing).  The real solution is to use
   MeasurementGroupReferences, for both InterSpec specific stuff, but also for
   analysis results.
   */
  bool m_fileWasFromInterSpec;
  
  /** The UserState table id of the user-saved state this file is connected to, or -1; see #dbStateId.

   Not serialized to N42 (a file opened from the filesystem must never be connected to a state).
   */
  long long int m_dbStateId;
  
  /** Version of XML serialization of the <DHS:InterSpec> node.
   Changes:
   - Added version field to xml 20200807, with initial value 1.  Added <DisplayedDetectors> field.
   - 20260302, version 2: added <PeakFitDetPrefs>.
   - 20261021, version 3: added <AllSampleNumbers>, so the sample numbers InterSpec keys its
     information by can be restored if the N42 is read back with different sample numbers.
   - 20261119, version 4: tool states (<ShieldingSourceFit>, <RelActManualGui>, <RelActCalcAuto>)
     may each appear multiple times, keyed by a `samples` attribute, most recently used first; see
     `SampleKeyedToolStates::toXml`.  Files with a single sample number are written as before.
   */
  static const int sm_specMeasSerializationVersion;
  
  static const int sm_peakXmlSerializationVersion;
};//class SpecMeas


#endif //SpecMeas_h
