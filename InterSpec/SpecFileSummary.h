#ifndef SpecFileSummary_h
#define SpecFileSummary_h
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
#include <array>
#include <memory>
#include <string>
#include <vector>
#include <functional>

#include <Wt/Core/observing_ptr.hpp>

#include "InterSpec/AuxWindow.h"

class SpecMeas;
class InterSpec;
class SwitchCheckbox;
class AnaResultDisplay;
class D3SpectrumDisplayDiv;
namespace SpecUtils{ class Measurement; }
namespace SpecUtils{ enum class SpectrumType : int; }

namespace Wt
{
  class WText;
  class WComboBox;
  class WLineEdit;
  class WTextArea;
  class WFormWidget;
  class WPushButton;
  class WButtonGroup;
  class WIntValidator;
}//namespace Wt


/** The "File Meta-Info" tool (View menu): shows the meta-information of a loaded spectrum file - the
 file-level information (name, instrument, remarks, parse warnings, RIID results), and the
 information of each of its measurements, selected by sample number and detector (times, source
 type, position, remarks, ...), along with a preview of that measurement's spectrum.

 Editing is opt-in, via the "Edit" switch; once on, a change is applied to the file as soon as the
 user leaves (or hits enter in) a field, the displays are updated, and the change can be undone.

 A singleton, owned by InterSpec (see InterSpec::showFileMetaInfoTool); it is not modal, and follows
 the displayed spectrum.
 */
class SpecFileSummary : public AuxWindow
{
  friend class AuxWindow;

public:
  /** The single-line fields displayed. */
  enum class Field : int
  {
    // File level, editable
    FileName, Uuid, InstrumentType, Manufacturer, InstrumentModel, InstrumentId,
    Inspection, LaneNumber, Location,
    // File level, read-only
    DetectorType, NumSamples, NumDetectors, MemorySize,
    // Measurement level, editable
    StartTime, SourceType, LiveTime, RealTime, Title, Latitude, Longitude, PositionTime,
    // Measurement level, read-only
    DeadTime, NumChannels, EnergyRange, GammaSum, GammaCps, NeutronSum, NeutronCps,

    NumFields
  };//enum class Field

  virtual ~SpecFileSummary();

  /** Changes which of the displayed spectra (foreground, secondary, background) is shown, and selects
   its first displayed sample.
   */
  void setSpectrumType( const SpecUtils::SpectrumType type );

  /** Called by InterSpec::handleSpecMeasMetaInfoEdited after meta-information of `meas` is changed
   (including by undo/redo), to update the shown values.
   */
  void handleMetaInfoEdited( const std::shared_ptr<SpecMeas> &meas );

  /** Applies any field the user has changed, but not yet committed (e.g., still has focus in). */
  void commitPendingEdits();

  /** Which of the displayed spectra (foreground, secondary, background) is shown. */
  SpecUtils::SpectrumType spectrumType() const;

  /** The selected measurement's sample number and detector name. */
  int sampleNumber() const;
  const std::string &detectorName() const;

  /** Selects the measurement shown - if the file has that sample (e.g., when undoing closing this
   tool); if it has no measurement for `detName` at that sample, one that does is chosen.
   */
  void selectMeasurement( const int sampleNumber, const std::string &detName );

  /** Shows the larger chart of the selected measurement's spectrum (if it has one); when newly
   opened, an undo/redo step is added, so undo closes it.
   */
  void showPreviewWindow();

  /** Closes the larger chart, if open, adding an undo/redo step to re-open it. */
  void closePreviewWindow();

protected:
  // Constructor is protected; use InterSpec::showFileMetaInfoTool() to create.
  SpecFileSummary( const SpecUtils::SpectrumType spec_type, InterSpec *viewer );

  static bool isEditable( const Field f );
  static bool isMeasurementField( const Field f );

  /** If a change to the field changes the displayed spectra/time-chart (live/real/start time,
   source type), requiring them to be re-summed.
   */
  static bool affectsDisplayedData( const Field f );

  /** A setter applied to the file; `meas` is null for file-level fields. */
  typedef std::function<void( SpecMeas &, const std::shared_ptr<const SpecUtils::Measurement> & )> MetaSetter;

  /** The file, and the currently selected measurement (nullptr if not loaded/no record). */
  std::shared_ptr<SpecMeas> currentFile();
  std::shared_ptr<const SpecUtils::Measurement> currentMeasurement();

  /** The text the field should show for the current file/measurement. */
  std::string modelText( const Field f );

  /** Sets the field text to the model value - but only if the model value changed since last shown
   (or `force`), so a field the user is typing into is not clobbered by an unrelated update.
   */
  void showModelValue( const Field f, const bool force );

  /** Updates all field values, remark lists, preview, navigation, etc.

   @param fileChanged If the file (or spectrum type) changed; all file-level values are re-set.
   @param measChanged If the selected measurement changed; all measurement-level values are re-set.

   When neither is true (e.g., after an edit), only values whose model value changed are re-set, so
   a field the user may be typing in is left alone.
   */
  void refreshDisplay( const bool fileChanged, const bool measChanged );
  void updateNavigation();

  /** Updates the thumbnail (and larger preview window, if open); `dataEdited` forces re-sending the
   data even if the measurement is the same, e.g. after a live-time edit.
   */
  void updatePreview( const bool dataEdited );
  void updateRemarkLists( const bool fileChanged, const bool measChanged );

  /** Commits the user-entered value of the field, if it changed. */
  void commitField( const Field f );

  /** Applies `redo` to the file, updates displays, and inserts an undo/redo step. */
  void applyEdit( const bool measurementLevel, const bool affectsData, const Wt::WString &what,
                  MetaSetter undo, MetaSetter redo );

  void handleEditToggled( const bool editing );
  void handleSpectrumTypeRadio();
  void handleDisplayedSpectrumChanged( const SpecUtils::SpectrumType type );

  /** Selects the first displayed sample, and first displayed detector with a measurement. */
  void selectDisplayedMeasurement();

  void handleSampleStep( const int direction );
  void handleSampleNumberEntered();
  void handleDetectorSelected();

  /** If there is no measurement for the current detector at the current sample, selects one that
   has a measurement - preferring displayed detectors.
   */
  void ensureDetectorHasMeasurement();

  // Remarks
  /** Adds a row for a remark to `list`, at `insertIndex` (or the end, if negative). */
  Wt::WTextArea *makeRemarkRow( Wt::WContainerWidget *list, const int insertIndex,
                                const bool fileLevel, const std::string &text,
                                const size_t remarkIndex );
  /** Adds an empty, focused, remark row for the user to type into (when the "+" is clicked). */
  void addRemarkRow( const bool fileLevel );
  void commitRemarks( const bool fileLevel );
  void removeRemark( const bool fileLevel, const size_t index );

  /** Escape closes the larger preview chart if it is open, and otherwise this tool - so it takes
   a second escape to close this tool.
   */
  void handleEscapePressed();

  void showMap();
  void showMultimedia();

protected:
  InterSpec *m_viewer;

  SpecUtils::SpectrumType m_type;

  /** The selected measurement - we keep sample number and detector name (rather than a Measurement
   pointer) so we always look the record up fresh from the file.
   */
  int m_sampleNumber;
  std::string m_detName;

  /** The file shown at last refresh - to detect when a new file is loaded. */
  std::weak_ptr<SpecMeas> m_shownFile;

  bool m_editing;

  Wt::WContainerWidget *m_root;
  std::shared_ptr<Wt::WButtonGroup> m_typeGroup;
  SwitchCheckbox *m_editSwitch;
  Wt::WText *m_noSpectrumTxt;
  Wt::WContainerWidget *m_cards;

  std::array<Wt::WFormWidget *, static_cast<size_t>(Field::NumFields)> m_fields;

  /** The (model) text each field was last set to; see #showModelValue. */
  std::array<std::string, static_cast<size_t>(Field::NumFields)> m_shownText;

  // Navigation
  Wt::WContainerWidget *m_sampleNav;
  Wt::WPushButton *m_prevSampleBtn;
  Wt::WLineEdit *m_sampleEdit;
  Wt::WIntValidator *m_sampleValidator;
  Wt::WText *m_sampleOfTxt;
  Wt::WPushButton *m_nextSampleBtn;
  Wt::WContainerWidget *m_detectorHolder;
  Wt::WComboBox *m_detectorCombo;
  Wt::WText *m_displayedTxt;

  // Preview
  D3SpectrumDisplayDiv *m_preview;
  Wt::WText *m_previewMsg;
  Wt::Core::observing_ptr<AuxWindow> m_previewWindow;
  Wt::Core::observing_ptr<D3SpectrumDisplayDiv> m_previewWindowChart;
  std::weak_ptr<const SpecUtils::Measurement> m_previewMeas;

  // Remarks and parse warnings: [0] is file-level, [1] measurement-level
  Wt::WContainerWidget *m_remarkLists[2];
  std::vector<std::string> m_shownRemarks[2];
  std::vector<std::string> m_shownWarnings[2];
  bool m_remarksShown[2];

  Wt::WPushButton *m_imagesBtn;
#if( USE_GOOGLE_MAP || USE_LEAFLET_MAP )
  Wt::WPushButton *m_mapBtn;
#endif

  Wt::WContainerWidget *m_ridCard;
  AnaResultDisplay *m_ridDisplay;
};//class SpecFileSummary


#endif  //SpecFileSummary_h
