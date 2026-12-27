#ifndef SimpleActivityCalc_h
#define SimpleActivityCalc_h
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

#include <string>
#include <vector>
#include <memory>
#include <optional>

#include <Wt/WContainerWidget.h>

#include "InterSpec/AuxWindow.h"
#include "InterSpec/ShieldingSelect.h"
#include "InterSpec/GammaInteractionCalc.h"

class DrfSelect;
class ShieldingSelect;
class SimpleActivityCalc;
class DetectorPeakResponse;
class DetectorDisplay;
class MaterialDB;
class GadrasShieldScatter;

namespace Wt
{
  class WText;
  class WLabel;
  class WComboBox;
  class WLineEdit;
  class WPushButton;
  class WGridLayout;
  class WSuggestionPopup;
  class WCheckBox;
}//namespace Wt

namespace rapidxml{ template<class Ch> class xml_node; }

namespace SandiaDecay
{
  struct Nuclide;
  struct Transition;
}

class PeakDef;

namespace SpecUtils { class Measurement; }
namespace ShieldingSourceFitCalc { struct ShieldingInfo; }


enum class SimpleActivityGeometryType : int
{
  Point = 0,
  Plane = 1,
  SelfAttenuating = 2,
  TraceSrc = 3
};

struct SimpleActivityCalcState
{
  double peakEnergy = -1.0;
  std::string nuclideName;
  std::string nuclideAgeStr;
  std::string distanceStr;
  SimpleActivityGeometryType geometryType = SimpleActivityGeometryType::Point;
  std::optional<ShieldingSourceFitCalc::ShieldingInfo> shielding;
  bool backgroundSubtract = false;
  std::shared_ptr<const PeakDef> fit_background_peak;
  
  SimpleActivityCalcState();
  
  bool operator==( const SimpleActivityCalcState &rhs ) const;
  bool operator!=( const SimpleActivityCalcState &rhs ) const;
  
  std::string encodeToUrl() const;
  void decodeFromUrl( const std::string &uri );
  
  void serialize( rapidxml::xml_node<char> * const parent_node ) const;
  void deSerialize( const ::rapidxml::xml_node<char> *src_node );
  
#if( PERFORM_DEVELOPER_CHECKS || BUILD_AS_UNIT_TEST_SUITE )
  static void equalEnough( const SimpleActivityCalcState &lhs, const SimpleActivityCalcState &rhs );
#endif
  
  static const int sm_xmlSerializationVersion = 0;
};

struct SimpleActivityCalcInput
{
  std::shared_ptr<const PeakDef> peak;
  std::shared_ptr<const PeakDef> background_peak;
  std::shared_ptr<const DetectorPeakResponse> detector;
  std::shared_ptr<const SpecUtils::Measurement> foreground;
  std::shared_ptr<const SpecUtils::Measurement> background;
  double distance = 0.0;
  SimpleActivityGeometryType geometryType = SimpleActivityGeometryType::Point;
  std::vector<ShieldingSourceFitCalc::ShieldingInfo> shielding;
  double age = 0.0;

  /** The background spectrum scale factor.  Usually this is usually the live-time normalization factor, but the user
   may have custom-set this (e.g., if live-times werent accurate or known for a spectrum), so we will respect this.
   */
  double background_sf = -1.0;
};//struct SimpleActivityCalcInput


struct SimpleActivityCalcResult
{
  /** The fit activity.  Except for infiinite plain, is total activity.  For infinite plain is activity per area. */
  double activity;
  double activityUncertainty;
  /** The mass of the total nuclide, except for infinite plane, which is then mass per area. */
  double nuclideMass;
  bool isSelfAttenuating;
  double sourceDimensions;
  bool successful;
  std::string errorMessage;
  /** Dose of the source at the detector; only computed for simple point sources, for non-fixed-geometry detectors.
   Accounts for all gammas in source, as well as scatter continuum.
   */
  std::optional<double> source_dose;

  /** The fractional 1-sigma detector-efficiency uncertainty included in #activityUncertainty, at the
   peak energy (zero if none), and what kind it is - so the result can say whether one was used. */
  double drfEffFracUncert;
  ShieldingSourceFitCalc::DrfUncertUsed drfUncertUsed;

  /** Warnings from the underlying fit (e.g., an efficiency outside the response's validated range). */
  std::vector<std::string> warnings;
  
  SimpleActivityCalcResult() 
    : activity(0.0), activityUncertainty(0.0), nuclideMass(0.0),
      isSelfAttenuating(false), sourceDimensions(0.0),
      successful(false), errorMessage(""),
      drfEffFracUncert(0.0), drfUncertUsed(ShieldingSourceFitCalc::DrfUncertUsed::None)
  {}
};//struct SimpleActivityCalcResult


class SimpleActivityCalcWindow : public AuxWindow
{
  friend class AuxWindow;

public:
  virtual ~SimpleActivityCalcWindow();

  SimpleActivityCalc *tool();

protected:
  // Constructor is protected; use AuxWindow::make<SimpleActivityCalcWindow>() to create.
  SimpleActivityCalcWindow( InterSpec* viewer );

  SimpleActivityCalc *m_tool;
};


/** The actual widget to display and calculate the activity from a single peak.
 
 TODO: implement creating the "advanced" ShieldingSourceDisplay display
 */
class SimpleActivityCalc : public Wt::WContainerWidget
{
public:
  
  SimpleActivityCalc( InterSpec *specViewer );
  
  virtual ~SimpleActivityCalc();
  
  /** Selects the peak closest to `energy`, of the ones within 1 keV; if any of these are from `nuclide`, then only those are
   considered.
   
   Returns whether the peak selected is from `nuclide`.  If there is no peak near the energy, the selection isnt changed.
   */
  bool setPeakFromEnergy( const double energy, const SandiaDecay::Nuclide * const nuclide = nullptr );
  
  /** Sets the state using the URI query (i.e., everything after the '?' character) description.
   Example input: "V=1&E=185.678635&N=U235&AGE=20.00 y&DIST=1 m&GEOM=Point"
   */
  void handleAppUrl( const std::string &query_str );
  std::string encodeStateToUrl() const;
  
  std::shared_ptr<SimpleActivityCalcState> currentState() const;
  
  /** Sets the state; if there is no peak like the one of the state, the user is told, the peak selected stays, and the age isnt set. */
  void setState( const SimpleActivityCalcState &state );
  
  void addUndoRedoPoint();
  
  static SimpleActivityGeometryType geometryTypeFromString( const std::string& key );
  static std::string geometryTypeToStringKey( SimpleActivityGeometryType type );
  static std::string to_str( SimpleActivityGeometryType type );
  
  static SimpleActivityCalcResult performCalculation( const SimpleActivityCalcInput& input,
                                                     const GadrasShieldScatter * const scatter = nullptr );
  
protected:
  virtual void render( Wt::WFlags<Wt::RenderFlag> flags );
  
  void init();
  
  void handlePeakChanged();
  void handleDistanceChanged();
  void handleDetectorChanged( std::shared_ptr<DetectorPeakResponse> new_drf );
  void handleGeometryChanged();
  void handleShieldingChanged();
  void handleSpectrumChanged();
  void handlePeaksChanged();
  void handleBackgroundSubtractChanged();
  void setFitBackgroundPeak( const std::shared_ptr<const PeakDef> peak );
  void updateResult();
  void handleAgeChanged();
  //void handleOpenAdvancedTool();
  
  /** Fills the list of peaks again, which loses the selection; see `updatePeakListAndSelection()`. */
  void updatePeakList();
  
  /** Updates the list of peaks, and selects the peak that was selected before, or if it is gone, the one most like it. */
  void updatePeakListAndSelection();
  void updateNuclideInfo();
  std::shared_ptr<const PeakDef> getCurrentPeak() const;
  
  /** The age entered, which may be in half-lives of the nuclide.  Throws exception, with a message for the user, if invalid. */
  double enteredAge( const SandiaDecay::Nuclide * const nuclide ) const;
  
  int findBestReplacementPeak( std::shared_ptr<const PeakDef> targetPeak ) const;
  
  void updateBackgroundSubtractVisibility();
  std::shared_ptr<const PeakDef> findOverlappingBackgroundPeak() const;
  
  void handleAddUndoPoint();
  
  SimpleActivityCalcInput createCalcInput() const;
  
  void updateGeometryOptions();
  
  /** If the thickness of the shielding is the radius that was found for a self-attenuating source, and not what the user entered. */
  bool thicknessIsRadius() const;
  
  /** Puts back the thickness the user entered, unless the geometry is the self-attenuating one, or the thickness was edited since. */
  void restoreEnteredThickness();
  
  enum RenderActions
  {
    UpdateResult = 0x01,
    AddUndoRedoStep = 0x02
  };
  
  void scheduleRender( RenderActions action );
  
  Wt::WFlags<RenderActions> m_renderFlags;
  bool m_haveRendered;
  
  InterSpec *m_viewer;
  
  Wt::WComboBox *m_peakSelect;
  Wt::WText *m_nuclideInfo;
  Wt::WLineEdit *m_ageEdit;
  Wt::WLineEdit *m_distanceEdit;
  DetectorDisplay *m_detectorDisplay;
  ShieldingSelect *m_shieldingSelect;
  Wt::WComboBox *m_geometrySelect;
  Wt::WText *m_resultText;
  Wt::WText *m_errorText;
  Wt::WCheckBox *m_backgroundSubtractCheck;
  //Wt::WPushButton *m_advancedBtn;
  

  Wt::WContainerWidget *m_ageRow;
  Wt::WContainerWidget *m_distanceRow;
  Wt::WContainerWidget *m_geometryRow;
  Wt::WContainerWidget *m_backgroundSubtractRow;
  
  std::shared_ptr<const PeakDef> m_currentPeak;
  
  /** The peak that was selected, and the text of `m_ageEdit`, before the peaks started to change during the current event.
   
   When a peak is edited or re-fit, it is removed before the new one is added, so another peak gets selected in between; the peak to
   select after that is the one most like this one.  Null if the peaks have not changed.
   */
  std::shared_ptr<const PeakDef> m_peakBeforeChanges;
  Wt::WString m_ageBeforeChanges;
  
  const SandiaDecay::Nuclide *m_ageNuclide;  // The nuclide the text of m_ageEdit is for; kept while there are no peaks
  std::shared_ptr<const PeakDef> m_fit_background_peak;
  
  std::vector<double> m_peakEnergies;  // Stores energy values corresponding to m_peakSelect items
  std::vector<const SandiaDecay::Nuclide *> m_peakNuclides;  // And their nuclides
  
  std::shared_ptr<const SimpleActivityCalcState> m_previous_state;
  
  /** For a self-attenuating source, the radius that is found is shown as the thickness of the shielding; these are its text, and the text the
   user had entered before.  They are blank for the other geometries.
   */
  Wt::WString m_radiusShown;
  Wt::WString m_enteredThickness;
};

#endif //SimpleActivityCalc_h
