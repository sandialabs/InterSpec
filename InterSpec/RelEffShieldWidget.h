#ifndef RelEffShieldWidget_H
#define RelEffShieldWidget_H

#include "InterSpec_config.h"

#include <optional>

#include <Wt/WLabel.h>
#include <Wt/WCheckBox.h>
#include <Wt/WLineEdit.h>
#include <Wt/WStackedWidget.h>
#include <Wt/WSuggestionPopup.h>
#include <Wt/WContainerWidget.h>

#include "InterSpec/GroupBox.h"


//Forward declarations
namespace Wt
{ 
  class WLabel;
  class WCheckBox;
  class WLineEdit;
  class WStackedWidget;
  class WSuggestionPopup;
}//namespace Wt

struct Material;
class MaterialDB;
class SwitchCheckbox;
class NativeFloatSpinBox;
class ShieldMaterialSuggestion;

namespace rapidxml
{
  template<class Ch> class xml_node;
}//namespace rapidxml

namespace RelActCalc
{
  struct PhysicalModelShieldInput;
}

/** The parts of a `RelActCalc::PhysicalModelShieldInput` that RelEffShieldWidget has no inputs for, but keeps, so they are
 still used after being loaded: the limits of what is fit, and the weight of the areal density bias.
 The defaults are for no limits, and the default weight.
 */
struct RelEffShieldLimits
{
  double lowerAtomicNumber = 1.0, upperAtomicNumber = 98.0;
  double lowerArealDensity = 0.0, upperArealDensity = 0.0; //PhysicalUnits
  std::optional<double> arealDensityBiasWeight;

  /** Sets these for what `input` fits, moving its starting values to be within the limits. */
  void apply( RelActCalc::PhysicalModelShieldInput &input ) const;
};//struct RelEffShieldLimits


/** TODO: This class should probably be replaced by using only `RelActCalc::PhysicalModelShieldInput`, or maybe inherit from it, so this way the strings can be preserved. */
struct RelEffShieldState
{
  bool materialSelected;
  std::string material;
  /** The definition of `material`, if it came with one (see #setStateFromFitInput), which may differ from the material
   database, or not be in it; if null, or its name isnt `material`, the material is looked up by name.
   Not written to XML.
   */
  std::shared_ptr<const Material> materialDefinition;
  std::string thickness;
  bool fitThickness;
  double atomicNumber;
  bool fitAtomicNumber;
  /** This arealDensity is not stored in units of `PhysicalUnits::g_per_cm2` - so you need to multiply by
   `PhysicalUnits::g_per_cm2` before using it anywhere, other than setting the GUI.
   */
  double arealDensity;
  bool fitArealDensity;
  /** Whether the optional weak prior pulling this shield's fit areal density toward 0 is enabled.
   Only meaningful for RelActCalcAuto physical-model fits (ignored by the Manual tool). */
  bool biasArealDensity = false;
  /** Not written to XML. */
  RelEffShieldLimits limits;

  void toXml(rapidxml::xml_node<char>* node) const;
  /** Throws if the material is neither in the material database, nor a formula, as the shield would then not be used. */
  void fromXml(const rapidxml::xml_node<char>* node);
  
  /** Will return nullptr if invalid or empty state, including the material name can not be parsed. */
  std::shared_ptr<RelActCalc::PhysicalModelShieldInput> fitInput() const;
  
  void setStateFromFitInput( const RelActCalc::PhysicalModelShieldInput &input );

  /** If the inputs showing (so not of the other of material or generic shielding) are the same.
   The value of a quantity that is being fit is not compared, as it is a result, and not something the user entered.
   */
  bool operator==( const RelEffShieldState &rhs ) const;
};//struct RelEffShieldState

/** @brief A GUI widget roughly corresponding to a RelActCalc::PhysicalModelShieldInput.
 * 
 * Currently, the widget is not fully complete, and does not allow for all the options 
 * in the PhysicalModelShieldInput, like limiting range of fit AN and AD; see #RelEffShieldLimits.
 */
class RelEffShieldWidget : public GroupBox
{
public:

  enum class ShieldType { SelfAtten, ExternalAtten };

  RelEffShieldWidget( ShieldType type );
  ~RelEffShieldWidget();

  bool isMaterialSelected() const;
  void setMaterialSelected( bool selected );
  static std::shared_ptr<const Material> material( const std::string &mat_name );
  std::shared_ptr<const Material> material() const;
  /** The text showing in the material name input field - may not be a valid material name. */
  Wt::WString materialNameTxt() const;

  void setMaterial(const std::string &material);
  double thickness() const;
  Wt::WString thicknessTxt() const;
  void setThickness(double thickness);
  void setThickness( const Wt::WString &thickness );
  bool fitThickness() const;
  void setFitThickness(bool fit);
  double atomicNumber() const;
  void setAtomicNumber(double atomicNumber);
  bool fitAtomicNumber() const;
  void setFitAtomicNumber(bool fit);
  double arealDensity() const;
  void setArealDensity(double arealDensity);
  bool fitArealDensity() const;
  void setFitArealDensity(bool fit);

  /** Show/hide the optional "Bias AD" checkbox (hidden by default; the RelActCalcAuto GUI enables it). */
  void setArealDensityBiasVisible( bool visible );
  bool biasArealDensity() const;
  void setBiasArealDensity( bool bias );

  bool nonEmpty() const;
  /// Resets material/AN/AD and "Fit" checkboxes, and switches to a material shield, so this is then empty
  void resetState();
  /// Resets material/AN/AD, but not "Fit" checkboxes (incase you dont want to mess with users preferences)
  void resetMaterialEntryState();

  /** For input to Rel Act shield fit.
   * 
   * If the widget is empty, returns nullptr.
   */
  std::shared_ptr<RelActCalc::PhysicalModelShieldInput> fitInput() const;

  std::unique_ptr<RelEffShieldState> state() const;
  void setState(const RelEffShieldState& state);

  Wt::Signal<> &changed();

private:
  ShieldType m_type;
  Wt::Signal<> m_changed;
  SwitchCheckbox *m_frameSwitch;
  Wt::WStackedWidget *m_stackedWidget;
  Wt::WContainerWidget *m_materialFrame;
  Wt::WLineEdit *m_materialEdit;
  /** The material text to go back to, if the user enters something that isnt a material. */
  Wt::WString m_prevMaterial;
  /** See RelEffShieldState::materialDefinition. */
  std::shared_ptr<const Material> m_materialDefinition;
  /** Used until the user un-checks the respective "Fit" (or "Bias AD"), or changes what the shield is of. */
  RelEffShieldLimits m_limits;
  ShieldMaterialSuggestion *m_materialSuggest;
  Wt::WLineEdit *m_thicknessEdit;
  /** The thickness text to go back to, if the user enters something that isnt a thickness. */
  Wt::WString m_prevThickness;
  Wt::WCheckBox *m_fitThickness;
  Wt::WContainerWidget *m_parametersFrame;
  Wt::WLabel *m_atomicNumberLabel;
  NativeFloatSpinBox *m_atomicNumber;
  Wt::WCheckBox *m_fitAtomicNumber;
  Wt::WLabel *m_arealDensityLabel;
  NativeFloatSpinBox *m_arealDensity;
  Wt::WCheckBox *m_fitArealDensity;
  /** Optional "Bias AD" checkbox (top-left, beside the material/generic switch); hidden unless
   `setArealDensityBiasVisible(true)` is called (RelActCalcAuto only). */
  Wt::WCheckBox *m_biasArealDensity;

  void userUpdated();
  /** Goes back to the previous text, with a message, if it isnt a material. */
  void materialUpdated();
  /** Takes a number without units as cm; goes back to the previous text, with a message, if it isnt a thickness. */
  void thicknessUpdated();
  void materialTypeUpdated();
};//class RelEffShieldWidget

#endif // RelEffShieldWidget_H
