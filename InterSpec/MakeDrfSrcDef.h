#ifndef MakeDrfSrcDef_h
#define MakeDrfSrcDef_h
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
#include <istream>

#include <boost/date_time/posix_time/posix_time.hpp>

#include <Wt/WString.h>
#include <Wt/WContainerWidget.h>

class MaterialDB;
class PopupDivMenu;
class ShieldingSelect;

namespace Wt
{
  class WText;
  class WLabel;
  class WTable;
  class WLineEdit;
  class WCheckBox;
  class WDateEdit;
  class WComboBox;
  class WFormWidget;
  class WPushButton;
  class WDoubleSpinBox;
  class WSuggestionPopup;
}//namespace Wt

namespace SandiaDecay
{
  struct Nuclide;
}//namespace SandiaDecay

namespace MakeDrfCalc
{
  struct SourceSpec;
}//namespace MakeDrfCalc


/** The user can have a Source.lib file in their data directory that contains
 calibration source information.
 
 Source lines should be in the format:
  "[nuclide]_[serial num]  [activity in bq]  [activity reference date]  [comment]"
  for example:
  "22NA_01551910  5.107E+04  25-Aug-2022  West Rad Lab"
    
  If any field is not valid  (except comment can be blank), the line wont be included in the results.
 
  Each line contains a different source.
 */
struct SrcLibLineInfo
{
  /** Activity of source (in units of PhysicalUnits), on date specified. */
  double m_activity;
  /** Nuclide of this source. */
  const SandiaDecay::Nuclide *m_nuclide;
  /** The date the activity was specified for.
   For sources that grow in, this is also assumed to be their T=0 date.
   */
  boost::posix_time::ptime m_activity_date;
  
  /** The first field specified. */
  std::string m_source_name;
  
  /** Everything past activity field. */
  std::string m_comments;
  
  /** The entire line all the information was extracted from. */
  std::string m_line;
  
  /** Optional activity uncertainty (in units of PhysicalUnits activity - i.e., bq)
   Will be zero or negative if not specified.
   */
  double m_activity_uncert;
  
  /** Optional distance used for the source.
   Will be zero or negative if not specified.
   */
  double m_distance;
  
  SrcLibLineInfo();
  
  /** Source lines should be in the format:
   "[nuclide]_[serial num]  [activity in bq]  [activity reference date]  [comment]"
   for example:
   "22NA_01551910  5.107E+04  25-Aug-2022  West Rad Lab, Distance=50cm, ActivityUncertainty=5.107E+03"
   
   The activity may also have units, with no space before them; for example "10uCi".
   
   The comment field can optionally contain both the distance, and activity uncertainty, for example:
    - "Distance=50cm"
    - "ActivityUncertainty=5.107E+03", where activity uncertainty is in Bq; or "0.5uCi", or "3%"
   
   If any field is not valid  (except comment can be blank), the line wont be included in the results; nor will a line that starts
   with "#", ";", "!", or "//".
   */
  static std::vector<SrcLibLineInfo> sources_in_lib( std::istream &strm );
  
  /** A convenience function for above, that takes a file path, instead of a stream. */
  static std::vector<SrcLibLineInfo> sources_in_lib( const std::string &filename );
  
  /** Checks if first valid-ish line is a valid source, and if so, returns true. */
  static bool is_candidate_src_lib( std::istream &strm );
  
  /** Grabs sources in all Source.lib files in user and application data directories. */
  static std::vector<SrcLibLineInfo> sources_in_all_libs();
  
  /** Returns the source whose name is in the text (e.g., the title of a spectrum), ignoring case, or nullptr if there is none.
   The name must be a whole word, so "137CS_A1" is not in "137CS_A12"; if the text has several, the longest is used.
   */
  static const SrcLibLineInfo *source_named_in( const std::vector<SrcLibLineInfo> &srcs, const std::string &text );
};//struct SrcLibLineInfo


/* Widget to allow entering:
   - Nuclide
   - Activity
   - Date of activity
   - Date of measurement being used for (can likely be auto-filed out)
   - Potentially age when activity was determined
   - Activity uncertainty
   - Distance to source
   - Shielding
 */
class MakeDrfSrcDef : public Wt::WContainerWidget
{
public:
  MakeDrfSrcDef( const SandiaDecay::Nuclide *nuc,
                 const boost::posix_time::ptime &measDate );
  
  virtual ~MakeDrfSrcDef();
  
  /** Signal emitted when widget is upadated by the user. */
  Wt::Signal<> &updated();


  /** Something wrong with what the user entered. */
  struct InputProblem
  {
    /** The input at fault (a child of this widget), or nullptr when no single input is. */
    Wt::WFormWidget *field = nullptr;

    /** What is wrong, for showing the user. */
    Wt::WString message;

    /** If true, the source can not be used; if false, the problem is a warning only. */
    bool blocking = true;
  };//struct InputProblem

  /** Checks the inputs that currently apply (i.e., the visible rows), marks the ones at fault, shows
   the messages at the bottom of this widget, and returns them.

   When no blocking problems are returned, #activityAtSpectrumTime, #ageAtSpectrumTime,
   #fractionalActivityUncertainty and #distance (when shown) will not throw.
   */
  std::vector<InputProblem> validate();

  /** Returns user entered distance.
   
     Throws exception if input field has invalid text.
   */
  double distance() const;
  
  /** Returns the nuclide this MakeDrfSrcDef is for.
   
   Will be nullptr if that is what was passed in.
   */
  const SandiaDecay::Nuclide *nuclide() const;
  
  /** Returns the nuclide activity, at the time the characterization measurment
     was taken.
   
     Throws exception if there are errors in any of the user input fileds.
   */
  double activityAtSpectrumTime() const;
  
  /** Returns the fractional (so 0.0 to 1.0) uncertainty on the activity.
   
   Throws exception if there are errors in the user input field.
   */
  double fractionalActivityUncertainty() const;
  
  /** Returns the nuclide age (in units of PhysicalUnits), at the time the
   characterization measurment was taken.  Returns the age you should assume the
   source is at the time of the characterization, not necassarily the actual
   age.
   
   Throws exception if there are errors in any of the user input fileds.
   */
  double ageAtSpectrumTime() const;
  
  /** Returns nullptr if the user has not selected a shielding, currently
   a fixed geometry, other wise returns the ShieldingSelect.
   */
  ShieldingSelect *shielding();
  
  /** Set the distance, maybe from a hint in the spectrum file.
   Does not cause the updated() signal to be emitted.
   */
  void setDistance( const double dist );

  /** The user-entered 1-sigma distance uncertainty (PhysicalUnits); 0 when blank or invalid. */
  double distanceUncertainty() const;

  /** Sets (or, for <= 0, clears) the distance uncertainty; does not emit updated(). */
  void setDistanceUncertainty( const double uncert );

  /** Human-readable assay provenance ("Assay 2020-01-01: 12.3 uCi; age at assay 5 y; ..."),
   empty when no assay information is being used. */
  std::string assayInfoString() const;
  
  /** Set the activity, maybe from a hint in the spectrum file.
   Does not cause the updated() signal to be emitted.
   */
  void setActivity( const double act );
  
  /** Sets the activity and assay date, enabling aging if it isnt already.
   Does not cause the updated() signal to be emitted.
   */
  void setAssayInfo( const double activity, const boost::posix_time::ptime &assay_date );
  
  /** Sets the age at assay date, enabling aging if it isnt already.
   Does not cause the updated() signal to be emitted.
   //Function was implemented but not tested, so leaving commented out until its needed
   */
  //void setAgeAtAssay( const double age );
  
  
  /** Sets the age at the time of measurement.
     If there is already a measurement and assay date, and 'age' is larger than
     their difference, the age at assay field is modified.  If this is not the
     case, the assay date is set equal to measurement date, and age at assay
     field is set to the value passed in.
     If a negative value is passed in, the setNuclide(...) is called, effectively
     reseting things.
   
     Does not cause the updated() signal to be emitted.
   */
  void setAgeAtMeas( const double age );
  
  
  /** Sets the shielding to be generic material with given atomoic number and
     areal density.
     Causes shielding widget to be shown.
   */
  void setShielding( const float atomic_number, const float areal_density );
  
  
  /** Sets the parts of the spectrum's title or remarks, about this source, that could not be read (none, if empty).
     #validate then gives a warning with them, until the user changes an input of this source.
     Does not cause the updated() signal to be emitted.
   */
  void setUnreadText( const std::vector<std::string> &parts );
  
  
  /** Sets geometry type of DRF being made (e.g., hide distance and shielding), or not (default).
   The int passed in is defined by DetectorPeakResponse::EffGeometryType.
   */
  void setIsEffGeometryType( const int drf_eff_geom_type );
  
  
  /** The source as entered: what a characterization file records of it (see
   MakeDrfCalc::assembleCalFile), and #setFromSourceSpec puts back.  The activity is the one
   entered - at the assay date, when aging is used.

   Throws exception if any input widgets are invalid.
   */
  MakeDrfCalc::SourceSpec toSourceSpec() const;

  /** The date of the spectrum the source is decayed to, as "yyyy-mm-dd"; empty when aging is not
   used, or the date is not valid.  It is the spectrum's own date unless that has none, or the
   user changed it. */
  std::string measurementDateIso() const;

  /** Fills the inputs from a source a characterization file recorded: activity and its uncertainty
   (1-sigma, the stated coverage factor divided out), assay date and age, distance and its
   uncertainty, and shielding.  Aging here is by whole days; what the inputs cannot show - the note,
   the reference time of day, the uncertainty as stated with its coverage factor, the exact activity -
   #toSourceSpec gives back as it was, while the inputs it would come from are left as they were set.
   Does not cause the updated() signal to be emitted.
   */
  void setFromSourceSpec( const MakeDrfCalc::SourceSpec &spec );

  /** Returns a GADRAS style source string.
      May include source age, if it will matter.
      Will not include source distance.
   
      Examples are: "133Ba,10uCi"
                    "232U,10uC{26,10}"
                    "232U,10uC{26,10} Age=20y"  //The Age is a InterSpec extension and not followed by GADRAS.
   
      Throughs exception if any input widgets are invalid.
   */
  std::string toGadrasLikeSourceString() const;
  
  /** Returns the sources defined in Sources.lib, for this nuclide. */
  const std::vector<SrcLibLineInfo> &lib_srcs_for_nuc();
  
  /** Adds sources from a Source.lib file to this widget.
   
   \param srcs The sources to add to the menu of `m_lib_src_btn` - only sources matching this sources nuclide will be added.
   \param auto_populate If true, then the information will be set for the first matching nuclide found in `srcs`.
   */
  void addSourceLibrary( std::vector<std::shared_ptr<const SrcLibLineInfo>> srcs,
                        const bool auto_populate );
protected:
  /** Creates the widget, but doesnt fill out any of the information. */
  void create();
  
  void setNuclide( const SandiaDecay::Nuclide *nuc );
  
  void setSrcInfo( const SrcLibLineInfo &info );
  
  void updateAgedText();

  void useAgeInfoUserToggled();

  void useShieldingInfoUserToggled();

  /** Any user edit: re-validates, updates the aged activity text, and emits #updated. */
  void handleUserInput();

  /** A date field was edited: re-writes a loosely typed date into the fields format, then
   #handleUserInput. */
  void handleDateInput( Wt::WDateEdit *edit );

  /** The activity label: "Activity", "Assay Act." when aging, or the fixed-geometry variants. */
  void updateActivityLabel();

  /** Returns user entered activity.  Throws exception if invalid. */
  double enteredActivity() const;

  void updateSourceLibNuclides();

  Wt::WTable *m_table;

  /** The DetectorPeakResponse::EffGeometryType this source is for; see #setIsEffGeometryType. */
  int m_effGeomType;

  /** The problems #validate found, shown at the bottom of the widget; hidden when there are none. */
  Wt::WText *m_problemsTxt;

  /** See #setUnreadText. */
  std::vector<std::string> m_unreadText;

  /** The source as #setFromSourceSpec was given it, if it was; see there. */
  std::shared_ptr<const MakeDrfCalc::SourceSpec> m_loadedSpec;
  
  /** The name of the nuclide this source represents. */
  const SandiaDecay::Nuclide *m_nuclide;
  

  /** Display of the nuclide. */
  Wt::WText *m_nuclideLabel;
  
  
  Wt::WLabel *m_distanceLabel;
  
  /** The distance of source to face of detector.
   
   When geometry is fixed, this will be hidden.
   */
  Wt::WLineEdit *m_distanceEdit;

  /** Optional 1-sigma uncertainty of the distance; hidden with the distance for fixed geometry. */
  Wt::WLabel *m_distanceUncertLabel;
  Wt::WLineEdit *m_distanceUncertEdit;
  
  Wt::WLabel *m_activityLabel;
  
  /** */
  Wt::WLineEdit *m_activityEdit;
  
  Wt::WComboBox *m_activityUnits;
  
  Wt::WDoubleSpinBox *m_activityUncertainty;
  
  /** Whether or not age/decay info should be entered (default: no) */
  Wt::WCheckBox *m_useAgeInfo;
  
  /** The date entered activity was determined. */
  Wt::WDateEdit *m_assayDate;
  
  /** The date the spectrum being used for creating the DRF was taken on. */
  Wt::WDateEdit *m_drfMeasurementDate;
  
  /** The source age and activity at the time of the measurement. */
  Wt::WText *m_sourceInfoAtMeasurement;
  
  /** The source age at assay, if applicable */
  Wt::WLineEdit *m_sourceAgeAtAssay;
  
  /** Whether or not to have shielding for the source (default: no) */
  Wt::WCheckBox *m_useShielding;
  
  /** The widget to allow selecting shielding, is selected to do so. */
  ShieldingSelect *m_shieldingSelect;
  
  /** The sources in Source.lib that are for this nuclide. */
  std::vector<SrcLibLineInfo> m_lib_srcs_for_nuc;
  
  /** All sources from Source.lib files found on the device. */
  std::vector<SrcLibLineInfo> m_lib_srcs_from_file;
  
  /** Sources added by dragging-n-dropping Source.lib onto app - via `addSourceLibrary(...)` */
  std::vector<std::shared_ptr<const SrcLibLineInfo>> m_lib_srcs_added;
  
  /** Button that lets you select sources that might be in Source.lib files */
  Wt::WPushButton *m_lib_src_btn;
  
  /** Menu that pops up when `m_lib_src_btn` is clicked. */
  PopupDivMenu *m_lib_src_menu;
  
  Wt::Signal<> m_updated;
};//MakeDrfSrcDef

#endif //MakeDrfSrcDef_h
