#include "InterSpec_config.h"
#include "InterSpec/LlmActivityFitTool.h"

#if( USE_LLM_INTERFACE )

#include <algorithm>
#include <map>
#include <set>
#include <array>
#include <deque>
#include <tuple>
#include <memory>
#include <sstream>
#include <iostream>
#include <optional>
#include <stdexcept>

#include "InterSpec/InterSpec.h"
#include "InterSpec/LlmConfig.h"
#include "InterSpec/LlmInterface.h"
#include "InterSpec/LlmToolGui.h"
#include "InterSpec/LlmToolRegistry.h"
#include "InterSpec/LlmConversationHistory.h"
#include "InterSpec/PeakDef.h"
#include "InterSpec/PeakModel.h"
#include "InterSpec/SpecMeas.h"
#include "InterSpec/MaterialDB.h"
#include "InterSpec/PhysicalUnits.h"
#include "InterSpec/UndoRedoManager.h"
#include "InterSpec/ShieldingSelect.h"
#include "InterSpec/UserPreferences.h"
#include "InterSpec/DecayDataBaseServer.h"
#include "InterSpec/GammaInteractionCalc.h"
#include "InterSpec/DetectorPeakResponse.h"
#include "InterSpec/NuclideAgeSensitivity.h"
#include "InterSpec/CascadeSummingCalc.h"
#include "InterSpec/ShieldSourcePullTrend.h"
#include "InterSpec/ShieldingSourceFitCalc.h"
#include "InterSpec/ShieldingSourceFitPlot.h"
#include "InterSpec/ShieldingSourceDisplay.h"
#include "InterSpec/ShieldingSourceDiagram.h"


#include <Wt/WDialog.h>
#include <Wt/WServer.h>
#include <Wt/WTextArea.h>
#include <Wt/WLineEdit.h>
#include <Wt/WPushButton.h>
#include <Wt/WApplication.h>

#include "SpecUtils/SpecFile.h"
#include "SpecUtils/StringAlgo.h"

#include "SandiaDecay/SandiaDecay.h"

using namespace std;
using json = nlohmann::json;

namespace LlmTools {
namespace ActivityFitTool {

namespace {
  double round_to_decimal_places( const double val, const int n )
  {
    char buf[32];
    snprintf( buf, sizeof(buf), "%.*f", n, val );
    return strtod( buf, nullptr );
  }

  double round_to_sig_figs( const double val, const int n )
  {
    if( val == 0.0 )
      return 0.0;
    char buf[32];
    snprintf( buf, sizeof(buf), "%.*g", n, val );
    return strtod( buf, nullptr );
  }

  // Helper functions for activity/shielding fitting

  /** Parse a boolean value from a JSON object field, see #parse_boolean.

   @param parent The parent JSON object.
   @param name The field name of the boolean to parse.

   An exception will be thrown if cant be converted to boolean.
   */
  bool get_boolean( const json& parent, const string &name )
  {
    if( !parent.contains(name) )
      throw runtime_error( "'" + name + "' parameter must be specified." );

    return parse_boolean( parent[name], name );
  }//bool get_boolean( const json& parent, const string &name )


  /** Some LLMs will give number values as strings, so this function will check types and return the correct answer.

   This is similar to get_number, but works on a JSON value directly rather than a named field.

   @param val The JSON value to parse as a double.

   An exception will be thrown if cant be converted to double.
   */
  double get_double( const json& val )
  {
    if( val.is_number() )
      return val.get<double>();

    if( val.is_string() )
    {
      const string strval = val.get<string>();
      const std::optional<double> result = number_from_text( strval );
      if( !result )
        throw runtime_error( "Value must be a number (received '" + strval + "')." );
      return *result;
    }//if( val.is_string() )

    throw runtime_error( "Value must be a number." );
  }//double get_double( const json& val )


  /** Overload of get_double that returns a default value if the value is null or missing.

   @param val The JSON value to parse as a double.
   @param default_value The value to return if val is null.

   An exception will be thrown if the value exists but cant be converted to a double.
   */
  double get_double( const json& val, const double default_value )
  {
    if( val.is_null() )
      return default_value;

    return get_double( val );
  }//double get_double( const json& val, const double default_value )


  vector<double> get_number_array( const json& parent, const string &name )
  {
    if( !parent.contains(name) )
      throw runtime_error( "'" + name + "' parameter must be specified." );

    const json &val = parent[name];

    vector<double> answer;

    const auto convert_array = [&]( const json &arr ){
      for( const json &v : arr )
      {
        if( v.is_number() )
        {
          answer.push_back( v.get<double>() );
          continue;
        }

        try
        {
          double num = get_double( v );
          answer.push_back( num );
          continue;
        }catch( ... )
        {
        }

        throw runtime_error( "An element in the '" + name + "' array is not a number." );
      }
    };


    if( val.is_array() )
    {
      convert_array(val);
      return answer;
    }//if( val.is_array() )

    if( val.is_number() )
    {
      answer.push_back( val.get<double>() );
      return answer;
    }

    if( !val.is_string() )
      throw runtime_error( "The '" + name + "' element should be an array of numbers." );

    const string strval = val.get<string>();

    try
    {
      // TODO: use LlmInterfaceTests::lenientlyParseJson
      nlohmann::json maybe_array = LlmTools::parse_json( strval );
      if( maybe_array.is_array() )
      {
        convert_array(maybe_array);
        return answer;
      }else if( maybe_array.is_number() )
      {
        answer.push_back( maybe_array.get<double>() );
        return answer;
      }
    }catch( ... )
    {
    }

    try
    {
      const double val = get_double( strval );
      answer.push_back( val );
      return answer;
    }catch( ... )
    {
    }

    throw runtime_error( "The '" + name + "' element should be an array of numbers." );
  }//


  GammaInteractionCalc::GeometryType geometry_from_string( const string &geometry_str )
  {
    for( const GammaInteractionCalc::GeometryType type : { GammaInteractionCalc::GeometryType::Spherical,
            GammaInteractionCalc::GeometryType::CylinderSideOn, GammaInteractionCalc::GeometryType::CylinderEndOn,
            GammaInteractionCalc::GeometryType::Rectangular } )
    {
      if( geometry_str == GammaInteractionCalc::to_str(type) )
        return type;
    }

    throw runtime_error( "Invalid geometry: " + geometry_str );
  }//geometry_from_string(...)


  /** The tools give and take the full length (or width, etc.) of the innermost layer, but the thickness on each side for the
   layers around it, while #ShieldingInfo::m_dimensions has the half-length of the innermost layer.

   @returns What to multiply the entry in #ShieldingInfo::m_dimensions by to get the value the tools use; does not apply to the
            thickness of a sphere, or the radius of a cylinder.
   */
  double length_multiple( const vector<ShieldingSourceFitCalc::ShieldingInfo> &shieldings, const size_t index )
  {
    for( size_t i = 0; i < index; ++i )
    {
      if( !shieldings[i].m_isGenericMaterial )
        return 1.0;
    }
    return 2.0;
  }//double length_multiple(...)


  /** Throws if a field for a dimension that the geometry of a shielding layer does not have is given (a flag that is false is okay). */
  void check_unused_dimensions( const json &layer, const vector<const char *> &unused, const GammaInteractionCalc::GeometryType geometry )
  {
    for( const char * const name : unused )
    {
      const bool is_flag = SpecUtils::starts_with( name, "fit_" );
      if( is_flag ? get_bool( layer, name, false ) : is_given( layer, name ) )
        throw runtime_error( "'" + string(name) + "' does not apply to a shielding layer in "
                             + GammaInteractionCalc::to_str(geometry) + " geometry" );
    }
  }//check_unused_dimensions(...)


  /** Returns the relaxation distance of a trace source, if it is given; throws if it is less than the Activity/Shielding Fit window accepts
   (which would make it 1 cm). */
  std::optional<double> get_relaxation_distance( const json &source, const string &name )
  {
    const std::optional<double> distance = get_length( source, name );
    if( distance && (*distance < 10.0*PhysicalUnits::um) )
      throw runtime_error( "The '" + name + "' must be at least 10 um" );
    return distance;
  }//get_relaxation_distance(...)


  /** What a trace activity of the given type is multiplied by to get the total activity: the volume (in cm3), mass (in gram), or emitting
   surface (in m2, see #GammaInteractionCalc::TraceActivityType) of the layer.  The same as #ShieldingSelect uses when the user changes
   the type in the window.  Throws if the layer has no volume, mass, or surface.
   */
  double trace_activity_multiple( const vector<ShieldingSourceFitCalc::ShieldingInfo> &shieldings, const size_t index,
                                  const GammaInteractionCalc::TraceActivityType type )
  {
    using GammaInteractionCalc::GeometryType;
    using GammaInteractionCalc::TraceActivityType;

    // Half of the lengths, widths, etc., as in #ShieldingInfo::m_dimensions
    const ShieldingSourceFitCalc::ShieldingInfo &layer = shieldings.at( index );
    std::array<double,3> inner{ 0.0, 0.0, 0.0 };
    for( size_t i = 0; i < index; ++i )
    {
      for( size_t dim = 0; !shieldings[i].m_isGenericMaterial && (dim < inner.size()); ++dim )
        inner[dim] += shieldings[i].m_dimensions[dim];
    }
    const std::array<double,3> outer{ inner[0] + layer.m_dimensions[0], inner[1] + layer.m_dimensions[1], inner[2] + layer.m_dimensions[2] };

    const double pi = PhysicalUnits::pi;
    const auto volume = [&layer,pi]( const std::array<double,3> &dims ) -> double {
      switch( layer.m_geometry )
      {
        case GeometryType::Spherical:       return (4.0/3.0) * pi * dims[0] * dims[0] * dims[0];
        case GeometryType::CylinderSideOn:
        case GeometryType::CylinderEndOn:   return pi * dims[0] * dims[0] * 2.0 * dims[1];
        case GeometryType::Rectangular:     return 8.0 * dims[0] * dims[1] * dims[2];
        case GeometryType::NumGeometryType: break;
      }
      return 0.0;
    };//volume lambda

    const auto surface = [&outer,&layer,pi]() -> double {
      switch( layer.m_geometry )
      {
        case GeometryType::Spherical:       return 4.0 * pi * outer[0] * outer[0];
        case GeometryType::CylinderSideOn:  return 2.0 * pi * outer[0] * 2.0 * outer[1];
        case GeometryType::CylinderEndOn:   return pi * outer[0] * outer[0];
        case GeometryType::Rectangular:     return 4.0 * outer[0] * outer[1];
        case GeometryType::NumGeometryType: break;
      }
      return 0.0;
    };//surface lambda

    double answer = 0.0;
    switch( type )
    {
      case TraceActivityType::TotalActivity:
        answer = 1.0;
        break;
      case TraceActivityType::ActivityPerCm3:
        answer = (volume(outer) - volume(inner)) / PhysicalUnits::cm3;
        break;
      case TraceActivityType::ActivityPerGram:
        answer = layer.m_material ? (layer.m_material->density * (volume(outer) - volume(inner)) / PhysicalUnits::gram) : 0.0;
        break;
      case TraceActivityType::ExponentialDistribution:
        answer = surface() / PhysicalUnits::m2;
        break;
      case TraceActivityType::NumTraceActivityType:
        break;
    }//switch( type )

    if( !(answer > 0.0) )
      throw runtime_error( "The shielding layer of the trace source is empty, so its total activity can not be kept when changing the"
                           " 'activity_type'; give the 'activity' too." );

    return answer;
  }//double trace_activity_multiple(...)


  /** Makes a nuclide self-attenuating in a shielding layer that has its element.

   It starts with the mass fraction (of its element) that it has in the material, as when it is checked in the Activity/Shielding Fit
   window; a warning is added if the material does not say.

   The fit keeps the sum of the mass fractions of an element that it varies, and needs at least two for that.  So the fraction is only
   fit if there is another nuclide of the element that is self-attenuating, and that one is either fit already, or is the only other one
   and has the fraction it started with (i.e., it was not set by the user); it is then also set to be fit.
   */
  void add_self_atten_nuclide( ShieldingSourceFitCalc::ShieldingInfo &layer, const SandiaDecay::Element * const el,
                               const SandiaDecay::Nuclide * const nuclide, vector<string> &warnings )
  {
    typedef std::tuple<const SandiaDecay::Nuclide *,double,bool> NucFracFit;

    if( !layer.m_material )
      throw runtime_error( "A generic shielding layer can not have a self-attenuating source" );

    // The fraction in the material; negative if it does not say (nuclidesMassFractionInElementOfMaterial(...) then gives zero, or, if
    //  the element has no natural isotopes, one over the number of its isotopes)
    const auto material_fraction = [&layer,el]( const SandiaDecay::Nuclide * const nuc ) -> double {
      const vector<Material::NuclideFractionPair> &mat_nucs = layer.m_material->nuclides;
      const bool is_known = std::any_of( begin(mat_nucs), end(mat_nucs), [nuc]( const Material::NuclideFractionPair &p ){ return p.first == nuc; } )
          || std::any_of( begin(el->isotopes), end(el->isotopes), [nuc]( const SandiaDecay::NuclideAbundancePair &p ){
                return (p.nuclide == nuc) && (p.abundance > 0.0); } );
      return is_known ? ShieldingSelect::nuclidesMassFractionInElementOfMaterial( nuc, layer.m_material ) : -1.0;
    };//material_fraction lambda

    vector<NucFracFit> &fractions = layer.m_nuclideFractions_[el];

    // An entry without a nuclide is the rest of the element, and only there if it is fit
    size_t num_others = 0, num_fit = 0;
    double fixed_sum = 0.0, fit_sum = 0.0;
    bool others_as_started = true;
    for( const NucFracFit &other : fractions )
    {
      const auto &[other_nuc, other_frac, other_fit] = other;
      num_fit += other_fit;
      if( !other_nuc )
        continue;
      ++num_others;
      (other_fit ? fit_sum : fixed_sum) += other_frac;
      const double mat_frac = material_fraction( other_nuc );
      const double start_frac = (mat_frac >= 0.0) ? mat_frac : 1.0;
      others_as_started = (others_as_started && (fabs(other_frac - start_frac) <= 0.01*start_frac));
    }//for( loop over the nuclides already self-attenuating )

    bool fit = (num_fit > 0);
    if( !fit && (num_others == 1) && others_as_started )
    {
      fit = true;
      std::swap( fixed_sum, fit_sum );
      std::get<2>( fractions.front() ) = true;
      warnings.push_back( "The mass fractions of " + std::get<0>( fractions.front() )->symbol + " and " + nuclide->symbol
                          + " will now both be fit; their sum stays the same." );
    }

    double fraction = material_fraction( nuclide );
    const bool is_known = (fraction >= 0.0);
    if( !is_known )
      fraction = 1.0 / (num_others + 1);
    fraction = std::min( fraction, std::max( 1.0 - fixed_sum, 0.0 ) );

    // The fractions that are fit are only where the fit starts, so make room for the new one in them
    const double fit_scale = (fit_sum > 0.0) ? std::min( std::max( 1.0 - fixed_sum - fraction, 0.0 ) / fit_sum, 1.0 ) : 1.0;
    for( auto &[other_nuc, other_frac, other_fit] : fractions )
    {
      if( !other_nuc )
        other_frac = std::max( 1.0 - fixed_sum - fraction - fit_scale*fit_sum, 0.0 );
      else if( other_fit )
        other_frac *= fit_scale;
    }

    fractions.emplace_back( nuclide, fraction, fit );

    if( !is_known )
      warnings.push_back( "'" + layer.m_material->name + "' does not say what fraction of its " + el->name + " is " + nuclide->symbol
                          + ", so " + SpecUtils::printCompact( fraction, 3 ) + " was assumed" + (fit ? ", as the starting value of the fit" : "")
                          + ". If there is only a little of it in the material, make it a Trace source instead." );
  }//add_self_atten_nuclide(...)


  /** Parse an activity string with units (e.g., "10 uCi", "1 MBq", "100 Bq")
   * Returns value in PhysicalUnits (becquerels).
   */
  double parse_activity_string( const string &activity_str )
  {
    string trimmed = activity_str;
    SpecUtils::trim( trimmed );

    try
    {
      return PhysicalUnits::stringToActivity( PhysicalUnits::removeThousandsCommas( trimmed ) );
    }catch( std::exception &e )
    {
      throw runtime_error( "Could not parse activity '" + activity_str + "': " + e.what() );
    }
  }//parse_activity_string(...)


  /** Parse an age given as a string with units (e.g., "20 years", "6 months", "2 half-lives"), or as a number of seconds.
   * Returns value in PhysicalUnits (seconds).
   */
  double parse_age( const json &age, const double half_life )
  {
    if( !age.is_string() && !age.is_number() )
      throw runtime_error( "The age must be a string with units (e.g., '20 years'), or a number of seconds." );

    const string age_str = SpecUtils::trim_copy( age.is_string() ? age.get<string>() : age.dump() );

    double val = 0.0;
    try
    {
      const std::optional<double> seconds = plain_number( age_str );
      val = seconds ? (*seconds * PhysicalUnits::second)
                    : PhysicalUnits::stringToTimeDurationPossibleHalfLife( PhysicalUnits::removeThousandsCommas( age_str ), half_life );
    }catch( std::exception &e )
    {
      throw runtime_error( "Could not parse age/time '" + age_str + "': " + e.what() );
    }

    if( !(val >= 0.0) )
      throw runtime_error( "The age can not be negative (received '" + age_str + "')." );

    return val;
  }//parse_age(...)


  /** The value the tools use for a type in their 'activity_type' field. */
  const char *activity_type_name( const GammaInteractionCalc::TraceActivityType type )
  {
    switch( type )
    {
      case GammaInteractionCalc::TraceActivityType::TotalActivity:           return "total_activity";
      case GammaInteractionCalc::TraceActivityType::ActivityPerCm3:          return "per_cm3";
      case GammaInteractionCalc::TraceActivityType::ActivityPerGram:         return "per_gram";
      case GammaInteractionCalc::TraceActivityType::ExponentialDistribution: return "exponential";
      case GammaInteractionCalc::TraceActivityType::NumTraceActivityType:    break;
    }//switch( type )

    return "";
  }//activity_type_name(...)


  /** The type an 'activity_type' field gives: named as in #activity_type_name, or as in the results of a fit. */
  GammaInteractionCalc::TraceActivityType activity_type_from_name( const string &name )
  {
    using GammaInteractionCalc::TraceActivityType;

    for( const TraceActivityType type : { TraceActivityType::TotalActivity, TraceActivityType::ActivityPerCm3,
                                          TraceActivityType::ActivityPerGram, TraceActivityType::ExponentialDistribution } )
    {
      if( (name == activity_type_name(type)) || (name == GammaInteractionCalc::to_str(type)) )
        return type;
    }

    if( name == "ActivityPerVolume" )
      return TraceActivityType::ActivityPerCm3;
    if( name == "ActivityPerMass" )
      return TraceActivityType::ActivityPerGram;

    throw runtime_error( "Invalid activity_type '" + name + "'; must be per_cm3, total_activity, per_gram, or exponential" );
  }//activity_type_from_name(...)


  /** Parse a trace source activity string that may include per-volume, per-mass, or per-area units.
   *
   * Examples:
   *   "10 uCi" -> 10 uCi, of whatever `type` is: the total, or per cm3, gram, or m2
   *   "1 Bq/cm3" -> ActivityPerCm3, 1 Bq
   *   "5 kBq per cm3" -> ActivityPerCm3, 5000 Bq
   *   "30 Bq/L" -> ActivityPerCm3, 0.03 Bq
   *   "100 Bq/g" -> ActivityPerGram, 100 Bq
   *   "50 Bq/kg" -> ActivityPerGram, 0.05 Bq
   *   "50 Bq-per-gram", or "50 BqPerGram" -> ActivityPerGram, 50 Bq
   *   "20 Bq/m2" -> 20 Bq, if `type` is ExponentialDistribution; otherwise throws
   *
   * @param type How the activity is distributed, if its units do not say
   * @param type_is_explicit If `type` was asked for, in which case the units must agree with it
   *
   * Returns a pair of (activity_type, activity_value_in_bq); throws if the units are not recognized.
   */
  std::pair<GammaInteractionCalc::TraceActivityType, double> parse_trace_activity_string( const string &activity_str,
                                                          const GammaInteractionCalc::TraceActivityType type,
                                                          const bool type_is_explicit )
  {
    using GammaInteractionCalc::TraceActivityType;

    string lower = activity_str;
    SpecUtils::to_lower_ascii( lower );

    // Find where the per-unit portion, if any, starts; no unit of activity has "per" in it, and stringToActivity ignores
    //  letters after the unit, so what follows any "per" must be understood
    const size_t slash_pos = lower.find( '/' );
    const size_t per_pos = std::min( slash_pos, lower.find( "per" ) );

    double activity = 0.0;
    try
    {
      activity = PhysicalUnits::stringToActivity( PhysicalUnits::removeThousandsCommas( activity_str.substr( 0, per_pos ) ) );
    }catch( std::exception &e )
    {
      throw runtime_error( "Could not parse trace activity '" + activity_str + "': " + e.what() );
    }

    if( per_pos == string::npos )
      return { type, activity };

    string per_unit = lower.substr( per_pos + ((per_pos == slash_pos) ? 1 : 3) );
    per_unit.erase( 0, per_unit.find_first_not_of( "-" ) );
    SpecUtils::trim( per_unit );
    SpecUtils::ireplace_all( per_unit, "^", "" );
    SpecUtils::ireplace_all( per_unit, "\xC2\xB2", "2" ); //superscript two, and three
    SpecUtils::ireplace_all( per_unit, "\xC2\xB3", "3" );
    SpecUtils::ireplace_all( per_unit, "grams", "gram" ); //and so kilograms, cubic centimeters, etc.
    SpecUtils::ireplace_all( per_unit, "liters", "liter" );
    SpecUtils::ireplace_all( per_unit, "meters", "meter" );

    struct PerUnit
    {
      const char *name;
      TraceActivityType type;
      double amount;  //of cm3, gram, or m2
    };

    static const PerUnit s_per_units[] = {
      { "cm3", TraceActivityType::ActivityPerCm3, 1.0 },
      { "cc", TraceActivityType::ActivityPerCm3, 1.0 },
      { "ml", TraceActivityType::ActivityPerCm3, 1.0 },
      { "cubic centimeter", TraceActivityType::ActivityPerCm3, 1.0 },
      { "l", TraceActivityType::ActivityPerCm3, 1.0E3 },
      { "liter", TraceActivityType::ActivityPerCm3, 1.0E3 },
      { "m3", TraceActivityType::ActivityPerCm3, 1.0E6 },
      { "cubic meter", TraceActivityType::ActivityPerCm3, 1.0E6 },
      { "g", TraceActivityType::ActivityPerGram, 1.0 },
      { "gram", TraceActivityType::ActivityPerGram, 1.0 },
      { "kg", TraceActivityType::ActivityPerGram, 1.0E3 },
      { "kilogram", TraceActivityType::ActivityPerGram, 1.0E3 },
      { "m2", TraceActivityType::ExponentialDistribution, 1.0 },
      { "square meter", TraceActivityType::ExponentialDistribution, 1.0 },
      { "cm2", TraceActivityType::ExponentialDistribution, 1.0E-4 }
    };

    for( const PerUnit &unit : s_per_units )
    {
      // Words after the unit are okay (e.g., "g of soil", or "kg dry weight")
      if( (per_unit != unit.name) && !SpecUtils::starts_with( per_unit, (string(unit.name) + " ").c_str() ) )
        continue;

      const bool per_area = (unit.type == TraceActivityType::ExponentialDistribution);
      if( (per_area || type_is_explicit) && (type != unit.type) )
        throw runtime_error( "The units of trace activity '" + activity_str + "' are for an activity_type of '"
                             + activity_type_name(unit.type) + "', but it is '" + activity_type_name(type) + "'." );

      return { unit.type, activity / unit.amount };
    }//for( const PerUnit &unit : s_per_units )

    throw runtime_error( "The units of trace activity '" + activity_str + "' are not recognized; it can be per cm3, mL, L, m3, g,"
                         " kg, or - for an exponential distribution - cm2 or m2." );
  }//parse_trace_activity_string(...)



  /** Find a peak by energy with tolerance of max(FWHM, 1 keV).
   * Returns pointer to peak, or nullptr if not found.
   * Throws exception if multiple peaks match (ambiguous).
   */
  std::shared_ptr<const PeakDef> find_peak_by_energy(
    const double energy,
    const std::shared_ptr<const std::deque<std::shared_ptr<const PeakDef>>> &peaks,
    const string &context_msg = ""
  )
  {
    if( !peaks || peaks->empty() )
      return nullptr;

    std::shared_ptr<const PeakDef> found_peak;

    std::shared_ptr<const PeakDef> second_best_peak;
    double best_distance = std::numeric_limits<double>::max();
    double second_best_distance = std::numeric_limits<double>::max();

    for( const auto &peak : *peaks )
    {
      if( !peak )
        continue;

      const double peak_energy = peak->mean();
      const double tolerance = std::max( peak->fwhm(), 1.0 );
      const double distance = fabs( energy - peak_energy );

      if( distance <= tolerance )
      {
        if( distance < best_distance )
        {
          // New best match - demote previous best to second best
          second_best_peak = found_peak;
          second_best_distance = best_distance;
          found_peak = peak;
          best_distance = distance;
        }
        else if( distance < second_best_distance )
        {
          // New second best match
          second_best_peak = peak;
          second_best_distance = distance;
        }
      }
    }

    // Check if we have an ambiguous match
    if( found_peak && second_best_peak )
    {
      const double fwhm_threshold = 0.15 * found_peak->fwhm();
      const double distance_difference = second_best_distance - best_distance;

      if( distance_difference < fwhm_threshold )
      {
        // Multiple peaks are ambiguously close
        string msg = "Multiple peaks found near " + std::to_string(energy) + " keV";
        if( !context_msg.empty() )
          msg += " (" + context_msg + ")";
        msg += ". Found peaks at " + std::to_string(found_peak->mean())
              + " keV and " + std::to_string(second_best_peak->mean()) + " keV.";
        throw runtime_error( msg );
      }
    }

    return found_peak;
  }//find_peak_by_energy(...)


  /** Check if age fitting is allowed for a nuclide (equivalent to !PeakDef::ageFitNotAllowed()): its
   * photon spectrum must change meaningfully over plausible ages (see AgeSensitivity::age_changes_spectrum).
   * Whether the peaks used can determine the age is a separate, data-dependent, question.
   */
  bool is_age_fit_allowed( const SandiaDecay::Nuclide *nuc )
  {
    if( !nuc )
      return false;

    // Use the PeakDef function if available
    return !PeakDef::ageFitNotAllowed( nuc );
  }//is_age_fit_allowed(...)


  /** Fills in the reply for a fit that was not performed, or did not finish, and so has no results to give. */
  void set_fit_failed( json &result, const vector<string> &messages )
  {
    string error;
    for( const string &msg : messages )
      error += (error.empty() ? "" : " ") + SpecUtils::trim_copy( msg );

    result["status"] = "failed";
    result["success"] = false;
    result["error"] = error.empty() ? string("The fit was not completed.") : error;
  }//set_fit_failed(...)

}//namespace


nlohmann::json executeCloseActivityShieldingDisplay(
  const nlohmann::json& params,
  InterSpec* interspec
)
{
  if( !interspec )
    throw runtime_error( "InterSpec instance required for close_activity_shielding_display" );

  json result;
  result["success"] = false;

  // Get the ShieldingSourceDisplay from InterSpec, without creating it
  ShieldingSourceDisplay *display = interspec->shieldingSourceFit( false );

  if( !display )
  {
    result["message"] = "Activity/Shielding fit GUI is not currently open";
    result["success"] = true; // Not an error - just wasn't open
    return result;
  }

  // Put in a slight delay so user cad
  const int num_ms_delay = 2000;

  if( num_ms_delay > 0 )
  {
    const string sessionid = Wt::WApplication::instance()->sessionId();
    Wt::WServer::instance()->schedule( std::chrono::milliseconds(2000), sessionid, [](){
      Wt::WApplication *app = Wt::WApplication::instance();
      InterSpec *viewer = InterSpec::instance();
      assert( app && viewer );

      if( !app || !viewer )
        return;
      viewer->closeShieldingSourceFit();
      app->triggerUpdate();
    } );
  }else
  {
    interspec->closeShieldingSourceFit();
  }

  // Close the display (this will delete it)
  interspec->closeShieldingSourceFit();

  result["success"] = true;
  result["message"] = "Activity/Shielding fit GUI closed successfully";

  return result;
}//executeCloseActivityShieldingDisplay(...)


nlohmann::json executeAskUserQuestion(
  const nlohmann::json& params,
  InterSpec* interspec
)
{
  if( !interspec )
    throw runtime_error( "InterSpec instance required for ask_user_question" );

  // Get parameters
  const string question = params.value( "question", string() );
  if( question.empty() )
    throw runtime_error( "question parameter is required" );

  const string default_response = params.value( "default_response", string() );

  json result;

#if( NO_INTERACTIVE_GUI_USER )
  // Not registered for the MCP servers (no one could answer, and the modal dialog would block the
  //  session forever); see ToolRegistry::registerDefaultTools().
  throw runtime_error( "ask_user_question is not available: there is no interactive user." );
#else

  // Create a modal dialog
  // Wt4 has no owner-taking WDialog ctor; hold it locally so it is destroyed when this function
  //  returns (exec() blocks until the user is done, so the scope outlives the dialog's use).
  auto dialogOwned = std::make_unique<Wt::WDialog>( "Question from Analysis Agent" );
  Wt::WDialog * const dialog = dialogOwned.get();
  dialog->setModal( true );
  dialog->rejectWhenEscapePressed( false );

  // Add question text
  dialog->contents()->addNew<Wt::WText>( question );
  dialog->contents()->addNew<Wt::WBreak>();
  dialog->contents()->addNew<Wt::WBreak>();

  // Add text area for response
  Wt::WTextArea *response_area = dialog->contents()->addNew<Wt::WTextArea>();
  response_area->setColumns( 60 );
  response_area->setRows( 5 );
  if( !default_response.empty() )
    response_area->setText( default_response );

  dialog->contents()->addNew<Wt::WBreak>();

  // Add submit button
  Wt::WPushButton *submit_btn = dialog->contents()->addNew<Wt::WPushButton>( "Submit" );
  submit_btn->setDefault( true );

  // Result will be stored here
  string user_response;
  bool dialog_finished = false;

  // Connect submit button (note: clicked() provides a WMouseEvent parameter)
  submit_btn->clicked().connect( [dialog, response_area, &user_response, &dialog_finished](const Wt::WMouseEvent &) {
    user_response = response_area->text().toUTF8();
    dialog_finished = true;
    dialog->accept();
  });

  // Execute the dialog (blocking)
  dialog->exec();

  // Return the user's response
  result["response"] = user_response;
  result["success"] = true;

  return result;
#endif //NO_INTERACTIVE_GUI_USER / else
}//executeAskUserQuestion(...)


nlohmann::json executeMarkPeaksForActivityFit(
  const nlohmann::json& params,
  InterSpec* interspec
)
{
  if( !interspec )
    throw runtime_error( "InterSpec instance required for mark_peaks_for_activity_fit" );

  // Get parameters
  if( !params.contains("peak_energies") )
    throw runtime_error( "peak_energies array parameter is required" );

  const vector<double> peak_energies = get_number_array( params, "peak_energies" );
  if( peak_energies.empty() )
    throw runtime_error( "peak_energies must not be empty" );

  const bool use_for_fit = get_bool( params, "use_for_fit", true );
  const string spec_type_str = params.value( "specType", string() );
  if( !spec_type_str.empty() && !SpecUtils::iequals_ascii( spec_type_str, "Foreground" ) )
    throw runtime_error( "Only 'Foreground' peaks can be marked for the activity fit (received specType '" + spec_type_str
                         + "'); all background peaks are used if the fit does background peak subtraction." );

  // Get the PeakModel - this is the correct way to modify peaks
  const std::shared_ptr<PeakModel> peakModel = interspec->peakModel();
  if( !peakModel )
    throw runtime_error( "PeakModel not available" );

  std::shared_ptr<const std::deque<std::shared_ptr<const PeakDef>>> peaks = peakModel->peaks();
  if( !peaks || peaks->empty() )
    throw runtime_error( "The foreground has no peaks" );

  json result;
  result["marked_peaks"] = json::array();
  result["already_set_peaks"] = json::array();
  result["errors"] = json::array();

  int num_marked = 0;

  // Process each energy
  for( const double &energy : peak_energies )
  {
    try
    {
      // Marking a peak replaces it in the model, so get the current peaks
      const std::shared_ptr<const PeakDef> peak = find_peak_by_energy( energy, peakModel->peaks() );
      if( !peak )
        throw runtime_error( "No peak found near " + std::to_string(energy) + " keV" );

      json peak_json;
      peak_json["energy"] = round_to_decimal_places( peak->mean(), 3 );
      peak_json["use_for_fit"] = use_for_fit;
      if( peak->parentNuclide() )
        peak_json["nuclide"] = peak->parentNuclide()->symbol;

      // The mark itself, which a peak without a nuclide, or an escape peak, can have too
      const bool already_set = (peak->useForShieldingSourceFitUserPreference() == use_for_fit);
      if( !already_set )
      {
        // Use PeakModel::setData to properly modify the peak flag
        const Wt::WModelIndex peak_index = peakModel->indexOfPeak( peak );
        assert( peak_index.isValid() );
        const Wt::WModelIndex model_index = peakModel->index( peak_index.row(), PeakModel::kUseForShieldingSourceFit );
        peakModel->setData( model_index, Wt::cpp17::any(use_for_fit) );
      }

      // The mark is kept, for if the peak gets a nuclide later, but until then it does nothing
      PeakDef marked( *peak );
      marked.useForShieldingSourceFit( use_for_fit );
      if( use_for_fit && !marked.useForShieldingSourceFit() && !marked.useForShieldingSourceFitAsSumPeak() )
        throw runtime_error( "The peak at " + SpecUtils::printCompact( peak->mean(), 5 ) + " keV was marked, but the activity fit will not"
                             " use it: it only uses peaks that have a nuclide, and that are not escape peaks." );

      result[already_set ? "already_set_peaks" : "marked_peaks"].push_back( peak_json );
      num_marked += !already_set;
    }catch( std::exception &e )
    {
      json error;
      error["energy"] = round_to_decimal_places( energy, 3 );
      error["error"] = e.what();
      result["errors"].push_back( error );
    }
  }//for( loop over peak energies )

  result["num_marked"] = num_marked;
  result["success"] = result["errors"].empty();

  return result;
}//executeMarkPeaksForActivityFit(...)


/** Helper function to convert ShieldingSourceDisplayState to JSON.
 * This function converts the configuration and peaks from a ShieldingSourceDisplayState
 * into a JSON format consistent with the modify_shielding_source_config tool.
 *
 * @param state The ShieldingSourceDisplayState to convert
 * @param peaks The peaks to use for counting progeny peaks; if nullptr, progeny peak counts will not be included
 * @return JSON object with configuration and peaks
 */
nlohmann::json format_shielding_source_state_to_json(
  const ShieldingSourceDisplay::ShieldingSourceDisplayState &state,
  const std::deque<std::shared_ptr<const PeakDef>> *peaks
)
{
  json result;

  if( !state.config )
    return result;

  const GammaInteractionCalc::ShieldSourceConfig &config = *state.config;

  // Format distance
  const double distance_cm = config.distance / PhysicalUnits::cm;
  result["distance_cm"] = distance_cm;

  // Format geometry
  switch( config.geometry )
  {
    case GammaInteractionCalc::GeometryType::Spherical:
      result["geometry"] = "Spherical";
      break;
    case GammaInteractionCalc::GeometryType::CylinderSideOn:
      result["geometry"] = "CylinderSideOn";
      break;
    case GammaInteractionCalc::GeometryType::CylinderEndOn:
      result["geometry"] = "CylinderEndOn";
      break;
    case GammaInteractionCalc::GeometryType::Rectangular:
      result["geometry"] = "Rectangular";
      break;
    case GammaInteractionCalc::GeometryType::NumGeometryType:
      result["geometry"] = "Unknown";
      break;
  }

  // Format shielding layers
  result["shielding"] = json::array();
  for( size_t i = 0; i < config.shieldings.size(); ++i )
  {
    const ShieldingSourceFitCalc::ShieldingInfo &shield = config.shieldings[i];
    const double cm_per_len = length_multiple( config.shieldings, i ) / PhysicalUnits::cm;
    json shield_json;

    shield_json["index"] = i;

    if( shield.m_material )
    {
      shield_json["material"] = shield.m_material->name;
      shield_json["density_g_per_cm3"] = shield.m_material->density * PhysicalUnits::cm3 / PhysicalUnits::g;
      shield_json["is_generic"] = false;
    }
    else if( shield.m_isGenericMaterial )
    {
      shield_json["material"] = "Generic (AN=" + std::to_string(shield.m_dimensions[0]) + ")";
      shield_json["is_generic"] = true;
    }

    // Format dimensions based on geometry
    switch( shield.m_geometry )
    {
      case GammaInteractionCalc::GeometryType::Spherical:
        shield_json["radial_thickness_cm"] = shield.m_dimensions[0] / PhysicalUnits::cm;
        shield_json["fit_thickness"] = shield.m_fitDimensions[0];
        break;

      case GammaInteractionCalc::GeometryType::CylinderSideOn:
      case GammaInteractionCalc::GeometryType::CylinderEndOn:
        shield_json["radius_cm"] = shield.m_dimensions[0] / PhysicalUnits::cm;;
        shield_json["length_cm"] = shield.m_dimensions[1] * cm_per_len;
        shield_json["fit_radius"] = shield.m_fitDimensions[0];
        shield_json["fit_length"] = shield.m_fitDimensions[1];
        break;

      case GammaInteractionCalc::GeometryType::Rectangular:
        shield_json["width_cm"] = shield.m_dimensions[0] * cm_per_len;
        shield_json["height_cm"] = shield.m_dimensions[1] * cm_per_len;
        shield_json["depth_cm"] = shield.m_dimensions[2] * cm_per_len;
        shield_json["fit_width"] = shield.m_fitDimensions[0];
        shield_json["fit_height"] = shield.m_fitDimensions[1];
        shield_json["fit_depth"] = shield.m_fitDimensions[2];
        break;

      case GammaInteractionCalc::GeometryType::NumGeometryType:
        break;
    }

    // Add trace sources if any
    if( !shield.m_traceSources.empty() )
    {
      shield_json["trace_sources"] = json::array();
      for( const ShieldingSourceFitCalc::TraceSourceInfo &trace : shield.m_traceSources )
      {
        json trace_json;

        if( trace.m_nuclide )
          trace_json["nuclide"] = trace.m_nuclide->symbol;

        trace_json["activity"] = round_to_sig_figs( trace.m_activity, 6 );
        trace_json["fit_activity"] = trace.m_fitActivity;

        // Format trace activity type
        switch( trace.m_type )
        {
          case GammaInteractionCalc::TraceActivityType::TotalActivity:
            trace_json["activity_type"] = "TotalActivity";
            trace_json["units"] = "Bq";
            break;
          case GammaInteractionCalc::TraceActivityType::ActivityPerCm3:
            trace_json["activity_type"] = "ActivityPerCm3";
            trace_json["units"] = "Bq/cm3";
            break;
          case GammaInteractionCalc::TraceActivityType::ExponentialDistribution:
            trace_json["activity_type"] = "ExponentialDistribution";
            trace_json["units"] = "Bq/m2";
            trace_json["relaxation_distance_cm"] = round_to_sig_figs( trace.m_relaxationDistance / PhysicalUnits::cm, 6 );
            break;
          case GammaInteractionCalc::TraceActivityType::ActivityPerGram:
            trace_json["activity_type"] = "ActivityPerGram";
            trace_json["units"] = "Bq/g";
            break;
          case GammaInteractionCalc::TraceActivityType::NumTraceActivityType:
            break;
        }

        shield_json["trace_sources"].push_back( trace_json );
      }
    }

    // Add self-attenuating (intrinsic) source nuclide fractions if any
    if( !shield.m_nuclideFractions_.empty() )
    {
      shield_json["self_atten_sources"] = json::array();
      for( const auto &elem_fractions : shield.m_nuclideFractions_ )
      {
        const SandiaDecay::Element *element = elem_fractions.first;
        const auto &nuclide_vec = elem_fractions.second;

        for( const auto &nuc_tuple : nuclide_vec )
        {
          const SandiaDecay::Nuclide *nuclide = std::get<0>( nuc_tuple );
          const double mass_fraction = std::get<1>( nuc_tuple );
          const bool fit_fraction = std::get<2>( nuc_tuple );

          json self_atten_json;
          self_atten_json["element"] = element->symbol;

          if( nuclide )
            self_atten_json["nuclide"] = nuclide->symbol;
          else
            self_atten_json["nuclide"] = "Other"; // Represents stable/other isotopes

          self_atten_json["mass_fraction"] = mass_fraction;
          self_atten_json["fit_mass_fraction"] = fit_fraction;

          shield_json["self_atten_sources"].push_back( self_atten_json );
        }
      }
    }

    result["shielding"].push_back( shield_json );
  }

  // Format sources
  result["sources"] = json::array();
  for( const ShieldingSourceFitCalc::SourceFitDef &src : config.sources )
  {
    json src_json;

    if( src.nuclide )
      src_json["nuclide"] = src.nuclide->symbol;

    src_json["activity_bq"] = round_to_sig_figs( src.activity, 6 );
    src_json["fit_activity"] = src.fitActivity;

    if( src.age > 0.0 )
    {
      src_json["age_years"] = round_to_sig_figs( src.age / PhysicalUnits::year, 6 );
      src_json["fit_age"] = src.fitAge;
    }

    // Format source type
    switch( src.sourceType )
    {
      case ShieldingSourceFitCalc::ModelSourceType::Point:
        src_json["source_type"] = "Point";
        break;
      case ShieldingSourceFitCalc::ModelSourceType::Trace:
        src_json["source_type"] = "Trace";
        break;
      case ShieldingSourceFitCalc::ModelSourceType::Intrinsic:
        src_json["source_type"] = "Intrinsic";
        break;
    }

    // Add age fit allowability if we have a nuclide
    if( src.nuclide )
    {
      src_json["age_potentially_fittable"] = is_age_fit_allowed( src.nuclide );

      // Whether the peaks currently used can determine the age, and if not why; the same test the
      //  Activity/Shielding tool uses to decide if fitting age is offered.
      if( peaks )
      {
        string status, note;
        if( !is_age_fit_allowed( src.nuclide ) )
        {
          status = "not_ageable";
          note = "The spectrum of this nuclide does not change meaningfully with age.";
        }else if( ShieldingSourceFitCalc::age_definer( src ) != src.nuclide )
        {
          status = "age_defined_by_other_nuclide";
          note = "The age is shared with, and fit using, " + src.ageDefiningNuc->symbol + ".";
        }else
        {
          vector<const PeakDef *> peak_ptrs;
          for( const shared_ptr<const PeakDef> &peak : *peaks )
            peak_ptrs.push_back( peak.get() );
          const AgeSensitivity::AgeConstraint constraint = ShieldingSourceFitCalc::shared_age_constraint(
                      src.nuclide, config.sources, peak_ptrs, config.options.photopeak_cluster_sigma, -1.0 );
          if( constraint.no_sensitivity )
          {
            status = "no_peaks";
            note = "No peaks are used for this nuclide.";
          }else if( constraint.structurally_degenerate )
          {
            status = "peaks_degenerate";
            note = "The peaks used all change with age the same way (e.g., daughters in equilibrium with"
                   " each other), so age can not be told apart from activity; use a peak from a nuclide"
                   " in the decay chain that is not in equilibrium with the others.";
          }else if( !constraint.constrainable )
          {
            status = "peaks_not_significant";
            note = "The peaks whose intensity depends on age are not statistically significant enough.";
          }else
          {
            status = "fittable";
          }
        }//if( not ageable ) / else

        src_json["age_fit_status"] = status;
        if( !note.empty() )
          src_json["age_fit_status_note"] = note;
      }//if( peaks )
    }

    result["sources"].push_back( src_json );
  }

  // Format peaks
  result["peaks"] = json::array();
  for( const ShieldingSourceDisplay::ShieldingSourceDisplayState::Peak &peak : state.peaks )
  {
    json peak_json;
    peak_json["energy_kev"] = round_to_decimal_places( peak.energy, 3 );
    peak_json["use_for_fit"] = peak.use;
    if( !peak.nuclideSymbol.empty() )
      peak_json["nuclide"] = peak.nuclideSymbol;
    result["peaks"].push_back( peak_json );
  }

  // Format fit options
  result["options"] = json::object();
  result["options"]["attenuate_for_air"] = config.options.attenuate_for_air;
  result["options"]["multiple_nucs_contribute_to_peaks"] = config.options.multiple_nucs_contribute_to_peaks;
  result["options"]["background_peak_subtract"] = config.options.background_peak_subtract;
  result["options"]["same_age_isotopes"] = config.options.same_age_isotopes;
  result["options"]["account_for_decay_during_meas"] = config.options.account_for_decay_during_meas;
  result["options"]["drf_uncert_method"] = ShieldingSourceFitCalc::drfUncertMethodName( config.options.drf_uncert_method );
  result["options"]["include_assumed_drf_uncert"] = config.options.drf_uncert_include_assumed;
  result["options"]["correct_for_cascade_summing"] = config.options.correct_for_cascade_summing;
  result["options"]["correct_for_random_summing"] = config.options.random_sum.enabled;
  if( config.options.random_sum.enabled )
  {
    result["options"]["fit_random_sum_time"] = config.options.random_sum.fit_time;
    result["options"]["random_sum_time_us"] = round_to_sig_figs(
                       config.options.random_sum.resolving_time / (1.0E-6*PhysicalUnits::second), 4 );
  }

  // Only when used, so the output is unchanged for setups that do not use it.
  const ShieldingSourceFitCalc::BackDecaySpec &back_decay = config.options.back_decay;
  if( back_decay.enabled )
  {
    if( back_decay.mode == ShieldingSourceFitCalc::BackDecaySpec::Mode::DateTime )
      result["options"]["back_decay_to"] = ShieldingSourceFitCalc::back_decay_time_str( back_decay.date );
    else
      result["options"]["back_decay_to"] = PhysicalUnits::printToBestTimeUnits( fabs(back_decay.duration), 4 )
                                + ((back_decay.duration < 0.0) ? " after" : " before") + " measurement start";
  }//if( back_decay.enabled )

  return result;
}//format_shielding_source_state_to_json(...)


nlohmann::json executeGetShieldingSourceConfig(
  const nlohmann::json& params,
  InterSpec* interspec
)
{
  if( !interspec )
    throw runtime_error( "InterSpec instance required for get_shielding_source_config" );

  json result;
  result["has_config"] = false;
  
  // We will always grab the configuration from the GUI - if we grab it from the foreground SpecMeas, it
  //  wont have picked up any source peaks we may have added since the last time the GUI was open - we could
  //  probably work our way around this and manually update things, but just to keep it all consistent...

  // Check if GUI is open (without creating it)
  ShieldingSourceDisplay *display = interspec->shieldingSourceFit( false );

  const bool was_open = !!display;
  if( !display )
    display = interspec->shieldingSourceFit( true );
  
  if( !display )
    throw runtime_error( "Unable to crate Shield/Source fit GUI to alter its configuration" );
  
  // Extract configuration from GUI by serializing it (only the model: not the per-peak chi values)
  ShieldingSourceDisplay::ShieldingSourceDisplayState state = display->serialize( false );

  if( !state.config )
  {
    result["message"] = "GUI is open but has no configuration";
    result["source"] = "GUI (ShieldingSourceDisplay)";
    return result;
  }

  // Get peaks from InterSpec for progeny counting
  const std::shared_ptr<PeakModel> peakModel = interspec->peakModel();
  const std::deque<std::shared_ptr<const PeakDef>> *peaks = nullptr;
  std::shared_ptr<const std::deque<std::shared_ptr<const PeakDef>>> peaks_ptr;
  if( peakModel )
  {
    peaks_ptr = peakModel->peaks();
    if( peaks_ptr )
      peaks = peaks_ptr.get();
  }

  // Convert state to JSON
  const json config_json = format_shielding_source_state_to_json( state, peaks );
  
  result["has_config"] = true;
  //result["source"] = "GUI (ShieldingSourceDisplay)";
  result["config"] = config_json;
  
  if( !was_open )
    interspec->closeShieldingSourceFit();
  
  return result;
  
  /*
  // Check saved model in SpecMeas
  std::shared_ptr<SpecMeas> meas = interspec->measurment( SpecUtils::SpectrumType::Foreground );
  if( !meas )
  {
    result["message"] = "No foreground spectrum loaded";
    return result;
  }

  const rapidxml::xml_document<char> *model_xml = meas->shieldingSourceModel();
  if( !model_xml )
  {
    result["message"] = "No saved shielding/source model found";
    return result;
  }

  // Parse the XML to get ShieldingSourceDisplayState
  try
  {
    const rapidxml::xml_node<char> *base_node = model_xml->first_node( "ShieldingSourceFit" );
    if( !base_node )
      throw runtime_error( "XML does not contain ShieldingSourceFit node" );

    // Deserialize the XML into a state object
    ShieldingSourceDisplay::ShieldingSourceDisplayState state;
    state.deSerialize( base_node );

    if( !state.config )
      throw runtime_error( "Failed to parse configuration from XML" );

    // Get peaks from InterSpec for progeny counting
    const std::shared_ptr<PeakModel> peakModel = interspec->peakModel();
    const std::deque<std::shared_ptr<const PeakDef>> *peaks = nullptr;
    std::shared_ptr<const std::deque<std::shared_ptr<const PeakDef>>> peaks_ptr;
    if( peakModel )
    {
      peaks_ptr = peakModel->peaks();
      if( peaks_ptr )
        peaks = peaks_ptr.get();
    }

    // Convert state to JSON
    const json config_json = format_shielding_source_state_to_json( state, peaks );

    result["has_config"] = true;
    result["source"] = "Saved model (SpecMeas::m_shieldingSourceModel)";
    result["config"] = config_json;
  }
  catch( const std::exception &e )
  {
    result["has_config"] = false;
    result["source"] = "Saved model (SpecMeas::m_shieldingSourceModel)";
    result["message"] = string("Failed to parse configuration: ") + e.what();
  }
   */
  
  return result;
}//executeGetShieldingSourceConfig(...)


/** Makes the change #executeModifyShieldingSourceConfig was asked for, in the (temporarily) open tool; throws if it is refused. */
static nlohmann::json modify_shielding_source_config(
  const nlohmann::json& params,
  InterSpec* interspec,
  ShieldingSourceDisplay *display
)
{
  // Get operation
  const string operation = params.value( "operation", string() );
  if( operation.empty() )
    throw runtime_error( "operation parameter is required" );

  json result;
  result["operation"] = operation;

  // Get current state (only the model: not the per-peak chi values)
  ShieldingSourceDisplay::ShieldingSourceDisplayState state = display->serialize( false );

  // Make a copy of the config to modify
  if( !state.config )
    throw runtime_error( "No configuration available to modify" );

  bool share_isotope_ages = false;
  bool update_activities = false;  //if activities of self-attenuating, or trace, sources changed because their layers did
  vector<string> modify_warnings;
  GammaInteractionCalc::ShieldSourceConfig modified_config = *state.config;

  shared_ptr<const SpecMeas> meas = interspec->measurment( SpecUtils::SpectrumType::Foreground );
  shared_ptr<const DetectorPeakResponse> detector = meas ? meas->detector() : nullptr;

  // Apply the requested operation
  if( operation == "set_distance" )
  {
    if( detector && detector->isFixedGeometry() )
    {
      if( is_given( params, "distance" ) )
        throw runtime_error( "The current detector efficiency function is for a fixed geometry - you can not set the distance for this setup." );
    }else
    {
      const std::optional<double> distance = get_length( params, "distance" );
      if( !distance )
        throw runtime_error( "distance parameter is required for set_distance operation" );

      modified_config.distance = *distance;
      const double distance_cm = modified_config.distance / PhysicalUnits::cm;
      result["new_distance_cm"] = distance_cm;
    }
  }else if( operation == "set_geometry" )
  {
    const string geometry_str = params.value( "geometry", string() );

    if( detector && detector->isFixedGeometry() )
    {
      if( !geometry_str.empty() )
        throw runtime_error( "The current detector efficiency function is for a fixed geometry - you can not set geometry for this setup." );
    }else
    {
      if( geometry_str.empty() )
        throw runtime_error( "geometry parameter is required for set_geometry operation" );

      const GammaInteractionCalc::GeometryType new_geometry = geometry_from_string( geometry_str );
      const auto is_cylinder = []( const GammaInteractionCalc::GeometryType type ){
        return (type == GammaInteractionCalc::GeometryType::CylinderSideOn)
               || (type == GammaInteractionCalc::GeometryType::CylinderEndOn);
      };

      for( ShieldingSourceFitCalc::ShieldingInfo &shield : modified_config.shieldings )
      {
        if( shield.m_isGenericMaterial || (shield.m_geometry == new_geometry) )
          continue;

        // Only the two cylinder geometries have the same dimensions
        if( !is_cylinder(shield.m_geometry) || !is_cylinder(new_geometry) )
          throw runtime_error( "The dimensions of the current shielding layers are for "
                               + string( GammaInteractionCalc::to_str(shield.m_geometry) ) + " geometry, and do not say what"
                               " size they would be for " + geometry_str + ". Remove the layers with remove_shielding, then set"
                               " the geometry, and then add them again with add_shielding. A trace or self-attenuating source"
                               " in a removed layer becomes a point source, so assign it to its new layer with modify_source." );
        shield.m_geometry = new_geometry;
      }//for( loop over shieldings )

      modified_config.geometry = new_geometry;
      result["new_geometry"] = geometry_str;
    }
  }else if( operation == "add_shielding" )
  {
    string material = params.value( "material", string() );
    if( material.empty() )
      throw runtime_error( "material parameter is required for add_shielding operation" );

    const std::shared_ptr<const MaterialDB> materialDB = MaterialDB::instance();
    if( !materialDB )
      throw runtime_error( "Material database not available" );

    const string geometry_str = params.value( "geometry", string() );
    if( !geometry_str.empty() && (geometry_from_string(geometry_str) != modified_config.geometry) )
      throw runtime_error( "All shielding layers share the geometry of the configuration, which is "
                           + string( GammaInteractionCalc::to_str(modified_config.geometry) ) + "; use set_geometry to change it." );

    ShieldingSourceFitCalc::ShieldingInfo shielding;
    shielding.m_geometry = modified_config.geometry;

    // Try to find the material (a database name, or a chemical formula), and normalize the name
    //  to match what's in the database
    const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
    std::shared_ptr<const Material> mat = MaterialDB::materialFromNameOrFormula( material, db );
    if( !mat )
      throw runtime_error( "Material '" + material + "' not found in database" );

    // Use the canonical material name from the database (e.g., "Fe (iron)" instead of "Fe")
    material = mat->name;

    // An optional density, if the actual object differs from the materials default
    if( params.contains( "density_g_per_cm3" ) )
    {
      const double density_g_cm3 = params.value( "density_g_per_cm3", 0.0 );
      if( (density_g_cm3 <= 0.0) || (density_g_cm3 > 50.0) )
        throw runtime_error( "density_g_per_cm3 must be between 0 and 50 g/cm3" );

      auto modified = make_shared<Material>( *mat );
      modified->density = static_cast<float>( density_g_cm3 * PhysicalUnits::g / PhysicalUnits::cm3 );
      mat = modified;
    }//if( params.contains( "density_g_per_cm3" ) )

    shielding.m_material = mat;
    shielding.m_isGenericMaterial = false;
    shielding.m_forFitting = true;

    // Handle dimensions based on geometry
    const std::optional<double> given_thickness = get_length( params, "radial_thickness" );
    const std::optional<double> given_radius = get_length( params, "radius" );
    const std::optional<double> given_length = get_length( params, "length" );

    // Get fit flags
    const bool fit_thickness = get_bool( params, "fit_thickness", !given_thickness );
    const bool fit_radius = get_bool( params, "fit_radius", !given_radius );
    const bool fit_length = get_bool( params, "fit_length", !given_length );

    switch( modified_config.geometry )
    {
      case GammaInteractionCalc::GeometryType::Spherical:
      {
        check_unused_dimensions( params, { "radius", "fit_radius", "length", "fit_length" }, modified_config.geometry );

        shielding.m_dimensions[0] = given_thickness.value_or( 0.5 * PhysicalUnits::cm ); // Default to 0.5 cm

        shielding.m_fitDimensions[0] = fit_thickness;
        const double thickness_cm = shielding.m_dimensions[0] / PhysicalUnits::cm;
        result["thickness_cm"] = thickness_cm;
        result["fit_thickness"] = fit_thickness;
        break;
      }

      case GammaInteractionCalc::GeometryType::CylinderSideOn:
      case GammaInteractionCalc::GeometryType::CylinderEndOn:
      {
        check_unused_dimensions( params, { "radial_thickness", "fit_thickness" }, modified_config.geometry );

        shielding.m_dimensions[0] = given_radius.value_or( 5.0 * PhysicalUnits::cm ); // Default radius 5 cm

        const double length = given_length.value_or( 10.0 * PhysicalUnits::cm );
        shielding.m_dimensions[1] = length / length_multiple( modified_config.shieldings, modified_config.shieldings.size() );

        shielding.m_fitDimensions[0] = fit_radius;
        shielding.m_fitDimensions[1] = fit_length;
        const double radius_cm = shielding.m_dimensions[0] / PhysicalUnits::cm;
        const double length_cm = length / PhysicalUnits::cm;
        result["radius_cm"] = radius_cm;
        result["length_cm"] = length_cm;
        result["fit_radius"] = fit_radius;
        result["fit_length"] = fit_length;
        break;
      }

      case GammaInteractionCalc::GeometryType::Rectangular:
      case GammaInteractionCalc::GeometryType::NumGeometryType:
        throw runtime_error( "Rectangular geometry not yet supported for add_shielding" );
    }

    modified_config.shieldings.push_back( shielding );
    result["material_added"] = material;
    result["num_shieldings"] = modified_config.shieldings.size();
  }else if( operation == "remove_shielding" )
  {
    string material = params.value( "material", string() );
    const int index = params.value( "index", -1 );

    if( material.empty() && index < 0 )
      throw runtime_error( "Either material or index parameter is required for remove_shielding operation" );

    if( !material.empty() && index >= 0 )
      throw runtime_error( "Cannot specify both material and index for remove_shielding - use one or the other" );

    long int removed_index = -1;
    if( index >= 0 )
    {
      // Remove by index
      if( index >= static_cast<int>(modified_config.shieldings.size()) )
        throw runtime_error( "Shielding index " + std::to_string(index) + " out of range (have " +
                           std::to_string(modified_config.shieldings.size()) + " shielding layers)" );

      const string removed_material = modified_config.shieldings[index].m_material
                                       ? modified_config.shieldings[index].m_material->name
                                       : "Generic";
      modified_config.shieldings.erase( modified_config.shieldings.begin() + index );
      removed_index = index;
      result["material_removed"] = removed_material;
    }
    else
    {
      // Try to normalize material name using database
      const std::shared_ptr<const MaterialDB> materialDB = MaterialDB::instance();
      if( materialDB )
      {
        const std::shared_ptr<const Material> mat = materialDB->material( material );
        if( mat )
          material = mat->name;  // Use canonical name from database
      }

      // Remove by material name - check name, description, or substring match
      auto it = std::find_if( modified_config.shieldings.begin(), modified_config.shieldings.end(),
        [&material]( const ShieldingSourceFitCalc::ShieldingInfo &s ) {
          if( !s.m_material )
            return false;
          // Check exact match of name or description
          if( s.m_material->name == material || s.m_material->description == material )
            return true;
          // Check if material is a substring of the name (e.g., "Fe" matches "Fe (iron)")
          if( s.m_material->name.find(material) != string::npos )
            return true;
          return false;
        });

      if( it == modified_config.shieldings.end() )
        throw runtime_error( "Shielding material '" + material + "' not found in configuration" );

      const string removed_material = it->m_material ? it->m_material->name : "Generic";
      removed_index = std::distance( modified_config.shieldings.begin(), it );
      modified_config.shieldings.erase( it );
      result["material_removed"] = removed_material;
    }
    result["index_removed"] = removed_index;

    // The layers that were around the removed one now have a smaller volume
    for( size_t i = static_cast<size_t>(removed_index); i < modified_config.shieldings.size(); ++i )
      update_activities |= (!modified_config.shieldings[i].m_traceSources.empty() || !modified_config.shieldings[i].m_nuclideFractions_.empty());

    // A trace or self-attenuating source must be in a layer, so the ones that no longer are, become point sources
    for( ShieldingSourceFitCalc::SourceFitDef &src : modified_config.sources )
    {
      if( src.sourceType == ShieldingSourceFitCalc::ModelSourceType::Point )
        continue;

      bool in_layer = false;
      for( const ShieldingSourceFitCalc::ShieldingInfo &shield : modified_config.shieldings )
      {
        for( const ShieldingSourceFitCalc::TraceSourceInfo &trace : shield.m_traceSources )
          in_layer = (in_layer || (trace.m_nuclide == src.nuclide));
        for( const auto &el_nucs : shield.m_nuclideFractions_ )
        {
          for( const std::tuple<const SandiaDecay::Nuclide *, double, bool> &nuc : el_nucs.second )
            in_layer = (in_layer || (std::get<0>(nuc) == src.nuclide));
        }
      }//for( loop over remaining shieldings )

      if( in_layer )
        continue;

      const bool was_trace = (src.sourceType == ShieldingSourceFitCalc::ModelSourceType::Trace);
      src.sourceType = ShieldingSourceFitCalc::ModelSourceType::Point;
      src.fitActivity = true; //always false for self-attenuating sources
      modify_warnings.push_back( src.nuclide->symbol + " was a " + (was_trace ? "trace" : "self-attenuating") + " source in the"
                                 " removed layer; it is now a point source, whose activity is fit. To make it a "
                                 + (was_trace ? "trace" : "self-attenuating") + " source in another layer, use modify_source"
                                 " with a source_type of " + (was_trace ? "Trace" : "Intrinsic") + "." );
    }//for( loop over sources )

    result["num_shieldings"] = modified_config.shieldings.size();
  }
  /*
   // 20251208: adding a source through this command maybe introduces more arbitraryness than is useful, so we'll skip htis for now
  else if( operation == "add_source" )
  {
    const string nuclide_str = params.value( "nuclide", string() );
    if( nuclide_str.empty() )
      throw runtime_error( "nuclide parameter is required for add_source operation" );

    const SandiaDecay::SandiaDecayDataBase *db = DecayDataBaseServer::database();
    const SandiaDecay::Nuclide *nuclide = db->nuclide( nuclide_str );
    if( !nuclide )
      throw runtime_error( "Nuclide '" + nuclide_str + "' not found in database" );

    // Check if source already exists
    auto existing = std::find_if( modified_config.sources.begin(), modified_config.sources.end(),
      [nuclide]( const ShieldingSourceFitCalc::SourceFitDef &s ) {
        return s.nuclide == nuclide;
      });

    if( existing != modified_config.sources.end() )
      throw runtime_error( "Source '" + nuclide_str + "' already exists in configuration" );

    ShieldingSourceFitCalc::SourceFitDef source;
    source.nuclide = nuclide;

    // Parse activity
    const string activity_str = params.value( "activity", string() );
    if( !activity_str.empty() )
      source.activity = parse_activity_string( activity_str );
    else
      source.activity = 1.0 * PhysicalUnits::microCi; // Default

    source.fitActivity = true; // Always fit activity by default

    // Parse age if provided
    const string age_str = params.value( "age", string() );
    if( !age_str.empty() )
    {
      source.age = parse_age_string( age_str );
      source.fitAge = params.value( "fit_age", false );
    }
    else
    {
      source.age = 0.0;
      source.fitAge = false;
    }

    // Parse source type
    const string source_type_str = params.value( "source_type", "Point" );
    if( source_type_str == "Point" )
      source.sourceType = ShieldingSourceFitCalc::ModelSourceType::Point;
    else if( source_type_str == "Trace" )
      source.sourceType = ShieldingSourceFitCalc::ModelSourceType::Trace;
    else if( source_type_str == "Intrinsic" )
      source.sourceType = ShieldingSourceFitCalc::ModelSourceType::Intrinsic;
    else
      throw runtime_error( "Invalid source_type: " + source_type_str );

    modified_config.sources.push_back( source );

    // Mark all peaks with this nuclide to be used for fitting
    const std::shared_ptr<PeakModel> peakModel = interspec->peakModel();
    if( !peakModel )
      throw runtime_error( "No currently active peak model - this is really not expected" );
    
    shared_ptr<const deque<shared_ptr<const PeakDef>>> peaks = peakModel->peaks();
    if( !peaks )
      throw std::runtime_error( "Could not add " + nuclide->symbol + " as a source - there are currently no analysis peaks" );
    
    int num_peaks_marked = 0, total_peaks_for_nuclide = 0;
    for( const shared_ptr<const PeakDef> &peak : *peaks )
    {
      assert( peak );
      total_peaks_for_nuclide += (peak && (peak->parentNuclide() == nuclide));
      assert( !peak || (peak->parentNuclide() != nuclide) || !peak->useForShieldingSourceFit() );
      
      if( !peak || (peak->parentNuclide() != nuclide) || peak->useForShieldingSourceFit() )
        continue;
      
      if( !peak->useForShieldingSourceFit() )
      {
        Wt::WModelIndex peak_index = peakModel->indexOfPeak(peak);
        Wt::WModelIndex model_index = peakModel->index( peak_index.row(), PeakModel::kUseForShieldingSourceFit );
        peakModel->setData( model_index, Wt::cpp17::any(true) );
        ++num_peaks_marked;
      }//if( peak && (peak->parentNuclide() == nuclide) )
    }//for( size_t i = 0; i < peaks->size(); ++i )
    
    assert( num_peaks_marked == total_peaks_for_nuclide );
    
    if( !total_peaks_for_nuclide )
      throw std::runtime_error( "Could not add " + nuclide->symbol + " as a source - no peaks with this nuclide associated with it are present." );

    result["num_peaks_marked"] = num_peaks_marked;
    result["nuclide_added"] = nuclide_str;
    const double activity_bq = source.activity / PhysicalUnits::bq;
    result["activity_bq"] = activity_bq;
    result["num_sources"] = modified_config.sources.size();
  }
  else if( operation == "remove_source" )
  {
    const string nuclide_str = params.value( "nuclide", string() );
    if( nuclide_str.empty() )
      throw runtime_error( "nuclide parameter is required for remove_source operation" );

    const SandiaDecay::SandiaDecayDataBase *db = DecayDataBaseServer::database();
    const SandiaDecay::Nuclide *nuclide = db->nuclide( nuclide_str );
    if( !nuclide )
      throw runtime_error( "Nuclide '" + nuclide_str + "' not found in database" );

    // Find and remove the source
    auto it = std::find_if( modified_config.sources.begin(), modified_config.sources.end(),
      [nuclide]( const ShieldingSourceFitCalc::SourceFitDef &s ) {
        return s.nuclide == nuclide;
      });

    if( it == modified_config.sources.end() )
      throw runtime_error( "Source '" + nuclide_str + "' not found in configuration" );

    modified_config.sources.erase( it );

    // Unmark all peaks with this nuclide from being used for fitting
    const std::shared_ptr<PeakModel> peakModel = interspec->peakModel();
    if( peakModel )
    {
      std::shared_ptr<const std::deque<std::shared_ptr<const PeakDef>>> peaks = peakModel->peaks();
      if( peaks )
      {
        int num_peaks_unmarked = 0;
        for( size_t i = 0; i < peaks->size(); ++i )
        {
          const std::shared_ptr<const PeakDef> &peak = (*peaks)[i];
          if( peak && peak->parentNuclide() == nuclide && peak->useForShieldingSourceFit() )
          {
            // Create model index for this peak's kUseForShieldingSourceFit column
            Wt::WModelIndex model_index = peakModel->index( i, PeakModel::kUseForShieldingSourceFit );
            // Set the value to false (unchecked)
            peakModel->setData( model_index, Wt::cpp17::any(false) );
            ++num_peaks_unmarked;
          }
        }
        result["num_peaks_unmarked"] = num_peaks_unmarked;
      }
    }

    result["nuclide_removed"] = nuclide_str;
    result["num_sources"] = modified_config.sources.size();
  }else if( operation == "set_source_age" )
  {
    const string nuclide_str = params.value( "nuclide", string() );
    if( nuclide_str.empty() )
      throw runtime_error( "nuclide parameter is required for set_source_age operation" );

    const string age_str = params.value( "age", string() );
    if( age_str.empty() )
      throw runtime_error( "age parameter is required for set_source_age operation" );

    const SandiaDecay::SandiaDecayDataBase *db = DecayDataBaseServer::database();
    const SandiaDecay::Nuclide *nuclide = db->nuclide( nuclide_str );
    if( !nuclide )
      throw runtime_error( "Nuclide '" + nuclide_str + "' not found in database" );

    // Find the source
    auto it = std::find_if( modified_config.sources.begin(), modified_config.sources.end(),
      [nuclide]( const ShieldingSourceFitCalc::SourceFitDef &s ) {
        return s.nuclide == nuclide;
      });

    if( it == modified_config.sources.end() )
      throw runtime_error( "Source '" + nuclide_str + "' not found in configuration" );

    it->age = parse_age_string( age_str );
    it->fitAge = params.value( "fit_age", false );
    result["nuclide"] = nuclide_str;
    result["age_years"] = it->age / PhysicalUnits::year;
    result["fit_age"] = it->fitAge;
  }
   */
  else if( operation == "modify_source" )
  {
    // Check nuclide is specified and valid
    const string nuclide_str = params.value( "nuclide", string() );
    if( nuclide_str.empty() )
      throw runtime_error( "nuclide parameter is required for modify_source operation" );

    const SandiaDecay::SandiaDecayDataBase *db = DecayDataBaseServer::database();
    const SandiaDecay::Nuclide *nuclide = db->nuclide( nuclide_str );
    if( !nuclide )
      throw runtime_error( "Nuclide '" + nuclide_str + "' not found in database" );

    auto src_it = std::find_if( modified_config.sources.begin(), modified_config.sources.end(),
      [nuclide]( const ShieldingSourceFitCalc::SourceFitDef &s ) {
        return s.nuclide == nuclide;
      });

    if( src_it == modified_config.sources.end() )
      throw runtime_error( "Source '" + nuclide_str + "' not found in configuration" );

    ShieldingSourceFitCalc::SourceFitDef &src_def = *src_it;

    // Helper: remove this nuclide from all trace/intrinsic shielding associations.
    const auto remove_shielding_associations = [&]()
    {
      const SandiaDecay::Element *el = db->element( nuclide->atomicNumber );
      for( ShieldingSourceFitCalc::ShieldingInfo &shield : modified_config.shieldings )
      {
        // Remove from trace sources
        shield.m_traceSources.erase(
          std::remove_if( shield.m_traceSources.begin(), shield.m_traceSources.end(),
            [nuclide]( const ShieldingSourceFitCalc::TraceSourceInfo &t ) {
              return t.m_nuclide == nuclide;
            }),
          shield.m_traceSources.end() );

        // Remove from intrinsic mass-fraction map
        if( el )
        {
          auto el_it = shield.m_nuclideFractions_.find( el );
          if( el_it != shield.m_nuclideFractions_.end() )
          {
            auto &nuc_vec = el_it->second;
            nuc_vec.erase(
              std::remove_if( nuc_vec.begin(), nuc_vec.end(),
                [nuclide]( const std::tuple<const SandiaDecay::Nuclide *, double, bool> &t ) {
                  return std::get<0>(t) == nuclide;
                }),
              nuc_vec.end() );

            // Fitting mass fractions takes at least two of them (an entry without a nuclide is the rest of the element)
            const size_t num_fit = std::count_if( nuc_vec.begin(), nuc_vec.end(),
                []( const std::tuple<const SandiaDecay::Nuclide *, double, bool> &t ) { return std::get<2>(t); } );
            for( auto &[other_nuc, other_frac, other_fit] : nuc_vec )
            {
              if( (num_fit == 1) && other_fit && other_nuc )
                modify_warnings.push_back( "The mass fraction of " + other_nuc->symbol + " is no longer fit, as that takes at least"
                                           " two self-attenuating nuclides of the element." );
              other_fit = (other_fit && (num_fit > 1));
            }

            if( std::none_of( nuc_vec.begin(), nuc_vec.end(),
                  []( const std::tuple<const SandiaDecay::Nuclide *, double, bool> &t ) { return std::get<0>(t) != nullptr; } ) )
              shield.m_nuclideFractions_.erase( el_it );
          }//if( el is in map )
        }//if( el )
      }//for( each shielding )
    };//remove_shielding_associations lambda

    // Helper: resolve a shielding layer by index or material name.
    // Returns a pointer into modified_config.shieldings (null on failure throws).
    const auto resolve_shielding = [&]() -> ShieldingSourceFitCalc::ShieldingInfo &
    {
      const bool has_material = params.contains("material") && !params.value("material", string()).empty();
      const bool has_index = params.contains("index");

      if( !has_material && !has_index )
        throw runtime_error( "source_type 'Trace'/'Intrinsic' requires 'material' or 'index' to identify the shielding layer" );
      if( has_material && has_index )
        throw runtime_error( "Specify exactly one of 'material' or 'index', not both" );

      if( has_index )
      {
        const int idx = params.value( "index", -1 );
        if( idx < 0 || idx >= static_cast<int>(modified_config.shieldings.size()) )
          throw runtime_error( "Shielding index " + std::to_string(idx) + " out of range (have "
                               + std::to_string(modified_config.shieldings.size()) + " shielding layers)" );
        return modified_config.shieldings[static_cast<size_t>(idx)];
      }

      // Resolve by material name
      string material = params.value( "material", string() );
      const std::shared_ptr<const MaterialDB> materialDB = MaterialDB::instance();
      if( materialDB )
      {
        const std::shared_ptr<const Material> mat = materialDB->material( material );
        if( mat )
          material = mat->name;
      }

      vector<size_t> matching;
      for( size_t i = 0; i < modified_config.shieldings.size(); ++i )
      {
        const ShieldingSourceFitCalc::ShieldingInfo &s = modified_config.shieldings[i];
        if( !s.m_material )
          continue;
        if( s.m_material->name == material || s.m_material->description == material
            || s.m_material->name.find(material) != string::npos )
          matching.push_back(i);
      }

      if( matching.empty() )
        throw runtime_error( "No shielding layer with material '" + material
                             + "' found; use 'index' to select by position" );
      if( matching.size() > 1 )
        throw runtime_error( "Multiple shielding layers match material '" + material
                             + "'; use 'index' to select unambiguously" );
      return modified_config.shieldings[matching[0]];
    };//resolve_shielding lambda

    const std::optional<double> relaxation_distance = get_relaxation_distance( params, "relaxation_distance" );

    // --- source_type transition ---
    const string source_type_str = params.value( "source_type", string() );
    if( !source_type_str.empty() )
    {
      if( source_type_str == "Point" )
      {
        if( params.contains("material") || params.contains("index") )
          modify_warnings.push_back( "'material'/'index' ignored when source_type is Point" );

        remove_shielding_associations();
        src_def.sourceType = ShieldingSourceFitCalc::ModelSourceType::Point;
        // Intrinsic sources always have fitActivity=false; reset to true when promoting to Point.
        if( !src_def.fitActivity )
          src_def.fitActivity = true;
      }
      else if( source_type_str == "Trace" )
      {
        if( detector && detector->isFixedGeometry() )
          throw runtime_error( "Current detector efficiency is a fixed-geometry efficiency - you can not define trace sources. The dector efficiency has aready accounted for geometry and attenuation.  You should not be using 'Air' shielding either." );

        ShieldingSourceFitCalc::ShieldingInfo &target = resolve_shielding();
        remove_shielding_associations();

        // Parse optional activity_type
        GammaInteractionCalc::TraceActivityType trace_act_type = GammaInteractionCalc::TraceActivityType::TotalActivity;
        const string activity_type_str = params.value( "activity_type", string() );
        if( !activity_type_str.empty() )
          trace_act_type = activity_type_from_name( activity_type_str );

        ShieldingSourceFitCalc::TraceSourceInfo trace;
        trace.m_nuclide = nuclide;
        trace.m_type = trace_act_type;
        trace.m_fitActivity = true;
        trace.m_relaxationDistance = 0.0f;

        // Default activity depends on distribution type
        switch( trace_act_type )
        {
          case GammaInteractionCalc::TraceActivityType::TotalActivity:
            trace.m_activity = (src_def.activity > 0.0) ? src_def.activity : 1.0 * PhysicalUnits::microCi;
            break;
          case GammaInteractionCalc::TraceActivityType::ActivityPerCm3:
          case GammaInteractionCalc::TraceActivityType::ExponentialDistribution:
          case GammaInteractionCalc::TraceActivityType::ActivityPerGram:
            trace.m_activity = 1.0 * PhysicalUnits::bq;  //per cm3, m2, or gram
            break;
          case GammaInteractionCalc::TraceActivityType::NumTraceActivityType:
            break;
        }

        // Relaxation distance: only meaningful for ExponentialDistribution
        if( trace_act_type == GammaInteractionCalc::TraceActivityType::ExponentialDistribution )
          trace.m_relaxationDistance = static_cast<float>( relaxation_distance.value_or( 1.0 * PhysicalUnits::cm ) );

        target.m_traceSources.push_back( trace );
        src_def.sourceType = ShieldingSourceFitCalc::ModelSourceType::Trace;
        src_def.activity = trace.m_activity;
        src_def.activityUncertainty.reset();
        src_def.fitActivity = true;
      }
      else if( source_type_str == "Intrinsic" )
      {
        if( params.contains("activity") )
          throw runtime_error( "'activity' cannot be set when source_type is Intrinsic" );
        if( params.contains("fit_activity") )
          throw runtime_error( "'fit_activity' cannot be set when source_type is Intrinsic" );

        ShieldingSourceFitCalc::ShieldingInfo &target = resolve_shielding();

        // Verify the nuclide's element exists in the target material
        const SandiaDecay::Element *el = db->element( nuclide->atomicNumber );
        if( !el )
          throw runtime_error( "Could not resolve element for nuclide '" + nuclide_str + "'" );
        if( target.m_material )
        {
          bool element_in_material = false;
          for( const auto &mat_el : target.m_material->elements )
            element_in_material = element_in_material || (mat_el.first == el);
          for( const auto &mat_nuc : target.m_material->nuclides )
            element_in_material = element_in_material || (mat_nuc.first == nuclide);
          if( !element_in_material )
            throw runtime_error( "Nuclide '" + nuclide_str + "' element is not present in material '"
                                 + target.m_material->name + "'" );
        }

        // If it already is a self-attenuating source of this layer, keep its mass fraction, and if it is fit
        const auto prev_pos = target.m_nuclideFractions_.find( el );
        const bool already_in_layer = (prev_pos != target.m_nuclideFractions_.end())
          && std::any_of( prev_pos->second.begin(), prev_pos->second.end(),
                [nuclide]( const std::tuple<const SandiaDecay::Nuclide *, double, bool> &t ) { return std::get<0>(t) == nuclide; } );
        if( !already_in_layer )
        {
          remove_shielding_associations();
          add_self_atten_nuclide( target, el, nuclide, modify_warnings );
          update_activities = true;
        }

        src_def.sourceType = ShieldingSourceFitCalc::ModelSourceType::Intrinsic;
        src_def.fitActivity = false; // Intrinsic sources never fit activity
      }
      else
      {
        throw runtime_error( "Invalid source_type '" + source_type_str
                             + "'; must be Point, Trace, or Intrinsic" );
      }
    }//if( !source_type_str.empty() )

    if( source_type_str.empty() && (is_given( params, "material" ) || is_given( params, "index" )) )
      modify_warnings.push_back( "'material'/'index' ignored without a source_type of Trace or Intrinsic" );

    // --- activity_type and relaxation_distance update for an already-Trace source (source_type not changing) ---
    if( source_type_str.empty() && (src_def.sourceType == ShieldingSourceFitCalc::ModelSourceType::Trace) )
    {
      for( size_t i = 0; i < modified_config.shieldings.size(); ++i )
      {
        for( ShieldingSourceFitCalc::TraceSourceInfo &trace : modified_config.shieldings[i].m_traceSources )
        {
          if( trace.m_nuclide != nuclide )
            continue;

          const GammaInteractionCalc::TraceActivityType prev_type = trace.m_type;
          if( is_given( params, "activity_type" ) )
            trace.m_type = activity_type_from_name( params["activity_type"].get<string>() );

          // If a new activity is not given, the total stays the same, as when the type is changed in the window
          if( (trace.m_type != prev_type) && !is_given( params, "activity" ) )
            trace.m_activity *= trace_activity_multiple( modified_config.shieldings, i, prev_type )
                                / trace_activity_multiple( modified_config.shieldings, i, trace.m_type );

          if( trace.m_type == GammaInteractionCalc::TraceActivityType::ExponentialDistribution )
          {
            if( relaxation_distance )
              trace.m_relaxationDistance = static_cast<float>( *relaxation_distance );
            else if( trace.m_type != prev_type )
              trace.m_relaxationDistance = static_cast<float>( 1.0 * PhysicalUnits::cm );
          }
        }//for( loop over trace sources )
      }//for( loop over shieldings )
    }//if( updating already-Trace source )

    // --- age, which is also that of the nuclides that share it, as when it is changed in the window ---
    if( is_given( params, "age" ) )
    {
      const double age = parse_age( params["age"], nuclide->halfLife );
      if( PeakDef::ageSetNotAllowed( nuclide ) )
      {
        modify_warnings.push_back( "The age of " + nuclide->symbol + " was not changed: its spectrum does not depend on it, so the fit"
                                   " uses a fixed age." );
      }else
      {
        const SandiaDecay::Nuclide * const age_nuc = ShieldingSourceFitCalc::age_definer( src_def );
        for( ShieldingSourceFitCalc::SourceFitDef &src : modified_config.sources )
        {
          if( ShieldingSourceFitCalc::age_definer( src ) != age_nuc )
            continue;
          src.age = age;
          src.ageUncertainty.reset();  //these were of the fitted age
          src.ageLowerLimit.reset();
          if( src.nuclide != nuclide )
            modify_warnings.push_back( "The age of " + src.nuclide->symbol + " was changed too, as it shares its age with "
                                       + nuclide->symbol + " (see the same_age_isotopes option)." );
        }//for( loop over sources )
      }//if( age can not be set ) / else
    }//if( is_given( params, "age" ) )

    // --- fit_age ---
    if( params.contains("fit_age") )
    {
      const bool fit = get_boolean( params, "fit_age" );
      const bool ageAllowed = !PeakDef::ageFitNotAllowed( nuclide );

      if( src_def.ageDefiningNuc && (src_def.ageDefiningNuc != nuclide) )
      {
        // TODO: in principle, if modified_config.options.same_age_isotopes, we should just set set the age of the controlling nuclide, and add a warning in `result["warnings"]`.
        throw runtime_error( "Age can not be set to fit for '" + nuclide_str + "' - it age is controlled by '"
                            + src_def.ageDefiningNuc->symbol + "' (see same_age_isotopes option, or set age for '"
                            + src_def.ageDefiningNuc->symbol + "')." );
      }

      if( fit && !ageAllowed )
        throw runtime_error( "Age can not be fit for '" + nuclide_str + "' - its peak amplitudes dont change enough as a function of age." );

      src_def.fitAge = fit;
      if( !fit )
        src_def.ageLowerLimit.reset();
    }

    // --- activity (Point and Trace only) ---
    const string activity_str = params.value( "activity", string() );
    if( !activity_str.empty() )
    {
      if( src_def.sourceType == ShieldingSourceFitCalc::ModelSourceType::Point )
      {
        src_def.activity = parse_activity_string( activity_str );
        src_def.activityUncertainty.reset();
      }else if( src_def.sourceType == ShieldingSourceFitCalc::ModelSourceType::Trace )
      {
        const bool type_given = is_given( params, "activity_type" );
        src_def.activityUncertainty.reset();

        for( ShieldingSourceFitCalc::ShieldingInfo &shield : modified_config.shieldings )
        {
          for( ShieldingSourceFitCalc::TraceSourceInfo &trace : shield.m_traceSources )
          {
            if( trace.m_nuclide == nuclide )
            {
              const pair<GammaInteractionCalc::TraceActivityType, double> activity_type_val
                                  = parse_trace_activity_string( activity_str, trace.m_type, type_given );
              trace.m_activity = activity_type_val.second;
              trace.m_type = activity_type_val.first;
            }
          }
        }//for( ShieldingSourceFitCalc::ShieldingInfo &shield : modified_config.shieldings )
      }else
      {
        assert( src_def.sourceType == ShieldingSourceFitCalc::ModelSourceType::Intrinsic );
        throw runtime_error( "'activity' cannot be set for Intrinsic sources" );
      }
    }//if( !activity_str.empty() )

    // --- An activity_type or relaxation_distance that does not apply must not be silently ignored ---
    bool is_exponential = false;
    for( const ShieldingSourceFitCalc::ShieldingInfo &shield : modified_config.shieldings )
    {
      for( const ShieldingSourceFitCalc::TraceSourceInfo &trace : shield.m_traceSources )
        is_exponential |= ((trace.m_nuclide == nuclide)
                           && (trace.m_type == GammaInteractionCalc::TraceActivityType::ExponentialDistribution));
    }
    if( relaxation_distance && !is_exponential )
      throw runtime_error( "'relaxation_distance' is only for a Trace source with an 'activity_type' of 'exponential'" );

    if( is_given( params, "activity_type" ) && (src_def.sourceType != ShieldingSourceFitCalc::ModelSourceType::Trace)
       && (activity_type_from_name( params["activity_type"].get<string>() ) != GammaInteractionCalc::TraceActivityType::TotalActivity) )
      throw runtime_error( "This 'activity_type' is only for a Trace source; to make " + nuclide->symbol + " one, give a 'source_type' of"
                           " Trace, and the 'material' or 'index' of its shielding layer" );

    // --- fit_activity (Point and Trace only) ---
    if( params.contains("fit_activity") )
    {
      if( src_def.sourceType == ShieldingSourceFitCalc::ModelSourceType::Intrinsic )
        throw runtime_error( "'fit_activity' cannot be set for Intrinsic sources" );

      const bool new_fit_activity = get_boolean( params, "fit_activity" );
      src_def.fitActivity = new_fit_activity;

      if( src_def.sourceType == ShieldingSourceFitCalc::ModelSourceType::Trace )
      {
        for( ShieldingSourceFitCalc::ShieldingInfo &shield : modified_config.shieldings )
        {
          for( ShieldingSourceFitCalc::TraceSourceInfo &trace : shield.m_traceSources )
          {
            if( trace.m_nuclide == nuclide )
              trace.m_fitActivity = new_fit_activity;
          }
        }
      }
    }//if( params.contains("fit_activity") )

    // --- Build result payload ---
    const auto source_type_name = []( ShieldingSourceFitCalc::ModelSourceType t ) -> string
    {
      switch( t )
      {
        case ShieldingSourceFitCalc::ModelSourceType::Point:     return "Point";
        case ShieldingSourceFitCalc::ModelSourceType::Trace:     return "Trace";
        case ShieldingSourceFitCalc::ModelSourceType::Intrinsic: return "Intrinsic";
      }
      return "Unknown";
    };

    result["nuclide"] = nuclide_str;
    result["source_type"] = source_type_name( src_def.sourceType );
    result["age_s"] = src_def.age;
    result["fit_age"] = src_def.fitAge;

    if( src_def.sourceType != ShieldingSourceFitCalc::ModelSourceType::Intrinsic )
    {
      result["activity_bq"] = src_def.activity / PhysicalUnits::bq;
      result["fit_activity"] = src_def.fitActivity;
    }

    // Report shielding assignment for Trace/Intrinsic
    if( src_def.sourceType == ShieldingSourceFitCalc::ModelSourceType::Trace
        || src_def.sourceType == ShieldingSourceFitCalc::ModelSourceType::Intrinsic )
    {
      const SandiaDecay::Element *el = db->element( nuclide->atomicNumber );
      for( size_t i = 0; i < modified_config.shieldings.size(); ++i )
      {
        const ShieldingSourceFitCalc::ShieldingInfo &shield = modified_config.shieldings[i];
        bool found = false;
        for( const ShieldingSourceFitCalc::TraceSourceInfo &trace : shield.m_traceSources )
        {
          if( trace.m_nuclide == nuclide )
          {
            found = true;
            result["activity_bq"] = trace.m_activity / PhysicalUnits::bq;  //the total, or per cm3, gram, or m2
            result["activity_type"] = activity_type_name( trace.m_type );
            if( trace.m_type == GammaInteractionCalc::TraceActivityType::ExponentialDistribution )
              result["relaxation_distance_cm"] = trace.m_relaxationDistance / PhysicalUnits::cm;
          }
        }
        if( !found && el )
        {
          const auto el_it = shield.m_nuclideFractions_.find(el);
          if( el_it != shield.m_nuclideFractions_.end() )
          {
            for( const auto &[frac_nuc, fraction, fit_fraction] : el_it->second )
            {
              if( frac_nuc != nuclide )
                continue;
              found = true;
              result["mass_fraction"] = round_to_sig_figs( fraction, 6 );  //of its element
              result["fit_mass_fraction"] = fit_fraction;
            }
          }
        }
        if( found )
        {
          result["shielding_index"] = i;
          result["shielding_material"] = shield.m_material ? shield.m_material->name : string("Generic");
          break;
        }
      }//for( each shielding )
    }//if( Trace or Intrinsic )
  }else if( operation == "set_fit_options" )
  {
    // Set fitting options
    bool options_changed = false;

    if( params.contains("attenuate_for_air") )
    {
      const bool new_value = get_boolean( params, "attenuate_for_air" );
      modified_config.options.attenuate_for_air = new_value;
      result["attenuate_for_air"] = new_value;
      options_changed = true;
    }

    if( params.contains("multiple_nucs_contribute_to_peaks") )
    {
      const bool new_value = get_boolean( params, "multiple_nucs_contribute_to_peaks" );
      modified_config.options.multiple_nucs_contribute_to_peaks = new_value;
      result["multiple_nucs_contribute_to_peaks"] = new_value;
      options_changed = true;
    }

    if( params.contains("background_peak_subtract") )
    {
      const bool new_value = get_boolean( params, "background_peak_subtract" );
      modified_config.options.background_peak_subtract = new_value;
      result["background_peak_subtract"] = new_value;
      options_changed = true;
    }

    if( params.contains("same_age_isotopes") )
    {
      const bool new_value = get_boolean( params, "same_age_isotopes" );
      modified_config.options.same_age_isotopes = new_value;
      share_isotope_ages = new_value;
      if( !new_value )
      {
        for( ShieldingSourceFitCalc::SourceFitDef &src : modified_config.sources )
          src.ageDefiningNuc = nullptr;
      }
      result["same_age_isotopes"] = new_value;
      options_changed = true;
    }

    if( params.contains("drf_uncert_method") )
    {
      const string method = params.at( "drf_uncert_method" ).get<string>();
      if( method == "None" )
        modified_config.options.drf_uncert_method = ShieldingSourceFitCalc::DrfUncertaintyMethod::None;
      else if( method == "ErrorPropagation" )
        modified_config.options.drf_uncert_method = ShieldingSourceFitCalc::DrfUncertaintyMethod::ErrorPropagation;
      else if( method == "Likelihood" )
        modified_config.options.drf_uncert_method = ShieldingSourceFitCalc::DrfUncertaintyMethod::Likelihood;
      else
        throw runtime_error( "drf_uncert_method must be 'None', 'ErrorPropagation', or 'Likelihood'" );
      result["drf_uncert_method"] = method;
      options_changed = true;
    }

    if( params.contains("include_assumed_drf_uncert") )
    {
      const bool new_value = get_boolean( params, "include_assumed_drf_uncert" );
      modified_config.options.drf_uncert_include_assumed = new_value;
      result["include_assumed_drf_uncert"] = new_value;
      options_changed = true;
    }

    if( params.contains("correct_for_cascade_summing") )
    {
      const bool new_value = get_boolean( params, "correct_for_cascade_summing" );
      if( new_value && !GammaInteractionCalc::CascadeSummingCalc::drfHasNeededInfo( detector ) )
        throw runtime_error( "correct_for_cascade_summing needs a detector efficiency function with"
                             " total-efficiency information (e.g., a Monte-Carlo characterization);"
                             " the current one has none." );
      modified_config.options.correct_for_cascade_summing = new_value;
      result["correct_for_cascade_summing"] = new_value;
      options_changed = true;
    }

    if( params.contains("correct_for_random_summing") )
    {
      const bool new_value = get_boolean( params, "correct_for_random_summing" );
      modified_config.options.random_sum.enabled = new_value;
      result["correct_for_random_summing"] = new_value;
      options_changed = true;
    }

    if( params.contains("fit_random_sum_time") )
    {
      const bool new_value = get_boolean( params, "fit_random_sum_time" );
      modified_config.options.random_sum.fit_time = new_value;
      result["fit_random_sum_time"] = new_value;
      options_changed = true;
    }

    if( params.contains("random_sum_time_us") )
    {
      const double value_us = params.at( "random_sum_time_us" ).get<double>();
      if( !(value_us >= 0.0) || !(value_us <= 50.0) )
        throw runtime_error( "random_sum_time_us must be between 0 and 50 (microseconds)" );
      modified_config.options.random_sum.resolving_time = value_us * 1.0E-6 * PhysicalUnits::second;
      result["random_sum_time_us"] = value_us;
      options_changed = true;
    }

    if( !options_changed )
      throw runtime_error( "set_fit_options requires at least one option parameter (attenuate_for_air,"
                           " multiple_nucs_contribute_to_peaks, background_peak_subtract, same_age_isotopes,"
                           " drf_uncert_method, include_assumed_drf_uncert, correct_for_cascade_summing,"
                           " correct_for_random_summing, fit_random_sum_time, or random_sum_time_us)" );
  }
  else
  {
    throw runtime_error( "Unknown operation: " + operation );
  }


  if( !modify_warnings.empty() )
  {
    json warnings_arr = json::array();
    for( const string &w : modify_warnings )
      warnings_arr.push_back(w);
    result["warnings"] = warnings_arr;
  }

  // Update the state with the modified config
  state.config = std::make_shared<const GammaInteractionCalc::ShieldSourceConfig>( modified_config );

  // Deserialize the modified state back to the GUI
  display->deSerialize( state, Wt::WFlags<ShieldingSourceDisplay::DeserializeOptions>{} );
  if( update_activities )
    display->handleShieldingChange();

  // The sources in the config still have separate ages, if the option was off
  if( share_isotope_ages )
  {
    UndoRedoManager::BlockUndoRedoInserts undo_blocker;
    display->sourceFitModel()->shareAgesOfIsotopes();
  }

  // Save to SpecMeas
  interspec->saveShieldingSourceModelToForegroundSpecMeas();

  result["success"] = true;
  result["message"] = "Configuration modified successfully";

  return result;
}//modify_shielding_source_config(...)


nlohmann::json executeModifyShieldingSourceConfig(
  const nlohmann::json& params,
  InterSpec* interspec
)
{
  if( !interspec )
    throw runtime_error( "InterSpec instance required for modify_shielding_source_config" );

  // If GUI wasn't open, open it temporarily to get/modify state
  const bool gui_was_open = (interspec->shieldingSourceFit( false ) != nullptr);
  ShieldingSourceDisplay * const display = interspec->shieldingSourceFit( true );
  if( !display )
    throw runtime_error( "Failed to open Activity/Shielding Fit tool" );

  json result;
  try
  {
    result = modify_shielding_source_config( params, interspec, display );
  }catch( std::exception & )
  {
    if( !gui_was_open )
      interspec->closeShieldingSourceFit();
    throw;
  }

  // If GUI wasn't originally open, close it
  if( !gui_was_open )
    interspec->closeShieldingSourceFit();

  result["gui_was_open"] = gui_was_open;

  return result;
}//executeModifyShieldingSourceConfig(...)


/** Add activity information to JSON for LLM consumption.
 * Handles Point, Trace, and Self-Attenuating sources differently.
 *
 * @param src Source details from fit results
 * @param use_bq If true, use Becquerel for display; if false, use Curies
 * @param shield_details Shielding details (needed for self-atten fit status logic), can be nullptr
 * @param activity_json JSON object to populate with activity fields
 */
void add_activity_to_json(
  const GammaInteractionCalc::SourceDetails &src,
  const bool use_bq,
  const std::vector<GammaInteractionCalc::ShieldingDetails> * const shield_details,
  nlohmann::json &activity_json
)
{
  // Handle Trace sources (contamination in shielding)
  if( src.isTraceSource )
  {
    // Get postfix based on trace activity type
    std::string trace_postfix;
    switch( src.traceActivityType )
    {
      case GammaInteractionCalc::TraceActivityType::TotalActivity:
        trace_postfix = "";
        break;
      case GammaInteractionCalc::TraceActivityType::ActivityPerCm3:
        trace_postfix = "/cm³";
        break;
      case GammaInteractionCalc::TraceActivityType::ExponentialDistribution:
        trace_postfix = "/m² exp";
        break;
      case GammaInteractionCalc::TraceActivityType::ActivityPerGram:
        trace_postfix = "/g";
        break;
      case GammaInteractionCalc::TraceActivityType::NumTraceActivityType:
        break;
    }//switch( src.traceActivityType )

    activity_json["type"] = GammaInteractionCalc::to_str( src.traceActivityType );
    activity_json["postfix"] = trace_postfix;

    // Display activity (per-unit: Bq/cm³, Bq/g, etc.)
    activity_json["display_bq"] = round_to_sig_figs( src.traceSrcDisplayAct / PhysicalUnits::bq, 6 );
    activity_json["display_ci"] = round_to_sig_figs( src.traceSrcDisplayAct / PhysicalUnits::ci, 6 );
    activity_json["display_str"] = PhysicalUnits::printToBestActivityUnits( src.traceSrcDisplayAct, 4, !use_bq ) + trace_postfix;

    // Total activity in entire shielding volume
    activity_json["total_bq"] = round_to_sig_figs( src.activity / PhysicalUnits::bq, 6 );
    activity_json["total_ci"] = round_to_sig_figs( src.activity / PhysicalUnits::ci, 6 );
    activity_json["total_str"] = PhysicalUnits::printToBestActivityUnits( src.activity, 4, !use_bq );

    activity_json["was_fit"] = src.activityIsFit;

    if( src.activityIsFit )
    {
      activity_json["display_uncertainty_bq"] = round_to_sig_figs( src.traceSrcDisplayActUncertainty / PhysicalUnits::bq, 6 );
      activity_json["display_uncertainty_ci"] = round_to_sig_figs( src.traceSrcDisplayActUncertainty / PhysicalUnits::ci, 6 );
      activity_json["display_uncertainty_str"] = PhysicalUnits::printToBestActivityUnits( src.traceSrcDisplayActUncertainty, 4, !use_bq ) + trace_postfix;

      activity_json["total_uncertainty_bq"] = round_to_sig_figs( src.activityUncertainty / PhysicalUnits::bq, 6 );
      activity_json["total_uncertainty_ci"] = round_to_sig_figs( src.activityUncertainty / PhysicalUnits::ci, 6 );
      activity_json["total_uncertainty_str"] = PhysicalUnits::printToBestActivityUnits( src.activityUncertainty, 4, !use_bq );

      const double display_uncert_percent = 100.0 * src.traceSrcDisplayActUncertainty / src.traceSrcDisplayAct;
      activity_json["uncertainty_percent"] = round_to_sig_figs( display_uncert_percent, 6 );
    }//if( src.activityIsFit )

    // Add nuclide mass
    activity_json["nuclide_mass_grams"] = round_to_sig_figs( src.nuclideMass / PhysicalUnits::gram, 6 );
    activity_json["nuclide_mass_str"] = PhysicalUnits::printToBestMassUnits( src.nuclideMass, 4 );

    return;
  }//if( src.isTraceSource )


  // Handle Self-Attenuating/Intrinsic sources and Point sources
  // Both use the same activity fields, but fit status logic differs

  activity_json["bq"] = src.activity / PhysicalUnits::bq;
  activity_json["ci"] = src.activity / PhysicalUnits::ci;
  activity_json["str"] = PhysicalUnits::printToBestActivityUnits( src.activity, 4, !use_bq );

  // Determine if activity was fit (complex logic for self-atten sources)
  bool activityIsFit = src.activityIsFit;

  if( src.isSelfAttenSource )
  {
    // For self-atten sources, activity is considered fit if:
    // 1. Activity itself was fit, OR
    // 2. Mass fraction was fit (changes activity), OR
    // 3. Any shielding dimension was fit (volume changes, affects total activity)
    activityIsFit |= src.isSelfAttenVariableMassFrac;

    if( shield_details && (src.selfAttenShieldIndex < shield_details->size()) )
    {
      const GammaInteractionCalc::ShieldingDetails &shield = (*shield_details)[src.selfAttenShieldIndex];
      for( unsigned int i = 0; i < shield.m_num_dimensions; ++i )
        activityIsFit |= shield.m_fit_dimension[i];
    }//if( shield_details )
  }//if( src.isSelfAttenSource )

  activity_json["was_fit"] = activityIsFit;

  if( activityIsFit )
  {
    activity_json["uncertainty_bq"] = src.activityUncertainty / PhysicalUnits::bq;
    activity_json["uncertainty_ci"] = src.activityUncertainty / PhysicalUnits::ci;
    activity_json["uncertainty_str"] = PhysicalUnits::printToBestActivityUnits( src.activityUncertainty, 4, !use_bq );

    const double act_uncert_percent = 100.0 * src.activityUncertainty / src.activity;
    activity_json["uncertainty_percent"] = act_uncert_percent;
  }//if( activityIsFit )

  // Add nuclide mass
  activity_json["nuclide_mass_grams"] = src.nuclideMass / PhysicalUnits::gram;
  activity_json["nuclide_mass_str"] = PhysicalUnits::printToBestMassUnits( src.nuclideMass, 4 );
}//add_activity_to_json(...)


/** Add age information to JSON for LLM consumption.
 *
 * @param src Source details from fit results
 * @param age_json JSON object to populate with age fields
 */
void add_age_to_json(
  const GammaInteractionCalc::SourceDetails &src,
  nlohmann::json &age_json
)
{
  age_json["seconds"] = src.age / PhysicalUnits::second;
  age_json["str"] = PhysicalUnits::printToBestTimeUnits( src.age, 4 );
  age_json["was_fit"] = src.ageIsFit;
  age_json["is_settable"] = src.ageIsSettable;
  age_json["is_fittable"] = src.ageIsFittable;

  if( src.ageIsFit )
  {
    age_json["uncertainty_seconds"] = src.ageUncertainty / PhysicalUnits::second;
    age_json["uncertainty_str"] = PhysicalUnits::printToBestTimeUnits( src.ageUncertainty, 4 );
  }//if( src.ageIsFit )

  // The peaks used may only be able to say the age is at least some value
  age_json["is_lower_limit"] = src.ageLowerLimit.has_value();
  if( src.ageLowerLimit )
  {
    const string limit = AgeSensitivity::lower_limit_age_str( *src.ageLowerLimit, false );
    age_json["lower_limit_seconds"] = AgeSensitivity::lower_limit_age_rounded( *src.ageLowerLimit ) / PhysicalUnits::second;
    age_json["lower_limit_str"] = AgeSensitivity::lower_limit_age_str( *src.ageLowerLimit );
    age_json["note"] = "The peaks used can't determine the age past about " + limit
                       + "; the fitted value only shows it is at least " + limit + " old.";
  }//if( src.ageLowerLimit )

  if( src.ageDefiningNuc )
    age_json["defining_nuclide"] = src.ageDefiningNuc->symbol;
}//add_age_to_json(...)


/** Add peak information to JSON for LLM consumption.
 *
 * @param peak Peak details from fit results
 * @param peak_json JSON object to populate with peak fields
 */
void add_peak_info_to_json(
  const GammaInteractionCalc::PeakDetail &peak,
  nlohmann::json &peak_json
)
{
  peak_json["peak_energy_kev"] = peak.energy;
  peak_json["peak_fwhm_kev"] = peak.fwhm;

  peak_json["observed_counts"] = peak.observedCounts;
  peak_json["observed_counts_uncert"] = peak.observedUncert;

  // The rate the fit used - background-subtracted, like observed_counts - and the gross peak rate.
  //  The uncertainty is the counting statistics only (observedUncert may include the DRF's).
  if( peak.liveTime > 0.0 )
  {
    const double live_time = peak.liveTime;
    const double bkg_uncert = (peak.backgroundCounts > 0.0f) ? peak.backgroundCountsUncert : 0.0;
    peak_json["observed_cps"] = LlmTools::compact_rate( peak.observedCounts / live_time );
    peak_json["observed_cps_uncert"] = LlmTools::compact_rate(
                    sqrt( peak.countsUncert*peak.countsUncert + bkg_uncert*bkg_uncert ) / live_time );
    peak_json["gross_cps"] = LlmTools::compact_rate( peak.cps );
  }//if( we know the live time )
  peak_json["predicted_counts"] = peak.expectedCounts;
  peak_json["num_sigma_off"] = peak.numSigmaOff;
  peak_json["observed_over_predicted"] = peak.observedOverExpected;
  peak_json["observed_over_predicted_uncert"] = peak.observedOverExpectedUncert;

  if( peak.backgroundCounts > 0.0f )
  {
    peak_json["background_counts"] = peak.backgroundCounts;
    if( peak.backgroundCountsUncert > 0.0f )
      peak_json["background_counts_uncert"] = peak.backgroundCountsUncert;
  }//if( peak.backgroundCounts > 0.0f )

  if( peak.cascadeCorrApplied )
    peak_json["cascade_summing_multiplier"] = round_to_sig_figs( peak.cascadeNetMult, 5 );

  if( peak.randomSumCorrApplied )
  {
    peak_json["random_summing_multiplier"] = round_to_sig_figs( peak.randomSumLossMult, 5 );
    if( peak.randomSumInCounts > 0.0 )
      peak_json["random_sum_in_counts"] = round_to_sig_figs( peak.randomSumInCounts, 4 );
  }

  if( peak.isSumPeak )
  {
    peak_json["is_sum_peak"] = true;
    peak_json["sum_of_energies_kev"] = { round_to_decimal_places( peak.sumEnergies[0], 2 ),
                                         round_to_decimal_places( peak.sumEnergies[1], 2 ) };
    if( peak.sumCascadeCounts > 0.0 )
      peak_json["cascade_sum_counts"] = round_to_sig_figs( peak.sumCascadeCounts, 4 );
  }//if( peak.isSumPeak )

  // Detector efficiency information
  peak_json["detector_solid_angle"] = peak.detSolidAngle;
  peak_json["detector_intrinsic_eff"] = peak.detIntrinsicEff;
  peak_json["detector_efficiency"] = peak.detEff;

  // Attenuation information
  auto &atten = peak_json["attenuation"];
  atten["total_factor"] = peak.m_totalAttenFactor;
  atten["air_factor"] = peak.m_airAttenFactor;
  atten["shielding_factor"] = peak.m_totalShieldAttenFactor;
  atten["by_shield"] = peak.m_attenuations;  // Array of attenuation by each shield
}//add_peak_info_to_json(...)


/** Add gamma contribution information to JSON for LLM consumption.
 *
 * @param gamma_src Gamma source contribution to peak
 * @param gamma_json JSON object to populate with gamma fields
 */
void add_gamma_contrib_to_json(
  const GammaInteractionCalc::PeakDetailSrc &gamma_src,
  nlohmann::json &gamma_json
)
{
  gamma_json["energy_kev"] = gamma_src.energy;
  gamma_json["branching_ratio"] = gamma_src.br;
  gamma_json["branching_ratio_str"] = SpecUtils::printCompact( gamma_src.br, 5 );

  gamma_json["source_photons_per_sec"] = gamma_src.cpsAtSource;
  gamma_json["source_photons_in_spectrum"] = gamma_src.countsAtSource;
  gamma_json["predicted_counts_contributed"] = gamma_src.modelContribToPeak;

  if( gamma_src.decayCorrection > 0.0 )
  {
    gamma_json["has_decay_correction"] = true;
    gamma_json["decay_correction"] = gamma_src.decayCorrection;
  }else
  {
    gamma_json["has_decay_correction"] = false;
  }
}//add_gamma_contrib_to_json(...)


/** Add shielding information to JSON for LLM consumption.
 *
 * @param shield Shielding details from fit results
 * @param shield_index Index of this shield in the shielding array
 * @param source_details Source details (needed to get activity for trace/self-atten sources), can be nullptr
 * @param use_bq If true, use Becquerel for display; if false, use Curies
 * @param shield_json JSON object to populate with shielding fields
 */
void add_shielding_to_json(
  const GammaInteractionCalc::ShieldingDetails &shield,
  const size_t shield_index,
  const std::vector<GammaInteractionCalc::SourceDetails> * const source_details,
  const bool use_bq,
  nlohmann::json &shield_json
)
{
  shield_json["name"] = shield.m_name;
  shield_json["shielding_number"] = static_cast<int>( shield_index );
  shield_json["is_generic"] = shield.m_is_generic;

  if( !shield.m_is_generic )
  {
    shield_json["chemical_formula"] = shield.m_chemical_formula;
    const double density = shield.m_density * PhysicalUnits::cm3 / PhysicalUnits::g;
    shield_json["density_g_per_cm3"] = density;
    shield_json["density_str"] = SpecUtils::printCompact( density, 5 ) + " g/cm³";
  }//if( !shield.m_is_generic )

  // Thickness/dimension information
  shield_json["thickness_cm"] = shield.m_thickness / PhysicalUnits::cm;
  shield_json["thickness_str"] = PhysicalUnits::printToBestLengthUnits( shield.m_thickness, 3 );

  shield_json["volume_cm3"] = shield.m_volume / PhysicalUnits::cm3;

  // Dimension-specific information based on geometry
  shield_json["num_dimensions"] = static_cast<int>( shield.m_num_dimensions );
  shield_json["geometry"] = GammaInteractionCalc::to_str( shield.m_geometry );

  // The size of the layer, as the tools take it: see length_multiple(...)
  const double * const inner = shield.m_inner_dimensions, * const outer = shield.m_outer_dimensions;
  const bool innermost = ((inner[0] == 0.0) && (inner[1] == 0.0) && (inner[2] == 0.0));
  const double cm_per_len = (innermost ? 2.0 : 1.0) / PhysicalUnits::cm;
  if( shield.m_num_dimensions == 2 )
  {
    shield_json["radius_cm"] = (outer[0] - inner[0]) / PhysicalUnits::cm;
    shield_json["length_cm"] = (outer[1] - inner[1]) * cm_per_len;
  }else if( shield.m_num_dimensions == 3 )
  {
    shield_json["width_cm"] = (outer[0] - inner[0]) * cm_per_len;
    shield_json["height_cm"] = (outer[1] - inner[1]) * cm_per_len;
    shield_json["depth_cm"] = (outer[2] - inner[2]) * cm_per_len;
  }

  // Check if any dimension was fit
  bool any_dim_fit = false;
  for( unsigned int i = 0; i < shield.m_num_dimensions; ++i )
    any_dim_fit |= shield.m_fit_dimension[i];

  shield_json["any_dimension_fit"] = any_dim_fit;

  if( any_dim_fit )
  {
    shield_json["volume_uncert_cm3"] = shield.m_volume_uncert / PhysicalUnits::cm3;
  }//if( any_dim_fit )

  // Trace sources in this shielding
  if( !shield.m_trace_sources.empty() && source_details )
  {
    auto &trace_srcs = shield_json["trace_sources"];
    trace_srcs = json::array();
    for( const auto &trace : shield.m_trace_sources )
    {
      json trace_json;
      trace_json["nuclide"] = trace.m_nuclide ? trace.m_nuclide->symbol : std::string("null");
      trace_json["trace_activity_type"] = GammaInteractionCalc::to_str( trace.m_trace_type );

      // Find corresponding source in source_details to get activity
      for( const auto &src : *source_details )
      {
        if( src.nuclide == trace.m_nuclide && src.isTraceSource && src.selfAttenShieldIndex == shield_index )
        {
          trace_json["total_activity_str"] = PhysicalUnits::printToBestActivityUnits( src.activity, 4, !use_bq );
          trace_json["display_activity_str"] = PhysicalUnits::printToBestActivityUnits( src.traceSrcDisplayAct, 4, !use_bq );
          trace_json["nuclide_mass_str"] = PhysicalUnits::printToBestMassUnits( src.nuclideMass, 4 );
          break;
        }//if( matching trace source )
      }//for( loop over source_details )

      if( trace.m_is_exp_dist )
      {
        trace_json["is_exponential_distribution"] = true;
        trace_json["relaxation_length_cm"] = trace.m_relaxation_length / PhysicalUnits::cm;
      }//if( trace.m_is_exp_dist )
      trace_srcs.push_back( trace_json );
    }//for( trace sources )
  }//if( trace sources )

  // Self-attenuating sources in this shielding
  if( !shield.m_mass_fractions.empty() && source_details )
  {
    auto &self_atten_srcs = shield_json["self_atten_sources"];
    self_atten_srcs = json::array();
    for( const auto &comp : shield.m_mass_fractions )
    {
      json comp_json;
      comp_json["nuclide"] = comp.m_nuclide ? comp.m_nuclide->symbol : std::string("null");
      comp_json["mass_fraction"] = comp.m_mass_frac;
      comp_json["mass_fraction_percent"] = comp.m_mass_frac * 100.0;
      comp_json["is_fit"] = comp.m_is_fit;
      if( comp.m_is_fit )
      {
        comp_json["mass_fraction_uncert"] = comp.m_mass_frac_uncert;
        comp_json["mass_fraction_uncert_percent"] = comp.m_mass_frac_uncert * 100.0;
      }//if( is_fit )

      // Find corresponding source in source_details to get activity and mass
      for( const auto &src : *source_details )
      {
        if( src.nuclide == comp.m_nuclide && src.isSelfAttenSource && src.selfAttenShieldIndex == shield_index )
        {
          comp_json["total_activity_str"] = PhysicalUnits::printToBestActivityUnits( src.activity, 4, !use_bq );
          comp_json["nuclide_mass_str"] = PhysicalUnits::printToBestMassUnits( src.nuclideMass, 4 );
          break;
        }//if( matching self-atten source )
      }//for( loop over source_details )

      self_atten_srcs.push_back( comp_json );
    }//for( mass fractions )
  }//if( mass fractions )
}//add_shielding_to_json(...)


/** Add fit configuration information to JSON for LLM consumption.
 *
 * @param results Fit results containing configuration
 * @param drf Detector response function
 * @param config_json JSON object to populate with configuration fields
 */
void add_fit_config_to_json(
  const ShieldingSourceFitCalc::ModelFitResults &results,
  const std::shared_ptr<const DetectorPeakResponse> &drf,
  nlohmann::json &config_json
)
{
  const bool fixedGeom = (drf && drf->isFixedGeometry());
  config_json["fixed_geometry_detector"] = fixedGeom;

  if( !fixedGeom )
  {
    config_json["distance_cm"] = results.distance / PhysicalUnits::cm;
    config_json["distance_str"] = PhysicalUnits::printToBestLengthUnits( results.distance, 3 );
    config_json["geometry"] = GammaInteractionCalc::to_str( results.geometry );
  }else
  {
    std::string geom_desc;
    switch( drf->geometryType() )
    {
      case DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic:
      case DetectorPeakResponse::EffGeometryType::FarFieldAbsolute:
        assert( 0 );
        break;
      case DetectorPeakResponse::EffGeometryType::FixedGeomTotalAct:
        geom_desc = "total activity";
        break;
      case DetectorPeakResponse::EffGeometryType::FixedGeomActPerCm2:
        geom_desc = "activity per square centimeter";
        break;
      case DetectorPeakResponse::EffGeometryType::FixedGeomActPerM2:
        geom_desc = "activity per square meter";
        break;
      case DetectorPeakResponse::EffGeometryType::FixedGeomActPerGram:
        geom_desc = "activity per gram";
        break;
    }//switch( drf->geometryType() )

    config_json["fixed_geometry_type"] = geom_desc;
  }//if( !fixedGeom ) / else

  // Fit options
  auto &fit_options = config_json["fit_options"];
  fit_options["interference_correction"] = results.options.multiple_nucs_contribute_to_peaks;
  fit_options["attenuate_for_air"] = (results.options.attenuate_for_air && !fixedGeom);
  fit_options["decay_during_measurement"] = results.options.account_for_decay_during_meas;
  fit_options["photopeak_cluster_sigma"] = results.options.photopeak_cluster_sigma;
  fit_options["background_peak_subtract"] = results.options.background_peak_subtract;
  fit_options["element_nuclides_same_age"] = results.options.same_age_isotopes;

  fit_options["drf_uncert_method"] = ShieldingSourceFitCalc::drfUncertMethodName( results.options.drf_uncert_method );
  fit_options["include_assumed_drf_uncert"] = results.options.drf_uncert_include_assumed;
  fit_options["correct_for_cascade_summing"] = results.options.correct_for_cascade_summing;
  fit_options["correct_for_random_summing"] = results.options.random_sum.enabled;

  // What detector-efficiency uncertainty the fit actually used - "None", "Stated", "GeometryModelOnly",
  //  or "IncludesAssumed" - so it is plain whether the activity uncertainties include one.
  fit_options["drf_uncert_used"] = ShieldingSourceFitCalc::drfUncertUsedName( results.drf_uncert_used );
}//add_fit_config_to_json(...)


/** Comprehensive helper function to format ModelFitResults into JSON for LLM consumption.
 * This function uses the rich SourceDetails, PeakDetail, ShieldingDetails, and PeakResultPlotInfo
 * structures instead of the simpler SourceFitDef data.
 *
 * @param fit_results Pointer to ModelFitResults (can be null)
 * @param drf Detector response function (for geometry type)
 * @param use_bq If true, use Becquerel for display; if false, use Curies
 * @return JSON object with comprehensive fit results, or empty object if fit_results is null
 */
nlohmann::json fit_results_to_comprehensive_json(
  const std::shared_ptr<ShieldingSourceFitCalc::ModelFitResults> &fit_results,
  const std::shared_ptr<const DetectorPeakResponse> &drf,
  const bool use_bq
)
{
  json result;

  if( !fit_results )
    return result;

  // 1. Fit quality metrics
  auto &fit_quality = result["fit_quality"];
  fit_quality["chi2"] = fit_results->chi2;
  fit_quality["dof"] = fit_results->numDOF;
  fit_quality["chi2_per_dof"] = (fit_results->numDOF > 0)
                                  ? (fit_results->chi2 / fit_results->numDOF)
                                  : 0.0;
  fit_quality["num_peaks_used"] = fit_results->foreground_peaks.size();
  fit_quality["num_fcn_calls"] = fit_results->num_fcn_calls;

  // 2. Fit configuration
  add_fit_config_to_json( *fit_results, drf, result["fit_configuration"] );

  // Anything that qualifies the fit (efficiency outside the detector's validated range, etc.).
  if( !fit_results->warnings.empty() )
    result["warnings"] = fit_results->warnings;
  if( !fit_results->errormsgs.empty() )
    result["errors"] = fit_results->errormsgs;

  // 3. Sources (using SourceDetails, not SourceFitDef)
  if( fit_results->source_calc_details )
  {
    result["sources"] = json::array();

    for( const auto &src : *fit_results->source_calc_details )
    {
      json src_json;

      src_json["nuclide"] = src.nuclide->symbol;
      src_json["half_life_str"] = PhysicalUnits::printToBestTimeUnits( src.nuclide->halfLife, 5 );

      // Determine source type
      if( src.isTraceSource )
        src_json["source_type"] = "Trace";
      else if( src.isSelfAttenSource )
        src_json["source_type"] = "SelfAttenuating";
      else
        src_json["source_type"] = "Point";

      // Add activity
      add_activity_to_json( src, use_bq, fit_results->shield_calc_details.get(), src_json["activity"] );

      // Add age
      add_age_to_json( src, src_json["age"] );

      // Add type-specific details
      if( src.isTraceSource || src.isSelfAttenSource )
      {
        src_json["shielding_name"] = src.selfAttenShieldName;
        src_json["shielding_index"] = static_cast<int>( src.selfAttenShieldIndex );

        if( src.isTraceSource )
        {
          auto &trace_details = src_json["trace_details"];
          trace_details["trace_activity_type"] = GammaInteractionCalc::to_str( src.traceActivityType );

          if( src.traceActivityType == GammaInteractionCalc::TraceActivityType::ExponentialDistribution )
          {
            trace_details["relaxation_length_cm"] = src.traceRelaxationLength / PhysicalUnits::cm;
            trace_details["relaxation_length_str"] = PhysicalUnits::printToBestLengthUnits( src.traceRelaxationLength, 4 );
          }//if( ExponentialDistribution )
        }//if( isTraceSource )

        if( src.isSelfAttenSource )
        {
          auto &self_atten = src_json["self_atten_details"];
          self_atten["mass_fraction"] = src.selfAttenMassFrac;
          self_atten["mass_fraction_percent"] = src.selfAttenMassFrac * 100.0;
          self_atten["mass_fraction_percent_str"] = SpecUtils::printCompact( 100.0 * src.selfAttenMassFrac, 5 ) + "%";
          self_atten["mass_fraction_was_fit"] = src.isSelfAttenVariableMassFrac;

          if( src.isSelfAttenVariableMassFrac )
          {
            self_atten["mass_fraction_uncert"] = src.selfAttenMassFracUncertainty;
            self_atten["mass_fraction_uncert_percent"] = src.selfAttenMassFracUncertainty * 100.0;
          }//if( mass fraction was fit )

        }//if( isSelfAttenSource )
      }//if( Trace or SelfAtten )

      // Add peaks this source contributes to
      if( fit_results->peak_calc_details )
      {
        src_json["peaks_this_source_contributes_to"] = json::array();

        for( const auto &peak : *fit_results->peak_calc_details )
        {
          // Check if this source contributes to this peak
          bool contributes = false;
          for( const auto &peak_src : peak.m_sources )
          {
            if( peak_src.nuclide == src.nuclide )
            {
              contributes = true;
              break;
            }//if( this source contributes )
          }//for( peak sources )

          if( !contributes )
            continue;

          json peak_json;
          add_peak_info_to_json( peak, peak_json );

          // Add gamma contributions from this source
          peak_json["gammas_from_this_source"] = json::array();
          for( const auto &peak_src : peak.m_sources )
          {
            if( peak_src.nuclide == src.nuclide )
            {
              json gamma_json;
              add_gamma_contrib_to_json( peak_src, gamma_json );
              peak_json["gammas_from_this_source"].push_back( gamma_json );
            }//if( from this source )
          }//for( gamma contributions )

          src_json["peaks_this_source_contributes_to"].push_back( peak_json );
        }//for( peaks )
      }//if( peak_calc_details )

      result["sources"].push_back( src_json );
    }//for( sources )
  }//if( source_calc_details )

  // The random-summing correction, when that option is used.
  if( fit_results->random_sum.has_value() )
  {
    const ShieldingSourceFitCalc::RandomSumResults &rs = *fit_results->random_sum;
    const double us = 1.0E-6 * PhysicalUnits::second;
    json &rs_json = result["random_summing"];
    rs_json["resolving_time_us"] = round_to_sig_figs( rs.resolving_time / us, 4 );
    if( rs.time_was_fit )
      rs_json["resolving_time_uncert_us"] = round_to_sig_figs( rs.resolving_time_uncert / us, 3 );
    rs_json["resolving_time_was_fit"] = rs.time_was_fit;
    rs_json["total_count_rate_cps"] = round_to_sig_figs( rs.total_rate * PhysicalUnits::second, 5 );
    rs_json["loss_percent"] = round_to_sig_figs( 100.0*rs.loss_fraction, 3 );
    rs_json["description"] = "Every peak keeps exp(-2 tau n) of its counts (tau the resolving time, n the"
                             " true pulse rate, a little above the recorded rate at high rates); random sums"
                             " of the peaks' photons are added to the peaks they fall on.";
    rs_json["sum_peaks"] = json::array();
    for( const ShieldingSourceFitCalc::RandomSumResults::SumPeak &sp : rs.sum_peaks )
    {
      json sp_json;
      sp_json["energy_kev"] = round_to_decimal_places( sp.mean, 2 );
      sp_json["sum_of_kev"] = { round_to_decimal_places( sp.energies[0], 2 ), round_to_decimal_places( sp.energies[1], 2 ) };
      if( !sp.label.empty() )
        sp_json["label"] = sp.label;
      sp_json["observed_counts"] = round_to_sig_figs( sp.observed_counts, 5 );
      sp_json["predicted_counts"] = round_to_sig_figs( sp.expected_counts, 5 );
      sp_json["random_counts"] = round_to_sig_figs( sp.random_counts, 4 );
      if( sp.cascade_counts > 0.0 )
        sp_json["cascade_counts"] = round_to_sig_figs( sp.cascade_counts, 4 );
      if( sp.line_counts > 0.0 )
        sp_json["line_counts"] = round_to_sig_figs( sp.line_counts, 4 );
      sp_json["num_sigma_off"] = round_to_sig_figs( sp.num_sigma_off, 3 );
      if( sp.implied_resolving_time >= 0.0 )
        sp_json["implied_resolving_time_us"] = round_to_sig_figs( sp.implied_resolving_time / us, 3 );
      rs_json["sum_peaks"].push_back( sp_json );
    }//for( loop over sum peaks )
    if( !rs.notes.empty() )
      rs_json["notes"] = rs.notes;
  }//if( fit_results->random_sum.has_value() )

  // Activities at the "Back decay" reference time, when that option is used.
  if( fit_results->back_decay.has_value() && fit_results->options.back_decay.enabled )
  {
    const ShieldingSourceFitCalc::BackDecayResults &bd = *fit_results->back_decay;
    json &bd_json = result["back_decay"];

    if( !bd.error.empty() )
    {
      bd_json["error"] = bd.error;
    }else
    {
      const double dt = bd.time_before_meas;
      // (Omitted when not known - e.g., a duration with a spectrum that has no valid start time.)
      const string ref_str = ShieldingSourceFitCalc::back_decay_time_str( bd.ref_time );
      const string meas_str = ShieldingSourceFitCalc::back_decay_time_str( bd.meas_start );
      if( !ref_str.empty() )
        bd_json["reference_time"] = ref_str;
      if( !meas_str.empty() )
        bd_json["measurement_start"] = meas_str;
      bd_json["time_before_measurement_s"] = round_to_sig_figs( dt / PhysicalUnits::second, 8 );
      bd_json["time_before_measurement_str"] = PhysicalUnits::printToBestTimeUnits( fabs(dt), 4 )
                                               + ((dt < 0.0) ? " after" : " before") + " measurement start";
      bd_json["description"] = "Each source's own activity at the reference time (excluding in-growth"
                               " from other fitted sources, as for the fit activities).";
      if( !bd.warnings.empty() )
        bd_json["warnings"] = bd.warnings;

      bd_json["sources"] = json::array();
      for( const ShieldingSourceFitCalc::BackDecaySourceResult &src : bd.sources )
      {
        json src_json;
        src_json["nuclide"] = src.nuclide ? src.nuclide->symbol : string("?");
        src_json["status"] = ShieldingSourceFitCalc::backDecayStatusName( src.status );
        src_json["half_lives"] = round_to_sig_figs( src.half_lives, 5 );
        if( src.status == ShieldingSourceFitCalc::BackDecayStatus::Ok )
        {
          src_json["activity_bq"] = round_to_sig_figs( src.activity / PhysicalUnits::bq, 6 );
          src_json["activity_str"] = string( (src.activity < 0.0) ? "-" : "" )
                              + PhysicalUnits::printToBestActivityUnits( fabs(src.activity), 4, !use_bq );
          if( src.activity_uncertainty.has_value() )
          {
            src_json["uncertainty_bq"] = round_to_sig_figs( *src.activity_uncertainty / PhysicalUnits::bq, 4 );
            src_json["uncertainty_str"] = PhysicalUnits::printToBestActivityUnits( *src.activity_uncertainty, 4, !use_bq );
          }
        }//if( determined )
        if( src.has_fitted_ancestor )
          src_json["fed_by_fitted_source"] = true;
        if( !src.note.empty() )
          src_json["note"] = src.note;
        bd_json["sources"].push_back( src_json );
      }//for( bd.sources )
    }//if( error ) / else
  }//if( back-decay used )

  // 4. Shielding
  if( fit_results->shield_calc_details )
  {
    auto &shielding = result["shielding"];
    shielding["geometry"] = GammaInteractionCalc::to_str( fit_results->geometry );
    shielding["num_shieldings"] = static_cast<int>( fit_results->shield_calc_details->size() );

    // Dimension meanings based on geometry
    switch( fit_results->geometry )
    {
      case GammaInteractionCalc::GeometryType::Spherical:
        shielding["dimension_meanings"] = json::array({"Radius"});
        shielding["num_dimensions"] = 1;
        break;
      case GammaInteractionCalc::GeometryType::CylinderEndOn:
      case GammaInteractionCalc::GeometryType::CylinderSideOn:
        shielding["dimension_meanings"] = json::array({"Radius", "Length"});
        shielding["num_dimensions"] = 2;
        break;
      case GammaInteractionCalc::GeometryType::Rectangular:
        shielding["dimension_meanings"] = json::array({"Width", "Height", "Depth"});
        shielding["num_dimensions"] = 3;
        break;
      default:
        break;
    }//switch( geometry )

    shielding["shields"] = json::array();
    bool any_fit = false;

    for( size_t i = 0; i < fit_results->shield_calc_details->size(); ++i )
    {
      const auto &shield = (*fit_results->shield_calc_details)[i];
      json shield_json;

      add_shielding_to_json( shield, i, fit_results->source_calc_details.get(), use_bq, shield_json );

      // Check if any dimension was fit
      for( unsigned int d = 0; d < shield.m_num_dimensions; ++d )
        any_fit |= shield.m_fit_dimension[d];

      shielding["shields"].push_back( shield_json );
    }//for( shields )

    shielding["any_shielding_fit"] = any_fit;
  }//if( shield_calc_details )

  // 5. Peak comparison (solution_to_peak_comparison as requested)
  if( fit_results->peak_comparisons )
  {
    result["solution_to_peak_comparison"] = json::array();

    for( const auto &comp : *fit_results->peak_comparisons )
    {
      json comp_json;
      comp_json["energy_kev"] = comp.energy;
      comp_json["num_sigma_off"] = comp.numSigmaOff;
      comp_json["observed_over_predicted"] = comp.observedOverExpected;
      comp_json["observed_over_predicted_uncert"] = comp.observedOverExpectedUncert;

      result["solution_to_peak_comparison"].push_back( comp_json );
    }//for( peak comparisons )
  }//if( peak_comparisons )

  // 6. Pull-trend / atomic-number diagnostic.
  //   Whether changing the shielding amount (or adding shielding), or its effective atomic number
  //   (AN), explains the per-peak residuals significantly better than the fit model (profile
  //   likelihood-ratio tests).  We ALWAYS report an AN-consistency status, distinguishing "the data
  //   could not resolve AN" (not_determinable) from "AN is consistent with the data".  See
  //   ShieldSourcePullTrend.h.
  {
    using namespace ShieldSourcePullTrend;

    json &trend_json = result["pull_trend_diagnostic"];
    const std::shared_ptr<const TrendResult> &trend = fit_results->pull_trend;

    if( !trend )
    {
      // Diagnostic could not run (degenerate fit, no shielding in the model, or it threw).
      trend_json["available"] = false;
      trend_json["atomic_number_status"] = "not_determinable";
      trend_json["atomic_number_status_explanation"]
        = "The pull-trend diagnostic could not be run for this fit, so whether the shielding's"
          " effective atomic number is consistent with the data cannot be judged.";
    }else
    {
      trend_json["available"] = true;

      // Atomic-number consistency status - always present.  There is no dedicated "consistent"
      // conclusion enum; consistency is inferred from "the data could resolve an AN error, yet
      // none was found".  A null result with low discrimination power is inconclusive, NOT
      // confirmation the AN is correct.
      const char *an_status = "not_determinable";
      const char *an_explanation = nullptr;
      switch( trend->conclusion )
      {
        case TrendConclusion::AtomicNumberTooLow:
          an_status = "too_low";
          an_explanation = "Peak residuals indicate the shielding's effective atomic number is"
                           " likely too low (modeled material is lighter than the true shielding).";
          break;

        case TrendConclusion::AtomicNumberTooHigh:
          an_status = "too_high";
          an_explanation = "Peak residuals indicate the shielding's effective atomic number is"
                           " likely too high (modeled material is heavier than the true shielding).";
          break;

        case TrendConclusion::ShieldingAmountTooLow:
        case TrendConclusion::ShieldingAmountTooHigh:
        case TrendConclusion::OtherModelInconsistency:
        case TrendConclusion::ModelLacksShielding:
          // A different model problem dominates the residuals; until it is fixed, the absence of
          //  an atomic-number signature says nothing about whether the AN is right.
          an_status = "not_determinable";
          an_explanation = "The peak residuals show a different model problem (see 'conclusion');"
                           " the shielding's effective atomic number cannot be judged until that is"
                           " resolved.";
          break;

        case TrendConclusion::NoConclusion:
          if( trend->anDiscriminable )
          {
            an_status = "consistent";
            an_explanation = "The data could resolve an effective-atomic-number error of this size,"
                             " and none was seen, so the shielding's effective atomic number is"
                             " consistent with the data.";
          }else
          {
            an_status = "not_determinable";
            an_explanation = "The data do not have the power to resolve the shielding's effective"
                             " atomic number, so AN consistency cannot be judged (a null result"
                             " here is inconclusive, not confirmation the AN is correct).";
          }
          break;
      }//switch( trend->conclusion )

      trend_json["atomic_number_status"] = an_status;
      trend_json["atomic_number_status_explanation"] = an_explanation;
      trend_json["data_can_resolve_atomic_number"] = trend->anDiscriminable;
      trend_json["atomic_number_discrimination_power"] = trend->anDiscriminationT;

      // Broader trend conclusion (shielding amount / other), from the same TrendResult.
      const char *conclusion_str = "none";
      switch( trend->conclusion )
      {
        case TrendConclusion::NoConclusion:            conclusion_str = "none";                       break;
        case TrendConclusion::ShieldingAmountTooLow:   conclusion_str = "shielding_amount_too_low";   break;
        case TrendConclusion::ShieldingAmountTooHigh:  conclusion_str = "shielding_amount_too_high";  break;
        case TrendConclusion::AtomicNumberTooLow:      conclusion_str = "atomic_number_too_low";      break;
        case TrendConclusion::AtomicNumberTooHigh:     conclusion_str = "atomic_number_too_high";     break;
        case TrendConclusion::OtherModelInconsistency: conclusion_str = "other_model_inconsistency";  break;
        case TrendConclusion::ModelLacksShielding:     conclusion_str = "model_lacks_shielding";      break;
      }//switch( trend->conclusion )

      trend_json["conclusion"] = conclusion_str;

      if( trend->conclusion != TrendConclusion::NoConclusion )
      {
        const char *confidence_str = "weak";
        switch( trend->confidence )
        {
          case TrendConfidence::Tentative: confidence_str = "tentative"; break;
          case TrendConfidence::Weak:      confidence_str = "weak";      break;
          case TrendConfidence::Moderate:  confidence_str = "moderate";  break;
          case TrendConfidence::Strong:    confidence_str = "strong";    break;
        }//switch( trend->confidence )

        trend_json["conclusion_confidence"] = confidence_str;

        const std::string conclusion_msg = conclusion_report_text( *trend );
        if( !conclusion_msg.empty() )
          trend_json["conclusion_message"] = conclusion_msg;
      }//if( a conclusion was reached )

      // Shielding estimate behind the call (amount and "lacks shielding" conclusions: best-fit total
      //  areal density; atomic-number conclusions: the favored effective Z and its areal density).
      if( trend->suggestedArealDensity > 0.0 )
        trend_json["suggested_areal_density_g_cm2"]
                   = trend->suggestedArealDensity / (PhysicalUnits::g / PhysicalUnits::cm2);
      if( (trend->suggestedAtomicNumber > 0.0) && trend->suggestedAtomicNumberResolved )
        trend_json["suggested_atomic_number"] = trend->suggestedAtomicNumber;
      trend_json["model_has_shielding"] = trend->modelHasShielding;
      trend_json["tests_run"] = trend->testsRun;
      if( trend->possibleCascadeSumming )
        trend_json["possible_cascade_summing"] = true;

      // Supporting statistics, for transparency into the call: likelihood-ratio significances
      //  (sigma; amount > 0 = wants more shielding, atomic_number > 0 = wants higher Z, other = smooth
      //  residual trend beyond those), and the descriptive trend-curve fit.
      trend_json["amount_sigma"] = trend->amountT;
      trend_json["atomic_number_sigma"] = trend->atomicNumberT;
      trend_json["other_trend_sigma"] = trend->otherT;
      trend_json["residual_scale"] = trend->residualScale;
      trend_json["num_peaks_tested"] = static_cast<int>( trend->numPeaksTested );
      trend_json["curve_slope_t"] = trend->slopeT;
      trend_json["curve_curvature_t"] = trend->curvatureT;
      trend_json["curve_reduced_chi2"] = trend->redChi2;
    }//if( !trend ) / else
  }//end pull-trend / atomic-number diagnostic

  return result;
}//fit_results_to_comprehensive_json(...)


/** Shortens the result of an activity fit to what is needed to judge and report it, unless the caller
 asked for `"detail": "full"`.

 For a many-line source, the entry of each peak under each source is nearly all of a full result (some
 30 kB); here they become a table with one row per peak, and fields given twice are given once.
 */
void apply_result_detail( const nlohmann::json &params, nlohmann::json &result )
{
  const string detail = (params.is_object() && params.contains( "detail" ) && params["detail"].is_string())
                        ? params["detail"].get<string>() : string( "compact" );
  if( (detail == "full") || !result.contains( "sources" ) || !result["sources"].is_array() )
    return;

  const bool multiple_sources = (result["sources"].size() > 1);

  json columns = json::array( { "energy_kev", "observed_counts", "observed_cps", "observed_over_predicted",
                                "observed_over_predicted_uncert", "num_sigma_off", "detector_efficiency",
                                "air_transmission", "shielding_transmission" } );
  if( multiple_sources )
    columns.push_back( "sources" );

  map<double,json> peak_rows;  //by energy
  for( json &source : result["sources"] )
  {
    if( !source.contains( "peaks_this_source_contributes_to" ) )
      continue;

    for( const json &peak : source["peaks_this_source_contributes_to"] )
    {
      const double energy = peak["peak_energy_kev"].get<double>();
      const map<double,json>::iterator pos = peak_rows.find( energy );
      if( pos != end(peak_rows) )
      {
        if( multiple_sources )
          pos->second.back() = pos->second.back().get<string>() + "," + source["nuclide"].get<string>();
        continue;
      }

      json row = json::array( { round_to_decimal_places( energy, 2 ), round_to_sig_figs( peak["observed_counts"], 5 ),
                                peak.contains("observed_cps") ? peak["observed_cps"] : json(),
                                round_to_sig_figs( peak["observed_over_predicted"], 4 ),
                                round_to_sig_figs( peak["observed_over_predicted_uncert"], 2 ),
                                round_to_decimal_places( peak["num_sigma_off"], 2 ),
                                round_to_sig_figs( peak["detector_efficiency"], 4 ),
                                round_to_sig_figs( peak["attenuation"]["air_factor"], 4 ),
                                round_to_sig_figs( peak["attenuation"]["shielding_factor"], 4 ) } );
      if( multiple_sources )
        row.push_back( source["nuclide"] );
      peak_rows[energy] = std::move( row );
    }//for( const json &peak : source["peaks_this_source_contributes_to"] )

    source.erase( "peaks_this_source_contributes_to" );

    // Activities as text in both units, since converting them is where an LLM slips by a factor of 1000
    if( source.contains( "activity" ) && source["activity"].is_object() )
    {
      json &activity = source["activity"];
      const auto both_units = [&activity]( const char * const bq_key, const char * const str_key ){
        if( !activity.contains( bq_key ) || !activity[bq_key].is_number() )
          return;
        const double value = activity[bq_key].get<double>() * PhysicalUnits::bq;
        activity[str_key] = PhysicalUnits::printToBestActivityUnits( value, 4, false )
                            + " (" + PhysicalUnits::printToBestActivityUnits( value, 4, true ) + ")";
      };
      both_units( "bq", "str" );
      both_units( "uncertainty_bq", "uncertainty_str" );
      for( const char * const key : { "bq", "ci", "uncertainty_bq", "uncertainty_ci", "nuclide_mass_grams" } )
        activity.erase( key );
    }//if( source has an activity )
  }//for( json &source : result["sources"] )

  json rows = json::array();
  for( auto &energy_row : peak_rows )
    rows.push_back( std::move( energy_row.second ) );

  result["solution_to_peak_comparison"] = json{ {"columns", std::move(columns)}, {"rows", std::move(rows)} };
  result.erase( "fit_quality" );  //same values as the top-level fields
}//void apply_result_detail( const json &params, json &result )


nlohmann::json executeActivityFit(
  const nlohmann::json& params,
  InterSpec* interspec
)
{
  if( !interspec )
    throw runtime_error( "InterSpec instance required for activity_fit" );

  json result;
  result["status"] = "failed";

  // The fit uses the peaks marked for it, and the setup of the tool, so do not quietly fit something else than was asked for.
  if( params.contains( "peak_energies" ) )
    throw runtime_error( "activity_fit uses the peaks marked for fitting, and does not take 'peak_energies';"
                         " choose them with mark_peaks_for_activity_fit, or use activity_fit_one_off." );
  for( const char * const name : { "distance", "geometry", "shielding", "sources", "options" } )
  {
    if( is_given( params, name ) )
      throw runtime_error( "activity_fit uses the setup of the Activity/Shielding Fit tool, and does not take '" + string(name)
                           + "'; change it with modify_shielding_source_config, or use activity_fit_one_off." );
  }

  // Opens the tool, if not already open
  ShieldingSourceDisplay *display = interspec->shieldingSourceFit( true );

  if( !display )
    throw runtime_error( "The Activity/Shielding fit tool could not be opened; use 'activity_fit_one_off' instead." );

  // TODO: Apply any parameter overrides from params (distance, add shielding, etc.)
  // For now, just trigger the fit with existing configuration

  // An age the peaks can not determine is not offered to be fit in the window, so the fit does not mention it.  The assistant can
  //  still have asked for it.  (The fit replaces the sources, so look at them before.)
  vector<string> age_warnings;
  const SourceFitModel * const source_model = display->sourceFitModel();
  for( int row = 0; row < source_model->numNuclides(); ++row )
  {
    const ShieldingSourceFitCalc::SourceFitDef &src = source_model->underlyingData()[row];
    if( src.fitAge && (ShieldingSourceFitCalc::age_definer( src ) == src.nuclide) && !source_model->fitAge( row ) )
      age_warnings.push_back( "The age of " + src.nuclide->symbol + " was not fit, as the peaks used can not determine it; see its"
                              " 'age_fit_status' from get_shielding_source_config." );
  }

  // Trigger the fit - doModelFit returns results when fit completes, or null if it could not be started
  std::shared_ptr<ShieldingSourceFitCalc::ModelFitResults> fit_results = display->doModelFit( false, false );

  result["success"] = true;
  result["gui_displayed"] = true;

  if( !fit_results )
  {
    set_fit_failed( result, { display->fitMessage().toUTF8() } );
  }else if( fit_results->successful != ShieldingSourceFitCalc::ModelFitResults::FitStatus::Final )
  {
    set_fit_failed( result, fit_results->errormsgs );
  }else
  {
    result["status"] = "success";  // was initialized to "failed" above; the fit completed
    result["message"] = "Activity/Shielding fit completed successfully in GUI.";

    // Get detector from foreground spectrum (may be nullptr)
    std::shared_ptr<SpecMeas> meas = interspec->measurment( SpecUtils::SpectrumType::Foreground );
    std::shared_ptr<const DetectorPeakResponse> detector = meas ? meas->detector() : nullptr;

    // Get user preference for Bq vs Ci
    const bool use_bq = UserPreferences::preferenceValue<bool>( "DisplayBecquerel", interspec );

    // Format the results using the comprehensive JSON function
    const json formatted_results = fit_results_to_comprehensive_json( fit_results, detector, use_bq );

    // Merge all of the formatted results into our result object
    result.update( formatted_results );
    for( const string &warning : age_warnings )
      result["warnings"].push_back( warning );

    // Keep legacy fields for backward compatibility
    result["chi2"] = formatted_results["fit_quality"]["chi2"];
    result["dof"] = formatted_results["fit_quality"]["dof"];
    result["chi2_per_dof"] = formatted_results["fit_quality"]["chi2_per_dof"];
    result["num_peaks_used"] = formatted_results["fit_quality"]["num_peaks_used"];

    // Add visual content for display in LlmInteractionDisplay (not sent to LLM)
    try
    {
      json visuals = json::array();

      // Chi-squared / multiplier plot
      {
        json chiVis;
        chiVis["type"] = "chi_squared_plot";
        chiVis["title"] = "Fit Quality";
        chiVis["description"] = "Chi-squared residuals and observed/expected multiplier vs energy";
        chiVis["data"] = json::parse( ShieldingSourceFitPlot::jsonForData( *fit_results ) );
        chiVis["heightPx"] = 185;
        chiVis["widthPx"] = 250;
        visuals.push_back( std::move( chiVis ) );
      }

      // Shielding diagram
      {
        const vector<ShieldingSourceFitCalc::ShieldingInfo> shieldings(
          fit_results->final_shieldings.begin(), fit_results->final_shieldings.end() );

        const double det_diam = detector ? detector->detectorDiameter() : 50.0 * PhysicalUnits::mm;

        const string diagJson = createShieldingDiagramJson(
          shieldings, fit_results->fit_src_info, fit_results->geometry,
          fit_results->distance, det_diam );

        if( !diagJson.empty() )
        {
          json diagVis;
          diagVis["type"] = "shielding_diagram_2d";
          diagVis["title"] = "Shielding Geometry";
          diagVis["data"] = json::parse( diagJson );
          diagVis["heightPx"] = 300;
          visuals.push_back( std::move( diagVis ) );
        }
      }

      if( !visuals.empty() )
        result["_visuals"] = std::move( visuals );
    }catch( std::exception &e )
    {
      cerr << "Error creating visual content for activity_fit: " << e.what() << endl;
    }
  }//if( the fit failed ) / else

  apply_result_detail( params, result );

  return result;
}//executeActivityFit(...)


nlohmann::json executeActivityFitOneOff(
  const nlohmann::json& params,
  InterSpec* interspec
)
{
  if( !interspec )
    throw runtime_error( "InterSpec instance required for activity_fit_one_off" );

  json result;
  result["status"] = "failed";

  // Build ShieldSourceInput and fit directly
  // Get foreground measurement
  std::shared_ptr<const SpecUtils::Measurement> foreground = interspec->displayedHistogram( SpecUtils::SpectrumType::Foreground );
  if( !foreground )
    throw runtime_error( "No foreground spectrum loaded" );

  std::shared_ptr<SpecMeas> meas = interspec->measurment( SpecUtils::SpectrumType::Foreground );
  if( !meas )
    throw runtime_error( "No foreground SpecMeas available" );

  const std::set<int> &sample_nums = interspec->displayedSamples( SpecUtils::SpectrumType::Foreground );

  // Get background if available
  std::shared_ptr<const SpecUtils::Measurement> background = interspec->displayedHistogram( SpecUtils::SpectrumType::Background );
  std::shared_ptr<const std::deque<std::shared_ptr<const PeakDef>>> background_peaks;
  if( background )
  {
    std::shared_ptr<SpecMeas> back_meas = interspec->measurment( SpecUtils::SpectrumType::Background );
    if( back_meas )
    {
      const std::set<int> &back_samples = interspec->displayedSamples( SpecUtils::SpectrumType::Background );
      background_peaks = back_meas->peaks( back_samples );
    }
  }

  // Get detector response function
  std::shared_ptr<const DetectorPeakResponse> detector = meas->detector();
  if( !detector || !detector->isValid() )
    throw runtime_error( "No valid detector efficiency function loaded. Please load one before fitting: an activity or"
                         " shielding fit needs the detector's own DRF (a stand-in DRF is not used for it)." );

  // Get peaks
  std::shared_ptr<const std::deque<std::shared_ptr<const PeakDef>>> all_peaks = meas->peaks( sample_nums );
  if( !all_peaks || all_peaks->empty() )
    throw runtime_error( "No peaks available for fitting" );

  json opts = json::object();
  for( const json &given : get_object_array( params, "options" ) )
    opts.update( given );
  LlmTools::check_fields( opts, { "multiple_nucs_contribute_to_peaks", "attenuate_for_air", "account_for_decay_during_meas",
                                  "photopeak_cluster_sigma", "background_peak_subtract", "same_age_isotopes",
                                  "correct_for_cascade_summing", "correct_for_random_summing", "fit_random_sum_time",
                                  "random_sum_time_us" }, "options" );

  // Filter peaks to use for fitting
  std::deque<std::shared_ptr<const PeakDef>> fitting_peaks;

  // When correcting for random summing, sum peaks may be fit too, and every peak's area is needed
  //  (the random sums of their photons are added to the peaks they fall on).
  const bool random_sum_opt = get_bool( opts, "correct_for_random_summing", false );

  // The session's peaks the caller asked for (the originals, before any marked copy below)
  std::set<std::shared_ptr<const PeakDef>> requested;
  if( is_given( params, "peak_energies" ) )
  {
    // Use specified peaks
    for( const double energy : get_number_array( params, "peak_energies" ) )
    {
      std::shared_ptr<const PeakDef> peak = find_peak_by_energy( energy, all_peaks, "activity_fit" );
      if( !peak )
        throw runtime_error( "No peak found near " + std::to_string(energy) + " keV" );

      if( !peak->parentNuclide() && !(random_sum_opt && peak->isSumPeak()) )
        throw runtime_error( "Peak at " + std::to_string(peak->mean())
                           + " keV does not have a nuclide assigned"
                           + (peak->isSumPeak() ? string(" (it is a sum peak, which is only used when"
                                                         " correcting for random summing)") : string()) );

      // Two energies matching the same peak must not count it twice.
      if( !requested.insert( peak ).second )
        continue;

      // A requested peak is used whether or not it is marked for the activity fit (the fit
      //  otherwise drops unmarked peaks, without saying so); a copy, so the session is unchanged.
      if( !peak->useForShieldingSourceFit() )
      {
        auto marked = std::make_shared<PeakDef>( *peak );
        marked->useForShieldingSourceFit( true );
        peak = marked;
      }

      fitting_peaks.push_back( peak );
    }
  }else
  {
    // Use peaks marked for fitting
    for( const auto &peak : *all_peaks )
    {
      if( peak && ((peak->useForShieldingSourceFit() && peak->parentNuclide())
                   || (random_sum_opt && peak->useForShieldingSourceFitAsSumPeak())) )
        fitting_peaks.push_back( peak );
    }
  }

  if( fitting_peaks.empty() )
    throw runtime_error( "No peaks available for fitting. Either specify peak_energies or mark peaks with useForShieldingSourceFit" );

  // Build ShieldSourceInput
  GammaInteractionCalc::ShieldingSourceChi2Fcn::ShieldSourceInput chi_input;

  // Set measurements
  chi_input.detector = detector;
  chi_input.foreground = foreground;
  chi_input.background = background;
  chi_input.foreground_peaks.assign( fitting_peaks.begin(), fitting_peaks.end() );
  chi_input.background_peaks = background_peaks;

  // The other peaks - not used in the fit - are what the random sums are made of.
  if( random_sum_opt )
  {
    for( const auto &peak : *all_peaks )
    {
      // Skip the peaks in the fit - including requested ones that were swapped for a marked copy,
      //  which would otherwise be in twice and double their random sums
      if( !peak || requested.count( peak )
          || (std::find( begin(fitting_peaks), end(fitting_peaks), peak ) != end(fitting_peaks)) )
        continue;
      auto unused = std::make_shared<PeakDef>( *peak );
      unused->useForShieldingSourceFit( false );
      chi_input.foreground_peaks.push_back( unused );
    }
  }//if( random_sum_opt )

  // Parse distance
  if( detector->isFixedGeometry() )
  {
    chi_input.config.distance = 0.0;
  }else
  {
    const std::optional<double> distance = get_length( params, "distance" );
    if( !distance )
      throw runtime_error( "distance parameter is required for non-fixed-geometry detectors" );
    chi_input.config.distance = *distance;
  }

  // Parse geometry
  const string geometry_str = params.value( "geometry", string("Spherical") );
  chi_input.config.geometry = geometry_from_string( geometry_str );

  // Parse options
  if( !opts.empty() )
  {
    chi_input.config.options.multiple_nucs_contribute_to_peaks = get_bool( opts, "multiple_nucs_contribute_to_peaks", true );
    chi_input.config.options.attenuate_for_air = get_bool( opts, "attenuate_for_air", true );
    chi_input.config.options.account_for_decay_during_meas = get_bool( opts, "account_for_decay_during_meas", false );
    chi_input.config.options.photopeak_cluster_sigma = opts.value( "photopeak_cluster_sigma", 1.25 );
    chi_input.config.options.background_peak_subtract = get_bool( opts, "background_peak_subtract", true );
    chi_input.config.options.same_age_isotopes = get_bool( opts, "same_age_isotopes", true );
    chi_input.config.options.correct_for_cascade_summing = get_bool( opts, "correct_for_cascade_summing", false );
    if( chi_input.config.options.correct_for_cascade_summing
        && !GammaInteractionCalc::CascadeSummingCalc::drfHasNeededInfo( detector ) )
      throw runtime_error( "correct_for_cascade_summing needs a detector efficiency function with"
                           " total-efficiency information (e.g., a Monte-Carlo characterization)." );
    chi_input.config.options.random_sum.enabled = random_sum_opt;
    chi_input.config.options.random_sum.fit_time = get_bool( opts, "fit_random_sum_time", true );
    const double tau_us = opts.value( "random_sum_time_us", 0.0 );
    if( !(tau_us >= 0.0) || !(tau_us <= 50.0) )
      throw runtime_error( "random_sum_time_us must be between 0 and 50 (microseconds)" );
    chi_input.config.options.random_sum.resolving_time = tau_us * 1.0E-6 * PhysicalUnits::second;
  }

  // By default, only subtract if a background peak is at a fitted peak; if it was asked for, the results say if there was none
  if( !is_given( opts, "background_peak_subtract" ) )
  {
    std::vector<PeakDef> back_peaks;
    if( background_peaks )
    {
      for( const std::shared_ptr<const PeakDef> &peak : *background_peaks )
        back_peaks.push_back( *peak );
    }

    chi_input.config.options.background_peak_subtract = std::any_of( begin(fitting_peaks), end(fitting_peaks),
      [&back_peaks]( const std::shared_ptr<const PeakDef> &peak ) -> bool {
        return (GammaInteractionCalc::overlapping_background( *peak, back_peaks ).counts > 0.0);
    } );
  }//if( whether to subtract was not given )

  // Background peaks are only for subtraction (as in the GUI): ShieldingSourceChi2Fcn::create
  //  treats being handed them with subtraction off as a caller error.
  if( !chi_input.config.options.background_peak_subtract )
    chi_input.background_peaks = nullptr;

  // Build source definitions from peaks or parse from parameters
  chi_input.config.sources.clear();

  const json sources = get_object_array( params, "sources" );
  std::map<const SandiaDecay::Nuclide *,json> source_fields;  //the elements of `sources`
  if( !sources.empty() )
  {
    // Parse sources from parameters and validate against peaks
    const SandiaDecay::SandiaDecayDataBase *db = DecayDataBaseServer::database();
    if( !db )
      throw runtime_error( "Nuclide database not available" );

    for( const json &source_json : sources )
    {
      LlmTools::check_fields( source_json, { "nuclide", "activity", "fit_activity", "age", "fit_age", "age_defining_nuclide",
                                             "source_type" }, "a source" );

      // Required field: nuclide
      if( !source_json.contains("nuclide") || !source_json["nuclide"].is_string() )
        throw runtime_error( "Each source must have a 'nuclide' field (string)" );

      const string nuclide_name = source_json["nuclide"].get<string>();
      const SandiaDecay::Nuclide *nuc = db->nuclide( nuclide_name );

      if( !nuc )
        throw runtime_error( "Nuclide '" + nuclide_name + "' not found in database" );

      // Validate nuclide appears in fitting_peaks
      bool found_in_peaks = false;
      for( const auto &peak : fitting_peaks )
      {
        if( peak->parentNuclide() == nuc )
        {
          found_in_peaks = true;
          break;
        }
      }

      if( !found_in_peaks )
        throw runtime_error( "Source nuclide '" + nuclide_name + "' not found in fitting peaks. Sources must correspond to peaks." );

      // Build source definition
      ShieldingSourceFitCalc::SourceFitDef srcdef;
      srcdef.nuclide = nuc;
      srcdef.sourceType = ShieldingSourceFitCalc::ModelSourceType::Point; // Changed below, for trace sources
      srcdef.ageDefiningNuc = nullptr;
      source_fields[nuc] = source_json;

      // Optional field: activity (string with units or number)
      if( source_json.contains("activity") )
      {
        if( source_json["activity"].is_string() )
        {
          const string activity_str = source_json["activity"].get<string>();
          srcdef.activity = parse_activity_string( activity_str );
        }
        else if( source_json["activity"].is_number() )
        {
          const double activity_val = source_json["activity"].get<double>();
          srcdef.activity = activity_val * PhysicalUnits::becquerel;
        }
        else
        {
          throw runtime_error( "Source 'activity' must be a string with units or a number" );
        }
      }
      else
      {
        srcdef.activity = 1.0E-6 * PhysicalUnits::curie; // Default: 1 uCi
      }

      // Optional field: fit_activity (boolean)
      srcdef.fitActivity = get_bool( source_json, "fit_activity", true ); // Default: fit activity

      // Optional field: age (string with units or number)
      if( is_given( source_json, "age" ) )
        srcdef.age = parse_age( source_json["age"], nuc->halfLife );
      else
        srcdef.age = PeakDef::defaultDecayTime( nuc ); // Default age

      // Optional field: fit_age (boolean)
      srcdef.fitAge = get_bool( source_json, "fit_age", false ); // Default: don't fit age

      // Optional field: age_defining_nuclide (string)
      if( is_given( source_json, "age_defining_nuclide" ) )
      {
        const string age_nuclide_name = source_json["age_defining_nuclide"].get<string>();
        const SandiaDecay::Nuclide * const age_nuc = db->nuclide( age_nuclide_name );
        if( !age_nuc )
          throw runtime_error( "The age_defining_nuclide '" + age_nuclide_name + "' not found in database" );

        if( age_nuc != nuc )
        {
          if( is_given( source_json, "age" ) || srcdef.fitAge )
            throw runtime_error( "The age of " + nuc->symbol + " is that of " + age_nuc->symbol + ", so 'age' and 'fit_age'"
                                 " must be given for " + age_nuc->symbol + " instead" );
          srcdef.ageDefiningNuc = age_nuc;
        }
      }//if( is_given( source_json, "age_defining_nuclide" ) )

      chi_input.config.sources.push_back( srcdef );
    }

    for( ShieldingSourceFitCalc::SourceFitDef &src : chi_input.config.sources )
    {
      if( !src.ageDefiningNuc )
        continue;

      const auto pos = std::find_if( begin(chi_input.config.sources), end(chi_input.config.sources),
        [&src]( const ShieldingSourceFitCalc::SourceFitDef &other ){ return other.nuclide == src.ageDefiningNuc; } );
      if( (pos == end(chi_input.config.sources)) || pos->ageDefiningNuc )
        throw runtime_error( "The age_defining_nuclide of " + src.nuclide->symbol + ", " + src.ageDefiningNuc->symbol
                             + ", must also be in 'sources', and have an age of its own" );
      src.age = pos->age;
      src.fitAge = pos->fitAge;
    }//for( loop over sources )
  }
  else
  {
    // Default behavior: auto-generate sources from peaks (backward compatibility)
    std::map<const SandiaDecay::Nuclide*, ShieldingSourceFitCalc::SourceFitDef> sources_map;
    for( const auto &peak : fitting_peaks )
    {
      const SandiaDecay::Nuclide *nuc = peak->parentNuclide();
      if( !nuc )
        continue;

      if( sources_map.find(nuc) == sources_map.end() )
      {
        ShieldingSourceFitCalc::SourceFitDef srcdef;
        srcdef.nuclide = nuc;
        srcdef.activity = 1.0E-6 * PhysicalUnits::curie; // Initial guess: 1 uCi
        srcdef.fitActivity = true;
        srcdef.age = PeakDef::defaultDecayTime( nuc );
        srcdef.fitAge = false; // Default: don't fit age
        srcdef.ageDefiningNuc = nullptr;
        srcdef.sourceType = ShieldingSourceFitCalc::ModelSourceType::Point;

        sources_map[nuc] = srcdef;
      }
    }

    // Convert map to vector and set sources
    for( auto &pair : sources_map )
      chi_input.config.sources.push_back( pair.second );
  }

  // Isotopes of an element share an age, as in the Activity/Shielding Fit window: the one that was given for one of them, or else the
  //  youngest.  Different ages that were given go before the default of this option, which is for all elements, so then none share.
  std::map<int,vector<ShieldingSourceFitCalc::SourceFitDef *>> el_to_sources;  //only the ones with their own age
  for( ShieldingSourceFitCalc::SourceFitDef &src : chi_input.config.sources )
  {
    if( chi_input.config.options.same_age_isotopes && !src.ageDefiningNuc && !PeakDef::ageSetNotAllowed( src.nuclide ) )
      el_to_sources[src.nuclide->atomicNumber].push_back( &src );
  }

  string differ;
  for( const auto &[atomic_number, isotopes] : el_to_sources )
  {
    for( const ShieldingSourceFitCalc::SourceFitDef * const src : isotopes )
    {
      const json &fields = source_fields[src->nuclide];
      for( const ShieldingSourceFitCalc::SourceFitDef * const other : isotopes )
      {
        const json &other_fields = source_fields[other->nuclide];
        if( (is_given( fields, "age" ) && is_given( other_fields, "age" ) && (src->age != other->age))
           || (is_given( fields, "fit_age" ) && is_given( other_fields, "fit_age" ) && (src->fitAge != other->fitAge)) )
          differ = src->nuclide->symbol + " and " + other->nuclide->symbol;
      }
    }//for( loop over isotopes )
  }//for( loop over elements )

  if( !differ.empty() )
  {
    if( is_given( opts, "same_age_isotopes" ) )
      throw runtime_error( "The option 'same_age_isotopes' is true, but " + differ + " are given a different 'age' or 'fit_age'"
                           " in 'sources'" );
    chi_input.config.options.same_age_isotopes = false;
    el_to_sources.clear();
  }//if( !differ.empty() )

  for( const auto &[atomic_number, isotopes] : el_to_sources )
  {
    ShieldingSourceFitCalc::SourceFitDef *definer = isotopes.front();
    for( ShieldingSourceFitCalc::SourceFitDef * const src : isotopes )
    {
      const bool given = is_given( source_fields[src->nuclide], "age" );
      const bool definer_given = is_given( source_fields[definer->nuclide], "age" );
      if( (given == definer_given) ? (src->age < definer->age) : given )
        definer = src;
    }//for( loop over isotopes )

    const bool fit_age = std::any_of( begin(isotopes), end(isotopes),
                                      []( const ShieldingSourceFitCalc::SourceFitDef *src ){ return src->fitAge; } );
    for( ShieldingSourceFitCalc::SourceFitDef &src : chi_input.config.sources )
    {
      const SandiaDecay::Nuclide * const age_nuc = ShieldingSourceFitCalc::age_definer( src );
      if( std::none_of( begin(isotopes), end(isotopes),
                        [age_nuc]( const ShieldingSourceFitCalc::SourceFitDef *iso ){ return iso->nuclide == age_nuc; } ) )
        continue;
      src.age = definer->age;
      src.fitAge = fit_age;
      src.ageDefiningNuc = (src.nuclide == definer->nuclide) ? nullptr : definer->nuclide;
    }//for( loop over sources )
  }//for( loop over elements )

  // Parse shielding from parameters or clear for no shielding
  chi_input.config.shieldings.clear();

  const json shielding_layers = get_object_array( params, "shielding" );
  if( !shielding_layers.empty() )
  {
    const std::shared_ptr<const MaterialDB> materialDB = MaterialDB::instance();
    if( !materialDB )
      throw runtime_error( "Material database not available" );

    const SandiaDecay::SandiaDecayDataBase *db = DecayDataBaseServer::database();
    if( !db )
      throw runtime_error( "Nuclide database not available" );

    for( const json &shield_json : shielding_layers )
    {
      LlmTools::check_fields( shield_json, { "material", "density_g_per_cm3", "trace_sources", "radial_thickness", "fit_thickness",
                                             "thickness", "radius", "fit_radius", "length", "fit_length", "width", "fit_width",
                                             "height", "fit_height", "depth", "fit_depth" }, "a shielding layer" );

      // Required field: material
      if( !shield_json.contains("material") || !shield_json["material"].is_string() )
        throw runtime_error( "Each shielding must have a 'material' field (string)" );

      const string material_name = shield_json["material"].get<string>();
      std::shared_ptr<const Material> mat = MaterialDB::materialFromNameOrFormula( material_name, db );

      if( !mat )
        throw runtime_error( "Material '" + material_name + "' not found in database" );

      // Optional field: density_g_per_cm3, if the actual object differs from the materials default
      if( shield_json.contains("density_g_per_cm3") )
      {
        if( !shield_json["density_g_per_cm3"].is_number() )
          throw runtime_error( "Shielding 'density_g_per_cm3' must be a number" );

        const double density_g_cm3 = shield_json["density_g_per_cm3"].get<double>();
        if( (density_g_cm3 <= 0.0) || (density_g_cm3 > 50.0) )
          throw runtime_error( "Shielding 'density_g_per_cm3' must be between 0 and 50 g/cm3" );

        auto modified = make_shared<Material>( *mat );
        modified->density = static_cast<float>( density_g_cm3 * PhysicalUnits::g / PhysicalUnits::cm3 );
        mat = modified;
      }//if( shield_json.contains("density_g_per_cm3") )

      // Create ShieldingInfo object
      ShieldingSourceFitCalc::ShieldingInfo shielding;
      shielding.m_geometry = chi_input.config.geometry;
      shielding.m_material = mat;
      shielding.m_isGenericMaterial = false;
      shielding.m_forFitting = true;

      // Sets a dimension from the first of `names` that is given, which is then only fit if asked for; if none are given, it is
      //  fit, unless asked not to
      const auto set_dimension = [&shield_json,&shielding]( const size_t index, const vector<const char *> &names,
                                                            const char * const fit_name, const double default_value ){
        std::optional<double> value;
        for( size_t i = 0; !value && (i < names.size()); ++i )
          value = get_length( shield_json, names[i] );

        shielding.m_dimensions[index] = value.value_or( default_value );
        shielding.m_fitDimensions[index] = get_bool( shield_json, fit_name, !value );
      };//set_dimension lambda

      // Parse dimensions based on geometry
      vector<const char *> unused_dimensions{ "width", "fit_width", "height", "fit_height", "depth", "fit_depth" };
      switch( chi_input.config.geometry )
      {
        case GammaInteractionCalc::GeometryType::Spherical:
          set_dimension( 0, { "radial_thickness", "thickness" }, "fit_thickness", 1.0*PhysicalUnits::cm );
          unused_dimensions.insert( end(unused_dimensions), { "radius", "fit_radius", "length", "fit_length" } );
          break;

        case GammaInteractionCalc::GeometryType::CylinderSideOn:
        case GammaInteractionCalc::GeometryType::CylinderEndOn:
          // For the first (inner) cylinder these are its radius and length; for subsequent layers they are how thick the layer is
          //  on the side, and at each end.
          set_dimension( 0, { "radius" }, "fit_radius", 5.0*PhysicalUnits::cm );
          set_dimension( 1, { "length" }, "fit_length", 10.0*PhysicalUnits::cm );
          shielding.m_dimensions[1] /= length_multiple( chi_input.config.shieldings, chi_input.config.shieldings.size() );
          unused_dimensions.insert( end(unused_dimensions), { "radial_thickness", "thickness", "fit_thickness" } );
          break;

        case GammaInteractionCalc::GeometryType::Rectangular:
        case GammaInteractionCalc::GeometryType::NumGeometryType:
          throw runtime_error( "Rectangular geometry not yet supported for shielding" );
      }

      check_unused_dimensions( shield_json, unused_dimensions, chi_input.config.geometry );

      // Parse trace sources (nested array)
      const json trace_sources = get_object_array( shield_json, "trace_sources" );
      if( !trace_sources.empty() )
      {
        for( const json &trace_json : trace_sources )
        {
          LlmTools::check_fields( trace_json, { "nuclide", "activity_type", "activity", "fit_activity", "relaxation_distance",
                                                "relaxation_length" }, "a trace source" );

          // Required field: nuclide
          if( !trace_json.contains("nuclide") || !trace_json["nuclide"].is_string() )
            throw runtime_error( "Each trace source must have a 'nuclide' field (string)" );

          const string trace_nuclide_name = trace_json["nuclide"].get<string>();
          const SandiaDecay::Nuclide *trace_nuc = db->nuclide( trace_nuclide_name );

          if( !trace_nuc )
            throw runtime_error( "Trace source nuclide '" + trace_nuclide_name + "' not found in database" );

          // Validate nuclide appears in fitting_peaks
          bool found_in_peaks = false;
          for( const auto &peak : fitting_peaks )
          {
            if( peak->parentNuclide() == trace_nuc )
            {
              found_in_peaks = true;
              break;
            }
          }

          if( !found_in_peaks )
            throw runtime_error( "Trace source nuclide '" + trace_nuclide_name + "' not found in fitting peaks" );

          // Create TraceSourceInfo
          ShieldingSourceFitCalc::TraceSourceInfo trace_info;
          trace_info.m_nuclide = trace_nuc;

          // Optional field: fit_activity (boolean)
          trace_info.m_fitActivity = get_bool( trace_json, "fit_activity", true ); // Default: fit activity

          // Optional field: activity_type (string)
          // If not specified explicitly, will be inferred from activity string units
          GammaInteractionCalc::TraceActivityType activity_type = GammaInteractionCalc::TraceActivityType::TotalActivity;
          bool activity_type_explicit = false;

          if( is_given( trace_json, "activity_type" ) )
          {
            activity_type = activity_type_from_name( trace_json["activity_type"].get<string>() );
            activity_type_explicit = true;
          }

          // Optional field: activity (string with units or number)
          // If activity contains "/cm3", "/g", etc., it must agree with activity_type, or gives it if not specified
          if( trace_json.contains("activity") )
          {
            if( trace_json["activity"].is_string() )
            {
              const string activity_str = trace_json["activity"].get<string>();
              const std::pair<GammaInteractionCalc::TraceActivityType, double> parsed
                             = parse_trace_activity_string( activity_str, activity_type, activity_type_explicit );
              activity_type = parsed.first;
              trace_info.m_activity = parsed.second;
            }
            else if( trace_json["activity"].is_number() )
            {
              const double activity_val = trace_json["activity"].get<double>();
              trace_info.m_activity = activity_val * PhysicalUnits::becquerel;
            }
            else
            {
              throw runtime_error( "Trace source 'activity' must be a string with units or a number" );
            }
          }
          else
          {
            // Defaults by type
            switch( activity_type )
            {
              case GammaInteractionCalc::TraceActivityType::TotalActivity:
                trace_info.m_activity = 1.0E-6 * PhysicalUnits::curie; // 1 uCi
                break;
              case GammaInteractionCalc::TraceActivityType::ActivityPerCm3:
              case GammaInteractionCalc::TraceActivityType::ExponentialDistribution:
              case GammaInteractionCalc::TraceActivityType::ActivityPerGram:
                trace_info.m_activity = 1.0 * PhysicalUnits::bq;  //per cm3, m2, or gram
                break;
              case GammaInteractionCalc::TraceActivityType::NumTraceActivityType:
                break;
            }
          }

          trace_info.m_type = activity_type;

          // Conditional field: relaxation_distance, or its older name relaxation_length (only for ExponentialDistribution)
          std::optional<double> relaxation_distance = get_relaxation_distance( trace_json, "relaxation_distance" );
          if( !relaxation_distance )
            relaxation_distance = get_relaxation_distance( trace_json, "relaxation_length" );

          if( activity_type == GammaInteractionCalc::TraceActivityType::ExponentialDistribution )
            trace_info.m_relaxationDistance = relaxation_distance.value_or( 1.0 * PhysicalUnits::cm ); // Default: 1 cm
          else if( relaxation_distance )
            throw runtime_error( "'relaxation_distance' is only for an 'activity_type' of 'exponential'" );

          shielding.m_traceSources.push_back( trace_info );
        }
      }

      chi_input.config.shieldings.push_back( shielding );
    }
  }

  // A nuclide in the 'trace_sources' of a layer is a trace source, whose activity is the one given there
  for( ShieldingSourceFitCalc::SourceFitDef &src : chi_input.config.sources )
  {
    const ShieldingSourceFitCalc::TraceSourceInfo *trace = nullptr;
    for( const ShieldingSourceFitCalc::ShieldingInfo &shield : chi_input.config.shieldings )
    {
      for( const ShieldingSourceFitCalc::TraceSourceInfo &info : shield.m_traceSources )
      {
        if( info.m_nuclide != src.nuclide )
          continue;
        if( trace )
          throw runtime_error( src.nuclide->symbol + " can only be a trace source once" );
        trace = &info;
      }
    }//for( loop over shieldings )

    const json &fields = source_fields[src.nuclide];
    const string type = is_given( fields, "source_type" ) ? fields["source_type"].get<string>() : string(trace ? "Trace" : "Point");
    if( type == "Intrinsic" )
      throw runtime_error( "The source_type 'Intrinsic' is not supported by activity_fit_one_off; use"
                           " modify_shielding_source_config to set up the self-attenuating source, and then activity_fit" );
    if( (type != "Point") && (type != "Trace") )
      throw runtime_error( "Invalid source_type '" + type + "'; must be Point or Trace" );
    if( (type == "Trace") != (trace != nullptr) )
      throw runtime_error( "The source_type of " + src.nuclide->symbol + " is '" + type + "', but it is "
                           + string(trace ? "" : "not ") + "in the 'trace_sources' of a shielding layer" );

    if( !trace )
      continue;

    if( is_given( fields, "activity" )
       || (is_given( fields, "fit_activity" ) && (src.fitActivity != trace->m_fitActivity)) )
      throw runtime_error( "The 'activity' and 'fit_activity' of " + src.nuclide->symbol + " must be given in 'trace_sources',"
                           " as it is a trace source" );

    src.sourceType = ShieldingSourceFitCalc::ModelSourceType::Trace;
    src.activity = trace->m_activity;
    src.fitActivity = trace->m_fitActivity;
  }//for( loop over sources )

  // Create the chi2 function and parameters
  auto [chi2Fcn, inputParams] = GammaInteractionCalc::ShieldingSourceChi2Fcn::create( chi_input );

  if( !chi2Fcn )
    throw runtime_error( "Failed to create chi2 function for fitting" );

  // Perform the fit (synchronous)
  auto progress = std::make_shared<ShieldingSourceFitCalc::ModelFitProgress>();
  auto fit_results = std::make_shared<ShieldingSourceFitCalc::ModelFitResults>();
  fit_results->initial_shieldings = chi_input.config.shieldings;

  ShieldingSourceFitCalc::fit_model(
    "",  // Empty wtsession = synchronous
    chi2Fcn,
    std::make_shared<ShieldingSourceFitCalc::FitParameters>(inputParams),
    progress,
    [](){},  // No progress callback
    fit_results,
    [](){}   // No finished callback
  );

  if( fit_results->successful != ShieldingSourceFitCalc::ModelFitResults::FitStatus::Final )
  {
    set_fit_failed( result, fit_results->errormsgs );
    return result;
  }

  // Format results using the comprehensive JSON function
  result["status"] = "success";  // was initialized to "failed" above; the fit completed
  result["success"] = true;

  // Get user preference for Bq vs Ci
  const bool use_bq = UserPreferences::preferenceValue<bool>( "DisplayBecquerel", interspec );

  // Create comprehensive JSON
  const json fit_json = fit_results_to_comprehensive_json( fit_results, detector, use_bq );

  // Merge into result
  result.update( fit_json );

  for( const auto &[nuc, fields] : source_fields )
  {
    if( is_given( fields, "age" ) && PeakDef::ageSetNotAllowed( nuc ) )
      result["warnings"].push_back( "The age given for " + nuc->symbol + " was not used: its spectrum does not depend on it, so the fit"
                                    " uses a fixed age." );
  }

  // Keep legacy fields for backward compatibility
  result["chi2"] = fit_json["fit_quality"]["chi2"];
  result["dof"] = fit_json["fit_quality"]["dof"];
  result["chi2_per_dof"] = fit_json["fit_quality"]["chi2_per_dof"];
  result["num_peaks_used"] = fit_json["fit_quality"]["num_peaks_used"];

  result["message"] = "Fit completed successfully";

  // Add visual content for display in LlmInteractionDisplay (not sent to LLM)
  try
  {
    json visuals = json::array();

    // Chi-squared / multiplier plot
    {
      json chiVis;
      chiVis["type"] = "chi_squared_plot";
      chiVis["title"] = "Fit Quality";
      chiVis["description"] = "Chi-squared residuals and observed/expected multiplier vs energy";
      chiVis["data"] = json::parse( ShieldingSourceFitPlot::jsonForData( *fit_results ) );
      chiVis["heightPx"] = 250;
      visuals.push_back( std::move( chiVis ) );
    }

    // Shielding diagram
    {
      // Convert FitShieldingInfo vector to ShieldingInfo vector for the diagram
      const vector<ShieldingSourceFitCalc::ShieldingInfo> shieldings(
        fit_results->final_shieldings.begin(), fit_results->final_shieldings.end() );

      const double det_diam = detector ? detector->detectorDiameter() : 50.0 * PhysicalUnits::mm;

      const string diagJson = createShieldingDiagramJson(
        shieldings, fit_results->fit_src_info, fit_results->geometry,
        fit_results->distance, det_diam );

      if( !diagJson.empty() )
      {
        json diagVis;
        diagVis["type"] = "shielding_diagram_2d";
        diagVis["title"] = "Shielding Geometry";
        diagVis["data"] = json::parse( diagJson );
        diagVis["heightPx"] = 300;
        visuals.push_back( std::move( diagVis ) );
      }
    }

    if( !visuals.empty() )
      result["_visuals"] = std::move( visuals );
  }catch( std::exception &e )
  {
    cerr << "Error creating visual content for activity_fit_one_off: " << e.what() << endl;
  }

  apply_result_detail( params, result );

  return result;
}//executeActivityFitOneOff(...)

}//namespace ActivityFitTool
}//namespace LlmTools

#endif //USE_LLM_INTERFACE
