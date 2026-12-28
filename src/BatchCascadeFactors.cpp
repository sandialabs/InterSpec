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
#include <set>
#include <cmath>
#include <tuple>
#include <cctype>
#include <cstdio>
#include <limits>
#include <memory>
#include <string>
#include <vector>
#include <cassert>
#include <fstream>
#include <numeric>
#include <sstream>
#include <utility>
#include <iostream>
#include <optional>
#include <algorithm>
#include <stdexcept>

#include <boost/program_options.hpp>

#include "rapidxml/rapidxml.hpp"

#include "external_libs/SpecUtils/3rdparty/nlohmann/json.hpp"

#include "SpecUtils/Filesystem.h"
#include "SpecUtils/ParseUtils.h"
#include "SpecUtils/StringAlgo.h"

#include "SandiaDecay/SandiaDecay.h"

#include "cascade/AnalyticCascade.h"   //CeeLo

#include "InterSpec/PeakDef.h"
#include "InterSpec/MaterialDB.h"
#include "InterSpec/BatchInfoLog.h"
#include "InterSpec/BatchActivity.h"
#include "InterSpec/PhysicalUnits.h"
#include "InterSpec/CascadeSummingCalc.h"
#include "InterSpec/BatchCascadeFactors.h"
#include "InterSpec/DecayDataBaseServer.h"
#include "InterSpec/GammaInteractionCalc.h"
#include "InterSpec/DetectorPeakResponse.h"
#include "InterSpec/NuclideAgeSensitivity.h"
#include "InterSpec/ShieldingSourceFitCalc.h"
#include "InterSpec/ShieldingSourceDisplay.h"

using namespace std;

using GammaInteractionCalc::PeakDetail;
using GammaInteractionCalc::GeometryType;
using GammaInteractionCalc::CascadeSummingCalc;
using GammaInteractionCalc::TraceActivityType;
using GammaInteractionCalc::ShieldSourceConfig;
using GammaInteractionCalc::ShieldingSourceChi2Fcn;
using ShieldingSourceFitCalc::ShieldingInfo;
using ShieldingSourceFitCalc::SourceFitDef;
using ShieldingSourceFitCalc::TraceSourceInfo;
using ShieldingSourceFitCalc::ModelSourceType;
using ShieldingSourceFitCalc::VolumetricEffMethod;

using BatchCascadeFactors::Inputs;
using BatchCascadeFactors::LineResult;
using BatchCascadeFactors::NuclideInput;
using BatchCascadeFactors::WindowResult;
using BatchCascadeFactors::NuclideResult;

namespace
{
  /** The type of `ShieldingInfo::m_nuclideFractions_`: element -> {nuclide, mass fraction of the element, fit}. */
  typedef std::map<const SandiaDecay::Element *,std::vector<std::tuple<const SandiaDecay::Nuclide *,double,bool>>> NuclideFractionsMap;

  /** FWHM over sigma, for a Gaussian. */
  const double sm_fwhm_per_sigma = 2.354820045030949;

  /** The area given each synthetic peak.  Only the (unused) chi2 of the evaluation depends on it. */
  const double sm_synthetic_peak_area = 1.0E4;

  /** Sum-window candidates are pre-screened at this fraction of the threshold, before the fit's model
   computes their rates (for a volumetric source, with upper-bound rates; see #optimistic_point_scene). */
  const double sm_sum_prescreen_fraction = 0.1;

  /** The closest #optimistic_point_scene puts its point to the detector. */
  const double sm_min_probe_distance = 1.0 * PhysicalUnits::mm;

  /** The size the layers #optimistic_point_scene empties are shrunk to. */
  const double sm_shrunk_dimension = 1.0E-4 * PhysicalUnits::mm;

  /** {energy, sigma} (keV) of a window, as #ShieldingSourceChi2Fcn::observedPeakEnergyWidths gives. */
  typedef pair<double,double> EnergyWidth;


  /** A line of the decay data, with what PeakDef::setNuclearTransition needs to name it. */
  struct DecayLine
  {
    LineResult info;
    const SandiaDecay::Transition *transition = nullptr;
    int particle_index = -1;
    PeakDef::SourceGammaType gamma_type = PeakDef::NormalGamma;
  };//struct DecayLine


  /** No index (e.g., a window the tool found, rather than one of the caller's). */
  const size_t sm_no_index = std::numeric_limits<size_t>::max();

  /** A caller's window whose energy is within this (keV) of a line is that line's window - so line
   energies given to two decimals match; two of their windows closer than it are the same window. */
  const double sm_line_match_tolerance = 0.01;


  /** A line window: centred on a line of the decay data, as a fitted peak is. */
  struct LineWindow
  {
    size_t seed_line = 0;      //index into the nuclide's lines
    double energy = 0.0;       //keV; the seed line's energy, as PeakDef::gammaParticleEnergy() gives it
    double sigma = 0.0;        //keV
    bool from_sum_candidate = false;  //a sum window that turned out to hold a (weak) line
    size_t user_index = sm_no_index;  //the caller's window (Inputs::windows) it is, if any
    bool helper = false;       //not reported: only there so the fit has a peak of the nuclide

    /** For a caller's window at a line of another of the run's nuclides (with lines of this one near it):
     that nuclide, and its line the window's peak is assigned to - centring the window there, as the fit
     centres a peak that several nuclides contribute to.  It is added to the scene with no activity
     (#with_window_nuclides).  #seed_line is then not used. */
    const SandiaDecay::Nuclide *line_nuclide = nullptr;
    DecayLine other_line;
  };//struct LineWindow


  string trimmed( string text )
  {
    SpecUtils::trim( text );
    return text;
  }


  string lowered( string text )
  {
    SpecUtils::to_lower_ascii( text );
    return text;
  }


  /** Strict number parse: the whole (trimmed) text must be one finite number. */
  bool to_double( const string &text, double &value )
  {
    const string str = trimmed( text );
    if( str.empty() )
      return false;

    try
    {
      size_t pos = 0;
      value = std::stod( str, &pos );
      return (pos == str.size()) && std::isfinite( value );
    }catch( std::exception & )
    {
      return false;
    }
  }//to_double(...)


  string print_number( const double value )
  {
    char buffer[64];
    snprintf( buffer, sizeof(buffer), "%.12g", value );
    return buffer;
  }


  string print_age( const double age )
  {
    return PhysicalUnits::printToBestTimeUnits( age, 4 );
  }


  /** A distance; a bare number is in cm. */
  double parse_distance( const string &text, const string &context )
  {
    string str = PhysicalUnits::removeThousandsCommas( trimmed( text ) );
    double number = 0.0;
    if( to_double( str, number ) )
      str += " cm";

    try
    {
      return PhysicalUnits::stringToDistance( str );
    }catch( std::exception & )
    {
      throw runtime_error( context + ": '" + text + "' is not a distance (e.g., '2.5 cm', or a number of cm)." );
    }
  }//parse_distance(...)


  /** Splits "key=value, key=value" (keys lower-cased); throws on a malformed or repeated entry. */
  map<string,string> parse_key_values( const string &text, const string &context )
  {
    map<string,string> answer;
    vector<string> fields;
    SpecUtils::split( fields, text, "," );
    for( const string &raw_field : fields )
    {
      const string field = trimmed( raw_field );
      if( field.empty() )
        continue;

      const size_t eq = field.find( '=' );
      const string key = (eq == string::npos) ? string() : lowered( trimmed( field.substr( 0, eq ) ) );
      const string value = (eq == string::npos) ? string() : trimmed( field.substr( eq + 1 ) );
      if( key.empty() || value.empty() )
        throw runtime_error( context + ": expected 'key=value', not '" + field + "'." );
      if( answer.count( key ) )
        throw runtime_error( context + ": '" + key + "' is given more than once." );
      answer[key] = value;
    }//for( const string &raw_field : fields )

    return answer;
  }//parse_key_values(...)


  /** Throws if `kv` has a key not in `allowed`. */
  void check_keys( const map<string,string> &kv, const set<string> &allowed, const string &context )
  {
    for( const pair<const string,string> &entry : kv )
    {
      if( allowed.count( entry.first ) )
        continue;

      string allowed_str;
      for( const string &key : allowed )
        allowed_str += (allowed_str.empty() ? "" : ", ") + key;
      throw runtime_error( context + ": unknown key '" + entry.first + "' (expected: " + allowed_str + ")." );
    }
  }//check_keys(...)


  /** The value of a required key. */
  const string &required_key( const map<string,string> &kv, const string &key, const string &context )
  {
    const map<string,string>::const_iterator pos = kv.find( key );
    if( pos == end(kv) )
      throw runtime_error( context + ": '" + key + "=' is required." );
    return pos->second;
  }


  /** The nuclide `text` names, if it is radioactive. */
  const SandiaDecay::Nuclide *radioactive_nuclide( const string &text, bool *is_stable = nullptr )
  {
    if( is_stable )
      *is_stable = false;

    const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
    const SandiaDecay::Nuclide *nuc = nullptr;
    try
    {
      nuc = db->nuclide( trimmed( text ) );
    }catch( std::exception & )
    {
      nuc = nullptr;
    }

    if( nuc && nuc->isStable() )
    {
      if( is_stable )
        *is_stable = true;
      return nullptr;
    }

    return nuc;
  }//radioactive_nuclide(...)


  /** Parses an age; half-life units ("5 HL") use `nuc`'s half-life (any positive value when there
   is none, to only test the syntax).  Returns false if `text` is not an age. */
  bool parse_age( const string &text, const SandiaDecay::Nuclide *nuc, double &age )
  {
    const double half_life = (nuc && (nuc->halfLife > 0.0)) ? nuc->halfLife : PhysicalUnits::second;
    try
    {
      age = PhysicalUnits::stringToTimeDurationPossibleHalfLife( trimmed( text ), half_life );
      return std::isfinite( age );
    }catch( std::exception & )
    {
      return false;
    }
  }//parse_age(...)


  /** e.g., "90 years" for "90y" - for the message on a token that is both a nuclide and an age. */
  string spelled_out_age( const string &token )
  {
    size_t num_end = 0;
    while( (num_end < token.size()) && (isdigit( static_cast<unsigned char>( token[num_end] ) ) || (token[num_end] == '.')) )
      ++num_end;

    const string number = (num_end > 0) ? token.substr( 0, num_end ) : string( "5" );
    const string unit = lowered( trimmed( token.substr( num_end ) ) );
    if( (unit == "h") || (unit == "hr") )
      return number + " hours";
    if( unit == "d" )
      return number + " days";
    if( (unit == "m") || (unit == "min") )
      return number + " minutes";
    if( unit == "s" )
      return number + " seconds";
    return number + " years";
  }//spelled_out_age(...)


  bool same_age( const double a, const double b )
  {
    if( (a == 0.0) || (b == 0.0) )
      return (a == b);
    return (fabs( a - b ) <= 1.0E-6 * std::max( fabs(a), fabs(b) ));
  }


  /** The `--nuclide` tokens (and `--age`), in order - see #help_text for the syntax. */
  vector<NuclideInput> parse_nuclides( const vector<string> &tokens, const string &age_option )
  {
    struct Entry
    {
      const SandiaDecay::Nuclide *nuc = nullptr;
      std::optional<double> age;
      string age_text;
    };
    vector<Entry> entries;

    const auto add_nuclide = [&entries]( const SandiaDecay::Nuclide *nuc ) {
      for( const Entry &e : entries )
      {
        if( e.nuc == nuc )
          throw runtime_error( nuc->symbol + " is given more than once." );
      }
      Entry e;
      e.nuc = nuc;
      entries.push_back( e );
    };//add_nuclide

    const auto set_age = [&entries]( const string &text ) {
      if( entries.empty() )
        throw runtime_error( "The age '" + text + "' does not follow a nuclide; give each age after the"
                             " nuclide it is for (e.g., '--nuclide U235 20y')." );

      Entry &last = entries.back();
      if( last.age )
        throw runtime_error( "Two ages were given for " + last.nuc->symbol + " ('" + last.age_text
                             + "' and '" + text + "')." );

      double age = 0.0;
      if( !parse_age( text, last.nuc, age ) )
        throw runtime_error( "'" + text + "' is not a valid age for " + last.nuc->symbol + "." );
      if( age < 0.0 )
        throw runtime_error( "The age of " + last.nuc->symbol + " ('" + text + "') can not be negative." );

      last.age = age;
      last.age_text = text;
    };//set_age

    for( const string &raw : tokens )
    {
      const string token = trimmed( raw );
      if( token.empty() )
        continue;

      // "Nuclide:age"
      const size_t colon = token.find( ':' );
      if( colon != string::npos )
      {
        const string nuc_text = trimmed( token.substr( 0, colon ) );
        const string age_text = trimmed( token.substr( colon + 1 ) );
        const SandiaDecay::Nuclide * const nuc = radioactive_nuclide( nuc_text );
        if( !nuc )
          throw runtime_error( "'" + nuc_text + "' (in '" + token + "') is not a known radioactive nuclide." );
        if( age_text.empty() )
          throw runtime_error( "No age follows the ':' in '" + token + "'." );
        add_nuclide( nuc );
        set_age( age_text );
        continue;
      }//if( colon != string::npos )

      bool is_stable = false;
      const SandiaDecay::Nuclide * const nuc = radioactive_nuclide( token, &is_stable );
      double number = 0.0, age = 0.0;
      const bool is_number = to_double( token, number );
      const bool is_age = !is_number && parse_age( token, (entries.empty() ? nullptr : entries.back().nuc), age );

      if( nuc && is_age )
        throw runtime_error( "'" + token + "' is ambiguous: it is the nuclide " + nuc->symbol + ", and also an"
                             " age.  Write '" + nuc->symbol + "' for the nuclide, or spell out the age's"
                             " unit (e.g., '" + spelled_out_age( token ) + "')." );

      if( nuc )
        add_nuclide( nuc );
      else if( is_age )
        set_age( token );
      else if( is_number )
        throw runtime_error( "The age '" + token + "' has no unit (e.g., '" + token + " years')." );
      else if( is_stable )
        throw runtime_error( "'" + token + "' is a stable nuclide, so it can not be a source." );
      else
        throw runtime_error( "'" + token + "' is neither a known radioactive nuclide, nor an age." );
    }//for( const string &raw : tokens )

    if( !age_option.empty() )
    {
      if( entries.size() != 1 )
        throw runtime_error( "--age can only be used with exactly one nuclide; with more, give each"
                             " nuclide its age in --nuclide (e.g., '--nuclide U235 20y U238 20y')." );
      set_age( age_option );
    }

    vector<NuclideInput> answer;
    for( const Entry &e : entries )
    {
      NuclideInput input;
      input.nuclide = e.nuc;

      // A nuclide whose age can't change its spectrum always uses one fixed age, as the
      //  Activity/Shielding tool does (see ShieldingSourceFitCalc::sanitize_age_fits).
      const bool age_settable = !PeakDef::ageSetNotAllowed( e.nuc );
      const double default_age = age_settable ? PeakDef::defaultDecayTime( e.nuc )
                                              : AgeSensitivity::fixed_age( e.nuc );
      if( !e.age )
      {
        input.age = default_age;
        input.age_source = "default";
      }else
      {
        if( !age_settable && !same_age( *e.age, default_age ) )
          throw runtime_error( "InterSpec does not age " + e.nuc->symbol + " (its default age, "
                               + print_age( default_age ) + ", is always used), so the age '"
                               + e.age_text + "' can not be used; leave it off." );
        input.age = *e.age;
        input.age_source = "command-line";
      }

      answer.push_back( input );
    }//for( const Entry &e : entries )

    return answer;
  }//parse_nuclides(...)


  GeometryType parse_geometry( const string &text )
  {
    const string str = lowered( trimmed( text ) );
    if( (str == "spherical") || (str == "sphere") )
      return GeometryType::Spherical;
    if( str == "cylinder-end-on" )
      return GeometryType::CylinderEndOn;
    if( str == "cylinder-side-on" )
      return GeometryType::CylinderSideOn;
    if( (str == "rectangular") || (str == "box") )
      return GeometryType::Rectangular;
    throw runtime_error( "--geometry '" + text + "' is not one of: spherical, cylinder-end-on,"
                         " cylinder-side-on, rectangular." );
  }//parse_geometry(...)


  const char *geometry_name( const GeometryType geom )
  {
    switch( geom )
    {
      case GeometryType::Spherical:       return "spherical";
      case GeometryType::CylinderEndOn:   return "cylinder-end-on";
      case GeometryType::CylinderSideOn:  return "cylinder-side-on";
      case GeometryType::Rectangular:     return "rectangular";
      case GeometryType::NumGeometryType: break;
    }
    return "invalid";
  }//geometry_name(...)


  VolumetricEffMethod parse_volumetric_method( const string &text )
  {
    const string str = lowered( trimmed( text ) );
    if( str == "auto" )
      return VolumetricEffMethod::Auto;
    if( str == "mc-transfer" )
      return VolumetricEffMethod::MCTransfer;
    if( str == "efftran" )
      return VolumetricEffMethod::EffTran;
    if( str == "flat-disk" )
      return VolumetricEffMethod::FlatDisk;
    if( str == "imported-grid" )
      return VolumetricEffMethod::ImportedGrid;
    throw runtime_error( "--volumetric-eff-method '" + text + "' is not one of: auto, mc-transfer,"
                         " efftran, flat-disk, imported-grid." );
  }//parse_volumetric_method(...)


  const char *volumetric_method_name( const VolumetricEffMethod method )
  {
    switch( method )
    {
      case VolumetricEffMethod::Auto:         return "auto";
      case VolumetricEffMethod::MCTransfer:   return "mc-transfer";
      case VolumetricEffMethod::EffTran:      return "efftran";
      case VolumetricEffMethod::FlatDisk:     return "flat-disk";
      case VolumetricEffMethod::ImportedGrid: return "imported-grid";
    }
    return "invalid";
  }//volumetric_method_name(...)


  const char *trace_type_name( const TraceActivityType type )
  {
    switch( type )
    {
      case TraceActivityType::TotalActivity:           return "total";
      case TraceActivityType::ActivityPerCm3:          return "per-cm3";
      case TraceActivityType::ExponentialDistribution: return "exponential";
      case TraceActivityType::ActivityPerGram:         return "per-gram";
      case TraceActivityType::NumTraceActivityType:    break;
    }
    return "invalid";
  }//trace_type_name(...)


  const char *source_type_name( const ModelSourceType type )
  {
    switch( type )
    {
      case ModelSourceType::Point:     return "point";
      case ModelSourceType::Trace:     return "trace";
      case ModelSourceType::Intrinsic: return "self-attenuating";
    }
    return "invalid";
  }//source_type_name(...)


  /** One `--shield` layer; see #help_text for the syntax. */
  ShieldingInfo parse_shield( const string &text, const GeometryType geom )
  {
    const string context = "--shield '" + text + "'";
    const size_t colon = text.rfind( ':' );
    if( colon == string::npos )
      throw runtime_error( context + ": expected '<material>: <dimensions>', e.g., 'Fe: t=1cm'." );

    const string mat_text = trimmed( text.substr( 0, colon ) );
    const map<string,string> kv = parse_key_values( text.substr( colon + 1 ), context );

    ShieldingInfo info;
    for( int i = 0; i < 3; ++i )
    {
      info.m_dimensions[i] = 0.0;
      info.m_fitDimensions[i] = false;
    }
    info.m_forFitting = true;

    const auto distance_of = [&]( const string &key ) -> double {
      const double value = parse_distance( required_key( kv, key, context ), context );
      if( value < 0.0 )
        throw runtime_error( context + ": '" + key + "' can not be negative." );
      return value;
    };

    if( SpecUtils::iequals_ascii( mat_text, "generic" ) )
    {
      check_keys( kv, { "an", "ad" }, context );
      double an = 0.0, ad = 0.0;
      if( !to_double( required_key( kv, "an", context ), an ) || (an < 1.0) || (an > 100.0) )
        throw runtime_error( context + ": 'an' (atomic number) must be a number from 1 to 100." );
      if( !to_double( required_key( kv, "ad", context ), ad ) || (ad < 0.0) )
        throw runtime_error( context + ": 'ad' (areal density, g/cm2) must be a non-negative number." );

      info.m_isGenericMaterial = true;
      info.m_geometry = GeometryType::NumGeometryType;
      info.m_dimensions[0] = an;
      info.m_dimensions[1] = ad * PhysicalUnits::g / PhysicalUnits::cm2;
      return info;
    }//if( generic )

    const shared_ptr<const Material> material
                = MaterialDB::materialFromNameOrFormula( mat_text, DecayDataBaseServer::database() );
    if( !material )
      throw runtime_error( context + ": '" + mat_text + "' is not a known material name, or chemical formula." );

    info.m_isGenericMaterial = false;
    info.m_geometry = geom;
    info.m_material = material;

    switch( geom )
    {
      case GeometryType::Spherical:
        check_keys( kv, { "t" }, context );
        info.m_dimensions[0] = distance_of( "t" );
        break;

      case GeometryType::CylinderEndOn:
      case GeometryType::CylinderSideOn:
        check_keys( kv, { "r", "l" }, context );
        info.m_dimensions[0] = distance_of( "r" );
        info.m_dimensions[1] = distance_of( "l" );
        break;

      case GeometryType::Rectangular:
        check_keys( kv, { "w", "h", "d" }, context );
        info.m_dimensions[0] = distance_of( "w" );
        info.m_dimensions[1] = distance_of( "h" );
        info.m_dimensions[2] = distance_of( "d" );
        break;

      case GeometryType::NumGeometryType:
        throw logic_error( "invalid geometry" );
    }//switch( geom )

    return info;
  }//parse_shield(...)


  /** The 1-based `layer=` of a source spec, as an index into `shields`. */
  size_t parse_layer( const map<string,string> &kv, const size_t num_shields, const string &context )
  {
    double layer = 0.0;
    if( !to_double( required_key( kv, "layer", context ), layer ) || (layer != std::floor( layer ))
        || (layer < 1.0) || (layer > static_cast<double>( num_shields )) )
      throw runtime_error( context + ": 'layer' must be a shield number, from 1 (innermost) to "
                           + std::to_string( num_shields ) + "." );
    return static_cast<size_t>( layer ) - 1;
  }//parse_layer(...)


  /** Adds one `--trace` source to `shields`; returns its nuclide. */
  const SandiaDecay::Nuclide *add_trace( const string &text, vector<ShieldingInfo> &shields )
  {
    const string context = "--trace '" + text + "'";
    const size_t colon = text.find( ':' );
    if( colon == string::npos )
      throw runtime_error( context + ": expected '<nuclide>: layer=<n>, type=<type>'." );

    const string nuc_text = trimmed( text.substr( 0, colon ) );
    const SandiaDecay::Nuclide * const nuc = radioactive_nuclide( nuc_text );
    if( !nuc )
      throw runtime_error( context + ": '" + nuc_text + "' is not a known radioactive nuclide." );

    const map<string,string> kv = parse_key_values( text.substr( colon + 1 ), context );
    check_keys( kv, { "layer", "type", "relax" }, context );
    const size_t layer = parse_layer( kv, shields.size(), context );
    ShieldingInfo &shield = shields[layer];

    const string type_str = lowered( required_key( kv, "type", context ) );
    TraceSourceInfo trace;
    trace.m_fitActivity = false;
    trace.m_nuclide = nuc;
    trace.m_activity = 1.0 * PhysicalUnits::bq;
    trace.m_relaxationDistance = 0.0f;
    if( type_str == "total" )
      trace.m_type = TraceActivityType::TotalActivity;
    else if( type_str == "per-cm3" )
      trace.m_type = TraceActivityType::ActivityPerCm3;
    else if( type_str == "per-gram" )
      trace.m_type = TraceActivityType::ActivityPerGram;
    else if( type_str == "exponential" )
      trace.m_type = TraceActivityType::ExponentialDistribution;
    else
      throw runtime_error( context + ": 'type' must be one of: total, per-cm3, per-gram, exponential." );

    if( trace.m_type == TraceActivityType::ExponentialDistribution )
    {
      const double relax = parse_distance( required_key( kv, "relax", context ), context );
      if( !(relax > 0.0) )
        throw runtime_error( context + ": 'relax' (the relaxation length) must be positive." );
      if( layer != 0 )
        throw runtime_error( context + ": an exponentially distributed source must be in the innermost layer." );
      trace.m_relaxationDistance = static_cast<float>( relax );
    }else if( kv.count( "relax" ) )
    {
      throw runtime_error( context + ": 'relax' only applies to type=exponential." );
    }

    if( shield.m_isGenericMaterial || !shield.m_material )
      throw runtime_error( context + ": a trace source can not be in a generic (AN/AD) layer." );
    if( (trace.m_type == TraceActivityType::ActivityPerGram) && !(shield.m_material->density > 0.0) )
      throw runtime_error( context + ": a per-gram source needs a material with a density." );

    shield.m_traceSources.push_back( trace );
    return nuc;
  }//add_trace(...)


  /** Adds one `--self-atten` source to `shields`; returns its nuclide. */
  const SandiaDecay::Nuclide *add_self_atten( const string &text, vector<ShieldingInfo> &shields )
  {
    const string context = "--self-atten '" + text + "'";
    const size_t colon = text.find( ':' );
    if( colon == string::npos )
      throw runtime_error( context + ": expected '<nuclide>: layer=<n>, frac=<fraction of the element>'." );

    const string nuc_text = trimmed( text.substr( 0, colon ) );
    const SandiaDecay::Nuclide * const nuc = radioactive_nuclide( nuc_text );
    if( !nuc )
      throw runtime_error( context + ": '" + nuc_text + "' is not a known radioactive nuclide." );

    const map<string,string> kv = parse_key_values( text.substr( colon + 1 ), context );
    check_keys( kv, { "layer", "frac" }, context );
    const size_t layer = parse_layer( kv, shields.size(), context );
    ShieldingInfo &shield = shields[layer];

    double frac = 0.0;
    if( !to_double( required_key( kv, "frac", context ), frac ) || !(frac > 0.0) || (frac > 1.0) )
      throw runtime_error( context + ": 'frac' (the nuclide's mass fraction of its element) must be in (0, 1]." );

    if( shield.m_isGenericMaterial || !shield.m_material )
      throw runtime_error( context + ": a self-attenuating source can not be in a generic (AN/AD) layer." );

    const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
    const SandiaDecay::Element * const el = db->element( nuc->atomicNumber );
    bool has_element = false;
    for( const Material::NuclideFractionPair &nfp : shield.m_material->nuclides )
      has_element = (has_element || (nfp.first && (nfp.first->atomicNumber == nuc->atomicNumber)));
    for( const Material::ElementFractionPair &efp : shield.m_material->elements )
      has_element = (has_element || (efp.first && (efp.first == el)));
    if( !el || !has_element )
      throw runtime_error( context + ": the layer's material, '" + shield.m_material->name
                           + "', has no " + (el ? el->symbol : string("such element")) + " in it." );

    vector<tuple<const SandiaDecay::Nuclide *,double,bool>> &fracs = shield.m_nuclideFractions_[el];
    double sum = frac;
    for( const tuple<const SandiaDecay::Nuclide *,double,bool> &t : fracs )
      sum += std::get<1>( t );
    if( sum > 1.0 + 1.0E-9 )
      throw runtime_error( context + ": the self-attenuating fractions of " + el->symbol + " in layer "
                           + std::to_string( layer + 1 ) + " add up to more than 1." );

    fracs.emplace_back( nuc, frac, false );
    return nuc;
  }//add_self_atten(...)


  /** Each source of the file's scene, with its age (a tied age resolved to its defining nuclide's). */
  vector<NuclideInput> nuclides_of_file( const ShieldSourceConfig &config )
  {
    vector<NuclideInput> answer;
    for( const SourceFitDef &src : config.sources )
    {
      if( !src.nuclide )
        continue;

      NuclideInput input;
      input.nuclide = src.nuclide;
      input.age = src.age;
      input.age_source = "act-shield-file";
      if( src.ageDefiningNuc && (src.ageDefiningNuc != src.nuclide) )
      {
        for( const SourceFitDef &other : config.sources )
        {
          if( other.nuclide == src.ageDefiningNuc )
            input.age = other.age;
        }
      }
      answer.push_back( input );
    }//for( const SourceFitDef &src : config.sources )

    return answer;
  }//nuclides_of_file(...)


  /** The UTF-8 path as file streams need it; on Windows they would take it to be in the code page of the computer. */
#ifdef _WIN32
  std::wstring stream_path( const string &path ) { return SpecUtils::convert_from_utf8_to_utf16( path ); }
#else
  const string &stream_path( const string &path ) { return path; }
#endif


  ShieldSourceConfig read_act_shield_file( const string &filename )
  {
    if( !SpecUtils::is_file( filename ) )
      throw runtime_error( "--act-shield-file '" + filename + "' is not a file." );

    std::ifstream input( stream_path( filename ).c_str(), ios::in | ios::binary );
    std::stringstream buffer;
    buffer << input.rdbuf();
    string contents = buffer.str();
    if( !input || contents.empty() )
      throw runtime_error( "Could not read --act-shield-file '" + filename + "'." );

    try
    {
      rapidxml::xml_document<char> doc;
      doc.parse<rapidxml::parse_normalize_whitespace | rapidxml::parse_trim_whitespace>( &contents[0] );
      const rapidxml::xml_node<char> * const base = doc.first_node( "ShieldingSourceFit" );
      if( !base )
        throw runtime_error( "it is not an Activity/Shielding Fit setup (no ShieldingSourceFit element)" );

      ShieldingSourceDisplay::ShieldingSourceDisplayState state;
      state.deSerialize( base );
      if( !state.config )
        throw runtime_error( "it has no model" );
      return *state.config;
    }catch( std::exception &e )
    {
      throw runtime_error( "Could not use --act-shield-file '" + filename + "': " + string( e.what() ) );
    }
  }//read_act_shield_file(...)


  /** The command line's FWHM, else the DRF's; see #help_text.  `windows_give_fwhm`: every window the
   caller gave has its own FWHM, so no FWHM function is needed. */
  void resolve_fwhm( Inputs &inputs, const boost::program_options::variables_map &vm, const bool windows_give_fwhm )
  {
    const bool cl_fwhm = vm.count( "fwhm" );
    const bool cl_form = vm.count( "fwhm-form" ) || vm.count( "fwhm-coefs" );
    if( cl_fwhm && cl_form )
      throw runtime_error( "Give either --fwhm, or --fwhm-form with --fwhm-coefs - not both." );

    if( !cl_fwhm && !cl_form && inputs.drf->hasResolutionInfo() )
    {
      inputs.fwhm_source = "detector response";
      inputs.fwhm_form_enum = static_cast<int>( inputs.drf->resolutionFcnType() );
      inputs.fwhm_coefs = inputs.drf->resolutionFcnCoefficients();
    }else if( !cl_fwhm && !cl_form )
    {
      if( !windows_give_fwhm )
        throw runtime_error( "The detector response has no FWHM function: give --fwhm, or --fwhm-form"
                             " with --fwhm-coefs (or a FWHM for every --window)." );
      inputs.fwhm_source = "none";
      inputs.fwhm_form = "none";
      return;
    }else
    {
      if( inputs.drf->hasResolutionInfo() )
        inputs.messages.push_back( "The command-line FWHM is used, in place of the detector response's FWHM function." );

      inputs.fwhm_source = "command line";
      if( cl_fwhm )
      {
        inputs.constant_fwhm = vm["fwhm"].as<double>();
        if( !(inputs.constant_fwhm > 0.0) || !std::isfinite( inputs.constant_fwhm ) )
          throw runtime_error( "--fwhm must be a positive number of keV." );
      }else
      {
        if( !vm.count( "fwhm-form" ) || !vm.count( "fwhm-coefs" ) )
          throw runtime_error( "--fwhm-form and --fwhm-coefs must be given together." );

        const string form = lowered( trimmed( vm["fwhm-form"].as<string>() ) );
        DetectorPeakResponse::ResolutionFnctForm fcn_form = DetectorPeakResponse::kNumResolutionFnctForm;
        if( (form == "gadras") || (form == "gadrasresolutionfcn") )
          fcn_form = DetectorPeakResponse::kGadrasResolutionFcn;
        else if( (form == "sqrt-poly") || (form == "sqrtpolynomial") )
          fcn_form = DetectorPeakResponse::kSqrtPolynomial;
        else if( (form == "sqrt-energy-plus-inverse") || (form == "sqrtenergyplusinverse") )
          fcn_form = DetectorPeakResponse::kSqrtEnergyPlusInverse;
        else if( (form == "constant-plus-sqrt-energy") || (form == "constantplussqrtenergy") )
          fcn_form = DetectorPeakResponse::kConstantPlusSqrtEnergy;
        else
          throw runtime_error( "--fwhm-form '" + vm["fwhm-form"].as<string>() + "' is not one of: gadras,"
                               " sqrt-poly, sqrt-energy-plus-inverse, constant-plus-sqrt-energy." );

        vector<string> fields;
        SpecUtils::split( fields, vm["fwhm-coefs"].as<string>(), ", " );
        for( const string &field : fields )
        {
          double value = 0.0;
          if( !to_double( field, value ) )
            throw runtime_error( "--fwhm-coefs: '" + field + "' is not a number." );
          inputs.fwhm_coefs.push_back( static_cast<float>( value ) );
        }
        if( inputs.fwhm_coefs.empty() )
          throw runtime_error( "--fwhm-coefs is empty." );

        inputs.fwhm_form_enum = static_cast<int>( fcn_form );
      }//if( cl_fwhm ) / else
    }//if( the DRF's FWHM ) / else if( none ) / else ( the command line's )

    switch( inputs.fwhm_form_enum )
    {
      case -1: inputs.fwhm_form = "constant"; break;
      case DetectorPeakResponse::kGadrasResolutionFcn:    inputs.fwhm_form = "gadras"; break;
      case DetectorPeakResponse::kSqrtPolynomial:         inputs.fwhm_form = "sqrt-poly"; break;
      case DetectorPeakResponse::kSqrtEnergyPlusInverse:  inputs.fwhm_form = "sqrt-energy-plus-inverse"; break;
      case DetectorPeakResponse::kConstantPlusSqrtEnergy: inputs.fwhm_form = "constant-plus-sqrt-energy"; break;
      default: inputs.fwhm_form = "unknown"; break;
    }

    // A usable function: positive and finite across the energies it will be asked about.
    for( const double energy : { 20.0, 60.0, 200.0, 662.0, 1332.0, 3000.0 } )
    {
      double fwhm = 0.0;
      try
      {
        fwhm = inputs.fwhm( energy );
      }catch( std::exception &e )
      {
        throw runtime_error( "The FWHM function (" + inputs.fwhm_source + ") can not be evaluated: "
                             + string( e.what() ) );
      }
      if( !(fwhm > 0.0) || !std::isfinite( fwhm ) )
        throw runtime_error( "The FWHM function (" + inputs.fwhm_source + ") gives a FWHM of "
                             + print_number( fwhm ) + " keV at " + print_number( energy ) + " keV." );
    }
  }//resolve_fwhm(...)


  /** A window from its fields: the energy (keV), then optionally the FWHM (keV; empty to use the FWHM
   function) and a label. */
  BatchCascadeFactors::WindowInput window_from_fields( vector<string> fields, const string &context )
  {
    for( string &field : fields )
      field = trimmed( field );
    if( fields.empty() || (fields.size() > 3) || fields[0].empty() )
      throw runtime_error( context + ": expected <energy>[,<fwhm>[,<label>]], in keV." );

    BatchCascadeFactors::WindowInput window;
    if( !to_double( fields[0], window.energy_keV ) || !(window.energy_keV > 0.0) )
      throw runtime_error( context + ": the energy '" + fields[0] + "' is not a positive number of keV." );
    if( (fields.size() > 1) && !fields[1].empty()
        && (!to_double( fields[1], window.fwhm_keV ) || !(window.fwhm_keV > 0.0)) )
      throw runtime_error( context + ": the FWHM '" + fields[1] + "' is not a positive number of keV." );
    if( fields.size() > 2 )
      window.label = fields[2];
    return window;
  }//window_from_fields(...)


  /** The windows of a `--windows-file`: one per line, comma- or whitespace-separated as for --window;
   '#' starts a comment, and a first row of column names (starting with a letter, and with no
   numbers) is a header - so a malformed first window is an error, as any other is. */
  vector<BatchCascadeFactors::WindowInput> read_windows_file( const string &filename )
  {
    std::ifstream input( stream_path( filename ).c_str(), ios::in | ios::binary );
    if( !input )
      throw runtime_error( "Could not open --windows-file '" + filename + "'." );

    vector<BatchCascadeFactors::WindowInput> windows;
    bool first_row = true;
    string line;
    for( size_t line_num = 1; SpecUtils::safe_get_line( input, line ); ++line_num )
    {
      // Spreadsheet "CSV UTF-8" exports start with a byte-order mark
      if( (line_num == 1) && SpecUtils::starts_with( line, "\xEF\xBB\xBF" ) )
        line.erase( 0, 3 );

      line = trimmed( line.substr( 0, line.find( '#' ) ) );
      if( line.empty() )
        continue;

      vector<string> fields;
      if( line.find( ',' ) != string::npos )
        SpecUtils::split_no_delim_compress( fields, line, "," );
      else
        SpecUtils::split( fields, line, " \t" );

      bool is_header = (first_row && !fields.front().empty()
                        && std::isalpha( static_cast<unsigned char>( fields.front()[0] ) ));
      for( size_t i = 0; is_header && (i < fields.size()); ++i )
      {
        double value = 0.0;
        is_header = !to_double( fields[i], value );
      }
      first_row = false;
      if( !is_header )
        windows.push_back( window_from_fields( fields, "--windows-file '" + filename + "', line "
                                                       + std::to_string( line_num ) ) );
    }//for( loop over lines )

    if( windows.empty() )
      throw runtime_error( "--windows-file '" + filename + "' has no windows." );
    return windows;
  }//read_windows_file(...)


  /** {energy, sigma} of the windows, in their (energy) order. */
  vector<EnergyWidth> energy_widths( const vector<LineWindow> &windows )
  {
    vector<EnergyWidth> answer;
    for( const LineWindow &w : windows )
      answer.emplace_back( w.energy, w.sigma );
    assert( std::is_sorted( begin(answer), end(answer) ) );
    return answer;
  }


  /** Each window's member lines - every line, by the fit's own rule
   (ShieldingSourceChi2Fcn::nearestClusterWindow).  `windows` must be sorted by energy. */
  vector<vector<size_t>> assign_lines( const vector<DecayLine> &lines, const vector<LineWindow> &windows,
                                       const double cluster_sigma )
  {
    const vector<EnergyWidth> ew = energy_widths( windows );
    vector<vector<size_t>> members( windows.size() );
    for( size_t i = 0; i < lines.size(); ++i )
    {
      const vector<EnergyWidth>::const_iterator pos
                = ShieldingSourceChi2Fcn::nearestClusterWindow( lines[i].info.energy_keV, ew, cluster_sigma );
      if( pos != end(ew) )
        members[static_cast<size_t>( pos - begin(ew) )].push_back( i );
    }
    return members;
  }//assign_lines(...)


  /** Every photon line of `nuc` (and its progeny) at `age`, per decay of the parent (i.e., for 1 Bq
   of the parent at that age): gammas, decay x-rays, and 2 x 511 keV per positron. */
  vector<DecayLine> decay_lines( const SandiaDecay::Nuclide *nuc, const double age )
  {
    SandiaDecay::NuclideMixture mix;
    mix.addAgedNuclideByActivity( nuc, 1.0*SandiaDecay::becquerel, age / PhysicalUnits::second );

    // The energy the fit's annihilation peaks are at (PeakDef::gammaParticleEnergy).
    const double annihilation_energy = static_cast<float>( 510.99891*SandiaDecay::keV );

    vector<DecayLine> lines;
    for( const SandiaDecay::NuclideActivityPair &nap : mix.activity( 0.0 ) )
    {
      const SandiaDecay::Nuclide * const member = nap.nuclide;
      const double member_rate = nap.activity / SandiaDecay::becquerel;   //decays per parent decay
      if( !member || !(member_rate > 0.0) )
        continue;

      for( const SandiaDecay::Transition * const trans : member->decaysToChildren )
      {
        if( !trans || !(trans->branchRatio > 0.0f) )
          continue;

        const double rate = member_rate * trans->branchRatio;
        for( size_t i = 0; i < trans->products.size(); ++i )
        {
          const SandiaDecay::RadParticle &particle = trans->products[i];

          // A pure E0 transition is stored as a gamma record, but emits no photon: SandiaDecay leaves it
          //  out of the mixture's photons, which are what the fit clusters (see the check below).
          if( (particle.type == SandiaDecay::GammaParticle) && particle.e0_verified )
            continue;

          DecayLine line;
          line.transition = trans;
          line.particle_index = static_cast<int>( i );
          switch( particle.type )
          {
            case SandiaDecay::GammaParticle:
              line.gamma_type = PeakDef::NormalGamma;
              line.info.type = "gamma";
              line.info.energy_keV = particle.energy;
              line.info.intensity = rate * particle.intensity;
              break;

            case SandiaDecay::XrayParticle:
              line.gamma_type = PeakDef::XrayGamma;
              line.info.type = "xray";
              line.info.energy_keV = particle.energy;
              line.info.intensity = rate * particle.intensity;
              break;

            case SandiaDecay::PositronParticle:
              line.gamma_type = PeakDef::AnnihilationGamma;
              line.info.type = "annihilation";
              line.info.energy_keV = annihilation_energy;
              line.info.intensity = 2.0 * rate * particle.intensity;
              break;

            default:
              continue;
          }//switch( particle.type )

          if( !(line.info.intensity > 0.0) )
            continue;

          line.info.emitter = member->symbol;
          line.info.decay = trans->parent->symbol + " -> " + (trans->child ? trans->child->symbol : string( "?" ))
                            + " (" + SandiaDecay::to_str( trans->mode ) + ")";
          lines.push_back( line );
        }//for( loop over products )
      }//for( loop over transitions )
    }//for( loop over decay-chain members )

#if( PERFORM_DEVELOPER_CHECKS )
    {
      // The same photons the fit clusters (SandiaDecay's mixture photons).
      double expected = 0.0, enumerated = 0.0;
      for( const SandiaDecay::EnergyRatePair &erp : mix.photons( 0.0 ) )
        expected += erp.numPerSecond / SandiaDecay::becquerel;
      for( const DecayLine &line : lines )
        enumerated += line.info.intensity;
      assert( fabs( expected - enumerated ) <= 1.0E-6 * std::max( 1.0E-12, expected ) );
    }
#endif

    return lines;
  }//decay_lines(...)


  /** The scene of one nuclide: it is the only source, at one unit of its activity quantity (a
   self-attenuating source keeps its mass fraction), nothing is fit, and the options are those the
   evaluation needs.  Cascades are per decay, so this is exact, and it keeps one nuclide's lines
   out of another's windows. */
  ShieldSourceConfig single_nuclide_scene( const ShieldSourceConfig &config, const NuclideInput &nuc_in )
  {
    const SandiaDecay::Nuclide * const nuc = nuc_in.nuclide;
    ShieldSourceConfig scene = config;

    const vector<SourceFitDef>::const_iterator src_pos = std::find_if( begin(config.sources), end(config.sources),
                                  [nuc]( const SourceFitDef &src ){ return src.nuclide == nuc; } );
    if( src_pos == end(config.sources) )
      throw logic_error( "single_nuclide_scene: " + nuc->symbol + " is not a source of the scene" );

    SourceFitDef src = *src_pos;
    src.activity = 1.0 * PhysicalUnits::bq;
    src.fitActivity = false;
    src.age = nuc_in.age;
    src.fitAge = false;
    src.ageDefiningNuc = nullptr;
    src.activityUncertainty.reset();
    src.ageUncertainty.reset();
    scene.sources = { src };

    for( ShieldingInfo &shield : scene.shieldings )
    {
      for( int i = 0; i < 3; ++i )
        shield.m_fitDimensions[i] = false;

      vector<TraceSourceInfo> traces;
      for( TraceSourceInfo trace : shield.m_traceSources )
      {
        if( trace.m_nuclide != nuc )
          continue;
        trace.m_fitActivity = false;
        trace.m_activity = 1.0 * PhysicalUnits::bq;
        traces.push_back( trace );
      }
      shield.m_traceSources = traces;

      // The other self-attenuating nuclides become part of their element's non-source remainder;
      //  attenuation is from the material itself, so it is unchanged.
      NuclideFractionsMap fractions;
      for( const NuclideFractionsMap::value_type &el_nucs : shield.m_nuclideFractions_ )
      {
        for( const tuple<const SandiaDecay::Nuclide *,double,bool> &t : el_nucs.second )
        {
          if( std::get<0>( t ) == nuc )
            fractions[el_nucs.first].emplace_back( nuc, std::get<1>( t ), false );
        }
      }
      shield.m_nuclideFractions_ = fractions;
    }//for( ShieldingInfo &shield : scene.shieldings )

    ShieldingSourceFitCalc::ShieldingSourceFitOptions &opts = scene.options;
    opts.correct_for_cascade_summing = true;
    opts.multiple_nucs_contribute_to_peaks = true;
    opts.account_for_decay_during_meas = false;
    opts.compute_effective_shielding = false;
    opts.random_sum.enabled = false;
    opts.back_decay.enabled = false;

    return scene;
  }//single_nuclide_scene(...)


  /** `scene` with nothing in the way: every material becomes "void" (generic layers lose their
   areal density) and air attenuation is off, with the same dimensions - so the same geometry, and
   the same detector model.  A self-attenuating or per-gram/per-cm3 source becomes a uniform
   (total-activity) trace source of the same layer; an exponential one stays exponential.  No
   cascade summing. */
  ShieldSourceConfig unshielded_twin( const ShieldSourceConfig &scene, const SandiaDecay::Nuclide *nuc )
  {
    const shared_ptr<const Material> void_material
                      = MaterialDB::materialFromNameOrFormula( "void", DecayDataBaseServer::database() );
    if( !void_material )
      throw runtime_error( "The material database has no 'void' material." );

    ShieldSourceConfig twin = scene;
    twin.options.attenuate_for_air = false;
    twin.options.correct_for_cascade_summing = false;

    for( ShieldingInfo &shield : twin.shieldings )
    {
      bool self_atten_here = false;
      for( const NuclideFractionsMap::value_type &el_nucs : shield.m_nuclideFractions_ )
      {
        for( const tuple<const SandiaDecay::Nuclide *,double,bool> &t : el_nucs.second )
          self_atten_here = (self_atten_here || (std::get<0>( t ) == nuc));
      }
      shield.m_nuclideFractions_.clear();

      if( shield.m_isGenericMaterial )
      {
        shield.m_dimensions[1] = 0.0;
        continue;
      }

      shield.m_material = void_material;
      for( TraceSourceInfo &trace : shield.m_traceSources )
      {
        if( trace.m_type != TraceActivityType::ExponentialDistribution )
          trace.m_type = TraceActivityType::TotalActivity;
      }

      if( self_atten_here )
      {
        TraceSourceInfo trace;
        trace.m_type = TraceActivityType::TotalActivity;
        trace.m_fitActivity = false;
        trace.m_nuclide = nuc;
        trace.m_activity = 1.0 * PhysicalUnits::bq;
        trace.m_relaxationDistance = 0.0f;
        shield.m_traceSources.push_back( trace );
      }
    }//for( ShieldingInfo &shield : twin.shieldings )

    for( SourceFitDef &src : twin.sources )
    {
      if( src.sourceType == ModelSourceType::Intrinsic )
        src.sourceType = ModelSourceType::Trace;
    }

    return twin;
  }//unshielded_twin(...)


  /** For pre-screening a volumetric source's sum windows: `scene` with the nuclide as a point source,
   on the detector axis at the surface of its source layers nearest the detector, with those layers
   (and the ones inside them) emptied and shrunk - the layers outside them, and air, as they were.
   The fit's point-source rates there bound the source's from above: no part of the source is
   closer, or behind less material.  (At the assembly centre, by contrast, the source's own material
   attenuates the point fully, which for a thick source underestimates sums by orders of magnitude.) */
  ShieldSourceConfig optimistic_point_scene( const ShieldSourceConfig &scene, const SandiaDecay::Nuclide *nuc )
  {
    const shared_ptr<const Material> void_material
                      = MaterialDB::materialFromNameOrFormula( "void", DecayDataBaseServer::database() );
    if( !void_material )
      throw runtime_error( "The material database has no 'void' material." );

    // The outermost layer holding the nuclide.
    size_t outer = scene.shieldings.size();
    for( size_t i = 0; i < scene.shieldings.size(); ++i )
    {
      const ShieldingInfo &shield = scene.shieldings[i];
      bool holds = false;
      for( const TraceSourceInfo &trace : shield.m_traceSources )
        holds = (holds || (trace.m_nuclide == nuc));
      for( const NuclideFractionsMap::value_type &el_nucs : shield.m_nuclideFractions_ )
      {
        for( const tuple<const SandiaDecay::Nuclide *,double,bool> &t : el_nucs.second )
          holds = (holds || (std::get<0>( t ) == nuc));
      }
      if( holds )
        outer = i;
    }//for( loop over layers )

    if( outer >= scene.shieldings.size() )
      throw logic_error( "optimistic_point_scene: no layer holds " + nuc->symbol );

    // How far those layers reach toward the detector, along its axis.
    double extent = 0.0;
    for( size_t i = 0; i <= outer; ++i )
    {
      const ShieldingInfo &shield = scene.shieldings[i];
      if( shield.m_isGenericMaterial )
        continue;

      switch( scene.geometry )
      {
        case GeometryType::Spherical:      extent += shield.m_dimensions[0]; break;   //radius / thickness
        case GeometryType::CylinderEndOn:  extent += shield.m_dimensions[1]; break;   //half-length / thickness
        case GeometryType::CylinderSideOn: extent += shield.m_dimensions[0]; break;   //radius / thickness
        case GeometryType::Rectangular:    extent += shield.m_dimensions[2]; break;   //half-depth / thickness
        case GeometryType::NumGeometryType:
          throw logic_error( "optimistic_point_scene: invalid geometry" );
      }//switch( scene.geometry )
    }//for( loop over the source's layers )

    ShieldSourceConfig opt = scene;
    opt.distance = std::max( scene.distance - extent, sm_min_probe_distance );
    opt.source_offsets[0] = opt.source_offsets[1] = 0.0;

    for( size_t i = 0; i <= outer; ++i )
    {
      ShieldingInfo &shield = opt.shieldings[i];
      shield.m_traceSources.clear();
      shield.m_nuclideFractions_.clear();
      if( shield.m_isGenericMaterial )
      {
        shield.m_dimensions[1] = 0.0;   //areal density
      }else
      {
        shield.m_material = void_material;
        for( double &dim : shield.m_dimensions )
          dim = sm_shrunk_dimension;
      }
    }//for( loop over the source's layers )

    for( SourceFitDef &src : opt.sources )
    {
      if( src.nuclide == nuc )
        src.sourceType = ModelSourceType::Point;
    }

    return opt;
  }//optimistic_point_scene(...)


  /** One synthetic peak per line window, named after its seed line (or LineWindow::other_line), as a
   user's fitted peak is. */
  vector<PeakDef> window_peaks( const vector<LineWindow> &windows, const vector<DecayLine> &lines,
                                const SandiaDecay::Nuclide *nuc )
  {
    vector<PeakDef> peaks;
    for( const LineWindow &w : windows )
    {
      PeakDef peak( w.energy, w.sigma, sm_synthetic_peak_area );
      peak.setAmplitudeUncert( std::sqrt( sm_synthetic_peak_area ) );
      if( w.line_nuclide )
      {
        const DecayLine &line = w.other_line;
        peak.setNuclearTransition( w.line_nuclide, line.transition, line.particle_index, line.gamma_type );
      }else
      {
        const DecayLine &line = lines[w.seed_line];
        peak.setNuclearTransition( nuc, line.transition, line.particle_index, line.gamma_type );
      }
      peak.useForShieldingSourceFit( true );
      assert( fabs( peak.gammaParticleEnergy() - w.energy ) < 1.0E-6 * w.energy );
      peaks.push_back( peak );
    }
    return peaks;
  }//window_peaks(...)


  /** A scene, created and (optionally) evaluated once through the fit's model. */
  struct SceneEval
  {
    shared_ptr<ShieldingSourceChi2Fcn> fcn;
    vector<double> params;
    vector<PeakDetail> log;
    double total_activity_bq = 0.0;   //of the nuclide
    double live_time = 1.0;           //seconds
  };//struct SceneEval


  SceneEval evaluate_scene( const ShieldSourceConfig &scene, const Inputs &inputs,
                            const SandiaDecay::Nuclide *nuc, const vector<PeakDef> &peaks,
                            const vector<pair<double,double>> &sum_windows, const bool with_log,
                            const shared_ptr<const CascadeSummingCalc> &reuse_cascade_calc = nullptr )
  {
    ShieldingSourceChi2Fcn::ShieldSourceInput input;
    input.config = scene;
    input.detector = inputs.drf;
    for( const PeakDef &peak : peaks )
      input.foreground_peaks.push_back( make_shared<const PeakDef>( peak ) );
    input.supplemental_options.compute = false;   //the cascade windows are exactly our peaks
    input.cascade_model.shield_scatter = inputs.shield_scatter;
    input.cascade_model.angular_correlation = inputs.angular_correlation;
    input.cascade_sum_windows = sum_windows;
    input.reuse_cascade_calc = reuse_cascade_calc;

    SceneEval answer;
    const pair<shared_ptr<ShieldingSourceChi2Fcn>, ShieldingSourceFitCalc::FitParameters> created
                                                            = ShieldingSourceChi2Fcn::create( input );
    answer.fcn = created.first;
    answer.params = created.second.values();
    if( !answer.fcn )
      throw logic_error( "evaluate_scene: no model was created" );

    if( with_log )
    {
      ShieldingSourceChi2Fcn::NucMixtureCache mixture_cache;
      answer.fcn->energy_chi_contributions( answer.params, {}, mixture_cache, &answer.log );
    }

    answer.total_activity_bq = answer.fcn->totalActivity( nuc, answer.params ) / PhysicalUnits::bq;
    answer.live_time = answer.fcn->liveTime() / PhysicalUnits::second;
    if( !(answer.total_activity_bq > 0.0) || !(answer.live_time > 0.0) )
      throw runtime_error( "The source of " + nuc->symbol + " has no activity (is its layer empty?)." );

    return answer;
  }//evaluate_scene(...)


  /** The calculation-log entry of the peak whose line is at `energy`. */
  const PeakDetail &log_entry( const vector<PeakDetail> &log, const double energy )
  {
    for( const PeakDetail &detail : log )
    {
      if( fabs( detail.decayParticleEnergy - energy ) <= 1.0E-6 * std::max( 1.0, energy ) )
        return detail;
    }
    throw logic_error( "No calculation-log entry for the window at " + print_number( energy ) + " keV." );
  }//log_entry(...)


  /** The cascade engine's window half-width (CascadeSummingCalc's rule). */
  double window_half_width( const double sigma, const double cluster_sigma )
  {
    return std::max( 0.25, cluster_sigma * sigma );
  }


  /** A window of coincidence sums only (no line of the nuclide). */
  struct SumWindow
  {
    double energy = 0.0, half_width = 0.0, fwhm = 0.0;   //keV
    size_t user_index = sm_no_index;                     //the caller's window it is, if any
  };


  /** The windows one nuclide is evaluated with. */
  struct WindowPlan
  {
    vector<LineWindow> windows;     //sorted by energy
    vector<SumWindow> sum_windows;  //sorted by energy
  };


  /** The fit's numbers for each window of a plan, in the plan's order. */
  struct PlanResults
  {
    vector<WindowResult> line_results, sum_results;
    vector<bool> centre_total_to_peak;   //per line window: its total_absolute uses the assembly centre's ratio
    bool any_incomplete = false, any_summing_applied = false;
  };


  /** Evaluates a plan's windows once, through the fit's model: the line windows as peaks, and the
   pure-sum windows as explicit cascade-sum windows; then the unshielded twin, for the transmission and
   geometric factor. */
  PlanResults evaluate_plan( const Inputs &inputs, const ShieldSourceConfig &scene, const SandiaDecay::Nuclide *nuc,
                             const vector<DecayLine> &lines, const WindowPlan &plan,
                             const shared_ptr<const CascadeSummingCalc> &reuse_cascade_calc, string &resolved_method )
  {
    const double cluster_sigma = scene.options.photopeak_cluster_sigma;
    const bool is_point = (scene.sources.front().sourceType == ModelSourceType::Point);
    const vector<LineWindow> &windows = plan.windows;
    vector<pair<double,double>> sum_windows;   //{energy, half-width}
    for( const SumWindow &sw : plan.sum_windows )
      sum_windows.emplace_back( sw.energy, sw.half_width );

    const vector<vector<size_t>> members = assign_lines( lines, windows, cluster_sigma );
    const vector<PeakDef> peaks = window_peaks( windows, lines, nuc );
    const SceneEval real = evaluate_scene( scene, inputs, nuc, peaks, sum_windows, true, reuse_cascade_calc );

    vector<pair<double,double>> all_windows;
    for( const LineWindow &w : windows )
      all_windows.emplace_back( w.energy, window_half_width( w.sigma, cluster_sigma ) );
    all_windows.insert( end(all_windows), begin(sum_windows), end(sum_windows) );
    const vector<ShieldingSourceChi2Fcn::PointCascadeWindowResult> engine
                      = real.fcn->pointSourceCascadeResults( real.params, nuc, all_windows, true );
    if( engine.size() != all_windows.size() )
      throw logic_error( "pointSourceCascadeResults: wrong number of results" );

    const vector<ShieldingSourceChi2Fcn::CascadeSumWindowRate> sum_rates
                                                    = real.fcn->cascadeSumWindowRates( real.params );
    const vector<double> eff_uncerts = real.fcn->peakEffFracUncerts();
    const vector<double> included_energies = real.fcn->includedPeakEnergies();

    const SceneEval twin = evaluate_scene( unshielded_twin( scene, nuc ), inputs, nuc, peaks, {}, true );
    const VolumetricEffMethod method = real.fcn->resolvedVolumetricEffMethod();
    if( method != twin.fcn->resolvedVolumetricEffMethod() )
      throw logic_error( "The unshielded scene resolved a different efficiency model ("
                         + string( volumetric_method_name( twin.fcn->resolvedVolumetricEffMethod() ) )
                         + ") than the real one (" + volumetric_method_name( method ) + ")." );
    resolved_method = volumetric_method_name( method );

    // Efficiencies are per emitted photon, for one total Bq of the nuclide.
    const double per_bq_s = 1.0 / (real.total_activity_bq * real.live_time);
    const double twin_per_bq_s = 1.0 / (twin.total_activity_bq * twin.live_time);

    PlanResults answer;
    for( size_t i = 0; i < windows.size(); ++i )
    {
      const LineWindow &w = windows[i];
      const PeakDetail &detail = log_entry( real.log, w.energy );
      const PeakDetail &twin_detail = log_entry( twin.log, w.energy );
      const ShieldingSourceChi2Fcn::PointCascadeWindowResult &eng = engine[i];

      WindowResult wr;
      wr.energy_keV = w.energy;
      wr.half_width_keV = window_half_width( w.sigma, cluster_sigma );
      wr.fwhm_keV = w.sigma * sm_fwhm_per_sigma;
      wr.pure_sum = false;

      double intensity = 0.0, intrinsic_sum = 0.0;
      vector<size_t> member_lines = members[i];
      std::sort( begin(member_lines), end(member_lines), [&lines]( const size_t a, const size_t b ){
        return lines[a].info.energy_keV < lines[b].info.energy_keV;
      } );
      for( const size_t index : member_lines )
      {
        LineResult line = lines[index].info;
        line.below_min_intensity = (line.intensity < inputs.min_intensity);
        intensity += line.intensity;
        intrinsic_sum += line.intensity * inputs.drf->farFieldIntrinsicEfficiency( static_cast<float>( line.energy_keV ) );
        wr.lines.push_back( line );
      }
      assert( intensity > 0.0 );

      wr.counts_per_bq_s = detail.expectedCounts * per_bq_s;
      const double net = detail.cascadeCorrApplied ? detail.cascadeNetMult : 1.0;
      wr.summing_net = net;
      wr.summing_out = detail.cascadeCorrApplied ? detail.cascadeSummingOut : 1.0;
      wr.summing_in = detail.cascadeCorrApplied ? detail.cascadeSummingIn : 0.0;
      wr.summing_factor_unc = eng.summing_factor_unc;
      wr.summing_model_complete = eng.summing_model_complete;
      if( !w.helper )
        answer.any_incomplete = (answer.any_incomplete || !eng.summing_model_complete);

#if( PERFORM_DEVELOPER_CHECKS )
      // A point source's correction is the engine's, at the same efficiencies.
      if( is_point && detail.cascadeCorrApplied )
        assert( fabs( eng.c_net - detail.cascadeNetMult ) <= 1.0E-9 * std::max( 1.0, fabs( eng.c_net ) ) );
#endif

      const double fep_absolute = (net > 0.0) ? (wr.counts_per_bq_s / net / intensity) : 0.0;
      const double fep_unshielded = twin_detail.expectedCounts * twin_per_bq_s / intensity;
      const double fep_intrinsic = intrinsic_sum / intensity;
      wr.fep_absolute = fep_absolute;
      wr.fep_intrinsic = fep_intrinsic;
      if( fep_unshielded > 0.0 )
        wr.transmission = fep_absolute / fep_unshielded;
      if( fep_intrinsic > 0.0 )
        wr.geometric_factor = fep_unshielded / fep_intrinsic;

      // Total (any-deposit) efficiency: the cascade engine's total-to-peak on the same legs.
      double total_to_peak = detail.cascadeTotalToPeak;
      answer.centre_total_to_peak.push_back( !(total_to_peak > 0.0) && !is_point );
      answer.any_summing_applied = (answer.any_summing_applied || detail.cascadeCorrApplied);
      if( !(total_to_peak > 0.0) )
        total_to_peak = eng.total_to_peak;
      if( total_to_peak > 0.0 )
        wr.total_absolute = fep_absolute * total_to_peak;

      for( size_t k = 0; (k < included_energies.size()) && (eff_uncerts.size() == included_energies.size()); ++k )
      {
        if( fabs( included_energies[k] - w.energy ) <= 1.0E-6 * std::max( 1.0, w.energy ) )
          wr.fep_rel_unc = eff_uncerts[k];
      }

      answer.line_results.push_back( wr );
    }//for( loop over line windows )

    for( size_t j = 0; j < sum_windows.size(); ++j )
    {
      const ShieldingSourceChi2Fcn::PointCascadeWindowResult &eng = engine[windows.size() + j];
      double rate = 0.0;
      for( const ShieldingSourceChi2Fcn::CascadeSumWindowRate &r : sum_rates )
      {
        if( (r.nuclide == nuc) && (r.window_energy == sum_windows[j].first) )
          rate += r.rate;
      }

      WindowResult wr;
      wr.energy_keV = sum_windows[j].first;
      wr.half_width_keV = sum_windows[j].second;
      wr.fwhm_keV = plan.sum_windows[j].fwhm;
      wr.pure_sum = true;
      wr.counts_per_bq_s = rate / real.total_activity_bq;
      wr.pure_sum_rate = wr.counts_per_bq_s;
      if( rate > 0.0 )
        wr.pure_sum_energy_keV = eng.pure_sum_energy_keV;
      wr.summing_model_complete = eng.summing_model_complete;
      answer.any_incomplete = (answer.any_incomplete || !eng.summing_model_complete);
      answer.sum_results.push_back( wr );
    }//for( loop over pure-sum windows )

    return answer;
  }//evaluate_plan(...)


  /** The caller's windows (Inputs::windows), for one nuclide.  Its lines go to the windows by the fit's
   rule, about the energies given.  A window that gets any is a line window, whose peak is assigned -
   as a fitted peak is, to the line whose energy the fit centres its window on - to the nuclide's line
   at the energy given; else to such a line of another of the run's nuclides (`others`), whose peak
   this nuclide contributes to; else, with a message, to its own line nearest the energy given.  The
   other windows are pure-sum windows, at the energy given. */
  WindowPlan user_window_plan( const Inputs &inputs, const SandiaDecay::Nuclide *nuc, const vector<DecayLine> &lines,
                               const vector<pair<const SandiaDecay::Nuclide *,vector<DecayLine>>> &others,
                               const double cluster_sigma, vector<string> &messages )
  {
    const vector<BatchCascadeFactors::WindowInput> &given = inputs.windows;
    vector<size_t> order( given.size() );
    std::iota( begin(order), end(order), size_t(0) );
    std::stable_sort( begin(order), end(order), [&given]( const size_t a, const size_t b ){
      return given[a].energy_keV < given[b].energy_keV;
    } );

    vector<EnergyWidth> ew;   //{energy, sigma}, by energy
    for( const size_t index : order )
    {
      const BatchCascadeFactors::WindowInput &w = given[index];
      const double fwhm = (w.fwhm_keV > 0.0) ? w.fwhm_keV : inputs.fwhm( w.energy_keV );
      ew.emplace_back( w.energy_keV, fwhm / sm_fwhm_per_sigma );
    }

    vector<vector<size_t>> members( ew.size() );
    for( size_t i = 0; i < lines.size(); ++i )
    {
      const vector<EnergyWidth>::const_iterator pos
                = ShieldingSourceChi2Fcn::nearestClusterWindow( lines[i].info.energy_keV, ew, cluster_sigma );
      if( pos != end(ew) )
        members[static_cast<size_t>( pos - begin(ew) )].push_back( i );
    }

    WindowPlan plan;
    bool any_own_peak = false;
    string centred;   //"given -> centre" of the windows centred on a line away from the energy given
    for( size_t k = 0; k < ew.size(); ++k )
    {
      const double energy = ew[k].first, sigma = ew[k].second;
      if( members[k].empty() )
      {
        SumWindow sw;
        sw.energy = energy;
        sw.half_width = window_half_width( sigma, cluster_sigma );
        sw.fwhm = sigma * sm_fwhm_per_sigma;
        sw.user_index = order[k];
        plan.sum_windows.push_back( sw );
        continue;
      }

      LineWindow w;
      w.sigma = sigma;
      w.user_index = order[k];

      // The line of the run's nuclides at the energy given, the nearest (then its own, then the
      //  strongest): its own member line, or another nuclide's line, whose peak this nuclide contributes to.
      size_t seed = lines.size();
      double best_diff = sm_line_match_tolerance;
      for( const size_t i : members[k] )
      {
        const double diff = fabs( lines[i].info.energy_keV - energy );
        if( (diff < best_diff) || ((diff == best_diff) && ((seed == lines.size())
                                                           || (lines[i].info.intensity > lines[seed].info.intensity))) )
        {
          seed = i;
          best_diff = diff;
        }
      }//for( loop over the window's lines )

      for( const pair<const SandiaDecay::Nuclide *,vector<DecayLine>> &other : others )
      {
        for( const DecayLine &line : other.second )
        {
          const double diff = fabs( line.info.energy_keV - energy );
          if( (diff < best_diff) || ((diff == best_diff) && (seed == lines.size())
                                     && (!w.line_nuclide || (line.info.intensity > w.other_line.info.intensity))) )
          {
            seed = lines.size();
            best_diff = diff;
            w.line_nuclide = other.first;
            w.other_line = line;
          }
        }//for( loop over the other nuclide's lines )
      }//for( loop over the other nuclides )

      // Else its own member line nearest the energy given.
      if( (seed == lines.size()) && !w.line_nuclide )
      {
        seed = members[k].front();
        for( const size_t i : members[k] )
        {
          const double diff = fabs( lines[i].info.energy_keV - energy );
          const double seed_diff = fabs( lines[seed].info.energy_keV - energy );
          if( (diff < seed_diff) || ((diff == seed_diff) && (lines[i].info.intensity > lines[seed].info.intensity)) )
            seed = i;
        }
        centred += (centred.empty() ? "" : ", ") + print_number( energy ) + " -> "
                   + print_number( lines[seed].info.energy_keV );
      }//if( no line of the run's nuclides at the energy given )

      if( w.line_nuclide )
      {
        w.energy = w.other_line.info.energy_keV;
      }else
      {
        w.seed_line = seed;
        w.energy = lines[seed].info.energy_keV;
        any_own_peak = true;
      }
      plan.windows.push_back( w );
    }//for( loop over the caller's windows )

    if( !centred.empty() )
      messages.push_back( nuc->symbol + ": no nuclide has a line at the energy of some windows, so each is centred"
                          " on the line of " + nuc->symbol + " in it nearest the energy given (the fit centres a"
                          " peak's window on the line the peak is assigned to): " + centred + " keV." );

    // The fit's sources are the nuclides of its peaks: if no window's peak is of this nuclide, add one
    //  at its strongest line clear of every window, which is not reported (it changes no other
    //  window's numbers).
    if( !any_own_peak )
    {
      const double helper_sigma = 0.01;   //keV; its window is the 0.25 keV minimum half-width
      const double helper_half_width = window_half_width( helper_sigma, cluster_sigma );
      size_t best = lines.size();
      for( size_t i = 0; i < lines.size(); ++i )
      {
        bool clear = true;
        for( const EnergyWidth &w : ew )
          clear = (clear && (fabs( lines[i].info.energy_keV - w.first )
                             > (helper_half_width + window_half_width( w.second, cluster_sigma ))));
        if( clear && ((best == lines.size()) || (lines[i].info.intensity > lines[best].info.intensity)) )
          best = i;
      }
      if( best == lines.size() )
        throw runtime_error( "no window is at one of its lines, and none of its lines is clear of the windows,"
                             " so it can not be evaluated; give the energies of its lines the peaks are"
                             " assigned to." );

      LineWindow w;
      w.seed_line = best;
      w.energy = lines[best].info.energy_keV;
      w.sigma = helper_sigma;
      w.helper = true;
      plan.windows.push_back( w );
    }//if( !any_own_peak )

    std::sort( begin(plan.windows), end(plan.windows), []( const LineWindow &a, const LineWindow &b ){
      return a.energy < b.energy;
    } );

    return plan;
  }//user_window_plan(...)


  /** The windows the tool finds for a nuclide: (a) in descending intensity, each reported line not
   already in a window (by the fit's clustering rule) starts one, centred on it; (b) coincidence-sum
   windows outside those, kept if their rate could pass the threshold (#compute_nuclide does the final
   cut, on the fit's rates).  `reuse_calc` gets the probe's cascade calculator, to reuse for a point
   source. */
  WindowPlan found_window_plan( const Inputs &inputs, const ShieldSourceConfig &scene, const NuclideInput &nuc_in,
                                const vector<DecayLine> &lines, vector<string> &messages,
                                shared_ptr<const CascadeSummingCalc> &reuse_calc )
  {
    const SandiaDecay::Nuclide * const nuc = nuc_in.nuclide;
    const double cluster_sigma = scene.options.photopeak_cluster_sigma;
    const double lo = inputs.min_energy;
    const double hi = (inputs.max_energy > inputs.min_energy) ? inputs.max_energy
                                                              : std::numeric_limits<double>::infinity();
    const auto sigma_at = [&inputs]( const double energy ) -> double {
      return inputs.fwhm( energy ) / sm_fwhm_per_sigma;
    };
    const auto half_width = [cluster_sigma]( const double sigma ) -> double {
      return window_half_width( sigma, cluster_sigma );
    };

    // (a) Line windows: in descending intensity, a reported line not already in a window (by the fit's
    //  clustering rule) starts one, centred on it.
    vector<size_t> by_intensity( lines.size() );
    std::iota( begin(by_intensity), end(by_intensity), size_t(0) );
    std::stable_sort( begin(by_intensity), end(by_intensity), [&lines]( const size_t a, const size_t b ){
      return lines[a].info.intensity > lines[b].info.intensity;
    } );

    WindowPlan plan;
    vector<LineWindow> &windows = plan.windows;   //kept sorted by energy
    const auto add_window = [&windows]( const LineWindow &w ) {
      const vector<LineWindow>::iterator pos = std::upper_bound( begin(windows), end(windows), w,
                        []( const LineWindow &a, const LineWindow &b ){ return a.energy < b.energy; } );
      windows.insert( pos, w );
    };

    for( const size_t index : by_intensity )
    {
      const DecayLine &line = lines[index];
      if( line.info.intensity < inputs.min_intensity )
        break;

      const double energy = line.info.energy_keV;
      if( (energy < lo) || (energy > hi) )
        continue;

      const vector<EnergyWidth> ew = energy_widths( windows );
      if( !ew.empty() && (ShieldingSourceChi2Fcn::nearestClusterWindow( energy, ew, cluster_sigma ) != end(ew)) )
        continue;

      LineWindow w;
      w.seed_line = index;
      w.energy = energy;
      w.sigma = sigma_at( energy );
      add_window( w );
    }//for( const size_t index : by_intensity )

    if( windows.empty() )
      return plan;

    // (b) Sum-window candidates: every energy two photons of one decay can sum to, outside the line
    //  windows, pre-screened and ranked by their rate with the fit's point-source efficiencies.  The
    //  threshold for that is from the assembly centre's rates, which are the real ones for a point
    //  source and below a volumetric source's; a volumetric source's candidates are rated with an
    //  upper bound (#optimistic_point_scene).  The cut that decides what is reported is on the fit's
    //  own rates (#compute_nuclide).
    const bool is_point = (scene.sources.front().sourceType == ModelSourceType::Point);
    const SceneEval probe = evaluate_scene( scene, inputs, nuc, window_peaks( windows, lines, nuc ), {}, false );
    std::unique_ptr<SceneEval> bound_probe;
    if( !is_point )
    {
      try
      {
        bound_probe = std::make_unique<SceneEval>( evaluate_scene( optimistic_point_scene( scene, nuc ), inputs,
                                                                   nuc, window_peaks( windows, lines, nuc ), {}, false ) );
      }catch( std::exception &e )
      {
        messages.push_back( nuc->symbol + ": its coincidence-sum rates could not be bounded (" + string( e.what() )
                            + "), so every candidate sum window was evaluated." );
      }
    }//if( !is_point )
    const shared_ptr<const CascadeSummingCalc> &calc = probe.fcn->cascadeCalc();
    if( !calc )
      throw logic_error( "The model has no cascade-summing calculator." );
    if( is_point )
      reuse_calc = calc;

    const shared_ptr<const ceelo::AnalyticCascadeModel> model = calc->cascadeModel( nuc, nuc_in.age );
    const vector<double> candidates = model
                     ? ceelo::coincidence_sum_energies( *model, lo, (std::isfinite( hi ) ? hi : 1.0E5) )
                     : vector<double>{};

    vector<pair<double,double>> rank_windows;   //{energy, half-width}: the line windows, then the candidates
    for( const LineWindow &w : windows )
      rank_windows.emplace_back( w.energy, half_width( w.sigma ) );
    const size_t num_line_windows = rank_windows.size();

    for( const double energy : candidates )
    {
      const double tol = half_width( sigma_at( energy ) );
      bool overlaps = false;
      for( size_t i = 0; i < num_line_windows; ++i )
        overlaps = (overlaps || (fabs( energy - rank_windows[i].first ) < (tol + rank_windows[i].second)));
      if( !overlaps )
        rank_windows.emplace_back( energy, tol );
    }//for( const double energy : candidates )

    const vector<vector<size_t>> members = assign_lines( lines, windows, cluster_sigma );
    const auto lines_intensity = [&lines]( const vector<size_t> &indices ) -> double {
      double sum = 0.0;
      for( const size_t i : indices )
        sum += lines[i].info.intensity;
      return sum;
    };

    struct Candidate
    {
      double energy = 0.0, tol = 0.0, rate = 0.0;
      bool found = false;
      size_t strongest_line = 0;
    };
    vector<Candidate> ranked;

    if( rank_windows.size() > num_line_windows )
    {
      const vector<ShieldingSourceChi2Fcn::PointCascadeWindowResult> pass1
                  = probe.fcn->pointSourceCascadeResults( probe.params, nuc, rank_windows, true );
      if( pass1.size() != rank_windows.size() )
        throw logic_error( "pointSourceCascadeResults: wrong number of results" );

      double r_max = 0.0;
      for( size_t i = 0; i < num_line_windows; ++i )
        r_max = std::max( r_max, lines_intensity( members[i] ) * pass1[i].eff_no_summing * pass1[i].c_net );
      const double threshold = std::min( inputs.min_sum_rate_rel * r_max, inputs.min_sum_rate );

      // The candidates' rates: the centre's for a point source, an upper bound for a volumetric one
      //  (and if there is none, no pre-screening).
      const bool prescreen = (is_point || bound_probe);
      const vector<ShieldingSourceChi2Fcn::PointCascadeWindowResult> rated = bound_probe
                  ? bound_probe->fcn->pointSourceCascadeResults( bound_probe->params, nuc, rank_windows, true )
                  : pass1;
      if( rated.size() != rank_windows.size() )
        throw logic_error( "pointSourceCascadeResults: wrong number of results" );

      for( size_t i = num_line_windows; i < rank_windows.size(); ++i )
      {
        const ShieldingSourceChi2Fcn::PointCascadeWindowResult &res = rated[i];
        Candidate cand;
        cand.energy = rank_windows[i].first;
        cand.tol = rank_windows[i].second;
        cand.found = res.found;
        if( res.found )
        {
          // A weak line the engine counts: its summing-in rate, from the decay data's lines in it.
          double intensity = 0.0, strongest = 0.0;
          for( size_t j = 0; j < lines.size(); ++j )
          {
            if( fabs( lines[j].info.energy_keV - cand.energy ) > cand.tol )
              continue;
            intensity += lines[j].info.intensity;
            if( lines[j].info.intensity > strongest )
            {
              strongest = lines[j].info.intensity;
              cand.strongest_line = j;
            }
          }//for( loop over lines )

          if( !(intensity > 0.0) )
          {
            messages.push_back( nuc->symbol + ": the window at " + print_number( cand.energy ) + " keV holds"
                                " a line the cascade model has, but the decay data does not; it is not reported." );
            continue;
          }
          cand.rate = intensity * res.eff_no_summing * res.c_in;
        }else
        {
          cand.rate = res.pure_sum_rate;
        }

        if( (cand.rate > 0.0) && (!prescreen || (cand.rate >= sm_sum_prescreen_fraction * threshold)) )
          ranked.push_back( cand );
      }//for( loop over candidates )
    }//if( there are candidates )

    std::stable_sort( begin(ranked), end(ranked), []( const Candidate &a, const Candidate &b ){
      return a.rate > b.rate;
    } );

    // Seed non-overlapping sum windows, strongest first.  One holding a weak line is a line window.
    vector<Candidate> accepted;
    for( const Candidate &cand : ranked )
    {
      bool overlaps = false;
      for( const Candidate &other : accepted )
        overlaps = (overlaps || (fabs( cand.energy - other.energy ) < (cand.tol + other.tol)));
      if( !overlaps )
        accepted.push_back( cand );
    }

    for( const Candidate &cand : accepted )
    {
      if( !cand.found )
      {
        SumWindow sw;
        sw.energy = cand.energy;
        sw.half_width = cand.tol;
        sw.fwhm = inputs.fwhm( cand.energy );
        plan.sum_windows.push_back( sw );
        continue;
      }

      LineWindow w;
      w.seed_line = cand.strongest_line;
      w.energy = lines[cand.strongest_line].info.energy_keV;
      w.sigma = sigma_at( w.energy );
      w.from_sum_candidate = true;
      add_window( w );
    }//for( const Candidate &cand : accepted )

    std::sort( begin(plan.sum_windows), end(plan.sum_windows), []( const SumWindow &a, const SumWindow &b ){
      return a.energy < b.energy;
    } );

    return plan;
  }//found_window_plan(...)


  /** `scene`, with each nuclide a window's peak is assigned to (LineWindow::line_nuclide) added as a
   point source of no activity - the fit's sources must be its peaks' nuclides - so they contribute
   nothing. */
  ShieldSourceConfig with_window_nuclides( const ShieldSourceConfig &scene, const WindowPlan &plan, const Inputs &inputs )
  {
    ShieldSourceConfig answer = scene;
    for( const LineWindow &w : plan.windows )
    {
      const SandiaDecay::Nuclide * const other = w.line_nuclide;
      if( !other || std::any_of( begin(answer.sources), end(answer.sources),
                                 [other]( const SourceFitDef &src ){ return src.nuclide == other; } ) )
        continue;

      const vector<NuclideInput>::const_iterator in = std::find_if( begin(inputs.nuclides), end(inputs.nuclides),
                                         [other]( const NuclideInput &n ){ return n.nuclide == other; } );
      if( in == end(inputs.nuclides) )
        throw logic_error( "with_window_nuclides: " + other->symbol + " is not a nuclide of the run" );

      SourceFitDef src;
      src.nuclide = other;
      src.activity = 0.0;
      src.fitActivity = false;
      src.age = in->age;
      src.fitAge = false;
      src.ageDefiningNuc = nullptr;
      src.sourceType = ModelSourceType::Point;
      answer.sources.push_back( src );
    }//for( const LineWindow &w : plan.windows )

    return answer;
  }//with_window_nuclides(...)


  NuclideResult compute_nuclide( const Inputs &inputs, const NuclideInput &nuc_in,
                                 vector<string> &messages, string &resolved_method )
  {
    const SandiaDecay::Nuclide * const nuc = nuc_in.nuclide;
    const ShieldSourceConfig scene = single_nuclide_scene( *inputs.config, nuc_in );
    const ModelSourceType source_type = scene.sources.front().sourceType;
    const bool user_windows = !inputs.windows.empty();

    NuclideResult result;
    result.nuclide = nuc;
    result.age = nuc_in.age;
    result.age_source = nuc_in.age_source;
    result.source_type = source_type_name( source_type );
    result.activity_units = "Bq (the total activity of " + nuc->symbol
                            + ((source_type == ModelSourceType::Point) ? ")" : " in the source volume)");

    const vector<DecayLine> lines = decay_lines( nuc, nuc_in.age );

    if( user_windows && lines.empty() )
    {
      messages.push_back( nuc->symbol + " emits no photons, so contributes nothing to any window." );
      for( const BatchCascadeFactors::WindowInput &given : inputs.windows )
      {
        WindowResult wr;
        wr.energy_keV = given.energy_keV;
        wr.fwhm_keV = (given.fwhm_keV > 0.0) ? given.fwhm_keV : inputs.fwhm( given.energy_keV );
        wr.half_width_keV = window_half_width( wr.fwhm_keV / sm_fwhm_per_sigma, scene.options.photopeak_cluster_sigma );
        wr.pure_sum = true;
        wr.pure_sum_rate = 0.0;
        wr.requested_energy_keV = given.energy_keV;
        wr.label = given.label;
        result.windows.push_back( wr );
      }
      return result;
    }//if( user_windows && lines.empty() )

    // The run's other nuclides' lines, for the caller's windows at them.
    vector<pair<const SandiaDecay::Nuclide *,vector<DecayLine>>> others;
    for( size_t i = 0; user_windows && (i < inputs.nuclides.size()); ++i )
    {
      if( inputs.nuclides[i].nuclide != nuc )
        others.emplace_back( inputs.nuclides[i].nuclide, decay_lines( inputs.nuclides[i].nuclide, inputs.nuclides[i].age ) );
    }

    shared_ptr<const CascadeSummingCalc> reuse_calc;
    const WindowPlan plan = user_windows
              ? user_window_plan( inputs, nuc, lines, others, scene.options.photopeak_cluster_sigma, messages )
              : found_window_plan( inputs, scene, nuc_in, lines, messages, reuse_calc );

    if( plan.windows.empty() )
    {
      messages.push_back( nuc->symbol + " has no line of at least " + print_number( inputs.min_intensity )
                          + " per decay in the energy range, so has no windows." );
      return result;
    }

    const PlanResults ev = evaluate_plan( inputs, with_window_nuclides( scene, plan, inputs ), nuc, lines, plan,
                                          reuse_calc, resolved_method );

    string centre_total_energies;  //the reported windows whose total_absolute uses the centre's total-to-peak
    const auto note_centre_total = [&]( const size_t i ) {
      if( ev.centre_total_to_peak[i] )
        centre_total_energies += (centre_total_energies.empty() ? "" : ", ") + print_number( ev.line_results[i].energy_keV );
    };

    if( user_windows )
    {
      // Every window the caller gave, in their order.
      result.windows.resize( inputs.windows.size() );
      for( size_t i = 0; i < plan.windows.size(); ++i )
      {
        if( plan.windows[i].helper )
          continue;
        result.windows[plan.windows[i].user_index] = ev.line_results[i];
        note_centre_total( i );
      }
      for( size_t j = 0; j < plan.sum_windows.size(); ++j )
        result.windows[plan.sum_windows[j].user_index] = ev.sum_results[j];

      for( size_t k = 0; k < inputs.windows.size(); ++k )
      {
        result.windows[k].requested_energy_keV = inputs.windows[k].energy_keV;
        result.windows[k].label = inputs.windows[k].label;
      }
    }else
    {
      // Keep the sum windows whose detected sum rate passes min( rel x R_max, abs ).
      double r_max = 0.0;
      for( size_t i = 0; i < plan.windows.size(); ++i )
      {
        if( !plan.windows[i].from_sum_candidate )
          r_max = std::max( r_max, ev.line_results[i].counts_per_bq_s );
      }
      const double threshold = std::min( inputs.min_sum_rate_rel * r_max, inputs.min_sum_rate );
      result.sum_rate_threshold = threshold;

      for( size_t i = 0; i < plan.windows.size(); ++i )
      {
        const WindowResult &wr = ev.line_results[i];
        if( plan.windows[i].from_sum_candidate )
        {
          const double net = wr.summing_net.value_or( 1.0 );
          const double summing_in_rate = (net > 0.0) ? (wr.counts_per_bq_s * wr.summing_in.value_or( 0.0 ) / net) : 0.0;
          if( summing_in_rate < threshold )
            continue;
        }
        result.windows.push_back( wr );
        note_centre_total( i );
      }

      for( const WindowResult &wr : ev.sum_results )
      {
        if( wr.counts_per_bq_s >= threshold )
          result.windows.push_back( wr );
      }

      std::stable_sort( begin(result.windows), end(result.windows), []( const WindowResult &a, const WindowResult &b ){
        return a.energy_keV < b.energy_keV;
      } );
    }//if( user_windows ) / else

    if( ev.any_incomplete )
      messages.push_back( nuc->symbol + ": part of its decay data has no level scheme the cascade engine"
                          " accepts, so its summing there uses the engine's pairwise model"
                          " (summing_model_complete = false); those summing factors are approximate." );
    // A volumetric source's total-to-peak is integrated with its summing correction; with no correction
    //  applied (the fit skips a nuclide whose summing is negligible) there is none to report.
    if( !centre_total_energies.empty() && !ev.any_summing_applied )
      messages.push_back( nuc->symbol + ": its summing is negligible here (an upper bound below 1E-4), so the"
                          " fit applies no volumetric summing correction (summing factors are 1), and its"
                          " total_absolute uses the total-to-peak ratio at the assembly centre." );
    else if( !centre_total_energies.empty() )
      messages.push_back( nuc->symbol + ": the source integration gave no total-to-peak ratio for the"
                          " window(s) at " + centre_total_energies + " keV, so their total_absolute uses"
                          " the ratio at the assembly centre." );

    return result;
  }//compute_nuclide(...)


  nlohmann::json optional_json( const std::optional<double> &value )
  {
    return value ? nlohmann::json( *value ) : nlohmann::json( nullptr );
  }


  nlohmann::json optional_json( const std::optional<bool> &value )
  {
    return value ? nlohmann::json( *value ) : nlohmann::json( nullptr );
  }


  nlohmann::json scene_json( const ShieldSourceConfig &config )
  {
    nlohmann::json geom;
    geom["type"] = geometry_name( config.geometry );
    geom["distance_cm"] = config.distance / PhysicalUnits::cm;
    geom["source_offsets_cm"] = { config.source_offsets[0] / PhysicalUnits::cm,
                                  config.source_offsets[1] / PhysicalUnits::cm };

    nlohmann::json shields = nlohmann::json::array();
    for( size_t i = 0; i < config.shieldings.size(); ++i )
    {
      const ShieldingInfo &shield = config.shieldings[i];
      nlohmann::json s;
      s["layer"] = i + 1;
      if( shield.m_isGenericMaterial )
      {
        s["material"] = "generic";
        s["atomic_number"] = shield.m_dimensions[0];
        s["areal_density_g_cm2"] = shield.m_dimensions[1] * PhysicalUnits::cm2 / PhysicalUnits::g;
      }else
      {
        s["material"] = shield.m_material ? shield.m_material->name : string();
        s["density_g_cm3"] = shield.m_material
                     ? (shield.m_material->density * PhysicalUnits::cm3 / PhysicalUnits::g) : 0.0;
        s["dimensions_cm"] = { shield.m_dimensions[0] / PhysicalUnits::cm, shield.m_dimensions[1] / PhysicalUnits::cm,
                               shield.m_dimensions[2] / PhysicalUnits::cm };
      }

      nlohmann::json traces = nlohmann::json::array();
      for( const TraceSourceInfo &trace : shield.m_traceSources )
      {
        nlohmann::json t;
        t["nuclide"] = trace.m_nuclide ? trace.m_nuclide->symbol : string();
        t["type"] = trace_type_name( trace.m_type );
        if( trace.m_type == TraceActivityType::ExponentialDistribution )
          t["relaxation_length_cm"] = trace.m_relaxationDistance / PhysicalUnits::cm;
        traces.push_back( t );
      }
      s["trace_sources"] = traces;

      nlohmann::json self_atten = nlohmann::json::array();
      for( const NuclideFractionsMap::value_type &el_nucs : shield.m_nuclideFractions_ )
      {
        for( const tuple<const SandiaDecay::Nuclide *,double,bool> &t : el_nucs.second )
        {
          if( !std::get<0>( t ) )
            continue;
          nlohmann::json sa;
          sa["nuclide"] = std::get<0>( t )->symbol;
          sa["element_mass_fraction"] = std::get<1>( t );
          self_atten.push_back( sa );
        }
      }
      s["self_attenuating_sources"] = self_atten;
      shields.push_back( s );
    }//for( loop over shields )
    geom["shields"] = shields;

    nlohmann::json sources = nlohmann::json::array();
    for( const SourceFitDef &src : config.sources )
    {
      nlohmann::json s;
      s["nuclide"] = src.nuclide ? src.nuclide->symbol : string();
      s["source_type"] = source_type_name( src.sourceType );
      sources.push_back( s );
    }
    geom["sources"] = sources;

    return geom;
  }//scene_json(...)


  /** A CSV field; quoted when needed. */
  string csv_field( const string &value )
  {
    if( value.find_first_of( ",\"\n" ) == string::npos )
      return value;

    string answer = "\"";
    for( const char c : value )
      answer += (c == '"') ? string( "\"\"" ) : string( 1, c );
    return answer + "\"";
  }//csv_field(...)


  string csv_number( const std::optional<double> &value )
  {
    return value ? print_number( *value ) : string();
  }


  /** The `--batch-cascade-factors` output file name(s), by format. */
  vector<pair<string,BatchCascadeFactors::OutputFormat>> output_files( const Inputs &inputs )
  {
    vector<pair<string,BatchCascadeFactors::OutputFormat>> answer;
    if( inputs.out_file.empty() )
      return answer;

    if( inputs.format != BatchCascadeFactors::OutputFormat::JsonAndCsv )
    {
      answer.emplace_back( inputs.out_file, inputs.format );
      return answer;
    }

    string stem = inputs.out_file;
    if( SpecUtils::iends_with( stem, ".json" ) )
      stem = stem.substr( 0, stem.size() - 5 );
    else if( SpecUtils::iends_with( stem, ".csv" ) )
      stem = stem.substr( 0, stem.size() - 4 );
    answer.emplace_back( stem + ".json", BatchCascadeFactors::OutputFormat::Json );
    answer.emplace_back( stem + ".csv", BatchCascadeFactors::OutputFormat::Csv );
    return answer;
  }//output_files(...)
}//namespace


namespace BatchCascadeFactors
{

double Inputs::fwhm( const double energy ) const
{
  if( constant_fwhm > 0.0 )
    return constant_fwhm;

  if( fwhm_form_enum < 0 )
    throw runtime_error( "There is no FWHM function (give --fwhm, or a FWHM for every window)." );

  return DetectorPeakResponse::peakResolutionFWHM( static_cast<float>( energy ),
                      static_cast<DetectorPeakResponse::ResolutionFnctForm>( fwhm_form_enum ), fwhm_coefs );
}//double Inputs::fwhm( const double energy ) const


std::string help_text()
{
  return
  "InterSpec --batch-cascade-factors: detection efficiencies and true-coincidence (cascade) summing\n"
  "corrections, per peak window, as the Activity/Shielding fit computes them.\n"
  "\n"
  "For a detector response (DRF), a source geometry and one or more nuclides, prints the full-energy\n"
  "efficiency of each peak window and its cascade-summing correction - the numbers the Activity/Shielding\n"
  "tool (and --batch-act-fit) would use, from the same code, evaluated once at the given geometry without\n"
  "fitting.  Each nuclide is evaluated in a scene of its own (cascades are per decay, so this is exact).\n"
  "\n"
  "Examples:\n"
  "  InterSpec --batch-cascade-factors --drf-file det.drf.xml --nuclide Co60 Ba133 --distance 10cm \\\n"
  "            --shield \"Fe: t=0.5cm\" --shield \"Pb: t=2mm\" --output-format json\n"
  "  InterSpec --batch-cascade-factors --drf-file det.drf.xml --nuclide Co60 --distance 10cm \\\n"
  "            --window 1173.228,1.62,peak1 1332.492,1.70,peak2 --output-format csv\n"
  "\n"
  "DETECTOR RESPONSE\n"
  "  --drf-file <path>    A DRF file (InterSpec XML, GADRAS directory, URI, CSV, ...).  Synonym: --det-eff-file.\n"
  "  --drf-name <name>    A DRF by name (or description), among those in --drf-file; without --drf-file, the\n"
  "                       name of one of InterSpec's built-in DRFs, or of one in the 'drfs' folder of your\n"
  "                       InterSpec data folder.  Synonym: --det-eff-name.\n"
  "                       One of these is required.  The DRF must have total-efficiency information (needed\n"
  "                       for cascade summing), and must not be a fixed-geometry DRF.\n"
  "  --fwhm <keV>         A constant peak FWHM; or a FWHM function, gadras, sqrt-poly, sqrt-energy-plus-\n"
  "  --fwhm-form <form>   inverse, or constant-plus-sqrt-energy (or the DRF XML spellings, e.g.\n"
  "  --fwhm-coefs a,b,..  SqrtPolynomial), with its coefficients (keV units).  Used in place of the DRF's FWHM\n"
  "                       function when given; one or the other is needed (unless every --window gives its\n"
  "                       FWHM).  The FWHM sets the window widths, as a fitted peak's width does.\n"
  "\n"
  "NUCLIDES AND AGES\n"
  "  --nuclide <tokens>   Nuclides, each optionally followed by its age:  --nuclide U235 20y U238 \"20 years\"\n"
  "                       or as nuclide:age (e.g., Eu152:5y).  A half-life multiple is allowed (\"3 HL\").\n"
  "                       Ages with spaces must be quoted.  A token that is both a nuclide and an age (e.g.,\n"
  "                       90y = Y-90) is an error; write Y90, or \"90 years\".  May be repeated.\n"
  "  --age <age>          The age, when there is exactly one nuclide.\n"
  "                       Without an age, the Activity/Shielding tool's default age is used\n"
  "                       (PeakDef::defaultDecayTime).  Nuclides InterSpec does not age (e.g., Co60, Cs137,\n"
  "                       Ba133, Eu152 - their spectrum does not change with age) only accept that age.\n"
  "\n"
  "GEOMETRY - either from a saved Activity/Shielding setup:\n"
  "  --act-shield-file <path>   An \".act.shield.xml\" file (exported from the Activity/Shielding tool).  Its\n"
  "                       geometry, distance, offsets, shields, sources, ages and options are used; its peaks,\n"
  "                       and what it fits, are ignored.  It can not name a DRF, so give one above.  Can not be\n"
  "                       combined with --geometry, --distance, --shield, --trace, --self-atten, --nuclide, --age.\n"
  "or from the command line:\n"
  "  --geometry <type>    spherical (default), cylinder-end-on, cylinder-side-on, or rectangular.\n"
  "  --distance <dist>    Detector face to the CENTRE of the source/shield assembly (a bare number is cm).\n"
  "  --shield <spec>      A shielding layer, innermost first; repeat for more layers:\n"
  "                         \"<material>: t=1cm\"              spherical (t = thickness; radius for layer 1)\n"
  "                         \"<material>: r=2cm, l=3cm\"       cylinder (layer 1: radius and HALF-length;\n"
  "                                                          later layers: thicknesses)\n"
  "                         \"<material>: w=1cm, h=1cm, d=1cm\" rectangular (layer 1: half-widths)\n"
  "                         \"generic: an=26, ad=10\"          atomic number and areal density (g/cm2)\n"
  "                       <material> is a material name or chemical formula (split at the last ':').\n"
  "  --trace <spec>       A trace source in a layer:  \"Cs137: layer=2, type=total\"\n"
  "                       type = total | per-cm3 | per-gram | exponential (with relax=<length>, layer 1 only).\n"
  "  --self-atten <spec>  A self-attenuating source:  \"U235: layer=1, frac=0.2\"  (frac = the nuclide's mass\n"
  "                       fraction of its element, which the layer's material must contain).\n"
  "                       Trace and self-attenuating nuclides must also be in --nuclide (for their ages); the\n"
  "                       other nuclides are point sources at the centre.\n"
  "\n"
  "PHYSICS (defaults are the Activity/Shielding tool's; e.g., --shield-scatter=false)\n"
  "  --air-attenuation=<bool>      Attenuate in air between the assembly and the detector (true).\n"
  "  --shield-scatter=<bool>       Add the shield-scatter continuum to the summing partners' total\n"
  "                                efficiency (true).\n"
  "  --angular-correlation=<bool>  Gamma-gamma angular correlation over the detector's solid angle (true).\n"
  "  --volumetric-eff-method <m>   auto (default), mc-transfer, efftran, flat-disk, or imported-grid.\n"
  "  --cluster-sigma <n>           Lines within n peak-sigma of a window's centre are counted in it (1.25).\n"
  "  With --act-shield-file, these override the file's values when given.\n"
  "\n"
  "WINDOWS (optional - by default the tool finds the windows itself, below)\n"
  "  --window <spec>      A window to report, e.g. one of your fitted peaks: \"<energy>[,<fwhm>[,<label>]]\" in\n"
  "                       keV (an empty FWHM uses the FWHM function; the label is echoed in the output).\n"
  "                       Repeat it, or list several after one --window.\n"
  "  --windows-file <path>  Windows, one per line, as for --window (or separated by spaces/tabs); '#'\n"
  "                       starts a comment, and a first row of column names (starting with a letter, with no\n"
  "                       numbers) is a header.\n"
  "                       With either, exactly these windows are reported, in the order given, for every\n"
  "                       nuclide; --min-energy, --max-energy and the sum-rate thresholds do not apply.  To get\n"
  "                       the Activity/Shielding fit's numbers, give the energy of the line each peak is\n"
  "                       assigned to (the fit centres a peak's window there, not at its fitted centroid) and\n"
  "                       the peak's fitted FWHM.  As in the fit, each nuclide's lines go to the nearest window\n"
  "                       within cluster_sigma*sigma of its centre.  A window with lines of a nuclide is centred\n"
  "                       at the energy given when that is (within 0.01 keV) a line of any of the run's nuclides -\n"
  "                       so a peak several nuclides contribute to is centred as in the fit - else on that\n"
  "                       nuclide's line in it nearest the energy given, with a message.  (So a sum peak with\n"
  "                       a weak line in it, which the fit keeps centred on the sum energy, gets approximate\n"
  "                       numbers.)  A window with none of a nuclide's lines is a pure-sum window at the energy\n"
  "                       given (pure_sum = true): its coincidence sums, which the fit only counts in a peak\n"
  "                       marked as a sum peak.\n"
  "\n"
  "THRESHOLDS (for the windows the tool finds)\n"
  "  --min-intensity <x>   Lines of at least x photons per decay start a window (1E-6).  Weaker lines in a\n"
  "                        window are still counted (as the fit counts them), and listed as below_min_intensity.\n"
  "  --min-energy <keV>    The energy range of windows; defaults to the DRF's stated range (no limit if it has\n"
  "  --max-energy <keV>    none).\n"
  "  --min-sum-rate-rel <x>  A window of coincidence sums is reported when its detected sum rate is at least\n"
  "  --min-sum-rate <x>      min( x_rel * R_max, x ) - R_max being the counts per decay of the strongest line\n"
  "                          window - with defaults 1E-7 and 1E-7 counts per decay.  Raise both to report\n"
  "                          fewer.  Candidates are pre-screened at a tenth of that before the full\n"
  "                          calculation; for a volumetric source with an upper bound on their rates (a point\n"
  "                          at the source's surface nearest the detector, none of the source in the way).\n"
  "\n"
  "OUTPUT\n"
  "  --output-format <f>      json (default), csv, or json,csv.\n"
  "  --out-file <path>        Write to this file instead of stdout.  json,csv needs it, and writes\n"
  "                           <stem>.json and <stem>.csv.\n"
  "  --overwrite-output-files Replace existing output files.\n"
  "  On any error nothing is written, a message goes to stderr, and the exit code is non-zero.\n"
  "\n"
  "THE FIELDS OF EACH WINDOW\n"
  "  label, requested_energy_keV   For a window given with --window/--windows-file: its label and energy.\n"
  "  energy_keV, half_width_keV, fwhm_keV   The window: centred on its strongest line (the line a fitted\n"
  "        peak would be assigned) - for a given window, see WINDOWS above - with the cascade engine's\n"
  "        half-width max(0.25, cluster_sigma*sigma).\n"
  "  pure_sum     True for a window holding no line of the nuclide - only coincidence sums (e.g., Ba133 at\n"
  "        437 keV).\n"
  "        A window holding any line the decay data has (even a very weak one, e.g., Co60's 2505 keV) is a\n"
  "        line window, whose summing_in carries its sums.\n"
  "  lines        Every line counted in the window (energy, intensity per decay, emitter, decay, type).\n"
  "  counts_per_bq_s   Detected counts per second, per Bq of the nuclide's total activity: the window's\n"
  "        expected counts in the fit's model, summing included.  This is the authoritative number; the\n"
  "        others break it down.\n"
  "  fep_absolute      Full-energy efficiency per emitted photon, without summing:\n"
  "                    counts_per_bq_s / summing_net / (summed intensity of the window's lines).\n"
  "  fep_intrinsic     The DRF's intrinsic efficiency, intensity-weighted over the window's lines.\n"
  "  geometric_factor  fep_absolute with nothing in the way (every material void, no air) / fep_intrinsic.\n"
  "  transmission      fep_absolute / that unshielded efficiency;  so fep_absolute = fep_intrinsic *\n"
  "                    geometric_factor * transmission.  For a volumetric source the two are not separable\n"
  "                    physically (self-attenuation varies over the source); they are defined this way.\n"
  "  total_absolute    Any-deposit efficiency per emitted photon: fep_absolute times the cascade engine's\n"
  "                    total-to-peak ratio on the same efficiency legs (source-averaged for a volumetric\n"
  "                    source).\n"
  "  summing_out, summing_in, summing_net   The cascade-summing correction (net = out + in) the fit applies\n"
  "        to the window: expected counts = net * counts without summing.  For a volumetric source, the\n"
  "        contribution-weighted mean over the source.  A nuclide whose summing is negligible (an upper bound\n"
  "        below 1E-4) gets no volumetric correction, so 1 / 0 / 1.\n"
  "  summing_factor_unc       The engine's propagated uncertainty of the summing factor; the fit's efficiency\n"
  "        functors carry no uncertainties, so it is 0 today.\n"
  "  summing_model_complete   False where the engine used its pairwise model (the decay data has no level\n"
  "        scheme it accepts for a branch); those factors are approximate.\n"
  "  fep_rel_unc       The DRF's fractional (1-sigma) efficiency uncertainty at the window, if it states one.\n"
  "  pure_sum_rate, pure_sum_energy_keV   For pure-sum windows: detected sums per decay (= counts_per_bq_s),\n"
  "        and their rate-weighted mean energy.  A volumetric source's pure sums are integrated over the\n"
  "        source the same way summing-in is applied to its lines.\n"
  "  Fields that do not apply are null (empty in the CSV).\n"
  "\n"
  "NOT MODELLED\n"
  "  - Fluorescence x-rays produced in the shielding (e.g., Pb K x-rays) are not modelled, or reported.\n"
  "  - Random (pile-up) summing, and dead time, are out of scope: these are per-decay numbers, independent\n"
  "    of the source's activity.\n";
}//std::string help_text()


Inputs parse_arguments( const std::vector<std::string> &args )
{
  namespace po = boost::program_options;

  Inputs inputs;
  for( const string &arg : args )
  {
    if( (arg == "--help") || (arg == "-h") )
    {
      inputs.show_help = true;
      return inputs;
    }
  }

  string drf_file, drf_name, age_option, act_shield_file, geometry_str, distance_str;
  string volumetric_method_str, output_format_str, windows_file;
  vector<string> nuclide_tokens, shield_specs, trace_specs, self_atten_specs, window_specs;

  po::options_description desc( "batch-cascade-factors options" );
  desc.add_options()
  ("help,h", "")
  ("batch-cascade-factors", po::value<bool>()->implicit_value(true), "")
  ("drf-file", po::value<string>(&drf_file), "")
  ("det-eff-file", po::value<string>(&drf_file), "")
  ("drf-name", po::value<string>(&drf_name), "")
  ("det-eff-name", po::value<string>(&drf_name), "")
  ("fwhm", po::value<double>(), "")
  ("fwhm-form", po::value<string>(), "")
  ("fwhm-coefs", po::value<string>(), "")
  ("nuclide", po::value<vector<string>>(&nuclide_tokens)->multitoken()->composing(), "")
  ("age", po::value<string>(&age_option), "")
  ("act-shield-file", po::value<string>(&act_shield_file), "")
  ("geometry", po::value<string>(&geometry_str), "")
  ("distance", po::value<string>(&distance_str), "")
  ("shield", po::value<vector<string>>(&shield_specs)->composing(), "")
  ("trace", po::value<vector<string>>(&trace_specs)->composing(), "")
  ("self-atten", po::value<vector<string>>(&self_atten_specs)->composing(), "")
  ("air-attenuation", po::value<bool>()->implicit_value(true), "")
  ("shield-scatter", po::value<bool>(&inputs.shield_scatter)->implicit_value(true), "")
  ("angular-correlation", po::value<bool>(&inputs.angular_correlation)->implicit_value(true), "")
  ("volumetric-eff-method", po::value<string>(&volumetric_method_str), "")
  ("cluster-sigma", po::value<double>(), "")
  ("min-intensity", po::value<double>(&inputs.min_intensity), "")
  ("min-energy", po::value<double>(), "")
  ("max-energy", po::value<double>(), "")
  ("min-sum-rate-rel", po::value<double>(&inputs.min_sum_rate_rel), "")
  ("min-sum-rate", po::value<double>(&inputs.min_sum_rate), "")
  ("window", po::value<vector<string>>(&window_specs)->multitoken()->composing(), "")
  ("windows-file", po::value<string>(&windows_file), "")
  ("output-format", po::value<string>(&output_format_str), "")
  ("out-file", po::value<string>(&inputs.out_file), "")
  ("overwrite-output-files", po::value<bool>(&inputs.overwrite_output_files)->implicit_value(true), "")
  // The launcher's own options (main.cpp, BatchMain.cpp) reach here too; they are not this mode's.
  ("config,c", po::value<string>(), "")
  ("docroot", po::value<string>(), "")
  ("userdatadir", po::value<string>(), "")
  ("static-data-dir", po::value<string>(), "")
  ("http-port", po::value<string>(), "")
  ("http-address", po::value<string>(), "")
  ("llm-config-dir", po::value<string>(), "")
  ;

  // No positional arguments: a stray token (e.g., a second nuclide given after another option,
  //  "--nuclide Co60 --distance 10cm Ba133") is an error, rather than silently dropped.
  const po::positional_options_description no_positionals;

  po::variables_map vm;
  try
  {
    po::store( po::command_line_parser( args ).options( desc ).positional( no_positionals ).run(), vm );
    po::notify( vm );
  }catch( po::too_many_positional_options_error & )
  {
    throw runtime_error( "Command line: a value was given without an option before it (positional"
                         " arguments are not accepted); to give several nuclides, list them all after"
                         " one --nuclide, or repeat --nuclide.  (see --batch-cascade-factors --help)" );
  }catch( std::exception &e )
  {
    throw runtime_error( "Command line: " + string( e.what() ) + "  (see --batch-cascade-factors --help)" );
  }

  // Detector response
  inputs.drf_file = drf_file;
  inputs.drf_name = drf_name;
  if( drf_file.empty() && drf_name.empty() )
    throw runtime_error( "A detector response is required: give --drf-file and/or --drf-name." );

  shared_ptr<DetectorPeakResponse> drf;
  try
  {
    drf = BatchActivity::init_drf_from_name( drf_file, drf_name );
  }catch( std::exception &e )
  {
    throw runtime_error( "Could not load the detector response: " + string( e.what() ) );
  }
  if( !drf || !drf->isValid() )
    throw runtime_error( "Could not load a valid detector response from --drf-file '" + drf_file
                         + "' / --drf-name '" + drf_name + "'." );
  if( drf->isFixedGeometry() )
    throw runtime_error( "The detector response '" + drf->name() + "' is for a fixed geometry; a geometry-"
                         "independent (far-field) response is needed, as the geometry is given here." );
  if( !CascadeSummingCalc::drfHasNeededInfo( drf ) )
    throw runtime_error( "The detector response '" + drf->name() + "' has no total-efficiency information,"
                         " which cascade-summing corrections need (add it, e.g., by attaching a Monte-Carlo"
                         " characterization, in the detector editor)." );
  inputs.drf = drf;

  // The caller's windows, if any: the --windows-file's, then the --window's.
  if( !windows_file.empty() )
  {
    inputs.windows = read_windows_file( windows_file );
    inputs.windows_file = windows_file;
  }
  for( const string &spec : window_specs )
  {
    vector<string> fields;
    SpecUtils::split_no_delim_compress( fields, spec, "," );
    inputs.windows.push_back( window_from_fields( fields, "--window '" + spec + "'" ) );
  }

  const bool user_windows = !inputs.windows.empty();
  if( user_windows )
  {
    for( const char *name : { "min-energy", "max-energy", "min-sum-rate-rel", "min-sum-rate" } )
    {
      if( vm.count( name ) )
        throw runtime_error( string( "--" ) + name + " does not apply with --window or --windows-file (every"
                             " window given is reported)." );
    }

    vector<double> energies;
    for( const BatchCascadeFactors::WindowInput &w : inputs.windows )
      energies.push_back( w.energy_keV );
    std::sort( begin(energies), end(energies) );
    const vector<double>::const_iterator dup = std::adjacent_find( begin(energies), end(energies),
                                   []( const double a, const double b ){ return (b - a) <= sm_line_match_tolerance; } );
    if( dup != end(energies) )
      throw runtime_error( "Two windows are given at " + print_number( *dup ) + " keV." );
  }//if( user_windows )

  const bool windows_give_fwhm = user_windows && std::all_of( begin(inputs.windows), end(inputs.windows),
                                    []( const BatchCascadeFactors::WindowInput &w ){ return (w.fwhm_keV > 0.0); } );
  resolve_fwhm( inputs, vm, windows_give_fwhm );

  // Energy range
  const bool drf_has_range = (drf->upperEnergy() > drf->lowerEnergy());
  if( user_windows && drf_has_range )
  {
    string outside;
    for( const BatchCascadeFactors::WindowInput &w : inputs.windows )
    {
      if( (w.energy_keV < drf->lowerEnergy()) || (w.energy_keV > drf->upperEnergy()) )
        outside += (outside.empty() ? "" : ", ") + print_number( w.energy_keV );
    }
    if( !outside.empty() )
      inputs.messages.push_back( "The window(s) at " + outside + " keV are outside the detector response's"
                                 " energy range (" + print_number( drf->lowerEnergy() ) + " - "
                                 + print_number( drf->upperEnergy() ) + " keV), where its efficiency is"
                                 " extrapolated." );
  }//if( user_windows && drf_has_range )
  if( vm.count( "min-energy" ) )
    inputs.min_energy = vm["min-energy"].as<double>();
  else
    inputs.min_energy = drf_has_range ? drf->lowerEnergy() : 0.0;
  if( vm.count( "max-energy" ) )
    inputs.max_energy = vm["max-energy"].as<double>();
  else
    inputs.max_energy = drf_has_range ? drf->upperEnergy() : 0.0;
  if( (!vm.count( "min-energy" ) || !vm.count( "max-energy" )) && !drf_has_range && !user_windows )
    inputs.messages.push_back( "The detector response states no energy range, so no energy limit was"
                               " applied where --min-energy/--max-energy were not given." );
  if( !(inputs.min_energy >= 0.0) || !std::isfinite( inputs.min_energy ) )
    throw runtime_error( "--min-energy must be a non-negative number of keV." );
  if( vm.count( "max-energy" ) && !(inputs.max_energy > inputs.min_energy) )
    throw runtime_error( "--max-energy must be above the minimum energy ("
                         + print_number( inputs.min_energy ) + " keV)." );

  // Thresholds
  if( !(inputs.min_intensity >= 0.0) || !std::isfinite( inputs.min_intensity ) )
    throw runtime_error( "--min-intensity must be a non-negative number." );
  if( !(inputs.min_sum_rate_rel >= 0.0) || !std::isfinite( inputs.min_sum_rate_rel ) )
    throw runtime_error( "--min-sum-rate-rel must be a non-negative number." );
  if( !(inputs.min_sum_rate >= 0.0) || !std::isfinite( inputs.min_sum_rate ) )
    throw runtime_error( "--min-sum-rate must be a non-negative number." );

  // Geometry and sources
  shared_ptr<ShieldSourceConfig> config;
  if( !act_shield_file.empty() )
  {
    const vector<string> conflicting = { "geometry", "distance", "shield", "trace", "self-atten", "nuclide", "age" };
    for( const string &name : conflicting )
    {
      if( vm.count( name ) )
        throw runtime_error( "--act-shield-file can not be combined with --" + name
                             + " (the file defines the geometry, sources, and ages)." );
    }

    config = make_shared<ShieldSourceConfig>( read_act_shield_file( act_shield_file ) );
    inputs.act_shield_file = act_shield_file;
    inputs.nuclides = nuclides_of_file( *config );
    if( inputs.nuclides.empty() )
      throw runtime_error( "--act-shield-file '" + act_shield_file + "' has no sources." );

    inputs.messages.push_back( "The geometry, shields, sources and ages are from '" + act_shield_file
                               + "'; its peaks, and what it fits, are ignored." );
    if( config->options.account_for_decay_during_meas )
      inputs.messages.push_back( "The file's 'decay during measurement' option is not used (there is no measurement)." );
    if( config->options.random_sum.enabled )
      inputs.messages.push_back( "The file's random-summing correction is not used (it is out of scope here)." );
    if( !config->options.multiple_nucs_contribute_to_peaks )
      inputs.messages.push_back( "The file's option that only a peak's own nuclide contributes to it is not"
                                 " used (each nuclide is evaluated on its own)." );
  }else
  {
    config = make_shared<ShieldSourceConfig>();
    config->geometry = geometry_str.empty() ? GeometryType::Spherical : parse_geometry( geometry_str );
    if( distance_str.empty() )
      throw runtime_error( "--distance is required (or give --act-shield-file)." );
    config->distance = parse_distance( distance_str, "--distance" );
    if( !(config->distance > 0.0) )
      throw runtime_error( "--distance must be positive." );

    for( const string &spec : shield_specs )
      config->shieldings.push_back( parse_shield( spec, config->geometry ) );

    inputs.nuclides = parse_nuclides( nuclide_tokens, age_option );
    if( inputs.nuclides.empty() )
      throw runtime_error( "No nuclides: give --nuclide (or --act-shield-file)." );

    map<const SandiaDecay::Nuclide *,ModelSourceType> source_types;
    const auto note_source = [&]( const SandiaDecay::Nuclide *nuc, const ModelSourceType type, const string &spec ) {
      if( source_types.count( nuc ) )
        throw runtime_error( nuc->symbol + " is given as a trace or self-attenuating source more than once ('"
                             + spec + "')." );
      source_types[nuc] = type;
    };
    for( const string &spec : trace_specs )
      note_source( add_trace( spec, config->shieldings ), ModelSourceType::Trace, spec );
    for( const string &spec : self_atten_specs )
      note_source( add_self_atten( spec, config->shieldings ), ModelSourceType::Intrinsic, spec );

    for( const pair<const SandiaDecay::Nuclide * const,ModelSourceType> &st : source_types )
    {
      const bool listed = std::any_of( begin(inputs.nuclides), end(inputs.nuclides),
                                   [&st]( const NuclideInput &n ){ return n.nuclide == st.first; } );
      if( !listed )
        throw runtime_error( st.first->symbol + " is a trace or self-attenuating source, so it must also be"
                             " given in --nuclide (which sets its age)." );
    }

    for( const NuclideInput &nuc_in : inputs.nuclides )
    {
      SourceFitDef src;
      src.nuclide = nuc_in.nuclide;
      src.activity = 1.0 * PhysicalUnits::bq;
      src.fitActivity = false;
      src.age = nuc_in.age;
      src.fitAge = false;
      src.ageDefiningNuc = nullptr;
      const map<const SandiaDecay::Nuclide *,ModelSourceType>::const_iterator pos = source_types.find( nuc_in.nuclide );
      src.sourceType = (pos == end(source_types)) ? ModelSourceType::Point : pos->second;
      config->sources.push_back( src );
    }
  }//if( act_shield_file ) / else

  // Physics options: the GUI's defaults, a file's values, or the command line's
  ShieldingSourceFitCalc::ShieldingSourceFitOptions &opts = config->options;
  const bool from_file = !act_shield_file.empty();
  if( vm.count( "air-attenuation" ) )
  {
    if( from_file && (opts.attenuate_for_air != vm["air-attenuation"].as<bool>()) )
      inputs.messages.push_back( "--air-attenuation overrides the file's setting." );
    opts.attenuate_for_air = vm["air-attenuation"].as<bool>();
  }
  if( vm.count( "cluster-sigma" ) )
  {
    const double cluster_sigma = vm["cluster-sigma"].as<double>();
    if( !(cluster_sigma > 0.0) || !std::isfinite( cluster_sigma ) )
      throw runtime_error( "--cluster-sigma must be a positive number." );
    if( from_file && (opts.photopeak_cluster_sigma != cluster_sigma) )
      inputs.messages.push_back( "--cluster-sigma overrides the file's value." );
    opts.photopeak_cluster_sigma = cluster_sigma;
  }
  if( !(opts.photopeak_cluster_sigma > 0.0) )
    throw runtime_error( "The photopeak cluster sigma must be positive." );
  if( !volumetric_method_str.empty() )
  {
    const VolumetricEffMethod method = parse_volumetric_method( volumetric_method_str );
    if( from_file && (opts.volumetric_eff_method != method) )
      inputs.messages.push_back( "--volumetric-eff-method overrides the file's setting." );
    opts.volumetric_eff_method = method;
  }
  inputs.volumetric_eff_method = volumetric_method_name( opts.volumetric_eff_method );
  opts.correct_for_cascade_summing = true;
  inputs.config = config;

  // Output
  const string format = lowered( trimmed( output_format_str ) );
  if( format.empty() || (format == "json") )
    inputs.format = OutputFormat::Json;
  else if( format == "csv" )
    inputs.format = OutputFormat::Csv;
  else if( (format == "json,csv") || (format == "csv,json") || (format == "both") )
    inputs.format = OutputFormat::JsonAndCsv;
  else
    throw runtime_error( "--output-format '" + output_format_str + "' is not one of: json, csv, json,csv." );
  if( (inputs.format == OutputFormat::JsonAndCsv) && inputs.out_file.empty() )
    throw runtime_error( "--output-format json,csv writes two files, so needs --out-file." );

  return inputs;
}//Inputs parse_arguments( const std::vector<std::string> &args )


Results compute( const Inputs &inputs )
{
  if( !inputs.drf || !inputs.config )
    throw logic_error( "compute: inputs are not resolved" );

  Results results;
  results.inputs = inputs;
  results.messages = inputs.messages;
  results.messages.push_back( "Fluorescence x-rays produced in the shielding are not modelled or reported;"
                              " random (pile-up) summing and dead time are out of scope." );

  for( const NuclideInput &nuc_in : inputs.nuclides )
  {
    try
    {
      results.nuclides.push_back( compute_nuclide( inputs, nuc_in, results.messages,
                                                   results.resolved_volumetric_eff_method ) );
    }catch( std::exception &e )
    {
      throw runtime_error( nuc_in.nuclide->symbol + ": " + string( e.what() ) );
    }
  }

  return results;
}//Results compute( const Inputs &inputs )


std::string to_json( const Results &results )
{
  const Inputs &inputs = results.inputs;
  nlohmann::json root;

  nlohmann::json exe;
  BatchInfoLog::add_exe_info_to_json( exe );
  root["interspec"] = exe;

  nlohmann::json in;
  nlohmann::json drf;
  drf["name"] = inputs.drf ? inputs.drf->name() : string();
  drf["drf_file"] = inputs.drf_file;
  drf["drf_name"] = inputs.drf_name;
  drf["fwhm_source"] = inputs.fwhm_source;
  drf["fwhm_form"] = inputs.fwhm_form;
  if( inputs.constant_fwhm > 0.0 )
    drf["fwhm_keV"] = inputs.constant_fwhm;
  else
    drf["fwhm_coefficients"] = inputs.fwhm_coefs;
  drf["min_energy_keV"] = inputs.min_energy;
  drf["max_energy_keV"] = (inputs.max_energy > inputs.min_energy) ? nlohmann::json( inputs.max_energy )
                                                                  : nlohmann::json( nullptr );
  in["detector"] = drf;

  nlohmann::json geometry = scene_json( *inputs.config );
  geometry["act_shield_file"] = inputs.act_shield_file.empty() ? nlohmann::json( nullptr )
                                                               : nlohmann::json( inputs.act_shield_file );
  in["geometry"] = geometry;

  nlohmann::json nuclides = nlohmann::json::array();
  for( const NuclideInput &nuc_in : inputs.nuclides )
  {
    nlohmann::json n;
    n["nuclide"] = nuc_in.nuclide->symbol;
    n["age_s"] = nuc_in.age / PhysicalUnits::second;
    n["age"] = print_age( nuc_in.age );
    n["age_source"] = nuc_in.age_source;
    nuclides.push_back( n );
  }
  in["nuclides"] = nuclides;

  // The caller's windows, or null when the tool found them.
  const bool user_windows = !inputs.windows.empty();
  nlohmann::json given = user_windows ? nlohmann::json::array() : nlohmann::json( nullptr );
  for( const BatchCascadeFactors::WindowInput &w : inputs.windows )
  {
    nlohmann::json g;
    g["energy_keV"] = w.energy_keV;
    g["fwhm_keV"] = (w.fwhm_keV > 0.0) ? nlohmann::json( w.fwhm_keV ) : nlohmann::json( nullptr );
    g["label"] = w.label;
    given.push_back( g );
  }
  in["windows"] = given;
  in["windows_file"] = inputs.windows_file.empty() ? nlohmann::json( nullptr ) : nlohmann::json( inputs.windows_file );

  const ShieldingSourceFitCalc::ShieldingSourceFitOptions &opts = inputs.config->options;
  nlohmann::json options;
  options["air_attenuation"] = opts.attenuate_for_air;
  options["shield_scatter"] = inputs.shield_scatter;
  options["angular_correlation"] = inputs.angular_correlation;
  options["volumetric_eff_method"] = inputs.volumetric_eff_method;
  options["volumetric_eff_method_resolved"] = results.resolved_volumetric_eff_method;
  options["cluster_sigma"] = opts.photopeak_cluster_sigma;
  in["options"] = options;

  nlohmann::json thresholds;
  thresholds["min_intensity"] = inputs.min_intensity;
  // The sum-window thresholds only choose the windows the tool finds.
  thresholds["min_sum_rate_rel"] = user_windows ? nlohmann::json( nullptr ) : nlohmann::json( inputs.min_sum_rate_rel );
  thresholds["min_sum_rate"] = user_windows ? nlohmann::json( nullptr ) : nlohmann::json( inputs.min_sum_rate );
  nlohmann::json effective = nlohmann::json::object();
  for( const NuclideResult &nuc : results.nuclides )
    effective[nuc.nuclide->symbol] = nuc.sum_rate_threshold;
  thresholds["sum_rate_threshold_by_nuclide"] = user_windows ? nlohmann::json( nullptr ) : effective;
  in["thresholds"] = thresholds;
  root["inputs"] = in;

  root["messages"] = results.messages;

  nlohmann::json nuc_results = nlohmann::json::array();
  for( const NuclideResult &nuc : results.nuclides )
  {
    nlohmann::json n;
    n["nuclide"] = nuc.nuclide->symbol;
    n["age_s"] = nuc.age / PhysicalUnits::second;
    n["source_type"] = nuc.source_type;
    n["activity_units"] = nuc.activity_units;

    nlohmann::json windows = nlohmann::json::array();
    for( const WindowResult &wr : nuc.windows )
    {
      nlohmann::json w;
      w["label"] = wr.label ? nlohmann::json( *wr.label ) : nlohmann::json( nullptr );
      w["requested_energy_keV"] = optional_json( wr.requested_energy_keV );
      w["energy_keV"] = wr.energy_keV;
      w["half_width_keV"] = wr.half_width_keV;
      w["fwhm_keV"] = wr.fwhm_keV;
      w["pure_sum"] = wr.pure_sum;

      nlohmann::json lines = nlohmann::json::array();
      for( const LineResult &line : wr.lines )
      {
        nlohmann::json l;
        l["energy_keV"] = line.energy_keV;
        l["intensity"] = line.intensity;
        l["emitter"] = line.emitter;
        l["decay"] = line.decay;
        l["type"] = line.type;
        l["below_min_intensity"] = line.below_min_intensity;
        lines.push_back( l );
      }
      w["lines"] = lines;

      w["fep_intrinsic"] = optional_json( wr.fep_intrinsic );
      w["geometric_factor"] = optional_json( wr.geometric_factor );
      w["transmission"] = optional_json( wr.transmission );
      w["fep_absolute"] = optional_json( wr.fep_absolute );
      w["total_absolute"] = optional_json( wr.total_absolute );
      w["summing_out"] = optional_json( wr.summing_out );
      w["summing_in"] = optional_json( wr.summing_in );
      w["summing_net"] = optional_json( wr.summing_net );
      w["summing_factor_unc"] = optional_json( wr.summing_factor_unc );
      w["summing_model_complete"] = optional_json( wr.summing_model_complete );
      w["fep_rel_unc"] = optional_json( wr.fep_rel_unc );
      w["counts_per_bq_s"] = wr.counts_per_bq_s;
      w["pure_sum_rate"] = optional_json( wr.pure_sum_rate );
      w["pure_sum_energy_keV"] = optional_json( wr.pure_sum_energy_keV );
      windows.push_back( w );
    }//for( const WindowResult &wr : nuc.windows )
    n["windows"] = windows;
    nuc_results.push_back( n );
  }//for( const NuclideResult &nuc : results.nuclides )
  root["nuclides"] = nuc_results;

  return root.dump( 2, ' ', false, nlohmann::json::error_handler_t::replace ) + "\n";
}//std::string to_json( const Results &results )


std::string to_csv( const Results &results )
{
  const Inputs &inputs = results.inputs;
  nlohmann::json exe;
  BatchInfoLog::add_exe_info_to_json( exe );

  std::ostringstream csv;
  csv << "# InterSpec --batch-cascade-factors\n";
  if( exe.contains( "InterSpecCompileDate" ) )
    csv << "# InterSpec compiled: " << exe["InterSpecCompileDate"].get<string>() << "\n";
  csv << "# Detector response: " << (inputs.drf ? inputs.drf->name() : string()) << "\n";
  csv << "# FWHM: " << inputs.fwhm_form << " (from " << inputs.fwhm_source << ")\n";
  if( !inputs.act_shield_file.empty() )
    csv << "# Geometry file: " << inputs.act_shield_file << "\n";
  if( !inputs.windows.empty() )
    csv << "# Windows: " << inputs.windows.size() << " given"
        << (inputs.windows_file.empty() ? string() : (", from " + inputs.windows_file)) << "\n";
  csv << "# Geometry: " << geometry_name( inputs.config->geometry ) << ", distance "
      << print_number( inputs.config->distance / PhysicalUnits::cm ) << " cm, "
      << inputs.config->shieldings.size() << " shield layer(s)\n";
  for( const NuclideInput &nuc_in : inputs.nuclides )
    csv << "# Nuclide " << nuc_in.nuclide->symbol << ": age " << print_age( nuc_in.age )
        << " (" << nuc_in.age_source << ")\n";
  csv << "# Options: air_attenuation=" << (inputs.config->options.attenuate_for_air ? "true" : "false")
      << ", shield_scatter=" << (inputs.shield_scatter ? "true" : "false")
      << ", angular_correlation=" << (inputs.angular_correlation ? "true" : "false")
      << ", volumetric_eff_method=" << inputs.volumetric_eff_method
      << " (resolved: " << results.resolved_volumetric_eff_method << ")"
      << ", cluster_sigma=" << print_number( inputs.config->options.photopeak_cluster_sigma ) << "\n";
  for( const string &message : results.messages )
    csv << "# Note: " << message << "\n";
  csv << "# Efficiencies are per emitted photon, for one Bq of the nuclide's total activity; lines are"
         " energy_keV:intensity:emitter:type, with a trailing :below_min for lines under --min-intensity.\n";

  csv << "nuclide,source_type,label,requested_energy_keV,energy_keV,half_width_keV,fwhm_keV,pure_sum,fep_intrinsic,geometric_factor,"
         "transmission,fep_absolute,total_absolute,summing_out,summing_in,summing_net,summing_factor_unc,"
         "summing_model_complete,fep_rel_unc,counts_per_bq_s,pure_sum_rate,pure_sum_energy_keV,lines\n";

  for( const NuclideResult &nuc : results.nuclides )
  {
    for( const WindowResult &wr : nuc.windows )
    {
      string lines;
      for( const LineResult &line : wr.lines )
      {
        lines += (lines.empty() ? "" : ";") + print_number( line.energy_keV ) + ":" + print_number( line.intensity )
                 + ":" + line.emitter + ":" + line.type + (line.below_min_intensity ? ":below_min" : "");
      }

      csv << csv_field( nuc.nuclide->symbol ) << "," << nuc.source_type
          << "," << (wr.label ? csv_field( *wr.label ) : string()) << "," << csv_number( wr.requested_energy_keV )
          << "," << print_number( wr.energy_keV ) << "," << print_number( wr.half_width_keV )
          << "," << print_number( wr.fwhm_keV ) << "," << (wr.pure_sum ? "true" : "false")
          << "," << csv_number( wr.fep_intrinsic ) << "," << csv_number( wr.geometric_factor )
          << "," << csv_number( wr.transmission ) << "," << csv_number( wr.fep_absolute )
          << "," << csv_number( wr.total_absolute ) << "," << csv_number( wr.summing_out )
          << "," << csv_number( wr.summing_in ) << "," << csv_number( wr.summing_net )
          << "," << csv_number( wr.summing_factor_unc )
          << "," << (wr.summing_model_complete ? (*wr.summing_model_complete ? "true" : "false") : "")
          << "," << csv_number( wr.fep_rel_unc ) << "," << print_number( wr.counts_per_bq_s )
          << "," << csv_number( wr.pure_sum_rate ) << "," << csv_number( wr.pure_sum_energy_keV )
          << "," << csv_field( lines ) << "\n";
    }//for( const WindowResult &wr : nuc.windows )
  }//for( const NuclideResult &nuc : results.nuclides )

  return csv.str();
}//std::string to_csv( const Results &results )


int run( const std::vector<std::string> &args, std::ostream &out, std::ostream &err )
{
  try
  {
    const Inputs inputs = parse_arguments( args );
    if( inputs.show_help )
    {
      out << help_text() << std::flush;
      return 0;
    }

    // Fail before the (possibly long) evaluation if the output can not be written.
    const vector<pair<string,OutputFormat>> files = output_files( inputs );
    for( const pair<string,OutputFormat> &file : files )
    {
      if( SpecUtils::is_file( file.first ) && !inputs.overwrite_output_files )
        throw runtime_error( "The output file '" + file.first + "' exists; use --overwrite-output-files to replace it." );
    }

    const Results results = compute( inputs );

    // Everything is serialized before anything is written, so an error leaves no partial output.
    if( files.empty() )
    {
      out << ((inputs.format == OutputFormat::Csv) ? to_csv( results ) : to_json( results )) << std::flush;
      return 0;
    }

    vector<pair<string,string>> contents;
    for( const pair<string,OutputFormat> &file : files )
      contents.emplace_back( file.first, (file.second == OutputFormat::Csv) ? to_csv( results ) : to_json( results ) );

    // Check every file can be written before truncating any, so a failure leaves them all as they were.
    for( const pair<string,string> &content : contents )
    {
      const bool existed = SpecUtils::is_file( content.first );
      bool writable = false;
      {
        std::ofstream test( stream_path( content.first ).c_str(), ios::out | ios::binary | ios::app );
        writable = static_cast<bool>( test );
      }
      if( writable && !existed )
        SpecUtils::remove_file( content.first );
      if( !writable )
        throw runtime_error( "Could not open '" + content.first + "' for writing." );
    }//for( const pair<string,string> &content : contents )

    vector<std::unique_ptr<std::ofstream>> streams;
    for( const pair<string,string> &content : contents )
    {
      streams.push_back( std::make_unique<std::ofstream>( stream_path( content.first ).c_str(), ios::out | ios::binary | ios::trunc ) );
      if( !(*streams.back()) )
        throw runtime_error( "Could not open '" + content.first + "' for writing." );
    }
    for( size_t i = 0; i < contents.size(); ++i )
    {
      (*streams[i]) << contents[i].second;
      streams[i]->flush();
      if( !(*streams[i]) )
        throw runtime_error( "Could not write '" + contents[i].first + "'." );
    }

    return 0;
  }catch( std::exception &e )
  {
    err << "Error: " << e.what() << std::endl;
    return 1;
  }
}//int run(...)

}//namespace BatchCascadeFactors
