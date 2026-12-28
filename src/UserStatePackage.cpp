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
#include <tuple>
#include <cmath>
#include <ctime>
#include <chrono>
#include <cstdio>
#include <memory>
#include <string>
#include <vector>
#include <cassert>
#include <fstream>
#include <sstream>
#include <iostream>
#include <algorithm>
#include <functional>
#include <stdexcept>

#include "rapidxml/rapidxml.hpp"
#include "rapidxml/rapidxml_print.hpp"

#include "external_libs/SpecUtils/3rdparty/nlohmann/json.hpp"

#include <Wt/WString.h>
#include <Wt/WDateTime.h>

#include "SpecUtils/DateTime.h"
#include "SpecUtils/StringAlgo.h"
#include "SpecUtils/Filesystem.h"

#include "InterSpec/SpecMeas.h"
#include "InterSpec/XmlUtils.hpp"
#include "InterSpec/ZipArchive.h"
#include "InterSpec/UserLibrary.h"
#include "InterSpec/DataBaseUtils.h"
#include "InterSpec/InterSpecUser.h"
#include "InterSpec/UserStatePackage.h"
#include "InterSpec/UserLibraryPackage.h"

using namespace std;

namespace
{
  // Path budget, so the deepest path ("app_states/<state>/tags/<tag>/spectra/<file>.n42") stays within
  //  UserLibraryPackage::Limits::maxPathLength (160 bytes).
  const size_t ns_max_folder_bytes = 40;
  const size_t ns_max_file_stem_bytes = 44;

  // A "state.xml" is small; anything near this is not one of ours.
  const size_t ns_max_state_xml_bytes = 32*1024*1024;

  // A "spectrum.xml" holds one spectrum file's fields.
  const size_t ns_max_spectrum_xml_bytes = 1024*1024;

  // A spectrum file's name and description, as read from a package (they are shown wherever the file is listed).
  const size_t ns_max_file_name_chars = 255;
  const size_t ns_max_file_description_chars = 4096;

  // At most this many tags (plus auto-saved work) per state, and spectrum files per state.
  const size_t ns_max_children = 2000;
  const size_t ns_max_files_per_state = 3 + UserState::sm_maxOtherFiles;

  const string ns_empty_string;


  /** Truncates UTF-8 text to at most `max_chars` code points. */
  string limit_utf8_chars( string text, const size_t max_chars )
  {
    size_t nchars = 0;
    for( size_t i = 0; i < text.size(); ++i )
    {
      if( (static_cast<unsigned char>( text[i] ) & 0xC0) != 0x80 )
      {
        if( nchars == max_chars )
        {
          text.resize( i );
          break;
        }
        ++nchars;
      }
    }//for( loop over bytes )
    return text;
  }//limit_utf8_chars(...)


  /** `text` with each byte that is not part of valid UTF-8, and each DEL, replaced by '_'. */
  string valid_utf8( const string &text )
  {
    string answer;
    answer.reserve( text.size() );
    for( size_t i = 0; i < text.size(); )
    {
      const unsigned char c = static_cast<unsigned char>( text[i] );
      size_t len = 0;
      if( c < 0x80 )
        len = 1;
      else if( (c >= 0xC2) && (c <= 0xDF) )
        len = 2;
      else if( (c >= 0xE0) && (c <= 0xEF) )
        len = 3;
      else if( (c >= 0xF0) && (c <= 0xF4) )
        len = 4;

      bool ok = (len > 0) && ((i + len) <= text.size());
      for( size_t j = 1; ok && (j < len); ++j )
        ok = ((static_cast<unsigned char>( text[i + j] ) & 0xC0) == 0x80);

      if( !ok || (c == 0x7F) )
      {
        answer += '_';
        i += 1;
      }else
      {
        answer.append( text, i, len );
        i += len;
      }
    }//for( loop over bytes )
    return answer;
  }//valid_utf8(...)


  /** A name usable as a folder (or, if `isFile`, as the stem of a ".n42" file) in a package, at most
   `max_bytes` long - one the importer accepts (UserLibraryPackage::checkEntryName), and does not hold back
   as private (UserLibrary::isSecretPath; e.g., a folder named "Packages").
   */
  string safe_name( const string &name, const string &fallback, const size_t max_bytes, const bool isFile )
  {
    const auto tidy = [max_bytes]( string n ) -> string {
      SpecUtils::utf8_limit_str_size( n, max_bytes );
      SpecUtils::trim( n );
      while( !n.empty() && ((n.back() == '.') || (n.back() == ' ')) )
        n.pop_back();
      return n;
    };

    const auto refused = [isFile]( const string &n ) -> bool {
      if( n.empty() || (n.front() == '.') )
        return true;
      try
      {
        UserLibraryPackage::checkEntryName( isFile ? (n + ".n42") : n, UserLibraryPackage::Limits() );
      }catch( std::exception & )
      {
        return true;
      }
      return UserLibrary::isSecretPath( isFile ? (n + ".n42") : (n + "/" + UserStatePackage::StateFileName) );
    };

    string answer = tidy( UserLibrary::sanitizeFileName( valid_utf8( name ), fallback ) );
    if( refused( answer ) )
      answer = tidy( "_" + answer );
    return refused( answer ) ? fallback : answer;
  }//safe_name(...)


  /** `name`, or "name_2", "name_3", ... - whichever is not already used (compared as file systems do). */
  string unique_name( const string &name, set<string> &used )
  {
    string answer = name;
    for( int i = 2; !used.insert( UserLibrary::collisionKey( answer ) ).second; ++i )
      answer = name + "_" + std::to_string( i );
    return answer;
  }//unique_name(...)


  string time_to_str( const Wt::WDateTime &t )
  {
    if( !t.isValid() || t.isNull() )
      return "";

    const SpecUtils::time_point_t tp
               = std::chrono::time_point_cast<std::chrono::microseconds>( t.toTimePoint() );
    if( SpecUtils::is_special( tp ) )  //spectrum files without a measurement time used to be stored as from 1970
      return "";
    return SpecUtils::to_extended_iso_string( tp ) + "Z";
  }//time_to_str(...)


  Wt::WDateTime time_from_str( string s, const char *what )
  {
    SpecUtils::trim( s );
    if( s.empty() )
      return Wt::WDateTime();

    if( (s.back() == 'Z') || (s.back() == 'z') )
      s.pop_back();

    if( s == "not-a-date-time" )  //what InterSpec used to write for a spectrum file without a measurement time
      return Wt::WDateTime();

    const SpecUtils::time_point_t tp = SpecUtils::time_from_string( s );
    if( SpecUtils::is_special( tp ) )
      throw runtime_error( string( "Invalid " ) + what + " time '" + s + "'." );

    return Wt::WDateTime::fromTimePoint(
                 std::chrono::time_point_cast<std::chrono::system_clock::duration>( tp ) );
  }//time_from_str(...)


  string double_to_str( const double value )
  {
    if( !std::isfinite( value ) )
      return "0";
    char buffer[64] = { '\0' };
    snprintf( buffer, sizeof(buffer), "%.17g", value );  //round-trips exactly
    return buffer;
  }//double_to_str(...)


  double double_from_str( const string &s, const char *what )
  {
    double answer = 0.0;
    if( !SpecUtils::parse_double( s.c_str(), s.size(), answer ) || !std::isfinite( answer ) )
      throw runtime_error( string( "Invalid value for " ) + what + ": '" + s + "'." );
    return answer;
  }//double_from_str(...)


  int int_from_str( const string &s, const char *what )
  {
    int answer = 0;
    if( !SpecUtils::parse_int( s.c_str(), s.size(), answer ) )
      throw runtime_error( string( "Invalid value for " ) + what + ": '" + s + "'." );
    return answer;
  }//int_from_str(...)


  bool bool_from_str( const string &s, const char *what )
  {
    if( SpecUtils::iequals_ascii( s, "true" ) || (s == "1") )
      return true;
    if( SpecUtils::iequals_ascii( s, "false" ) || (s == "0") )
      return false;
    throw runtime_error( string( "Invalid value for " ) + what + ": '" + s + "'." );
  }//bool_from_str(...)


  // Enumerations are written by name: some (e.g. `UserState::CurrentTab`) have values that depend on
  //  which features an InterSpec was built with.
  const vector<pair<UserState::UserStateType,const char *>> &state_type_names()
  {
    static const vector<pair<UserState::UserStateType,const char *>> names{
      { UserState::kUserSaved, "UserSaved" },
      { UserState::kUserStateAutoSavedWork, "AutoSavedWork" },
      { UserState::kEndOfSessionTemp, "EndOfSessionTemp" }
    };
    return names;
  }


  const vector<pair<UserState::CurrentTab,const char *>> &tab_names()
  {
    static const vector<pair<UserState::CurrentTab,const char *>> names{
      { UserState::kPeakInfo, "PeakInfo" },
      { UserState::kGammaLines, "GammaLines" },
      { UserState::kCalibration, "Calibration" },
      { UserState::kIsotopeSearch, "IsotopeSearch" },
      { UserState::kFileTab, "FileTab" },
#if( USE_TERMINAL_WIDGET )
      { UserState::kTerminalTab, "Terminal" },
#endif
#if( USE_REL_ACT_TOOL )
      { UserState::kRelActManualTab, "RelActManual" },
#endif
#if( USE_LLM_INTERFACE )
      { UserState::kLlmAssistantTab, "LlmAssistant" },
#endif
      { UserState::kNoTabs, "NoTabs" }
    };
    return names;
  }


  const vector<pair<UserState::SpectrumSubtractMode,const char *>> &sub_mode_names()
  {
    static const vector<pair<UserState::SpectrumSubtractMode,const char *>> names{
      { UserState::kNoSpectrumSubtract, "None" },
      { UserState::kBackgorundSubtract, "BackgroundSubtract" },
      { UserState::kContinuumSubtract, "ContinuumSubtract" }
    };
    return names;
  }


  template<class E>
  string enum_to_str( const vector<pair<E,const char *>> &names, const E value )
  {
    for( const pair<E,const char *> &n : names )
    {
      if( n.first == value )
        return n.second;
    }
    return std::to_string( static_cast<int>( value ) );
  }//enum_to_str(...)


  /** The value named; else `unknown` - for a value this InterSpec does not know, e.g. a tab another
   build has (throws instead when `unknown` is not given).
   */
  template<class E>
  E enum_from_str( const vector<pair<E,const char *>> &names, const string &s, const char *what,
                   const E *unknown = nullptr )
  {
    for( const pair<E,const char *> &n : names )
    {
      if( s == n.second )
        return n.first;
    }
    if( unknown )
      return *unknown;
    throw runtime_error( string( "Invalid value for " ) + what + ": '" + s + "'." );
  }//enum_from_str(...)


  /** A database column carried in "state.xml": its element name is the column's name. */
  template<class C>
  struct Field
  {
    const char *column;
    std::function<string( const C & )> get;
    std::function<void( C &, const string & )> set;
  };//struct Field


  // Field accessors for each member type.
  template<class C>
  Field<C> field( const char *col, std::string C::*m )
  {
    return { col, [m]( const C &c ){ return c.*m; }, [m]( C &c, const string &s ){ c.*m = s; } };
  }

  template<class C>
  Field<C> field( const char *col, Wt::WString C::*m )
  {
    return { col, [m]( const C &c ){ return (c.*m).toUTF8(); },
             [m]( C &c, const string &s ){ c.*m = Wt::WString::fromUTF8( s ); } };
  }

  template<class C>
  Field<C> field( const char *col, int C::*m )
  {
    return { col, [m]( const C &c ){ return std::to_string( c.*m ); },
             [m, col]( C &c, const string &s ){ c.*m = int_from_str( s, col ); } };
  }

  template<class C>
  Field<C> field( const char *col, double C::*m )
  {
    return { col, [m]( const C &c ){ return double_to_str( c.*m ); },
             [m, col]( C &c, const string &s ){ c.*m = double_from_str( s, col ); } };
  }

  template<class C>
  Field<C> field( const char *col, bool C::*m )
  {
    return { col, [m]( const C &c ){ return string( (c.*m) ? "true" : "false" ); },
             [m, col]( C &c, const string &s ){ c.*m = bool_from_str( s, col ); } };
  }

  template<class C>
  Field<C> field( const char *col, Wt::WDateTime C::*m )
  {
    return { col, [m]( const C &c ){ return time_to_str( c.*m ); },
             [m, col]( C &c, const string &s ){ c.*m = time_from_str( s, col ); } };
  }

  template<class C, class E>
  Field<C> enum_field( const char *col, E C::*m, const vector<pair<E,const char *>> &names, const E *unknown )
  {
    return { col, [m, &names]( const C &c ){ return enum_to_str( names, c.*m ); },
             [m, col, &names, unknown]( C &c, const string &s ){ c.*m = enum_from_str( names, s, col, unknown ); } };
  }


  /** The `UserState` columns "state.xml" carries (other than the spectrum file links, which are paths). */
  const vector<Field<UserState>> &state_fields()
  {
    static const UserState::CurrentTab ns_no_tab = UserState::kNoTabs;
    static const UserState::SpectrumSubtractMode ns_no_sub = UserState::kNoSpectrumSubtract;

    static const vector<Field<UserState>> fields{
      enum_field<UserState,UserState::UserStateType>( "StateType", &UserState::stateType, state_type_names(), nullptr ),
      field( "Name", &UserState::name ),
      field( "Description", &UserState::description ),
      field( "CreationTime", &UserState::creationTime ),
      field( "SerializeTime", &UserState::serializeTime ),
      field( "ForegroundSampleNumsCsvIds", &UserState::foregroundSampleNumsCsvIds ),
      field( "SecondForegroundSampleNumsCsvIds", &UserState::secondForegroundSampleNumsCsvIds ),
      field( "BackgroundSampleNumsCsvIds", &UserState::backgroundSampleNumsCsvIds ),
      field( "ShowingDetectorNumbersCsv", &UserState::showingDetectorNumbersCsv ),
      field( "EnergyAxisMinimum", &UserState::energyAxisMinimum ),
      field( "EnergyAxisMaximum", &UserState::energyAxisMaximum ),
      field( "CountsAxisMinimum", &UserState::countsAxisMinimum ),
      field( "CountsAxisMaximum", &UserState::countsAxisMaximum ),
      field( "DisplayBinFactor", &UserState::displayBinFactor ),
      field( "ShownDisplayFeatures", &UserState::shownDisplayFeatures ),
      enum_field<UserState,UserState::SpectrumSubtractMode>( "BackgroundSubMode", &UserState::backgroundSubMode, sub_mode_names(), &ns_no_sub ),
      enum_field<UserState,UserState::CurrentTab>( "CurrentTab", &UserState::currentTab, tab_names(), &ns_no_tab ),
      field( "GammaLinesXml", &UserState::gammaLinesXml ),
      field( "IsotopeSearchEnergiesXml", &UserState::isotopeSearchEnergiesXml ),
      field( "ShowingMarkers", &UserState::showingMarkers ),
      field( "DisabledNotifications", &UserState::disabledNotifications ),
      field( "ShowingPeakLabels", &UserState::showingPeakLabels ),
      field( "ShowingWindows", &UserState::showingWindows ),
      field( "UserOptions", &UserState::userOptionsJson ),
      field( "ColorThemeJson", &UserState::colorThemeJson ),
      field( "GammaXsToolUri", &UserState::gammaXsToolUri ),
      field( "DoseCalcToolUri", &UserState::doseCalcToolUri ),
      field( "OneOverR2ToolUri", &UserState::oneOverR2ToolUri ),
      field( "UnitsConverterToolUri", &UserState::unitsConverterToolUri ),
      field( "NucDecayInfoUri", &UserState::nucDecayInfoUri ),
      field( "EnergyRangeSumUri", &UserState::energyRangeSumUri ),
      field( "FluxToolUri", &UserState::fluxToolUri ),
      field( "DetectionSensitivityToolUri", &UserState::detectionSensitivityToolUri ),
      field( "SimpleMdaUri", &UserState::simpleMdaUri ),
      field( "DecayBatchUri", &UserState::decayBatchUri ),
      field( "Provenance", &UserState::provenance )
    };
    return fields;
  }//state_fields()


  /** The `UserFileInDb` columns "state.xml" carries for each spectrum file. */
  const vector<Field<UserFileInDb>> &file_fields()
  {
    static const vector<Field<UserFileInDb>> fields{
      field( "UploadTime", &UserFileInDb::uploadTime ),
      field( "UUID", &UserFileInDb::uuid ),
      field( "Filename", &UserFileInDb::filename ),
      field( "Description", &UserFileInDb::description ),
      field( "UserHasModified", &UserFileInDb::userHasModified ),
      field( "NumSamples", &UserFileInDb::numSamples ),
      field( "IsPassthrough", &UserFileInDb::isPassthrough ),
      field( "TotalLiveTime", &UserFileInDb::totalLiveTime ),
      field( "TotalRealTime", &UserFileInDb::totalRealTime ),
      field( "TotalGammaCounts", &UserFileInDb::totalGammaCounts ),
      field( "TotalNeutronCounts", &UserFileInDb::totalNeutronCounts ),
      field( "NumDetectors", &UserFileInDb::numDetectors ),
      field( "HasNeutronDetector", &UserFileInDb::hasNeutronDetector ),
      field( "MeasurementsStartTime", &UserFileInDb::measurementsStartTime ),
      field( "SerializeTime", &UserFileInDb::serializeTime )
    };
    return fields;
  }//file_fields()


  /** Element names given to rapidxml must outlive the document; the column names are literals. */
  template<class C>
  void write_fields( rapidxml::xml_node<char> *parent, const vector<Field<C>> &fields, const C &obj )
  {
    for( const Field<C> &f : fields )
      XmlUtils::append_string_node( parent, f.column, f.get( obj ) );
  }


  /** Sets the fields present (a missing element, e.g. from an older InterSpec, keeps the default). */
  template<class C>
  void read_fields( const rapidxml::xml_node<char> *parent, const vector<Field<C>> &fields, C &obj )
  {
    for( const Field<C> &f : fields )
    {
      const rapidxml::xml_node<char> * const node = parent->first_node( f.column );
      if( node )
        f.set( obj, SpecUtils::xml_value_str( node ) );
    }
  }//read_fields(...)


  /** Reads a spectrum file's fields from its <SpectrumFile> element; its name and description (text shown
   wherever the file is listed, and that a package from elsewhere could make any size) are bounded.
   */
  void read_file_fields( const rapidxml::xml_node<char> *node, UserFileInDb &info )
  {
    read_fields( node, file_fields(), info );
    info.filename = limit_utf8_chars( info.filename, ns_max_file_name_chars );
    info.description = limit_utf8_chars( info.description, ns_max_file_description_chars );
  }//read_file_fields(...)


  /** A path in a "state.xml" (or "spectrum.xml"; `xmlName`): relative, inside its folder, and within the
   package limits.
   */
  string checked_relative_path( const string &path, const char * const xmlName )
  {
    if( path.empty() )
      throw runtime_error( "Empty path in " + string( xmlName ) + "." );
    return UserLibraryPackage::checkEntryName( path, UserLibraryPackage::Limits() );
  }//checked_relative_path(...)


  bool read_whole_file( const string &path, string &contents, const size_t max_bytes )
  {
#ifdef _WIN32
    std::ifstream input( SpecUtils::convert_from_utf8_to_utf16( path ).c_str(), ios::in | ios::binary );
#else
    std::ifstream input( path.c_str(), ios::in | ios::binary );
#endif
    if( !input )
      return false;

    input.seekg( 0, ios::end );
    const std::streamoff size = input.tellg();
    input.seekg( 0, ios::beg );
    if( (size < 0) || (static_cast<size_t>( size ) > max_bytes) )
      return false;

    contents.resize( static_cast<size_t>( size ) );
    if( size > 0 )
      input.read( &contents[0], size );
    return !input.fail();
  }//read_whole_file(...)


  /** Throws if `data` is not N42 InterSpec can read. */
  void check_n42( const string &data, const string &path )
  {
    vector<char> buffer( begin(data), end(data) );
    buffer.push_back( '\0' );

    SpecMeas meas;
    bool loaded = false;
    try
    {
      loaded = meas.load_N42_from_data( buffer.data(), buffer.data() + data.size() );
    }catch( std::exception & )
    {
      loaded = false;
    }

    if( !loaded )
      throw runtime_error( "The spectrum file '" + path + "' could not be read." );
  }//check_n42(...)


  /** Checks a spectrum file listed in a "state.xml" (or "spectrum.xml") is in `folder`, and is not too large;
   if `readFile`, also that it is N42 InterSpec can read, and sets its contents as `f.data`.  Throws otherwise.
   */
  void check_spectrum_file( const string &folder, UserStatePackage::SpectrumFile &f, const bool readFile )
  {
    const string path = SpecUtils::append_path( folder, f.path );
    if( !SpecUtils::is_file( path ) )
      throw runtime_error( "The spectrum file '" + f.path + "' is missing." );
    if( SpecUtils::file_size( path ) >= UserFileInDb::sm_maxFileSizeBytes )
      throw runtime_error( "The spectrum file '" + f.path + "' is too large." );

    if( !readFile )
      return;

    string data;
    if( !read_whole_file( path, data, UserFileInDb::sm_maxFileSizeBytes ) )
      throw runtime_error( "Could not read the spectrum file '" + f.path + "'." );
    check_n42( data, f.path );
    f.data = make_shared<const string>( std::move( data ) );
  }//check_spectrum_file(...)


  /** rapidxml parses recursively, so deep nesting (from a hostile file) is refused before it can exhaust the
   stack; the files read here are only a few elements deep.  `what` names the file, for the message.
   */
  void check_xml_depth( const string &xml, const char *what )
  {
    int depth = 0;
    size_t close = 0;  //the next '>' (or npos), only looked for again once passed, so the time taken stays linear
    for( size_t i = 0; (i + 1) < xml.size(); ++i )
    {
      if( xml[i] != '<' )
        continue;
      const char next = xml[i + 1];
      if( next == '/' )
        depth -= 1;
      else if( (next != '!') && (next != '?') )
      {
        if( close <= i )
          close = xml.find( '>', i );
        const bool self_closing = (close != string::npos) && (close > i) && (xml[close - 1] == '/');
        if( !self_closing && (++depth > 64) )
          throw runtime_error( "Invalid " + string( what ) + ": nested too deeply." );
      }
    }//for( loop over characters )
  }//check_xml_depth(...)


  /** The name a spectrum file is given in a package: its file name, without its extension, made safe. */
  string safe_spectrum_stem( const string &filename, const size_t max_bytes, const bool isFile )
  {
    string stem = SpecUtils::filename( filename );
    const string ext = SpecUtils::file_extension( stem );
    if( !ext.empty() && (ext.size() < stem.size()) )
      stem = stem.substr( 0, stem.size() - ext.size() );
    return safe_name( stem, "spectrum", max_bytes, isFile );
  }//safe_spectrum_stem(...)


  UserStatePackage::StateInfo read_state_folder( const string &folder, const bool readFiles, const bool isChild )
  {
    using namespace UserStatePackage;

    const string xml_path = SpecUtils::append_path( folder, StateFileName );
    string xml;
    if( !read_whole_file( xml_path, xml, ns_max_state_xml_bytes ) )
      throw runtime_error( "Could not read " + string( StateFileName ) + "." );

    StateInfo info = fromStateXml( xml );
    info.folder = folder;

    const UserState::UserStateType type = info.state.stateType;
    if( isChild )
    {
      if( (type != UserState::kUserSaved) && (type != UserState::kUserStateAutoSavedWork) )
        throw runtime_error( "A tag of a state has an invalid type." );
      if( !info.children.empty() )
        throw runtime_error( "A tag of a state has its own tags." );
    }else if( type != UserState::kUserSaved )
    {
      throw runtime_error( "Not a saved state (type " + enum_to_str( state_type_names(), type ) + ")." );
    }

    for( SpectrumFile &f : info.files )
      check_spectrum_file( folder, f, readFiles );

    vector<StateInfo> children;
    for( const StateInfo &child : info.children )
    {
      const string child_folder = SpecUtils::append_path( folder, child.folder );
      if( !SpecUtils::is_directory( child_folder ) )
        throw runtime_error( "The folder '" + child.folder + "' of a tag is missing." );
      children.push_back( read_state_folder( child_folder, readFiles, true ) );
    }
    info.children = std::move( children );

    return info;
  }//read_state_folder(...)


  /** The N42 data a `UserFileInDbData` holds (without the trailing '\0' the database stores). */
  shared_ptr<const string> file_contents( const UserFileInDbData &data )
  {
    if( data.gzipCompressed )
    {
      const shared_ptr<SpecMeas> meas = data.decodeSpectrum();  //throws on error
      std::ostringstream strm;
      if( !meas->write_2012_N42( strm ) )
        throw runtime_error( "Could not write a spectrum file as N42." );
      return make_shared<const string>( strm.str() );
    }

    const FileData_t &bytes = data.fileData;
    size_t end_pos = bytes.size();
    while( (end_pos > 0) && (bytes[end_pos - 1] == 0) )
      --end_pos;
    return make_shared<const string>( reinterpret_cast<const char *>( bytes.data() ), end_pos );
  }//file_contents(...)


  /** Adds a state (from the database) to `files`, under `prefix` ("" or e.g. "tags/My Tag/"). */
  void add_state_files( Wt::Dbo::Session &session, const Wt::Dbo::ptr<UserState> &state, const long long userId,
                        const string &prefix, const vector<string> &childFolders,
                        UserStatePackage::StateFiles &answer )
  {
    using namespace UserStatePackage;

    StateInfo info;
    info.state = *state;
    for( const string &child : childFolders )
    {
      StateInfo c;
      c.folder = child;
      info.children.push_back( c );
    }

    set<string> used_names;
    map<long long,string> id_to_path;

    // Adds the file (if not already added), and returns its path
    const auto add_file = [&]( const long long id ) -> string {
      const map<long long,string>::const_iterator prev = id_to_path.find( id );
      if( prev != end(id_to_path) )
        return prev->second;

      const Wt::Dbo::ptr<UserFileInDb> file = session.find<UserFileInDb>().where( "id = ?" ).bind( id );
      if( !file || !file->user || (file->user.id() != userId) || file->filedata.empty() )
        throw runtime_error( "A spectrum file of the state '" + state->name.toUTF8() + "' is missing from the database." );

      const Wt::Dbo::ptr<UserFileInDbData> data = file->filedata.front();

      const string name = unique_name( safe_spectrum_stem( file->filename, ns_max_file_stem_bytes, true ), used_names ) + ".n42";

      SpectrumFile sf;
      sf.path = "spectra/" + name;
      sf.info = *file;
      sf.data = file_contents( *data );

      id_to_path[id] = sf.path;
      answer.files.emplace_back( prefix + sf.path, sf.data );
      info.files.push_back( sf );

      return sf.path;
    };//add_file lambda

    info.foregroundFile = (state->foregroundId >= 0) ? add_file( state->foregroundId ) : string();
    info.backgroundFile = (state->backgroundId >= 0) ? add_file( state->backgroundId ) : string();
    info.secondForegroundFile = (state->secondForegroundId >= 0) ? add_file( state->secondForegroundId ) : string();

    // The state's other (not displayed) files, in the order they are loaded.  (Copied out before any other
    //  queries are made, which could reset the collection's statement.)
    Wt::Dbo::collection<Wt::Dbo::ptr<UserFileInDb>> other_query = state->otherFiles.find().orderBy( "id" );
    const vector<Wt::Dbo::ptr<UserFileInDb>> other_files( other_query.begin(), other_query.end() );
    for( const Wt::Dbo::ptr<UserFileInDb> &file : other_files )
    {
      if( id_to_path.count( file.id() ) )
        continue;  //Shouldnt happen: an other file is never also a displayed one
      info.otherFiles.push_back( add_file( file.id() ) );
    }

    answer.files.emplace_back( prefix + StateFileName, make_shared<const string>( toStateXml( info ) ) );
  }//add_state_files(...)


  /** A state's "UserOptions" (preferences loading it applies) without those that only mean something in the
   database it came from: "ColorThemeIndex" when it is a row id of that database (negative values are the
   built-in themes), and "ColorThemeFile" (a path in that computer's user data folder).  The state's color
   theme itself is in its "ColorThemeJson".  Unchanged if there are none (or it can not be parsed).
   */
  string without_local_preferences( const string &userOptionsJson )
  {
    if( userOptionsJson.empty() )
      return userOptionsJson;

    try
    {
      nlohmann::json options = nlohmann::json::parse( userOptionsJson );
      if( !options.is_array() )
        return userOptionsJson;

      const size_t num_before = options.size();
      options.erase( std::remove_if( begin(options), end(options), []( const nlohmann::json &opt ){
          if( !opt.is_object() || !opt.contains( "name" ) || !opt["name"].is_string() )
            return false;
          const string name = opt["name"].get<string>();
          if( name == "ColorThemeFile" )
            return opt.contains( "value" ) && opt["value"].is_string() && !opt["value"].get<string>().empty();
          if( name == "ColorThemeIndex" )
            return opt.contains( "value" ) && opt["value"].is_number() && (opt["value"].get<double>() >= 0.0);
          return false;
        } ), end(options) );

      return (options.size() == num_before) ? userOptionsJson
                                            : options.dump( -1, ' ', false, nlohmann::json::error_handler_t::replace );
    }catch( std::exception & )
    {
    }
    return userOptionsJson;
  }//without_local_preferences(...)


  /** Adds a new copy of a spectrum file (read from a package) to the database, as the user's: part of a saved
   state (if `partOfState`; and, if `otherFileOfState`, as that state's other - not displayed - file), or as a
   spectrum file that is not part of any (`sessionId` is then not used: the row is marked as imported instead).
   Flushes the session, so the returned row's id is valid.
   */
  Wt::Dbo::ptr<UserFileInDb> add_file_to_db( Wt::Dbo::Session &session, const UserStatePackage::SpectrumFile &f,
                                             const Wt::Dbo::ptr<InterSpecUser> &user, const string &sessionId,
                                             const bool partOfState,
                                             const Wt::Dbo::ptr<UserState> &otherFileOfState )
  {
    assert( partOfState || !otherFileOfState );

    if( !f.data )
      throw runtime_error( "The spectrum file '" + f.path + "' was not read." );
    if( (f.data->size() + 1) > UserFileInDb::sm_maxFileSizeBytes )
      throw FileToLargeForDbException( f.data->size() + 1, UserFileInDb::sm_maxFileSizeBytes, f.info.filename );

    std::unique_ptr<UserFileInDb> file = std::make_unique<UserFileInDb>( f.info );
    file->user = user;
    file->snapshotParent.reset();
    file->otherFileOfState = otherFileOfState;  //(the copied value may be from another session)
    file->isPartOfSaveState = partOfState;
    file->uuid = file->uuid.substr( 0, UserFileInDb::sm_maxUuidLength );
    // A spectrum file that is not part of a state is marked as imported, so saving work on a saved states copy
    //  of the same file never picks it to write to (see SpectraFileHeader::writableDbEntry).
    file->sessionID = partOfState ? sessionId.substr( 0, UserFileInDb::sm_maxSessionIdLength )
                                  : string( UserFileInDb::sm_importedSessionId );
    const Wt::Dbo::ptr<UserFileInDb> dbfile = session.add( std::move( file ) );

    std::unique_ptr<UserFileInDbData> data = std::make_unique<UserFileInDbData>();
    data->fileInfo = dbfile;
    data->gzipCompressed = false;
    data->fileFormat = UserFileInDbData::k2012N42;
    data->fileData.reserve( f.data->size() + 1 );
    data->fileData.assign( begin(*f.data), end(*f.data) );
    data->fileData.push_back( 0 );  //the database copy is null-terminated (see UserFileInDbData::setFileData)
    session.add( std::move( data ) );

    session.flush();  //So `dbfile.id()` is valid

    // `UserFileInDb::persist` sets SerializeTime to "now" whenever the row is written; put back when it
    //  was really last saved.
    session.execute( "UPDATE UserFileInDb SET SerializeTime = ? WHERE id = ?" )
      .bind( f.info.serializeTime ).bind( dbfile.id() );

    return dbfile;
  }//add_file_to_db(...)


  /** Adds a state (read from a package) to the database, with a new copy of each of its spectrum files. */
  Wt::Dbo::ptr<UserState> add_state_to_db( Wt::Dbo::Session &session, const UserStatePackage::StateInfo &info,
                                           const Wt::Dbo::ptr<InterSpecUser> &user,
                                           const Wt::Dbo::ptr<UserState> &parent,
                                           const string &sessionId,
                                           const UserStatePackage::ImportSource &source )
  {
    using namespace UserStatePackage;

    std::unique_ptr<UserState> entry = std::make_unique<UserState>( info.state );
    entry->userOptionsJson = without_local_preferences( entry->userOptionsJson );
    UserState::addProvenanceEvent( entry->provenance, "imported", {
      { "package_file", source.packageFile },
      { "package_id", source.packageId },
      { "package_name", source.packageName },
      { "package_sha256", source.packageSha256 },
      { "exported_utc", source.packageCreated },
      { "exported_with", source.packageCreatedWith },
      { "imported_with", UserLibrary::createdWith() },
      { "state_saved_utc", time_to_str( info.state.serializeTime ) }  //when the copies were last the same
    } );
    entry->user = user;
    entry->snapshotTagParent = parent;
    entry->foregroundId = entry->backgroundId = entry->secondForegroundId = -1;
    entry->shieldSourceModelId = -1;
    entry->otherSpectraCsvIds.clear();
    entry->name = Wt::WString::fromUTF8( limit_utf8_chars( info.state.name.toUTF8(), 127 ) );
    entry->description = Wt::WString::fromUTF8( limit_utf8_chars( info.state.description.toUTF8(), 255 ) );

    Wt::Dbo::ptr<UserState> dbstate = session.add( std::move( entry ) );

    // The displayed files are added first, then the other files in the order listed (so the order of the
    //  new row ids keeps the order they are loaded in).
    vector<const SpectrumFile *> ordered;
    for( const SpectrumFile &f : info.files )
    {
      if( std::find( begin(info.otherFiles), end(info.otherFiles), f.path ) == end(info.otherFiles) )
        ordered.push_back( &f );
    }
    for( const string &path : info.otherFiles )
    {
      for( const SpectrumFile &f : info.files )
      {
        if( f.path == path )
          ordered.push_back( &f );
      }
    }//for( const string &path : info.otherFiles )

    map<string,long long> path_to_id;
    for( const SpectrumFile *fptr : ordered )
    {
      const SpectrumFile &f = *fptr;
      const bool is_other = (std::find( begin(info.otherFiles), end(info.otherFiles), f.path ) != end(info.otherFiles));
      const Wt::Dbo::ptr<UserFileInDb> dbfile = add_file_to_db( session, f, user, sessionId, true,
                                                               is_other ? dbstate : Wt::Dbo::ptr<UserState>() );
      path_to_id[f.path] = dbfile.id();
    }//for( loop over spectrum files )

    const auto id_of = [&path_to_id]( const string &path ) -> int {
      const map<string,long long>::const_iterator pos = path_to_id.find( path );
      return (pos == end(path_to_id)) ? -1 : static_cast<int>( pos->second );
    };

    UserState * const s = dbstate.modify();
    s->foregroundId = id_of( info.foregroundFile );
    s->backgroundId = id_of( info.backgroundFile );
    s->secondForegroundId = id_of( info.secondForegroundFile );
    session.flush();

    return dbstate;
  }//add_state_to_db(...)


  bool same_time( const Wt::WDateTime &lhs, const Wt::WDateTime &rhs )
  {
    if( !lhs.isValid() || !rhs.isValid() )
      return (lhs.isValid() == rhs.isValid());

    // The database keeps milliseconds, and export and import carry them exactly: allow only for rounding
    //  (states can be made, or saved, well within a second of each other).
    const auto diff = std::chrono::duration_cast<std::chrono::microseconds>( lhs.toTimePoint() - rhs.toTimePoint() );
    return std::abs( diff.count() ) <= 2000;
  }//same_time(...)
}//namespace


namespace UserStatePackage
{
const char * const TypeId = "app_state";
const char * const PackageFolder = "app_states";
const char * const StateFileName = "state.xml";
const char * const FileExtension = ".state.ispkg";
const int StateXmlVersion = 1;

const char * const SpectrumTypeId = "app_spectrum";
const char * const SpectrumPackageFolder = "app_spectra";
const char * const SpectrumFileName = "spectrum.xml";
const char * const SpectrumFileExtension = ".spectrum.ispkg";
const int SpectrumXmlVersion = 1;


size_t StateInfo::numBytes() const
{
  size_t answer = 0;
  for( const SpectrumFile &f : files )
    answer += f.data ? f.data->size() : size_t(0);
  for( const StateInfo &child : children )
    answer += child.numBytes();
  return answer;
}//StateInfo::numBytes()


size_t StateFiles::numBytes() const
{
  size_t answer = 0;
  for( const pair<string,shared_ptr<const string>> &f : files )
    answer += f.second ? f.second->size() : size_t(0);
  return answer;
}//StateFiles::numBytes()


std::map<long long,size_t> spectrumFileBytes( Wt::Dbo::Session &session, const long long userId )
{
  map<long long,size_t> answer;

  // SQLite gets a BLOB's length without reading it.
  typedef std::tuple<long long,long long> Row;
  const Wt::Dbo::collection<Row> rows = session.query<Row>(
      "SELECT d.UserFileInDb_id, length(d.FileData) FROM UserFileInDbData d "
      "JOIN UserFileInDb f ON f.id = d.UserFileInDb_id" )
    .where( "f.InterSpecUser_id = ?" ).bind( userId );

  for( const Row &row : rows )
    answer[std::get<0>( row )] = static_cast<size_t>( std::max( std::get<1>( row ), 0LL ) );

  return answer;
}//spectrumFileBytes(...)


std::map<long long,size_t> stateBytes( Wt::Dbo::Session &session, const long long userId,
                                       const std::map<long long,size_t> &fileBytes )
{
  // id, parent id (-1 if none), type, and the three spectrum file ids, of every state of the user.
  typedef std::tuple<long long,long long,int,int,int,int> Row;
  const Wt::Dbo::collection<Row> rows = session.query<Row>(
      "SELECT id, COALESCE(SnapshotTagParent_id, -1), StateType, ForegroundId, BackgroundId, SecondForegroundId "
      "FROM UserState" )
    .where( "InterSpecUser_id = ?" ).bind( userId );

  map<long long,set<long long>> files_of;  //top-level state id -> file ids
  map<long long,long long> top_of;          //state id -> the top-level state it is exported with
  for( const Row &row : rows )
  {
    const long long id = std::get<0>( row ), parent = std::get<1>( row );
    const int type = std::get<2>( row );

    // Only what an export carries: top-level user-saved states, their tags, and their auto-saved work.
    long long top = -1;
    if( (parent < 0) && (type == UserState::kUserSaved) )
      top = id;
    else if( (parent >= 0) && ((type == UserState::kUserSaved) || (type == UserState::kUserStateAutoSavedWork)) )
      top = parent;
    if( top < 0 )
      continue;

    top_of[id] = top;
    set<long long> &ids = files_of[top];
    for( const int file_id : { std::get<3>( row ), std::get<4>( row ), std::get<5>( row ) } )
    {
      if( file_id >= 0 )
        ids.insert( file_id );
    }
  }//for( loop over rows )

  // The other (not displayed) files of the states
  typedef std::tuple<long long,long long> OtherRow;  //state id, file id
  const Wt::Dbo::collection<OtherRow> others = session.query<OtherRow>(
      "SELECT OtherFileOfState_id, id FROM UserFileInDb" )
    .where( "InterSpecUser_id = ? AND OtherFileOfState_id IS NOT NULL" ).bind( userId );
  for( const OtherRow &row : others )
  {
    const map<long long,long long>::const_iterator pos = top_of.find( std::get<0>( row ) );
    if( pos != end(top_of) )
      files_of[pos->second].insert( std::get<1>( row ) );
  }//for( loop over other files )

  map<long long,size_t> answer;
  for( const pair<const long long,set<long long>> &state : files_of )
  {
    size_t &bytes = answer[state.first];
    for( const long long file_id : state.second )
    {
      const map<long long,size_t>::const_iterator pos = fileBytes.find( file_id );
      if( pos != end(fileBytes) )
        bytes += pos->second;
    }
  }//for( loop over states )

  return answer;
}//stateBytes(...)


std::string folderNameFor( const std::string &stateName )
{
  return safe_name( stateName, "state", ns_max_folder_bytes, false );
}


StateFiles stateFiles( DataBaseUtils::DbSession &dbsession, const long long userId, const long long stateId )
{
  DataBaseUtils::DbTransaction transaction( dbsession );
  Wt::Dbo::Session &session = *dbsession.session();

  StateFiles answer;
  try
  {
    const Wt::Dbo::ptr<UserState> state = session.find<UserState>().where( "id = ?" ).bind( stateId );
    if( !state || !state->user || (state->user.id() != userId) )
      throw runtime_error( "There is no saved state with id " + std::to_string( stateId ) + "." );
    if( (state->stateType != UserState::kUserSaved) || state->snapshotTagParent )
      throw runtime_error( "Only a saved state can be exported, not a tag or other kind of state." );

    answer.name = state->name.toUTF8();
    answer.folderName = folderNameFor( answer.name );

    // Its tags and auto-saved work, oldest first (so importing keeps their order).
    const Wt::Dbo::collection<Wt::Dbo::ptr<UserState>> kids = session.find<UserState>()
      .where( "SnapshotTagParent_id = ? AND (StateType = ? OR StateType = ?)" )
      .bind( stateId )
      .bind( static_cast<int>( UserState::kUserSaved ) )
      .bind( static_cast<int>( UserState::kUserStateAutoSavedWork ) )
      .orderBy( "id" );

    vector<pair<Wt::Dbo::ptr<UserState>,string>> children;  //child, and its folder
    set<string> used_folders;
    for( const Wt::Dbo::ptr<UserState> &kid : kids )
    {
      string folder;
      if( kid->stateType == UserState::kUserStateAutoSavedWork )
        folder = unique_name( "autosaved", used_folders );
      else
        folder = "tags/" + unique_name( safe_name( kid->name.toUTF8(), "tag", ns_max_folder_bytes, false ), used_folders );
      children.emplace_back( kid, folder );
    }

    if( children.size() > ns_max_children )
      throw runtime_error( "The state has too many tags to export." );

    vector<string> child_folders;
    for( const pair<Wt::Dbo::ptr<UserState>,string> &kid : children )
      child_folders.push_back( kid.second );

    add_state_files( session, state, userId, "", child_folders, answer );
    for( const pair<Wt::Dbo::ptr<UserState>,string> &kid : children )
      add_state_files( session, kid.first, userId, kid.second + "/", {}, answer );

    transaction.commit();
  }catch( std::exception & )
  {
    transaction.rollback();
    throw;
  }

  return answer;
}//stateFiles(...)


StateFiles spectrumFiles( DataBaseUtils::DbSession &dbsession, const long long userId, const long long fileId )
{
  DataBaseUtils::DbTransaction transaction( dbsession );
  Wt::Dbo::Session &session = *dbsession.session();

  StateFiles answer;
  try
  {
    const Wt::Dbo::ptr<UserFileInDb> file = session.find<UserFileInDb>().where( "id = ?" ).bind( fileId );
    if( !file || !file->user || (file->user.id() != userId) )
      throw runtime_error( "There is no spectrum file with id " + std::to_string( fileId ) + "." );

    // Exactly the spectrum files the "Previous..." window lists as not explicitly stored (so any it lets be
    //  checked can be exported).
    if( file->isPartOfSaveState || file->snapshotParent )
      throw runtime_error( "The spectrum file '" + file->filename + "' is part of a saved state; export that state." );
    if( file->filedata.empty() )
      throw runtime_error( "The spectrum file '" + file->filename + "' has no data in the database." );

    const Wt::Dbo::ptr<UserFileInDbData> data = file->filedata.front();

    SpectrumFile sf;
    sf.path = safe_spectrum_stem( file->filename, ns_max_file_stem_bytes, true ) + ".n42";
    sf.info = *file;
    sf.data = file_contents( *data );

    answer.name = file->filename;
    answer.folderName = safe_spectrum_stem( file->filename, ns_max_folder_bytes, false );
    answer.files.emplace_back( SpectrumFileName, make_shared<const string>( toSpectrumXml( sf ) ) );
    answer.files.emplace_back( sf.path, sf.data );

    transaction.commit();
  }catch( std::exception & )
  {
    transaction.rollback();
    throw;
  }

  return answer;
}//spectrumFiles(...)


std::string folderSha256( const StateFiles &files )
{
  vector<pair<string,string>> hashes;
  for( const pair<string,shared_ptr<const string>> &f : files.files )
  {
    const string &data = f.second ? *f.second : ns_empty_string;
    hashes.emplace_back( f.first, UserLibrary::sha256OfData( data.data(), data.size() ) );
  }
  return UserLibrary::sha256OfFileHashes( hashes );
}//folderSha256(...)


std::string bytesText( const size_t bytes )
{
  const double b = static_cast<double>( bytes );
  if( bytes < 1024 )
    return std::to_string( bytes ) + " B";
  if( b < 1024.0*1024.0 )
    return SpecUtils::printCompact( b / 1024.0, 3 ) + " kB";
  if( b < 1024.0*1024.0*1024.0 )
    return SpecUtils::printCompact( b / (1024.0*1024.0), 3 ) + " MB";
  return SpecUtils::printCompact( b / (1024.0*1024.0*1024.0), 3 ) + " GB";
}//bytesText(...)


std::string packageFileName( const std::vector<std::string> &stateNames,
                             const std::vector<std::string> &spectrumNames )
{
  if( (stateNames.size() == 1) && spectrumNames.empty() )
    return UserLibrary::sanitizeFileName( stateNames.front(), "InterSpec state" ) + FileExtension;

  if( stateNames.empty() && (spectrumNames.size() == 1) )
  {
    // Without the spectrum file's own extension: "Ba133.n42.spectrum.ispkg" reads as an N42 file.
    string stem = SpecUtils::filename( spectrumNames.front() );
    const string ext = SpecUtils::file_extension( stem );
    if( !ext.empty() && (ext.size() < stem.size()) )
      stem = stem.substr( 0, stem.size() - ext.size() );
    return UserLibrary::sanitizeFileName( valid_utf8( stem ), "InterSpec spectrum" ) + SpectrumFileExtension;
  }

  const std::time_t t = std::time( nullptr );
  std::tm tm{};
#ifdef _WIN32
  localtime_s( &tm, &t );
#else
  localtime_r( &t, &tm );
#endif
  char date[16] = { '\0' };
  std::strftime( date, sizeof(date), "%Y%m%d", &tm );
  return string( stateNames.empty() ? "user_spectra_" : "user_states_" ) + date + "_InterSpec.ispkg";
}//packageFileName(...)


void writePackage( DataBaseUtils::DbSession &session, const long long userId,
                   const std::vector<long long> &stateIds, std::ostream &output )
{
  writePackage( session, userId, stateIds, vector<long long>(), output );
}


void writePackage( DataBaseUtils::DbSession &session, const long long userId,
                   const std::vector<long long> &stateIds,
                   const std::vector<long long> &spectrumFileIds, std::ostream &output )
{
  if( stateIds.empty() && spectrumFileIds.empty() )
    throw runtime_error( "Nothing to export." );

  const UserLibraryPackage::Limits limits;

  // A saved state, or a spectrum file that is not part of one: an item of the package, in a folder of its own.
  struct Entry
  {
    const char *type;
    string folder;   //in the package, e.g. "app_states/My State"
    StateFiles files;
  };//struct Entry

  vector<Entry> entries;
  set<string> used_state_folders, used_spectrum_folders;
  size_t total_bytes = 0, num_entries = 1;

  const auto add_entry = [&]( const bool isState, StateFiles files ){
    Entry entry;
    entry.type = isState ? TypeId : SpectrumTypeId;
    entry.folder = string( isState ? PackageFolder : SpectrumPackageFolder ) + "/"
                   + unique_name( files.folderName, isState ? used_state_folders : used_spectrum_folders );

    for( const pair<string,shared_ptr<const string>> &f : files.files )
    {
      const string path = entry.folder + "/" + f.first;
      if( path.size() > limits.maxPathLength )
        throw runtime_error( "The path '" + path + "' is too long for a package." );

      // The names are made so this can not happen; but a package that would not import must not be written.
      UserLibraryPackage::checkEntryName( path, limits );  //throws
      if( UserLibrary::isSecretPath( path ) )
        throw runtime_error( "The path '" + path + "' would not be imported." );
    }

    total_bytes += files.numBytes();
    num_entries += files.files.size();
    if( total_bytes > limits.maxTotalBytes )
      throw runtime_error( "Too large to export as one package ("
                           + std::to_string( total_bytes / (1024*1024) ) + " MB or more; at most "
                           + std::to_string( limits.maxTotalBytes / (1024*1024) ) + " MB); export fewer at a time." );
    if( num_entries > limits.maxEntries )
      throw runtime_error( "Too many files to export as one package; export fewer at a time." );

    entry.files = std::move( files );
    entries.push_back( std::move( entry ) );
  };//add_entry lambda

  for( const long long id : stateIds )
    add_entry( true, stateFiles( session, userId, id ) );
  for( const long long id : spectrumFileIds )
    add_entry( false, spectrumFiles( session, userId, id ) );

  const size_t num_states = stateIds.size(), num_spectra = spectrumFileIds.size();
  const string states_txt = "Saved states (" + std::to_string( num_states ) + ")";
  const string spectra_txt = "Spectra (" + std::to_string( num_spectra ) + ")";

  UserLibrary::Manifest manifest;
  manifest.id = UserLibrary::newUuid();
  if( (num_states + num_spectra) == 1 )
  {
    manifest.name = valid_utf8( entries.front().files.name );  //(a spectrum's file name can be any bytes)
    manifest.description = num_states ? "An InterSpec saved state."
                                      : "A spectrum file, with the work done on it in InterSpec.";
  }else if( !num_spectra )
  {
    manifest.name = states_txt;
    manifest.description = std::to_string( num_states ) + " InterSpec saved states.";
  }else if( !num_states )
  {
    manifest.name = spectra_txt;
    manifest.description = std::to_string( num_spectra ) + " spectrum files, with the work done on them in InterSpec.";
  }else
  {
    manifest.name = states_txt + ", and spectra (" + std::to_string( num_spectra ) + ")";
    manifest.description = std::to_string( num_states ) + " InterSpec saved state(s), and "
                           + std::to_string( num_spectra ) + " spectrum file(s) with the work done on them.";
  }

  if( SpecUtils::trim_copy( manifest.name ).empty() )
    manifest.name = num_states ? "Saved state" : "Spectrum";
  manifest.version = "1";
  manifest.created = UserLibrary::nowIsoUtc();
  manifest.createdWith = UserLibrary::createdWith();

  for( const Entry &entry : entries )
  {
    UserLibrary::ManifestItem item;
    item.itemId = UserLibrary::newUuid();
    item.path = entry.folder;
    item.type = entry.type;
    item.sha256 = folderSha256( entry.files );
    manifest.items.push_back( item );
  }

  ZipArchive::ZipWriter zip( output );
  zip.add_file( UserLibrary::ManifestFileName, manifest.toJson() );
  for( const Entry &entry : entries )
  {
    for( const pair<string,shared_ptr<const string>> &f : entry.files.files )
      zip.add_file( entry.folder + "/" + f.first, f.second ? *f.second : ns_empty_string );
  }
  zip.finish();
}//writePackage(...)


StateInfo readStateFolder( const std::string &folder, const bool readFiles )
{
  return read_state_folder( folder, readFiles, false );
}//readStateFolder(...)


std::string stateName( const std::string &stateXmlPath )
{
  try
  {
    string xml;
    if( !read_whole_file( stateXmlPath, xml, ns_max_state_xml_bytes ) )
      return "";
    return fromStateXml( xml ).state.name.toUTF8();
  }catch( std::exception & )
  {
  }
  return "";
}//stateName(...)


namespace
{
  /** The latest "imported" event (by its "utc") of a provenance: its time, and the state's saved time it
   records (when the copies were last the same); invalid times if none.
   */
  std::pair<Wt::WDateTime,Wt::WDateTime> last_import( const std::string &provenance )
  {
    std::pair<Wt::WDateTime,Wt::WDateTime> answer;
    if( provenance.empty() )
      return answer;

    try
    {
      const nlohmann::json events = nlohmann::json::parse( provenance );
      if( !events.is_array() )
        return answer;

      for( const nlohmann::json &event : events )
      {
        if( !event.is_object() || (event.value( "event", "" ) != "imported") )
          continue;
        const string saved = event.value( "state_saved_utc", "" );
        if( saved.empty() )
          continue;

        const Wt::WDateTime when = time_from_str( event.value( "utc", "" ), "import" );
        if( !answer.first.isValid() || (when.isValid() && (when > answer.first)) )
          answer = std::make_pair( when, time_from_str( saved, "saved" ) );
      }
    }catch( std::exception & )
    {
    }
    return answer;
  }//last_import(...)
}//namespace


LocalCopy findLocalCopy( const StateInfo &info, Wt::Dbo::Session &session, const long long userId )
{
  LocalCopy answer;

  // The user's top-level saved states made at the same time (just the times, to not read every state).
  typedef std::tuple<long long,Wt::WDateTime> Row;
  const Wt::Dbo::collection<Row> rows = session.query<Row>( "SELECT id, CreationTime FROM UserState"
                  " WHERE InterSpecUser_id = ? AND StateType = ? AND SnapshotTagParent_id IS NULL" )
    .bind( userId )
    .bind( static_cast<int>( UserState::kUserSaved ) )
    .resultList();

  Wt::Dbo::ptr<UserState> local;
  for( const Row &row : rows )
  {
    if( !same_time( std::get<1>(row), info.state.creationTime ) )
      continue;

    const Wt::Dbo::ptr<UserState> candidate = session.find<UserState>().where( "id = ?" ).bind( std::get<0>(row) );
    if( !candidate )
      continue;

    // An exact copy (saved at the same time) first, then one of the same name, then the last saved.
    const auto rank = [&info]( const Wt::Dbo::ptr<UserState> &st ){
      return std::make_tuple( same_time( st->serializeTime, info.state.serializeTime ), (st->name == info.state.name) );
    };
    if( !local || (rank( candidate ) > rank( local ))
        || ((rank( candidate ) == rank( local )) && (candidate->serializeTime > local->serializeTime)) )
      local = candidate;
  }//for( loop over the user's saved states )

  if( !local )
    return answer;

  answer.localId = local.id();
  answer.localName = local->name.toUTF8();
  answer.localSaved = local->serializeTime;
  answer.localSavedLater = local->serializeTime.isValid() && info.state.serializeTime.isValid()
                           && !same_time( local->serializeTime, info.state.serializeTime )
                           && (local->serializeTime > info.state.serializeTime);

  // Tags, by when they were made (they can not be changed).
  vector<Wt::WDateTime> local_tags, incoming_tags;
  const Wt::Dbo::collection<Wt::Dbo::ptr<UserState>> kids = session.find<UserState>()
    .where( "SnapshotTagParent_id = ? AND StateType = ?" )
    .bind( local.id() ).bind( static_cast<int>( UserState::kUserSaved ) );
  for( const Wt::Dbo::ptr<UserState> &kid : kids )
    local_tags.push_back( kid->creationTime );
  for( const StateInfo &child : info.children )
  {
    if( child.state.stateType == UserState::kUserSaved )
      incoming_tags.push_back( child.state.creationTime );
  }

  const auto count_missing = []( const vector<Wt::WDateTime> &from, const vector<Wt::WDateTime> &in ) -> size_t {
    return static_cast<size_t>( std::count_if( begin(from), end(from), [&in]( const Wt::WDateTime &t ){
      return std::none_of( begin(in), end(in), [&t]( const Wt::WDateTime &u ){ return same_time( t, u ); } );
    } ) );
  };
  answer.tagsOnlyIncoming = count_missing( incoming_tags, local_tags );
  answer.tagsOnlyLocal = count_missing( local_tags, incoming_tags );

  // When the copies were last the same: the last import (into either database) recorded it.
  const std::pair<Wt::WDateTime,Wt::WDateTime> local_import = last_import( local->provenance );
  const std::pair<Wt::WDateTime,Wt::WDateTime> incoming_import = last_import( info.state.provenance );
  Wt::WDateTime base;
  if( local_import.second.isValid() && incoming_import.second.isValid() )
    base = (incoming_import.first > local_import.first) ? incoming_import.second : local_import.second;
  else
    base = local_import.second.isValid() ? local_import.second : incoming_import.second;

  const bool same_saved = same_time( local->serializeTime, info.state.serializeTime );
  if( same_saved )
  {
    answer.changes = LocalCopy::Changes::Same;
  }else if( base.isValid() )
  {
    const bool local_changed = !same_time( local->serializeTime, base );
    const bool incoming_changed = !same_time( info.state.serializeTime, base );
    if( local_changed && incoming_changed )
      answer.changes = LocalCopy::Changes::Both;
    else if( local_changed )
      answer.changes = LocalCopy::Changes::Local;
    else if( incoming_changed )
      answer.changes = LocalCopy::Changes::Incoming;
    else
      answer.changes = LocalCopy::Changes::Same;
  }else
  {
    answer.changes = LocalCopy::Changes::Unknown;
  }

  // Tags are copies too: a copy with tags the other lacks is not the same.
  if( (answer.changes == LocalCopy::Changes::Same) && (answer.tagsOnlyIncoming || answer.tagsOnlyLocal) )
    answer.changes = answer.tagsOnlyIncoming ? (answer.tagsOnlyLocal ? LocalCopy::Changes::Both : LocalCopy::Changes::Incoming)
                                             : LocalCopy::Changes::Local;

  return answer;
}//findLocalCopy(...)


namespace
{
  /** Adds a top-level state (from a package), with its tags and auto-saved work, in a transaction of its own;
   returns its id.  Throws, having added nothing, on error.
   */
  long long import_state( DataBaseUtils::DbSession &dbsession, const StateInfo &top, const long long userId,
                          const std::string &sessionId, const ImportSource &source )
  {
    // A session of its own, dropped with this call: Wt::Dbo keeps the objects added in a rolled-back transaction,
    //  and would write them with the session's next transaction.
    DataBaseUtils::DbSession own_session( dbsession );
    DataBaseUtils::DbTransaction transaction( own_session );
    Wt::Dbo::Session &session = *own_session.session();
    try
    {
      const Wt::Dbo::ptr<InterSpecUser> user = session.find<InterSpecUser>().where( "id = ?" ).bind( userId );
      if( !user )
        throw runtime_error( "Invalid user." );

      if( top.state.stateType != UserState::kUserSaved )
        throw runtime_error( "Only saved states can be imported." );

      const Wt::Dbo::ptr<UserState> parent = add_state_to_db( session, top, user, nullptr, sessionId, source );
      for( const StateInfo &child : top.children )
      {
        if( ((child.state.stateType != UserState::kUserSaved) && (child.state.stateType != UserState::kUserStateAutoSavedWork))
            || !child.children.empty() )
          throw runtime_error( "A tag of a state has an invalid type." );
        add_state_to_db( session, child, user, parent, sessionId, source );
      }

      const long long id = parent.id();
      transaction.commit();
      return id;
    }catch( std::exception & )
    {
      transaction.rollback();
      throw;
    }
  }//import_state(...)


  /** Removes states #import_state added, when a later state of the same import fails; best effort. */
  void remove_imported( DataBaseUtils::DbSession &dbsession, const vector<long long> &ids )
  {
    for( const long long id : ids )
    {
      try
      {
        DataBaseUtils::DbTransaction transaction( dbsession );
        const Wt::Dbo::ptr<UserState> state = dbsession.session()->find<UserState>().where( "id = ?" ).bind( id );
        if( state )
          UserState::removeFromDatabase( state, dbsession );
        transaction.commit();
      }catch( std::exception &e )
      {
        cerr << "UserStatePackage: could not remove imported state " << id << ": " << e.what() << endl;
      }
    }//for( loop over states added )
  }//remove_imported(...)
}//namespace


std::vector<long long> importStates( const std::vector<StateInfo> &states,
                                     DataBaseUtils::DbSession &dbsession,
                                     const long long userId,
                                     const std::string &sessionId,
                                     const ImportSource &source )
{
  vector<long long> answer;
  try
  {
    for( const StateInfo &top : states )
      answer.push_back( import_state( dbsession, top, userId, sessionId, source ) );
  }catch( std::exception & )
  {
    remove_imported( dbsession, answer );
    throw;
  }
  return answer;
}//importStates(...)


std::vector<long long> importStateFolders( const std::vector<std::string> &folders,
                                           DataBaseUtils::DbSession &dbsession,
                                           const long long userId,
                                           const std::string &sessionId,
                                           const ImportSource &source )
{
  vector<long long> answer;
  try
  {
    for( const string &folder : folders )
    {
      const StateInfo top = readStateFolder( folder, true );  //only this state's spectra are in memory
      answer.push_back( import_state( dbsession, top, userId, sessionId, source ) );
    }
  }catch( std::exception & )
  {
    remove_imported( dbsession, answer );
    throw;
  }
  return answer;
}//importStateFolders(...)


SpectrumFile readSpectrumFolder( const std::string &folder, const bool readFile )
{
  const string xml_path = SpecUtils::append_path( folder, SpectrumFileName );
  string xml;
  if( !read_whole_file( xml_path, xml, ns_max_spectrum_xml_bytes ) )
    throw runtime_error( "Could not read " + string( SpectrumFileName ) + "." );

  SpectrumFile file = fromSpectrumXml( xml );
  check_spectrum_file( folder, file, readFile );

  // The file name is what the spectrum is listed by; one without (not one InterSpec wrote) gets its file's.
  if( SpecUtils::trim_copy( file.info.filename ).empty() )
    file.info.filename = SpecUtils::filename( file.path );

  return file;
}//readSpectrumFolder(...)


std::string spectrumName( const std::string &spectrumXmlPath )
{
  try
  {
    string xml;
    if( !read_whole_file( spectrumXmlPath, xml, ns_max_spectrum_xml_bytes ) )
      return "";
    return valid_utf8( fromSpectrumXml( xml ).info.filename );  //(for display: a file name can be any bytes)
  }catch( std::exception & )
  {
  }
  return "";
}//spectrumName(...)


LocalCopy findLocalSpectrumCopy( const SpectrumFile &file, Wt::Dbo::Session &session, const long long userId )
{
  LocalCopy answer;

  const string uuid = file.info.uuid.substr( 0, UserFileInDb::sm_maxUuidLength );  //as importing stores it
  if( uuid.empty() )
    return answer;

  // The user's spectrum files made from the same original file, that are not part of a state.
  const Wt::Dbo::collection<Wt::Dbo::ptr<UserFileInDb>> rows_query = session.find<UserFileInDb>()
    .where( "InterSpecUser_id = ? AND UUID = ? AND IsPartOfSaveState = 0 AND SnapshotParent_id IS NULL" )
    .bind( userId )
    .bind( uuid );
  const vector<Wt::Dbo::ptr<UserFileInDb>> rows( rows_query.begin(), rows_query.end() );

  // An exact copy (saved at the same time) first, then the last saved.
  Wt::Dbo::ptr<UserFileInDb> local;
  bool same_saved = false;
  for( const Wt::Dbo::ptr<UserFileInDb> &row : rows )
  {
    const bool row_same = same_time( row->serializeTime, file.info.serializeTime );
    if( !local || (row_same && !same_saved)
        || ((row_same == same_saved) && (row->serializeTime > local->serializeTime)) )
    {
      local = row;
      same_saved = row_same;
    }
  }//for( loop over the user's copies )

  if( !local )
    return answer;

  answer.changes = same_saved ? LocalCopy::Changes::Same : LocalCopy::Changes::Unknown;
  answer.localId = local.id();
  answer.localName = local->filename;
  answer.localSaved = local->serializeTime;
  answer.localSavedLater = !same_saved && local->serializeTime.isValid() && file.info.serializeTime.isValid()
                           && (local->serializeTime > file.info.serializeTime);
  return answer;
}//findLocalSpectrumCopy(...)


namespace
{
  /** Adds a spectrum file (from a package) as one that is not part of a state, in a transaction of its own;
   returns its id.  Throws, having added nothing, on error.
   */
  long long import_spectrum( DataBaseUtils::DbSession &dbsession, const SpectrumFile &file, const long long userId )
  {
    // A session of its own, as for import_state.
    DataBaseUtils::DbSession own_session( dbsession );
    DataBaseUtils::DbTransaction transaction( own_session );
    Wt::Dbo::Session &session = *own_session.session();
    try
    {
      const Wt::Dbo::ptr<InterSpecUser> user = session.find<InterSpecUser>().where( "id = ?" ).bind( userId );
      if( !user )
        throw runtime_error( "Invalid user." );

      const long long id = add_file_to_db( session, file, user, string(), false, Wt::Dbo::ptr<UserState>() ).id();
      transaction.commit();
      return id;
    }catch( std::exception & )
    {
      transaction.rollback();
      throw;
    }
  }//import_spectrum(...)


  /** Removes spectrum files #import_spectrum added, when a later one of the same import fails; best effort. */
  void remove_imported_spectra( DataBaseUtils::DbSession &dbsession, const vector<long long> &ids )
  {
    for( const long long id : ids )
    {
      try
      {
        DataBaseUtils::DbTransaction transaction( dbsession );
        Wt::Dbo::ptr<UserFileInDb> file = dbsession.session()->find<UserFileInDb>().where( "id = ?" ).bind( id );
        if( file && !UserFileInDb::isOwnedByState( file, *dbsession.session() ) )
          file.remove();  //its UserFileInDbData goes with it (OnDeleteCascade)
        transaction.commit();
      }catch( std::exception &e )
      {
        cerr << "UserStatePackage: could not remove imported spectrum file " << id << ": " << e.what() << endl;
      }
    }//for( loop over spectrum files added )
  }//remove_imported_spectra(...)
}//namespace


std::vector<long long> importSpectrumFolders( const std::vector<std::string> &folders,
                                              DataBaseUtils::DbSession &dbsession,
                                              const long long userId )
{
  vector<long long> answer;
  try
  {
    for( const string &folder : folders )
    {
      const SpectrumFile file = readSpectrumFolder( folder, true );  //only this spectrum is in memory
      answer.push_back( import_spectrum( dbsession, file, userId ) );
    }
  }catch( std::exception & )
  {
    remove_imported_spectra( dbsession, answer );
    throw;
  }
  return answer;
}//importSpectrumFolders(...)


std::string toSpectrumXml( const SpectrumFile &file )
{
  rapidxml::xml_document<char> doc;

  rapidxml::xml_node<char> *declaration = doc.allocate_node( rapidxml::node_declaration );
  declaration->append_attribute( doc.allocate_attribute( "version", "1.0" ) );
  declaration->append_attribute( doc.allocate_attribute( "encoding", "utf-8" ) );
  doc.append_node( declaration );

  rapidxml::xml_node<char> *base = doc.allocate_node( rapidxml::node_element, "InterSpecStoredSpectrum" );
  doc.append_node( base );
  XmlUtils::append_version_attrib( base, SpectrumXmlVersion );
  XmlUtils::append_attrib( base, "DbSchemaVersion", std::to_string( DB_SCHEMA_VERSION ) );

  rapidxml::xml_node<char> *node = doc.allocate_node( rapidxml::node_element, "SpectrumFile" );
  base->append_node( node );
  XmlUtils::append_attrib( node, "path", file.path );
  write_fields( node, file_fields(), file.info );

  string answer;
  rapidxml::print( std::back_inserter( answer ), doc, 0 );
  return answer;
}//toSpectrumXml(...)


SpectrumFile fromSpectrumXml( const std::string &xml )
{
  if( xml.empty() )
    throw runtime_error( "Empty " + string( SpectrumFileName ) + "." );

  check_xml_depth( xml, SpectrumFileName );

  // rapidxml parses in place.  No whitespace trimming, so values are read back exactly as written.
  vector<char> buffer( begin(xml), end(xml) );
  buffer.push_back( '\0' );

  rapidxml::xml_document<char> doc;
  try
  {
    doc.parse<rapidxml::parse_default>( buffer.data() );
  }catch( rapidxml::parse_error &e )
  {
    throw runtime_error( "Invalid " + string( SpectrumFileName ) + ": " + e.what() );
  }

  const rapidxml::xml_node<char> * const base = doc.first_node( "InterSpecStoredSpectrum" );
  if( !base )
    throw runtime_error( string( SpectrumFileName ) + " is not an InterSpec spectrum file's information." );

  XmlUtils::check_xml_version( base, SpectrumXmlVersion );  //throws XmlUtils::FormatTooNew if too new

  const rapidxml::xml_node<char> * const node = base->first_node( "SpectrumFile" );
  if( !node || node->next_sibling( "SpectrumFile" ) )
    throw runtime_error( string( SpectrumFileName ) + " must list exactly one spectrum file." );

  const rapidxml::xml_attribute<char> * const path = node->first_attribute( "path" );
  SpectrumFile file;
  file.path = checked_relative_path( path ? SpecUtils::xml_value_str( path ) : string(), SpectrumFileName );
  read_file_fields( node, file.info );
  return file;
}//fromSpectrumXml(...)


std::string toStateXml( const StateInfo &info )
{
  rapidxml::xml_document<char> doc;

  rapidxml::xml_node<char> *declaration = doc.allocate_node( rapidxml::node_declaration );
  declaration->append_attribute( doc.allocate_attribute( "version", "1.0" ) );
  declaration->append_attribute( doc.allocate_attribute( "encoding", "utf-8" ) );
  doc.append_node( declaration );

  rapidxml::xml_node<char> *base = doc.allocate_node( rapidxml::node_element, "InterSpecSavedState" );
  doc.append_node( base );
  XmlUtils::append_version_attrib( base, StateXmlVersion );
  XmlUtils::append_attrib( base, "DbSchemaVersion", std::to_string( DB_SCHEMA_VERSION ) );

  write_fields( base, state_fields(), info.state );

  if( !info.foregroundFile.empty() )
    XmlUtils::append_string_node( base, "ForegroundFile", info.foregroundFile );
  if( !info.backgroundFile.empty() )
    XmlUtils::append_string_node( base, "BackgroundFile", info.backgroundFile );
  if( !info.secondForegroundFile.empty() )
    XmlUtils::append_string_node( base, "SecondForegroundFile", info.secondForegroundFile );

  if( !info.otherFiles.empty() )
  {
    rapidxml::xml_node<char> *others = doc.allocate_node( rapidxml::node_element, "OtherFiles" );
    base->append_node( others );
    for( const string &path : info.otherFiles )
      XmlUtils::append_string_node( others, "OtherFile", path );
  }

  rapidxml::xml_node<char> *files = doc.allocate_node( rapidxml::node_element, "SpectrumFiles" );
  base->append_node( files );
  for( const SpectrumFile &f : info.files )
  {
    rapidxml::xml_node<char> *file = doc.allocate_node( rapidxml::node_element, "SpectrumFile" );
    files->append_node( file );
    XmlUtils::append_attrib( file, "path", f.path );
    write_fields( file, file_fields(), f.info );
  }

  if( !info.children.empty() )
  {
    rapidxml::xml_node<char> *children = doc.allocate_node( rapidxml::node_element, "Children" );
    base->append_node( children );
    for( const StateInfo &child : info.children )
      XmlUtils::append_string_node( children, "Child", child.folder );
  }

  string answer;
  rapidxml::print( std::back_inserter( answer ), doc, 0 );
  return answer;
}//toStateXml(...)


StateInfo fromStateXml( const std::string &xml )
{
  if( xml.empty() )
    throw runtime_error( "Empty " + string( StateFileName ) + "." );

  check_xml_depth( xml, StateFileName );

  // rapidxml parses in place.  No whitespace trimming, so values are read back exactly as written.
  vector<char> buffer( begin(xml), end(xml) );
  buffer.push_back( '\0' );

  rapidxml::xml_document<char> doc;
  try
  {
    doc.parse<rapidxml::parse_default>( buffer.data() );
  }catch( rapidxml::parse_error &e )
  {
    throw runtime_error( "Invalid " + string( StateFileName ) + ": " + e.what() );
  }

  const rapidxml::xml_node<char> * const base = doc.first_node( "InterSpecSavedState" );
  if( !base )
    throw runtime_error( string( StateFileName ) + " is not an InterSpec saved state." );

  XmlUtils::check_xml_version( base, StateXmlVersion );  //throws XmlUtils::FormatTooNew if too new

  StateInfo info;
  if( !base->first_node( "StateType" ) || !base->first_node( "Name" ) )
    throw runtime_error( string( StateFileName ) + " is missing the state's type or name." );
  read_fields( base, state_fields(), info.state );

  map<string,string> paths;  //collision key, to the path as listed
  const rapidxml::xml_node<char> * const files = base->first_node( "SpectrumFiles" );
  for( const rapidxml::xml_node<char> *file = files ? files->first_node( "SpectrumFile" ) : nullptr;
       file; file = file->next_sibling( "SpectrumFile" ) )
  {
    const rapidxml::xml_attribute<char> * const path = file->first_attribute( "path" );
    SpectrumFile f;
    f.path = checked_relative_path( path ? SpecUtils::xml_value_str( path ) : string(), StateFileName );
    if( !paths.insert( make_pair( UserLibrary::collisionKey( f.path ), f.path ) ).second )
      throw runtime_error( "The spectrum file '" + f.path + "' is listed twice." );
    read_file_fields( file, f.info );
    info.files.push_back( f );

    if( info.files.size() > ns_max_files_per_state )
      throw runtime_error( "A state lists too many spectrum files." );
  }//for( loop over spectrum files )

  // Resolves a reference to one of the state's files, to the path as listed, so it matches the file exactly
  const auto resolve_ref = [&paths]( const char *name, const rapidxml::xml_node<char> *node ) -> string {
    const string path = checked_relative_path( SpecUtils::xml_value_str( node ), StateFileName );
    const map<string,string>::const_iterator pos = paths.find( UserLibrary::collisionKey( path ) );
    if( pos == end(paths) )
      throw runtime_error( string( name ) + " '" + path + "' is not one of the state's spectrum files." );
    return pos->second;
  };

  const auto file_ref = [base, &resolve_ref]( const char *name ) -> string {
    const rapidxml::xml_node<char> * const node = base->first_node( name );
    return node ? resolve_ref( name, node ) : string();
  };
  info.foregroundFile = file_ref( "ForegroundFile" );
  info.backgroundFile = file_ref( "BackgroundFile" );
  info.secondForegroundFile = file_ref( "SecondForegroundFile" );

  const auto is_displayed = [&info]( const string &path ) -> bool {
    return (path == info.foregroundFile) || (path == info.backgroundFile) || (path == info.secondForegroundFile);
  };

  const rapidxml::xml_node<char> * const others = base->first_node( "OtherFiles" );
  for( const rapidxml::xml_node<char> *other = others ? others->first_node( "OtherFile" ) : nullptr;
       other; other = other->next_sibling( "OtherFile" ) )
  {
    const string path = resolve_ref( "OtherFile", other );
    if( is_displayed( path ) )
      throw runtime_error( "The other file '" + path + "' is also a displayed file of the state." );
    if( std::find( begin(info.otherFiles), end(info.otherFiles), path ) != end(info.otherFiles) )
      throw runtime_error( "The other file '" + path + "' is listed twice." );
    info.otherFiles.push_back( path );

    if( info.otherFiles.size() > UserState::sm_maxOtherFiles )
      throw runtime_error( "A state lists too many other files." );
  }//for( loop over other files )

  // A file nothing refers to would be added to the database where nothing could ever show, or remove, it.
  info.files.erase( std::remove_if( begin(info.files), end(info.files), [&info, &is_displayed]( const SpectrumFile &f ){
      return !is_displayed( f.path )
             && (std::find( begin(info.otherFiles), end(info.otherFiles), f.path ) == end(info.otherFiles));
    } ), end(info.files) );

  const rapidxml::xml_node<char> * const children = base->first_node( "Children" );
  for( const rapidxml::xml_node<char> *child = children ? children->first_node( "Child" ) : nullptr;
       child; child = child->next_sibling( "Child" ) )
  {
    StateInfo c;
    c.folder = checked_relative_path( SpecUtils::xml_value_str( child ), StateFileName );
    for( const StateInfo &prev : info.children )
    {
      if( UserLibrary::collisionKey( prev.folder ) == UserLibrary::collisionKey( c.folder ) )
        throw runtime_error( "The folder '" + c.folder + "' of a tag is listed twice." );
    }
    info.children.push_back( c );

    if( info.children.size() > ns_max_children )
      throw runtime_error( "A state lists too many tags." );
  }

  return info;
}//fromStateXml(...)


const std::vector<std::string> &stateColumnsExported()
{
  static const vector<string> columns = [](){
    vector<string> answer;
    for( const Field<UserState> &f : state_fields() )
      answer.push_back( f.column );
    // Written as the paths of the spectrum files (ForegroundFile, ...), and given new values on import.
    answer.insert( end(answer), { "ForegroundId", "BackgroundId", "SecondForegroundId" } );
    return answer;
  }();
  return columns;
}//stateColumnsExported()


const std::vector<std::string> &stateColumnsNotExported()
{
  static const vector<string> columns{
    "id", "version",                          // row id, and Wt::Dbo's version
    "InterSpecUser_id", "SnapshotTagParent_id", // set on import
    "WriteProtected",                         // vestigial; always false
    "ShieldSourceModelId", "OtherSpectraCsvIds" // never set
  };
  return columns;
}//stateColumnsNotExported()


const std::vector<std::string> &fileColumnsExported()
{
  static const vector<string> columns = [](){
    vector<string> answer;
    for( const Field<UserFileInDb> &f : file_fields() )
      answer.push_back( f.column );
    return answer;
  }();
  return columns;
}//fileColumnsExported()


const std::vector<std::string> &fileColumnsNotExported()
{
  static const vector<string> columns{
    "id", "version",
    "InterSpecUser_id", "SnapshotParent_id",  // set on import
    "OtherFileOfState_id",                    // written as the state's <OtherFiles>, and set on import
    "WriteProtected",                         // vestigial; always false
    "SessionID",                              // the importing session's; or the mark of an imported unstored spectrum
    "IsPartOfSaveState"                       // whether a state's file ("state.xml"), or not ("spectrum.xml")
  };
  return columns;
}//fileColumnsNotExported()
}//namespace UserStatePackage
