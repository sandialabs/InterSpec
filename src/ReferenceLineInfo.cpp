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
#include <optional>
#include <set>
#include <array>
#include <deque>
#include <mutex>
#include <tuple>
#include <cmath>
#include <cctype>
#include <limits>
#include <vector>
#include <string>
#include <fstream>
#include <sstream>
#include <algorithm>
#include <functional>
#include <stdexcept>

#include <Wt/WLocale.h>
#include <Wt/WWebWidget.h>  //For quoting strings only

#include "rapidxml/rapidxml.hpp"
#include "rapidxml/rapidxml_utils.hpp"
#include "rapidxml/rapidxml_print.hpp"

#include "SandiaDecay/SandiaDecay.h"

#include "SpecUtils/DateTime.h" //only for debug timing
#include "SpecUtils/Filesystem.h"
#include "SpecUtils/ParseUtils.h"
#include "SpecUtils/StringAlgo.h"
#include "SpecUtils/SpecUtilsAsync.h"
#include "SpecUtils/RapidXmlUtils.hpp"

#include "io/DetectorResponse.h"
#include "cascade/AnalyticCascade.h"
#include "cascade/SandiaDecayCascade.h"

#include "InterSpec/PeakDef.h"
#include "InterSpec/InterSpec.h"
#include "InterSpec/ColorTheme.h"
#include "InterSpec/MaterialDB.h"
#include "InterSpec/SumPeakUtils.h"
#include "InterSpec/ReactionGamma.h"
#include "InterSpec/PhysicalUnits.h"
#include "InterSpec/UserLibrary.h"
#include "InterSpec/ReferenceLineInfo.h"
#include "InterSpec/ReferenceLinePredef.h"
#include "InterSpec/CascadeSummingCalc.h"
#include "InterSpec/DecayDataBaseServer.h"
#include "InterSpec/DetectorPeakResponse.h"
#include "InterSpec/MassAttenuationTool.h"
#include "InterSpec/GammaInteractionCalc.h"

// Pre-computing transport just prints out `integral_energies` and `integral_values` to stdout;
//  only used during development to regenerate those arrays.  At file scope so the conditional
//  include below is legal (a #include inside a function body is not).
#define PRE_COMPUTE_BACKGROUND_TRANSPORT 0
#define USE_PRE_COMPUTED_BACKGROUND_LINE_TRANSPORT 1

// Only that developer-only path needs the volumetric calculator's definition, so this (large)
//  template header is pulled in just for it rather than for every build.
#if( PRE_COMPUTE_BACKGROUND_TRANSPORT || !USE_PRE_COMPUTED_BACKGROUND_LINE_TRANSPORT )
#include "InterSpec/GammaInteractionCalc_imp.hpp"
#endif
#include "InterSpec/PhysicalUnitsLocalized.h"


using namespace std;

/**
 version 0 and 1: serialized the ReferenceLineInfo struct.
 version 2: implemented 20221220 serializes just RefLineInput - you can then use this to generate ReferenceLineInfo
 */
const int RefLineInput::sm_xmlSerializationVersion = 2;

const char * const RefLineInput::sm_default_cascade_distance = "2.54 cm";


namespace
{
std::string jsQuote( const std::string &str )
{
  return Wt::WWebWidget::jsStringLiteral(str,'\"');
}


std::mutex sm_nuc_mix_mutex;
bool sm_have_tried_init = false;
/** Protected by `sm_nuc_mix_mutex`; is only read in once, and never freed or changed until end of program. */
std::shared_ptr<const std::map<std::string,ReferenceLinePredef::NucMix>> sm_nuc_mixes;



/** Also protected by `sm_nuc_mix_mutex`; is only created once, and never freed or changed until program termination. */
std::shared_ptr<const std::map<std::string,ReferenceLinePredef::CustomSrcLines>> sm_custom_lines;

/** Struct to hold info from each line of `data/fission_yields/u235_independent_fy.csv` and similar */
struct NuclideYield
{
  const SandiaDecay::Nuclide *nuclide = nullptr;
  double thermal_yield = 0.0;
  double fast_yield = 0.0;
  double fourteen_MeV_yield = 0.0;
  double spontaneous_yield = 0.0;
};//struct NuclideYield


/** Holds info about a fission yield data file and lazily-loaded parsed data.

 All fields except `cached_yields` are set on creation in `load_custom_nuc_mixes()`.
 `cached_yields` is lazily populated on first access, protected by `sm_nuc_mix_mutex`.
 */
struct FissionDataSrcFile
{
  const SandiaDecay::Nuclide *nuclide = nullptr;
  std::string filepath;

  // Set during load_custom_nuc_mixes() by reading just the CSV header
  bool has_thermal = false;
  bool has_fast = false;
  bool has_14mev = false;
  bool has_spontaneous = false;

  // Lazily populated on first access; protected by sm_nuc_mix_mutex
  std::shared_ptr<const std::vector<NuclideYield>> cached_yields;
};//struct FissionDataSrcFile

/** Also protected by `sm_nuc_mix_mutex`; is only created once, and never freed or changed until program termination. */
std::shared_ptr<std::vector<FissionDataSrcFile>> sm_fission_products;

void sanitize_label_str( string &label )
{
  SpecUtils::trim( label );
  SpecUtils::ireplace_all( label, " ", "" );
  SpecUtils::to_lower_ascii( label );
}//void sanitize_label_str( string &label )



  
void load_custom_nuc_mixes()
{
  // Takes about 2ms to run this function in Debug mode on M1 mac
  //const double start_time = SpecUtils::get_wall_time();
  
  typedef rapidxml::xml_node<char>      XmlNode;
  typedef rapidxml::xml_attribute<char> XmlAttribute;
  
  sm_have_tried_init = true;
  
  
  const string data_dir = InterSpec::staticDataDirectory();
  const string add_lines_path = SpecUtils::append_path( data_dir, "add_ref_line.xml" );
  
  auto nuc_mixes = make_shared<map<string,ReferenceLinePredef::NucMix>>();
  auto custom_lines = make_shared<map<string,ReferenceLinePredef::CustomSrcLines>>();
  
  ReferenceLinePredef::load_ref_line_file( add_lines_path, *nuc_mixes, *custom_lines, nullptr );
  
  // The user's and packages' sources over InterSpec's own (`ref_lines/*.xml`, and the older single
  //  `add_ref_line.xml` in the user data folder): each name from the file UserLibrary::resolve picks
  //  (the user's choice, else the user's own over a package's over InterSpec's).  Disabled files,
  //  and package files needing a newer InterSpec, are left out by UserLibrary::items.
  try
  {
    const vector<UserLibrary::Item> items = UserLibrary::items( "ref_lines" );
    map<string,pair<map<string,ReferenceLinePredef::NucMix>,map<string,ReferenceLinePredef::CustomSrcLines>>> per_file;
    map<string,string> names;  //the loader's (normalized) key -> the name as written, which UserLibrary uses
    for( const UserLibrary::Item &item : items )
    {
      if( item.source.kind == UserLibrary::SourceKind::BuiltIn )
        continue;
      try
      {
        auto &file_maps = per_file[item.found.path];
        ReferenceLinePredef::load_ref_line_file( item.found.path, file_maps.first, file_maps.second, nullptr );
        for( const auto &m : file_maps.first )
          names[m.first] = m.second.m_name.empty() ? m.first : m.second.m_name;
        for( const auto &l : file_maps.second )
          names[l.first] = l.second.m_name.empty() ? l.first : l.second.m_name;
      }catch( std::exception &e )
      {
        cerr << "Failed to load reference lines from '" << item.found.path << "': " << e.what() << endl;
        per_file.erase( item.found.path );
      }
    }//for( loop over reference-line files )

    for( const pair<const string,string> &name : names )
    {
      const string &key = name.first;
      const optional<UserLibrary::Item> chosen = UserLibrary::resolve( "ref_lines", name.second, items );
      if( !chosen || (chosen->source.kind == UserLibrary::SourceKind::BuiltIn) )
        continue;  //InterSpec's own, already loaded
      const auto file_maps = per_file.find( chosen->found.path );
      if( file_maps == end(per_file) )
        continue;

      nuc_mixes->erase( key );
      custom_lines->erase( key );
      const auto mix = file_maps->second.first.find( key );
      if( mix != end(file_maps->second.first) )
        (*nuc_mixes)[key] = mix->second;
      const auto lines = file_maps->second.second.find( key );
      if( lines != end(file_maps->second.second) )
        (*custom_lines)[key] = lines->second;
    }//for( loop over names )
  }catch( std::exception &e )
  {
    cerr << "Failed to load user and package reference lines: " << e.what() << endl;
  }
  
  // Look for fission data
  auto fission_products = make_shared<vector<FissionDataSrcFile>>();
  try
  {
    const SandiaDecay::SandiaDecayDataBase *db = DecayDataBaseServer::database();
    assert( db );
    if( !db )
      throw runtime_error( "couldnt open DecayDataBaseServer" );
    
    const std::string fission_dir = SpecUtils::append_path( data_dir, "fission_yields" );
    const vector<string> data_files = SpecUtils::recursive_ls( fission_dir, "_independent_fy.csv" );
    for( const string &name_path : data_files )
    {
      string nuclide = SpecUtils::filename( name_path );
      auto underscore_pos = nuclide.find("_");
      
      assert( underscore_pos != std::string::npos );
      if( underscore_pos == std::string::npos )
        continue;
      nuclide = nuclide.substr( 0, underscore_pos );
      
      const SandiaDecay::Nuclide * const nuc = db->nuclide( nuclide );
      assert( nuc ); //Not a coding problem necassarily, but perhaps an eroneously named file?
      if( nuc )
      {
        // Scan just the CSV header to determine which yield types are available
        bool has_thermal = false, has_fast = false, has_14mev = false, has_spontaneous = false;
        {
#ifdef _WIN32
          ifstream header_input( SpecUtils::convert_from_utf8_to_utf16(name_path).c_str() );
#else
          ifstream header_input( name_path.c_str() );
#endif
          string line;
          while( SpecUtils::safe_get_line( header_input, line, 16384 ) )
          {
            SpecUtils::trim( line );
            if( line.empty() || line[0] == '#' )
              continue;

            SpecUtils::to_lower_ascii( line );
            SpecUtils::ireplace_all( line, "_", " " );

            has_thermal = (line.find( "independent thermal fy" ) != string::npos);
            has_fast = (line.find( "independent fast fy" ) != string::npos);
            has_14mev = (line.find( "independent 14mev fy" ) != string::npos);
            has_spontaneous = (line.find( "independent spontaneous fy" ) != string::npos);
            break;
          }//while( get header line )
        }

        FissionDataSrcFile d;
        d.nuclide = nuc;
        d.filepath = name_path;
        d.has_thermal = has_thermal;
        d.has_fast = has_fast;
        d.has_14mev = has_14mev;
        d.has_spontaneous = has_spontaneous;
        fission_products->push_back( std::move(d) );
      }else
      {
        cerr << "Fission file '" << name_path << "' doesnt appear to be for a nuclide." << endl;
      }
    }//for( const string &name_path : data_files )
    
    std::sort( begin(*fission_products), end(*fission_products),
              []( const FissionDataSrcFile &lhs, const FissionDataSrcFile &rhs ) {
      return SandiaDecay::Nuclide::lessThanForOrdering(lhs.nuclide, rhs.nuclide);
    });
  }catch( std::exception &e )
  {
    cerr << "Failed to interpret fission data file name: " << e.what() << endl;
  }
  
  sm_nuc_mixes = nuc_mixes;
  sm_custom_lines = custom_lines;
  sm_fission_products = fission_products;
  
  //const double end_time = SpecUtils::get_wall_time();
  //cout << "load_custom_nuc_mixes(): took " << (end_time - start_time) << " s" << endl;
}//void load_custom_nuc_mixes()


const ReferenceLinePredef::NucMix *get_custom_nuc_mix( std::string label )
{
  sanitize_label_str( label );
  
  std::lock_guard<std::mutex> lock( sm_nuc_mix_mutex );
  
  if( !sm_have_tried_init )
    load_custom_nuc_mixes();
  
  if( !sm_nuc_mixes )
    return nullptr;
  
  const auto pos = sm_nuc_mixes->find( label );
  if( pos == end(*sm_nuc_mixes) )
    return nullptr;
  
  return &(pos->second);
}//const ReferenceLinePredef::NucMix *get_custom_nuc_mix( std::string label )


const ReferenceLinePredef::CustomSrcLines *get_custom_src_lines( std::string label )
{
  sanitize_label_str( label );
  
  std::lock_guard<std::mutex> lock( sm_nuc_mix_mutex );
  
  if( !sm_have_tried_init )
    load_custom_nuc_mixes();
  
  if( !sm_custom_lines )
    return nullptr;
  
  const auto pos = sm_custom_lines->find( label );
  if( pos == end(*sm_custom_lines) )
    return nullptr;
  
  return &(pos->second);
}//const ReferenceLinePredef::CustomSrcLines *get_custom_src_lines( std::string label )


//The efficiency of S.E. and D.E. peaks, relative to F.E. peak, for the 20% Generic GADRAS DRF
//  included in InterSpec, is given pretty well by the following (energy in keV):
double ns_single_escape_sf( const double x )
{
  return std::max( 0.0, (1.8768E-11 *x*x*x) - (9.1467E-08 *x*x) + (2.1565E-04 *x) - 0.16367 );
};

double ns_double_escape_sf( const double x )
{
  return std::max( 0.0, (1.8575E-11 *x*x*x) - (9.0329E-08 *x*x) + (2.1302E-04 *x) - 0.16176 );
};



shared_ptr<const vector<NuclideYield>> fission_nuclide_info( const SandiaDecay::Nuclide *nuclide )
{
  const SandiaDecay::SandiaDecayDataBase *db = DecayDataBaseServer::database();
  if( !db )
    throw runtime_error( "Couldnt open decay database" );

  if( !nuclide )
    throw runtime_error( "No nuclide specified to get fission product info for." );

  // Find the FissionDataSrcFile entry and check/return cached data, all under sm_nuc_mix_mutex
  string filename;
  FissionDataSrcFile *src_entry = nullptr;

  {// begin lock on sm_nuc_mix_mutex
    std::lock_guard<std::mutex> lock( sm_nuc_mix_mutex );

    if( !sm_have_tried_init )
      load_custom_nuc_mixes();

    assert( sm_fission_products );

    if( !sm_fission_products )
      throw runtime_error( "Fission products not initialized" ); //shouldnt happen

    for( FissionDataSrcFile &src : *sm_fission_products )
    {
      if( src.nuclide == nuclide )
      {
        if( src.cached_yields )
          return src.cached_yields;

        src_entry = &src;
        filename = src.filepath;
        break;
      }
    }
  }// end lock on sm_nuc_mix_mutex

  if( filename.empty() )
    throw runtime_error( "Could not find fission product data for " + nuclide->symbol + "." );

#ifdef _WIN32
  const std::wstring wfilename = SpecUtils::convert_from_utf8_to_utf16(filename);
  ifstream input( wfilename.c_str() );
#else
  ifstream input( filename.c_str() );
#endif

  if( !input.is_open() )
    throw runtime_error( "Unable to open fission yield file '" + filename + "'" );

  auto fission_yields = make_shared<vector<NuclideYield>>();

  try
  {
    string line;
    int line_num = 0;
    int progeny_el_index = -1, progeny_A_index = -1, progeny_level_index = -1;
    int fy_thermal_index = -1, fy_fast_index = -1, fy_14MeV_index = -1, fy_spont_index = -1;


    const double min_halflife = 60*SandiaDecay::second;

    while( SpecUtils::safe_get_line(input, line, 16384) )
    {
      if( line.size() > 16380 )
      {
        throw runtime_error( "Line " + std::to_string(line_num)
                            + " is longer than max allowed length of 16380 characters;"
                            " not reading in file." );
      }

      ++line_num;

      SpecUtils::trim( line );
      if( line.empty() || line[0]=='#' )
        continue;

      vector<string> fields;
      SpecUtils::split_no_delim_compress( fields, line, "," );

      if( fields.size() < 2 )
        continue;

      for( string &field : fields )
      {
        SpecUtils::trim( field );
        SpecUtils::to_lower_ascii( field );
        SpecUtils::ireplace_all( field, "_", " " );
      }

      if( progeny_el_index < 0 )
      {
        auto index_of_field = [&fields,&line]( const string &val ) -> int {
          auto pos = std::find( begin(fields), end(fields), val );
          if( pos == end(fields) )
            throw runtime_error( "Failed to find header value '" + val + "', in line '" + line + "'" );

          return static_cast<int>( pos - begin(fields) );
        };//index_of_field(...)

        auto optional_index_of_field = [&fields]( const string &val ) -> int {
          auto pos = std::find( begin(fields), end(fields), val );
          return (pos == end(fields)) ? -1 : static_cast<int>( pos - begin(fields) );
        };//optional_index_of_field(...)

        progeny_el_index = index_of_field( "element daughter" );
        progeny_A_index = index_of_field( "a daughter" );
        progeny_level_index = index_of_field( "daughter level idx" );
        fy_thermal_index = optional_index_of_field( "independent thermal fy" );
        fy_fast_index = optional_index_of_field( "independent fast fy" );
        fy_14MeV_index = optional_index_of_field( "independent 14mev fy" );
        fy_spont_index = optional_index_of_field( "independent spontaneous fy" );

        if( (fy_thermal_index < 0) && (fy_fast_index < 0)
           && (fy_14MeV_index < 0) && (fy_spont_index < 0) )
        {
          throw runtime_error( "Did not find any independent fission-yield columns in header line '" + line + "'" );
        }

        continue;
      }//if( progeny_el_index < 0 )


      auto field_missing = [&fields]( const int index ) -> bool {
        return (index >= 0) && (static_cast<size_t>(index) >= fields.size());
      };

      if( field_missing(progeny_el_index) || field_missing(progeny_A_index)
         || field_missing(progeny_level_index) || field_missing(fy_thermal_index)
         || field_missing(fy_fast_index) || field_missing(fy_14MeV_index)
         || field_missing(fy_spont_index) )
      {
        throw runtime_error( "Fewer fields (" + std::to_string(fields.size()) + ")"
                            " than expected on line " + std::to_string(line_num) );
      }

      string label = fields[progeny_el_index] + fields[progeny_A_index];
      int level = 0;
      if( !(stringstream(fields[progeny_level_index]) >> level) )
      {
        cout << "Failed to convert level '" << fields[progeny_level_index] << "' to int." << endl;
      }

      // TODO: figure out exactly what level corresponded to, in terms of meta-stable state.
      if( level > 0 )
      {
        label += "m";
#if PERFORM_DEVELOPER_CHECKS
        //if( level > 1 )
        //  cout << label << " has level=" << level << endl;
#endif
      }//if( level > 0 )

      const SandiaDecay::Nuclide * const nuc = db->nuclide(label);
      if( !nuc )
      {
#if PERFORM_DEVELOPER_CHECKS
        // Isotopes that are known to be missing from the SandiaDecay database
        const std::string known_missing_isotopes[] = {
          "ag124m", "ag131", "ag132", "ag133", "as74m", "as84m", "as93", "as94",
          "ba153", "ba154", "ba155", "ba156", "br100", "br86m", "br99", "cd129m",
          "cd133", "cd134", "cd135", "cd136", "ce156", "ce157", "ce158", "ce159",
          "ce160", "ce161", "ce162", "co77", "co78", "co79", "cr67", "cr69", "cr70",
          "cr71", "cs152", "cs153", "cs154", "cu83", "cu84", "dy171", "dy172",
          "dy173", "er176", "er177", "eu166", "eu167", "eu168", "eu169", "eu170",
          "eu171", "eu172", "fe75", "fe76", "ga72m", "ga88", "ga89", "gd167",
          "gd168", "gd169", "gd170", "gd171", "gd172", "ge91", "ge92", "ho173",
          "ho174", "ho175", "i143", "i146", "i147", "i148", "i149", "in133m",
          "in136", "in137", "in138", "in139", "kr102", "la154", "la155", "la156",
          "la157", "la158", "la159", "lu179m", "mn62m", "mn71", "mn72", "mn73",
          "mo117", "mo118", "nd159", "nd160", "nd161", "nd162", "nd163", "nd164",
          "nd165", "nd166", "ni69m", "ni80", "ni81", "ni82", "pd125", "pd127",
          "pd129", "pd130", "pd131", "pm160", "pm161", "pm162", "pm163", "pm164",
          "pm165", "pm166", "pm167", "pm168", "pr156", "pr157", "pr158", "pr159",
          "pr160", "pr161", "pr162", "pr163", "rb104", "rb105", "rb83m", "rh109m",
          "rh125", "ru109m", "sb141", "sb142", "sb143", "sb144", "se85m", "se95",
          "se96", "se97", "sm163", "sm164", "sm165", "sm166", "sm167", "sm168",
          "sm169", "sm170", "sm171", "sn139", "sn140", "sn141", "sr108", "sr109",
          "tb162m", "tb169", "tb170", "tb171", "tb172", "tc121", "te141", "te144",
          "te145", "te146", "tm166m", "tm178", "tm179", "v67", "v68", "xe143m",
          "xe149", "xe150", "xe151", "y110", "y111", "yb181", "zn85", "zn86",
          "zn87", "zr113"
        };

        const std::string *begin = std::begin( known_missing_isotopes );
        const std::string *end = std::end( known_missing_isotopes );
        if( std::find( begin, end, label ) == end )
          cerr << "Failed to get nuc '" << label << "' from decay database - skipping." << endl;
#endif
        continue;
      }

      if( nuc->isStable() )
        continue;

      const vector<const SandiaDecay::Nuclide *> kids = nuc->descendants();
      double max_hl = nuc->halfLife;
      for( const SandiaDecay::Nuclide *kid : kids )
      {
        if( !kid->isStable() )
          max_hl = std::max( max_hl, kid->halfLife );
      }

      if( max_hl < min_halflife )
        continue;

      NuclideYield yield;
      yield.nuclide = nuc;

      auto get_yield = [&line_num]( const string &strval, double &val ){
        if( !strval.empty() && !SpecUtils::parse_double(strval.c_str(), strval.size(), val ) )
          throw runtime_error( "Failed to convert '" + strval
                              + "' to fission yield; line " + std::to_string(line_num) );
      };//get_yield lambda

      if( fy_thermal_index >= 0 )
        get_yield( fields[fy_thermal_index], yield.thermal_yield );
      if( fy_fast_index >= 0 )
        get_yield( fields[fy_fast_index], yield.fast_yield );
      if( fy_14MeV_index >= 0 )
        get_yield( fields[fy_14MeV_index], yield.fourteen_MeV_yield );
      if( fy_spont_index >= 0 )
        get_yield( fields[fy_spont_index], yield.spontaneous_yield );

      const double max_yield = std::max( yield.spontaneous_yield,
                                        std::max( yield.fourteen_MeV_yield,
                                                 std::max(yield.thermal_yield, yield.fast_yield) ) );
      if( max_yield <= 0.0 )
        continue;

      fission_yields->emplace_back( std::move(yield) );
    }//while( SpecUtils::safe_get_line(input, line) )
  }catch( std::exception &e )
  {
    throw runtime_error( "Failed to parse fission file '" + filename + "': " + string(e.what()) );
  }//try / catch to parse file

  std::sort( begin(*fission_yields), end(*fission_yields),
            []( const NuclideYield &lhs, const NuclideYield &rhs ) -> bool {
    const double lhs_max = std::max( lhs.spontaneous_yield,
                                    std::max( lhs.fourteen_MeV_yield,
                                             std::max(lhs.thermal_yield, lhs.fast_yield) ) );
    const double rhs_max = std::max( rhs.spontaneous_yield,
                                    std::max( rhs.fourteen_MeV_yield,
                                             std::max(rhs.thermal_yield, rhs.fast_yield) ) );
    return lhs_max > rhs_max;
  } );


  // Cache results in the FissionDataSrcFile entry
  {
    std::lock_guard<std::mutex> lock( sm_nuc_mix_mutex );
    if( src_entry )
      src_entry->cached_yields = fission_yields;
  }

  return fission_yields;
}//vector<NuclideYield> fission_nuclide_info( const SandiaDecay::Nuclide *nuclide )


}//namespace (closed temporarily so fission_photons(...) has external linkage)


std::shared_ptr<const vector<FissionLine>> fission_photons( const SandiaDecay::Nuclide *nuc, const FissionType type,
                                                             const double irradiation_time_seconds, const double cool_off_time )
{
  const size_t max_cache_photons = 5; //arbitrary - lets speed things a little for the most recent uses, but not waste too much memory
  static std::mutex s_cache_photons_mutex;
  static std::deque<pair<tuple<const SandiaDecay::Nuclide *,int,double,double>,std::shared_ptr<const vector<FissionLine>>>> s_cache_photons;
  
  const std::tuple<const SandiaDecay::Nuclide *,int,double,double> index{nuc,
    static_cast<int>(type), irradiation_time_seconds, cool_off_time
  };
  
  
  {// Begin lock on `s_cache_photons_mutex` to see if we've already computed this
    std::lock_guard<std::mutex> lock( s_cache_photons_mutex );
    
    for( const auto &index_value : s_cache_photons )
    {
      if( index_value.first == index )
        return index_value.second;
    }
  }// End lock on `s_cache_photons_mutex`
  
  
  shared_ptr<const vector<NuclideYield>> fission_yields = fission_nuclide_info( nuc );
  assert( fission_yields );
  if( !fission_yields )
    throw std::logic_error( "fission_nuclide_info returned nullptr." );
  
  auto fission_yield_for_type = [type]( const NuclideYield &n ) -> double {
    switch( type )
    {
      case FissionType::Thermal:     return n.thermal_yield;
      case FissionType::FourteenMeV: return n.fourteen_MeV_yield;
      case FissionType::Fast:        return n.fast_yield;
      case FissionType::Spontaneous: return n.spontaneous_yield;
    }//switch( type )
    
    assert( 0 );
    return 0.0;
  };//fission_yield_for_type(...)
  
  auto fission_type_str = [type]() -> const char * {
    switch( type )
    {
      case FissionType::Thermal:     return "thermal";
      case FissionType::FourteenMeV: return "14 MeV";
      case FissionType::Fast:        return "fast";
      case FissionType::Spontaneous: return "spontaneous";
    }
    
    assert( 0 );
    return "unknown";
  };//fission_type_str(...)
  
  size_t num_nucs_with_yield = 0.0;
  for( const NuclideYield &n : *fission_yields )
  {
    const double yield = fission_yield_for_type( n );
    
    assert( yield >= 0.0 );
    assert( !IsInf(yield) && !IsNan(yield) );
    
    if( (yield <= 0) || IsInf(yield) || IsNan(yield) )
      continue;

    num_nucs_with_yield += 1;
  }//for( const NuclideYield &n : fission_yields )
  
  
  if( !num_nucs_with_yield )
  {
    throw runtime_error( nuc->symbol + " does not have any "
                         + string(fission_type_str()) + " fission yields." );
  }//if( !num_nucs_with_yield )
  
  
  vector<SandiaDecay::NuclideActivityPair> final_activities;
  double activity_norm_divisor = 1.0;
  
  if( type == FissionType::Spontaneous )
  {
    double sf_branch_ratio = 0.0;
    for( const SandiaDecay::Transition * const trans : nuc->decaysToChildren )
    {
      if( trans && (trans->mode == SandiaDecay::DecayMode::SpontaneousFissionDecay) )
        sf_branch_ratio += trans->branchRatio;
    }
    
    if( sf_branch_ratio <= 0.0 )
      throw runtime_error( nuc->symbol + " does not have a spontaneous fission branch in decay data." );
    
    const double source_age = std::max( 0.0, cool_off_time );
    const double lambda = nuc->decayConstant();
    const double initial_parent_activity = 1.0 * SandiaDecay::becquerel;
    
    SandiaDecay::NuclideMixture ager;
    for( const NuclideYield &n : *fission_yields )
    {
      const double yield = fission_yield_for_type( n );
      if( (yield <= 0.0) || IsInf(yield) || IsNan(yield) )
        continue;
      
      ager.addAgedNuclideByNumAtoms( n.nuclide, yield, 0.0 );
    }//for( const NuclideYield &n : *fission_yields )
    
    SandiaDecay::NuclideMixture mixture;
    if( source_age > 0.0 )
    {
      // Integrate with non-uniform timesteps: coarser for old fissions and finer near "now",
      // where short-lived products can dominate the observed spectrum.
      // Each interval uses a 2-point Gauss-Legendre rule for better accuracy than midpoint.
      // Note: the calculates gamma intensities are for at the end of the aging interval (i.e., when the spectrum was taken)
      const double min_dt = 0.1 * PhysicalUnits::second;
      const double frac_step = 0.06; //fraction of remaining time-until-now per interval
      const size_t max_steps = 1200;
      size_t num_steps = 0;
      
      double tau_hi = source_age; // "time until now" at start of interval
      while( (tau_hi > 0.0) && (num_steps < max_steps) )
      {
        const double dt = std::max( min_dt, frac_step * tau_hi );
        const double tau_lo = std::max( 0.0, tau_hi - dt );
        
        const double start_time = source_age - tau_hi;
        const double end_time = source_age - tau_lo;
        const double this_dt = end_time - start_time;
        const double mid_time = 0.5 * (start_time + end_time);
        const double gl_offset = (0.5 * this_dt) / std::sqrt( 3.0 );
        const double sample_times[2] = { mid_time - gl_offset, mid_time + gl_offset };
        
        for( size_t sample_index = 0; sample_index < 2; ++sample_index )
        {
          const double sample_time = sample_times[sample_index];
          const double time_until_now = source_age - sample_time;
          const double parent_activity = initial_parent_activity * std::exp( -lambda * sample_time );
          const double fission_rate = sf_branch_ratio * parent_activity;
          const double sample_weight = 0.5 * this_dt; // (b-a)/2 for each GL2 sample
          
          const vector<SandiaDecay::NuclideNumAtomsPair> num_atoms = ager.numAtoms( time_until_now );
          for( const SandiaDecay::NuclideNumAtomsPair &nuc_num : num_atoms )
            mixture.addNuclideByAbundance( nuc_num.nuclide, sample_weight * fission_rate * nuc_num.numAtoms );
        }//for( size_t sample_index = 0; sample_index < 2; ++sample_index )
        
        tau_hi = tau_lo;
        ++num_steps;
      }//while( (tau_hi > 0.0) && (num_steps < max_steps) )
      
      if( tau_hi > 0.0 )
      {
        // Safety fallback for extremely large ages: do one final midpoint step.
        const double this_dt = tau_hi;
        const double mid_time = source_age - 0.5 * tau_hi;
        const double time_until_now = source_age - mid_time;
        const double parent_activity = initial_parent_activity * std::exp( -lambda * mid_time );
        const double fission_rate = sf_branch_ratio * parent_activity;
        const vector<SandiaDecay::NuclideNumAtomsPair> num_atoms = ager.numAtoms( time_until_now );
        for( const SandiaDecay::NuclideNumAtomsPair &nuc_num : num_atoms )
          mixture.addNuclideByAbundance( nuc_num.nuclide, this_dt * fission_rate * nuc_num.numAtoms );
      }//if( tau_hi > 0.0 )
    }//if( source_age > 0.0 )
    
    final_activities = mixture.activity( 0.0 );
    const double parent_activity_now = initial_parent_activity * std::exp( -lambda * source_age );
    activity_norm_divisor = std::max( parent_activity_now, 1.0E-24 * SandiaDecay::becquerel );
  }else
  {
    // We will have the max-buildup nuclide, buildup by ~1 uCi per second (about 86mCi per day,
    //  or 31 Ci per year)
    double num_atoms_mult_cs137 = std::numeric_limits<double>::max();
    double num_atoms_mult_all = std::numeric_limits<double>::max();
    
    const SandiaDecay::SandiaDecayDataBase *db = DecayDataBaseServer::database();
    const SandiaDecay::Nuclide *cs137 = db->nuclide( "Cs137" );
    assert( cs137 );
    
    for( const NuclideYield &n : *fission_yields )
    {
      const double yield = fission_yield_for_type( n );
      if( (yield <= 0.0) || IsInf(yield) || IsNan(yield) )
        continue;
      
      if( n.nuclide && (n.nuclide == cs137) )
      {
        const double num_atoms_in_uCi = n.nuclide->activityToNumAtoms( 1.0E-6*SandiaDecay::Ci );
        num_atoms_mult_cs137 = num_atoms_in_uCi / yield;
      }
      
      if( n.nuclide->halfLife > 60*SandiaDecay::second )
      {
        const double num_atoms_in_uCi = n.nuclide->activityToNumAtoms( 1.0E-6*SandiaDecay::Ci );
        num_atoms_mult_all = std::min( num_atoms_mult_all, num_atoms_in_uCi / yield );
      }
    }//for( const NuclideYield &n : *fission_yields )
    
    assert( num_atoms_mult_all != std::numeric_limits<double>::max() );
    assert( num_atoms_mult_cs137 != std::numeric_limits<double>::max() );
    assert( num_atoms_mult_all > 0.0 );
    assert( num_atoms_mult_cs137 > 0.0 );
    if( (num_atoms_mult_cs137 == std::numeric_limits<double>::max())
       || (num_atoms_mult_cs137 <= 0.0)
       || IsInf(num_atoms_mult_cs137)
       || IsNan(num_atoms_mult_cs137) )
    {
      num_atoms_mult_cs137 = num_atoms_mult_all;
    }
    
    SandiaDecay::NuclideMixture ager;
    for( const NuclideYield &n : *fission_yields )
    {
      const double yield = fission_yield_for_type( n );
      if( (yield <= 0.0) || IsInf(yield) || IsNan(yield) )
        continue;
      
      ager.addAgedNuclideByNumAtoms( n.nuclide, yield*num_atoms_mult_cs137, 0.0 );
    }//for( const NuclideYield &n : *fission_yields )
    
    // Now we will crate a mixture that will represent, for its t=0, the end of
    //  build up, and after the looping over all the time steps, it will have
    //  all the information we want.
    SandiaDecay::NuclideMixture mixture;
    
    // This integration is very niave, and could be greatly improved.
    //  However, informal checks show for irradiation time of months, and common
    //  neutron activation products in metals, accuracy and numeric error didn't
    //  become notable issues (checked smaller time deltas, as well as using 128 bit,
    //  instead of 64 bit internal precisions in SandiaDecay, as well as exact
    //  expectations).
    auto do_integrate = [&mixture, &ager, irradiation_time_seconds]( double start_time,
                                                                    const double end_integration_time, const double dt ) {
      for( ; start_time < end_integration_time; start_time += dt )
      {
        const double end_time = std::min( start_time + dt, end_integration_time );
        const double this_dt = end_time - start_time;
        const double mid_time = 0.5*(start_time + end_time);
        const double time_until_irad_end = irradiation_time_seconds - mid_time;
        
        // Get the number of atoms, for all activation products, and their progeny, we expect
        //  at the end of buildup time.
        const vector<SandiaDecay::NuclideNumAtomsPair> num_atoms = ager.numAtoms( time_until_irad_end );
        for( const SandiaDecay::NuclideNumAtomsPair &nuc_num : num_atoms )
          mixture.addNuclideByAbundance( nuc_num.nuclide, (this_dt / irradiation_time_seconds)*nuc_num.numAtoms );
      }//for( loop over buildup time )
    };//do_integrate lambda
    
    // Define how many seconds each time-step should be.
    //  A smaller time step should be more accurate, but you should take into account the
    //  half-lives of the nuclides you care about are.
    const int num_irad_steps = 200; //chosen arbitrarily
    const double time_delta = irradiation_time_seconds / num_irad_steps;
    
    // We do a very niave integration at the half-poin of each time integral - but if that
    //  half-timestep is compible to the half-lives we care about, as indicated by cool off time,
    //  then we can do a finer-stepped integration the last little bit of the integral, so the
    //  answer will be more accurate, especially for short-lived isotope
    //  TODO: this is only a very niave decision of what interval to use for finer integration - should revist
    double initial_end_time = irradiation_time_seconds;
    if( cool_off_time > 0.0 && cool_off_time < time_delta )
      initial_end_time -= cool_off_time;
    else if( cool_off_time < 5*time_delta )
      initial_end_time -= 5*time_delta;
    
    do_integrate( 0.0, initial_end_time, time_delta );
    if( initial_end_time != irradiation_time_seconds )
    {
      const double fine_time_delta = (irradiation_time_seconds - initial_end_time) / num_irad_steps;
      do_integrate( initial_end_time, irradiation_time_seconds, fine_time_delta );
    }
    
    final_activities = mixture.activity( cool_off_time );
    activity_norm_divisor = 1.0;
  }//if( type == FissionType::Spontaneous ) / else
  
  vector<FissionLine> all_lines;
  
  for( const SandiaDecay::NuclideActivityPair &nap : final_activities )
  {
    const SandiaDecay::Nuclide * const act_nuc = nap.nuclide;
    assert( act_nuc );
    for( const SandiaDecay::Transition * const trans : act_nuc->decaysToChildren )
    {
      for( const SandiaDecay::RadParticle &part : trans->products )
      {
        switch( part.type )
        {
          case SandiaDecay::BetaParticle:
          case SandiaDecay::AlphaParticle:
          case SandiaDecay::CaptureElectronParticle:
            break;
            
          case SandiaDecay::XrayParticle:
          case SandiaDecay::GammaParticle:
          case SandiaDecay::PositronParticle:
          {
            FissionLine line;
            line.parent = act_nuc;
            line.transition = trans;
            line.particle_type = part.type;
            line.energy = part.energy;
            line.relative_amplitude = part.intensity * trans->branchRatio
                                    * nap.activity / activity_norm_divisor;
            if( part.type == SandiaDecay::PositronParticle )
              line.relative_amplitude *= 2.0;
            
            all_lines.push_back( std::move(line) );
            break;
          }
        }//switch( part.type )
      }//for( const SandiaDecay::RadParticle &part : trans->products )
    }//for( const SandiaDecay::Transition * const trans : nuc->decaysToChildren )
  }//for( const auto &nap : after_cool_off_activities )
  
  // If lines are all pretty much the same energy, we will sum thier amplitude, and keep them all
  vector<pair<double,size_t>> amp_to_index;
  amp_to_index.reserve( all_lines.size() );
  for( size_t i = 0; i < all_lines.size(); /* i incrememted in inner loop */ )
  {
    double rel_amp = 0.0;
    const FissionLine &line = all_lines[i];
    
    size_t end_run = i;
    for( ; (end_run < all_lines.size())
        && (fabs(all_lines[end_run].energy - line.energy) < 0.01);
        ++end_run )
    {
      rel_amp += all_lines[end_run].relative_amplitude;
    }//for( size_t j = i + 1; j < all_lines.size(); ++j, ++i )
    
    assert( end_run > i );
    
    for( size_t j = i; j < end_run; ++j, ++i )
      amp_to_index.emplace_back( rel_amp, j );
  }//for( size_t i = 0; i < all_lines.size(); ++i )
  
  assert( amp_to_index.size() == all_lines.size() );
  
  // Now sort from biggest to smallest amplitude.
  std::sort( begin(amp_to_index), end(amp_to_index),
            []( const pair<double,size_t> &lhs, const pair<double,size_t> &rhs ) -> bool {
    return lhs.first > rhs.first;
  } );
  
  
  const size_t max_lines = 2200; //arbitrary
  auto keeper_lines = make_shared<vector<FissionLine>>();
  for( size_t i = 0; i < amp_to_index.size() && i < max_lines; ++i )
  {
    keeper_lines->push_back(all_lines[amp_to_index[i].second] );
  }//for( size_t i = 0; i < answer.size(); ++i )
  
  
  // Sort all lines by energy
  std::sort( begin(*keeper_lines), end(*keeper_lines),
            []( const FissionLine &lhs, const FissionLine &rhs ) -> bool {
    if( lhs.energy == rhs.energy ) // If same energy, put larger amplitude to left
      return rhs.relative_amplitude < lhs.relative_amplitude;
    return lhs.energy < rhs.energy;
  } );
  
  
  {// Begin lock on `s_cache_photons_mutex` to see if we've already computed this
    std::lock_guard<std::mutex> lock( s_cache_photons_mutex );
    s_cache_photons.emplace_front( index, keeper_lines );
    if( s_cache_photons.size() > max_cache_photons )
      s_cache_photons.resize( max_cache_photons );
  }// End lock on `s_cache_photons_mutex`
  
  
  return keeper_lines;
}//shared_ptr<vector<FissionLine>> fission_photons(...)


bool parse_fission_source_text( const std::string &text, const SandiaDecay::Nuclide *&nuc_out,
                                FissionType &type_out, double &buildup_out )
{
  // Input can be:
  //   "Fission U238 Thermal, 1d buildup"    (induced-fission)
  //   "Cf252 + Spontaneous Fission"          (spontaneous fission)
  //   "Fission Cf252 Spontaneous"            (also supported)
  if( !SpecUtils::icontains( text, "Fission" ) )
    return false;

  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
  if( !db )
    return false;

  string input_txt = text;
  SpecUtils::ireplace_all( input_txt, "Fission", " " );
  SpecUtils::ireplace_all( input_txt, "+", "," );
  SpecUtils::ireplace_all( input_txt, "  ", " " );
  SpecUtils::trim( input_txt );

  FissionType type = FissionType::Thermal;
  if( SpecUtils::icontains(input_txt, "Thermal") )
  {
    type = FissionType::Thermal;
    SpecUtils::ireplace_all( input_txt, "Thermal", "" );
  }else if( SpecUtils::icontains(input_txt, "Fast") )
  {
    type = FissionType::Fast;
    SpecUtils::ireplace_all( input_txt, "Fast", "" );
  }else if( SpecUtils::icontains(input_txt, "14 MeV")
           || SpecUtils::icontains(input_txt, "14MeV")
           || SpecUtils::icontains(input_txt, "14-MeV") )
  {
    type = FissionType::FourteenMeV;
    SpecUtils::ireplace_all( input_txt, "14MeV", "" );
    SpecUtils::ireplace_all( input_txt, "14 MeV", "" );
    SpecUtils::ireplace_all( input_txt, "14-MeV", "" );
  }else if( SpecUtils::icontains(input_txt, "Spontaneous") )
  {
    type = FissionType::Spontaneous;
    SpecUtils::ireplace_all( input_txt, "Spontaneous", "" );
  }else
  {
    return false;
  }

  // We'll leave a mark where "buildup", and later the nuclide, was, as a time doesnt continue past these
  const string buildup_mark = "|", other_mark = "||";
  SpecUtils::ireplace_all( input_txt, "buildup", " | " );
  SpecUtils::ireplace_all( input_txt, "build-up", " | " );
  SpecUtils::ireplace_all( input_txt, "build up", " | " );
  SpecUtils::ireplace_all( input_txt, "  ", " " );
  SpecUtils::trim( input_txt );

  const auto has_digit = []( const string &field ) -> bool {
    return std::any_of( begin(field), end(field), []( const char c ){ return (c >= '0') && (c <= '9'); } );
  };
  const auto has_letter = []( const string &field ) -> bool {
    return std::any_of( begin(field), end(field), []( const char c ){ return std::isalpha( static_cast<unsigned char>(c) ); } );
  };

  vector<string> fields, clauses;
  vector<bool> after_comma; //same size as `fields`
  SpecUtils::split( clauses, input_txt, "," );
  for( const string &clause : clauses )
  {
    vector<string> clause_fields;
    SpecUtils::split( clause_fields, clause, " " );
    bool first_field = true;
    for( const string &field : clause_fields )
    {
      if( (!has_digit(field) && !has_letter(field) && (field != buildup_mark))  //e.g., the dash of "U - 235"
         || SpecUtils::iequals_ascii(field, "of") )
        continue;
      fields.push_back( field );
      after_comma.push_back( first_field );
      first_field = false;
    }//for( const string &field : clause_fields )
  }//for( const string &clause : clauses )

  // Find the fissioning nuclide; it is one field (e.g., "Pu239"), or an element and a number (e.g., "Pu", "239").  We cant
  //  use `db->nuclide(...)` on more text than this, as it takes the largest number, so maybe the buildup, as the mass number.
  const auto heavy_nuclide = [db]( const string &label ) -> const SandiaDecay::Nuclide * {
    const SandiaDecay::Nuclide * const candidate = db->nuclide( label );
    return (candidate && (candidate->atomicNumber >= 90)) ? candidate : nullptr;  //"90 y" isnt Y90
  };
  const auto are_element_and_number = [&]( const string &element, const string &number ) -> bool {
    return has_letter(element) && !has_digit(element) && has_digit(number) && !has_letter(number);
  };

  const SandiaDecay::Nuclide *nuc = nullptr;
  for( size_t i = 0; !nuc && (i < fields.size()); ++i )
  {
    size_t num_fields = 1;
    nuc = heavy_nuclide( fields[i] );
    if( !nuc && ((i + 1) < fields.size())
       && (are_element_and_number(fields[i], fields[i+1]) || are_element_and_number(fields[i+1], fields[i])) )
    {
      num_fields = 2;
      nuc = heavy_nuclide( fields[i] + fields[i+1] );
    }

    if( !nuc )
      continue;

    fields.erase( begin(fields) + i + 1, begin(fields) + i + num_fields );
    after_comma.erase( begin(after_comma) + i + 1, begin(after_comma) + i + num_fields );
    fields[i] = other_mark;

    // "Am242 m" isnt the ground state
    const SandiaDecay::Nuclide * const isomer = ((i + 1) < fields.size()) ? db->nuclide( nuc->symbol + fields[i+1] ) : nullptr;
    if( isomer && (isomer->isomerNumber > 0) )
      nuc = isomer;
  }//for( loop over fields to find nuclide )

  if( !nuc || (nuc->isomerNumber > 0) )
    return false;

  // Look for a buildup time in the remaining fields (e.g., "1d", "1 y", "3 days"); it may have a few parts (e.g., "1 d 12 h"),
  //  each less than the unit of the one before it.  If it isnt clear what is meant (e.g., "1,5 d", or "1 d 36 h"), we wont
  //  guess, but give the same answer as when there is no buildup time.
  const auto starts_number = []( const string &field ) -> bool {
    return !field.empty() && (((field[0] >= '0') && (field[0] <= '9')) || (field[0] == '.'));
  };

  // Reads a number and its unit (e.g., "3d", or "3", "days"); returns the number of fields used, or zero if it isnt a time
  const auto read_time = [&]( const size_t index, double &time, double &unit ) -> size_t {
    const string &field = fields[index];
    const string next = ((index + 1) < fields.size()) ? fields[index+1] : string();

    // Try two fields first, and then one
    for( size_t nfields = ((next.empty() || starts_number(next)) ? 1 : 2); nfields > 0; --nfields )
    {
      try
      {
        time = PhysicalUnits::stringToTimeDuration( (nfields == 2) ? (field + " " + next) : field );

        double number = 0.0;
        stringstream( field.substr( 0, field.find_first_not_of("0123456789.") ) ) >> number;
        unit = (number > 0.0) ? (time / number) : time;
        return nfields;
      }catch( std::exception & )
      {
      }
    }//for( try two fields, and then one )

    return 0;
  };//read_time

  // Returns the index one past the time starting at `index`, which may have a few parts, but no commas (e.g., "5 h 30 m")
  const auto end_of_time = [&]( size_t index ) -> size_t {
    double time = 0.0, unit = 0.0, previous_unit = std::numeric_limits<double>::infinity();
    while( (index < fields.size()) && starts_number(fields[index]) )
    {
      const size_t nfields = read_time( index, time, unit );
      if( (nfields == 0) || (time >= previous_unit) )
        break;
      previous_unit = unit;
      index += nfields;
      if( (index < fields.size()) && after_comma[index] )
        break;
    }//while( there may be another part of the time )
    return index;
  };//end_of_time

  const auto starts_with_any = []( const string &field, const std::initializer_list<const char *> words ) -> bool {
    return std::any_of( std::begin(words), std::end(words), [&field]( const char * const word ){
      return SpecUtils::istarts_with( field, word );
    } );
  };
  const auto is_decay_word = [&]( const string &field ) -> bool {
    return starts_with_any( field, {"decay", "cool", "wait", "delay", "age"} );
  };

  // Returns the index of the time that comes after, and belongs to, a word like "decay" (e.g., "decay 5 h", or "cooled for
  //  5 h"), or `fields.size()` if there isnt one, in which case the word belongs to the time before it (e.g., "5 h decay").
  //  The time may be after a comma only if the word is too (e.g., "decay, 5 h").
  const auto time_after_word = [&]( const size_t word ) -> size_t {
    if( has_digit(fields[word]) ) //e.g., "decay=5h"
      return word;

    for( size_t i = word + 1; i < fields.size(); ++i )
    {
      if( after_comma[i] && (!after_comma[word] || !starts_number(fields[i])) )
        break;

      if( has_digit(fields[i]) )
      {
        // The second time of "5 d decay 3 d buildup" is the buildup, but the first one of "decay 5 h buildup 1 d" isnt
        const size_t next = end_of_time( i );
        const bool is_buildup = ((next < fields.size()) && !after_comma[next]
                  && ((fields[next] == buildup_mark) || SpecUtils::iequals_ascii(fields[next], "irradiation"))
                  && (((next + 1) >= fields.size()) || after_comma[next+1] || !starts_number(fields[next+1])));
        return is_buildup ? fields.size() : i;
      }//if( has_digit(fields[i]) )

      if( !has_letter(fields[i]) ) //the buildup, or the nuclide
        break;

      // e.g., "5 h cooling after 1 d"
      if( !after_comma[word] && starts_with_any(fields[i], {"after", "and", "then", "with", "follow", "irradiat"}) )
        break;
    }//for( loop over rest of the fields, up to a comma )

    return fields.size();
  };//time_after_word

  // The time after the irradiation isnt part of the buildup (e.g., "1 d, 5 h decay", or "1 d, decay 5 h"), so take it out
  bool unclear_decay = false; //If it isnt clear which time is the one after the irradiation, e.g., "30 d, decay, 2 h"
  for( size_t i = 0; (type != FissionType::Spontaneous) && (i < fields.size()); ++i )
  {
    size_t first = i, last = i; //`last` is one past the last field to take out
    if( is_decay_word(fields[i]) )
    {
      const size_t time_start = time_after_word( i );
      const size_t time_end = end_of_time( time_start );
      if( time_end > time_start )
        last = time_end;
      unclear_decay |= ((last > first) && (time_start > i) && after_comma[time_start] && (i > 0) && has_letter(fields[i-1]));
    }else if( starts_number(fields[i]) )
    {
      const size_t time_end = end_of_time( i );
      if( time_end == i )
        continue;

      bool is_decay = false;
      if( time_end < fields.size() )
      {
        const string &word = fields[time_end];
        const bool same_clause = !after_comma[time_end];
        if( is_decay_word(word)
           || (same_clause && starts_with_any(word, {"old", "since", "elapse", "rest", "measure", "count"})) )
          is_decay = (time_after_word(time_end) == fields.size());
        else
          is_decay = (same_clause && starts_with_any(word, {"after", "later", "post", "ago"}));
      }//if( time_end < fields.size() )

      if( (i > 0) && (fields[i-1] == buildup_mark) && !after_comma[i] )
      {
        // This is marked as the buildup, so only what is right before the word can be the decay (e.g., "buildup 1 d 5 h decay")
        double time = 0.0, unit = 0.0;
        first += read_time( i, time, unit );
        is_decay = (is_decay && !after_comma[time_end]);
      }

      if( !is_decay )
      {
        i = time_end - 1;
        continue;
      }

      last = time_end + 1;
    }//if( a word like "decay" ) / else if( a time )

    if( last > first )
    {
      std::fill( begin(fields) + first, begin(fields) + last, other_mark );
      i = last - 1;
    }
  }//for( loop over fields to take out the time after the irradiation )

  // The energy of the neutrons is not part of the time: "2 MeV", "500keV", or, for thermal ones, also just "0.0253"
  const auto is_energy = [&]( const size_t index ) -> bool {
    const string &field = fields[index];
    const bool has_next = (((index + 1) < fields.size()) && !after_comma[index+1]);
    if( SpecUtils::iends_with(field, "eV") || (has_next && SpecUtils::iends_with(fields[index+1], "eV")) )
      return true;

    double number = 0.0;
    const bool has_unit = (has_next && has_letter(fields[index+1]) && !starts_number(fields[index+1]));
    return (!has_unit && (field.find_first_not_of("0123456789.") == string::npos)
            && (stringstream(field) >> number) && (number < 0.1));
  };//is_energy

  double buildup = 0.0, previous_unit = 0.0;
  bool other_word = false; //If there was a word that does not belong to the time after (the first part of) it
  for( size_t i = 0; (type != FissionType::Spontaneous) && (i < fields.size()); ++i )
  {
    const string &field = fields[i];
    if( !starts_number(field) )
    {
      if( (buildup > 0.0) && !has_letter(field) ) //one of the marks
      {
        // It isnt clear what the first time of "2 h, buildup 30 d" is
        if( (field == buildup_mark) && after_comma[i] && ((i + 1) < fields.size())
           && !after_comma[i+1] && starts_number(fields[i+1]) )
          buildup = 0.0;
        break;
      }
      other_word |= ((buildup > 0.0) && !starts_with_any(field, {"and", "plus"}));
      continue;
    }

    // Two numbers after each other may be a decimal comma, a thousands separator, or a typo
    if( ((i + 1) < fields.size()) && starts_number(fields[i+1])
       && (field.find_first_not_of("0123456789") == string::npos) )
    {
      buildup = 0.0;
      break;
    }

    if( is_energy(i) )
      continue;

    double time = 0.0, unit = 0.0;
    const size_t nfields = read_time( i, time, unit );
    if( (nfields == 0) && other_word ) //a number for something else
      break;

    // If only a part of the time is understood (e.g., "1 week 3 d", or "1 d 5 hourz"), then none of it can be used
    if( (nfields == 0) || other_word )
    {
      buildup = 0.0;
      break;
    }

    i += (nfields - 1);

    if( time < 1.0*PhysicalUnits::second )
      continue;

    if( (buildup > 0.0) && (time >= previous_unit) )
    {
      buildup = 0.0;
      break;
    }

    previous_unit = unit;
    buildup += time;
  }//for( loop over fields )

  nuc_out = nuc;
  type_out = type;
  buildup_out = unclear_decay ? 0.0 : buildup;
  return true;
}//bool parse_fission_source_text(...)


namespace
{


// A pure coincidence-sum reference line.  `e_c` is 0 for a two-photon sum.
// `rate` is the absolute per-parent-decay detected rate (already activity weighted).
ReferenceLineInfo::RefLine make_sum_ref_line( const SandiaDecay::Nuclide * const nuc,
                                             const double e_a, const double e_b,
                                             const double e_c, const double rate )
{
  ReferenceLineInfo::RefLine line;
  line.m_energy = e_a + e_b + e_c;
  line.m_decay_intensity = rate;
  line.m_parent_nuclide = nuc;
  line.m_particle_type = ReferenceLineInfo::RefLine::Particle::Gamma;
  line.m_source_type = ReferenceLineInfo::RefLine::RefGammaType::CoincidenceSumPeak;
  if( e_c <= 0.0 )
  {
    line.m_sum_energies[0] = static_cast<float>( std::min( e_a, e_b ) );
    line.m_sum_energies[1] = static_cast<float>( std::max( e_a, e_b ) );
  }

  char buffer[128] = { '\0' };
  if( e_c > 0.0 )
    snprintf( buffer, sizeof(buffer), "Cascade sum %s (%.1f + %.1f + %.1f keV)",
              nuc->symbol.c_str(), e_a, e_b, e_c );
  else
    snprintf( buffer, sizeof(buffer), "Cascade sum %s (%.1f + %.1f keV)",
              nuc->symbol.c_str(), e_a, e_b );
  line.m_decaystr = buffer;

  return line;
}//make_sum_ref_line(...)


// ===================== True-coincidence (cascade) summing ====================
//
// Covers both halves of true-coincidence summing, for gamma-gamma, gamma-xray and
// xray-xray coincidences plus gamma triples:
//
//   - summing-OUT, the loss from a real photopeak when a coincident photon also
//     deposits, comes from the CeeLo engine (ceelo::compute_cascade_analytic),
//     which is asked for one energy window per (cluster of) displayed line; and
//   - summing-IN, the gain where coincident photons land together, is enumerated
//     here from the cascade coincidence links.  A sum that falls on a displayed
//     line makes that line taller; one that falls clear of every line becomes a
//     peak of its own.
//
// Summing-IN is enumerated here rather than taken from the engine because the
// engine only does so for a branch carrying a daughter level scheme, and the
// x-ray model this uses rules that out for every branch - see the CascadeOptions
// below for why that trade is made.  If the display can ever afford the vacancy
// model, the engine's own (exact) summing-IN becomes available and this
// enumeration can go away.
//
// The caller supplies bare absolute FEP/total efficiency functors
// (RefLineInput::m_summing_fep_eff / m_summing_total_eff) at the user's assumed
// distance; the shielding is folded in here - uncollided transmission for FEP,
// transmission plus GADRAS down-scatter for total.
//
// The intent is to show WHERE summing effects are, not to be rigorously correct
// in amplitude.
//
// Fills cnet_map[(nuclide, round(energy))] with the summing-OUT survival for each
// real line, sum_in_map with the absolute rate folded onto a real line, and
// appends pure sum peaks to `sum_peaks` (m_decay_intensity = absolute
// per-parent-decay detected rate, already scaled by the caller's activity-fraction
// `weight`).
void compute_cascade_summing_for_nuclide(
        const SandiaDecay::Nuclide * const nuc,
        const double age,
        const double weight,
        const RefLineInput &input,
        const std::vector<std::pair<double,double>> &real_lines,
        std::map<std::pair<const SandiaDecay::Nuclide *,long long>,double> &cnet_map,
        std::map<std::pair<const SandiaDecay::Nuclide *,long long>,double> &sum_in_map,
        std::vector<ReferenceLineInfo::RefLine> &sum_peaks )
{
  if( !nuc || !input.m_summing_fep_eff || (weight <= 0.0) )
    return;

  auto energy_key = []( const double e ) -> long long {
    return static_cast<long long>( std::llround( e * 10.0 ) );  //0.1 keV buckets
  };

  // 1) Build the correlated decay cascades (handles progeny in-growth at `age`).
  std::vector<ceelo::DecayCascade> cascades;
  try
  {
    ceelo::cascade_adapter::CascadeOptions copt;
    copt.age_seconds = age / PhysicalUnits::second;
    // Match the displayed real-line progeny basis: prompt-only sources use prompt
    //  equilibrium; otherwise progeny grow in over `age` (like addNuclideByActivity),
    //  so decay-chain daughter summing sits on the same activity scale as the
    //  daughter's own displayed lines.
    copt.prompt_equilibrium = input.m_promptLinesOnly;
    // Use the transition-group x-ray model (flat x-ray members carrying coincidence
    //  links) rather than the vacancy-level model.  This is a deliberate speed
    //  trade: the vacancy model is what lets the adapter build a daughter level
    //  scheme, which in turn lets the engine do exact summing-IN, but it expands
    //  every converting transition into ~25 x-ray line occurrences and the engine's
    //  pair enumeration then costs (measured, Release, at contact) 36-78 ms per
    //  energy window for Eu-152 and 0.36-0.85 s for Am-241, against 0.01-0.06 ms
    //  with flat members - seconds to minutes for one update of a display that has
    //  to redraw on every option change.  With flat members the engine still gives
    //  the per-line summing-OUT (its pairwise model for a branch with no level
    //  scheme), and the coincidence sums are enumerated below, which is also what
    //  keeps gamma-xray and xray-xray sums available (CeeLo links each K x-ray to
    //  the other K lines, and to itself via CascadeMember::self_pair_prob, from the
    //  two-vacancy law, so e.g. Pb-203's Tl Ka1+Ka2 = 143.7 keV appears).
    copt.include_xrays = true;
    copt.vacancy_xray_model = false;
    cascades = ceelo::cascade_adapter::build_cascades( nuc, copt );
  }catch( std::exception & )
  {
    return;
  }
  if( cascades.empty() )
    return;

  const std::function<double(float)> &Tfcn = input.m_shielding_att;
  const std::function<double(double)> &fepFcn = input.m_summing_fep_eff;
  const std::function<double(double)> &totFcn = input.m_summing_total_eff;
  auto trans = [&Tfcn]( const double e ) -> double { return Tfcn ? Tfcn( static_cast<float>(e) ) : 1.0; };

  // The absolute FEP/total efficiency functors dispatch to the (relatively
  //  expensive) Monte-Carlo detector response; the same emission energies are
  //  queried many times (enumeration + the analytic engine's partner lookups),
  //  so memoize by 0.1 keV bucket.  This is single-threaded (session thread).
  std::map<long long,double> fep_cache, tot_cache;
  auto cached_fep = [&fepFcn,&fep_cache]( const double e ) -> double {
    const long long k = static_cast<long long>( std::llround( e * 10.0 ) );
    const auto pos = fep_cache.find( k );
    if( pos != end(fep_cache) )
      return pos->second;
    const double v = fepFcn ? fepFcn( e ) : 0.0;
    fep_cache.emplace( k, v );
    return v;
  };
  auto cached_tot = [&totFcn,&tot_cache]( const double e ) -> double {
    const long long k = static_cast<long long>( std::llround( e * 10.0 ) );
    const auto pos = tot_cache.find( k );
    if( pos != end(tot_cache) )
      return pos->second;
    const double v = totFcn ? totFcn( e ) : 0.0;
    tot_cache.emplace( k, v );
    return v;
  };

  // Half-width of the energy windows handed to the engine.  It decides (a) which
  //  emitted lines the engine groups into one "peak" (sharing one summing factor),
  //  and (b) which coincidence SUMS count as landing on that peak.  We keep it
  //  tight (0.25 keV, resolvable on HPGe) rather than CeeLo's NaI-scale 1.5 keV
  //  default: only a sum essentially on top of a real line (e.g. Ra-226
  //  1120.3+609.3 = 1729.60 vs the 1729.595 gamma) folds into it and makes it
  //  taller; a resolvable sum (e.g. Ba-133 276.4+81 = 357.4, next to the 356
  //  gamma) stays a separate sum peak.
  const double match_tol = 0.25;  //keV

  // Sorted displayed-line energies for O(log n) nearest-line lookup.  Returns the
  //  nearest real line within match_tol, or NaN if none.
  std::vector<double> sorted_real;
  sorted_real.reserve( real_lines.size() );
  for( const std::pair<double,double> &rl : real_lines )
    sorted_real.push_back( rl.first );
  std::sort( begin(sorted_real), end(sorted_real) );
  auto nearest_real = [&sorted_real,match_tol]( const double e ) -> double {
    if( sorted_real.empty() )
      return std::numeric_limits<double>::quiet_NaN();
    const auto it = std::lower_bound( begin(sorted_real), end(sorted_real), e );
    double best = std::numeric_limits<double>::quiet_NaN(), bestd = match_tol;
    if( (it != end(sorted_real)) && (std::fabs(*it - e) <= bestd) ){ bestd = std::fabs(*it - e); best = *it; }
    if( it != begin(sorted_real) ){ const double v = *(it-1); if( std::fabs(v - e) <= bestd ) best = v; }
    return best;
  };

  // GADRAS shield-scatter augmentation of the total efficiency (only when shielded).
  GammaInteractionCalc::ShieldScatterAugment scatter;
  if( (input.m_summing_shield_ad > 0.0f) && totFcn )
  {
    try
    {
      std::set<double> part_e;
      for( const ceelo::DecayCascade &dc : cascades )
        for( const ceelo::CascadeMember &m : dc.members )
          if( m.energy_keV >= 5.0 )
            part_e.insert( m.energy_keV );
      const std::vector<double> part_e_vec( begin(part_e), end(part_e) );
      const std::function<double(double)> eps_totint = [&cached_tot]( double e ){ return cached_tot(e); };
      scatter.build( part_e_vec, eps_totint, input.m_summing_shield_fracH,
                     InterSpec::staticDataDirectory() );
    }catch( std::exception & )
    {
      //leave the augment invalid -> transmission-only summing-out
    }
  }//if( shielding present )

  const double shield_an = input.m_summing_shield_an;
  const double shield_ad = input.m_summing_shield_ad;
  auto eps_fep_sh = [&cached_fep,&trans]( const double e ) -> double { return cached_fep(e) * trans(e); };

  // Direction moments for the gamma-gamma angular correlation - the same detector and distance as
  //  the efficiencies (collinear, i.e. the W(0) limit, where the geometry is unknown) - memoized by
  //  0.1 keV bucket like them.  The engine (summing-out) gets them through its provider below, so
  //  the coincidence sums here and the engine's corrections use one correlation model.
  const std::function<bool(double,bool,ceelo::DirectionMoments &)> &momentsFcn = input.m_summing_direction_moments;
  std::map<std::pair<long long,bool>,std::pair<bool,ceelo::DirectionMoments>> moments_cache;
  auto cached_moments = [&momentsFcn,&moments_cache]( const double e, const bool fep,
                                                      ceelo::DirectionMoments &out ) -> bool {
    const std::pair<long long,bool> key( static_cast<long long>( std::llround( e * 10.0 ) ), fep );
    const auto pos = moments_cache.find( key );
    if( pos != end(moments_cache) )
    {
      out = pos->second.second;
      return pos->second.first;
    }
    const bool ok = momentsFcn && momentsFcn( e, fep, out );
    if( !ok )
      out = ceelo::DirectionMoments::collinear();
    moments_cache.emplace( key, std::make_pair( ok, out ) );
    return ok;
  };

  //The angular-correlation factor of two coincident photons, both full-energy detected.
  auto pair_angular_g = [&cached_moments]( const ceelo::CoincidenceLink &lnk, const double ea,
                                           const double eb ) -> double {
    if( !lnk.has_correlation )
      return 1.0;
    ceelo::DirectionMoments ma, mb;
    cached_moments( ea, true, ma );
    cached_moments( eb, true, mb );
    return ceelo::angular_correlation_factor( lnk.a2, lnk.a4, ma, mb );
  };
  auto eps_tot_sh = [&cached_tot,&trans,&scatter,shield_an,shield_ad]( const double e ) -> double {
    double shield = trans(e);
    if( scatter.valid() )
      shield += scatter.evaluate( e, shield_an, shield_ad );
    return cached_tot(e) * shield;
  };

  //Brightest line: the scale everything below is judged against.  The chart
  //  normalizes photon amplitudes to the strongest line, so a rate far below this
  //  can never be seen no matter what summing does to it.  The user can hide the
  //  real lines and keep the sums, in which case there is nothing displayed to
  //  measure against and the brightest emission of the cascades is used instead.
  //
  //  The passed-in line intensities are already scaled by the caller's activity
  //  fraction, while the coincidence gains below are per parent decay (`weight` is
  //  applied to them at the end), so divide it back out here - otherwise every
  //  threshold is off by `weight` for a nuclide-mixture component.
  double max_line_rate = 0.0;
  for( const std::pair<double,double> &rl : real_lines )
    max_line_rate = std::max( max_line_rate, (rl.second/weight) * eps_fep_sh(rl.first) );

  if( max_line_rate <= 0.0 )
  {
    for( const ceelo::DecayCascade &dc : cascades )
    {
      for( const ceelo::CascadeMember &m : dc.members )
      {
        if( m.energy_keV >= 5.0 )
          max_line_rate = std::max( max_line_rate,
                                    dc.branch_weight * m.intensity * eps_fep_sh(m.energy_keV) );
      }
    }
  }//if( no displayed lines to measure against )

  if( max_line_rate <= 0.0 )
    return;

  //The faintest coincidence sum worth carrying, relative to the strongest line the
  //  chart normalizes to.  The SAME floor decides whether a sum is drawn as its own
  //  peak and whether a sum folded onto a faint line is kept, so that nudging a sum
  //  energy across a real line cannot make it appear or vanish.
  const double min_cand_rate = 1.0E-7 * max_line_rate;
  //A third coincident photon costs another efficiency factor (~1e-2 at contact,
  //  smaller further out), so only a pair already this bright can seed a visible
  //  triple - which keeps the triple search off the dense, weak part of a chain.
  const double min_triple_seed = 100.0 * min_cand_rate;

  // --- Coincidence sums, from the cascade coincidence links ---
  //  Each coincident pair (and each mutually-coincident triple, and each line that
  //  can be emitted twice in one decay - two K x-rays of the same line) contributes
  //  the joint probability that all of its photons are emitted and each fully
  //  detected, reduced by the chance some OTHER photon of the same decay also
  //  deposits and pushes the event out of the peak.  Sums that land on a
  //  displayed line make that line taller; the rest become their own peaks.
  //
  //  `gain` is the drawn rate, and doubles as the ranking key for which sums are
  //  worth showing at all.
  //
  //  The engine is not asked for these: it enumerates summing-IN only for a branch
  //  carrying a daughter level scheme, and the x-ray model chosen above rules that
  //  out for every branch (see the CascadeOptions note).
  struct SumCand
  {
    double gain = 0.0;                       //summed rate at this energy
    double e_a = 0.0, e_b = 0.0, e_c = 0.0;  //strongest contributing components (e_c==0 -> a pair)
    double best = 0.0;                       //gain of the components recorded above
  };
  std::map<long long,SumCand> sum_cands;      //sums NOT on a real line -> their own peaks
  std::map<long long,double> fold_onto_line;  //sums that land on a real line -> make it taller

  //Only the strongest few gammas of a branch can make a visible triple, and the
  // triple search is over pairs x links, so cap how many members it considers.
  const size_t max_triple_members = 12;

  for( const ceelo::DecayCascade &dc : cascades )
  {
    const size_t nmem = dc.members.size();

    //A pair that sums into a peak is itself knocked out of that peak if any OTHER
    //  coincident photon of the same decay also deposits - the near-field term a
    //  bare product of full-energy efficiencies misses (at contact it removes tens
    //  of percent).  The branch-wide survival is computed once and the pair's own
    //  two factors divided back out, which keeps this O(1) per pair.
    double branch_survival = 1.0;
    std::vector<double> member_survival( nmem, 1.0 );
    for( size_t m = 0; m < nmem; ++m )
    {
      const double e = dc.members[m].energy_keV;
      if( (e < 5.0) || (dc.members[m].type == ceelo::CascadeParticleType::Annih511) )
        continue;
      const double dep = std::min( 1.0, dc.members[m].intensity ) * eps_tot_sh(e);
      if( dep <= 1.0E-6 )
        continue;   //cannot matter, and keeps the divide below well conditioned
      member_survival[m] = std::max( 1.0E-6, 1.0 - dep );
      branch_survival *= member_survival[m];
    }

    //Coincident partners of each member, kept only for the pairs strong enough to
    //  seed a triple (the full link set of a decay chain is far too dense to walk).
    std::map<uint16_t,std::set<uint16_t>> links;
    struct TripleSeed { uint16_t a = 0, b = 0; double pair_gain = 0.0, pair_g = 1.0; };
    std::vector<TripleSeed> triple_seeds;
    std::set<std::pair<uint16_t,uint16_t>> seen_pairs;

    //Record one candidate (pair or triple) at `esum`.
    auto add_cand = [&]( const double esum, const double gain, const double ea,
                         const double eb, const double ec ) {
      if( (gain <= 0.0) || IsNan(gain) || IsInf(gain) )
        return;
      const double rl = nearest_real( esum );
      if( !IsNan(rl) )
      {
        //Lands on a displayed line: it makes that line taller rather than
        //  appearing as a peak of its own.
        fold_onto_line[ energy_key(rl) ] += gain;
        return;
      }

      SumCand &cand = sum_cands[ energy_key(esum) ];
      cand.gain += gain;
      if( gain > cand.best )
      {
        cand.best = gain;
        cand.e_a = ea;
        cand.e_b = eb;
        cand.e_c = ec;
      }
    };//add_cand(...)

    for( size_t a = 0; a < nmem; ++a )
    {
      const double ea = dc.members[a].energy_keV;
      if( ea < 5.0 )
        continue;

      for( const ceelo::CoincidenceLink &lnk : dc.members[a].coincident )
      {
        if( lnk.partner >= nmem )
          continue;
        const uint16_t ai = static_cast<uint16_t>(a), bi = lnk.partner;
        const double eb = dc.members[bi].energy_keV;
        if( eb < 5.0 )
          continue;

        if( !seen_pairs.insert( std::make_pair( std::min(ai,bi), std::max(ai,bi) ) ).second )
          continue;

        // Weighted by the gamma-gamma angular correlation averaged over the detector's solid
        //  angle, 1 + a2 <P2> + a4 <P4> (ceelo::angular_correlation_factor, as the engine does);
        //  x-ray and uncorrelated links are isotropic.
        const double pair_g = pair_angular_g( lnk, ea, eb );
        double gain = dc.branch_weight * dc.members[a].intensity * lnk.prob
                      * eps_fep_sh(ea) * eps_fep_sh(eb) * pair_g;

        //Survival of the summed pair against every other coincident photon.
        gain *= branch_survival / (member_survival[a] * member_survival[bi]);

        if( gain <= min_cand_rate )
          continue;

        add_cand( ea + eb, gain, ea, eb, 0.0 );

        //No triple is seeded from two x-rays (which are then never both in one): two
        //  K x-rays need two K vacancies, and the flat x-ray model's x-ray-gamma links
        //  cannot condition a third photon on that - e.g., Pb-203's K-K pair needs its
        //  279 keV transition converted, so that gamma cannot be the third photon.
        const bool both_xray = (dc.members[ai].type == ceelo::CascadeParticleType::Xray)
                               && (dc.members[bi].type == ceelo::CascadeParticleType::Xray);
        if( (gain > min_triple_seed) && !both_xray )
        {
          links[ai].insert( bi );
          links[bi].insert( ai );
          TripleSeed seed;
          seed.a = ai;
          seed.b = bi;
          seed.pair_gain = gain;
          seed.pair_g = pair_g;
          triple_seeds.push_back( seed );
        }
      }//for( coincidence links )

      //Two photons of member a's own line - two K vacancies of one decay both filled
      //  by it (e.g., Pb-203 Tl Ka1 + Ka1 = 145.7 keV).  Both photons are member a,
      //  so only its own survival factor is divided out.
      const double self_pair = dc.members[a].self_pair_prob;
      if( self_pair > 0.0 )
      {
        const double gain = dc.branch_weight * self_pair * eps_fep_sh(ea) * eps_fep_sh(ea)
                            * branch_survival / member_survival[a];
        if( gain > min_cand_rate )
          add_cand( 2.0*ea, gain, ea, ea, 0.0 );
      }//if( member a can pair with itself )
    }//for( members a )

    //Triples: three mutually-coincident members.  Only the strongest members are
    //  considered (a triple is eps^3-small, so a weak third partner cannot show).
    if( links.size() > 1 )
    {
      std::vector<uint16_t> strong;
      strong.reserve( links.size() );
      for( const std::pair<const uint16_t,std::set<uint16_t>> &lp : links )
        strong.push_back( lp.first );
      std::sort( begin(strong), end(strong), [&dc]( uint16_t l, uint16_t r ){
        return dc.members[l].intensity > dc.members[r].intensity; } );
      if( strong.size() > max_triple_members )
        strong.resize( max_triple_members );
      const std::set<uint16_t> considered( begin(strong), end(strong) );

      //P(to emitted | from emitted).  Most coincidence links are stored in one
      //  direction only (K x-ray pairs are in both), so when the forward link is
      //  missing invert the reverse one: P(to|from) = P(from|to) * I_to / I_from.
      auto link_prob = [&dc]( const uint16_t from, const uint16_t to ) -> double {
        for( const ceelo::CoincidenceLink &lnk : dc.members[from].coincident )
        {
          if( lnk.partner == to )
            return lnk.prob;
        }
        return 0.0;
      };

      auto cond_prob = [&dc,&link_prob]( const uint16_t from, const uint16_t to ) -> double {
        const double fwd = link_prob( from, to );
        if( fwd > 0.0 )
          return fwd;

        const double rev = link_prob( to, from );
        const double i_from = dc.members[from].intensity;
        const double i_to = dc.members[to].intensity;
        if( (rev > 0.0) && (i_from > 0.0) )
          return std::min( 1.0, rev * i_to / i_from );
        return 0.0;
      };

      //A triple can be reached from any of its three pairs, but only the pairs
      //  bright enough to seed are available, so it must not be tied to one of
      //  them: dedupe on the member set instead of on index order.
      std::set<std::array<uint16_t,3>> seen_triples;

      for( const TripleSeed &pr : triple_seeds )
      {
        if( !considered.count(pr.a) || !considered.count(pr.b) )
          continue;
        const std::set<uint16_t> &la = links[pr.a];
        const std::set<uint16_t> &lb = links[pr.b];
        for( const uint16_t ci : la )
        {
          if( (ci == pr.a) || (ci == pr.b) || !considered.count(ci) || !lb.count(ci) )
            continue;

          std::array<uint16_t,3> tri = { pr.a, pr.b, ci };
          std::sort( begin(tri), end(tri) );
          if( !seen_triples.insert( tri ).second )
            continue;

          const double e0 = dc.members[pr.a].energy_keV;
          const double e1 = dc.members[pr.b].energy_keV;
          const double e2 = dc.members[ci].energy_keV;
          if( (e0 < 5.0) || (e1 < 5.0) || (e2 < 5.0) )
            continue;

          //Extend the pair's joint rate by the third photon, conditioned on the
          //  pair rather than assumed independent of it: multiply by P(c|b), its
          //  full-energy efficiency, and its share of the coincident survival
          //  (which the pair's gain already divided out for its own two members).
          const double p_c = std::max( cond_prob(pr.b, ci), cond_prob(pr.a, ci) );
          if( p_c <= 0.0 )
            continue;

          //The angular correlation to first order in a2/a4, as the engine's triples: the three
          //  pair terms add, replacing the seed pair's own factor.
          double g3 = 1.0 + (pr.pair_g - 1.0);
          for( const uint16_t other : { pr.a, pr.b } )
          {
            for( const std::pair<uint16_t,uint16_t> &ends : { std::make_pair(other, ci), std::make_pair(ci, other) } )
            {
              const auto &links_from = dc.members[ends.first].coincident;
              const auto lpos = std::find_if( begin(links_from), end(links_from),
                  [&ends]( const ceelo::CoincidenceLink &l ){ return (l.partner == ends.second) && l.has_correlation; } );
              if( lpos != end(links_from) )
              {
                g3 += pair_angular_g( *lpos, dc.members[other].energy_keV, e2 ) - 1.0;
                break;
              }
            }
          }//for( the third photon's two pairs )
          g3 = std::max( 0.0, g3 );
          if( pr.pair_g <= 0.0 )
            continue;

          const double gain = (pr.pair_gain / pr.pair_g) * g3 * p_c * eps_fep_sh(e2) / member_survival[ci];
          add_cand( e0 + e1 + e2, gain, e0, e1, e2 );
        }//for( third member )
      }//for( pairs )
    }//if( links.size() > 1 )
  }//for( cascades )


  // --- Windows: the real lines worth correcting, plus the candidate sum peaks ---
  //  Feeding every emitted line to the engine is the dominant cost for a decay
  //  chain (U-238 has ~1000 displayed lines, nearly all of them invisibly weak), so
  //  only lines that could actually be seen get a window; the rest keep c_out = 1,
  //  which can misdraw them by at most their own (invisible) height.  A line that
  //  RECEIVES a coincidence sum always gets a window, however weak, since that is
  //  where summing can make a faint line grow.
  //A line fainter than this is not worth a summing-OUT correction: the correction
  //  can only shrink it, and it is already far below anything visible.
  const double min_line_rate = 1.0E-6 * max_line_rate;

  //But a faint line DOES earn a window when a coincidence sum lands on it, which is
  //  how a faint line gets lifted into view (Ra-226's 1729.6 keV nearly doubles).
  //  Same floor as a free-standing sum peak, so the two stay consistent.
  const double min_fold_rate = min_cand_rate;

  //Lines to give a window to, sorted by energy.
  std::vector<std::pair<double,double>> kept;   //(energy, rate)
  kept.reserve( real_lines.size() );
  for( const std::pair<double,double> &rl : real_lines )
  {
    const double rate = (rl.second/weight) * eps_fep_sh(rl.first);
    bool keep = (rate > min_line_rate);
    if( !keep )
    {
      const std::map<long long,double>::const_iterator pos
            = fold_onto_line.find( energy_key(rl.first) );
      keep = (pos != end(fold_onto_line)) && (pos->second > min_fold_rate);
    }
    if( keep )
      kept.emplace_back( rl.first, rate );
  }
  std::sort( begin(kept), end(kept) );

  //Cluster lines within match_tol; the window sits on the strongest of a cluster,
  //  and every line of the cluster shares its summing-OUT factor.
  struct RealWindow { double energy = 0.0; std::vector<double> members; };
  std::vector<RealWindow> real_windows;
  for( const std::pair<double,double> &kl : kept )
  {
    if( !real_windows.empty()
       && (std::fabs(kl.first - real_windows.back().members.front()) <= match_tol) )
    {
      RealWindow &w = real_windows.back();
      w.members.push_back( kl.first );
      continue;
    }
    RealWindow w;
    w.energy = kl.first;
    w.members.push_back( kl.first );
    real_windows.push_back( w );
  }
  //Put each window on its strongest member (so a fold lands on the visible line).
  {
    std::map<long long,double> rate_of;
    for( const std::pair<double,double> &kl : kept )
      rate_of[ energy_key(kl.first) ] = kl.second;
    for( RealWindow &w : real_windows )
    {
      double best_rate = -1.0;
      for( const double e : w.members )
      {
        const double r = rate_of[ energy_key(e) ];
        if( r > best_rate ){ best_rate = r; w.energy = e; }
      }
    }
  }

  //Rank the sums and cap how many are drawn.  A little headroom is kept while
  //  accepting, so that near-duplicates merging into an accepted peak (below) do
  //  not cost a slot that a distinct, weaker sum could have used.
  const size_t max_sum_peaks = 300;
  const size_t max_candidates = 2*max_sum_peaks;
  std::vector<std::pair<long long,SumCand>> ranked( begin(sum_cands), end(sum_cands) );
  std::sort( begin(ranked), end(ranked),
      []( const std::pair<long long,SumCand> &l, const std::pair<long long,SumCand> &r ){
        return l.second.gain > r.second.gain; } );

  std::vector<SumCand> accepted;
  std::vector<double> accepted_energies;
  for( const std::pair<long long,SumCand> &rc : ranked )
  {
    if( rc.second.gain <= min_cand_rate )
      break;  //ranked descending: everything after this is fainter still

    //Sums from neighbouring energy buckets are one peak on screen, so fold a close
    //  candidate into the one already accepted rather than dropping its rate.
    //  Checked before the cap, so a merge never costs a slot.
    const double esum = rc.second.e_a + rc.second.e_b + rc.second.e_c;
    size_t existing = accepted.size();
    for( size_t i = 0; i < accepted_energies.size(); ++i )
    {
      if( std::fabs(accepted_energies[i] - esum) <= match_tol )
      {
        existing = i;
        break;
      }
    }

    if( existing < accepted.size() )
    {
      accepted[existing].gain += rc.second.gain;   //ranked descending, so the
      continue;                                    // components already recorded are the stronger
    }

    if( accepted.size() >= max_candidates )
      continue;   //no room for a new peak, but a later candidate may still merge

    accepted.push_back( rc.second );
    accepted_energies.push_back( esum );
  }//for( ranked candidates )


  // --- Ask the engine for the summing-OUT survival of each displayed line ---
  std::vector<ceelo::PeakWindow> windows;
  windows.reserve( real_windows.size() );
  for( const RealWindow &w : real_windows )
  {
    ceelo::PeakWindow pw;
    pw.energy_keV = w.energy;
    pw.tolerance_keV = match_tol;
    windows.push_back( pw );
  }

  std::vector<ceelo::AnalyticPeakResult> results;
  if( !windows.empty() )
  {
    struct Provider : public ceelo::EfficiencyProvider
    {
      std::function<double(double)> fep_fn, tot_fn;
      std::function<bool(double,bool,ceelo::DirectionMoments &)> moments_fn;
      double fep( double e ) const override { return fep_fn ? std::max(0.0, fep_fn(e)) : 0.0; }
      double total( double e ) const override { return tot_fn ? std::max(0.0, tot_fn(e)) : 0.0; }
      bool has( double ) const override { return true; }
      bool direction_moments( double e, bool fep, ceelo::DirectionMoments &out ) const override
      {
        return moments_fn && moments_fn( e, fep, out );
      }
    } provider;
    provider.fep_fn = [&eps_fep_sh]( double e ){ return eps_fep_sh(e); };
    provider.tot_fn = [&eps_tot_sh]( double e ){ return eps_tot_sh(e); };
    provider.moments_fn = cached_moments;

    try
    {
      const ceelo::AnalyticCascadeOptions opts;  //defaults: triples + finite-solid-angle angular correlation on
      results = ceelo::compute_cascade_analytic( cascades, windows, provider, opts );
    }catch( std::exception & )
    {
      results.clear();
    }
  }//if( !windows.empty() )

  //A window the engine could not answer for just keeps c_out = 1; the coincidence
  //  sums are ours and are applied either way.
  const bool have_results = (results.size() == windows.size());

  for( size_t i = 0; i < real_windows.size(); ++i )
  {
    const RealWindow &w = real_windows[i];

    if( have_results )
    {
      const ceelo::AnalyticPeakResult &res = results[i];
      if( res.found && !IsNan(res.c_out) && !IsInf(res.c_out) )
      {
        //Summing-OUT survival, shared by every line of the cluster.
        const double c_out = std::max( 0.0, res.c_out );
        for( const double e : w.members )
          cnet_map[ std::make_pair(nuc, energy_key(e)) ] = c_out;
      }
    }//if( have_results )

    //Rate of the coincidence sums that land on this line.  A window can cover
    //  more than one displayed line and a sum may have landed on any of them, so
    //  collect the fold from every member.
    double gain = 0.0;
    std::set<long long> counted;
    for( const double e : w.members )
    {
      //Two transitions can emit the same energy, so the same map entry can be
      //  reached twice through one cluster - take it once.
      if( !counted.insert( energy_key(e) ).second )
        continue;
      const std::map<long long,double>::const_iterator fpos
            = fold_onto_line.find( energy_key(e) );
      if( fpos != end(fold_onto_line) )
        gain += fpos->second;
    }

    if( gain > 0.0 )
      sum_in_map[ std::make_pair(nuc, energy_key(w.energy)) ] += gain * weight;
  }//for( real-line windows )

  //Draw the strongest sums as their own peaks.
  std::vector<std::pair<double,size_t>> by_rate;   //(rate, index into accepted)
  by_rate.reserve( accepted.size() );
  for( size_t i = 0; i < accepted.size(); ++i )
  {
    const double gain = accepted[i].gain;
    if( (gain > min_cand_rate) && !IsNan(gain) && !IsInf(gain) )
      by_rate.emplace_back( gain, i );
  }

  if( by_rate.size() > max_sum_peaks )
  {
    std::partial_sort( begin(by_rate), begin(by_rate) + max_sum_peaks, end(by_rate),
                       std::greater<std::pair<double,size_t>>() );
    by_rate.resize( max_sum_peaks );
  }

  for( const std::pair<double,size_t> &br : by_rate )
  {
    const SumCand &sc = accepted[br.second];
    sum_peaks.push_back( make_sum_ref_line( nuc, sc.e_a, sc.e_b, sc.e_c, br.first*weight ) );
  }//for( kept sum peaks )
}//compute_cascade_summing_for_nuclide(...)


/** Appends the random (pile-up) sums of `nuc`'s strongest displayed photon lines that its decays
 never emit together, so only pile-up can make them: no decay cascade has that pair, and no
 cascade pair of the strongest lines sums to the same energy.  E.g., Eu-152's 121.8 + 344.3 keV
 (one line from its EC branch, one from its beta- branch), or Cs-137's 661.7 + 661.7 keV.

 A pair's pile-up rate is proportional to the product of the two lines' detected rates (twice that
 for two different lines), so the already-normalized line amplitudes give the sums' relative sizes.
 Their size relative to the real lines depends on the resolving time and count rate, which are not
 known here, so the largest sum is drawn at a fixed fraction of the tallest line.

 `extra_eff`, if set, multiplies each line's amplitude: an efficiency for lines that carry none.
 */
void add_random_sum_lines( const SandiaDecay::Nuclide * const nuc, const double age,
                           std::vector<ReferenceLineInfo::RefLine> &lines,
                           const std::function<double(double)> &extra_eff )
{
  using RefLine = ReferenceLineInfo::RefLine;

  const size_t max_constituents = 16;       //strongest lines that pair up
  const size_t max_sums = 30;               //sums drawn at most
  const double min_rel_size = 0.01;         //of the largest sum
  const double drawn_height = 0.1;          //of the tallest line, for the largest sum
  const double energy_tol = 0.5;            //keV, matching lines to cascade members
  // How far (keV) a random sum must be from a cascade sum to count as pile-up only, or from a real
  //  line to not be noted as on it: about an HPGe FWHM, so the peaks could be told apart.
  const auto clearance = []( const double energy ) -> double { return std::max( 1.5, 0.0015*energy ); };
  const double merge_tol = 0.3;             //keV; sums closer than this are drawn as one

  if( !nuc )
    return;

  // The strongest photon lines; the same energy from several transitions counts once
  struct Constituent { double energy, amplitude, intensity; };  //intensity: photons per decay
  vector<Constituent> constituents;
  for( const RefLine &line : lines )
  {
    if( ((line.m_particle_type != RefLine::Particle::Gamma) && (line.m_particle_type != RefLine::Particle::Xray))
       || ((line.m_source_type != RefLine::RefGammaType::Normal)
           && (line.m_source_type != RefLine::RefGammaType::Annihilation))
       || !(line.m_normalized_intensity > 0.0) )
      continue;

    const double amp = line.m_normalized_intensity * (extra_eff ? std::max( 0.0, extra_eff( line.m_energy ) ) : 1.0);
    if( !(amp > 0.0) )
      continue;

    bool merged = false;
    for( Constituent &c : constituents )
    {
      if( fabs( c.energy - line.m_energy ) < 0.1 )
      {
        c.amplitude += amp;
        c.intensity += std::max( 0.0, line.m_decay_intensity );
        merged = true;
        break;
      }
    }
    if( !merged )
      constituents.push_back( { line.m_energy, amp, std::max( 0.0, line.m_decay_intensity ) } );
  }//for( const RefLine &line : lines )

  if( constituents.empty() )
    return;

  std::sort( begin(constituents), end(constituents),
             []( const Constituent &a, const Constituent &b ){ return a.amplitude > b.amplitude; } );
  if( constituents.size() > max_constituents )
    constituents.resize( max_constituents );

  SumPeakUtils::NuclideCascades cascades;
  try
  {
    cascades = SumPeakUtils::nuclide_cascades( nuc, age / PhysicalUnits::second );
  }catch( std::exception & )
  {
  }

  // A pair emitted together with a probability per decay under this fraction of the product of the
  //  two lines' intensities is counted as random: at any count rate where pile-up matters (resolving
  //  time times activity of 0.01 or more), its pile-up sum is the larger.  (E.g., Am-241's 59.5 keV
  //  with itself, which a rare 98.97 keV + L x-ray cascade would otherwise rule out.)
  const double negligible_cascade_frac = 0.01;

  struct RandomSum { double energy, size, e_a, e_b, i_a, i_b; };
  vector<RandomSum> sums;
  vector<pair<double,double>> cascade_sums;  //{energy, probability per decay}
  for( size_t i = 0; i < constituents.size(); ++i )
  {
    for( size_t j = i; j < constituents.size(); ++j )
    {
      const Constituent &a = constituents[i], &b = constituents[j];
      const double prob = SumPeakUtils::cascade_pair_probability( cascades, a.energy, energy_tol, b.energy, energy_tol );
      if( prob > 0.0 )
        cascade_sums.emplace_back( a.energy + b.energy, prob );
      if( prob > negligible_cascade_frac * a.intensity * b.intensity )
        continue;

      const double size = ((i == j) ? 1.0 : 2.0) * a.amplitude * b.amplitude;
      sums.push_back( { a.energy + b.energy, size, std::min(a.energy, b.energy), std::max(a.energy, b.energy),
                        a.intensity, b.intensity } );
    }//for( size_t j = i; j < constituents.size(); ++j )
  }//for( size_t i = 0; i < constituents.size(); ++i )

  // Drop sums a (non-negligible) cascade pair also lands on: those peaks are not pile-up only
  sums.erase( std::remove_if( begin(sums), end(sums), [&]( const RandomSum &rs ){
    for( const pair<double,double> &cs : cascade_sums )
    {
      if( (fabs( cs.first - rs.energy ) < clearance( rs.energy ))
          && (cs.second > negligible_cascade_frac * rs.i_a * rs.i_b) )
        return true;
    }
    return false;
  } ), end(sums) );

  // Largest first, merging sums too close to tell apart into the larger one
  std::sort( begin(sums), end(sums), []( const RandomSum &a, const RandomSum &b ){ return a.size > b.size; } );
  vector<RandomSum> kept;
  for( const RandomSum &rs : sums )
  {
    bool merged = false;
    for( RandomSum &k : kept )
    {
      if( fabs( k.energy - rs.energy ) < merge_tol )
      {
        k.size += rs.size;
        merged = true;
        break;
      }
    }
    if( !merged )
      kept.push_back( rs );
  }//for( const RandomSum &rs : sums )

  // A sum on one of the nuclide's real lines is left out: that peak is mostly the line (at
  //  ordinary count rates), so it can not tell the resolving time, and drawing it would invite
  //  labelling the line's peak a sum peak.
  kept.erase( std::remove_if( begin(kept), end(kept), [&]( const RandomSum &rs ){
    for( const RefLine &line : lines )
    {
      if( ((line.m_particle_type == RefLine::Particle::Gamma) || (line.m_particle_type == RefLine::Particle::Xray))
         && (line.m_source_type == RefLine::RefGammaType::Normal)
         && (line.m_normalized_intensity > 1.0E-4)
         && (fabs( line.m_energy - rs.energy ) < clearance( rs.energy )) )
        return true;
    }
    return false;
  } ), end(kept) );

  if( kept.empty() || !(kept.front().size > 0.0) )
    return;

  const double max_size = kept.front().size;
  for( size_t i = 0; (i < kept.size()) && (i < max_sums); ++i )
  {
    const RandomSum &rs = kept[i];
    const double rel_size = rs.size / max_size;
    if( rel_size < min_rel_size )
      break;

    char buffer[160];
    snprintf( buffer, sizeof(buffer), "Random sum %s (%.1f + %.1f keV)", nuc->symbol.c_str(), rs.e_a, rs.e_b );
    const string desc = buffer;

    RefLine line;
    line.m_energy = rs.energy;
    line.m_normalized_intensity = drawn_height * rel_size;
    line.m_uncorrected_intensity = line.m_normalized_intensity;
    line.m_decay_intensity = 0.0;  //not a per-decay quantity (the table would show it as a B.R.)
    line.m_particle_sf_applied = 1.0;
    line.m_parent_nuclide = nuc;
    line.m_particle_type = RefLine::Particle::Gamma;
    line.m_source_type = RefLine::RefGammaType::SumGammaPeak;
    //m_attenuation_applies keeps its default, like the cascade sums: the constituents' amplitudes
    //  already hold the efficiency, and `false` would mark every random sum a major line
    line.m_sum_energies[0] = static_cast<float>( rs.e_a );
    line.m_sum_energies[1] = static_cast<float>( rs.e_b );
    line.m_decaystr = desc;
    lines.push_back( std::move(line) );
  }//for( loop over kept sums )
}//add_random_sum_lines(...)


/** The description shown for a reaction's reference line: what the reaction is on, then anything
 notable about its yield (not known, calculated, estimated), if it is Doppler broadened, delayed, or
 an x-ray, and then the remark from the data file.  Ex. "Neutron inelastic scatter on Fe57.
 Calculated yield. From the ENSDF level scheme".
 */
std::string reaction_line_description( const ReactionGamma::ReactionPhotopeak &line )
{
  string answer;
  const ReactionGamma::Reaction * const rctn = line.reaction;
  if( !rctn )
    return line.remark;
  
  // The isotope the line is from: the lines own attribution, else the reactions target nuclide
  const SandiaDecay::Nuclide * const target = (line.line && line.line->isotope) ? line.line->isotope
                                                                                 : rctn->targetNuclide;
  if( target )
  {
    switch( rctn->type )
    {
      case AlphaNeutron:            answer = "Alphas on ";                    break;
      case NeutronAlpha:            answer = "Neutrons on ";                  break;
      case AlphaProton:             answer = "Alphas on ";                    break;
      case NeutronCapture:          answer = "Neutron capture by ";           break;
      case NeutronInelasticScatter: answer = "Neutron inelastic scatter on "; break;
      case AlphaInelasticScatter:   answer = "Alpha inelastic scatter on ";   break;
      case AnnihilationReaction:    break;
      case NeutronProton:           answer = "Neutrons on ";                  break;
      case NumReactionType:         break;
    }//switch( rctn->type )
    
    if( !answer.empty() )
      answer += target->symbol;
  }//if( target )
  
  const auto append = [&answer]( string txt ){
    SpecUtils::trim( txt );
    if( txt.empty() )
      return;
    if( !answer.empty() )
      answer += ". ";
    answer += txt;
  };//append lambda
  
  if( line.line )
  {
    ReactionGamma::Reaction::EnergyYield for_note = *line.line;
    
    // Remarks from the data often already say the line is Doppler broadened ("DB" as a word, or
    //  spelled out)
    bool remark_says_db = SpecUtils::icontains( line.remark, "Doppler" );
    for( size_t pos = line.remark.find( "DB" ); !remark_says_db && (pos != string::npos);
         pos = line.remark.find( "DB", pos + 1 ) )
    {
      const bool starts = ((pos == 0) || !std::isalnum( static_cast<unsigned char>(line.remark[pos-1]) ));
      const bool ends = (((pos + 2) >= line.remark.size())
                         || !std::isalnum( static_cast<unsigned char>(line.remark[pos+2]) ));
      remark_says_db = (starts && ends);
    }
    if( remark_says_db )
      for_note.doppler_broadened = false;
    
    string note = ReactionGamma::line_note( for_note );
    if( !note.empty() )
      note[0] = static_cast<char>( std::toupper( static_cast<unsigned char>(note[0]) ) );
    append( note );
  }//if( line.line )
  
  append( line.remark );
  
  return answer;
}//reaction_line_description(...)

}//namespace


/** Computes background lines by aging K40, Th232, U235, U238, and Ra226, and then transporting,
 as a trace source, through a 1m radius soil sphere.
 
 Since this computation takes ~0.15 seconds, the results are cached and returned on subsequent calls.
 
 
 TODO: Return #ReferenceLineInfo::RefLine instead, and completely get rid of #OtherRefLine, since it is no longer needed.
 */
const vector<OtherRefLine> &getBackgroundRefLines()
{
  using namespace GammaInteractionCalc;
  
  const float lower_photon_energy = 10.0f;
  
  static std::mutex answer_mutex;
  static bool have_computed = false;
  static vector<OtherRefLine> answer;
  
  std::lock_guard<std::mutex> lock( answer_mutex );
  if( have_computed )
    return answer;
  
  have_computed = true;
  
  try
  {
    const SandiaDecay::SandiaDecayDataBase *db = DecayDataBaseServer::database();
    assert( db );
    if( !db )
      return answer;
    
    // The threshold, relative to most intense line, to not include intensities below.
    //  1.0E-17 gives 2064 lines
    //  1.0E-16 gives 1927 lines
    //  1.0E-15 gives 1851 lines
    const double rel_threshold = 1.0E-17;
    
    const char *soil_chem_formula = "H0.022019C0.009009O0.593577Al0.066067Si0.272289K0.01001Fe0.027029 d=1.6";
    
    const std::shared_ptr<const Material> soilptr = MaterialDB::materialFromChemicalFormula( soil_chem_formula, db );
    const Material * const soil = soilptr.get();
    
    assert( soil->elements.size() == 7 );
    assert( fabs(soil->density - 1.6*PhysicalUnits::g/PhysicalUnits::cm3) < 0.001*soil->density );
    
    vector<OtherRefLine> prelim_answer;
    prelim_answer.resize( 3000 ); //About what we need; we'll make it larger below, if the decay data has more photons
    answer.reserve( 2100 ); //we actaully need 2062, when rel_threshold==1.0E-17;
    
    
    //const double start_wall = SpecUtils::get_wall_time();
    //const double start_cpu = SpecUtils::get_cpu_time();
    
#if( PRE_COMPUTE_BACKGROUND_TRANSPORT || !USE_PRE_COMPUTED_BACKGROUND_LINE_TRANSPORT )
    // Computation timings on M1 macbook, for integrating each background line:
    // - Single threaded, epsrel = 1e-5: wall=0.789006, cpu=0.787189
    // - Single threaded, epsrel = 1e-4: wall=0.593146, cpu=0.59266
    // - Single threaded, epsrel = 1e-3: wall=0.465307, cpu=0.464454
    // - Multithreaded (nthreads=10, batching in groups of 10), epsrel = 1e-4: wall=0.131257, cpu=0.669642
    // - Multithreaded (nthreads=10, batching in groups of 100), epsrel = 1e-4: wall=0.087524, cpu=0.72624
    // - Multithreaded (nthreads=10, no batching), epsrel = 1e-4: wall=0.09096, cpu=0.710744
    //
    // - Using precomputed transport, and single thread: wall=0.010582, cpu=0.009713
    
    // Uses the same templated volumetric calculator the Act/Shield fit does; there is no longer a
    //  separate double-only one to reach for.
    GammaInteractionCalc::DistributedSrcCalcT<double> soil_sphere;
    soil_sphere.m_geometry = GeometryType::Spherical;
    soil_sphere.m_materialIndex = 0;
    soil_sphere.m_attenuateForAir = false;
    soil_sphere.m_airTransLenCoef = 0.0;
    soil_sphere.m_isInSituExponential = false;
    soil_sphere.m_inSituRelaxationLength = 0.0;
    soil_sphere.m_detector = GammaInteractionCalc::detector_geom_from_config<double>( GeometryType::Spherical,
                                                                200.0 * PhysicalUnits::cm,
                                                                5.0 * PhysicalUnits::cm, 0.0 );

    const double sphereRad = 100.0 * PhysicalUnits::cm;
    GammaInteractionCalc::DistributedSrcCalcT<double>::ShellInfo soil_shell;
    soil_shell.dims = { sphereRad, 0.0, 0.0 };
    soil_shell.trans_len_coef = 0.0;   //set per-energy below
    soil_shell.type = GammaInteractionCalc::ShellType::Material;
    soil_sphere.m_shells.push_back( soil_shell );
#endif // !USE_PRE_COMPUTED_BACKGROUND_LINE_TRANSPORT
  
#if( USE_PRE_COMPUTED_BACKGROUND_LINE_TRANSPORT )
    const array<double, 220> integral_energies{
           0,        5,        6,        7,        8,        9,       10,       11,       12,       13,       14,       15,       16,       17,
          18,       19,       20,       21,       22,       23,       24,       25,       26,       27,       28,       29,       30,       31,       32,
          33,       34,       35,       36,       37,       38,       39,       40,       41,       42,       43,       44,       45,       46,       47,
          48,       49,       50,       51,       52,       53,       54,       55,       56,       57,       58,       59,       60,       61,       62,
          63,       64,       65,       66,       67,       68,       69,       70,       71,       72,       73,       74,       75,       77,       79,
          81,       83,       85,       87,       89,       91,       93,       95,       97,       99,      102,      105,      108,      111,      114,
         117,      120,      124,      128,      132,      136,      140,      144,      149,      154,      159,      164,      169,      174,      180,
         186,      192,      198,      205,      215,      225,      235,      245,      255,      265,      275,      285,      295,      305,      315,
         325,      335,      345,      355,      365,      375,      385,      400,      410,      425,      440,      455,      470,      485,      500,
         515,      530,      545,      560,      575,      590,      605,      620,      635,      650,      665,      680,      700,      720,      740,
         760,      780,      800,      820,      840,      860,      880,      900,      920,      940,      965,      990,     1015,     1040,     1065,
        1090,     1115,     1140,     1165,     1190,     1215,     1240,     1270,     1295,     1325,     1355,     1385,     1415,     1445,     1475,
        1505,     1540,     1575,     1610,     1645,     1680,     1715,     1750,     1785,     1825,     1865,     1905,     1945,     1985,     2025,
        2065,     2110,     2155,     2200,     2245,     2290,     2340,     2390,     2440,     2490,     2540,     2595,     2650,     2705,     2760,
        2820,     2880,     2940,     3005,     3070,     3135,     3200,     3270,     3340,     3415,     3490};
    
    const array<double, 220> integral_values{
            0, 14.134587, 37.955691, 61.053456, 81.553097, 106.44044, 146.33149, 195.13829, 253.84184, 323.29028, 404.16482, 497.45935, 603.72919, 723.53085,
    857.62272, 1006.3214, 1169.7335, 1348.316, 1542.3132, 1751.454, 1975.4162, 2213.6208, 2466.3235, 2733.6567, 3014.2296, 3306.6471, 3610.0513, 3923.602, 4246.7122,
    4579.8723, 4921.6507, 5269.3928, 5621.8764, 5977.892, 6336.2679, 6696.0448, 7057.1923, 7420.2084, 7783.9253, 8146.2877, 8505.9111, 8861.7795, 9213.1772, 9559.4574,
    9900.0845, 10234.865, 10563.582, 10888.434, 11209.571, 11524.162, 11831.569, 12131.616, 12424.397, 12710.119, 12988.515, 13259.309, 13522.553, 13778.266, 14026.609,
    14267.881, 14505.645, 14740.374, 14968.793, 15190.695, 15406.222, 15615.472, 15818.601, 16015.768, 16207.127, 16392.842, 16573.098, 16748.05, 16999.027, 17319.145,
    17627.432, 17927.34, 18213.695,  18485.5, 18743.677, 18989.13, 19222.717, 19445.229, 19657.408, 19859.946, 20106.772, 20397.573, 20675.541, 20938.468, 21187.707,
    21424.455, 21649.762, 21898.576, 22175.379, 22450.301, 22717.998, 22973.563, 23218.067, 23480.578, 23759.766, 24027.788, 24297.555, 24568.681, 24830.316, 25107.653,
    25399.905,    25682, 25954.813, 26251.616, 26642.112, 27088.381, 27516.833, 27929.463, 28333.777, 28740.83, 29145.616, 29539.17, 29922.264, 30295.645, 30660.013,
    31027.158, 31399.069, 31764.893, 32123.481, 32475.234,  32820.5, 33159.572, 33576.174, 33995.696,  34418.2, 34915.801, 35402.684, 35879.466, 36346.686, 36804.84,
    37266.512, 37733.084, 38192.789, 38644.971, 39089.931, 39527.976, 39959.416, 40384.528, 40806.642, 41234.388, 41664.859, 42089.819, 42578.421, 43128.911, 43670.708,
    44204.202, 44729.725, 45251.585, 45780.138, 46311.632, 46836.248, 47354.257, 47865.884, 48371.341, 48870.845, 49425.509, 50034.01, 50643.808, 51261.626, 51877.974,
    52486.515, 53087.301, 53680.377, 54265.847, 54843.807, 55414.404, 55977.748, 56595.304, 57219.765, 57846.156, 58520.698, 59185.681, 59841.292, 60487.865, 61125.588,
    61754.475, 62425.916, 63138.406, 63852.858, 64575.719, 65293.349, 65999.372, 66695.524, 67382.016, 68106.916, 68868.824, 69617.361, 70354.821, 71080.753, 71808.509,
    72545.04, 73321.576, 74129.992, 74926.528, 75712.654, 76485.167, 77284.546, 78111.513, 78928.337, 79733.538, 80534.094, 81378.643, 82254.629, 83120.668, 83977.388,
    84854.37, 85750.145, 86625.844, 87517.263, 88433.815, 89339.424, 90237.042, 91169.853, 92123.699, 93086.383, 94066.595
    };

    /* const array<double, 220> integral_differences{
           0,        1,  0.40664,   0.3602,  0.15993,  0.28653,  0.26234,  0.24083,  0.22383,  0.20768,    0.194,  0.18226,  0.17085,  0.16116,
     0.15228,   0.1439,  0.13607,  0.12929,   0.1227,   0.1165,   0.1106,  0.10494,  0.10024, 0.095584, 0.090808, 0.086263, 0.082007, 0.077984, 0.074327,
    0.071275, 0.067737, 0.064361, 0.061138, 0.058065, 0.055137, 0.052396, 0.050014, 0.047884, 0.045622, 0.043391, 0.041213, 0.039143, 0.037176, 0.035306,
    0.033537, 0.031909, 0.030351, 0.029333, 0.027983, 0.026632, 0.025348, 0.024132, 0.023011,  0.02196, 0.020919, 0.019937, 0.019006,  0.01812, 0.017297,
     0.01653, 0.016255, 0.015599, 0.014926, 0.014294, 0.013689, 0.013115, 0.012571, 0.012054, 0.011563, 0.011098, 0.010657, 0.010237, 0.019204, 0.017776,
    0.017207, 0.016259, 0.015194, 0.014221, 0.013333, 0.012524, 0.011784, 0.011106, 0.010485, 0.0099147, 0.014602, 0.013916, 0.012979, 0.012141, 0.011391,
    0.010714, 0.010103, 0.012605, 0.012361, 0.012132, 0.011439, 0.010813, 0.010251, 0.012097, 0.011408, 0.010904, 0.011299, 0.010775, 0.010301, 0.011782,
    0.011233, 0.010738, 0.010287, 0.012313, 0.016961, 0.015995, 0.015152, 0.014401,  0.01414, 0.014186, 0.013595, 0.013054, 0.012555, 0.012097, 0.011673,
    0.011991,   0.0117, 0.011335, 0.010993, 0.010672, 0.010369, 0.010083, 0.014698, 0.010006, 0.014512, 0.013995, 0.013514, 0.013066, 0.012646, 0.012253,
    0.012522,  0.01221, 0.011865, 0.011539, 0.011229, 0.010936, 0.010659, 0.010396, 0.010293, 0.010453, 0.010212, 0.0099823, 0.012949, 0.012581, 0.012234,
    0.011906, 0.011594, 0.011472, 0.011618, 0.011336, 0.011067, 0.010812, 0.010567, 0.010333,  0.01011, 0.012321, 0.012004, 0.012077, 0.012028, 0.011736,
    0.011454, 0.011181, 0.010917, 0.010662, 0.010416, 0.010179, 0.0099493, 0.011863, 0.0099733, 0.011674, 0.011381, 0.011092, 0.010821, 0.010558, 0.010309,
     0.01006, 0.011444, 0.011127,  0.01125, 0.011138, 0.010845, 0.010551, 0.010325, 0.010052, 0.011228,   0.0109, 0.010606, 0.010359, 0.010068, 0.010201,
    0.010105, 0.011071, 0.010741, 0.010522, 0.010246, 0.009956, 0.010727, 0.010449,  0.01025, 0.0099488, 0.0099325, 0.010819, 0.010482, 0.010356, 0.010049,
    0.010619, 0.010276, 0.0099437, 0.010425, 0.010304, 0.009971, 0.0099239, 0.010536, 0.010174, 0.010508, 0.010334
    };
    */
#endif

    
#if( PRE_COMPUTE_BACKGROUND_TRANSPORT )
#warning "You probably dont mean to have PRE_COMPUTE_BACKGROUND_TRANSPORT enabled"
    
    // Pre-compute the transport through soil sphere, defining energy bounds so that the
    //  difference between lower and upper energy bounds, is 1% (arbitrarily chosen);
    //  For energies, below about 75 keV our error is larger due to stepping size
    const double allowed_error_fraction = 0.01;
    double prev_integral = 0.0, prev_energy = 0.0;
    vector<double> energies(1,0.0), integrals(1,0.0), errors(1,0.0);
    for( double energy = 5; energy < 3500; energy += (energy < 200 ? 1 : 5) )
    {
      GammaInteractionCalc::DistributedSrcCalcT<double> sphere = soil_sphere;
      sphere.m_shells[0].trans_len_coef
                    = GammaInteractionCalc::transmition_length_coefficient( soil, energy );

      GammaInteractionCalc::self_shielding_integration_imp<double>( sphere, 1.0E-8, 5000000 );
      const double integral = sphere.integral;
      
      if( fabs(integral - prev_integral) > allowed_error_fraction*prev_integral )
      {
        energies.push_back( energy );
        integrals.push_back( 0.5*(prev_integral + integral) );
        errors.push_back( fabs(integral - prev_integral)/integral );
        //cout << interval_num << ": energy=" << energy << "] keV" << ", diff="
        //     << (100*fabs(integral - prev_integral)/integral) << endl;
        prev_energy = energy;
        prev_integral = integral;
      }//if( integral at `energy` is more than `allowed_error_fraction` different from previous )
    }//for( loop over energies )
    
    cout << "const std::array<double, " << energies.size() << "> integral_energies{\n";
    for( size_t i = 0; i < energies.size(); ++i )
      cout << (i ? ", " : " ") << ((((i+1) % 15) == 0) ? "\n" : "")
           << std::setw(8) << std::setprecision(6) << energies[i];
    cout << "};" << endl;
    
    cout << "const std::array<double, " << energies.size() << "> integral_values{\n";
    for( size_t i = 0; i < integrals.size(); ++i )
      cout << (i ? ", " : " ") << ((((i+1) % 15) == 0) ? "\n" : "")
           << std::setw(8) << std::setprecision(8) << integrals[i];
    cout << "\n};\n" << endl;
    
    cout << "/* const std::array<double, " << energies.size() << "> integral_differences{\n";
    for( size_t i = 0; i < errors.size(); ++i )
      cout << (i ? ", " : " ") << ((((i+1) % 15) == 0) ? "\n" : "")
           << std::setw(8) << std::setprecision(5) << errors[i];
    cout << "\n};\n*/" << endl;
#endif //PRE_COMPUTE_BACKGROUND_TRANSPORT
    
    
    // The rel-activities below were just adjusted to match a representative background
    //  and are otherwise arbitrary.
    const SandiaDecay::Nuclide * const u238 = db->nuclide( "U238" );
    const SandiaDecay::Nuclide * const ra226 = db->nuclide( "Ra226" );
    const SandiaDecay::Nuclide * const u235 = db->nuclide( "U235" );
    const SandiaDecay::Nuclide * const th232 = db->nuclide( "Th232" );
    const SandiaDecay::Nuclide * const k40 = db->nuclide( "K40" );
    
    assert( u238 && ra226 && u235 && th232 && k40 );
    
    // All the denominators below were for observation distance of 200cm, 5cm detector radius, and
    //  a 1 m radius sphere
    // TODO: figure out the constants so components can be set as PPM, or % of soil, so it can be changed by looking up in a DB easily for a given location
    const vector<tuple<const SandiaDecay::Nuclide *,double,OtherRefLineType, double>> nuc_activity{
      //make the 1001 keV have amp 0.0004653, before norm; the denom is integral at 1001 keV times BR of 1001.
      { u238,   0.0004653/410.2892, OtherRefLineType::U238Series, 5.0*u238->promptEquilibriumHalfLife() },
      
      //make 609 keV have amp 0.02515, before norm
      { ra226,  0.02515/17990.5430, OtherRefLineType::Ra226Series, 5.0*ra226->promptEquilibriumHalfLife() },
      
      //make 185 keV have amp 0.001482, before norm
      { u235,   0.001482/14603.0156, OtherRefLineType::U235Series, 5.0*u235->promptEquilibriumHalfLife() },
      
      //make 2614 keV have amp 0.02038, before norm
      { th232,  0.02038/27897.2617, OtherRefLineType::Th232Series, 5.0*th232->secularEquilibriumHalfLife() },
      
      //make 1460 keV have amp 0.1066, before norm
      { k40,    0.1066/6523.8994, OtherRefLineType::K40Background, 0.0 }
    };//nuc_activity
    
    
    SandiaDecay::NuclideMixture mixture;
    for( const auto &src : nuc_activity )
    {
      const SandiaDecay::Nuclide * const nuc = get<0>(src);
      const double parent_activity = get<1>(src);
      const double age = get<3>(src);
      
      mixture.addAgedNuclideByActivity( nuc, parent_activity, age );
    }//for( const auto &src : nuc_activity )
    
    
    const vector<SandiaDecay::NuclideActivityPair> activities = mixture.activity( 0.0 );
    
    size_t calc_index = 0;
#if( !USE_PRE_COMPUTED_BACKGROUND_LINE_TRANSPORT )
    SpecUtilsAsync::ThreadPool pool;
#endif
    
    for( const SandiaDecay::NuclideActivityPair &nap : activities )
    {
      const SandiaDecay::Nuclide *nuclide = nap.nuclide;
      const double activity = nap.activity;
      
      for( const SandiaDecay::Transition *transition : nuclide->decaysToChildren )
      {
        for( const SandiaDecay::RadParticle &particle : transition->products )
        {
          // For the moment we'll keep gammas and x-rays only - but should
          switch( particle.type )
          {
            case SandiaDecay::BetaParticle:
            case SandiaDecay::AlphaParticle:
            case SandiaDecay::CaptureElectronParticle:
            case SandiaDecay::PositronParticle: //Posititrons are super-small, and not worth adding in here
              continue;
              break;
              
            case SandiaDecay::GammaParticle:
            case SandiaDecay::XrayParticle:
              if( particle.energy < lower_photon_energy )
                continue;
              break;
          };//switch( particle.type )
          
          
          const double br = activity * particle.intensity * transition->branchRatio;
          const double energy = particle.energy;
          const SandiaDecay::ProductType part_type = particle.type;
          
#if( !USE_PRE_COMPUTED_BACKGROUND_LINE_TRANSPORT )
          // Creating a calculator here doesnt seem any slower than trying to share them
          //  between threads and such; so we'll just make a copy for each thread.
          GammaInteractionCalc::DistributedSrcCalcT<double> sphere = soil_sphere;
          sphere.m_shells[0].trans_len_coef
                    = GammaInteractionCalc::transmition_length_coefficient( soil, energy );
#endif
          
          auto do_calc = [soil, energy, calc_index, transition, part_type, br,
#if( USE_PRE_COMPUTED_BACKGROUND_LINE_TRANSPORT )
                          &integral_energies, &integral_values,
#else
                          sphere,
#endif
                          k40, ra226, th232, u238, u235, &prelim_answer]() {
            
#if( USE_PRE_COMPUTED_BACKGROUND_LINE_TRANSPORT )
            auto pos = std::lower_bound( begin(integral_energies), end(integral_energies), energy );
            const auto index = pos - begin(integral_energies);
            const double integral = (pos == end(integral_energies)) ? integral_values.back() : integral_values[index];

//            cout << "Energy=" << energy << " is in bucket ["
//            << (index ? integral_energies[index-1] : integral_energies[index]) << " to "
//            << (index >= integral_energies.size() ? integral_energies[index-1] : integral_energies[index])
//            << "] keV, with value integral=" << integral << endl;
#else
            GammaInteractionCalc::DistributedSrcCalcT<double> local_sphere = sphere;
            GammaInteractionCalc::self_shielding_integration_imp<double>( local_sphere, 1.0E-4, 500000 );
            const double integral = local_sphere.integral;
            //printf("%s: %.1f keV -> br=%.4f.\n", nuc->symbol.c_str(), energy, br*integral );
#endif // USE_PRE_COMPUTED_BACKGROUND_LINE_TRANSPORT / else
            
            string desc;
            if( transition->parent )
              desc = transition->parent->symbol;
            if( part_type == SandiaDecay::XrayParticle )
              desc += " x-ray";
            
            OtherRefLineType type = OtherRefLineType::BackgroundXRay;
            if( part_type == SandiaDecay::XrayParticle )
            {
              type = OtherRefLineType::BackgroundXRay;
            }else if( transition->parent )
            {
              if( k40->branchRatioToDecendant(transition->parent) > 0 )
                type = OtherRefLineType::K40Background;
              else if( ra226->branchRatioToDecendant(transition->parent) > 0 )
                type = OtherRefLineType::Ra226Series;
              else if( th232->branchRatioToDecendant(transition->parent) > 0 )
                type = OtherRefLineType::Th232Series;
              else if( u238->branchRatioToDecendant(transition->parent) > 0 )
                type = OtherRefLineType::U238Series;
              else if( u235->branchRatioToDecendant(transition->parent) > 0 )
                type = OtherRefLineType::U235Series;
              else{ assert( 0 ); }
            }
            
            const float amplitude = static_cast<float>( br * integral );
             
            prelim_answer[calc_index] = { static_cast<float>(energy), amplitude, desc, type, "" };
          };//do_calc
                    
#if( USE_PRE_COMPUTED_BACKGROUND_LINE_TRANSPORT )
          if( calc_index >= prelim_answer.size() )
            prelim_answer.resize( calc_index + 1000 );
          do_calc();
#else
          // We dont want to bog the thread pool down with ~2k jobs, so we'll batch things in
          //  groups of an arbitrarily selected number of 100
          const size_t batch_size = 100;
          if( (calc_index % batch_size) == 0 )
          {
            pool.join();
          
            assert( prelim_answer.size() > calc_index );
            if( prelim_answer.size() < (calc_index + batch_size) )
              prelim_answer.resize( calc_index + batch_size );
          }//if( (calc_index % 100) == 0 )
          
          pool.post( do_calc );
#endif //USE_PRE_COMPUTED_BACKGROUND_LINE_TRANSPORT / else
          
          calc_index += 1;
        }//for( const SandiaDecay::RadParticle &particle : transition->products )
      }//for( const SandiaDecay::Transition *transition : nuclide->decaysToChildren )
    }//for( const SandiaDecay::NuclideActivityPair &nap : activities )
    
#if( !USE_PRE_COMPUTED_BACKGROUND_LINE_TRANSPORT )
    pool.join();
#endif
    
    assert( prelim_answer.size() >= calc_index );
    prelim_answer.resize( calc_index );
    
    //const double end_wall = SpecUtils::get_wall_time();
    //const double end_cpu = SpecUtils::get_cpu_time();
    
    //cout << "Background line computation took: wall=" << (end_wall - start_wall) << ", cpu=" << (end_cpu - start_cpu) << endl;
    //cout << "prelim_answer.size=" << prelim_answer.size() << endl;
    
    float max_br = 0.0f;
    for( const auto &i : prelim_answer )
    {
      //printf("prenorm %s: %.1f keV -> br=%.4f.\n", get<2>(i).c_str(), get<0>(i), get<1>(i) );
      max_br = std::max( max_br, get<1>(i) );
    }
    
    // Lets grab the amplitude of the 2614.5330 keV Th232 line
    double th232_2614_amp = 0;
    
    for( auto &i : prelim_answer )
    {
      get<1>(i) /= max_br;
      if( get<1>(i) > rel_threshold )
        answer.push_back( i );
      
      if( (get<0>(i) > 2614.52)
         && (get<0>(i) < 2614.55)
         && (get<3>(i) == OtherRefLineType::Th232Series) )
      {
        th232_2614_amp += get<1>(i);
      }
      
      // printf("%s: %.1f keV -> br=%.4f.\n", get<2>(i).c_str(), get<0>(i), get<1>(i) );
    }//for( auto &i : prelim_answer )
    
    // th232_2614_amp should be 0.19118185341358185 );
    assert( (th232_2614_amp > 0.05) && (th232_2614_amp < 0.5) );
    
    // Use S.E. and D.E. numbers from a 40% HPGe detector
    answer.emplace_back( 2614.533f - 510.9989f,      0.144*th232_2614_amp,
                         "Th232 S.E. 2614 keV", OtherRefLineType::OtherBackground, "" );
    answer.emplace_back( 2614.533f - 2.0f*510.9989f, 0.082*th232_2614_amp,
                        "Th232 D.E. 2614 keV", OtherRefLineType::OtherBackground, "" );
    
    // Now take care of annihilation; for a single background spectrum I looked at, it was about 5%
    //  the amplitude of the K40 line; didnt correct for DRF
    answer.emplace_back( 510.9989f, 0.052f, "",
                        OtherRefLineType::OtherBackground, "Annihilation radiation (beta+)" );
    
    // TODO: Do we want to add in extra x-rays or anything?
    // TODO: Do we group lines together later on, or should we do it now.
    
    std::sort( begin(answer), end(answer), []( const OtherRefLine &lhs, const OtherRefLine &rhs ) -> bool {
      return get<0>(lhs) < get<0>(rhs);
    });
    
    //cout << "answer.size=" << answer.size() << endl;
    //size_t nbelow = 0, nabove = 0;
    //for( auto &i : answer )
    //  (get<1>(i) > rel_threshold ? nabove : nbelow) += 1;
    //cout << "Got nabove=" << nabove << ", nbelow=" << nbelow << endl;
    //for 1.-E17, get: "Got nabove=2062, nbelow=829"
  }catch( std::exception &e )
  {
    assert( 0 );
    answer.clear();
  }//try / catc
  
  return answer;
}//vector<OtherRefLine> getBackgroundRefLines()


const char *to_str( const OtherRefLineType type )
{
  switch( type )
  {
    case OtherRefLineType::U238Series: return "U238Series";
    case OtherRefLineType::U235Series: return "U235Series";
    case OtherRefLineType::Th232Series: return "Th232Series";
    case OtherRefLineType::Ra226Series: return "Ra226Series";
    case OtherRefLineType::K40Background: return "K40Background";
    case OtherRefLineType::BackgroundXRay: return "BackgroundXRay";
    case OtherRefLineType::BackgroundReaction: return "BackgroundReaction";
    case OtherRefLineType::OtherBackground: return "Other";
  }//switch( type )

  return "InvalidOtherRefLineType";
}//to_str(...)


OtherRefLineType other_ref_line_type_from_str( const std::string &str )
{
  for( auto type = OtherRefLineType(0);
    type != OtherRefLineType::OtherBackground;
    type = OtherRefLineType( static_cast<int>(type) + 1) )
  {
    if( str == to_str( type ) )
      return type;
  }

  return OtherRefLineType::OtherBackground;
}



RefLineInput::RefLineInput()
  : m_input_txt(),
  m_age(),
  m_color(),
  m_lower_br_cutt_off( 0.0 ),
  m_promptLinesOnly( false ),
  m_showGammas( false ),
  m_showXrays( false ),
  m_showAlphas( false ),
  m_showBetas( false ),
  m_showCascades( false ),
  m_showEscapes( false ),
  m_showRandomSums( false ),
  m_detector_name(),
  m_det_intrinsic_eff(),
  m_shielding_name(),
  m_shielding_thickness(),
  m_shielding_an(),
  m_shielding_ad(),
  m_shielding_att()
{
}

void RefLineInput::reset()
{
  *this = RefLineInput{};
}


bool RefLineInput::operator==(const RefLineInput &rhs) const
{
  return ((m_input_txt == rhs.m_input_txt)
  && (m_age == rhs.m_age)
  && (m_color == rhs.m_color)
  && (m_lower_br_cutt_off == rhs.m_lower_br_cutt_off)
  && (m_promptLinesOnly == rhs.m_promptLinesOnly)
  && (m_showGammas == rhs.m_showGammas)
  && (m_showXrays == rhs.m_showXrays)
  && (m_showAlphas == rhs.m_showAlphas)
  && (m_showBetas == rhs.m_showBetas)
  && (m_showCascades == rhs.m_showCascades)
  && (m_showEscapes == rhs.m_showEscapes)
  && (m_showRandomSums == rhs.m_showRandomSums)
  && (m_cascade_distance == rhs.m_cascade_distance)
  && (m_detector_name == rhs.m_detector_name)
  //&& (m_det_intrinsic_eff == rhs.)
  && (m_shielding_name == rhs.m_shielding_name)
  && (m_shielding_thickness == rhs.m_shielding_thickness)
  && (m_shielding_an == rhs.m_shielding_an)
  && (m_shielding_ad == rhs.m_shielding_ad)
  //&& (m_shielding_att == rhs.m_shielding_att)
  );
}//bool operator==(const RefLineInput &rhs) const


ReferenceLineInfo::RefLine::RefLine()
  : m_energy( 0.0 ),
  m_normalized_intensity( 0.0 ),
  m_uncorrected_intensity( 0.0 ),
  m_drf_factor( 1.0f ),
  m_shield_atten( 1.0f ),
  m_particle_sf_applied( 1.0f ),
  m_decaystr(),
  m_color(),
  m_decay_intensity( 0.0 ),
  m_particle_type( ReferenceLineInfo::RefLine::Particle::Gamma ),
  m_parent_nuclide( nullptr ),
  m_transition( nullptr ),
  m_source_type( ReferenceLineInfo::RefLine::RefGammaType::Normal ),
  m_attenuation_applies( true ),
  m_major_line( false ),
  m_element( nullptr ),
  m_reaction( nullptr )
{
}


const std::string &ReferenceLineInfo::RefLine::particlestr() const
{
  static const string cascade_sum = "cascade-sum";
  static const string gamma_sum = "sum-gamma";
  static const string single_escape = "S.E.";
  static const string double_escape = "D.E.";
  
  static const string alpha = "alpha";
  static const string beta = "beta";
  static const string gamma = "gamma";
  static const string xray = "xray";
  static const string other = "invalid";
  
  
  switch( m_source_type )
  {
    case RefGammaType::Normal:
    case RefGammaType::Annihilation:
      break;
      
    case RefGammaType::SingleEscape:        return single_escape;
    case RefGammaType::DoubleEscape:        return double_escape;
    case RefGammaType::CoincidenceSumPeak:  return cascade_sum;
    case RefGammaType::SumGammaPeak:        return gamma_sum;
  }//switch( m_source_type )
  
  
  switch( m_particle_type )
  {
    case ReferenceLineInfo::RefLine::Particle::Alpha: return alpha;
    case ReferenceLineInfo::RefLine::Particle::Beta:  return beta;
    case ReferenceLineInfo::RefLine::Particle::Gamma: return gamma;
    case ReferenceLineInfo::RefLine::Particle::Xray:  return xray;
  }//switch( line.m_particle_type )
  
  assert( 0 );
  return other;
}//particlestr(...)

ReferenceLineInfo::ReferenceLineInfo()
{
  reset();
}

void ReferenceLineInfo::reset()
{
  m_ref_lines.clear();
  m_input_warnings.clear();
  m_validity = InputValidity::Blank;
  m_has_coincidences = false;
  m_input = RefLineInput();
  m_source_type = ReferenceLineInfo::SourceType::None;

  m_nuclide = nullptr;
  m_element = nullptr;
  m_reactions.clear();
  m_nuc_mix = nullptr;
}//void ReferenceLineInfo::reset()


bool ReferenceLineInfo::operator==(const ReferenceLineInfo &rhs) const
{
  return ((m_validity == rhs.m_validity)
          && (m_has_coincidences == rhs.m_has_coincidences)
          && (m_input == rhs.m_input)
          && (m_source_type == rhs.m_source_type)
          && (m_nuclide == rhs.m_nuclide)
          && (m_element == rhs.m_element)
          && (m_reactions == rhs.m_reactions));
}//bool operator==(const ReferenceLineInfo &rhs) const

void ReferenceLineInfo::toJson( string &json ) const
{
  // For reference, for Th232, the JSON returned is about 32 kb, and U238 is 70.5 kb (just gamma and xray).
  //  TODO: The "decay" for each line could be specified in a separate map, so like 'Ba133 to Cs133 via Electron Capture' isnt included in the JSON a bunch of times.  could also change "particle" to "p", "decay" to "d", and particle values from "gamma", "xray", etc, to "g", "x", etc.
  
  std::stringstream jsons;
  
  // We will put individual lines descriptions in a separate array, and give the index into
  //  the array that line should go; this is because decays like U238 have many gammas for
  //  many of the transitions, so we can save a decent about of space.
  //  For {U238,Th232,Ba133}, the JSON size goes from {71, 37, 1} kb, to {52,27,1} kb
  vector<string> decay_strs;
  map<string,size_t> decay_str_indexs;
  
  jsons << "{\"color\":" << jsQuote( m_input.m_color.isDefault() ? string("#0000FF") : m_input.m_color.cssText(false) ) << ","
  << "\"parent\":" << jsQuote( m_input.m_input_txt ) << ",";
  
  if( m_input.m_promptLinesOnly )
    jsons << "\"prompt\":true,";
  if( m_source_type == ReferenceLineInfo::SourceType::Background )
    jsons << "\"age\":\"Primordial\",";
  else if( !m_input.m_age.empty() )
    jsons << "\"age\":" << jsQuote( m_input.m_age ) << ",";
  
  if( !m_input.m_detector_name.empty() )
    jsons << "\"detector\":" << jsQuote( m_input.m_detector_name ) << ",";
  
  if( !m_input.m_shielding_name.empty() && !m_input.m_shielding_thickness.empty() )
  {
    assert( m_input.m_shielding_an.empty() );
    assert( m_input.m_shielding_ad.empty() );

    // The user may not have finished entering the thickness, e.g. "1 c"; the lines are then not attenuated
    bool valid_thickness = false;
    try
    {
      PhysicalUnits::stringToDistance( m_input.m_shielding_thickness );
      valid_thickness = true;
    }catch( std::exception & )
    {
    }

    if( valid_thickness )
    {
      jsons << "\"shielding\":" << jsQuote( m_input.m_shielding_name ) << ",";
      jsons << "\"shieldingThickness\":" << jsQuote( m_input.m_shielding_thickness ) << ",";
    }//if( valid_thickness )
  }else if( !m_input.m_shielding_an.empty() && !m_input.m_shielding_ad.empty() )
  {
    assert( m_input.m_shielding_name.empty() );
    assert( m_input.m_shielding_thickness.empty() );
#ifndef NDEBUG
    double dummy;
    assert( (stringstream(m_input.m_shielding_an) >> dummy) );
    assert( (stringstream(m_input.m_shielding_ad) >> dummy) );
#endif
    
    const string shield = "AN=" + m_input.m_shielding_an + ", AD=" + m_input.m_shielding_ad + " g/cm2";
    jsons << "\"shielding\":" << jsQuote( shield ) << ",";
  }

  
  jsons << "\"lines\":[";
  
  bool printed = false;
  char intensity_buffer[32] = { '\0' };
  
  // Round to the nearest 10 eV; probably the extent to which any data useful, or even good to
  const auto round_energy = []( const double e ) -> double { return std::round(100.0*e)/100.0; };
  
  for( size_t index = 0; index < m_ref_lines.size(); ++index )
  {
    const RefLine &line = m_ref_lines[index];
    if( line.m_normalized_intensity <= std::numeric_limits<float>::min() )  //numeric_limits<float>::min()==1.17549e-38
      continue;
    
    const double energy = round_energy( line.m_energy );
    bool is_major_line = false;
    bool combined_unknown = false;  //lines at this energy were combined, and none has a known amplitude
    
    // There are situations where two lines have either the exact same energies, or super-close
    //  energies, and the spectrum chart is not particularly smart about this, so we effectively
    //  lose some amplitude, so we'll combine them here.
    // However, this additional munging has a overhead for a rare edge-case, so we'll split
    //  the code-paths, even though this adds code...
    // For U238, there are 39 pairs of lines that get combined, and 1 triplet of lines combined.
    
    // We will assume entries are sorted by energy, which is only guaranteed when
    //  ReferencePhotopeakDisplay::updateDisplayChange() sets the data - but also, I think this
    //  is the only place that sets the data!
    
    // TODO: This current way of doing things will sum a Cascade sum with a gamma (e.g., the 387.8
    //       keV of U235), which is probably not the right thing to do because it then shows up as
    //       giant gamma on the chart, which is deceptive
    const bool next_gamma_close = (((index+1) < m_ref_lines.size())
                                   && (round_energy(m_ref_lines[index+1].m_energy) == energy)
                                   //&& (m_ref_lines[index+1].m_source_type == line.m_source_type)
                                   //&& (m_ref_lines[index+1].m_particle_type == line.m_particle_type)
                                   //&& (m_ref_lines[index+1].m_particle_type == RefLine::Particle::Gamma)
                                   );
    
    if( next_gamma_close )
    {
      double intensity = 0.0;
      double uncorrected = 0.0;   //for the cascade summing-out "lost" shading
      size_t num_combined = 0, num_unknown = 0;
      map<const SandiaDecay::Nuclide *,double> nuc_to_frac;
      // TODO: be a little more efficient than allocating strings in these sets...
      set<string> particles, decays;
      vector<pair<string,double>> decay_fractions;
      
      for( size_t inner_index = index; inner_index < m_ref_lines.size(); ++inner_index )
      {
        const RefLine &inner_line = m_ref_lines[inner_index];
        
        const double this_energy = round_energy(inner_line.m_energy);
        if( this_energy != energy )
          break;
        
        if( inner_line.m_normalized_intensity <= 0.0 )
        {
          num_combined += 1;
          continue;
        }
        
        // The nominal height of a line of unknown amplitude is not an amplitude to add; it only
        //  matters if every line at this energy is such a line (handled after this loop).
        if( inner_line.m_intensity_unknown )
        {
          num_unknown += 1;
        }else
        {
          intensity += inner_line.m_normalized_intensity;
          uncorrected += inner_line.m_uncorrected_intensity;  //no-summing height (may be < or > corrected)
        }
        particles.insert( inner_line.particlestr() );
        if( !inner_line.m_decaystr.empty() )
        {
          decays.insert( inner_line.m_decaystr );
          
          auto pos = std::lower_bound( begin(decay_fractions), end(decay_fractions),
                                      inner_line.m_decaystr,
                                      []( const pair<string,double> &el, const string &val) -> bool {
            return el.first < val;
          });
          
          const double decay_amp = inner_line.m_intensity_unknown ? 0.0 : inner_line.m_normalized_intensity;
          if( (pos != end(decay_fractions)) && (inner_line.m_decaystr == pos->first) )
            pos->second += decay_amp;
          else
            decay_fractions.insert( pos, {inner_line.m_decaystr, decay_amp} );
          
          assert( decays.size() == decay_fractions.size() );
        }
        
        auto pos = nuc_to_frac.find(inner_line.m_parent_nuclide);
        if( pos == end(nuc_to_frac) )
          pos = nuc_to_frac.insert( {inner_line.m_parent_nuclide, 0.0} ).first;
        assert( pos != end(nuc_to_frac) );
        pos->second += inner_line.m_intensity_unknown ? 0.0 : inner_line.m_normalized_intensity;
        
        num_combined += 1;
      }//for( loop over inner_index to find all energies to cluster together )
      
      assert( num_combined != 0 ); //could tighten this up to (num_combined > 1)
      
      // If none of the lines here has a known amplitude, show the one nominal-height line
      combined_unknown = ((num_unknown > 0) && (intensity <= 0.0));
      if( combined_unknown )
        intensity = uncorrected = RefLine::sm_unknown_intensity_height;
      
      if( IsNan(intensity) || IsInf(intensity) )
        snprintf( intensity_buffer, sizeof(intensity_buffer), "0" );
      else
        snprintf( intensity_buffer, sizeof(intensity_buffer), "%.3g", intensity );
      
      auto combine_particle_strs = []( const set<string> &strs ) -> string {
        string answer;
        for( const auto &s : strs )
          answer += (answer.empty() ? "" : ", ") + s;
        return answer;
      };//combine_particle_strs lambda
      
      jsons << (printed ? "," : "") << "{\"e\":" << energy << ",\"h\":" << intensity_buffer;
      // "hu" = the no-summing height, emitted whenever cascade summing changed the
      //  displayed height - either direction, so the chart can shade amplitude LOST
      //  to summing-out (hu>h) or highlight amplitude GAINED by summing-in (h>hu).
      if( !IsNan(uncorrected) && !IsInf(uncorrected)
         && (std::fabs(uncorrected - intensity) > intensity*0.0001) )
      {
        char hu_buffer[32];
        snprintf( hu_buffer, sizeof(hu_buffer), "%.3g", uncorrected );
        jsons << ",\"hu\":" << hu_buffer;
      }
      if( !particles.empty() )
        jsons << ",\"particle\":" << jsQuote(combine_particle_strs(particles));
      
      assert( decays.size() == decay_fractions.size() );
      
      if( !decay_fractions.empty() )
      {
        auto combine_decays = []( const vector<pair<string,double>> &fracs ) -> string {
          if( fracs.size() == 1 )
            return fracs[0].first;
          
          double sum = 0.0;
          for( const auto &i : fracs )
            sum += i.second;
          
          string answer;
          for( const auto &i : fracs )
          {
            answer += (answer.empty() ? "" : ", ") + i.first;
            if( (sum > 0.0) && (i.second > 0.0) )  //zero if the lines are of unknown amplitude
              answer += " (" + SpecUtils::printCompact( 100.0*i.second/sum, 4 ) + "%)";
          }
          return answer;
        };//combine_particle_strs lambda
        
        const string decay_str = combine_decays( decay_fractions );
        auto decay_str_iter = decay_str_indexs.find(decay_str);
        if( decay_str_iter == end(decay_str_indexs) )
        {
          decay_str_iter = decay_str_indexs.insert( {decay_str, decay_strs.size()} ).first;
          decay_strs.push_back(decay_str);
        }
        
        jsons << ",\"desc_ind\":" << decay_str_iter->second;
      }
      
      // For Nuclide Mixtures, need to add a special label to lines to indicate ultimate parent,
      //  to show when you mouse-over a line.
      if( (m_source_type == ReferenceLineInfo::SourceType::NuclideMixture) && line.m_parent_nuclide )
      {
        //Now need to make 'src_label'
        vector<pair<const SandiaDecay::Nuclide *,double>> srcs( begin(nuc_to_frac), end(nuc_to_frac) );
        std::sort( begin(srcs), end(srcs),
                  []( const pair<const SandiaDecay::Nuclide *,double> &lhs,
                      const pair<const SandiaDecay::Nuclide *,double> &rhs) -> bool
                  { return lhs.second > rhs.second; }
        );
        
        string src_label;
        if( srcs.size() <= 1 )
        {
          src_label = line.m_parent_nuclide->symbol;
        }else
        {
          // List the leading 3 sources, at most, putting their relative fraction in parenthesis
          int nsrcs = 0;
          for( const auto &src : srcs )
          {
            if( nsrcs++ >= 3 )
            {
              src_label += ",...";
              break;
            }
            
            src_label += (src_label.empty() ? "" : ", ")
                      + (src.first ? src.first->symbol : string("null"))
                      + " (" + SpecUtils::printCompact(src.second/intensity, 3) + ")";
          }//for( const auto &src : srcs )
        }//if( srcs.size() <= 1 ) / else
        
        jsons << ",\"src_label\":\"" << src_label << "\"";
      }//if( ReferenceLineInfo::SourceType::NuclideMixture )
      
      // Check if any of the combined lines is marked as major
      for( size_t inner_index = index; !is_major_line && (inner_index < std::min(index + num_combined, m_ref_lines.size())); ++inner_index )
        is_major_line = (m_ref_lines[inner_index].m_major_line);
      
      // Now increment 'i' so we'll skip over these lines we've already covered.
      index += (num_combined >= 1) ? (num_combined - 1) : size_t(0);
    }else  //if( next_gamma_close )
    {
      is_major_line = line.m_major_line;
       
      if( IsNan(line.m_normalized_intensity) || IsInf(line.m_normalized_intensity) )
        snprintf( intensity_buffer, sizeof(intensity_buffer), "0" );
      else
        snprintf( intensity_buffer, sizeof(intensity_buffer), "%.3g", line.m_normalized_intensity );
      
      jsons << (printed ? "," : "") << "{\"e\":" << energy << ",\"h\":" << intensity_buffer;
      // "hu" = no-summing height (see combined-line branch above); emitted in
      //  either direction (summing-out loss or summing-in gain).
      if( !IsNan(line.m_uncorrected_intensity) && !IsInf(line.m_uncorrected_intensity)
         && (std::fabs(line.m_uncorrected_intensity - line.m_normalized_intensity)
             > line.m_normalized_intensity*0.0001) )
      {
        char hu_buffer[32];
        snprintf( hu_buffer, sizeof(hu_buffer), "%.3g", line.m_uncorrected_intensity );
        jsons << ",\"hu\":" << hu_buffer;
      }
      jsons << ",\"particle\":" << jsQuote( line.particlestr() );
      
      if( !line.m_decaystr.empty() )
      {
        auto decay_str_iter = decay_str_indexs.find(line.m_decaystr);
        if( decay_str_iter == end(decay_str_indexs) )
        {
          decay_str_iter = decay_str_indexs.insert( {line.m_decaystr, decay_strs.size()} ).first;
          decay_strs.push_back(line.m_decaystr);
        }
        
        jsons << ",\"desc_ind\":" << decay_str_iter->second;
      }//if( !line.m_decaystr.empty() )
      
      // For Nuclide Mixtures, need to add a special label to lines to indicate ultimate parent,
      //  to show when you mouse-over a line.
      if( (m_source_type == ReferenceLineInfo::SourceType::NuclideMixture) && line.m_parent_nuclide )
        jsons << ",\"src_label\":\"" << line.m_parent_nuclide->symbol << "\"";
    }//if( next gamma line is close ) / else
    
    if( !line.m_color.isDefault() )
      jsons << ",\"color\":\"" << line.m_color.cssText(false) << "\"";
    
    if( is_major_line )
      jsons << ",\"major\":1";
    
    // "unk": the amplitude is not known; "h" is then a fixed fraction of the reference line height
    if( next_gamma_close ? combined_unknown : line.m_intensity_unknown )
      jsons << ",\"unk\":1";
    
    jsons << "}";
    
    printed = true;
  }//for( size_t index = 0; index < m_ref_lines.size(); ++index )
  jsons <<"]";

  
  jsons <<", \"desc_strs\":[";
  for( size_t i = 0; i < decay_strs.size(); ++i )
    jsons << (i ? "," : "") << jsQuote( decay_strs[i] );
  jsons <<"]}";
  
  json += jsons.str();
}//std::string toJson( const ReferenceLineInfo &displnuc )


void ReferenceLineInfo::sortByEnergy()
{
  std::sort( begin( m_ref_lines ), end( m_ref_lines ), 
    []( const RefLine &lhs, const RefLine &rhs ) -> bool {
    if( lhs.m_energy == rhs.m_energy )
      return lhs.m_normalized_intensity < rhs.m_normalized_intensity;
    return lhs.m_energy < rhs.m_energy;
    } );
}//void sortByEnergy()


void ReferenceLineInfo::markMajorLines()
{
  // We want to show "major" lines - however what lines are considered major is dependent on shielding and detector
  //  efficiency.  So if no shielding is defined, then we will test under no shielding, and heavy shielding,
  //  and mark the line as major, if it passes the criteria for either shielding sceneriou.
  //  - If the lines intensity is greater than `intensity_threshold` times the max line intensity
  //  - If we sum intensities, of lines ordered by decreasing intensity, the current sum is less than
  //    `cumulative_threshold` of the total intensity
  //
  //  `intensity_threshold` was adjusted using a handful of common nuclides (with cumulative threshold turned off),
  //  until seemingly major lines were marked.
  //  `cumulative_threshold` was adjusted until the 258 keV of U238 showed, while intensity threshold is off, for
  //  a example detector.
  const double intensity_threshold = 0.05;  // fraction of max intensity
  const double cumulative_threshold = 0.75; // fraction of cumulative coverage wanted
  
  // Mark any line where m_attenuation_applies == false as major
  //  We'll also get the highest energy line, for later to test which shielding we should apply
  double highest_energy_line = 0.0;
  for( RefLine &line : m_ref_lines )
  {
    highest_energy_line = std::max( highest_energy_line, line.m_energy );
    line.m_major_line = !line.m_attenuation_applies;
  }
  
  // Filter lines to get gamma/x-ray lines (excluding escapes/sum peaks if gamma/xrays shown)
  std::vector<RefLine*> gamma_xray_lines;
  const bool gammas_shown = m_input.m_showGammas;
  const bool xrays_shown = m_input.m_showXrays;
  
  for( RefLine &line : m_ref_lines )
  {
    const bool is_gamma_or_xray = ((line.m_particle_type == RefLine::Particle::Gamma)
                                   || (line.m_particle_type == RefLine::Particle::Xray));
    
    if( is_gamma_or_xray )
    {
      const bool is_escape_or_sum = (line.m_source_type == RefLine::RefGammaType::SingleEscape) ||
                                    (line.m_source_type == RefLine::RefGammaType::DoubleEscape) ||
                                    (line.m_source_type == RefLine::RefGammaType::CoincidenceSumPeak) ||
                                    (line.m_source_type == RefLine::RefGammaType::SumGammaPeak);
      
      // Include line if it's not an escape/sum peak, or if gammas/xrays are not being shown.
      //  A line of unknown amplitude can not be ranked, so is never marked as major.
      if( (!is_escape_or_sum || (!gammas_shown && !xrays_shown)) && !line.m_intensity_unknown )
      {
        gamma_xray_lines.push_back( &line );
      }
    }
  }
  
  if( gamma_xray_lines.empty() )
    return;
  
  // Store original intensities by index; we will re-order them, so we'll also copy the original order
  vector<double> original_intensities( gamma_xray_lines.size() );
  const vector<RefLine*> original_gamma_xray_lines = gamma_xray_lines;
  for( size_t i = 0; i < original_gamma_xray_lines.size(); ++i )
    original_intensities[i] = original_gamma_xray_lines[i]->m_normalized_intensity;
  
  // Check if detector response has been applied (if all drf_factor are 1.0, assume no DRF)
  bool has_drf = false;
  for( const RefLine *line : gamma_xray_lines )
  {
    if( std::abs(line->m_drf_factor - 1.0f) > 1e-6f )
    {
      has_drf = true;
      break;
    }
  }
  
  // If no detector response, apply generic efficiency using hardcoded HPGe detector
  if( !has_drf )
  {
    try
    {
      // Use hardcoded HPGe detector - we could change this in the future to make a little more realistic...
      auto generic_detector = DetectorPeakResponse::getGenericHPGeDetector();
      for( RefLine *line : gamma_xray_lines )
      {
        const double energy_kev = line->m_energy;
        if( (generic_detector->lowerEnergy() > 10.0) && (energy_kev < generic_detector->lowerEnergy()) )
          line->m_normalized_intensity *= generic_detector->farFieldIntrinsicEfficiency( generic_detector->lowerEnergy() );
        else if( (generic_detector->upperEnergy() > 10.0) && (energy_kev > generic_detector->upperEnergy()) )
          line->m_normalized_intensity *= generic_detector->farFieldIntrinsicEfficiency( generic_detector->upperEnergy() );
        else
          line->m_normalized_intensity *= generic_detector->farFieldIntrinsicEfficiency( energy_kev );
      }
    }catch( const std::exception &e )
    {
      // Print error but don't modify intensities - use original values
      std::cerr << "Warning: Failed to use hardcoded HPGe detector for major lines marking: " 
                << e.what() << ". Using original intensities." << std::endl;
    }
  }//if( !has_drf )
  
  // Apply intensity-based marking
  auto markLinesBasedOnIntensity = [&]() {
    // Sort by intensity descending to get max intensity from first element
    std::sort( begin(gamma_xray_lines), end(gamma_xray_lines),
              []( const RefLine *lhs, const RefLine *rhs ) {
                return lhs->m_normalized_intensity > rhs->m_normalized_intensity;
    });
    
    // Get max intensity from first (highest) element
    const double max_intensity = gamma_xray_lines[0]->m_normalized_intensity;
    
    if( max_intensity <= 0.0 )
      return;
    
    // Calculate total intensity as sum over all intensities
    double total_intensity = 0.0;
    for( const RefLine *line : gamma_xray_lines )
      total_intensity += line->m_normalized_intensity;
    
    // Apply intensity threshold filter and mark lines
    const double min_intensity = max_intensity * intensity_threshold;
    const double target_cumulative = total_intensity * cumulative_threshold;
    
    double cumulative_intensity = 0.0;
    for( RefLine *line : gamma_xray_lines )
    {
      const bool above_min_intensity = (line->m_normalized_intensity >= min_intensity);
      const bool below_cumulative = (cumulative_intensity < target_cumulative);
      line->m_major_line |= (above_min_intensity || below_cumulative);
      cumulative_intensity += line->m_normalized_intensity;
      
      if( !below_cumulative && !above_min_intensity )
        break;
    }//for( RefLine *line : gamma_xray_lines )
  };
  
  // Apply initial intensity-based marking
  markLinesBasedOnIntensity();
  
  // If no shielding defined, apply additional shielding an check about markings
  const bool no_shielding = (m_input.m_shielding_name.empty()
                             && (m_input.m_shielding_an.empty() || m_input.m_shielding_ad.empty()));
  
  if( no_shielding )
  {
    // Apply 0.5cm Pb shielding (AN=82, AD=11.34 g/cm2) by default
    double atomic_number = 82;
    double areal_density = 0.5*11.34 * (PhysicalUnits::gram / PhysicalUnits::cm2);
    
    // But if ref-lines only go up to say 200 keV (totally arbitrary!), use 0.5 cm Fe
    if( highest_energy_line < 200.0 )
    {
      atomic_number = 26;
      areal_density = 0.5*7.874 * (PhysicalUnits::gram / PhysicalUnits::cm2);
    }
    
    for( RefLine *line : gamma_xray_lines )
    {
      const double mu = GammaInteractionCalc::transmition_coefficient_generic( atomic_number, areal_density, line->m_energy );
      const double attenuation = std::exp( -mu );
      line->m_normalized_intensity *= attenuation;
    }
    
    // Apply intensity-based marking again with shielding
    markLinesBasedOnIntensity();
  }
  
  // Restore original intensities
  for( size_t i = 0; i < original_gamma_xray_lines.size(); ++i )
    original_gamma_xray_lines[i]->m_normalized_intensity = original_intensities[i];
}//void markMajorLines()


void RefLineInput::deSerialize( const rapidxml::xml_node<char> *base_node )
{
  // The schema used was for #ReferenceLineInfo, before 20221220, so its
  //  not exactly what you would write from scratch, but good-enough
  //  considering it gives us backward compatibility, mostly.
  // <DisplayedSource> is for pre-20221220, and <RefLineInput> is
  // post-20221220 (so that old-code wont even try to deserialize the stuff).
  
  if( !base_node
     || ((base_node->name() != string("DisplayedSource"))
         && (base_node->name() != string("RefLineInput"))) )
    throw runtime_error( "Invalid base node for DisplayedSource" );
  
  static_assert( sm_xmlSerializationVersion == 2, "You need to update xml serialization" );
  
  int version;
  const rapidxml::xml_attribute<char> * const version_attr = base_node->first_attribute( "version", 7 );
  if( !version_attr || !version_attr->value()
     || !(stringstream(version_attr->value()) >> version)
     || (version != 0 && version != 1 && version != 2) )
    throw runtime_error( "Missing or invalid DisplayedSource version" );
 
  reset();
  RefLineInput &input = *this;
  
  const rapidxml::xml_node<char> *node = base_node->first_node( "Nuclide", 7 );
  if( node && node->value_size() )
    input.m_input_txt = node->value();
  
  node = base_node->first_node( "Element", 7 );
  if( node && node->value_size() && input.m_input_txt.empty() )
    input.m_input_txt = node->value();
  
  node = base_node->first_node( "LineColor", 9 );
  if( node && node->value_size() )
    input.m_color = ColorTheme::colorFromText( SpecUtils::xml_value_str(node) );  //no CSS/JS injection
  
  //node = base_node->first_node( "DisplayLines", 12 );
  //if( node && node->value_size() )
  //  displayLines = (node->value()[0] == '1');
  
  node = base_node->first_node( "ShowGammas", 10 );
  if( node && node->value_size() )
    input.m_showGammas = (node->value()[0] == '1');
  
  node = base_node->first_node( "ShowXrays", 9 );
  if( node && node->value_size() )
    input.m_showXrays = (node->value()[0] == '1');
  
  node = base_node->first_node( "ShowAlphas", 10 );
  if( node && node->value_size() )
    input.m_showAlphas = (node->value()[0] == '1');
  
  node = base_node->first_node( "ShowBetas", 9 );
  if( node && node->value_size() )
    input.m_showBetas = (node->value()[0] == '1');
  
  node = base_node->first_node("ShowCascades", 12);
  if( node && node->value_size() )
    input.m_showCascades = (node->value()[0] == '1');
  
  node = base_node->first_node("ShowEscapes", 11);
  input.m_showEscapes = node && node->value_size() && (node->value()[0] == '1');

  node = base_node->first_node( "ShowRandomSums", 14 );
  input.m_showRandomSums = node && node->value_size() && (node->value()[0] == '1');

  // Cascade-summing distance; any parse/validation problem falls back to the default.
  input.m_cascade_distance = RefLineInput::sm_default_cascade_distance;
  node = base_node->first_node( "CascadeDistance", 15 );
  if( node && node->value_size() )
  {
    const string diststr = SpecUtils::trim_copy( string( node->value(), node->value() + node->value_size() ) );
    try
    {
      if( !diststr.empty() && (PhysicalUnits::stringToDistance( diststr ) > 0.0) )
        input.m_cascade_distance = diststr;
    }catch( std::exception & )
    {
      //keep the default
    }
  }//if( CascadeDistance node )

  //node = base_node->first_node( "ShowLines", 9 );
  //if( node && node->value_size() )
  //  showLines = (node->value()[0] == '1');
  
  node = base_node->first_node( "PromptLinesOnly", 15 );
  if( node && node->value_size() )
    input.m_promptLinesOnly = (node->value()[0] == '1');
  
  //node = base_node->first_node( "IsBackground", 12 );
  //if( node && node->value_size() )
  //  isOtherRef = (node->value()[0] == '1');
  
  //node = base_node->first_node( "IsReaction", 10 );
  //if( node && node->value_size() )
  //  isReaction = (node->value()[0] == '1');
  
  node = base_node->first_node( "Age", 3 );
  if( node && node->value_size() )
    input.m_age = node->value();
  
  node = base_node->first_node( "LowestBranchRatio", 17 );
  if( node && node->value_size() && !(stringstream(node->value()) >> input.m_lower_br_cutt_off) )
    throw runtime_error( "Invalid LowerBrCuttoff parameter" );
  
  node = base_node->first_node( "ShieldingName", 13 );
  if( node && node->value_size() )
  {
    input.m_shielding_name = node->value();
    
    // Pre 20221220, generic shielding would look like "26, 12.1 g/cm2", so we'll convert
    //  this to AN and AD.
    if( (version < 2) && SpecUtils::icontains(input.m_shielding_name, "g/cm2") )
    {
      vector<string> parts;
      SpecUtils::split( parts, input.m_shielding_name, "," );
      if( parts.size() == 2 )
      {
        input.m_shielding_an = SpecUtils::trim_copy(parts[0]);
        input.m_shielding_ad = SpecUtils::trim_copy(parts[1]);
        double dummy;
        if( !(stringstream(input.m_shielding_an) >> dummy)
           || !(stringstream(input.m_shielding_ad) >> dummy) )
        {
          input.m_shielding_an = input.m_shielding_ad = "";
          cerr << "Old RefLineInput Shielding '" << input.m_shielding_name << "' was not valid AD, AN." << endl;
        }else
        {
          input.m_shielding_name = "";
        }
      }else
      {
        cerr << "\n\ninput.m_shielding_name_='" << input.m_shielding_name << "', isnt formed as expected" << endl;
      }
    }
    
    node = base_node->first_node( "ShieldingThickness", 18 );
    
    if( node && node->value_size() )
    {
      try
      {
        // Make sure a proper distance
        input.m_shielding_thickness = PhysicalUnits::savedDistanceText( node->value() );
        PhysicalUnits::stringToDistance(input.m_shielding_thickness);
      }catch( std::exception &e )
      {
        input.m_shielding_thickness = "";
        cerr << "Unexpected invalid shielding thickness when deserializing: " << e.what() << endl;
      }
    }//if( node && node->value_size() )
  }//if( node && node->value_size() && node->value_size() )
  
  node = base_node->first_node( "ShieldingAN", 11 );
  if( node && node->value_size() )
  {
    input.m_shielding_an = node->value();
  
    double dummy;
    if( !(stringstream(input.m_shielding_an) >> dummy) )
    {
      cerr << "Unexpected invalid AN (" << input.m_shielding_an << ")" << endl;
      input.m_shielding_an = input.m_shielding_ad = "";
    }else
    {
      assert( input.m_shielding_name.empty() );
      assert( input.m_shielding_thickness.empty() );
      
      input.m_shielding_name = input.m_shielding_thickness = "";
    }//
  }//if( node && node->value_size() )
  
  
  node = base_node->first_node( "ShieldingAD", 11 );
  if( node && node->value_size() )
  {
    input.m_shielding_ad = node->value();
    double dummy;
    if( !(stringstream(input.m_shielding_ad) >> dummy) )
    {
        cerr << "Unexpected invalid AD (" << input.m_shielding_ad << ")" << endl;
        input.m_shielding_an = input.m_shielding_ad = "";
    }else
    {
      assert( input.m_shielding_name.empty() );
      assert( input.m_shielding_thickness.empty() );
      input.m_shielding_name = input.m_shielding_thickness = "";
    }//
  }//if( node && node->value_size() )
  
  
  if( !input.m_shielding_an.empty() || !input.m_shielding_ad.empty() )
  {
    assert( input.m_shielding_name.empty() );
    assert( input.m_shielding_thickness.empty() );
    input.m_shielding_name.clear();
    input.m_shielding_thickness.clear();
  }
  
  if( !input.m_shielding_name.empty() || !input.m_shielding_thickness.empty() )
  {
    assert( input.m_shielding_an.empty() );
    assert( input.m_shielding_ad.empty() );
    input.m_shielding_an.clear();
    input.m_shielding_ad.clear();
  }
  
  node = base_node->first_node( "DetectorName", 12 );
  if( node && node->value_size() )
    input.m_detector_name = node->value();
}//void deSerialize( const rapidxml::xml_node<char> *node );


void RefLineInput::serialize( rapidxml::xml_node<char> *parent_node ) const
{
  // See notes at top of #RefLineInput::deSerialize for history of the function.
  
  rapidxml::xml_document<char> *doc = parent_node->document();
  
  char buffer[64];
  
  const char *name, *value;
  rapidxml::xml_node<char> *base_node, *node, *lines_node, *sf_node,
  *part_sf_node, *energy_node, *br_node, *str_node;
  rapidxml::xml_attribute<char> *attr;
  
  name = "RefLineInput";
  base_node = doc->allocate_node( rapidxml::node_element, name );
  parent_node->append_node( base_node );
  
  static_assert( sm_xmlSerializationVersion == 2, "You need to update xml serialization" );
  
  //If you change the available options or formatting or whatever, increment the
  //  version field of the XML!
  snprintf( buffer, sizeof(buffer), "%i", sm_xmlSerializationVersion );
  value = doc->allocate_string( buffer );
  attr = doc->allocate_attribute( "version", value );
  base_node->append_attribute( attr );
  
  name = "Nuclide";
  value = doc->allocate_string( m_input_txt.c_str() );
  node = doc->allocate_node( rapidxml::node_element, name, value );
  base_node->append_node( node );
  
  if( !m_color.isDefault() )
  {
    name = "LineColor";
    value = doc->allocate_string( m_color.cssText(false).c_str() );
    node = doc->allocate_node( rapidxml::node_element, name, value );
    base_node->append_node( node );
  }
  
  if( !m_age.empty() )
  {
    name = "Age";

    string age_str = m_age;
    
    {// begin scope to convert age into English
      const SandiaDecay::SandiaDecayDataBase *db = DecayDataBaseServer::database();
      const SandiaDecay::Nuclide *nuc = db->nuclide( m_input_txt );
      const double hl = nuc ? nuc->halfLife : -1.0;
      
      try
      {
        // If we can convert from text to duration, using non-localized function, we probably
        //  dont need to convert things
        PhysicalUnits::stringToTimeDurationPossibleHalfLife( age_str, hl );
      }catch( std::exception &e )
      {
        const Wt::WLocale &locale = Wt::WLocale::currentLocale();
        if( !locale.name().empty() && !SpecUtils::istarts_with(locale.name(), "en" ) )
        {
          try
          {
            const double duration = PhysicalUnitsLocalized::stringToTimeDurationPossibleHalfLife( age_str, hl );
            age_str = PhysicalUnits::printToBestTimeUnits( duration, PhysicalUnits::numDecimalsToKeepTime(duration) );
          }catch( std::exception &e )
          {
            cerr << "Error converting age ('" << age_str << "') to English time-span: " << e.what() << endl;
          }
        }//if( we are in a non-English locale )
      }//try / catch - see if we can read it in
    }// End scope to convert age into English
    
    value = doc->allocate_string( age_str.c_str() );
    node = doc->allocate_node( rapidxml::node_element, name, value );
    base_node->append_node( node );
  }//if( age >= 0.0 )
  
  name = "LowestBranchRatio";
  snprintf( buffer, sizeof(buffer), "%g", m_lower_br_cutt_off );
  value = doc->allocate_string( buffer );
  node = doc->allocate_node( rapidxml::node_element, name, value );
  base_node->append_node( node );
  
  //name = "DisplayLines";
  //value = (displayLines ? "1" : "0");
  //node = doc->allocate_node( rapidxml::node_element, name, value );
  //base_node->append_node( node );
  
  name = "ShowGammas";
  value = (m_showGammas ? "1" : "0");
  node = doc->allocate_node( rapidxml::node_element, name, value );
  base_node->append_node( node );
  
  name = "ShowXrays";
  value = (m_showXrays ? "1" : "0");
  node = doc->allocate_node( rapidxml::node_element, name, value );
  base_node->append_node( node );
  
  name = "ShowAlphas";
  value = (m_showAlphas ? "1" : "0");
  node = doc->allocate_node( rapidxml::node_element, name, value );
  base_node->append_node( node );
  
  name = "ShowBetas";
  value = (m_showBetas ? "1" : "0");
  node = doc->allocate_node( rapidxml::node_element, name, value );
  base_node->append_node( node );
  
  name = "ShowCascades";
  value = (m_showCascades ? "1" : "0");
  node = doc->allocate_node(rapidxml::node_element, name, value);
  base_node->append_node(node);

  name = "ShowEscapes";
  value = (m_showEscapes ? "1" : "0");
  node = doc->allocate_node(rapidxml::node_element, name, value);
  base_node->append_node(node);

  if( m_showRandomSums )
  {
    node = doc->allocate_node( rapidxml::node_element, "ShowRandomSums", "1" );
    base_node->append_node( node );
  }

  if( !m_cascade_distance.empty() )
  {
    name = "CascadeDistance";
    value = doc->allocate_string( m_cascade_distance.c_str() );
    node = doc->allocate_node( rapidxml::node_element, name, value );
    base_node->append_node( node );
  }

  name = "PromptLinesOnly";
  value = (m_promptLinesOnly ? "1" : "0");
  node = doc->allocate_node( rapidxml::node_element, name, value );
  base_node->append_node( node );
  
  //name = "ShowLines";
  //value = (showLines ? "1" : "0");
  //node = doc->allocate_node( rapidxml::node_element, name, value );
  //base_node->append_node( node );
  
  //name = "IsBackground";
  //value = (isOtherRef ? "1" : "0");
  //node = doc->allocate_node( rapidxml::node_element, name, value );
  //base_node->append_node( node );
  
  //name = "IsReaction";
  //value = (isReaction ? "1" : "0");
  //node = doc->allocate_node( rapidxml::node_element, name, value );
  //base_node->append_node( node );
  
  if( !m_shielding_name.empty() )
  {
    assert( m_shielding_an.empty() );
    assert( m_shielding_ad.empty() );
    
    name = "ShieldingName";
    value = doc->allocate_string( m_shielding_name.c_str() );
    node = doc->allocate_node( rapidxml::node_element, name, value );
    base_node->append_node( node );
  }//if( shieldingName.size() )
  
  if( !m_shielding_thickness.empty() )
  {
    assert( m_shielding_an.empty() );
    assert( m_shielding_ad.empty() );
    
    name = "ShieldingThickness";
    value = doc->allocate_string( m_shielding_thickness.c_str() );
    node = doc->allocate_node( rapidxml::node_element, name, value );
    base_node->append_node( node );
  }
  
  
  if( !m_shielding_an.empty() || !m_shielding_ad.empty() )
  {
    assert( m_shielding_name.empty() );
    assert( m_shielding_thickness.empty() );
    
#ifndef NDEBUG
    double dummy;
    assert( m_shielding_an.empty() || (stringstream(m_shielding_an) >> dummy) );
    assert( m_shielding_ad.empty() || (stringstream(m_shielding_ad) >> dummy) );
#endif
    
    if( !m_shielding_an.empty() )
    {
      name = "ShieldingAN";
      value = doc->allocate_string( m_shielding_an.c_str() );
      node = doc->allocate_node( rapidxml::node_element, name, value );
      base_node->append_node( node );
    }
    
    if( !m_shielding_ad.empty() )
    {
      name = "ShieldingAD";
      value = doc->allocate_string( m_shielding_ad.c_str() );
      node = doc->allocate_node( rapidxml::node_element, name, value );
      base_node->append_node( node );
    }
  }//if( !m_shielding_an.empty() && !m_shielding_ad.empty() )
  
  
  if( !m_detector_name.empty() )
  {
    name = "DetectorName";
    value = doc->allocate_string( m_detector_name.c_str() );
    node = doc->allocate_node( rapidxml::node_element, name, value );
    base_node->append_node( node );
  }//if( detectorName.size() )
}//void ReferenceLineInfo::serialize( rapidxml::xml_node<char> *parent_node )


void RefLineInput::setShieldingAttFcn()
{
  // Check for generic shielding
  if( !m_shielding_an.empty() && !m_shielding_ad.empty() )
  {
    assert( m_shielding_name.empty() );
    assert( m_shielding_thickness.empty() );
    
    double atomic_number, areal_density;
    if( !(stringstream(m_shielding_an) >> atomic_number) )
      throw runtime_error( "Couldnt convert atomic number string '"
                           + m_shielding_an + "' to a floating point." );
    
    if( !(stringstream(m_shielding_ad) >> areal_density) )
      throw runtime_error( "Couldnt convert areal density string '"
                          + m_shielding_ad + "' to a floating point." );
    
    if( (atomic_number < MassAttenuation::sm_min_xs_atomic_number)
       || (atomic_number > MassAttenuation::sm_max_xs_atomic_number) )
      throw runtime_error( "Invalid atomic value '" + m_shielding_an + "'." );
    
    if( areal_density < 0.0 )
      throw runtime_error( "Invalid areal density value '" + m_shielding_ad + "'." );
    
    areal_density *= (PhysicalUnits::gram / PhysicalUnits::cm2);
    
    m_shielding_att = [atomic_number, areal_density]( float energy ) -> double {
      const double att_coef = GammaInteractionCalc::transmition_coefficient_generic( atomic_number, areal_density, energy );
      return exp( -1.0 * att_coef );
    };
    
    return;
  }//if( !m_shielding_an.empty() && !m_shielding_ad.empty() )
  
  assert( m_shielding_an.empty() );
  assert( m_shielding_ad.empty() );
  
  if( m_shielding_name.empty() || m_shielding_thickness.empty() )
  {
    m_shielding_att = nullptr;
    return;
  }
  
  if( m_shielding_name.empty() )
  {
    assert( m_shielding_thickness.empty() );
    m_shielding_att = nullptr;
    return;
  }//if( m_shielding_name.empty() )
  
  // `m_shielding_name` may be a chemical formula
  const std::shared_ptr<const Material> material
                  = MaterialDB::materialFromNameOrFormula( m_shielding_name, DecayDataBaseServer::database() );
  if( !material )
    throw runtime_error( "No material named '" + m_shielding_name + "' available." );
  const double thickness = PhysicalUnits::stringToDistance( m_shielding_thickness );
  if( thickness < 0.0 )
    throw runtime_error( "Distance '" + m_shielding_thickness + "' is negative." );
  
  m_shielding_att = [material, thickness]( float energy ) -> double {
    const double att_coef = GammaInteractionCalc::transmition_coefficient_material( material.get(), energy, thickness );
    return exp( -1.0 * att_coef );
  };
}//void RefLineInput::setShieldingAttFcn()


bool ReferenceLineInfo::is_custom_source( const std::string &label )
{
  if( !get_custom_nuc_mix(label) && !get_custom_src_lines(label) )
    return false;

  // The names of InterSpec's own sources are also how the other tools ask for them, so these keep their meaning
  string name = label;
  sanitize_label_str( name );
  if( name == "background" )
    return false;

  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
  const SandiaDecay::Nuclide * const nuc = db->nuclide( label );
  const SandiaDecay::Element * const el = db->element( label );
  if( (nuc && SpecUtils::iequals_ascii(nuc->symbol, name)) || (el && SpecUtils::iequals_ascii(el->symbol, name)) )
    return false;

  try
  {
    vector<ReactionGamma::ReactionPhotopeak> gammas;
    const ReactionGamma * const rctn_db = ReactionGammaServer::database();
    string rctn_name = rctn_db ? rctn_db->gammas( label, gammas ) : string();
    sanitize_label_str( rctn_name );
    if( rctn_name == name )
      return false;
  }catch( std::exception & )
  {
    // Not a reaction
  }

  return true;
}//bool is_custom_source( const std::string &label )


std::shared_ptr<ReferenceLineInfo> ReferenceLineInfo::generateRefLineInfo( RefLineInput input,
                                              const ReferenceLinePredef::NucMix * const mix,
                                              const ReferenceLinePredef::CustomSrcLines * const custom_lines )
{
  // The gamma or xray energy below which we wont show lines for.
  //  x-rays for nuclides were limited at above 10 keV, so we'll just impose this
  //  as a lower limit to show to be consistent.
  const float lower_photon_energy = 10.0f;
  
  auto answer_ptr = make_shared<ReferenceLineInfo>();
  ReferenceLineInfo &answer = *answer_ptr;
  
  
  // We want to set the final _modified_ version of input to the answer, before
  // returning, so we'll just use a helper for this.
  //on_scope_exit on_exit( [&answer_ptr, &input](){
  //  answer_ptr->m_input = input;
  //  answer_ptr->lineColor = input.m_color;
  //  } );
  answer_ptr->m_input = input;
  
  if( input.m_input_txt.empty() )
  {
    answer.m_validity = ReferenceLineInfo::InputValidity::Blank; //Should already be this value, but being explicit
    
    return answer_ptr;
  }
  
  const SandiaDecay::SandiaDecayDataBase *db = DecayDataBaseServer::database();
  
  //Inputs like "Fission U233 Fast, 1d buildup" will result in a valid nuclide of U233,
  //  so check for fission or reaction, and if so null-out nuclide
  const bool maybe_fission_rct = (SpecUtils::icontains(input.m_input_txt, "Fission")
                                  || SpecUtils::icontains(input.m_input_txt, "("));
  
  
  // The name of a custom source may have a nuclide, "background", etc. in it (e.g., "Ra226 ore")
  const bool is_custom_src = (mix || custom_lines || is_custom_source( input.m_input_txt ));
  
  double age = 0.0;
  const SandiaDecay::Nuclide * const nuc = (maybe_fission_rct || is_custom_src)
                                                             ? nullptr
                                                             : db->nuclide( input.m_input_txt );
  
  if( nuc )
  {
    input.m_input_txt = nuc->symbol;
    input.m_promptLinesOnly = (input.m_promptLinesOnly && nuc->canObtainPromptEquilibrium());
    
    answer.m_nuclide = nuc;
    
    if( input.m_promptLinesOnly )
    {
      age = 5.0*nuc->promptEquilibriumHalfLife();
      input.m_age = PhysicalUnitsLocalized::printToBestTimeUnits(age, 2);
    }else if( input.m_age == "" )
    {
      age = PeakDef::defaultDecayTime( nuc, &input.m_age );
    }else if( nuc->isStable() )
    {
      // age = 0;
      input.m_age = "";
      answer.m_input_warnings.push_back( nuc->symbol + " is a stable isotope." );
      answer.m_validity = ReferenceLineInfo::InputValidity::InvalidSource;
      answer_ptr->m_input = input;
      
      return answer_ptr;
    }else
    {
      try
      {
        age = PhysicalUnitsLocalized::stringToTimeDurationPossibleHalfLife( input.m_age, nuc->halfLife );
      }catch( std::exception & )
      {
        answer.m_input_warnings.push_back( "Invalid nuclide age input." );
        answer.m_validity = ReferenceLineInfo::InputValidity::InvalidAge;
        
        answer_ptr->m_input = input;
        
        return answer_ptr;
      }//try /catch to get the age
      
      if( age > 100.0 * nuc->halfLife || age < 0.0 )
      {
        const string old_age_str = input.m_age;
        age = PeakDef::defaultDecayTime( nuc, &input.m_age );
        answer.m_input_warnings.push_back( "Changed age to a more reasonable value for "
                                          + nuc->symbol + " from '" + old_age_str + "' to " + input.m_age );
      }
    }//if( prompt only ) / else
  }//if( nuc )
  
  
  const bool check_element = (!nuc && !is_custom_src
                              && (input.m_input_txt.find_first_of( "0123456789" ) == string::npos));
  const SandiaDecay::Element * el = check_element ? db->element( input.m_input_txt ) : nullptr;
  if( !el && check_element
     && (SpecUtils::icontains(input.m_input_txt, "xray") || SpecUtils::icontains(input.m_input_txt, "x-ray")) )
  {
    string elstr = input.m_input_txt;
    size_t pos = SpecUtils::ifind_substr_ascii( elstr, "xray");
    if( pos == string::npos )
      pos = SpecUtils::ifind_substr_ascii( elstr, "x-ray");
    if( pos != string::npos )
      elstr = elstr.substr(0,pos);
    SpecUtils::ireplace_all( elstr, "-_\t ,", "" );
    el = db->element( elstr );
  }//
  
  if( el && el->xrays.empty() )
  {
    // The decay data deliberately carries no fluorescence x-rays below 10 keV - so many elements dont have any lines
    answer.m_validity = ReferenceLineInfo::InputValidity::InvalidSource;
    answer.m_input_warnings.push_back( el->symbol + " has no fluorescence x-rays in the data; only"
                                       " x-rays at or above 10 keV are included, and " + el->symbol
                                       + "'s are all below that." );
    answer_ptr->m_input = input;

    return answer_ptr;
  }//if( el && el->xrays.empty() )

  if( el )
  {
    input.m_input_txt = el->symbol;
    input.m_age = ""; //JIC
    input.m_showXrays = true;
    
    answer.m_element = el;
  }//if( !nuc )
  
  
  string reaction_txt; //CSV list of reactions - I think for our context, only ever a single reaction
  vector<ReactionGamma::ReactionPhotopeak> rctn_gammas;
  if( !nuc && !el && !is_custom_src )
  {
    const size_t open_paren = input.m_input_txt.find( "(" );
    const size_t close_paren = (open_paren == string::npos) ? string::npos
    : input.m_input_txt.find( ")", open_paren );
    
    if( close_paren != string::npos )
    {
      try
      {
        const ReactionGamma *rctnDb = ReactionGammaServer::database();
        if( rctnDb )
        {
          reaction_txt = rctnDb->gammas( input.m_input_txt, rctn_gammas );
          SpecUtils::ireplace_all( reaction_txt, "'", "" );
          
          // We will fill in answer.m_reactions later on.
          
          // Note: we are-not setting the input to the reaction_txt, as we dont need to bother
          //       the user that the underlying data is for the isotopics of the element, and also
          //       we dont want to change the user input, because we want to keep contributions
          //       normalized to natural abundance.
          //input.m_input_txt = reaction_txt;
          
          input.m_age = "";
          input.m_showGammas = true;
        }
      }catch( std::exception &e )
      {
        // Not a reaction
      }//try / catch
    }//if( (open_paren != string::npos) && (close_paren != string::npos) )
  }//if( !nuc && !el )
  
  
  vector<OtherRefLine> otherRefLinesToShow;
  const bool is_background = (nuc || el || !rctn_gammas.empty() || is_custom_src)
                               ? false
                               : SpecUtils::icontains( input.m_input_txt, "background" );
  if( is_background )
  {
    input.m_input_txt = "background";
    
    for( const OtherRefLine &bl : getBackgroundRefLines() )
    {
      const bool isXray = (std::get<3>(bl) == OtherRefLineType::BackgroundXRay);
      if( (isXray && input.m_showXrays) || (!isXray && input.m_showGammas) )
        otherRefLinesToShow.push_back( bl );
    }//for( const BackgroundLine &bl : getBackgroundRefLines() )
    
    input.m_age = "";
  }//if( is_background )
  
  bool is_custom_energy = false;
  if( !nuc && !el && rctn_gammas.empty() && !is_background && !is_custom_src )
  {
    try
    {
      const auto lineType = OtherRefLineType::OtherBackground;
      const float energy = static_cast<float>(PhysicalUnits::stringToEnergy( input.m_input_txt ));
      
      //BackgroundLine<Energy, RelBranchRatio, "Symbol", OtherRefLineType, "Description">
      OtherRefLine line{energy, 1.0f, "", lineType, input.m_input_txt};
      otherRefLinesToShow.push_back( line );
      
      if( input.m_showEscapes && (energy > 1022.0) )
      {
        const float se_energy = static_cast<float>( energy - 510.9989 );
        const float de_energy = static_cast<float>( energy - 2.0*510.9989 );
        const float se_rel_amp = static_cast<float>( ns_single_escape_sf(energy) );
        const float de_rel_amp = static_cast<float>( ns_double_escape_sf(energy) );
        
        OtherRefLine se_line{ se_energy, se_rel_amp, "", lineType, "Generic HPGe S.E. fraction" };
        OtherRefLine de_line{ de_energy, de_rel_amp, "", lineType, "Generic HPGe D.E. fraction" };
        
        otherRefLinesToShow.push_back( se_line );
        otherRefLinesToShow.push_back( de_line );
      }//if( input.m_showEscapes && (energy > 1022.0) )
      
      is_custom_energy = true;
      input.m_age = "";
    }catch( std::exception & )
    {
    }
  }//if( !nuc && !el && rctnGammas.empty() )
  
  const ReferenceLinePredef::NucMix *nuc_mix = nullptr;
  const ReferenceLinePredef::CustomSrcLines *src_lines = nullptr;
  if( !nuc && !el && rctn_gammas.empty() && !is_background && !is_custom_energy )
  {
    nuc_mix = (mix || custom_lines) ? mix : get_custom_nuc_mix( input.m_input_txt );
    if( nuc_mix )
    {
      if( input.m_age == "" )
      {
        input.m_age = nuc_mix->m_default_age_str;
        age = nuc_mix->m_default_age;
      }else
      {
        try
        {
          age = PhysicalUnitsLocalized::stringToTimeDuration( input.m_age );
        }catch( std::exception & )
        {
          answer.m_input_warnings.push_back( "Invalid age input." );
          answer.m_validity = ReferenceLineInfo::InputValidity::InvalidAge;
          answer_ptr->m_input = input;
          return answer_ptr;
        }//try /catch to get the age
        
        if( age < 0.0 )
        {
          const string old_age_str = input.m_age;
          input.m_age = nuc_mix->m_default_age_str;
          age = nuc_mix->m_default_age;
          answer.m_input_warnings.push_back( "Changed age from '" + old_age_str + "', which is negative, to '"
                                            + (input.m_age.empty() ? string("0 s") : input.m_age) + "'." );
        }//if( age < 0.0 )
      }//if( input.m_age == "" ) / else
    }//if( nuc_mix )
    
    if( !nuc_mix )
    {
      src_lines = custom_lines ? custom_lines : get_custom_src_lines( input.m_input_txt );
      if( src_lines )
      {
        age = 0.0;
        input.m_age = "";
      }
    }//if( !nuc_mix )
  }//if( not anything else so far )
  
  
  // Check if Fission product spectrum, and if so, parse out all the information.
  bool fission_src = false;
  bool sf_parent_lines_added = false;  //true once a spontaneous-fission parent nuclide's lines are added
  FissionType fission_type = FissionType::Thermal;
  const SandiaDecay::Nuclide *fission_nuclide = nullptr;
  double fission_buildup_time = 0.0;
  if( !nuc && !el && rctn_gammas.empty() && !is_background && !is_custom_energy && !nuc_mix && !src_lines
     && SpecUtils::icontains( input.m_input_txt, "Fission" ) )
  {
    if( !parse_fission_source_text( input.m_input_txt, fission_nuclide, fission_type, fission_buildup_time ) )
    {
      fission_nuclide = nullptr;
      answer.m_input_warnings.push_back( "Could not interpret fission source; expected input like"
                                         " 'Fission U235 Thermal, 1d buildup' or 'Cf252 + Spontaneous Fission'." );
    }else if( fission_type == FissionType::Spontaneous )
    {
      fission_buildup_time = 0.0;
      input.m_input_txt = fission_nuclide->symbol + " + Spontaneous Fission";
    }else if( fission_buildup_time <= 0.0 )
    {
      cerr << "Failed to interpret buildup time in '" << input.m_input_txt << "', - using 1 day." << endl;

      fission_buildup_time = 24*3600*PhysicalUnits::second;
      input.m_input_txt = "Fission " + fission_nuclide->symbol + " ";
      switch( fission_type )
      {
        case FissionType::Thermal:     input.m_input_txt += "Thermal"; break;
        case FissionType::FourteenMeV: input.m_input_txt += "14 MeV";  break;
        case FissionType::Fast:        input.m_input_txt += "Fast";    break;
        case FissionType::Spontaneous: input.m_input_txt += "Spontaneous"; break;
      }//switch( fission_type )

      input.m_input_txt += " 1d buildup";
      answer.m_input_warnings.push_back( "Could not interpret buildup time; using 1 day." );
    }//if( !parse ) / else if( spontaneous ) / else if( no buildup )

    if( fission_nuclide )
    {
      // We'll do a quick check that we have fission data file for this nuclide - we could still run
      //  into problems later.
      std::lock_guard<std::mutex> lock( sm_nuc_mix_mutex );
        
      if( sm_fission_products )
      {
        for( size_t i = 0; !fission_src && (i < sm_fission_products->size()); ++i )
          fission_src = (fission_nuclide == (*sm_fission_products)[i].nuclide);
      }//if( sm_fission_products )
      
      if( input.m_age == "" )
      {
        input.m_age = "1 day";
        age = 24.0*3600.0*PhysicalUnits::second;
      }else
      {
        try
        {
          age = PhysicalUnitsLocalized::stringToTimeDuration( input.m_age );
        }catch( std::exception & )
        {
          answer.m_input_warnings.push_back( "Invalid age input." );
          answer.m_validity = ReferenceLineInfo::InputValidity::InvalidAge;
          answer_ptr->m_input = input;
          return answer_ptr;
        }//try /catch to get the age
        
        if( age < 0.0 )
        {
          answer.m_input_warnings.push_back( "Changed age from '" + input.m_age + "', which is negative, to '1 day'." );
          input.m_age = "1 day";
          age = 24.0*3600.0*PhysicalUnits::second;
        }//if( age < 0.0 )
      }//if( input.m_age == "" ) / else
    }//if( fission_nuclide )
  }//if( not anything else so far - so try fission products )
  
  
  // If we couldnt identify the source, set error and return
  if( !nuc && !el && rctn_gammas.empty() && !is_background && !is_custom_energy && !nuc_mix && !src_lines && !fission_src )
  {
    answer.m_validity = ReferenceLineInfo::InputValidity::InvalidSource;
    answer.m_input_warnings.push_back( "'" + input.m_input_txt + "' is not a valid isotope, element, reaction, or energy." );
    
    answer_ptr->m_input = input;
    
    return answer_ptr;
  }//if( we couldnt match input text to a source )
  
  answer_ptr->m_validity = ReferenceLineInfo::InputValidity::Valid;
  answer_ptr->m_input = input;
  
  
  if( nuc )
    answer.m_source_type = ReferenceLineInfo::SourceType::Nuclide;
  else if( el )
    answer.m_source_type = ReferenceLineInfo::SourceType::FluorescenceXray;
  else if( !rctn_gammas.empty() )
    answer.m_source_type = ReferenceLineInfo::SourceType::Reaction;
  else if( is_background )
    answer.m_source_type = ReferenceLineInfo::SourceType::Background;
  else if( is_custom_energy )
    answer.m_source_type = ReferenceLineInfo::SourceType::CustomEnergy;
  else if( nuc_mix )
    answer.m_source_type = ReferenceLineInfo::SourceType::NuclideMixture;
  else if( src_lines )
    answer.m_source_type = ReferenceLineInfo::SourceType::OneOffSrcLines;
  else if( fission_src )
    answer.m_source_type = ReferenceLineInfo::SourceType::FissionRefLines;
  else
    answer.m_source_type = ReferenceLineInfo::SourceType::None;
  
  bool use_particle[SandiaDecay::ProductType::XrayParticle + 1] = {false};
  
  // We'll loop + switch over SandiaDecay::ProductType so we'll at least get
  //  a compiler warning if SandiaDecay::ProductType changes.
  for( auto type = SandiaDecay::ProductType(0);
      type <= SandiaDecay::ProductType::XrayParticle;
      type = SandiaDecay::ProductType(type+1) )
  {
    switch( type )
    {
      case SandiaDecay::ProductType::BetaParticle:
        use_particle[type] = input.m_showBetas;
        break;
        
      case SandiaDecay::ProductType::GammaParticle:
        use_particle[type] = (input.m_showGammas || input.m_showCascades || input.m_showEscapes);
        break;
        
      case SandiaDecay::ProductType::AlphaParticle:
        use_particle[type] = input.m_showAlphas;
        break;
        
      case SandiaDecay::ProductType::PositronParticle:
        use_particle[type] = input.m_showGammas;
        break;
        
      case SandiaDecay::ProductType::CaptureElectronParticle:
        break;
        
      case SandiaDecay::ProductType::XrayParticle:
        use_particle[type] = (el || input.m_showXrays);
        break;
    }//switch(type)
  }//for( loop over SandiaDecay::ProductType )
  
  
  vector<ReferenceLineInfo::RefLine> lines;

  /** The `m_decay_intensity` value returned are normalized to 1 bq of the parent nuclide, at the specified age.

   True-coincidence (cascade) summing is handled separately, after all lines are built, by the
   analytic CeeLo engine (see below) - which understands gamma-gamma, gamma-xray, and xray-xray
   coincidences, plus summing-out.  Here we only flag whether the nuclide has *any* coincidences,
   so the GUI knows whether to offer the cascade-sum option.
   */
  auto make_nuc_lines = [use_particle,lower_photon_energy]( const SandiaDecay::Nuclide *nuc, double age, const RefLineInput &input )
              -> pair<vector<ReferenceLineInfo::RefLine>,bool> {


    vector<ReferenceLineInfo::RefLine> nuc_lines;
    bool has_coincidences = false;
                
    SandiaDecay::NuclideMixture mixture;
    
    if( input.m_promptLinesOnly )
    {
      age = 0.0;
      mixture.addNuclideInPromptEquilibrium( nuc, 1.0E-3 * SandiaDecay::curie );
    } else
    {
      mixture.addNuclideByActivity( nuc, 1.0E-3 * SandiaDecay::curie );
    }//if( we want prompt only ) / else
    
    
    const vector<SandiaDecay::NuclideActivityPair> activities = mixture.activity( age );
    
    // The same x-ray energies show up on several transitions: a parent's branches to each isomer of
    //  one daughter each carry that daughter element's lines, and chain members feeding the same
    //  element repeat them too.  Rather than one reference line per transition, we take the
    //  per-energy totals from NuclideMixture::xrays(...), and attach each total to the first
    //  transition (below) that emits that energy.
    vector<SandiaDecay::EnergyRatePair> xrays = use_particle[SandiaDecay::ProductType::XrayParticle]
                                                ? mixture.xrays( age )
                                                : vector<SandiaDecay::EnergyRatePair>{};
    
    const double parent_activity = nuc ? mixture.activity( age, nuc ) : 0.0;
    
    // We will accumulate positrons as a single line, and just assign the transition
    //  as the first one we run into
    //  TODO: should make sure the first transition we run into is the heaviest one.
    ReferenceLineInfo::RefLine positron_line;
    positron_line.m_energy = 510.9989 * PhysicalUnits::keV;
    positron_line.m_decay_intensity = 0.0;
    positron_line.m_parent_nuclide = nuc;
    positron_line.m_particle_type = ReferenceLineInfo::RefLine::Particle::Gamma;
    positron_line.m_source_type = ReferenceLineInfo::RefLine::RefGammaType::Annihilation;
    
    
    for( const SandiaDecay::NuclideActivityPair &nap : activities )
    {
      const SandiaDecay::Nuclide *nuclide = nap.nuclide;
      const double activity = nap.activity;
      
      for( const SandiaDecay::Transition *transition : nuclide->decaysToChildren )
      {
        for( const SandiaDecay::RadParticle &particle : transition->products )
        {
          assert( particle.type <= SandiaDecay::ProductType::XrayParticle );

          // Whether the "Cascade Sums" option is offered at all.  Checked before any
          //  of the skips below, and for x-rays as well as gammas: the summing engine
          //  handles gamma-xray and xray-xray coincidences, so an electron-capture
          //  emitter whose coincidences all involve x-rays still qualifies.
          if( !has_coincidences && !particle.coincidences.empty()
             && ((particle.type == SandiaDecay::GammaParticle)
                 || (particle.type == SandiaDecay::XrayParticle)) )
            has_coincidences = true;

          // A positron's annihilation photons come with the transition's gammas (e.g., Na-22's
          //  511 + 1274.5 keV), which the summing engine pairs, but SandiaDecay lists no
          //  coincidences for them, so the check above misses them.
          if( !has_coincidences && (particle.type == SandiaDecay::PositronParticle) )
          {
            for( const SandiaDecay::RadParticle &other : transition->products )
              has_coincidences = has_coincidences || (other.type == SandiaDecay::GammaParticle);
          }

          if( !use_particle[particle.type] )
            continue;
          
          if( ((particle.type == SandiaDecay::GammaParticle)
               || (particle.type == SandiaDecay::XrayParticle))
             && (particle.energy < lower_photon_energy) )
          {
            continue;
          }
          
          if( particle.type == SandiaDecay::PositronParticle )
          {
            if( !positron_line.m_transition )
              positron_line.m_transition = transition;
            
            const double br = activity * particle.intensity
            * transition->branchRatio / parent_activity;
            
            positron_line.m_decay_intensity += 2.0 * br;
            
            continue;
          }//if( particle.type == SandiaDecay::PositronParticle )
          
          
          ReferenceLineInfo::RefLine line;
          line.m_parent_nuclide = nuc;
          line.m_energy = particle.energy;
          line.m_transition = transition;
          
          if( particle.type == SandiaDecay::XrayParticle )
          {
            size_t index = 0;
            for( ; index < xrays.size(); ++index )
            {
              if( fabs( xrays[index].energy - particle.energy ) < 1.0E-6 )
                break;
            }
            
            if( index < xrays.size() )
            {
              line.m_decay_intensity = xrays[index].numPerSecond / parent_activity;
              line.m_particle_type = ReferenceLineInfo::RefLine::Particle::Xray;
              line.m_source_type = ReferenceLineInfo::RefLine::RefGammaType::Normal;
              
              nuc_lines.push_back( line );
              
              // This energy's total is now on a line; erase it so later transitions emitting the
              //  same energy dont add it again.
              xrays.erase( begin( xrays ) + index );
            } else
            {
              // This energy's total is already on a line from an earlier transition.
            }
            
            continue;
          }//if( particle.type == SandiaDecay::XrayParticle )
          
          
          const double br = activity * particle.intensity * transition->branchRatio / parent_activity;

          line.m_decay_intensity = br;
          line.m_source_type = ReferenceLineInfo::RefLine::RefGammaType::Normal;
          
          switch( particle.type )
          {
            case SandiaDecay::ProductType::BetaParticle:
              line.m_particle_type = ReferenceLineInfo::RefLine::Particle::Beta;
              break;
              
            case SandiaDecay::ProductType::GammaParticle:
              line.m_particle_type = ReferenceLineInfo::RefLine::Particle::Gamma;
              break;
              
            case SandiaDecay::ProductType::AlphaParticle:
              line.m_particle_type = ReferenceLineInfo::RefLine::Particle::Alpha;
              break;
              
            case SandiaDecay::ProductType::PositronParticle:
            case SandiaDecay::ProductType::CaptureElectronParticle:
            case SandiaDecay::ProductType::XrayParticle:
              assert( 0 );
              continue;
              break;
          }//switch( particle.type )
          
          if( input.m_showEscapes
             && (particle.type == SandiaDecay::GammaParticle)
             && (line.m_energy > 1022.0) && (br > 0.0) )
          {
            ReferenceLineInfo::RefLine se_line = line;
            ReferenceLineInfo::RefLine de_line = line;
            
            se_line.m_energy -= (510.9989 * PhysicalUnits::keV);
            de_line.m_energy -= (2.0 * 510.9989 * PhysicalUnits::keV);
            se_line.m_decay_intensity = br * ns_single_escape_sf( line.m_energy );
            de_line.m_decay_intensity = br * ns_double_escape_sf( line.m_energy );
            se_line.m_source_type = ReferenceLineInfo::RefLine::RefGammaType::SingleEscape;
            de_line.m_source_type = ReferenceLineInfo::RefLine::RefGammaType::DoubleEscape;
            
            char descTxt[128] = { '\0' };
            snprintf( descTxt, sizeof(descTxt), "S.E. of %.1f keV (generic HPGe eff.)", line.m_energy );
            se_line.m_decaystr = descTxt + ((se_line.m_decaystr.empty() ? "" : " ") + se_line.m_decaystr );
            
            snprintf( descTxt, sizeof(descTxt), "D.E. of %.1f keV (generic HPGe eff.)", line.m_energy );
            de_line.m_decaystr = descTxt + ((de_line.m_decaystr.empty() ? "" : " ") + de_line.m_decaystr );
            
            nuc_lines.push_back( se_line );
            nuc_lines.push_back( de_line );
          }//if( input.m_showEscapes && (particle.type == SandiaDecay::GammaParticle) )
          
          
          // If type is GammaParticle, we could be here if user selected to show cascade, but
          //  not actual gammas, so we need to check for this, and if so not add this gamma
          //  in to be shown
          if( (particle.type == SandiaDecay::GammaParticle) && !input.m_showGammas )
            continue;
          
          nuc_lines.push_back( line );
        }//for( const SandiaDecay::RadParticle &particle : transition->products )
      }//for( const SandiaDecay::Transition *transition : nuclide->decaysToChildren )
    }//for( const SandiaDecay::NuclideActivityPair &nap : activities )
    
    if( positron_line.m_decay_intensity > 0.0 )
      nuc_lines.push_back( positron_line );

    return { nuc_lines, has_coincidences };
  };//make_nuc_lines lambda

  if( nuc )
  {
    pair<vector<ReferenceLineInfo::RefLine>,bool> nuc_line_info = make_nuc_lines( nuc, age, input );

    lines = std::move( nuc_line_info.first );
    answer.m_has_coincidences = nuc_line_info.second;
  }//if( nuc )
  
  
  if( nuc_mix )
  {
    answer.m_nuc_mix = nuc_mix;
    
    for( const ReferenceLinePredef::NucMixComp &comp : nuc_mix->m_components )
    {
      assert( comp.m_nuclide );
      const double nuc_age = std::max( 0.0, age - comp.m_age_offset ); //Make sure age is at least zero
      pair<vector<ReferenceLineInfo::RefLine>,bool> nuc_line_info
                                = make_nuc_lines( comp.m_nuclide, nuc_age, input );

      vector<ReferenceLineInfo::RefLine> &these_lines = nuc_line_info.first;

      // Correct BR of line to account for fraction of parent nuclide
      //
      // The `m_decay_intensity` value returned are normalized to 1 bq of the parent nuclide, at
      //  the specified age, so if we are having fixed activity fraction, we just need to multiply
      //  by the activity fractions specified.  But otherwise, we need to figure out the parent
      //  nuclides activity at the time being used, and then multiply by that.
      double correction_factor = comp.m_rel_act;
      if( !nuc_mix->m_fixed_act_fractions )
      {
        // `NucMixComp::m_rel_act` is for age=0 in this case
        correction_factor *= exp( -age * comp.m_nuclide->decayConstant() );
      }//if( nuc_mix->m_fixed_act_fractions )
      
      //cout << "For " << nuc_mix->m_name << ", the rel act. of " << comp.m_nuclide->symbol
      //     << " is " << correction_factor << " at age " << PhysicalUnits::printToBestTimeUnits(age)
      //     << " (m_rel_act=" << comp.m_rel_act
      //     << ", m_fixed_act_fractions=" << (nuc_mix->m_fixed_act_fractions ? "yes" : "no") << ")"
      //     << endl;
      
      for( ReferenceLineInfo::RefLine &this_line : these_lines )
        this_line.m_decay_intensity *= correction_factor;

      if( !comp.m_color.isDefault() )
      {
        for( ReferenceLineInfo::RefLine &this_line : these_lines )
          this_line.m_color = comp.m_color;
      }

      lines.insert( end(lines), begin(these_lines), end(these_lines) );

      //combine 511 lines
      //positron_line.m_energy = 510.9989 * PhysicalUnits::keV;
      //positron_line.m_parent_nuclide = nuc;
      //positron_line.m_particle_type = ReferenceLineInfo::RefLine::Particle::Gamma;
      //positron_line.m_source_type = ReferenceLineInfo::RefLine::RefGammaType::Annihilation;

      answer.m_has_coincidences |= nuc_line_info.second;
    }//for( const NucMixComp &comp : nuc_mix->m_components )
      
    // We will limit the total number of gammas/x-rays, according to intensity
    // 1250 is arbitrarily chosen, but its hard to imagine more than this being relevant.
    //  In principle, we would like to do this after combining similar energies, but maybe
    //  this is fine for this kinda rare use case.
    // Pu mixtures will have like 5000 lines.
    const size_t max_num_gamma_lines = 1250;
    if( lines.size() > max_num_gamma_lines )
    {
      std::sort( begin(lines), end(lines), []( const ReferenceLineInfo::RefLine &lhs,
                                              const ReferenceLineInfo::RefLine &rhs ) -> bool {
        return lhs.m_decay_intensity > rhs.m_decay_intensity;
      } );
      
      // cout << "Erasing " << (lines.size() - max_num_gamma_lines) << " lines, starting with amp: "
      //  << lines[max_num_gamma_lines].m_decay_intensity << endl;
      lines.erase( begin(lines) + max_num_gamma_lines, end(lines) );
    }//if( lines.size() > 1250 )
  }//if( nuc_mix )
  
  if( src_lines )
  {
    answer.m_has_coincidences = false;
    
    for( const ReferenceLinePredef::CustomLine &line : src_lines->m_lines )
    {
      ReferenceLineInfo::RefLine refline;
      refline.m_energy = line.m_energy;
      refline.m_normalized_intensity = line.m_branch_ratio / src_lines->m_max_branch_ratio;
      refline.m_particle_sf_applied = 1.0f / src_lines->m_max_branch_ratio;
      refline.m_decaystr = line.m_info;
      refline.m_decay_intensity = line.m_branch_ratio;
      refline.m_parent_nuclide = line.m_nuclide;
      refline.m_transition = line.m_transition;
      refline.m_color = line.m_color;
      refline.m_particle_type = ReferenceLineInfo::RefLine::Particle::Gamma;
      refline.m_source_type = ReferenceLineInfo::RefLine::RefGammaType::Normal;
      refline.m_attenuation_applies = line.m_atten_applies;
      
      lines.push_back( std::move(refline) );
    }//for( const CustomLine &line : src_lines->m_lines )
  }//if( src_lines )
  
  // Update showing cascades based on if there are actually any present
  input.m_showCascades = (answer.m_has_coincidences && input.m_showCascades);
  answer.m_input.m_showCascades = (answer.m_has_coincidences && input.m_showCascades);

  // Random sums are only made for a single nuclide
  input.m_showRandomSums = (nuc && input.m_showRandomSums);
  answer.m_input.m_showRandomSums = input.m_showRandomSums;
  
  
  
  if( el )
  {
    for( const SandiaDecay::EnergyIntensityPair &eip : el->xrays )
    {
      if( eip.energy < lower_photon_energy )
        continue;
      
      ReferenceLineInfo::RefLine line;
      line.m_element = el;
      line.m_energy = eip.energy;
      line.m_decay_intensity = eip.intensity;
      line.m_particle_type = ReferenceLineInfo::RefLine::Particle::Xray;
      line.m_source_type = ReferenceLineInfo::RefLine::RefGammaType::Normal;
      
      lines.push_back( line );
    }//for( const SandiaDecay::EnergyIntensityPair &eip : element->xrays )
  }//if( m_showXrays->isChecked() )
  
  
  if( !rctn_gammas.empty() )
  {
    for( const ReactionGamma::ReactionPhotopeak &eip : rctn_gammas )
    {
      if( eip.reaction )
        answer.m_reactions.insert( eip.reaction );
      
      if( eip.energy < lower_photon_energy )
        continue;
      
      ReferenceLineInfo::RefLine line;
      line.m_reaction = eip.reaction;
      line.m_energy = eip.energy;
      line.m_decay_intensity = eip.abundance;
      line.m_intensity_unknown = !eip.yield_known();
      // (an x-ray of a reaction stays a reaction photon - peaks are assigned to reactions as gammas;
      //  its description says it is an x-ray)
      line.m_particle_type = ReferenceLineInfo::RefLine::Particle::Gamma;
      line.m_source_type = ReferenceLineInfo::RefLine::RefGammaType::Normal;
      line.m_decaystr = reaction_line_description( eip );
      
      lines.push_back( line );
    }//for( const SandiaDecay::EnergyIntensityPair &eip : element->xrays )
  }//if( !rctn_gammas.empty() )
  
  
  if( !otherRefLinesToShow.empty() )
  {
    assert( is_background || is_custom_energy );
    assert( !nuc && !el && rctn_gammas.empty() );
    
    const SandiaDecay::Nuclide *u238 = is_background ? db->nuclide( "U238" ) : nullptr;
    const SandiaDecay::Nuclide *u235 = is_background ? db->nuclide( "U235" ) : nullptr;
    const SandiaDecay::Nuclide *th232 = is_background ? db->nuclide( "Th232" ) : nullptr;
    const SandiaDecay::Nuclide *ra226 = is_background ? db->nuclide( "Ra226" ) : nullptr;
    const SandiaDecay::Nuclide *k40 = is_background ? db->nuclide( "K40" ) : nullptr;
    
    for( const OtherRefLine &bl : otherRefLinesToShow )
    {
      if( std::get<0>( bl ) < lower_photon_energy )
        continue;
      
      ReferenceLineInfo::RefLine line;
      line.m_energy = std::get<0>( bl );
      line.m_decay_intensity = std::get<1>( bl );
      line.m_particle_type = ReferenceLineInfo::RefLine::Particle::Gamma;
      line.m_source_type = ReferenceLineInfo::RefLine::RefGammaType::Normal;
      
      if( !std::get<2>(bl).empty() )
        line.m_decaystr = std::get<2>(bl) + ", ";
      
      switch( std::get<3>( bl ) )
      {
        case OtherRefLineType::U238Series:
          line.m_parent_nuclide = u238;
          line.m_decaystr += "U238 series";
          // TODO: set a color here
          break;
          
        case OtherRefLineType::U235Series:
          line.m_parent_nuclide = u235;
          line.m_decaystr += "U235 series";
          // TODO: set a color here
          break;
          
        case OtherRefLineType::Th232Series:
          line.m_parent_nuclide = th232;
          line.m_decaystr += "Th232 series";
          // TODO: set a color here
          break;
          
        case OtherRefLineType::Ra226Series:
          line.m_parent_nuclide = ra226;
          line.m_decaystr += "U238 (Ra226) series";
          // TODO: set a color here
          break;
          
        case OtherRefLineType::K40Background:
          line.m_parent_nuclide = k40;
          line.m_decaystr += "Primordial";
          // TODO: set a color here
          break;
          
        case OtherRefLineType::BackgroundXRay:
        {
          //std::get<2>( bl ) will be like "Pb xray"
          line.m_decaystr = std::get<2>( bl );
          if( !std::get<4>( bl ).empty() )
            line.m_decaystr += (line.m_decaystr.empty() ? "" : ", ") + std::get<4>( bl );
          line.m_particle_type = ReferenceLineInfo::RefLine::Particle::Xray;
          vector<string> parts;
          SpecUtils::split( parts, std::get<2>( bl ), " " );
          
          // Background x-rays are labeled by the decaying nuclide (ex., "Pb214 x-ray"), but the
          //  x-rays are of the daughter atom (ex., Bi), so find the decay that gives this x-ray.
          const SandiaDecay::Nuclide * const xray_nuc = parts.empty() ? nullptr : db->nuclide( parts[0] );
          for( size_t i = 0; xray_nuc && !line.m_element && (i < xray_nuc->decaysToChildren.size()); ++i )
          {
            const SandiaDecay::Transition * const trans = xray_nuc->decaysToChildren[i];
            if( !trans->child )
              continue;
            
            for( const SandiaDecay::RadParticle &particle : trans->products )
            {
              if( (particle.type == SandiaDecay::ProductType::XrayParticle)
                 && (fabs(particle.energy - line.m_energy) < 0.01) )
              {
                line.m_element = db->element( trans->child->atomicNumber );
                break;
              }
            }//for( loop over decay products )
          }//for( loop over decays of xray_nuc )
          
          // Otherwise label may be an element, like "Pb xray"
          if( !line.m_element && !xray_nuc && !parts.empty() )
            line.m_element = db->element( parts[0] );
          // TODO: set a color here
          break;
        }//case OtherRefLineType::BackgroundXRay:
          
        case OtherRefLineType::OtherBackground:
        case OtherRefLineType::BackgroundReaction:
        {
          const string &nucstr = std::get<2>( bl );
          
          line.m_decaystr = nucstr;
          
          line.m_parent_nuclide = db->nuclide( nucstr );
          
          //A string like "Th232 S.E. 2614 keV" wont return a valid nuclide, so we'll fix this up
          const size_t single_escape_pos = nucstr.find("S.E.");
          const size_t double_escape_pos = nucstr.find("D.E.");
          
          if( !line.m_parent_nuclide )
          {
            const size_t pos = std::min( single_escape_pos, double_escape_pos );
            if( pos != string::npos )
              line.m_parent_nuclide = db->nuclide( nucstr.substr(0,pos) ); // Make like "Th232"
          }//if( !line.m_parent_nuclide )
          
          // The background annihilation line isnt from any one nuclide, so associate it with the
          //  annihilation "reaction", so peaks can be assigned to it.
          if( !line.m_parent_nuclide && is_background && (fabs(line.m_energy - 510.9989) < 0.01) )
          {
            const ReactionGamma * const rctnDb = ReactionGammaServer::database();
            vector<ReactionGamma::ReactionPhotopeak> annih_gammas;
            if( rctnDb )
              rctnDb->gammas( "Annihilation", annih_gammas );
            if( !annih_gammas.empty() )
              line.m_reaction = annih_gammas[0].reaction;
          }//if( background annihilation line )
          
          
          // TODO: try to get reaction if didnt get nuclide - also, nuclide list may be CSV, could split that
          //const ReactionGamma *rctnDb = ReactionGammaServer::database();
          //if( rctnDb )
          //{
          //  rctnDb->gammas( input.m_input_txt, rctn_gammas );
          //...
          //}
          
          if( !std::get<4>( bl ).empty() )
            line.m_decaystr += (line.m_decaystr.empty() ? "" : ", ") + std::get<4>( bl );
          
          // TODO: We should probably do a little better than string matching to define as a single/double escape peak.
          if( single_escape_pos != string::npos )
          {
            line.m_source_type = ReferenceLineInfo::RefLine::RefGammaType::SingleEscape;
          }else if( double_escape_pos != string::npos )
          {
            line.m_source_type = ReferenceLineInfo::RefLine::RefGammaType::DoubleEscape;
          }
          
          // TODO: set a color here
          break;
        }
      }//switch( get<3>(*bl) )
      
      lines.push_back( line );
    }//for( otherRefLinesToShow )
  }//if( !otherRefLinesToShow.empty() )
  
  
  assert( !fission_src || ((!fission_src) == (!fission_nuclide)) );
  if( fission_src && fission_nuclide )
  {
    try
    {
      const bool spontaneous_fission = (fission_type == FissionType::Spontaneous);
      const shared_ptr<const vector<FissionLine>> fission_lines
               = fission_photons( fission_nuclide, fission_type, fission_buildup_time, age );
      
      assert( fission_lines );
      if( !fission_lines )
        throw logic_error( "Unexpected nullptr from fission_photons." );
      
      // For neutron-induced fission reference lines normalize to strongest fission line before later display scaling.
      double fission_line_sf = 0.0;
      if( spontaneous_fission )
      {
        fission_line_sf = 1.0;
      }else
      {
        for( const FissionLine &info : *fission_lines )
          fission_line_sf = std::max( fission_line_sf, info.relative_amplitude );
        assert( !IsNan(fission_line_sf) && !IsInf(fission_line_sf) && (fission_line_sf > 0.0) );
        if( IsNan(fission_line_sf) || IsInf(fission_line_sf) || (fission_line_sf <= 0.0) )
          fission_line_sf = 1.0; //good luck
      }
      
      for( const FissionLine &info : *fission_lines )
      {
        assert( !IsNan(info.energy) && !IsInf(info.energy) );
        assert( !IsNan(info.relative_amplitude) && !IsInf(info.relative_amplitude) );
        if( IsNan(info.relative_amplitude) || IsInf(info.relative_amplitude)
           || (info.relative_amplitude <= 0.0) )
          continue;
        
        ReferenceLineInfo::RefLine line;
        line.m_energy = info.energy;
        line.m_decay_intensity = spontaneous_fission
                                 ? info.relative_amplitude
                                 : (info.relative_amplitude / fission_line_sf);
        line.m_parent_nuclide = info.parent;
        line.m_transition = info.transition;
        
        switch( info.particle_type )
        {
          case SandiaDecay::ProductType::GammaParticle:
            line.m_particle_type = ReferenceLineInfo::RefLine::Particle::Gamma;
            line.m_source_type = ReferenceLineInfo::RefLine::RefGammaType::Normal;
            break;
            
          case SandiaDecay::ProductType::XrayParticle:
            line.m_particle_type = ReferenceLineInfo::RefLine::Particle::Xray;
            line.m_source_type = ReferenceLineInfo::RefLine::RefGammaType::Normal;
            break;
            
          case SandiaDecay::ProductType::PositronParticle:
            line.m_particle_type = ReferenceLineInfo::RefLine::Particle::Gamma;
            line.m_source_type = ReferenceLineInfo::RefLine::RefGammaType::Annihilation;
            break;
            
          case SandiaDecay::ProductType::BetaParticle:
          case SandiaDecay::ProductType::AlphaParticle:
          case SandiaDecay::ProductType::CaptureElectronParticle:
            assert( 0 );
            continue;
        }//switch( info.particle_type )
        
        lines.push_back( std::move(line) );
      }//for( const FissionLine &info : *fission_lines )
      
      if( spontaneous_fission )
      {
        // Add parent Cf252 and progeny lines, normalized consistently by source age.
        pair<vector<ReferenceLineInfo::RefLine>,bool> nuc_line_info
                                                                = make_nuc_lines( fission_nuclide, age, input );

        vector<ReferenceLineInfo::RefLine> nuc_lines = std::move( nuc_line_info.first );
        lines.insert( end(lines), begin(nuc_lines), end(nuc_lines) );

        answer.m_has_coincidences = answer.m_has_coincidences || nuc_line_info.second;
        sf_parent_lines_added = true;
      }else
      {
        // At least for the moment, we'll avoid trying to deal with coincidences.
        answer.m_has_coincidences = false;
      }
    }catch( std::exception &e )
    {
      answer.m_input_warnings.push_back( "Error computing fission products: " + std::string(e.what()) );
      answer.m_validity = ReferenceLineInfo::InputValidity::InvalidSource;
      return answer_ptr;
    }//try / catch to
    
  }//if( fission_src )
  
  // ===== True-coincidence (cascade) summing =====
  //  Corrects real photopeak amplitudes (summing-out shrinks a line, summing-in
  //  grows it) and adds pure sum peaks, using the analytic CeeLo engine.  Only
  //  applies to nuclide / nuclide-mixture / spontaneous-fission-parent sources.
  //  When active, photon amplitudes switch to an absolute (solid-angle-included)
  //  per-decay basis so real lines and sum peaks share one scale.
  std::map<std::pair<const SandiaDecay::Nuclide *,long long>,double> cnet_map;   //summing-OUT survival factor per real line
  std::map<std::pair<const SandiaDecay::Nuclide *,long long>,double> sum_in_map; //absolute summing-IN gain folded onto a real line
  const bool do_summing = input.m_do_cascade_summing && input.m_summing_fep_eff
                          && (nuc || nuc_mix || sf_parent_lines_added);
  auto photon_energy_key = []( const double e ) -> long long {
    return static_cast<long long>( std::llround( e * 10.0 ) );
  };
  if( do_summing )
  {
    // (nuclide, age, activity-fraction weight)
    vector<tuple<const SandiaDecay::Nuclide*,double,double>> nuc_ages;
    if( nuc )
      nuc_ages.emplace_back( nuc, age, 1.0 );
    if( sf_parent_lines_added && fission_nuclide )
      nuc_ages.emplace_back( fission_nuclide, age, 1.0 );
    if( nuc_mix )
    {
      for( const ReferenceLinePredef::NucMixComp &comp : nuc_mix->m_components )
      {
        if( !comp.m_nuclide )
          continue;
        const double nuc_age = std::max( 0.0, age - comp.m_age_offset );
        double comp_weight = comp.m_rel_act;
        if( !nuc_mix->m_fixed_act_fractions )
          comp_weight *= exp( -age * comp.m_nuclide->decayConstant() );
        nuc_ages.emplace_back( comp.m_nuclide, nuc_age, comp_weight );
      }
    }//if( nuc_mix )

    vector<ReferenceLineInfo::RefLine> sum_peaks;
    for( const tuple<const SandiaDecay::Nuclide*,double,double> &na : nuc_ages )
    {
      const SandiaDecay::Nuclide * const cnuc = std::get<0>(na);

      //(energy, per-decay intensity) of this nuclide's displayed photon lines.  A
      //  zero-intensity record (e.g., Pb-214's 181.5 keV) emits nothing, so a sum
      //  landing on it must not be folded into it and drawn under its label.
      vector<pair<double,double>> real_lines;
      for( const ReferenceLineInfo::RefLine &line : lines )
      {
        if( (line.m_parent_nuclide == cnuc)
           && (line.m_decay_intensity > 0.0)
           && (line.m_source_type == ReferenceLineInfo::RefLine::RefGammaType::Normal)
           && ((line.m_particle_type == ReferenceLineInfo::RefLine::Particle::Gamma)
               || (line.m_particle_type == ReferenceLineInfo::RefLine::Particle::Xray)) )
        {
          real_lines.emplace_back( line.m_energy, line.m_decay_intensity );
        }
      }//for( lines )

      compute_cascade_summing_for_nuclide( cnuc, std::get<1>(na), std::get<2>(na),
                                           input, real_lines, cnet_map, sum_in_map, sum_peaks );
    }//for( nuclides )

    lines.insert( end(lines), begin(sum_peaks), end(sum_peaks) );
  }//if( do_summing )


  // Now calc detector response and shielding.  Up to now, the only escape/sum
  //  gammas present are the cascade sum peaks just added above.
  //  For each photon line we compute both the uncorrected amplitude and (when
  //  summing) the net-corrected amplitude; both feed the normalization max so a
  //  shrunk line's uncorrected top stays on-scale for the "lost" shading.
  //A nuclide can emit the same energy from more than one transition, so several
  //  displayed lines can share a summing-map key.  The mapped summing-IN is a
  //  single absolute rate for that energy, so give it to exactly one of them -
  //  the strongest, which is the line the user sees - rather than to each.  (At
  //  one energy the amplitude is proportional to the emission intensity, so the
  //  strongest intensity is the strongest line.)  Only the photon lines the
  //  summing calculation was given are eligible.
  std::map<std::pair<const SandiaDecay::Nuclide *,long long>,const ReferenceLineInfo::RefLine *> fold_target;
  if( do_summing )
  {
    for( const ReferenceLineInfo::RefLine &line : lines )
    {
      if( !line.m_parent_nuclide
         || (line.m_source_type != ReferenceLineInfo::RefLine::RefGammaType::Normal)
         || ((line.m_particle_type != ReferenceLineInfo::RefLine::Particle::Gamma)
             && (line.m_particle_type != ReferenceLineInfo::RefLine::Particle::Xray)) )
        continue;

      const std::pair<const SandiaDecay::Nuclide *,long long> key( line.m_parent_nuclide,
                                                       photon_energy_key(line.m_energy) );
      const ReferenceLineInfo::RefLine * &best = fold_target[key];
      if( !best || (line.m_decay_intensity > best->m_decay_intensity) )
        best = &line;
    }
  }//if( do_summing )

  double max_alpha_br = 0.0, max_beta_br = 0.0, max_photon_br = 0.0;
  for( ReferenceLineInfo::RefLine &line : lines )
  {
    assert( (line.m_source_type == ReferenceLineInfo::RefLine::RefGammaType::Normal)
           || (line.m_source_type == ReferenceLineInfo::RefLine::RefGammaType::Annihilation)
           || (line.m_source_type == ReferenceLineInfo::RefLine::RefGammaType::SingleEscape)
           || (line.m_source_type == ReferenceLineInfo::RefLine::RefGammaType::DoubleEscape)
           || (line.m_source_type == ReferenceLineInfo::RefLine::RefGammaType::CoincidenceSumPeak) );

    switch( line.m_particle_type )
    {
      case ReferenceLineInfo::RefLine::Particle::Alpha:
        max_alpha_br = std::max( max_alpha_br, line.m_decay_intensity );
        line.m_normalized_intensity = line.m_decay_intensity;   //raw; scaled below
        line.m_uncorrected_intensity = line.m_normalized_intensity;
        break;

      case ReferenceLineInfo::RefLine::Particle::Beta:
        max_beta_br = std::max( max_beta_br, line.m_decay_intensity );
        line.m_normalized_intensity = line.m_decay_intensity;   //raw; scaled below
        line.m_uncorrected_intensity = line.m_normalized_intensity;
        break;

      case ReferenceLineInfo::RefLine::Particle::Gamma:
      case ReferenceLineInfo::RefLine::Particle::Xray:
      {
        // Cascade sum peaks carry an absolute per-decay detected gain directly
        //  in m_decay_intensity (efficiency and shielding already folded in).
        if( line.m_source_type == ReferenceLineInfo::RefLine::RefGammaType::CoincidenceSumPeak )
        {
          line.m_normalized_intensity = line.m_decay_intensity;   //raw; scaled below
          line.m_uncorrected_intensity = line.m_normalized_intensity;
          max_photon_br = std::max( max_photon_br, line.m_decay_intensity );
          break;
        }

        double energy = line.m_energy;
        switch( line.m_source_type )
        {
          case ReferenceLineInfo::RefLine::RefGammaType::Normal:
          case ReferenceLineInfo::RefLine::RefGammaType::Annihilation:
            break;

          case ReferenceLineInfo::RefLine::RefGammaType::SingleEscape:
            // TODO: Need to put in S.E. DRF factor here
            energy += 510.998950;
            break;

          case ReferenceLineInfo::RefLine::RefGammaType::DoubleEscape:
            // TODO: Need to put in D.E. DRF factor here
            energy += 2.0*510.998950;
            break;

          case ReferenceLineInfo::RefLine::RefGammaType::CoincidenceSumPeak:
          case ReferenceLineInfo::RefLine::RefGammaType::SumGammaPeak:
            assert( 0 );
            break;
        }//switch( line.m_source_type )

        if( input.m_det_intrinsic_eff && line.m_attenuation_applies )
          line.m_drf_factor = input.m_det_intrinsic_eff( energy );

        if( input.m_shielding_att && line.m_attenuation_applies )
          line.m_shield_atten = input.m_shielding_att( energy );

        // Uncorrected amplitude.  When summing, use absolute FEP efficiency (so
        //  real lines and sum peaks share one solid-angle-consistent scale);
        //  otherwise the legacy intrinsic-efficiency basis.
        double uncorrected;
        if( do_summing && line.m_attenuation_applies )
        {
          const double eps = input.m_summing_fep_eff( energy );
          const double shield = input.m_shielding_att ? input.m_shielding_att( energy ) : 1.0;
          uncorrected = line.m_decay_intensity * eps * shield;
        }else
        {
          uncorrected = line.m_decay_intensity * line.m_drf_factor * line.m_shield_atten;
        }

        // Summing correction: summing-OUT survival (cnet, <=1) applied to the
        //  line's own emission, plus any summing-IN gain folded onto this energy
        //  (a coincidence sum that lands on top of the line makes it taller).
        double cnet = 1.0, sum_in = 0.0;
        if( do_summing && line.m_parent_nuclide
           && (line.m_source_type == ReferenceLineInfo::RefLine::RefGammaType::Normal) )
        {
          const std::pair<const SandiaDecay::Nuclide *,long long> key( line.m_parent_nuclide, photon_energy_key(energy) );
          const auto pos = cnet_map.find( key );
          if( pos != end(cnet_map) )
            cnet = pos->second;
          const std::map<std::pair<const SandiaDecay::Nuclide *,long long>,
                         const ReferenceLineInfo::RefLine *>::const_iterator tgt
                = fold_target.find( key );
          const auto sin = sum_in_map.find( key );
          if( (sin != end(sum_in_map)) && (tgt != end(fold_target)) && (tgt->second == &line) )
            sum_in = sin->second;
        }

        const double corrected = uncorrected * cnet + sum_in;
        line.m_uncorrected_intensity = uncorrected;   //raw; scaled below
        line.m_normalized_intensity = corrected;       //raw; scaled below
        
        // A line of unknown amplitude has no say in the scale of the others; it gets its nominal
        //  height below.
        if( !line.m_intensity_unknown )
          max_photon_br = std::max( max_photon_br, std::max( uncorrected, corrected ) );
        break;
      }
    }//switch( line.m_particle_type )
  }//for( ReferenceLineInfo::RefLine &line : lines )
  
  
  const double alpha_sf = ((max_alpha_br > 0.0) && !IsNan(max_alpha_br)) ? (1.0 / max_alpha_br) : 1.0;
  const double beta_sf = ((max_beta_br > 0.0) && !IsNan(max_beta_br)) ? (1.0 / max_beta_br) : 1.0;
  const double photon_sf = ((max_photon_br > 0.0) && !IsNan(max_photon_br)) ? (1.0 / max_photon_br) : 1.0;
  
  for( ReferenceLineInfo::RefLine &line : lines )
  {
    switch( line.m_particle_type )
    {
      case ReferenceLineInfo::RefLine::Particle::Alpha:
        line.m_particle_sf_applied = alpha_sf;
        line.m_normalized_intensity *= alpha_sf;
        line.m_uncorrected_intensity *= alpha_sf;
        break;

      case ReferenceLineInfo::RefLine::Particle::Beta:
        line.m_particle_sf_applied = beta_sf;
        line.m_normalized_intensity *= beta_sf;
        line.m_uncorrected_intensity *= beta_sf;
        break;

      case ReferenceLineInfo::RefLine::Particle::Gamma:
      case ReferenceLineInfo::RefLine::Particle::Xray:
        // The raw (pre-scale) uncorrected and net-corrected amplitudes were
        //  computed in the loop above; here we just apply the shared photon scale.
        line.m_particle_sf_applied = photon_sf;
        line.m_normalized_intensity *= photon_sf;
        line.m_uncorrected_intensity *= photon_sf;
        
        if( line.m_intensity_unknown )
        {
          line.m_normalized_intensity = ReferenceLineInfo::RefLine::sm_unknown_intensity_height;
          line.m_uncorrected_intensity = line.m_normalized_intensity;
        }
        break;
    }//switch( line.m_particle_type )
    
    // We wont filter out lines smaller than wanted here
    if( (line.m_transition || is_background)
       && (line.m_normalized_intensity <= input.m_lower_br_cutt_off
           || IsInf( line.m_normalized_intensity )
           || IsNan( line.m_normalized_intensity )) )
    {
      continue;
    }
    
    
    // Now lets fill out line.m_decaystr
    if( line.m_reaction )
    {
      // The description of a reaction line was made with the line (see reaction_line_description)
    }else if( line.m_decaystr.empty() )
    {
      if( line.m_transition )
      {
        if( line.m_transition->parent )
          line.m_decaystr = line.m_transition->parent->symbol;
        if( line.m_transition->child )
          line.m_decaystr += " to " + line.m_transition->child->symbol;
        
        // TODO: for alphas and betas its pretty redundant to have this next line (I guess its redundant no matter what actually)
        line.m_decaystr += string( " via " ) + SandiaDecay::to_str( line.m_transition->mode );
        
        switch( line.m_transition->mode )
        {
          case SandiaDecay::AlphaDecay:
          case SandiaDecay::BetaDecay:
          case SandiaDecay::BetaPlusDecay:
          case SandiaDecay::ProtonDecay:
            line.m_decaystr += " decay";
            break;
            
          case SandiaDecay::IsometricTransitionDecay:
            line.m_decaystr += " transition";
            break;
          
          default:
            break;
        }//switch( line.m_transition->mode )
      }else if( line.m_element )
      {
        line.m_decaystr = line.m_element->name + " fluorescence";
      }
    }//if( line.m_decaystr.empty() )
    
    // A line of unknown amplitude is kept whatever the cut-off is: it may well be a strong line.
    const double &amp = line.m_normalized_intensity;
    if( !IsNan( amp ) && !IsInf( amp )
       && (amp >= std::numeric_limits<float>::min()) // numeric_limits<float>::min()==1.17549e-38
       && ((amp > input.m_lower_br_cutt_off) || line.m_intensity_unknown)
       )
    {
      answer.m_ref_lines.push_back( line );
    }
  }//for( ReferenceLineInfo::RefLine &line : answer.m_ref_lines )
  
  
  // If we add in escape peaks - we could put them in here

  if( input.m_showRandomSums && nuc )
  {
    // The sums are of all the nuclide's photon lines, whichever kinds of lines are shown: from the
    //  lines here when gammas and x-rays are both shown, else from the photon lines alone, made
    //  with the same options (without cascade summing, which only reweights them a little).
    vector<ReferenceLineInfo::RefLine> photon_lines;
    bool lines_have_eff = (input.m_det_intrinsic_eff || do_summing);
    if( input.m_showGammas && input.m_showXrays )
    {
      photon_lines = answer.m_ref_lines;
    }else
    {
      RefLineInput photon_input = input;
      photon_input.m_showGammas = photon_input.m_showXrays = true;
      photon_input.m_showRandomSums = photon_input.m_showCascades = photon_input.m_showEscapes = false;
      photon_input.m_showAlphas = photon_input.m_showBetas = false;
      photon_input.m_do_cascade_summing = false;
      const shared_ptr<ReferenceLineInfo> photons = generateRefLineInfo( photon_input );
      if( photons )
        photon_lines = photons->m_ref_lines;
      lines_have_eff = !!input.m_det_intrinsic_eff;
    }//if( gammas and x-rays shown ) / else

    // The lines carry the detector's efficiency when one is loaded (or cascade summing used one);
    //  otherwise weight the sums by the example HPGe's, so low-energy lines that no real detector
    //  sees well do not make the largest sums.
    std::function<double(double)> eff;
    if( !lines_have_eff && do_summing )
    {
      eff = input.m_summing_fep_eff;
    }else if( !lines_have_eff )
    {
      const std::shared_ptr<const DetectorPeakResponse> example = exampleDetector();
      if( example )
        eff = [example]( const double energy ) -> double {
          try
          {
            return example->efficiency( static_cast<float>(energy), 25.0*PhysicalUnits::cm );
          }catch( std::exception & )
          {
            return 0.0;
          }
        };
    }//if( no efficiency in the lines )

    const size_t num_photon_lines = photon_lines.size();
    add_random_sum_lines( nuc, age, photon_lines, eff );
    answer.m_ref_lines.insert( end(answer.m_ref_lines), begin(photon_lines) + num_photon_lines,
                               end(photon_lines) );
  }//if( input.m_showRandomSums && nuc )

  // Mark the major lines before sorting
  answer.markMajorLines();
  
  //Client-side javascript currently doesn't know about this guarantee that gamma
  //  lines will be sorted by energy.
  answer.sortByEnergy();
  
  return answer_ptr;
}//std::shared_ptr<ReferenceLineInfo> generateRefLineInfo()


std::shared_ptr<const DetectorPeakResponse> ReferenceLineInfo::exampleDetector()
{
  // The cascade-summing calculation's own cached copy, so the file is read (and a failure judged) once.
  return GammaInteractionCalc::CascadeSummingCalc::exampleDetector();
}//ReferenceLineInfo::exampleDetector()


vector<string> ReferenceLineInfo::additional_ref_line_sources()
{
  vector<string> answer;

  {
    std::lock_guard<std::mutex> lock( sm_nuc_mix_mutex );

    if( !sm_have_tried_init )
      load_custom_nuc_mixes();

    if( sm_nuc_mixes )
    {
      for( const auto &n : *sm_nuc_mixes )
        answer.push_back( n.second.m_name );
    }//if( sm_nuc_mixes )

    if( sm_custom_lines )
    {
      for( const auto &n : *sm_custom_lines )
        answer.push_back( n.second.m_name );
    }//if( sm_custom_lines )

    if( sm_fission_products )
    {
      for( const FissionDataSrcFile &src : *sm_fission_products )
      {
        assert( src.nuclide );
        if( !src.nuclide )
          continue;

        if( src.has_thermal )
        {
          answer.push_back( "Fission " + src.nuclide->symbol + " Thermal, 1d buildup" );
          answer.push_back( "Fission " + src.nuclide->symbol + " Thermal, 30d buildup" );
          answer.push_back( "Fission " + src.nuclide->symbol + " Thermal, 1y buildup" );
        }

        if( src.has_fast )
        {
          answer.push_back( "Fission " + src.nuclide->symbol + " Fast, 1d buildup" );
          answer.push_back( "Fission " + src.nuclide->symbol + " Fast, 30d buildup" );
          answer.push_back( "Fission " + src.nuclide->symbol + " Fast, 1y buildup" );
        }

        if( src.has_14mev )
        {
          answer.push_back( "Fission " + src.nuclide->symbol + " 14 MeV, 1d buildup" );
          answer.push_back( "Fission " + src.nuclide->symbol + " 14MeV, 30d buildup" );
          answer.push_back( "Fission " + src.nuclide->symbol + " 14 MeV, 1y buildup" );
        }

        if( src.has_spontaneous )
        {
          answer.push_back( src.nuclide->symbol + " + Spontaneous Fission" );
        }
      }//for( const FissionDataSrcFile &src : *sm_fission_products )
    }//if( sm_fission_products )
  }

#if( PERFORM_DEVELOPER_CHECKS )
  // Verify header-based flags match the full CSV parse results.
  // We need to collect info under the lock, then call fission_nuclide_info outside it
  //  (since fission_nuclide_info also locks sm_nuc_mix_mutex).
  {
    struct FissionCheck { const SandiaDecay::Nuclide *nuc; bool hT, hF, h14, hS; };
    vector<FissionCheck> checks;
    {
      std::lock_guard<std::mutex> lock( sm_nuc_mix_mutex );
      if( sm_fission_products )
      {
        for( const FissionDataSrcFile &src : *sm_fission_products )
        {
          if( src.nuclide )
            checks.push_back( { src.nuclide, src.has_thermal, src.has_fast, src.has_14mev, src.has_spontaneous } );
        }
      }
    }

    for( const FissionCheck &chk : checks )
    {
      bool parsed_thermal = false, parsed_fast = false, parsed_14mev = false, parsed_spont = false;
      try
      {
        const shared_ptr<const vector<NuclideYield>> yields = fission_nuclide_info( chk.nuc );
        if( yields )
        {
          for( const NuclideYield &n : *yields )
          {
            parsed_thermal = parsed_thermal || ((n.thermal_yield > 0.0) && !IsInf(n.thermal_yield) && !IsNan(n.thermal_yield));
            parsed_fast = parsed_fast || ((n.fast_yield > 0.0) && !IsInf(n.fast_yield) && !IsNan(n.fast_yield));
            parsed_14mev = parsed_14mev || ((n.fourteen_MeV_yield > 0.0) && !IsInf(n.fourteen_MeV_yield) && !IsNan(n.fourteen_MeV_yield));
            parsed_spont = parsed_spont || ((n.spontaneous_yield > 0.0) && !IsInf(n.spontaneous_yield) && !IsNan(n.spontaneous_yield));
            if( parsed_thermal && parsed_fast && parsed_14mev && parsed_spont )
              break;
          }
        }//if( yields )
      }catch( std::exception &e )
      {
        cerr << "Developer check: fission_nuclide_info threw for " << chk.nuc->symbol
             << ": " << e.what() << endl;
        continue;
      }

      if( (chk.hT != parsed_thermal) || (chk.hF != parsed_fast)
         || (chk.h14 != parsed_14mev) || (chk.hS != parsed_spont) )
      {
        cerr << "Developer check FAILED for " << chk.nuc->symbol << ":"
             << " header(T=" << chk.hT << ",F=" << chk.hF
             << ",14=" << chk.h14 << ",S=" << chk.hS << ")"
             << " vs parsed(T=" << parsed_thermal << ",F=" << parsed_fast
             << ",14=" << parsed_14mev << ",S=" << parsed_spont << ")" << endl;
        assert( 0 && "Fission header flags do not match parsed data!" );
      }
    }//for( const FissionCheck &chk : checks )
    //cout << "Developer check: all fission header flags match parsed data." << endl;
  }
#endif // PERFORM_DEVELOPER_CHECKS

  return answer;
}//vector<string> additional_ref_line_sources()


void ReferenceLineInfo::load_nuclide_mixtures()
{
  std::lock_guard<std::mutex> lock( sm_nuc_mix_mutex );
  if( !sm_have_tried_init )
    load_custom_nuc_mixes();
}//void load_nuclide_mixtures()
