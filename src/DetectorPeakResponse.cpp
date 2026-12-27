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

// Needed so MSVC's <cmath> defines M_PI (used below); must precede any <cmath> include.
#define _USE_MATH_DEFINES

#include "InterSpec_config.h"

#include <set>
#include <mutex>
#include <array>
#include <cmath>
#include <ctime>
#include <regex>
#include <memory>
#include <cctype>
#include <limits>
#include <string>
#include <vector>
#include <istream>
#include <fstream>
#include <sstream>
#include <utility>
#include <sstream>
#include <numeric>
#include <algorithm>
#include <stdexcept>
#include <iostream>
#include <iomanip>

#include <boost/tokenizer.hpp>
#include <boost/functional/hash.hpp>

#include "rapidxml/rapidxml.hpp"
#include "rapidxml/rapidxml_print.hpp"
#include "rapidxml/rapidxml_utils.hpp"

#include "Wt/Utils.h"

#include "SpecUtils/SpecFile.h"
#include "SpecUtils/Filesystem.h"
#include "SpecUtils/ParseUtils.h"
#include "SpecUtils/StringAlgo.h"
#include "SpecUtils/RapidXmlUtils.hpp"

// CeeLo (external_libs/CeeLo/src): the Monte-Carlo-parameterized response.
#include "io/SolidAngle.h"
#include "io/ContentHasher.h"
#include "io/DetectorResponse.h"

#if( SpecUtils_ENABLE_URI_SPECTRA )
#include "SpecUtils/UriSpectrum.h"  //for deflate_compress/deflate_decompress
#endif

#include "InterSpec/AppUtils.h"
#include "InterSpec/XmlUtils.hpp"
#include "InterSpec/PeakModel.h"
#include "InterSpec/MakeDrfFit.h"
#include "InterSpec/MathFormula.h"
#include "InterSpec/PeakFitUtils.h"
#include "InterSpec/DrfAppearance.h"
#include "InterSpec/DetectorEfficiency.h"
#include "InterSpec/PeakFitDetPrefs.h"
#include "InterSpec/PhysicalUnits.h"
#include "InterSpec/InterSpec.h"
#include "InterSpec/CeeLoUtils.h"
#include "InterSpec/DetectorEffG2kPar.h"
#include "InterSpec/GadrasDetectorDat.h"
#include "InterSpec/DetectorPeakResponse.h"
#include "InterSpec/GammaInteractionCalc.h"


using namespace std;
using SpecUtils::Measurement;

const int DetectorPeakResponse::sm_xmlSerializationVersion = 8;

namespace
{
  /** Mutex to protect the "generic" detectors, returned by like `DetectorPeakResponse::getGenericHPGeDetector()` */
  std::mutex s_generic_det_mutex;


  /** Recursively deep-copies an XML node (names, values, attributes,
   children) into `doc`s allocator - unlike rapidxml's clone_node, which
   references the SOURCE documents strings and so cannot outlive it.
   Used to embed the CeeLo response XML (produced/parsed in its own document)
   into the DRF document.
   */
  ::rapidxml::xml_node<char> *deep_clone_xml_node( ::rapidxml::xml_document<char> *doc,
                                          const ::rapidxml::xml_node<char> *src )
  {
    using namespace ::rapidxml;

    xml_node<char> *node = doc->allocate_node( src->type() );
    if( src->name_size() )
      node->name( doc->allocate_string( src->name(), src->name_size() ), src->name_size() );
    if( src->value_size() )
      node->value( doc->allocate_string( src->value(), src->value_size() ), src->value_size() );

    for( auto att = src->first_attribute(); att; att = att->next_attribute() )
    {
      xml_attribute<char> *cpy = doc->allocate_attribute(
                doc->allocate_string( att->name(), att->name_size() ),
                doc->allocate_string( att->value(), att->value_size() ),
                att->name_size(), att->value_size() );
      node->append_attribute( cpy );
    }

    for( auto child = src->first_node(); child; child = child->next_sibling() )
      node->append_node( deep_clone_xml_node( doc, child ) );

    return node;
  }//deep_clone_xml_node(...)


  /** Serializes a ceelo::DetectorResponse (via its own single XML codec) and
   embeds the resulting "CeeLoResponse" element under `parent`.
   */
  void append_ceelo_response_node( ::rapidxml::xml_node<char> *parent,
                                   ::rapidxml::xml_document<char> *doc,
                                   const ceelo::DetectorResponse &response )
  {
    const std::string xml = response.to_xml_string();
    std::vector<char> buf( xml.begin(), xml.end() );
    buf.push_back( '\0' );

    // Default (destructive, on our local buffer) parsing: values/attributes
    //  are normalized and zero-terminated.  parse_non_destructive leaves the
    //  quote characters in empty attribute values and element values spanning
    //  child markup, which corrupts a deep clone.
    ::rapidxml::xml_document<char> ceelo_doc;
    ceelo_doc.parse<0>( buf.data() );
    const ::rapidxml::xml_node<char> *root = ceelo_doc.first_node( "CeeLoResponse" );
    if( !root )
      throw std::runtime_error( "append_ceelo_response_node: codec produced no root" );

    parent->append_node( deep_clone_xml_node( doc, root ) );
  }//append_ceelo_response_node(...)


  /** Serializes a ceelo::GeometryDescriptor and embeds the resulting
   "CeeLoGeometry" element under `parent` - the same shape as
   #append_ceelo_response_node, for a DRF that knows its geometry but has no
   generated response.
   */
  void append_ceelo_geometry_node( ::rapidxml::xml_node<char> *parent,
                                   ::rapidxml::xml_document<char> *doc,
                                   const ceelo::GeometryDescriptor &geometry )
  {
    const std::string xml = geometry.to_xml_string();
    std::vector<char> buf( xml.begin(), xml.end() );
    buf.push_back( '\0' );

    ::rapidxml::xml_document<char> ceelo_doc;
    ceelo_doc.parse<0>( buf.data() );
    const ::rapidxml::xml_node<char> *root = ceelo_doc.first_node( "CeeLoGeometry" );
    if( !root )
      throw std::runtime_error( "append_ceelo_geometry_node: codec produced no root" );

    parent->append_node( deep_clone_xml_node( doc, root ) );
  }//append_ceelo_geometry_node(...)


  /** Writes a <PileupResolvingTime> node (microseconds) under `parent`. */
  void append_pileup_node( ::rapidxml::xml_node<char> *parent, ::rapidxml::xml_document<char> *doc,
                           const DetectorPeakResponse::PileupResolvingTime &tau )
  {
    const double us = 1.0E-6 * PhysicalUnits::second;
    char buffer[64];
    snprintf( buffer, sizeof(buffer), "%.8g", tau.value / us );
    ::rapidxml::xml_node<char> * const node
              = doc->allocate_node( ::rapidxml::node_element, "PileupResolvingTime", doc->allocate_string( buffer ) );
    parent->append_node( node );
    node->append_attribute( doc->allocate_attribute( "unit", "us" ) );
    if( tau.uncert > 0.0 )
    {
      snprintf( buffer, sizeof(buffer), "%.6g", tau.uncert / us );
      node->append_attribute( doc->allocate_attribute( "uncert", doc->allocate_string( buffer ) ) );
    }
    node->append_attribute( doc->allocate_attribute( "fromSumPeaks", tau.fromSumPeaks ? "1" : "0" ) );
    if( tau.fitValue > 0.0 )
    {
      snprintf( buffer, sizeof(buffer), "%.8g", tau.fitValue / us );
      node->append_attribute( doc->allocate_attribute( "fitValue", doc->allocate_string( buffer ) ) );
      snprintf( buffer, sizeof(buffer), "%.6g", tau.fitUncert / us );
      node->append_attribute( doc->allocate_attribute( "fitUncert", doc->allocate_string( buffer ) ) );
    }
  }//append_pileup_node(...)


  /** Reads the <PileupResolvingTime> node under `parent`; nothing if there is none, or it is not valid
   (it is never worth losing the rest of the DRF over). */
  std::optional<DetectorPeakResponse::PileupResolvingTime> parse_pileup_node( const ::rapidxml::xml_node<char> *parent )
  {
    const ::rapidxml::xml_node<char> * const node = parent ? parent->first_node( "PileupResolvingTime" ) : nullptr;
    if( !node )
      return std::nullopt;

    const double us = 1.0E-6 * PhysicalUnits::second;
    DetectorPeakResponse::PileupResolvingTime tau;
    double value = 0.0, uncert = 0.0, fit_value = 0.0, fit_uncert = 0.0;
    const ::rapidxml::xml_attribute<char> * const fit_attr = node->first_attribute( "fromSumPeaks" );

    // An optional non-negative attribute: false if present but not a number that can be one
    const auto optional_attr = [node]( const char *name, double &val ) -> bool {
      const ::rapidxml::xml_attribute<char> * const attr = node->first_attribute( name );
      return !attr || (SpecUtils::parse_double( attr->value(), attr->value_size(), val )
                       && (val >= 0.0) && std::isfinite(val));
    };

    if( !SpecUtils::parse_double( node->value(), node->value_size(), value )
       || !(value > 0.0) || !std::isfinite(value)
       || !optional_attr( "uncert", uncert )
       || !optional_attr( "fitValue", fit_value )
       || !optional_attr( "fitUncert", fit_uncert ) )
    {
      std::cerr << "DetectorPeakResponse: ignoring invalid PileupResolvingTime '"
                << std::string( node->value(), node->value_size() ) << "'" << std::endl;
      return std::nullopt;
    }

    tau.value = value * us;
    tau.uncert = uncert * us;
    tau.fromSumPeaks = fit_attr && (fit_attr->value_size() == 1) && (fit_attr->value()[0] == '1');
    tau.fitValue = fit_value * us;
    tau.fitUncert = fit_uncert * us;
    return tau;
  }//parse_pileup_node(...)


  /** Re-prints a "CeeLoGeometry" element and hands it to the CeeLo codec.  Throws on invalid content. */
  std::shared_ptr<const ceelo::GeometryDescriptor> parse_ceelo_geometry_node(
                                        const ::rapidxml::xml_node<char> *node )
  {
    std::string xml;
    ::rapidxml::print( std::back_inserter(xml), *node, ::rapidxml::print_no_indenting );
    auto geometry = std::make_shared<const ceelo::GeometryDescriptor>(
                                  ceelo::GeometryDescriptor::from_xml_string( xml ) );

    // The other problems are kept: a detector that was imported (e.g., from ANGLE) can have them, and the user can correct them.
    for( const ceelo::GeometryProblem problem : geometry->problems() )
    {
      if( (problem == ceelo::GeometryProblem::CrystalMaterialMissing)
         || (problem == ceelo::GeometryProblem::DeadLayerNotFinite)
         || (problem == ceelo::GeometryProblem::LayerInvalid)
         || (problem == ceelo::GeometryProblem::MaterialInvalid) )
        throw std::runtime_error( std::string("Invalid detector geometry: ") + ceelo::to_string(problem) );
    }

    return geometry;
  }//parse_ceelo_geometry_node(...)


  /** Re-prints a "CeeLoResponse" element to a standalone string and hands it
   to the CeeLo codec.  Throws on invalid content.
   */
  std::shared_ptr<const ceelo::DetectorResponse> parse_ceelo_response_node(
                                        const ::rapidxml::xml_node<char> *node )
  {
    std::string xml;
    ::rapidxml::print( std::back_inserter(xml), *node, ::rapidxml::print_no_indenting );
    return ceelo::DetectorResponse::from_xml_string( xml );
  }//parse_ceelo_response_node(...)


  /** Loads a named (substring-matched) DRF from data/common_drfs.tsv, or nullptr on any failure.
   Used to back the generic NaI/LaBr/CZT detectors with characterized DRFs that are valid down to
   ~20 keV (the hard-coded fallbacks are only valid above ~45-55 keV).  Returns null if the static
   data directory isn't set, the file is missing, or no matching valid DRF is found - callers then
   use their hard-coded fallback.  Result is cached by the callers (static + s_generic_det_mutex), so
   this only parses the file once per detector per application run. */
  std::shared_ptr<DetectorPeakResponse> load_common_drf_by_name( const std::string &name )
  {
    try
    {
      const std::string drf_file = SpecUtils::append_path( InterSpec::staticDataDirectory(), "common_drfs.tsv" );
#ifdef _WIN32
      std::ifstream input( SpecUtils::convert_from_utf8_to_utf16(drf_file).c_str() );
#else
      std::ifstream input( drf_file.c_str() );
#endif
      std::string line;
      while( SpecUtils::safe_get_line( input, line, 64*1024 ) )
      {
        SpecUtils::trim( line );
        if( line.empty() || (line[0] == '#') )
          continue;
        std::shared_ptr<DetectorPeakResponse> det = DetectorPeakResponse::parseSingleCsvLineRelEffDrf( line );
        if( det && det->isValid() && SpecUtils::icontains( det->name(), name ) )
          return det;
      }
    }catch( std::exception & )
    {
      // fall through to nullptr; caller uses its hard-coded fallback
    }
    return nullptr;
  }//load_common_drf_by_name(...)



  //Slope between two efficiency points; guards the zero-width interval a duplicated
  //  energy would give (which would otherwise poison calcA with a NaN).
  float effSlope( const DetectorPeakResponse::EnergyEfficiencyPair &lhs,
                 const DetectorPeakResponse::EnergyEfficiencyPair &rhs )
  {
    const float dx = rhs.energy - lhs.energy;
    return (dx == 0.0f) ? 0.0f : ((rhs.efficiency - lhs.efficiency) / dx);
  }//float effSlope(...)


  //calcA(...) is for use from DetectorPeakResponse::akimaInterpolate(...).
  //  This function does not to any error checking that the input is valid.
  float calcA( const size_t i,
              const std::vector<DetectorPeakResponse::EnergyEfficiencyPair> &xy )
  {
    assert( i >= 2 );
    assert( (i + 2) < xy.size() );

    const size_t n = xy.size();
    const float p_i = effSlope( xy[i], xy[i+1] );

    float A_i;
    if( i == 0 )
    {
      A_i = p_i;
    }else if( i == 1 )
    {
      const float p_0 = effSlope( xy[0], xy[1] );
      A_i = (p_0+p_i)/2.0f;
    }else if( i == (n-1) )
    {
      A_i = p_i;
    }else if( i == (n-2) )
    {
      const float p = effSlope( xy[n-3], xy[n-2] );
      A_i = (p_i + p)/2.0f;
    }else
    {
      const float p_1 = effSlope( xy[i+1], xy[i+2] );
      const float p_m1 = effSlope( xy[i-1], xy[i] );
      const float p_m2 = effSlope( xy[i-2], xy[i-1] );

      const float w1 = fabs( p_1 - p_i );
      const float w2 = fabs( p_m1 - p_m2 );
      if( (w1+w2) == 0.0f )
        A_i = (p_m1 + p_i) / 2.0f;
      else
        A_i = (w1*p_m1 + w2*p_i) / (w1 + w2);
    }
    return A_i;
  }//float calcA(...)
  
  
  
  //Allow the file to be comma or tab delimited, but if an individual field
  //  contains a comma or tab, then the field must be quoted by a double
  //  quote.  Note that if you just copy cells from Microsoft Excel, that
  //  contain a comma, and then past into a text editor, fields with a comma
  //  are not quoted.
  //There is no escape character, since names and descriptions may have a
  //  backslash (e.g., of a file path).  A doubled quote in a quoted field is a
  //  quote.  If a line has an unpaired quote, like for 5 inches, only a quote at
  //  the start of a field quotes it; others are part of the text.
  //The fields are always valid UTF-8; Excel may save a CSV as Windows-1252.
  void split_escaped_csv( vector<string> &fields, const string &raw_line, const string &delims = ",\t" )
  {
    fields.clear();
    if( raw_line.empty() )
      return;

    const string line = SpecUtils::cp1252_to_utf8( raw_line );
    const bool paired_quotes = ((std::count( begin(line), end(line), '"' ) % 2) == 0);
    bool in_quotes = false;
    fields.emplace_back();
    for( size_t i = 0; i < line.size(); ++i )
    {
      const char c = line[i];
      const bool doubled = (in_quotes && (c == '"') && ((i + 1) < line.size()) && (line[i+1] == '"'));
      if( doubled )
        ++i;

      if( (c == '"') && !doubled
         && (in_quotes || paired_quotes || (fields.back().find_first_not_of(' ') == string::npos)) )
        in_quotes = !in_quotes;
      else if( !in_quotes && (delims.find(c) != string::npos) )
        fields.emplace_back();
      else
        fields.back() += c;
    }//for( size_t i = 0; i < line.size(); ++i )
  }//void split_escaped_csv(...)


  /** Every CSV of the Make Detector Response tool (see #MakeDrfCalc::writeCsvSummary) starts with this. */
  const char * const ns_make_drf_csv_start = "# Detector Response Function generated by InterSpec";


  /** When a spreadsheet program re-saves a CSV, it pads each row with empty cells, to the width of the widest row. */
  void remove_padding( vector<string> &fields )
  {
    while( !fields.empty() && fields.back().empty() )
      fields.pop_back();
  }//void remove_padding(...)


  /** For a line that is text, and not cells: un-does the padding, and the quotes that a spreadsheet program puts around
   each comma-separated part that has a quote in it, or all of them, and if it was saved with tabs, puts back the commas.
   A line that was not re-saved is not changed.
   */
  string text_of_csv_line( const string &line )
  {
    string answer;
    bool in_quotes = false, cell_start = true;
    for( size_t i = 0; i < line.size(); ++i )
    {
      const char c = (!in_quotes && (line[i] == '\t')) ? ',' : line[i];
      const bool doubled = (in_quotes && (c == '"') && ((i + 1) < line.size()) && (line[i+1] == '"'));
      if( doubled )
        ++i;

      if( (c == '"') && !doubled && (in_quotes || cell_start) )
        in_quotes = !in_quotes;
      else
        answer += c;

      cell_start = (!in_quotes && (c == ','));
    }//for( size_t i = 0; i < line.size(); ++i )

    answer.erase( answer.find_last_not_of( "," ) + 1 );
    return answer;
  }//string text_of_csv_line(...)


  /** Splits a row of a table of detectors (see #DetectorPeakResponse::parseMultipleRelEffDrfCsv).  In a tab-separated
   line, a comma is part of a name, or a decimal comma, which must not shift the later fields. */
  void split_drf_row( vector<string> &fields, const string &line )
  {
    const bool tab_separated = (std::count( begin(line), end(line), '\t' ) >= 3);
    split_escaped_csv( fields, line, (tab_separated ? "\t" : ",\t") );
  }//void split_drf_row(...)


  /** Reads the number in a cell of a table whose titles give the unit of the column, such as "cm"; the cell may repeat that unit.
   Returns false if there is anything else in the cell, such as another unit, or a decimal comma. */
  bool number_of_cell( string cell, const string &unit, double &value )
  {
    SpecUtils::trim( cell );
    if( !unit.empty() && SpecUtils::iends_with( cell, unit ) )
      cell.erase( cell.size() - unit.size() );
    return XmlUtils::parse_number( cell, value ) && !IsInf( static_cast<float>(value) );
  }//bool number_of_cell(...)


  /** Same, but for cells that may be blank, or have text without a number, like "N/A", which is taken as zero.  Returns false for
   text that starts with a number, but has something else after it. */
  bool optional_number_of_cell( const string &cell, const string &unit, double &value )
  {
    if( number_of_cell( cell, unit, value ) )
      return true;

    double dummy = 0.0;
    value = 0.0;
    return !SpecUtils::parse_double( cell.c_str(), cell.size(), dummy );
  }//bool optional_number_of_cell(...)


  /** The unit of energy that a comment line of a Make Detector Response CSV gives for the equation: 1 for MeV, 0 for
   keV, and -1 if it gives none.  The line has to end with it (the one for the equation at 25 cm also gives the distance),
   so not, e.g., a user's note that the values were converted. */
  int stated_energy_unit( const string &csv_line )
  {
    const string line = SpecUtils::to_lower_ascii_copy( text_of_csv_line( csv_line ) );
    const string label = "where x is energy in", distance = " and at distance of ";
    const size_t pos = line.find( label );
    if( pos == string::npos )
      return -1;

    string unit = line.substr( pos + label.size() );
    unit = unit.substr( 0, unit.find( distance ) );
    SpecUtils::trim( unit );
    if( (unit == "mev") || (unit == "mev.") )
      return 1;
    return ((unit == "kev") || (unit == "kev.")) ? 0 : -1;
  }//int stated_energy_unit(...)


  /** Whether these are the column titles of the coefficients in a Make Detector Response CSV; a table with a detector on
   each row can have the same ones. */
  bool is_make_drf_titles( const vector<string> &fields )
  {
    return (fields.size() >= 16)
           && SpecUtils::iequals_ascii( fields[3], "c0" ) && SpecUtils::iequals_ascii( fields[4], "c1" )
           && SpecUtils::iequals_ascii( fields[5], "c2" ) && SpecUtils::iequals_ascii( fields[6], "c3" )
           && SpecUtils::icontains( fields[15], "radius" );
  }//bool is_make_drf_titles(...)


  /** Whether `input`, at the line after one that gives the unit of energy (see #stated_energy_unit), goes on like a Make
   Detector Response CSV, and not like a table of detectors with such a comment line: each row of coefficients has
   its own row of titles right before it, and the first one is for the intrinsic efficiency, so a distance of zero.
   Leaves `input` where it was. */
  bool is_rest_of_make_drf_csv( istream &input )
  {
    const std::streampos start_pos = input.tellg();
    if( start_pos == std::streampos(-1) )
      return false;  //at the end

    string line;
    vector<string> fields;
    bool after_titles = false, found_row = false, is_table = false;
    while( !is_table && SpecUtils::safe_get_line( input, line, 1024*1024 ) )
    {
      const string text = text_of_csv_line( line );
      if( SpecUtils::istarts_with( text, "Valid energy range" ) )
        break;  //After this come the peaks, and other tables

      split_drf_row( fields, line );
      remove_padding( fields );  //or in a re-saved file, blank and short lines would be as wide as a row with a detector
      const bool titles = is_make_drf_titles( fields );
      const bool url_row = (fields.size() >= 4) && SpecUtils::iequals_ascii( fields[2], "UrlEncoded" );

      if( !titles && !text.empty() && (text[0] != '#') && (url_row || (fields.size() >= 16)) )
      {
        double distance = 0.0;
        const bool has_distance = !found_row && !url_row
               && SpecUtils::parse_double( fields[14].c_str(), fields[14].size(), distance ) && (distance != 0.0);
        is_table = (!after_titles || has_distance);
        found_row = true;
      }//if( a row with a detector )

      after_titles = titles;
    }//while( more lines )

    input.clear();
    input.seekg( start_pos );

    return found_row && !is_table;
  }//bool is_rest_of_make_drf_csv(...)


  /** The words (i.e., the runs of letters) of a column title, in lower case. */
  vector<string> title_words( const string &title )
  {
    string letters = SpecUtils::to_lower_ascii_copy( title );
    for( char &c : letters )
    {
      if( (c < 'a') || (c > 'z') )
        c = ' ';
    }

    vector<string> words;
    SpecUtils::split( words, letters, " " );
    return words;
  }//vector<string> title_words(...)


  /** The columns of an energy/efficiency CSV; negative if there is no such column. */
  struct EffCsvColumns
  {
    int energy = -1;
    int efficiency = -1;
    int uncertainty = -1;  //of the efficiency
  };//struct EffCsvColumns


  /** The first column with a title, not counting column zero; negative if there is none. */
  int second_titled_column( const vector<string> &titles )
  {
    for( size_t col = 1; col < titles.size(); ++col )
    {
      if( !titles[col].empty() )
        return static_cast<int>( col );
    }
    return -1;
  }//int second_titled_column(...)


  /** Finds the columns from their titles.

   If `by_position`, then the titles don't have to be recognized, as long as the second one says that it is in percent;
   the first column is then the energy.
   */
  EffCsvColumns find_eff_csv_columns( const vector<string> &titles, const bool by_position )
  {
    const int num_titles = static_cast<int>( titles.size() );
    const int second_col = second_titled_column( titles );
    const auto contains = [&titles]( const int col, const char * const txt ) -> bool {
      return SpecUtils::icontains( titles[col], txt );
    };
    const auto is_uncert = [&contains]( const int col ) -> bool {
      return (contains( col, "unc" ) && !contains( col, "uncorr" )) || contains( col, "err" );
    };
    const auto is_eff = [&contains]( const int col ) -> bool {
      return contains( col, "eff" ) && !contains( col, "coeff" );
    };
    const auto is_total = [&titles]( const int col ) -> bool {
      const vector<string> words = title_words( titles[col] );
      return std::any_of( begin(words), end(words), []( const string &word ){
        return (word == "total") || (word == "tot") || (word == "ptot");
      } );
    };

    EffCsvColumns cols;

    // "Full Energy Peak Efficiency" is not an energy, but "Effective Energy" is
    for( int col = 0; (cols.energy < 0) && (col < num_titles); ++col )
    {
      const vector<string> words = title_words( titles[col] );
      const bool eff_word = std::any_of( begin(words), end(words), []( const string &word ){
        return SpecUtils::starts_with( word, "eff" ) && !SpecUtils::starts_with( word, "effective" );
      } );
      if( contains( col, "energ" ) && !eff_word && !is_uncert( col ) )
        cols.energy = col;
    }

    // Other names for the energy, such as "En", or "Centroid"
    for( int col = 0; (cols.energy < 0) && (col < num_titles); ++col )
    {
      const vector<string> words = title_words( titles[col] );
      const bool match = std::any_of( begin(words), end(words), []( const string &word ){
        return SpecUtils::starts_with( word, "en" ) || SpecUtils::starts_with( word, "cen" )
               || SpecUtils::contains( word, "centroid" );
      } );
      if( match && !contains( col, "eff" ) && !is_uncert( col ) )
        cols.energy = col;
    }

    // Or anything that has its units, if it is the first column, such as "E (keV)", or "Gamma_keV"
    if( (cols.energy < 0) && (num_titles > 0) && (contains( 0, "kev" ) || contains( 0, "mev" ))
       && !contains( 0, "eff" ) && !contains( 0, "fwhm" ) && !is_uncert( 0 ) )
    {
      cols.energy = 0;
    }

    // Prefer a column that is just "Eff" or "Efficiency", and use one of a total efficiency only if there is no other,
    //  including the "Peak (%)" of GADRAS.
    int best_rank = 4;
    for( int col = 0; col < num_titles; ++col )
    {
      const vector<string> words = title_words( titles[col] );
      const bool gadras_peak = (col == second_col) && contains( col, "(%" ) && (words == vector<string>( 1, "peak" ));
      if( (col == cols.energy) || !(is_eff( col ) || gadras_peak) || is_uncert( col ) )
        continue;

      const bool exact = (words.size() == 1) && ((words[0] == "eff") || (words[0] == "efficiency"));
      const int rank = exact ? 0 : (gadras_peak ? 2 : (is_total( col ) ? 3 : 1));
      if( rank < best_rank )
      {
        best_rank = rank;
        cols.efficiency = col;
      }
    }//for( int col = 0; col < num_titles; ++col )

    // For example "E,Eff (%)", or "Energy (keV),Intrinsic (%)"
    if( by_position && (cols.energy <= 0) && ((cols.efficiency < 0) || (cols.efficiency == second_col))
       && (second_col > 0) && contains( second_col, "(%" ) && !is_uncert( second_col ) && !is_uncert( 0 ) )
    {
      cols.energy = 0;
      cols.efficiency = second_col;
    }

    for( int col = 0; (cols.efficiency >= 0) && (cols.uncertainty < 0) && (col < num_titles); ++col )
    {
      if( is_eff( col ) && is_uncert( col ) && (!is_total( col ) || is_total( cols.efficiency )) )
        cols.uncertainty = col;
    }

    return cols;
  }//EffCsvColumns find_eff_csv_columns(...)


  /** If all of the title is about an energy or an efficiency, like "Full-Energy Peak Eff. (%)", but not like
   "Area Efficiency (%)", where "Area" may be the title of another column.
   */
  bool is_only_energy_or_eff_title( const string &title )
  {
    static const set<string> known_words{ "e", "en", "energy", "energies", "centroid", "photon", "gamma", "x", "xray", "ray",
      "kev", "mev", "ev", "full", "peak", "photopeak", "fep", "fepe", "abs", "absolute", "intrinsic", "rel", "relative",
      "detector", "detection", "counting", "measured", "eff", "efficiency", "efficiencies" };

    const vector<string> words = title_words( title );
    return (SpecUtils::to_lower_ascii_copy(title).find_first_not_of( "abcdefghijklmnopqrstuvwxyz ()[]%.-/_" ) == string::npos)
           && std::all_of( begin(words), end(words), []( const string &word ){ return known_words.count(word) > 0; } );
  }//bool is_only_energy_or_eff_title(...)


  /** Finds the titles of the columns, in a line where only spaces separate them, but where there may also be spaces within
   a title, such as "Energy (keV)  Peak Efficiency (%)".

   `cells` are those of the first row after the titles, which are units if `cells_are_units`.  If it has more numbers than
   there are titles, such as for an uncertainty without a title, the titles of the last columns are empty.

   Returns empty if the titles can not be told apart.
   */
  vector<string> space_separated_titles( const string &line, const vector<string> &cells, const bool cells_are_units )
  {
    const size_t num_columns = cells.size();
    vector<string> parts, words;
    SpecUtils::split( parts, line, " " );

    const auto is_unit = []( const string &txt ) -> bool { return (txt[0] == '(') || (txt[0] == '['); };

    for( const string &part : parts )
    {
      if( !words.empty() && is_unit( part ) && !is_unit( words.back() ) )
        words.back() += " " + part;
      else
        words.push_back( part );
    }

    // Some titles have more than one word; we can tell where they end if they have a unit, or for the first one, if it
    //  is the energy, or the column has text, such as a nuclide.
    double number = 0.0;
    const bool text_first = !cells_are_units && !cells.empty() && !XmlUtils::parse_number( cells[0], number )
                            && !title_words( cells[0] ).empty();
    vector<string> titles;
    vector<bool> starts_title;  //for each of `words`
    bool title_ended = true;
    for( const string &word : words )
    {
      starts_title.push_back( title_ended );
      if( title_ended )
        titles.push_back( word );
      else
        titles.back() += " " + word;

      title_ended = (word.back() == ')') || (word.back() == ']')
                    || ((titles.size() == 1) && (text_first || SpecUtils::icontains( word, "energ" )));
    }//for( const string &word : words )

    // There may be text after the unit of the last title, such as "Eff (%) at 25 cm"
    if( (titles.size() == (num_columns + 1)) && (titles.size() > 1) && !title_ended )
    {
      titles[titles.size() - 2] += " " + titles.back();
      titles.pop_back();
    }

    // For "E  Peak Eff (%)", the first title is just the first word
    if( (titles.size() < num_columns) && (titles[0] != words[0]) && (titles[0].find( "(%" ) != string::npos)
       && (find_eff_csv_columns( titles, false ).energy <= 0) )
    {
      titles[0].erase( 0, words[0].size() + 1 );
      titles.insert( begin(titles), words[0] );
    }

    if( titles.size() == num_columns )
      return titles;

    if( titles.size() > num_columns )
      return {};

    // There are more numbers than titles.  If the first two titles are certainly the energy and the efficiency, then the last
    //  columns don't have a title.  (But for "Peak  Energy (keV)  Eff (%)", the first column may number the peaks)
    const bool maybe_numbered = ((titles[0] != words[0]) && ((cells[0] == "0") || (cells[0] == "1")));
    if( !cells_are_units && !maybe_numbered && (titles.size() > 1) && (titles[1].find( "(%" ) != string::npos)
       && is_only_energy_or_eff_title( titles[0] ) && is_only_energy_or_eff_title( titles[1] ) )
    {
      const EffCsvColumns cols = find_eff_csv_columns( titles, true );
      if( (cols.energy == 0) && (cols.efficiency == 1) )
      {
        titles.resize( num_columns );
        return titles;
      }
    }//if( the first two titles are certain )

    // Or each title is a single word.  We can only tell if there isn't a word before the energy or the efficiency that could
    //  be part of its title, like in "Energy (keV)  Peak Efficiency", or if each column has a unit.
    if( words.size() != num_columns )
      return {};

    const EffCsvColumns cols = find_eff_csv_columns( words, true );
    const bool certain = (cols.energy >= 0) && (cols.efficiency >= 0) && starts_title[cols.energy]
                         && (starts_title[cols.efficiency] || (cols.efficiency == (cols.energy + 1)));

    return (certain || cells_are_units) ? words : vector<string>();
  }//vector<string> space_separated_titles(...)
  
  string to_url_flt_array( const std::vector<float> &vals, const size_t num_sig_fig )
  {
    string answer;
    for( size_t i = 0; i < vals.size(); ++i )
      answer += (i ? "*" : "") + SpecUtils::printCompact( vals[i], num_sig_fig );
    return answer;
  }//string to_url_flt_array

  vector<float> from_url_flt_array( const string &val )
  {
    vector<float> answer;
    vector<string> parts;
    SpecUtils::split( parts, val, "*" );
    for( const string &v : parts )
    {
      float vf;
      if( (stringstream(v) >> vf) )
      {
        answer.push_back( vf );
      }else
      {
        // Malformed URL component - caller validates the returned vector size
        //  and throws an appropriate runtime_error.
        cerr << "Failed in from_url_flt_array: '" << val << "'" << endl;
        return {};
      }
    }//for( const string &v : parts )
    
    return answer;
  }//from_url_flt_array(...)

  /** Percent-encodes `url`.
   
   With `qr_ascii_only`, additionally escapes every character outside the QR "Alphanumeric" set, so
   the result leaves only "0-9 A-Z * - ." unescaped.  Those, plus the '%' and hex digits the escapes
   themselves introduce, are all QR-alphanumeric - which lets the whole URI encode at 5.5 bits per
   character instead of the 8 a byte-mode segment costs.  See #DetectorPeakResponse::toAppUrlQr.
   */
  std::string url_encode( const std::string& url, const bool qr_ascii_only )
  {
    auto to_hex = [](int n) -> char {
      return "0123456789ABCDEF"[(n & 0xF)];
    };
    
    const std::string unsafe_chars = " $&+,:;=?@'\"<>#%{}|\\^~[]`/";
    const string qr_ascii_allowed = "0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ $%*+-./:";
    
    std::stringstream result;
    
    for( size_t i = 0; i < url.size(); ++i )
    {
      unsigned char c = (unsigned char)url[i];
      
      bool escape = ((c <= 31) || (c >= 127) || (unsafe_chars.find(c) != std::string::npos));
      
      // Note this *widens* the escaped set (lower-case, '_', '!', ... are not QR-alphanumeric).
      //  It used to narrow it, which un-escaped ' ', '%', '+', ':' and '/' and left lower-case
      //  alone - the exact opposite of what the flag is for - but nothing passed true, so the
      //  bug never fired.
      if( qr_ascii_only )
        escape = escape || (qr_ascii_allowed.find(c) == string::npos);
      
      if( escape )
        result << '%' << to_hex(c >> 4) << to_hex(c);
      else
        result << (char)c;
    }//for( size_t i = 0; i < url.size(); ++i )
    
    return result.str();
  }//url_encode(...)
}//namespace


namespace
{
  /** The message for an invalid efficiency formula, as HTML: what is wrong, and then the text around where it
   is wrong, with the character there underlined.
   */
  string efficiency_formula_error( const string &formula, const MathFormula::Error &error )
  {
    // Move to the first byte of a UTF-8 character, so none get cut in two.
    const auto char_start = [&formula]( size_t pos ) -> size_t {
      while( (pos > 0) && (pos < formula.size()) && ((static_cast<unsigned char>(formula[pos]) & 0xC0) == 0x80) )
        --pos;
      return pos;
    };//char_start

    const auto escaped = [&formula]( const size_t begin, const size_t end ) -> string {
      return Wt::Utils::htmlEncode( formula.substr( begin, end - begin ) );
    };//escaped

    const size_t pos = char_start( std::min( error.position, formula.size() ) );
    size_t pos_end = std::min( pos + 1, formula.size() );
    while( (pos_end < formula.size()) && (char_start(pos_end) != pos_end) )
      ++pos_end;

    const size_t before = (pos > 14) ? char_start( pos - 11 ) : size_t(0);
    const size_t after = (formula.size() > (pos_end + 12)) ? char_start( pos_end + 12 ) : formula.size();

    return "<span style=\"font-weight:bold;\">" + Wt::Utils::htmlEncode( string(error.what()) ) + ": </span>"
           "<span style=\"font-family:monospace;\">"
           + (before ? "..." : "") + escaped( before, pos )
           + "<span class=\"ErrorTxt\" style=\"text-decoration:underline\">" + escaped( pos, pos_end ) + "</span>"
           "<span class=\"SecondaryTxt\">" + escaped( pos_end, after )
           + ((after < formula.size()) ? "..." : "") + "</span></span>";
  }//string efficiency_formula_error(...)
}//namespace


const std::string &DetectorPeakResponse::det_eff_geom_type_postfix( const DetectorPeakResponse::EffGeometryType type )
{
  static const string s_empty{}, s_cm2{"/cm2"}, s_m2{"/m2"}, s_gram{"/g"};
  switch( type )
  {
    case DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic:
    case DetectorPeakResponse::EffGeometryType::FarFieldAbsolute:
    case DetectorPeakResponse::EffGeometryType::FixedGeomTotalAct:
      return s_empty;
    case DetectorPeakResponse::EffGeometryType::FixedGeomActPerCm2:
      return s_cm2;
    case DetectorPeakResponse::EffGeometryType::FixedGeomActPerM2:
      return s_m2;
    case DetectorPeakResponse::EffGeometryType::FixedGeomActPerGram:
      return s_gram;
  }//switch( m_det_type )
  assert( 0 );
  return s_empty;
}//string det_eff_geom_type_postfix( DetectorPeakResponse::EffGeometryType )


/** The ray set plus the response and position it was traced for, so a mismatched reuse can be
 caught.  Holding the response also keeps alive the materials the rays point to. */
struct DetectorPeakResponse::PositionedQuadrature
{
  std::shared_ptr<const ceelo::DetectorResponse> response;
  Eigen::Vector3d position;
  std::shared_ptr<const ceelo::ApertureQuadrature> quadrature;
};//struct DetectorPeakResponse::PositionedQuadrature


/** Ray sets traced for one response instance, keyed on the exact source position (CeeLo's
 crystal-face frame, cm).  The far-field on-axis position - what #intrinsicEfficiencyEval,
 #totalIntrinsicEfficiencyAny and the far-field #efficiencyFracCovariance all query - has its own
 slot; any other position goes in a small list that is emptied when full, like the other efficiency
 memos (a caller moving on to new positions is done with the old ones).
 */
struct DetectorPeakResponse::CeeloQueryCache
{
  explicit CeeloQueryCache( std::shared_ptr<const ceelo::DetectorResponse> resp )
    : response( std::move(resp) ),
      far_field_position( CeeLoUtils::farFieldSourcePosition( response->descriptor ) )
  {
  }

  /** The ray set for a source at `position`: from the cache, or traced now and remembered. */
  std::shared_ptr<const ceelo::ApertureQuadrature> quadrature( const Eigen::Vector3d &position )
  {
    const bool far_field = (position == far_field_position);

    {//begin lock on mutex
      std::lock_guard<std::mutex> lock( mutex );
      if( far_field && far_field_quadrature )
        return far_field_quadrature;
      for( const auto &entry : positions )
      {
        if( entry.first == position )
          return entry.second;
      }
    }//end lock on mutex

    // Traced outside the lock, so queries at positions already cached are not held up by it.
    auto traced = std::make_shared<const ceelo::ApertureQuadrature>(
                                                      response->make_quadrature( position ) );

    std::lock_guard<std::mutex> lock( mutex );
    if( far_field )
    {
      // Another thread may have traced the same position meanwhile; keep the first, so every
      //  caller shares one.  (The two are identical - tracing is deterministic.)
      if( !far_field_quadrature )
        far_field_quadrature = traced;
      return far_field_quadrature;
    }//if( far_field )

    for( const auto &entry : positions )
    {
      if( entry.first == position )
        return entry.second;
    }

    if( positions.size() >= sm_max_positions )
      positions.clear();
    positions.emplace_back( position, traced );

    return traced;
  }//quadrature(...)

  /** Positions besides the far field that are kept; a ray set is ~100-300 kB. */
  static const size_t sm_max_positions = 8;

  const std::shared_ptr<const ceelo::DetectorResponse> response;
  const Eigen::Vector3d far_field_position;

  std::mutex mutex;
  std::shared_ptr<const ceelo::ApertureQuadrature> far_field_quadrature;
  std::vector<std::pair<Eigen::Vector3d,std::shared_ptr<const ceelo::ApertureQuadrature>>> positions;
};//struct DetectorPeakResponse::CeeloQueryCache


void DetectorPeakResponse::assignCeeloResponse( shared_ptr<const ceelo::DetectorResponse> response )
{
  assert( !m_ceeloResponse || !m_efficiencyMultiple );

  // Re-attaching the instance already held keeps what was traced for it.
  if( response && (response == m_ceeloResponse) && m_ceeloCache )
    return;

  // The efficiency multiple has one owner: an attached response's scale, else m_efficiencyMultiple.
  if( response )
  {
    // A response is created carrying the multiple of the detector it was made for, so one arriving
    //  with a different scale was made by a producer that was not given this DRF's multiple - or
    //  for another detector, whose scale is the one that goes with it.
    if( m_efficiencyMultiple && (*m_efficiencyMultiple != response->efficiency_scale) )
    {
#if( PERFORM_DEVELOPER_CHECKS )
      log_developer_error( __func__, ("Attaching a CeeLo response with efficiency scale "
                                      + std::to_string(response->efficiency_scale) + " to a DRF whose"
                                      " efficiency multiple is " + std::to_string(*m_efficiencyMultiple)
                                      + "; the response's scale is kept.").c_str() );
#endif
      assert( 0 );
    }
    m_efficiencyMultiple.reset();
  }else if( m_ceeloResponse )
  {
    // Detaching: the scale stays with the detector.
    const double scale = m_ceeloResponse->efficiency_scale;
    assert( (scale > 0.0) && std::isfinite(scale) );
    m_efficiencyMultiple = (scale != 1.0) ? std::optional<double>( scale ) : std::nullopt;
  }//if( response ) / else if( m_ceeloResponse )

  m_ceeloCache = response ? make_shared<CeeloQueryCache>( response ) : nullptr;
  m_ceeloResponse = std::move( response );

  assert( !m_ceeloResponse || !m_efficiencyMultiple );
  assert( !m_efficiencyMultiple || (*m_efficiencyMultiple != 1.0) );
}//assignCeeloResponse(...)


double DetectorPeakResponse::efficiencyMultiple() const
{
  if( m_ceeloResponse )
  {
    assert( !m_efficiencyMultiple );
    return m_ceeloResponse->efficiency_scale;
  }

  assert( !m_efficiencyMultiple || ((*m_efficiencyMultiple > 0.0) && (*m_efficiencyMultiple != 1.0)) );
  return m_efficiencyMultiple.value_or( 1.0 );
}//efficiencyMultiple()


void DetectorPeakResponse::setEfficiencyMultiple( const double multiple )
{
  if( !(multiple > 0.0) || !std::isfinite(multiple) )
    throw std::invalid_argument( "DetectorPeakResponse::setEfficiencyMultiple: the multiple must be"
                                 " finite and greater than zero." );

  if( m_ceeloResponse )
  {
    assert( !m_efficiencyMultiple );
    if( m_ceeloResponse->efficiency_scale != multiple )
    {
      // DetectorResponse is not copyable; copy through its one codec (as CeeLoUtils::withoutGrounding).
      const shared_ptr<ceelo::DetectorResponse> copy
                      = ceelo::DetectorResponse::from_xml_string( m_ceeloResponse->to_xml_string() );
      if( !copy )
        throw runtime_error( "DetectorPeakResponse::setEfficiencyMultiple: could not copy the response." );
      copy->efficiency_scale = multiple;

      // Straight to the members: through assignCeeloResponse the old response's scale would move to
      //  m_efficiencyMultiple and then disagree with the copy's.
      m_ceeloCache = make_shared<CeeloQueryCache>( copy );
      m_ceeloResponse = copy;
    }//if( the scale changes )
  }else
  {
    m_efficiencyMultiple = (multiple != 1.0) ? std::optional<double>( multiple ) : std::nullopt;
  }//if( m_ceeloResponse ) / else

  assert( efficiencyMultiple() == multiple );
  computeHash();
}//setEfficiencyMultiple(...)


struct DetectorPeakResponse::UnreadDrfExtra
{
  /** #m_hash of the detector the parts belong to. */
  uint64_t hash = 0;

  /** The name, and the whole XML, of each element. */
  std::vector<std::pair<std::string,std::string>> parts;

  /** Only set if the #efficiencyMultiple could not be read: the row's efficiency, which can not be used without it. */
  std::shared_ptr<const DetectorEfficiencyCurve> efficiency;
};//struct UnreadDrfExtra


const DetectorPeakResponse::UnreadDrfExtra *DetectorPeakResponse::unreadDrfExtra() const
{
  if( !m_unreadDrfExtra )
    return nullptr;

  // A changed detector is another one, which the parts may not go with.  But as long as there is no usable
  //  efficiency, it must not be saved without the reason for that.
  const bool applies = m_unreadDrfExtra->efficiency ? !isValid() : (m_unreadDrfExtra->hash == m_hash);
  return applies ? m_unreadDrfExtra.get() : nullptr;
}//unreadDrfExtra()


const DetectorEfficiencyCurve &DetectorPeakResponse::efficiencyForDb() const
{
  const UnreadDrfExtra * const unread = unreadDrfExtra();
  return (unread && unread->efficiency) ? *unread->efficiency : *m_efficiency;
}//efficiencyForDb()


DetectorPeakResponse::CeeloQueryCache &DetectorPeakResponse::ceeloCache() const
{
  // A ray set from another response instance would make CeeLo throw "unknown material" at best.
  if( !m_ceeloCache || (m_ceeloCache->response != m_ceeloResponse) )
    throw std::logic_error( "DetectorPeakResponse: query cache does not match the response" );

  return *m_ceeloCache;
}//ceeloCache()


std::shared_ptr<const DetectorPeakResponse::PositionedQuadrature>
   DetectorPeakResponse::apertureQuadrature( const double theta, const double phi,
                                             const double distance ) const
{
  if( !m_ceeloResponse || isFixedGeometry() )
    return nullptr;

  auto answer = std::make_shared<PositionedQuadrature>();
  answer->response = m_ceeloResponse;
  answer->position = CeeLoUtils::sourcePositionFromFace( m_ceeloResponse->descriptor,
                                              theta, phi, distance / PhysicalUnits::cm );
  answer->quadrature = ceeloCache().quadrature( answer->position );

  return answer;
}//DetectorPeakResponse::apertureQuadrature(...)


DetectorPeakResponse::DetectorPeakResponse()
  : m_name( "DetectorPeakResponse" ),
    m_description( "" ),
    m_detectorDiameter( 0.0f ),
    m_resolutionForm( DetectorPeakResponse::kNumResolutionFnctForm ),
    m_efficiencySource( DrfSource::UnknownDrfSource ),
    m_efficiency( std::make_shared<DetectorEfficiencyCurve>() ),
    m_hash( 0 ),
    m_parentHash( 0 ),
    m_flags( 0 ),
    m_lowerEnergy( 0.0 ),
    m_upperEnergy( 0.0 ),
    m_createdUtc( 0 ),
    m_lastUsedUtc( 0 ),
    m_geomType( EffGeometryType::FarFieldIntrinsic ),
    m_detectorSetback( 0.0 ),
    m_absoluteEfficiencyDistance( -1.0 ),
    m_absEffCorrectForAirAtten( true )
{
} //DetectorPeakResponse()

DetectorPeakResponse::DetectorPeakResponse( const std::string &name,
                                            const std::string &descrip )
  : m_user( -1 ),
    m_name( name ),
    m_description( descrip ),
    m_detectorDiameter( 0.0 ),
    m_resolutionForm( DetectorPeakResponse::kNumResolutionFnctForm ),
    m_efficiencySource( DrfSource::UnknownDrfSource ),
    m_efficiency( std::make_shared<DetectorEfficiencyCurve>() ),
    m_hash( 0 ),
    m_parentHash( 0 ),
    m_flags( 0x0 ),
    m_lowerEnergy( 0.0 ),
    m_upperEnergy( 0.0 ),
    m_createdUtc( 0 ),
    m_lastUsedUtc( 0 ),
    m_geomType( EffGeometryType::FarFieldIntrinsic ),
    m_detectorSetback( 0.0 ),
    m_absoluteEfficiencyDistance( -1.0 ),
    m_absEffCorrectForAirAtten( true )
{
}//DetectorPeakResponse( const std::string &name, const std::string &descrip )


DetectorPeakResponse::~DetectorPeakResponse()
{
}//~DetectorPeakResponse()


uint64_t DetectorPeakResponse::hashValue() const
{
  return m_hash;
}

uint64_t DetectorPeakResponse::parentHashValue() const
{
  return m_parentHash;
}


void DetectorPeakResponse::setParentHashValue( const uint64_t val )
{
  m_parentHash = val;
}


uint64_t DetectorPeakResponse::hashValueWithSource( const DrfSource source ) const
{
  return computeHashValue( source );
}


void DetectorPeakResponse::computeHash()
{
  m_hash = computeHashValue( m_efficiencySource );
}//void computeHash()


namespace
{
  /** Feeds a value at float precision (~7 significant digits) - for a number that is computed rather than
   read, whose last bits can depend on the compiler and math library.  (Rounding a double to the nearest
   float is exact IEEE arithmetic, so the same on every platform.) */
  void add_rounded( ceelo::ContentHasher &hasher, const double value )
  {
    hasher.number( static_cast<float>(value) );
  }


  /** Feeds `text` with every number in it rounded by #add_rounded, and everything else as it is.  A number is
   exactly `[+-]digits[.digits][(e|E)[+-]digits]` (or with no digits before the point) not preceded by a word
   character - so the "3" of "U3O8" stays text, and "6061-T6" or "5-10" keep their every character. */
  void add_text_rounding_numbers( ceelo::ContentHasher &hasher, const std::string &text )
  {
    const auto is_digit = []( const char c ){ return std::isdigit( static_cast<unsigned char>(c) ) != 0; };
    const auto is_word_char = []( const char c ){ return std::isalnum( static_cast<unsigned char>(c) ) || (c == '_'); };

    // The end of the number starting at `pos`, or `pos` itself if none does.
    const auto number_end = [&]( size_t pos ) -> size_t {
      const size_t start = pos;
      if( (pos < text.size()) && ((text[pos] == '+') || (text[pos] == '-')) )
        ++pos;
      size_t num_digits = 0;
      while( (pos < text.size()) && is_digit( text[pos] ) )
        ++pos, ++num_digits;
      if( (pos < text.size()) && (text[pos] == '.') )
      {
        ++pos;
        while( (pos < text.size()) && is_digit( text[pos] ) )
          ++pos, ++num_digits;
      }
      if( !num_digits )
        return start;
      if( (pos < text.size()) && ((text[pos] == 'e') || (text[pos] == 'E')) )
      {
        size_t exp_pos = pos + 1;
        if( (exp_pos < text.size()) && ((text[exp_pos] == '+') || (text[exp_pos] == '-')) )
          ++exp_pos;
        if( (exp_pos < text.size()) && is_digit( text[exp_pos] ) )
        {
          pos = exp_pos;
          while( (pos < text.size()) && is_digit( text[pos] ) )
            ++pos;
        }
      }
      // Run into a word or another number ("1.0.14", "6061-T6"): not a number on its own.
      if( (pos < text.size()) && (is_word_char( text[pos] ) || (text[pos] == '.')) )
        return start;
      return pos;
    };//number_end

    size_t text_start = 0, pos = 0;
    while( pos < text.size() )
    {
      const size_t end = ((pos > 0) && (is_word_char( text[pos-1] ) || (text[pos-1] == '.'))) ? pos : number_end( pos );
      double value = 0.0;
      if( (end == pos) || !SpecUtils::parse_double( text.data() + pos, end - pos, value ) || !std::isfinite(value) )
      {
        ++pos;
        continue;
      }

      hasher.text( text.substr( text_start, pos - text_start ) );
      add_rounded( hasher, value );
      text_start = pos = end;
    }//while( pos < text.size() )

    hasher.text( text.substr( text_start ) );
  }//add_text_rounding_numbers(...)


  /** Feeds what identifies an attached CeeLo response.

   A curve-transfer response, made by ceelo::make_transfer_response with no Monte Carlo (as every shipped
   GADRAS detector is given when it is loaded), is computed by a fixed recipe from things the DRF hash
   already covers - its efficiency curve(s) and geometry.  Its tables come out of exp/log and fused
   multiply-adds, whose last bits can differ between compilers and math libraries, so it is identified by
   its recipe instead: the geometry it was traced through and the transfer settings, each number at float
   precision (#add_rounded), since even those include computed values (a crystal radius, a material's mass
   fractions and density) - and by its tables quantized, for the anchor they were made against.

   A response that is data of its own - Monte Carlo generated, grounded on measured points, or given Monte
   Carlo near-field tables - is identified by its whole content (ceelo::DetectorResponse::content_hash): it
   is stored, and its XML reproduces it bit for bit.
   */
  void add_ceelo_response_identity( ceelo::ContentHasher &hasher, const ceelo::DetectorResponse &resp )
  {
    const ceelo::ResponseProvenance &prov = resp.provenance;
    const bool is_recipe_only = (prov.method == ceelo::ProductionMethod::CurveTransfer)
                                && (resp.grounding.empty() || resp.grounding.curve_derived)
                                && resp.near_field.empty() && resp.back_near_field.empty()
                                && (resp.tot_eff.tier != ceelo::TotEffTier::EtaTotTable)
                                && resp.tot_eff.near_field.empty() && resp.tot_eff.back_near_field.empty();
    if( !is_recipe_only )
    {
      hasher.tag( "ResponseContent" );
      hasher.integer( static_cast<int64_t>(resp.content_hash()) );
      return;
    }

    hasher.tag( "CurveTransfer" );
    add_text_rounding_numbers( hasher, resp.descriptor.to_xml_string() );
    hasher.integer( static_cast<int64_t>(prov.profile) );
    hasher.integer( prov.kernel_n_rays );
    hasher.integer( static_cast<int64_t>(resp.tot_eff.tier) );
    for( const double v : { prov.fep_window_keV, prov.valid_e_min_keV, prov.valid_e_max_keV,
                            resp.efficiency_scale, resp.scatter_in_recapture,
                            resp.floors.fep_far, resp.floors.fep_near, resp.floors.tot_far, resp.floors.tot_near } )
      add_rounded( hasher, v );
    add_rounded( hasher, resp.floors.near_regime_a );
    const auto add_transfer_model = [&hasher]( const ceelo::SigmaTransferModel &t ){
      for( const double v : { t.far_onaxis, t.offaxis_mid, t.offaxis_low_e, t.low_e_ref_keV,
                              t.mid_e_ref_keV, t.near_contact, t.near_gate_a, t.offaxis_s2_half } )
        add_rounded( hasher, v );
    };
    hasher.flag( resp.model_transfer.has_value() );
    if( resp.model_transfer )
      add_transfer_model( *resp.model_transfer );

    // What the transfer was anchored on - a typed reference distance, or an imported grid it replaced - is in
    //  neither the DRF nor the settings above, only in the tables it produced.  So those go in too, their logs
    //  quantized to 1e-5 (0.001%): a different anchor moves them far more, a last-bit difference between
    //  platforms cannot (measured: no difference at all with and without fused multiply-adds).
    const auto add_quantized_logs = [&hasher]( const std::vector<double> &ln_values ){
      hasher.integer( static_cast<int64_t>( ln_values.size() ) );
      for( const double v : ln_values )
        hasher.integer( std::isfinite(v) ? static_cast<int64_t>( std::llround( 1.0E5 * v ) )
                                         : std::numeric_limits<int64_t>::min() );
    };
    const auto add_rounded_all = [&hasher]( const std::vector<double> &values ){
      hasher.integer( static_cast<int64_t>( values.size() ) );
      for( const double v : values )
        add_rounded( hasher, v );
    };
    add_rounded_all( resp.eta_fep.energies_keV );
    add_rounded_all( resp.eta_fep.cos_thetas );
    add_rounded_all( resp.eta_fep.phis_deg );
    add_quantized_logs( resp.eta_fep.ln_eta );
    add_rounded_all( resp.tot_eff.b_energies_keV );
    add_quantized_logs( resp.tot_eff.ln_b );
    hasher.flag( !resp.grounding.empty() );
    if( !resp.grounding.empty() )
    {
      add_quantized_logs( resp.grounding.knot_ln_energies );
      add_quantized_logs( resp.grounding.ln_k );
      add_rounded_all( resp.grounding.cov );
      add_rounded( hasher, resp.grounding.line_frac_sigma );
      add_transfer_model( resp.grounding.transfer );
    }
  }//add_ceelo_response_identity(...)
}//namespace


bool DetectorPeakResponse::hasContentNewerThanV1014() const
{
  // Exactly what the v1.0.14 hash did not cover (#legacyHashValue), and v1.0.14 could not store.
  //  (#m_resolutionUncerts is not here: v1.0.14 stored and imported them, without hashing them, so
  //  detectors with them must keep their v1.0.14 hash.)
  const std::shared_ptr<const DetectorEfficiencyUncert> eff_uncert = m_efficiency->uncertainty();
  return (eff_uncert && !eff_uncert->isEmpty())
         || m_totalEfficiency
         || (m_measuredPoints && !m_measuredPoints->empty())
         || m_ceeloResponse
         || m_geometry
         || !m_fixedGeomSetupXml.empty()
         || m_efficiencyMultiple.has_value();
}//bool hasContentNewerThanV1014() const


uint64_t DetectorPeakResponse::computeHashValue( const DrfSource source ) const
{
  // A detector InterSpec v1.0.14 could have stored keeps the hash it gave it; one with anything newer
  //  gets a hash that is the same on every platform (#stableHashValue).
  return hasContentNewerThanV1014() ? stableHashValue( source ) : legacyHashValue( source );
}//uint64_t computeHashValue( const DrfSource source ) const


uint64_t DetectorPeakResponse::legacyHashValue( const DrfSource source ) const
{
  // FROZEN: these values, in this order, through boost::hash_combine, are the identity v1.0.14 gave a
  //  detector, kept in users' databases and parent-hash lineage.  Its dependence on the platform's
  //  std::size_t and the Boost version (>= 1.81 changed the algorithm) is part of what was stored, so it
  //  must not be "fixed" either.  New content belongs in #stableHashValue (and #hasContentNewerThanV1014).
  assert( !hasContentNewerThanV1014() );

  std::size_t seed = 0;

  // Note: the full-energy efficiency lives in #m_efficiency now, but the hash
  //  must combine the same values in the same order as before the fold, so
  //  every existing DRF keeps its hash (and parent-hash lineage).
  const DetectorEfficiencyCurve &eff = *m_efficiency;

  boost::hash_combine( seed, m_name );
  boost::hash_combine( seed, m_description );

  boost::hash_combine( seed, m_detectorDiameter );
  if( m_detectorSetback > 0.0 )
    boost::hash_combine( seed, m_detectorSetback );
  boost::hash_combine( seed, eff.energyUnits() );
  boost::hash_combine( seed, m_resolutionForm );
  for( const float val : m_resolutionCoeffs )
    boost::hash_combine( seed, val );

  boost::hash_combine( seed, source );
  boost::hash_combine( seed, eff.form() );

  for( const EnergyEfficiencyPair &a : eff.energyEfficiencies() )
  {
    boost::hash_combine( seed, a.energy );
    boost::hash_combine( seed, a.efficiency );
  }

  boost::hash_combine( seed, eff.formula() );

  for( const float val : eff.expOfLogPowerSeriesCoeffs() )
    boost::hash_combine( seed, val );

  for( const float val : eff.expOfLogPowerSeriesUncerts() )
    boost::hash_combine( seed, val );

  //For legacy DRFs (pre 1.0.4 / 20190527) that dont have DRF source info,
  //  lower/upper energies, and m_flags, dont change the hash.
  if( m_lowerEnergy != 0.0 || m_upperEnergy != 0.0 )
  {
    boost::hash_combine( seed, m_lowerEnergy );
    boost::hash_combine( seed, m_upperEnergy );
  }
  
  //Dont hash based on m_createdUtc or m_lastUsed

  if( m_geomType != EffGeometryType::FarFieldIntrinsic )
    boost::hash_combine( seed, m_geomType );
  
  switch( m_geomType )
  {
    case EffGeometryType::FarFieldIntrinsic:
      break;
      
    case EffGeometryType::FarFieldAbsolute:
      boost::hash_combine( seed, m_absoluteEfficiencyDistance );
      boost::hash_combine( seed, m_absEffCorrectForAirAtten );
      break;
    
    case EffGeometryType::FixedGeomTotalAct:
    case EffGeometryType::FixedGeomActPerCm2:
    case EffGeometryType::FixedGeomActPerM2:
    case EffGeometryType::FixedGeomActPerGram:
      break;
  }//switch( m_geomType )

  return seed;
}//uint64_t legacyHashValue( const DrfSource source ) const


uint64_t DetectorPeakResponse::stableHashValue( const DrfSource source ) const
{
  // Free of compatibility constraints (only detectors with content newer than v1.0.14 get it): arrays go
  //  in with their length and optional parts with a presence flag.  But only what the detector IS goes
  //  in - a value that means nothing in its state (an absolute-efficiency distance on an intrinsic curve,
  //  the disabled flag without a geometry) is left out, as it need not survive a save, a URL or a copy.
  //  Changing what goes in, or its order, changes every such detector's identity.
  ceelo::ContentHasher hasher;
  hasher.tag( "InterSpec DRF" );

  const DetectorEfficiencyCurve &eff = *m_efficiency;

  hasher.text( m_name );
  hasher.text( m_description );
  hasher.number( m_detectorDiameter );
  add_rounded( hasher, m_detectorSetback );  //a double, which released versions keep as a float in the database
  hasher.number( eff.energyUnits() );
  hasher.integer( static_cast<int64_t>(m_resolutionForm) );
  hasher.integer( static_cast<int64_t>(m_resolutionCoeffs.size()) );
  for( const float val : m_resolutionCoeffs )
    hasher.number( val );
  // Only as saved: with one uncertainty per coefficient
  const bool have_res_uncerts = (m_resolutionUncerts.size() == m_resolutionCoeffs.size());
  hasher.integer( static_cast<int64_t>( have_res_uncerts ? m_resolutionUncerts.size() : 0 ) );
  for( size_t i = 0; have_res_uncerts && (i < m_resolutionUncerts.size()); ++i )
    hasher.number( m_resolutionUncerts[i] );

  hasher.integer( static_cast<int64_t>(source) );
  hasher.integer( static_cast<int64_t>(eff.form()) );
  hasher.integer( static_cast<int64_t>(eff.energyEfficiencies().size()) );
  for( const EnergyEfficiencyPair &a : eff.energyEfficiencies() )
  {
    hasher.number( a.energy );
    hasher.number( a.efficiency );
  }
  hasher.text( eff.formula() );
  hasher.integer( static_cast<int64_t>(eff.expOfLogPowerSeriesCoeffs().size()) );
  for( const float val : eff.expOfLogPowerSeriesCoeffs() )
    hasher.number( val );
  hasher.integer( static_cast<int64_t>(eff.expOfLogPowerSeriesUncerts().size()) );
  for( const float val : eff.expOfLogPowerSeriesUncerts() )
    hasher.number( val );

  add_rounded( hasher, m_lowerEnergy );
  add_rounded( hasher, m_upperEnergy );
  hasher.integer( static_cast<int64_t>(m_geomType) );
  if( m_geomType == EffGeometryType::FarFieldAbsolute )
  {
    add_rounded( hasher, m_absoluteEfficiencyDistance );  //a double, which released versions keep as a float in the database
    hasher.flag( m_absEffCorrectForAirAtten );
  }

  const std::shared_ptr<const DetectorEfficiencyUncert> eff_uncert = eff.uncertainty();
  hasher.flag( eff_uncert && !eff_uncert->isEmpty() );
  if( eff_uncert && !eff_uncert->isEmpty() )
    eff_uncert->appendToHash( hasher );

  hasher.flag( !!m_totalEfficiency );
  if( m_totalEfficiency )
    m_totalEfficiency->appendToHash( hasher );

  hasher.flag( m_measuredPoints && !m_measuredPoints->empty() );
  if( m_measuredPoints && !m_measuredPoints->empty() )
    m_measuredPoints->appendToHash( hasher );

  // The response; or, without one, the stated geometry.  An imported grid stays on its imported
  //  geometry, so a geometry the user edited is not covered by the response's identity - but it is what
  //  Monte Carlo runs use (#monteCarloGeometry).
  hasher.flag( !!m_ceeloResponse );
  if( m_ceeloResponse )
    add_ceelo_response_identity( hasher, *m_ceeloResponse );
  const bool hash_geometry = m_geometry && (!m_ceeloResponse || geometryModifiedFromImport());
  hasher.flag( hash_geometry );
  if( hash_geometry )
    add_text_rounding_numbers( hasher, m_geometry->to_xml_string() );
  hasher.flag( geometryDisabled() );

  hasher.text( m_fixedGeomSetupXml );

  // Only when stored here; an attached response's scale is part of its identity above.
  hasher.flag( m_efficiencyMultiple.has_value() );
  if( m_efficiencyMultiple )
    add_rounded( hasher, *m_efficiencyMultiple );

  return hasher.value();
}//uint64_t stableHashValue( const DrfSource source ) const


//isValid(): Tells wether or not this DetectorPeakResponse has been properly
//  defined and can be used
bool DetectorPeakResponse::isValid() const
{
  return m_efficiency && m_efficiency->isValid();
}//bool isValid() const


//hasResolutionInfo(): Tells whether or not this DetectorPeakResponse has
//  (valid) detector resolution information
bool DetectorPeakResponse::hasResolutionInfo() const
{
  switch( m_resolutionForm )
  {
    case kGadrasResolutionFcn:
      return (m_resolutionCoeffs.size() == 3);
    case kSqrtEnergyPlusInverse:
      return (m_resolutionCoeffs.size() == 3);
    case kConstantPlusSqrtEnergy:
      return (m_resolutionCoeffs.size() == 2);
    case kSqrtPolynomial:
      return !m_resolutionCoeffs.empty();
    case kNumResolutionFnctForm:
      return false;
  }//switch( m_resolutionForm )
  
  return false;
}//bool hasResolutionInfo() const


//reset(): clears all data, and causes isValid() to return false
void DetectorPeakResponse::reset()
{
  m_name.clear();
  m_description.clear();
  m_detectorDiameter = 0.0;
  m_detectorSetback = 0.0;
  m_resolutionForm = kNumResolutionFnctForm;
  m_resolutionCoeffs.clear();
  m_efficiency = std::make_shared<DetectorEfficiencyCurve>();
  m_hash = m_parentHash = 0;
  m_flags = 0;
  m_lowerEnergy = m_upperEnergy = 0.0;
  m_efficiencySource = DrfSource::UnknownDrfSource;
  m_createdUtc = m_lastUsedUtc = 0;
  m_geomType = EffGeometryType::FarFieldIntrinsic;
  m_totalEfficiency.reset();
  assignCeeloResponse( nullptr );
  m_efficiencyMultiple.reset();  //after detaching, which would have kept the response's scale
  m_geometry.reset();
  m_geometryDisabled = false;
  m_measuredPoints.reset();
  m_appearance.reset();
  m_pileupResolvingTime.reset();
  m_unreadDrfExtra.reset();
}//void reset()


bool DetectorPeakResponse::operator==( const DetectorPeakResponse &rhs ) const
{
  if( isValid() != rhs.isValid() )
    return false;
  return (m_name==rhs.m_name
          && m_description==rhs.m_description
          && fabs(m_detectorDiameter-rhs.m_detectorDiameter)<0.000001
          && fabs(m_detectorSetback-rhs.m_detectorSetback)<0.000001
          && m_resolutionForm==rhs.m_resolutionForm
          && m_resolutionCoeffs==rhs.m_resolutionCoeffs
          && (*m_efficiency == *rhs.m_efficiency)
          && m_hash==rhs.m_hash
          && m_parentHash==rhs.m_parentHash
          && m_lowerEnergy==rhs.m_lowerEnergy
          && m_upperEnergy==rhs.m_upperEnergy
          //m_createdUtc
          //m_lastUsedUtc
          && m_geomType==rhs.m_geomType
          && (efficiencyMultiple() == rhs.efficiencyMultiple())
          && ((!m_peakFitDetPrefs && !rhs.m_peakFitDetPrefs)
              || (m_peakFitDetPrefs && rhs.m_peakFitDetPrefs
                  && (*m_peakFitDetPrefs == *rhs.m_peakFitDetPrefs)))
          && ((!m_appearance && !rhs.m_appearance)
              || (m_appearance && rhs.m_appearance && (*m_appearance == *rhs.m_appearance)))
          && (m_pileupResolvingTime == rhs.m_pileupResolvingTime)
          && ((!m_totalEfficiency && !rhs.m_totalEfficiency)
              || (m_totalEfficiency && rhs.m_totalEfficiency
                  && (*m_totalEfficiency == *rhs.m_totalEfficiency)))
          && ((!m_measuredPoints && !rhs.m_measuredPoints)
              || (m_measuredPoints && rhs.m_measuredPoints
                  && (*m_measuredPoints == *rhs.m_measuredPoints)))
          && ((m_ceeloResponse == rhs.m_ceeloResponse)   //same instance (or both none): no need to hash
              || (m_ceeloResponse && rhs.m_ceeloResponse
                  && (m_ceeloResponse->content_hash() == rhs.m_ceeloResponse->content_hash())))
          // `storedGeometry()`, not `m_geometry`: a response carries its own descriptor, which is
          //  what it prefers, and a DRF assembled in memory need not have it copied into
          //  `m_geometry` as well.  Comparing the raw member reports every round-tripped MC-backed
          //  detector as changed.  (Not `geometry()`, which hides a disabled one.)
          && ((!storedGeometry() && !rhs.storedGeometry())
              || (storedGeometry() && rhs.storedGeometry()
                  && (storedGeometry()->to_xml_string() == rhs.storedGeometry()->to_xml_string())))
          && (geometryDisabled() == rhs.geometryDisabled())
          && (geometryModifiedFromImport() == rhs.geometryModifiedFromImport())
          && (!geometryModifiedFromImport()
              || (m_geometry->to_xml_string() == rhs.m_geometry->to_xml_string()))
          );
}//operator==


shared_ptr<const PeakFitDetPrefs> DetectorPeakResponse::peakFitDetPrefs() const
{
  return m_peakFitDetPrefs;
}//peakFitDetPrefs()


void DetectorPeakResponse::setPeakFitDetPrefs( shared_ptr<const PeakFitDetPrefs> prefs )
{
#if( ALLOW_USE_LEGACY_ROI_CONTINUUM_RULES )
  // The legacy ROI rules are the user's choice, not a property of the detector, so a DRF never
  //  carries them (a spectrum takes them from the user preference when it takes the DRF's prefs).
  if( prefs && prefs->m_legacy_roi_rules )
  {
    const shared_ptr<PeakFitDetPrefs> without_legacy = make_shared<PeakFitDetPrefs>( *prefs );
    without_legacy->m_legacy_roi_rules = false;
    prefs = without_legacy;
  }
#endif

  m_peakFitDetPrefs = prefs;
}//setPeakFitDetPrefs(...)


shared_ptr<const DrfAppearance> DetectorPeakResponse::appearance() const
{
  return m_appearance;
}//appearance()


void DetectorPeakResponse::setAppearance( shared_ptr<const DrfAppearance> appearance )
{
  if( appearance && appearance->empty() )
    appearance.reset();
  m_appearance = appearance;
}//setAppearance(...)


bool DetectorPeakResponse::PileupResolvingTime::operator==( const PileupResolvingTime &rhs ) const
{
  return (value == rhs.value) && (uncert == rhs.uncert) && (fromSumPeaks == rhs.fromSumPeaks)
         && (fitValue == rhs.fitValue) && (fitUncert == rhs.fitUncert);
}


const std::optional<DetectorPeakResponse::PileupResolvingTime> &DetectorPeakResponse::pileupResolvingTime() const
{
  return m_pileupResolvingTime;
}//pileupResolvingTime()


void DetectorPeakResponse::setPileupResolvingTime( const std::optional<PileupResolvingTime> &tau )
{
  if( tau && (!(tau->value > 0.0) || !std::isfinite(tau->value)
              || !(tau->uncert >= 0.0) || !std::isfinite(tau->uncert)
              || !(tau->fitValue >= 0.0) || !std::isfinite(tau->fitValue)
              || !(tau->fitUncert >= 0.0) || !std::isfinite(tau->fitUncert)) )
    throw runtime_error( "DetectorPeakResponse::setPileupResolvingTime: invalid resolving time" );

  m_pileupResolvingTime = tau;
}//setPileupResolvingTime(...)


shared_ptr<const DetectorEfficiencyUncert> DetectorPeakResponse::efficiencyUncert() const
{
  return m_efficiency ? m_efficiency->uncertainty() : nullptr;
}//efficiencyUncert()


void DetectorPeakResponse::setEfficiencyUncert( shared_ptr<const DetectorEfficiencyUncert> uncert )
{
  if( uncert && uncert->isEmpty() )
    uncert.reset();

  // Copy-on-write: build a fresh curve carrying the new uncertainty.
  shared_ptr<DetectorEfficiencyCurve> curve = m_efficiency
                ? make_shared<DetectorEfficiencyCurve>( *m_efficiency )
                : make_shared<DetectorEfficiencyCurve>();
  curve->setUncertainty( uncert );
  m_efficiency = curve;
  computeHash();
}//setEfficiencyUncert(...)


vector<double> DetectorPeakResponse::efficiencyFracCovariance( const vector<double> &energies,
                                                               vector<double> *model_part ) const
{
  if( m_ceeloResponse )
  {
    // The far-field on-axis query intrinsicEfficiencyEval takes its sigma from.
    const Eigen::Vector3d pos = CeeLoUtils::farFieldSourcePosition( m_ceeloResponse->descriptor );
    return m_ceeloResponse->frac_covariance( energies, pos, *ceeloCache().quadrature( pos ),
                                             model_part );
  }

  // The curve picks between the coefficient covariance and the node covariance per its
  //  representation - see DetectorEfficiencyCurve::fracCovariance.  All of it is data-derived, so
  //  the model part is all zeros - but it must still be SIZED, or a caller reusing a vector across
  //  calls is left holding the previous answer.
  const vector<double> cov = m_efficiency ? m_efficiency->fracCovariance( energies )
                                          : vector<double>{};
  if( model_part )
    model_part->assign( cov.size(), 0.0 );
  return cov;
}//efficiencyFracCovariance(...)


vector<double> DetectorPeakResponse::efficiencyFracCovariance( const vector<double> &energies,
                                                               const double theta,
                                                               const double phi,
                                                               const double distance,
                                                               vector<double> *model_part ) const
{
  // A fixed-geometry DRF has no query geometry to speak of, and #fepEfficiencyEval short-circuits
  //  to the intrinsic (far-field) evaluation for one; the covariance must follow it there, or the
  //  two would disagree for a fixed-geometry DRF that also carries a response.
  if( m_ceeloResponse && !isFixedGeometry() )
  {
    // `distance` is from the detector face - InterSpec's one convention - so the query position is
    //  formed exactly as fepEfficiencyEval forms it.
    const Eigen::Vector3d pos = CeeLoUtils::sourcePositionFromFace( m_ceeloResponse->descriptor,
                                                    theta, phi, distance / PhysicalUnits::cm );
    return m_ceeloResponse->frac_covariance( energies, pos, *ceeloCache().quadrature( pos ),
                                             model_part );
  }

  // The legacy curve path ignores the geometry (coefficient and node covariance alike).
  return efficiencyFracCovariance( energies, model_part );
}//efficiencyFracCovariance(...)


bool DetectorPeakResponse::hasTotalEfficiency() const
{
  return !!m_totalEfficiency;
}//hasTotalEfficiency()


bool DetectorPeakResponse::hasAnyTotalEfficiencyInfo() const
{
  if( m_totalEfficiency )
    return true;

  // Most CeeLo responses carry a total-efficiency payload, but not all do: an
  //  FEP-only characterization, or a curve transfer whose source DRF had no
  //  total curve, leaves the tier at `NotCharacterized`, where eps_total
  //  refuses (0, flagged NeedsMc) rather than returning a number.  Answering
  //  "yes" for those let cascade summing run off an uncharacterized total.
  return ( m_ceeloResponse && m_ceeloResponse->tot_eff.characterized() );
}//hasAnyTotalEfficiencyInfo()


const string &DetectorPeakResponse::fixedGeometrySetupXml() const
{
  return m_fixedGeomSetupXml;
}


void DetectorPeakResponse::setFixedGeometrySetupXml( const std::string &xml )
{
  m_fixedGeomSetupXml = xml;
  computeHash();
}


shared_ptr<const DetectorEfficiencyCurve> DetectorPeakResponse::totalEfficiencyCurve() const
{
  return m_totalEfficiency;
}//totalEfficiencyCurve()


void DetectorPeakResponse::setTotalEfficiencyCurve( shared_ptr<const DetectorEfficiencyCurve> curve )
{
  if( curve && !curve->isValid() )
    throw runtime_error( "DetectorPeakResponse::setTotalEfficiencyCurve: invalid curve" );

  m_totalEfficiency = curve;
  computeHash();
}//setTotalEfficiencyCurve(...)


float DetectorPeakResponse::totalIntrinsicEfficiency( const float energy ) const
{
  if( !m_totalEfficiency )
    throw runtime_error( "DetectorPeakResponse::totalIntrinsicEfficiency:"
                         " no total efficiency defined" );

  // The curve is the one element's; see #efficiencyMultiple.
  return static_cast<float>( efficiencyMultiple() * m_totalEfficiency->efficiency( energy ) );
}//totalIntrinsicEfficiency(...)


double DetectorPeakResponse::curveTotalToPeak( const float energy ) const
{
  if( !m_totalEfficiency || !isValid() )
    return 0.0;

  // A curve that gives no positive total here says nothing about the total - the same rule the
  //  volumetric partner legs apply to their tables of these two curves (build_cascade_fields).
  const double fep = farFieldIntrinsicEfficiency( energy );
  const double total = totalIntrinsicEfficiency( energy );
  if( !(fep > 0.0) || !(total > 0.0) || !std::isfinite(fep) || !std::isfinite(total) )
    return 0.0;

  return std::max( 1.0, total / fep );
}//curveTotalToPeak(...)


double DetectorPeakResponse::totalEfficiency( const float energy, const double dist ) const
{
  // Mirrors #efficiency: dispatches to an attached response.  The predicate is widened from
  //  `m_totalEfficiency` to #hasAnyTotalEfficiencyInfo so a response-backed DRF stops throwing,
  //  but a DRF with NO total-efficiency information still does - #totalEfficiencyEval's
  //  {0,0,NeedsMc} would turn a cascade-summing correction the caller asked for into a silent
  //  no-op, which is the failure this throw was protecting against.
  if( !hasAnyTotalEfficiencyInfo() )
    throw runtime_error( "DetectorPeakResponse::totalEfficiency:"
                         " no total efficiency defined" );

  return totalEfficiencyEval( energy, 0.0, 0.0, dist ).value;
}//totalEfficiency(...)


float DetectorPeakResponse::totalIntrinsicEfficiencyAny( const float energy ) const
{
  if( m_totalEfficiency )
    return totalIntrinsicEfficiency( energy );

  if( m_ceeloResponse && m_ceeloResponse->tot_eff.characterized() )
  {
    // Back the intrinsic total out of a far-field absolute evaluation, where
    //  eps_total ~= (solid angle) x (intrinsic total).
    // The SAME far-field distance #intrinsicEfficiencyEval uses for the FEP - through the one
    //  shared definition, so the two cannot drift apart.  20a is not converged for the total,
    //  whose effective interaction depth is the whole crystal rather than the first attenuation
    //  length: it reads ~4.7% low at 662 keV and ~5.7% at 2.6 MeV, and that error would ride into
    //  both the peak-to-total the General tab prints and the cascade-summing correction.
    const double d_cm = CeeLoUtils::farFieldDistanceCm( m_ceeloResponse->descriptor );
    const Eigen::Vector3d pos = CeeLoUtils::sourcePositionFromFace( m_ceeloResponse->descriptor,
                                                                    0.0, 0.0, d_cm );
    const ceelo::EffResult tot = m_ceeloResponse->eps_total_at( energy, pos,
                                                                *ceeloCache().quadrature( pos ) );
    const double omega = fractionalSolidAngle( m_detectorDiameter,
                                d_cm*PhysicalUnits::cm + m_detectorSetback );
    return (omega > 0.0) ? static_cast<float>( tot.value / omega ) : 0.0f;
  }//if( m_ceeloResponse )

  return 0.0f;
}//totalIntrinsicEfficiencyAny(...)


shared_ptr<const ceelo::DetectorResponse> DetectorPeakResponse::ceeloResponse() const
{
  return m_ceeloResponse;
}//ceeloResponse()


void DetectorPeakResponse::setCeeloResponse( shared_ptr<const ceelo::DetectorResponse> response )
{
  // Detaching a response: keep the geometry it was ray-traced for, unless one was stated
  //  separately.  Otherwise the detector forgets what it physically is (a Detector.dat's shape, an
  //  ANGLE model, the Create-DRF geometry) the moment it is put back on the flat-disk model, and no
  //  response can ever be attached to it again.
  //
  //  Not for a fixed-geometry DRF: nothing will ever ray-trace it (see MakeFixedGeomResponse, which
  //  detaches as part of the conversion), so the descriptor would be dead weight that changes the
  //  converted detector's identity.
  if( !response && m_ceeloResponse && !m_geometry && !isFixedGeometry() )
    m_geometry = make_shared<const ceelo::GeometryDescriptor>( m_ceeloResponse->descriptor );

  assignCeeloResponse( response );
  computeHash();
}//setCeeloResponse(...)


shared_ptr<const ceelo::GeometryDescriptor> DetectorPeakResponse::geometry() const
{
  return geometryDisabled() ? nullptr : storedGeometry();
}//geometry()


shared_ptr<const ceelo::GeometryDescriptor> DetectorPeakResponse::storedGeometry() const
{
  // A generated response was ray-traced for a specific geometry; that one wins.  Aliasing
  //  shared_ptr, so the returned descriptor lives as long as the response holding it.
  if( m_ceeloResponse )
    return shared_ptr<const ceelo::GeometryDescriptor>( m_ceeloResponse,
                                                        &m_ceeloResponse->descriptor );
  return m_geometry;
}//storedGeometry()


void DetectorPeakResponse::setGeometry( shared_ptr<const ceelo::GeometryDescriptor> geometry )
{
  m_geometry = std::move( geometry );
  computeHash();
}//setGeometry(...)


bool DetectorPeakResponse::hasImportedGrid() const
{
  return DetEffG2kPar::isGridResponse( m_ceeloResponse );
}//hasImportedGrid()


shared_ptr<const ceelo::GeometryDescriptor> DetectorPeakResponse::monteCarloGeometry() const
{
  if( m_geometry && hasImportedGrid() )
    return m_geometry;
  return storedGeometry();
}//monteCarloGeometry()


bool DetectorPeakResponse::geometryModifiedFromImport() const
{
  return m_geometry && hasImportedGrid()
         && (m_geometry->to_xml_string() != m_ceeloResponse->descriptor.to_xml_string());
}//geometryModifiedFromImport()


bool DetectorPeakResponse::geometryDisabled() const
{
  // Only a stated geometry can be switched off, and an attached response IS the geometry modeled.
  return (m_geometryDisabled && m_geometry && !m_ceeloResponse);
}//geometryDisabled()


void DetectorPeakResponse::setGeometryDisabled( const bool disabled )
{
  m_geometryDisabled = disabled;
  computeHash();
}//setGeometryDisabled(...)


shared_ptr<const MeasuredDrfPoints> DetectorPeakResponse::measuredPoints() const
{
  return m_measuredPoints;
}//measuredPoints()


void DetectorPeakResponse::setMeasuredPoints( shared_ptr<const MeasuredDrfPoints> points )
{
  if( points && points->empty() )
    points.reset();
  m_measuredPoints = points;
  computeHash();
}//setMeasuredPoints(...)


const char *DetectorPeakResponse::effFlagName( const EffFlag flag )
{
  switch( flag )
  {
    case EffFlag::Ok:                    return "ok";
    case EffFlag::GroundingExtrapolated: return "grounding extrapolated";
    case EffFlag::OutOfRangeClamped:     return "out-of-range clamped";
    case EffFlag::NearFieldUnmodeled:    return "near-field unmodeled";
    case EffFlag::Shadowed:              return "collimator shadowed";
    case EffFlag::NeedsMc:               return "needs bespoke MC";
  }//switch( flag )

  assert( 0 );
  return "unknown";
}//effFlagName(...)


const char *DetectorPeakResponse::effFlagDescription( const EffFlag flag )
{
  switch( flag )
  {
    case EffFlag::Ok:
      return "ok";

    // Inside the energy range the response models, but past the energies the measured points
    //  constrain k(E) over: the modeled shape, with k held at its nearest knot.
    case EffFlag::GroundingExtrapolated: return "past measured energies";

    // The query fell outside the energy (or angle) range the response actually models - past its
    //  validated energy range, or past the tabulated eta nodes.  The value is the nearest modeled
    //  one held constant, not a computed one.
    case EffFlag::OutOfRangeClamped:  return "extrapolated";

    case EffFlag::NearFieldUnmodeled: return "no near-field model";
    case EffFlag::Shadowed:           return "collimator shadowed";
    case EffFlag::NeedsMc:            return "unreliable - needs MC";
  }//switch( flag )

  assert( 0 );
  return "unknown";
}//effFlagDescription(...)


DetectorPeakResponse::EffFlag DetectorPeakResponse::effFlagFromCeelo( const ceelo::ResponseFlag flag )
{
  switch( flag )
  {
    case ceelo::ResponseFlag::Ok:                    return DetectorPeakResponse::EffFlag::Ok;
    case ceelo::ResponseFlag::GroundingExtrapolated: return DetectorPeakResponse::EffFlag::GroundingExtrapolated;
    case ceelo::ResponseFlag::OutOfRangeClamped:     return DetectorPeakResponse::EffFlag::OutOfRangeClamped;
    case ceelo::ResponseFlag::NearFieldUnmodeled:    return DetectorPeakResponse::EffFlag::NearFieldUnmodeled;
    case ceelo::ResponseFlag::Shadowed:              return DetectorPeakResponse::EffFlag::Shadowed;
    case ceelo::ResponseFlag::NeedsMc:               return DetectorPeakResponse::EffFlag::NeedsMc;
  }//switch( flag )

  assert( 0 );
  return DetectorPeakResponse::EffFlag::NeedsMc;
}//effFlagFromCeelo(...)


namespace
{
  /** Maps the CeeLo provenance flag to the DetectorPeakResponse one. */
  DetectorPeakResponse::EffFlag to_eff_flag( const ceelo::ResponseFlag flag )
  {
    return DetectorPeakResponse::effFlagFromCeelo( flag );
  }//to_eff_flag(...)
}//namespace


DetectorPeakResponse::EffEval DetectorPeakResponse::intrinsicEfficiencyEval( const float energy ) const
{
  EffEval answer;

  if( m_ceeloResponse )
  {
    // Intrinsic = absolute / geometric solid angle, in the true far field of the
    //  parameterized response (the near-field effects - where in the crystal gammas interact,
    //  side entry - all vanish there, so the setback drops out).  Two DIFFERENT radii, deliberately:
    //   - the far-field DISTANCE is set by `transverse_half_extent()`, which is about the
    //     whole object (crystal + dead layer + endcaps + any collimator) - that is the
    //     scale the inverse-square limit has to clear;
    //   - the SOLID ANGLE is the ACTIVE crystal face's (CeeLoUtils::activeFaceRadius: less the
    //     side dead layer; the equal-area circle for a box), so "intrinsic" is per photon
    //     arriving at the detector face over the active crystal - the disk
    //     CeeLoUtils::setLegacyEfficiencyFromResponse and Make Detector Response record as
    //     #m_detectorDiameter, which #efficiency multiplies back in.
    const Eigen::Vector3d pos = CeeLoUtils::farFieldSourcePosition( m_ceeloResponse->descriptor );
    const ceelo::EffResult res = m_ceeloResponse->eps_fep_at( energy, pos,
                                                              *ceeloCache().quadrature( pos ) );
    const double omega = CeeLoUtils::farFieldActiveFaceSolidAngle( m_ceeloResponse->descriptor );

    answer.value = (omega > 0.0) ? (res.value / omega) : 0.0;
    answer.sigma = (omega > 0.0) ? (res.sigma / omega) : 0.0;
    answer.sigmaModel = (omega > 0.0) ? (res.sigma_model / omega) : 0.0;
    answer.flag = to_eff_flag( res.flag );
    return answer;
  }//if( m_ceeloResponse )

  answer.value = farFieldIntrinsicEfficiency( energy );

  if( m_efficiency )
  {
    const vector<double> sig = m_efficiency->fracUncertainties( { static_cast<double>(energy) } );
    if( sig.size() == 1 )
      answer.sigma = answer.value * sig[0];
  }

  if( ((m_lowerEnergy != 0.0) || (m_upperEnergy != 0.0))
      && ((energy < m_lowerEnergy) || (energy > m_upperEnergy)) )
    answer.flag = EffFlag::OutOfRangeClamped;

  return answer;
}//intrinsicEfficiencyEval(...)


DetectorPeakResponse::EffEval DetectorPeakResponse::efficiencyEval( const float energy,
                                                                    const double distance ) const
{
  return fepEfficiencyEval( energy, 0.0, 0.0, distance );
}//efficiencyEval(...)


DetectorPeakResponse::EffEval DetectorPeakResponse::fepEfficiencyEval( const float energy,
                                                        const double theta,
                                                        const double phi,
                                                        const double distance ) const
{
  return fepEfficiencyEval( energy, theta, phi, distance, nullptr );
}//fepEfficiencyEval(...)


DetectorPeakResponse::EffEval DetectorPeakResponse::fepEfficiencyEval( const float energy,
                              const double theta,
                              const double phi,
                              const double distance,
                              const std::shared_ptr<const PositionedQuadrature> &quadrature ) const
{
  EffEval answer;

  if( isFixedGeometry() )
    return intrinsicEfficiencyEval( energy );  //distance/angles are meaningless

  if( m_ceeloResponse )
  {
    // `distance` is from the detector face - InterSpec's one convention - so the query position is
    //  formed here (CeeLoUtils::sourcePositionFromFace), never through the descriptor's own
    //  reference point.
    const Eigen::Vector3d pos = CeeLoUtils::sourcePositionFromFace( m_ceeloResponse->descriptor,
                                                    theta, phi, distance / PhysicalUnits::cm );

#if( PERFORM_DEVELOPER_CHECKS )
    if( quadrature && ((quadrature->position - pos).norm() > 1.0E-6) )
    {
      log_developer_error( __func__, "A reused aperture quadrature was traced at a different"
                                     " source position than the one being queried." );
      assert( 0 );
    }
#endif

    // A ray set from a different response instance (another DRF's, or this one's before its
    //  response changed) points at that instance's materials; never evaluate this response on it.
    const bool use_given = (quadrature && (quadrature->response == m_ceeloResponse));
#if( PERFORM_DEVELOPER_CHECKS )
    if( quadrature && !use_given )
      log_developer_error( __func__, "Was handed an aperture quadrature traced for a different"
                                     " response; ignoring it." );
#endif

    // The quadrature is most of the cost of the query and depends only on the position: reuse the
    //  one the caller holds (see #apertureQuadrature), else the one traced here last time.
    const ceelo::EffResult res = use_given
                                   ? m_ceeloResponse->eps_fep_at( energy, pos, *quadrature->quadrature )
                                   : m_ceeloResponse->eps_fep_at( energy, pos,
                                                                  *ceeloCache().quadrature( pos ) );
    answer.value = res.value;
    answer.sigma = res.sigma;
    answer.sigmaModel = res.sigma_model;
    answer.flag = to_eff_flag( res.flag );
    return answer;
  }//if( m_ceeloResponse )

  // Legacy path: theta-blind on-axis evaluation.
  const EffEval intrinsic = intrinsicEfficiencyEval( energy );
  const double fracSolidAngle = fractionalSolidAngle( m_detectorDiameter,
                                                      distance + m_detectorSetback );
  answer.value = fracSolidAngle * intrinsic.value;
  answer.sigma = fracSolidAngle * intrinsic.sigma;
  answer.sigmaModel = fracSolidAngle * intrinsic.sigmaModel;
  answer.flag = intrinsic.flag;

  // The legacy curve cannot model an off-axis response; flag meaningful
  //  off-axis queries so callers can offer an MC characterization.
  if( fabs(theta) > 0.087 )  //~5 degrees
    answer.flag = EffFlag::NeedsMc;

  return answer;
}//fepEfficiencyEval(...)


DetectorPeakResponse::EffEval DetectorPeakResponse::totalEfficiencyEval( const float energy,
                                                        const double theta,
                                                        const double phi,
                                                        const double distance ) const
{
  EffEval answer;

  if( m_ceeloResponse && m_ceeloResponse->tot_eff.characterized() )
  {
    const Eigen::Vector3d pos = CeeLoUtils::sourcePositionFromFace( m_ceeloResponse->descriptor,
                                                    theta, phi, distance / PhysicalUnits::cm );
    const ceelo::EffResult res = m_ceeloResponse->eps_total_at( energy, pos,
                                                                *ceeloCache().quadrature( pos ) );
    answer.value = res.value;
    answer.sigma = res.sigma;
    answer.sigmaModel = res.sigma_model;
    answer.flag = to_eff_flag( res.flag );
    return answer;
  }//if( m_ceeloResponse )

  if( !m_totalEfficiency )
  {
    answer.flag = EffFlag::NeedsMc;
    return answer;
  }

  // An FEP-only response has no total to give (`eps_total` would refuse with 0/NeedsMc), but the
  //  DRF's own curves do have a peak-to-total: put it on the response's full-energy efficiency at
  //  this position, so the total is modeled with the same geometry as the full-energy efficiency -
  //  the flat disk is wrong near the detector, and meaningless beside or behind it.  (A fixed
  //  geometry's curves are the answer for its one setup, response or not.)
  if( m_ceeloResponse && !isFixedGeometry() )
  {
    const double ratio = curveTotalToPeak( energy );
    const EffEval fep = fepEfficiencyEval( energy, theta, phi, distance );
    answer.value = ratio * fep.value;
    answer.sigma = ratio * fep.sigma;
    answer.sigmaModel = ratio * fep.sigmaModel;
    answer.flag = (ratio > 0.0) ? fep.flag : EffFlag::NeedsMc;
    return answer;
  }//if( an FEP-only response )

  // Inlined rather than calling #totalEfficiency, which now delegates back here.
  answer.value = isFixedGeometry()
                   ? totalIntrinsicEfficiency( energy )
                   : fractionalSolidAngle( m_detectorDiameter, distance + m_detectorSetback )
                       * totalIntrinsicEfficiency( energy );
  if( fabs(theta) > 0.087 )
    answer.flag = EffFlag::NeedsMc;

  return answer;
}//totalEfficiencyEval(...)


string DetectorPeakResponse::drfExtraToXmlString() const
{
  const UnreadDrfExtra * const unread = unreadDrfExtra();
  const shared_ptr<const DetectorEfficiencyUncert> eff_uncert = efficiencyForDb().uncertainty();
  const bool have_uncert = (eff_uncert && !eff_uncert->isEmpty());
  const bool have_points = (m_measuredPoints && !m_measuredPoints->empty());
  if( !have_uncert && !m_totalEfficiency && !have_points && !m_ceeloResponse
      && !m_geometry && m_fixedGeomSetupXml.empty() && !m_peakFitDetPrefs && !m_appearance
      && !m_efficiencyMultiple && !m_pileupResolvingTime && !unread )
    return "";

  rapidxml::xml_document<char> doc;
  rapidxml::xml_node<char> *base_node = doc.allocate_node( rapidxml::node_element, "DrfExtra" );
  doc.append_node( base_node );

  if( have_uncert )
    eff_uncert->toXml( base_node, &doc, efficiencyForDb().energyUnits() );

  if( m_totalEfficiency )
    m_totalEfficiency->toXml( base_node, &doc, "TotalEfficiency" );

  if( have_points )
    m_measuredPoints->toXml( base_node, &doc );

  if( m_ceeloResponse )
    append_ceelo_response_node( base_node, &doc, *m_ceeloResponse );

  // The DB has no column for it; only when no response carries it (see #efficiencyMultiple), which one that
  //  could not be read does too.
  const bool unread_response = unread && std::any_of( begin(unread->parts), end(unread->parts),
                  []( const pair<string,string> &part ){ return part.first == "CeeLoResponse"; } );
  if( m_efficiencyMultiple && !unread_response )
  {
    assert( !m_ceeloResponse );
    char buffer[32];
    snprintf( buffer, sizeof(buffer), "%.17g", *m_efficiencyMultiple );
    base_node->append_node( doc.allocate_node( rapidxml::node_element, "EfficiencyMultiple",
                                               doc.allocate_string( buffer ) ) );
  }

  // Written alongside a response as well: a response carries its own descriptor, but detaching one
  //  (Modify Detector Response -> Flat Disk) must not lose the geometry - without this the DRF comes
  //  back with m_geometry null and can never have a response attached again.
  if( m_geometry )
    append_ceelo_geometry_node( base_node, &doc, *m_geometry );

  // Only while in effect, so every other blob is byte-for-byte what it always was; older readers
  //  look nodes up by name, and skip it.
  if( geometryDisabled() )
    base_node->append_node( doc.allocate_node( rapidxml::node_element, "GeometryDisabled", "1" ) );

  if( !m_fixedGeomSetupXml.empty() )
  {
    const char *val = doc.allocate_string( m_fixedGeomSetupXml.c_str(),
                                           m_fixedGeomSetupXml.size() + 1 );
    rapidxml::xml_node<char> *setup = doc.allocate_node( rapidxml::node_element,
                                          "FixedGeomSourceSetup", val,
                                          20, m_fixedGeomSetupXml.size() );
    base_node->append_node( setup );
  }

  // The DB has no other column for these, so without this a DRF read back from the DB (history,
  //  uploaded, or the users default DRF) would lose them - e.g., a GADRAS detector's peak shape.
  if( m_peakFitDetPrefs )
    m_peakFitDetPrefs->toXml( base_node, &doc );

  if( m_appearance )
    m_appearance->toXml( base_node, &doc );

  if( m_pileupResolvingTime )
    append_pileup_node( base_node, &doc, *m_pileupResolvingTime );

  string answer;
  rapidxml::print( std::back_inserter(answer), doc, rapidxml::print_no_indenting );

  // What could not be read goes back as it was, unless something has taken its place since
  string unread_xml;
  for( size_t i = 0; unread && (i < unread->parts.size()); ++i )
  {
    if( !base_node->first_node( unread->parts[i].first.c_str() ) )
      unread_xml += unread->parts[i].second;
  }

  if( !unread_xml.empty() )
  {
    const size_t end_pos = answer.rfind( "</DrfExtra>" );
    if( end_pos == string::npos )  //there is nothing else
      answer = "<DrfExtra>" + unread_xml + "</DrfExtra>";
    else
      answer.insert( end_pos, unread_xml );
  }//if( !unread_xml.empty() )

  return answer;
}//drfExtraToXmlString()


void DetectorPeakResponse::setDrfExtraFromXmlString( const std::string &xml )
{
  // Clear any existing full-energy uncertainty (copy-on-write), total eff,
  //  raw measured points, and MC-parameterized response.
  if( m_efficiency && m_efficiency->uncertainty() )
  {
    shared_ptr<DetectorEfficiencyCurve> curve = make_shared<DetectorEfficiencyCurve>( *m_efficiency );
    curve->setUncertainty( nullptr );
    m_efficiency = curve;
  }
  m_totalEfficiency.reset();
  m_measuredPoints.reset();
  assignCeeloResponse( nullptr );
  m_efficiencyMultiple.reset();  //after detaching, which would have kept the old response's scale
  m_geometry.reset();
  m_geometryDisabled = false;
  m_fixedGeomSetupXml.clear();
  m_peakFitDetPrefs.reset();
  m_appearance.reset();
  m_pileupResolvingTime.reset();
  m_unreadDrfExtra.reset();

  // Cleared above, before this early-out: an extras column that no longer carries a geometry (or
  //  a response) must not leave the previous one in place - `persist()` calls this on every read
  //  of an object that may already hold one.
  if( xml.empty() )
    return;

  // Be tolerant of garbage - a corrupt extras column shouldnt prevent loading
  //  the DRF itself.
  try
  {
    vector<char> xml_buf( xml.begin(), xml.end() );
    xml_buf.push_back( '\0' );

    rapidxml::xml_document<char> doc;
    doc.parse<rapidxml::parse_trim_whitespace>( xml_buf.data() );

    const rapidxml::xml_node<char> *base_node = doc.first_node( "DrfExtra" );
    if( !base_node )
      return;

    // Each part is parsed on its own, so one this build cant read (e.g., a newer skew type) doesnt take
    //  the others down with it.  Returns false if the part is there, but cant be read.
    typedef rapidxml::xml_node<char> XmlNode;
    set<string> read_parts;
    const auto parse_part = [base_node,&read_parts]( const char * const name,
                                         const std::function<void(const XmlNode *)> &parse ) -> bool {
      const XmlNode * const node = base_node->first_node( name );
      try
      {
        if( node )
          parse( node );
        read_parts.insert( name );
        return true;
      }catch( std::exception &e )
      {
        cerr << "DetectorPeakResponse::setDrfExtraFromXmlString: failed to parse " << name
             << " ('" << e.what() << "') - ignoring it." << endl;
      }
      return false;
    };//parse_part

    parse_part( "EfficiencyUncert", [this]( const XmlNode *node ){
      auto uncert = make_shared<DetectorEfficiencyUncert>();
      uncert->fromXml( node, efficiencyEnergyUnits() );
      if( !uncert->isEmpty() )
      {
        shared_ptr<DetectorEfficiencyCurve> curve = m_efficiency
                    ? make_shared<DetectorEfficiencyCurve>( *m_efficiency )
                    : make_shared<DetectorEfficiencyCurve>();
        curve->setUncertainty( uncert );
        m_efficiency = curve;
      }
    } );

    parse_part( "TotalEfficiency", [this]( const XmlNode *node ){
      auto curve = make_shared<DetectorEfficiencyCurve>();
      curve->fromXml( node );
      if( curve->isValid() )
        m_totalEfficiency = curve;
    } );

    parse_part( "MeasuredEffPoints", [this]( const XmlNode *node ){
      auto points = make_shared<MeasuredDrfPoints>();
      points->fromXml( node );
      if( !points->empty() )
        m_measuredPoints = points;
    } );

    const auto set_multiple = [this]( const XmlNode *node ){
      double multiple = 1.0;
      if( !SpecUtils::parse_double( node->value(), node->value_size(), multiple )
          || !(multiple > 0.0) || !std::isfinite(multiple) )
        throw runtime_error( "invalid efficiency multiple" );
      if( m_ceeloResponse )
        throw runtime_error( "an EfficiencyMultiple beside a CeeLoResponse, which carries its own" );
      m_efficiencyMultiple = (multiple != 1.0) ? std::optional<double>( multiple ) : std::nullopt;
    };//set_multiple

    bool know_multiple = true;
    const bool parsed_response = parse_part( "CeeLoResponse", [this]( const XmlNode *node ){
      assignCeeloResponse( parse_ceelo_response_node( node ) );
    } );

    if( !parsed_response )
    {
      // The efficiency curve is still good without the response, but it needs the multiple that is in there.
      try
      {
        const XmlNode * const scale_node = base_node->first_node( "CeeLoResponse" )->first_node( "EfficiencyScale" );
        if( scale_node )
          set_multiple( scale_node );
      }catch( std::exception & )
      {
        know_multiple = false;
      }
    }//if( !parsed_response )

    // Never written beside a response, which carries its own (see #efficiencyMultiple).
    if( !parse_part( "EfficiencyMultiple", set_multiple ) )
      know_multiple = false;

    // Read even when a response is attached - `drfExtraToXmlString` writes it there, and
    //  `geometry()` still prefers the response's own descriptor.  Dropping it here is what used to
    //  leave a detached response with no shape to re-attach to.
    const bool parsed_geometry = parse_part( "CeeLoGeometry", [this]( const XmlNode *node ){
      m_geometry = parse_ceelo_geometry_node( node );
    } );

    m_geometryDisabled = !!base_node->first_node( "GeometryDisabled" );
    if( parsed_geometry )
      read_parts.insert( "GeometryDisabled" );

    parse_part( "FixedGeomSourceSetup", [this]( const XmlNode *node ){
      m_fixedGeomSetupXml.assign( node->value(), node->value_size() );
    } );

    parse_part( "PeakFitDetPrefs", [this]( const XmlNode *node ){
      auto prefs = make_shared<PeakFitDetPrefs>();
      prefs->fromXml( node );
      m_peakFitDetPrefs = prefs;
    } );

    parse_part( "Appearance", [this]( const XmlNode *node ){
      m_appearance = DrfAppearance::fromXml( node );
    } );

    m_pileupResolvingTime = parse_pileup_node( base_node );
    if( m_pileupResolvingTime )
      read_parts.insert( "PileupResolvingTime" );

    // Keep what was not read, including anything a later version added, for when the row is written again.
    auto unread = make_shared<UnreadDrfExtra>();
    unread->hash = m_hash;
    for( const XmlNode *node = base_node->first_node(); node; node = node->next_sibling() )
    {
      const string name( node->name(), node->name_size() );
      if( (node->type() != rapidxml::node_element) || read_parts.count( name ) )
        continue;

      string part_xml;
      rapidxml::print( std::back_inserter(part_xml), *node, rapidxml::print_no_indenting );
      unread->parts.emplace_back( name, part_xml );
    }//for( loop over the elements )

    if( !know_multiple )
    {
      // Every efficiency would be wrong by an unknown factor, so dont let the DRF be used (#fromXml throws).
      unread->efficiency = m_efficiency;
      m_efficiency = make_shared<DetectorEfficiencyCurve>();
    }//if( !know_multiple )

    if( !unread->parts.empty() )
      m_unreadDrfExtra = unread;
  }catch( std::exception &e )
  {
    cerr << "DetectorPeakResponse::setDrfExtraFromXmlString: failed to parse"
            " extras ('" << e.what() << "') - ignoring." << endl;
  }//try / catch
}//setDrfExtraFromXmlString(...)


DetectorPeakResponse::DrfSource DetectorPeakResponse::drfSource() const
{
  return m_efficiencySource;
}


float DetectorPeakResponse::efficiencyEnergyUnits() const
{
  return m_efficiency->energyUnits();
}


DetectorPeakResponse::EfficiencyFnctForm DetectorPeakResponse::efficiencyFcnType() const
{
  return m_efficiency->form();
}


const std::vector<float> &DetectorPeakResponse::efficiencyExpOfLogsCoeffs() const
{
  return m_efficiency->expOfLogPowerSeriesCoeffs();
}


std::shared_ptr<const DetectorEfficiencyCurve> DetectorPeakResponse::efficiencyCurve() const
{
  return m_efficiency;
}


void DetectorPeakResponse::efficiencyToDbFields( EfficiencyFnctForm &form, float &energyUnits,
                             std::vector<EnergyEfficiencyPair> &pairs,
                             std::string &formula,
                             std::vector<float> &coefs,
                             std::vector<float> &coefUncerts ) const
{
  const DetectorEfficiencyCurve &eff = efficiencyForDb();
  form = eff.form();
  energyUnits = eff.energyUnits();
  pairs = eff.energyEfficiencies();
  formula = eff.formula();
  coefs = eff.expOfLogPowerSeriesCoeffs();
  coefUncerts = eff.expOfLogPowerSeriesUncerts();
}//efficiencyToDbFields(...)


std::vector<float> DetectorPeakResponse::floatsFromDbText( const std::string &text )
{
  vector<float> answer;
  XmlUtils::parse_exact_floats( text.c_str(), text.size(), answer );
  return answer;
}//floatsFromDbText(...)


std::vector<double> DetectorPeakResponse::doublesFromDbText( const std::string &text )
{
  const vector<float> floats = floatsFromDbText( text );
  vector<double> answer( begin(floats), end(floats) );

  vector<string> words;
  SpecUtils::split( words, text, " " );
  for( size_t i = 0; (words.size() == answer.size()) && (i < words.size()); ++i )
  {
    // Zeros at the start do not count, like in "0.439999998", which is all nine digits of a float
    const string &word = words[i];
    const auto num_end = begin(word) + std::min( word.find_first_of( "eE" ), word.size() );
    const auto num_start = std::find_if( begin(word), num_end, []( const char c ){ return (c >= '1') && (c <= '9'); } );
    const auto num_digits = std::count_if( num_start, num_end, []( const char c ){ return (c >= '0') && (c <= '9'); } );
    if( num_digits > std::numeric_limits<float>::max_digits10 )
      XmlUtils::parse_exact_double( word.c_str(), word.size(), answer[i] );
  }//for( loop over words )

  return answer;
}//doublesFromDbText(...)


std::string DetectorPeakResponse::doubleToDbText( const double value )
{
  const bool is_float = (static_cast<double>( static_cast<float>(value) ) == value);

  char buffer[64];
  snprintf( buffer, sizeof(buffer), (is_float ? "%.9g" : "%1.16E"), value );
  return buffer;
}//doubleToDbText(...)


void DetectorPeakResponse::setEfficiencyFromDbFields( const EfficiencyFnctForm form,
                                  const float energyUnits,
                                  const std::vector<EnergyEfficiencyPair> &pairs,
                                  const std::string &formula,
                                  const std::vector<float> &coefs,
                                  const std::vector<float> &coefUncerts )
{
  // Preserve any rich uncertainty already attached (e.g. from a previous load).
  shared_ptr<DetectorEfficiencyCurve> eff = make_shared<DetectorEfficiencyCurve>();
  if( m_efficiency && m_efficiency->uncertainty() )
    eff->setUncertainty( m_efficiency->uncertainty() );

  try
  {
    eff->setRawFields( form, energyUnits, pairs, formula, coefs, coefUncerts );
  }catch( std::exception & )
  {
    // Tolerate a bad/invalid representation (e.g. an un-parsable formula),
    //  matching the legacy persist() behavior - leave the curve invalid.
    eff = make_shared<DetectorEfficiencyCurve>();
  }

  m_efficiency = eff;
}//setEfficiencyFromDbFields(...)


void DetectorPeakResponse::setDrfSource( const DetectorPeakResponse::DrfSource source )
{
  if( m_efficiencySource == source )
    return;
  
  m_efficiencySource = source;
  computeHash();
}//void setDrfSource( const DrfSource source );


void DetectorPeakResponse::setEnergyRange( const double lower, const double upper )
{
  m_lowerEnergy = lower;
  m_upperEnergy = upper;
  computeHash();
}//void setEnergyRange( const double lower, const double upper )


double DetectorPeakResponse::lowerEnergy() const
{
  return m_lowerEnergy;
}


double DetectorPeakResponse::upperEnergy() const
{
  return m_upperEnergy;
}


bool DetectorPeakResponse::isFixedGeometry() const
{
  return (m_geomType != EffGeometryType::FarFieldIntrinsic) && (m_geomType != EffGeometryType::FarFieldAbsolute);
}//bool isFixedGeometry() const;


DetectorPeakResponse::EffGeometryType DetectorPeakResponse::geometryType() const
{
  return m_geomType;
}


void DetectorPeakResponse::updateLastUsedTimeToNow()
{
  m_lastUsedUtc = std::time(nullptr);
}//void updateLastUsedTimeToNow()


int64_t DetectorPeakResponse::createdUtc() const
{
  return m_createdUtc;
}


int64_t DetectorPeakResponse::lastUsedUtc() const
{
  return m_lastUsedUtc;
}


void DetectorPeakResponse::fromEnergyEfficiencyCsv( std::istream &input,
                                    const float detectorDiameter,
                                    const double characterizationDist,
                                    const float energyUnits,
                                    const EffGeometryType geometry_type )
{
  if( ((geometry_type == EffGeometryType::FarFieldIntrinsic) || (geometry_type == EffGeometryType::FarFieldAbsolute))
     && ((detectorDiameter <= 0.0) || IsInf(detectorDiameter) || IsNan(detectorDiameter)) )
    throw runtime_error( "Detector diameter must be greater than 0.0" );

  if( (geometry_type == EffGeometryType::FarFieldAbsolute) && (characterizationDist <= 0.0) )
    throw runtime_error( "Distance for absolute efficency must be greater than zero" );

  if( energyUnits <= 0.0 || IsInf(energyUnits) || IsNan(energyUnits) )
    throw runtime_error( "Energy units must be greater than 0.0" );

  // Delegate to parseEfficiencyCsvFile for the actual CSV parsing, which correctly
  //  detects whether efficiency values are percentages or fractional from the header.
  const EffCsvParseResult parse_result = parseEfficiencyCsvFile( input );

  assert( parse_result.drf && parse_result.drf->isValid() );
  if( !parse_result.drf || !parse_result.drf->isValid() )
    throw runtime_error( "Failed to parse efficiency CSV file." );

  // Copy the parsed energy-efficiency pairs, applying the callers energy units
  const std::vector<EnergyEfficiencyPair> &parsed_pairs = parse_result.drf->m_efficiency->energyEfficiencies();
  checkEfficiencyValues( parsed_pairs, geometry_type );
  const float parsed_energy_units = parse_result.drf->m_efficiency->energyUnits();

  std::vector<EnergyEfficiencyPair> pairs;
  pairs.reserve( parsed_pairs.size() );
  for( const EnergyEfficiencyPair &p : parsed_pairs )
  {
    EnergyEfficiencyPair point;
    // A pair's energy field is the PHYSICAL energy divided by the curve's units (see
    //  DetectorEfficiencyCurve::efficiency, which evaluates at energy/m_energyUnits), so going from
    //  the parsed units to the requested ones multiplies by parsed/requested.  Both are keV for
    //  every caller today, which is why the reciprocal went unnoticed - asking for MeV would have
    //  stored a 59 keV point as 59000 (i.e. 59 GeV).
    point.energy = p.energy * (parsed_energy_units / energyUnits);
    point.efficiency = p.efficiency;
    pairs.push_back( point );
  }

  m_detectorDiameter = detectorDiameter;
  m_detectorSetback = 0.0;

  std::shared_ptr<DetectorEfficiencyCurve> eff = std::make_shared<DetectorEfficiencyCurve>();
  eff->setFromPairs( pairs, energyUnits );

  // Carry across any per-point-derived efficiency uncertainty; its node
  //  energies are always in keV (PhysicalUnits), independent of the energy
  //  units of the efficiency representation, so no rescaling is needed.
  eff->setUncertainty( parse_result.drf->m_efficiency->uncertainty() );
  m_efficiency = eff;

  // Carry across any total efficiency (GADRAS "PTOT") - it stores its own
  //  energy units (keV), so it is independent of `energyUnits` here.
  m_totalEfficiency = parse_result.drf->m_totalEfficiency;

  m_efficiencySource = DrfSource::UserImportedIntrisicEfficiencyDrf;

  m_flags = 0;

  // keV, whatever units the curve itself is written in - and read back from the curve, which sorted
  //  and de-duplicated the pairs, rather than assuming the parsed order.
  {
    const std::vector<EnergyEfficiencyPair> &stored = eff->energyEfficiencies();
    m_lowerEnergy = stored.front().energy * energyUnits;
    m_upperEnergy = stored.back().energy * energyUnits;
  }

  m_lastUsedUtc = m_createdUtc = std::time(nullptr);
  m_geomType = geometry_type;

  if( geometry_type == EffGeometryType::FarFieldAbsolute )
  {
    m_absoluteEfficiencyDistance = characterizationDist;
    m_absEffCorrectForAirAtten = true;
  }else
  {
    m_absoluteEfficiencyDistance = 0.0;
    m_absEffCorrectForAirAtten = true;
  }

  computeHash();
}//void fromEnergyEfficiencyCsv(...)


void DetectorPeakResponse::checkEfficiencyValues( const std::vector<EnergyEfficiencyPair> &pairs,
                                                  const EffGeometryType geometry_type )
{
  switch( geometry_type )
  {
    case EffGeometryType::FixedGeomActPerCm2:
    case EffGeometryType::FixedGeomActPerM2:
    case EffGeometryType::FixedGeomActPerGram:
      return;

    case EffGeometryType::FarFieldIntrinsic:
    case EffGeometryType::FarFieldAbsolute:
    case EffGeometryType::FixedGeomTotalAct:
      break;
  }//switch( geometry_type )

  // We will let the efficiency go above 100% - this can happen in GADRAS, for reasons I dont totally understand
  if( std::any_of( begin(pairs), end(pairs), []( const EnergyEfficiencyPair &p ){ return p.efficiency > 1.2f; } ) )
    throw runtime_error( "Some of the efficiencies are above 1.2, which they can only be if they are per area or mass of"
                         " the source.  If they are in percent, add a '%' to the title of their column." );
}//void checkEfficiencyValues(...)


void DetectorPeakResponse::setEfficiencyPoints( const std::vector<DetectorPeakResponse::EnergyEffPoint> &efficiencies,
                         const float detectorDiameter,
                         const double absoluteEffDistance,
                         const EffGeometryType geometry_type )
{
  if( ((geometry_type == EffGeometryType::FarFieldIntrinsic) || (geometry_type == EffGeometryType::FarFieldAbsolute))
     && ((detectorDiameter <= 0.0) || IsInf(detectorDiameter) || IsNan(detectorDiameter)) )
    throw runtime_error( "Detector diameter must be greater than 0.0" );

  if( (geometry_type == EffGeometryType::FarFieldAbsolute) && (absoluteEffDistance <= 0.0) )
    throw runtime_error( "Abs eff distance must be greater than 0.0" );
  
  if( efficiencies.size() < 2 )
    throw runtime_error( "DetectorPeakResponse::setEfficiencyPoints(): need at least two efficiency points." );

  std::vector<EnergyEfficiencyPair> pairs;
  for( const EnergyEffPoint &p : efficiencies )
  {
    if( p.energy < 0.0 || p.efficiency < 0.0 )
      throw runtime_error( "Energy and efficiency musst be >= 0" );

    EnergyEfficiencyPair eep;
    eep.energy = p.energy;
    eep.efficiency = p.efficiency;

    pairs.push_back( std::move(eep) );
  }//for( const EnergyEffPoint &p : efficiencies )

  std::sort( begin(pairs), end(pairs) );

  // If per-point uncertainties were given, build a node covariance from them,
  //  assuming the default log-energy correlation length (the uncertainties of
  //  such points usually come from smooth, systematic effects, so nearby
  //  energies are strongly correlated).
  shared_ptr<DetectorEfficiencyUncert> uncert;
  {
    vector<float> uncert_energies, frac_uncerts;
    for( const EnergyEffPoint &p : efficiencies )
    {
      if( p.efficiencyUncert.has_value() && (p.efficiency > 0.0f)
          && (p.efficiencyUncert.value() > 0.0f) && (p.energy > 0.0f) )
      {
        uncert_energies.push_back( p.energy );
        frac_uncerts.push_back( p.efficiencyUncert.value() / p.efficiency );
      }
    }//for( const EnergyEffPoint &p : efficiencies )

    if( uncert_energies.size() >= 2 )
      uncert = DetectorEfficiencyUncert::fromPointUncerts( uncert_energies, frac_uncerts );
  }

  m_detectorDiameter = detectorDiameter;
  m_detectorSetback = 0.0;

  std::shared_ptr<DetectorEfficiencyCurve> eff = std::make_shared<DetectorEfficiencyCurve>();
  eff->setFromPairs( pairs, static_cast<float>(PhysicalUnits::keV) );
  eff->setUncertainty( uncert );
  m_efficiency = eff;

  m_flags = 0;

  m_lowerEnergy = pairs.front().energy;
  m_upperEnergy = pairs.back().energy;

  m_lastUsedUtc = m_createdUtc = std::time(nullptr);
  m_geomType = geometry_type;

  if( geometry_type == EffGeometryType::FarFieldAbsolute )
  {
    m_absoluteEfficiencyDistance = absoluteEffDistance;
    m_absEffCorrectForAirAtten = true;
  }else
  {
    m_absoluteEfficiencyDistance = -1.0;
    m_absEffCorrectForAirAtten = true;
  }

  computeHash();
}//void setEfficiencyPoints(...)


void DetectorPeakResponse::replaceEfficiencyCurve( shared_ptr<const DetectorEfficiencyCurve> curve )
{
  if( !curve || !curve->isValid() )
    throw runtime_error( "DetectorPeakResponse::replaceEfficiencyCurve(): invalid efficiency curve." );

  // Only the pairs form defines its own energy range; a formula or power series says nothing about
  //  where it is meant to be valid, so the existing range is kept for those.
  //
  //  The pairs are in the CURVE's energy units (a GADRAS Efficiency.csv may be MeV) while
  //  m_lowerEnergy/m_upperEnergy are keV, so they have to be converted - without this an MeV curve
  //  ends up claiming a 0.06 to 3 keV validity range, which flags every real query as out of range
  //  and gives the anchor samplers a nonsense range to work in.
  if( curve->form() == kEnergyEfficiencyPairs )
  {
    const float units = (curve->energyUnits() > 0.0f) ? curve->energyUnits() : 1.0f;
    const vector<EnergyEfficiencyPair> &pairs = curve->energyEfficiencies();
    m_lowerEnergy = pairs.front().energy * units;
    m_upperEnergy = pairs.back().energy * units;
  }//if( curve->form() == kEnergyEfficiencyPairs )

  m_efficiency = curve;

  computeHash();
}//void replaceEfficiencyCurve(...)


void DetectorPeakResponse::setIntrinsicEfficiencyFormula( const string &fcnstr,
                                                          const float diameter,
                                                          const float energyUnits,
                                                          const float lowerEnergy,
                                                          const float upperEnergy,
                                                          //const bool fixedGeometry
                                                          const EffGeometryType geometry_type )
{
  std::shared_ptr<DetectorEfficiencyCurve> eff = std::make_shared<DetectorEfficiencyCurve>();
  eff->setFromFormula( fcnstr, energyUnits );  //throws if formula invalid
  m_efficiency = eff;

  m_detectorDiameter = diameter;
  m_detectorSetback = 0.0;

  m_flags = 0;

  m_lowerEnergy = lowerEnergy;
  m_upperEnergy = upperEnergy;

  m_efficiencySource = DrfSource::UserSpecifiedFormulaDrf;

  m_lastUsedUtc = m_createdUtc = std::time(nullptr);
  m_geomType = geometry_type;

  computeHash();
}//void setIntrinsicEfficiencyFormula( const std::string &fcn )


function<float(float)> DetectorPeakResponse::makeEfficiencyFunctionFromFormula( const std::string &formula )
{
  string eqn = formula;
  SpecUtils::erase_any_character( eqn, "\t\n\r" );
  if( eqn.empty() )
    eqn = "1";

  try
  {
    const shared_ptr<const MathFormula> parsed
                                   = make_shared<const MathFormula>( MathFormula::of_one_variable( eqn ) );

    return [parsed]( const float energy ) -> float {
      const double efficiency = (*parsed)( energy );

      // Where the formula is undefined, say it does not detect anything, as #expOfLogPowerSeriesEfficiency
      //  does, so a NaN doesnt end up in fits, charts, or files.
      return std::isnan(efficiency) ? 0.0f : static_cast<float>( efficiency );
    };
  }catch( const MathFormula::Error &e )
  {
    throw runtime_error( efficiency_formula_error( eqn, e ) );
  }//try / catch
}//makeEfficiencyFunctionFromFormula(...)


namespace
{
/** Coarse resolution class implied by a %FWHM at 661 keV.

 The fallback for a GADRAS detector whose material is not stated.  Measured
 across the detectors InterSpec ships: HPGe 0.21-0.28%, CZT 0.90-3.40%, LaBr3
 3.00-3.50%, NaI 6.30-9.00%.  CZT and LaBr3 overlap, which is exactly what
 CoarseResolutionType::MedRes exists to say.
 */
PeakFitUtils::CoarseResolutionType coarse_type_from_fwhm661( const float pct )
{
  if( pct <= 0.0f )
    return PeakFitUtils::CoarseResolutionType::Unknown;
  if( pct < 1.5f )
    return PeakFitUtils::CoarseResolutionType::High;
  if( pct > 5.0f )
    return PeakFitUtils::CoarseResolutionType::Low;
  return PeakFitUtils::CoarseResolutionType::MedRes;
}//coarse_type_from_fwhm661(...)


/** Coarse resolution class for a GADRAS material-table name.

 Only the cases where the class is NOT a question of resolution are named here -
 the semiconductors, germanium, and the lanthanum halides.  Everything else
 (every scintillator, and the elpasolites) is decided by the nominal resolution
 the material table already carries, so all 36 entries are covered without
 enumerating them.

 Returns Unknown when the name is not a GADRAS material at all.
 */
PeakFitUtils::CoarseResolutionType coarse_type_for_gadras_material( const std::string &name )
{
  if( name.empty() )
    return PeakFitUtils::CoarseResolutionType::Unknown;

  std::string lower = name;
  SpecUtils::to_lower_ascii( lower );
  auto has = [&lower]( const char * const s ) -> bool {
    return lower.find(s) != std::string::npos;
  };

  // Room-temperature semiconductors: a distinct peak shape (hole tailing), not
  //  just a resolution.
  if( has("czt") || has("cdte") || has("cadmium zinc") || has("tlbr") || has("hgi") )
    return PeakFitUtils::CoarseResolutionType::CZT;

  if( has("hpge") || has("germanium") || (lower == "si") )
    return PeakFitUtils::CoarseResolutionType::High;

  // Lanthanum/cerium halides, which resolve better than NaI but are scintillators.
  if( has("labr") || has("lacl") || has("cebr") )
    return PeakFitUtils::CoarseResolutionType::LaBr;

  // Anything else the table knows: let its nominal resolution decide.
  const GadrasDetectorDat::MaterialInfo * const info
                                    = GadrasDetectorDat::materialByName( name );
  if( info )
    return coarse_type_from_fwhm661( info->resolution661 );

  return PeakFitUtils::CoarseResolutionType::Unknown;
}//coarse_type_for_gadras_material(...)
}//namespace

void DetectorPeakResponse::applyGadrasDat( const GadrasDetectorDat &dat,
                                          std::istream *efficiencyCsv )
{
  const float detWidth = dat.width();
  const float heightToWidth = dat.heightToWidth();
  const float detSetback = dat.setbackCm();

  // Min/max valid energy (params 62/63 integer columns).  Read for both formats now that a
  //  single parser exposes them (the legacy text path historically left these at 0).
  const float lowerEnergy = dat.lowerEnergyKeV();
  const float upperEnergy = dat.upperEnergyKeV();

  // GADRAS peak-shape (skew/tailing) coefficients and detector material; fed into a
  //  PeakFitDetPrefs so peaks can default to the GADRAS peak shape.
  const float gadrasLowSkew = dat.lowSkew();
  const float gadrasHighSkew = dat.highSkew();
  const float gadrasLowSkewPower = dat.lowSkewPower();
  const float gadrasHighSkewPower = dat.highSkewPower();
  const float gadrasLowSkewExtent = dat.lowSkewExtent();
  const float gadrasHighSkewExtent = dat.highSkewExtent();
  // What the crystal is made of, which decides the peak-shape and resolution
  //  defaults below.  The XML variant names it; the text variant carries only a
  //  material index, and every detector InterSpec ships leaves that at 0 - so
  //  without the detector's own name there is nothing to go on.
  const string gadrasMaterialName = dat.materialName();

  // Seed the GADRAS peak shape when a nonzero skew coefficient was present, or whenever the
  //  file was XML (matches the prior behavior of always seeding a shape for XML files).

  // Note: the efficiency representation (incl. energy units) is set below by
  //  the fromEnergyEfficiencyCsv call.
  m_resolutionForm = kGadrasResolutionFcn;
  m_resolutionCoeffs.clear();
  m_resolutionCoeffs.resize( 3, 0.0 );
  m_resolutionCoeffs[0] = dat.resOffset();
  m_resolutionCoeffs[1] = dat.resFWHM661();
  m_resolutionCoeffs[2] = dat.resPower();

  if( detWidth<=0.0 || heightToWidth<=0.0 )
    throw runtime_error( "Couldnt find detector dimensions in the Detector.dat file" );
  
  const float surfaceArea = detWidth * detWidth * heightToWidth;
  //const float diam = (4.0f/3.14159265359f) * sqrt(surfaceArea) * static_cast<float>(PhysicalUnits::cm);
  const float diam = 2.0f*sqrt(surfaceArea/3.14159265359f) * static_cast<float>(PhysicalUnits::cm);
  
  //const bool fixed_geom = false;
  const EffGeometryType geometry_type = EffGeometryType::FarFieldIntrinsic;
  if( efficiencyCsv )
  {
    fromEnergyEfficiencyCsv( *efficiencyCsv, diam, -1.0,
                            static_cast<float>(PhysicalUnits::keV), geometry_type );
  }else
  {
    // A Detector.dat on its own: the file defines the crystal but says nothing
    //  about how efficiently it counts, so record the geometry and leave the
    //  efficiency for a Monte-Carlo characterization to fill in.  The DRF is
    //  deliberately left not-valid until then.
    m_detectorDiameter = diam;
  }

  if( detSetback > 0.0f )
    m_detectorSetback = detSetback * PhysicalUnits::cm;

  m_flags = 0;
  
  m_lowerEnergy = lowerEnergy;
  m_upperEnergy = upperEnergy;

  m_efficiencySource = efficiencyCsv ? DrfSource::UserAddedGadrasDrf
                                     : DrfSource::GadrasDetectorDatOnly;

  m_lastUsedUtc = m_createdUtc = std::time(nullptr);
  m_geomType = geometry_type;

  // Seed a PeakFitDetPrefs so peaks default to the GADRAS peak shape this
  //  detector was characterized with (Generic vs CZT/CdTe).
  //
  //  Done unconditionally, including when every skew coefficient is zero: a
  //  GADRAS characterization is a statement ABOUT the peak shape, and "no skew"
  //  is one of the shapes it can state - not an absence of information.  It also
  //  carries the coarse resolution type, which the fitter needs whatever the
  //  skew is.  (Previously this was skipped for a text file with all-zero skew,
  //  which is every detector InterSpec ships, so those got no preferences at
  //  all.)
  {
    // The material decides the class where it is known; the resolution the file
    //  always states is the fallback where it is not.
    PeakFitUtils::CoarseResolutionType det_type
                          = coarse_type_for_gadras_material( gadrasMaterialName );
    if( det_type == PeakFitUtils::CoarseResolutionType::Unknown )
      det_type = coarse_type_from_fwhm661( dat.resFWHM661() );

    auto prefs = make_shared<PeakFitDetPrefs>();
    prefs->m_det_type = det_type;

    if( GadrasDetectorDat::hasLowPhotopeakProbability( gadrasMaterialName ) )
    {
      // PVT-like detectors: GADRAS's peak shape for these (a special high tail, a 10 keV
      //  widening, and the photopeak folded into the continuum) is not something a peak fit can
      //  use, and the PVT tail is not an exposed skew type, so dont seed one.
      prefs->m_peak_skew_type = PeakDef::SkewType::NoSkew;
    }else
    {
      // GADRAS builds the CZT/CdTe tail differently, but only for exactly those two materials;
      //  the coarse classification (which also puts TlBr and HgI2 with CZT) is not used for this.
      prefs->m_peak_skew_type = GadrasDetectorDat::usesCztPeakShape( gadrasMaterialName )
                                  ? PeakDef::SkewType::GadrasCZT
                                  : PeakDef::SkewType::GadrasGeneric;

      // SkewPar0=low_skew, 1=high_skew, 2=low_power, 3=high_power, 4=low_extent, 5=high_extent.
      //
      //  All six are given values, which in PeakFitDetPrefs means FIXED - a
      //  nullopt would be fit per-ROI instead.  That is deliberate: GADRAS fit
      //  this shape against the real detector, so it is better information than
      //  anything a per-ROI fit would recover, and re-fitting it would throw that
      //  away.
      //  A negative power acts as zero in the shape (as in GADRAS), so is stored as zero - keeping it
      //  within PeakDef::skew_parameter_range for every tool.  Negative magnitudes and extents are
      //  kept as-is (GADRAS treats them differently from zero; see skew_parameter_range).
      prefs->m_lower_energy_skew[0] = gadrasLowSkew;
      prefs->m_lower_energy_skew[1] = gadrasHighSkew;
      prefs->m_lower_energy_skew[2] = (std::max)( 0.0f, gadrasLowSkewPower );
      prefs->m_lower_energy_skew[3] = (std::max)( 0.0f, gadrasHighSkewPower );
      prefs->m_lower_energy_skew[4] = gadrasLowSkewExtent;
      prefs->m_lower_energy_skew[5] = gadrasHighSkewExtent;
    }//if( PVT-like ) / else

    prefs->m_source = PeakFitDetPrefs::LoadingSource::FromDetectorPeakResponse;

    m_peakFitDetPrefs = prefs;
  }//seed the GADRAS peak-shape preferences

  // The crystal geometry the file states.  Recorded on every path that reads a Detector.dat - the
  //  shipped GADRAS detectors included - so the Modify editor shows the real crystal instead of
  //  guessing a cylinder, and so an efficiency curve can be transferred through it.  Best-effort:
  //  a .dat whose geometry the ray-tracer cannot use still gives everything else.
  m_geometryDisabled = false;   //a shape the file states is one to use, whatever was here before
  try
  {
    std::vector<std::string> geom_warnings;
    m_geometry = std::make_shared<const ceelo::GeometryDescriptor>(
                                    CeeLoUtils::buildGadrasGeometry( dat, geom_warnings ) );
  }catch( std::exception & )
  {
    m_geometry.reset();
  }

  // A Detector.dat that came with its Efficiency.csv has both halves of a proper efficiency
  //  transfer, so give the detector off-axis and near-field support rather than leaving it on the
  //  flat-disk approximation.  Deterministic and MC-free; a no-op when there is no efficiency
  //  (a geometry-only .dat) or no usable geometry.
  //
  //  Note this runs for every shipped GADRAS detector as the DRF list is built - which happens on
  //  a worker thread pool (see GadrasDirectory::parseDetector), not the session thread.
  //
  //  GADRAS multiplies its efficiency by parameter 18 - the number of identical crystals summed
  //  (an H3D M400's four), or an empirical factor - over the one crystal Detector.dat and
  //  Efficiency.csv describe; so the multiple has to be in place before the response is made.
  assignCeeloResponse( nullptr );
  m_efficiencyMultiple.reset();
  const float eff_scalar = dat.effScalar();
  if( (eff_scalar > 0.0f) && std::isfinite(eff_scalar) && (std::fabs(eff_scalar - 1.0f) > 1.0e-3f) )
    m_efficiencyMultiple = static_cast<double>( eff_scalar );

  CeeLoUtils::attachCurveTransferResponse( *this );

  computeHash();
}//void applyGadrasDat(...)


void DetectorPeakResponse::fromGadrasDefinition( std::istream &csvFile,
                                                 std::istream &detDatFile,
                                                 std::vector<std::string> *notes )
{
  // Parse the Detector.dat (either legacy text or XML variant) into a single representation.
  const GadrasDetectorDat dat = GadrasDetectorDat::fromStream( detDatFile );
  applyGadrasDat( dat, &csvFile );
  if( notes )
    notes->insert( end(*notes), begin(dat.m_warnings), end(dat.m_warnings) );
}//void fromGadrasDefinition(...)


void DetectorPeakResponse::fromGadrasDatOnly( std::istream &detDatFile, std::vector<std::string> *notes )
{
  const GadrasDetectorDat dat = GadrasDetectorDat::fromStream( detDatFile );
  applyGadrasDat( dat, nullptr );
  if( notes )
    notes->insert( end(*notes), begin(dat.m_warnings), end(dat.m_warnings) );

  if( m_detectorDiameter <= 0.0f )
    throw runtime_error( "Detector.dat does not give usable crystal dimensions." );

  // Provenance, since there is no measured curve to speak for this one.  Only
  //  set here: the description is part of the DRF hash, and touching it on the
  //  Efficiency.csv path would change the identity of every shipped detector.
  string desc = "GADRAS geometry";
  const string mat = dat.materialName();
  if( !mat.empty() )
    desc += ", " + mat;
  if( !dat.m_response_version.empty() )
    desc += "; response version " + dat.m_response_version;
  if( dat.lldKeV() > 0.0f )
    desc += "; LLD " + SpecUtils::printCompact( dat.lldKeV(), 3 ) + " keV";
  desc += ".  Efficiency requires a Monte-Carlo characterization,";
  // Measured against every GADRAS Efficiency.csv InterSpec ships (2026-08-26):
  //  above 60 keV a geometry-derived efficiency tracks GADRAS's own to a few
  //  percent in the median, but below it the answer is set almost entirely by
  //  the front dead layer - which Detector.dat routinely understates or omits -
  //  and the median error runs 7.6% by 30-60 keV and 26.8% below 30 keV.
  desc += " which is trustworthy above about 60 keV; below that the front dead"
          " layer dominates and Detector.dat rarely states it accurately.";
  setDescription( desc );
}//void fromGadrasDatOnly(...)


void DetectorPeakResponse::fromGadrasDirectory( const std::string &dir,
                                               const bool allow_missing_efficiency_csv,
                                               std::vector<std::string> *notes )
{
  string eff_file, dat_file;
  
  //We will go through a little bit of trouble to not be case-sensitive
  //  For efficiency since some of the Detector.dat files that come with
  //  GADRAS are all uppercase.
  const vector<string> files = SpecUtils::ls_files_in_directory( dir );
  for( size_t i = 0; (eff_file.empty() || dat_file.empty()) && i < files.size(); ++i )
  {
    const auto &file = files[i];
    auto filename = SpecUtils::filename(file);
    if( SpecUtils::iequals_ascii( filename, "Efficiency.csv") )
      eff_file = SpecUtils::append_path( dir, filename );
    else if( SpecUtils::iequals_ascii( filename, "Detector.dat") )
      dat_file = SpecUtils::append_path( dir, filename );
  }
  
  if( dat_file.empty() )
    throw runtime_error( "Directory '" + dir + "' did not contain a Detector.dat file." );
  
  if( eff_file.empty() && !allow_missing_efficiency_csv )
    throw runtime_error( "Directory '" + dir + "' did not contain a Efficiency.csv file." );

  if( eff_file.empty() )
  {
#ifdef _WIN32
    const std::wstring wonly_dat = SpecUtils::convert_from_utf8_to_utf16(dat_file);
    ifstream onlyDat( wonly_dat.c_str(), ios_base::binary|ios_base::in );
#else
    ifstream onlyDat( dat_file.c_str(), ios_base::binary|ios_base::in );
#endif
    if( !onlyDat.is_open() )
      throw runtime_error( "Could not open file '" + dat_file + "'." );

    fromGadrasDatOnly( onlyDat, notes );
    return;
  }//if( eff_file.empty() )
  
#ifdef _WIN32
  const std::wstring weff_file = SpecUtils::convert_from_utf8_to_utf16(eff_file);
  const std::wstring wdat_file = SpecUtils::convert_from_utf8_to_utf16(dat_file);
  ifstream csv( weff_file.c_str(), ios_base::binary|ios_base::in );
  ifstream datFile( wdat_file.c_str(), ios_base::binary|ios_base::in );
#else
  ifstream csv( eff_file.c_str(), ios_base::binary|ios_base::in );
  ifstream datFile( dat_file.c_str(), ios_base::binary|ios_base::in );
#endif
  
  if( !csv.is_open() )
    throw runtime_error( "Could not open file '" + eff_file + "'." );
  
  if( !datFile.is_open() )
    throw runtime_error( "Could not open file '" + dat_file + "'." );
  
  fromGadrasDefinition( csv, datFile, notes );
}//void fromGadrasDirectory( const std::string &dir )


void DetectorPeakResponse::fromExpOfLogPowerSeries(
                                   const std::vector<float> &coefs,
                                   const std::vector<float> &uncerts,
                                   const double charactDist,
                                   const float det_diam,
                                   const float equationEnergyUnits,
                                   const float lowerEnergy,
                                   const float upperEnergy,
                                   //const bool fixedGeometry
                                   const EffGeometryType geometry_type
)
{
  if( coefs.empty() )
    throw runtime_error( "fromExpOfLogPowerSeries(...): invalid input" );
  
  if( !uncerts.empty() && (uncerts.size() != coefs.size()) )
    throw runtime_error( "DetectorPeakResponse::fromExpOfLogPowerSeries: uncertainties"
                        " must either be empty, or same size as coefficients." );
  
  if( (geometry_type == EffGeometryType::FarFieldAbsolute) && (charactDist <= 0.0) )
    throw runtime_error( "DetectorPeakResponse::fromExpOfLogPowerSeries: For FarFieldAbsolute, you must provide a positive distance" );
  
  std::shared_ptr<DetectorEfficiencyCurve> eff = std::make_shared<DetectorEfficiencyCurve>();
  eff->setFromExpOfLogPowerSeries( coefs, uncerts, equationEnergyUnits );
  m_efficiency = eff;

  m_detectorDiameter = det_diam;
  m_detectorSetback = 0.0;

  //now we need to account for characterizationDist
  if( geometry_type == EffGeometryType::FarFieldAbsolute )
  {
    m_absoluteEfficiencyDistance = charactDist;
    m_absEffCorrectForAirAtten = true;
  }//if( characterizationDist > 0.0f )
  
  m_flags = 0;
  
  m_lowerEnergy = lowerEnergy;
  m_upperEnergy = upperEnergy;
  
  m_efficiencySource = DrfSource::UserAddedRelativeEfficiencyDrf;
  
  m_lastUsedUtc = m_createdUtc = std::time(nullptr);
  m_geomType = geometry_type;
  
  computeHash();
}//void fromExpOfLogPowerSeries


std::shared_ptr<DetectorPeakResponse> DetectorPeakResponse::parseSingleCsvLineRelEffDrf( std::string &line,
                                                                             std::vector<std::string> *notes )
{
  std::shared_ptr<DetectorPeakResponse> det;
  
  vector<string> fields;
  fields.reserve( 20 );
  split_drf_row( fields, line );

  // If the line is a "URL" encoded DRF, try parsing it.  There may be blank fields after the URL, if
  //  a spreadsheet program saved the file.
  if( (fields.size() >= 4) && SpecUtils::iequals_ascii(fields[2], "UrlEncoded") )
  {
    try
    {
      vector<string> url_notes;
      det = parseFromAppUrl( fields[3], &url_notes );
      for( size_t i = 0; notes && (i < url_notes.size()); ++i )
        notes->push_back( "Detector '" + fields[0] + "': " + url_notes[i] );

      // Some detectors (including in common_drfs.tsv) have a "%20" in their name, instead of a space.  This
      //  doesnt make it another detector, so it keeps the hash in the URL, by which its database row is found.
      SpecUtils::ireplace_all( det->m_name, "%20", " " );
      SpecUtils::ireplace_all( det->m_description, "%20", " " );
    } catch( std::exception &e )
    {
      cerr << "Failed to parse 'UrlEncoded' DRF: " << e.what() << endl;
      if( notes )
        notes->push_back( "Detector '" + fields[0] + "' was left out, since its URL could not be read." );
    }
    
    return det;
  }//if( a UrlEncoded DRF )
  
  if( fields.size() < 16 )
  {
    // The row of a detector may end too early.  Rows of other kinds of files can be similar, but c0 is the logarithm of an
    //  efficiency, so is negative.
    double c0 = 0.0, value = 0.0;
    if( notes && (fields.size() > 4) && !SpecUtils::trim_copy( fields[0] ).empty()
       && !XmlUtils::parse_number( fields[0], value ) && !XmlUtils::parse_number( fields[2], value )
       && XmlUtils::parse_number( fields[3], c0 ) && (c0 < 0.0) && XmlUtils::parse_number( fields[4], value ) )
      notes->push_back( "Detector '" + fields[0] + "' was left out: its row ends before the radius." );
    
    return det;
  }//if( fields.size() < 16 )
  
  try
  {
    string name = fields[1].empty() ? fields[0] : (fields[0] + " (" + fields[1] + ")");
    SpecUtils::ireplace_all( name, "%20", " " );
    SpecUtils::trim( name );

    const auto get_number = [&fields]( const size_t col, const string &what, const string &unit ) -> double {
      double value = 0.0;
      if( !number_of_cell( fields[col], unit, value ) )
        throw runtime_error( "expected a number" + (unit.empty() ? string() : (" in " + unit)) + " for " + what
                             + ", but got '" + fields[col] + "'" );
      return value;
    };//get_number

    // The higher order coefficients may be blank, instead of zero.
    size_t coef_end = 11;
    while( (coef_end > 4) && (fields[coef_end-1].find_first_not_of(' ') == string::npos) )
      --coef_end;

    vector<float> coefs( 8, 0.0f );
    for( size_t i = 3; i < coef_end; ++i )
      coefs[i-3] = static_cast<float>( get_number( i, "coefficient c" + std::to_string(i-3), "" ) );

    //Get rid of the zero coefficients
    for( size_t i = coefs.size()-1; i > 0; --i )
    {
      if( fabs(coefs[i]) > 1.0E-14 ) //1.0E-14 chosen arbitrarily
      {
        coefs.erase( coefs.begin()+i+1, coefs.end() );
        break;
      }
    }//for( size_t i = coefs.size()-1; i > 0; --i )

    const float dist = static_cast<float>( get_number( 14, "the calibration distance", "cm" ) * PhysicalUnits::cm );
    const float diam = 2.0f * static_cast<float>( get_number( 15, "the radius", "cm" ) * PhysicalUnits::cm );
    if( dist < 0.0f )
      throw runtime_error( "the calibration distance is negative" );
    if( diam <= 0.0f )
      throw runtime_error( "the radius is not larger than zero" );
    const float eunits = static_cast<float>( PhysicalUnits::MeV );
    
    string description = fields[2] + " - from Relative Eff. File";
    SpecUtils::ireplace_all( description, "%20", " " );
    SpecUtils::trim( description );
    det.reset( new DetectorPeakResponse( name, description ) );

    // Parse detector setback from field 21 if available
    double setback_cm = 0.0;
    if( (fields.size() > 21) && !optional_number_of_cell( fields[21], "cm", setback_cm ) )
      throw runtime_error( "expected a number in cm for the setback, but got '" + fields[21] + "'" );

    // Parse lower/upper energy from fields 23/24 if available
    double lowerE = 0.0, upperE = 0.0;
    if( (fields.size() > 24) && (!optional_number_of_cell( fields[23], "keV", lowerE )
                                 || !optional_number_of_cell( fields[24], "keV", upperE )) )
    {
      lowerE = upperE = 0.0;
      if( notes )
        notes->push_back( "The energy range of detector '" + fields[0] + "' was not used, since '" + fields[23] + "' and '"
                          + fields[24] + "' are not both numbers in keV." );
    }

    // A distance of zero means the coefficients are of the intrinsic efficiency
    const EffGeometryType geometry = (dist > 0.0f) ? EffGeometryType::FarFieldAbsolute : EffGeometryType::FarFieldIntrinsic;
    det->fromExpOfLogPowerSeries( coefs, {}, dist, diam, eunits, static_cast<float>(lowerE), static_cast<float>(upperE), geometry );
    det->setDrfSource( DetectorPeakResponse::DrfSource::UserAddedRelativeEfficiencyDrf );

    if( setback_cm > 0.0 )
      det->m_detectorSetback = setback_cm * PhysicalUnits::cm;

    det->computeHash();
  }catch( std::exception &e )
  {
    det.reset();
    cerr << "DetectorPeakResponse::parseSingleCsvLineRelEffDrf() caught: '" << e.what()
         << "', on line='" << line << endl;

    // Without a number for c0, it is probably not a detector (e.g., the row of titles)
    double c0 = 0.0;
    if( notes && SpecUtils::parse_double( fields[3].c_str(), fields[3].size(), c0 ) )
      notes->push_back( "Detector '" + fields[0] + "' was left out: " + e.what() + "." );
  }//try /catch
  
  return det;
}//shared_ptr<DetectorPeakResponse> parseSingleCsvLineRelEffDrf(...)


void DetectorPeakResponse::parseMultipleRelEffDrfCsv( std::istream &input,
                                                     std::vector<std::string> &credits,
                                      std::vector<std::shared_ptr<DetectorPeakResponse>> &drfs,
                                                     std::vector<std::string> *notes, size_t *num_left_out )
{
  credits.clear();
  drfs.clear();
  if( num_left_out )
    *num_left_out = 0;
  
  const std::streampos start_pos = input.tellg();
  
  vector<vector<float>> detcoefs;
  string line;
  while( SpecUtils::safe_get_line( input, line, 64*1024 ) )  //A URL can be over 4 kB
  {
    SpecUtils::trim( line );
    
    // The Make Detector Response and GammaQuant files have their own readers; their rows can look like the ones
    //  here, but mean something else (e.g., an equation in keV).
    if( drfs.empty()
       && (SpecUtils::istarts_with( line, "Calibration Geometry" )
           || ((stated_energy_unit( line ) >= 0) && is_rest_of_make_drf_csv( input ))) )
      break;

    if( SpecUtils::istarts_with( line, "#credit:") )
      credits.push_back( SpecUtils::trim_copy( line.substr(8) ) );
    
    if( line.empty() || line[0]=='#' )
      continue;
    
    vector<string> row_notes;
    std::shared_ptr<DetectorPeakResponse> det = parseSingleCsvLineRelEffDrf( line, &row_notes );
    
    if( det )
      drfs.push_back( det );
    else if( num_left_out && !row_notes.empty() )
      *num_left_out += 1;
    
    if( notes )
      notes->insert( end(*notes), begin(row_notes), end(row_notes) );
  }//while( SpecUtils::safe_get_line( input, line, 64 * 1024 ) )

  if( drfs.empty() )
  {
    // If we didnt read and DRFs, lets be nice and reset file location to where we started
    credits.clear();
    input.clear();
    input.seekg( start_pos, ios::beg );
  }
}//parseMultipleRelEffDrfCsv(...)



void DetectorPeakResponse::parseGammaQuantRelEffDrfCsv( std::istream &input,
                                      std::vector<std::shared_ptr<DetectorPeakResponse>> &drfs,
                                      std::vector<std::string> &credits,
                                      std::vector<std::string> &warnings )
{
  drfs.clear();
  warnings.clear();
  
  const std::streampos start_pos = input.tellg();
  
  try
  {
    string line;

    // Tabs are not trimmed, since the first or last cell of a tab-separated line can be blank
    const auto trim_line = []( string &txt ){
      txt.erase( txt.find_last_not_of( " \r\n" ) + 1 );
      txt.erase( 0, txt.find_first_not_of( " \r\n" ) );
    };//trim_line
    
    // Allow for some empty lines at the top
    while( SpecUtils::safe_get_line( input, line, 128*1024 ) )
    {
      trim_line( line );
      
      // Remove any leading non-ascii characters - e.g., UTF-8 BOM
      while( line.size() && (static_cast<unsigned char>(line.front()) > 127) )
        line.erase( begin(line) );
      
      if( SpecUtils::istarts_with( line, "#credit:") )
        credits.push_back( SpecUtils::trim_copy( line.substr(8) ) );
      
      if( line.empty() || (line[0] == '#') )
        continue;
      
      const size_t pos = line.find_first_not_of(" \t,");
      if( pos == string::npos )
        continue;
      
      break;
    }//while( SpecUtils::safe_get_line( input, line, 128*1024 ) )
    
    if( line.empty() )
      throw std::invalid_argument( "No content" );
    
    size_t row_num = 0;
    vector<string> detector_id;
    split_escaped_csv( detector_id, line );

    // Skip blank columns before the titles
    size_t first_col = 0;
    while( (first_col < detector_id.size()) && detector_id[first_col].empty() )
      ++first_col;
    detector_id.erase( begin(detector_id), begin(detector_id) + first_col );

    const size_t num_col = detector_id.size();
    if( (num_col < 2) || !SpecUtils::icontains(detector_id[0], "Detector ID") )
      throw std::invalid_argument( "First column must be row headers, and start with \"Detector ID\"" );
    
    // Define a utility lambda to help get each line
    auto get_row = [&]( const bool is_empty, const string &expected_title )
      -> vector<string> {
      row_num += 1;
      if( !SpecUtils::safe_get_line( input, line, 128*1024 ) )
        throw runtime_error( "Not enough rows - only " + std::to_string(row_num) + " rows." );
      
      // TODO: check if last cell has newline in it, and if so, get the next line, and append to current.
        
      trim_line( line );
      vector<string> cols;
      split_escaped_csv( cols, line );
      cols.erase( begin(cols), begin(cols) + std::min(first_col, cols.size()) );

      // Blank cells in the columns after the last named detector may be left out, or added
      while( (cols.size() > num_col) && cols.back().empty() )
        cols.pop_back();
      while( !cols.empty() && (cols.size() < num_col) && detector_id[cols.size()].empty() )
        cols.push_back( "" );

      // Blank separator rows are valid in GammaQuant exports.  Some CSV
      // splitters represent a blank row with no columns, so handle that
      // representation before inspecting the first column.
      if( cols.empty() )
      {
        if( is_empty && expected_title.empty() )
          return cols;

        throw runtime_error( "Missing required content on line " + std::to_string(row_num) );
      }
        
      if( !is_empty && (cols.size() != num_col) )
        throw runtime_error( "Inconsistent number of columns on line " + std::to_string(row_num)
                            + " - expected " + std::to_string(num_col) + " and received "
                            + std::to_string(cols.size()) );
        
      SpecUtils::ireplace_all(cols[0], "\n", " ");
      SpecUtils::ireplace_all(cols[0], "\r", " ");
      SpecUtils::ireplace_all(cols[0], "\t", " ");
      while( SpecUtils::icontains(cols[0], "  ") )
        SpecUtils::ireplace_all(cols[0], "  ", " ");
      
      if( !expected_title.empty() && !SpecUtils::icontains(cols[0], expected_title) )
        warnings.push_back( "Warning: row " + std::to_string(row_num)
                           + " doesnt have expected header '" + expected_title + "'" );
        
      return cols;
    };//get_row lambda
    
    
    const vector<string> calibration_geometry = get_row(false, "Calibration Geometry");
    const vector<string> comments = get_row(false, "Comments");
    const vector<string> is_far_field = get_row(false, "Far-Field Point Source Eff Cal?");
    get_row(true, "");
    const vector<string> det_radius = get_row(false, "Detector Radius - a (cm)");
    const vector<string> distance = get_row(false, "Source to Detector Face - d (cm)");
    get_row(false, "Source Radius - r (cm)"); //We dont use this info, yet
    const vector<string> detector_setbacks = get_row(false, "Detector Setback (cm)");
    get_row(false, "Detector Area - (cm2)");
    get_row(false, "Source to Crystal Face - d (cm)");
    get_row(false, "Relative Efficiency (%)");
    get_row(true, "");
    get_row(true, "EFFICIENCY CALIBRATION AND CURVE FIT INFORMATION");
    const vector<string> lower_energy = get_row(false, "Lower Energy Cutoff (keV)");
    const vector<string> upper_energy = get_row(false, "Upper Energy Cutoff (keV)");
    get_row(true, "");
    get_row(true, ""); //Actual header:  "y = exp (a  + b(lnx) + c(lnx)2 + d(lnx)3 + e(lnx)4 + f(lnx)5 + g(lnx)6 + h(lnx)7)"
    const vector<string> keV_or_MeV = get_row(false, "keV or MeV");
    const vector<string> coef_a = get_row(false, "Coefficient a");
    const vector<string> coef_b = get_row(false, "Coefficient b");
    const vector<string> coef_c = get_row(false, "Coefficient c");
    const vector<string> coef_d = get_row(false, "Coefficient d");
    const vector<string> coef_e = get_row(false, "Coefficient e");
    const vector<string> coef_f = get_row(false, "Coefficient f");

    // G and H arent used that much, so their rows may be missing; what comes next must not be used in their place
    const auto get_optional_coef = [&]( const string &letter ) -> vector<string> {
      vector<string> cols;
      try
      {
        cols = get_row( true, "" );
      }catch( std::exception & )
      {
        return {};  //no more rows
      }

      const auto is_blank = []( const string &cell ){ return cell.find_first_not_of( " \t" ) == string::npos; };
      if( std::all_of( begin(cols), end(cols), is_blank ) )
        return {};

      // The letter alone is not enough: it may be a unit, as in "Crystal mass (g)"
      const vector<string> words = title_words( cols[0] );
      const bool has_letter = (std::find( begin(words), end(words), letter ) != end(words));
      const bool has_coef = std::any_of( begin(words), end(words), []( const string &word ){
        return SpecUtils::istarts_with( word, "coef" );
      } );
      if( !has_letter || (!has_coef && (words.size() > 1)) )
      {
        warnings.push_back( "Row " + std::to_string(row_num) + ", '" + cols[0] + "', was not used, since it"
                            " does not have the expected header 'Coefficient " + letter + "'" );
        return {};
      }

      // Only a title is a coefficient that is not used
      if( std::all_of( begin(cols) + 1, end(cols), is_blank ) )
        return {};

      if( cols.size() != num_col )
        throw runtime_error( "Inconsistent number of columns for 'Coefficient " + letter + "'" );
      return cols;
    };//get_optional_coef

    const vector<string> coef_g = get_optional_coef( "g" );
    const vector<string> coef_h = coef_g.empty() ? vector<string>{} : get_optional_coef( "h" );
    const size_t num_row_warnings = warnings.size();  //the rest are about a detector
    
    for( size_t col = 1; col < num_col; ++col )
    {
      const string &name = detector_id[col];
      if( name.empty() )
        continue;
      
      const string &comment = comments[col];
      const string &cal_geom = calibration_geometry[col];
      
      const string &far_field = is_far_field[col];
      if( far_field.empty() )
        continue;
      
      const bool is_fixed_geom = SpecUtils::iequals_ascii( far_field, "No" );
      const bool is_far_field_val = SpecUtils::iequals_ascii( far_field, "Yes" );
      
      if( !is_fixed_geom && !is_far_field_val )
      {
        warnings.push_back( "Far-Field row of column " + std::to_string(col) 
                           + " should be either Yes or No, was '" + far_field + "'" );
        continue;
      }
      
      double det_rad = 0, src_to_det_face = 0, det_setback = 0, low_energy = 0, up_energy = 0;
      
      const string &det_rad_str = det_radius[col];
      if( !number_of_cell( det_rad_str, "cm", det_rad ) )
      {
        warnings.push_back( "Failed to parse detector radius, '" + det_rad_str
                           + "', to a number of cm, skipping detector '" + name + "'" );
        continue;
      }
      det_rad *= PhysicalUnits::cm;
      if( (det_rad < 0.0) || (is_far_field_val && (det_rad == 0.0)) )
      {
        warnings.push_back( "Detector radius negative or zero ('" + det_rad_str
                           + "') - skipping detector '" + name + "'" );
        continue;
      }
      
      const string &dist = distance[col];
      if( !number_of_cell( dist, "cm", src_to_det_face ) )
      {
        warnings.push_back( "Failed to parse distance to detector, '" + dist
                           + "', to a number of cm, skipping detector '" + name + "'" );
        continue;
      }
      src_to_det_face *= PhysicalUnits::cm;
      
      if( src_to_det_face < 0.0 )
      {
        warnings.push_back( "Src to face distance, '" + dist
                           + "', is negative - skipping detector '" + name + "'" );
        continue;
      }
        
      const string &setback = detector_setbacks[col];
      if( !optional_number_of_cell( setback, "cm", det_setback ) )
      {
        warnings.push_back( "Failed to parse detector setback, '" + setback
                           + "', to a number of cm, skipping detector '" + name + "'" );
        continue;
      }
        
      
      const string &low_energy_str = lower_energy[col];
      if( !number_of_cell( low_energy_str, "keV", low_energy ) )
      {
        low_energy = 0;
        warnings.push_back( "Failed to parse lower energy, '" + low_energy_str
                           + "', to a number of keV, for detector '" + name + "'" );
        //continue;
      }
      
      const string &up_energy_str = upper_energy[col];
      if( !number_of_cell( up_energy_str, "keV", up_energy ) )
      {
        up_energy = 0;
        low_energy = 0;
        warnings.push_back( "Failed to parse upper energy, '" + up_energy_str
                           + "', to a number of keV, for detector '" + name + "'" );
        //continue;
      }
        
      const string &keV_or_MeV_str = keV_or_MeV[col];
      const bool is_keV = SpecUtils::iequals_ascii(keV_or_MeV_str, "keV");
      const bool is_MeV = SpecUtils::iequals_ascii(keV_or_MeV_str, "MeV");
      if( !is_keV && !is_MeV )
      {
        warnings.push_back( "The keV/MeV field for detector '" + name + "', is invalid, '" 
                           + keV_or_MeV_str+ "' (must be either keV or MeV_ - skipping detector" );
        continue;
      }
      const double energy_units = is_keV ? PhysicalUnits::keV : PhysicalUnits::MeV;
      
      vector<string> coef_strs;
      coef_strs.push_back( coef_a[col] );
      coef_strs.push_back( coef_b[col] );
      coef_strs.push_back( coef_c[col] );
      coef_strs.push_back( coef_d[col] );
      coef_strs.push_back( coef_e[col] );
      coef_strs.push_back( coef_f[col] );
      if( (coef_g.size() > col) && (!coef_g[col].empty()) )
      {
        coef_strs.push_back( coef_g[col] );
        if( (coef_h.size() > col) && (!coef_h[col].empty()) )
          coef_strs.push_back( coef_h[col] );
      }//if( we have coef g or h )
      
      bool success_parse_all_coef = true;
      size_t last_non_zero_coef = 0;
      vector<float> coef_values;
      for( size_t coef_index = 0; coef_index < coef_strs.size(); ++coef_index )
      {
        double coef;
        if( !number_of_cell( coef_strs[coef_index], "", coef ) )
        {
          success_parse_all_coef = false;
          break;
        }
        
        coef_values.push_back( static_cast<float>(coef) );
        
        if( coef_values.back() != 0.0f )
          last_non_zero_coef = coef_index;
      }//for( loop over coefficients )
        
      if( !success_parse_all_coef )
      {
        warnings.push_back( "Failed to parse all eqn coefficients for detector '" + name + "' - skipping detector" );
        continue;
      }
      
      if( last_non_zero_coef < 1 )
      {
        warnings.push_back( "No non-zero eqn coefficients for detector '" + name + "' - skipping detector" );
        continue;
      }
      
      coef_values.resize( last_non_zero_coef + 1 );

      EffGeometryType geometry_type = EffGeometryType::FarFieldAbsolute;
      if( is_fixed_geom )
      {
        if( SpecUtils::icontains(name, "Bq-cm2") )
        {
          geometry_type = EffGeometryType::FixedGeomActPerCm2;
        }else if( SpecUtils::icontains(name, "OnContact") || SpecUtils::icontains(comment, "OnContact") )
        {
          geometry_type = EffGeometryType::FixedGeomTotalAct;
        }else if( SpecUtils::icontains(name, "Bq-g") )
        {
          geometry_type = EffGeometryType::FixedGeomActPerGram;
        }else
        {
          warnings.push_back( "Couldnt determine fixed-geometry type for detector '" + name + "' - skipping detector" );
          continue;
        }
      }//if( is_fixed_geom )
      
      try
      {
        auto det = make_shared<DetectorPeakResponse>();
        det->fromExpOfLogPowerSeries( coef_values, {}, src_to_det_face, 2*det_rad,
                                           energy_units, low_energy, up_energy, geometry_type );
        if( !det->isValid() )
          throw runtime_error( "Not valid" );
        
        det->setName( name );
        string desc = comment + ((!comment.empty() && !cal_geom.empty()) ? ", " : "") + cal_geom;
        det->setDescription( desc );
        det->setDrfSource( DetectorPeakResponse::DrfSource::UserImportedIntrisicEfficiencyDrf );

        if( det_setback > 0.0 )
          det->m_detectorSetback = det_setback * PhysicalUnits::cm;

        det->computeHash();

        drfs.push_back( det );
      }catch( std::exception &e )
      {
        warnings.push_back( "Detector '" + name + "' was invalid ('" + string(e.what())
                           + "') - skipping detector" );
      }
    }//for( size_t col = 1; col < num_col; ++col )
    
    if( drfs.empty() )
      throw runtime_error( (warnings.size() > num_row_warnings) ? warnings[num_row_warnings]
                                                                : string("No valid detector efficiencies found.") );
  }catch( std::exception &e )
  {
    cerr << "Failed to parse GammaQuant Det Effs: " << e.what() << endl;
    input.clear();
    input.seekg( start_pos, ios::beg );
    throw;
  }
}//void DetectorPeakResponse::parseGammaQuantRelEffDrfCsv(...)


std::shared_ptr<DetectorPeakResponse> DetectorPeakResponse::parseInterSpecRelEffCsv( std::istream &csvfile,
                                                                             std::vector<std::string> *notes )
{
  // The layout is MakeDrf::writeCsvSummary's.  Its detector-geometry line holds a whole XML
  //  document, so lines can be long.
  const size_t max_line_length = 1024*1024;

  // The "GeometryType" column MakeDrf writes; older exports had a yes/no "Fixed Geometry"
  //  column, which predates the per-area/per-mass kinds, so means total activity.
  const auto geometry_from_field = []( string value ) -> EffGeometryType {
    SpecUtils::trim( value );
    SpecUtils::to_lower_ascii( value );
    if( value == "farfieldabsolute" )
      return EffGeometryType::FarFieldAbsolute;
    if( value == "fixedpercm2" )
      return EffGeometryType::FixedGeomActPerCm2;
    if( value == "fixedperm2" )
      return EffGeometryType::FixedGeomActPerM2;
    if( value == "fixedpergram" )
      return EffGeometryType::FixedGeomActPerGram;
    if( (value == "fixedtotalact") || (value == "1") || (value == "true")
        || SpecUtils::istarts_with( value, "y" ) )
      return EffGeometryType::FixedGeomTotalAct;
    return EffGeometryType::FarFieldIntrinsic;
  };//geometry_from_field

  // The text after `label`, trimmed and without a trailing '.'; empty if `line` doesn't have it.
  const auto value_after = []( const string &csv_line, const string &label ) -> string {
    const string line = text_of_csv_line( csv_line );
    const size_t pos = SpecUtils::to_lower_ascii_copy( line ).find( SpecUtils::to_lower_ascii_copy( label ) );
    if( pos == string::npos )
      return string();
    string value = line.substr( pos + label.size() );
    SpecUtils::trim( value );
    if( !value.empty() && (value.back() == '.') )
      value.pop_back();
    return value;
  };//value_after

  const auto add_note = [notes]( const string &msg ){
    cerr << "parseInterSpecRelEffCsv: " << msg << endl;
    if( notes )
      notes->push_back( msg );
  };//add_note

  string line;
  int nlineschecked = 0;

  string drfname, drfdescrip;

  // MakeDrf states the equation's energy unit in the comment above the coefficients; for a file
  //  that doesn't, any "MeV" outside the name and description means MeV (the historical rule).
  int stated_mev = -1;  //-1 not stated, 0 keV, 1 MeV
  bool foundMeV = false, found_start = false;

  //ToDo: Need to implement getting lines safely where a quoted field may span
  //      several lines.
  while( SpecUtils::safe_get_line(csvfile, line, max_line_length) && (++nlineschecked < 100) )
  {
    vector<string> fields;
    split_escaped_csv( fields, line );
    remove_padding( fields );

    if( (fields.size() == 2) && ((fields[0] == "# Name") || (fields[0] == "# Description")) )
    {
      (fields[0] == "# Name" ? drfname : drfdescrip) = fields[1];
      continue;
    }

    const int stated_unit = stated_energy_unit( line );
    if( stated_unit >= 0 )
      stated_mev = stated_unit;

    foundMeV |= SpecUtils::icontains( line, "mev" );
    found_start |= SpecUtils::icontains( line, ns_make_drf_csv_start );

    if( !is_make_drf_titles( fields ) )
      continue;

    // A table with a detector on each row (see #parseMultipleRelEffDrfCsv) can have these same titles
    if( !found_start && (stated_mev < 0) )
      return nullptr;

    int geom_col = -1;
    for( size_t i = 16; (geom_col < 0) && (i < fields.size()); ++i )
    {
      if( SpecUtils::icontains( fields[i], "Geom" ) )
        geom_col = static_cast<int>( i );
    }

    //Okay, next line should be the coefficients
    if( !SpecUtils::safe_get_line(csvfile, line, max_line_length) )
      return nullptr;

    const string coef_line = line;
    // It used to be written with the name as it is, also if it had a comma or a quote, like '2" NaI'
    if( SpecUtils::starts_with( line, (drfname + " Intrinsic,").c_str() ) )
      line = line.substr( drfname.size() );

    split_escaped_csv( fields, line );

    // Only the first coefficient table is used: when there are two, the second holds absolute
    //  efficiencies at 25 cm, which must not be read as intrinsic if the first is unusable.
    try
    {
      const auto get_number = [&fields]( const size_t col, const string &unit ) -> float {
        double value = 0.0;
        if( !number_of_cell( fields.at(col), unit, value ) )
          throw runtime_error( "not a number" );
        return static_cast<float>( value );
      };//get_number

      vector<float> coefs( 8, 0.0f ), coef_uncerts;
      for( int i = 0; i < 8; ++i )
        coefs[i] = (fields.at(3+i).empty() ? 0.0f : get_number( 3+i, "" ));

      while( !coefs.empty() && (coefs.back() == 0.0f) )
        coefs.pop_back();

      if( coefs.empty() )
        return nullptr;

      const float dist = get_number( 14, "cm" ) * PhysicalUnits::cm;
      const float radius = get_number( 15, "cm" ) * PhysicalUnits::cm;

      // The first equation is for the intrinsic efficiency; with a distance, it is a row of a table of detectors
      if( (geom_col < 0) && (dist != 0.0f) )
        return nullptr;

      EffGeometryType geom_type = EffGeometryType::FarFieldIntrinsic;
      if( (geom_col >= 0) && (static_cast<int>(fields.size()) > geom_col) )
        geom_type = geometry_from_field( fields[geom_col] );

      const string name = (drfname.empty() ? fields[0] : drfname);  //fields[0] is "<name> Intrinsic"
      const bool in_mev = (stated_mev >= 0) ? (stated_mev == 1) : foundMeV;
      const float energUnits = in_mev ? 1000.0f : 1.0f;

      // The uncertainties line normally comes next; any other line is left for the loop below.
      string pending_line;
      if( SpecUtils::safe_get_line(csvfile, line, max_line_length) )
      {
        vector<string> uncert_strs;
        split_escaped_csv( uncert_strs, line );
        if( !uncert_strs.empty()
           && SpecUtils::istarts_with(uncert_strs[0], "# 1 sigma Uncert")
           && (uncert_strs.size() >= (3 + coefs.size())) )
        {
          try
          {
            coef_uncerts.resize( coefs.size(), 0.0f );
            for( size_t i = 0; i < coefs.size(); ++i )
            {
              const string &field = uncert_strs.at(3+i);
              coef_uncerts[i] = (field.empty() ? 0.0f : std::stof(field));
            }
          }catch( std::exception & )
          {
            coef_uncerts.clear();
            add_note( "The uncertainties of the coefficients were not used, since they could not be read: '" + line + "'." );
          }
        }else
        {
          pending_line = line;
        }
      }//if( we got another line we'll check if its the uncertainties )

      auto det = std::make_shared<DetectorPeakResponse>( name, drfdescrip );
      det->fromExpOfLogPowerSeries( coefs, coef_uncerts, dist, 2.0f*radius, energUnits,
                                    0.0f, 0.0f, geom_type );

      // The rest of the file: FWHM, setback, geometry, then the valid energy range, which ends it.
#define POS_DECIMAL_REGEX "\\+?\\s*((\\d+(\\.\\d*)?)|(\\.\\d*))\\s*(?:[Ee][+\\-]?\\d+)?\\s*"
      const char * const rng_exprsn_txt = "Valid energy range:\\s*(" POS_DECIMAL_REGEX ")\\s*keV to\\s*(" POS_DECIMAL_REGEX ")\\s*keV.";
#undef POS_DECIMAL_REGEX
      const std::regex range_expression( rng_exprsn_txt );

      bool have_line = !pending_line.empty();
      if( have_line )
        line = pending_line;

      vector<vector<double>> cov_rows;  //the "# Cov row i,..." lines: the coefficient covariance

      while( (have_line || SpecUtils::safe_get_line(csvfile, line, max_line_length)) && (++nlineschecked < 200) )
      {
        have_line = false;

        if( SpecUtils::istarts_with( text_of_csv_line( line ), "# Cov row" ) )
        {
          vector<string> cov_fields;
          split_escaped_csv( cov_fields, line );
          remove_padding( cov_fields );
          vector<double> row;
          try
          {
            for( size_t i = 1; i < cov_fields.size(); ++i )
              row.push_back( std::stod( cov_fields[i] ) );
          }catch( std::exception & )
          {
            row.clear();
          }
          cov_rows.push_back( std::move(row) );
          continue;
        }//if( a coefficient covariance row )

        if( SpecUtils::icontains( line, "Full width half maximum (FWHM) follows equation" ) )
        {
          ResolutionFnctForm form = ResolutionFnctForm::kGadrasResolutionFcn;
          if( SpecUtils::icontains( line, "A0 + A1*sqrt" ) )
            form = ResolutionFnctForm::kConstantPlusSqrtEnergy;
          else if( SpecUtils::icontains( line, "/energy" ) )
            form = ResolutionFnctForm::kSqrtEnergyPlusInverse;
          else if( SpecUtils::icontains( line, "sqrt(" ) )
            form = ResolutionFnctForm::kSqrtPolynomial;

          // Skip the comments up to the "Values" line; if there is no such line, look at the next one again below
          int nlinecheck = 0;
          string text;
          bool found_values = false;
          while( SpecUtils::safe_get_line(csvfile, line, max_line_length) && (++nlinecheck < 15) )
          {
            text = SpecUtils::trim_copy( text_of_csv_line( line ) );
            found_values = SpecUtils::istarts_with( text, "Values" );
            have_line = (!text.empty() && (text[0] != '#') && !found_values);
            if( found_values || have_line )
              break;
          }

          const auto read_values = []( const string &values_line ) -> vector<float> {
            vector<string> values_fields;
            split_escaped_csv( values_fields, values_line );
            remove_padding( values_fields );
            vector<float> answer;
            for( size_t i = 1; i < values_fields.size(); ++i )
              answer.push_back( stof( values_fields[i] ) );
            return answer;
          };//read_values

          vector<float> fwhm_coefs, fwhm_uncerts;
          try
          {
            if( found_values )
              fwhm_coefs = read_values( line );
          }catch( std::exception & )
          {
            fwhm_coefs.clear();
            add_note( "The FWHM was not used, since its values could not be read: '" + line + "'." );
          }

          if( !have_line && SpecUtils::safe_get_line(csvfile, line, max_line_length) )
          {
            if( SpecUtils::istarts_with( text_of_csv_line( line ), "Uncertainties" ) )
            {
              try
              {
                fwhm_uncerts = read_values( line );
              }catch( std::exception & )
              {
                add_note( "The uncertainties of the FWHM were not used, since they could not be read: '" + line + "'." );
              }
            }else
            {
              have_line = true;  //not part of the FWHM block; look at it again
            }
          }//if( another line )

          if( fwhm_uncerts.size() != fwhm_coefs.size() )
            fwhm_uncerts.clear();

          try
          {
            if( !fwhm_coefs.empty() )
              det->setFwhmCoefficients( fwhm_coefs, form, fwhm_uncerts );
          }catch( std::exception &e )
          {
            add_note( "The FWHM was not used: " + string(e.what()) );
          }

          continue;
        }//if( start of FWHM section of CSV file )

        const string setback = value_after( line, "Detector setback =" );
        if( !setback.empty() )
        {
          try
          {
            det->setDetectorSetback( PhysicalUnits::stringToDistance( setback ) );
          }catch( std::exception & )
          {
            add_note( "The detector setback was not used, since '" + setback + "' is not a valid distance." );
          }
          continue;
        }//if( setback line )

        const string geometry_xml = value_after( line, "# Detector geometry (CeeLo XML):" );
        if( !geometry_xml.empty() )
        {
          // A shape we cannot use is worse than none; the efficiency curve still stands.
          try
          {
            ceelo::GeometryDescriptor descriptor = ceelo::GeometryDescriptor::from_xml_string( geometry_xml );
            const vector<ceelo::GeometryProblem> problems = descriptor.problems();
            if( !problems.empty() )
              throw runtime_error( ceelo::to_string( problems.front() ) );
            det->setGeometry( make_shared<const ceelo::GeometryDescriptor>( std::move(descriptor) ) );
          }catch( std::exception &e )
          {
            add_note( "The detector geometry was not used: " + string(e.what()) );
          }
          continue;
        }//if( geometry line )

        std::smatch range_matches;
        if( std::regex_search( line, range_matches, range_expression ) )
        {
          const float lowerEnergy = std::stof( range_matches[1] );
          const float upperEnergy = std::stof( range_matches[6] );
          det->setEnergyRange( lowerEnergy, upperEnergy );
          break;
        }
      }//while( getline )

      // The coefficient covariance, when it is all there and is a possible set of errors - else the
      //  per-coefficient uncertainties stand alone, as before it was written
      const size_t ncoef = coefs.size();
      const bool have_cov = (cov_rows.size() == ncoef)
                            && std::all_of( begin(cov_rows), end(cov_rows),
                                            [ncoef]( const vector<double> &r ){ return r.size() == ncoef; } );
      if( have_cov )
      {
        vector<double> cov;
        for( const vector<double> &row : cov_rows )
          cov.insert( end(cov), begin(row), end(row) );

        try
        {
          const shared_ptr<const DetectorEfficiencyUncert> prev = det->efficiencyUncert();
          auto uncert = prev ? make_shared<DetectorEfficiencyUncert>( *prev )
                             : make_shared<DetectorEfficiencyUncert>();
          if( !DetectorEfficiencyUncert::checkCoefCovarianceRounding( cov, energUnits ) )
            throw runtime_error( "it does not have enough digits." );
          uncert->setCoefficientCovariance( cov, energUnits );
          det->setEfficiencyUncert( uncert );
        }catch( std::exception &e )
        {
          add_note( "The covariance of the coefficients was not used: " + string(e.what()) );
        }
      }else if( !cov_rows.empty() )
      {
        add_note( "The covariance of the coefficients was not used, since it could not be read." );
      }//if( have_cov ) / else

      return det;
    }catch( std::exception & )
    {
      add_note( "The coefficients, distance, or radius of the efficiency could not be read: '" + coef_line + "'." );
      return nullptr;
    }
  }//while( more lines )

  return nullptr;
}//parseInterSpecRelEffCsv(...)


std::shared_ptr<DetectorPeakResponse> DetectorPeakResponse::parseFromAppUrl( const std::string &url_query,
                                                                             std::vector<std::string> *notes )
{
  // Unlike the in-app path (`InterSpec::handleAppUrl` -> `AppUtils::split_uri` ->
  //  `DrfSelect::handle_app_url_drf`), callers here hand us whatever the user had - a bare query
  //  string, or the whole URI copied out of a QR code.  Normalize both to the query string that
  //  `fromAppUrl` documents, so `--drf` on the command line takes either.
  string query = url_query;
  SpecUtils::trim( query );
  
  for( const string &scheme : { string("interspec://"), string("raddata://") } )
  {
    if( SpecUtils::istarts_with( query, scheme ) )
      query = query.substr( scheme.size() );
  }
  
  // "?" or, from a QR-alphanumeric URI, its escaped form.
  //
  // Only the separator between path and query is meant.  A '?' is in the escaped set, and the
  //  free-text fields (name, description) routinely hold one, so a bare query string can contain
  //  "%3F" inside a *value* - taking that as the separator would silently drop every field ahead
  //  of it.  What tells the two apart is that everything before a real separator is host/path,
  //  which carries no key/value punctuation.
  string::size_type q_pos = query.find( '?' );
  size_t q_len = 1;
  if( q_pos == string::npos )
  {
    const string::size_type esc_pos = SpecUtils::ifind_substr_ascii( query, "%3F" );
    if( esc_pos != string::npos )
    {
      const string before = query.substr( 0, esc_pos );
      const bool has_kv = (before.find('&') != string::npos)
                          || (before.find('=') != string::npos)
                          || (SpecUtils::ifind_substr_ascii(before, "%26") != string::npos)
                          || (SpecUtils::ifind_substr_ascii(before, "%3D") != string::npos);
      if( !has_kv )
      {
        q_pos = esc_pos;
        q_len = 3;
      }
    }//if( esc_pos != string::npos )
  }//if( no literal '?' )

  if( q_pos != string::npos )
    query = query.substr( q_pos + q_len );
  
  // A QR-alphanumeric URI escapes the separators too; `handleAppUrl` would have undone that for us.
  if( (query.find('&') == string::npos)
     && (SpecUtils::ifind_substr_ascii(query, "%26") != string::npos) )
    query = Wt::Utils::urlDecode( query );
  
  auto drf = make_shared<DetectorPeakResponse>();
  drf->fromAppUrl( query, notes );
  assert( drf->isValid() );
  
  return drf;
}//shared_ptr<DetectorPeakResponse> parseFromAppUrl( const std::string &url_query )


std::string DetectorPeakResponse::toAppUrl() const
{
  // QR codes can hold:
  //  Numeric only: Max. 7,089 characters (0, 1, 2, 3, 4, 5, 6, 7, 8, 9)
  //  Alphanumeric: Max. 4,296 characters (0–9, A–Z [upper-case only], space, $, %, *, +, -, ., /, :)
  //  Binary/byte:  Max. 2,953 characters (8-bit bytes) (23624 bits)
  //
  // #toAppUrlQr escapes this string so the whole URI is QR-alphanumeric, so the budget that
  //  applies is the 4,296 one, measured in escaped characters (see `current_url_len`).  Leaves
  //  strlen("INTERSPEC://DRF/SPECIFY%3F") == 26 for the prefix, rounded up to 30.
  const size_t max_url_len = 4296 - 30;
  
  
  if( !isValid() )
    throw runtime_error( "Invalid DRF." );

  map<string,string> parts;

  // Use VER=2 for FarFieldAbsolute to indicate new absolute efficiency fields
  parts["VER"] = (m_geomType == EffGeometryType::FarFieldAbsolute) ? "2" : "1";

  if( !m_name.empty() )
    parts["NAME"] = url_encode( m_name, false );
  
  // An imported efficiency grid is a response, so it cannot travel either (see "DETGEOM" below);
  //  the receiver would otherwise read an import description for a detector that has no grid.
  string no_grid_note;
  if( hasImportedGrid() )
    no_grid_note = string(m_description.empty() ? "" : "  ") + "(Imported efficiency grid not included in this transfer.)";
  const string sent_desc = m_description + no_grid_note;

  if( !sent_desc.empty() )
    parts["DESC"] = url_encode( sent_desc, false );

  if( (m_geomType == EffGeometryType::FarFieldIntrinsic) || (m_geomType == EffGeometryType::FarFieldAbsolute) || (m_detectorDiameter > 0.0) )
    parts["DIAM"] = SpecUtils::printCompact( m_detectorDiameter, 5 );

  if( m_detectorSetback > 0.0 )
    parts["SETBK"] = SpecUtils::printCompact( m_detectorSetback / PhysicalUnits::cm, 5 );

  // Never dropped to fit the QR budget: without it every efficiency is off by this factor.
  if( efficiencyMultiple() != 1.0 )
    parts["EMULT"] = SpecUtils::printCompact( efficiencyMultiple(), 8 );

  const DetectorEfficiencyCurve &eff = *m_efficiency;

  // We'll assume units are MeV, unless stated otherwise.
  const bool notKeV = (fabs(eff.energyUnits() - PhysicalUnits::keV) > 0.001);
  if( notKeV )
    parts["EUNIT"] = SpecUtils::printCompact( eff.energyUnits(), 4 );

  switch( eff.form() )
  {
    case EfficiencyFnctForm::kEnergyEfficiencyPairs:
    {
      const vector<EnergyEfficiencyPair> &eep = eff.energyEfficiencies();
      assert( eep.size() );

      parts["EFFT"] = "P";
      vector<float> energies, effs;

      for( size_t i = 0; i < eep.size(); ++i )
      {
        energies.push_back( eep[i].energy );
        effs.push_back( eep[i].efficiency );
      }

      parts["EFFX"] = to_url_flt_array( energies, 4 );
      parts["EFFY"] = to_url_flt_array( effs, 5 );
      break;
    }//case EfficiencyFnctForm::kEnergyEfficiencyPairs:

    case EfficiencyFnctForm::kFunctialEfficienyForm:
    {
      assert( eff.formula().size() );

      parts["EFFT"] = "F";
      parts["EFFE"] = url_encode( eff.formula(), false );
      break;
    }

    case EfficiencyFnctForm::kExpOfLogPowerSeries:
    {
      assert( eff.expOfLogPowerSeriesCoeffs().size() );

      parts["EFFT"] = "E";
      // The terms largely cancel, most of all in keV, so the coefficients must be exact
      parts["EFFC"] = to_url_flt_array( eff.expOfLogPowerSeriesCoeffs(), std::numeric_limits<float>::max_digits10 );
      if( !eff.expOfLogPowerSeriesUncerts().empty() )
        parts["EFFU"] = to_url_flt_array( eff.expOfLogPowerSeriesUncerts(), 7 );
      break;
    }

    case EfficiencyFnctForm::kNumEfficiencyFnctForms:
      assert( 0 );
      throw std::logic_error("m_efficiency form undefined");
      break;
  }//switch( eff.form() )

  
  switch( m_resolutionForm )
  {
    case ResolutionFnctForm::kGadrasResolutionFcn:
      parts["FWHMT"] = "GAD";
      break;
    case kSqrtEnergyPlusInverse:
      parts["FWHMT"] = "FRAM";
      break;
    case kConstantPlusSqrtEnergy:
      parts["FWHMT"] = "GENIE";
      break;
    case ResolutionFnctForm::kSqrtPolynomial:
      parts["FWHMT"] = "SQRTPOLY";
      break;
      
    case ResolutionFnctForm::kNumResolutionFnctForm:
      break;
  }//switch( m_resolutionForm )
  
  if( m_resolutionCoeffs.size() )
    parts["FWHMC"] = to_url_flt_array( m_resolutionCoeffs, 7 );
  
  if( m_resolutionUncerts.size() )
    parts["FWHMU"] = to_url_flt_array( m_resolutionUncerts, 7 );
  
  parts["ORIGIN"] = std::to_string( static_cast<int>(m_efficiencySource) );
  
  // The detector's physical shape, when it has one.  `geometry()` prefers an attached response's
  //  own descriptor, so this covers both a geometry-only DRF and an MC-characterized one.
  //
  // The Monte-Carlo response itself is deliberately NOT carried: it deflates to ~17 KB against a
  //  QR ceiling of a few thousand characters, so no encoding closes that gap.  The geometry is
  //  ~377 bytes deflated, which fits - and it is what lets the receiver re-run the
  //  characterization rather than start over from a flat disk.
  //
  // base32 rather than base45: base45's alphabet is the whole QR-alphanumeric set, including '%',
  //  ' ' and '+', so every one of those would need percent-escaping here - which costs more than
  //  its higher density returns.  See AppUtils::base32_encode.
  uint64_t hash_to_send = m_hash, parent_to_send = m_parentHash;
  
  //  An imported grid sends the user's (possibly edited) description of the detector.
  const shared_ptr<const ceelo::GeometryDescriptor> shape = geometryDisabled() ? nullptr : monteCarloGeometry();
#if( SpecUtils_ENABLE_URI_SPECTRA )
  const shared_ptr<const ceelo::GeometryDescriptor> geom = shape;
  if( geom )
  {
    try
    {
      const string xml = geom->to_xml_string();
      vector<uint8_t> deflated;
      SpecUtils::deflate_compress( xml.data(), xml.size(), deflated );
      parts["DETGEOM"] = AppUtils::base32_encode( deflated );
    }catch( std::exception &e )
    {
      // A shape we cannot encode must not cost the user the rest of the DRF.
      cerr << "toAppUrl: failed to encode detector geometry (" << e.what() << ") - omitting" << endl;
    }
  }//if( geom )
#else
  // Builds without SpecUtils' URI support cant compress the shape, so it isnt sent.
  const shared_ptr<const ceelo::GeometryDescriptor> geom = nullptr;
#endif //SpecUtils_ENABLE_URI_SPECTRA
  
  if( m_ceeloResponse || geometryDisabled() || (geom != shape) )
  {
    // `computeHash` folds in the response's content_hash when one is attached, and the geometry's
    //  XML otherwise (a switched-off one included, which is not sent) - so the hash this DRF carries
    //  describes something the receiver can never reproduce.  Since that hash is the sole
    //  de-duplication key for the "Previous" detector rows, send the identity of what is actually
    //  being sent, and record the real one as the parent so the lineage survives.
    DetectorPeakResponse reduced( *this );
    reduced.setDescription( sent_desc );
    reduced.setCeeloResponse( nullptr );
    // Deep copy: geometry() hands back a pointer that shares ownership with the response, which
    //  would keep the whole (~100 KB) response alive behind the detached DRF.
    reduced.setGeometry( geom ? make_shared<const ceelo::GeometryDescriptor>(*geom) : nullptr );
    
    hash_to_send = reduced.hashValue();
    parent_to_send = m_hash;
  }//if( m_ceeloResponse )
  
  if( hash_to_send )
    parts["HASH"] = std::to_string( hash_to_send );
  
  if( parent_to_send )
    parts["HASHP"] = std::to_string( parent_to_send );
  
  if( (fabs(m_lowerEnergy - m_upperEnergy) > 1.0) && (m_upperEnergy > 0.0) )
  {
    parts["LOWE"] = SpecUtils::printCompact( m_lowerEnergy, 4 );
    parts["HIGHE"] = SpecUtils::printCompact( m_upperEnergy, 4 );
  }
  
  if( m_createdUtc )
    parts["CREATED"] = std::to_string( m_createdUtc );
  
  if( m_lastUsedUtc )
    parts["LASTUSED"] = std::to_string( m_lastUsedUtc );
  
  switch( m_geomType )
  {
    case EffGeometryType::FarFieldIntrinsic:
      // We wont note this to keep backward compatibility
      break;

    case EffGeometryType::FarFieldAbsolute:
      parts["GEOM"] = "FAR-FIELD-ABSOLUTE";
      parts["ABDIST"] = SpecUtils::printCompact( m_absoluteEfficiencyDistance, 5 );
      // Only include air attenuation flag if false (true is default)
      if( !m_absEffCorrectForAirAtten )
        parts["ABAIR"] = "0";
      break;

    case EffGeometryType::FixedGeomTotalAct:
      parts["GEOM"] = "FIXED-TOTAL";
      parts["FIXGEOM"] = "1"; //Left-over from when fixed geometry was just a boolean - can be removed probably
      break;

    case EffGeometryType::FixedGeomActPerCm2:
      parts["GEOM"] = "FIXED-PER-CM2";
      break;

    case EffGeometryType::FixedGeomActPerM2:
      parts["GEOM"] = "FIXED-PER-M2";
      break;

    case EffGeometryType::FixedGeomActPerGram:
      parts["GEOM"] = "FIXED-PER-GRAM";
      break;
  }//switch( m_geomType )

  if( m_peakFitDetPrefs )
  {
    const string pfp_url = m_peakFitDetPrefs->toUrlQueryParts();
    if( !pfp_url.empty() )
      parts["PFP"] = url_encode( pfp_url, false );
  }

  const shared_ptr<const DetectorEfficiencyUncert> eff_uncert = eff.uncertainty();
  if( eff_uncert && !eff_uncert->isEmpty() )
    eff_uncert->toUrlParts( parts, "", eff.energyUnits() );

  // "EFCC" (or "EFCM") is only meaningful for an equation curve - it is that curve's coefficient
  //  covariance - so it is not worth QR budget on any other form, where nothing would read it.
  if( eff.form() != EfficiencyFnctForm::kExpOfLogPowerSeries )
  {
    parts.erase( "EFCC" );
    parts.erase( "EFCM" );
  }

  // NOTE: "EFFU" (the legacy per-coefficient sigmas) is deliberately still written alongside "EFCC",
  //  even though it is the covariance's diagonal.  Dropping it looks like free space, but the decode
  //  cannot tell "it was dropped because EFCC carries it" from "this DRF never had one", so it would
  //  have to fabricate the field - and `computeHash` folds that field in, so a DRF shared by URL or
  //  QR would come back with a different identity than it was sent with.

  if( m_totalEfficiency )
  {
    m_totalEfficiency->toUrlParts( parts, "T" );

    if( m_totalEfficiency->form() != EfficiencyFnctForm::kExpOfLogPowerSeries )
    {
      parts.erase( "TEFCC" );
      parts.erase( "TEFCM" );
    }

    // A formula needs url-encoding, same as "EFFE"
    if( parts.count("TEFE") )
      parts["TEFE"] = url_encode( parts["TEFE"], false );
  }//if( m_totalEfficiency )

  // The length that matters is the one that goes into the QR code, which is what #toAppUrlQr
  //  produces - so count the escaped size, not the raw one.  Keys and '&'/'=' are pure overhead
  //  here: '&' and '=' cost three characters each once escaped.
  auto current_url_len = [&parts]() -> size_t {
    size_t nchar = parts.size() ? (3 * ((2 * parts.size()) - 1)) : 0;  //the '&' and '=' separators
    for( const auto &p : parts )
      nchar += p.first.size() + url_encode( p.second, true ).size();
    return nchar;
  };//current_url_len(...)

  
  // Escaping costs three characters for every one outside "0-9 A-Z * - .", so prose is 3x its
  //  length here while coefficients (digits, '.', '-', '*', 'E') are free.  That lets a long
  //  description swallow the whole budget and push every covariance out of the cascade below -
  //  so cap its share first.  A description is cosmetic; a covariance is data.
  //  Truncation is of the *raw* text, on a UTF-8 boundary, then re-encoded - cutting the encoded
  //  string could leave a dangling "%2" and make the whole URL unparseable.
  if( parts.count("DESC") )
  {
    const size_t max_desc_len = max_url_len / 4;
    
    if( url_encode( parts["DESC"], true ).size() > max_desc_len )
    {
      string desc = m_description;
      
      // Each raw character costs url_encode(url_encode(c,false),true) characters; walk the string
      //  and keep what fits, besides the note about an imported grid.
      size_t used = url_encode( url_encode( no_grid_note, false ), true ).size(), nbytes = 0;
      for( size_t i = 0; i < desc.size(); ++i )
      {
        const string one( 1, desc[i] );
        const size_t cost = url_encode( url_encode( one, false ), true ).size();
        if( (used + cost) > max_desc_len )
          break;
        used += cost;
        nbytes += 1;
      }//for( size_t i = 0; i < desc.size(); ++i )
      
      SpecUtils::utf8_limit_str_size( desc, nbytes );
      desc += no_grid_note;
      
      if( desc.empty() )
        parts.erase( "DESC" );
      else
        parts["DESC"] = url_encode( desc, false );
    }//if( the description is using more than its share )
  }//if( parts.count("DESC") )
  
  
  auto combine_parts = [&parts]() -> string {
    string answer;
    for( const auto &p : parts )
      answer += (answer.size() ? "&" : "") + p.first + "=" + p.second;
    
    /*
     //If we wanted to check if it was QR ASCII
    for( const auto &p : parts )
    {
      //0–9, A–Z [upper-case only], space, $, %, *, +, -, ., /, :
      const string allowed = "0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ $%*+-./:";
      for( auto c : parts.first )
      {
        assert( allowed.find(c) != string::npos );
      }
      
      for( auto c : parts.second )
      {
        assert( allowed.find(c) != string::npos );
      }
    }//for( const auto &p : parts )
    */
    
    return answer;
  };//
  
  
  //  For the DRFs I have, as of 20220408, they all come in under 1000 bytes, so we wont really
  //  usually need to shorten things, but we'll add this code in anyway
  
  if( current_url_len() < max_url_len )
    return combine_parts();
  
  // Remove part of URL, and return if now short engough
  auto remove_part = [&parts,&current_url_len,max_url_len]( const string &part ) -> bool {
    if( parts.count(part) )
      parts.erase( part );
    
    return (current_url_len() < max_url_len);
  };//remove_part
  
  // The new (20260610) optional additions get dropped before anything that
  //  was previously kept.
  // First the total-efficiency uncertainty...
  remove_part("TEFUC");
  remove_part("TEFUE");
  if( remove_part("TEFUL") )
    return combine_parts();

  // ...then the full-energy node covariance (usually the largest payload)...
  remove_part("EFUC");
  remove_part("EFUE");
  if( remove_part("EFUL") )
    return combine_parts();

  // ...then the equation's own coefficient covariance.  It goes after the node covariance (and costs
  //  about a third as much) because for an equation curve it is the authoritative uncertainty, while
  //  the node covariance is the fallback for the other representations.  It goes BEFORE the
  //  total-efficiency curve so that adding it cannot cost a DRF the cascade-summing input it used to
  //  keep.  "EFFU" is written alongside it, so the per-coefficient sigmas survive this.
  remove_part("EFCM");
  if( remove_part("EFCC") )
    return combine_parts();

  // ...then the total-efficiency curve itself (and the coefficient covariance of ITS curve, which is
  //  meaningless without it).
  remove_part("TEFCC");
  remove_part("TEFCM");
  remove_part("TEFT");
  remove_part("TEFX");
  remove_part("TEFY");
  remove_part("TEFE");
  remove_part("TEFC");
  remove_part("TEFU");   //the total curve's per-coefficient sigmas; nothing to describe without it
  if( remove_part("TEUNIT") )
    return combine_parts();

  // PeakFitDetPrefs is optional metadata - drop first of the pre-existing parts
  if( remove_part("PFP") )
    return combine_parts();

  // ...then the detector's shape.  It goes after the covariances (it is smaller than either, and
  //  more useful - it is what lets the receiver regenerate a Monte-Carlo response) but before
  //  everything that was in the URL before it existed, so adding it can never cost a DRF a field
  //  that used to survive.
  if( remove_part("DETGEOM") )
    return combine_parts();

  if( remove_part("LASTUSED") )
    return combine_parts();

  // "SETBK" is not dropped, as "DIAM" and "EMULT" are not: without it, efficiencies at a distance are wrong.

  if( remove_part("ORIGIN") )
    return combine_parts();
  
  if( remove_part("HASHP") )
    return combine_parts();
  
  if( remove_part("CREATED") )
    return combine_parts();
  
  remove_part("LOWE");
  if( remove_part("HIGHE") )
    return combine_parts();
  
  if( remove_part("HASH") )
    return combine_parts();
  
  // TODO: try to remove as little of the description as possible... but shorten the string
  //       before URL encoding so you dont have hanging encoding (e.g., "%2" would make things
  //       invalid)
  if( remove_part("DESC") )
    return combine_parts();

  if( remove_part("FWHMU") )
    return combine_parts();
  
  if( remove_part("EFFU") )
    return combine_parts();
  
  remove_part("FWHMT");
  if( remove_part("FWHMC") )
    return combine_parts();
  
  if( remove_part("NAME") )
    return combine_parts();
  
  throw runtime_error( "toAppUrl: Unable to shorten information enough" );
  
  return "";
}//std::string toAppUrl() const


std::string DetectorPeakResponse::toAppUrlQr() const
{
  // Nayuki's encoder picks one segment mode for the whole text (QrSegment::makeSegments): unless
  //  every character is QR-alphanumeric it falls back to a single byte-mode segment at 8 bits per
  //  character instead of 5.5.  So the scheme is upper-cased and the '?' is written "%3F" - both
  //  are undone by the single `Wt::Utils::urlDecode` that `InterSpec::handleAppUrl` does before
  //  `AppUtils::split_uri` ever sees the URI, and `split_uri`/`query_str_key_values` match the
  //  host and path case-insensitively.
  //
  // That same decode is why the query is escaped here rather than by the callers: it removes
  //  exactly one layer, so this must add exactly one.  `toAppUrl` percent-encodes individual
  //  values already, and escaping again is what turns that inner "%20" into "%2520" so it survives
  //  as "%20" - which is the form `fromAppUrl` expects.  Older builds therefore read this URI
  //  unchanged, and a URI from an older build still reads here.
  return "INTERSPEC://DRF/SPECIFY%3F" + url_encode( toAppUrl(), true );
}//std::string toAppUrlQr() const


void DetectorPeakResponse::fromAppUrl( std::string url_query, std::vector<std::string> *notes )
{
  map<string,string> parts = AppUtils::query_str_key_values( url_query );

  if( !parts.count("VER") )
    throw runtime_error( "fromAppUrl: missing 'VER'" );

  const string &ver = parts["VER"];
  if( (ver != "1") && (ver != "2") )
    throw runtime_error( "fromAppUrl: invalid 'VER' (expected 1 or 2, got '" + ver + "')" );
  
  string name, desc, eqn;
  float detectorDiameter = 0.0, efficiencyEnergyUnits = 1.0;
  EfficiencyFnctForm eff_form;
  vector<EnergyEfficiencyPair> energyEfficiencies;
  std::function<float(float)> efficiencyFcn;
  vector<float> expOfLogPowerSeriesCoeffs, expOfLogPowerSeriesUncerts;
  ResolutionFnctForm resolutionForm = ResolutionFnctForm::kNumResolutionFnctForm;
  vector<float> resolutionCoeffs, resolutionUncerts;
  DrfSource drf_source = DrfSource::UnknownDrfSource;
  uint64_t hash = 0, parent_hash = 0;
  int64_t createdUtc = 0, lastUsedUtc = 0;
  double lowerEnergy = 0.0, upperEnergy = 0.0;
  //bool fixedGeometry = false;
  EffGeometryType geom_type = EffGeometryType::FarFieldIntrinsic;
  double absoluteEfficiencyDistance = 0.0;
  bool absEffCorrectForAirAtten = true;
  
  if( parts.count("NAME") )
    name = parts["NAME"];
  
  if( parts.count("DESC") )
    desc = parts["DESC"];

  // `toAppUrl` url-encodes these, so undo the whole encoding rather than just the spaces.  Only
  //  "%20" used to be undone, which meant a detector named "Det A&B" came back called
  //  "Det A%26B" - and a name is hashed, so it came back a different detector too.  Decoding is
  //  backward compatible: "%20" still becomes a space, every other escape now also survives.
  // Earlier versions wrote names from, e.g., a table saved by a spreadsheet program as they were, which may not be UTF-8.
  name = SpecUtils::cp1252_to_utf8( Wt::Utils::urlDecode( name ) );
  SpecUtils::trim( name );

  desc = SpecUtils::cp1252_to_utf8( Wt::Utils::urlDecode( desc ) );
  SpecUtils::trim( desc );

  if( parts.count("FIXGEOM") )
  {
    // This is vestigial code that can probably be deleted - it was only used between
    //  20230916 and 20231010 on development builds (maybe it also on a released Android version?)
    const string &v = parts["FIXGEOM"];
    if( (v != "0") && (v != "1")
       && !SpecUtils::iequals_ascii(v, "true")
       && !SpecUtils::iequals_ascii(v, "false") )
      throw runtime_error( "fromAppUrl: FIXGEOM not boolean." );
     
    if( (v == "1") || SpecUtils::iequals_ascii(v, "true") )
      geom_type = EffGeometryType::FixedGeomTotalAct;
  }//if( parts.count("FIXGEOM") )
  
  if( parts.count("GEOM") )
  {
    const string &v = parts["GEOM"];
    if( SpecUtils::iequals_ascii(v, "FAR-FIELD") )
      geom_type = EffGeometryType::FarFieldIntrinsic;
    else if( SpecUtils::iequals_ascii(v, "FAR-FIELD-ABSOLUTE") )
      geom_type = EffGeometryType::FarFieldAbsolute;
    else if( SpecUtils::iequals_ascii(v, "FIXED-TOTAL") )
      geom_type = EffGeometryType::FixedGeomTotalAct;
    else if( SpecUtils::iequals_ascii(v, "FIXED-PER-CM2") )
      geom_type = EffGeometryType::FixedGeomActPerCm2;
    else if( SpecUtils::iequals_ascii(v, "FIXED-PER-M2") )
      geom_type = EffGeometryType::FixedGeomActPerM2;
    else if( SpecUtils::iequals_ascii(v, "FIXED-PER-GRAM") )
      geom_type = EffGeometryType::FixedGeomActPerGram;
    else
      throw runtime_error( "fromAppUrl: invalid GEOM field: '" + v + "'" );
  }//if( parts.count("GEOM") )

  // Parse absolute efficiency parameters if applicable
  if( geom_type == EffGeometryType::FarFieldAbsolute )
  {
    if( !parts.count("ABDIST") )
      throw runtime_error( "fromAppUrl: missing required ABDIST component for FAR-FIELD-ABSOLUTE" );

    if( !(stringstream(parts["ABDIST"]) >> absoluteEfficiencyDistance) || (absoluteEfficiencyDistance < 0.0) )
      throw runtime_error( "fromAppUrl: invalid ABDIST component (must be >= 0)" );

    // ABAIR defaults to true (1), only present if false (0)
    if( parts.count("ABAIR") )
    {
      const string &v = parts["ABAIR"];
      if( (v == "0") || SpecUtils::iequals_ascii(v, "false") )
        absEffCorrectForAirAtten = false;
      else if( (v == "1") || SpecUtils::iequals_ascii(v, "true") )
        absEffCorrectForAirAtten = true;
      else
        throw runtime_error( "fromAppUrl: invalid ABAIR component: '" + v + "'" );
    }
  }//if( geom_type == EffGeometryType::FarFieldAbsolute )

  //if( !parts.count("DIAM") && !fixedGeometry )
  if( !parts.count("DIAM") && ((geom_type == EffGeometryType::FarFieldIntrinsic) || (geom_type == EffGeometryType::FarFieldAbsolute)) )
    throw runtime_error( "fromAppUrl: missing required DIAM component" );
  
  if( parts.count("DIAM") )
  {
    if( !(stringstream(parts["DIAM"]) >> detectorDiameter) || (detectorDiameter <= 0.0) )
      throw runtime_error( "fromAppUrl: invalid DIAM component" );
  }else
  {
    detectorDiameter = 0.0;
  }//if( parts.count("DIAM") )

  double detectorSetback = 0.0;
  if( parts.count("SETBK") )
  {
    if( !(stringstream(parts["SETBK"]) >> detectorSetback) || (detectorSetback < 0.0) )
      throw runtime_error( "fromAppUrl: invalid SETBK component" );
    detectorSetback *= PhysicalUnits::cm;
  }//if( parts.count("SETBK") )

  double efficiency_multiple = 1.0;
  if( parts.count("EMULT") )
  {
    if( !(stringstream(parts["EMULT"]) >> efficiency_multiple)
        || !(efficiency_multiple > 0.0) || !std::isfinite(efficiency_multiple) )
      throw runtime_error( "fromAppUrl: invalid EMULT component" );
  }//if( parts.count("EMULT") )

  if( parts.count("EUNIT") )
  {
    if( !(stringstream(parts["EUNIT"]) >> efficiencyEnergyUnits) || (efficiencyEnergyUnits <= 0.0) )
      throw runtime_error( "fromAppUrl: invalid EUNIT component" );
  }
  
  if( !parts.count("EFFT") )
    throw runtime_error( "fromAppUrl: missing required EFFT component" );
  
  
  SpecUtils::to_upper_ascii( parts["EFFT"] );
  if( parts["EFFT"] == "P" )
  {
    eff_form = EfficiencyFnctForm::kEnergyEfficiencyPairs;
  
    if( !parts.count("EFFX") || !parts.count("EFFY") )
      throw runtime_error( "fromAppUrl: missing required EFFX or EFFY component for Eff Pair" );
      
    const vector<float> x = from_url_flt_array( parts["EFFX"] );
    const vector<float> y = from_url_flt_array( parts["EFFY"] );
    
    if( (x.size() < 2) || (x.size() != y.size()) )
      throw runtime_error( "fromAppUrl: missing required EFFX or EFFY component for Eff Pair" );
    
    for( size_t i = 0; i < x.size(); ++i )
    {
      EnergyEfficiencyPair p;
      p.energy = x[i];
      p.efficiency = y[i];
      energyEfficiencies.push_back( p );
    }
  }else if( parts["EFFT"] == "F" )
  {
    eff_form = EfficiencyFnctForm::kFunctialEfficienyForm;
    
    if( !parts.count("EFFE") )
      throw runtime_error( "fromAppUrl: missing required EFFE component for Eff Eqn" );
    
    // url-encoded by `toAppUrl` - a formula is full of characters that are not URL-safe ('+',
    //  '/', '^'), so without this the expression we evaluate would still be escaped.
    eqn = Wt::Utils::urlDecode( parts["EFFE"] );
    
    try
    {
      // Use the just-parsed `eqn`, not m_efficiencyFormula, which is still empty here (it is only
      //  assigned from `eqn` later, ~line 2268) - building the function from the empty member
      //  silently produced an invalid efficiency function.
      efficiencyFcn = makeEfficiencyFunctionFromFormula( eqn );
    }catch( std::exception &e )
    {
      throw runtime_error( "fromAppUrl: Invalid detector efficiency formula: " + string(e.what()) );
    }
  }else if( parts["EFFT"] == "E" )
  {
    eff_form = EfficiencyFnctForm::kExpOfLogPowerSeries;
    
    if( !parts.count("EFFC") )
      throw runtime_error( "fromAppUrl: missing EFFC for " );
      
    if( !parts.count("EFFC") )
      throw runtime_error( "fromAppUrl: missing required EFFC component for Eff Series" );
      
    expOfLogPowerSeriesCoeffs = from_url_flt_array( parts["EFFC"] );
    if( expOfLogPowerSeriesCoeffs.empty() )
      throw runtime_error( "fromAppUrl: invalid EFFC component for Eff Series" );
    
    if( parts.count("EFFU") )
    {
      expOfLogPowerSeriesUncerts = from_url_flt_array( parts["EFFU"] );
      if( !expOfLogPowerSeriesUncerts.empty() )
      {
        if( expOfLogPowerSeriesUncerts.size() != expOfLogPowerSeriesCoeffs.size() )
          throw runtime_error( "fromAppUrl: EFFC and EFFU are different lengths" );
      }
    }
  }else
  {
    throw runtime_error( "fromAppUrl: invalid EFFT value: " + parts["EFFT"]  );
  }
  
                              
  if( parts.count("FWHMT") )
  {
    if( parts["FWHMT"] == "GAD" )
    {
      resolutionForm = ResolutionFnctForm::kGadrasResolutionFcn;
    }else if( parts["FWHMT"] == "FRAM" )
    {
      resolutionForm = ResolutionFnctForm::kSqrtEnergyPlusInverse;
    }else if( parts["FWHMT"] == "GENIE" )
    {
      resolutionForm = ResolutionFnctForm::kConstantPlusSqrtEnergy;
    }else if( parts["FWHMT"] == "SQRTPOLY" )
    {
      resolutionForm = ResolutionFnctForm::kSqrtPolynomial;
    }else
    {
      throw runtime_error( "fromAppUrl: invalid FWHMT value '" + parts["FWHMT"] + "'" );
    }
    
    resolutionCoeffs = from_url_flt_array( parts["FWHMC"] );
            
    if( parts.count("FWHMU") )
      resolutionUncerts = from_url_flt_array( parts["FWHMU"] );
      
    if( resolutionUncerts.size() && (resolutionUncerts.size() != resolutionCoeffs.size()) )
       throw runtime_error( "fromAppUrl: FWHMC and FWHMU different lengths" );
      
    bool invalidNumCoef = false;
    switch( resolutionForm )
    {
      case ResolutionFnctForm::kGadrasResolutionFcn:
      case ResolutionFnctForm::kSqrtEnergyPlusInverse:
        invalidNumCoef = (resolutionCoeffs.size() != 3);
         
        break;
        
      case ResolutionFnctForm::kConstantPlusSqrtEnergy:
        invalidNumCoef = (resolutionCoeffs.size() != 2);
         break;
        
      case ResolutionFnctForm::kSqrtPolynomial:
        invalidNumCoef = resolutionCoeffs.empty();
        break;
       
      case ResolutionFnctForm::kNumResolutionFnctForm:
        break;
    }//switch( resolutionForm )
    
    if( invalidNumCoef )
      throw runtime_error( "fromAppUrl: invalid number resolution coefs" );
  }//if( parts.count("FWHMT") )
      
  if( parts.count("ORIGIN") )
  {
    int val;
    if( !(stringstream(parts["ORIGIN"]) >> val) )
      throw runtime_error( "fromAppUrl: ORIGIN must be an integer value." );

    // Validate `val` against the DrfSource enumerators *before* casting.  Casting
    //  an out-of-range int to the enum is undefined behavior (UBSan flags it),
    //  even though every valid case is handled below - a single 'default:throw'
    //  after the cast is too late.
    switch( val )
    {
      case static_cast<int>(DrfSource::UnknownDrfSource):
      case static_cast<int>(DrfSource::DefaultGadrasDrf):
      case static_cast<int>(DrfSource::UserAddedGadrasDrf):
      case static_cast<int>(DrfSource::UserAddedRelativeEfficiencyDrf):
      case static_cast<int>(DrfSource::DefaultRelativeEfficiencyDrf):
      case static_cast<int>(DrfSource::UserImportedIntrisicEfficiencyDrf):
      case static_cast<int>(DrfSource::UserImportedGadrasDrf):
      case static_cast<int>(DrfSource::UserSpecifiedFormulaDrf):
      case static_cast<int>(DrfSource::UserCreatedDrf):
      case static_cast<int>(DrfSource::FromSpectrumFileDrf):
      case static_cast<int>(DrfSource::IsocsEcc):
      case static_cast<int>(DrfSource::AngleOutx):
      case static_cast<int>(DrfSource::UserImportedEfficiencyCsvDrf):
      case static_cast<int>(DrfSource::GadrasDetectorDatOnly):
      case static_cast<int>(DrfSource::CharacterizationParFile):
        drf_source = static_cast<DrfSource>( val );
        break;

      default:
        throw runtime_error( "fromAppUrl: invalid ORIGIN value." );
    }//switch( val )
  }//if( parts.count("ORIGIN") )
       
  if( parts.count("HASH") )
  {
     if( !(stringstream(parts["HASH"]) >> hash) )
       throw runtime_error( "fromAppUrl: HASH not an integer." );
  }//if( parts.count("HASH") )
       
  if( parts.count("HASHP") )
  {
    if( !(stringstream(parts["HASHP"]) >> parent_hash) )
      throw runtime_error( "fromAppUrl: HASHP not an integer." );
  }//if( parts.count("HASH") )
    
  if( parts.count("CREATED") )
  {
    if( !(stringstream(parts["CREATED"]) >> createdUtc) )
      throw runtime_error( "fromAppUrl: CREATED not an integer." );
  }//if( parts.count("CREATED") )
       
  if( parts.count("LASTUSED") )
  {
    if( !(stringstream(parts["LASTUSED"]) >> lastUsedUtc) )
      throw runtime_error( "fromAppUrl: LASTUSED not an integer." );
  }//if( parts.count("LASTUSED") )
  
  if( parts.count("LOWE") )
  {
    if( !(stringstream(parts["LOWE"]) >> lowerEnergy) )
      throw runtime_error( "fromAppUrl: LOWE not an float." );
  }
  
  if( parts.count("HIGHE") )
  {
    if( !(stringstream(parts["HIGHE"]) >> upperEnergy) )
      throw runtime_error( "fromAppUrl: HIGHE not an float." );
      
    // We wont actually check this, as its not required to be isValid()
    //if( upperEnergy < lowerEnergy )
    //  throw runtime_error( "fromAppUrl: HIGHE is lower than LOWE." );
  }
 
  // We should be good to go here
  m_name = name;
  m_description = desc;
       
  m_detectorDiameter = detectorDiameter;
  m_detectorSetback = detectorSetback;

  // Assemble the efficiency curve from the parsed representation, plus its
  //  optional uncertainty ("EFUE"/"EFUC"/"EFUL" node covariance, "EFCC"/"EFCM" coefficient covariance).
  {
    // Nothing is inferred here: what the URL carried is what the DRF gets, so a shared detector comes
    //  back with the same content - and therefore the same `hashValue()` - as it was sent with.
    const shared_ptr<DetectorEfficiencyUncert> uncert
        = DetectorEfficiencyUncert::fromUrlParts( parts, "", efficiencyEnergyUnits );

    std::shared_ptr<DetectorEfficiencyCurve> eff = std::make_shared<DetectorEfficiencyCurve>();
    eff->setRawFields( eff_form, efficiencyEnergyUnits, energyEfficiencies, eqn,
                       expOfLogPowerSeriesCoeffs, expOfLogPowerSeriesUncerts );
    eff->setUncertainty( uncert );
    m_efficiency = eff;
  }

  m_resolutionForm = resolutionForm;
  m_resolutionCoeffs = resolutionCoeffs;
  m_resolutionUncerts = resolutionUncerts;
       
  m_efficiencySource = drf_source;
       
  m_hash = hash;
  m_parentHash = parent_hash;
  m_createdUtc = createdUtc;
  m_lastUsedUtc = lastUsedUtc;
       
  m_lowerEnergy = lowerEnergy;
  m_upperEnergy = upperEnergy;

  m_geomType = geom_type;
  m_absoluteEfficiencyDistance = absoluteEfficiencyDistance;
  m_absEffCorrectForAirAtten = absEffCorrectForAirAtten;

  // A URL never carries a response, so any this object held described some other detector.
  assignCeeloResponse( nullptr );
  m_efficiencyMultiple = (efficiency_multiple != 1.0) ? std::optional<double>( efficiency_multiple )
                                                      : std::nullopt;

  if( parts.count( "PFP" ) )
  {
    const string pfp_data = Wt::Utils::urlDecode( parts["PFP"] );
    const map<string,string> pfp_parts = AppUtils::query_str_key_values( pfp_data );
    auto prefs = make_shared<PeakFitDetPrefs>();
    prefs->fromUrlQueryParts( pfp_parts );
    m_peakFitDetPrefs = prefs;
  }else
  {
    m_peakFitDetPrefs.reset();
  }

  // The detector's physical shape, if the sender had one.  Absent for every URL made before this
  //  existed, and by an older build that dropped it in its shortening cascade - so a missing key
  //  is simply a DRF that does not know its shape, never an error.  (A switched-off one is not sent.)
  m_geometry.reset();
  m_geometryDisabled = false;
  if( parts.count("DETGEOM") )
  {
#if( SpecUtils_ENABLE_URI_SPECTRA )
    try
    {
      const vector<uint8_t> deflated = AppUtils::base32_decode( parts["DETGEOM"] );
      if( deflated.empty() )
        throw runtime_error( "empty payload" );
      
      string xml;
      vector<uint8_t> mutable_copy( deflated );  //deflate_decompress takes a non-const pointer
      SpecUtils::deflate_decompress( mutable_copy.data(), mutable_copy.size(), xml );
      
      // `GeometryDescriptor::from_xml_string` throws rapidxml::parse_error for malformed XML,
      //  which derives from std::exception but NOT std::runtime_error - so catch broadly.
      ceelo::GeometryDescriptor descriptor = ceelo::GeometryDescriptor::from_xml_string( xml );
      
      // The codec is fully permissive: "<CeeLoGeometry><Detector/></CeeLoGeometry>" parses into a
      //  nonsense descriptor.  A shape we cannot use is worse than none, but the efficiency curve
      //  is still worth having, so drop the geometry rather than failing the whole import.
      if( !descriptor.problems().empty() )
        throw runtime_error( ceelo::to_string( descriptor.problems().front() ) );
      m_geometry = make_shared<const ceelo::GeometryDescriptor>( std::move(descriptor) );
    }catch( std::exception &e )
    {
      cerr << "fromAppUrl: failed to decode detector geometry (" << e.what() << ") - ignoring" << endl;
      if( notes )
        notes->push_back( "The detector geometry was not used: " + string(e.what()) );
    }
#else
    cerr << "fromAppUrl: this build cant decompress the detector geometry - ignoring it" << endl;
#endif //SpecUtils_ENABLE_URI_SPECTRA
  }//if( parts.count("DETGEOM") )

  // `toAppUrl` url-encodes "TEFE" after DetectorEfficiencyCurve::toUrlParts writes it, so undo
  //  that here - fromUrlParts takes the formula verbatim.
  if( parts.count("TEFE") )
    parts["TEFE"] = Wt::Utils::urlDecode( parts["TEFE"] );

  // Optional total efficiency ("TEFT"/etc keys); returns nullptr if absent.
  //  (The full-energy efficiency uncertainty was applied to m_efficiency above.)
  m_totalEfficiency = DetectorEfficiencyCurve::fromUrlParts( parts, "T" );

  if( !isValid() )
    throw runtime_error( "fromAppUrl: DRF is invalid - even though it shouldnt be - logic error in this function." );
}//void fromAppUrl( std::string url_query, std::vector<std::string> *notes )


DetectorPeakResponse::EccParseResult
  DetectorPeakResponse::parseEccFile( std::istream &input )
{
  /*
   SGI_template: SPHERE
   ISOCS_file_name: PointSource.gis
   Detector_name: UserDetectorName
   Collimator_name: no_collimator

   Convrgence_[%]: 1.0000
   Test_description:
   Comment:
   Date_Time: Tue_Sep_19_16:30:38_2023
   Source_area_cm2:  3.14159e-4
   Source_grams:  5.23599e-9
   keV_eff_%err_effw_%cnvrg(i)_%cnvrg(i-1)_pntsN:    45.00    1.07165e-4   15.0    5.61115e-13   -0.000001   -0.000003     1022
   keV_eff_%err_effw_%cnvrg(i)_%cnvrg(i-1)_pntsN:    60.00    1.64972e-4   10.0    8.63793e-13   -0.000000   -0.000003     1022
   keV_eff_%err_effw_%cnvrg(i)_%cnvrg(i-1)_pntsN:    80.00    1.97791e-4   10.0    1.03563e-12   -0.000001   -0.000002     1022
   ...
   */
  
  // Per-point uncertainties: the %err column is a correlated baseline
  //  uncertainty; the %cnvrg(i) column is an (uncorrelated) Monte-Carlo
  //  convergence uncertainty.  Both are stored as fractional 1-sigma values,
  //  aligned by index with `energy_efficiencies`.
  string line;
  vector<float> uncert_energies, baseline_frac, convergence_frac;
  vector<EnergyEfficiencyPair> energy_efficiencies;
  
  double source_area = 0.0, source_mass = 0.0;
  string det_name, ISOCS_fname, coll_name, test_desc, comment, date_time, src_area, src_grams;
  
  while( SpecUtils::safe_get_line( input, line, 8192 ) )
  {
    line = SpecUtils::cp1252_to_utf8( line );
    SpecUtils::trim( line );
    
    string label;
    const size_t label_pos = line.find(':');
    if( label_pos != string::npos )
    {
      label = line.substr(0, label_pos);
      line = line.substr( label_pos + 1 );
      SpecUtils::trim( line );
    }
    
    if( SpecUtils::istarts_with(label, "Detector_name") )
    {
      det_name = line;
    }else if( SpecUtils::istarts_with(label, "ISOCS_file_name") )
    {
      ISOCS_fname = line;
    }else if( SpecUtils::istarts_with(label, "Collimator_name") )
    {
      if( line != "no_collimator" )
        coll_name = line;
    }else if( SpecUtils::istarts_with(label, "Test_description") )
    {
      test_desc = line;
    }else if( SpecUtils::istarts_with(label, "Comment") )
    {
      comment = line;
    }else if( SpecUtils::istarts_with(label, "Date_Time") )
    {
      date_time = line;
    }else if( SpecUtils::istarts_with(label, "Source_area_cm2") )
    {
      src_area = line + " cm2";  //It looks like "Source_area_cm2" is always used, so we can assume cm2 always.
    }else if( SpecUtils::istarts_with(label, "Source_grams") )
    {
      src_grams = line + " g";
    }else if( SpecUtils::istarts_with(label, "keV_eff_%err") )
    {
      // line == "45.00    1.07165e-4   15.0    5.61115e-13   -0.000001   -0.000003     1022"
      //  The label has the name of each column: "keV_eff_%err_effw_%cnvrg(i)_%cnvrg(i-1)_pntsN"
      const size_t num_columns = 1 + std::count( begin(label), end(label), '_' );
      vector<float> values;
      if( !SpecUtils::split_to_floats( line, values ) || (values.size() != num_columns) )
        throw runtime_error( "parseEccFile: expected " + to_string(num_columns) + " numbers for '" + label
                             + "', but got '" + line + "'." );
      
      if( values.size() > 3 )
      {
        EnergyEfficiencyPair ene_eff;
        ene_eff.energy = values[0];
        ene_eff.efficiency = values[1];
        energy_efficiencies.push_back( ene_eff );
        
        if( ene_eff.energy <= 10.0 ) //ISOCS only goes down to 45 keV, but we'll be generous
          throw runtime_error( "parseEccFile: energy <10 keV (" + to_string(ene_eff.energy) + ")" );
        if( ene_eff.energy > 8000.0 ) //ISOCS only goes up to 7 MeV, but we'll be generous
          throw runtime_error( "parseEccFile: energy >8 MeV (" + to_string(ene_eff.energy) + ")" );
        
        if( (ene_eff.efficiency < 0.0) || IsNan(ene_eff.efficiency) || IsInf(ene_eff.efficiency) )
          throw runtime_error( "parseEccFile: efficiency <0 ("
                              + to_string(ene_eff.efficiency) + " at " + to_string(ene_eff.energy)
                              + " keV)" );

        // %err (values[2]) and %cnvrg(i) (values[4]) are percentages; convert
        //  to fractional 1-sigma.  (The old code used 0.001f here, which was
        //  10x too small.)
        float base_frac = 0.01f * values[2];
        if( (base_frac < 0.0f) || IsNan(base_frac) || IsInf(base_frac) )
          base_frac = 0.0f;

        float conv_frac = 0.0f;
        if( values.size() > 4 )
        {
          conv_frac = 0.01f * std::fabs( values[4] );
          if( IsNan(conv_frac) || IsInf(conv_frac) )
            conv_frac = 0.0f;
        }

        uncert_energies.push_back( ene_eff.energy );
        baseline_frac.push_back( base_frac );
        convergence_frac.push_back( conv_frac );
      }//if( values.size() > 3 )
    }//if( label is some value ) / else if( ... )
  }//while( SpecUtils::safe_get_line( input, line, 8192 ) )
  
  if( energy_efficiencies.size() < 4 )
    throw runtime_error( "parseEccFile: not enough energy efficiency pairs found." );
  
  // Make sure efficiency points are sorted - even though they already should be.
  std::sort( begin(energy_efficiencies), end(energy_efficiencies),
    []( const EnergyEfficiencyPair &lhs, const EnergyEfficiencyPair &rhs) -> bool {
    return lhs.energy < rhs.energy;
  } );
  
  shared_ptr<DetectorPeakResponse> answer = make_shared<DetectorPeakResponse>();
  answer->m_name = det_name;
  if( !ISOCS_fname.empty() )
    answer->m_name += (answer->m_name.empty() ? "" : " - ") + ISOCS_fname;
  if( !coll_name.empty() )
    answer->m_name += (answer->m_name.empty() ? "" : " - ") + coll_name;
  
  answer->m_description = comment;
  if( !test_desc.empty() )
    answer->m_description += (answer->m_description.empty() ? "" : ". ") + test_desc;
  //if( !date_time.empty() )
  //  answer->m_description += (answer->m_description.empty() ? "" : " - ") + date_time;
  if( !src_area.empty() )
  {
    try
    {
      //Ex. "300 cm2"
      // Instead we could use regex from PhysicalUnits to extract the number.
      const size_t pos = src_area.find("cm2");
      if( pos == string::npos )
        throw runtime_error( "no 'cm2' in src area string." );
      const string number = SpecUtils::trim_copy( src_area.substr(0,pos) );
      
      double area = 0.0;
      if( !XmlUtils::parse_number( number, area ) )
        throw runtime_error( "Failed to parse '" + number + "' as a number." );
      
      source_area = area * PhysicalUnits::cm2;
    }catch( std::exception &e )
    {
      cerr << "Failed to interpret '" << src_area << "' as a surface area: " << e.what() << "." << endl;
    }
    
    answer->m_description += (answer->m_description.empty() ? "" : ". Src area: ") + src_area;
  }
  if( !src_grams.empty() )
  {
    try
    {
      source_mass = PhysicalUnits::stringToMass( src_grams );
    }catch( std::exception &e )
    {
      cerr << "Failed to interpret '" << src_grams << "' as a mass: " << e.what() << "." << endl;
    }
    answer->m_description += (answer->m_description.empty() ? "" : ". Src mass: ") + src_grams;
  }
  
  answer->m_detectorDiameter = 0.0f;
  {
    std::shared_ptr<DetectorEfficiencyCurve> eff = std::make_shared<DetectorEfficiencyCurve>();
    eff->setFromPairs( energy_efficiencies, static_cast<float>(PhysicalUnits::keV) );
    answer->m_efficiency = eff;
  }
  answer->m_resolutionForm = ResolutionFnctForm::kNumResolutionFnctForm;
  answer->m_efficiencySource = DrfSource::IsocsEcc;
  answer->m_flags = 0;
  answer->m_lowerEnergy = energy_efficiencies.front().energy;
  answer->m_upperEnergy = energy_efficiencies.back().energy;
  answer->m_createdUtc = std::time(nullptr);
  answer->m_lastUsedUtc = answer->m_createdUtc;
  answer->m_geomType = EffGeometryType::FixedGeomTotalAct;
  answer->m_parentHash = 0;

  // Attach a default (fully-correlated) efficiency uncertainty so that
  //  non-interactive callers (batch/LLM/DrfSelect) get uncertainties without
  //  extra work.  Interactive callers may override this via EccUncertOptions.
  if( uncert_energies.size() >= 2 )
  {
    try
    {
      std::shared_ptr<DetectorEfficiencyUncert> uncert
        = DetectorEfficiencyUncert::fromCorrelatedPlusDiagonal( uncert_energies,
                                        baseline_frac, convergence_frac,
                                        DetectorEfficiencyUncert::sm_fullyCorrelatedLength );
      if( uncert )
      {
        std::shared_ptr<DetectorEfficiencyCurve> eff
          = std::make_shared<DetectorEfficiencyCurve>( *answer->m_efficiency );
        eff->setUncertainty( uncert );
        answer->m_efficiency = eff;
      }//if( uncert )
    }catch( std::exception &e )
    {
      cerr << "parseEccFile: failed to build efficiency uncertainty: " << e.what() << endl;
    }
  }//if( uncert_energies.size() >= 2 )

  answer->computeHash();

  EccParseResult result;
  result.drf = answer;
  result.sourceArea = source_area;
  result.sourceMass = source_mass;
  result.uncertEnergies = uncert_energies;
  result.baselineFrac = baseline_frac;
  result.convergenceFrac = convergence_frac;

  return result;
}//shared_ptr<DetectorPeakResponse> parseEccFile( std::istream &input )


namespace
{
/** Explains why an ANGLE file yielded no usable efficiency curve.  ANGLE only
 writes per-energy efficiencies when the calculation had a reference efficiency
 curve to transfer from, and several of its file types carry no results at all,
 so name the actual reason rather than the count that came up short. */
std::string angleNoCurveReason( const AngleOutxContents &contents )
{
  if( contents.results.empty() )
  {
    if( contents.hasGeometry && !contents.hasReference )
      return "This ANGLE file describes a detector, but contains no calculated results"
             " (it looks like an ANGLE detector definition, '.detx').  Its physical detector"
             " model can still be used, but there is no efficiency curve to import.";
    if( contents.hasReference )
      return "This ANGLE file contains a reference efficiency curve, but no calculated"
             " results (it looks like an ANGLE reference curve, '.recx', or a set of"
             " calculation parameters, '.savx').";
    return "This ANGLE file contains no <results> element, so there is no efficiency"
           " curve to import.";
  }//if( contents.results.empty() )

  size_t n_eff = 0;
  for( const AngleResultRow &row : contents.results )
    n_eff += row.hasEfficiency ? 1u : 0u;

  if( !n_eff )
    return "This ANGLE calculation was run without a reference efficiency curve, so its"
           " results give solid angles only - ANGLE did not compute any efficiencies to"
           " import.";

  return "This ANGLE file has only " + std::to_string(n_eff)
         + " result(s) with an efficiency; at least 4 are needed to build a detector"
           " response.";
}//angleNoCurveReason(...)


#if( PERFORM_DEVELOPER_CHECKS )
/** Self-consistency dev-check: evaluate each fitted-region polynomial (as
 written in ANGLE's XML comment) and assert it reproduces the measured
 reference points in that region.  Purely a build-time sanity check.
 */
void checkAngleFitRegions( const AngleOutxContents &contents )
{
  if( contents.fitRegions.empty() || contents.referencePoints.empty() )
    return;

  for( const AngleOutxContents::FitRegion &region : contents.fitRegions )
  {
    if( region.equation.empty() )
      continue;

    // The comment is "log10 e = <RHS>", with the energy variable written as
    //  "Eg" (a non-ASCII gamma).  Take the RHS, drop non-ASCII bytes (turning
    //  the variable into a bare "E"), and turn "log10 E" into "log10(E)".
    const size_t eq_pos = region.equation.find( '=' );
    if( eq_pos == string::npos )
      continue;

    string expr;
    for( size_t i = eq_pos + 1; i < region.equation.size(); ++i )
    {
      const char c = region.equation[i];
      if( static_cast<unsigned char>(c) < 0x80 )
        expr += c;
    }
    SpecUtils::ireplace_all( expr, "log10 E", "log10(E)" );

    try
    {
      MathFormula::Syntax syntax;
      syntax.variables.push_back( "E" );
      const MathFormula log10_eff( expr, syntax );

      for( const pair<float,float> &pt : contents.referencePoints )
      {
        const double energy = pt.first;
        const double measured = pt.second;
        if( (energy < region.startKeV) || (energy > region.endKeV) || (measured <= 0.0) )
          continue;

        const double predicted = std::pow( 10.0, log10_eff(energy) );
        const double rel_diff = std::fabs( predicted - measured ) / measured;

        // Loose tolerance: this validates our extraction of both the points
        //  and the equation, not the quality of ANGLE's fit.
        assert( rel_diff < 0.15 );
        if( rel_diff >= 0.15 )
          cerr << "checkAngleFitRegions: region [" << region.startKeV << "," << region.endKeV
               << "] eqn at " << energy << " keV predicts " << predicted
               << " vs measured " << measured << " (rel " << rel_diff << ")" << endl;
      }//for( reference points )
    }catch( const MathFormula::Error &e )
    {
      cerr << "checkAngleFitRegions: could not evaluate '" << expr << "': " << e.what() << endl;
    }
  }//for( fit regions )
}//checkAngleFitRegions(...)
#endif //PERFORM_DEVELOPER_CHECKS
}//anonymous namespace


std::shared_ptr<DetectorPeakResponse>
  DetectorPeakResponse::parseAngleOutxFile( std::istream &input )
{
  return parseAngleOutxFileFull( input ).fixedGeomDrf;
}//shared_ptr<DetectorPeakResponse> parseAngleOutxFile( std::istream &input )


AngleOutxContents DetectorPeakResponse::parseAngleOutxFileFull( std::istream &input )
{
  // All of the XML work lives in src/AngleOutxImport.cpp; what is left here is
  //  turning the <results> rows into the fixed-geometry DRF (Mode B), which is
  //  the only part that needs DetectorPeakResponse's private state.
  AngleOutxContents contents = AngleOutx::parse( input );

  vector<EnergyEfficiencyPair> energy_efficiencies;
  vector<pair<float,float>> energy_precision;

  for( const AngleResultRow &row : contents.results )
  {
    if( !row.hasEfficiency )
      continue;

    EnergyEfficiencyPair eep;
    eep.energy = static_cast<float>( row.energyKeV );
    eep.efficiency = static_cast<float>( row.efficiency );
    energy_efficiencies.push_back( eep );

    // "efficiencyPrecision" is the precision ANGLE actually achieved at this
    //  energy, IN PERCENT - the same unit as the requested `<precision>`, per
    //  https://www.angle.me/calculation-results-data-specification.html.  (The
    //  shipped test fixture makes this unambiguous: it requests
    //  `<precision>1</precision>` and its 75 results come back 1.028 - 1.414,
    //  i.e. a hair worse than the 1% asked for.)
    if( row.efficiencyPrecision > 0.0 )
      energy_precision.emplace_back( eep.energy, static_cast<float>(row.efficiencyPrecision) );
  }//for( const AngleResultRow &row : contents.results )

  if( energy_efficiencies.size() < 4 )
    throw runtime_error( angleNoCurveReason(contents) );

  // Distance from the outer detector face in to the ACTIVE germanium: every
  //  front-facing layer of the housing / gap / endcap stack, plus the dead
  //  layer carved out of the crystal's front.  (CeeLo's endcap_front_offset_cm()
  //  is the same sum without the dead layer, since that moves the active face
  //  rather than the crystal face.)
  double setback = contents.deadLayerFront;
  for( const AngleOutxContents::Layer &layer : contents.layers )
  {
    if( !layer.behindCrystal )
      setback += layer.front;
  }

  shared_ptr<DetectorPeakResponse> answer = make_shared<DetectorPeakResponse>();
  answer->m_name = contents.detName;
  if( !contents.detDescription.empty() )
    answer->m_name += (answer->m_name.empty() ? "" : " - ") + contents.detDescription;

  answer->m_description = "ANGLE .outx";
  if( setback > 0.0 )
    answer->m_description += ", setback=" + to_string( setback / PhysicalUnits::mm ) + "mm";

  answer->m_detectorDiameter = static_cast<float>( 2.0 * contents.crystalRadius );
  answer->m_detectorSetback = setback;
  {
    std::shared_ptr<DetectorEfficiencyCurve> eff = std::make_shared<DetectorEfficiencyCurve>();
    eff->setFromPairs( energy_efficiencies, static_cast<float>(PhysicalUnits::keV) );
    answer->m_efficiency = eff;
  }
  answer->m_resolutionForm = ResolutionFnctForm::kNumResolutionFnctForm;
  answer->m_efficiencySource = DrfSource::AngleOutx;
  answer->m_flags = 0;
  answer->m_lowerEnergy = energy_efficiencies.front().energy;
  answer->m_upperEnergy = energy_efficiencies.back().energy;
  answer->m_createdUtc = std::time( nullptr );
  answer->m_lastUsedUtc = answer->m_createdUtc;
  answer->m_geomType = EffGeometryType::FixedGeomTotalAct;
  answer->m_parentHash = 0;

  // Convert the per-energy multiplicative precision factors into a node
  //  covariance of the fractional efficiency error, assuming the default
  //  log-energy correlation length (ANGLE errors are dominated by smooth,
  //  systematic transfer/geometry-model effects, so nearby energies are
  //  strongly correlated).
  if( energy_precision.size() >= 4 )
  {
    vector<float> uncert_energies, frac_uncerts;
    for( const pair<float,float> &ep : energy_precision )
    {
      // Percent -> the fractional 1-sigma `fromPointUncerts` wants.
      const float frac = 0.01f * ep.second;
      if( (frac >= 0.0f) && !IsNan(frac) && !IsInf(frac) )
      {
        uncert_energies.push_back( ep.first );
        frac_uncerts.push_back( frac );
      }
    }//for( const pair<float,float> &ep : energy_precision )

    if( uncert_energies.size() >= 4 )
    {
      try
      {
        std::shared_ptr<DetectorEfficiencyCurve> eff
                  = std::make_shared<DetectorEfficiencyCurve>( *answer->m_efficiency );
        eff->setUncertainty( DetectorEfficiencyUncert::fromPointUncerts( uncert_energies, frac_uncerts ) );
        answer->m_efficiency = eff;
      }catch( std::exception &e )
      {
        cerr << "parseAngleOutxFile: failed to create efficiency uncertainty: "
             << e.what() << endl;
      }
    }//if( uncert_energies.size() >= 4 )
  }//if( energy_precision.size() >= 4 )

  answer->computeHash();

  contents.fixedGeomDrf = answer;

#if( PERFORM_DEVELOPER_CHECKS )
  // Self-consistency check: ANGLE's own fitted region polynomials should
  //  reproduce its measured reference points.  Only done in developer builds;
  //  never affects the returned data.
  checkAngleFitRegions( contents );
#endif

  return contents;
}//AngleOutxContents parseAngleOutxFileFull( std::istream &input )



DetectorPeakResponse::EffCsvParseResult
DetectorPeakResponse::parseEfficiencyCsvFile( std::istream &input )
{
  // Read all lines from the input
  vector<string> all_lines;
  string line;
  while( SpecUtils::safe_get_line( input, line, 64 * 1024 ) )
  {
    if( all_lines.size() > 5000 )
      throw runtime_error( "Efficiency CSV file has too many lines." );
    all_lines.push_back( line );
  }

  if( all_lines.size() < 3 )
    throw runtime_error( "Efficiency CSV file has too few lines." );

  EffCsvParseResult result;

  // Whitespace at the end of lines isn't wanted, but a tab at the start is an empty cell.
  for( string &txt : all_lines )
    txt.erase( txt.find_last_not_of( " \t\r\n" ) + 1 );

  const auto is_blank_or_comment = [&all_lines]( const size_t index ) -> bool {
    const size_t pos = all_lines[index].find_first_not_of( " \t" );
    return (pos == string::npos) || (all_lines[index][pos] == '#');
  };

  const auto is_space_separated = []( const string &txt ) -> bool {
    return (txt.find_first_of( ",\t" ) == string::npos);
  };

  // A tab next to a comma is only there to line up the columns, and is not another separator.
  const auto remove_space_at_commas = []( const string &txt ) -> string {
    string answer;
    for( const char c : txt )
    {
      const bool is_space = ((c == ' ') || (c == '\t'));
      if( c == ',' )
        answer.erase( answer.find_last_not_of( " \t" ) + 1 );
      if( !is_space || answer.empty() || (answer.back() != ',') )
        answer += c;
    }
    return answer;
  };//remove_space_at_commas

  // Splits at commas and tabs, or for a line with neither, at spaces.  Empty cells are kept, so that each cell has the
  //  same index as its title, except for the ones at the end.
  const auto split_cells = [&]( const string &txt, size_t *num_empty_at_end = nullptr ) -> vector<string> {
    vector<string> cells;
    if( is_space_separated( txt ) )
    {
      SpecUtils::split( cells, txt, " " );
    }else
    {
      // Without an escape character, since remarks or file names may have a backslash.  And an unpaired
      //  quote is just part of the text, like for 5 inches.
      const bool paired_quotes = ((std::count( begin(txt), end(txt), '"' ) % 2) == 0);
      const string no_escape, delims = ",\t", quote = (paired_quotes ? "\"" : "");
      const boost::escaped_list_separator<char> separator( no_escape, delims, quote );
      const string line_txt = remove_space_at_commas( txt );
      const boost::tokenizer<boost::escaped_list_separator<char>> tokens( line_txt, separator );
      for( const string &token : tokens )
        cells.push_back( SpecUtils::trim_copy( token ) );
    }

    const size_t num_cells = cells.size();
    remove_padding( cells );
    if( num_empty_at_end )
      *num_empty_at_end = num_cells - cells.size();
    return cells;
  };//split_cells

  // Gets the number in a cell; returns false if there is no such cell, or it is not only a number.
  const auto cell_value = []( const vector<string> &cells, const int col, float &value ) -> bool {
    double number = 0.0;
    if( (col < 0) || (col >= static_cast<int>(cells.size())) || !XmlUtils::parse_number( cells[col], number ) )
      return false;

    value = static_cast<float>( number );
    return !IsInf( value );
  };//cell_value

  // Same as `cell_value`, but spreadsheet programs may save an energy with thousands separators, such as "1,173.0".
  const auto energy_value = [&cell_value]( const vector<string> &cells, const int col, float &value ) -> bool {
    static const std::regex thousands_regex( "[1-9]\\d{0,2}(,\\d{3})+(\\.\\d*)?" );
    if( (col < 0) || (col >= static_cast<int>(cells.size()))
       || (cells[col].size() >= 32) || !std::regex_match( cells[col], thousands_regex ) )
      return cell_value( cells, col, value );

    string txt = cells[col];
    txt.erase( std::remove( begin(txt), end(txt), ',' ), end(txt) );
    return cell_value( { txt }, 0, value );
  };//energy_value

  const auto count_numbers = [&energy_value]( const vector<string> &cells ) -> size_t {
    float value;
    size_t num_numbers = 0;
    for( size_t col = 0; col < cells.size(); ++col )
      num_numbers += energy_value( cells, static_cast<int>(col), value );
    return num_numbers;
  };//count_numbers

  // GADRAS has the units on their own line: "(keV),(%),(%),..."
  const auto is_units = []( const vector<string> &cells ) -> bool {
    const auto pos = std::find_if( begin(cells), end(cells), []( const string &cell ){ return !cell.empty(); } );
    return (pos != end(cells)) && (((*pos)[0] == '(') || ((*pos)[0] == '['));
  };

  const auto without_empty = []( vector<string> cells ) -> vector<string> {
    cells.erase( std::remove( begin(cells), end(cells), string() ), end(cells) );
    return cells;
  };

  // Tabs may be repeated in the titles only to line up the columns.  The empty titles this makes are then removed, and
  //  these are their columns, since the tabs may be repeated in the rows as well.
  vector<size_t> alignment_columns;
  const auto is_aligned_row = [&alignment_columns]( const vector<string> &cells ) -> bool {
    return !alignment_columns.empty()
           && std::all_of( begin(alignment_columns), end(alignment_columns), [&cells]( const size_t col ){
                return (col >= cells.size()) || cells[col].empty();
              } );
  };//is_aligned_row

  // Gets the cells of a row, without the columns that are empty in this row and the ones after it, since those are only
  //  there because the rows are lined up with repeated tabs.
  const auto cells_with_values = [&]( const size_t index ) -> vector<string> {
    vector<string> cells = split_cells( all_lines[index] );
    for( size_t i = index + 1; i < all_lines.size(); ++i )
    {
      const vector<string> row = split_cells( all_lines[i] );
      if( !row.empty() && !count_numbers( row ) )
        break;

      for( size_t col = 0; col < std::min( cells.size(), row.size() ); ++col )
      {
        if( cells[col].empty() )
          cells[col] = row[col];
      }
    }//for( loop over the rows after it )

    return without_empty( cells );
  };//cells_with_values

  // Gets the titles on a line, including the units on the next line; returns empty if the line does not have titles.
  const auto get_titles = [&]( const size_t index ) -> vector<string> {
    alignment_columns.clear();

    // Skips the lines that only underline the titles too
    size_t next = index + 1;
    while( (next < all_lines.size())
          && (is_blank_or_comment( next ) || (all_lines[next].find_first_not_of( " \t,-=_+|" ) == string::npos)) )
      next += 1;

    const vector<string> next_cells = (next < all_lines.size()) ? split_cells( all_lines[next] ) : vector<string>();

    vector<string> titles;
    if( !is_space_separated( all_lines[index] ) )
      titles = split_cells( all_lines[index] );
    else if( count_numbers( next_cells ) || is_units( next_cells ) )
      titles = space_separated_titles( SpecUtils::trim_copy( all_lines[index] ), cells_with_values( next ),
                                       is_units( next_cells ) );

    // An empty title between two commas, or before the first one, is a real column
    const size_t num_titles = titles.size();
    const string title_line = remove_space_at_commas( all_lines[index] );
    if( (title_line.find( '\t' ) != string::npos) && (title_line[0] != ',')
       && (title_line.find( ",," ) >= title_line.find_last_not_of( ',' )) )
    {
      for( size_t col = 0; col < num_titles; ++col )
      {
        if( titles[col].empty() )
          alignment_columns.push_back( col );
      }
    }//if( titles may be lined up with tabs )

    // If there are values in the columns without a title, they are really columns.
    bool have_data = false;
    for( size_t i = next; !alignment_columns.empty() && (i < all_lines.size()); ++i )
    {
      const vector<string> cells = split_cells( all_lines[i] );
      if( cells.empty() )
        continue;

      const bool is_data = (count_numbers( cells ) > 0);
      if( have_data && !is_data )
        break;
      have_data = is_data;

      // With more cells than titles, the tabs of this row are repeated too, but maybe not at the same columns
      const bool in_order = (cells.size() > num_titles)
                            && (without_empty( cells ).size() == (num_titles - alignment_columns.size()));
      if( is_data && (cells.size() >= num_titles) && !is_aligned_row( cells ) && !in_order )
        alignment_columns.clear();
    }//for( loop over data lines )

    if( !alignment_columns.empty() )
      titles = without_empty( titles );

    if( is_units( next_cells ) )
    {
      const bool same_columns = alignment_columns.empty() && (next_cells.size() <= titles.size());
      const vector<string> units = same_columns ? next_cells : without_empty( next_cells );
      for( size_t col = 0; (col < units.size()) && (col < titles.size()); ++col )
        titles[col] += (titles[col].empty() ? "" : " ") + units[col];
    }

    return titles;
  };//get_titles

  // The titles are on one of the first three lines, but not on one with data
  vector<size_t> title_lines;
  for( size_t i = 0, num_checked = 0; (i < all_lines.size()) && (num_checked < 3); ++i )
  {
    if( is_blank_or_comment( i ) )
      continue;

    num_checked += 1;
    if( count_numbers( split_cells( all_lines[i] ) ) < 2 )
      title_lines.push_back( i );
  }

  // Use the last line with titles that we know, since text before them may be about energies and efficiencies as well.
  //  If there isn't one, use the first line where the position of the columns will do.
  EffCsvColumns columns;
  vector<string> titles;
  size_t titles_index = 0;
  for( const bool by_position : { false, true } )
  {
    for( size_t n = 0; ((columns.energy < 0) || (columns.efficiency < 0)) && (n < title_lines.size()); ++n )
    {
      titles_index = title_lines[by_position ? n : (title_lines.size() - 1 - n)];
      titles = get_titles( titles_index );
      columns = find_eff_csv_columns( titles, by_position );
    }
  }//for( const bool by_position : { false, true } )

  if( (columns.energy < 0) || (columns.efficiency < 0) )
    throw runtime_error( "The efficiency CSV must start with the titles of its columns, separated by commas, with one"
                         " for the energy and one for the efficiency - for example \"Energy (keV), Efficiency (%)\"." );

  // The rows may be lined up with repeated tabs, and not have a number for each title, or have more of them.  If no row has
  //  anything in the column of the energy, or of the efficiency, then the columns that are empty in all rows are only there
  //  because of the tabs.  If the rows are not wider than the titles, it could also be that the efficiencies are missing, unless
  //  the tabs are repeated after every number.
  vector<bool> has_value;  //for each column of the rows; empty if the rows are not lined up like this
  if( alignment_columns.empty() )
  {
    bool only_tabs = true, have_data = false;
    for( size_t i = titles_index + 1; i < all_lines.size(); ++i )
    {
      const vector<string> cells = is_blank_or_comment( i ) ? vector<string>() : split_cells( all_lines[i] );
      if( cells.empty() )
        continue;

      const bool is_data = (count_numbers( cells ) > 0);
      if( have_data && !is_data )
        break;
      if( !is_data )
        continue;

      have_data = true;
      const string row_txt = remove_space_at_commas( all_lines[i] );
      only_tabs = only_tabs && (row_txt.find( '\t' ) != string::npos) && (row_txt.find( ",," ) == string::npos);
      has_value.resize( std::max( has_value.size(), cells.size() ), false );
      for( size_t col = 0; col < cells.size(); ++col )
        has_value[col] = has_value[col] || !cells[col].empty();
    }//for( loop over data lines )

    const auto is_empty_column = [&has_value]( const int col ) -> bool {
      return (col < static_cast<int>(has_value.size())) && !has_value[col];
    };
    bool all_repeated = true;
    for( size_t col = 1; col < has_value.size(); ++col )
      all_repeated = all_repeated && !(has_value[col-1] && has_value[col]);

    if( !only_tabs || !(is_empty_column( columns.energy ) || is_empty_column( columns.efficiency ))
       || ((has_value.size() <= titles.size()) && !all_repeated) )
      has_value.clear();
  }//if( the titles are not lined up )

  const string &energy_title = titles[columns.energy];
  const string &eff_title = titles[columns.efficiency];
  bool is_percentage = (eff_title.find( '%' ) != string::npos);
  bool is_gadras_percent = (eff_title.find( "(%" ) != string::npos);

  // The unit may also be in the text before the titles, such as "Efficiencies (%) of my detector" (but not in one like
  //  "Relative efficiency (%): 40")
  for( size_t i = 0; !is_percentage && (i < titles_index); ++i )
  {
    static const std::regex eff_unit_regex( "\\beff[a-z]*\\.?\\s*\\(%\\)(?!\\s*[:=,]?\\s*\\d)", std::regex::icase );
    is_percentage = is_gadras_percent = !is_blank_or_comment( i ) && (all_lines[i].size() < 1024)
                                        && std::regex_search( all_lines[i], eff_unit_regex );
  }//for( loop over lines before the titles )

  // Detect energy units from column name (e.g., "Energy[keV]", "energy_keV", "EnergyMeV")
  float energy_units_scale = static_cast<float>( PhysicalUnits::keV ); // default keV
  bool energy_units_from_header = false; // whether we detected energy units from the header
  for( const string &word : title_words( energy_title ) )
  {
    if( SpecUtils::iends_with( word, "mev" ) )
      energy_units_scale = static_cast<float>( PhysicalUnits::MeV );
    else if( SpecUtils::iends_with( word, "kev" ) || (word == "ke") )
      energy_units_scale = static_cast<float>( PhysicalUnits::keV );
    else if( (word == "ev") || (SpecUtils::starts_with( word, "en" ) && SpecUtils::iends_with( word, "ev" )) )
      energy_units_scale = static_cast<float>( PhysicalUnits::eV );
    else
      continue;

    energy_units_from_header = true;
    break;
  }//for( const string &word : title_words( energy_title ) )

  // The uncertainty is in the units of the efficiency, unless its title says it is relative to the efficiency, or it is in
  //  percent, but the efficiency isn't.
  bool uncert_is_percent = false, uncert_is_relative = false;
  if( columns.uncertainty >= 0 )
  {
    const auto says_relative = []( const string &title ) -> bool {
      const vector<string> words = title_words( title );
      return std::any_of( begin(words), end(words), []( const string &word ){
        return SpecUtils::starts_with( word, "rel" ) || SpecUtils::starts_with( word, "frac" );
      } );
    };

    const string &uncert_title = titles[columns.uncertainty];
    uncert_is_percent = (uncert_title.find( '%' ) != string::npos);
    uncert_is_relative = (uncert_is_percent && !is_percentage)
                         || (says_relative( uncert_title ) && !says_relative( eff_title ));
  }//if( columns.uncertainty >= 0 )

  // The GADRAS Efficiency.csv "PTOT" column gives the total efficiency of
  //  the detector (probability of depositing any energy, not just the full
  //  energy) - capture it for cascade-summing corrections.
  int total_col_index = -1;
  for( size_t col = 0; is_percentage && (total_col_index < 0) && (col < titles.size()); ++col )
  {
    if( title_words( titles[col] ) == vector<string>( 1, "ptot" ) )
      total_col_index = static_cast<int>( col );
  }


  // Parse data lines
  vector<EnergyEfficiencyPair> energy_efficiencies;

  // Fractional efficiency uncertainty of each point, when an uncertainty
  //  column is present; same ordering as `energy_efficiencies`, with values
  //  <= 0 for points without a (valid) uncertainty.
  vector<float> frac_uncertainties;

  // Total efficiency (fraction) of each point, when a total-efficiency column
  //  (GADRAS "PTOT") is present; same ordering as `energy_efficiencies`, with
  //  values < 0 for points without a (valid) total efficiency.
  vector<float> total_efficiencies;

  const auto line_description = [&all_lines]( const size_t index ) -> string {
    string txt = SpecUtils::trim_copy( all_lines[index] );
    SpecUtils::utf8_limit_str_size( txt, 80 );
    return "line " + to_string( index + 1 ) + " ('" + txt + "')";
  };

  const auto throw_bad_row = [&line_description]( const size_t index ){
    throw runtime_error( "The energy or efficiency on " + line_description( index )
                         + " of the efficiency CSV is not a number." );
  };

  const auto throw_comma_row = [&line_description]( const size_t index ){
    throw runtime_error( "The comma in the number on " + line_description( index ) + " of the efficiency CSV may be a"
                         " decimal comma; please use decimal points, and no thousands separators." );
  };

  // An energy like "1,173" has either a thousands separator or a decimal comma.  To tell, keep the energies as they would be
  //  with decimal commas, the first line with such an energy, and if any number has a decimal point.
  vector<float> decimal_comma_energies;
  size_t ambiguous_index = 0;
  bool have_decimal_point = false;

  // The first line with more numbers than there are titles, where some may be the decimals of the number before them.
  size_t extra_digits_index = 0;

  // Same, but with text at the end, which may also be a remark on that line, so this only counts if there are more of these
  //  lines than ones where such numbers have a title each.
  size_t text_digits_index = 0;
  int num_text_digits = 0;  //the first minus the second kind of lines

  // The columns for the names of nuclides, but not ones like "Nuclide activity"
  vector<size_t> nuclide_columns;
  for( size_t col = 0; col < titles.size(); ++col )
  {
    const vector<string> words = title_words( titles[col] );
    if( !words.empty() && (SpecUtils::iends_with( words.back(), "nuclide" ) || SpecUtils::iends_with( words.back(), "nuclides" )
                           || SpecUtils::iends_with( words.back(), "isotope" ) || SpecUtils::iends_with( words.back(), "isotopes" )) )
      nuclide_columns.push_back( col );
  }//for( loop over titles )

  size_t num_empty_titles = 0;  //at the end
  split_cells( all_lines[titles_index], &num_empty_titles );

  // The largest energy with a comma
  float max_comma_energy = 0.0f;
  size_t max_comma_index = 0;

  // The line that ended the data, whether it has a number for the efficiency, and whether there are more data lines after it.
  size_t end_index = 0;
  bool end_has_eff = false, data_after_end = false;

  for( size_t i = titles_index + 1; i < all_lines.size(); ++i )
  {
    if( is_blank_or_comment( i ) )
      continue;

    size_t num_empty_cells = 0;  //at the end
    vector<string> cells = split_cells( all_lines[i], &num_empty_cells );
    if( cells.empty() )
      continue;  // an empty row of a spreadsheet

    for( size_t col = std::min( cells.size(), has_value.size() ); col > 0; --col )
    {
      if( !has_value[col-1] )
        cells.erase( begin(cells) + col - 1 );
    }

    if( is_aligned_row( cells ) )
    {
      for( size_t j = alignment_columns.size(); j > 0; --j )
      {
        if( alignment_columns[j-1] < cells.size() )
          cells.erase( begin(cells) + alignment_columns[j-1] );
      }
    }//if( is_aligned_row( cells ) )

    // Tabs may also be repeated only in the rows; if there is a number for each title, then they are in order.
    vector<float> numbers;
    if( (cells.size() != titles.size()) && (all_lines[i].find( '\t' ) != string::npos)
       && SpecUtils::split_to_floats( all_lines[i], numbers ) && (numbers.size() == titles.size()) )
    {
      SpecUtils::split( cells, all_lines[i], " ,\t" );
    }

    EnergyEfficiencyPair point;  // energy units applied after parsing
    const bool have_energy = energy_value( cells, columns.energy, point.energy );
    const bool have_eff = cell_value( cells, columns.efficiency, point.efficiency );

    if( end_index )
    {
      if( have_energy && have_eff )
      {
        if( end_has_eff )
          throw_bad_row( end_index );
        data_after_end = true;
      }
      continue;
    }//if( end_index )

    if( !have_energy || !have_eff )
    {
      // Rows like "344,N/A" or "3 44,0.3" are points we can't read, but text (or a sum) is fine before or after the data.
      const bool energy_has_digit = (columns.energy < static_cast<int>(cells.size()))
                                    && (cells[columns.energy].find_first_of( "0123456789" ) != string::npos);
      if( have_energy || (have_eff && energy_has_digit) )
        throw_bad_row( i );

      if( have_eff || !energy_efficiencies.empty() )
      {
        end_index = i;
        end_has_eff = have_eff;
      }
      continue;
    }//if( !have_energy || !have_eff )

    // The commas of "60<tab>0,40" are not separators, although they have been used as such above
    if( (all_lines[titles_index].find( ',' ) == string::npos) && (all_lines[i].find( '\t' ) != string::npos) )
    {
      static const std::regex decimal_comma_regex( "[+\\-]?\\d{1,9},\\d{1,9}(E[+\\-]?\\d{1,3})?\\s*%?", std::regex::icase );
      vector<string> tab_cells;
      SpecUtils::split( tab_cells, all_lines[i], "\t" );
      for( string &cell : tab_cells )
      {
        SpecUtils::trim( cell );
        if( (cell.size() < 32) && std::regex_match( cell, decimal_comma_regex ) )
          throw_comma_row( i );
      }
    }//if( only tabs are separators )

    for( size_t col = 0; !have_decimal_point && (col < cells.size()); ++col )
    {
      float value;
      have_decimal_point = (cells[col].find( '.' ) != string::npos) && energy_value( cells, static_cast<int>(col), value );
    }

    // The decimals may have an exponent, like the "05E+01" of "4,05E+01"
    const auto can_be_decimals = []( const string &cell ) -> bool {
      static const std::regex decimals_regex( "\\d+(E[+\\-]?\\d{1,3})?\\s*%?", std::regex::icase );
      return (cell.size() < 32) && std::regex_match( cell, decimals_regex );
    };

    // Starts like "Am241", "Cs-137", "Co 60", "99mTc", or "137 Cs", but not a number, like "51E+01", or a length, like "25 cm"
    const auto is_nuclide = [&can_be_decimals]( const string &cell ) -> bool {
      static const std::regex nuclide_regex( "([A-Za-z]{1,2}[\\- ]?\\d{2,3}[mM]?|\\d{2,3}[mM]?(-?[A-Za-z]| [A-Z])[A-Za-z]?)"
                                             "(?![A-Za-z0-9])" );
      return !can_be_decimals( cell ) && std::regex_search( cell, nuclide_regex, std::regex_constants::match_continuous );
    };

    // If there is a number where the nuclide should be, and then the nuclide, like in "662,15,1,Cs137", the number may be the
    //  decimals of the one before it.  Same for "662,15,1,", if these are more cells than there are titles.  The empty cells
    //  this takes at the end are not in `cells`.  And if the nuclide is where it should be, so are the cells before it.
    size_t num_in_order = 0;
    bool nuclide_after_number = false;
    for( const size_t col : nuclide_columns )
    {
      if( col >= cells.size() )
        break;

      if( is_nuclide( cells[col] ) )
      {
        num_in_order = col + 1;
      }else if( can_be_decimals( cells[col] ) )
      {
        // If more than one number may be split, the nuclide is as many cells further as the row is wider than the titles
        const size_t num_cells = cells.size() + num_empty_cells, num_titles = titles.size() + num_empty_titles;
        size_t next = col + 1;
        while( ((next + num_titles) < (col + num_cells)) && (next < cells.size()) && can_be_decimals( cells[next] ) )
          next += 1;

        // In "662,15,137,Cs137", the number may also be under "Isotope", and the nuclide under its own title, but not if there
        //  is another nuclide after it, like in "662,15,1,Cs137,Ba137m"
        const string next_cell = (next < cells.size()) ? cells[next] : string();
        const bool is_next_nuclide = is_nuclide( next_cell );
        if( is_next_nuclide && std::count( begin(nuclide_columns), end(nuclide_columns), next )
           && (((next + 1) >= cells.size()) || !is_nuclide( cells[next+1] )) )
          continue;

        nuclide_after_number = is_next_nuclide;
        if( nuclide_after_number || ((num_cells > num_titles) && next_cell.empty()) )
          cells.resize( std::max( cells.size(), titles.size() + 1 ) );
        break;
      }
    }//for( const size_t col : nuclide_columns )

    if( !extra_digits_index && (cells.size() >= titles.size()) && (all_lines[i].find( ',' ) != string::npos) )
    {
      // Whether what we use would still be numbers if the cells `col - 1` and `col` were one number, so not for the first two
      //  of "60,40,Am241".  The uncertainty and the total efficiency may be blank.
      const auto fits_titles = [&]( const size_t col ) -> bool {
        bool fits = true;
        for( const int title_col : { columns.energy, columns.efficiency, columns.uncertainty, total_col_index } )
        {
          float value;
          const int cell_col = title_col + ((title_col >= static_cast<int>(col)) ? 1 : 0);
          const bool can_be_blank = (title_col != columns.energy) && (title_col != columns.efficiency);
          fits = fits && ((title_col < 0) || energy_value( cells, cell_col, value )
                          || (can_be_blank && ((cell_col >= static_cast<int>(cells.size())) || cells[cell_col].empty())));
        }
        return fits;
      };//fits_titles

      size_t digits_col = 0;  //the last cell that may be the decimals of the one before it
      for( size_t col = 1; col < cells.size(); ++col )
      {
        // An energy with an exponent has one digit before the comma, so "60,4E-1" are two numbers, and "6,04E+1" may be one
        const string &before = cells[col - 1];
        const bool have_exponent = (cells[col].find_first_of( "eE" ) != string::npos);
        const bool is_energy = (static_cast<int>(col - 1) == columns.energy);
        if( !before.empty() && (before.find_first_not_of( "0123456789" ) == string::npos)
           && can_be_decimals( cells[col] ) && (!have_exponent || !is_energy || (before.size() == 1))
           && fits_titles( col ) )
          digits_col = col;
      }//for( loop over cells )

      const vector<string> extra = without_empty( vector<string>( begin(cells) + titles.size(), end(cells) ) );
      if( cells.size() == titles.size() )
      {
        // A spreadsheet writes as many commas on each line, so there may be as many empty cells as empty titles
        if( (num_empty_cells <= num_empty_titles) && (digits_col || (count_numbers( cells ) == titles.size())) )
          num_text_digits -= 1;
      }else if( (digits_col > num_in_order)
               && (nuclide_after_number || std::all_of( begin(extra), end(extra), can_be_decimals )) )
      {
        extra_digits_index = i;
      }else if( digits_col > num_in_order )
      {
        num_text_digits += 1;
        if( !text_digits_index )
          text_digits_index = i;
      }
    }//if( there are as many cells as titles, or more )

    decimal_comma_energies.push_back( point.energy );
    const string &energy_txt = cells[columns.energy];
    if( energy_txt.find( ',' ) != string::npos )
    {
      if( point.energy > max_comma_energy )
      {
        max_comma_energy = point.energy;
        max_comma_index = i;
      }

      // Only one comma, with three digits after it, and no decimal point
      if( energy_txt.find_first_of( ",." ) == (energy_txt.size() - 4) )
      {
        decimal_comma_energies.back() /= 1000.0f;
        if( !ambiguous_index )
          ambiguous_index = i;
      }
    }//if( the energy has a comma )

    float uncert = -1.0f, frac_uncert = -1.0f;
    if( cell_value( cells, columns.uncertainty, uncert ) && (uncert > 0.0f) && (point.efficiency > 0.0f) )
    {
      if( uncert_is_relative )
        frac_uncert = uncert_is_percent ? (uncert / 100.0f) : uncert;
      else
        frac_uncert = uncert / point.efficiency;
    }

    // Total efficiency, in percent, like the efficiency column.
    float total_eff = -1.0f;
    if( cell_value( cells, total_col_index, total_eff ) )
      total_eff /= 100.0f;

    if( is_percentage )
      point.efficiency /= 100.0f;

    energy_efficiencies.push_back( point );
    frac_uncertainties.push_back( frac_uncert );
    total_efficiencies.push_back( total_eff );

    if( energy_efficiencies.size() > 3000 )
      throw runtime_error( "Efficiency CSV file has too many data points (max 3000)." );
  }//for( each line )

  if( energy_efficiencies.size() < 2 )
    throw runtime_error( "Efficiency CSV file has fewer than 2 valid data points." );

  if( data_after_end )
    result.notes.push_back( "The numbers after " + line_description( end_index ) + " were not used." );

  // Uncertainties larger than the efficiencies are most likely in percent.
  {
    const auto num_above = [&frac_uncertainties]( const float value ) -> size_t {
      return std::count_if( begin(frac_uncertainties), end(frac_uncertainties),
                            [value]( const float frac ){ return frac > value; } );
    };

    if( 2*num_above( 1.0f ) > num_above( 0.0f ) )
    {
      result.notes.push_back( "The uncertainties in the '" + titles[columns.uncertainty] + "' column were not used, since"
                              " most are larger than the efficiency.  If they are in percent, add a '%' to the title of"
                              " the column." );
      std::fill( begin(frac_uncertainties), end(frac_uncertainties), -1.0f );
    }
  }

  // If energy units weren't determined from the header, try to auto-detect from data values
  if( !energy_units_from_header )
  {
    const float first_e = energy_efficiencies.front().energy;
    const float last_e = energy_efficiencies.back().energy;
    const float min_e = std::min( first_e, last_e );
    const float max_e = std::max( first_e, last_e );

    const char *assumed_unit = nullptr;  //only if another unit is also possible
    if( (max_e > 8000.0f) && (min_e >= 1000.0f) )
    {
      // Energies are likely in eV (e.g., 50000 eV = 50 keV)
      energy_units_scale = static_cast<float>( PhysicalUnits::eV );
      assumed_unit = "eV";
    }else if( (max_e < 80.0f) && (max_e > 20.0f) && (min_e >= 2.0f) )
    {
      // Energies are likely in keV, of a low-energy detector (e.g., 5.9 to 59.5 keV)
      assumed_unit = "keV";
    }else if( max_e < 80.0f )
    {
      // Energies are likely in MeV (e.g., 0.662 MeV = 662 keV)
      energy_units_scale = static_cast<float>( PhysicalUnits::MeV );
      assumed_unit = "MeV";
    }
    // Otherwise keep default keV

    if( assumed_unit )
      result.notes.push_back( string("The file does not say what unit its energies have; they were taken to be in ")
                              + assumed_unit + ".  If that is wrong, add the unit to the title of the column, for example"
                              " \"Energy (keV)\"." );
  }//if( !energy_units_from_header )

  // Only take the commas as thousands separators if there is a decimal point somewhere, or if the energies would not be in
  //  order otherwise.  (For eV, both would be the same energies, or decimals wouldn't make sense)
  if( ambiguous_index && !have_decimal_point && (energy_units_scale != static_cast<float>( PhysicalUnits::eV ))
     && (std::is_sorted( begin(decimal_comma_energies), end(decimal_comma_energies) )
         || std::is_sorted( decimal_comma_energies.rbegin(), decimal_comma_energies.rend() )) )
  {
    throw_comma_row( ambiguous_index );
  }

  if( (max_comma_energy*energy_units_scale) > static_cast<float>( 100.0*PhysicalUnits::MeV ) )
    throw_comma_row( max_comma_index );

  // Without quotes, the decimal commas have split the numbers, such as "60,0,40" for an efficiency of 0.40 at 60 keV
  if( !extra_digits_index && (num_text_digits > 0) )
    extra_digits_index = text_digits_index;
  if( extra_digits_index && !have_decimal_point )
    throw_comma_row( extra_digits_index );

  if( std::none_of( begin(energy_efficiencies), end(energy_efficiencies),
                    []( const EnergyEfficiencyPair &point ){ return point.efficiency != 0.0f; } ) )
    throw runtime_error( "The efficiencies in the efficiency CSV are all zero." );

  result.is_gadras_format = (columns.energy == 0) && (columns.efficiency == second_titled_column( titles ))
                            && is_gadras_percent
                            && (energy_units_scale == static_cast<float>( PhysicalUnits::keV ));

  // Apply energy units to all data points
  for( EnergyEfficiencyPair &point : energy_efficiencies )
    point.energy *= energy_units_scale;

  // Determine whether the file is in increasing or decreasing energy order.  Repeated
  //  energies (files sometimes duplicate their first row) carry no ordering information,
  //  so the direction has to come from the first pair that actually differ.
  bool increasing = true, found_direction = false;
  for( size_t i = 1; !found_direction && (i < energy_efficiencies.size()); ++i )
  {
    const float prev_e = energy_efficiencies[i - 1].energy;
    const float this_e = energy_efficiencies[i].energy;
    if( !nearlySameEnergy( prev_e, this_e ) )
    {
      increasing = (this_e > prev_e);
      found_direction = true;
    }
  }//for( find the first pair of differing energies )

  if( !found_direction )
    throw runtime_error( "All energies in efficiency CSV are the same." );

  // Validate: check monotonicity and value ranges
  for( size_t i = 1; i < energy_efficiencies.size(); ++i )
  {
    const float prev_e = energy_efficiencies[i - 1].energy;
    const float this_e = energy_efficiencies[i].energy;

    if( IsNan( prev_e ) || IsNan( this_e ) || IsInf( prev_e ) || IsInf( this_e ) )
      throw runtime_error( "NaN or Inf energy detected in efficiency CSV." );

    if( (prev_e < 0.0f) || (this_e < 0.0f) )
      throw runtime_error( "Negative energy in efficiency CSV." );

    const float prev_eff = energy_efficiencies[i - 1].efficiency;
    const float this_eff = energy_efficiencies[i].efficiency;

    if( IsNan( prev_eff ) || IsNan( this_eff ) || IsInf( prev_eff ) || IsInf( this_eff ) )
      throw runtime_error( "NaN or Inf efficiency in efficiency CSV." );

    // Whether they are too high depends on what they are taken to be; see #checkEfficiencyValues
    if( (prev_eff < 0.0f) || (this_eff < 0.0f) )
      throw runtime_error( "Negative efficiency in efficiency CSV." );

    // Allow very close energies (within ~1e-5 relative tolerance)
    if( nearlySameEnergy( prev_e, this_e ) )
      continue;

    const bool bigger = (this_e > prev_e);
    if( increasing != bigger )
      throw runtime_error( "Energies in efficiency CSV are not monotonically ordered." );
  }//for( validate )

  if( !increasing )
  {
    std::reverse( energy_efficiencies.begin(), energy_efficiencies.end() );
    std::reverse( frac_uncertainties.begin(), frac_uncertainties.end() );
    std::reverse( total_efficiencies.begin(), total_efficiencies.end() );
  }

  // Collapse repeated energies down to their first occurrence; interpolating a curve with
  //  a zero-width interval yields NaN.  The three vectors are parallel, so they all shrink
  //  together to keep the uncertainty and PTOT loops below aligned with the efficiencies.
  {
    size_t nkept = 1;
    for( size_t i = 1; i < energy_efficiencies.size(); ++i )
    {
      if( nearlySameEnergy( energy_efficiencies[nkept - 1].energy, energy_efficiencies[i].energy ) )
        continue;

      energy_efficiencies[nkept] = energy_efficiencies[i];
      frac_uncertainties[nkept] = frac_uncertainties[i];
      total_efficiencies[nkept] = total_efficiencies[i];
      nkept += 1;
    }//for( each point )

    energy_efficiencies.resize( nkept );
    frac_uncertainties.resize( nkept );
    total_efficiencies.resize( nkept );
  }

  if( energy_efficiencies.size() < 2 )
    throw runtime_error( "Efficiency CSV file has fewer than 2 distinct energies." );

  // Build the DRF
  auto answer = make_shared<DetectorPeakResponse>();
  answer->m_name = "Efficiency CSV";
  answer->m_description = result.is_gadras_format ? "GADRAS Efficiency.csv" : "Efficiency CSV";
  answer->m_detectorDiameter = 0.0f;
  answer->m_detectorSetback = 0.0;
  answer->m_resolutionForm = ResolutionFnctForm::kNumResolutionFnctForm;
  answer->m_efficiencySource = DrfSource::UserImportedEfficiencyCsvDrf;
  answer->m_flags = 0;
  answer->m_lowerEnergy = energy_efficiencies.front().energy;
  answer->m_upperEnergy = energy_efficiencies.back().energy;
  answer->m_createdUtc = std::time( nullptr );
  answer->m_lastUsedUtc = answer->m_createdUtc;
  answer->m_geomType = EffGeometryType::FixedGeomTotalAct;
  answer->m_parentHash = 0;

  std::shared_ptr<DetectorEfficiencyCurve> eff = std::make_shared<DetectorEfficiencyCurve>();
  eff->setFromPairs( energy_efficiencies, static_cast<float>(PhysicalUnits::keV) );

  // If an efficiency uncertainty column was present, build a node covariance
  //  from the (valid) per-point uncertainties.
  {
    vector<float> uncert_energies, uncert_vals;
    for( size_t i = 0; i < energy_efficiencies.size(); ++i )
    {
      if( frac_uncertainties[i] > 0.0f )
      {
        uncert_energies.push_back( energy_efficiencies[i].energy );
        uncert_vals.push_back( frac_uncertainties[i] );
      }
    }//for( size_t i = 0; i < energy_efficiencies.size(); ++i )

    if( uncert_energies.size() >= 2 )
    {
      try
      {
        eff->setUncertainty( DetectorEfficiencyUncert::fromPointUncerts( uncert_energies, uncert_vals ) );
      }catch( std::exception &e )
      {
        result.notes.push_back( "The uncertainties of the efficiencies were not used: " + string(e.what()) );
      }
    }//if( uncert_energies.size() >= 2 )
  }

  answer->m_efficiency = eff;

  // If a total-efficiency column (GADRAS "PTOT") was present and has any
  //  non-zero values, store it as the total-efficiency curve (for future
  //  cascade-summing corrections).  Same energy units and geometry as the
  //  full-energy efficiency.
  {
    vector<EnergyEfficiencyPair> total_pairs;
    bool any_nonzero = false;
    for( size_t i = 0; i < energy_efficiencies.size(); ++i )
    {
      if( total_efficiencies[i] < 0.0f )  //no (valid) PTOT for this row
        continue;
      EnergyEfficiencyPair p;
      p.energy = energy_efficiencies[i].energy;
      p.efficiency = total_efficiencies[i];
      total_pairs.push_back( p );
      any_nonzero |= (total_efficiencies[i] > 0.0f);
    }//for( size_t i = 0; i < energy_efficiencies.size(); ++i )

    if( any_nonzero && (total_pairs.size() >= 2) )
    {
      try
      {
        auto total = make_shared<DetectorEfficiencyCurve>();
        total->setFromPairs( total_pairs, static_cast<float>(PhysicalUnits::keV) );
        answer->m_totalEfficiency = total;
      }catch( std::exception &e )
      {
        cerr << "parseEfficiencyCsvFile: failed to create total efficiency: "
             << e.what() << endl;
      }
    }//if( any_nonzero && (total_pairs.size() >= 2) )
  }

  answer->computeHash();

  result.drf = answer;

  return result;
}//EffCsvParseResult parseEfficiencyCsvFile( std::istream &input )


void DetectorPeakResponse::parseDetectorDatGeometry( std::istream &detDatFile,
                                                     float &diameter, float &setback )
{
  diameter = 0.0f;
  setback = 0.0f;

  // Parse the Detector.dat (legacy text or XML) and pull out just the geometry.
  const GadrasDetectorDat dat = GadrasDetectorDat::fromStream( detDatFile );

  if( (dat.width() <= 0.0f) || (dat.heightToWidth() <= 0.0f) )
    throw runtime_error( "Could not find detector dimensions in Detector.dat" );

  diameter = dat.equivalentCircularDiameterCm() * static_cast<float>( PhysicalUnits::cm );

  if( dat.setbackCm() > 0.0f )
    setback = dat.setbackCm() * static_cast<float>( PhysicalUnits::cm );
}//void parseDetectorDatGeometry(...)


shared_ptr<DetectorPeakResponse> DetectorPeakResponse::convertFixedGeometryType( const double quantity,
                                                            const EffGeometryType to_type ) const
{
  if( !isValid() )
    throw runtime_error( "DetectorPeakResponse::convertFixedGeometryType: Invalid input DRF" );

  if( (m_geomType == EffGeometryType::FarFieldIntrinsic) || (m_geomType == EffGeometryType::FarFieldAbsolute) )
    throw runtime_error( "DetectorPeakResponse::convertFixedGeometryType:"
                        " Input DRF not fixed-geometry" );
  
  if( (quantity <= 0.0) || IsInf(quantity) || IsNan(quantity) )
    throw runtime_error( "DetectorPeakResponse::convertFixedGeometryType: Invalid surface_area" );

  if( (to_type == EffGeometryType::FarFieldIntrinsic) || (to_type == EffGeometryType::FarFieldAbsolute) )
    throw runtime_error( "DetectorPeakResponse::convertFixedGeometryType:"
                        " Can not convert to a far-field geometry" );

  shared_ptr<DetectorPeakResponse> answer = make_shared<DetectorPeakResponse>(*this);
  if( answer->m_geomType == to_type )
    return answer;

  // The amount of source (in PhysicalUnits) a per-area or per-mass type quotes its activity per;
  //  zero for total activity.  A per-unit efficiency is the total-activity efficiency times the
  //  amount of source, in those units.
  const auto per_unit = []( const EffGeometryType type ) -> double {
    switch( type )
    {
      case EffGeometryType::FixedGeomActPerCm2:  return PhysicalUnits::cm2;
      case EffGeometryType::FixedGeomActPerM2:   return PhysicalUnits::m2;
      case EffGeometryType::FixedGeomActPerGram: return PhysicalUnits::gram;
      case EffGeometryType::FarFieldIntrinsic:
      case EffGeometryType::FarFieldAbsolute:
      case EffGeometryType::FixedGeomTotalAct:
        break;
    }//switch( type )
    return 0.0;
  };//per_unit lambda

  const auto is_area = []( const EffGeometryType type ) -> bool {
    return (type == EffGeometryType::FixedGeomActPerCm2) || (type == EffGeometryType::FixedGeomActPerM2);
  };

  const EffGeometryType from_type = m_geomType;

  double correction = quantity;
  if( from_type == EffGeometryType::FixedGeomTotalAct )
  {
    correction /= per_unit( to_type );
  }else if( to_type == EffGeometryType::FixedGeomTotalAct )
  {
    correction = per_unit( from_type ) / quantity;
  }else if( is_area(from_type) && is_area(to_type) )
  {
    correction = per_unit( from_type ) / per_unit( to_type );  //`quantity` is not needed
  }else
  {
    throw runtime_error( "DetectorPeakResponse::convertFixedGeometryType: converting between per-area"
                         " and per-mass needs both the area and mass; convert through total activity" );
  }

  answer->m_geomType = to_type;

  if( (correction <= 0.0) || IsNan(correction) || IsInf(correction) )
    throw runtime_error( "DetectorPeakResponse::convertFixedGeometryType: "
                         "The correction became invalid (" + to_string(correction) + ")." );

  // Scale the (copy-on-write) efficiency curve by the energy-independent
  //  correction factor.
  answer->m_efficiency = std::make_shared<DetectorEfficiencyCurve>(
                                  answer->m_efficiency->scaledByConstant( correction ) );

  // An embedded MC scene (MakeFixedGeomResponse) records how its FEP curve relates to per-decay
  //  efficiency ("FepScale"); keep that in step with the curve, or cascade summing would use a
  //  per-mass/area curve as if it were per decay.  Without the element the scale stays unknown.
  if( !answer->m_fixedGeomSetupXml.empty() )
  {
    try
    {
      vector<char> xml_buf( begin(answer->m_fixedGeomSetupXml), end(answer->m_fixedGeomSetupXml) );
      xml_buf.push_back( '\0' );
      rapidxml::xml_document<char> doc;
      doc.parse<0>( xml_buf.data() );
      rapidxml::xml_node<char> *base_node = doc.first_node( "ActShieldSetup" );
      rapidxml::xml_node<char> *scale_node = base_node ? base_node->first_node( "FepScale" ) : nullptr;
      double scale = 0.0;
      if( scale_node && (stringstream( SpecUtils::xml_value_str(scale_node) ) >> scale) && (scale > 0.0) )
      {
        char buffer[64];
        snprintf( buffer, sizeof(buffer), "%.9g", scale * correction );
        const char * const new_val = doc.allocate_string( buffer );
        scale_node->value( new_val );
        //rapidxml prints an element's data child, not its value(), so update that too
        rapidxml::xml_node<char> * const data_node = scale_node->first_node();
        if( data_node && (data_node->type() == rapidxml::node_data) )
          data_node->value( new_val );
        string xml;
        rapidxml::print( std::back_inserter(xml), doc, rapidxml::print_no_indenting );
        answer->m_fixedGeomSetupXml = xml;
      }
    }catch( std::exception & )
    {
    }
  }//if( an embedded scene )

  answer->computeHash();

  return answer;
}//std::shared_ptr<DetectorPeakResponse> convertFixedGeometryType( const double quanitity, const EffGeometryType to_type ) const;


std::shared_ptr<DetectorPeakResponse> DetectorPeakResponse::reinterpretAsFarFieldAbsEfficiency( const double diameter,
                                                                      const double distance,
                                                                      const bool correct_for_air_atten ) const
{
  if( !isValid() )
    throw runtime_error( "DetectorPeakResponse::reinterpretAsFarFieldAbsEfficiency: Invalid input DRF" );

  if( (distance < 0.0) || IsInf(distance) || IsNan(distance) )
    throw runtime_error( "DetectorPeakResponse::reinterpretAsFarFieldAbsEfficiency: Invalid distance" );

  if( (diameter <= 0.0) || IsInf(diameter) || IsNan(diameter) )
    throw runtime_error( "DetectorPeakResponse::reinterpretAsFarFieldAbsEfficiency: Invalid diameter" );

  // Create a copy of this DRF
  shared_ptr<DetectorPeakResponse> answer = make_shared<DetectorPeakResponse>( *this );

  // Set to FarFieldAbsolute with correction parameters
  // The efficiency data remains unchanged; corrections are applied at runtime in intrinsic efficiency functions
  answer->m_geomType = EffGeometryType::FarFieldAbsolute;
  answer->m_absoluteEfficiencyDistance = distance;
  answer->m_absEffCorrectForAirAtten = correct_for_air_atten;
  answer->m_detectorDiameter = diameter;

  answer->computeHash();

  return answer;
}//reinterpretAsFarFieldAbsEfficiency(...)


std::shared_ptr<DetectorPeakResponse> DetectorPeakResponse::reinterpretAsFarFieldIntrinsicEfficiency( const double diameter ) const
{
  if( !isValid() )
    throw runtime_error( "DetectorPeakResponse::reinterpretAsFarFieldAbsEfficiency: Invalid input DRF" );
  
  if( (diameter <= 0.0) || IsInf(diameter) || IsNan(diameter) )
    throw runtime_error( "DetectorPeakResponse::reinterpretAsFarFieldAbsEfficiency: Invalid diameter" );
  
  // Create a copy of this DRF
  shared_ptr<DetectorPeakResponse> answer = make_shared<DetectorPeakResponse>( *this );
  
  // Set to FarFieldAbsolute with correction parameters
  // The efficiency data remains unchanged; corrections are applied at runtime in intrinsic efficiency functions
  answer->m_geomType = EffGeometryType::FarFieldIntrinsic;
  answer->m_absoluteEfficiencyDistance = -1.0;
  answer->m_absEffCorrectForAirAtten = true;
  answer->m_detectorDiameter = diameter;
  
  answer->computeHash();
  
  return answer;
}//std::shared_ptr<DetectorPeakResponse> reinterpretAsFarFieldIntrinsicEfficiency( const double detector_diameter ) const;


std::shared_ptr<DetectorPeakResponse> DetectorPeakResponse::reinterpretAsFixedGeom( const EffGeometryType to_type ) const
{
  if( !isValid() )
    throw runtime_error( "DetectorPeakResponse::reinterpretAsFixedGeom: Invalid input DRF" );
  
  switch( to_type )
  {
    case EffGeometryType::FarFieldIntrinsic:
    case EffGeometryType::FarFieldAbsolute:
      throw runtime_error( "DetectorPeakResponse::reinterpretAsFixedGeom: Invalid convert to type" );
      break;
    case EffGeometryType::FixedGeomTotalAct:
    case EffGeometryType::FixedGeomActPerCm2:
    case EffGeometryType::FixedGeomActPerM2:
    case EffGeometryType::FixedGeomActPerGram:
      break;
  }//switch( to_type )
  
  // Create a copy of this DRF
  shared_ptr<DetectorPeakResponse> answer = make_shared<DetectorPeakResponse>( *this );
  
  // Set to FarFieldAbsolute with correction parameters
  // The efficiency data remains unchanged; corrections are applied at runtime in intrinsic efficiency functions
  answer->m_geomType = to_type;
  answer->m_absoluteEfficiencyDistance = -1.0;
  answer->m_absEffCorrectForAirAtten = true;
  answer->m_detectorDiameter = -1.0f;

  // A far-field total curve (e.g. GADRAS "PTOT", per photon striking the face) or MC response
  //  describes the bare detector, not this fixed geometry - but a fixed-geometry DRF's total curve
  //  is read as the absolute per-decay total (cascade summing), so it can't be carried over.
  answer->m_totalEfficiency.reset();
  answer->assignCeeloResponse( nullptr );
  
  answer->computeHash();
  
  return answer;
}//std::shared_ptr<DetectorPeakResponse> reinterpretAsFixedGeom() const


void DetectorPeakResponse::setFwhmCoefficients( const std::vector<float> &coefs,
                         const ResolutionFnctForm form )
{
  setFwhmCoefficients( coefs, form, {} );
}


const std::vector<float> &DetectorPeakResponse::resolutionFcnUncertainties() const
{
  return m_resolutionUncerts;
}


void DetectorPeakResponse::setFwhmCoefficients( const std::vector<float> &coefs,
                         const ResolutionFnctForm form,
                         const std::vector<float> &uncerts )
{
  if( !uncerts.empty() && (uncerts.size() != coefs.size()) )
    throw runtime_error( "setFwhmCoefficients: number of uncertainties must match coefficients." );

  switch( form )
  {
    case ResolutionFnctForm::kSqrtPolynomial:
      if( coefs.empty() )
        throw runtime_error( "setFwhmCoefficients: Sqrt polynomial equation must have at least one coefficient." );
      break;
      
    case ResolutionFnctForm::kGadrasResolutionFcn:
      if( coefs.size() != 3 )
        throw runtime_error( "setFwhmCoefficients: GADRAS equation must have three coefficients." );
      break;
      
    case ResolutionFnctForm::kSqrtEnergyPlusInverse:
      if( coefs.size() != 3 )
        throw runtime_error( "setFwhmCoefficients: sqrt(A0+A1*E+A2/E) equation must have three coefficients." );
      break;
    
    case ResolutionFnctForm::kConstantPlusSqrtEnergy:
      if( coefs.size() != 2 )
        throw runtime_error( "setFwhmCoefficients: A0 + A1*sqrt(E) equation must have two coefficients." );
      break;
      
    case ResolutionFnctForm::kNumResolutionFnctForm:
      if( !coefs.empty() )
        throw runtime_error( "setFwhmCoefficients: NumResolutionFnctForm must not have any coefficients." );
      break;
  }//switch( form )
  
  m_resolutionForm = form;
  m_resolutionCoeffs = coefs;
  m_resolutionUncerts = uncerts;
  
  computeHash();
}//void setFwhmCoefficients(...)


void DetectorPeakResponse::toXml( ::rapidxml::xml_node<char> *parent,
                                  ::rapidxml::xml_document<char> *doc ) const
{
  using namespace rapidxml;
  
  char buffer[128];

  // The text for a double; nine digits are enough for most, for others it takes 17 to be read back as it was.
  const auto double_text = [doc,&buffer]( const double value ) -> const char * {
    snprintf( buffer, sizeof(buffer), "%1.8E", value );
    double read_back = 0.0;
    if( !XmlUtils::parse_exact_double( buffer, strlen(buffer), read_back ) || (read_back != value) )
      snprintf( buffer, sizeof(buffer), "%1.16E", value );
    return doc->allocate_string( buffer );
  };//double_text
  
  xml_node<char> *base_node = doc->allocate_node( node_element, "DetectorPeakResponse" );
  parent->append_node( base_node );
  
  // Version history:
  // - Version 0: Original, no geometry type
  // - Version 1: Added geometry type (20230916)
  // - Version 2: Added kConstantPlusSqrtEnergy resolution form (20240410)
  // - Version 3: Added FarFieldAbsolute geometry type with absolute efficiency parameters (20251130)
  // - Version 4: Added PeakFitDetPrefs (20260221)
  // - Version 5: Added EfficiencyUncert and TotalEfficiency (20260610)
  // - Version 6: Added CeeLoResponse (MC-parameterized response) and MeasuredEffPoints (20260707)
  // - Version 7: Added ResolutionCoefficientUncerts, CeeLoGeometry (a physical geometry carried on
  //              its own, and beside a response), and MeasuredEffPoints provenance (per-point
  //              peak/background/distance-uncert details plus a Sources table) (20260912)
  // - Version 8: Added EfficiencyMultiple, and a CeeLoResponse with an efficiency scale (20261111).
  //              Only DRFs with a multiple other than 1 are stamped 8: an older reader would skip
  //              the element (or fail to read the response) and report one element's efficiency.
  static_assert( sm_xmlSerializationVersion == 8, "Update DetectorPeakResponse sm_xmlSerializationVersion");

  const shared_ptr<const DetectorEfficiencyUncert> eff_uncert = efficiencyUncert();
  const bool have_eff_uncert = (eff_uncert && !eff_uncert->isEmpty());
  const bool have_res_uncerts = (!m_resolutionUncerts.empty()
                                 && (m_resolutionUncerts.size() == m_resolutionCoeffs.size()));
  // A <CeeLoGeometry> element is version-7 content wherever it appears - including beside a
  //  <CeeLoResponse>, which is now written as well so that detaching the response does not lose the
  //  geometry.  Gating this on "geometry and NO response" would declare version 6 on a document that
  //  contains a v7 element, and a reader that gates on the declared version would drop exactly the
  //  thing this is here to preserve.
  const bool have_geometry = !!m_geometry;
  const bool have_provenance = (m_measuredPoints && m_measuredPoints->hasProvenance());

  int version_to_write = 0;

  if( efficiencyMultiple() != 1.0 )
  {
    version_to_write = 8;
  }else if( have_res_uncerts || have_geometry || have_provenance )
  {
    version_to_write = 7;
  }else if( m_ceeloResponse || (m_measuredPoints && !m_measuredPoints->empty()) )
  {
    // MC-parameterized response / physical geometry / raw measured points require version 6
    version_to_write = 6;
  }else if( have_eff_uncert || m_totalEfficiency )
  {
    // Efficiency uncertainty / total efficiency requires version 5
    version_to_write = 5;
  }else if( m_peakFitDetPrefs )
  {
    // PeakFitDetPrefs requires version 4
    version_to_write = 4;
  }else if( m_geomType == EffGeometryType::FarFieldAbsolute )
  {
    // FarFieldAbsolute requires version 3
    version_to_write = 3;
  }else if( m_resolutionForm == ResolutionFnctForm::kConstantPlusSqrtEnergy )
  {
    // kConstantPlusSqrtEnergy requires version 2
    version_to_write = 2;
  }else if( m_geomType != EffGeometryType::FarFieldIntrinsic )
  {
    // Fixed geometry types require version 1
    version_to_write = 1;
  }
  // else: FarFieldIntrinsic can use version 0

  snprintf( buffer, sizeof(buffer), "%i", version_to_write );
  
  const char *value = doc->allocate_string( buffer );
  xml_attribute<char> *attr = doc->allocate_attribute( "version", value );
  base_node->append_attribute( attr );
  
  const char *val = doc->allocate_string( m_name.c_str() );
  xml_node<char> *node = doc->allocate_node( node_element, "Name", val );
  base_node->append_node( node );
  
  val = doc->allocate_string( m_description.c_str() );
  node = doc->allocate_node( node_element, "Description", val );
  base_node->append_node( node );
  
  if( (m_geomType == EffGeometryType::FarFieldIntrinsic) || (m_geomType == EffGeometryType::FarFieldAbsolute) || (m_detectorDiameter > 0.0) )
  {
    snprintf( buffer, sizeof(buffer), "%1.8E", m_detectorDiameter );
    val = doc->allocate_string( buffer );
    node = doc->allocate_node( node_element, "DetectorDiameter", val );
    base_node->append_node( node );
  }//if( (m_geomType == EffGeometryType::FarFieldIntrinsic) || (m_geomType == EffGeometryType::FarFieldAbsolute) || (m_detectorDiameter > 0.0) )

  if( m_detectorSetback > 0.0 )
  {
    node = doc->allocate_node( node_element, "DetectorSetback", double_text( m_detectorSetback ) );
    base_node->append_node( node );
  }//if( m_detectorSetback > 0.0 )

  val = "UnknownDrfSource";
  switch( m_efficiencySource )
  {
    case UnknownDrfSource:                                                             break;
    case DefaultGadrasDrf:                  val = "DefaultGadrasDrf";                  break;
    case UserAddedGadrasDrf:                val = "UserAddedGadrasDrf";                break;
    case UserAddedRelativeEfficiencyDrf:    val = "UserAddedRelativeEfficiencyDrf";    break;
    case DefaultRelativeEfficiencyDrf:      val = "DefaultRelativeEfficiencyDrf";      break;
    case UserImportedIntrisicEfficiencyDrf: val = "UserImportedIntrisicEfficiencyDrf"; break;
    case UserImportedEfficiencyCsvDrf:      val = "UserImportedEfficiencyCsvDrf";      break;
    case UserImportedGadrasDrf:             val = "UserImportedGadrasDrf";             break;
    case UserSpecifiedFormulaDrf:           val = "UserSpecifiedFormulaDrf";           break;
    case UserCreatedDrf:                    val = "UserCreatedDrf";                    break;
    case FromSpectrumFileDrf:               val = "FromSpectrumFileDrf";               break;
    case DrfSource::IsocsEcc:               val = "ISOCS";                             break;
    case DrfSource::AngleOutx:              val = "AngleOutx";                         break;
    case DrfSource::GadrasDetectorDatOnly:  val = "GadrasDetectorDatOnly";             break;
    case DrfSource::CharacterizationParFile: val = "CharacterizationParFile";          break;
  }//switch( m_efficiencySource )
  
  node = doc->allocate_node( node_element, "EfficiencySource", val );
  base_node->append_node( node );
  
  const DetectorEfficiencyCurve &eff = *m_efficiency;

  snprintf( buffer, sizeof(buffer), "%g", eff.energyUnits() );
  val = doc->allocate_string( buffer );
  node = doc->allocate_node( node_element, "EfficiencyEnergyUnits", val );
  base_node->append_node( node );

  switch( m_resolutionForm )
  {
    case kGadrasResolutionFcn:    val = "GadrasResolutionFcn";   break;
    case kSqrtEnergyPlusInverse:  val = "SqrtEnergyPlusInverse"; break;
    case kConstantPlusSqrtEnergy: val = "ConstantPlusSqrtEnergy"; break;
    case kSqrtPolynomial:         val = "SqrtPolynomial";        break;
    case kNumResolutionFnctForm:  val = "Undefined";             break;
  }//switch( m_resolutionForm )

  node = doc->allocate_node( node_element, "ResolutionForm", val );
  base_node->append_node( node );


  switch( eff.form() )
  {
    case kEnergyEfficiencyPairs:  val = "EnergyEfficiencyPairs"; break;
    case kFunctialEfficienyForm:  val = "FunctialEfficienyForm"; break;
    case kExpOfLogPowerSeries:    val = "ExpOfLogPowerSeries";   break;
    case kNumEfficiencyFnctForms: val = "Undefined";             break;
  }//switch( eff.form() )

  node = doc->allocate_node( node_element, "EfficiencyForm", val );
  base_node->append_node( node );


  // Nine significant digits are what it takes for a float to be read back as it was: with the
  //  stream's default six, the efficiency of a saved equation differed from the one that was fit
  //  by up to a few hundredths of a percent (its terms largely cancel, most of all in keV).
  const int float_digits = std::numeric_limits<float>::max_digits10;

  if( m_resolutionCoeffs.size() )
  {
    stringstream valstrm;
    valstrm << std::setprecision( float_digits );
    for( size_t i = 0; i < m_resolutionCoeffs.size(); ++i )
      valstrm << (i?" ":"") << m_resolutionCoeffs[i];
    val = doc->allocate_string( valstrm.str().c_str() );
    node = doc->allocate_node( node_element, "ResolutionCoefficients", val );
    base_node->append_node( node );

    if( have_res_uncerts )
    {
      stringstream uncertstrm;
      uncertstrm << std::setprecision( float_digits );
      for( size_t i = 0; i < m_resolutionUncerts.size(); ++i )
        uncertstrm << (i?" ":"") << m_resolutionUncerts[i];
      val = doc->allocate_string( uncertstrm.str().c_str() );
      node = doc->allocate_node( node_element, "ResolutionCoefficientUncerts", val );
      base_node->append_node( node );
    }//if( have_res_uncerts )
  }//if( m_resolutionCoeffs.size() )

  if( eff.energyEfficiencies().size() )
  {
    const vector<EnergyEfficiencyPair> &eep = eff.energyEfficiencies();
    stringstream valstrm;
    valstrm << std::setprecision( float_digits );
    for( size_t i = 0; i < eep.size(); ++i )
      valstrm << (i?" ":"") << eep[i].energy << " " << eep[i].efficiency;
    val = doc->allocate_string( valstrm.str().c_str() );
    node = doc->allocate_node( node_element, "EnergyEfficiencies", val );
    base_node->append_node( node );
  }//if( eff.energyEfficiencies().size() )

  if( eff.formula().size() )
  {
    val = doc->allocate_string( eff.formula().c_str() );
    node = doc->allocate_node( node_element, "EfficiencyFormula", val );
    base_node->append_node( node );
  }//if( eff.formula().size() )

  if( eff.expOfLogPowerSeriesCoeffs().size() )
  {
    const vector<float> &coefs = eff.expOfLogPowerSeriesCoeffs();
    stringstream valstrm;
    valstrm << std::setprecision( float_digits );
    for( size_t i = 0; i < coefs.size(); ++i )
      valstrm << (i?" ":"") << coefs[i];
    val = doc->allocate_string( valstrm.str().c_str() );
    node = doc->allocate_node( node_element, "ExpOfLogPowerSeriesCoeffs", val );
    base_node->append_node( node );
  }//if( eff.expOfLogPowerSeriesCoeffs().size() )


  if( eff.expOfLogPowerSeriesUncerts().size() )
  {
    const vector<float> &uncerts = eff.expOfLogPowerSeriesUncerts();
    stringstream valstrm;
    valstrm << std::setprecision( float_digits );
    for( size_t i = 0; i < uncerts.size(); ++i )
      valstrm << (i?" ":"") << uncerts[i];
    val = doc->allocate_string( valstrm.str().c_str() );
    node = doc->allocate_node( node_element, "ExpOfLogPowerSeriesUncerts", val );
    base_node->append_node( node );
  }//if( eff.expOfLogPowerSeriesUncerts().size() )

  
  stringstream hashstrm, parenthashstrm, flagsstrm;
  hashstrm << m_hash;
  parenthashstrm << m_parentHash;
  flagsstrm << m_flags;
  
  val = doc->allocate_string( hashstrm.str().c_str() );
  node = doc->allocate_node( node_element, "Hash", val );
  base_node->append_node( node );
  
  val = doc->allocate_string( parenthashstrm.str().c_str() );
  node = doc->allocate_node( node_element, "ParentHash", val );
  base_node->append_node( node );
  
  val = doc->allocate_string( flagsstrm.str().c_str() );
  node = doc->allocate_node( node_element, "Flags", val );
  base_node->append_node( node );
  
  if( m_lowerEnergy != 0.0 || m_upperEnergy != 0.0 )
  {
    node = doc->allocate_node( node_element, "LowerEnergy", double_text( m_lowerEnergy ) );
    base_node->append_node( node );
    
    node = doc->allocate_node( node_element, "UpperEnergy", double_text( m_upperEnergy ) );
    base_node->append_node( node );
  }
  
  
  if( m_geomType == EffGeometryType::FixedGeomTotalAct )
  {
    // Added 20230916, e.g., for InterSpec v1.0.12
    //  - but then made irrelevant before v1.0.12 released, on 20231011
    // This section of code can be removed
    node = doc->allocate_node( node_element, "FixedGeometry", "1" );
    base_node->append_node( node );
  }//if( m_geomType == EffGeometryType::FixedGeomTotalAct )
  
  
  // Added 20231011 to describe geometry type
  const char *geom_type_str = "FAR-FIELD";
  switch( m_geomType )
  {
    case EffGeometryType::FarFieldIntrinsic:   break;  // Keep as "FAR-FIELD" for backward compatibility
    case EffGeometryType::FarFieldAbsolute:    geom_type_str = "FAR-FIELD-ABSOLUTE";  break;
    case EffGeometryType::FixedGeomTotalAct:   geom_type_str = "FIXED-TOTAL";         break;
    case EffGeometryType::FixedGeomActPerCm2:  geom_type_str = "FIXED-PER-CM2";       break;
    case EffGeometryType::FixedGeomActPerM2:   geom_type_str = "FIXED-PER-M2";        break;
    case EffGeometryType::FixedGeomActPerGram: geom_type_str = "FIXED-PER-GRAM";      break;
  }//switch( m_geomType )

  node = doc->allocate_node( node_element, "Geometry", geom_type_str );
  base_node->append_node( node );

  // Serialize absolute efficiency parameters if applicable
  if( m_geomType == EffGeometryType::FarFieldAbsolute )
  {
    node = doc->allocate_node( node_element, "AbsoluteEfficiencyDistance", double_text( m_absoluteEfficiencyDistance ) );
    base_node->append_node( node );

    snprintf( buffer, sizeof(buffer), "%i", m_absEffCorrectForAirAtten ? 1 : 0 );
    val = doc->allocate_string( buffer );
    node = doc->allocate_node( node_element, "AbsEffCorrectForAirAtten", val );
    base_node->append_node( node );
  }//if( m_geomType == EffGeometryType::FarFieldAbsolute )


  if( m_createdUtc )
  {
    stringstream strm;
    strm << m_createdUtc;
    val = doc->allocate_string( strm.str().c_str() );
    node = doc->allocate_node( node_element, "CreationTimeUtc", val );
    base_node->append_node( node );
  }
  
  if( m_lastUsedUtc )
  {
    stringstream strm;
    strm << m_lastUsedUtc;
    val = doc->allocate_string( strm.str().c_str() );
    node = doc->allocate_node( node_element, "LastUsedTimeUtc", val );
    base_node->append_node( node );
  }

  if( m_peakFitDetPrefs )
    m_peakFitDetPrefs->toXml( base_node, doc );

  if( have_eff_uncert )
    eff_uncert->toXml( base_node, doc, eff.energyUnits() );

  if( m_totalEfficiency )
    m_totalEfficiency->toXml( base_node, doc, "TotalEfficiency" );

  if( m_measuredPoints && !m_measuredPoints->empty() )
    m_measuredPoints->toXml( base_node, doc );

  if( m_ceeloResponse )
    append_ceelo_response_node( base_node, doc, *m_ceeloResponse );

  // Only when no response carries it (see #efficiencyMultiple).
  if( m_efficiencyMultiple )
  {
    assert( !m_ceeloResponse );
    snprintf( buffer, sizeof(buffer), "%.17g", *m_efficiencyMultiple );
    const char *val = doc->allocate_string( buffer );
    base_node->append_node( doc->allocate_node( node_element, "EfficiencyMultiple", val ) );
  }

  // The geometry is written alongside a response, not just instead of one - see the same note in
  //  drfExtraToXmlString().  A response carries its own descriptor, but detaching it must not be
  //  what loses the detector its shape.
  if( m_geometry )
    append_ceelo_geometry_node( base_node, doc, *m_geometry );

  if( geometryDisabled() )  //see drfExtraToXmlString()
    base_node->append_node( doc->allocate_node( node_element, "GeometryDisabled", "1" ) );

  if( !m_fixedGeomSetupXml.empty() )
  {
    const char *val = doc->allocate_string( m_fixedGeomSetupXml.c_str(),
                                            m_fixedGeomSetupXml.size() + 1 );
    xml_node<char> *setup = doc->allocate_node( node_element,
                                    "FixedGeomSourceSetup", val,
                                    20, m_fixedGeomSetupXml.size() );
    base_node->append_node( setup );
  }

  // Doesnt change the version written: older readers look nodes up by name, and skip it.
  if( m_appearance )
    m_appearance->toXml( base_node, doc );

  if( m_pileupResolvingTime )  //as the appearance: no version change
    append_pileup_node( base_node, doc, *m_pileupResolvingTime );
}//toXml(...)


void DetectorPeakResponse::fromXml( const ::rapidxml::xml_node<char> *parent )
{
  using namespace rapidxml;
  using ::rapidxml::internal::compare;

  if( !parent )
    throw runtime_error( "DetectorPeakResponse::fromXml(...): invalid input" );

  if( !compare( parent->name(), parent->name_size(), "DetectorPeakResponse", 20, false ) )
    throw std::logic_error( "DetectorPeakResponse::fromXml(...): invalid input node name" );

  const xml_attribute<char> *att = parent->first_attribute( "version", 7 );

  int version;
  if( !att || !att->value() || (sscanf(att->value(), "%i", &version)!=1) )
    throw runtime_error( "DetectorPeakResponse invalid version" );

  if( version > sm_xmlSerializationVersion )
    throw XmlUtils::FormatTooNew( "Invalid DetectorPeakResponse version" );

  const xml_node<char> *node = parent->first_node( "Name", 4 );
  if( !node || !node->value() )
    throw runtime_error( "DetectorPeakResponse missing Name node" );
  m_name = SpecUtils::cp1252_to_utf8( node->value() );  //see fromAppUrl(...)


  node = parent->first_node( "Description", 11 );
  if( !node || !node->value() )
    throw runtime_error( "DetectorPeakResponse missing Description node" );
  m_description = SpecUtils::cp1252_to_utf8( node->value() );



  m_geomType = EffGeometryType::FarFieldIntrinsic;

  node = parent->first_node( "FixedGeometry", 13 );
  if( node )
  {
    // Added 20230916, e.g., for InterSpec v1.0.12
    if( compare(node->value(), node->value_size(), "1", 1, false)
       || compare(node->value(), node->value_size(), "true", 4, false) )
    {
      m_geomType = EffGeometryType::FixedGeomTotalAct;
    }else if( !compare(node->value(), node->value_size(), "0", 1, false)
             && !compare(node->value(), node->value_size(), "false", 5, false) )
    {
      throw runtime_error( "DetectorPeakResponse invalid FixedGeometry ('"
                          + SpecUtils::xml_value_str(node) + "')" );
    }
  }//if( not "FixedGeometry" node )


  // Geometry node added 20231011 to describe geometry type
  node = parent->first_node( "Geometry", 8 );
  if( !node && (version >= 1) && (m_geomType != EffGeometryType::FixedGeomTotalAct) )
    throw runtime_error( "DetectorPeakResponse no Geometry node" );

  if( node )
  {
    if( compare(node->value(), node->value_size(), "FAR-FIELD", 9, false) )
      m_geomType = EffGeometryType::FarFieldIntrinsic;
    else if( compare(node->value(), node->value_size(), "FAR-FIELD-ABSOLUTE", 18, false) )
      m_geomType = EffGeometryType::FarFieldAbsolute;
    else if( compare(node->value(), node->value_size(), "FIXED-TOTAL", 11, false) )
      m_geomType = EffGeometryType::FixedGeomTotalAct;
    else if( compare(node->value(), node->value_size(), "FIXED-PER-CM2", 13, false) )
      m_geomType = EffGeometryType::FixedGeomActPerCm2;
    else if( compare(node->value(), node->value_size(), "FIXED-PER-M2", 12, false) )
      m_geomType = EffGeometryType::FixedGeomActPerM2;
    else if( compare(node->value(), node->value_size(), "FIXED-PER-GRAM", 14, false) )
      m_geomType = EffGeometryType::FixedGeomActPerGram;
    else
      throw runtime_error( "DetectorPeakResponse has Geometry value: "
                          + string(node->value(), node->value() + node->value_size()) );
  }//if( node )

  // Parse absolute efficiency parameters if applicable
  if( m_geomType == EffGeometryType::FarFieldAbsolute )
  {
    m_absoluteEfficiencyDistance = XmlUtils::get_float_node_value( parent, "AbsoluteEfficiencyDistance" );
    node = XML_FIRST_NODE( parent, "AbsoluteEfficiencyDistance" );
    XmlUtils::parse_exact_double( node->value(), node->value_size(), m_absoluteEfficiencyDistance );

    if( m_absoluteEfficiencyDistance < 0.0 )
      throw runtime_error( "DetectorPeakResponse AbsoluteEfficiencyDistance must be >= 0 for FAR-FIELD-ABSOLUTE geometry" );

    // Try to get air attenuation correction flag; default to true if not present
    try
    {
      m_absEffCorrectForAirAtten = XmlUtils::get_bool_node_value( parent, "AbsEffCorrectForAirAtten" );
    }catch( ... )
    {
      m_absEffCorrectForAirAtten = true;  // Default value
    }
  }else
  {
    m_absoluteEfficiencyDistance = -1.0;
    m_absEffCorrectForAirAtten = true;
  }

  node = parent->first_node( "DetectorDiameter", 16 );
  if( (!node || !node->value()) && ((m_geomType == EffGeometryType::FarFieldIntrinsic) || (m_geomType == EffGeometryType::FarFieldAbsolute)) )
    throw runtime_error( "DetectorPeakResponse missing DetectorDiameter node" );
  if( node && node->value() )
  {
    if( !XmlUtils::parse_exact_float( node->value(), node->value_size(), m_detectorDiameter ) )
      throw runtime_error( "DetectorPeakResponse invalid DetectorDiameter value" );
    if( IsInf(m_detectorDiameter) || IsNan(m_detectorDiameter) || (m_detectorDiameter < 0.0f) )
      throw runtime_error( "DetectorPeakResponse DetectorDiameter out of range" );
  }else
  {
    m_detectorDiameter = 0.0;
  }

  m_detectorSetback = 0.0;
  node = parent->first_node( "DetectorSetback", 15 );
  if( node && node->value() )
  {
    if( !XmlUtils::parse_exact_double( node->value(), node->value_size(), m_detectorSetback ) )
      throw runtime_error( "DetectorPeakResponse invalid DetectorSetback value" );
    if( IsInf(m_detectorSetback) || IsNan(m_detectorSetback) )
      throw runtime_error( "DetectorPeakResponse DetectorSetback out of range" );
    if( m_detectorSetback < 0.0 )
      m_detectorSetback = 0.0;
  }//if( DetectorSetback node found )

  node = parent->first_node( "EfficiencySource", 16 );
  if( !node || !node->value() )
    throw runtime_error( "DetectorPeakResponse missing EfficiencySource node" );

  if( compare(node->value(),node->value_size(),"GadrasEfficiencyDefintion",25,false)
     || compare(node->value(),node->value_size(),"DefaultGadrasDrf",16,false) )
  {
    m_efficiencySource = DrfSource::DefaultGadrasDrf;
  }else if( compare(node->value(),node->value_size(),   "SimpleMassEfficiencyDefintion",29,false)
           || compare(node->value(),node->value_size(),"RelativeEfficiencyDefintion",27,false)
           || compare(node->value(),node->value_size(),"UserAddedRelativeEfficiencyDrf",30,false) )
  {
    m_efficiencySource = DrfSource::UserAddedRelativeEfficiencyDrf;
  }else if( compare(node->value(),node->value_size(),"DefaultRelativeEfficiencyDrf",28,false) )
  {
    m_efficiencySource = DrfSource::DefaultRelativeEfficiencyDrf;
  }else if( compare(node->value(),node->value_size(),"UserImportedEfficiencyCsvDrf",28,false) )
  {
    // Written by #toXml for this source; it used to be read back as UserImportedIntrisicEfficiencyDrf.
    m_efficiencySource = DrfSource::UserImportedEfficiencyCsvDrf;
  }else if( compare(node->value(),node->value_size(),"UserUploadedEfficiencyCsv",25,false)
          || compare(node->value(),node->value_size(),"UserImportedIntrisicEfficiencyDrf",33,false) )
  {
    m_efficiencySource = DrfSource::UserImportedIntrisicEfficiencyDrf;
  }else if( compare(node->value(),node->value_size(),"UserEfficiencyEquationSpecified",31,false)
          || compare(node->value(),node->value_size(),"UserSpecifiedFormulaDrf",23,false) )
  {
    m_efficiencySource = DrfSource::UserSpecifiedFormulaDrf;
  }else if( compare(node->value(),node->value_size(),"UnknownEfficiencySource",23,false)
          || compare(node->value(),node->value_size(),"UnknownDrfSource",16,false) )
  {
    m_efficiencySource = DrfSource::UnknownDrfSource;
  }else if( compare(node->value(),node->value_size(),"UserAddedGadrasDrf",18,false) )
  {
    m_efficiencySource = DrfSource::UserAddedGadrasDrf;
  }else if( compare(node->value(),node->value_size(),"UserImportedGadrasDrf",21,false) )
  {
    m_efficiencySource = DrfSource::UserImportedGadrasDrf;
  }else if( compare(node->value(),node->value_size(),"UserCreatedDrf",14,false) )
  {
    m_efficiencySource = UserCreatedDrf;
  }else if( compare(node->value(),node->value_size(),"FromSpectrumFileDrf",19,false) )
  {
    m_efficiencySource = FromSpectrumFileDrf;
  }else if( compare(node->value(),node->value_size(),"ISOCS",5,false) )
  {
    m_efficiencySource = IsocsEcc;
  }else if( compare(node->value(),node->value_size(),"AngleOutx",9,false) )
  {
    m_efficiencySource = AngleOutx;
  }else if( compare(node->value(),node->value_size(),"GadrasDetectorDatOnly",21,false) )
  {
    m_efficiencySource = GadrasDetectorDatOnly;
  }else if( compare(node->value(),node->value_size(),"CharacterizationParFile",23,false) )
  {
    m_efficiencySource = CharacterizationParFile;
  }else
  {
    throw runtime_error( "DetectorPeakResponse: invalid EfficiencySource value" );
  }

  
  // The efficiency representation is parsed into locals and assembled into
  //  #m_efficiency below (the rich uncertainty is attached after that).
  float efficiencyEnergyUnits = static_cast<float>( PhysicalUnits::keV );
  EfficiencyFnctForm efficiencyForm = kNumEfficiencyFnctForms;
  vector<EnergyEfficiencyPair> energyEfficiencies;
  string efficiencyFormula;
  vector<float> expOfLogCoeffs, expOfLogCoeffUncerts;

  node = parent->first_node( "EfficiencyEnergyUnits", 21 );
  if( !node || !node->value() )
    throw runtime_error( "DetectorPeakResponse missing EfficiencyEnergyUnits node" );
  if( !XmlUtils::parse_exact_float( node->value(), node->value_size(), efficiencyEnergyUnits ) )
    throw runtime_error( "DetectorPeakResponse invalid EfficiencyEnergyUnits value" );
  if( IsInf(efficiencyEnergyUnits) || IsNan(efficiencyEnergyUnits) || (efficiencyEnergyUnits <= 0.0f) )
    throw runtime_error( "DetectorPeakResponse EfficiencyEnergyUnits out of range" );
  
  
  node = parent->first_node( "ResolutionForm", 14 );
  if( !node || !node->value() )
    throw runtime_error( "DetectorPeakResponse missing ResolutionForm node" );
  
  if( compare(node->value(),node->value_size(),"GadrasResolutionFcn",19,false) )
    m_resolutionForm = kGadrasResolutionFcn;
  else if( compare(node->value(),node->value_size(),"SqrtEnergyPlusInverse",21,false) )
    m_resolutionForm = kSqrtEnergyPlusInverse;
  else if( compare(node->value(),node->value_size(),"ConstantPlusSqrtEnergy",22,false) )
    m_resolutionForm = kConstantPlusSqrtEnergy;
  else if( compare(node->value(),node->value_size(),"SqrtPolynomial",14,false) )
    m_resolutionForm = kSqrtPolynomial;
  else if( compare(node->value(),node->value_size(),"Undefined",9,false) )
    m_resolutionForm = kNumResolutionFnctForm;
  else
    m_resolutionForm = kNumResolutionFnctForm;
    //throw runtime_error( "DetectorPeakResponse: invalid ResolutionForm value" );
  
  
  node = parent->first_node( "EfficiencyForm", 14 );
  if( !node || !node->value() )
    throw runtime_error( "DetectorPeakResponse missing EfficiencyForm node" );
  
  if( compare(node->value(),node->value_size(),"EnergyEfficiencyPairs",21,false) )
    efficiencyForm = kEnergyEfficiencyPairs;
  else if( compare(node->value(),node->value_size(),"FunctialEfficienyForm",21,false) )
    efficiencyForm = kFunctialEfficienyForm;
  else if( compare(node->value(),node->value_size(),"ExpOfLogPowerSeries",19,false) )
    efficiencyForm = kExpOfLogPowerSeries;
  else if( compare(node->value(),node->value_size(),"Undefined",9,false) )
    efficiencyForm = kNumEfficiencyFnctForms;
  else
    throw runtime_error( "DetectorPeakResponse: invalid EfficiencyForm value" );

  // Reads all numbers of an element; throws if there is anything else in it, instead of using only the numbers before it.
  const auto read_floats = []( const ::rapidxml::xml_node<char> *list_node, vector<float> &values ){
    if( !XmlUtils::parse_exact_floats( list_node->value(), list_node->value_size(), values ) )
      throw runtime_error( "DetectorPeakResponse: could not read all numbers of "
                           + string( list_node->name(), list_node->name_size() ) );
  };//read_floats

  m_resolutionCoeffs.clear();
  m_resolutionUncerts.clear();
  if( m_resolutionForm != kNumResolutionFnctForm )
  {
    node = parent->first_node( "ResolutionCoefficients", 22 );
    if( node && node->value() )
    {
      read_floats( node, m_resolutionCoeffs );
      if( m_resolutionCoeffs.size() > 20 )
        throw runtime_error( "DetectorPeakResponse: too many resolution coefficients" );
    }

    // Optional (version 7); discarded if it doesnt match the coefficients
    node = XML_FIRST_NODE(parent, "ResolutionCoefficientUncerts");
    if( node && node->value() )
    {
      read_floats( node, m_resolutionUncerts );
      if( m_resolutionUncerts.size() != m_resolutionCoeffs.size() )
        m_resolutionUncerts.clear();
    }
  }//if( m_resolutionForm != kNumResolutionFnctForm )

  node = parent->first_node( "EnergyEfficiencies", 18 );
  if( node && node->value() )
  {
    vector<float> values;
    read_floats( node, values );
    if( (values.size()%2) != 0 )
      throw runtime_error( "DetectorPeakResponse: invalid number of energy efficiency pairs" );
    if( values.size() > 10000 )
      throw runtime_error( "DetectorPeakResponse: too many energy efficiency pairs" );

    for( size_t i = 0; i < values.size(); i += 2 )
    {
      EnergyEfficiencyPair p;
      p.energy = values[i];
      p.efficiency = values[i+1];
      energyEfficiencies.push_back( p );
    }
  }//if( node && node->value() )

  node = parent->first_node( "EfficiencyFormula", 17 );
  if( node && node->value() )
  {
    efficiencyFormula = node->value();
    SpecUtils::trim( efficiencyFormula );
  }//if( node && node->value() )

  node = XML_FIRST_NODE(parent, "ExpOfLogPowerSeriesCoeffs");
  if( node && node->value() )
  {
    read_floats( node, expOfLogCoeffs );
    if( expOfLogCoeffs.size() > 25 )
      throw runtime_error( "DetectorPeakResponse: too many ExpOfLogPowerSeries coefficients" );
  }

  node = XML_FIRST_NODE(parent, "ExpOfLogPowerSeriesUncerts");
  if( node && node->value() )
  {
    read_floats( node, expOfLogCoeffUncerts );
    if( expOfLogCoeffUncerts.size() > 25 )
      throw runtime_error( "DetectorPeakResponse: too many ExpOfLogPowerSeries uncertainties" );
  }

  if( !expOfLogCoeffUncerts.empty()
     && (expOfLogCoeffUncerts.size() != expOfLogCoeffs.size()) )
    throw runtime_error( "DetectorPeakResponse number eff coeffs doesnt match number of uncerts" );

  // Assemble the efficiency curve from the parsed representation (throws on an
  //  un-parsable formula, matching the legacy behavior).
  {
    std::shared_ptr<DetectorEfficiencyCurve> eff = std::make_shared<DetectorEfficiencyCurve>();
    try
    {
      eff->setRawFields( efficiencyForm, efficiencyEnergyUnits, energyEfficiencies,
                         efficiencyFormula, expOfLogCoeffs, expOfLogCoeffUncerts );
    }catch( std::exception &e )
    {
      throw runtime_error( "Invalid detector efficiency in XML: " + string(e.what()) );
    }
    m_efficiency = eff;
  }


  node = parent->first_node( "Hash", 4 );
  if( !node || !node->value() )
    throw runtime_error( "DetectorPeakResponse missing Hash node" );
  if( !(stringstream(node->value()) >> m_hash) )
    throw runtime_error( "DetectorPeakResponse invalid Hash" );
  
  node = parent->first_node( "ParentHash", 10 );
  if( !node || !node->value() )
    throw runtime_error( "DetectorPeakResponse missing ParentHash node" );
  if( !(stringstream(node->value()) >> m_parentHash) )
    throw runtime_error( "DetectorPeakResponse invalid ParentHash" );
  
  
  
  node = parent->first_node( "Flags", 5 );
  if( node && node->value_size() )
  {
    if( !(stringstream(node->value()) >> m_flags) )
      throw runtime_error( "DetectorPeakResponse invalid Flags" );
  }else
  {
    m_flags = 0;
  }
  
  
  node = parent->first_node( "LowerEnergy", 11 );
  if( node && node->value_size() )
  {
    if( !XmlUtils::parse_exact_double( node->value(), node->value_size(), m_lowerEnergy ) )
      throw runtime_error( "DetectorPeakResponse invalid LowerEnergy value" );
    if( IsInf(m_lowerEnergy) || IsNan(m_lowerEnergy) )
      throw runtime_error( "DetectorPeakResponse LowerEnergy out of range" );
  }else
  {
    m_lowerEnergy = 0.0;
  }

  node = parent->first_node( "UpperEnergy", 11 );
  if( node && node->value_size() )
  {
    if( !XmlUtils::parse_exact_double( node->value(), node->value_size(), m_upperEnergy ) )
      throw runtime_error( "DetectorPeakResponse invalid UpperEnergy value" );
    if( IsInf(m_upperEnergy) || IsNan(m_upperEnergy) )
      throw runtime_error( "DetectorPeakResponse UpperEnergy out of range" );
  }else
  {
    m_upperEnergy = 0.0;
  }
  
  node = parent->first_node( "CreationTimeUtc", 15 );
  if( node && node->value_size() )
  {
    if( !(stringstream(node->value()) >> m_createdUtc) )
      throw runtime_error( "DetectorPeakResponse invalid CreationTimeUtc" );
  }else
  {
    m_createdUtc = 0;
  }
  
  node = parent->first_node( "LastUsedTimeUtc", 15 );
  if( node && node->value_size() )
  {
    if( !(stringstream(node->value()) >> m_lastUsedUtc) )
      throw runtime_error( "DetectorPeakResponse invalid LastUsedTimeUtc" );
  }else
  {
    m_lastUsedUtc = 0;
  }

  node = parent->first_node( "PeakFitDetPrefs", 15 );
  if( node )
  {
    auto prefs = make_shared<PeakFitDetPrefs>();
    prefs->fromXml( node );
    m_peakFitDetPrefs = prefs;
  }else
  {
    m_peakFitDetPrefs.reset();
  }

  // Optional efficiency uncertainty and total efficiency, added in version 5;
  //  simply absent in older XML.  The uncertainty is attached to the (already
  //  assembled) efficiency curve.
  node = parent->first_node( "EfficiencyUncert", 16 );
  if( node )
  {
    auto uncert = make_shared<DetectorEfficiencyUncert>();
    uncert->fromXml( node, m_efficiency->energyUnits() );
    if( !uncert->isEmpty() )
    {
      std::shared_ptr<DetectorEfficiencyCurve> eff
                  = std::make_shared<DetectorEfficiencyCurve>( *m_efficiency );
      eff->setUncertainty( uncert );
      m_efficiency = eff;
    }
  }//if( node )

  m_totalEfficiency.reset();
  node = parent->first_node( "TotalEfficiency", 15 );
  if( node )
  {
    auto curve = make_shared<DetectorEfficiencyCurve>();
    curve->fromXml( node );
    if( !curve->isValid() )
      throw runtime_error( "DetectorPeakResponse: invalid TotalEfficiency node" );
    m_totalEfficiency = curve;
  }

  // Optional raw measured points and MC-parameterized response, added in
  //  version 6; simply absent in older XML.
  m_measuredPoints.reset();
  node = parent->first_node( "MeasuredEffPoints", 17 );
  if( node )
  {
    auto points = make_shared<MeasuredDrfPoints>();
    points->fromXml( node );
    if( !points->empty() )
      m_measuredPoints = points;
  }

  assignCeeloResponse( nullptr );
  m_efficiencyMultiple.reset();  //after detaching, which would have kept the old response's scale
  node = parent->first_node( "CeeLoResponse", 13 );
  if( node )
    assignCeeloResponse( parse_ceelo_response_node( node ) );  //throws on invalid content

  // Version 8; an attached response carries the multiple itself, so toXml never writes both.
  node = parent->first_node( "EfficiencyMultiple", 18 );
  if( node )
  {
    double multiple = 1.0;
    if( !SpecUtils::parse_double( node->value(), node->value_size(), multiple )
        || !(multiple > 0.0) || !std::isfinite(multiple) )
      throw runtime_error( "DetectorPeakResponse: invalid EfficiencyMultiple" );

    if( m_ceeloResponse )
      throw runtime_error( "DetectorPeakResponse: an EfficiencyMultiple beside a CeeLoResponse,"
                           " which carries its own" );
    m_efficiencyMultiple = (multiple != 1.0) ? std::optional<double>( multiple ) : std::nullopt;
  }//if( node )

  // The stated physical geometry (version 7).  Read even when a response is attached (whose own
  //  descriptor `geometry()` prefers), so detaching the response leaves the geometry behind.
  m_geometry.reset();
  node = parent->first_node( "CeeLoGeometry", 13 );
  if( node )
    m_geometry = parse_ceelo_geometry_node( node );  //throws on invalid content

  m_geometryDisabled = !!parent->first_node( "GeometryDisabled", 16 );

  m_fixedGeomSetupXml.clear();
  node = parent->first_node( "FixedGeomSourceSetup", 20 );
  if( node )
    m_fixedGeomSetupXml.assign( node->value(), node->value_size() );

  // Cosmetic, so a bad one is dropped rather than failing the DRF.
  m_appearance.reset();
  try
  {
    m_appearance = DrfAppearance::fromXml( parent->first_node( "Appearance", 10 ) );
  }catch( std::exception &e )
  {
    cerr << "DetectorPeakResponse::fromXml: ignoring the appearance: " << e.what() << endl;
  }

  m_pileupResolvingTime = parse_pileup_node( parent );

  m_unreadDrfExtra.reset();  //of a database row
}//void fromXml( ::rapidxml::xml_node<char> *parent )



#if( PERFORM_DEVELOPER_CHECKS )
void DetectorPeakResponse::equalEnough( const DetectorPeakResponse &lhs,
                                        const DetectorPeakResponse &rhs )
{
  char buffer[512];
  
  if( lhs.m_name != rhs.m_name )
  {
    snprintf( buffer, sizeof(buffer), "DetectorPeakResponse: name of LHS ('%s')"
             " doesnt match RHS ('%s')",
             lhs.m_name.c_str(), rhs.m_name.c_str() );
    throw runtime_error(buffer);
  }

  if( lhs.m_description != rhs.m_description )
  {
    snprintf( buffer, sizeof(buffer), "DetectorPeakResponse: name of LHS ('%s')"
             " doesnt match RHS ('%s')",
             lhs.m_description.c_str(), rhs.m_description.c_str() );
    throw runtime_error(buffer);
  }
  
  if( fabs(lhs.m_detectorDiameter - rhs.m_detectorDiameter) > 0.001 )
  {
    snprintf( buffer, sizeof(buffer), "DetectorPeakResponse: detector diameter"
              " of LHS (%1.8E) doesnt match RHS (%1.8E)",
             lhs.m_detectorDiameter, rhs.m_detectorDiameter );
    throw runtime_error(buffer);
  }

  if( fabs(lhs.m_detectorSetback - rhs.m_detectorSetback) > 0.001 )
  {
    snprintf( buffer, sizeof(buffer), "DetectorPeakResponse: detector setback"
              " of LHS (%1.8E) doesnt match RHS (%1.8E)",
             lhs.m_detectorSetback, rhs.m_detectorSetback );
    throw runtime_error(buffer);
  }

  if( fabs(lhs.efficiencyMultiple() - rhs.efficiencyMultiple()) > 1.0E-6*lhs.efficiencyMultiple() )
  {
    snprintf( buffer, sizeof(buffer), "DetectorPeakResponse: efficiency multiple"
              " of LHS (%1.8E) doesnt match RHS (%1.8E)",
             lhs.efficiencyMultiple(), rhs.efficiencyMultiple() );
    throw runtime_error(buffer);
  }


  if( lhs.m_resolutionForm != rhs.m_resolutionForm )
  {
    snprintf( buffer, sizeof(buffer), "DetectorPeakResponse: resolution"
              " functional form of LHS (%i) doesnt match RHS (%i)",
             int(lhs.m_resolutionForm), int(rhs.m_resolutionForm) );
    throw runtime_error(buffer);
  }
  
  
  if( lhs.m_resolutionCoeffs.size() != rhs.m_resolutionCoeffs.size() )
  {
    snprintf( buffer, sizeof(buffer), "DetectorPeakResponse: size of"
             " resolution coefficients of LHS (%i) doesnt match RHS (%i)",
             int(lhs.m_resolutionCoeffs.size()),
             int(rhs.m_resolutionCoeffs.size()) );
    throw runtime_error(buffer);
  }
  
  for( size_t i = 0; i < lhs.m_resolutionCoeffs.size(); ++i )
  {
    const float a = lhs.m_resolutionCoeffs[i];
    const float b = rhs.m_resolutionCoeffs[i];
    if( fabs(a-b) > (1.0E-5 * std::max(fabs(a),fabs(b))) )
    {
      snprintf( buffer, sizeof(buffer), "DetectorPeakResponse: resolution"
      " coefficient %i of LHS (%1.8E) doesnt match RHS (%1.8E)", int(i), a, b );
      throw runtime_error( buffer );
    }
  }

  if( lhs.m_resolutionUncerts.size() != rhs.m_resolutionUncerts.size() )
  {
    snprintf( buffer, sizeof(buffer), "DetectorPeakResponse: size of"
             " resolution coefficient uncertainties of LHS (%i) doesnt match RHS (%i)",
             int(lhs.m_resolutionUncerts.size()),
             int(rhs.m_resolutionUncerts.size()) );
    throw runtime_error(buffer);
  }

  for( size_t i = 0; i < lhs.m_resolutionUncerts.size(); ++i )
  {
    const float a = lhs.m_resolutionUncerts[i];
    const float b = rhs.m_resolutionUncerts[i];
    if( fabs(a-b) > (1.0E-5 * std::max(fabs(a),fabs(b))) )
    {
      snprintf( buffer, sizeof(buffer), "DetectorPeakResponse: resolution"
      " coefficient uncertainty %i of LHS (%1.8E) doesnt match RHS (%1.8E)", int(i), a, b );
      throw runtime_error( buffer );
    }
  }
  
  if( lhs.m_efficiencySource != rhs.m_efficiencySource )
  {
    snprintf( buffer, sizeof(buffer), "DetectorPeakResponse: efficiency source"
             " of LHS (%i) doesnt match RHS (%i)",
             int(lhs.m_efficiencySource),
             int(rhs.m_efficiencySource) );
    throw runtime_error(buffer);
  }
  
  // The full-energy efficiency (form, units, representation, coefficient
  //  uncertainties, and rich uncertainty) all live in m_efficiency now.
  DetectorEfficiencyCurve::equalEnough( *lhs.m_efficiency, *rhs.m_efficiency );

  if( lhs.m_hash != rhs.m_hash )
  {
    //should use PRIu64 instead of casting, but whatever
    snprintf( buffer, sizeof(buffer), "DetectorPeakResponse: hash of LHS (%llud)"
              " doesnt match RHS (%llud)",
              (long long unsigned int)lhs.m_hash,
              (long long unsigned int)rhs.m_hash );
    throw runtime_error(buffer);
  }

  if( lhs.m_parentHash != rhs.m_parentHash )
  {
    snprintf( buffer, sizeof(buffer), "DetectorPeakResponse: hash of LHS (%llud)"
              " doesnt match RHS (%llud)",
              (long long unsigned int)lhs.m_parentHash,
              (long long unsigned int)rhs.m_parentHash );
    throw runtime_error(buffer);
  }
  
  if( lhs.m_flags != rhs.m_flags )
  {
    snprintf( buffer, sizeof(buffer), "DetectorPeakResponse: flags of LHS (%llud)"
             " doesnt match RHS (%llud)",
             (long long unsigned int)lhs.m_flags,
             (long long unsigned int)rhs.m_flags );
    throw runtime_error(buffer);
  }
  
  if( fabs(lhs.m_lowerEnergy - rhs.m_lowerEnergy) > 0.01 )
  {
    snprintf( buffer, sizeof(buffer), "DetectorPeakResponse: lower energy"
             " of LHS (%1.8E) doesnt match RHS (%1.8E)",
             lhs.m_lowerEnergy, rhs.m_lowerEnergy );
    throw runtime_error(buffer);
  }
  
  if( fabs(lhs.m_upperEnergy - rhs.m_upperEnergy) > 0.01 )
  {
    snprintf( buffer, sizeof(buffer), "DetectorPeakResponse: upper energy"
             " of LHS (%1.8E) doesnt match RHS (%1.8E)",
             lhs.m_upperEnergy, rhs.m_upperEnergy );
    throw runtime_error(buffer);
  }
  
  if( lhs.m_createdUtc != rhs.m_createdUtc )
  {
    snprintf( buffer, sizeof(buffer), "DetectorPeakResponse: CreationTimeUtc"
             " of LHS (%lld) doesnt match RHS (%llud)",
             static_cast<long long int>(lhs.m_createdUtc),
             static_cast<long long int>(rhs.m_createdUtc) );
    throw runtime_error(buffer);
  }
  
  if( lhs.m_lastUsedUtc != rhs.m_lastUsedUtc )
  {
    snprintf( buffer, sizeof(buffer), "DetectorPeakResponse: LastUsedTimeUtc"
             " of LHS (%lld) doesnt match RHS (%llud)",
             static_cast<long long int>(lhs.m_lastUsedUtc),
             static_cast<long long int>(rhs.m_lastUsedUtc) );
    throw runtime_error(buffer);
  }

  if( (!lhs.m_totalEfficiency) != (!rhs.m_totalEfficiency) )
    throw runtime_error( "DetectorPeakResponse: availability of total"
                         " efficiency doesnt match" );

  if( lhs.m_totalEfficiency && rhs.m_totalEfficiency )
    DetectorEfficiencyCurve::equalEnough( *lhs.m_totalEfficiency, *rhs.m_totalEfficiency );

  if( (!lhs.m_measuredPoints) != (!rhs.m_measuredPoints) )
    throw runtime_error( "DetectorPeakResponse: availability of measured"
                         " efficiency points doesnt match" );

  if( lhs.m_measuredPoints && rhs.m_measuredPoints )
    MeasuredDrfPoints::equalEnough( *lhs.m_measuredPoints, *rhs.m_measuredPoints );

  if( (!lhs.m_ceeloResponse) != (!rhs.m_ceeloResponse) )
    throw runtime_error( "DetectorPeakResponse: availability of CeeLo"
                         " response doesnt match" );

  // The CeeLo XML codec is bit-stable, so content hashes match exactly after
  //  a serialization round trip.
  if( lhs.m_ceeloResponse && rhs.m_ceeloResponse
      && (lhs.m_ceeloResponse->content_hash() != rhs.m_ceeloResponse->content_hash()) )
    throw runtime_error( "DetectorPeakResponse: CeeLo response content"
                         " doesnt match" );

  // The physical geometry a DRF carries without a response (an ANGLE / Detector.dat import) is
  //  serialized too, so a round trip that drops or corrupts it must be caught here - `m_hash` can
  //  not catch it, since fromXml restores the hash the file declared rather than recomputing it.
  const shared_ptr<const ceelo::GeometryDescriptor> lhs_geom = lhs.storedGeometry();
  const shared_ptr<const ceelo::GeometryDescriptor> rhs_geom = rhs.storedGeometry();
  if( (!lhs_geom) != (!rhs_geom) )
    throw runtime_error( "DetectorPeakResponse: availability of detector"
                         " geometry doesnt match" );

  if( lhs_geom && rhs_geom
      && (lhs_geom->to_xml_string() != rhs_geom->to_xml_string()) )
    throw runtime_error( "DetectorPeakResponse: detector geometry doesnt match" );

  if( lhs.geometryDisabled() != rhs.geometryDisabled() )
    throw runtime_error( "DetectorPeakResponse: whether the detector geometry is disabled doesnt match" );

  if( lhs.geometryModifiedFromImport() != rhs.geometryModifiedFromImport() )
    throw runtime_error( "DetectorPeakResponse: whether the imported geometry was modified doesnt match" );

  if( lhs.geometryModifiedFromImport()
      && (lhs.m_geometry->to_xml_string() != rhs.m_geometry->to_xml_string()) )
    throw runtime_error( "DetectorPeakResponse: modified detector geometry doesnt match" );

  // Not in the hash, so only caught here.
  if( (!lhs.m_appearance) != (!rhs.m_appearance) )
    throw runtime_error( "DetectorPeakResponse: availability of the appearance doesnt match" );

  if( lhs.m_appearance && rhs.m_appearance
      && (lhs.m_appearance->icon_svg != rhs.m_appearance->icon_svg) )
    throw runtime_error( "DetectorPeakResponse: the icon doesnt match" );

  if( lhs.m_appearance && rhs.m_appearance
      && (lhs.m_appearance->model_gltf != rhs.m_appearance->model_gltf) )
    throw runtime_error( "DetectorPeakResponse: the exterior model doesnt match" );

  // Also not in the hash; the XML keeps ~8 significant figures.
  if( (!lhs.m_pileupResolvingTime) != (!rhs.m_pileupResolvingTime) )
    throw runtime_error( "DetectorPeakResponse: availability of the pile-up resolving time doesnt match" );

  if( lhs.m_pileupResolvingTime && rhs.m_pileupResolvingTime )
  {
    const PileupResolvingTime &l = *lhs.m_pileupResolvingTime, &r = *rhs.m_pileupResolvingTime;
    if( (fabs(l.value - r.value) > 1.0E-6*l.value) || (fabs(l.uncert - r.uncert) > 1.0E-5*l.value)
        || (l.fromSumPeaks != r.fromSumPeaks)
        || (fabs(l.fitValue - r.fitValue) > 1.0E-6*l.value) || (fabs(l.fitUncert - r.fitUncert) > 1.0E-5*l.value) )
      throw runtime_error( "DetectorPeakResponse: the pile-up resolving time doesnt match" );
  }
}//void equalEnough(...)
#endif //PERFORM_DEVELOPER_CHECKS



double DetectorPeakResponse::fractionalSolidAngle( const double detDiam,
                                                   const double D,
                                                   const double source_rad )
{
  /*
    See also page 119 in Knoll for approximations where source and detector
    diameters are somewhat comparable to distance of source from detector
    An unverified implementation of that is:
  */
  const double alpha = pow(source_rad/D,2.0);
  const double beta = pow(0.5*detDiam/D,2.0);
  const double F1 = ((5.0/16.0)*beta/pow(1.0+beta,3.5)) - ((35.0/64.0)*beta*beta/pow(1.0+beta,4.5));
  const double F2 = ((35.0/128.0)*beta/pow(1.0+beta,4.5)) - ((315.0/256.0)*beta*beta/pow(1.0+beta,11.0/12.0)) + ((1155.0/1024.0)*beta*beta*beta/pow(1.0+beta,6.5));

  const double omega = 0.5 * ( 1.0 - (1.0/sqrt(1.0+beta)) - ((3.0/8.0)*alpha*beta/pow(1.0+beta,2.5))
                       + alpha*alpha*F1 - alpha*alpha*alpha*F2 );

  return omega;
}//float DetectorPeakResponse::fractionalSolidAngle(...)


double DetectorPeakResponse::fractionalSolidAngle( const double detDiam, const double D ) noexcept
{
  // Using a metric that if you increase the distance by 1%, but get an identical results, you have
  //  hit the limit of numerical accuracy (not perfect, but whatever), using a 5cm Detector:
  //  - original float-based implementation: 12.65 m
  //  - upgrading to doubles: 194698 m
  //  - dividing the "D" through into the sqrt argument, reduced numerical accuracy for both float
  //    and double, as did moving the 0.5 through the parenthesis
  
  const double r = 0.5 * detDiam;
  return 0.5*(1.0 - (D/sqrt(D*D+r*r)));
  
  // The below should be a numerically more stable computation... not tested yet.
  //const double t_0 = D / sqrt((D * D) + (r * r));
  //const double t_1 = fma(D, (-0.5 / hypot(D, r)), 0.5);
  //if (t_0 <= 0.9674535662344166)
  //  return log(exp(t_1));
  //if (t_0 <= 1.0)
  //  return 0.25 * (pow(r, 2.0) / pow(D, 2.0));
  //return log1p(expm1(t_1));
}//double fractionalSolidAngle(...)


double DetectorPeakResponse::efficiency( const float energy, const double dist ) const
{
#if( PERFORM_DEVELOPER_CHECKS )
  // A flat-disk snapshot's curve reproduces its response at ONE distance; at any other it
  //  silently re-extrapolates by the solid-angle ratio - the approximation the snapshot was
  //  built to avoid.  See CeeLoUtils::flatDiskSnapshotAt.
  if( (m_flatDiskSnapshotDistance > 0.0)
      && (fabs(dist - m_flatDiskSnapshotDistance) > 1.0E-6*m_flatDiskSnapshotDistance) )
  {
    log_developer_error( __func__, "A flat-disk snapshot was queried at a different distance"
                                   " than the one it was built for." );
    assert( 0 );
  }
#endif

  // The throw-on-uninitialized contract used to come for free from the efficiency curve; the
  //  response branch below never touches the curve, so a response-only DRF would otherwise
  //  answer with a number where it used to throw.
  if( !isValid() )
    throw runtime_error( "DetectorPeakResponse::efficiency: detector response has not"
                         " been initialized" );

  return efficiencyEval( energy, dist ).value;
}//float efficiency( const float energy ) const


double DetectorPeakResponse::flatDiskSnapshotDistance() const
{
  return m_flatDiskSnapshotDistance;
}//flatDiskSnapshotDistance()


void DetectorPeakResponse::setFlatDiskSnapshotDistance( const double distance )
{
  m_flatDiskSnapshotDistance = distance;
}//setFlatDiskSnapshotDistance(...)


double DetectorPeakResponse::flatDiskEfficiency( const float energy, const double dist ) const
{
  const double fracSolidAngle = fractionalSolidAngle( m_detectorDiameter, dist + m_detectorSetback );
  return fracSolidAngle * farFieldIntrinsicEfficiency( energy );
}//double flatDiskEfficiency( const float energy, const double dist ) const


double DetectorPeakResponse::modeledCrystalDiameter() const
{
  if( isFixedGeometry() )
    return 0.0;

  // The active crystal face is what #intrinsicEfficiencyEval quotes a response's intrinsic against
  if( m_ceeloResponse )
    return 2.0 * CeeLoUtils::activeFaceRadius( m_ceeloResponse->descriptor ) * PhysicalUnits::cm;

  return m_detectorDiameter;
}//modeledCrystalDiameter()


double DetectorPeakResponse::modeledCrystalSetback() const
{
  if( isFixedGeometry() )
    return 0.0;

  if( m_ceeloResponse )
    return CeeLoUtils::activeFaceSetback( m_ceeloResponse->descriptor ) * PhysicalUnits::cm;

  return m_detectorSetback;
}//modeledCrystalSetback()


double DetectorPeakResponse::geometricEfficiency( const double distance ) const
{
  if( isFixedGeometry() )
    return 1.0;

  return fractionalSolidAngle( modeledCrystalDiameter(), distance + modeledCrystalSetback() );
}//geometricEfficiency(...)


double DetectorPeakResponse::relativeEfficiencyIeee325() const
{
  // IEEE 325: Co-60 1332.49 keV, point source on axis 25 cm from the detector face; a 3x3 inch
  //  NaI(Tl) crystal gives 1.2E-3 full-energy-peak counts per emitted gamma there.
  const float co60_energy = 1332.49f;
  const double nai3x3_abs_eff = 1.2E-3;

  if( !isValid() || isFixedGeometry() )
    return -1.0;

  // A curve whose stated range stops short of 1332 keV would be extrapolated - not a number to quote.
  const bool has_range = ((m_lowerEnergy != 0.0) || (m_upperEnergy != 0.0));
  if( has_range && ((co60_energy < m_lowerEnergy) || (co60_energy > m_upperEnergy)) )
    return -1.0;

  try
  {
    const double eff = efficiency( co60_energy, 25.0*PhysicalUnits::cm );
    if( !std::isfinite(eff) || (eff <= 0.0) )
      return -1.0;

    return 100.0 * eff / nai3x3_abs_eff;
  }catch( std::exception & )
  {
  }

  return -1.0;
}//double relativeEfficiencyIeee325() const


const vector<DetectorPeakResponse::EnergyEfficiencyPair> &DetectorPeakResponse::getEnergyEfficiencyPair() const
{
  return m_efficiency->energyEfficiencies();
}//std::vector<EnergyEfficiencyPair> DetectorPeakResponse::getEnergyEfficiencyPair()


float DetectorPeakResponse::absoluteToIntrinsicMultiple( const float energy ) const
{
  // Only apply corrections for FarFieldAbsolute geometry type
  if( (m_geomType != EffGeometryType::FarFieldAbsolute)
      || (m_absoluteEfficiencyDistance < 0.0) )
    return 1.0f;

  // Calculate geometric correction factor
  const double frac_angle = fractionalSolidAngle( m_detectorDiameter, m_absoluteEfficiencyDistance + m_detectorSetback );
  double factor = 1.0 / frac_angle;

  // Apply air attenuation correction if requested
  if( m_absEffCorrectForAirAtten )
  {
    const double mu = GammaInteractionCalc::transmission_coefficient_air( energy, m_absoluteEfficiencyDistance );
    const double transmission_frac = exp( -mu );

    if( transmission_frac > 1.0e-10 )
    {
      factor /= transmission_frac;
    }else
    {
      // Essentially total attenuation
      factor = std::numeric_limits<float>::max();
    }
  }

  return static_cast<float>( factor );
}//absoluteToIntrinsicMultiple(...)


bool DetectorPeakResponse::nearlySameEnergy( const float lhs, const float rhs )
{
  // The relative test alone would call 0 and 0 different, so check equality first.
  return (lhs == rhs)
         || (fabs( lhs - rhs ) < 1.0E-5f * std::max( fabs(lhs), fabs(rhs) ));
}//bool nearlySameEnergy( const float lhs, const float rhs )


float DetectorPeakResponse::akimaInterpolate( const float z,
            const std::vector<DetectorPeakResponse::EnergyEfficiencyPair> &xy )
{
  //adapted from http://users-phys.au.dk/fedorov/nucltheo/Numeric/now/interp.pdf
  vector<DetectorPeakResponse::EnergyEfficiencyPair>::const_iterator pos;
  pos = lower_bound( xy.begin(), xy.end(), z );
  const size_t n = xy.size();
  
  if( pos == xy.begin() )
    return xy.front().efficiency;
  if( pos == xy.end() )
    return xy.back().efficiency;
  
  const size_t i = (pos-1) - xy.begin();
  
  const float x_i = xy[i].energy;
  const float x_p1 = xy[i+1].energy;
  const float y_i = xy[i].efficiency;
  const float y_p1 = xy[i+1].efficiency;
  
  const float h_i = (x_p1 - x_i);
  if( h_i == 0.0f ) //duplicate energies - nothing to interpolate between
    return y_i;

  if( (n < 6) || (i < 2) || ((n-i) <= 3)  ) //We'll just use linear interpolation here
  {
    const float d = (z - x_i) / h_i;
    return y_i + d*(y_p1 - y_i);
  }//if( n < 6 )

  const float dx = z - x_i;
  const float A_i = calcA( i, xy );
  const float A_p1 = calcA( i+1, xy );
  const float p_i = (y_p1 - y_i) / h_i;
  const float c_i = (3.0f*p_i - 2.0f*A_i - A_p1) / h_i;
  const float d_i = (A_p1 + A_i - 2.0f*p_i) / h_i / h_i;
  
  return y_i + dx*(A_i + dx*(c_i + dx*d_i));
}//akimaInterpolate(...)


float DetectorPeakResponse::expOfLogPowerSeriesEfficiency( const float energy,
                                           const std::vector<float> &coefs )
{
  const double answer = expOfLogPowerSeriesEfficiency( static_cast<double>(energy),
                                                       coefs.data(), coefs.size() );
  return (answer >= 0.0) ? static_cast<float>(answer) : 0.0f;
}//float expOfLogPowerSeriesEfficiency(...)


double DetectorPeakResponse::expOfLogPowerSeriesEfficiencyUncert( const float energy,
                                                const std::vector<float> &coefs,
                                                const std::vector<double> &covariance,
                                                const double covEnergy )
{
  const size_t ncoef = coefs.size();
  if( !ncoef || (covariance.size() != ncoef*ncoef) || !(energy > 0.0f) )
    return -1.0;

  const double eff = expOfLogPowerSeriesEfficiency( energy, coefs );
  const double lnx = std::log( energy / covEnergy );

  vector<double> jac( ncoef );
  for( size_t i = 0; i < ncoef; ++i )
    jac[i] = eff * std::pow( lnx, static_cast<double>(i) );

  double variance = 0.0;
  for( size_t i = 0; i < ncoef; ++i )
    for( size_t j = 0; j < ncoef; ++j )
      variance += jac[i] * jac[j] * covariance[i*ncoef + j];

  return (std::isfinite(variance) && (variance >= 0.0)) ? std::sqrt( variance ) : -1.0;
}//expOfLogPowerSeriesEfficiencyUncert(...)


float DetectorPeakResponse::farFieldIntrinsicEfficiency( const float energy ) const
{
  // The curve handles the energy/units division and the form dispatch;
  //  throws if undefined.  It is the one element's; see #efficiencyMultiple.
  float eff = static_cast<float>( efficiencyMultiple() * m_efficiency->efficiency( energy ) );

  // Apply absolute-to-intrinsic correction if needed (energy is in keV here)
  if( m_geomType == EffGeometryType::FarFieldAbsolute )
    eff *= absoluteToIntrinsicMultiple( energy );

  return eff;
}//float farFieldIntrinsicEfficiency( const float energy ) const;



std::function<float( float )> DetectorPeakResponse::farFieldIntrinsicEfficiencyFcn() const
{
  if( !m_efficiency || !m_efficiency->isValid() )
    return nullptr;

  // Capture a copy of the curve (cheap shared internals besides the small
  //  vectors); does NOT apply the FarFieldAbsolute correction, matching the
  //  historical behavior of this accessor.
  const DetectorEfficiencyCurve curve = *m_efficiency;
  const double lowerEnergy = m_lowerEnergy;
  const double upperEnergy = m_upperEnergy;
  const double multiple = efficiencyMultiple();  //the curve is the one element's

  // Pairs are clamped to the data range internally (akima); for the formula
  //  and exp-of-log forms we additionally clamp to the DRF energy range.
  const bool clampToRange = (curve.form() != kEnergyEfficiencyPairs);

  return [curve, lowerEnergy, upperEnergy, clampToRange, multiple]( float energy ) -> float {
    if( clampToRange )
    {
      if( (lowerEnergy > 10.0) && (energy < lowerEnergy) )
        energy = static_cast<float>( lowerEnergy );
      else if( (upperEnergy > 10.0) && (energy > upperEnergy) )
        energy = static_cast<float>( upperEnergy );
    }
    return static_cast<float>( multiple * curve.efficiency( energy ) );
  };
}//std::function<float( float )> DetectorPeakResponse::farFieldIntrinsicEfficiencyFcn() const



float DetectorPeakResponse::peakResolutionFWHM( float energy,
                                                ResolutionFnctForm fcnFrm,
                                                const std::vector<float> &pars )
{
  // The templated implementation clamps energy to >= 10 keV, and uses a smooth positive
  //  continuation (rather than NaN) where a form would take the square root of a negative.
  return static_cast<float>( peakResolutionFWHM( static_cast<double>(energy), fcnFrm,
                                                 pars.data(), pars.size() ) );
}//float peakResolutionFWHM(...)


float DetectorPeakResponse::peakResolutionSigma( const float energy,
                                                  ResolutionFnctForm fcnFrm,
                                              const std::vector<float> &pars )
{
  return peakResolutionFWHM( energy, fcnFrm, pars ) / 2.35482f;
}//static double peakResolutionSigma(...)


float DetectorPeakResponse::peakResolutionFWHM( const float energy ) const
{
  return peakResolutionFWHM( energy, m_resolutionForm, m_resolutionCoeffs );
}//double peakResolutionFWHM( float energy ) const


float DetectorPeakResponse::peakResolutionSigma( const float energy ) const
{
  return peakResolutionFWHM(energy) / 2.35482f;
}//double peakResolutionSigma( float energy ) const


std::string DetectorPeakResponse::javaScriptFwhmFunction() const
{
  if( !hasResolutionInfo() )
  {
    throw std::runtime_error( "DetectorPeakResponse::javaScriptFwhmFunction(): "
                              "detector does not have resolution information" );
  }
  
  return javaScriptFwhmFunction( m_resolutionCoeffs, m_resolutionForm );
}//std::string javaScriptFwhmFunction() const


std::string DetectorPeakResponse::javaScriptFwhmFunction( const std::vector<float> &coeffs,
                                                          const ResolutionFnctForm form )
{
  std::string js_fwhm_fcn;
  
  switch( form )
  {
    case kGadrasResolutionFcn:
      if( coeffs.size() >= 3 )
      {
        js_fwhm_fcn = "function(e) { var a=" + std::to_string(coeffs[0]) +
        ", b=" + std::to_string(coeffs[1]) +
        ", c=" + std::to_string(coeffs[2]) +
        "; e = Math.max(1.0, e);" +
        " if(e > 661.0) return 6.61 * b * Math.pow(e/661.0, c);" +
        " if(a >= 0.0) { var ZeroLimit = Math.max(0.0, Math.abs(a)*(661.0-e)/661.0);" +
        " var FWHM = 6.61 * b * Math.pow(e/661.0, c);" +
        " return Math.sqrt(ZeroLimit*ZeroLimit + FWHM*FWHM); }" +
        " if(a > 6.61*b) return a;" +
        " var A7 = Math.sqrt(Math.pow(6.61*b, 2.0) - a*a) / 6.61;" +
        " return Math.sqrt(a*a + Math.pow(6.61 * A7 * Math.pow(e/661.0, c), 2.0)); }";
      }
      break;
      
    case kSqrtEnergyPlusInverse:
      if( coeffs.size() >= 3 )
      {
        js_fwhm_fcn = "function(e) { return Math.sqrt(" + std::to_string(coeffs[0]) +
        " + " + std::to_string(coeffs[1]) + "*e + " + std::to_string(coeffs[2]) + "/e); }";
      }
      break;
      
    case kConstantPlusSqrtEnergy:
      if( coeffs.size() >= 2 )
      {
        js_fwhm_fcn = "function(e) { return " + std::to_string(coeffs[0]) +
        " + " + std::to_string(coeffs[1]) + "*Math.sqrt(e); }";
      }
      break;
      
    case kSqrtPolynomial:
      if( !coeffs.empty() )
      {
        js_fwhm_fcn = "function(e) { e = e/1000.0; var val = " + std::to_string(coeffs.back()) + ";";
        for( int i = static_cast<int>(coeffs.size()) - 2; i >= 0; i-- )
        {
          js_fwhm_fcn += " val = val * e + " + std::to_string(coeffs[i]) + ";";
        }
        js_fwhm_fcn += " return Math.sqrt(val); }";
      }
      break;
      
    case kNumResolutionFnctForm:
      break;
  }
  
  if( js_fwhm_fcn.empty() )
  {
    throw std::runtime_error( "DetectorPeakResponse::javaScriptFwhmFunction(): "
                              "unable to generate JavaScript function for resolution form" );
  }
  
  return js_fwhm_fcn;
}//static std::string javaScriptFwhmFunction(...)


float DetectorPeakResponse::detectorDiameter() const
{
  return m_detectorDiameter;
}


double DetectorPeakResponse::detectorSetback() const
{
  return m_detectorSetback;
}


void DetectorPeakResponse::setDetectorSetback( const double distance )
{
  if( distance < 0.0 || IsInf(distance) || IsNan(distance) )
    throw runtime_error( "Detector setback distance must be non-negative" );
  m_detectorSetback = distance;
  computeHash();
}//void setDetectorSetback( const double distance )


double DetectorPeakResponse::absoluteEfficiencyDistance() const
{
  return m_absoluteEfficiencyDistance;
}

bool DetectorPeakResponse::statesOwnEfficiencyUncert() const
{
  const shared_ptr<const DetectorEfficiencyUncert> uncert = efficiencyUncert();
  if( uncert )
  {
    for( const double val : uncert->coefficientCovariance() )
    {
      if( val != 0.0 )
        return true;
    }

    const vector<float> &node_cov = uncert->covarianceMatrix();
    const size_t nnode = uncert->covarianceEnergies().size();
    if( node_cov.size() == (nnode*nnode) )
    {
      for( size_t i = 0; i < nnode; ++i )
      {
        if( node_cov[i*nnode + i] > 0.0f )
          return true;
      }
    }
  }//if( uncert )

  if( m_measuredPoints )
  {
    for( const MeasuredEffPoint &point : m_measuredPoints->points() )
    {
      if( (point.fracStatUncert > 0.0f) || (point.fracCertUncert > 0.0f) )
        return true;
    }
  }//if( m_measuredPoints )

  return false;
}//statesOwnEfficiencyUncert()


bool DetectorPeakResponse::absEffCorrectForAirAtten() const
{
  return m_absEffCorrectForAirAtten;
}

void DetectorPeakResponse::setAbsEffCorrectForAirAtten( const bool correct )
{
  m_absEffCorrectForAirAtten = correct;
  computeHash();
}

void DetectorPeakResponse::printDetectorParameterizationToStdout() const
{
  using std::cout;
  using std::endl;

  const DetectorEfficiencyCurve &eff = *m_efficiency;
  const std::vector<EnergyEfficiencyPair> &energyEfficiencies = eff.energyEfficiencies();
  const std::vector<float> &expOfLogCoeffs = eff.expOfLogPowerSeriesCoeffs();
  const std::vector<float> &expOfLogCoeffUncerts = eff.expOfLogPowerSeriesUncerts();
  const float efficiencyEnergyUnits = eff.energyUnits();
  const EfficiencyFnctForm efficiencyForm = eff.form();

  cout << "\n========== DETECTOR PARAMETERIZATION ===========" << endl;
  cout << "// Copy and paste this into hardcoded detector creation code" << endl;
  cout << "Name: \"" << m_name << "\"" << endl;
  cout << "Description: \"" << m_description << "\"" << endl;
  
  // Detector diameter
  if( m_detectorDiameter > 0.0 )
  {
    const std::string diam_str = PhysicalUnits::printToBestLengthUnits( m_detectorDiameter );
    cout << "Detector Diameter: " << diam_str << " (" << m_detectorDiameter << " mm)" << endl;
  }
  
  // Geometry type
  cout << "Geometry Type: ";
  switch( m_geomType )
  {
    case EffGeometryType::FarFieldIntrinsic: cout << "FarFieldIntrinsic"; break;
    case EffGeometryType::FarFieldAbsolute: cout << "FarFieldAbsolute"; break;
    case EffGeometryType::FixedGeomTotalAct: cout << "FixedGeomTotalAct"; break;
    case EffGeometryType::FixedGeomActPerCm2: cout << "FixedGeomActPerCm2"; break;
    case EffGeometryType::FixedGeomActPerM2: cout << "FixedGeomActPerM2"; break;
    default: cout << "Unknown(" << static_cast<int>(m_geomType) << ")"; break;
  }
  cout << endl;
  
  // Efficiency information
  cout << "\n--- EFFICIENCY ---" << endl;
  cout << "Efficiency Function Type: ";
  switch( efficiencyForm )
  {
    case kEnergyEfficiencyPairs: cout << "EnergyEfficiencyPairs"; break;
    case kFunctialEfficienyForm: cout << "FunctionalEfficiencyForm"; break;
    case kExpOfLogPowerSeries: cout << "ExpOfLogPowerSeries"; break;
    case kNumEfficiencyFnctForms: cout << "NumEfficiencyFnctForms"; break;
  }
  cout << endl;
  
  cout << "Energy Units: " << efficiencyEnergyUnits;
  if( std::abs(efficiencyEnergyUnits - static_cast<float>(PhysicalUnits::keV)) < 0.001 )
    cout << " (keV)";
  else if( std::abs(efficiencyEnergyUnits - static_cast<float>(PhysicalUnits::MeV)) < 0.001 )
    cout << " (MeV)";
  cout << endl;
  
  if( efficiencyForm == kExpOfLogPowerSeries && !expOfLogCoeffs.empty() )
  {
    cout << "ExpOfLogPowerSeries Coefficients: {";
    for( size_t i = 0; i < expOfLogCoeffs.size(); ++i )
    {
      if( i > 0 ) cout << ", ";
      cout << std::scientific << std::setprecision(8) << expOfLogCoeffs[i];
    }
    cout << "}" << endl;
    
    if( !expOfLogCoeffUncerts.empty() )
    {
      cout << "ExpOfLogPowerSeries Uncertainties: {";
      for( size_t i = 0; i < expOfLogCoeffUncerts.size(); ++i )
      {
        if( i > 0 ) cout << ", ";
        cout << std::scientific << std::setprecision(8) << expOfLogCoeffUncerts[i];
      }
      cout << "}" << endl;
    }
  }
  
  if( efficiencyForm == kFunctialEfficienyForm && !eff.formula().empty() )
  {
    cout << "Efficiency Formula: \"" << eff.formula() << "\"" << endl;
  }
  
  if( efficiencyForm == kEnergyEfficiencyPairs && !energyEfficiencies.empty() )
  {
    cout << "Energy-Efficiency Pairs (" << energyEfficiencies.size() << " points):" << endl;
    for( size_t i = 0; i < std::min(size_t(10), energyEfficiencies.size()); ++i )
    {
      cout << "  {" << energyEfficiencies[i].energy << ", " 
           << std::scientific << std::setprecision(6) << energyEfficiencies[i].efficiency << "}";
      if( i + 1 < std::min(size_t(10), energyEfficiencies.size()) ) cout << ",";
      cout << endl;
    }
    if( energyEfficiencies.size() > 10 )
      cout << "  ... (" << (energyEfficiencies.size() - 10) << " more points)" << endl;
    
    
    const int fcnOrder = 6;
    std::vector<float> fit_pars, fit_pars_incert;
    std::vector<MakeDrfFit::DetEffDataPoint> eff_points;
    for( const EnergyEfficiencyPair &eff : energyEfficiencies )
    {
      if( eff.energy < 45 || eff.energy > 3000 )
        continue;
      
      MakeDrfFit::DetEffDataPoint p;
      p.energy = eff.energy / 1000.0;
      p.efficiency = eff.efficiency;
      p.efficiency_uncert = 0.01*eff.efficiency;
      eff_points.push_back( p );
    }
    const double chi2 = MakeDrfFit::performEfficiencyFit( eff_points, fcnOrder, fit_pars, fit_pars_incert );
    
    cout << "ExpOfLogPowerSeries (chi2/dof=" << chi2 << "/" << (eff_points.size() - fcnOrder) << ") equivalent Coefficients: {";
    for( size_t i = 0; i < fit_pars.size(); ++i )
    {
      if( i > 0 ) cout << ", ";
      cout << std::scientific << std::setprecision(8) << fit_pars[i];
    }
    cout << "}" << endl;
    
    cout << "\n\nComparison to original:" << endl;
    double max_error = 0.0, min_error = 100000, average_error = 0.0, num_points = 0;
    for( const EnergyEfficiencyPair &eff : energyEfficiencies )
    {
      const double fit_eff = expOfLogPowerSeriesEfficiency( 0.001*eff.energy, fit_pars);
      const double percent_error = (100.0*fabs(eff.efficiency - fit_eff)/eff.efficiency);
      if( eff.energy >= 49 && eff.energy < 2650.0 )
      {
        num_points += 1;
        max_error = std::max( max_error, percent_error );
        min_error = std::min( min_error, percent_error );
        average_error += percent_error;
      }
      
      cout << "\tEnergy: " << std::fixed << eff.energy << " keV, OrigEff: " << std::scientific << eff.efficiency
      << ", FitEff: " << fit_eff
      << ", error: " << std::fixed << percent_error << "%" << endl;
    }
    average_error /= num_points;
    cout << "Between 50 and 2600 keV, average error is " << average_error << "%, with max error " << max_error << "%" << endl;
    cout << "----" << endl;
  }
  
  // Resolution (FWHM) information
  if( hasResolutionInfo() )
  {
    cout << "\n--- RESOLUTION (FWHM) ---" << endl;
    cout << "Resolution Function Type: ";
    switch( m_resolutionForm )
    {
      case kGadrasResolutionFcn: cout << "GadrasResolutionFcn"; break;
      case kSqrtPolynomial: cout << "SqrtPolynomial"; break;
      case kSqrtEnergyPlusInverse: cout << "SqrtEnergyPlusInverse"; break;
      default: cout << "Unknown(" << static_cast<int>(m_resolutionForm) << ")"; break;
    }
    cout << endl;
    
    if( !m_resolutionCoeffs.empty() )
    {
      cout << "Resolution Coefficients: {";
      for( size_t i = 0; i < m_resolutionCoeffs.size(); ++i )
      {
        if( i > 0 ) cout << ", ";
        cout << std::scientific << std::setprecision(8) << m_resolutionCoeffs[i];
      }
      cout << "}" << endl;
      
      if( !m_resolutionUncerts.empty() )
      {
        cout << "Resolution Uncertainties: {";
        for( size_t i = 0; i < m_resolutionUncerts.size(); ++i )
        {
          if( i > 0 ) cout << ", ";
          cout << std::scientific << std::setprecision(8) << m_resolutionUncerts[i];
        }
        cout << "}" << endl;
      }
    }
  }
  else
  {
    cout << "\n--- RESOLUTION (FWHM) ---" << endl;
    cout << "No resolution information available" << endl;
  }
  
  cout << "\n--- EXAMPLE CODE ---" << endl;
  cout << "// Create detector like this:" << endl;
  cout << "auto detector = std::make_shared<DetectorPeakResponse>(\"" << m_name << "\", \"" << m_description << "\");" << endl;
  
  if( efficiencyForm == kExpOfLogPowerSeries && !expOfLogCoeffs.empty() )
  {
    cout << "std::vector<float> eff_coeffs = {";
    for( size_t i = 0; i < expOfLogCoeffs.size(); ++i )
    {
      if( i > 0 ) cout << ", ";
      cout << expOfLogCoeffs[i] << "f";
    }
    cout << "};" << endl;
    cout << "detector->fromExpOfLogPowerSeries(eff_coeffs, {}, 0.0f, "
         << m_detectorDiameter << "f, " << efficiencyEnergyUnits << "f, 0.0f, 0.0f, "
         << "DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic);" << endl;
  }
  
  if( hasResolutionInfo() && !m_resolutionCoeffs.empty() )
  {
    cout << "std::vector<float> res_coeffs = {";
    for( size_t i = 0; i < m_resolutionCoeffs.size(); ++i )
    {
      if( i > 0 ) cout << ", ";
      cout << m_resolutionCoeffs[i] << "f";
    }
    cout << "};" << endl;
    cout << "detector->setResolutionFunctionCoeffs(res_coeffs, DetectorPeakResponse::";
    switch( m_resolutionForm )
    {
      case kGadrasResolutionFcn: cout << "kGadrasResolutionFcn"; break;
      case kSqrtPolynomial: cout << "kSqrtPolynomial"; break;
      case kSqrtEnergyPlusInverse: cout << "kSqrtEnergyPlusInverse"; break;
      default: cout << "kGadrasResolutionFcn"; break;
    }
    cout << ");" << endl;
  }
  
  cout << "=================================================" << endl << endl;
}



std::shared_ptr<const DetectorPeakResponse> DetectorPeakResponse::getGenericHPGeDetector()
{
  static std::shared_ptr<const DetectorPeakResponse> s_detector;
  
  std::lock_guard<std::mutex> lock( s_generic_det_mutex );
  
  if( !s_detector )
  {
    auto detector = std::make_shared<DetectorPeakResponse>( "Generic HPGe", "" );
    
    // Eff coefficients from "ORTEC Detective-X_LANL_100cm (59%)"
    std::vector<float> eff_coeffs = {-1.58287716e+00, -7.39438057e-01, 3.77921872e-02, -4.59978022e-02, -4.18332592e-02};
    detector->fromExpOfLogPowerSeries( eff_coeffs, {}, 0.0f, 6.50*PhysicalUnits::cm, PhysicalUnits::MeV,
                                            55.0f, 3000.0f, EffGeometryType::FarFieldIntrinsic );
    
    // Use FWHM from the generic 40% HPGe GADRAS detector included with InterSpec
    std::vector<float> res_coeffs = {1.54999995e+00, 2.50000000e-01, 3.49999994e-01};
    
    detector->setFwhmCoefficients( res_coeffs, kGadrasResolutionFcn );
    detector->setDrfSource( DrfSource::UnknownDrfSource );
    
    s_detector = std::const_pointer_cast<const DetectorPeakResponse>( detector );
  }//if( !s_detector )
  
  return s_detector;
}


std::shared_ptr<const DetectorPeakResponse> DetectorPeakResponse::getGenericNaIDetector()
{
  static std::shared_ptr<const DetectorPeakResponse> s_detector;
  
  std::lock_guard<std::mutex> lock( s_generic_det_mutex );
  
  if( !s_detector )
  {
    // Prefer the characterized "IdentiFINDER-R500-NaI" DRF (valid + non-zero down to ~20 keV); fall
    // back to the hard-coded generic (valid only above ~45 keV) if common_drfs.tsv isn't available.
    std::shared_ptr<DetectorPeakResponse> detector = load_common_drf_by_name( "IdentiFINDER-R500-NaI" );
    if( !detector || !detector->isValid() )
    {
      detector = std::make_shared<DetectorPeakResponse>( "Generic NaI(Tl)", "12% Efficiency, 6.9% FWHM @661 keV" );
      // From "Canberra Inspector 1000 (12%)"
      vector<float> eff_coeffs = {-2.22847652e+00f, -1.89709997e+00f, -1.02779996e+00f, -4.63600010e-01f, -1.06799997e-01f};
      detector->fromExpOfLogPowerSeries(eff_coeffs, {}, 0.0f, 5.08*PhysicalUnits::cm, PhysicalUnits::MeV,
                                              45.0f, 3000.0f, DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic );
      // FWHM from "RadSeeker-NaI"
      std::vector<float> res_coeffs = {-8.18999958e+00, 6.94000006e+00, 5.64000010e-01};
      detector->setFwhmCoefficients( res_coeffs, kGadrasResolutionFcn );
    }
    detector->setDrfSource( DrfSource::UnknownDrfSource );

    s_detector = std::const_pointer_cast<const DetectorPeakResponse>( detector );
  }

  return s_detector;
}


std::shared_ptr<const DetectorPeakResponse> DetectorPeakResponse::getGenericLaBrDetector()
{
  static std::shared_ptr<const DetectorPeakResponse> s_detector;
  
  std::lock_guard<std::mutex> lock( s_generic_det_mutex );
  
  if( !s_detector )
  {
    // Prefer the characterized "Radseeker-LaBr3" DRF (valid down to ~25 keV); fall back to the
    // hard-coded generic (valid only above ~50 keV) if common_drfs.tsv isn't available.
    std::shared_ptr<DetectorPeakResponse> detector = load_common_drf_by_name( "Radseeker-LaBr3" );
    if( !detector || !detector->isValid() )
    {
      detector = std::make_shared<DetectorPeakResponse>( "Generic LaBr3(Ce)", "" );
      // Fit to GADRAS efficiency of Sam-Eagle-LaBr
      // Between 50 and 2600 keV, average error is 1.40918552%, with max error 3.70071643%
      std::vector<float> eff_coeffs = {-1.66245103e+00, -1.07331991e+00, 9.46287289e-02, 3.29341553e-02, -7.69617930e-02, -1.86134428e-02};
      detector->fromExpOfLogPowerSeries( eff_coeffs, {}, 0.0f, 3.70*PhysicalUnits::cm, PhysicalUnits::MeV,
                                              50.0f, 2650.0f, EffGeometryType::FarFieldIntrinsic );
      // From GADRAS Sam-Eagle-LaBr
      std::vector<float> res_coeffs = {7.0, 2.6e+00, 5.2e-01};
      detector->setFwhmCoefficients( res_coeffs, kGadrasResolutionFcn /* TODO: verify resolution function type */ );
    }
    detector->setDrfSource( DrfSource::UnknownDrfSource );

    s_detector = std::const_pointer_cast<const DetectorPeakResponse>( detector );
  }
  
  return s_detector;
}


std::shared_ptr<const DetectorPeakResponse> DetectorPeakResponse::getGenericCZTGeneralDetector()
{
  static std::shared_ptr<const DetectorPeakResponse> s_detector;
  
  std::lock_guard<std::mutex> lock( s_generic_det_mutex );
  
  if( !s_detector )
  {
    // Prefer the characterized "Kromek GR1" DRF (rel-eff + FWHM are valid down to ~20 keV); fall back
    // to the hard-coded generic (valid only above ~50 keV) if common_drfs.tsv isn't available.  The
    // TSV entry doesn't carry an energy range, so set it explicitly (the curves are valid 20-3000 keV).
    std::shared_ptr<DetectorPeakResponse> detector = load_common_drf_by_name( "Kromek GR1" );
    if( detector && detector->isValid()
        && ((detector->lowerEnergy() <= 0.0) || (detector->upperEnergy() <= 0.0)) )
      detector->setEnergyRange( 20.0, 3000.0 );

    if( !detector || !detector->isValid() )
    {
      detector = std::make_shared<DetectorPeakResponse>( "Generic CZT", "" );
      // Fit to the GADRAS efficiencies between 45 and 3000 of the Kromek GR1 detector included with InterSpec
      //Between 50 and 2600 keV, average error is 1.36569567%, with max error 4.19282222%
      std::vector<float> eff_coeffs = {-3.36118150e+00, -1.55648577e+00, 2.62750953e-01, -2.36228734e-01, -2.88489103e-01, -5.32837957e-02};
      detector->fromExpOfLogPowerSeries( eff_coeffs, {}, 0.0f, 1.07*PhysicalUnits::cm, PhysicalUnits::MeV,
                                              50.0f, 2650.0f, EffGeometryType::FarFieldIntrinsic );
      // FWHM from "Kromek GR1"
      std::vector<float> res_coeffs = {8.94999981e+00f, 2.39000010e+00f, 3.44000012e-01f};
      detector->setFwhmCoefficients( res_coeffs, kGadrasResolutionFcn );
    }
    detector->setDrfSource( DrfSource::UnknownDrfSource );

    s_detector = std::const_pointer_cast<const DetectorPeakResponse>( detector );
  }
  
  return s_detector;
}


std::shared_ptr<const DetectorPeakResponse> DetectorPeakResponse::getGenericCZTGoodDetector()
{
  static std::shared_ptr<const DetectorPeakResponse> s_detector;
  
  std::lock_guard<std::mutex> lock( s_generic_det_mutex );
  
  if( !s_detector )
  {
    auto detector = std::make_shared<DetectorPeakResponse>( "Generic CZT High-Quality", "" );
    
    // A fit to a GADRAS eff points for a M400
    // Between 50 and 2600 keV, average error is 1.50666823%, with max error 3.77653729%
    vector<float> eff_coeffs = {-3.35549235e+00, -1.39031291e+00, 2.49679491e-01, -2.98282117e-01, -2.85447180e-01, -4.70053926e-02};
    detector->fromExpOfLogPowerSeries( eff_coeffs, {}, 0.0f, 2.20*PhysicalUnits::cm, PhysicalUnits::MeV,
                                            50.0f, 2650.0f, EffGeometryType::FarFieldIntrinsic );
    // From M400 CZT
    vector<float> res_coeffs = {2.7, 0.699, 0.753};
    
    detector->setFwhmCoefficients( res_coeffs, kGadrasResolutionFcn /* TODO: verify resolution function type */ );
    detector->setDrfSource( DrfSource::DefaultGadrasDrf );
    
    s_detector = std::const_pointer_cast<const DetectorPeakResponse>( detector );
  }
  
  return s_detector;
}


const std::string &DetectorPeakResponse::efficiencyFormula() const
{
  return m_efficiency->formula();
}

const std::string &DetectorPeakResponse::name() const
{
  return m_name;
}

const std::string &DetectorPeakResponse::description() const
{
  return m_description;
}

void DetectorPeakResponse::setName( const std::string &name )
{
  m_name = name;
  computeHash();
}

void DetectorPeakResponse::setDescription( const std::string &descrip )
{
  m_description = descrip;
  computeHash();
}


void DetectorPeakResponse::setDetectorDiameter( const float diameter )
{
  if( isFixedGeometry() )
  {
    if( diameter > 0.0f )
      throw runtime_error( "You cant set detector diameter for fixed-geometry detector efficiency" );
    return;
  }
  
  if( (diameter <= 0.0f) || IsInf(diameter) || IsNan(diameter) )
    throw runtime_error( "Detector diameter must be greater than zero" );
  
  m_detectorDiameter = diameter;
  computeHash();
}


void DetectorPeakResponse::restateReferenceDisk( const double diameter, const double setback )
{
  const bool absolute = (m_geomType == EffGeometryType::FarFieldAbsolute);
  if( (m_geomType != EffGeometryType::FarFieldIntrinsic) && !absolute )
    throw runtime_error( "restateReferenceDisk: a fixed-geometry efficiency has no reference disk." );

  if( !m_efficiency || !m_efficiency->isValid() )
    throw runtime_error( "restateReferenceDisk: no efficiency curve to re-quote." );

  if( !(m_detectorDiameter > 0.0f) )
    throw runtime_error( "restateReferenceDisk: the current diameter is not positive." );

  if( !(diameter > 0.0) || IsInf(diameter) || IsNan(diameter) )
    throw runtime_error( "restateReferenceDisk: the new diameter must be greater than zero." );

  if( (setback < 0.0) || IsInf(setback) || IsNan(setback) )
    throw runtime_error( "restateReferenceDisk: the setback must be non-negative." );

  // Per photon crossing the disk, so the curve scales inversely with its area: the far-field
  //  efficiency, curve x (pi r^2 / 4 pi d^2), is then the same number.
  const double ratio = static_cast<double>( m_detectorDiameter ) / diameter;
  const double factor = ratio * ratio;

  // The total-efficiency curve is intrinsic whatever the full-energy one is.  Kept as the measurement,
  //  an absolute curve gives an intrinsic that moves by Omega_old(D)/Omega_new(D)
  //  (#absoluteToIntrinsicMultiple), so the total moves by the same: both then stay exact at the
  //  measured distance D, and their ratio - the peak-to-total - at every distance.
  double total_factor = factor;
  if( absolute )
  {
    total_factor = 1.0;
    if( m_absoluteEfficiencyDistance >= 0.0 )
    {
      const double old_omega = fractionalSolidAngle( m_detectorDiameter, m_absoluteEfficiencyDistance + m_detectorSetback );
      const double new_omega = fractionalSolidAngle( diameter, m_absoluteEfficiencyDistance + setback );
      if( (old_omega > 0.0) && (new_omega > 0.0) )
        total_factor = old_omega / new_omega;
    }
  }//if( absolute )

  const auto requoted = []( const DetectorEfficiencyCurve &curve, const double factor ) -> shared_ptr<const DetectorEfficiencyCurve> {
    return make_shared<DetectorEfficiencyCurve>( curve.scaledByConstant( factor ) );
  };//requoted

  // Build both before assigning either, so a throw leaves this DRF as it was.  An absolute curve
  //  is the measurement itself - what it is divided by to give the intrinsic (#absoluteToIntrinsicMultiple)
  //  follows the new disk on its own, keeping the efficiency at the measured distance exact.
  const bool requote_fep = !absolute && (fabs(factor - 1.0) > 1.0e-12);
  const bool requote_total = m_totalEfficiency && m_totalEfficiency->isValid() && (fabs(total_factor - 1.0) > 1.0e-12);
  const shared_ptr<const DetectorEfficiencyCurve> fep = requote_fep ? requoted( *m_efficiency, factor ) : m_efficiency;
  const shared_ptr<const DetectorEfficiencyCurve> total
                                  = requote_total ? requoted( *m_totalEfficiency, total_factor ) : m_totalEfficiency;
  m_efficiency = fep;
  m_totalEfficiency = total;

  m_detectorDiameter = static_cast<float>( diameter );
  m_detectorSetback = setback;
  computeHash();
}//restateReferenceDisk(...)


void DetectorPeakResponse::setAbsoluteEfficiencyDistance( const double distance )
{
  if( m_geomType != DetectorPeakResponse::EffGeometryType::FarFieldAbsolute )
  {
    if( distance > 0.0f )
      throw runtime_error( "You cant set abs det distance for non-FarFieldAbsolute detector" );
    return;
  }
  
  if( (distance <= 0.0f) || IsInf(distance) || IsNan(distance) )
    throw runtime_error( "Absolute Efficiency distance must not be negative" );
  
  m_absoluteEfficiencyDistance = distance;
  computeHash();
}//void setAbsoluteEfficiencyDistance( const double distance );

void DetectorPeakResponse::fitResolution( DetectorPeakResponse::PeakInput_t peaks,
                    const std::shared_ptr<const Measurement> meas,
                    const DetectorPeakResponse::ResolutionFnctForm fnctnlForm )
{
  if( !peaks )
    throw runtime_error( "DetectorPeakResponse::fitResolution(...): invalid input" );
  
  int sqrtEqnOrder = static_cast<int>(peaks->size()) / 2;
  if( sqrtEqnOrder > 6 )
    sqrtEqnOrder = 6;
  else if( peaks->size() < 3 )
    sqrtEqnOrder = static_cast<int>( peaks->size() );
  
  
  vector<float> coefficients = m_resolutionCoeffs, uncerts;
  MakeDrfFit::performResolutionFit( peaks, fnctnlForm, sqrtEqnOrder, coefficients, uncerts );
  peaks = MakeDrfFit::removeOutlyingWidthPeaks( peaks, fnctnlForm, coefficients );
  MakeDrfFit::performResolutionFit( peaks, fnctnlForm, sqrtEqnOrder, coefficients, uncerts );
  
  m_resolutionCoeffs = coefficients;
  m_resolutionUncerts = (uncerts.size() == coefficients.size()) ? uncerts : vector<float>{};
  m_resolutionForm = fnctnlForm;
  
  computeHash();
}//void fitResolution(...)


std::string DetectorPeakResponse::toJSON() const
{
  // Use default energy range
  float minEnergy = 50.0f, maxEnergy = 3000.0f;
  
  // Try to get a better range from efficiency pairs if available
  if( m_efficiency->form() == kEnergyEfficiencyPairs && !m_efficiency->energyEfficiencies().empty() )
  {
    minEnergy = m_efficiency->energyEfficiencies()[0].energy;
    maxEnergy = m_efficiency->energyEfficiencies()[0].energy;
    for( const auto& pair : m_efficiency->energyEfficiencies() )
    {
      minEnergy = std::min(minEnergy, pair.energy);
      maxEnergy = std::max(maxEnergy, pair.energy);
    }

    // The range is in keV, whatever the units of the points are
    minEnergy *= m_efficiency->energyUnits();
    maxEnergy *= m_efficiency->energyUnits();
  }
  
  // Use detector range if available and reasonable
  if( upperEnergy() > (lowerEnergy() + 100.0) )
  {
    minEnergy = std::max(minEnergy, static_cast<float>(lowerEnergy()));
    maxEnergy = std::min(maxEnergy, static_cast<float>(upperEnergy()));
  }
  
  return toJSON(minEnergy, maxEnergy);
}//std::string DetectorPeakResponse::toJSON()


std::string DetectorPeakResponse::toJSON(float minEnergy, float maxEnergy) const
{
  if( !isValid() )
    return "null";
    
  std::stringstream json;
  json << "{";
  
  // Add common energy extent - the whole range the chart can zoom out to - and the part of it the
  //  chart opens on: the same range (the detectors stated valid range, when it has one), but no
  //  further than 8 MeV, above which a gamma-ray efficiency is rarely of interest.  A GADRAS
  //  Efficiency.csv, for example, is tabulated out to 100 MeV, which squeezed the whole useful curve
  //  into the left edge of the chart.
  const float max_initial_energy = 8000.0f;
  const float initial_max = (minEnergy < max_initial_energy) ? std::min( maxEnergy, max_initial_energy )
                                                             : maxEnergy;
  json << "\"extent\":[" << minEnergy << "," << maxEnergy << "]";
  json << ",\"initialRange\":[" << minEnergy << "," << initial_max << "]";
  
  // Add efficiency data.
  //
  // What the client is to end up with is the INTRINSIC efficiency (per gamma striking the face):
  //  that is what the chart plots, and what the `validation` block below asserts.  The stored curve
  //  of a `FarFieldAbsolute` DRF is instead ABSOLUTE efficiency at its reference distance, so it is
  //  sent verbatim together with the `absToIntrinsic` factor below, and the client applies the very
  //  same product `farFieldIntrinsicEfficiency()` does.  (Sending a curve the client would have to
  //  re-interpolate is what made this wrong before: first the factor was left off entirely, which
  //  drew the curve low by the solid angle - a factor of hundreds - and then resampling it could
  //  not reproduce the stored curve's own interpolation to better than a percent.)
  const bool sample_intrinsic = (m_efficiency->form() == kFunctialEfficienyForm);

  json << ",\"efficiency\":";
  if( sample_intrinsic )
  {
    // A formula has no client-side equivalent, so it is sampled - already intrinsic, and log-spaced
    //  because a detector efficiency bends hardest at the low-energy end.
    const int n_sample = 200;
    const bool log_space = (minEnergy > 1.0f) && (maxEnergy > minEnergy);

    json << "{\"form\":\"kEnergyEfficiencyPairs\",\"energyUnits\":1,\"pairs\":[";
    bool first = true;
    for( int i = 0; i < n_sample; ++i )
    {
      const double frac = double(i) / (n_sample - 1);
      const float energy = log_space
              ? static_cast<float>( minEnergy * std::pow( double(maxEnergy)/minEnergy, frac ) )
              : static_cast<float>( minEnergy + frac*(maxEnergy - minEnergy) );
      const float efficiency = static_cast<float>( farFieldIntrinsicEfficiency( energy ) );
      
      // Skip invalid efficiency values
      if( IsNan(efficiency) || IsInf(efficiency) || efficiency < 0.0f )
        continue;
        
      if( !first )
        json << ",";
      first = false;
      json << "{\"energy\":" << energy << ",\"efficiency\":" << efficiency << "}";
    }
    json << "]}";
  }
  else if( m_efficiency->form() == kEnergyEfficiencyPairs )
  {
    json << "{\"form\":\"kEnergyEfficiencyPairs\",\"energyUnits\":" << m_efficiency->energyUnits() << ",\"pairs\":[";
    for( size_t i = 0; i < m_efficiency->energyEfficiencies().size(); ++i )
    {
      if( i > 0 )
        json << ",";
      json << "{\"energy\":" << m_efficiency->energyEfficiencies()[i].energy << ",\"efficiency\":" << m_efficiency->energyEfficiencies()[i].efficiency << "}";
    }
    json << "]}";
  }
  else if( m_efficiency->form() == kExpOfLogPowerSeries )
  {
    json << "{\"form\":\"kExpOfLogPowerSeries\",\"energyUnits\":" << m_efficiency->energyUnits() << ",\"coefficients\":[";
    // The terms largely cancel, most of all in keV, so the coefficients must be exact
    const std::streamsize prev_precision = json.precision( std::numeric_limits<float>::max_digits10 );
    for( size_t i = 0; i < m_efficiency->expOfLogPowerSeriesCoeffs().size(); ++i )
    {
      if( i > 0 )
        json << ",";
      json << m_efficiency->expOfLogPowerSeriesCoeffs()[i];
    }
    json.precision( prev_precision );
    json << "]}";
  }
  else
  {
    json << "null";
  }

  // The stored curve is one element's (see #efficiencyMultiple); the sampled formula above already
  //  has the multiple in it (via farFieldIntrinsicEfficiency), the stored forms need it applied.
  const double eff_multiple = efficiencyMultiple();
  if( !sample_intrinsic && (eff_multiple != 1.0) && (eff_multiple > 0.0) && std::isfinite(eff_multiple) )
    json << ",\"efficiencyMultiple\":" << eff_multiple;
  
  // Add FWHM data if available
  json << ",\"fwhm\":";
  if( hasResolutionInfo() )
  {
    json << "{\"form\":\"";
    switch( m_resolutionForm )
    {
      case kGadrasResolutionFcn:
        json << "kGadrasResolutionFcn";
        break;
      case kSqrtEnergyPlusInverse:
        json << "kSqrtEnergyPlusInverse";
        break;
      case kConstantPlusSqrtEnergy:
        json << "kConstantPlusSqrtEnergy";
        break;
      case kSqrtPolynomial:
        json << "kSqrtPolynomial";
        break;
      case kNumResolutionFnctForm:
        json << "unknown";
        break;
    }
    json << "\",\"coefficients\":[";
    for( size_t i = 0; i < m_resolutionCoeffs.size(); ++i )
    {
      if( i > 0 )
        json << ",";
      json << m_resolutionCoeffs[i];
    }
    json << "]}";
  }
  else
  {
    json << "null";
  }

  // The fractional efficiency uncertainty envelope, ready for chart error-band rendering.
  //
  //  This asks #efficiencyFracCovariance - the same call the activity/shielding fit uses - rather
  //  than reading the uncertainty store, so the band drawn is the uncertainty actually propagated:
  //  it follows an attached response, and for an equation curve it follows the coefficient
  //  covariance.  `model_part` splits out the part that is an ad hoc model envelope
  //  (`ceelo::model_sigma`: regime floor, transfer envelope, ...) rather than something the
  //  detector's own data supports, so the chart can draw the two separately - "data" is
  //  sqrt(total^2 - model^2).
  //
  //  Sampled one energy at a time with #intrinsicEfficiencyEval rather than by asking for a
  //  covariance over all of them: the band only needs the diagonal, and the covariance would compute
  //  (and throw away) every off-diagonal - for a collimated response that is a ray sweep per pair.
  //  The contract that makes this identical is documented on #efficiencyFracCovariance: with a
  //  response attached its diagonal IS that evaluation's (sigma/value)^2, at the same far-field
  //  on-axis position.
  if( efficiencyUncert() || m_ceeloResponse )
  {
    // Log-spaced, like the formula curve above: the uncertainty changes fastest at low energy, and
    //  the chart usually shows only the bottom of a wide extent (see "initialRange").
    const size_t num_points = 64;
    const bool log_space = (minEnergy > 1.0f) && (maxEnergy > minEnergy);
    vector<double> energies( num_points ), frac( num_points, 0.0 ), model_frac( num_points, 0.0 );

    bool any_uncert = false;
    for( size_t i = 0; i < num_points; ++i )
    {
      const double f = double(i) / (num_points - 1.0);
      energies[i] = log_space ? minEnergy * std::pow( double(maxEnergy)/minEnergy, f )
                              : minEnergy + f * (maxEnergy - minEnergy);

      try
      {
        const EffEval eval = intrinsicEfficiencyEval( static_cast<float>(energies[i]) );
        if( (eval.value > 0.0) && !IsNan(eval.sigma) && !IsInf(eval.sigma) )
        {
          // A non-finite here would be written into the chart's JSON as `inf`, which is not valid
          //  JSON - and a parse error there takes the whole chart down, not just the band.
          frac[i] = std::max( 0.0, eval.sigma / eval.value );
          model_frac[i] = std::min( frac[i], std::max( 0.0, eval.sigmaModel / eval.value ) );
          if( IsNan(frac[i]) || IsInf(frac[i]) )
            frac[i] = model_frac[i] = 0.0;
          if( IsNan(model_frac[i]) || IsInf(model_frac[i]) )
            model_frac[i] = 0.0;
          any_uncert = (any_uncert || (frac[i] > 0.0));
        }
      }catch( std::exception & )
      {
        //energy outside what this DRF can answer; leave the sample at zero
      }
    }//for( size_t i = 0; i < num_points; ++i )

    if( any_uncert )
    {
      // Whether the "data-derived" part is a measurement of this detector or a default standing in
      //  for one - the same question, and the same answer, as DrfModifyCalc::uncertSummary's
      //  `dataIsAssumed`, which the Detector Select chip and the Modify tool word.  `any_data` keeps
      //  the two in step where there is no data-derived part at all to characterize.
      bool any_data = false;
      for( size_t i = 0; i < num_points; ++i )
        any_data = (any_data || (frac[i] > model_frac[i]));

      const bool data_is_assumed = (any_data && !statesOwnEfficiencyUncert());

      json << ",\"effUncertFrac\":{\"dataIsAssumed\":" << (data_is_assumed ? "true" : "false")
           << ",\"energies\":[";
      for( size_t i = 0; i < num_points; ++i )
        json << (i ? "," : "") << energies[i];
      json << "],\"fracUncerts\":[";
      for( size_t i = 0; i < num_points; ++i )
        json << (i ? "," : "") << frac[i];
      json << "],\"modelFracUncerts\":[";
      for( size_t i = 0; i < num_points; ++i )
        json << (i ? "," : "") << model_frac[i];
      json << "]}";
    }//if( any_uncert )
  }//if( this DRF could report an uncertainty at all )

  // Add the total efficiency curve, if defined - sampled the same way.
  if( m_totalEfficiency && m_totalEfficiency->isValid() )
  {
    json << ",\"totalEfficiency\":{\"pairs\":[";
    bool first = true;
    for( int i = 0; i < 100; ++i )
    {
      const float energy = minEnergy + (float(i)/99.0f) * (maxEnergy - minEnergy);

      float eff = 0.0f;
      try
      {
        eff = totalIntrinsicEfficiency( energy );
      }catch( std::exception & )
      {
        continue;
      }

      if( IsNan(eff) || IsInf(eff) || (eff < 0.0f) )
        continue;

      json << (first ? "" : ",") << "{\"energy\":" << energy << ",\"efficiency\":" << eff << "}";
      first = false;
    }//for( int i = 0; i < 100; ++i )
    json << "]}";
  }//if( m_totalEfficiency )

  // NOTE: this block must stay OUTSIDE the PERFORM_DEVELOPER_CHECKS guard below - the chart needs
  //  it in every build.  (It survived being on the wrong side of that guard only because
  //  InterSpec_config.h.in uses `#cmakedefine01`, so the macro is always *defined*, as 0 or 1, and
  //  `#ifdef` is always true.  Normalizing that one `#ifdef` to this file's usual
  //  `#if( PERFORM_DEVELOPER_CHECKS )` would have silently dropped the factors and drawn every
  //  absolute-geometry curve low by the solid angle - 175x at a 25 cm characterization distance.)
  //
  // The absolute-to-intrinsic conversion for a verbatim `FarFieldAbsolute` curve: `1/solid-angle
  //  fraction`, times the air-attenuation correction when that is enabled (which is what makes it
  //  energy dependent).  Sampled log-spaced and interpolated on the client, which is accurate
  //  because the factor itself is smooth and slowly varying - unlike the efficiency curve.
  if( !sample_intrinsic && (m_geomType == EffGeometryType::FarFieldAbsolute) )
  {
    const int n_factor = 200;
    const bool log_space = (minEnergy > 1.0f) && (maxEnergy > minEnergy);

    json << ",\"absToIntrinsic\":{\"energies\":[";
    std::stringstream factors;
    for( int i = 0; i < n_factor; ++i )
    {
      const double frac = double(i) / (n_factor - 1);
      const float energy = log_space
              ? static_cast<float>( minEnergy * std::pow( double(maxEnergy)/minEnergy, frac ) )
              : static_cast<float>( minEnergy + frac*(maxEnergy - minEnergy) );
      if( i )
      {
        json << ",";
        factors << ",";
      }
      json << energy;
      factors << absoluteToIntrinsicMultiple( energy );
    }
    json << "],\"factors\":[" << factors.str() << "]}";
  }//if( a verbatim absolute curve )

#if( PERFORM_DEVELOPER_CHECKS )

  // Add validation data for JavaScript testing - DetectorPeakResponseJS re-evaluates these on the
  //  client and asserts it gets the same answers.  `#if`, not `#ifdef`: InterSpec_config.h.in uses
  //  `#cmakedefine01`, so the macro is always defined (as 0 or 1).
  json << ",\"validation\":{";
  json << "\"energies\":[";
  
  // Test energies in keV: some common gamma energies
  const std::vector<float> testEnergies = {59.5f, 122.0f, 356.0f, 511.0f, 661.7f, 1173.2f, 1332.5f, 2614.5f};
  
  for( size_t i = 0; i < testEnergies.size(); ++i )
  {
    if( i > 0 )
      json << ",";
    json << testEnergies[i];
  }
  json << "],\"efficiencies\":[";
  
  // Calculate efficiency values in C++
  for( size_t i = 0; i < testEnergies.size(); ++i )
  {
    if( i > 0 )
      json << ",";
    
    if( m_efficiency->form() == kFunctialEfficienyForm || 
        m_efficiency->form() == kEnergyEfficiencyPairs || 
        m_efficiency->form() == kExpOfLogPowerSeries )
    {
      const double efficiency = farFieldIntrinsicEfficiency( testEnergies[i] );
      if( IsNan(efficiency) || IsInf(efficiency) || efficiency < 0.0 )
        json << "null";
      else
        json << efficiency;
    }
    else
    {
      json << "null";
    }
  }
  json << "],\"fwhms\":[";
  
  // Calculate FWHM values in C++
  for( size_t i = 0; i < testEnergies.size(); ++i )
  {
    if( i > 0 )
      json << ",";
    
    if( hasResolutionInfo() )
    {
      try
      {
        const double fwhm = peakResolutionFWHM( testEnergies[i] );
        if( IsNan(fwhm) || IsInf(fwhm) || fwhm < 0.0 || fwhm >= 9999.9 )
          json << "null";
        else
          json << fwhm;
      }
      catch( ... )
      {
        json << "null";
      }
    }
    else
    {
      json << "null";
    }
  }
  json << "]}";
#endif // PERFORM_DEVELOPER_CHECKS
  
  json << "}";
  return json.str();
}//std::string DetectorPeakResponse::toJSON(...)


std::string DetectorPeakResponse::responseAngleSeriesJSON( const double distance ) const
{
  // Only a Monte-Carlo / transfer parameterized response carries angular
  //  information; a legacy curve is angle-blind (nothing to draw).  The
  //  response answers on its own, so a DRF that has not had a legacy curve
  //  sampled from it yet (a geometry-only import mid-characterization) still
  //  gets its per-angle curves.
  if( !m_ceeloResponse )
    return "null";

  // Energy grid: log-spaced over the DRFs validated range (sensible default
  //  when it has none), matching how the flat efficiency curve is sampled.
  double e_lo = lowerEnergy(), e_hi = upperEnergy();
  if( (e_lo <= 0.0) || (e_hi <= (e_lo + 1.0)) )
  {
    e_lo = 50.0;
    e_hi = 3000.0;
  }
  e_lo = std::max( e_lo, 10.0 );

  // The chart's dashed far-field reference is the stored curve, which is quoted against the stated
  //  diameter - so the intrinsic view divides by that disk's solid angle, but with the crystal where
  //  the response actually puts it (its active face, which the stated setback need not match), so
  //  a near-field departure from the reference is the response's physics, not a bookkeeping offset.
  //  For a DRF whose curve was sampled from its response the two placements are the same.
  const double diam = detectorDiameter();
  const double dist = (distance > 0.0) ? distance : (25.0 * PhysicalUnits::cm);
  const double on_axis_frac = (diam > 0.0)
                        ? fractionalSolidAngle( diam, dist + modeledCrystalSetback() )
                        : 0.0;

  // Largest angle the response's angular model actually resolves (the grazing
  //  edge of the eta table), rather than a hard 90 degrees which is edge-on
  //  and only reached by extrapolation/clamping.
  double max_deg = 85.0;
  const std::vector<double> &cts = m_ceeloResponse->eta_fep.cos_thetas;
  if( !cts.empty() )
  {
    const double ct = std::min( 1.0, std::max( -1.0, cts.front() ) );  //ascending: front = smallest
    max_deg = std::acos( ct ) * (180.0 / M_PI);
  }

  const std::vector<double> angles_deg{ 0.0, 22.5, 45.0, max_deg };
  const int n_energy = 80;

  std::stringstream json;
  json << "{\"distanceCm\":" << (dist / PhysicalUnits::cm)
       << ",\"detectorDiameter\":" << (diam / PhysicalUnits::cm)
       << ",\"onAxisSolidAngleFraction\":" << on_axis_frac
       << ",\"minDistanceCm\":" << CeeLoUtils::faceDistanceFromCrystalOrigin(
                                      m_ceeloResponse->descriptor, m_ceeloResponse->provenance.min_distance_cm )
       << ",\"angles\":[";

  for( size_t a = 0; a < angles_deg.size(); ++a )
  {
    if( a )
      json << ",";

    const double theta = angles_deg[a] * (M_PI / 180.0);

    // One traced ray set for this angle, reused by all `n_energy` queries below: tracing is most
    //  of a Monte-Carlo-backed query, and depends only on the position.
    const std::shared_ptr<const PositionedQuadrature> quad = apertureQuadrature( theta, 0.0, dist );

    // Track the most severe non-Ok flag over the curve, for a per-series cue.
    EffFlag worst = EffFlag::Ok;

    std::stringstream pairs;
    bool first_pair = true;
    for( int i = 0; i < n_energy; ++i )
    {
      const double energy = e_lo * std::pow( e_hi/e_lo, double(i)/(n_energy-1) );
      const EffEval eval = fepEfficiencyEval( static_cast<float>(energy), theta, 0.0, dist, quad );
      if( IsNan(eval.value) || IsInf(eval.value) || (eval.value < 0.0) )
        continue;

      if( static_cast<int>(eval.flag) > static_cast<int>(worst) )
        worst = eval.flag;

      const bool flagged = (eval.flag != EffFlag::Ok);
      if( !first_pair )
        pairs << ",";
      first_pair = false;
      pairs << "{\"energy\":" << energy << ",\"eff\":" << eval.value
            << ",\"sigma\":" << eval.sigma
            << ",\"flagged\":" << (flagged ? "true" : "false") << "}";
    }//for( energy grid )

    json << "{\"thetaDeg\":" << angles_deg[a]
         << ",\"worstFlag\":\"" << effFlagDescription( worst ) << "\""
         << ",\"pairs\":[" << pairs.str() << "]}";
  }//for( angle )

  json << "]}";
  return json.str();
}//std::string DetectorPeakResponse::responseAngleSeriesJSON(...)

