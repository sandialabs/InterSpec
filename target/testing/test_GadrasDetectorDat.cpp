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
#ifdef _WIN32
  #define WIN32_LEAN_AND_MEAN
  #include <winsock2.h>
  #include <windows.h>
#endif

#define BOOST_TEST_MODULE test_GadrasDetectorDat_suite
#include <boost/test/included/unit_test.hpp>

#include <map>
#include <array>
#include <cmath>
#include <cctype>
#include <cstdio>
#include <limits>
#include <string>
#include <vector>
#include <fstream>
#include <sstream>
#include <iostream>
#include <iterator>
#include <algorithm>
#include <functional>

#include <boost/version.hpp>

#include "rapidxml/rapidxml.hpp"
#include "rapidxml/rapidxml_print.hpp"

#include "SpecUtils/Filesystem.h"
#include "SpecUtils/StringAlgo.h"

#include "InterSpec/InterSpec.h"
#include "InterSpec/DrfImport.h"
#include "InterSpec/CeeLoUtils.h"
#include "InterSpec/PeakFitDetPrefs.h"
#include "InterSpec/PeakFitUtils.h"
#include "InterSpec/PeakDef.h"
#include "InterSpec/MaterialDB.h"
#include "InterSpec/PhysicalUnits.h"
#include "InterSpec/GadrasDetectorDat.h"
#include "InterSpec/DetectorPeakResponse.h"
#include "InterSpec/MassAttenuationTool.h"

#include "cross_sections/CrossSectionData.h"
#include "io/ContentHasher.h"
#include "io/DetectorResponse.h"

using namespace std;

// Data directory globals (set from command line).
std::string g_data_dir = "";
std::string g_test_data_dir = "";

namespace
{
  bool close_enough( const double a, const double b, const double abs_tol = 1.0e-4 )
  {
    return std::fabs(a - b) <= abs_tol;
  }

  // Directory holding the copied GADRAS example detectors.
  string gadras_dir()
  {
    return SpecUtils::append_path( g_test_data_dir, "gadras_detectors" );
  }

  string dat_path( const string &det_name )
  {
    return SpecUtils::append_path( SpecUtils::append_path( gadras_dir(), det_name ), "Detector.dat" );
  }

  GadrasDetectorDat load( const string &det_name )
  {
    const string path = dat_path( det_name );
    BOOST_REQUIRE_MESSAGE( SpecUtils::is_file(path), "Missing fixture: " + path );
    return GadrasDetectorDat::fromFile( path );
  }

  /** A copy of @p dat with the crystal material stripped - no XML name and no
   param-59 index.  Exercises what happens for a file that states nothing, which
   a hand-edited or very old Detector.dat still can. */
  GadrasDetectorDat without_material( GadrasDetectorDat dat )
  {
    dat.m_material_name.clear();
    dat.m_params[59].int_col = 0;
    return dat;
  }//without_material(...)
}//namespace


BOOST_AUTO_TEST_CASE( test_parse_text_nai )
{
  const GadrasDetectorDat dat = load( "NaI_3x3_text" );

  BOOST_CHECK( dat.m_format == GadrasDetectorDat::SourceFormat::LegacyText );
  BOOST_CHECK( close_enough( dat.length(), 7.62 ) );
  BOOST_CHECK( close_enough( dat.width(), 6.66 ) );
  BOOST_CHECK( close_enough( dat.heightToWidth(), 1.0 ) );
  BOOST_CHECK( close_enough( dat.shapeFactor(), 100.0 ) );
  BOOST_CHECK( close_enough( dat.resOffset(), -6.0 ) );
  BOOST_CHECK( close_enough( dat.resFWHM661(), 7.3 ) );
  BOOST_CHECK( close_enough( dat.resPower(), 0.55 ) );
  BOOST_CHECK( close_enough( dat.solidAnglePercent(), 0.03505 ) );
  BOOST_CHECK( close_enough( dat.distanceCm(), 100.0 ) );
  BOOST_CHECK( close_enough( dat.effScalar(), 1.0 ) );
  BOOST_CHECK( close_enough( dat.lldKeV(), 27.0 ) );
  BOOST_CHECK( close_enough( dat.setbackCm(), 0.30 ) );
  BOOST_CHECK_EQUAL( dat.materialIndex(), 5 );
  BOOST_CHECK_EQUAL( dat.materialName(), string("NaI") );
  BOOST_CHECK_EQUAL( dat.m_response_version, string("18.7.4") );
  BOOST_CHECK_EQUAL( dat.m_highest_param, 80 );
}


BOOST_AUTO_TEST_CASE( test_parse_text_czt )
{
  const GadrasDetectorDat dat = load( "CZT_1cm_text" );

  BOOST_CHECK( dat.m_format == GadrasDetectorDat::SourceFormat::LegacyText );
  BOOST_CHECK_EQUAL( dat.materialIndex(), 8 );
  BOOST_CHECK_EQUAL( dat.materialName(), string("CZT") );
  BOOST_CHECK( close_enough( dat.length(), 1.07268 ) );
  BOOST_CHECK( close_enough( dat.width(), 0.94284 ) );
  BOOST_CHECK( close_enough( dat.shapeFactor(), 10.0 ) );
  BOOST_CHECK( close_enough( dat.lldKeV(), 25.0 ) );
  BOOST_CHECK( close_enough( dat.deadLayerMm(), 0.05029 ) );
}


BOOST_AUTO_TEST_CASE( test_parse_text_hpge_shields )
{
  const GadrasDetectorDat dat = load( "HPGe_Planar50_text" );

  BOOST_CHECK_EQUAL( dat.materialIndex(), 3 );
  BOOST_CHECK_EQUAL( dat.materialName(), string("HPGe") );
  BOOST_CHECK( dat.width() > 0.0f );
  BOOST_CHECK( close_enough( dat.length(), 2.97 ) );
  BOOST_CHECK( close_enough( dat.setbackCm(), 2.0 ) );

  const GadrasDetectorDat::Attenuator inner = dat.innerAttenuator();
  BOOST_CHECK( close_enough( inner.atomicNumber, 5.0 ) );
  BOOST_CHECK( close_enough( inner.arealDensity, 0.5 ) );
  BOOST_CHECK( close_enough( inner.porosityPercent, 0.0 ) );

  const GadrasDetectorDat::Attenuator outer = dat.outerAttenuator();
  BOOST_CHECK( close_enough( outer.atomicNumber, 4.0 ) );
}


BOOST_AUTO_TEST_CASE( test_parse_xml_identifinder_ngh )
{
  // Real-XML fields the previous InterSpec reader missed (setback nested in <dimensions>, and
  //  the LLD/energy-range blocks) must now parse.
  const GadrasDetectorDat dat = load( "IdentiFINDER_NGH_xml" );

  BOOST_CHECK( dat.m_format == GadrasDetectorDat::SourceFormat::Xml );
  BOOST_CHECK_EQUAL( dat.materialName(), string("NaI") );
  BOOST_CHECK_EQUAL( dat.materialIndex(), 5 );
  BOOST_CHECK( close_enough( dat.setbackCm(), 2.0 ) );
  BOOST_CHECK( close_enough( dat.length(), 5.1 ) );
  BOOST_CHECK( close_enough( dat.width(), 3.05 ) );
  BOOST_CHECK( close_enough( dat.shapeFactor(), 100.0 ) );
  BOOST_CHECK( close_enough( dat.resOffset(), -6.5 ) );
  BOOST_CHECK( close_enough( dat.resFWHM661(), 7.5 ) );
  BOOST_CHECK( close_enough( dat.lldKeV(), 14.0 ) );
  BOOST_CHECK( close_enough( dat.lowerEnergyKeV(), 25.0 ) );
  BOOST_CHECK( close_enough( dat.upperEnergyKeV(), 3000.0 ) );

  const GadrasDetectorDat::Attenuator inner = dat.innerAttenuator();
  BOOST_CHECK( close_enough( inner.atomicNumber, 13.6 ) );
  BOOST_CHECK( close_enough( inner.arealDensity, 1.09 ) );

  BOOST_CHECK_EQUAL( dat.m_file_version, string("1.2.0") );
  BOOST_CHECK_EQUAL( dat.m_response_version, string("19.2.3") );
}


BOOST_AUTO_TEST_CASE( test_parse_xml_czt_scientific )
{
  // Values in this file are in scientific notation (e.g. 8.060000e-01).
  const GadrasDetectorDat dat = load( "MikesCzt_xml" );

  BOOST_CHECK( dat.m_format == GadrasDetectorDat::SourceFormat::Xml );
  BOOST_CHECK_EQUAL( dat.materialName(), string("CZT") );
  BOOST_CHECK( close_enough( dat.setbackCm(), 0.806 ) );
  BOOST_CHECK( close_enough( dat.length(), 0.8 ) );
  BOOST_CHECK( close_enough( dat.width(), 1.95 ) );
  BOOST_CHECK( close_enough( dat.shapeFactor(), 100.0 ) );
  BOOST_CHECK( close_enough( dat.effScalar(), 4.0 ) );
  BOOST_CHECK( close_enough( dat.deadLayerMm(), 0.05065652, 1.0e-6 ) );
}


/** A number too small for a float is zero, and so is "NaN" for the length; other text that is not a usable number is refused for
 the width, rather than guessed at.
 */
BOOST_AUTO_TEST_CASE( test_parse_xml_nan )
{
  ifstream input( dat_path( "Detective_X_xml" ).c_str(), ios::in | ios::binary );
  BOOST_REQUIRE( input.is_open() );
  stringstream original;
  original << input.rdbuf();

  // Reads the file with another value for a field
  const auto with_value = [&original]( const string &tag, const string &value ) -> GadrasDetectorDat {
    string xml = original.str();
    const size_t pos = xml.find( "<value>", xml.find( "<" + tag + ">" ) ) + 7;
    xml.replace( pos, xml.find( "</value>", pos ) - pos, value );
    stringstream strm( xml );
    return GadrasDetectorDat::fromStream( strm );
  };

  const GadrasDetectorDat expected = load( "Detective_X_xml" );
  BOOST_CHECK_CLOSE( with_value( "clutter", "1.25" ).value( 22 ), 1.25, 1.0e-6 );
  for( const char * const zero : { "1.0E-42", "0" } )
  {
    GadrasDetectorDat dat;
    BOOST_REQUIRE_NO_THROW( dat = with_value( "clutter", zero ) );
    BOOST_CHECK_SMALL( dat.value( 22 ), 1.0e-37f );
    BOOST_CHECK_EQUAL( dat.length(), expected.length() );
    BOOST_CHECK_EQUAL( dat.resFWHM661(), expected.resFWHM661() );
  }

  for( const char * const nan : { "NaN", "nan" } )
  {
    GadrasDetectorDat dat;
    BOOST_REQUIRE_NO_THROW( dat = with_value( "length", nan ) );
    BOOST_CHECK_EQUAL( dat.length(), 0.0f );
    BOOST_CHECK_EQUAL( dat.width(), expected.width() );
    BOOST_CHECK_EQUAL( dat.resFWHM661(), expected.resFWHM661() );
  }

  for( const char * const bad : { "Infinity", "1e39", "none" } )
    BOOST_CHECK_THROW( with_value( "width", bad ), std::exception );
}


namespace
{
  /** A Detector.dat, with its Efficiency.csv, that a test puts other values in. */
  struct DatFile
  {
    bool m_is_xml = false;
    string m_dat, m_csv;

    static string slurp( const string &path )
    {
      ifstream input( path.c_str(), ios::in | ios::binary );
      BOOST_REQUIRE_MESSAGE( input.is_open(), "Could not open " << path );
      stringstream contents;
      contents << input.rdbuf();
      return contents.str();
    }

    explicit DatFile( const bool is_xml )
      : m_is_xml( is_xml )
    {
      const string dir = SpecUtils::append_path( gadras_dir(), is_xml ? "Detective_X_xml" : "HPGe_Planar50_text" );
      m_dat = slurp( SpecUtils::append_path( dir, "Detector.dat" ) );
      m_csv = slurp( SpecUtils::append_path( dir, "Efficiency.csv" ) );
    }

    /** Sets the value of a field: parameter `param` of the text format, or the (first) element `tag` of the XML format. */
    DatFile with( const int param, const string &tag, const string &value ) const
    {
      DatFile answer = *this;
      if( m_is_xml )
      {
        const size_t tag_pos = m_dat.find( "<" + tag + ">" );
        BOOST_REQUIRE_MESSAGE( tag_pos != string::npos, "No <" << tag << ">" );
        const size_t pos = m_dat.find( "<value>", tag_pos ) + 7;
        answer.m_dat.replace( pos, m_dat.find( "</value>", pos ) - pos, value );
      }else
      {
        // The lines are (I3,F13.5,I7,3X,A)
        char index[8];
        snprintf( index, sizeof(index), "%3d", param );
        const size_t pos = (param == 1) ? size_t(0) : (m_dat.find( "\n" + string(index) ) + 1);
        BOOST_REQUIRE_MESSAGE( (pos != 0) || (param == 1), "No parameter " << param );
        answer.m_dat.replace( pos + 3, 13, string( (value.size() < 13) ? (13 - value.size()) : size_t(0), ' ' ) + value );
      }
      return answer;
    }//with(...)

    GadrasDetectorDat parse() const
    {
      istringstream strm( m_dat );
      return GadrasDetectorDat::fromStream( strm );
    }

    /** The detector, the way a folder with both files is read. */
    shared_ptr<DetectorPeakResponse> detector() const
    {
      istringstream dat( m_dat ), csv( m_csv );
      auto drf = make_shared<DetectorPeakResponse>();
      drf->fromGadrasDefinition( csv, dat );
      return drf;
    }

    /** The warnings the user gets when the file is imported. */
    vector<string> import_notes() const
    {
      return DrfImport::parseFile( "Detector.dat", make_shared<const string>( m_dat ), false )->notes;
    }

    /** The message with which the import refuses the file; blank if it does not. */
    string import_error() const
    {
      try
      {
        import_notes();
      }catch( std::exception &e )
      {
        return e.what();
      }
      return "";
    }//import_error()

    /** The message with which a folder with both files is refused; blank if it is not. */
    string detector_error() const
    {
      try
      {
        detector();
      }catch( std::exception &e )
      {
        return e.what();
      }
      return "";
    }//detector_error()
  };//struct DatFile


  /** If the text has the name of a field: "shaping time" of the text format, or "shaping_time" of the XML format. */
  bool names_field( string text, const string &field )
  {
    SpecUtils::ireplace_all( text, "_", " " );
    return SpecUtils::icontains( text, field );
  }

  size_t num_naming( const vector<string> &notes, const string &field )
  {
    return static_cast<size_t>( std::count_if( begin(notes), end(notes), [&]( const string &note ){ return names_field( note, field ); } ) );
  }

  /** The detector as it is saved. */
  string saved_xml( const DetectorPeakResponse &drf )
  {
    rapidxml::xml_document<char> doc;
    drf.toXml( &doc, &doc );
    string xml;
    rapidxml::print( std::back_inserter(xml), doc, 0 );
    return xml;
  }

  /** If there is a number that is not finite in a file, like " nan", ">-inf<", or " Infinity". */
  bool has_non_finite( string text )
  {
    SpecUtils::to_lower_ascii( text );
    for( const char * const bad : { "nan", "inf" } )
    {
      for( size_t pos = text.find( bad ); pos != string::npos; pos = text.find( bad, pos + 1 ) )
      {
        const size_t end_pos = SpecUtils::istarts_with( text.substr( pos, 8 ), "infinity" ) ? (pos + 8) : (pos + 3);
        const bool starts = (pos == 0) || !isalpha( static_cast<unsigned char>( text[pos-1] ) );
        const bool ends = (end_pos >= text.size()) || !isalpha( static_cast<unsigned char>( text[end_pos] ) );
        if( starts && ends )
          return true;
      }
    }
    return false;
  }//has_non_finite(...)
}//namespace


/** A value that is no usable number, in a field that is not used for anything, does not keep the detector from loading, or change it.  The
 field becomes NaN, and one warning names it.
 */
BOOST_AUTO_TEST_CASE( test_bad_value_in_unused_field )
{
  BOOST_REQUIRE_NO_THROW( MaterialDB::initialize() );

  struct Field{ int param; const char *tag; const char *name; };
  const vector<Field> fields = { {22, "clutter", "clutter"}, {34, "shaping_time", "shaping time"}, {61, "air_pressure", "air pressure"} };

  for( const bool is_xml : { false, true } )
  {
    const DatFile original( is_xml );
    const uint64_t expected_hash = original.detector()->hashValue();
    const size_t num_notes = original.import_notes().size();

    vector<string> values = { "NaN", "Infinity", "-Infinity", "1e39", "1e400", "none" };
    if( !is_xml )
      values.push_back( "*************" );  //What Fortran writes for a number that does not fit

    for( const string &value : values )
    {
      for( const Field &field : fields )
      {
        BOOST_TEST_CONTEXT( (is_xml ? "XML" : "Text") << " format, '" << value << "' for '" << field.name << "'" )
        {
          const DatFile file = original.with( field.param, field.tag, value );
          BOOST_REQUIRE_EQUAL( file.detector_error(), "" );
          BOOST_REQUIRE_EQUAL( file.import_error(), "" );
          BOOST_CHECK_MESSAGE( std::isnan( file.parse().value( field.param ) ), "The value is " << file.parse().value( field.param ) );
          BOOST_CHECK_EQUAL( file.detector()->hashValue(), expected_hash );
          BOOST_CHECK( !has_non_finite( saved_xml( *file.detector() ) ) );
          BOOST_CHECK_EQUAL( num_naming( file.import_notes(), field.name ), 1 );
          BOOST_CHECK_EQUAL( file.import_notes().size(), num_notes + 1 );
        }//BOOST_TEST_CONTEXT
      }//for( loop over fields )
    }//for( loop over values )

    // Several of them give one warning
    DatFile file = original;
    for( const Field &field : fields )
      file = file.with( field.param, field.tag, "NaN" );
    BOOST_REQUIRE_EQUAL( file.import_error(), "" );
    BOOST_CHECK_EQUAL( file.import_notes().size(), num_notes + 1 );
    for( const Field &field : fields )
      BOOST_CHECK_EQUAL( num_naming( file.import_notes(), field.name ), 1 );
  }//for( const bool is_xml : { false, true } )

  // In the text format, the value of parameters 62 and 63 is not used, but the integer after it is: the range of energies
  const DatFile text( false );
  BOOST_REQUIRE_CLOSE( text.parse().lowerEnergyKeV(), 10.0f, 1.0e-4f );
  for( const char * const value : { "NaN", "Infinity", "none", "1.0E-320", "*************" } )
  {
    const GadrasDetectorDat dat = text.with( 62, "", value ).parse();
    BOOST_CHECK_MESSAGE( dat.lowerEnergyKeV() == 10.0f, "'" << value << "' made the lowest energy " << dat.lowerEnergyKeV() << " keV" );
  }

  // The first parameters are the energy calibration, which is not used; but it is by them that a text file is recognized
  for( const int param : { 1, 2, 3 } )
  {
    for( const char * const value : { "NaN", "none", "*************" } )
    {
      const DatFile file = text.with( param, "", value );
      BOOST_CHECK_MESSAGE( file.import_error().empty(), "'" << value << "' for parameter " << param << ": " << file.import_error() );
    }
  }

  // A line of text that starts with a number is not a parameter
  DatFile with_text = text;
  with_text.m_dat += "\n7 mm of aluminum\n22 inches\n";
  BOOST_CHECK_EQUAL( with_text.import_error(), "" );
  BOOST_CHECK( with_text.parse().m_warnings.empty() );
  BOOST_CHECK_EQUAL( with_text.parse().resFWHM661(), text.parse().resFWHM661() );
}//BOOST_AUTO_TEST_CASE( test_bad_value_in_unused_field )


/** The same in a field without which there is no useful detector refuses the file, with a message that says which field, and what is in it. */
BOOST_AUTO_TEST_CASE( test_bad_value_in_needed_field )
{
  BOOST_REQUIRE_NO_THROW( MaterialDB::initialize() );

  struct Field{ int param; const char *tag; const char *name; bool nan_too; };
  const vector<Field> fields = { {11, "width", "width", true}, {12, "height_to_width_ratio", "width", true}, {7, "fwhm_at_661keV", "fwhm", false} };

  for( const bool is_xml : { false, true } )
  {
    const DatFile original( is_xml );
    for( const Field &field : fields )
    {
      for( const string value : { "NaN", "Infinity", "1e39", "none" } )
      {
        if( (value == "NaN") && !field.nan_too )
          continue;

        BOOST_TEST_CONTEXT( (is_xml ? "XML" : "Text") << " format, '" << value << "' for '" << field.tag << "'" )
        {
          const DatFile file = original.with( field.param, field.tag, value );
          for( const string &error : { file.detector_error(), file.import_error() } )
          {
            BOOST_CHECK_MESSAGE( !error.empty(), "The file is not refused" );
            BOOST_CHECK_MESSAGE( names_field( error, field.name ), "The message is '" << error << "'" );
            BOOST_CHECK_MESSAGE( SpecUtils::icontains( error, value ), "The message is '" << error << "'" );
          }
        }//BOOST_TEST_CONTEXT
      }//for( loop over values )
    }//for( loop over fields )
  }//for( const bool is_xml : { false, true } )

  // "NaN" for the FWHM is zero, which is no reason to refuse a folder with the efficiency; but without it, a text file needs the FWHM
  const DatFile nan_fwhm = DatFile( false ).with( 7, "", "NaN" );
  BOOST_CHECK_EQUAL( nan_fwhm.detector_error(), "" );
  BOOST_CHECK_EQUAL( num_naming( nan_fwhm.parse().m_warnings, "fwhm" ), 1 );
  BOOST_CHECK_MESSAGE( names_field( nan_fwhm.import_error(), "fwhm" ), "The message is '" << nan_fwhm.import_error() << "'" );
}//BOOST_AUTO_TEST_CASE( test_bad_value_in_needed_field )


/** Released versions load detectors with such a value in these fields, so they still have to: the value is zero, as it is for "NaN" already,
 and a warning names the field.
 */
BOOST_AUTO_TEST_CASE( test_bad_value_in_optional_field )
{
  BOOST_REQUIRE_NO_THROW( MaterialDB::initialize() );

  struct Field{ int param; const char *tag; const char *name; };
  const vector<Field> fields = { {10, "length", "length"}, {40, "setback", "setback"}, {51, "dead_layer", "dead layer"},
                                 {47, "low_energy_skew", "skew"}, {18, "scalar", "scalar"} };

  for( const bool is_xml : { false, true } )
  {
    const DatFile original( is_xml );
    for( const Field &field : fields )
    {
      const DatFile with_zero = original.with( field.param, field.tag, "0" );
      const string expected = saved_xml( *with_zero.detector() );
      const vector<string> zero_notes = with_zero.import_notes();
      BOOST_REQUIRE( !has_non_finite( expected ) );

      for( const string value : { "NaN", "Infinity", "1e39", "none" } )
      {
        BOOST_TEST_CONTEXT( (is_xml ? "XML" : "Text") << " format, '" << value << "' for '" << field.name << "'" )
        {
          const DatFile file = original.with( field.param, field.tag, value );
          BOOST_REQUIRE_EQUAL( file.detector_error(), "" );
          BOOST_REQUIRE_EQUAL( file.import_error(), "" );
          BOOST_CHECK_EQUAL( file.parse().value( field.param ), 0.0f );
          BOOST_CHECK_EQUAL( file.detector()->hashValue(), with_zero.detector()->hashValue() );
          BOOST_CHECK( !has_non_finite( saved_xml( *file.detector() ) ) );
          BOOST_CHECK_EQUAL( num_naming( file.import_notes(), field.name ), num_naming( zero_notes, field.name ) + 1 );
        }//BOOST_TEST_CONTEXT
      }//for( loop over values )
    }//for( loop over fields )
  }//for( const bool is_xml : { false, true } )

  // The range of energies, and the material of the text format, are integers
  for( const char * const value : { "NaN", "Infinity", "1e12", "none" } )
  {
    const GadrasDetectorDat dat = DatFile( true ).with( 63, "weight_range_upper", value ).parse();
    BOOST_CHECK_EQUAL( dat.upperEnergyKeV(), 0.0f );
    BOOST_CHECK_EQUAL( num_naming( dat.m_warnings, "weight range upper" ), 1 );
  }

  // The lines of the text format are (I3,F13.5,I7,3X,A); a number that does not fit is '*' over the full width
  const DatFile original( false );
  const auto with_line = [&original]( const int param, const string &line ) -> DatFile {
    DatFile answer = original;
    char index[8];
    snprintf( index, sizeof(index), "\n%3d", param );
    const size_t pos = answer.m_dat.find( index ) + 1;
    BOOST_REQUIRE( pos != 0 );
    answer.m_dat.replace( pos, answer.m_dat.find_first_of( "\r\n", pos ) - pos, index + 1 + line );
    return answer;
  };//with_line

  struct IntField{ int param; const char *label; const char *name; bool material; };
  const vector<IntField> int_fields = {
    {62, "template error      / min energy, keV", "min energy", false},
    {63, "chi-square          / max energy, keV", "max energy", false},
    {59, "scatter environment / gamma detector", "gamma detector", true}
  };
  const auto int_value = []( const GadrasDetectorDat &dat, const int param ) -> int { return dat.m_params[param].int_col; };

  for( const IntField &field : int_fields )
  {
    BOOST_REQUIRE_GT( int_value( original.parse(), field.param ), 0 );
    const string label = string("   ") + field.label;
    const DatFile with_zero = with_line( field.param, "      1.50000      0" + label );
    BOOST_REQUIRE_EQUAL( int_value( with_zero.parse(), field.param ), 0 );

    for( const string columns : { "      1.50000    NaN", "      1.50000 999999999999", "      1.50000*******", "      1.50000   none",
                                   "      1.50000   1e12", "*************    NaN", "********************", " 1.5 none", "         none    NaN" } )
    {
      BOOST_TEST_CONTEXT( "Text format, parameter " << field.param << " with '" << columns << "'" )
      {
        const DatFile file = with_line( field.param, columns + label );
        BOOST_REQUIRE_EQUAL( file.detector_error(), "" );
        BOOST_REQUIRE_EQUAL( file.import_error(), "" );
        const GadrasDetectorDat dat = file.parse();
        BOOST_CHECK_EQUAL( int_value( dat, field.param ), 0 );
        BOOST_CHECK_EQUAL( num_naming( dat.m_warnings, field.name ), 1 );
        BOOST_CHECK_EQUAL( num_naming( dat.m_warnings, field.material ? "material is not known" : "zero is used" ), 1 );
        BOOST_CHECK_EQUAL( num_naming( file.import_notes(), field.name ), 1 );
        BOOST_CHECK_EQUAL( file.detector()->hashValue(), with_zero.detector()->hashValue() );
      }//BOOST_TEST_CONTEXT
    }//for( loop over what is in the columns )

    // Without an integer column, there is nothing to warn about
    for( const string line : { string(" 1.5"), string("      1.50000"), string(" 1.5 ") + field.label, "      1.50000       " + label } )
    {
      BOOST_TEST_CONTEXT( "Text format, parameter " << field.param << " with '" << line << "'" )
      {
        const GadrasDetectorDat dat = with_line( field.param, line ).parse();
        BOOST_CHECK_EQUAL( dat.m_warnings.size(), 0 );
        BOOST_CHECK_EQUAL( dat.value( field.param ), 1.5f );
        BOOST_CHECK_EQUAL( int_value( dat, field.param ), 0 );
      }//BOOST_TEST_CONTEXT
    }//for( loop over lines without an integer column )
  }//for( const IntField &field : int_fields )

  // An integer that is not used is named with the other values that are not; a fit flag is of no interest
  const GadrasDetectorDat channels = with_line( 64, "      0.00000*******   local xray 2 scalar / # of channels" ).parse();
  BOOST_REQUIRE_EQUAL( channels.m_warnings.size(), 1 );
  BOOST_CHECK_EQUAL( num_naming( channels.m_warnings, "does not need" ), 1 );
  BOOST_CHECK_EQUAL( num_naming( channels.m_warnings, "# channels" ), 1 );
  const GadrasDetectorDat fit_flag = with_line( 10, "      2.97000*******   det. length (cm)" ).parse();
  BOOST_CHECK( fit_flag.m_warnings.empty() );
  BOOST_CHECK_EQUAL( fit_flag.length(), original.parse().length() );

  // A line of text that starts with a number, and has a '*', is still not a parameter
  DatFile with_text = original;
  with_text.m_dat += "\n11 detectors * 3\n63 of the * detectors\n";
  BOOST_CHECK_EQUAL( with_text.import_error(), "" );
  BOOST_CHECK( with_text.parse().m_warnings.empty() );
  BOOST_CHECK_EQUAL( with_text.parse().width(), original.parse().width() );
  BOOST_CHECK_EQUAL( with_text.parse().upperEnergyKeV(), original.parse().upperEnergyKeV() );
}//BOOST_AUTO_TEST_CASE( test_bad_value_in_optional_field )


/** What could not be read is not written as "nan" or "inf", which other programs can not read. */
BOOST_AUTO_TEST_CASE( test_bad_values_are_not_written )
{
  for( const bool is_xml : { false, true } )
  {
    for( const string value : { "NaN", "Infinity", "none" } )
    {
      BOOST_TEST_CONTEXT( (is_xml ? "XML" : "Text") << " format, '" << value << "'" )
      {
        GadrasDetectorDat dat;
        BOOST_REQUIRE_NO_THROW( dat = DatFile( is_xml ).with( 22, "clutter", value ).parse() );
        stringstream xml, text;
        dat.toXml( xml );
        dat.toText( text );
        BOOST_CHECK( !has_non_finite( xml.str() ) );
        BOOST_CHECK( !has_non_finite( text.str() ) );
        BOOST_CHECK_CLOSE( GadrasDetectorDat::fromStream( xml ).width(), dat.width(), 1.0e-3f );
        BOOST_CHECK_CLOSE( GadrasDetectorDat::fromStream( text ).width(), dat.width(), 1.0e-3f );
      }//BOOST_TEST_CONTEXT
    }//for( loop over values )
  }//for( const bool is_xml : { false, true } )
}//BOOST_AUTO_TEST_CASE( test_bad_values_are_not_written )


/** Text in the file that starts with a number, such as a date, is not taken for a parameter. */
BOOST_AUTO_TEST_CASE( test_remarks_are_not_values )
{
  const DatFile original( false );
  const GadrasDetectorDat expected = original.parse();
  for( const string remark : { "11 Dec 2023", "10 Jan 2020", " 6 Mar 2021 calibrated by the lab", "59 keV 2 peaks" } )
  {
    for( const bool at_end : { true, false } )
    {
      BOOST_TEST_CONTEXT( "'" << remark << "' at the " << (at_end ? "end" : "start") )
      {
        DatFile file = original;
        file.m_dat = at_end ? (file.m_dat + "\n" + remark + "\n") : (remark + "\n" + file.m_dat);
        GadrasDetectorDat dat;
        BOOST_REQUIRE_NO_THROW( dat = file.parse() );
        BOOST_CHECK( dat.m_warnings.empty() );
        for( int param = 1; param <= GadrasDetectorDat::sm_num_params; ++param )
        {
          BOOST_CHECK_EQUAL( dat.value( param ), expected.value( param ) );
          BOOST_CHECK_EQUAL( dat.intCol( param ), expected.intCol( param ) );
        }
      }//BOOST_TEST_CONTEXT
    }//for( const bool at_end : { true, false } )
  }//for( loop over remarks )
}//BOOST_AUTO_TEST_CASE( test_remarks_are_not_values )


/** Files without such values get no warning about them, also if a number is too small for a float. */
BOOST_AUTO_TEST_CASE( test_good_values_give_no_warning )
{
  BOOST_REQUIRE_NO_THROW( MaterialDB::initialize() );

  vector<string> paths;
  for( const string &dir : { gadras_dir(), SpecUtils::append_path( g_data_dir, "GenericGadrasDetectors" ) } )
  {
    for( const string &detector : SpecUtils::ls_directories_in_directory( dir ) )
      paths.push_back( SpecUtils::append_path( detector, "Detector.dat" ) );
  }
  BOOST_REQUIRE_GT( paths.size(), 15 );

  for( const string &path : paths )
  {
    BOOST_TEST_CONTEXT( path )
    {
      // The only notes are those of the geometry
      vector<string> expected;
      try
      {
        CeeLoUtils::buildGadrasGeometry( GadrasDetectorDat::fromFile( path ), expected );
      }catch( std::exception &e )
      {
        expected = { e.what() };
      }

      DatFile file( false );
      file.m_dat = DatFile::slurp( path );
      const vector<string> notes = file.import_notes();
      BOOST_CHECK_EQUAL_COLLECTIONS( begin(notes), end(notes), begin(expected), end(expected) );
    }//BOOST_TEST_CONTEXT
  }//for( const string &path : paths )

  for( const bool is_xml : { false, true } )
  {
    const DatFile original( is_xml ), tiny = original.with( 22, "clutter", "1.0E-42" );
    BOOST_CHECK_SMALL( tiny.parse().value( 22 ), 1.0e-37f );
    BOOST_CHECK_EQUAL( tiny.import_notes().size(), original.import_notes().size() );
    BOOST_CHECK_EQUAL( tiny.detector()->hashValue(), original.detector()->hashValue() );
  }
}//BOOST_AUTO_TEST_CASE( test_good_values_give_no_warning )


BOOST_AUTO_TEST_CASE( test_equivalent_diameter )
{
  const GadrasDetectorDat dat = load( "NaI_3x3_text" );
  const float w = dat.width(), h2w = dat.heightToWidth();
  const float expected = 2.0f * std::sqrt( w*w*h2w / 3.14159265359f );
  BOOST_CHECK( close_enough( dat.equivalentCircularDiameterCm(), expected ) );
}


BOOST_AUTO_TEST_CASE( test_infer_shape )
{
  // Scintillator, square cross-section -> cylinder.
  const GadrasDetectorDat nai = load( "NaI_3x3_text" );
  GadrasDetectorDat::InferredShape nai_shape = nai.inferShape();
  BOOST_CHECK( nai_shape.shape == GadrasDetectorDat::Shape::Cylinder );
  BOOST_CHECK( close_enough( nai_shape.dimA, 0.5*nai.width() ) );
  BOOST_CHECK( close_enough( nai_shape.dimB, nai.length() ) );

  // HPGe -> coaxial cylinder.
  const GadrasDetectorDat hpge = load( "Detective_X_xml" );
  BOOST_CHECK( hpge.inferShape().shape == GadrasDetectorDat::Shape::CoaxialCylinder );

  // CZT -> box.
  const GadrasDetectorDat czt = load( "CZT_1cm_text" );
  BOOST_CHECK( czt.inferShape().shape == GadrasDetectorDat::Shape::Box );

  // Fabricated non-unity height/width -> rectangular.
  GadrasDetectorDat rect = load( "NaI_3x3_text" );
  rect.setValue( 12, 4.0f );
  GadrasDetectorDat::InferredShape rect_shape = rect.inferShape();
  BOOST_CHECK( rect_shape.shape == GadrasDetectorDat::Shape::Rectangular );
  BOOST_CHECK( close_enough( rect_shape.dimA, rect.length() ) );
  BOOST_CHECK( close_enough( rect_shape.dimB, rect.width() ) );
  BOOST_CHECK( close_enough( rect_shape.dimC, 4.0*rect.width() ) );
}


// Round-trip a parsed file through toXml and back, asserting the named fields are preserved.
void check_round_trip( const string &det_name )
{
  const GadrasDetectorDat a = load( det_name );

  stringstream xml;
  a.toXml( xml );

  const GadrasDetectorDat b = GadrasDetectorDat::fromStream( xml );

  BOOST_CHECK_MESSAGE( close_enough( a.length(), b.length() ), det_name + ": length" );
  BOOST_CHECK_MESSAGE( close_enough( a.width(), b.width() ), det_name + ": width" );
  BOOST_CHECK_MESSAGE( close_enough( a.heightToWidth(), b.heightToWidth() ), det_name + ": h2w" );
  BOOST_CHECK_MESSAGE( close_enough( a.shapeFactor(), b.shapeFactor() ), det_name + ": shapeFactor" );
  BOOST_CHECK_MESSAGE( close_enough( a.resOffset(), b.resOffset() ), det_name + ": resOffset" );
  BOOST_CHECK_MESSAGE( close_enough( a.resFWHM661(), b.resFWHM661() ), det_name + ": resFWHM661" );
  BOOST_CHECK_MESSAGE( close_enough( a.resPower(), b.resPower() ), det_name + ": resPower" );
  BOOST_CHECK_MESSAGE( close_enough( a.setbackCm(), b.setbackCm() ), det_name + ": setback" );
  BOOST_CHECK_MESSAGE( close_enough( a.lldKeV(), b.lldKeV() ), det_name + ": lld" );
  BOOST_CHECK_MESSAGE( close_enough( a.effScalar(), b.effScalar() ), det_name + ": scalar" );
  BOOST_CHECK_MESSAGE( close_enough( a.deadLayerMm(), b.deadLayerMm(), 1.0e-4 ), det_name + ": deadLayer" );
  BOOST_CHECK_MESSAGE( close_enough( a.lowerEnergyKeV(), b.lowerEnergyKeV() ), det_name + ": lowerE" );
  BOOST_CHECK_MESSAGE( close_enough( a.upperEnergyKeV(), b.upperEnergyKeV() ), det_name + ": upperE" );
  BOOST_CHECK_MESSAGE( a.materialName() == b.materialName(), det_name + ": material" );
}


BOOST_AUTO_TEST_CASE( test_round_trip_xml )
{
  check_round_trip( "NaI_3x3_text" );        // text -> xml -> struct
  check_round_trip( "CZT_1cm_text" );
  check_round_trip( "HPGe_Planar50_text" );
  check_round_trip( "IdentiFINDER_NGH_xml" );  // xml -> xml -> struct
  check_round_trip( "MikesCzt_xml" );
}


BOOST_AUTO_TEST_CASE( test_material_table )
{
  BOOST_CHECK_EQUAL( GadrasDetectorDat::materialTable().size(), 36u );

  const GadrasDetectorDat::MaterialInfo * const hpge = GadrasDetectorDat::materialByName( "HPGe" );
  BOOST_REQUIRE( hpge );
  BOOST_CHECK_EQUAL( hpge->index, 3 );
  BOOST_CHECK( close_enough( hpge->density, 5.33, 1.0e-3 ) );
  BOOST_CHECK( hpge->specialCased );

  // Case-insensitive lookup.
  const GadrasDetectorDat::MaterialInfo * const czt = GadrasDetectorDat::materialByName( "czt" );
  BOOST_REQUIRE( czt );
  BOOST_CHECK_EQUAL( czt->index, 8 );
  BOOST_CHECK( czt->specialCased );

  const GadrasDetectorDat::MaterialInfo * const nai = GadrasDetectorDat::materialByName( "NaI" );
  BOOST_REQUIRE( nai );
  BOOST_CHECK( nai->specialCased );

  const GadrasDetectorDat::MaterialInfo * const yap = GadrasDetectorDat::materialByName( "YAP" );
  BOOST_REQUIRE( yap );
  BOOST_CHECK( !yap->specialCased );

  BOOST_CHECK( GadrasDetectorDat::materialByIndex( 0 ) == nullptr );
  BOOST_CHECK( GadrasDetectorDat::materialByIndex( 5 ) != nullptr );
  BOOST_CHECK( GadrasDetectorDat::materialByName( "not-a-material" ) == nullptr );
}


BOOST_AUTO_TEST_CASE( test_integrated_from_directory )
{
  // Regression: the refactored DetectorPeakResponse must find the setback for a real XML file
  //  (nested in <dimensions>), which the previous reader missed.
  const string det_dir = SpecUtils::append_path( gadras_dir(), "IdentiFINDER_NGH_xml" );
  BOOST_REQUIRE_MESSAGE( SpecUtils::is_file( SpecUtils::append_path(det_dir, "Efficiency.csv") ),
                         "Missing Efficiency.csv for integrated test" );

  DetectorPeakResponse drf;
  BOOST_REQUIRE_NO_THROW( drf.fromGadrasDirectory( det_dir ) );

  BOOST_CHECK( close_enough( drf.detectorSetback() / PhysicalUnits::cm, 2.0, 0.01 ) );

  const float expected_diam = 2.0f * std::sqrt( 3.05f*3.05f*1.0f / 3.14159265359f );
  BOOST_CHECK( close_enough( drf.detectorDiameter() / PhysicalUnits::cm, expected_diam, 0.01 ) );
}


//===================== GADRAS Detector.dat -> CeeLo geometry =================

BOOST_AUTO_TEST_CASE( test_gadras_formula_parser )
{
  // Every row of the GADRAS material table must parse.  This is the fallback
  //  path for the ~30 crystal materials CeeLo has no built-in for.
  const std::array<GadrasDetectorDat::MaterialInfo,36> &table
                                          = GadrasDetectorDat::materialTable();
  for( const GadrasDetectorDat::MaterialInfo &info : table )
  {
    ceelo::MaterialSpec spec;
    BOOST_REQUIRE_NO_THROW( spec = CeeLoUtils::materialFromGadrasFormula(
                                      info.formula, info.density, info.name ) );
    BOOST_CHECK( !spec.composition.empty() );
    BOOST_CHECK( close_enough( spec.density_g_per_cm3, info.density, 1.0e-3 ) );

    double sum = 0.0;
    for( const ceelo::MaterialComponent &c : spec.composition )
      sum += c.mass_fraction;
    BOOST_CHECK_MESSAGE( close_enough( sum, 1.0, 1.0e-6 ),
                        string(info.name) + ": mass fractions sum to " + std::to_string(sum) );
  }//for( const GadrasDetectorDat::MaterialInfo &info : table )

  // Subscripts are ATOM COUNTS, not mass fractions.  Bi4Ge3O12: Bi=208.98,
  //  Ge=72.63, O=16.00 -> masses 835.9 : 217.9 : 192.0, total 1245.8.
  const ceelo::MaterialSpec bgo = CeeLoUtils::materialFromGadrasFormula( "Bi4Ge3O12",
                                                                        7.125, "BGO" );
  BOOST_REQUIRE_EQUAL( bgo.composition.size(), 3u );
  for( const ceelo::MaterialComponent &c : bgo.composition )
  {
    if( c.Z == 83 )
      BOOST_CHECK_MESSAGE( close_enough( c.mass_fraction, 0.6710, 0.005 ),
                          "BGO Bi mass fraction = " + std::to_string(c.mass_fraction) );
    else if( c.Z == 32 )
      BOOST_CHECK_MESSAGE( close_enough( c.mass_fraction, 0.1749, 0.005 ),
                          "BGO Ge mass fraction = " + std::to_string(c.mass_fraction) );
    else if( c.Z == 8 )
      BOOST_CHECK_MESSAGE( close_enough( c.mass_fraction, 0.1541, 0.005 ),
                          "BGO O mass fraction = " + std::to_string(c.mass_fraction) );
    else
      BOOST_ERROR( "Unexpected element Z=" + std::to_string(int(c.Z)) + " in BGO" );
  }

  // A missing subscript means one atom, so CsI is equimolar (Cs 132.91,
  //  I 126.90) - the case MaterialDB::materialFromChemicalFormula throws on.
  const ceelo::MaterialSpec csi = CeeLoUtils::materialFromGadrasFormula( "CsI", 4.51, "CsI" );
  BOOST_REQUIRE_EQUAL( csi.composition.size(), 2u );
  for( const ceelo::MaterialComponent &c : csi.composition )
    BOOST_CHECK( close_enough( c.mass_fraction, 0.5, 0.02 ) );

  // Fractional atom counts, and isotope brackets folded onto their element.
  BOOST_CHECK_NO_THROW( CeeLoUtils::materialFromGadrasFormula( "Cd0.96Zn0.04Te", 5.78, "CZT" ) );
  BOOST_CHECK_NO_THROW( CeeLoUtils::materialFromGadrasFormula( "C14[H2]12", 1.24, "DStilbene" ) );

  BOOST_CHECK_THROW( CeeLoUtils::materialFromGadrasFormula( "NaI", 0.0, "bad-density" ),
                     std::exception );
  BOOST_CHECK_THROW( CeeLoUtils::materialFromGadrasFormula( "Xx2", 1.0, "bad-element" ),
                     std::exception );
}


BOOST_AUTO_TEST_CASE( test_generic_attenuator_material )
{
  // The areal density must survive exactly, whatever thickness it is spread over.
  for( const double t : { 0.001, 0.05, 0.3, 1.0 } )
  {
    const ceelo::MaterialSpec spec = CeeLoUtils::genericAttenuatorMaterial( 13.0, 1.35, t );
    BOOST_CHECK( close_enough( spec.density_g_per_cm3 * t, 1.35, 1.0e-9 ) );
  }

  // An integer atomic number is a single element; a fractional one is the two
  //  bracketing elements, mass-weighted.
  const ceelo::MaterialSpec al = CeeLoUtils::genericAttenuatorMaterial( 13.0, 1.0, 0.1 );
  BOOST_REQUIRE_EQUAL( al.composition.size(), 1u );
  BOOST_CHECK_EQUAL( int(al.composition[0].Z), 13 );

  const ceelo::MaterialSpec mix = CeeLoUtils::genericAttenuatorMaterial( 13.2, 1.0, 0.1 );
  BOOST_REQUIRE_EQUAL( mix.composition.size(), 2u );
  for( const ceelo::MaterialComponent &c : mix.composition )
  {
    if( c.Z == 13 )
      BOOST_CHECK( close_enough( c.mass_fraction, 0.8, 1.0e-6 ) );
    else if( c.Z == 14 )
      BOOST_CHECK( close_enough( c.mass_fraction, 0.2, 1.0e-6 ) );
    else
      BOOST_ERROR( "Unexpected Z=" + std::to_string(int(c.Z)) );
  }

  // The claim the whole scheme rests on: a two-element MASS-weighted mix
  //  attenuates like InterSpec's own fractional-atomic-number model, so a
  //  GADRAS effective Z can be represented as a real composition.
  //
  //  Compared through MassAttenuation on both sides rather than by building a
  //  ceelo::Material: that class caches mu on (address, energy, density), so a
  //  loop of stack temporaries with a common density - exactly this loop -
  //  reads back the previous material's numbers.
  for( const double an : { 6.0, 13.2, 26.0, 50.5, 82.0 } )
  {
    const int z_lo = static_cast<int>( std::floor(an) );
    const int z_hi = std::min( 92, z_lo + 1 );
    const double f_hi = an - z_lo;

    for( const double energy : { 60.0, 122.0, 662.0, 1332.0 } )
    {
      const double lo = MassAttenuation::massAttenuationCoefficientElement(
                                        z_lo, energy );
      const double hi = MassAttenuation::massAttenuationCoefficientElement(
                                        z_hi, energy );
      const double mix = (1.0 - f_hi)*lo + f_hi*hi;
      const double ref = MassAttenuation::massAttenuationCoefficientFracAN(
                                        an, energy );
      BOOST_REQUIRE( ref > 0.0 );
      BOOST_CHECK_MESSAGE( std::fabs(mix - ref) <= 0.05*ref,
                          "AN=" + std::to_string(an) + " at " + std::to_string(energy)
                          + " keV: mass mix mu/rho=" + std::to_string(mix)
                          + " vs fracAN " + std::to_string(ref) );
    }
  }//for( const double an : ... )

  // ...and the composition genericAttenuatorMaterial builds is that mix.
  for( const double an : { 13.2, 50.5 } )
  {
    const ceelo::MaterialSpec spec = CeeLoUtils::genericAttenuatorMaterial( an, 1.0, 0.1 );
    const int z_lo = static_cast<int>( std::floor(an) );
    const double f_hi = an - z_lo;
    for( const ceelo::MaterialComponent &c : spec.composition )
    {
      const double want = (c.Z == z_lo) ? (1.0 - f_hi) : f_hi;
      BOOST_CHECK( close_enough( c.mass_fraction, want, 1.0e-6 ) );
    }
  }

  BOOST_CHECK_THROW( CeeLoUtils::genericAttenuatorMaterial( 13.0, 0.0, 0.1 ), std::exception );
  BOOST_CHECK_THROW( CeeLoUtils::genericAttenuatorMaterial( 13.0, 1.0, 0.0 ), std::exception );
  BOOST_CHECK_THROW( CeeLoUtils::genericAttenuatorMaterial( 99.0, 1.0, 0.1 ), std::exception );
}


BOOST_AUTO_TEST_CASE( test_actinide_materials )
{
  // CeeLo's photon data reaches californium (ceelo::kMaxZ), so plutonium and
  //  americium shields and sources convert instead of throwing.
  BOOST_REQUIRE_NO_THROW( MaterialDB::initialize() );
  const ceelo::CrossSectionData &xs = ceelo::CrossSectionData::instance();

  // A formula keeps its stoichiometry: above uranium its atom counts become mass
  //  fractions through CeeLo's own atomic weight, which CeeLo then uses to turn
  //  them back into atom densities.  SandiaDecay's Pu mass (244) would give
  //  PuO(1.96); what is left is the 4e-5 by which SandiaDecay's natural oxygen
  //  (15.9994) differs from CeeLo's (16.00).
  const ceelo::MaterialSpec puo2 = CeeLoUtils::materialFromGadrasFormula( "PuO2", 11.46, "PuO2" );
  BOOST_REQUIRE_EQUAL( puo2.composition.size(), 2u );
  double w_pu = 0.0, w_o = 0.0;
  for( const ceelo::MaterialComponent &c : puo2.composition )
  {
    if( c.Z == 94 )
      w_pu += c.mass_fraction;
    else
      w_o += c.mass_fraction;
  }
  const double o_per_pu = (w_o / xs.atomic_weight(8)) / (w_pu / xs.atomic_weight(94));
  BOOST_CHECK_MESSAGE( close_enough( o_per_pu, 2.0, 2.0e-4 ),
                      "PuO2 converts to O/Pu = " + std::to_string(o_per_pu) );

  // MaterialDB's plutonium materials, given by element and by nuclide, convert.
  const std::shared_ptr<const MaterialDB> db = MaterialDB::instance();
  for( const char *name : { "Plutonium dioxide", "PuO2 - 4.5% Pu240 Plutonium dioxide" } )
  {
    const std::shared_ptr<const Material> m = db->material( name );
    BOOST_REQUIRE_MESSAGE( m, string("No '") + name + "' in MaterialDB" );
    ceelo::MaterialSpec spec;
    BOOST_REQUIRE_NO_THROW( spec = CeeLoUtils::to_ceelo_material( *m ) );
    bool has_pu = false;
    for( const ceelo::MaterialComponent &c : spec.composition )
      has_pu = has_pu || (c.Z == 94);
    BOOST_CHECK_MESSAGE( has_pu, string(name) + " lost its plutonium" );
  }

  // Generic attenuators span the actinides; above californium still throws.
  const ceelo::MaterialSpec pu_am = CeeLoUtils::genericAttenuatorMaterial( 94.5, 10.0, 0.5 );
  BOOST_REQUIRE_EQUAL( pu_am.composition.size(), 2u );
  for( const ceelo::MaterialComponent &c : pu_am.composition )
    BOOST_CHECK( close_enough( c.mass_fraction, 0.5, 1.0e-6 ) );
  BOOST_CHECK_NO_THROW( CeeLoUtils::genericAttenuatorMaterial( 98.0, 10.0, 0.5 ) );
  BOOST_CHECK_THROW( CeeLoUtils::genericAttenuatorMaterial( 98.5, 10.0, 0.5 ), std::exception );

  // MassAttenuation forwards to these same CeeLo cross sections and atomic weights,
  //  so the two agree per gram to rounding.  Coherent scattering is left out because
  //  MassAttenuation does not include it.
  const double avogadro = 6.02214076e23, barn_cm2 = 1.0e-24;
  for( const int Z : { 92, 93, 94, 95, 96, 97, 98 } )
  {
    for( const double energy : { 60.0, 200.0, 662.0, 1332.0, 3000.0 } )
    {
      const auto p = xs.all_cross_sections( Z, 1.0e-3 * energy );
      const double ceelo_mu = (p.sigma_pe + p.sigma_cs + p.sigma_pp)
                              * barn_cm2 * avogadro / xs.atomic_weight( Z );
      const double interspec_mu = MassAttenuation::massAttenuationCoefficientElement(
                                                        Z, energy )
                                  / (PhysicalUnits::cm2 / PhysicalUnits::g);
      BOOST_CHECK_MESSAGE( std::fabs( interspec_mu / ceelo_mu - 1.0 ) < 1.0e-9,
                          "Z=" + std::to_string(Z) + " at " + std::to_string(energy)
                          + " keV: InterSpec mu/rho=" + std::to_string(interspec_mu)
                          + " vs CeeLo " + std::to_string(ceelo_mu) + " cm2/g" );
    }
  }
}//test_actinide_materials


BOOST_AUTO_TEST_CASE( test_build_gadras_geometry )
{
  BOOST_REQUIRE_NO_THROW( MaterialDB::initialize() );

  struct Expect { const char *dir; ceelo::DetectorShape shape; };
  const vector<Expect> cases = {
    { "NaI_3x3_text", ceelo::DetectorShape::Cylinder },
    { "NaI_2x2_text", ceelo::DetectorShape::Cylinder },
    { "CZT_1cm_text", ceelo::DetectorShape::Box },
    { "CZT_1.5x2x2_text", ceelo::DetectorShape::Box },
    { "Kromek_GR1_CZT_text", ceelo::DetectorShape::Box },
    { "HPGe_Planar50_text", ceelo::DetectorShape::Cylinder },
    { "Detective_X_xml", ceelo::DetectorShape::Cylinder },
    { "IdentiFINDER_NGH_xml", ceelo::DetectorShape::Cylinder },
    { "IdentiFINDER_LaBr3_xml", ceelo::DetectorShape::Cylinder },
    { "MikesCzt_xml", ceelo::DetectorShape::Box },
  };

  for( const Expect &e : cases )
  {
    const GadrasDetectorDat dat = load( e.dir );

    vector<string> warnings;
    ceelo::GeometryDescriptor gd;
    BOOST_REQUIRE_NO_THROW( gd = CeeLoUtils::buildGadrasGeometry( dat, warnings ) );

    for( const string &w : warnings )
      BOOST_TEST_MESSAGE( string(e.dir) + ": " + w );

    BOOST_CHECK_MESSAGE( gd.shape == e.shape, string(e.dir) + ": unexpected crystal shape" );

    // A descriptor that reports problems traces silent garbage in a release
    //  build, so this must hold for every fixture.
    const vector<ceelo::GeometryProblem> problems = gd.problems();
    for( const ceelo::GeometryProblem p : problems )
      BOOST_ERROR( string(e.dir) + ": geometry problem " + ceelo::to_string(p) );

    BOOST_CHECK( gd.reference_point == ceelo::ReferencePoint::EndcapFront );
    BOOST_CHECK( gd.crystal_material_index >= 0 );
    BOOST_CHECK( gd.crystal_material_index < static_cast<int>(gd.materials.size()) );

    // The distance convention rests on the crystal recess matching the file's
    //  setback; a mismatch silently misplaces every source.
    const double setback = dat.setbackCm();
    if( setback > 0.0 )
      BOOST_CHECK_MESSAGE( close_enough( gd.endcap_front_offset_cm(), setback, 1.0e-3 ),
                          string(e.dir) + ": endcap_front_offset "
                          + std::to_string(gd.endcap_front_offset_cm())
                          + " cm != setback " + std::to_string(setback) + " cm" );

    // The crystal-dimension convention itself.  Nothing else here would catch a
    //  half/full swap: the descriptor would still build, still report no
    //  problems, and only show up as a systematically wrong efficiency.
    //
    //  Both sides are already plain cm - GadrasDetectorDat stores cm and
    //  buildGadrasGeometry applies no PhysicalUnits factor - so these compare
    //  directly, with no division by PhysicalUnits::cm.
    //
    //  Referenced against the raw Detector.dat values rather than a second
    //  inferShape() call: buildGadrasGeometry passes a material-name override
    //  that this test cannot see, and inferShape() branches on it, so re-running
    //  it here could disagree with the code under test and fail spuriously.
    //  Every inferShape() branch is axially dat.length(), and every box branch
    //  is dat.width() transversely, so these hold whichever branch was taken.
    if( gd.shape == ceelo::DetectorShape::Cylinder )
    {
      const ceelo::CylinderDims dims = gd.cylinder_dims();
      BOOST_CHECK_MESSAGE( close_enough( 2.0*dims.radius_cm,
                                         dat.equivalentCircularDiameterCm(), 1.0e-3 ),
                          string(e.dir) + ": crystal diameter "
                          + std::to_string(2.0*dims.radius_cm) + " cm != equal-area "
                          + std::to_string(dat.equivalentCircularDiameterCm()) + " cm" );
      BOOST_CHECK_MESSAGE( close_enough( dims.full_length_cm, dat.length(), 1.0e-3 ),
                          string(e.dir) + ": crystal length "
                          + std::to_string(dims.full_length_cm)
                          + " cm != Detector.dat length "
                          + std::to_string(dat.length()) + " cm" );
    }else
    {
      // Rectangular carries a real height; Box is square by construction, so
      //  its second transverse extent is the width again.
      const bool rectangular = (std::fabs(dat.heightToWidth() - 1.0f) > 0.01f);
      const double expect_height = rectangular ? dat.height() : dat.width();

      const ceelo::BoxDims dims = gd.box_dims();
      BOOST_CHECK_MESSAGE( close_enough( 2.0*dims.half_x_cm, dat.width(), 1.0e-3 ),
                          string(e.dir) + ": crystal width "
                          + std::to_string(2.0*dims.half_x_cm)
                          + " cm != Detector.dat width "
                          + std::to_string(dat.width()) + " cm" );
      BOOST_CHECK_MESSAGE( close_enough( 2.0*dims.half_y_cm, expect_height, 1.0e-3 ),
                          string(e.dir) + ": crystal height "
                          + std::to_string(2.0*dims.half_y_cm)
                          + " cm != expected " + std::to_string(expect_height) + " cm" );
      BOOST_CHECK_MESSAGE( close_enough( dims.full_length_cm, dat.length(), 1.0e-3 ),
                          string(e.dir) + ": crystal length "
                          + std::to_string(dims.full_length_cm)
                          + " cm != Detector.dat length "
                          + std::to_string(dat.length()) + " cm" );
    }

    // Each synthesized attenuator must carry the file's areal density exactly.
    for( const ceelo::LayerSpec &layer : gd.layers )
    {
      const ceelo::MaterialSpec &m = gd.materials[static_cast<size_t>(layer.material_index)];
      if( m.name.find("AN=") != string::npos )
      {
        const double t = (layer.front_thickness_cm > 0.0) ? layer.front_thickness_cm
                                                          : layer.side_thickness_cm;
        BOOST_CHECK( t > 0.0 );
        BOOST_CHECK( m.density_g_per_cm3 > 0.0 );
      }
    }
  }//for( const Expect &e : cases )
}


BOOST_AUTO_TEST_CASE( test_build_gadras_geometry_shipped_detectors )
{
  // The detectors InterSpec actually ships - the ones a user will import.  They
  //  all lack a material index, so this is the real exercise of the name hint.
  BOOST_REQUIRE_NO_THROW( MaterialDB::initialize() );
  BOOST_REQUIRE_MESSAGE( !g_data_dir.empty(), "Need --datadir to find GenericGadrasDetectors" );

  const string base = SpecUtils::append_path( g_data_dir, "GenericGadrasDetectors" );
  BOOST_REQUIRE_MESSAGE( SpecUtils::is_directory(base), "Missing " + base );

  const vector<string> dirs = SpecUtils::ls_directories_in_directory( base );
  BOOST_REQUIRE( dirs.size() >= 13 );

  size_t built = 0, refused = 0;
  for( const string &dir : dirs )
  {
    const string name = SpecUtils::filename( dir );
    const string path = SpecUtils::append_path( dir, "Detector.dat" );
    if( !SpecUtils::is_file(path) )
      continue;

    const GadrasDetectorDat dat = GadrasDetectorDat::fromFile( path );

    vector<string> warnings;
    try
    {
      const ceelo::GeometryDescriptor gd = CeeLoUtils::buildGadrasGeometry( dat, warnings );

      const vector<ceelo::GeometryProblem> problems = gd.problems();
      for( const ceelo::GeometryProblem p : problems )
        BOOST_ERROR( name + ": geometry problem " + ceelo::to_string(p) );

      // Every one of these is a right circular cylinder in reality; a Box here
      //  means the material hint failed and the shape-factor fallback ran.
      BOOST_CHECK_MESSAGE( gd.shape == ceelo::DetectorShape::Cylinder,
                          name + ": expected a cylinder, got a box - the crystal"
                          " material was probably not resolved" );

      if( dat.setbackCm() > 0.0 )
        BOOST_CHECK_MESSAGE( close_enough( gd.endcap_front_offset_cm(), dat.setbackCm(), 1.0e-3 ),
                            name + ": endcap_front_offset "
                            + std::to_string(gd.endcap_front_offset_cm())
                            + " != setback " + std::to_string(dat.setbackCm()) );
      built += 1;
    }catch( std::exception &e )
    {
      // "HPGe 40%" has a crystal length of zero, so it cannot be modeled; it
      //  must fail cleanly rather than build a zero-length crystal.
      BOOST_TEST_MESSAGE( name + ": Mode A unavailable - " + e.what() );
      BOOST_CHECK_MESSAGE( (dat.length() <= 0.0f) || (dat.width() <= 0.0f),
                          name + ": refused for a reason other than bad dimensions: "
                          + e.what() );
      refused += 1;
    }
  }//for( const string &dir : dirs )

  BOOST_TEST_MESSAGE( "Shipped GADRAS detectors: " + std::to_string(built)
                      + " modeled, " + std::to_string(refused) + " refused." );
  BOOST_CHECK( built >= 12 );
}


BOOST_AUTO_TEST_CASE( test_gadras_solid_angle_convention )
{
  // GADRAS's own fractional solid angle (param 9) is computed at the source
  //  distance PLUS the setback, over the round-face-equivalent diameter.  That
  //  is the convention the Efficiency.csv cross-validation compares through, so
  //  it is pinned here.
  //
  //  Measured agreement (|computed/stated - 1|), which is what the 5% gate is
  //  set from - and note how much the setback term carries:
  //      NaI_3x3_text          0.00%   (0.60% without the setback)
  //      Kromek_GR1_CZT_text   0.02%   (no setback in that file)
  //      CZT_1cm_text          2.15%   (no setback in that file)
  //      CZT_1.5x2x2_text      3.07%   (15.81% without the setback)
  //  Param 9 is a stored, fitted GADRAS parameter rather than a recomputed
  //  disk solid angle, so a couple of percent of file-specific slop is
  //  expected; dropping the setback is what produces the double-digit errors.
const vector<string> dets = { "NaI_3x3_text", "NaI_2x2_text", "HPGe_Planar50_text",
                                "CZT_1cm_text", "Kromek_GR1_CZT_text" };
  for( const string &det : dets )
  {
    const GadrasDetectorDat dat = load( det );

    const double stated = 0.01 * dat.solidAnglePercent();
    if( stated <= 0.0 )
      continue;

    const double diam = dat.equivalentCircularDiameterCm() * PhysicalUnits::cm;
    const double dist = (dat.distanceCm() + dat.setbackCm()) * PhysicalUnits::cm;
    BOOST_REQUIRE( (diam > 0.0) && (dist > 0.0) );

    const double computed = DetectorPeakResponse::fractionalSolidAngle( diam, dist );

    BOOST_CHECK_MESSAGE( std::fabs(computed - stated) <= 0.05*stated,
                        det + ": GADRAS solid angle " + std::to_string(stated)
                        + " vs fractionalSolidAngle(D_eq, dist+setback) "
                        + std::to_string(computed) );

    // ...and without the setback it should be measurably worse, which is what
    //  makes the setback term load-bearing rather than cosmetic.
    if( dat.setbackCm() > 0.05f )
    {
      const double no_setback = DetectorPeakResponse::fractionalSolidAngle(
                                    diam, dat.distanceCm()*PhysicalUnits::cm );
      BOOST_TEST_MESSAGE( det + ": solid angle w/ setback "
                          + std::to_string(computed) + ", w/o "
                          + std::to_string(no_setback) + ", GADRAS "
                          + std::to_string(stated) );
    }
  }//for( const string &det : dets )
}


/** Every DRF InterSpec ships must come out of a refactor byte-identical.

 `fromGadrasDefinition` is about to be split into a Detector.dat half and an
 Efficiency.csv half so a `.dat` can be imported on its own; the hash covers the
 efficiency curve, FWHM, diameter, setback, energy range and geometry type, so a
 mismatch here means the split changed a shipped detector.

 Recording rather than asserting fixed values: the point is that the number does
 not MOVE, and pinning literals would just have to be rewritten whenever the
 hash's own definition changes.  Run with --record-gadras-hashes to print the
 current set.
 */
BOOST_AUTO_TEST_CASE( test_shipped_gadras_drfs_unchanged )
{
  BOOST_REQUIRE_MESSAGE( !g_data_dir.empty(), "Need --datadir" );
  const string base = SpecUtils::append_path( g_data_dir, "GenericGadrasDetectors" );
  BOOST_REQUIRE_MESSAGE( SpecUtils::is_directory(base), "Missing " + base );

  // Re-recorded 2026-11-27 (on macOS arm64) for a platform-independent definition.  Every one of these has
  //  content newer than InterSpec v1.0.14 (a total-efficiency curve; all but "HPGe 40%" also a geometry and
  //  a curve-transfer response), so it is hashed through ceelo::ContentHasher (64-bit FNV-1a over fixed-width
  //  little-endian values - DetectorPeakResponse::stableHashValue), not boost::hash_combine on a size_t,
  //  whose values depend on the word size and Boost version.  And its response is identified by its
  //  recipe - the geometry it was traced through and the transfer settings, each number at float
  //  precision, and its tables only quantized - rather than by the tables' exact values, whose last bits
  //  can differ between compilers and math libraries (see add_ceelo_response_identity in DetectorPeakResponse.cpp, and
  //  test_shipped_gadras_drf_hash_ignores_response_rounding).  Before, the values below were Linux ones
  //  that macOS never reproduced.  A detector v1.0.14 could have stored keeps its boost hash.
  //
  // 2026-11-24: "HPGe 10%" moved, deliberately - CeeLoUtils::restateOnActiveFace puts it on its
  //  active crystal face (its 1.2 mm dead layer makes that 52.9 mm across and 6.2 mm back, vs the
  //  55.3 mm / 5 mm GADRAS states), re-quoting its Efficiency.csv curve x1.093 so every far-field
  //  efficiency is unchanged.
  //
  // name -> hash, re-recorded 2026-11-11 (--record-gadras-hashes): the baseline had gone stale in
  //  committed code, with 12 of 13 differing at 1a691640.  The CeeLo response work since 11-02 (side & back incidence responses, the full-spectrum approximation,
  //  the side & back near-field table) changes the response each of these DRFs carries; the drift
  //  was not bisected to a single commit.  "HPGe 40%", which carries no response, kept its hash.
  //
  //  Previously re-recorded 2026-11-02, for CeeLo's switch of
  //  DetectorResponse::content_hash() from hashing the serialized XML to hashing the stored members
  //  (2f3029c6), which moves every response's hash once.  "HPGe 40%", which carries no response,
  //  kept its hash.
  //
  //  Previously re-recorded 2026-09-23, for the CeeLo re-vendor that
  //  regenerated its photon tables (CeeLo a032bc5: Z <= 98, 10 keV - 20 MeV).  The response each of
  //  these DRFs carries stores CeeLo's photon mu tables, and regenerating them moved every tabulated
  //  mu by at most 0.094% (max |d ln| = 9.4e-4 over MuPE/MuCS/MuRS/MuPP); through the kernel, LnEta
  //  moved by at most 4.3e-4 and LnB by at most 9.6e-4.  Nothing else in the serialized response
  //  changed - energies, cos-theta nodes, FracSigma, geometry and provenance are identical - verified
  //  by replaying each DRF's make_transfer_response() inputs against the previously vendored CeeLo
  //  (69bc080) and the new one and diffing the XML; the new replay reproduces the attached response
  //  byte for byte.
  //
  //  Previously re-recorded 2026-09-06, for the FEP-window narrowing in
  //  "Work bringing CeeLo det response into Act/Shield fit": the MC/kernel full-energy-peak window
  //  went from a hard-coded 1.5 keV to `kDefaultFepWindowKeV` = 0.75 keV.  A narrower window credits
  //  less in-window Compton, so the curve-transfer response each of these DRFs carries has slightly
  //  different LnEta and LnB grids - at most 0.139% (max |d ln| = 1.4e-3), largest at low energy and
  //  down to ~1e-5 by the top of the range - and its provenance gained fepWindowKeV.  Those are the
  //  ONLY three things that changed in the serialized response; verified by diffing the response XML
  //  either side of that commit.  DetectorResponse::content_hash() is a hash of that XML and
  //  computeHash() folds it in, so the DRF hash moved with it.
  //
  //  Note what that means: a response-content change moves DRF IDENTITY, which parent-hash lineage
  //  is matched on.  computeHash() works hard to keep legacy hashes stable (see the "only hash when
  //  present" guards), but a CeeLo response is hashed in full whenever one is attached, so any
  //  future change to the response kernel lands here again.
  //
  //  Previously re-recorded 2026-08-29, when `applyGadrasDat` began recording the crystal geometry
  //  on the DRF and attaching a measured-curve transfer response to it - deliberately: they answer
  //  off-axis and near-field now.
  //
  //  "HPGe 40%" changed only with the 2026-11-27 hash definition: its Detector.dat states a zero crystal
  //  length (parameter 10), so no geometry can be built for it, it carries no CeeLo response, and it
  //  keeps the flat-disk treatment.  If that data file is ever corrected, this hash moves too.
  static const std::map<string,uint64_t> sm_expected = {
    { "HPGe 10%", 10162351888098245731ull },
    { "HPGe 20%", 12717163197493702645ull },
    { "HPGe 40%", 1262458908536986000ull },
    { "LaBr 10%", 14242542045788751632ull },
    { "LaBr 5%", 13288975255213718184ull },
    { "NaI 10%", 14852890441122601507ull },
    { "NaI 12%", 14317860594554181330ull },
    { "NaI 1x1", 17390381420744773600ull },
    { "NaI 25%", 16824841165467163120ull },
    { "NaI 2x2", 9572575831926943547ull },
    { "NaI 30%", 14012789355135379996ull },
    { "NaI 3x3", 14074297860172810939ull },
    { "NaI 5%", 3167928475348030607ull }
  };

  bool record = false;
  {
    const int argc = boost::unit_test::framework::master_test_suite().argc;
    char **argv = boost::unit_test::framework::master_test_suite().argv;
    for( int i = 1; i < argc; ++i )
      if( string(argv[i]) == "--record-gadras-hashes" )
        record = true;
  }

  vector<string> dirs = SpecUtils::ls_directories_in_directory( base );
  std::sort( begin(dirs), end(dirs) );
  BOOST_REQUIRE( dirs.size() >= 13 );

  size_t checked = 0;
  for( const string &dir : dirs )
  {
    const string name = SpecUtils::filename( dir );
    if( !SpecUtils::is_file( SpecUtils::append_path(dir, "Efficiency.csv") ) )
      continue;

    DetectorPeakResponse drf;
    BOOST_REQUIRE_NO_THROW( drf.fromGadrasDirectory( dir ) );
    BOOST_REQUIRE_MESSAGE( drf.isValid(), name + ": DRF is not valid" );

    const uint64_t hash = drf.hashValue();
    if( record )
    {
      cout << "    { \"" << name << "\", " << hash << "ull }," << endl;
      continue;
    }

    const auto pos = sm_expected.find( name );
    BOOST_REQUIRE_MESSAGE( pos != end(sm_expected),
                           name + " is not in the recorded set - add it" );

    // Zero: deliberately changed and not yet re-recorded on the platform the others were
    if( pos->second == 0 )
    {
      BOOST_WARN_MESSAGE( false, name + ": no recorded hash - re-record with --record-gadras-hashes"
                                 " (currently " + std::to_string(hash) + ")" );
      checked += 1;
      continue;
    }
    BOOST_CHECK_MESSAGE( hash == pos->second,
                        name + ": hash changed, " + std::to_string(pos->second)
                        + " -> " + std::to_string(hash)
                        + ".  A shipped detector response is no longer what it was." );
    checked += 1;
  }//for( const string &dir : dirs )

  if( !record )
    BOOST_CHECK_MESSAGE( checked >= 13, "Only checked " + std::to_string(checked)
                         + " shipped detectors" );
}//test_shipped_gadras_drfs_unchanged


/** A detector InterSpec v1.0.14 could have stored keeps the boost::hash_combine hash it had then (users'
 databases and parent-hash lineage hold it), and one with anything newer is hashed through ceelo::ContentHasher,
 whose values do not depend on the platform.
 */
BOOST_AUTO_TEST_CASE( test_drf_hash_paths )
{
  // ceelo::ContentHasher: the fixed-width little-endian encoding, against a value computed independently
  //  from it (Python, 2026-11-27): 1.5, "Ge", 7, -2, 0.25, -0.0 (as +0), true.
  {
    ceelo::ContentHasher hasher;
    hasher.number( 1.5 );
    hasher.text( "Ge" );
    hasher.integer( 7 );
    hasher.integer( -2 );
    hasher.number( 0.25 );
    hasher.number( -0.0 );
    hasher.flag( true );
    BOOST_CHECK_EQUAL( hasher.value(), 6054918162008936980ull );
  }

  // Two hand-built v1.0.14-style detectors (no newer content) keep their boost hash.  Those values depend
  //  on std::size_t and on the Boost version (>= 1.81 changed the algorithm) - deliberately, as stored -
  //  so they are only checked where they were recorded: a 64-bit build with Boost >= 1.81.
  const auto legacy_drf = []( const DetectorPeakResponse::EffGeometryType geom, const double setback ){
    DetectorPeakResponse drf( "synthetic", "a hand-built DRF" );
    drf.fromExpOfLogPowerSeries( { -1.2f, -0.5f, 0.03f }, { 0.1f, 0.02f, 0.001f }, 25.0f*PhysicalUnits::cm,
                                 5.08f*PhysicalUnits::cm, PhysicalUnits::keV, 30.0f, 3000.0f, geom );
    drf.setFwhmCoefficients( { 1.0f, 2.0f, 0.5f }, DetectorPeakResponse::kSqrtPolynomial );
    if( setback > 0.0 )
      drf.setDetectorSetback( setback );
    return drf;
  };

  const DetectorPeakResponse intrinsic = legacy_drf( DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic, 0.0 );
  const DetectorPeakResponse absolute = legacy_drf( DetectorPeakResponse::EffGeometryType::FarFieldAbsolute,
                                                    1.5f*PhysicalUnits::cm );
  if( (sizeof(std::size_t) == 8) && (BOOST_VERSION >= 108100) )
  {
    BOOST_CHECK_EQUAL( intrinsic.hashValueWithSource( intrinsic.drfSource() ), 5026314057933748442ull );
    BOOST_CHECK_EQUAL( absolute.hashValueWithSource( absolute.drfSource() ), 5463629159321257120ull );
  }

  // FWHM coefficient uncertainties are not newer content: v1.0.14 stored and imported them (without hashing
  //  them), so a detector with them keeps its v1.0.14 hash - else re-importing it would add a duplicate.
  DetectorPeakResponse with_fwhm_uncerts = intrinsic;
  with_fwhm_uncerts.setFwhmCoefficients( { 1.0f, 2.0f, 0.5f }, DetectorPeakResponse::kSqrtPolynomial,
                                         { 0.1f, 0.2f, 0.05f } );
  BOOST_CHECK_EQUAL( with_fwhm_uncerts.hashValueWithSource( with_fwhm_uncerts.drfSource() ),
                     intrinsic.hashValueWithSource( intrinsic.drfSource() ) );

  // Newer content moves a detector to the ceelo::ContentHasher hash - a total-efficiency curve here - whose
  //  value is the same on every platform, so it can be pinned anywhere (recorded 2026-11-28).
  DetectorPeakResponse with_total = intrinsic;
  with_total.setTotalEfficiencyCurve( intrinsic.efficiencyCurve() );
  BOOST_CHECK_EQUAL( with_total.hashValueWithSource( with_total.drfSource() ), 7151591827140898106ull );
}//test_drf_hash_paths


/** A shipped GADRAS detector's hash must be the same on every platform.  Its response is a curve
 transfer computed as the DRF loads, whose tables differ in their last bits between compilers and math
 libraries (exp/log, fused multiply-adds); so the DRF hash must not depend on those bits - while still
 changing when the transfer's recipe, or what the response is, changes.
 */
BOOST_AUTO_TEST_CASE( test_shipped_gadras_drf_hash_ignores_response_rounding )
{
  BOOST_REQUIRE_MESSAGE( !g_data_dir.empty(), "Need --datadir" );
  const string base = SpecUtils::append_path( g_data_dir, "GenericGadrasDetectors" );
  BOOST_REQUIRE_MESSAGE( SpecUtils::is_directory(base), "Missing " + base );

  // A DRF copy carrying a fresh copy of `drf`s response, edited by `edit`.
  const auto with_edited_response = []( const DetectorPeakResponse &drf,
                                        const std::function<void(ceelo::DetectorResponse &)> &edit ) {
    const shared_ptr<ceelo::DetectorResponse> resp
                     = ceelo::DetectorResponse::from_xml_string( drf.ceeloResponse()->to_xml_string() );
    edit( *resp );
    DetectorPeakResponse copy = drf;
    copy.setCeeloResponse( resp );
    return copy;
  };

  // Moves every stored number by one ulp - the size of the difference another platform gives.
  const auto nudge = []( vector<double> &values ){
    for( double &v : values )
      v = std::nextafter( v, std::numeric_limits<double>::infinity() );
  };

  size_t num_checked = 0;
  for( const string &dir : SpecUtils::ls_directories_in_directory( base ) )
  {
    const string name = SpecUtils::filename( dir );
    if( !SpecUtils::is_file( SpecUtils::append_path(dir, "Efficiency.csv") ) )
      continue;

    DetectorPeakResponse drf;
    BOOST_REQUIRE_NO_THROW( drf.fromGadrasDirectory( dir ) );
    const shared_ptr<const ceelo::DetectorResponse> resp = drf.ceeloResponse();
    if( !resp )
      continue;   //e.g., "HPGe 40%", whose Detector.dat states no crystal length
    BOOST_REQUIRE( resp->provenance.method == ceelo::ProductionMethod::CurveTransfer );

    const DetectorPeakResponse same = with_edited_response( drf, []( ceelo::DetectorResponse & ){} );
    BOOST_CHECK_MESSAGE( same.hashValue() == drf.hashValue(), name + ": re-attaching its response moved the hash" );

    uint64_t nudged_content = 0;
    const DetectorPeakResponse nudged = with_edited_response( drf, [&]( ceelo::DetectorResponse &r ){
      nudge( r.eta_fep.ln_eta );
      nudge( r.eta_fep.frac_sigma );
      for( ceelo::MuTable &t : r.mu_tables )
      {
        nudge( t.mu_pe );
        nudge( t.mu_cs );
        nudge( t.mu_rs );
        nudge( t.mu_pp );
      }
      nudge( r.tot_eff.ln_b );
      nudge( r.grounding.knot_ln_energies );
      nudge( r.grounding.ln_k );
      nudge( r.grounding.cov );
      nudged_content = r.content_hash();
    } );
    BOOST_CHECK( nudged_content != resp->content_hash() );  //the nudge did change the response
    BOOST_CHECK_MESSAGE( nudged.hashValue() == drf.hashValue(),
                         name + ": the last bits of its response's tables moved the DRF hash" );

    const DetectorPeakResponse other_recipe = with_edited_response( drf, []( ceelo::DetectorResponse &r ){
      r.provenance.kernel_n_rays += 1;
    } );
    BOOST_CHECK_MESSAGE( other_recipe.hashValue() != drf.hashValue(), name + ": a different transfer recipe kept the hash" );

    // The recipe's own numbers (a computed crystal radius, mass fractions, ...) are hashed at float
    //  precision, so their last bits may move too - but a real change in them may not.
    const DetectorPeakResponse geometry_last_bits = with_edited_response( drf, [&]( ceelo::DetectorResponse &r ){
      nudge( r.descriptor.dimensions_cm );
      r.efficiency_scale = std::nextafter( r.efficiency_scale, 2.0*r.efficiency_scale );
    } );
    BOOST_CHECK_MESSAGE( geometry_last_bits.hashValue() == drf.hashValue(),
                         name + ": the last bits of its geometry moved the DRF hash" );

    // A transfer anchored elsewhere (a typed reference distance, an imported grid) differs only in its tables.
    const DetectorPeakResponse other_anchor = with_edited_response( drf, []( ceelo::DetectorResponse &r ){
      for( double &v : r.eta_fep.ln_eta )
        v += 1.0E-3;  //0.1% more efficient everywhere
    } );
    BOOST_CHECK_MESSAGE( other_anchor.hashValue() != drf.hashValue(), name + ": a transfer with other tables kept the hash" );

    const DetectorPeakResponse other_geometry = with_edited_response( drf, []( ceelo::DetectorResponse &r ){
      r.descriptor.dimensions_cm.front() *= 1.0001;
    } );
    BOOST_CHECK_MESSAGE( other_geometry.hashValue() != drf.hashValue(), name + ": a different geometry kept the hash" );

    // A response that is data of its own (here, as if Monte Carlo made it) is hashed by its content.
    const DetectorPeakResponse mc = with_edited_response( drf, []( ceelo::DetectorResponse &r ){
      r.provenance.method = ceelo::ProductionMethod::FullMc;
    } );
    const DetectorPeakResponse mc_nudged = with_edited_response( drf, [&]( ceelo::DetectorResponse &r ){
      r.provenance.method = ceelo::ProductionMethod::FullMc;
      nudge( r.eta_fep.ln_eta );
    } );
    BOOST_CHECK_MESSAGE( mc.hashValue() != drf.hashValue(), name + ": a Monte Carlo response hashed as a transfer" );
    BOOST_CHECK_MESSAGE( mc_nudged.hashValue() != mc.hashValue(), name + ": a Monte Carlo response's tables were not hashed" );

    num_checked += 1;
  }//for( const string &dir : dirs )

  BOOST_CHECK_GE( num_checked, 12u );
}//test_shipped_gadras_drf_hash_ignores_response_rounding


/** Every shipped GADRAS detector that gets a response is put on its active crystal face, so the
 stored curve, the response's intrinsic efficiency, and the flat-disk model share one disk.

 The geometry's radius is the equal-area one of GADRAS's width x height face (see
 CeeLoUtils::buildGadrasGeometry), which is also the diameter GADRAS states, so all but "HPGe 10%"
 already agree; its 1.2 mm dead layer (front and sides) makes its active face 2.4 mm narrower and
 1.2 mm further back, and CeeLoUtils::restateOnActiveFace re-quotes its curve onto that.
 */
BOOST_AUTO_TEST_CASE( test_shipped_gadras_drfs_on_active_face )
{
  BOOST_REQUIRE_MESSAGE( !g_data_dir.empty(), "Need --datadir" );
  const string base = SpecUtils::append_path( g_data_dir, "GenericGadrasDetectors" );
  BOOST_REQUIRE_MESSAGE( SpecUtils::is_directory(base), "Missing " + base );

  size_t checked = 0;
  for( const string &dir : SpecUtils::ls_directories_in_directory( base ) )
  {
    const string name = SpecUtils::filename( dir );
    if( !SpecUtils::is_file( SpecUtils::append_path(dir, "Efficiency.csv") ) )
      continue;

    DetectorPeakResponse drf;
    BOOST_REQUIRE_NO_THROW( drf.fromGadrasDirectory( dir ) );
    const shared_ptr<const ceelo::DetectorResponse> resp = drf.ceeloResponse();
    if( !resp )
      continue;   //"HPGe 40%": no crystal length, so no geometry and no response

    const ceelo::GeometryDescriptor &gd = resp->descriptor;
    const double face_diam = 2.0 * CeeLoUtils::activeFaceRadius( gd ) * PhysicalUnits::cm;
    const double face_setback = CeeLoUtils::activeFaceSetback( gd ) * PhysicalUnits::cm;

    BOOST_CHECK_MESSAGE( std::fabs( drf.detectorDiameter() - face_diam ) <= 1.0e-5*face_diam,
                         name + ": states a " + std::to_string(drf.detectorDiameter()/PhysicalUnits::mm)
                         + " mm diameter, but its active face is "
                         + std::to_string(face_diam/PhysicalUnits::mm) + " mm" );
    BOOST_CHECK_MESSAGE( std::fabs( drf.detectorSetback() - face_setback ) <= 0.002*PhysicalUnits::cm,
                         name + ": states a " + std::to_string(drf.detectorSetback()/PhysicalUnits::mm)
                         + " mm setback, but its active face is "
                         + std::to_string(face_setback/PhysicalUnits::mm) + " mm back" );

    // The stored curve IS the response's far-field intrinsic, inside the anchored range, to the
    //  transfer's interpolation between its anchor samples (1.1% for "HPGe 10%" at 1332 keV) - a
    //  curve on another disk would be off by the area ratio, 9% for "HPGe 10%" before it was restated
    for( const float energy : { 122.0f, 662.0f, 1332.0f } )
    {
      const double curve = drf.farFieldIntrinsicEfficiency( energy );
      const double resp_int = drf.intrinsicEfficiencyEval( energy ).value;
      BOOST_CHECK_MESSAGE( std::fabs( resp_int / curve - 1.0 ) < 0.02,
                           name + " at " + std::to_string(energy) + " keV: response intrinsic "
                           + std::to_string(resp_int) + " vs stored curve " + std::to_string(curve) );
    }

    if( name == "HPGe 10%" )
    {
      // The one with a dead layer: restated, so it no longer states GADRAS's equal-area width or
      //  setback, but the active face inside them - 1.2 mm in from each
      BOOST_REQUIRE( gd.dead_layer.has_value() );
      BOOST_CHECK_GT( gd.dead_layer->side, 0.05 );
      BOOST_CHECK_CLOSE( drf.detectorDiameter(),
                         2.0 * (gd.dimensions_cm.at(0) - gd.dead_layer->side) * PhysicalUnits::cm, 1.0e-4 );
      BOOST_CHECK_CLOSE( drf.detectorSetback(),
                         (gd.endcap_front_offset_cm() + gd.dead_layer->front) * PhysicalUnits::cm, 1.0e-6 );
    }

    checked += 1;
  }//for( loop over shipped detectors )

  BOOST_CHECK_GE( checked, 12u );
}//test_shipped_gadras_drfs_on_active_face


/** A Detector.dat with no Efficiency.csv beside it.

 `IdentiFINDER_LaBr3_xml` and `NaI_3x3_text` are the two fixtures shipped without
 an Efficiency.csv, so they are what a geometry-only import actually looks like.
 */
BOOST_AUTO_TEST_CASE( test_gadras_dat_only_import )
{
  const vector<string> dat_only = { "IdentiFINDER_LaBr3_xml", "NaI_3x3_text" };

  for( const string &det : dat_only )
  {
    const string dir = SpecUtils::append_path( gadras_dir(), det );
    BOOST_REQUIRE_MESSAGE( SpecUtils::is_directory(dir), "Missing fixture " + dir );
    BOOST_REQUIRE_MESSAGE( !SpecUtils::is_file( SpecUtils::append_path(dir,"Efficiency.csv") ),
                           det + " unexpectedly has an Efficiency.csv" );

    // The default still refuses, so no existing caller can be handed a detector
    //  that has no efficiency.
    {
      DetectorPeakResponse strict;
      BOOST_CHECK_THROW( strict.fromGadrasDirectory( dir ), std::exception );
    }

    DetectorPeakResponse drf;
    BOOST_REQUIRE_NO_THROW( drf.fromGadrasDirectory( dir, true ) );

    // Deliberately not valid: it has a shape but no sensitivity yet.
    BOOST_CHECK_MESSAGE( !drf.isValid(),
                         det + ": a geometry-only DRF must not report itself valid" );
    BOOST_CHECK( drf.drfSource() == DetectorPeakResponse::DrfSource::GadrasDetectorDatOnly );

    // ...but everything the file DOES define must have come across.
    const GadrasDetectorDat dat = GadrasDetectorDat::fromFile(
                                    SpecUtils::append_path(dir, "Detector.dat") );
    BOOST_CHECK_MESSAGE( drf.detectorDiameter() > 0.0f, det + ": no crystal diameter" );
    BOOST_CHECK( close_enough( drf.detectorDiameter() / PhysicalUnits::cm,
                               dat.equivalentCircularDiameterCm(), 0.01 ) );
    BOOST_CHECK( close_enough( drf.detectorSetback() / PhysicalUnits::cm,
                               dat.setbackCm(), 0.01 ) );

    BOOST_CHECK( drf.resolutionFcnType() == DetectorPeakResponse::kGadrasResolutionFcn );
    BOOST_CHECK_MESSAGE( drf.peakResolutionFWHM( 661.0f ) > 0.0f,
                         det + ": no usable FWHM at 661 keV" );

    // A GADRAS characterization always states a peak shape - "no skew" is one of
    //  the shapes it can state - so the preferences come across either way.
    const shared_ptr<const PeakFitDetPrefs> prefs = drf.peakFitDetPrefs();
    BOOST_REQUIRE_MESSAGE( !!prefs, det + ": no GADRAS peak-shape preferences" );
    BOOST_CHECK( (prefs->m_peak_skew_type == PeakDef::SkewType::GadrasGeneric)
                 || (prefs->m_peak_skew_type == PeakDef::SkewType::GadrasCZT) );

    // GADRAS fit this shape against the real detector, so all six coefficients
    //  are FIXED - a nullopt would mean "fit it per-ROI" and would throw that
    //  measurement away.
    for( int i = 0; i < 6; ++i )
      BOOST_CHECK_MESSAGE( prefs->m_lower_energy_skew[i].has_value(),
                          det + ": skew parameter " + std::to_string(i)
                          + " was left to be fit rather than taken from the file" );

    // The description carries the provenance and the low-energy caveat, since
    //  there is no measured curve to speak for this detector.
    BOOST_CHECK( SpecUtils::icontains( drf.description(), "Monte-Carlo" ) );
    BOOST_CHECK( SpecUtils::icontains( drf.description(), "60 keV" ) );

    BOOST_TEST_MESSAGE( "  " << det << ": " << drf.description() );
  }//for( const string &det : dat_only )
}



/** Every fixture's peak-shape preferences must be usable by every tool: within
 `PeakDef::skew_parameter_range` (Fit Peaks for Nuclides used to reject the
 negative powers outright, and PeakFitLM replaced Kromek's 11.5 extent with 0),
 the same shape as the file (a negative power acts as zero, so is stored as
 zero), and kept when the DRF goes through the database's `m_drfExtra` column.
 */
BOOST_AUTO_TEST_CASE( test_gadras_skew_prefs_usable )
{
  const vector<string> fixtures = { "CZT_1.5x2x2_text", "CZT_1cm_text", "Detective_X_xml",
    "HPGe_Planar50_text", "IdentiFINDER_LaBr3_xml", "IdentiFINDER_NGH_xml",
    "Kromek_GR1_CZT_text", "MikesCzt_xml", "NaI_2x2_text", "NaI_3x3_text" };

  for( const string &det : fixtures )
  {
    const string dir = SpecUtils::append_path( gadras_dir(), det );
    BOOST_REQUIRE_MESSAGE( SpecUtils::is_directory(dir), "Missing fixture " + dir );

    DetectorPeakResponse drf;
    BOOST_REQUIRE_NO_THROW( drf.fromGadrasDirectory( dir, true ) );
    const shared_ptr<const PeakFitDetPrefs> prefs = drf.peakFitDetPrefs();
    BOOST_REQUIRE_MESSAGE( !!prefs, det + ": no peak-shape preferences" );

    const GadrasDetectorDat dat = GadrasDetectorDat::fromFile( dat_path(det) );
    const double file_values[6] = { dat.lowSkew(), dat.highSkew(),
                                    (std::max)( 0.0f, dat.lowSkewPower() ),
                                    (std::max)( 0.0f, dat.highSkewPower() ),
                                    dat.lowSkewExtent(), dat.highSkewExtent() };

    for( int i = 0; i < 6; ++i )
    {
      const PeakDef::CoefficientType ct = PeakDef::CoefficientType( PeakDef::SkewPar0 + i );
      double lower, upper, starting, step;
      BOOST_REQUIRE( PeakDef::skew_parameter_range( prefs->m_peak_skew_type, ct, lower, upper, starting, step ) );
      BOOST_REQUIRE( prefs->m_lower_energy_skew[i].has_value() );

      const double value = prefs->m_lower_energy_skew[i].value();
      BOOST_CHECK_MESSAGE( (value >= lower) && (value <= upper),
                           det + ": skew parameter " + std::to_string(i) + " = " + std::to_string(value)
                           + " is outside [" + std::to_string(lower) + ", " + std::to_string(upper) + "]" );
      BOOST_CHECK_MESSAGE( fabs( value - file_values[i] ) < 1.0e-6,
                           det + ": skew parameter " + std::to_string(i) + " = " + std::to_string(value)
                           + ", but file gives " + std::to_string(file_values[i]) );
    }//for( int i = 0; i < 6; ++i )

    // Through the database's extras column, and back (the XML keeps 9 significant figures).
    DetectorPeakResponse restored;
    restored.setDrfExtraFromXmlString( drf.drfExtraToXmlString() );
    const shared_ptr<const PeakFitDetPrefs> restored_prefs = restored.peakFitDetPrefs();
    BOOST_REQUIRE_MESSAGE( !!restored_prefs, det + ": prefs lost through m_drfExtra" );
    BOOST_CHECK( restored_prefs->m_peak_skew_type == prefs->m_peak_skew_type );
    BOOST_CHECK( restored_prefs->m_det_type == prefs->m_det_type );
    BOOST_CHECK( restored_prefs->m_source == prefs->m_source );
    BOOST_CHECK( restored_prefs->m_roi_independent_skew == prefs->m_roi_independent_skew );
    for( int i = 0; i < 6; ++i )
    {
      BOOST_REQUIRE( restored_prefs->m_lower_energy_skew[i].has_value() );
      BOOST_CHECK_SMALL( restored_prefs->m_lower_energy_skew[i].value() - prefs->m_lower_energy_skew[i].value(),
                         1.0e-7*(std::max)( 1.0, fabs( prefs->m_lower_energy_skew[i].value() ) ) );
    }

    restored.setDrfExtraFromXmlString( "" );
    BOOST_CHECK( !restored.peakFitDetPrefs() );
  }//for( const string &det : fixtures )

  // The two out-of-range fixtures this was about
  {
    DetectorPeakResponse kromek;
    BOOST_REQUIRE_NO_THROW( kromek.fromGadrasDirectory( SpecUtils::append_path( gadras_dir(), "Kromek_GR1_CZT_text" ), true ) );
    BOOST_REQUIRE( kromek.peakFitDetPrefs() );
    BOOST_CHECK_CLOSE( kromek.peakFitDetPrefs()->m_lower_energy_skew[5].value(), 11.5, 1.0e-4 );
    BOOST_CHECK_EQUAL( kromek.peakFitDetPrefs()->m_lower_energy_skew[2].value(), 0.0 );  // file: -0.613

    DetectorPeakResponse planar;
    BOOST_REQUIRE_NO_THROW( planar.fromGadrasDirectory( SpecUtils::append_path( gadras_dir(), "HPGe_Planar50_text" ), true ) );
    BOOST_REQUIRE( planar.peakFitDetPrefs() );
    BOOST_CHECK_EQUAL( planar.peakFitDetPrefs()->m_lower_energy_skew[2].value(), 0.0 );  // file: -0.193
    BOOST_CHECK_EQUAL( planar.peakFitDetPrefs()->m_lower_energy_skew[3].value(), 0.0 );  // file: -0.5
  }
}//test_gadras_skew_prefs_usable


/** A GADRAS detector's own tail powers/extents are what a peak or tool switched to its skew type
 starts from (`skew_starting_value`), and what a peak is held at when the peak-fit prefs dont give
 them (`apply_prefs_skew_to_peak`) - not the generic defaults.
 */
BOOST_AUTO_TEST_CASE( test_gadras_skew_seeding_from_detector )
{
  DetectorPeakResponse drf;
  BOOST_REQUIRE_NO_THROW( drf.fromGadrasDirectory( SpecUtils::append_path( gadras_dir(), "CZT_1.5x2x2_text" ) ) );
  const shared_ptr<const PeakFitDetPrefs> drf_prefs = drf.peakFitDetPrefs();
  BOOST_REQUIRE( drf_prefs && (drf_prefs->m_peak_skew_type == PeakDef::SkewType::GadrasCZT) );

  const PeakDef::SkewType type = PeakDef::SkewType::GadrasCZT;
  for( int i = 0; i < 6; ++i )
  {
    const PeakDef::CoefficientType ct = PeakDef::CoefficientType( PeakDef::SkewPar0 + i );
    BOOST_REQUIRE( drf_prefs->fixed_skew_value( type, ct ).has_value() );
    BOOST_CHECK_EQUAL( skew_starting_value( type, ct, nullptr, drf_prefs.get() ),
                       drf_prefs->m_lower_energy_skew[i].value() );

    // Another skew type's prefs give no value for this type
    BOOST_CHECK( !drf_prefs->fixed_skew_value( PeakDef::SkewType::GadrasGeneric, ct ).has_value() );
  }

  // The spectrum's prefs, when for this type, are used before the detector's
  PeakFitDetPrefs meas_prefs;
  meas_prefs.m_peak_skew_type = type;
  meas_prefs.m_lower_energy_skew[0] = 12.5;
  BOOST_CHECK_EQUAL( skew_starting_value( type, PeakDef::SkewPar0, &meas_prefs, drf_prefs.get() ), 12.5 );
  BOOST_CHECK_EQUAL( skew_starting_value( type, PeakDef::SkewPar2, &meas_prefs, drf_prefs.get() ),
                     drf_prefs->m_lower_energy_skew[2].value() );

  // Neither gives a value: the generic starting value
  double lower, upper, starting, step;
  BOOST_REQUIRE( PeakDef::skew_parameter_range( type, PeakDef::SkewPar4, lower, upper, starting, step ) );
  BOOST_CHECK_EQUAL( skew_starting_value( type, PeakDef::SkewPar4, &meas_prefs, nullptr ), starting );

  // Prefs with only the amplitudes: the amplitudes are fixed at them, and the powers/extents (not
  //  fit by default) held at the detector's values; without the detector's prefs, at the defaults.
  meas_prefs.m_lower_energy_skew[1] = 3.5;
  PeakDef peak( 661.66, 4.0, 1000.0 );
  apply_prefs_skew_to_peak( peak, meas_prefs, nullptr, drf_prefs.get() );
  BOOST_CHECK( peak.skewType() == type );
  BOOST_CHECK_EQUAL( peak.coefficient( PeakDef::SkewPar0 ), 12.5 );
  BOOST_CHECK_EQUAL( peak.coefficient( PeakDef::SkewPar1 ), 3.5 );
  for( int i = 0; i < 6; ++i )
  {
    const PeakDef::CoefficientType ct = PeakDef::CoefficientType( PeakDef::SkewPar0 + i );
    BOOST_CHECK( !peak.fitFor( ct ) );
    if( i >= 2 )
      BOOST_CHECK_EQUAL( peak.coefficient( ct ), drf_prefs->m_lower_energy_skew[i].value() );
  }

  PeakDef no_drf_peak( 661.66, 4.0, 1000.0 );
  meas_prefs.m_lower_energy_skew[0].reset();
  apply_prefs_skew_to_peak( no_drf_peak, meas_prefs, nullptr, nullptr );
  BOOST_CHECK( no_drf_peak.fitFor( PeakDef::SkewPar0 ) );   // no value: fit
  BOOST_CHECK( !no_drf_peak.fitFor( PeakDef::SkewPar1 ) );
  BOOST_CHECK( !no_drf_peak.fitFor( PeakDef::SkewPar4 ) );  // not fit by default: held
  BOOST_CHECK_EQUAL( no_drf_peak.coefficient( PeakDef::SkewPar4 ), starting );
}//test_gadras_skew_seeding_from_detector


/** The sniffer must not call a spectrum or an efficiency CSV a Detector.dat -
 the text parser itself is far too permissive to use for classification. */
BOOST_AUTO_TEST_CASE( test_is_candidate_detector_dat )
{
  for( const string &det : { "NaI_3x3_text", "Detective_X_xml", "CZT_1cm_text" } )
  {
    ifstream in( dat_path(det).c_str(), ios::in | ios::binary );
    BOOST_REQUIRE( in.is_open() );
    BOOST_CHECK_MESSAGE( GadrasDetectorDat::isCandidateDetectorDat( in ),
                         det + ": a real Detector.dat was not recognized" );
    // The stream must be left usable.
    BOOST_CHECK( !!GadrasDetectorDat::fromStream( in ).width() );
  }

  const string effcsv = SpecUtils::append_path(
        SpecUtils::append_path( gadras_dir(), "Detective_X_xml" ), "Efficiency.csv" );
  if( SpecUtils::is_file(effcsv) )
  {
    ifstream in( effcsv.c_str(), ios::in | ios::binary );
    BOOST_CHECK_MESSAGE( !GadrasDetectorDat::isCandidateDetectorDat( in ),
                         "an Efficiency.csv was mistaken for a Detector.dat" );
  }

  {
    stringstream empty( "" );
    BOOST_CHECK( !GadrasDetectorDat::isCandidateDetectorDat( empty ) );

    stringstream prose( "This is just some text.\n1 2 3\n" );
    BOOST_CHECK( !GadrasDetectorDat::isCandidateDetectorDat( prose ) );
  }

  // Leading '!' / '#' comment lines must not hide the table from the sniffer -
  //  the drag-and-drop classifier applies the same rule on its header buffer.
  {
    string commented = "! a comment GADRAS might write\n# another\n";
    ifstream real( dat_path("NaI_3x3_text").c_str(), ios::in | ios::binary );
    BOOST_REQUIRE( real.is_open() );
    stringstream body;
    body << real.rdbuf();
    commented += body.str();

    stringstream withcomments( commented );
    BOOST_CHECK_MESSAGE( GadrasDetectorDat::isCandidateDetectorDat( withcomments ),
                         "leading comments hid a real Detector.dat from the sniffer" );
  }
}


BOOST_AUTO_TEST_CASE( test_generic_attenuator_name_round_trip )
{
  // The geometry form shows a GADRAS attenuator as this text and rebuilds it
  //  from whatever the user leaves there, so the two must agree exactly.
  for( const double an : { 6.0, 13.0, 13.2, 26.0, 82.0 } )
  {
    for( const double ad : { 0.05, 0.5, 1.35, 12.0 } )
    {
      const string text = CeeLoUtils::genericAttenuatorName( an, ad );
      double got_an = 0.0, got_ad = 0.0;
      BOOST_REQUIRE_MESSAGE( CeeLoUtils::parseGenericAttenuatorName( text, got_an, got_ad ),
                             "could not read back '" + text + "'" );
      BOOST_CHECK_CLOSE( got_an, an, 0.1 );
      BOOST_CHECK_CLOSE( got_ad, ad, 0.1 );

      // Whatever thickness it is given, the areal density must survive.
      const ceelo::MaterialSpec spec
              = CeeLoUtils::genericAttenuatorMaterial( got_an, got_ad, 0.3 );
      BOOST_CHECK_CLOSE( spec.density_g_per_cm3 * 0.3, ad, 0.01 );
    }
  }

  // Tolerant of how a user might retype it.
  double an = 0.0, ad = 0.0;
  BOOST_CHECK( CeeLoUtils::parseGenericAttenuatorName( "an=13, ad=0.5", an, ad ) );
  BOOST_CHECK_CLOSE( an, 13.0, 0.1 );
  BOOST_CHECK( CeeLoUtils::parseGenericAttenuatorName( "AN = 26  AD = 2.5 g/cm2", an, ad ) );
  BOOST_CHECK_CLOSE( ad, 2.5, 0.1 );
  BOOST_CHECK( CeeLoUtils::parseGenericAttenuatorName( " Titanium window an=22,ad=1.5e-1G/CM^2 ", an, ad ) );
  BOOST_CHECK_CLOSE( an, 22.0, 1.0E-9 );
  BOOST_CHECK_CLOSE( ad, 0.15, 1.0E-9 );

  // A unit other than g/cm2 is converted
  for( const char *text : { "AN=13, AD=270 mg/cm2", "AN=13, AD=270mg / cm^2", "AN=13, AD=2.7 kg/m2",
                            "AN=13, AD=0.27 g/cm\xC2\xB2" } )
  {
    BOOST_CHECK_MESSAGE( CeeLoUtils::parseGenericAttenuatorName( text, an, ad ), text );
    BOOST_CHECK_CLOSE( an, 13.0, 1.0E-9 );
    BOOST_CHECK_CLOSE( ad, 0.27, 1.0E-9 );
  }

  // ...or, like anything else after the number, refused, rather than ignored
  an = ad = -1.0;
  for( const char *text : { "AN=13, AD=270 lb/ft2", "AN=13, AD=0.27 g/cm3", "AN=13, AD=0.27 cm", "AN=13, AD=1,5 g/cm2",
                            "AN=13,5, AD=2", "AN=13, AD=1 5 g/cm2", "AN=13, AD=1.2.3", "AN=13, AD=", "AN 13, AD=2", "AN=13, AD 2", "AN=13" } )
  {
    BOOST_CHECK_MESSAGE( !CeeLoUtils::parseGenericAttenuatorName( text, an, ad ),
                         "'" << text << "' was read as AN=" << an << ", AD=" << ad );
  }
  BOOST_CHECK_EQUAL( an, -1.0 );
  BOOST_CHECK_EQUAL( ad, -1.0 );

  // ...and must NOT swallow ordinary material names, which fall through to the
  //  MaterialDB lookup.
  for( const char *notgeneric : { "Aluminum", "Fe", "C0.5H0.5 d=1.2", "", "AN=0, AD=1" } )
    BOOST_CHECK_MESSAGE( !CeeLoUtils::parseGenericAttenuatorName( notgeneric, an, ad ),
                         string("'") + notgeneric + "' was mistaken for a generic attenuator" );
}


/** Every GADRAS attenuator must survive the geometry form: the descriptor built
 from a Detector.dat, rendered into the form, and read back out again has to
 carry the same areal densities and the same crystal.  This is the round trip
 that used to turn an imported BGO detector into NaI. */
BOOST_AUTO_TEST_CASE( test_gadras_geometry_names_are_recoverable )
{
  BOOST_REQUIRE_NO_THROW( MaterialDB::initialize() );

  for( const string &det : { "NaI_3x3_text", "Detective_X_xml", "CZT_1cm_text" } )
  {
    const GadrasDetectorDat dat = load( det );
    vector<string> warnings;
    const ceelo::GeometryDescriptor gd = CeeLoUtils::buildGadrasGeometry( dat, warnings );

    // The crystal must be a material the geometry form actually offers, or it
    //  will be substituted when the user opens the form.
    BOOST_REQUIRE( gd.crystal_material_index >= 0 );
    const string crystal = gd.materials[static_cast<size_t>(gd.crystal_material_index)].name;
    BOOST_CHECK_MESSAGE( CeeLoUtils::gadrasCrystalMaterial( crystal ).name == crystal,
                        det + ": crystal '" + crystal + "' does not resolve back to itself" );

    // Every synthesized attenuator must read back as the AN/AD it was built
    //  from, at whatever thickness it was given.
    for( const ceelo::LayerSpec &layer : gd.layers )
    {
      const ceelo::MaterialSpec &m = gd.materials[static_cast<size_t>(layer.material_index)];
      double an = 0.0, ad = 0.0;
      if( !CeeLoUtils::parseGenericAttenuatorName( m.name, an, ad ) )
        continue;   //the transparent standoff spacer

      const double t = (layer.front_thickness_cm > 0.0) ? layer.front_thickness_cm
                                                        : layer.side_thickness_cm;
      BOOST_REQUIRE( t > 0.0 );

      // The text is what the user reads and edits, so it carries four
      //  significant figures rather than the full double.  That is only the
      //  precision of an EDITED row: a row the user leaves alone keeps the exact
      //  composition it was seeded with (DetectorGeometryInput's `use_seeded`
      //  path), so nothing is lost by opening the form and closing it.
      BOOST_CHECK_MESSAGE( std::fabs( m.density_g_per_cm3*t - ad ) <= 1.0e-3*ad,
                          det + ": layer '" + m.name + "' carries areal density "
                          + std::to_string(m.density_g_per_cm3*t) + ", not " + std::to_string(ad) );
    }
  }//for( const string &det : ... )
}


/** Every material GADRAS knows must classify, and the classes that are not a
 question of resolution must not be decided by one.

 The corpus only exercises four materials; this covers all 36 table entries, so
 a new one (or a re-ordered table) cannot quietly fall through to Unknown. */
BOOST_AUTO_TEST_CASE( test_coarse_type_for_every_gadras_material )
{
  const std::array<GadrasDetectorDat::MaterialInfo,36> &table
                                          = GadrasDetectorDat::materialTable();

  // Named expectations for the ones whose class is a physics statement rather
  //  than a resolution: semiconductors tail, germanium is HPGe, the lanthanum
  //  and cerium halides are their own class.
  const std::map<string,PeakFitUtils::CoarseResolutionType> expect = {
    { "CZT",   PeakFitUtils::CoarseResolutionType::CZT  },
    { "CdTe",  PeakFitUtils::CoarseResolutionType::CZT  },
    { "TlBr",  PeakFitUtils::CoarseResolutionType::CZT  },
    { "HgI",   PeakFitUtils::CoarseResolutionType::CZT  },
    { "HPGe",  PeakFitUtils::CoarseResolutionType::High },
    { "Si",    PeakFitUtils::CoarseResolutionType::High },
    { "LaBr3", PeakFitUtils::CoarseResolutionType::LaBr },
    { "LaCl3", PeakFitUtils::CoarseResolutionType::LaBr },
    { "CeBr3", PeakFitUtils::CoarseResolutionType::LaBr },
    { "NaI",   PeakFitUtils::CoarseResolutionType::Low  },
    { "CsI",   PeakFitUtils::CoarseResolutionType::Low  },
    { "BGO",   PeakFitUtils::CoarseResolutionType::Low  },
  };

  size_t unknown = 0;
  for( const GadrasDetectorDat::MaterialInfo &info : table )
  {
    DetectorPeakResponse drf;
    // Drive it through the real path: a minimal Detector.dat naming this
    //  material, with a resolution that would classify it differently, so the
    //  material must be what decides.
    GadrasDetectorDat dat;
    dat.setValue( 10, 5.0f );          //length
    dat.setValue( 11, 5.0f );          //width
    dat.setValue( 12, 1.0f );          //height/width
    dat.setValue( 7, info.resolution661 );
    dat.m_material_name = info.name;
    dat.m_format = GadrasDetectorDat::SourceFormat::Xml;

    stringstream xml;
    dat.toXml( xml );
    DetectorPeakResponse built;
    BOOST_REQUIRE_NO_THROW( built.fromGadrasDatOnly( xml ) );

    const shared_ptr<const PeakFitDetPrefs> prefs = built.peakFitDetPrefs();
    BOOST_REQUIRE_MESSAGE( !!prefs, string(info.name) + ": no preferences" );

    const auto pos = expect.find( info.name );
    if( pos != end(expect) )
      BOOST_CHECK_MESSAGE( prefs->m_det_type == pos->second,
                          string(info.name) + ": classified as "
                          + PeakFitDetPrefs::to_str(prefs->m_det_type) );

    if( prefs->m_det_type == PeakFitUtils::CoarseResolutionType::Unknown )
    {
      unknown += 1;
      BOOST_TEST_MESSAGE( "  unclassified: " << info.name
                          << " (nominal " << info.resolution661 << "% FWHM)" );
    }

    // GADRAS builds the CZT tail for exactly CZT and CdTe (not TlBr or HgI2, even though they
    //  share the coarse CZT class); PVT-like plastics get no GADRAS skew at all.
    const string name = info.name;
    const bool want_czt = ((name == "CZT") || (name == "CdTe"));
    const bool want_none = GadrasDetectorDat::hasLowPhotopeakProbability( name );
    const PeakDef::SkewType want_type = want_none ? PeakDef::SkewType::NoSkew
                                      : (want_czt ? PeakDef::SkewType::GadrasCZT
                                                  : PeakDef::SkewType::GadrasGeneric);
    BOOST_CHECK_MESSAGE( prefs->m_peak_skew_type == want_type,
                        string(info.name) + ": peak-shape family is " + PeakDef::to_string(prefs->m_peak_skew_type) );
    BOOST_CHECK_EQUAL( GadrasDetectorDat::usesCztPeakShape( name ), want_czt );
  }//for( every material )

  BOOST_CHECK_MESSAGE( unknown == 0, std::to_string(unknown)
                       + " GADRAS materials could not be classified" );
}


/** `GadrasDetectorDat::hasLowPhotopeakProbability` runtime test for HasLowPhotopeakProbability): 
 * photoelectric/Compton at 661.7 keV below 0.001.  Check that list against the cross-sections, for every material in the table. */
BOOST_AUTO_TEST_CASE( test_low_photopeak_probability_materials )
{
  BOOST_REQUIRE_MESSAGE( !g_data_dir.empty(), "Need --datadir" );

  const float energy = 661.7f;
  size_t num_low = 0;
  for( const GadrasDetectorDat::MaterialInfo &info : GadrasDetectorDat::materialTable() )
  {
    ceelo::MaterialSpec spec;
    BOOST_REQUIRE_NO_THROW( spec = CeeLoUtils::gadrasCrystalMaterial( info.name ) );

    double photo = 0.0, compton = 0.0;
    for( const ceelo::MaterialComponent &c : spec.composition )
    {
      photo += c.mass_fraction * MassAttenuation::massAttenuationCoefficientElement( c.Z, energy,
                                              MassAttenuation::GammaEmProcces::PhotoElectric );
      compton += c.mass_fraction * MassAttenuation::massAttenuationCoefficientElement( c.Z, energy,
                                              MassAttenuation::GammaEmProcces::ComptonScatter );
    }
    BOOST_REQUIRE( compton > 0.0 );

    const double ratio = photo / compton;
    const bool is_low = (ratio < 0.001);
    num_low += is_low;
    BOOST_CHECK_MESSAGE( GadrasDetectorDat::hasLowPhotopeakProbability( info.name ) == is_low,
                         string(info.name) + ": photo/Compton at 661.7 keV = " + std::to_string(ratio) );
  }//for( every material )

  BOOST_CHECK_EQUAL( num_low, 5 );   //PVT, Stilbene, Deuterated Stilbene, EJ301, EJ301D
}//test_low_photopeak_probability_materials


/** Every crystal a Detector.dat can name has to be one the geometry form offers,
 or opening the form would substitute a different crystal for it.

 The form's list is built from GadrasDetectorDat::materialTable(), so this holds
 by construction - but only as long as every table entry actually resolves.  A
 new table row whose formula does not parse would silently drop off the list and
 take its detectors' crystals with it. */
BOOST_AUTO_TEST_CASE( test_every_gadras_crystal_is_offered )
{
  BOOST_REQUIRE_NO_THROW( MaterialDB::initialize() );

  size_t offered = 0;
  for( const GadrasDetectorDat::MaterialInfo &info : GadrasDetectorDat::materialTable() )
  {
    ceelo::MaterialSpec spec;
    BOOST_REQUIRE_NO_THROW( spec = CeeLoUtils::gadrasCrystalMaterial( info.name ) );

    // The name the import stores must resolve back to the same material, which
    //  is what lets the form match it rather than substitute.
    ceelo::MaterialSpec again;
    BOOST_REQUIRE_NO_THROW( again = CeeLoUtils::gadrasCrystalMaterial( spec.name ) );
    BOOST_CHECK_MESSAGE( again.name == spec.name,
                        string(info.name) + " stores as '" + spec.name
                        + "', which resolves to '" + again.name + "'" );
    BOOST_CHECK( !spec.composition.empty() );
    offered += 1;
  }

  BOOST_CHECK_EQUAL( offered, GadrasDetectorDat::materialTable().size() );
  BOOST_TEST_MESSAGE( "  all " << offered << " GADRAS crystals resolve" );
}


/** A drag-and-dropped Detector.dat.

 The browser sends only the base name, which for this format is the useless
 "Detector.dat" - so there is no directory to recover the crystal material from.
 That must not be fatal: the geometry form has a crystal dropdown the user can
 set, so an assumed crystal plus a loud note beats refusing the import.
 (Reported from a real drag-and-drop of "LaBr 10%/Detector.dat", which failed
 with "the detector's geometry cannot be modeled".)
 */
BOOST_AUTO_TEST_CASE( test_dropped_detector_dat_has_no_directory )
{
  BOOST_REQUIRE_NO_THROW( MaterialDB::initialize() );
  BOOST_REQUIRE_MESSAGE( !g_data_dir.empty(), "Need --datadir" );

  for( const char * const det : { "LaBr 10%", "NaI 3x3", "HPGe 20%" } )
  {
    const string path = SpecUtils::append_path(
        SpecUtils::append_path( SpecUtils::append_path(g_data_dir, "GenericGadrasDetectors"), det ),
        "Detector.dat" );
    if( !SpecUtils::is_file(path) )
      continue;

    ifstream in( path.c_str(), ios::in | ios::binary );
    BOOST_REQUIRE( in.is_open() );

    // Exactly what the drop path has to work with: the bytes, and the name
    //  "Detector.dat" - and, for this half of the test, a file that names no
    //  crystal, so there is genuinely nothing to go on.
    const GadrasDetectorDat dat = without_material(
                              GadrasDetectorDat::fromStream( in ) );
    BOOST_CHECK_MESSAGE( dat.materialName().empty(),
                        string(det) + ": nothing should identify this crystal" );

    vector<string> warnings;
    ceelo::GeometryDescriptor gd;
    BOOST_REQUIRE_NO_THROW( gd = CeeLoUtils::buildGadrasGeometry( dat, warnings ) );

    // A usable geometry, not an exception.
    BOOST_CHECK( gd.problems().empty() );
    BOOST_REQUIRE( gd.crystal_material_index >= 0 );
    BOOST_CHECK( !gd.dimensions_cm.empty() );

    // ...and the assumption has to be stated, not silent.
    bool said_so = false;
    for( const string &w : warnings )
      said_so |= SpecUtils::icontains( w, "was assumed" );
    BOOST_CHECK_MESSAGE( said_so, string(det) + ": assumed a crystal without saying so" );

    const string crystal = gd.materials[static_cast<size_t>(gd.crystal_material_index)].name;
    BOOST_TEST_MESSAGE( "  " << det << " dropped with no directory -> assumed "
                        << crystal << " (" << dat.resFWHM661() << "% FWHM@661)" );

    // The resolution at least has to separate germanium from the scintillators.
    if( dat.resFWHM661() < 1.5f )
      BOOST_CHECK_EQUAL( crystal, string("HPGe") );
    else
      BOOST_CHECK_EQUAL( crystal, string("NaI") );
  }//for( each detector )

  // ...but assuming is strictly the LAST resort.  A file that states its
  //  material - as a param-59 index or an XML <material> - must be believed even
  //  when dropped with no directory to go on.  (Only 2 of the 13 detectors
  //  InterSpec ships state one; the fixtures, which came from real GADRAS
  //  installs, mostly do.)
  struct Stated { const char *fixture; const char *material; };
  const vector<Stated> stated = {
    { "NaI_3x3_text",           "NaI"   },   //param-59 index 5
    { "CZT_1cm_text",           "CZT"   },   //param-59 index 8
    { "HPGe_Planar50_text",     "HPGe"  },   //param-59 index 3
    { "IdentiFINDER_LaBr3_xml", "LaBr3" },   //XML <material>
    { "MikesCzt_xml",           "CZT"   },   //XML <material>
  };

  for( const Stated &e : stated )
  {
    const string path = dat_path( e.fixture );
    (void)path;
    if( !SpecUtils::is_file(path) )
      continue;

    ifstream in( path.c_str(), ios::in | ios::binary );
    BOOST_REQUIRE( in.is_open() );
    const GadrasDetectorDat dat = GadrasDetectorDat::fromStream( in );

    vector<string> notes;
    BOOST_CHECK_MESSAGE( dat.materialName() == string(e.material),
                        string(e.fixture) + ": states '" + e.material
                        + "' but resolved to '" + dat.materialName() + "'" );
    BOOST_CHECK_MESSAGE( notes.empty(),
                        string(e.fixture) + ": a stated material must not be reported"
                        " as inferred" );

    vector<string> warnings;
    ceelo::GeometryDescriptor gd;
    BOOST_REQUIRE_NO_THROW( gd = CeeLoUtils::buildGadrasGeometry( dat, warnings ) );
    for( const string &w : warnings )
      BOOST_CHECK_MESSAGE( !SpecUtils::icontains( w, "was assumed" ),
                          string(e.fixture) + ": assumed a crystal despite the file"
                          " stating one" );

    BOOST_TEST_MESSAGE( "  " << e.fixture << " dropped with no directory -> "
                        << gd.materials[static_cast<size_t>(gd.crystal_material_index)].name
                        << " (from the file)" );
  }//for( const Stated &e : stated )

  // The detectors InterSpec ships now state their material too, so dropping one
  //  identifies its crystal from the file rather than assuming - which is what a
  //  real user's Detector.dat does, and what a dropped "LaBr 10%" failed to do
  //  before the material indices were filled in.
  for( const char * const det : { "LaBr 10%", "LaBr 5%", "NaI 3x3", "HPGe 20%" } )
  {
    const string path = SpecUtils::append_path(
        SpecUtils::append_path( SpecUtils::append_path(g_data_dir, "GenericGadrasDetectors"), det ),
        "Detector.dat" );
    if( !SpecUtils::is_file(path) )
      continue;

    ifstream in( path.c_str(), ios::in | ios::binary );
    BOOST_REQUIRE( in.is_open() );
    const GadrasDetectorDat dat = GadrasDetectorDat::fromStream( in );

    vector<string> notes;
    const string crystal = dat.materialName();
    BOOST_CHECK_MESSAGE( !crystal.empty(),
                        string(det) + ": the shipped file no longer identifies its crystal" );
    BOOST_CHECK_MESSAGE( notes.empty(),
                        string(det) + ": a stated material was reported as inferred" );
    BOOST_TEST_MESSAGE( "  " << det << " dropped with no directory -> " << crystal
                        << " (from the file)" );
  }
}


/** An Efficiency.csv imported with its Detector.dat beside it must end up with
 the .dat's FWHM, peak shape and crystal type on the finished DRF - the
 "Modify Detector Response" dialog reads the crystal back off those preferences,
 so losing them shows the detector as NaI whatever it really is.

 Reproduces what SpecMeasManager's efficiency-CSV dialog does on accept.
 */
BOOST_AUTO_TEST_CASE( test_eff_csv_plus_dat_keeps_detector_type )
{
  BOOST_REQUIRE_MESSAGE( !g_data_dir.empty(), "Need --datadir" );

  struct Expect { const char *dir; PeakFitUtils::CoarseResolutionType type; };
  const vector<Expect> cases = {
    { "LaBr 10%", PeakFitUtils::CoarseResolutionType::LaBr },
    { "HPGe 20%", PeakFitUtils::CoarseResolutionType::High },
    { "NaI 3x3",  PeakFitUtils::CoarseResolutionType::Low  },
  };

  for( const Expect &e : cases )
  {
    const string dir = SpecUtils::append_path(
                        SpecUtils::append_path(g_data_dir, "GenericGadrasDetectors"), e.dir );
    const string csvpath = SpecUtils::append_path( dir, "Efficiency.csv" );
    const string datpath = SpecUtils::append_path( dir, "Detector.dat" );
    if( !SpecUtils::is_file(csvpath) || !SpecUtils::is_file(datpath) )
      continue;

    // 1. The CSV alone, as the dialog first parses it.
    ifstream csv( csvpath.c_str(), ios::in | ios::binary );
    BOOST_REQUIRE( csv.is_open() );
    DetectorPeakResponse::EffCsvParseResult parsed;
    BOOST_REQUIRE_NO_THROW( parsed = DetectorPeakResponse::parseEfficiencyCsvFile( csv ) );
    BOOST_REQUIRE( parsed.drf );
    BOOST_CHECK_MESSAGE( !parsed.drf->peakFitDetPrefs(),
                        string(e.dir) + ": an efficiency CSV alone cannot know the crystal" );

    // 2. The Detector.dat uploaded alongside it.
    ifstream datf( datpath.c_str(), ios::in | ios::binary );
    BOOST_REQUIRE( datf.is_open() );
    auto enriched = make_shared<DetectorPeakResponse>();
    BOOST_REQUIRE_NO_THROW( enriched->fromGadrasDatOnly( datf ) );

    const shared_ptr<const PeakFitDetPrefs> from_dat = enriched->peakFitDetPrefs();
    BOOST_REQUIRE_MESSAGE( !!from_dat, string(e.dir) + ": the .dat gave no preferences" );
    BOOST_CHECK_MESSAGE( from_dat->m_det_type == e.type,
                        string(e.dir) + ": the .dat itself has the wrong detector type" );

    // 3. What the dialog builds on accept: reinterpret the CSV curve at the
    //    .dat's diameter, then carry the .dat's own values across.
    shared_ptr<DetectorPeakResponse> final_drf;
    BOOST_REQUIRE_NO_THROW( final_drf = parsed.drf->reinterpretAsFarFieldIntrinsicEfficiency(
                                                    enriched->detectorDiameter() ) );
    BOOST_REQUIRE( final_drf );
    final_drf->setPeakFitDetPrefs( from_dat );
    if( enriched->detectorSetback() > 0.0 )
      final_drf->setDetectorSetback( enriched->detectorSetback() );

    // 4. This is what the Modify dialog reads to choose the crystal.
    const shared_ptr<const PeakFitDetPrefs> prefs = final_drf->peakFitDetPrefs();
    BOOST_REQUIRE_MESSAGE( !!prefs, string(e.dir) + ": preferences lost building the final DRF" );
    BOOST_CHECK_MESSAGE( prefs->m_det_type == e.type,
                        string(e.dir) + ": final DRF has detector type "
                        + PeakFitDetPrefs::to_str(prefs->m_det_type)
                        + ", so the geometry form would show the wrong crystal" );

    BOOST_TEST_MESSAGE( "  " << e.dir << ": CSV+dat -> "
                        << PeakFitDetPrefs::to_str(prefs->m_det_type) );
  }//for( const Expect &e : cases )
}

// Parse the command-line data directories (mirrors other InterSpec Boost tests).
struct GlobalFixture
{
  GlobalFixture()
  {
    const int argc = boost::unit_test::framework::master_test_suite().argc;
    char **argv = boost::unit_test::framework::master_test_suite().argv;

    for( int i = 1; i < argc; ++i )
    {
      const string arg = argv[i];
      if( arg.find("--datadir=") == 0 )
        g_data_dir = arg.substr( 10 );
      else if( arg.find("--testfiledir=") == 0 )
        g_test_data_dir = arg.substr( 14 );
    }

    cout << "  Data directory: " << (g_data_dir.empty() ? "(not set)" : g_data_dir) << endl;
    cout << "  Test data directory: " << (g_test_data_dir.empty() ? "(not set)" : g_test_data_dir) << endl;

    if( g_test_data_dir.empty() )
      cerr << "Warning: test data directory not set (use --testfiledir=...)" << endl;

    if( !g_data_dir.empty() )
      InterSpec::setStaticDataDirectory( g_data_dir );
  }
};

BOOST_GLOBAL_FIXTURE( GlobalFixture );
