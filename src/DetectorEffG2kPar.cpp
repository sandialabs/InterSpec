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

#include <cmath>
#include <array>
#include <string>
#include <vector>
#include <memory>
#include <cassert>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <sstream>
#include <algorithm>
#include <functional>
#include <stdexcept>

#include <Eigen/Core>

#include "io/Pchip.h"
#include "io/ResponseKernel.h"
#include "io/DetectorResponse.h"
#include "materials/Material.h"
#include "geometry/Geometry.h"

#include "SpecUtils/StringAlgo.h"
#include "SpecUtils/Filesystem.h"

#include "SandiaDecay.h"

#include "InterSpec/CeeLoUtils.h"
#include "InterSpec/PhysicalUnits.h"
#include "InterSpec/DetectorEffG2kPar.h"
#include "InterSpec/DecayDataBaseServer.h"
#include "InterSpec/DetectorPeakResponse.h"

using namespace std;

namespace
{
/* ---------------------------------------------------------------------------
   Portable little-endian readers.  SpecUtils' read_binary_data does not
   byte-swap portably, so - as in SpecFile_aspect.cpp:105/111 - we assemble the
   value byte-by-byte and memcpy the integer bit-pattern into the float/double.
   ------------------------------------------------------------------------- */
uint16_t read_u16le( const uint8_t *p )
{
  return static_cast<uint16_t>( p[0] | (static_cast<uint16_t>(p[1]) << 8) );
}

int32_t read_i32le( const uint8_t *p )
{
  const uint32_t u = static_cast<uint32_t>(p[0])
                   | (static_cast<uint32_t>(p[1]) << 8)
                   | (static_cast<uint32_t>(p[2]) << 16)
                   | (static_cast<uint32_t>(p[3]) << 24);
  int32_t v;
  memcpy( &v, &u, sizeof(v) );
  return v;
}

float read_f32le( const uint8_t *p )
{
  const uint32_t u = static_cast<uint32_t>(p[0])
                   | (static_cast<uint32_t>(p[1]) << 8)
                   | (static_cast<uint32_t>(p[2]) << 16)
                   | (static_cast<uint32_t>(p[3]) << 24);
  float v;
  memcpy( &v, &u, sizeof(v) );
  return v;
}

double read_f64le( const uint8_t *p )
{
  uint64_t u = 0;
  for( int i = 0; i < 8; ++i )
    u |= (static_cast<uint64_t>(p[i]) << (8 * i));
  double v;
  memcpy( &v, &u, sizeof(v) );
  return v;
}

// The per-record marker double, and its offset within each record.  Both are
//  derived facts from the files (see the header comment), not vendor constants.
const double sm_record_marker = 4707532.0;
const size_t sm_marker_in_record = 16;
const size_t sm_dir_entry_stride = 20;
}//anonymous namespace


namespace DetEffG2kPar
{

//=============================================================================
//  DETECTOR.txt  (ASCII geometry record)   - a port of detector_txt_decode.py
//=============================================================================

double DetectorDef::d( int i ) const
{
  switch( i )
  {
    case 0: return d1_crystal_diam_mm;
    case 1: return d2_crystal_len_mm;
    case 2: return d3_window_diam_mm;
    case 3: return d4_endcap_od_mm;
    case 4: return d5_endcap_len_mm;
    case 5: return d6_mm;
    case 6: return d7_mm;
  }
  return std::numeric_limits<double>::quiet_NaN();
}//DetectorDef::d(int)


namespace
{
/** Parses one comma-separated token to a finite number, or returns NaN (mirrors the
 Python `_num`, which returns None). */
double parse_num( const std::string &tok )
{
  std::string t = tok;
  SpecUtils::trim( t );
  if( t.empty() )
    return std::numeric_limits<double>::quiet_NaN();
  try
  {
    size_t pos = 0;
    const double v = std::stod( t, &pos );
    // Reject trailing garbage so "12abc" is not silently accepted as 12.
    while( pos < t.size() && std::isspace( static_cast<unsigned char>(t[pos]) ) )
      ++pos;
    return ((pos == t.size()) && std::isfinite( v )) ? v : std::numeric_limits<double>::quiet_NaN();
  }catch( const std::exception & )
  {
    return std::numeric_limits<double>::quiet_NaN();
  }
}//parse_num(...)


/** Parses one of the constants next to the .par field; zero if it is not a number that fits an int. */
int parse_code( const std::string &tok )
{
  const double v = parse_num( tok );
  return (std::fabs( v ) < std::numeric_limits<int>::max()) ? static_cast<int>( v ) : 0;  //false for NaN
}//parse_code(...)


/** Best-effort serial number from a "# ..." comment line: the token following
 an "S/N", "SN" or "s/n" marker.  Returns "" when none is found. */
std::string serial_from_comment( const std::string &comment )
{
  const std::string lc = SpecUtils::to_lower_ascii_copy( comment );
  size_t pos = std::string::npos;
  size_t skip = 0;
  const size_t sn_slash = lc.find( "s/n" );
  const size_t sn_plain = lc.find( "sn" );
  if( sn_slash != std::string::npos )
  {
    pos = sn_slash;
    skip = 3;
  }else if( sn_plain != std::string::npos )
  {
    pos = sn_plain;
    skip = 2;
  }

  if( pos == std::string::npos )
    return "";

  size_t i = pos + skip;
  while( i < comment.size()
         && !std::isalnum( static_cast<unsigned char>(comment[i]) ) )
    ++i;
  std::string out;
  while( i < comment.size()
         && (std::isalnum( static_cast<unsigned char>(comment[i]) )
             || comment[i] == '-') )
  {
    out.push_back( comment[i] );
    ++i;
  }
  return out;
}//serial_from_comment(...)


/** Classifies a record from its D3 window, window slot and crystal shape (the role the Python
 `classify_detector` had).  Over the 68 records seen, every D3 = 0 one with an empty window slot is a
 standard coax with a thick (0.2-1.3 mm) Ge front contact - the p-type signature.  Every D3 > 0 one
 has a thin window, and its crystal shape splits it cleanly: length/diameter 0.83-1.37 for the
 thin-window coaxes (extended-range, reverse-electrode, n-type) and 0.33-0.56 for the BEGe, planar
 and Falcon units, so 0.7 separates them with margin either side.  (D3 = 0 coaxes reach down to
 0.53, so the shape test is only applied to thin-window records.) */
DetectorDef::Kind classify_detector( const DetectorDef &rec )
{
  const double d3 = rec.d3_window_diam_mm;
  const std::string slot1_mat = SpecUtils::to_lower_ascii_copy( rec.layers[1].material );

  if( (d3 == 0.0) || std::isnan( d3 ) )
    return slot1_mat.empty() ? DetectorDef::Kind::ThickWindowCoax : DetectorDef::Kind::Generic;

  const double length_over_diam = rec.d2_crystal_len_mm / rec.d1_crystal_diam_mm;
  return (length_over_diam >= 0.7) ? DetectorDef::Kind::ThinWindowCoax
                                   : DetectorDef::Kind::ThinWindowPlanar;
}//classify_detector(...)
}//anonymous namespace


std::vector<DetectorDef> parseDetectorTxt( std::istream &input )
{
  // Read all lines, stripping trailing CR/LF (files use CRLF).
  std::vector<std::string> lines;
  {
    std::string ln;
    while( std::getline( input, ln ) )
    {
      while( !ln.empty() && (ln.back() == '\r' || ln.back() == '\n') )
        ln.pop_back();
      lines.push_back( ln );
    }
  }

  std::vector<DetectorDef> recs;
  std::string pending_comment;
  size_t i = 0;

  auto ends_with_par = []( const std::string &tok ) -> bool
  {
    return SpecUtils::iends_with( tok, ".par" );
  };

  while( i < lines.size() )
  {
    std::string s = lines[i];
    SpecUtils::trim( s );
    if( s.empty() )
    {
      ++i;
      continue;
    }
    if( s[0] == '#' )
    {
      pending_comment = s;
      ++i;
      continue;
    }

    // A definition line: split on ',' and find the token ending in ".par".
    std::vector<std::string> parts;
    SpecUtils::split_no_delim_compress( parts, lines[i], "," );
    for( std::string &p : parts )
      SpecUtils::trim( p );

    size_t par_idx = parts.size();
    for( size_t k = 0; k < parts.size(); ++k )
    {
      if( ends_with_par( parts[k] ) )
      {
        par_idx = k;
        break;
      }
    }
    if( par_idx >= parts.size() )
    {
      ++i;
      continue;   // not a definition line
    }

    DetectorDef rec;
    rec.comment = pending_comment;
    rec.serial = serial_from_comment( pending_comment );
    pending_comment.clear();
    rec.name = parts.empty() ? std::string() : parts[0];
    rec.parFile = parts[par_idx];

    // Numeric fields between the name and the .par token: D1..D7 then the
    //  "26" type code (8 values in every observed file; keep whatever is there).
    //  A blank field is NaN, and does not move the ones after it.  Text in front
    //  of the 8 values is the rest of a name with a comma in it.
    size_t first_scalar = 1;
    while( ((first_scalar + 8) < par_idx) && std::isnan( parse_num( parts[first_scalar] ) ) )
      ++first_scalar;
    auto scalar = [&]( size_t idx ) -> double
    {
      return ((first_scalar + idx) < par_idx) ? parse_num( parts[first_scalar + idx] )
                                              : std::numeric_limits<double>::quiet_NaN();
    };
    rec.d1_crystal_diam_mm = scalar( 0 );
    rec.d2_crystal_len_mm  = scalar( 1 );
    rec.d3_window_diam_mm  = scalar( 2 );
    rec.d4_endcap_od_mm    = scalar( 3 );
    rec.d5_endcap_len_mm   = scalar( 4 );
    rec.d6_mm              = scalar( 5 );
    rec.d7_mm              = scalar( 6 );
    if( (first_scalar + 7) < par_idx )
      rec.typeCode = parse_code( parts[first_scalar + 7] );
    if( par_idx + 1 < parts.size() )
      rec.kCode = parse_code( parts[par_idx + 1] );

    ++i;

    // Layer lines: until a blank line, the next record's def line, or a
    //  trailing comment/banner.  A bare ",,," line is a kept empty slot.
    std::vector<LayerEntry> parsed_layers;
    while( i < lines.size() )
    {
      std::string trimmed = lines[i];
      SpecUtils::trim( trimmed );
      if( trimmed.empty() )
        break;
      if( trimmed[0] == '#' )
        break;

      std::vector<std::string> lp;
      SpecUtils::split_no_delim_compress( lp, lines[i], "," );
      for( std::string &p : lp )
        SpecUtils::trim( p );

      bool is_next_def = false;
      for( const std::string &p : lp )
        is_next_def |= ends_with_par( p );
      if( is_next_def )
        break;

      LayerEntry entry;
      entry.material = lp.empty() ? std::string() : lp[0];
      if( lp.size() > 1 )
      {
        const double th = parse_num( lp[1] );
        entry.thickness_mm = std::isnan( th ) ? 0.0 : th;
      }
      if( lp.size() > 2 )
      {
        const double de = parse_num( lp[2] );
        entry.density = std::isnan( de ) ? 0.0 : de;
      }
      parsed_layers.push_back( entry );
      ++i;
    }//while( layer lines )

    for( size_t k = 0; k < rec.layers.size() && k < parsed_layers.size(); ++k )
      rec.layers[k] = parsed_layers[k];

    rec.kind = classify_detector( rec );
    recs.push_back( std::move(rec) );
  }//while( i < lines.size() )

  return recs;
}//parseDetectorTxt(...)


DetectorDef selectDetectorDef( const std::vector<DetectorDef> &defs,
                               const std::string &parFileName )
{
  if( defs.empty() )
    throw std::runtime_error( "selectDetectorDef: no detector records were parsed." );

  const std::string want = SpecUtils::to_lower_ascii_copy(
                              SpecUtils::filename( parFileName ) );

  for( const DetectorDef &d : defs )
  {
    const std::string have = SpecUtils::to_lower_ascii_copy(
                                SpecUtils::filename( d.parFile ) );
    if( !want.empty() && have == want )
      return d;
  }

  if( defs.size() == 1 )
    return defs.front();

  throw std::runtime_error( "selectDetectorDef: none of the " + std::to_string(defs.size())
                            + " records match '" + parFileName + "'." );
}//selectDetectorDef(...)


bool isCandidateDetectorTxt( const std::string &headerText )
{
  // Guards against feeding the line parser a binary file.
  if( headerText.find( '\0' ) != std::string::npos )
    return false;

  std::istringstream strm( headerText );
  const std::vector<DetectorDef> defs = parseDetectorTxt( strm );
  for( const DetectorDef &def : defs )
  {
    if( (def.d1_crystal_diam_mm > 0.0) && (def.d2_crystal_len_mm > 0.0) )
      return true;  //NaN compares false, so both were present and positive
  }

  return false;
}//isCandidateDetectorTxt(...)


bool startsWithDetectorTxtComment( const std::string &headerText )
{
  const size_t start = SpecUtils::starts_with( headerText, "\xEF\xBB\xBF" ) ? 3 : 0;
  const size_t pos = headerText.find_first_not_of( " \t\r\n\v\f", start );
  return (pos != std::string::npos) && (headerText[pos] == '#');
}//startsWithDetectorTxtComment(...)


//=============================================================================
//  .PAR  (binary spatial-efficiency grid)   - a port of par_decode.py
//=============================================================================

ParFile parseParFile( const std::vector<uint8_t> &bytes )
{
  const size_t len = bytes.size();
  if( len < 32 )
    throw std::runtime_error( "parseParFile: file too small to be a parameter grid." );

  // Bounds-checked accessors into the byte buffer.
  auto need = [&]( size_t off, size_t n )
  {
    if( (off > len) || (n > (len - off)) )  //not `off + n > len`, which can wrap around
      throw std::runtime_error( "parseParFile: read past end of file (corrupt or truncated)." );
  };
  auto u16 = [&]( size_t o ){ need(o,2); return read_u16le( &bytes[o] ); };
  auto i32 = [&]( size_t o ){ need(o,4); return read_i32le( &bytes[o] ); };
  auto f32 = [&]( size_t o ){ need(o,4); return read_f32le( &bytes[o] ); };
  auto f64 = [&]( size_t o ){ need(o,8); return read_f64le( &bytes[o] ); };

  // Every record marker (a fixed double) sits `sm_marker_in_record` into its
  //  record; the marker offsets give the framing without hardcoding sizes.
  std::vector<size_t> markers;
  for( size_t o = 0; o + 8 <= len; ++o )
  {
    if( std::fabs( read_f64le( &bytes[o] ) - sm_record_marker ) < 1e-3 )
      markers.push_back( o );
  }
  if( markers.empty() )
    throw std::runtime_error( "parseParFile: no record markers found (not a recognized grid file)." );

  // A marker any earlier would put its record's start before the file's; the framing arithmetic
  //  below would wrap around.  (Real files have the energy table first, so it is far later.)
  if( markers[0] < (0x12 + sm_marker_in_record) )
    throw std::runtime_error( "parseParFile: record marker inside the header (not a recognized grid file)." );

  const size_t header_bytes = markers[0] - sm_marker_in_record;
  const size_t record_bytes = (markers.size() > 1)
                                ? (markers[1] - markers[0])
                                : (len - header_bytes);

  ParFile out;
  out.emin_keV = f64( 0x00 );
  out.emax_keV = f64( 0x08 );
  const uint16_t n = u16( 0x10 );
  if( n == 0 )
    throw std::runtime_error( "parseParFile: zero energies in header." );
  if( header_bytes < (0x12 + 8*static_cast<size_t>(n)) )
    throw std::runtime_error( "parseParFile: header too short for its energy table." );

  out.energies_keV.resize( n );
  for( uint16_t e = 0; e < n; ++e )
    out.energies_keV[e] = f64( 0x12 + 8 * e );

  // Size identity from the derived framing.
  if( len != header_bytes + static_cast<size_t>(n) * record_bytes )
    throw std::runtime_error( "parseParFile: size identity failed (header + N*record != file size)." );

  if( markers.size() != n )
    throw std::runtime_error( "parseParFile: marker count does not match the energy count." );

  // Energies must be strictly ascending (interpolation and PCHIP require it).
  for( uint16_t e = 0; e + 1 < n; ++e )
  {
    if( !(out.energies_keV[e] < out.energies_keV[e + 1]) )
      throw std::runtime_error( "parseParFile: energy grid is not strictly ascending." );
  }

  // Decode each record: a 28-byte header then nrows*ncols uint16, row-major.
  out.grids.resize( n );
  for( uint16_t e = 0; e < n; ++e )
  {
    const size_t rec_off = header_bytes + static_cast<size_t>(e) * record_bytes;

    ParGrid &g = out.grids[e];
    g.ncols = u16( rec_off + 0 );
    g.nrows = u16( rec_off + 2 );
    g.theta_step_rad = f32( rec_off + 12 );
    g.r_step = f32( rec_off + 24 );

    const double marker = f64( rec_off + sm_marker_in_record );
    if( std::fabs( marker - sm_record_marker ) > 1e-3 )
      throw std::runtime_error( "parseParFile: record marker missing (framing derivation failed)." );

    // Interpolation needs two rows and columns, and steps that give an index which fits an int.
    if( g.ncols < 2 || g.nrows < 2 )
      throw std::runtime_error( "parseParFile: degenerate grid dimensions." );
    if( !(g.theta_step_rad > 1.0e-6) || !(g.r_step > 1.0e-6)
        || !std::isfinite( g.theta_step_rad ) || !std::isfinite( g.r_step ) )
      throw std::runtime_error( "parseParFile: invalid grid step." );

    const size_t ncell = static_cast<size_t>(g.nrows) * g.ncols;
    if( 28 + 2 * ncell != record_bytes )
      throw std::runtime_error( "parseParFile: record grid size does not fill the record." );

    const size_t grid_off = rec_off + 28;
    need( grid_off, 2 * ncell );
    g.V.resize( ncell );
    for( size_t c = 0; c < ncell; ++c )
      g.V[c] = read_u16le( &bytes[grid_off + 2 * c] );
  }//for( each record )

  return out;
}//parseParFile( bytes )


ParFile parseParFile( const std::string &path )
{
  // Read the exact bytes (SpecUtils::load_file_data appends a trailing NUL,
  //  which would break the strict file-size identity check).
#ifdef _WIN32
  const std::wstring wpath = SpecUtils::convert_from_utf8_to_utf16( path );
  std::ifstream input( wpath.c_str(), std::ios::binary | std::ios::ate );
#else
  std::ifstream input( path.c_str(), std::ios::binary | std::ios::ate );
#endif
  if( !input.is_open() )
    throw std::runtime_error( "parseParFile: could not open '" + path + "'." );

  const std::streamsize size = input.tellg();
  if( size <= 0 )
    throw std::runtime_error( "parseParFile: '" + path + "' is empty." );
  input.seekg( 0, std::ios::beg );

  std::vector<uint8_t> bytes( static_cast<size_t>(size) );
  if( !input.read( reinterpret_cast<char *>(bytes.data()), size ) )
    throw std::runtime_error( "parseParFile: could not read '" + path + "'." );

  return parseParFile( bytes );
}//parseParFile( path )


bool isCandidateParFile( const uint8_t *header, const size_t headerLen, const size_t fileSize )
{
  if( !header || (headerLen < 0x12) || (fileSize < 32) )
    return false;

  // The limits are loose on purpose; they only need to reject text and other binary formats.  The
  //  lower energy bound matters for text: ASCII digits read as a double give a tiny positive value.
  const double emin = read_f64le( header + 0x00 );
  const double emax = read_f64le( header + 0x08 );
  if( !std::isfinite(emin) || !std::isfinite(emax)
      || (emin < 0.1) || (emax <= emin) || (emax > 1.0E5) )
    return false;

  const uint16_t n = read_u16le( header + 0x10 );
  if( (n < 1) || (n > 1000) || ((0x12 + 8*static_cast<size_t>(n)) >= fileSize) )
    return false;

  double prev = 0.0;
  for( size_t e = 0; (e < n) && ((0x12 + 8*(e + 1)) <= headerLen); ++e )
  {
    const double energy = read_f64le( header + 0x12 + 8*e );
    if( !std::isfinite(energy) || (energy <= prev) || (energy > 1.0E5) )
      return false;
    prev = energy;
  }

  return true;
}//isCandidateParFile(...)


//=============================================================================
//  ParEfficiency  - the ground-truth grid evaluator
//=============================================================================

namespace
{
/** Bilinear interpolation of one grid in (ln_d, theta), in the raw-V domain -
 exactly par_decode.py's `interp_grid`, except that "no data here" cells are
 excluded from the blend rather than being averaged in as if they were data.

 A cell of V == 0 is a SENTINEL, not a measurement: eff = 10^(-V/1000) would be
 exactly 1.0, i.e. 100% absolute efficiency, which no real geometry reaches.
 Those cells mark source positions INSIDE THE ENDCAP - physically unreachable,
 hence a sentinel rather than a number.  Re-expressing the zone boundary in
 cylindrical coords recovers the can to within the grid quantization (42.5 mm
 lateral vs a 43.8 mm endcap radius, 81.0 mm deep vs an 83.8 mm endcap length).
 The zone is energy-INDEPENDENT, is contiguous from the innermost row outward,
 and exists only behind the face plane: zero such cells at theta <= 90 deg, with
 onset at the first column past it (92.5 deg).

 Sentinels are excluded and the remaining weight renormalized, so approaching
 the body from outside degrades toward the nearest real data instead of jumping
 to 100%.  `all_sentinel` reports the case where there is no data to fall back
 on, letting callers refuse to serve a value rather than invent one;
 `sentinel_weight` is the share of the bilinear weight that fell on sentinels,
 i.e. how much of the answer is the renormalization's rather than the file's. */
double interp_grid_V( const ParGrid &g, const double ln_d, const double theta_rad,
                      bool *all_sentinel = nullptr, double *sentinel_weight = nullptr )
{
  const int nrows = static_cast<int>( g.nrows );
  const int ncols = static_cast<int>( g.ncols );

  const double row_f = ln_d / g.r_step;
  const double col_f = std::fabs( theta_rad ) / g.theta_step_rad;

  int r0 = static_cast<int>( row_f );
  int c0 = static_cast<int>( col_f );
  r0 = std::max( 0, std::min( r0, nrows - 2 ) );
  c0 = std::max( 0, std::min( c0, ncols - 2 ) );
  const int r1 = r0 + 1;
  const int c1 = c0 + 1;

  double fr = row_f - r0;
  double fc = col_f - c0;
  fr = std::max( 0.0, std::min( 1.0, fr ) );
  fc = std::max( 0.0, std::min( 1.0, fc ) );

  const double vs[4] = { static_cast<double>( g.V[r0 * ncols + c0] ),
                         static_cast<double>( g.V[r0 * ncols + c1] ),
                         static_cast<double>( g.V[r1 * ncols + c0] ),
                         static_cast<double>( g.V[r1 * ncols + c1] ) };
  const double ws[4] = { (1.0 - fr) * (1.0 - fc), (1.0 - fr) * fc,
                         fr * (1.0 - fc), fr * fc };

  double sum = 0.0, wsum = 0.0, wsent = 0.0;
  for( size_t i = 0; i < 4; ++i )
  {
    if( vs[i] == 0.0 )     // sentinel: inside the detector body, no data
    {
      wsent += ws[i];
      continue;
    }
    sum += ws[i] * vs[i];
    wsum += ws[i];
  }

  if( all_sentinel )
    *all_sentinel = (wsum <= 0.0);
  if( sentinel_weight )
    *sentinel_weight = wsent;

  if( wsum <= 0.0 )
    return 0.0;            // caller decides; 0 keeps the old (eff = 1) shape

  return sum / wsum;
}//interp_grid_V(...)
}//anonymous namespace


ParEfficiency::ParEfficiency( ParFile par )
  : m_par( std::move(par) )
{
  if( m_par.energies_keV.size() < 2 || m_par.grids.size() != m_par.energies_keV.size() )
    throw std::runtime_error( "ParEfficiency: need at least two parallel energy/grid entries." );
}//ParEfficiency(...)


double ParEfficiency::efficiency( double energy_keV, double dist_from_face_mm,
                                  double theta_rad, bool *no_data ) const
{
  const std::vector<double> &energies = m_par.energies_keV;
  const size_t ne = energies.size();

  const double ln_d = std::log( std::max( dist_from_face_mm, 1.0 ) );

  // Interpolated V at every energy node for this (distance, angle), then a
  //  shape-preserving monotone cubic (PCHIP) across ln(E).  Log-log is the same
  //  domain the reference tool uses; PCHIP (vs a plain cubic spline, which
  //  overshoots the low-E efficiency knee) is our deliberate, overshoot-safe
  //  choice.  We therefore differ from the reference ".ecc" between nodes, worst
  //  1.72% at 200 keV - the reference behaves like a local forward-quadratic in
  //  (V, ln E), and an independent Monte-Carlo arbiter says PCHIP is the more
  //  physical of the two.  Matching the reference more closely would mean being
  //  less physically accurate; see the DetectorEffG2kPar.h header for the
  //  measured comparison and the ~0.23% quantization floor on any such match.
  // The V == 0 sentinel zone is energy-independent (verified across the corpus:
  //  identical row extents at every energy node), so "no data" is a property of
  //  the position alone and any node reporting it means all of them do.
  std::vector<double> lnE( ne ), Vnode( ne );
  bool any_no_data = false;
  for( size_t e = 0; e < ne; ++e )
  {
    bool cell_no_data = false;
    lnE[e] = std::log( energies[e] );
    Vnode[e] = interp_grid_V( m_par.grids[e], ln_d, theta_rad, &cell_no_data );
    any_no_data |= cell_no_data;
  }

  if( no_data )
    *no_data = any_no_data;

  double V;
  if( ne == 1 )
  {
    V = Vnode[0];
  }else
  {
    const ceelo::Pchip curve( lnE, Vnode );      // clamps outside [Emin,Emax]
    V = curve( std::log( std::max( energy_keV, 1e-9 ) ) );
  }

  return std::pow( 10.0, -V / 1000.0 );
}//ParEfficiency::efficiency(...)


bool ParEfficiency::inNoDataZone( const double dist_from_face_mm, const double theta_rad ) const
{
  // The zone is energy-independent (see efficiency()), so the first grid speaks for all.  The
  //  explicit face-plane test keeps a point ON the plane out: the stored column step is a float a
  //  few 1e-8 rad short of 2.5 deg, so at exactly 90 deg the stencil carries ~1e-6 of weight on the
  //  92.5 deg column, sentinel or not.
  if( !(std::fabs( theta_rad ) > 0.5 * 3.14159265358979323846) )
    return false;

  double sentinel_weight = 0.0;
  interp_grid_V( m_par.grids.front(), std::log( std::max( dist_from_face_mm, 1.0 ) ), theta_rad,
                 nullptr, &sentinel_weight );
  return (sentinel_weight > 0.0);
}//ParEfficiency::inNoDataZone(...)


double ParEfficiency::airTransmission( double energy_keV, double dist_mm,
                                       double pressure_atm ) const
{
  if( pressure_atm <= 0.0 )
    return 1.0;

  // Rayleigh (coherent) scatter is EXCLUDED from the removal coefficient: it is
  //  elastic, so a deflected photon still arrives at full energy and still
  //  lands in the full-energy peak.  Over an air path it is a redirection, not
  //  a removal, and for a detector subtending a small solid angle the in- and
  //  out-scatter very nearly cancel.  Three independent reasons this is right:
  //   * Measured.  The corpus has PAIRED air/vacuum runs at the same position,
  //     so `ecc_air/ecc_vac` isolates the reference tool's air factor exactly
  //     (grid, spatial and energy interpolation all cancel).  Fitting
  //     -ln(T) = d*(mu_noRS + w*mu_rs) over 45-2000 keV at 15/20/100/250/999.9
  //     mm gives w ~ 0, not w = 1: rms residual 0.0007-0.008% at w=0 versus
  //     0.0007-0.066% at w=1, the gap growing with path length exactly as a
  //     mu error must.
  //   * Physical.  This is CeeLo's own position - see AirAttenuation::
  //     AnalyticNoScatter ("excludes Rayleigh (isotropic cancellation
  //     argument)") and fep_survival_removal_mu() = mu_total - mu_rs - f*mu_cs.
  //   * Consistent.  InterSpec's own transmission_length_coefficient_air()
  //     already omits it (MassAttenuationTool returns 0 for RayleighScatter).
  //  The second-order effect - elastic deflection lengthening the remaining
  //  path - is negligible in air: CeeLo's rayleigh_deflection_loss_fraction()
  //  gives h ~ 0.03 at 45 keV over 1 m, i.e. a 0.009% loss (0.16% even at
  //  10 m).  It only matters for thick high-Z layers, not for air.
  //  Including mu_rs would UNDER-report efficiency (-0.28% at 45 keV/1 m,
  //  -1.4% at 5 m), biasing any derived activity high.
  //
  // The coefficients are 1/cm at the reference dry-air density; linear
  //  attenuation scales with density, i.e. with pressure.
  static const ceelo::Material air = ceelo::make_Air();
  const ceelo::MacroscopicXS xs = air.macroscopic_xs( energy_keV / 1000.0 ); // MeV
  const double mu_per_cm = xs.mu_total() - xs.mu_rs;
  const double d_cm = dist_mm / 10.0;
  return std::exp( -mu_per_cm * pressure_atm * d_cm );
}//ParEfficiency::airTransmission(...)


//=============================================================================
//  CeeLo geometry + response builder  (no Monte Carlo)
//=============================================================================

namespace
{
/** Builds a MaterialSpec for a layer-stack material token.

 The tokens are elemental symbols, so rather than keep a hand-written table of
 the ones our sample files happen to use, we resolve the symbol through
 SandiaDecay (which knows every element, and rejects non-elements - "brass",
 "air", "mylar" and friends all return null).  That matters: a hand table
 silently dropped a whole magnesium endcap on a detector in the sample set,
 which is the sort of thing that only shows up when someone imports a detector
 nobody tested with.

 Density comes from the file, which supplies one on every layer line seen; only
 if it is absent do we need a fallback, and then we use CeeLo's built-in for the
 handful of shielding elements it ships (also picking up their exact reference
 densities) and otherwise fail rather than invent a number.  Returns false for
 anything unresolvable - see the caller, which surfaces the skipped layer.

 The one exception to "tokens are elements" is stainless steel (e.g., "304SS"),
 which GENIE accepts and some housings use; it is matched to a nominal 304 or
 316 alloy composition (mid-range of the ASTM A240 limits) before the element
 lookup. */
bool material_for_token( const std::string &token_in, double parsed_density,
                         ceelo::MaterialSpec &out )
{
  const std::string t = SpecUtils::to_lower_ascii_copy( token_in );
  if( t.empty() )
    return false;

  // Stainless steel: spelling varies ("304SS", "SS-304", "304L", "stainless"), so compare with
  //  separators removed.  Plain "ss" / "stainless" is taken as 304, the common default.
  {
    std::string s;
    for( const char c : t )
    {
      if( (c != '-') && (c != '_') && (c != ' ') )
        s += c;
    }

    const bool is_316 = (s == "316") || (s == "316l") || (s == "316ss") || (s == "316lss")
                        || (s == "ss316") || (s == "ss316l");
    const bool is_304 = (s == "304") || (s == "304l") || (s == "304ss") || (s == "304lss")
                        || (s == "ss304") || (s == "ss304l") || (s == "ss")
                        || (s == "stainless") || (s == "stainlesssteel");
    if( is_304 || is_316 )
    {
      out = ceelo::MaterialSpec();
      out.name = is_316 ? "SS316" : "SS304";
      out.density_g_per_cm3 = (parsed_density > 0.0) ? parsed_density : 8.0;
      if( is_316 )   // Fe bal, Cr 17, Ni 12, Mo 2.5, Mn 2 (wt%)
        out.composition = { {26, 0.665}, {24, 0.17}, {28, 0.12}, {42, 0.025}, {25, 0.02} };
      else           // Fe bal, Cr 19, Ni 9, Mn 2 (wt%)
        out.composition = { {26, 0.70}, {24, 0.19}, {28, 0.09}, {25, 0.02} };
      return true;
    }
  }

  // The file's own density wins; these are the fallbacks when it has none.
  // `make_HPGe` is also how the crystal itself is specified, so a "ge" layer
  //  must map to the same MaterialSpec name or the material table de-dupe
  //  (by name) would add a second, near-identical germanium.
  const ceelo::Material *fallback = nullptr;
  static const ceelo::Material ge = ceelo::make_HPGe();
  static const ceelo::Material al = ceelo::make_Aluminum();
  static const ceelo::Material cu = ceelo::make_Copper();
  static const ceelo::Material fe = ceelo::make_Iron();
  static const ceelo::Material sn = ceelo::make_Tin();
  static const ceelo::Material pb = ceelo::make_Lead();
  static const ceelo::Material w  = ceelo::make_Tungsten();
  if( t == "ge" ) fallback = &ge;
  else if( t == "al" ) fallback = &al;
  else if( t == "cu" ) fallback = &cu;
  else if( t == "fe" ) fallback = &fe;
  else if( t == "sn" ) fallback = &sn;
  else if( t == "pb" ) fallback = &pb;
  else if( t == "w" ) fallback = &w;

  if( fallback && !(parsed_density > 0.0) )
  {
    out = ceelo::MaterialSpec::from( *fallback );
    return true;
  }

  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
  const SandiaDecay::Element * const el = db ? db->element( t ) : nullptr;
  if( !el || (el->atomicNumber <= 0) || (el->atomicNumber > 255) )
    return false;

  if( !(parsed_density > 0.0) )
    return false;      //an element we have no reference density for

  out = ceelo::MaterialSpec();
  out.name = fallback ? fallback->name() : el->symbol;
  out.density_g_per_cm3 = parsed_density;
  out.composition.push_back(
      ceelo::MaterialComponent{ static_cast<uint8_t>(el->atomicNumber), 1.0 } );
  return true;
}//material_for_token(...)


/** Drops geometry features until the descriptor is buildable.  Extends
 CeeLoUtils::relaxGeometryFeatures (fillet / round-tip) by also dropping a bore
 hole that does not fit - legitimate here because the bore is an estimate not
 present in DETECTOR.txt, and the node identity cancels the kernel anyway. */
void sanitize_geometry( ceelo::GeometryDescriptor &gd )
{
  std::vector<std::string> warnings;
  CeeLoUtils::relaxGeometryFeatures( gd, warnings );

  if( !gd.problems().empty() && gd.bore )
  {
    gd.bore.reset();
    CeeLoUtils::relaxGeometryFeatures( gd, warnings );
  }

  if( !gd.problems().empty() && gd.bullet_radius_cm != 0.0 )
    gd.bullet_radius_cm = 0.0;

  const std::vector<ceelo::GeometryProblem> remaining = gd.problems();
  if( !remaining.empty() )
  {
    std::string msg = "makeDrf: the crystal geometry is unusable:";
    for( const ceelo::GeometryProblem p : remaining )
      msg += std::string(" ") + ceelo::to_string( p );
    throw std::runtime_error( msg );
  }
}//sanitize_geometry(...)


/** Subdivision density below `sm_resample_split_keV`, in samples per decade.
 Above the split the mu grid's own 45/decade sampling is left to carry the axis;
 the measured cost of going finer up there is nil (see the band table in the
 header), because `ln_eta` is nearly flat over 60-7000 keV. */
const double sm_resample_per_decade = 240.0;

/** Below this energy the ln-E criterion densifies; above it the mu grid alone
 sets the spacing.  Bounding insertion also bounds the change to the already
 validated high-energy region: Pchip's derivative at node j depends only on the
 slopes m[j-1] and m[j], so inserting nodes strictly below j perturbs the
 interpolant only out to the next node above j - one interval. */
const double sm_resample_split_keV = 60.0;

/** Maximum change in tau = mu_pe(crystal)*t_dead permitted across one interval.
 This is the "cross-section x dead-layer" criterion; see `response_energy_axis`
 for why it is the one that matters at an absorption edge. */
const double sm_resample_tau_step = 0.5;

/** Ceiling on the subdivision of any ONE interval, so a pathological mu table
 cannot demand a runaway axis.  The Ge K-edge - the most violent feature in the
 corpus - asks for ~43 at `sm_resample_tau_step`. */
const size_t sm_max_nodes_per_interval = 64;

/** The uniform distance ladder, before the near-field window is subdivided. */
const size_t sm_ladder_base_rungs = 36;

/** Each base interval overlapping [`sm_ladder_lo_cm`, `sm_ladder_hi_cm`] is split
 into `sm_ladder_subdiv` geometric pieces; every base rung is kept, so the ladder
 is a strict SUPERSET of the uniform one.  See `distance_ladder`. */
const size_t sm_ladder_subdiv = 3;
const double sm_ladder_lo_cm = 2.0;
const double sm_ladder_hi_cm = 30.0;


/** The response's energy axis.

 The response does not store the grid: it stores `ln_eta = ln(eps/K)` and
 multiplies `K(E)` back in at eval time.  That makes the factorization exact at
 every node regardless of how well `K` models the detector, so ALL of the error
 is interpolation between nodes - and the axis' only job is to resolve every
 feature of the integrand.  Densifying introduces no new assumption because
 `ParEfficiency::efficiency` is evaluable at any energy (it PCHIPs the grid
 internally), so each added node gets a true value and the table CONVERGES to the
 grid's own curve rather than relocating the error.

 What the features actually are, measured rather than assumed:

 (1) `ln eps` is piecewise cubic with knots at the FILE's nodes - keep those.

 (2) `ln K` has a KINK at every energy in the stored `MuTable`s: `MuTable::eval`
     is log-log LINEAR between its samples, so the cross-section curve the kernel
     integrates is only piecewise smooth, and `ln_eta` inherits every kink.  A
     dense-but-misaligned axis is then approximating a function with interior
     kinks - which no amount of density fixes cheaply.  Adopting the mu grid as
     nodes turns those kinks into node points and is nearly free: it also brings
     `MuTable::sample`'s own edge flank pairs along with it, so no separate
     K-edge flank logic is needed.

 (3) Across an absorption edge `mu_pe` jumps by ~7x, and `K` carries that through
     the dead layer as `exp(-mu_pe*t_dead)`: for Ge at 11.107 keV, tau =
     mu_pe*t_dead goes 3.3 -> 24, and `K` falls by 10 decades across a window
     +-4.4 eV wide.  In ln E that window is 8e-4 wide, so ANY uniform ln-E
     density either misses it or pays for that density everywhere.  The fix is a
     second criterion in the natural variable - tau itself, the cross-section
     times the dead layer - which demands nodes in proportion to how much
     attenuation changes rather than to how much energy changes.  It is
     self-limiting: tau < 0.05 above 100 keV, so it costs nothing there, and it
     needs no list of edge energies because an edge IS a jump in tau.
     Measured on the corpus' Ge detector, the residual AT the edge:
     4.806 with ln-E density alone (796 nodes), 0.0018 with the tau criterion
     (225 nodes) - better accuracy from fewer nodes.

 So: nodes = file nodes + mu-table energies, each interval then subdivided
 geometrically into `max(m_lnE, m_tau)` pieces.

 The rule is FIXED, not residual-adaptive, and that is deliberate: the node set
 is serialized, `content_hash()` hashes the serialized content, and DRF identity (and
 parent-hash lineage) is that hash - so a residual-vs-tolerance rule would let
 one ULP of libm difference flip a node in or out and give the same `.PAR` a
 different identity on macOS vs Windows.  This rule depends only on the file's
 nodes, the mu tables and two constants, so it is bit-reproducible by
 construction.

 Only INTERIOR nodes are ever added: Pchip clamps outside its node range and the
 grid has no data outside the file's range, so the endpoints stay the file's. */
std::vector<double> response_energy_axis( const std::vector<double> &file_energies,
                                         const std::vector<double> &mu_energies,
                                         const std::function<double(double)> &tau )
{
  // Strict ascent for Pchip; also what keeps a mu sample that coincides with a
  //  file node from becoming a duplicate.  Well below any real feature width -
  //  the narrowest thing here is an edge flank pair at 8e-4 in ln E.
  const double kMinSepLn = 1.0e-8;

  if( file_energies.size() < 2 )
    return file_energies;

  const double e_first = file_energies.front();
  const double e_last = file_energies.back();

  std::vector<double> nodes = file_energies;
  for( const double E : mu_energies )
  {
    if( E > e_first && E < e_last )
      nodes.push_back( E );
  }

  const auto ascending = []( std::vector<double> &v, const double min_sep_ln )
  {
    std::sort( v.begin(), v.end() );
    std::vector<double> uniq;
    uniq.reserve( v.size() );
    for( const double E : v )
    {
      if( uniq.empty() || (std::log( E / uniq.back() ) > min_sep_ln) )
        uniq.push_back( E );
    }
    v.swap( uniq );
  };

  ascending( nodes, kMinSepLn );

  const double h = std::log(10.0) / sm_resample_per_decade;

  std::vector<double> out = nodes;
  for( size_t i = 0; (i + 1) < nodes.size(); ++i )
  {
    const double e_lo = nodes[i];
    const double e_hi = nodes[i+1];
    const double span = std::log( e_hi / e_lo );

    // (a) smooth-background criterion, only below the split.
    size_t m = 1;
    if( e_lo < sm_resample_split_keV )
      m = static_cast<size_t>( std::max( 1.0, std::ceil( span/h - 1.0e-9 ) ) );

    // (b) cross-section x dead-layer criterion, everywhere (it is self-limiting).
    const double d_tau = std::fabs( tau( e_hi ) - tau( e_lo ) );
    m = std::max( m, static_cast<size_t>( std::max( 1.0,
                        std::ceil( d_tau/sm_resample_tau_step - 1.0e-9 ) ) ) );

    m = std::min( m, sm_max_nodes_per_interval );

    for( size_t k = 1; k < m; ++k )
      out.push_back( e_lo * std::exp( span * static_cast<double>(k)
                                      / static_cast<double>(m) ) );
  }

  ascending( out, kMinSepLn );

  // Endpoints must be the file's exactly - the grid has no data outside its
  //  range, and Pchip clamps flat there.
  out.front() = e_first;
  out.back() = e_last;

  return out;
}//response_energy_axis(...)


/** Every `sm_near_field_energy_stride`-th node of the eta axis is kept for the
 near-field table, on top of the file's own nodes which are ALWAYS kept. */
const size_t sm_near_field_energy_stride = 8;


/** The near-field table's energy axis: a SUBSET of the eta axis that always
 contains every one of the file's own energy nodes.

 Two facts make this the right shape, and neither is obvious:

 (1) It may be a subset at all.  Step 7 writes
     `ln_n = ln(eps/K) - eta.eval_ln(E, ct, 0)`, reading the far term back
     through the same call eval time makes, so the two tables' axes need not
     agree: at every near-field node the far term cancels identically whatever
     the eta axis is.  (Measured: the node identity holds to ~1e-15 for every
     subset tried.)  `ln_n` costs `ne*nc*nd` while eta costs `ne*nc`, so the
     near field is ~nd times the price per energy node - making it the axis
     worth trimming, and eta the one to leave dense.

 (2) It must contain the file's nodes.  `ParEfficiency` PCHIPs the grid between
     the file's ~20 stored energies, so those are exactly where the target's
     energy KINKS are, and `NearFieldModel` interpolates energy LINEARLY in
     ln E (`ln_boost` is unsegmented linear) - which is exact at a kink it lands
     on and only first-order accurate across one it straddles.  Measured on the
     corpus' Ge detector at a fixed position, a stride subset that skipped the
     898 keV file node erred by -1.34% there while its neighbouring file nodes
     sat at +0.03% to +0.4%; including all 20 removes that whole family of
     errors for 20 planes.  It is also why simply adding density does not help:
     4x more nodes placed off the kinks left the residual at ~0.19%.

 Stride nodes between them carry the smooth remainder.  A stride of 8 measured
 rms 0.00085 against the file's own stored (quantized) content - below the file's
 +-1 LSB of 0.1152%, so this axis' own RMS contribution is at the storage floor.
 Note that is an rms claim about this axis only: the WORST on-lattice error still
 sits at 2.4-6.7x the LSB over the bands >= 45 keV (10-30x at 22-45 keV) and is
 method-limited, by the distance ladder above ~45 keV and by the sheared angular
 feature below it.  See the header. */
std::vector<double> near_field_energy_axis( const std::vector<double> &eta_energies,
                                           const std::vector<double> &file_energies )
{
  assert( !eta_energies.empty() );

  // The eta axis was seeded WITH the file's nodes, so each file node is present
  //  in it exactly; find it by value rather than assuming an index, because the
  //  resample inserts a variable number of nodes between them.
  const auto nearest_eta = [&eta_energies]( const double E ) -> double
  {
    double best = eta_energies.front();
    double best_dist = std::fabs( std::log( best / E ) );
    for( const double a : eta_energies )
    {
      const double dist = std::fabs( std::log( a / E ) );
      if( dist < best_dist )
      {
        best_dist = dist;
        best = a;
      }
    }
    return best;
  };

  std::vector<double> out;
  out.reserve( file_energies.size() + eta_energies.size()/sm_near_field_energy_stride + 2 );

  for( const double E : file_energies )
    out.push_back( nearest_eta( E ) );

  for( size_t i = 0; i < eta_energies.size(); i += sm_near_field_energy_stride )
    out.push_back( eta_energies[i] );

  // Endpoints: Pchip clamps flat outside its range, so the near-field span must
  //  cover eta's or a query near either end would leave the near term frozen.
  out.push_back( eta_energies.front() );
  out.push_back( eta_energies.back() );

  std::sort( out.begin(), out.end() );
  std::vector<double> uniq;
  uniq.reserve( out.size() );
  for( const double E : out )
  {
    if( uniq.empty() || (std::log( E / uniq.back() ) > 1.0e-8) )
      uniq.push_back( E );
  }

  assert( uniq.size() >= 2 );
  assert( uniq.front() == eta_energies.front() );
  assert( uniq.back() == eta_energies.back() );

  return uniq;
}//near_field_energy_axis(...)


/** The near-field distance ladder: a uniform log ladder over [d_min, d_ref], with
 the intervals that overlap [`sm_ladder_lo_cm`, `sm_ladder_hi_cm`] subdivided.

 Why a superset rather than a graded ladder.  The error scales as the square of
 the rung spacing measured in grid rows (the target is bilinear in raw V, so it
 has a kink on every one of the file's 440 radial rows).  Two regions need
 different spacings: inside ~5 cm the crystal/face frame translation makes `ln_n`
 strongly curved, and beyond it the falloff is nearly 1/r^2 where `V` is linear in
 ln d and even a coarse ladder is exact.  Grading at a fixed rung count was
 measured and is a bad trade - it MOVES rungs out of the near-contact region
 (11 below 5 cm became 5) and made that region ~8x worse to buy ~2x in the middle.
 Inserting rungs instead keeps every base node, and because Pchip's derivative at
 node j depends only on the slopes m[j-1] and m[j], nodes added above an interval
 cannot perturb the interpolant below it: when the window opened at 5 cm, the
 region below it came out bit-identical to the uniform ladder.

 Why the window closes at 30 cm.  Past there the response is 1/r^2 to within the
 file's own quantization, so subdividing buys nothing measurable and `ln_n` is
 `ne*nc*nd` - the dominant serialized block.  Extending the window to `d_ref`
 was measured: identical accuracy in every band, 26 more rungs.

 Why it opens at 2 cm.  A few cm out at grazing angles a source passes the corner
 of the MODELLED can (the crystal plus its side shells, narrower than the real
 one), where the kernel changes steeply while the grid does not, so ln(eps/K)
 carries a step there one base rung wide: on DET1381 it rises 9.4 -> 15.3 in ln
 between the 4.1 and 4.9 cm rungs at 10 keV.  Opening the window at 5 cm left
 those rungs at the base spacing, and the worst near-contact on-lattice error at
 10 keV at 185%; from 2 cm it is 83%, and most bands from 16 keV up fell 2-4x
 (22-32 keV, whose worst is at 5 cm, did not move; one DET06 band rose, 0.026 ->
 0.048, inside its gate), for 10 rungs (+15% serialized, both corpus detectors).
 Opening it at the ladder floor measured the same worst errors for +37%.  The
 worst errors at d >= 5 cm and theta <= 75 deg were unchanged in every band.

 `sm_ladder_subdiv` is 3 because the achieved worst error is not monotone in it -
 the rung phase against the file's fixed 3.03%-per-row grid matters as much as the
 spacing, and no crystal-frame ladder can align with face-frame rows anyway (the
 frame translation is d-dependent).  3 measured best across the corpus; 2 and 4
 both leave a high-energy off-axis band above 1%.
 */
std::vector<double> distance_ladder( const double d_min_cm, const double d_ref_cm )
{
  assert( d_min_cm > 0.0 && d_ref_cm > d_min_cm );

  std::vector<double> base( sm_ladder_base_rungs );
  for( size_t i = 0; i < sm_ladder_base_rungs; ++i )
  {
    const double f = static_cast<double>(i) / (sm_ladder_base_rungs - 1);
    base[i] = std::exp( std::log(d_min_cm)
                        + f * (std::log(d_ref_cm) - std::log(d_min_cm)) );
  }
  // Both ends assigned exactly, not left to exp(log(x)): that round-trip is NOT
  //  an identity in IEEE double (it misses by 1 ULP for ~6% of values in the
  //  d_min range these detectors produce), and the top rung being exactly
  //  d_ref_cm is what makes ln_n == 0 there.
  base.front() = d_min_cm;
  base.back() = d_ref_cm;

  std::vector<double> out;
  out.reserve( sm_ladder_base_rungs * sm_ladder_subdiv );
  for( size_t i = 0; i + 1 < base.size(); ++i )
  {
    out.push_back( base[i] );

    // Overlap, not containment: the interval STRADDLING the window edge must be
    //  subdivided too, else a query just inside the window sits in a full-width
    //  interval.  Measured - it pinned one band's worst error to the same value
    //  across a 2.3x refinement.
    if( (base[i+1] < sm_ladder_lo_cm) || (base[i] > sm_ladder_hi_cm) )
      continue;

    for( size_t k = 1; k < sm_ladder_subdiv; ++k )
      out.push_back( std::exp( std::log(base[i])
                     + (static_cast<double>(k)/sm_ladder_subdiv)
                       * std::log(base[i+1]/base[i]) ) );
  }
  out.push_back( base.back() );

  // Every base rung is pushed, so `>= base_rungs` would hold whatever subdivision
  //  did; assert that subdivision actually happened when the window is in play.
  assert( out.size() == sm_ladder_base_rungs
          || (d_min_cm < sm_ladder_hi_cm && d_ref_cm > sm_ladder_lo_cm
              && out.size() > sm_ladder_base_rungs) );
  assert( out.front() == d_min_cm );
  assert( out.back() == d_ref_cm );
#if( PERFORM_DEVELOPER_CHECKS )
  for( size_t i = 1; i < out.size(); ++i )
    assert( out[i] > out[i-1] );
#endif

  return out;
}//distance_ladder(...)


}//anonymous namespace


/** Reuses only the field->CeeLo structure of the research prototype; every number comes from
 `def`.  Bore + fillet are not in DETECTOR.txt, so conservative defaults are used (and dropped by
 sanitize_geometry if they don't fit).

 Appends to `warnings` for any housing layer that could not be modeled, so the omission reaches the
 user instead of vanishing (see makeDrf, which folds these into the DRF description). */
ceelo::GeometryDescriptor geometryFromDetectorDef( const DetectorDef &def,
                                                   std::vector<std::string> &warnings )
{
  using namespace ceelo;

  const double diam_mm = def.d1_crystal_diam_mm;
  const double len_mm = def.d2_crystal_len_mm;
  if( !(diam_mm > 0.0) || !(len_mm > 0.0) )
    throw std::runtime_error( "makeDrf: DETECTOR.txt is missing the crystal diameter/length." );

  // A field that is blank, or not a number, is NaN; it has no part in the geometry below.
  std::string missing;
  for( const std::pair<double,const char *> &field
       : { std::make_pair( def.d3_window_diam_mm, "window diameter" ),
           std::make_pair( def.d5_endcap_len_mm, "endcap length" ),
           std::make_pair( def.d6_mm, "D6 field" ),
           std::make_pair( def.d7_mm, "depth of the crystal behind the endcap" ) } )
  {
    if( std::isnan( field.first ) )
      missing += std::string( missing.empty() ? "" : ", " ) + field.second;
  }
  if( !missing.empty() )
    warnings.push_back( "DETECTOR.txt has no value for: " + missing + "; the geometry is made without" );

  const double radius_cm = 0.05 * diam_mm;    // (diam/2)/10
  const double length_cm = 0.1 * len_mm;

  GeometryDescriptor gd;
  gd.set_dimensions( CylinderDims{ radius_cm, length_cm } );
  gd.reference_point = ReferencePoint::EndcapFront;

  // Material table, deduped by name; HPGe (crystal) is index 0.
  std::vector<std::string> mat_names;
  auto add_material = [&]( const MaterialSpec &spec ) -> int
  {
    for( size_t i = 0; i < gd.materials.size(); ++i )
    {
      if( gd.materials[i].name == spec.name )
        return static_cast<int>( i );
    }
    gd.materials.push_back( spec );
    return static_cast<int>( gd.materials.size() - 1 );
  };

  gd.crystal_material_index = add_material( MaterialSpec::from( make_HPGe() ) );

  // Dead layers are the Ge entries in slots 0 / 3 / 6 (front / side / back).  Like the housing
  //  below, they are already in the grid; here they only shape the crystal solid.
  const double dead_front_cm = 0.1 * def.layers[0].thickness_mm;
  const double dead_side_cm  = 0.1 * def.layers[3].thickness_mm;
  const double dead_back_cm  = 0.1 * def.layers[6].thickness_mm;
  if( dead_front_cm > 0.0 || dead_side_cm > 0.0 || dead_back_cm > 0.0 )
    gd.dead_layer = DeadLayerConfig{ dead_front_cm, dead_side_cm, dead_back_cm };

  // The crystal face sits D7 behind the endcap's outer face, window and endcap (slots 1, 2)
  //  included, so only the remainder is vacuum; this is what the grids' near field says (see the
  //  header).  A front layer add_housing cannot model is left out, so its thickness is vacuum too,
  //  keeping the crystal at D7.  The side gap, D7 - D6, is the prototype's and is zero whenever
  //  D6 == D7, as on every standard coax; its meaning is unknown.  The gap layer is also the vacuum
  //  behind the crystal, out to where the endcap length (D5) puts the back of the can - given its
  //  back thickness once every layer is in place, below.
  double front_stack_mm = 0.0;
  for( const int slot : { 1, 2 } )
  {
    const LayerEntry &le = def.layers[slot];
    MaterialSpec spec;
    if( !le.material.empty() && (le.thickness_mm > 0.0)
        && material_for_token( le.material, le.density, spec ) )
      front_stack_mm += le.thickness_mm;
  }
  const double front_gap_cm = 0.1 * std::max( 0.0, def.d7_mm - front_stack_mm );
  const double side_gap_cm = 0.1 * std::max( 0.0, def.d7_mm - def.d6_mm );
  MaterialSpec vac;
  vac.name = "Vacuum";
  vac.density_g_per_cm3 = 1.0e-25;
  vac.composition.push_back( MaterialComponent{ 1, 1.0 } );
  const bool have_gap_layer = (front_gap_cm > 0.0) || (side_gap_cm > 0.0);
  if( have_gap_layer )
  {
    LayerSpec gap;
    gap.material_index = add_material( vac );
    gap.front_thickness_cm = front_gap_cm;
    gap.side_thickness_cm = side_gap_cm;
    gap.z_start_cm = 0.0;
    gap.z_end_cm = length_cm;
    gd.layers.push_back( gap );
  }

  // Housing layers: front path uses slots 1,2 (front thickness); back path slots
  //  7,8 (back plates, inside the side walls); side path slots 4,5 (side
  //  thickness).  The grid already contains all of them; they enter only the
  //  kernel and the geometry.
  enum class Path { Front, Back, Side };
  std::vector<std::pair<size_t,double>> back_plates;   //(layer index, back thickness cm)
  auto add_housing = [&]( int slot, const Path path )
  {
    const LayerEntry &le = def.layers[slot];
    if( le.material.empty() || !(le.thickness_mm > 0.0) )
      return;
    MaterialSpec spec;
    if( !material_for_token( le.material, le.density, spec ) )
    {
      // Not fatal - the grid holds the true efficiency at its own nodes either
      //  way - but it does degrade the kernel that shapes the between-node and
      //  near-field model, so say so rather than drop it silently.
      warnings.push_back( "layer material '" + le.material + "' ("
                          + SpecUtils::printCompact( le.thickness_mm, 4 )
                          + " mm) is not a recognized element or alloy, so that layer is"
                            " not modeled" );
      return;
    }
    const int idx = add_material( spec );
    LayerSpec ls;
    ls.material_index = idx;
    ls.front_thickness_cm = (path == Path::Front) ? (0.1 * le.thickness_mm) : 0.0;
    ls.side_thickness_cm  = (path == Path::Side) ? (0.1 * le.thickness_mm) : 0.0;
    ls.z_start_cm = 0.0;
    ls.z_end_cm = length_cm;
    if( path == Path::Back )
      back_plates.emplace_back( gd.layers.size(), 0.1 * le.thickness_mm );
    gd.layers.push_back( ls );
  };
  add_housing( 1, Path::Front );   // front window
  add_housing( 2, Path::Front );   // front endcap
  add_housing( 7, Path::Back );    // back absorber / liner
  add_housing( 8, Path::Back );    // back of the can
  add_housing( 4, Path::Side );    // side absorber / liner
  add_housing( 5, Path::Side );    // side casing

  // The endcap length (D5, from the face) puts the back of the can, so whatever it leaves
  //  behind the crystal and the back plates is vacuum - the gap layer's back, or a gap of its
  //  own when there is no gap layer.  Innermost first: each back moves everything outside it.
  double back_plates_cm = 0.0;
  for( const std::pair<size_t,double> &bp : back_plates )
    back_plates_cm += bp.second;
  const double gap_back_cm = 0.1 * def.d5_endcap_len_mm - gd.endcap_front_offset_cm()
                             - length_cm - back_plates_cm;
  if( gap_back_cm > 0.0 )
  {
    if( !have_gap_layer )
    {
      LayerSpec gap;
      gap.material_index = add_material( vac );
      gap.z_start_cm = 0.0;
      gap.z_end_cm = length_cm;
      gd.layers.insert( gd.layers.begin(), gap );
      for( std::pair<size_t,double> &bp : back_plates )
        bp.first += 1;
    }
    gd.set_layer_back_thickness_cm( 0, gap_back_cm );
  }//if( the can reaches past the crystal and its back plates )
  for( const std::pair<size_t,double> &bp : back_plates )
    gd.set_layer_back_thickness_cm( bp.first, bp.second );

  // Bore hole + fillet: not in DETECTOR.txt.  Add a conservative coaxial bore
  //  for the coaxial families only; sanitize_geometry drops it if it doesn't
  //  fit (safe - the node identity cancels the kernel).  BEGe and planar
  //  crystals have no bore.
  if( (def.kind == DetectorDef::Kind::ThickWindowCoax || def.kind == DetectorDef::Kind::ThinWindowCoax)
      && length_cm > 1.5 )
  {
    const double bore_depth_cm = std::max( 0.5, length_cm - 0.8 );
    gd.bore = BoreHoleConfig{ 0.4, bore_depth_cm, true };
  }
  gd.bullet_radius_cm = 0.8;

  sanitize_geometry( gd );
  return gd;
}//geometryFromDetectorDef(...)


std::shared_ptr<DetectorPeakResponse> makeDrf( const ParFile &par, const DetectorDef &def )
{
  using namespace ceelo;

  if( par.energies_keV.size() < 2 || par.grids.size() != par.energies_keV.size() )
    throw std::runtime_error( "makeDrf: the parameter grid has fewer than two energies." );

  const std::vector<double> &file_energies = par.energies_keV;

  // ---- 1) Geometry from the parsed record ---------------------------------
  std::vector<std::string> geom_warnings;
  GeometryDescriptor gd = geometryFromDetectorDef( def, geom_warnings );

  // ---- 2) Response shell + stored mu tables (self-contained) --------------
  // The mu tables are sampled BEFORE the energy axis is built, because the axis
  //  is derived from them: `MuTable::eval` is log-log linear between samples, so
  //  ln K kinks at each one, and the axis adopts those energies as nodes.
  auto resp = std::make_shared<DetectorResponse>();
  resp->descriptor = gd;
  for( size_t i = 0; i < gd.materials.size(); ++i )
    resp->mu_tables.push_back( MuTable::sample( gd.materials[i].to_material(),
                                                static_cast<int>(i) ) );

  // ---- 3) The response's energy axis --------------------------------------
  // The K-edges in play are decided by the FILE's range (crystal_k_edges' 1.02 /
  //  0.98 retention margins are applied to whatever range it is handed), so both
  //  the edges and the response's energy axis derive from `file_energies`.  See
  //  `response_energy_axis` for what the axis resolves and why the rule is fixed
  //  rather than residual-adaptive.
  const std::vector<double> edges = gd.crystal_k_edges( file_energies.front(),
                                                       file_energies.back() );

  std::vector<double> mu_energies;
  for( const MuTable &t : resp->mu_tables )
    mu_energies.insert( mu_energies.end(), t.energy_keV.begin(), t.energy_keV.end() );

  // tau = mu_pe(crystal) * front dead layer: the "cross-section x dead-layer"
  //  curve.  This is what `ln K` is exponential in at low energy, so it is the
  //  variable an absorption edge is a jump IN - which is how the axis finds the
  //  edges without being told where they are.  Zero if the descriptor carries no
  //  dead layer, in which case the criterion simply never fires.
  const ceelo::MuTable *crystal_mu = nullptr;
  for( const MuTable &t : resp->mu_tables )
  {
    if( t.material_index == gd.crystal_material_index )
      crystal_mu = &t;
  }

  const double t_dead_cm = gd.dead_layer ? gd.dead_layer->front : 0.0;
  const std::function<double(double)> tau_of_E
      = [crystal_mu,t_dead_cm]( const double E ) -> double {
          return crystal_mu ? (crystal_mu->eval(E).mu_pe * t_dead_cm) : 0.0;
        };

  const std::vector<double> energies = response_energy_axis( file_energies,
                                                             mu_energies, tau_of_E );
  const size_t ne = energies.size();

  assert( ne >= file_energies.size() );
  assert( energies.front() == file_energies.front() );
  assert( energies.back() == file_energies.back() );

#if( PERFORM_DEVELOPER_CHECKS )
  {
    // The axis must be strictly ascending, and every K-edge segment must hold at
    //  least two nodes - a lone-node segment is what `EtaTable::finalize()` can
    //  only represent as a constant stub, which freezes ln_eta on one side of the
    //  edge and fabricates a discontinuity that exists nowhere in the file.
    //  `MuTable::sample` puts a flank pair at each edge and the axis adopts them,
    //  so this holds by construction; the check is here because the consequence
    //  of it not holding is silent and severe.
    for( size_t i = 1; i < ne; ++i )
      assert( energies[i] > energies[i-1] );

    for( const double edge : edges )
    {
      size_t below = 0, above = 0;
      for( const double E : energies )
      {
        if( E < edge ) ++below;
        else if( E > edge ) ++above;
      }

      if( below < 2 || above < 2 )
      {
        log_developer_error( __func__, ("makeDrf: K-edge at "
              + std::to_string(edge) + " keV has " + std::to_string(below)
              + " node(s) below and " + std::to_string(above) + " above; EtaTable"
              " needs >= 2 per segment or finalize() builds a constant stub and"
              " fabricates a discontinuity at the edge.").c_str() );
        assert( 0 );
      }
    }//for( const double edge : edges )
  }
#endif

  resp->provenance.method = ProductionMethod::CurveTransfer;   // no Monte Carlo
  resp->provenance.profile = ResponseProfile::General;         // we carry a near model
  resp->provenance.kernel_n_rays = 2048;
  resp->provenance.detector_name = def.name;
  // The FILE's range, not the response axis'.  They are identical (the axis only
  //  ever adds interior nodes) but validity is a property of the characterization.
  resp->provenance.valid_e_min_keV = file_energies.front();
  resp->provenance.valid_e_max_keV = file_energies.back();
  // min_distance_cm is set in step 7, once the near-field ladder's floor is
  //  known: it is that floor, so a closer query is flagged rather than served
  //  from an extrapolation of the bottom node.

  resp->finalize();   // builds geometry + material->mu lookups (empty tables tolerated)

  const ParEfficiency parEff( par );

  // Angular nodes: cosines of the grid's polar columns on [0, 90 deg], stored
  //  ascending in cos(theta) (theta=90 -> 0 first ... theta=0 -> 1 last).  The
  //  same node set is shared by eta_fep and near_field so the far term cancels.
  //  The file stores the step as a float, so 90 deg is a few 1e-8 rad off a multiple of it: the
  //  tolerance keeps the 90 deg column, and its cosine is snapped to exactly 0 - else a query in
  //  the face plane (cos = 0) lies outside the nodes and is flagged as clamped.
  const double theta_step = par.grids.front().theta_step_rad;
  const double half_pi = 0.5 * 3.14159265358979323846;
  size_t nhalf = static_cast<size_t>( std::floor( half_pi / theta_step + 1.0e-4 ) ) + 1;
  nhalf = std::min<size_t>( nhalf, par.grids.front().ncols );
  if( nhalf < 2 )
    throw std::runtime_error( "makeDrf: too few angular columns to build a response." );

  std::vector<double> cos_thetas( nhalf );
  for( size_t j = 0; j < nhalf; ++j )
  {
    const double angle = static_cast<double>( nhalf - 1 - j ) * theta_step;
    cos_thetas[j] = (std::fabs( angle - half_pi ) < 1.0e-4*theta_step) ? 0.0 : std::cos( angle );
  }
  const size_t nc = cos_thetas.size();

  // Far reference (crystal frame) beyond the largest expected query distance,
  //  so every corpus query lands inside the filled near-field region.
  const double d_ref_cm = 300.0;
  const Eigen::Vector3d face = CeeLoUtils::detectorFacePosition( gd );

  // Convert a crystal-frame source position to the grid's face-frame index.
  //  The grid is SPHERICAL: the row is the RADIAL range |v| from the endcap-face
  //  centre to the source, and the column is the polar angle from the axis.  It
  //  is NOT the axial height (the perpendicular projection -v.z()); see the
  //  header's "distance-axis convention" note for the three independent lines of
  //  evidence.  On the axis the two coincide, which is why on-axis points match
  //  under either reading.
  auto face_sample = [&]( const Eigen::Vector3d &src, double &d_face_mm, double &theta_face )
  {
    const Eigen::Vector3d v = src - face;
    const double n = v.norm();
    d_face_mm = n * 10.0;   // radial range from the face centre (mm)
    theta_face = (n > 0.0) ? std::acos( std::max( -1.0, std::min( 1.0, -v.z() / n ) ) ) : 0.0;
  };

  // The grid's columns past 90 deg - beside and behind the detector - become the eta table's side &
  //  back nodes (cos theta < 0, ascending: 180 deg first).  EtaTable interpolates them apart from
  //  the front nodes, so the front evaluates exactly as it would without them; there is no
  //  near-field table behind the face plane, where the kernel carries the distance dependence.  A
  //  180 deg column is snapped to exactly -1 for the same reason the 90 deg one is snapped to 0.
  std::vector<double> back_cos_thetas;
  for( size_t j = par.grids.front().ncols; j > nhalf; --j )
  {
    const double angle = static_cast<double>( j - 1 ) * theta_step;
    if( angle > 2.0*half_pi + 1.0e-4*theta_step )
      continue;
    back_cos_thetas.push_back( (std::fabs( angle - 2.0*half_pi ) < 1.0e-4*theta_step) ? -1.0
                                                                                      : std::cos( angle ) );
  }
  const size_t nb = back_cos_thetas.size();

  // ---- 6) eta_fep at the far reference; cache ln_eta for the near term ------
  EtaTable &eta = resp->eta_fep;
  eta.energies_keV = energies;
  eta.cos_thetas = back_cos_thetas;
  eta.cos_thetas.insert( eta.cos_thetas.end(), cos_thetas.begin(), cos_thetas.end() );
  eta.phis_deg.clear();
  eta.edges_keV = edges;
  eta.ln_eta.assign( ne * (nb + nc), 0.0 );
  eta.frac_sigma.assign( ne * (nb + nc), 0.0 );

  for( size_t c = 0; c < (nb + nc); ++c )
  {
    const Eigen::Vector3d src = source_position( d_ref_cm, eta.cos_thetas[c], 0.0 );
    const ApertureQuadrature q = resp->make_quadrature( src );   // energy-independent

    double d_face_mm = 0.0, theta_face = 0.0;
    face_sample( src, d_face_mm, theta_face );

    for( size_t e = 0; e < ne; ++e )
    {
      const double E = energies[e];
      const double K = resp->kernel_K( E, q, MuChoice::Total );
      const double eps = parEff.efficiency( E, d_face_mm, theta_face );
      eta.ln_eta[eta.index( e, c, 0 )] = std::log( std::max( eps, 1e-300 ) / std::max( K, 1e-300 ) );
    }
  }//for( each cos-theta )
  eta.finalize();

  // ---- 7) Near field: reproduce close-in points via the node identity ------
  // Distance ladder (crystal frame), geometric from near-contact up to the far
  //  reference; the top node coincides with the far reference so ln_N -> 0 there.
  //
  // The floor must clear the ENDCAP FACE PLANE, not merely be small.  The ladder
  //  is in the crystal frame while the grid is indexed in the face frame, and
  //  those origins differ by `endcap_front_offset_cm`.  Writing the face-frame
  //  offset vector as v = src - face, its length is minimized on-axis:
  //      |v|^2 = d^2 - 2*d*cos(theta)*off + off^2   ->   |v| = |d - off| at theta=0,
  //  so a ladder node with d < off sits BEHIND the face plane: the radial range
  //  collapses toward zero (clamping onto the grid's 1 mm bottom row) and
  //  `theta_face` flips past 90 deg - on-axis at d=0.3 cm with off=0.37 cm it
  //  reaches 180 deg.  Such nodes are not merely inaccurate, they are anchors of
  //  the PCHIP ladder, so they corrupt legitimate neighbouring queries too:
  //  measured before this floor existed, dispatch disagreed with the raw grid by
  //  158% at 2 cm and 27% at 5 cm, and returned FEP efficiencies near 0.6 at
  //  7 MeV - physically impossible for this crystal, and unflagged.
  //
  // Flooring d at off + margin makes |v| >= margin everywhere on the ladder.
  //  The margin is in the FACE frame and is kept well above the grid's 1 mm
  //  bottom row so the closest node still lands on real data rather than the
  //  row clamp.
  //
  // What the floor does NOT fix: the ladder is keyed on crystal-frame
  //  (d, cos_theta) - those are the axes `common_eval` reduces a query to - while
  //  the value at each node is read from the grid in face-frame coords.  The map
  //  between the frames is a translation by `off`, which is near-identity in the
  //  far field but strongly nonlinear once d ~ off: grazing ladder columns reach
  //  theta_face of ~123 deg (real grid data beside the can - `interp_grid_V` does
  //  not clamp at 90 deg - and inside it, see the fill below).  So ln_n, expressed
  //  on the crystal-frame axes it is interpolated over, has curvature near contact
  //  that this lattice resolves only as well as its rung spacing allows.
  //
  // Why the ladder is dense, and denser over the near field.  The grid stores 440
  //  radial rows at 3.03% each, and `interp_grid_V` is bilinear in raw V, so the
  //  target is piecewise linear with a kink on EVERY row: a rung spanning many
  //  rows cannot reproduce it.  The original 18 rungs left ~10 rows per rung and
  //  measured 0.0107 worst against the file's own stored content; 36 uniform gives
  //  0.0100, and 36 + a subdivided [5,30] cm window gives 0.0060 for the bands
  //  where the file carries real signal.  `distance_ladder` documents why the
  //  window is where the rungs go, why adding rather than moving them, and why it
  //  has since been opened at 2 cm.
  const double d_face_margin_cm = 0.2;   // >= 2 mm of face-frame standoff
  const double d_min_cm = -face.z() + d_face_margin_cm;   // face is (0,0,-offset)
  const std::vector<double> dists_cm = distance_ladder( d_min_cm, d_ref_cm );
  const size_t nd = dists_cm.size();

  // The near field carries its own, coarser energy axis - a subset of eta's that
  //  keeps every file node.  See `near_field_energy_axis` for why a subset is
  //  exact here (the far term is read back through eta, so it cancels at every
  //  near-field node whatever eta's axis is) and why the file's nodes are the
  //  ones that must survive (they are the target's energy kinks, and `ln_boost`
  //  is linear in ln E).
  const std::vector<double> nf_energies
      = near_field_energy_axis( energies, file_energies );
  const size_t nf_ne = nf_energies.size();
  assert( nf_ne >= file_energies.size() );
  assert( nf_ne <= ne );

  NearFieldModel &nf = resp->near_field;
  nf.energies_keV = nf_energies;
  nf.cos_thetas = cos_thetas;
  nf.dists_cm = dists_cm;
  nf.ln_n.assign( nf_ne * nc * nd, 0.0 );
  nf.frac_sigma.assign( nf_ne * nc * nd, 0.0 );

  // The far term to subtract, evaluated through the SAME call eval time makes -
  //  `eta_fep.eval_ln` - at the near field's own energies.  That identity is what
  //  makes a subset axis exact: `eps_fep_at` adds this term back, so whatever eta
  //  interpolates to here cancels to the last bit at every near-field node.
  std::vector<double> nf_ln_eta_far( nf_ne * nc, 0.0 );
  for( size_t c = 0; c < nc; ++c )
  {
    for( size_t e = 0; e < nf_ne; ++e )
    {
      bool clamped = false;
      nf_ln_eta_far[e * nc + c]
          = resp->eta_fep.eval_ln( nf_energies[e], cos_thetas[c], 0.0, clamped );
    }
  }

  // Rungs inside the endcap are read at the endcap face in front of them.
  //
  // The grid's V == 0 no-data zone is the ENDCAP VOLUME itself - source positions
  //  inside the housing, which are physically unreachable, so the reference tool
  //  stores a sentinel instead of a number.  Converting the zone's boundary from
  //  the grid's (radial, theta) into cylindrical coords recovers the can: lateral
  //  extent 42.5 mm vs the 43.8 mm endcap radius, depth 81.0 mm vs the 83.8 mm
  //  endcap length (DET06: 31.9 vs 38.1 mm, and 111.3 vs 133.4 mm).  It
  //  therefore only exists behind the face plane - zero such cells at
  //  theta <= 90 deg, onset at 92.5 deg.
  //
  // The crystal-frame ladder reaches into it: a grazing column's rungs map up to
  //  `off` behind the face plane, and where their grid stencil touches the zone
  //  (ParEfficiency::inNoDataZone) neither factor of ln(eps/K) describes them.
  //  Their eps is no data at all or, where the stencil only partly touches it,
  //  `interp_grid_V`'s blend renormalized onto the face-plane column; their K is
  //  for a source embedded in the modelled front window.  Yet these rungs anchor
  //  the interpolation of real queries on and near the face plane, so each is
  //  filled from the nearest position the file does characterize - the face-plane
  //  point at the same lateral offset, eps and K both taken there - which carries
  //  ln(eps/K) across the plane.  Its sigma stays inflated, since the file says
  //  nothing about the rung's own position.
  //
  // Measured on DET1381 at its worst near-contact locus - on the face plane,
  //  3.5 cm out, where 32 keV read 21% low.  That was the former rule, which filled
  //  partly-touching rungs as data.  Holding them radially instead, as the
  //  all-sentinel rungs were, made the near-contact band worsts 2-8x WORSE: they
  //  are anchors, not dead weight.  The projection gives -9% there, and -0.4% with
  //  the ladder window opened at 2 cm.  Holding the all-sentinel rungs moved no
  //  probe, but it was not the exact truncation it was described as: Pchip zeroes
  //  its derivative at a node beside a flat run, which reshapes the interval above
  //  the first valid rung too.  One rule now covers both.
  //
  // Only the grazing columns are affected - the on-axis ladder still reaches 2 mm
  //  from the endcap face: 119 of 2516 rungs on one corpus detector, 151 of 2590
  //  on the other.
  size_t n_in_endcap = 0;
  for( size_t c = 0; c < nc; ++c )
  {
    for( size_t di = 0; di < nd; ++di )
    {
      const Eigen::Vector3d src = source_position( dists_cm[di], cos_thetas[c], 0.0 );

      double d_face_mm = 0.0, theta_face = 0.0;
      face_sample( src, d_face_mm, theta_face );

      // Every rung must clear the endcap face by the margin; the d_min_cm floor
      //  above guarantees it.  theta_face is deliberately NOT bounded by 90 deg:
      //  translating a grazing near-contact point into the face frame
      //  legitimately swings it behind the face plane, and beside the can the
      //  grid carries real columns out there (its span is the full 180 deg).
      assert( d_face_mm >= 10.0 * 0.5 * d_face_margin_cm );

      // Inside the endcap: sample the face-plane point in front of the rung, built exactly as a
      //  90 deg query is, so the rung and the queries it anchors see the same kernel there.
      const bool in_endcap = parEff.inNoDataZone( d_face_mm, theta_face );
      const Eigen::Vector3d at = in_endcap
          ? CeeLoUtils::sourcePositionFromFace( gd, half_pi, 0.0,
                                                std::hypot( src.x() - face.x(), src.y() - face.y() ) )
          : src;
      if( in_endcap )
      {
        ++n_in_endcap;
        face_sample( at, d_face_mm, theta_face );
      }

      const ApertureQuadrature q = resp->make_quadrature( at );
      for( size_t e = 0; e < nf_ne; ++e )
      {
        const double E = nf_energies[e];
        const double K = resp->kernel_K( E, q, MuChoice::Total );
        const double eps = parEff.efficiency( E, d_face_mm, theta_face );
        const double ln_ratio = std::log( std::max( eps, 1e-300 ) / std::max( K, 1e-300 ) );
        const size_t idx = nf.index( e, c, di );
        nf.ln_n[idx] = ln_ratio - nf_ln_eta_far[e * nc + c];
        nf.frac_sigma[idx] = in_endcap ? 1.0 : 0.0;   // 100%: the rung's own position is uncharacterized
      }
    }//for( each distance )
  }//for( each cos-theta )

  if( n_in_endcap )
    geom_warnings.push_back( std::to_string(n_in_endcap) + " of " + std::to_string(nc * nd)
                             + " near-field rungs lie inside the endcap, where the file does"
                             " not characterize the efficiency (grazing angles at close range"
                             " only), and are read at the endcap face in front of them" );

  // Near gate covers the whole filled region (break at the far reference), so
  //  every query inside d_ref_cm picks up the near-field term.
  nf.break_cos_thetas = { 0.0, 1.0 };
  // Size this off the tables themselves rather than off `ne`: `breakpoint_d_cm`
  //  answers 0.0 on a size mismatch, with no error and no flag, which silently
  //  disables the entire near-field term.  Nothing downstream would notice.
  nf.break_d_cm.assign( nf.energies_keV.size() * nf.break_cos_thetas.size(), d_ref_cm );
  nf.finalize();

  // ... and check it, because that failure mode is otherwise invisible.  The
  //  probe energy is off the break table's own axis on purpose (that table is
  //  keyed on `nf.energies_keV`, a subset of `energies`), so the answer comes out
  //  of the bilinear blend rather than off a node - and blending equal values is
  //  not bit-exact in IEEE double.  A relative tolerance is therefore the right
  //  test: the failure being guarded against returns 0.0, not 300 +- 1 ULP.
  assert( std::fabs( nf.breakpoint_d_cm( energies[ne/2], 1.0 ) - d_ref_cm )
          <= 1.0e-9 * d_ref_cm );

  // Below the ladder's first node there is no data to interpolate, only the
  //  bottom-node extrapolation `ln_boost` clamps to - and a source that close is
  //  at or inside the endcap.  Record the floor so the validity limit travels
  //  with the response (it is serialized, and callers can read it).
  //
  // NOTE this does NOT by itself make such a query come back flagged: the only
  //  `NearFieldUnmodeled` path (DetectorResponse.cpp, the d < d_gate branch)
  //  fires when `near_field` is EMPTY, and ours never is.  min_distance_cm only
  //  widens d_gate, i.e. which queries take the near-field branch at all.  An
  //  honest flag for close/grazing queries still needs to be added - see the
  //  no-data (endcap-volume) note in the ladder fill above.
  //
  // Also note d_min_cm is a floor on the ON-AXIS reach only, not a validity
  //  radius: it is measured along the axis from the CRYSTAL-face origin (CeeLo's
  //  frame, as every provenance distance is - CeeLoUtils::faceDistanceFromCrystalOrigin
  //  converts it for display), whereas the
  //  no-data region is the endcap CAN (~42 mm lateral, ~81 mm deep on DET1381).
  //  A point further than d_min_cm from the face centre can therefore still be
  //  inside the housing once it is past 90 deg - validity off-axis is bounded by
  //  the can's envelope, not by a sphere of radius d_min_cm.  Measured first
  //  valid radial range versus face-frame polar angle (DET1381): 1 mm at
  //  0-90 deg, then 42 mm at 95-100 deg, 50 mm at 120 deg, 84 mm at 150 deg.
  resp->provenance.min_distance_cm = d_min_cm;

  // ---- 8) Total efficiency: NOT characterized by these files ---------------
  // The grid is full-energy-peak only, so there is nothing to build a total
  //  efficiency from.  Say so explicitly: the default `KernelExact` tier would
  //  serve the KERNEL's total - the first-interaction probability through the
  //  descriptor (housing included), with no scatter, escape or peak-to-total
  //  physics - and callers cannot distinguish that from a verified total.  It is
  //  not a small error either; at low energy the kernel falls below this
  //  response's own FEP efficiency, which is impossible.  `NotCharacterized` makes eps_total
  //  refuse, which in turn makes `hasAnyTotalEfficiencyInfo()` false, so
  //  cascade summing correctly declines to run on this DRF.
  resp->tot_eff.tier = TotEffTier::NotCharacterized;
  resp->tot_eff.finalize();

  // ---- Attach to a DetectorPeakResponse ------------------------------------
  auto drf = std::make_shared<DetectorPeakResponse>();

  std::string name = def.name;
  if( name.empty() )
    name = SpecUtils::filename( def.parFile );
  // Whether a total efficiency is available is NOT stated here: one can be attached later
  //  (attachTotalEfficiency), and the DRF displays say so from the response itself.
  std::string descrip = "Imported from a detector-characterization parameter file";
  if( !def.serial.empty() )
    descrip += " (S/N " + def.serial + ")";
  descrip += ".";
  for( const std::string &w : geom_warnings )
    descrip += "  Note: " + w + ".";

  drf->setName( name );
  drf->setDescription( descrip );
  drf->setDrfSource( DetectorPeakResponse::DrfSource::CharacterizationParFile );

  // The active crystal face sits the endcap-front offset (D7) plus the front dead layer behind the
  //  face.  Only flat-disk paths read it (the response places the crystal itself); without it they
  //  put the crystal AT the endcap face.  (setLegacyEfficiencyFromResponse sets the same value.)
  drf->setDetectorSetback( CeeLoUtils::activeFaceSetback( gd ) * PhysicalUnits::cm );

  // Sample an on-axis far-field legacy curve so the DRF is valid/serializable
  //  even without the CeeLo response (setEfficiencyPoints sets the energy range
  //  from the sampled points; the DRF source we just set is preserved).
  const std::shared_ptr<const DetectorResponse> const_resp = resp;
  CeeLoUtils::setLegacyEfficiencyFromResponse( *drf, const_resp );

  // With a CeeLo response attached its descriptor is authoritative, so the
  //  explicit setGeometry is redundant; kept for the response-less code path.
  drf->setGeometry( std::make_shared<const GeometryDescriptor>( gd ) );
  drf->setCeeloResponse( const_resp );

  return drf;
}//makeDrf(...)


bool isGridResponse( const std::shared_ptr<const ceelo::DetectorResponse> &resp )
{
  return resp
         && (resp->provenance.method == ceelo::ProductionMethod::CurveTransfer)
         && !resp->model_transfer.has_value()
         && !resp->near_field.empty();
}//isGridResponse(...)


double gridReferenceDistanceCm( const ceelo::GeometryDescriptor &gd )
{
  return std::max( 50.0, 10.0 * gd.transverse_half_extent() );
}//gridReferenceDistanceCm(...)


std::vector<ceelo::GroundingPoint> groundingPoints( const ceelo::DetectorResponse &grid,
                                                    double dist_from_face_cm )
{
  if( dist_from_face_cm <= 0.0 )
    dist_from_face_cm = gridReferenceDistanceCm( grid.descriptor );

  double e_lo = grid.provenance.valid_e_min_keV, e_hi = grid.provenance.valid_e_max_keV;
  if( !(e_lo > 0.0) || !(e_hi > e_lo) )
    throw std::runtime_error( "groundingPoints: the response has no validated energy range." );

  // Log-spaced, plus flanks either side of each crystal K-edge - a transfer anchored on these
  //  segments its eta at the edges but gets nodes only at anchor energies (as CeeLoUtils'
  //  curve anchors do).
  const int n_samples = 24;
  std::vector<double> energies;
  for( int i = 0; i < n_samples; ++i )
    energies.push_back( e_lo * std::pow( e_hi/e_lo, double(i)/(n_samples - 1) ) );

  for( const double edge : grid.descriptor.crystal_k_edges( e_lo, e_hi ) )
  {
    const double below = edge * (1.0 - 1.0e-3), above = edge * (1.0 + 1.0e-3);
    if( (below > e_lo) && (above < e_hi) )
    {
      energies.push_back( below );
      energies.push_back( above );
    }
  }

  std::sort( begin(energies), end(energies) );
  energies.erase( std::unique( begin(energies), end(energies) ), end(energies) );

  const Eigen::Vector3d pos = CeeLoUtils::sourcePositionFromFace( grid.descriptor, 0.0, 0.0,
                                                                  dist_from_face_cm );
  const ceelo::ApertureQuadrature quad = grid.make_quadrature( pos );

  std::vector<ceelo::GroundingPoint> answer;
  for( const double energy : energies )
  {
    const ceelo::EffResult res = grid.eps_fep_at( energy, pos, quad );
    if( !(res.value > 0.0) || !std::isfinite( res.value ) )
      continue;

    ceelo::GroundingPoint gp;
    gp.energy_keV = energy;
    gp.measured_eff = res.value;
    gp.frac_stat_sigma = std::max( CeeLoUtils::sm_min_anchor_frac_sigma, res.sigma / res.value );
    gp.frac_cert_sigma = 0.0;
    gp.source_key = "imported-grid";
    gp.distance_cm = dist_from_face_cm;
    gp.cos_theta = 1.0;
    answer.push_back( std::move(gp) );
  }//for( const double energy : energies )

  return answer;
}//groundingPoints(...)


std::shared_ptr<ceelo::DetectorResponse> attachTotalEfficiency( const ceelo::DetectorResponse &grid,
                                                                const ceelo::DetectorResponse *donor )
{
  using namespace ceelo;

  if( donor && !donor->tot_eff.characterized() )
    throw std::runtime_error( "attachTotalEfficiency: the donor response has no total efficiency." );

  // The grounding k(E) multiplies the FEP as well, so a grid - whose FEP must stay the file's -
  //  never carries one.
  if( !grid.grounding.empty() )
    throw std::runtime_error( "attachTotalEfficiency: the grid response carries a grounding." );

  // DetectorResponse is non-copyable; its XML codec round trips exactly.
  const std::shared_ptr<DetectorResponse> resp = DetectorResponse::from_xml_string( grid.to_xml_string() );

  resp->tot_eff = TotEffPayload{};
  if( !donor )
  {
    resp->tot_eff.tier = TotEffTier::NotCharacterized;
    resp->tot_eff.finalize();
    return resp;
  }

  // The total is the grid's FEP times the donor's own total/FEP at the same physical point: the
  //  donor - a Monte Carlo of the user's, possibly edited, geometry - supplies only its total-to-peak
  //  ratio, in which whatever its geometry gets wrong largely cancels, and the grid stays the
  //  authority for the FEP.  (Carrying the donor's total itself, rescaled by an on-axis
  //  k(E) = grid / MC from grounding, failed wherever the two geometries differ by more than k's
  //  interpolation between energies can follow: a lead layer put totals above 1 between them.)  Any
  //  grounding the donor carries is dropped: k cancels in an EtaTotTable ratio, but scales only the
  //  FEP of the compact tiers.
  const std::shared_ptr<DetectorResponse> mc = DetectorResponse::from_xml_string( donor->to_xml_string() );
  mc->grounding = GroundingBlock{};

  // The data-derived part of a fractional sigma; the model floors are re-applied at eval time from
  //  `floors`, copied below.
  const auto data_frac = []( const EffResult &r ) -> double {
    return std::sqrt( std::max( 0.0, r.sigma*r.sigma - r.sigma_model*r.sigma_model ) ) / r.value;
  };

  // ln( total / FEP ) of the donor at `pos`, and its fractional sigma; false where it refuses the
  //  point (behind its face plane).  An EtaTotTable's total and FEP share one kernel, so their
  //  kernel-free prefactors give the ratio exactly, without tracing it.  The compact tiers' total has
  //  its own (No-Rayleigh) kernel, so their ratio comes from the efficiencies where they are nonzero;
  //  where nothing reaches the crystal (a kernel underflowing to 0, e.g. ~1 cm of lead at 15 keV),
  //  from the prefactors too - coarser, as their total prefactor (1, or b(E)) leaves out how the two
  //  kernels differ.
  const bool kernel_free_ratio = (mc->tot_eff.tier == TotEffTier::EtaTotTable);
  const auto donor_ln_ratio = [&mc,&data_frac,kernel_free_ratio]( const double energy, const Eigen::Vector3d &pos,
                                                const ApertureQuadrature &q, double &ln_r, double &frac ) -> bool {
    EffResult tot = kernel_free_ratio ? mc->total_prefactor( energy, pos, q ) : mc->eps_total_at( energy, pos, q );
    EffResult fep = kernel_free_ratio ? mc->fep_prefactor( energy, pos, q ) : mc->eps_fep_at( energy, pos, q );
    if( (tot.flag == ResponseFlag::NeedsMc) || (fep.flag == ResponseFlag::NeedsMc) )
      return false;

    if( !kernel_free_ratio && (!(tot.value > 0.0) || !(fep.value > 0.0)) )
    {
      tot = mc->total_prefactor( energy, pos, q );
      fep = mc->fep_prefactor( energy, pos, q );
      if( !(tot.value > 0.0) || !(fep.value > 0.0) )
        return false;
    }

    ln_r = std::log( tot.value ) - std::log( fep.value );
    frac = std::max( data_frac( tot ), data_frac( fep ) );  //one Monte Carlo: correlated, not added
    return std::isfinite( ln_r ) && std::isfinite( frac );
  };//donor_ln_ratio

  // ln of the grid's FEP at `pos` without its kernel - so defined even where that underflows - and
  //  its fractional sigma.  Without its efficiency scale too, which eps_total applies on top of
  //  eta_tot just as eps_fep does on top of eta_fep.
  const auto grid_ln_fep = [&resp,&data_frac]( const double energy, const Eigen::Vector3d &pos,
                                               const ApertureQuadrature &q, double &ln_f, double &frac ) -> bool {
    const EffResult f = resp->fep_prefactor( energy, pos, q );
    if( (f.flag == ResponseFlag::NeedsMc) || !(f.value > 0.0) )
      return false;
    ln_f = std::log( f.value / resp->efficiency_scale );
    frac = data_frac( f );
    return std::isfinite( ln_f ) && std::isfinite( frac );
  };//grid_ln_fep

  // eps_tot = exp(eta_tot) * K_grid (the EtaTotTable form, with no grounding), on the grid's own
  //  eta_fep nodes - known-valid for this crystal, K-edge flanks included - at the far-field pin;
  //  everywhere closer, the distance table below.  The grid's FEP there is its prefactor * K_grid,
  //  so eta_tot is the log of prefactor * ratio.
  //  The grid's side & back nodes (cos theta < 0) are kept only when the donor's total is
  //  characterized there too; otherwise its extrapolated total/FEP would be stored as if it were data.
  const EtaTable &fep = resp->eta_fep;
  EtaTable &eta = resp->tot_eff.eta_tot;
  resp->tot_eff.tier = TotEffTier::EtaTotTable;
  const EtaTable &donor_tot = mc->tot_eff.eta_tot;
  const bool donor_covers_back = (mc->tot_eff.tier != TotEffTier::EtaTotTable)
                                 || donor_tot.is_angle_flat()
                                 || (!donor_tot.cos_thetas.empty() && (donor_tot.cos_thetas.front() < 0.0));
  eta.energies_keV = fep.energies_keV;
  for( const double ct : fep.cos_thetas )
  {
    if( donor_covers_back || !(ct < 0.0) )
      eta.cos_thetas.push_back( ct );
  }
  eta.phis_deg.clear();
  eta.edges_keV = fep.edges_keV;

  const size_t ne = eta.energies_keV.size(), nc = eta.cos_thetas.size();
  eta.ln_eta.assign( ne * nc, 0.0 );
  eta.frac_sigma.assign( ne * nc, 0.0 );
  std::vector<bool> valid( ne * nc, false );

  // Nodes are keyed in the grid's crystal frame (what a query is reduced to), on a sphere about the
  //  crystal-face origin; the donor is asked about the same physical point - the same place relative
  //  to the endcap face, whatever its own crystal offset.
  const double off_grid = resp->descriptor.endcap_front_offset_cm();
  const double off_donor = mc->descriptor.endcap_front_offset_cm();
  const double a_cm = resp->descriptor.transverse_half_extent();
  const double d_ref_cm = std::max( 1000.0 * a_cm, 100.0 );

  const auto donor_position = [off_grid,off_donor]( const Eigen::Vector3d &grid_pos ) -> Eigen::Vector3d {
    Eigen::Vector3d donor_pos = grid_pos;
    donor_pos.z() -= (off_donor - off_grid);
    return donor_pos;
  };

  const auto node_positions = [&]( const size_t c, Eigen::Vector3d &grid_pos, Eigen::Vector3d &donor_pos ){
    grid_pos = source_position( d_ref_cm, eta.cos_thetas[c], 0.0 );
    donor_pos = donor_position( grid_pos );
  };

  for( size_t c = 0; c < nc; ++c )
  {
    Eigen::Vector3d grid_pos, donor_pos;
    node_positions( c, grid_pos, donor_pos );
    const ApertureQuadrature q_grid = resp->make_quadrature( grid_pos );
    const ApertureQuadrature q_donor = mc->make_quadrature( donor_pos );

    for( size_t e = 0; e < ne; ++e )
    {
      const double energy = eta.energies_keV[e];
      double ln_f = 0.0, f_frac = 0.0, ln_r = 0.0, r_frac = 0.0;
      if( !grid_ln_fep( energy, grid_pos, q_grid, ln_f, f_frac )
          || !donor_ln_ratio( energy, donor_pos, q_donor, ln_r, r_frac ) )
        continue;

      const size_t idx = eta.index( e, c, 0 );
      eta.ln_eta[idx] = ln_f + ln_r;
      eta.frac_sigma[idx] = std::sqrt( f_frac*f_frac + r_frac*r_frac );
      valid[idx] = true;
    }//for( size_t e = 0; e < ne; ++e )
  }//for( size_t c = 0; c < nc; ++c )

  // A donor whose crystal sits further forward sees the grazing column behind its own face plane,
  //  which it refuses; hold the nearest usable column there instead.
  for( size_t e = 0; e < ne; ++e )
  {
    for( size_t c = 0; c < nc; ++c )
    {
      if( valid[eta.index( e, c, 0 )] )
        continue;

      size_t src = nc;
      for( size_t dc = 1; (dc < nc) && (src == nc); ++dc )
      {
        if( ((c + dc) < nc) && valid[eta.index( e, c + dc, 0 )] )
          src = c + dc;
        else if( (c >= dc) && valid[eta.index( e, c - dc, 0 )] )
          src = c - dc;
      }

      if( src == nc )
        throw std::runtime_error( "attachTotalEfficiency: the donor has no usable total efficiency at "
                                  + SpecUtils::printCompact( eta.energies_keV[e], 5 ) + " keV." );

      eta.ln_eta[eta.index( e, c, 0 )] = eta.ln_eta[eta.index( e, src, 0 )];
      eta.frac_sigma[eta.index( e, c, 0 )] = 1.0;   //not characterized by the donor
    }//for( size_t c = 0; c < nc; ++c )
  }//for( size_t e = 0; e < ne; ++e )

  resp->floors.tot_far = mc->floors.tot_far;
  resp->floors.tot_near = mc->floors.tot_near;
  resp->tot_eff.finalize();

  // Inside the pin, CeeLo's near-field total table (ceelo::TotEffPayload::near_field) carries the
  //  same product close in, ln N = ln(grid FEP * donor total/FEP / the pinned far-field total above),
  //  all kernel-free.  So the grid's own close-in FEP - the file's - and the donor's measured
  //  close-in total/FEP both carry over, and neither geometry's kernel decides the total.
  // The table sits on the grid's OWN near-field lattice - every file energy (the grid's energy
  //  kinks), its angle columns and its distance ladder - so the grid's close-in FEP structure is
  //  interpolated the same way in both tables, and total/FEP between nodes is the donor's smooth
  //  ratio.  (A coarser lattice of its own, as this had, re-sampled that structure: 0.1-1.1% off
  //  between nodes on the mock pair.)  It adds the crystal K-edge flanks, where the ratio steps, and
  //  continues geometrically past the grid's ladder out to the pin.  The far-field values are taken
  //  before the table is installed - an unfinalized table would otherwise apply.
  {
    const NearFieldModel &gn = resp->near_field;
    if( gn.empty() )
      throw std::runtime_error( "attachTotalEfficiency: the grid response has no near-field table." );

    NearFieldModel tn;

    // ln N is linear in ln E, so an added node leaves the grid's part as the grid interpolates it.
    tn.energies_keV = gn.energies_keV;
    const double e_lo = gn.energies_keV.front(), e_hi = gn.energies_keV.back();
    for( const double edge : resp->descriptor.crystal_k_edges( e_lo, e_hi ) )
    {
      const double below = edge * (1.0 - 1.0e-3), above = edge * (1.0 + 1.0e-3);
      if( (below > e_lo) && (above < e_hi) )
      {
        tn.energies_keV.push_back( below );
        tn.energies_keV.push_back( above );
      }
    }
    std::sort( begin(tn.energies_keV), end(tn.energies_keV) );
    tn.energies_keV.erase( std::unique( begin(tn.energies_keV), end(tn.energies_keV) ), end(tn.energies_keV) );

    tn.cos_thetas = gn.cos_thetas;

    // The grid's rungs (a prefix of the ladder, so rung d is the grid's rung d), then on to the pin.
    for( const double d : gn.dists_cm )
    {
      if( d < 0.9 * d_ref_cm )
        tn.dists_cm.push_back( d );
    }
    const size_t n_grid_rungs = tn.dists_cm.size();
    assert( n_grid_rungs > 0 );
    for( double d = 2.0 * tn.dists_cm.back(); d < 0.9 * d_ref_cm; d *= 2.0 )
      tn.dists_cm.push_back( d );
    tn.dists_cm.push_back( d_ref_cm );   //the ln N = 0 anchor, at the pin

    const size_t tne = tn.energies_keV.size(), tnc = tn.cos_thetas.size(), tnd = tn.dists_cm.size();
    tn.ln_n.assign( tne * tnc * tnd, 0.0 );
    tn.frac_sigma.assign( tn.ln_n.size(), 0.0 );
    tn.break_cos_thetas = { tn.cos_thetas.front(), 1.0 };
    tn.break_d_cm.assign( tne * tn.break_cos_thetas.size(), d_ref_cm );

    const Eigen::Vector3d face = CeeLoUtils::detectorFacePosition( resp->descriptor );
    const double half_pi = 0.5 * 3.14159265358979323846;

    for( size_t c = 0; c < tnc; ++c )
    {
      for( size_t d = 0; (d + 1) < tnd; ++d )
      {
        const Eigen::Vector3d grid_pos = source_position( tn.dists_cm[d], tn.cos_thetas[c], 0.0 );

        // makeDrf reads a rung inside the endcap (frac_sigma 1, its marker) at the endcap face in
        //  front of it; the donor is asked about that same place, not about a point inside the can.
        const bool in_endcap = (d < n_grid_rungs) && (gn.frac_sigma[gn.index( 0, c, d )] >= 1.0);
        const Eigen::Vector3d ratio_pos = in_endcap
            ? CeeLoUtils::sourcePositionFromFace( resp->descriptor, half_pi, 0.0,
                                                  std::hypot( grid_pos.x() - face.x(), grid_pos.y() - face.y() ) )
            : grid_pos;
        const Eigen::Vector3d donor_pos = donor_position( ratio_pos );
        const ApertureQuadrature q_grid = resp->make_quadrature( grid_pos );
        const ApertureQuadrature q_donor = mc->make_quadrature( donor_pos );

        for( size_t e = 0; e < tne; ++e )
        {
          const size_t idx = tn.index( e, c, d );
          const double energy = tn.energies_keV[e];
          //Unscaled, as grid_ln_fep is: ln N is a ratio of one element's totals.
          const double far_field = resp->total_prefactor( energy, grid_pos, q_grid ).value
                                   / resp->efficiency_scale;
          double ln_f = 0.0, f_frac = 0.0, ln_r = 0.0, r_frac = 0.0;
          if( !(far_field > 0.0) || !std::isfinite( far_field )
              || !grid_ln_fep( energy, grid_pos, q_grid, ln_f, f_frac )
              || !donor_ln_ratio( energy, donor_pos, q_donor, ln_r, r_frac ) )
          {
            // As CeeLo's own tables do: hold the closer node rather than kink the interpolation.
            tn.ln_n[idx] = (d > 0) ? tn.ln_n[tn.index( e, c, d - 1 )] : 0.0;
            tn.frac_sigma[idx] = 1.0;   //not characterized by the donor
            continue;
          }

          tn.ln_n[idx] = ln_f + ln_r - std::log( far_field );
          tn.frac_sigma[idx] = std::sqrt( f_frac*f_frac + r_frac*r_frac );
        }//for( each energy )
      }//for( each distance, but the anchor )
    }//for( each cos-theta )

    resp->tot_eff.near_field = std::move( tn );
    resp->tot_eff.finalize();
  }

#if( PERFORM_DEVELOPER_CHECKS )
  // At the lattice nodes the copy must answer exactly the grid's FEP times the donor's total/FEP,
  //  and the FEP must be the grid's to the bit.
  const auto check_node = [&]( const double energy, const Eigen::Vector3d &grid_pos, const char *where ){
    const Eigen::Vector3d donor_pos = donor_position( grid_pos );
    double ln_r = 0.0, r_frac = 0.0;
    if( !donor_ln_ratio( energy, donor_pos, mc->make_quadrature( donor_pos ), ln_r, r_frac ) )
      return;
    const double ours = resp->eps_total_at( energy, grid_pos ).value;
    const double theirs = grid.eps_fep_at( energy, grid_pos ).value * std::exp( ln_r );
    if( !(std::fabs( ours - theirs ) <= 1.0e-6 * theirs) )
    {
      log_developer_error( __func__, ("attachTotalEfficiency: " + std::string(where) + " total at "
                           + std::to_string(energy) + " keV is " + std::to_string(ours)
                           + " vs grid FEP x donor total/FEP " + std::to_string(theirs)).c_str() );
      assert( 0 );
    }
  };//check_node

  for( const size_t c : { size_t(0), nc / 2, nc - 1 } )
  {
    Eigen::Vector3d grid_pos, donor_pos;
    node_positions( c, grid_pos, donor_pos );
    for( const size_t e : { size_t(0), ne / 2, ne - 1 } )
    {
      if( !valid[eta.index( e, c, 0 )] )
        continue;

      const double energy = eta.energies_keV[e];
      check_node( energy, grid_pos, "far-field" );

      if( resp->eps_fep_at( energy, grid_pos ).value != grid.eps_fep_at( energy, grid_pos ).value )
      {
        log_developer_error( __func__, "attachTotalEfficiency: the grid's FEP changed." );
        assert( 0 );
      }
    }//for( three energies )
  }//for( three angles )

  // And at near-field nodes, where the table must reproduce it too - away from the grazing
  //  near-contact corner, whose rungs may sit inside the endcap.
  {
    const NearFieldModel &tn = resp->tot_eff.near_field;
    const size_t e = tn.energies_keV.size() / 2, d = tn.dists_cm.size() / 4;
    for( const size_t c : { tn.cos_thetas.size() / 2, tn.cos_thetas.size() - 1 } )
    {
      if( tn.frac_sigma[tn.index( e, c, d )] >= 1.0 )
        continue;   //a held node: nothing to compare with
      check_node( tn.energies_keV[e], source_position( tn.dists_cm[d], tn.cos_thetas[c], 0.0 ), "near-field" );
    }
  }
#endif

  return resp;
}//attachTotalEfficiency(...)


GridFepConsistency gridFepConsistency( const ceelo::DetectorResponse &grid,
                                       const ceelo::DetectorResponse &donor )
{
  using namespace ceelo;

  GridFepConsistency answer;
  const NearFieldModel &nf = donor.near_field;
  if( nf.empty() )
    return answer;

  const double off_grid = grid.descriptor.endcap_front_offset_cm();
  const double off_donor = donor.descriptor.endcap_front_offset_cm();
  const double e_lo = grid.provenance.valid_e_min_keV, e_hi = grid.provenance.valid_e_max_keV;

  double sum = 0.0, sum2 = 0.0;
  for( size_t c = 0; c < nf.cos_thetas.size(); ++c )
  {
    for( size_t d = 0; (d + 1) < nf.dists_cm.size(); ++d )   //the last row is a no-MC anchor
    {
      const Eigen::Vector3d donor_pos = source_position( nf.dists_cm[d], nf.cos_thetas[c], 0.0 );
      if( -donor_pos.z() <= off_donor )
        continue;   //not in front of the endcap face

      // The same place relative to the endcap face, in the grid's crystal frame.
      Eigen::Vector3d grid_pos = donor_pos;
      grid_pos.z() += (off_donor - off_grid);
      const Eigen::Vector3d from_face = grid_pos + Eigen::Vector3d( 0.0, 0.0, off_grid );

      for( size_t e = 0; e < nf.energies_keV.size(); ++e )
      {
        const double energy = nf.energies_keV[e];
        if( (energy < e_lo) || (energy > e_hi) || (nf.frac_sigma[nf.index( e, c, d )] >= 0.75) )
          continue;   //outside the grid's range, or a node the MC held rather than measured

        const EffResult mc = donor.eps_fep_at( energy, donor_pos );
        const EffResult imported = grid.eps_fep_at( energy, grid_pos );
        if( (imported.flag == ResponseFlag::NeedsMc) || !(mc.value > 0.0) || !(imported.value > 0.0)
            || !std::isfinite( mc.value ) || !std::isfinite( imported.value ) )
          continue;

        const double ln_ratio = std::log( mc.value / imported.value );
        sum += ln_ratio;
        sum2 += ln_ratio * ln_ratio;
        answer.num_nodes += 1;
        if( std::fabs( ln_ratio ) > std::fabs( answer.worst_ln ) )
        {
          answer.worst_ln = ln_ratio;
          answer.worst_energy_keV = energy;
          answer.worst_dist_cm = from_face.norm();
          answer.worst_cos_theta = -from_face.z() / from_face.norm();
        }
      }//for( each energy )
    }//for( each distance )
  }//for( each cos-theta )

  if( answer.num_nodes )
  {
    answer.mean_ln = sum / answer.num_nodes;
    answer.rms_ln = std::sqrt( sum2 / answer.num_nodes );
  }

  return answer;
}//gridFepConsistency(...)


std::shared_ptr<DetectorPeakResponse> makeDrfFromFiles( const std::string &parPath,
                                                        const std::string &detectorTxtPath )
{
  const ParFile par = parseParFile( parPath );

#ifdef _WIN32
  const std::wstring wtxtpath = SpecUtils::convert_from_utf8_to_utf16( detectorTxtPath );
  std::ifstream txt( wtxtpath.c_str(), std::ios::binary );
#else
  std::ifstream txt( detectorTxtPath.c_str(), std::ios::binary );
#endif
  if( !txt.is_open() )
    throw std::runtime_error( "makeDrfFromFiles: could not open '" + detectorTxtPath + "'." );
  const std::vector<DetectorDef> defs = parseDetectorTxt( txt );

  const DetectorDef def = selectDetectorDef( defs, SpecUtils::filename( parPath ) );
  return makeDrf( par, def );
}//makeDrfFromFiles(...)

}//namespace DetEffG2kPar
