/* Security regression tests for bounded ZIP extraction. */

#define BOOST_TEST_MODULE test_ZipArchive_suite
#include <boost/test/included/unit_test.hpp>

#include <cstdint>
#include <map>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

extern "C" {
#include <zlib.h>
}

#include "InterSpec/ZipArchive.h"

using namespace std;

namespace
{
template<typename T>
void append_le( string &bytes, T value )
{
  for( size_t i = 0; i < sizeof(T); ++i )
    bytes.push_back( static_cast<char>((value >> (8u * i)) & 0xffu) );
}

string local_member( const string &payload, uint16_t compression,
                     uint32_t compressed_size, uint32_t uncompressed_size )
{
  string bytes;
  append_le<uint32_t>( bytes, 0x04034b50u );
  append_le<uint16_t>( bytes, 20u );
  append_le<uint16_t>( bytes, 0u );
  append_le<uint16_t>( bytes, compression );
  append_le<uint16_t>( bytes, 0u );
  append_le<uint16_t>( bytes, 0u );
  append_le<uint32_t>( bytes, 0u );
  append_le<uint32_t>( bytes, compressed_size );
  append_le<uint32_t>( bytes, uncompressed_size );
  append_le<uint16_t>( bytes, 1u );
  append_le<uint16_t>( bytes, 0u );
  bytes.push_back( 'x' );
  bytes += payload;
  return bytes;
}

string raw_deflate( const string &input )
{
  z_stream stream = {};
  BOOST_REQUIRE_EQUAL( deflateInit2(&stream, Z_BEST_COMPRESSION, Z_DEFLATED,
                                    -MAX_WBITS, 8, Z_DEFAULT_STRATEGY), Z_OK );

  vector<unsigned char> output( compressBound(static_cast<uLong>(input.size())) );
  stream.next_in = reinterpret_cast<Bytef *>(const_cast<char *>(input.data()));
  stream.avail_in = static_cast<uInt>(input.size());
  stream.next_out = output.data();
  stream.avail_out = static_cast<uInt>(output.size());
  BOOST_REQUIRE_EQUAL( deflate(&stream, Z_FINISH), Z_STREAM_END );
  const size_t produced = output.size() - stream.avail_out;
  deflateEnd( &stream );
  return string( reinterpret_cast<const char *>(output.data()), produced );
}

shared_ptr<ZipArchive::ZipFileHeader> header_for( uint16_t compression,
                                                  uint32_t compressed,
                                                  uint32_t uncompressed )
{
  auto header = make_shared<ZipArchive::ZipFileHeader>();
  header->compression_type = compression;
  header->compressed_size = compressed;
  header->uncompressed_size = uncompressed;
  header->header_offset = 0;
  header->filename = "x";
  return header;
}

const ZipArchive::ExtractionLimits sm_limits{ 1024u*1024u, 1032u };

string make_zip( const map<string,string> &files, const bool compress )
{
  ostringstream output;
  ZipArchive::ZipWriter writer( output );
  for( const auto &name_data : files )
    writer.add_file( name_data.first, name_data.second, compress );
  writer.finish();
  return output.str();
}

/** Returns the contents of all of the files in the archive. */
map<string,string> read_zip( const string &archive )
{
  istringstream input( archive );
  map<string,string> answer;
  for( const auto &name_header : ZipArchive::open_zip_file( input ) )
  {
    ostringstream output;
    ZipArchive::read_file_from_zip( input, name_header.second, output, sm_limits );
    answer[name_header.first] = output.str();
  }
  return answer;
}
}//namespace


BOOST_AUTO_TEST_CASE( stored_member_respects_limits )
{
  const string payload = "spectrum data";
  const string archive = local_member( payload, 0u, payload.size(), payload.size() );
  istringstream input( archive );
  ostringstream output;
  const auto header = header_for( 0u, payload.size(), payload.size() );
  header->crc = static_cast<uint32_t>( crc32( 0L, reinterpret_cast<const Bytef *>(payload.data()),
                                              static_cast<uInt>(payload.size()) ) );

  BOOST_CHECK_EQUAL(
    ZipArchive::read_file_from_zip(input, header, output, {1024u, 100u}),
    payload.size() );
  BOOST_CHECK_EQUAL( output.str(), payload );
}


BOOST_AUTO_TEST_CASE( declared_member_and_ratio_limits_are_enforced )
{
  ZipArchive::FilenameToZipHeaderMap headers;
  headers["large"] = header_for( 8u, 100u, 1025u );
  BOOST_CHECK_THROW(
    ZipArchive::validate_archive_for_extraction(headers, {1024u, 100u}, 2048u),
    std::exception );

  headers.clear();
  headers["ratio"] = header_for( 8u, 1u, 101u );
  BOOST_CHECK_THROW(
    ZipArchive::validate_archive_for_extraction(headers, {1024u, 100u}, 2048u),
    std::exception );
}


BOOST_AUTO_TEST_CASE( aggregate_limit_is_enforced )
{
  ZipArchive::FilenameToZipHeaderMap headers;
  headers["one"] = header_for( 0u, 60u, 60u );
  headers["two"] = header_for( 0u, 60u, 60u );
  BOOST_CHECK_THROW(
    ZipArchive::validate_archive_for_extraction(headers, {100u, 100u}, 100u),
    std::exception );
}


BOOST_AUTO_TEST_CASE( actual_inflation_cannot_exceed_limit_or_declared_size )
{
  const string expanded( 4096u, 'A' );
  const string compressed = raw_deflate( expanded );
  const string archive = local_member( compressed, 8u, compressed.size(), 10u );
  istringstream input( archive );
  ostringstream output;
  const auto forged_header = header_for( 8u, compressed.size(), 10u );

  BOOST_CHECK_THROW(
    ZipArchive::read_file_from_zip(input, forged_header, output, {100u, 100u}),
    std::exception );
  BOOST_CHECK_LE( output.str().size(), 100u );
}


BOOST_AUTO_TEST_CASE( truncated_deflate_is_rejected )
{
  const string expanded( 1024u, 'B' );
  string compressed = raw_deflate( expanded );
  const uint32_t declared_compressed = static_cast<uint32_t>(compressed.size());
  compressed.pop_back();
  const string archive = local_member( compressed, 8u, declared_compressed, expanded.size() );
  istringstream input( archive );
  ostringstream output;
  const auto header = header_for( 8u, declared_compressed, expanded.size() );

  BOOST_CHECK_THROW(
    ZipArchive::read_file_from_zip(input, header, output, {2048u, 100u}),
    std::exception );
}


// The last of the compressed input may be read before all of the output it gives fits in the output buffer.
BOOST_AUTO_TEST_CASE( output_left_after_end_of_input )
{
  for( size_t num_channel = 200; num_channel < 1400; ++num_channel )
  {
    string contents;
    for( size_t i = 0; i < num_channel; ++i )
      contents += (i < 20) ? (to_string( (i*i*7) % 23 ) + "\n") : string("0\n");

    const map<string,string> files{ {"spectrum.csv", contents} };
    map<string,string> result;
    BOOST_CHECK_NO_THROW( result = read_zip( make_zip( files, true ) ) );
    BOOST_CHECK_MESSAGE( result == files, "Failed for " << num_channel << " channels" );
  }
}


// An uncompressed archive in an archive has its own end record, that isnt the one to use.
BOOST_AUTO_TEST_CASE( archive_within_archive )
{
  const map<string,string> inner_files{ {"a.txt", "inner a"}, {"b.txt", "inner b"} };
  const string inner = make_zip( inner_files, false );

  // The inner archive may be before, or after, the other file
  for( const string name : { "inner.zip", "z_inner.zip" } )
  {
    const map<string,string> files{ {"spec.n42", "a spectrum"}, {name, inner} };
    const string archive = make_zip( files, false );
    BOOST_CHECK( read_zip( archive ) == files );

    // A comment, that also has the signature of an end record in it
    const string comment = "A comment PK\x05\x06 that is long enough to be mistaken for an end record";
    string with_comment = archive;
    with_comment.resize( with_comment.size() - 2 );
    append_le<uint16_t>( with_comment, static_cast<uint16_t>(comment.size()) );
    BOOST_CHECK( read_zip( with_comment + comment ) == files );

    // Something after the end of the archive
    BOOST_CHECK( read_zip( archive + "\r\n" ) == files );
  }

  BOOST_CHECK( read_zip( inner ) == inner_files );
  BOOST_CHECK_THROW( read_zip( inner.substr( 0, inner.size() - 1 ) ), std::exception );
  BOOST_CHECK_THROW( read_zip( "PK\x05\x06" ), std::exception );
  BOOST_CHECK_THROW( read_zip( "" ), std::exception );
}


BOOST_AUTO_TEST_CASE( damaged_contents_are_rejected )
{
  const string contents = "energy,counts\n1,2200\n2,1400\n3,1700\n4,1100\n";
  string stored = make_zip( {{"spectrum.csv", contents}}, false );
  BOOST_REQUIRE_NO_THROW( read_zip( stored ) );
  stored[stored.find( "2200" ) + 1] = '9';
  BOOST_CHECK_THROW( read_zip( stored ), std::exception );

  // Contents that decompress without a problem, but arent what the checksum is for
  const string deflated = raw_deflate( contents );
  const string archive = local_member( deflated, 8u, deflated.size(), contents.size() );
  const auto header = header_for( 8u, deflated.size(), contents.size() );
  header->crc = static_cast<uint32_t>( crc32( 0L, reinterpret_cast<const Bytef *>(contents.data()),
                                              static_cast<uInt>(contents.size()) ) );
  for( const bool good : { true, false } )
  {
    istringstream input( archive );
    ostringstream output;
    if( good )
      BOOST_CHECK_NO_THROW( ZipArchive::read_file_from_zip( input, header, output, sm_limits ) );
    else
      BOOST_CHECK_THROW( ZipArchive::read_file_from_zip( input, header, output, sm_limits ), std::exception );
    header->crc += 1;
  }
}
