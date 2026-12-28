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


#include <mutex>
#include <memory>
#include <string>
#include <vector>
#include <fstream>
#include <assert.h>
#include <iostream>

#include <boost/iostreams/stream.hpp>
#include <boost/range/iterator_range.hpp>
#include <boost/iostreams/stream_buffer.hpp>
#include <boost/iostreams/filtering_stream.hpp>
#include <boost/iostreams/device/back_inserter.hpp>


#include <Wt/Utils.h>
#include <Wt/Dbo/Dbo.h>
#include <Wt/WString.h>
#include <Wt/WSpinBox.h>
#include <Wt/WCheckBox.h>
#include <Wt/WApplication.h>
#include <Wt/WRadioButton.h>
#include <Wt/WDoubleSpinBox.h>

#if( HAS_WTDBOSQLITE3 )
#include <Wt/Dbo/backend/Sqlite3.h>
#endif

#if( HAS_WTDBOMYSQL )
#include <Wt/Dbo/backend/MySQL.h>
#endif

#if( HAS_WTDBOPOSTGRES )
#include <Wt/Dbo/backend/Postgres.h>
#endif

#if( HAS_WTDBOFIREBIRD )
#include <Wt/Dbo/backend/Firebird.h>
#endif

#include "3rdparty/date/include/date/date.h"
#include "external_libs/SpecUtils/3rdparty/nlohmann/json.hpp"

#include "InterSpec/SpecMeas.h"
#include "InterSpec/PopupDiv.h"
#include "SpecUtils/DateTime.h"
#include "InterSpec/InterSpec.h"
#include "SpecUtils/Filesystem.h"
#include "SpecUtils/StringAlgo.h"
#include "InterSpec/InterSpecUser.h"
#include "InterSpec/DataBaseUtils.h"
#include "InterSpec/DetectorPeakResponse.h"

#if( ALLOW_SAVE_TO_DB_COMPRESSION )
#include <boost/iostreams/copy.hpp>
#include <boost/iostreams/filter/gzip.hpp>
#include <boost/iostreams/filtering_streambuf.hpp>
#endif

using namespace Wt;
using namespace std;




namespace Wt
{
  namespace Dbo
  {
    const char *sql_value_traits<FileData_t>
    ::type(SqlConnection *conn, int size)
    {
      return conn->blobType();
    }
    
    void sql_value_traits< FileData_t >
    ::bind(const FileData_t& v, SqlStatement *statement,
           int column, int size)
    {
      statement->bind(column, v);
    }
    
    bool sql_value_traits<FileData_t >
    ::read( FileData_t &v, SqlStatement *statement, int column, int size )
    {
      return statement->getResult(column, &v, size);
    }
    // Wt4_TODO: Migrate ptime fields to std::chrono and remove this trait
    std::string sql_value_traits<boost::posix_time::ptime, void>
    ::type( SqlConnection *conn, int size )
    {
      return "text";
    }

    void sql_value_traits<boost::posix_time::ptime, void>
    ::bind( const boost::posix_time::ptime &v, SqlStatement *statement,
            int column, int size )
    {
      if( v.is_special() )
        statement->bindNull( column );
      else
        statement->bind( column, boost::posix_time::to_iso_extended_string( v ) );
    }

    bool sql_value_traits<boost::posix_time::ptime, void>
    ::read( boost::posix_time::ptime &v, SqlStatement *statement,
            int column, int size )
    {
      std::string s;
      if( !statement->getResult( column, &s, size ) )
      {
        v = boost::posix_time::ptime();
        return false;
      }

      try
      {
        // Try ISO extended format first (what we write): "2024-03-15T14:30:22"
        v = boost::posix_time::from_iso_extended_string( s );
      }catch(...)
      {
        try
        {
          // Try ISO string format (what Wt 3 may have written): "20240315T143022"
          v = boost::posix_time::from_iso_string( s );
        }catch(...)
        {
          try
          {
            // Try simple string format: "2024-Mar-15 14:30:22"
            v = boost::posix_time::time_from_string( s );
          }catch(...)
          {
            v = boost::posix_time::ptime();
            return false;
          }
        }
      }
      return true;
    }
    std::string sql_value_traits<boost::posix_time::time_duration, void>
    ::type( SqlConnection *conn, int size )
    {
      return "bigint";
    }

    void sql_value_traits<boost::posix_time::time_duration, void>
    ::bind( const boost::posix_time::time_duration &v, SqlStatement *statement,
            int column, int size )
    {
      if( v.is_special() )
        statement->bindNull( column );
      else
        statement->bind( column, static_cast<long long>( v.total_milliseconds() ) );
    }

    bool sql_value_traits<boost::posix_time::time_duration, void>
    ::read( boost::posix_time::time_duration &v, SqlStatement *statement,
            int column, int size )
    {
      // Try reading as long long first (milliseconds - what we write)
      long long ms = 0;
      if( !statement->getResult( column, &ms ) )
      {
        // If that fails, try reading as string (what Wt 3 may have stored)
        std::string s;
        if( !statement->getResult( column, &s, size ) )
        {
          v = boost::posix_time::time_duration();
          return false;
        }
        try
        {
          v = boost::posix_time::duration_from_string( s );
        }catch(...)
        {
          v = boost::posix_time::time_duration();
          return false;
        }
        return true;
      }
      v = boost::posix_time::milliseconds( ms );
      return true;
    }
  }//namespace Dbo
}//namespace Wt

//Uhhhhg! this whole having to use vector<unsigned char> to write to the
//  database, but char based things is a pain!  So as a horrible work around
//  we will specialize boost::iostream::back_insert_device
namespace boost
{
  namespace iostreams
  {
    template<>
    class back_insert_device < FileData_t >
    {
    public:
      typedef char      char_type;
      typedef sink_tag  category;
      back_insert_device( FileData_t &cnt) : container( &cnt ) { }
      std::streamsize write( const char_type* s, std::streamsize n )
      {
        const FileData_t::value_type *start = (const FileData_t::value_type *)s;
        const FileData_t::value_type *end = start + n;
        container->insert( container->end(), start, end);
        return n;
      }
    protected:
       FileData_t* container;
    };
  }//namespace iostreams
}//namespace boost

const UserFileInDbData::SerializedFileFormat
      UserFileInDbData::sm_defaultSerializationFormat
= UserFileInDbData::k2012N42; //kNativeText;//kNativeBinary; //kNativeText;

const std::string InterSpecUser::sm_defaultPreferenceFile = "default_preferences.xml";

namespace
{
  
  /** Compares two Wt::cpp17::any objects to check if their underlying type is
   the same, and if so, if their values are equal.
   
   Currently only supports underlying types of std::string, bool, int, double
   to coorespond to UserOption::DataType.
   
   Throws exception if types are not supported.
   */
  bool boost_any_equal( const Wt::cpp17::any& lhs, const Wt::cpp17::any& rhs )
  {
   
    if( lhs.type() == typeid(std::string) )
    {
      if( rhs.type() != typeid(std::string) )
        return false;
      
      return Wt::cpp17::any_cast<std::string>(lhs) == Wt::cpp17::any_cast<std::string>(rhs);
    }//if( string )
    
    
    if( lhs.type() == typeid(double) || lhs.type() == typeid(float) )
    {
      if( rhs.type() != typeid(double) && rhs.type() != typeid(float) )
        return false;
      
      double lhsval, rhsval;
      if( lhs.type() == typeid(double) )
        lhsval = Wt::cpp17::any_cast<double>(lhs);
      else
        lhsval = Wt::cpp17::any_cast<float>(lhs);
      
      if( rhs.type() == typeid(double) )
        rhsval = Wt::cpp17::any_cast<double>(rhs);
      else
        rhsval = Wt::cpp17::any_cast<float>(rhs);
      
      return lhsval == rhsval;
    }//if( double or float )
    
    if( lhs.type() == typeid(int) || lhs.type() == typeid(unsigned int) || lhs.type() == typeid(long long) )
    {
      if( rhs.type() != typeid(int) && rhs.type() != typeid(unsigned int) && rhs.type() != typeid(long long) )
        return false;
      
      int64_t lhsval, rhsval;
      if( lhs.type() == typeid(int) )
        lhsval = Wt::cpp17::any_cast<int>(lhs);
      else if( lhs.type() == typeid(unsigned int) )
        lhsval = Wt::cpp17::any_cast<unsigned int>(lhs);
      else
        lhsval = Wt::cpp17::any_cast<long long>(lhs);
      
      if( rhs.type() == typeid(int) )
        rhsval = Wt::cpp17::any_cast<int>(rhs);
      else if( rhs.type() == typeid(unsigned int) )
        rhsval = Wt::cpp17::any_cast<unsigned int>(rhs);
      else
        rhsval = Wt::cpp17::any_cast<long long>(rhs);
      
      return lhsval == rhsval;
    }
    
    if( lhs.type() == typeid(bool) )
    {
      if( rhs.type() != typeid(bool) )
        return false;
      
      return Wt::cpp17::any_cast<bool>(lhs) == Wt::cpp17::any_cast<bool>(rhs);
    }//if( string )
    
    cerr << "boost_any_equal: unimplemented type encountered" << endl;
    
    throw std::runtime_error("boost_any_equal: unimplemented type encountered");
  }//boost_any_equal

}//namespace


boost::posix_time::ptime to_ptime( const std::chrono::system_clock::time_point &rhs )
{
  auto dp = ::date::floor<::date::days>(rhs);
  auto ymd = ::date::year_month_day{dp};
  auto time = ::date::make_time(rhs - dp);
  
  boost::posix_time::time_duration td( time.hours().count(),
                                      time.minutes().count(),
                                      time.seconds().count(),
                                      date::floor<chrono::microseconds>(time.subseconds()).count()
                                      );
  
  const unsigned month_num = static_cast<unsigned>(ymd.month());
  boost::gregorian::greg_month month = boost::date_time::months_of_year( month_num );
  /*
   switch( static_cast<unsigned>(ymd.month()) )
  {
    case 1: month = boost::gregorian::Jan; break;
    case 2: month = boost::gregorian::Feb; break;
    case 3: month = boost::gregorian::Mar; break;
    case 4: month = boost::gregorian::Apr; break;
    case 5: month = boost::gregorian::May; break;
    case 6: month = boost::gregorian::Jun; break;
    case 7: month = boost::gregorian::Jul; break;
    case 8: month = boost::gregorian::Aug; break;
    case 9: month = boost::gregorian::Sep; break;
    case 10: month = boost::gregorian::Oct; break;
    case 11: month = boost::gregorian::Nov; break;
    case 12: month = boost::gregorian::Dec; break;
    default: assert( 0 ); throw runtime_error( "wth: invalid month?" ); break;
  }
   */
  
  const boost::gregorian::date d( static_cast<int>(ymd.year()), month, (unsigned)ymd.day() );
  
  return boost::posix_time::ptime( d, td );
}//to_ptime(...)


std::chrono::system_clock::time_point to_time_point( const boost::posix_time::ptime &rhs )
{
  if( rhs.is_special() )
    return {};
  
  unsigned short year = static_cast<unsigned short>( rhs.date().year() );
  const unsigned month = rhs.date().month().as_number();
  const unsigned day = rhs.date().day().as_number();
  
  const int64_t nmicro = rhs.time_of_day().total_microseconds();
  date::year_month_day ymd{ date::year(year), date::month(month), date::day(day) };
  
  date::sys_days days = ymd;
  std::chrono::system_clock::time_point tp = days;
  tp += chrono::microseconds(nmicro);
  
  return tp;
}


void mapDbClasses( Wt::Dbo::Session *session )
{
  session->mapClass<InterSpecUser>( "InterSpecUser" );
  session->mapClass<UserOption>( "UserOption" );
  session->mapClass<UserFileInDb>( "UserFileInDb" );
  session->mapClass<UserFileInDbData>( "UserFileInDbData" );
  session->mapClass<ShieldingSourceModel>( "ShieldingSourceModel" );
  session->mapClass<UserState>( "UserState" );
  session->mapClass<DetectorPeakResponse>( "DetectorPeakResponse");
  session->mapClass<ColorThemeInfo>( "ColorThemeInfo");
  session->mapClass<UseDrfPref>( "UseDrfPref" );
}//void mapDbClasses( Wt::Dbo::Session *session )


FileToLargeForDbException::FileToLargeForDbException( const size_t saveSize, const size_t limit,
                                                      const std::string &filename )
  : std::exception(),
    m_saveSize( saveSize ),
    m_limit( limit ),
    m_filename( filename ),
    m_msg{ message().toUTF8() }
{
}

Wt::WString FileToLargeForDbException::message() const
{
  if( !m_filename.empty() )
    return WString::tr( "err-save-file-to-large-for-db" )
      .arg( Wt::Utils::htmlEncode( m_filename ) )
      .arg( static_cast<int>(m_saveSize/1024) )
      .arg( static_cast<int>(m_limit/1024) );

  return WString::tr( "err-save-to-large-for-db" )
    .arg( static_cast<int>(m_saveSize/1024) )
    .arg( static_cast<int>(m_limit/1024) );
}


UserState::UserState()
  : stateType( kUndefinedStateType ),
    creationTime( Wt::WDateTime::currentDateTime() ),
    serializeTime( Wt::WDateTime::currentDateTime() ),
    foregroundId( -1 ), backgroundId( -1 ), secondForegroundId( -1 ),
    shieldSourceModelId( -1 ),
    energyAxisMinimum( 0.0 ), energyAxisMaximum( 3000.0 ),
    countsAxisMinimum( -1.0 ), countsAxisMaximum( -1.0 ), displayBinFactor( 1 ),
    shownDisplayFeatures( 0 ), backgroundSubMode( kNoSpectrumSubtract ),
    currentTab( kNoTabs ), showingMarkers( 0 ), disabledNotifications( 0 ),
    showingPeakLabels( 0 ), showingWindows( 0 )
{
}


void UserState::addProvenanceEvent( std::string &provenance, const std::string &event,
                                    const std::vector<std::pair<std::string,std::string>> &details )
{
  nlohmann::json events = nlohmann::json::array();
  nlohmann::json entry = nlohmann::json::object();
  if( !SpecUtils::trim_copy( provenance ).empty() )
  {
    try
    {
      nlohmann::json previous = nlohmann::json::parse( provenance );
      if( previous.is_array() )
        events = std::move( previous );
      else
        entry["previous"] = provenance;
    }catch( std::exception & )
    {
      entry["previous"] = provenance;
    }
  }//if( there is already a provenance )

  const auto now = chrono::time_point_cast<chrono::microseconds>( chrono::system_clock::now() );
  entry["event"] = event;
  entry["utc"] = SpecUtils::to_extended_iso_string( now ) + "Z";
  for( const pair<string,string> &detail : details )
    entry[detail.first] = detail.second;
  events.push_back( std::move( entry ) );

  // Details may come from files from elsewhere: replace, rather than throw on, invalid UTF-8.
  provenance = events.dump( -1, ' ', false, nlohmann::json::error_handler_t::replace );
}//void UserState::addProvenanceEvent(...)


namespace
{
/** Does the work of #UserState::removeFromDatabase, in the current transaction.  What is removed, or changed, is added to
 `states` and `files`.
 */
void remove_state( Wt::Dbo::ptr<UserState> state, DataBaseUtils::DbSession &session,
                   vector<Dbo::ptr<UserState>> &states, vector<Dbo::ptr<UserFileInDb>> &files )
{
  if( !state || (state.id() < 0) || !state->user )
    throw runtime_error( "UserFileInDbData::removeFromDatabase: invalid input." );
  
  states.push_back( state );
  state.reread();  // probably not necessary?
  
  vector<Dbo::ptr<UserState>> children;
  for( auto iter = state->snapshotTags.begin(); iter != state->snapshotTags.end(); ++iter )
    children.push_back( *iter );
    
  // Delete all the tags of this state
  for( const auto &kid : children )
  {
    assert( kid != state );
    if( kid == state )
      continue;
    
    remove_state( kid, session, states, files );
  }//for( const auto &kid : children )
  
  {//begin remove the files, and the state
    std::set<long long int> file_indices;
    if( state->foregroundId >= 0 )
      file_indices.insert( state->foregroundId );
    if( state->backgroundId >= 0 )
      file_indices.insert( state->backgroundId );
    if( state->secondForegroundId >= 0 )
      file_indices.insert( state->secondForegroundId );
    
    for( const long long int dbid : file_indices )
    {
      assert( dbid >= 0 );
      
      // In principal, each referenced UserFileInDb should belong to exactly one
      //  UserState (the one we are deleting) - however, due to historical bugs,
      //  this may not be exactly the case, so we'll check for this, and only
      //  delete the UserFileInDb, if it uniquely belongs to us.
      const size_t nother_states = UserFileInDb::numStatesUsingFile( *session.session(), dbid, state.id() );
      
      Dbo::ptr<UserFileInDb> dbfile = session.session()->find<UserFileInDb>()
        .where( "id = ?" )
        .bind( dbid );
      
      assert( dbfile );
      if( !dbfile )
        continue;
      
      // Another session (e.g., the apps, while the "Previous..." window is open) may have written this row
      //  since this session cached it; deleting a stale version would fail.
      dbfile.reread();
      files.push_back( dbfile );
      
#if( PERFORM_DEVELOPER_CHECKS )
      if( nother_states != 0 )
      {
        const string errmsg = "File '" + dbfile->filename + "', part of state "
                + std::to_string(state.id()) + ", is shared by "
                + std::to_string(nother_states + 1) + " states.";
        log_developer_error( __func__, errmsg.c_str() );
      }
#endif
      
      if( nother_states == 0 )
        dbfile.remove();
    }//for( const long long int dbid : file_indices )

    // The other (not displayed) files of the state.  These are removed explicitly, before the state, as
    //  otherwise the database would cascade-delete them, and Wt::Dbo then fail to delete its cached copies.
    const vector<Dbo::ptr<UserFileInDb>> otherFiles( state->otherFiles.begin(), state->otherFiles.end() );
    for( Dbo::ptr<UserFileInDb> dbfile : otherFiles )
    {
      if( file_indices.count( dbfile.id() ) )
        continue; //Already removed above (shouldnt happen)

      dbfile.reread(); //(as above, in case another session has written it since)
      files.push_back( dbfile );

      // A row also used by another state (shouldnt happen) is just unlinked from this one.
      if( UserFileInDb::numStatesUsingFile( *session.session(), dbfile.id(), state.id() ) == 0 )
        dbfile.remove();
      else
        dbfile.modify()->otherFileOfState.reset();
    }//for( const Dbo::ptr<UserFileInDb> &dbfile : otherFiles )

    state.remove();
  }//end remove the files, and the state
}//void remove_state(...)
}//namespace


void UserState::removeFromDatabase( Wt::Dbo::ptr<UserState> state,
                                          DataBaseUtils::DbSession &session )
{
  vector<Dbo::ptr<UserState>> states;
  vector<Dbo::ptr<UserFileInDb>> files;
  
  try
  {
    DataBaseUtils::DbTransaction transaction( session );
    remove_state( state, session, states, files );
    transaction.commit();
  }catch( std::exception &e )
  {
    cerr << "removeFromDatabase(...) caught error: " << e.what() << endl;
    
    // The user is told that this failed, so nothing should be removed with whatever is stored next
    for( const Dbo::ptr<UserFileInDb> &file : files )
      DataBaseUtils::forgetChanges( file );
    for( const Dbo::ptr<UserState> &kept : states )
      DataBaseUtils::forgetChanges( kept );
    
    throw;
  }//try / catch
}//removeFromDatabase( Dbo::ptr<UserState> state );


void UserFileInDbData::setFileData( const std::string &path,
                                    const SerializedFileFormat format )
{
  fileData.clear();
#ifdef _WIN32
  const std::wstring wpath = SpecUtils::convert_from_utf8_to_utf16(path);
  std::ifstream file( wpath.c_str(), ios::in | ios::binary );
#else
  std::ifstream file( path.c_str(), ios::in | ios::binary );
#endif
  
  if( !file )
    throw runtime_error( "UserFileInDbData::setFileData():"
                        " couldnt open the cached spectrum file." );
  
  const istream::pos_type orig_pos = file.tellg();
  file.seekg( 0, ios::end );
  const istream::pos_type eof_pos = file.tellg();
  file.seekg( orig_pos, ios::beg );
  const size_t filelen = 0 + eof_pos - orig_pos;

#if( ALLOW_SAVE_TO_DB_COMPRESSION )
  {
    namespace io = boost::iostreams;
    
    gzipCompressed = true;
    const size_t pre_mem_size_size
       = static_cast<size_t>( 2.2 * double(UserFileInDb::sm_maxFileSizeBytes) );
    if( filelen > pre_mem_size_size )
      throw FileToLargeForDbException( filelen, pre_mem_size_size );

    io::filtering_ostream compressor;
    compressor.push( io::gzip_compressor() );
    compressor.push( io::back_inserter( fileData ) );
    io::copy( file, compressor );  //default uses 4 kb buffer
    
    if( format == UserFileInDbData::k2012N42 )
      compressor << static_cast<unsigned char>(0);
    
    if( fileData.size() > UserFileInDb::sm_maxFileSizeBytes )
    {
      fileData.clear();
      throw FileToLargeForDbException( fileData.size(),
                                       UserFileInDb::sm_maxFileSizeBytes );
    }//if( file too large )

//    cerr << "UserFileInDbData::setFileData(string): compressed "
//         << filelen << " bytes to " << fileData.size() << " bytes for a savings "
//         << 100.0*((double(filelen)-double(fileData.size()))/double(filelen))
//         << "%" << endl;
  }
#else
  if( filelen > UserFileInDb::sm_maxFileSizeBytes )
    throw runtime_error( "UserFileInDbData::setFileData():"
                        " Spectrum file top large to serialize." );
  gzipCompressed = false;
  fileData.resize( filelen );
  if( !file.read( (char *)&fileData[0], filelen ) )
    throw runtime_error( "UserFileInDbData::setFileData():"
                        " couldnt fully read cached spectrum file." );
  
  if( format == UserFileInDbData::k2012N42 )
    fileData.push_back( static_cast<unsigned char>(0) );
#endif
}//void setFileData( const std::string &path )


const char * const UserFileInDb::sm_importedSessionId = "imported-from-package";


UserFileInDb::UserFileInDb()
  : userHasModified( false ),
    numSamples( 0 ),
    isPassthrough( false ),
    totalLiveTime( 0.0 ),
    totalRealTime( 0.0 ),
    totalGammaCounts( 0.0 ),
    totalNeutronCounts( 0.0 ),
    numDetectors( 0 ),
    hasNeutronDetector( false ),
    isPartOfSaveState( false )
{
}


size_t UserFileInDb::numStatesUsingFile( Wt::Dbo::Session &session,
                                         const long long int fileId,
                                         const long long int excludeStateId )
{
  if( fileId < 0 )
    return 0;
  
  Dbo::collection<Dbo::ptr<UserState>> states = session.find<UserState>()
    .where( "(ForegroundId = ? OR BackgroundId = ? OR SecondForegroundId = ?"
            " OR id = (SELECT OtherFileOfState_id FROM UserFileInDb WHERE id = ?)) AND id <> ?" )
    .bind( fileId ).bind( fileId ).bind( fileId ).bind( fileId ).bind( excludeStateId );
  
  return states.size();
}//size_t numStatesUsingFile(...)


bool UserFileInDb::isOwnedByState( const Wt::Dbo::ptr<UserFileInDb> &file, Wt::Dbo::Session &session )
{
  if( !file )
    return false;
  
  if( file->isPartOfSaveState || file->snapshotParent )
    return true;
  
  if( file.isTransient() || (file.id() < 0) )
    return false;
  
  // Deleting a row cascade-deletes rows that have it as their `snapshotParent` (from legacy versions of
  //  InterSpec), so treat such a row as belonging to a state too.
  if( !file->snapshots.empty() )
    return true;
  
  return (numStatesUsingFile( session, file.id() ) > 0);
}//bool isOwnedByState(...)


void UserFileInDb::setInfoForSaveState( const SpecMeas &meas,
                                        const Wt::Dbo::ptr<InterSpecUser> &owner,
                                        const std::string &sessionId )
{
  user = owner;
  
  uuid = meas.uuid();
  if( static_cast<int>(uuid.length()) > sm_maxUuidLength )
    uuid = uuid.substr( 0, sm_maxUuidLength );
  
  sessionID = sessionId;
  if( static_cast<int>(sessionID.length()) > sm_maxSessionIdLength )
    sessionID = sessionID.substr( 0, sm_maxSessionIdLength );
  
  filename = meas.filename();
  userHasModified = meas.modified_since_decode();
  
  if( !uploadTime.isValid() )
    uploadTime = Wt::WDateTime::currentDateTime();
  serializeTime = Wt::WDateTime::currentDateTime();
  
  const set<int> &sample_numbers = meas.sample_numbers();
  numSamples = static_cast<int>( sample_numbers.size() );
  isPassthrough = meas.passthrough();
  totalLiveTime = meas.gamma_live_time();
  totalRealTime = meas.gamma_real_time();
  totalGammaCounts = meas.gamma_count_sum();
  totalNeutronCounts = meas.neutron_counts_sum();
  numDetectors = static_cast<int>( meas.detector_numbers().size() );
  hasNeutronDetector = !meas.neutron_detector_names().empty();
  
  measurementsStartTime = Wt::WDateTime();
  if( !sample_numbers.empty() )
  {
    for( const shared_ptr<const SpecUtils::Measurement> &m : meas.sample_measurements( *begin(sample_numbers) ) )
    {
      if( m && !SpecUtils::is_special( m->start_time() ) )
      {
        measurementsStartTime = WDateTime::fromTime_t( std::chrono::system_clock::to_time_t( m->start_time() ) );
        break;
      }
    }//for( loop over measurements of first sample )
  }//if( !sample_numbers.empty() )
  
  isPartOfSaveState = true;
  snapshotParent.reset();
}//void setInfoForSaveState(...)


void ShieldingSourceModel::shallowEquals( const ShieldingSourceModel &rhs )
{
  user = rhs.user;
  name = rhs.name;
  description = rhs.description;
  creationTime = rhs.creationTime;
  serializeTime = rhs.serializeTime;
  //filesUsedWith = rhs.filesUsedWith;
  xmlData = rhs.xmlData;
}


void UserFileInDbData::setFileData( std::shared_ptr<const SpecMeas> spectrumFile,
                          const UserFileInDbData::SerializedFileFormat format )
{
  namespace io = boost::iostreams;

  if( !spectrumFile )
    return;
  
  fileData.clear();
  const size_t memsize = spectrumFile->memmorysize();
    
  //XXX - below guess on how much memorry to reserve is based on almost
  //      nothing
#if( ALLOW_SAVE_TO_DB_COMPRESSION )
  const size_t reserved_size = memsize;
  const size_t pre_mem_size_size
       = static_cast<size_t>( 2.2 * double(UserFileInDb::sm_maxFileSizeBytes) );
#else
  const size_t reserved_size = 8*1024+static_cast<size_t>(1.2*double(memsize));
  const size_t pre_mem_size_size = UserFileInDb::sm_maxFileSizeBytes;
#endif
    
  if( memsize > pre_mem_size_size )
    throw FileToLargeForDbException( memsize, pre_mem_size_size, spectrumFile->filename() );

  fileData.reserve( reserved_size );
    
  try
  {
#if( ALLOW_SAVE_TO_DB_COMPRESSION )
    gzipCompressed = true;
    io::stream_buffer< io::back_insert_device< FileData_t > > buff( fileData );
    io::filtering_stream<io::output> outStream;
    outStream.push( io::gzip_compressor() );
    outStream.push( buff );
#else
    gzipCompressed = false;
    io::stream_buffer< io::back_insert_device< FileData_t > > buff( fileData );
    std::ostream outStream( &buff );
#endif
      
    switch( format )
    {
      case UserFileInDbData::k2012N42:
        spectrumFile->write_2012_N42( outStream );
        outStream << static_cast<unsigned char>(0);
        break;
    }//switch( format )
      
    fileFormat = format;
  }catch( std::exception &e )
  {
    cerr << "Failed to serialize spectrum to the database: "
         << e.what() << endl;
    throw runtime_error( "Failed to serialize spectrum to the database" );
  }//try / catch to serialize spectrumFile

  const size_t actual = fileData.size();
  if( actual > UserFileInDb::sm_maxFileSizeBytes )
  {
    fileData.clear();
    throw FileToLargeForDbException( actual, UserFileInDb::sm_maxFileSizeBytes, spectrumFile->filename() );
  }//if( file is too big to save to database )
}//void UserFileInDbData::setFileData( std::shared_ptr<SpecMeas> spectrumFile )


std::shared_ptr<SpecMeas> UserFileInDbData::decodeSpectrum() const
{
  namespace io = boost::iostreams;
  std::shared_ptr<SpecMeas> spectrumFile( new SpecMeas() );

  try
  {
    if( !fileData.size() )
      throw runtime_error( "no data" );
    
    const char *start = (const char *)&fileData[0];
    const char *end = start + fileData.size();
    
    std::unique_ptr<std::istream> instrm;
    
    if( !gzipCompressed )
    {
      if( fileFormat != UserFileInDbData::k2012N42 )
        instrm.reset( new io::filtering_istream( boost::make_iterator_range(start,end) ) );
    }else
    {
#if( ALLOW_SAVE_TO_DB_COMPRESSION )
      io::filtering_stream<io::input> *instrmptr = new io::filtering_stream<io::input>();
      instrm.reset( instrmptr );
      instrmptr->push( io::gzip_decompressor() );
      instrmptr->push( boost::make_iterator_range( start, end ) );
#else
      throw runtime_error( "InterSpec built without zlip support,"
                          " cant de-serialize gzip compressed spectrum" );
#endif
    }//if( !gzipCompressed ) / else
    
    switch( fileFormat )
    {
      case UserFileInDbData::k2012N42:
      {
        bool loaded = false;
        if( gzipCompressed )
        {
          loaded = spectrumFile->SpecMeas::load_from_N42( *instrm );
        }else
        {
          --end;
          while( end != start && *end )
            --end;
          
#if( PERFORM_DEVELOPER_CHECKS )
          if( end == start )
            log_developer_error( __func__, "data from database wasnt null terminated" );
#endif
          
          if( end == start )
            throw runtime_error( "data from database wasnt null terminated" );
          
          loaded = spectrumFile->SpecMeas::load_N42_from_data( (char *)start, (char *)end );
        }
        
        if( !loaded )
          throw runtime_error( "Failed to load file from N42 format serialized to the database." );
      }//case UserFileInDbData::k2012N42:
        
    }//switch( format )

  }catch( std::exception &e )
  {
    stringstream strm;
    strm << "UserFileInDbData::decodeSpectrum(): caught "  << e.what()
         << " trying to deserialize DB entry";
    cerr << strm.str() << endl;
    throw runtime_error( strm.str() );
  }//try / catch
  
  return spectrumFile;
}//std::shared_ptr<SpecMeas> decodeSpectrum()

UserFileInDbData::UserFileInDbData()
 : gzipCompressed( false ),
   fileFormat( UserFileInDbData::k2012N42 )
{
  
}


Wt::cpp17::any UserOption::value() const
{
  if( m_name.empty() || ((m_type != String) && m_value.empty()) )
    throw runtime_error( "UserOption::value(): un-initialized UserOption" );
  
  switch( m_type )
  {
    case String:
      return m_value;
      
    case Decimal:
    {
      double val = 0.0;
      const bool parsed = SpecUtils::parse_double( m_value.c_str(), m_value.size(), val );
      assert( parsed );
      //if( !parsed )
      //  throw std::logic_error( "Invalid Decimal str: '" + m_value + "'" );
      
      return val;
      //return std::stod( m_value );
    }//case Decimal:
    
    case Integer:
    {
      int val = 0;
      const bool parsed = SpecUtils::parse_int( m_value.c_str(), m_value.size(), val );
      assert( parsed );
      //if( !parsed )
      //  throw std::logic_error( "Invalid Integer str: '" + m_value + "'" );
      
      return val;
      //return std::stoi( m_value );
    }//case Integer:
    
    case Boolean:
    {
      assert( (m_value == "0") || (m_value == "1") );
      return (m_value=="true" || m_value=="1");
    }
  }//switch( m_type )
  
  throw runtime_error( "UserOption::value(): invalid m_type" );
  return Wt::cpp17::any();
}//Wt::cpp17::any value() const


InterSpecUser::InterSpecUser()
{
}


InterSpecUser::InterSpecUser( const std::string &username,
                              InterSpecUser::DeviceType type )
 : m_userName( username ),
   m_deviceType( static_cast<int>( type ) ),
   m_accessCount( 0 ),
   m_spectraFilesOpened( 0 ),
   m_firstAccessUTC( boost::posix_time::second_clock::universal_time() )
{
}//InterSpecUser::InterSpecUser(...)


Wt::Dbo::ptr<InterSpecUser> InterSpecUser::findForLogin( Wt::Dbo::Session &session,
                                                       const std::string &userName )
{
  // The old per-device names only count with the device type they were made with, so a user that is
  //  really called, e.g., "bob_phone" is never taken for "bob".
  const Dbo::collection<Dbo::ptr<InterSpecUser>> users = session.find<InterSpecUser>()
    .where( "userName = ? OR (userName = ? AND deviceType = ?) OR (userName = ? AND deviceType = ?)" )
    .bind( userName )
    .bind( userName + "_phone" ).bind( static_cast<int>( InterSpecDeviceType::Phone ) )
    .bind( userName + "_tablet" ).bind( static_cast<int>( InterSpecDeviceType::Tablet ) )
    .orderBy( "currentAccessStartUTC DESC, previousAccessUTC DESC, id DESC" )
    .limit( 1 );

  for( const Dbo::ptr<InterSpecUser> &user : users )
    return user;

  return Dbo::ptr<InterSpecUser>();
}//findForLogin(...)


const std::string &InterSpecUser::userName() const
{
  return m_userName;
}

InterSpecUser::DeviceType InterSpecUser::deviceType() const
{
  switch( m_deviceType )
  {
    case static_cast<int>( InterSpecDeviceType::Phone ):  return InterSpecDeviceType::Phone;
    case static_cast<int>( InterSpecDeviceType::Tablet ): return InterSpecDeviceType::Tablet;
    default: break;
  }
  return InterSpecDeviceType::Desktop;
}


int InterSpecUser::accessCount() const
{
  return m_accessCount;
}


std::chrono::steady_clock::time_point::duration InterSpecUser::totalTimeInApp() const
{
  return chrono::microseconds( m_totalTimeInApp.total_microseconds() );
}

std::chrono::system_clock::time_point InterSpecUser::currentAccessStartUTC() const
{
  return to_time_point( m_currentAccessStartUTC );
}


int InterSpecUser::numSpectraFilesOpened() const
{
  return m_spectraFilesOpened;
}


std::chrono::system_clock::time_point InterSpecUser::firstAccessUTC() const
{
  return to_time_point( m_firstAccessUTC );
}


void InterSpecUser::startingNewSession()
{
  incrementAccessCount();
  setPreviousAccessTime( to_time_point( m_currentAccessStartUTC ) );
  setCurrentAccessTime( chrono::system_clock::now() );
}//void startingNewSession()
  

void InterSpecUser::addUsageTimeDuration( const std::chrono::steady_clock::time_point::duration &duration )
{
  m_totalTimeInApp += boost::posix_time::microseconds( chrono::duration_cast<chrono::microseconds>(duration).count() );
}//void addUsageTimeDuration(...)


void InterSpecUser::incrementSpectraFileOpened()
{
  ++m_spectraFilesOpened;
}//void incrementSpectraFileOpened()


const Wt::Dbo::collection< Wt::Dbo::ptr<UserFileInDb> > &InterSpecUser::userFiles() const
{
  return m_userFiles;
}

const Wt::Dbo::collection< Wt::Dbo::ptr<UserOption> > &InterSpecUser::preferences() const
{
  return m_dbPreferences;
}

const Wt::Dbo::collection< Wt::Dbo::ptr<ShieldingSourceModel> > &InterSpecUser::shieldSrcModels() const
{
  return m_shieldSrcModels;
}

//const Wt::Dbo::collection< Wt::Dbo::ptr<UserState> > &InterSpecUser::userStates() const
//{
//  return m_userStates;
//}

const Wt::Dbo::collection< Wt::Dbo::ptr<ColorThemeInfo> > &InterSpecUser::colorThemes() const
{
  return m_colorThemes;
}

const Wt::Dbo::collection< Wt::Dbo::ptr<UseDrfPref> > &InterSpecUser::drfPrefs() const
{
  return m_drfPref;
}

void InterSpecUser::incrementAccessCount()
{
  ++m_accessCount;
}//void incrementAccessCount();


void InterSpecUser::setCurrentAccessTime( const std::chrono::system_clock::time_point &utcTime )
{
  m_currentAccessStartUTC = to_ptime( utcTime );
}//void setCurrentAccessTime( const boost::posix_time::ptime &utcTime )


void InterSpecUser::setPreviousAccessTime( const std::chrono::system_clock::time_point &utcTime )
{
  m_previousAccessUTC = to_ptime( utcTime );
}//void setPreviousAccessTime( const boost::posix_time::ptime &utcTime );
