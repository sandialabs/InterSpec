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

#include <deque>
#include <vector>
#include <string>
#include <memory>
#include <sstream>
#include <fstream>
#include <iostream>

// #include <fcntl.h>

#include <stdio.h>
#include <stdlib.h>


// Block out some warnings occurring in boost files.
#pragma warning(disable:4244) // warning C4244: 'initializing' : conversion from 'std::streamoff' to 'size_t', possible loss of data
#pragma warning(disable:4308) // warning C4308: negative integral constant converted to unsigned type

#include <Wt/WAny.h>
#include <boost/system/error_code.hpp>

#include <Wt/WText.h>
#include <Wt/Utils.h>
#include <Wt/WLabel.h>
#include <Wt/WAnchor.h>
#include <Wt/WString.h>
#include <Wt/Dbo/Dbo.h>
#include <Wt/WServer.h>
#include <Wt/WIconPair.h>
#include <Wt/WTreeView.h>
#include <Wt/WResource.h>
#include <Wt/WDateTime.h>
#include <Wt/WPushButton.h>
#include <Wt/WGridLayout.h>
#include <Wt/WModelIndex.h>
#include <Wt/WFileUpload.h>
#include <Wt/WButtonGroup.h>
#include <Wt/WRadioButton.h>
#include <Wt/WApplication.h>
#include <Wt/WProgressBar.h>
#include <Wt/Http/Response.h>
#include <Wt/WItemDelegate.h>
#include <Wt/WBorderLayout.h>
#include <Wt/Dbo/WtSqlTraits.h>
#include <Wt/WContainerWidget.h>
#include <Wt/WAbstractItemModel.h>

#include "InterSpec/PeakDef.h"
#include "SpecUtils/DateTime.h"
#include "SpecUtils/SpecFile.h"
#include "InterSpec/AppUtils.h"
#include "InterSpec/PopupDiv.h"
#include "InterSpec/SpecMeas.h"
#include "InterSpec/AuxWindow.h"
#include "InterSpec/InterSpec.h"
#include "SpecUtils/Filesystem.h"
#include "SpecUtils/StringAlgo.h"
#include "InterSpec/InterSpecApp.h"
#include "InterSpec/InterSpecUser.h"
#include "InterSpec/DataBaseUtils.h"
#include "InterSpec/WarningWidget.h"
#include "SpecUtils/SpecUtilsAsync.h"
#include "InterSpec/SpecMeasManager.h"
#include "InterSpec/UserPreferences.h"
#include "InterSpec/SpectraFileModel.h"
#include "InterSpec/RowStretchTreeView.h"
#include "InterSpec/ShowRiidInstrumentsAna.h"

#if( SpecUtils_ENABLE_D3_CHART )
#include "SpecUtils/D3SpectrumExport.h"
#endif

using namespace Wt;
using namespace std;

namespace
{
  bool is_close_to_int( double t )
  {
    return (fabs(t-floor(t)) < 0.01);
  }
  
  void giveMessageToApp( const WString msg,
                        const WarningWidget::WarningMsgLevel level )
  {
    passMessage( msg, level);
    if( wApp )  //wApp should aways be valid here
      wApp->triggerUpdate();
  }
  
  //postMessageToApp(...): thread safe message to call passMessage(...), incase
  //  the call arises after wApp no longer exists.
  void postMessageToApp( const WString &msg,
                        const WarningWidget::WarningMsgLevel level,
                        const string &appId )
  {
    WServer *server = WServer::instance();  //can this ever be NULL?
    if( server )
      server->post( appId, [msg, level](){ giveMessageToApp( msg, level); } );
  }
  
  /** Lets go of a header that may have been used by a thread that does not have the session's lock.  If it is the last
   reference, the destructor lets go of pointers into the database, which is only safe with the lock.
   */
  void let_go_in_session( std::shared_ptr<const SpectraFileHeader> &&header )
  {
    if( WApplication::instance() || !WServer::instance() )
    {
      header.reset();
      return;
    }
    
    const string session_id = header->m_appId;
    AppUtils::post_to_session( session_id, [header = std::move(header)](){} );
  }
  
  const char * const error_saving_spectrum_msg
                           = "There was an error saving a spectrum to the"
                             " database from memory. It shouldnt effect"
                             " this session, but possibly future ones using"
                             " the spectrum.";
  
  const char * const error_saving_spectrum_size_msg
                              = "Spectrum too large to save to database.";
  
  const char * const error_saving_spectrum_stale_msg
                              = "You may be saving the same spectrum to the"
                                " database in mutliple sessions, becareful you"
                                " dont over-write work in one session from"
                                " another.";
  
  /** A file-system safe stem for naming a temporary file after a files display name, which the user
   can edit, so may contain path separators, or characters not allowed in file names.
   */
  string temp_file_stem( const string &display_name )
  {
    string stem;
    for( const char c : display_name )
    {
      const bool ok = ((c >= 'a') && (c <= 'z')) || ((c >= 'A') && (c <= 'Z'))
                      || ((c >= '0') && (c <= '9')) || (c == '.') || (c == '-') || (c == '_');
      stem += (ok ? c : '_');
      if( stem.size() >= 64 )
        break;
    }
    return stem;
  }//temp_file_stem(...)
  
  
  /** Makes the database session forget the changes to `obj` that a failed transaction could not store. */
  template<class T>
  void forget_changes( Dbo::ptr<T> &obj )
  {
    if( obj.isTransient() )
      obj.remove();   //it was never stored
    else
      obj.reread();
  }//forget_changes(...)
  
  
  /** Calls `change`, which adds or changes `entry` and `data`, and commits this to the database.
   
   If that fails (e.g., the database is locked, or another session has changed the entry), the database is left as
   it was, and the exception is passed on.  The database session then has to forget the changes: it would otherwise
   try to write them again with whatever is stored next, which can fail each time, so nothing could be stored any more.
   */
  template<class F>
  void change_stored_file( DataBaseUtils::DbSession &sql, Dbo::ptr<UserFileInDb> &entry,
                           Dbo::ptr<UserFileInDbData> &data, F change )
  {
    DataBaseUtils::DbTransaction transaction( sql );
    try
    {
      change();
      transaction.commit();
    }catch( ... )
    {
      transaction.rollback();
      forget_changes( data );
      forget_changes( entry );
      throw;
    }
  }//change_stored_file(...)
  
  
  /** Count rate, or a negative value if `time` is not positive. */
  double count_rate( const double counts, const double time )
  {
    return (time > 0.0) ? (counts / time) : -1.0;
  }
  
  /** The source type all of a files samples share, or Unknown. */
  SpecUtils::SourceType common_source_type( const SpectraFileHeader &header )
  {
    if( header.m_samples.empty() )
      return SpecUtils::SourceType::Unknown;
    
    const SpecUtils::SourceType type = header.m_samples.front().spectra_type;
    for( const SpectraHeader &sample : header.m_samples )
    {
      if( sample.spectra_type != type )
        return SpecUtils::SourceType::Unknown;
    }
    
    return type;
  }//common_source_type(...)
  
  /** Unknown source type gives an empty string, to keep the table uncluttered. */
  WString source_type_str( const SpecUtils::SourceType type )
  {
    switch( type )
    {
      case SpecUtils::SourceType::IntrinsicActivity: return WString::tr("intrinsic-activity");
      case SpecUtils::SourceType::Calibration:       return WString::tr("Calibration");
      case SpecUtils::SourceType::Background:        return WString::tr("Background");
      case SpecUtils::SourceType::Foreground:        return WString::tr("Foreground");
      case SpecUtils::SourceType::Unknown:           break;
    }//switch( type )
    
    return WString();
  }//source_type_str(...)
}//namespace




SpectraHeader::SpectraHeader()
{
  live_time = real_time = 0.0;
  gamma_live_time_ = neutron_live_time_ = 0.0f;
  contained_neutron_ = false;
  sample_number = -1;
  gamma_counts_ = neutron_counts_ = 0.0;
  spectra_type = SpecUtils::SourceType::Unknown;
  is_derived_data = false;
}//SpectraHeader default constructor


SpectraHeader::SpectraHeader( const std::vector<std::shared_ptr<const SpecUtils::Measurement>> &sample_measurements )
{
  init( sample_measurements);
}


void SpectraHeader::init( const std::vector<std::shared_ptr<const SpecUtils::Measurement>> &measurements )
{
  title.clear();
  live_time = real_time = 0.0;
  gamma_live_time_ = neutron_live_time_ = 0.0f;
  contained_neutron_ = false;
  sample_number = -1;
  gamma_counts_ = neutron_counts_ = 0.0;
  spectra_type = SpecUtils::SourceType::Unknown;
  is_derived_data = false;

  for( const std::shared_ptr<const SpecUtils::Measurement> &m : measurements )
  {
    live_time += m->live_time();
    real_time += m->real_time();
    if( m->num_gamma_channels() > 0 )
      gamma_live_time_ += m->live_time();
    neutron_live_time_ += m->neutron_live_time();
    if( title.empty() )
      title = m->title();
    contained_neutron_ |= m->contained_neutron();
    gamma_counts_ += m->gamma_count_sum();
    neutron_counts_ += m->neutron_counts_sum();
    detector_names.push_back( m->detector_name());
    detector_numbers_.push_back( m->detector_number());
    spectra_type = m->source_type();
    if( SpecMeas::is_derived_sample_data( *m ) )
      is_derived_data = true;

    for( size_t i = 0; i < m->remarks().size(); ++i )
    {
      if( !remarks.empty() )
        remarks += ", ";
      string thisRemark = m->remarks()[i];

      size_t pos = thisRemark.find( m->detector_name());
      if( pos != string::npos )
        thisRemark.erase( pos, m->detector_name().length());

      pos = thisRemark.find( "Speed");
      if( pos != string::npos )
      {
        size_t end = thisRemark.find_first_not_of( "= \t", pos+5);
        thisRemark.erase( pos, end-pos);
      }//if( pos != string::npos )

      pos = thisRemark.find( "Survey");
      if( pos != string::npos )
      {
        size_t end = thisRemark.find_first_not_of( " \t=", pos+6);
        thisRemark.erase( pos, end-pos);
      }//if( pos != string::npos )
    }//for( const string &s : m->remarks )

    //In principle we should check that if we've alread filled in below,
    // we arent filling in a new different value

    char buffer[32];
    snprintf( buffer, sizeof(buffer), "%.1f m/s", m->speed());
    speed_ = buffer;
    sample_number = m->sample_number();
    if( !SpecUtils::is_special( m->start_time() ) )
      start_time = WDateTime::fromTime_t( std::chrono::system_clock::to_time_t( m->start_time() ));
  }//for( std::shared_ptr<const SpecUtils::Measurement> &m : measurements )

  live_time /= measurements.size();
  real_time /= measurements.size();
}//SpectraHeader constructor


SpectraHeader::~SpectraHeader()
{
}


SpectraFileHeader::SpectraFileHeader( bool keepInMemmory,
                                      InterSpec *viewer )
{
  assert( viewer);
  m_viewer = viewer;
  m_sql = viewer->sql();
  m_fileSystemLocation = "";
  m_totalLiveTime = m_totalRealTime = 0.0;
  m_totalGammaCounts = m_totalNeutronCounts = 0.0;
  m_totalNeutronLiveTime = 0.0f;
  m_numDetectors = -1;
  m_hasNeutronDetector = false;
  m_numChannels = 0;
  m_keepCache = keepInMemmory;
  m_user = viewer->user();
  m_modifiedSinceDecode = false;
  m_candidateForSavingToDb = true;
  m_userStateDbId = -1;
  m_userStateDbIdSetDirectly = false;
  m_saveWhenDeletedId = 0;
  m_app = wApp;
  if( m_app )
    m_appId = m_app->sessionId();
}//SpectraFileHeader constructor


SpectraFileHeader::~SpectraFileHeader() noexcept(true)
{
  try
  {
    string fileSystemLocation;
    std::shared_ptr<SpecMeas> memObj;
    
    {
      RecursiveLock lock( m_mutex);
      memObj = m_weakMeasurmentPtr.lock();
      fileSystemLocation = m_fileSystemLocation;
    }
  
    if( fileSystemLocation.size() )
    {
      const bool status = SpecUtils::remove_file( fileSystemLocation);;
      if( !status )
        throw runtime_error( m_fileSystemLocation + " didn't exist to delete");
    }// if we should delete the file
  }catch( ... )
  {
    //cerr << "\n~SpectraFileHeader() caught: " << e.what() << endl;
  }
}//SpectraFileHeader destructor


#if( USE_DB_TO_STORE_SPECTRA )
std::shared_ptr<SpecMeas> SpectraFileHeader::resetFromDatabase(
                                                Dbo::ptr<UserFileInDb> info )
{
  Dbo::ptr<UserFileInDbData> dbdata;
  
  {//begin interaction with Database
    DataBaseUtils::DbTransaction transaction( *m_sql);
    
    if( !info || info->filedata.size() < 1 )
      throw runtime_error( "SpectraFileHeader::resetFromDatabase(...):"
                           "No UserFileInDbData for this UserFileInDb");
  
    dbdata = m_sql->session()->find<UserFileInDbData>()
                             .where( "UserFileInDb_id = ?" )
                             .bind( info->filedata.front().id());
    transaction.commit();
  }//end interaction with Database
 
  RecursiveLock lock( m_mutex);
  std::shared_ptr<SpecMeas> memobj = dbdata->decodeSpectrum();
  setMeasurmentInfo( memobj);
  
  m_displayName = SpecUtils::filename( info->filename);
  m_uploadTime = info->uploadTime;
  m_modifiedSinceDecode = info->userHasModified;
  
  m_fileDbEntry = info;

  return memobj;
}//std::shared_ptr<SpecMeas> resetFromDatabase( Dbo::ptr<UserFileInDb> dbfile )


void SpectraFileHeader::setNotACandiateForSavingToDb()
{
  m_candidateForSavingToDb = false;
}

bool SpectraFileHeader::candidateForSavingToDb() const
{
  return m_candidateForSavingToDb;
}

bool SpectraFileHeader::shouldSaveToDb() const
{
  return (m_candidateForSavingToDb && m_user);
}

void SpectraFileHeader::setDbEntry( Wt::Dbo::ptr<UserFileInDb> entry )
{
  Dbo::ptr<UserFileInDb> initialentry;
  
  {
    RecursiveLock lock( m_mutex);
    if( m_fileDbEntry == entry )
      return;
    initialentry = m_fileDbEntry;
    m_fileDbEntry.reset();
  }
  
  if( initialentry && !initialentry.isTransient() )
  {
    // Remove the previous entry, unless it belongs to a saved state, in which case only the state may remove it.
    DataBaseUtils::DbTransaction transaction( *m_sql);
    Dbo::ptr<UserFileInDb> current = m_sql->session()->find<UserFileInDb>()
                                      .where( "id = ?" ).bind( initialentry.id() ).resultValue();
    if( current && !UserFileInDb::isOwnedByState( current, *m_sql->session() ) )
      current.remove();
    transaction.commit();
  }//if( initialentry )
  
  if( entry && entry.id() < 0 )
  {
    DataBaseUtils::DbTransaction transaction( *m_sql);
    m_sql->session()->add( entry);
    transaction.commit();
  }//if( entry && entry.isTransient() )
  
  {
    RecursiveLock lock( m_mutex);
    m_fileDbEntry = entry;
  }
}//void setDbEntry( Wt::Dbo::ptr<UserFileInDb> entry )


void SpectraFileHeader::clearDbEntry()
{
  RecursiveLock lock( m_mutex);
  m_fileDbEntry.reset();
}


Wt::Dbo::ptr<UserFileInDb> SpectraFileHeader::dbEntry()
{
  return m_fileDbEntry;
}//Wt::Dbo::ptr<UserFileInDb> dbEntry()


Wt::Dbo::ptr<UserFileInDb> SpectraFileHeader::writableDbEntry( bool &wasStateRow ) const
{
  wasStateRow = false;
  
  Dbo::ptr<UserFileInDb> entry;
  string uuid;
  {
    RecursiveLock lock( m_mutex);
    entry = m_fileDbEntry;
    uuid = m_uuid;
  }
  
  if( !entry )
    return entry;
  
  Dbo::ptr<UserFileInDb> standalone;
  
  {//begin interact with database
    DataBaseUtils::DbTransaction transaction( *m_sql);
    Wt::Dbo::Session &session = *m_sql->session();
    
    // A transient entry has been deleted from the database (e.g., its state was removed)
    if( entry.isTransient() )
    {
      entry.reset();
    }else
    {
      entry = session.find<UserFileInDb>().where( "id = ?" ).bind( entry.id() ).resultValue();
      wasStateRow = (entry && UserFileInDb::isOwnedByState( entry, session ));
    }
    
    // When disconnecting from a saved states entry, reuse this files most recent standalone entry, if
    //  there is one, so that repeatedly working from a state (e.g., resuming the end-of-session state
    //  each time the app starts) doesnt keep adding entries to the database.
    //  An entry imported from a package is never reused this way: it holds work from elsewhere, that the
    //  user has not chosen to carry on from, which this would silently overwrite.
    if( wasStateRow && !uuid.empty() && m_user )
    {
      Dbo::collection<Dbo::ptr<UserFileInDb>> candidates = session.find<UserFileInDb>()
        .where( "InterSpecUser_id = ? AND UUID = ? AND IsPartOfSaveState = 0 AND SnapshotParent_id IS NULL"
                " AND (SessionID IS NULL OR SessionID != ?)" )
        .bind( m_user.id() )
        .bind( uuid )
        .bind( std::string( UserFileInDb::sm_importedSessionId ) )
        .orderBy( "id desc" )
        .limit( 5 );
      const vector<Dbo::ptr<UserFileInDb>> rows( candidates.begin(), candidates.end() );
      
      for( const Dbo::ptr<UserFileInDb> &row : rows )
      {
        if( !UserFileInDb::isOwnedByState( row, session ) )
        {
          standalone = row;
          break;
        }
      }//for( const Dbo::ptr<UserFileInDb> &row : rows )
    }//if( wasStateRow && !uuid.empty() && m_user )
    
    transaction.commit();
  }//end interact with database
  
  if( !entry || wasStateRow )
  {
    // The entry was removed from the database, or belongs to a saved state; either way we need a
    //  standalone entry for this file - we will never write to a saved states entry.
    RecursiveLock lock( m_mutex);
    m_fileDbEntry = standalone;
    return standalone;
  }//if( !entry || wasStateRow )
  
  return entry;
}//Wt::Dbo::ptr<UserFileInDb> writableDbEntry( bool &wasStateRow ) const


void SpectraFileHeader::setBasicFileInDbInfo( UserFileInDb *info ) const
{
  RecursiveLock lock( m_mutex);
  
  info->user = m_user;
  info->uuid = m_uuid;
  if( static_cast<int>(info->uuid.length()) > UserFileInDb::sm_maxUuidLength )
    info->uuid = info->uuid.substr( 0, UserFileInDb::sm_maxUuidLength);
  info->sessionID       = m_appId;
  if( static_cast<int>(info->sessionID.length()) > UserFileInDb::sm_maxSessionIdLength )
    info->sessionID = info->sessionID.substr( 0, UserFileInDb::sm_maxSessionIdLength);
  
  info->filename      = m_displayName; //meas->filename();
  info->uploadTime    = m_uploadTime;
  info->serializeTime = WDateTime::currentDateTime();
  info->numSamples    = m_numSamples;
  info->isPassthrough = m_isPassthrough;
  info->totalLiveTime = m_totalLiveTime;
  info->totalRealTime = m_totalRealTime;
  info->totalGammaCounts      = m_totalGammaCounts;
  info->totalNeutronCounts    = m_totalNeutronCounts;
  info->numDetectors          = m_numDetectors;
  info->hasNeutronDetector    = m_hasNeutronDetector;
  info->measurementsStartTime = m_spectrumTime;
  info->userHasModified       = m_modifiedSinceDecode;
//  info->spectrumType
//  info->backgroundSpectrumId = -1;
}//void setBasicFileInDbInfo( UserFileInDb &entry )



void SpectraFileHeader::saveToDatabaseFromTempFileWorker() const
{
  string msg;
  WarningWidget::WarningMsgLevel level = WarningWidget::WarningMsgInfo;

  
  try
  {
    saveToDatabaseFromTempFile();
  }catch( FileToLargeForDbException &e )
  {
    msg = error_saving_spectrum_size_msg;
    msg += string(" ") + e.what();
    level = WarningWidget::WarningMsgInfo;
  }catch( Wt::Dbo::StaleObjectException & )
  {
    try
    {
      {
        DataBaseUtils::DbTransaction transaction( *m_sql);
        m_fileDbEntry.reread();
        transaction.commit();
      }
      
      saveToDatabaseFromTempFile();
      
      msg = error_saving_spectrum_stale_msg;
      level = WarningWidget::WarningMsgInfo;
    }catch( std::exception &e )
    {
      msg = error_saving_spectrum_msg;
      level = WarningWidget::WarningMsgHigh;
      cerr << "\n\nError saving spectrum to db from tmp file (2nd attempt): "
           << e.what() << endl;
    }//try / catch
  }catch( std::exception &e )
  {
    cerr << "\n\nThere was an error saving to the database from the "
         << "temporary file: " << e.what() << endl << endl;
    msg = error_saving_spectrum_msg;
    level = WarningWidget::WarningMsgHigh;
  }//try / catch
  
  
  if( !m_appId.empty() && msg.size() )
    postMessageToApp( msg, level, m_appId);
}//saveToDatabaseFromTempFileWorker(...)


void SpectraFileHeader::saveToDatabaseWorker(
                            std::shared_ptr<SpecMeas> measurment,
                            std::shared_ptr<SpectraFileHeader> header )
{
  string msg;
  WarningWidget::WarningMsgLevel level = WarningWidget::WarningMsgInfo;
  
  try
  {
    SpectraFileHeader::saveToDatabase( measurment, header);
  }catch( FileToLargeForDbException &e )
  {
    msg = error_saving_spectrum_size_msg;
    msg += string(" ") + e.what();
    level = WarningWidget::WarningMsgInfo;
  }catch( Wt::Dbo::StaleObjectException & )
  {
    try
    {
      {
        DataBaseUtils::DbTransaction transaction( *(header->m_sql));
        
        header->m_fileDbEntry.reread();
        transaction.commit();
      }
    
      SpectraFileHeader::saveToDatabase( measurment, header);
      
      msg = error_saving_spectrum_stale_msg;
      level = WarningWidget::WarningMsgInfo;
    }catch( std::exception &e )
    {
      msg = error_saving_spectrum_msg;
      level = WarningWidget::WarningMsgHigh;
      cerr << "\n\nError saving spectrum to database (2nd attempt): "
           << e.what() << endl;
    }//try / catch
  }catch( std::exception &e )
  {
    msg = error_saving_spectrum_msg;
    level = WarningWidget::WarningMsgHigh;
    cerr << "\n\nError saving spectrum to database: " << e.what() << endl;
  }//try / catch
  
  if( !header->m_appId.empty() && msg.size() )
    postMessageToApp( msg, level, header->m_appId);
}//void saveToDatabaseWorker( std::shared_ptr<SpecMeas> measurment )


void SpectraFileHeader::saveToDatabaseFromTempFile() const
{
  Dbo::ptr<UserFileInDb> fileDbEntry;
  
  {//begin locked section
    RecursiveLock lock( m_mutex);
    if( !shouldSaveToDb() )
      return;

    if( m_fileSystemLocation.empty() )
      throw runtime_error( "SpectraFileHeader::saveToDatabaseFromTempFile():"
                           " no cached file");
  }//end locked section
  
  // Grab a fresh copy of the entry (there is a chance m_fileDbEntry has gone stale), or if it belongs to
  //  a saved state, disconnect from it, and we'll create a new standalone entry below (we cant check if
  //  the file has been modified since the state was saved, as it isnt in memory).
  bool wasStateRow = false;
  fileDbEntry = writableDbEntry( wasStateRow );
  
  // Read the file before changing the database, so that if it can not be read, or is too large, an entry
  //  the database already has for this file is left as it was.
  auto newdata = std::make_unique<UserFileInDbData>();
  newdata->setFileData( m_fileSystemLocation, UserFileInDbData::sm_defaultSerializationFormat);
  
  Dbo::ptr<UserFileInDbData> data;
  change_stored_file( *m_sql, fileDbEntry, data, [&](){
    if( !fileDbEntry )
    {
      auto infoOwned = std::make_unique<UserFileInDb>();
      setBasicFileInDbInfo( infoOwned.get());
      fileDbEntry = m_sql->session()->add( std::move(infoOwned));
    }else
    {
      fileDbEntry.modify()->serializeTime = WDateTime::currentDateTime();
    }
    
    if( !fileDbEntry->filedata.empty() )
      data = fileDbEntry->filedata.front();
    
    newdata->fileInfo = fileDbEntry;
    if( data )
      (*data.modify()) = std::move(*newdata);
    else
      data = m_sql->session()->add( std::move(newdata));
  } );

  {
    RecursiveLock lock( m_mutex);
    m_fileDbEntry = fileDbEntry;
  }
  
  //XXX - a Wt::Dbo::StaleObjectException may be thrown if modifying the same
  //      UserFileInDbData object in another session - but this is unlikely
  //      to happen, so we wont worry about it
}//void saveToDatabaseFromTempFile() const


void SpectraFileHeader::saveToDatabase( std::shared_ptr<SpecMeas> meas,
                                        std::shared_ptr<SpectraFileHeader> header )
{
  header->saveToDatabase( meas);
}

void SpectraFileHeader::saveToDatabase( std::shared_ptr<const SpecMeas> input ) const
{
  if( !input )
    throw runtime_error( "\n\n\nSpectraFileHeader::saveToDatabase(): !input");
  
  Wt::log("info") << "Saving '" << input->filename() << " to DB.";
  
  std::shared_ptr<const SpecMeas> meas;
 
  {
    RecursiveLock lock( m_mutex);
    meas = m_weakMeasurmentPtr.lock();
  
    if( !m_weakMeasurmentPtr.expired() && meas != m_weakMeasurmentPtr.lock() )
      throw runtime_error( "SpectraFileHeader::saveToDatabase(): meas != m_weakMeasurmentPtr");
  
    if( !m_user || !m_user.session() )
      throw runtime_error( "SpectraFileHeader::saveToDatabase(): !m_user || !m_user.session()");
  }
  
  //In principle we should take a recursive mutex lock on meas for this entire function
  //  or do a deep copy...
  
#if( PERFORM_DEVELOPER_CHECKS && SpecUtils_ENABLE_EQUALITY_CHECKS )
  {//begin code block to do check
    string filepath = SpecUtils::temp_file_name("DevTestSaveToDb", InterSpecApp::tempDirectory());
    const string filename = filepath + ".n42";
    
    bool written = false;
    
    {
#ifdef _WIN32
      const std::wstring wfilename = SpecUtils::convert_from_utf8_to_utf16(filename);
      ofstream output( wfilename.c_str(), ios::binary | ios::out);
#else
      ofstream output( filename.c_str(), ios::binary | ios::out);
#endif
      if( !output.is_open() )
      {
        log_developer_error( __func__, "Failed to open temp output file");
      }else
      {
        written = meas->write_2012_N42( output);
        if( !written )
          log_developer_error( __func__, "Failed to write write_2012_N42");
      }
    }
    
    if( written )
    {
      SpecMeas newmeas;
      const bool read = newmeas.load_N42_file( filename);
      
      if( !read )
      {
        log_developer_error( __func__, "Failed to re-read in 2012 N42 file");
      }else
      {
        newmeas.set_filename( meas->filename());
        try
        {
          SpecMeas::equalEnough( *meas, newmeas);
          
          cout << "Saving SpecMeas to file and reading it back in worked" << endl;
        }catch( std::exception &e )
        {
          log_developer_error( __func__,
                               ("Failed check comparing re-serialized SpecMeas object: " + string(e.what())).c_str());
        }
      }
    }//if( written )
    
    SpecUtils::remove_file( filename);
  }//end code block to do check
#endif //#if( PERFORM_DEVELOPER_CHECKS )
  
  bool modifiedSinceDecode;
  
  {
    RecursiveLock lock( m_mutex);
    modifiedSinceDecode = m_modifiedSinceDecode = meas->modified_since_decode();
  }
  
  // If we are connected to an entry that belongs to a saved state, we will disconnect from it, and
  //  (if there are changes since the state was saved or loaded) create a new standalone entry.
  bool wasStateRow = false;
  Wt::Dbo::ptr<UserFileInDb> fileDbEntry = writableDbEntry( wasStateRow );
  
  if( wasStateRow )
  {
    bool modified;
    {
      RecursiveLock lock( m_mutex);
      modified = meas->modified();
    }
    
    if( !modified )
      return;
  }//if( wasStateRow )
  
  if( !fileDbEntry || fileDbEntry.isTransient() )
  {
    auto infoOwned = std::make_unique<UserFileInDb>();
    setBasicFileInDbInfo( infoOwned.get());  //takes lock of m_mutex during execution
    auto dataOwned = std::make_unique<UserFileInDbData>();
    UserFileInDbData *data = dataOwned.get();
    
    try
    {
      data->setFileData( meas, UserFileInDbData::sm_defaultSerializationFormat);
    }catch( FileToLargeForDbException &e )
    {
      throw e;
    }catch( std::exception &e )
    {
      throw runtime_error( e.what());
    }//try / catch
    
    Dbo::ptr<UserFileInDbData> dataPtr;
    change_stored_file( *m_sql, fileDbEntry, dataPtr, [&](){
      fileDbEntry = m_sql->session()->add( std::move(infoOwned));
      data->fileInfo = fileDbEntry;
      dataPtr = m_sql->session()->add( std::move(dataOwned));
    } );
  }else
  {
    // Note: `writableDbEntry(...)` gave us a fresh copy of the entry from the database.
    typedef Dbo::collection<Dbo::ptr<UserFileInDbData> > Files;
    
    Dbo::ptr<UserFileInDbData> data;
    
    {//begin interact with database
      DataBaseUtils::DbTransaction transaction( *m_sql);
      for( Files::const_iterator i = fileDbEntry->filedata.begin();
          i != fileDbEntry->filedata.end(); ++i )
      {
        data = *i;
        break;
      }
      
      transaction.commit();
    }//end interact with database
    
    if( data )
    {
      bool modified;
      
      {
        RecursiveLock lock( m_mutex);
        modified = meas->modified();
      }

      if( !modified )
      {
        cerr << "Spectrum '" << input->filename() << "' has not been modified, not re-writing to database" << endl;
        return;
      }//if( !meas->modified() )
      
      Wt::log("info") << "Updating spectrum in database for '" << input->filename() << "'.";
      
      // Make a copy of the `UserFileInDbData`, so we can do the work of serializing things, while
      //  not holding a DB transaction
      UserFileInDbData newdata = *data;
      newdata.setFileData( meas, UserFileInDbData::sm_defaultSerializationFormat);
      
      change_stored_file( *m_sql, fileDbEntry, data, [&](){
        (*data.modify()) = newdata;
        fileDbEntry.modify()->userHasModified = modifiedSinceDecode;
        fileDbEntry.modify()->serializeTime = WDateTime::currentDateTime();
      } );
    }else
    {
      auto dataptrOwned = std::make_unique<UserFileInDbData>();
      dataptrOwned->fileInfo = fileDbEntry;
      try
      {
        dataptrOwned->setFileData( meas, UserFileInDbData::sm_defaultSerializationFormat);
      }catch( std::exception &e )
      {
        try
        {
          DataBaseUtils::DbTransaction transaction( *m_sql);
          fileDbEntry.remove();
          transaction.commit();
        }catch(...){}

        {
          RecursiveLock lock( m_mutex);
          m_fileDbEntry.reset();
        }

        throw runtime_error( e.what());
      }//try / catch

      change_stored_file( *m_sql, fileDbEntry, data, [&](){
        data = m_sql->session()->add( std::move(dataptrOwned));
        Wt::log("info") << "Adding '" << meas->filename() << "' spectrum to the database"
                        << " with parent id " << m_fileDbEntry.id();
        fileDbEntry.modify()->serializeTime = WDateTime::currentDateTime();
      } );
    }//if( !data )
  }//if( m_fileDbEntry )
  
  {
    DataBaseUtils::DbTransaction transaction( *m_sql);
    m_sql->session()->flush();  //needed so fileDbEntry.id() will be come not -1
    transaction.commit();
  }
  
  {
    RecursiveLock lock( m_mutex);
    m_fileDbEntry = fileDbEntry;
  }
  
  
  {
    std::shared_ptr<SpecMeas> ncmeas;
  
    {
      RecursiveLock lock( m_mutex);
      ncmeas = m_weakMeasurmentPtr.lock();
      
      // If the file is connected to a user-saved state, leave it marked as modified, so the work
      //  will still be saved as that states auto-saved work (see InterSpec::saveStateAtForegroundChange)
      if( ncmeas && (ncmeas->dbStateId() < 0) )
        ncmeas->reset_modified();
    }
  }
}//void SpectraFileHeader::saveToDatabase(...)


std::shared_ptr<SpecMeas> SpectraFileHeader::readFromDataBase() const
{
  long long int fileDbEntryID;
  
  {
    RecursiveLock lock( m_mutex);
    if( !m_fileDbEntry )
      throw runtime_error( "SpectraFileHeader::readFromDataBase(): "
                           "no database entry");
    fileDbEntryID = m_fileDbEntry.id();
  }

  Wt::Dbo::ptr<UserFileInDb> fileDbEntry;
  
  {//Start interacting with DB
    DataBaseUtils::DbTransaction transaction( *m_sql);
    fileDbEntry = m_sql->session()->find<UserFileInDb>().where("id = ?").bind( fileDbEntryID);
    transaction.commit();
    
    if( !fileDbEntry )
      throw runtime_error( "SpectraFileHeader::readFromDataBase(): "
                           "no database entry");
  }//End interacting with DB
  
  
  Dbo::ptr<UserFileInDbData> data;
  
  {//begin interaction with db
    DataBaseUtils::DbTransaction transaction( *m_sql);
  
    typedef Dbo::collection<Dbo::ptr<UserFileInDbData> > Files;
    if( fileDbEntry && fileDbEntry->filedata.size() )
      data = m_fileDbEntry->filedata.front();

    transaction.commit();
  }//end interaction with db
  
  std::shared_ptr<SpecMeas> meas = data->decodeSpectrum();

  if( meas )
    cerr << "Read spectrumFile from database" << endl;
  else
    cerr << "Failed to read spectrumFile from database" << endl;
  
  if( meas )
  {
    RecursiveLock lock( m_mutex);
    meas->reset_modified();
  }
  
  return meas;
}//std::shared_ptr<SpecMeas> readFromDataBase() const
#endif //#if( USE_DB_TO_STORE_SPECTRA )

void SpectraFileHeader::releaseCacheReference()
{
  m_cachedMeasurement.reset();
}//void releaseCacheReference()


void SpectraFileHeader::setKeepCachedInMemmorry( bool cache )
{
  m_keepCache = cache;
  if( !cache )
    releaseCacheReference();

  if( cache )
  {
    std::shared_ptr<SpecMeas> memObj = m_weakMeasurmentPtr.lock();
    if( memObj && !m_cachedMeasurement )
      m_cachedMeasurement = m_weakMeasurmentPtr.lock();
    else if( m_cachedMeasurement != memObj )
      m_weakMeasurmentPtr = m_cachedMeasurement;
  }//if( cache )
}//void setKeepCachedInMemmorry( bool cache )



std::shared_ptr<SpecMeas> SpectraFileHeader::initFile(
                                           const std::string &filename,
                                           const SpecUtils::ParserType parseType,
                                           std::string orig_file_ending ) throw()
{
  try
  {
    std::shared_ptr<SpecMeas> info = std::make_shared<SpecMeas>();

    const bool success = info->load_file( filename, parseType, orig_file_ending);

    if( success )
    {
      //Make sure the file we're opening doesn't have erroneous DB state indexes in it, which could
      //  cause us to overwrite a state.
      // I *think* all opening of spectrum files from filesystem go through here of `setFile(...)`.
      //Currently we are not writing this info to the SpecFile, so this call is not actually needed.
      info->setDbStateId( -1 ); //JIV
      
      RecursiveLock lock( m_mutex);
      m_weakMeasurmentPtr = info;
      return info;
    }//if( success )

  }catch( const std::exception &e )
  {
    cerr << "SpectraFileHeader::initFile(...) caught exception:\n\t" << e.what() << endl;
  }catch(...)
  {
    cerr << "SpectraFileHeader::initFile(...) caught unknown exception!" << endl;
  }

  return std::shared_ptr<SpecMeas>();
}//std::shared_ptr<SpecMeas> initFile( const std::string &filename, ParserType parseType ) throw()


void SpectraFileHeader::errorSavingCallback( std::string fileLocation,
                                             std::shared_ptr<SpecMeas> meas ) const
{
  RecursiveLock lock( m_mutex);
  cerr << "SpectraFileHeader::errorSavingCallback(...)\n\tThere was an error saving file to location: "
       << fileLocation << " - will keep it in memory instead" << endl;

  // Nothing is lost by keeping the SpecMeas in memory, so there is no need to tell the user.
  //  `m_fileSystemLocation` still points to the previously written file, if there was one.
  const std::shared_ptr<SpecMeas> current = m_weakMeasurmentPtr.lock();
  if( !meas || (meas == current) )
    m_cachedMeasurement = current;
}//void SpectraFileHeader::errorSavingCallback()




void SpectraFileHeader::saveToFileSystemImmediately( SpecMeas *meas ) const
{
  RecursiveLock lock( m_mutex);
  m_modifiedSinceDecode = meas->modified_since_decode();
  
  try
  {
    if( !meas )
      throw runtime_error( "You must pass in a SpecMeas object to save.");

    // Keep the database state connection, so it can be restored when the file is parsed back in.
    if( !m_userStateDbIdSetDirectly )
      m_userStateDbId = meas->dbStateId();
    m_userStateDbIdSetDirectly = false;
    
    std::shared_ptr<SpecMeas> from_mem = measurementIfInMemory();
    if( from_mem && from_mem.get() != meas )
      throw runtime_error( "SpecMeas passed in is not the same as in memmorry");

    const string tempfile = SpecUtils::temp_file_name( temp_file_stem( m_displayName ),
                                                       InterSpecApp::tempDirectory() );
    if( !meas->save2012N42File( tempfile, nullptr ) )
    {
      SpecUtils::remove_file( tempfile );  //It may be partially written
      
      // `meas` is likely being destructed, so we cant keep it in memory, like `errorSavingCallback(...)` does.
      postMessageToApp( WString::tr("sfm-err-temp-save")
                          .arg( WString::fromUTF8( Wt::Utils::htmlEncode(m_displayName) ) ),
                        WarningWidget::WarningMsgHigh, m_appId );
      
      throw runtime_error( "Failed to write 2012 N42 to: " + tempfile );
    }
    
    // Only replace the previous copy once the new one is written, so a failure doesnt lose the file.
    if( !m_fileSystemLocation.empty() )
      SpecUtils::remove_file( m_fileSystemLocation );
    m_fileSystemLocation = tempfile;

//#if( USE_DB_TO_STORE_SPECTRA )
//    if( shouldSaveToDb() )
//      saveToDatabaseFromTempFileWorker();
//#endif
  }catch( std::exception &e )
  {
    cerr << "SpectraFileHeader::saveToFileSystemImmediately(...)\n\tCaught: " << e.what() << endl;
  }//try / catch
}//void saveToFileSystemImmediately( SpecMeas *meas ) const



void SpectraFileHeader::saveWhenDeleted( const std::shared_ptr<SpecMeas> &info ) const
{
  const int id = ++m_saveWhenDeletedId;
  const std::weak_ptr<const SpectraFileHeader> weak_this = weak_from_this();
  
  info->aboutToBeDeleted().connect( [weak_this, id, rawInfo = info.get()](){
    std::shared_ptr<const SpectraFileHeader> self = weak_this.lock();
    if( !self )
      return;
    
    {
      RecursiveLock lock( self->m_mutex );
      if( id == self->m_saveWhenDeletedId )
        self->saveToFileSystemImmediately( rawInfo );
    }
    let_go_in_session( std::move(self) );
  } );
}//void saveWhenDeleted( const std::shared_ptr<SpecMeas> &info ) const


void SpectraFileHeader::dontSaveWhenDeleted() const
{
  ++m_saveWhenDeletedId;
}//void dontSaveWhenDeleted() const


void SpectraFileHeader::saveToFileSystem( std::shared_ptr<SpecMeas> measurment ) const
{
  bool success = false;
  std::shared_ptr<SpecMeas> info;

  try
  {
    std::shared_ptr<SpecMeas> from_mem;
    
    {
      RecursiveLock lock( m_mutex);
      from_mem = measurementIfInMemory();
    }
    
    
    if( (from_mem && measurment) && (from_mem!=measurment) )
      throw runtime_error( "Measurement passed in is not same as currently in memory");

    if( !measurment && !from_mem )
      from_mem = parseFile();

    info = from_mem ? from_mem : measurment;

    if( !info )
      throw runtime_error( "There is no SpecUtils::SpecFile anywhere to save");

    {
      RecursiveLock lock( m_mutex);
      m_modifiedSinceDecode = info->modified_since_decode();
    }
    
    //cerr << "In SpectraFileHeader::saveToFileSystem(...) for '"
    //     << info->filename() << "' m_modifiedSinceDecode="
    //     << m_modifiedSinceDecode << endl;

    const string tempfile = SpecUtils::temp_file_name( temp_file_stem( m_displayName ),
                                                       InterSpecApp::tempDirectory() );

    {
      RecursiveLock lock( m_mutex);
      m_userStateDbId = info->dbStateId();
      m_userStateDbIdSetDirectly = false;
    }
    
    success = true;
    
//    success = info->save_native_file( tempfile.generic_string());
    
    // The callbacks are called from another thread, where by then `this` may have been deleted.
    const std::weak_ptr<const SpectraFileHeader> weak_this = weak_from_this();
    
    const std::function<void()> error_callback = [weak_this, tempfile, info](){
      SpecUtils::remove_file( tempfile );  //It may be partially written
      if( std::shared_ptr<const SpectraFileHeader> self = weak_this.lock() )
      {
        self->errorSavingCallback( tempfile, info );
        let_go_in_session( std::move(self) );
      }
    };
    
    // Only replace the previous copy once the new one is written, so a failure doesnt lose the file.
    const std::function<void()> success_callback = [weak_this, tempfile, info](){
      bool wanted = false;
      if( std::shared_ptr<const SpectraFileHeader> self = weak_this.lock() )
      {
        {
          RecursiveLock lock( self->m_mutex );
          wanted = (self->measurementIfInMemory() == info);
          if( wanted )
          {
            if( !self->m_fileSystemLocation.empty() )
              SpecUtils::remove_file( self->m_fileSystemLocation );
            self->m_fileSystemLocation = tempfile;
          }
        }
        let_go_in_session( std::move(self) );
      }//if( this object still exists )
      
      if( !wanted )
        SpecUtils::remove_file( tempfile );
    };
    
    SpecMeas::save2012N42FileInClientThread( info, tempfile, error_callback, success_callback );
    
    
//#if( USE_DB_TO_STORE_SPECTRA )
//    if( m_app && shouldSaveToDb() )
//    {
//      std::function<void(void)> worker
//                  = m_app->bind( boost::bind( &SpectraFileHeader::saveToDatabaseWorker, this, measurment ));
//      WServer::instance()->post( m_app->sessionId(), worker);
//    }else if( m_candidateForSavingToDb )
//    {
//      cerr << "\n\nSpectraFileHeader::saveToFileSystem(...)\n\tSerious error: m_app is invalid"
//           << endl << endl;
//    }//if( m_app ) / else
//#endif
  }catch( std::exception &e )
  {
    cerr << "SpectraFileHeader::saveToFileSystem(...)\n\tCaught: " << e.what() << endl;

    //XXX - should notify user of the error here?

    success = false;
  } //try / catch

  if( !success )
  {
    cerr << "SpectraFileHeader::saveToFileSystem(...)\n\tWarning, couldnt save temp file "
         << " - am caching instead" << endl;
    if( info )
    {
      RecursiveLock lock( m_mutex);
      m_cachedMeasurement = info;
      m_weakMeasurmentPtr = info;
    }
  }//if( !success )
}//void saveToFileSystem()


struct SpectraHeaderMaker
{
  std::shared_ptr<const SpecMeas> m_info;
  vector<SpectraHeader>::iterator m_headerPos;  //expects m_headerPos through m_headerPos+m_samplenums->size()-1 to be allocated and assinable
  vector<int>::const_iterator m_sampleNumBegin;
  vector<int>::const_iterator m_sampleNumEnd;

  SpectraHeaderMaker( std::shared_ptr<const SpecMeas> info,
                      vector<int>::const_iterator sample_num_begin,
                      vector<int>::const_iterator sample_num_end,
                      vector<SpectraHeader>::iterator headerpos )
    : m_info( info ), m_headerPos( headerpos ),
      m_sampleNumBegin( sample_num_begin ), m_sampleNumEnd( sample_num_end )
  {
  }

  void operator()()
  {
    for( vector<int>::const_iterator iter = m_sampleNumBegin;
         iter != m_sampleNumEnd;
         ++iter )
    {
      const int sample = *iter;
      vector< std::shared_ptr<const SpecUtils::Measurement> > measurements
                                      = m_info->sample_measurements( sample);
      m_headerPos->init( measurements);
      ++m_headerPos;
    }//for( const int sample_number : sample_numbers )
  }//void operator()()
};//struct SpectraHeaderMaker


void SpectraFileHeader::setMeasurmentInfo( std::shared_ptr<SpecMeas> info )
{
  RecursiveLock lock( m_mutex);

  m_userStateDbId = -1;  // Only valid while a (previous) measurement is not in memory
  m_userStateDbIdSetDirectly = false;
  m_uploadTime = WDateTime::currentDateTime();

  refreshDisplayInfo( info );

  if( m_keepCache )
    m_cachedMeasurement = info;

  m_weakMeasurmentPtr = info;


  if( m_fileSystemLocation.size() )
  {
    SpecUtils::remove_file( m_fileSystemLocation);
    m_fileSystemLocation = "";
  }//if( m_fileSystemLocation.size() )


  if( info )
    saveWhenDeleted( info );
}//void setMeasurmentInfo( std::shared_ptr<SpecMeas>);


void SpectraFileHeader::refreshDisplayInfo( const std::shared_ptr<const SpecMeas> &info )
{
  if( !info )
    return;

  RecursiveLock lock( m_mutex);

  m_displayName = info->filename();

  const set<int> sample_numbers = info->sample_numbers();
  const vector<int> &detector_numbers = info->detector_numbers();
  m_numSamples = static_cast<int>( sample_numbers.size());
  m_isPassthrough = info->passthrough();
  m_riidSummary = riidAnaSummary( info);

  m_totalLiveTime = info->gamma_live_time();
  m_totalRealTime = info->gamma_real_time();
  m_totalGammaCounts = info->gamma_count_sum();
  m_totalNeutronCounts = info->neutron_counts_sum();
  m_numDetectors = static_cast<int>( info->detector_numbers().size());
  m_hasNeutronDetector = !info->neutron_detector_names().empty();
  m_numChannels = info->num_gamma_channels();
  m_serialNumber = info->instrument_id();
  m_locationName = info->measurement_location_name();
  
  m_instrument = info->manufacturer();
  if( !info->instrument_model().empty() )
    m_instrument += (m_instrument.empty() ? "" : " ") + info->instrument_model();
  if( m_instrument.empty() && (info->detector_type() != SpecUtils::DetectorType::Unknown) )
    m_instrument = SpecUtils::detectorTypeToString( info->detector_type() );
  
  m_uuid = info->uuid();
  if( static_cast<int>(m_uuid.length()) > UserFileInDb::sm_maxUuidLength )
    m_uuid = m_uuid.substr( 0, UserFileInDb::sm_maxUuidLength);
  
  m_modifiedSinceDecode = info->modified_since_decode();
  
  // Incase we are updating an already filled out entity, clear out some variables we will fill in
  m_samples.clear();
  m_hasNeutronDetector = false;
  m_totalNeutronLiveTime = 0.0f;
  m_spectrumTime = Wt::WDateTime();
  
  for( const int sample : sample_numbers )
  {
    for( const int detector : detector_numbers )
    {
      const std::shared_ptr<const SpecUtils::Measurement> meas = info->measurement( sample, detector);
      //This next line is not necessary, as long as we properly initialized 'info'
      m_hasNeutronDetector |= (meas && meas->contained_neutron());
      if( meas )
        m_totalNeutronLiveTime += meas->neutron_live_time();
      if( meas && (sample == (*sample_numbers.begin())) && !SpecUtils::is_special( meas->start_time() ) )
        m_spectrumTime = WDateTime::fromTime_t( std::chrono::system_clock::to_time_t( meas->start_time() ));
    }//for( const int detector : detector_numbers )
  }//for( const int sample : sample_numbers )

  const size_t nsamplenums = sample_numbers.size();


  if( nsamplenums < 250 ) //250 is arbitrary
  {
    for( const int sample_number : sample_numbers )
    {
      vector< std::shared_ptr<const SpecUtils::Measurement> > measurements
                                      = info->sample_measurements( sample_number);
      m_samples.push_back( SpectraHeader( measurements ));
    }//for( const int sample_number : sample_numbers )
  }else
  {
    //We'll do this multithreaded
//    const vector<int> sample_num_vec( sample_numbers.begin(), sample_numbers.end());
    vector<int> sample_num_vec( nsamplenums);
    std::copy( sample_numbers.begin(), sample_numbers.end(),
               sample_num_vec.begin());

    const int nthread = SpecUtilsAsync::num_logical_cpu_cores();
    const size_t meas_per_thread = std::max( nsamplenums / nthread, size_t(1) );

//    vector<SpectraHeaderMaker> workers;
    SpecUtilsAsync::ThreadPool pool;
    m_samples.resize( nsamplenums);

    for( size_t pos = 0; pos < nsamplenums; pos += meas_per_thread )
    {
      vector<int>::const_iterator start, end;
      start = sample_num_vec.begin() + pos;

      if( (pos + meas_per_thread) <= nsamplenums )
        end = start + meas_per_thread;
      else
        end = sample_num_vec.begin() + nsamplenums;

      pool.post( SpectraHeaderMaker( info, start, end, m_samples.begin()+pos ));
//      workers.push_back(
//                SpectraHeaderMaker( info, start, end, m_samples.begin()+pos ));
    }//for( size_t pos = 0; pos < nstart; pos += meas_per_thread )

//    SpecUtils::do_asyncronous_work( workers, false);
    pool.join();
  }//if( sample_numbers.size() < 250 ) / else
  
  // For multiple samples, only show a title they all share.
  m_title.clear();
  if( m_samples.size() == 1 )
  {
    m_title = m_samples.front().title;
  }else
  {
    const vector<shared_ptr<const SpecUtils::Measurement>> meass = info->measurements();
    for( size_t i = 0; i < meass.size(); ++i )
    {
      if( i == 0 )
      {
        m_title = meass[0]->title();
      }else if( meass[i]->title() != m_title )
      {
        m_title.clear();
        break;
      }
    }//for( loop over records )
  }//if( single sample ) / else
}//void refreshDisplayInfo( const std::shared_ptr<const SpecMeas> & )


void SpectraFileHeader::setFile( const std::string &displayFileName, std::shared_ptr<SpecMeas> info )
{
  if( !info )
    throw runtime_error( "Not a valid spectrum file.");
  
  RecursiveLock lock( m_mutex);
    
  m_weakMeasurmentPtr = info;
  
  info->set_filename( displayFileName);
  
  info->reset_modified();
  info->reset_modified_since_decode();
  
  //Make sure the file we're opening doesn't have erroneous DB state indexes in it, which could
  //  cause us to overwrite a state.
  // I *think* all opening of spectrum files from filesystem go through here of `initFile(...)`.
  //Currently we are not writing this info to the SpecFile, so this call is not actually needed.
  info->setDbStateId( -1 ); //JIC
  
  m_modifiedSinceDecode = false;
  
  setMeasurmentInfo( info);
}//void setFile( const std::string &displayFileName, std::shared_ptr<SpecMeas> meas);


std::shared_ptr<SpecMeas> SpectraFileHeader::setFile(
                                   const std::string &displayFileName,
                                   const std::string &filename,
                                   SpecUtils::ParserType parseType )
{
  Wt::log("debug") << "SpectraFileHeader::setFile('" << displayFileName << "', '" << filename << "')";
  try
  {
    if( !SpecUtils::is_file(filename) )
      throw runtime_error( "");
  }catch(...)
  {
    Wt::log("error") << "Could not access the file '"
         << displayFileName << "', located at '" << filename << "'";
    
    throw runtime_error( "Could not access file '" + displayFileName + "'");
  }//try / catch
  
  string orig_file_ending = SpecUtils::file_extension(displayFileName);
  shared_ptr<SpecMeas> info = initFile( filename, parseType, orig_file_ending);
  if( !info )
  {
    throw std::runtime_error( "Could not open '" + displayFileName
                             + "' with any of the available decoders, sorry.");
  }
  
  setFile( displayFileName, info);

  return info;
}//setFile(...)


std::shared_ptr<SpecMeas> SpectraFileHeader::parseFile() const
{
  string filesystemlocation;
 
  {//begin mutex protected code
    RecursiveLock lock( m_mutex);
    if( m_cachedMeasurement )
      return m_cachedMeasurement;
  
    std::shared_ptr<SpecMeas> memObj = m_weakMeasurmentPtr.lock();

    if( memObj )
      return memObj;
  
    filesystemlocation = m_fileSystemLocation;
  }//end mutex protected code
  
  cerr << "In parseFile() and not using weak ptr" << endl;

  bool success = false;
  auto info = std::make_shared<SpecMeas>();

  // Parse from the data, rather than with `SpecMeas::load_N42_file(...)`, which would set the files name to
  //  the temporary files path; this way the files own name (written in InterSpec's part of the N42) is kept.
  try
  {
    std::vector<char> data;
    SpecUtils::load_file_data( filesystemlocation.c_str(), data );
    success = !data.empty() && info->load_N42_from_data( &data.front(), (&data.front()) + data.size() );
  }catch( std::exception & )
  {
    success = false;
  }

  if( success && info->filename().empty() )
  {
    RecursiveLock lock( m_mutex );
    info->set_filename( m_displayName );
  }

  if( !success )
  {
    stringstream msg;
    msg << "SpectraFileHeader::parseFile():\n\tfor some reason I couldnt parse "
        << m_fileSystemLocation << " using method using the expected native "
        << "binary method - this is odd and probably an internal logic error, "
        << "please report this error";
            cout<<"Exit 3 LOCK parseFile"<<endl;
    throw std::runtime_error( msg.str());
  }//if( !success )  
  
  {//begin mutex protected code
    RecursiveLock lock( m_mutex);
    if( m_keepCache )
      m_cachedMeasurement = info;
    m_weakMeasurmentPtr = info;
    
    // TODO: Should consider using an on error callback for following connections
    if( info )
    {
      // Restore mappings of sample numbers in this file, to UserState indexes in the database
      info->setDbStateId( m_userStateDbId );
      m_userStateDbId = -1;
      m_userStateDbIdSetDirectly = false;
      
      saveWhenDeleted( info );
    }//if( info )

  }//end mutex protected code
  
  
  return info;
}//std::shared_ptr<SpecMeas> parseFile() const


std::shared_ptr<SpecMeas> SpectraFileHeader::measurementIfInMemory() const
{
  return m_weakMeasurmentPtr.lock();
}//std::shared_ptr<SpecMeas> measurementIfInMemory()


long long int SpectraFileHeader::dbStateId() const
{
  RecursiveLock lock( m_mutex );
  const std::shared_ptr<SpecMeas> meas = m_cachedMeasurement ? m_cachedMeasurement : m_weakMeasurmentPtr.lock();
  return meas ? meas->dbStateId() : m_userStateDbId;
}//long long int dbStateId() const


void SpectraFileHeader::setDbStateId( const long long int stateId )
{
  RecursiveLock lock( m_mutex );
  const std::shared_ptr<SpecMeas> meas = m_cachedMeasurement ? m_cachedMeasurement : m_weakMeasurmentPtr.lock();
  if( meas )
    meas->setDbStateId( stateId );
  else
  {
    m_userStateDbId = (stateId < 0) ? -1 : stateId;
    m_userStateDbIdSetDirectly = true;
  }
}//void setDbStateId( const long long int stateId )


int SpectraFileHeader::numSamples() const
{
  return m_numSamples;
}//int numSamples() const


Wt::WString SpectraFileHeader::displayName() const
{
  return m_displayName;
}


const Wt::WDateTime &SpectraFileHeader::uploadTime() const
{
  return m_uploadTime;
}


float SpectraFileHeader::totalLiveTime() const
{
  return m_totalLiveTime;
}


float SpectraFileHeader::totalRealTime() const
{
  return m_totalRealTime;
}


float SpectraFileHeader::totalGammaCounts() const
{
  return m_totalGammaCounts;
}


float SpectraFileHeader::totalNeutronCounts() const
{
  return m_totalNeutronCounts;
}


int SpectraFileHeader::numDetectors() const
{
  return m_numDetectors;
}


const std::string &SpectraFileHeader::riidSummary() const
{
  return m_riidSummary;
}


bool SpectraFileHeader::passthrough() const
{
  return m_isPassthrough;
}


bool SpectraFileHeader::hasNeutronDetector() const
{
  return m_hasNeutronDetector;
}


const Wt::WDateTime &SpectraFileHeader::spectrumTime() const
{
  return m_spectrumTime;
}


SpectraFileModel::SpectraFileModel()
  : WAbstractItemModel()
{
  //m_spectra
}


SpectraFileModel::~SpectraFileModel()
{
}


int SpectraFileModel::columnCount( const Wt::WModelIndex &parent ) const
{
  const Level indexLevel = level(parent);
  switch( indexLevel )
  {
    case FileHeaderLevel:
      return static_cast<int>( NumDisplayFields);
    case SampleLevel:
      return 0;
    case InvalidLevel:
      return static_cast<int>( NumDisplayFields);
  }//switch( level(index) )

  return 0;
//  if( parent.internalPointer() )
//    return 0;
//  return static_cast<int>( NumDisplayFields);
}//int columnCount(...)


int SpectraFileModel::rowCount( const Wt::WModelIndex &parent ) const
{  
  const Level indexLevel = level(parent);
  switch( indexLevel )
  {
    case FileHeaderLevel:
    {
      const int row = parent.row();
      if( row >= static_cast<int>( m_spectra.size() ) )
        return 0;

      std::shared_ptr<const SpectraFileHeader> header = m_spectra[row];
      if( !header )
        return 0;

      const int nspectra = header->numSamples();
      if( nspectra < 2 )
        return 0;

      return nspectra;
    }//case SpectraFileModel::FileHeaderLevel:

    case SampleLevel:
      return 0;
    case InvalidLevel:
      return static_cast<int>( m_spectra.size());
  }//switch( level(index) )

//  if( parent.internalPointer() )
//    return 0;
//  if( !parent.isValid() )
//    return static_cast<int>( m_spectra.size());
//  const int row = parent.row();
//  if( row >= static_cast<int>( m_spectra.size() ) )
//    return 0;
//  std::shared_ptr<SpectraFileHeader> header = m_spectra[row];
//  if( !header )
//    return 0;
//  const int nspectra = header->numSamples();
//  if( nspectra < 2 )
//    return 0;
//  return nspectra;
  return 0;
}//int rowCount(...)


Wt::cpp17::any SpectraFileModel::data( const Wt::WModelIndex &index,
                                   Wt::ItemDataRole role ) const
{
  const bool editRole = (role == Wt::ItemDataRole::Edit);
  if( (role != Wt::ItemDataRole::Display) && !(editRole && isEditable(index)) )
    return Wt::cpp17::any();

  const Level indexLevel = level(index);

  if( indexLevel == InvalidLevel )
  {
    cerr << "\t!index.isValid()" << endl;
    return Wt::cpp17::any();
  }//if( indexLevel == InvalidLevel )

  const int row = index.row();
  stringstream strm;
  strm.setf( ios::fixed);

  // Formats a value with 1 decimal if close to an integer, otherwise `ndec` decimals
  const auto streamValue = [&strm]( const double value, const int nIntDec, const int ndec ){
    strm << setprecision( is_close_to_int(value) ? nIntDec : ndec ) << value;
  };
  
  const auto streamRate = [&strm]( const double rate ){
    if( rate >= 0.0 )
      strm << setprecision( 2 ) << rate;
  };
  
  if( indexLevel == SampleLevel )
  {
    //the parent index will have a null pointer, but the index.internalPointer()
    //  will point to its parent
    SpectraFileHeader *fileHeader = (SpectraFileHeader *)index.internalPointer();
    if( !fileHeader )
      throw std::runtime_error( "SpectraFileModel::data(...): Serious logic"
                                " error, valid WModelIndex should always have a"
                                " valid internal pointer when it has a parent");

    //now make sure this is still a valid pointer to a parent
    bool found = false;
    for( size_t i = 0; !found && i < m_spectra.size(); ++i )
      found = (found || (m_spectra[i].get()==fileHeader));

    if( !found )
    {
      cerr << "SpectraFileModel::data(...):\n\tfailed to find spectra, returning empty answer"
           << endl;
      return Wt::cpp17::any();
    }//if( !found )

    if( row >= static_cast<int>( fileHeader->m_samples.size() ) )
    {
      cerr << "\trow >= static_cast<int>( fileHeader->m_samples.size() ) row="
           << row << ", fileHeader->m_samples.size()="
           << fileHeader->m_samples.size() << endl;
      return Wt::cpp17::any();
    }

    const SpectraHeader &spectra_header = fileHeader->m_samples[row];

    const DisplayFields field = DisplayFields( index.column());
    
    switch( field )
    {
      case kDisplayName:
        strm << spectra_header.remarks;
      break;
        
      case kTitle:
        return Wt::cpp17::any( WString::fromUTF8( spectra_header.title ) );
        
      case kNumDetectors:
        strm << spectra_header.detector_numbers_.size();
      break;
      
      case kUploadTime:     case kRiidResult:   case kNumChannels:
      case kInstrument:     case kSerialNumber: case kLocationName:
      break;
        
      case kNumMeasurements:
        strm << (row+1);
      break;
        
      case kLiveTime:
        streamValue( spectra_header.live_time, 1, 2 );
      break;
        
      case kRealTime:
        streamValue( spectra_header.real_time, 1, 2 );
      break;
        
      case kGammaCounts:
        streamValue( spectra_header.gamma_counts_, 0, 2 );
      break;
        
      case kGammaCps:
        streamRate( count_rate( spectra_header.gamma_counts_, spectra_header.gamma_live_time_ ) );
      break;
        
      case kNeutronCounts:
        if( spectra_header.contained_neutron_ )
          streamValue( spectra_header.neutron_counts_, 0, 2 );
      break;
        
      case kNeutronCps:
        if( spectra_header.contained_neutron_ )
          streamRate( count_rate( spectra_header.neutron_counts_, spectra_header.neutron_live_time_ ) );
      break;
        
      case kSpectrumTime:
        strm << spectra_header.start_time.toString( DATE_TIME_FORMAT_STR);
      break;
        
      case kSourceType:
        return Wt::cpp17::any( source_type_str( spectra_header.spectra_type ) );
        
      case NumDisplayFields:
      break;
    };//switch( field )
    
    string str = strm.str();
    
    //get rid of malicious stuff here
    
    if( !str.empty() )
      return Wt::cpp17::any( WString(str));
    return Wt::cpp17::any();
  }//if( index.parent().isValid() )

//  indexLevel == FileHeaderLevel

  if( row >= static_cast<int>( m_spectra.size() ) )
  {
    cerr << "\trow >= static_cast<int>( m_spectra.size() )" << endl;
    return Wt::cpp17::any();
  }

  std::shared_ptr<SpectraFileHeader> header = m_spectra[row];
  
  const DisplayFields field = DisplayFields( index.column());
  
  switch( field )
  {
    case kDisplayName:
      return Wt::cpp17::any( header->displayName() );
      
    case kTitle:
      return Wt::cpp17::any( WString::fromUTF8( header->m_title ) );
      
    case kUploadTime:
      strm << header->uploadTime().toString( DATE_TIME_FORMAT_STR);
    break;
      
    case kRiidResult:
      strm << header->riidSummary();
    break;
      
    case kNumMeasurements:
      strm << header->numSamples();
    break;
      
    case kNumDetectors:
      strm << header->numDetectors();
    break;
      
    case kLiveTime:
      streamValue( header->totalLiveTime(), 1, 2 );
    break;
      
    case kRealTime:
      streamValue( header->totalRealTime(), 1, 2 );
    break;
      
    case kGammaCounts:
      streamValue( header->totalGammaCounts(), 0, 2 );
    break;
      
    case kGammaCps:
      streamRate( count_rate( header->totalGammaCounts(), header->totalLiveTime() ) );
    break;
      
    case kNeutronCounts:
      if( header->hasNeutronDetector() )
        streamValue( header->totalNeutronCounts(), 0, 2 );
    break;
      
    case kNeutronCps:
      if( header->hasNeutronDetector() )
        streamRate( count_rate( header->totalNeutronCounts(), header->m_totalNeutronLiveTime ) );
    break;
      
    case kSpectrumTime:
      strm << header->spectrumTime().toString( DATE_TIME_FORMAT_STR);
    break;
      
    case kSourceType:
      return Wt::cpp17::any( source_type_str( common_source_type( *header ) ) );
      
    case kNumChannels:
      if( header->m_numChannels > 0 )
        strm << header->m_numChannels;
    break;
      
    case kInstrument:
      return Wt::cpp17::any( WString::fromUTF8( header->m_instrument ) );
      
    case kSerialNumber:
      return Wt::cpp17::any( WString::fromUTF8( header->m_serialNumber ) );
      
    case kLocationName:
      return Wt::cpp17::any( WString::fromUTF8( header->m_locationName ) );
      
    case NumDisplayFields:
    break;
  };//switch( field )

  string str = strm.str();
  
  //get rid of malicious stuff here
  
  if( !str.empty() )
    return Wt::cpp17::any( WString(str));
  return Wt::cpp17::any();
}//Wt::cpp17::any SpectraFileModel::data(...)


std::shared_ptr<const SpectraFileHeader> SpectraFileModel::fileHeader( int row ) const
{
  if( (row >= 0) && (row < static_cast<int>(m_spectra.size())) )
    return m_spectra[row];
  return nullptr;
}


std::shared_ptr<SpectraFileHeader> SpectraFileModel::fileHeader( int row )
{
  if( (row >= 0) && (row < static_cast<int>(m_spectra.size())) )
    return m_spectra[row];
  return nullptr;
}

std::shared_ptr<SpectraFileHeader> SpectraFileModel::fileHeader(
                        std::shared_ptr<const SpecUtils::SpecFile> measinfo )
{
  WModelIndex in = index( measinfo);
  if( !in.isValid() )
    return std::shared_ptr<SpectraFileHeader>();
  return fileHeader( in.row());
}//fileHeader(...)


#if( USE_DB_TO_STORE_SPECTRA )
Wt::Dbo::ptr<UserFileInDb> SpectraFileModel::dbEntry(
                        std::shared_ptr<const SpecUtils::SpecFile> measinfo )
{
  std::shared_ptr<SpectraFileHeader> head = fileHeader( measinfo);
  if( !head )
    return Dbo::ptr<UserFileInDb>();
  return head->dbEntry();
}//dbEntry(...)
#endif


Wt::WModelIndex SpectraFileModel::index( std::shared_ptr<SpectraFileHeader> header ) const
{
  for( size_t i = 0; i < m_spectra.size(); ++i )
  {
    const std::shared_ptr<SpectraFileHeader> &thisHeader = m_spectra[i];
    if( thisHeader == header )
      return index( static_cast<int>(i), 0, WModelIndex());
  }//for spectra

  return WModelIndex();
}//Wt::WModelIndex index( std::shared_ptr<SpectraFileHeader> header ) const;


Wt::WModelIndex SpectraFileModel::index( std::shared_ptr<const SpecUtils::SpecFile> measinfo ) const
{
  if( !measinfo )
    return WModelIndex();
  
  for( size_t i = 0; i < m_spectra.size(); ++i )
  {
    const std::shared_ptr<SpectraFileHeader> &thisHeader = m_spectra[i];
    if( !thisHeader )
      continue;
    std::shared_ptr<SpecMeas> meas;
    meas = thisHeader->measurementIfInMemory();

    if( meas == measinfo )
      return index( static_cast<int>(i), 0, WModelIndex());
  }//for spectra

  return WModelIndex();
}//Wt::WModelIndex SpectraFileModel::index( std::shared_ptr<SpecMeas> measinfo ) const


void SpectraFileModel::refreshFileHeader( const std::shared_ptr<const SpecUtils::SpecFile> &meas )
{
  const std::shared_ptr<SpectraFileHeader> header = fileHeader( meas );
  const std::shared_ptr<SpecMeas> spec = header ? header->measurementIfInMemory() : nullptr;
  if( !spec )
    return;

  // A layout change (rather than dataChanged) is what CompactFileManager listens for, and lets the
  //  Spectrum Manager tree pick up per-sample changes too; it keeps selection/expansion state.
  layoutAboutToBeChanged().emit();
  header->refreshDisplayInfo( spec );
  layoutChanged().emit();
}//void refreshFileHeader( const std::shared_ptr<const SpecUtils::SpecFile> & )


int SpectraFileModel::addRow( std::shared_ptr<SpectraFileHeader> fileInfo )
{
  beginInsertRows( WModelIndex(), 
	               static_cast<int>(m_spectra.size()), 
				   static_cast<int>(m_spectra.size()));
  m_spectra.push_back( fileInfo);
  endInsertRows();

  return static_cast<int>( m_spectra.size()-1);
}//int addRow(...)


SpectraFileModel::Level SpectraFileModel::level( const WModelIndex &index ) const
{

  if( !index.isValid() )
    return InvalidLevel;

  if( !index.parent().isValid() )
    return FileHeaderLevel;

  return SampleLevel;
}//Level level( const WModelIndex &index ) const


bool SpectraFileModel::removeRows( int row, int count, const WModelIndex &parent )
{
  if( parent.isValid() )
  {
    cerr << "SpectraFileModel::removeRows(...):\n\tyou can only remove SpectraFileHeader rows"
         << endl;
    return false;
  }//if( parent.isValid() )

  if( (row < 0) || (row >= rowCount()) )
    return false;

  std::vector< std::shared_ptr<SpectraFileHeader> >::iterator startRow;
  startRow = m_spectra.begin() + row;

  count = (int)min( static_cast<ptrdiff_t>(count), m_spectra.end() - startRow);

  if( count <= 0 )
  {
    cerr << "SpectraFileModel::removeRows(...)\n\t: error, trying to remove zero rows" << endl;
    return false;
  }//if( count <= 0 )

  const int lastRow = row + count - 1;

  /*
  //I wouldn't have guessed we would have to do this, but if we don't also
  //  separately notify SpecMeasManager::m_treeView that we are
  //  deleting the children, all of the WModelIndex's pointing to the
  //  children become orphaned.
  for( int i = row; i <= lastRow; ++i )
  {
    WModelIndex thisIndex = index( i, 0);
    std::shared_ptr<SpectraFileHeader> thisHeader = m_spectra.at(i);
    const int nsamples = rowCount( thisIndex);

    beginRemoveRows( thisIndex, 0, nsamples);
    thisHeader->m_numSamples = 0;
    thisHeader->m_samples.clear();
    endRemoveRows();
  }//for( int i = row; i <= lastRow; ++i )
*/
  //now actually remove this file
  beginRemoveRows( parent, row, lastRow);
  m_spectra.erase( startRow, startRow+count);
  endRemoveRows();

  return true;
}//bool removeRows(...)


WModelIndex SpectraFileModel::parent( const WModelIndex &index ) const
{
  SpectraFileHeader *parentPtr = (SpectraFileHeader *)index.internalPointer();
  if( !parentPtr )
    return WModelIndex();

  for( size_t row = 0; row < m_spectra.size(); ++row )
    if( parentPtr == m_spectra[row].get() )
      return createIndex( static_cast<int>(row), 0, (void *)NULL);

  cerr << "SpectraFileModel::parent(...):\n\tfailed to find parent for " << parentPtr << endl;

  return WModelIndex();
}//WModelIndex parent( const WModelIndex &index ) const


WModelIndex SpectraFileModel::index( int row, int column,
                                     const Wt::WModelIndex &parent ) const
{
  if( row<0 || column<0 )
    return WModelIndex();

  if( !parent.isValid() )
    return createIndex( row, column, (void *)0);

  if( column >= NumDisplayFields || (column<0) )
    return WModelIndex();

  int parentRow = parent.row();
  if( parentRow >= static_cast<int>(m_spectra.size()) )
    return WModelIndex();

  return createIndex( row, column, m_spectra[parentRow].get());
}//WModelIndex index(...)


Wt::cpp17::any SpectraFileModel::headerData( int section, Orientation orientation, Wt::ItemDataRole role ) const
{
  if( orientation == Orientation::Horizontal && role == Wt::ItemDataRole::Level )
    return 0;

  if( role != Wt::ItemDataRole::Display )
    return Wt::cpp17::any();

  if( orientation == Orientation::Horizontal )
  {
    // Make sure it's within the proper bounds
    if( section < 0 || section >= columnCount() )
      return Wt::cpp17::any();

    const DisplayFields field = DisplayFields( section);
    switch( field )
    {
      case kDisplayName:     return Wt::cpp17::any( WString::tr("sfm-col-file"));
      case kTitle:           return Wt::cpp17::any( WString::tr("sfm-col-title"));
      case kNumMeasurements: return Wt::cpp17::any( WString::tr("sfm-col-n-samples"));
      case kLiveTime:        return Wt::cpp17::any( WString::tr("sfm-col-live-time"));
      case kRealTime:        return Wt::cpp17::any( WString::tr("sfm-col-real-time"));
      case kGammaCounts:     return Wt::cpp17::any( WString::tr("sfm-col-gam-count"));
      case kGammaCps:        return Wt::cpp17::any( WString::tr("sfm-col-gam-cps"));
      case kNeutronCounts:   return Wt::cpp17::any( WString::tr("sfm-col-neut-count"));
      case kNeutronCps:      return Wt::cpp17::any( WString::tr("sfm-col-neut-cps"));
      case kSpectrumTime:    return Wt::cpp17::any( WString::tr("sfm-col-time-taken"));
      case kNumDetectors:    return Wt::cpp17::any( WString::tr("sfm-col-n-dets"));
      case kSourceType:      return Wt::cpp17::any( WString::tr("sfm-col-src-type"));
      case kNumChannels:     return Wt::cpp17::any( WString::tr("sfm-col-n-channels"));
      case kInstrument:      return Wt::cpp17::any( WString::tr("sfm-col-instrument"));
      case kSerialNumber:    return Wt::cpp17::any( WString::tr("sfm-col-serial-num"));
      case kLocationName:    return Wt::cpp17::any( WString::tr("sfm-col-location"));
      case kUploadTime:      return Wt::cpp17::any( WString::tr("sfm-col-loaded"));
      case kRiidResult:      return Wt::cpp17::any( WString::tr("sfm-col-file-rid"));
      case NumDisplayFields: break;
    };//switch( field )

  }else if( orientation == Orientation::Vertical )
  {
    if( section < 0 || section >= rowCount() )
      return Wt::cpp17::any();
    return Wt::cpp17::any();
  }//if( orientation == Horizontal ) / else Vertical

  return Wt::cpp17::any();
}//any SpectraFileModel::headerData(...)


struct SortSpectraFileModel
{
  SortSpectraFileModel( SpectraFileModel::DisplayFields column, SortOrder order )
    :m_order(order), m_column( column )
  {
  }

  bool operator()( const std::shared_ptr<SpectraFileHeader> &lhs,
                   const std::shared_ptr<SpectraFileHeader> &rhs ) const
  {
    // Descending order swaps the arguments, rather than using `>=`, so the comparison stays a
    //  strict weak ordering, as std::sort requires.
    return (m_order == SortOrder::Ascending) ? less( lhs, rhs ) : less( rhs, lhs );
  }//bool operator()

  bool less( const std::shared_ptr<SpectraFileHeader> &lhs,
             const std::shared_ptr<SpectraFileHeader> &rhs ) const
  {
    switch( m_column )
    {
      case SpectraFileModel::kDisplayName:     return (lhs->displayName().toUTF8() < rhs->displayName().toUTF8());
      case SpectraFileModel::kNumMeasurements: return (lhs->numSamples() < rhs->numSamples());
      case SpectraFileModel::kNumDetectors:    return (lhs->numDetectors() < rhs->numDetectors());
      case SpectraFileModel::kLiveTime:        return (lhs->totalLiveTime() < rhs->totalLiveTime());
      case SpectraFileModel::kRealTime:        return (lhs->totalRealTime() < rhs->totalRealTime());
      case SpectraFileModel::kGammaCounts:     return (lhs->totalGammaCounts() < rhs->totalGammaCounts());
      case SpectraFileModel::kNeutronCounts:   return (lhs->totalNeutronCounts() < rhs->totalNeutronCounts());
      case SpectraFileModel::kSpectrumTime:    return (lhs->spectrumTime() < rhs->spectrumTime());
      case SpectraFileModel::kUploadTime:      return (lhs->uploadTime() < rhs->uploadTime());
      case SpectraFileModel::kRiidResult:      return (lhs->riidSummary() < rhs->riidSummary());
      case SpectraFileModel::kTitle:           return (lhs->m_title < rhs->m_title);
      case SpectraFileModel::kGammaCps:
        return (count_rate( lhs->totalGammaCounts(), lhs->totalLiveTime() )
                  < count_rate( rhs->totalGammaCounts(), rhs->totalLiveTime() ));
      case SpectraFileModel::kNeutronCps:
        return (count_rate( lhs->totalNeutronCounts(), lhs->m_totalNeutronLiveTime )
                  < count_rate( rhs->totalNeutronCounts(), rhs->m_totalNeutronLiveTime ));
      case SpectraFileModel::kSourceType:
        return (common_source_type( *lhs ) < common_source_type( *rhs ));
      case SpectraFileModel::kNumChannels:     return (lhs->m_numChannels < rhs->m_numChannels);
      case SpectraFileModel::kInstrument:      return (lhs->m_instrument < rhs->m_instrument);
      case SpectraFileModel::kSerialNumber:    return (lhs->m_serialNumber < rhs->m_serialNumber);
      case SpectraFileModel::kLocationName:    return (lhs->m_locationName < rhs->m_locationName);
      case SpectraFileModel::NumDisplayFields: return false;
    }//switch( m_column )

    return false;
  }//bool less(...)

  SortOrder m_order;
  SpectraFileModel::DisplayFields m_column;
};//struct SortSpectraFileModel


void SpectraFileModel::sort( int column, SortOrder order )
{
  layoutAboutToBeChanged().emit();
  std::sort( m_spectra.begin(), m_spectra.end(),
             SortSpectraFileModel(SpectraFileModel::DisplayFields(column),
                                  order));
  layoutChanged().emit();
}//void sort(...);


void *SpectraFileModel::toRawIndex( const Wt::WModelIndex &index ) const
{
  const Level indLevel = level( index);
  if( indLevel == InvalidLevel )
    return NULL;

  const int row = index.row();
  const DisplayFields column = DisplayFields( index.column());


  if( indLevel == FileHeaderLevel )
  {
    if( static_cast<size_t>(row) >= m_spectra.size() )
      return NULL;

    const SpectraFileHeader &header = *(m_spectra[row].get());
    switch( column )
    {
      case kDisplayName:     return (void *)&(header.m_displayName);
      case kNumMeasurements:  return (void *)&(header.m_numSamples);
      case kNumDetectors:    return (void *)&(header.m_numDetectors);
      case kLiveTime:        return (void *)&(header.m_totalLiveTime);
      case kRealTime:        return (void *)&(header.m_totalRealTime);
      case kGammaCounts:     return (void *)&(header.m_totalGammaCounts);
      case kNeutronCounts:   return (void *)&(header.m_totalNeutronCounts);
      case kSpectrumTime:    return (void *)&(header.m_spectrumTime);
      case kUploadTime:      return (void *)&(header.m_uploadTime);
      case kRiidResult:      return (void *)&(header.m_riidSummary);
      case kTitle:           return (void *)&(header.m_title);
      case kNumChannels:     return (void *)&(header.m_numChannels);
      case kInstrument:      return (void *)&(header.m_instrument);
      case kSerialNumber:    return (void *)&(header.m_serialNumber);
      case kLocationName:    return (void *)&(header.m_locationName);
      // Computed values have no member to point to; selection is by row (i.e., column 0), so ok.
      case kGammaCps:        case kNeutronCps:  case kSourceType:
      case NumDisplayFields: return NULL;
    }//switch( column )
  }//if( !index.parent().isValid() )

  //
//  indLevel == SampleLevel

  try
  {
    const SpectraFileHeader &header = *(m_spectra.at(index.parent().row()).get());
    if( static_cast<size_t>(row) >= header.m_samples.size() )
      return NULL;

    const SpectraHeader &measurement = header.m_samples[row];

    switch( column )
    {
      // The row selection is kept at column 0, so it needs an address, to survive a layout change.
      case kDisplayName:     return (void *)&(measurement.remarks);
        
      case kUploadTime: case kRiidResult:
      case kNumMeasurements:  case kNumDetectors:
      case kGammaCps:        case kNeutronCps: case kSourceType:
      case kNumChannels:     case kInstrument: case kSerialNumber: case kLocationName:
        return NULL;

      case kTitle:           return (void *)&(measurement.title);
      case kLiveTime:        return (void *)&(measurement.live_time);
      case kRealTime:        return (void *)&(measurement.real_time);
      case kGammaCounts:     return (void *)&(measurement.gamma_counts_);
      case kNeutronCounts:   return (void *)&(measurement.neutron_counts_);
      case kSpectrumTime:    return (void *)&(measurement.start_time);
      case NumDisplayFields: return NULL;
    }//switch( column )
  }catch(...){ return NULL; }

  cerr << "SpectraFileModel::toRawIndex(...):\n\tshouldnt have got here" << endl;

  return NULL;
}//void *toRawIndex( const Wt::WModelIndex &index ) const


WModelIndex SpectraFileModel::fromRawIndex( void *rawIndex ) const
{
  WModelIndex result;

  for( int row = 0; !result.isValid() && (row < static_cast<int>(m_spectra.size())); ++row )
  {
    const SpectraFileHeader &header = *(m_spectra[row].get());
    if( rawIndex == &(header.m_displayName) )
      result = index( row, kDisplayName);
    else if( rawIndex == &(header.m_uploadTime) )
      result = index( row, kUploadTime);
    else if( rawIndex == &(header.m_riidSummary) )
      result = index( row, kRiidResult);
    else if( rawIndex == &(header.m_numSamples) )
      result = index( row, kNumMeasurements);
    else if( rawIndex == &(header.m_numDetectors) )
      result = index( row, kNumDetectors);
    else if( rawIndex == &(header.m_totalLiveTime) )
      result = index( row, kLiveTime);
    else if( rawIndex == &(header.m_totalRealTime) )
      result = index( row, kRealTime);
    else if( rawIndex == &(header.m_totalGammaCounts) )
      result = index( row, kGammaCounts);
    else if( rawIndex == &(header.m_totalNeutronCounts) )
      result = index( row, kNeutronCounts);
    else if( rawIndex == &(header.m_spectrumTime) )
      result = index( row, kSpectrumTime);
    else if( rawIndex == &(header.m_title) )
      result = index( row, kTitle);
    else if( rawIndex == &(header.m_numChannels) )
      result = index( row, kNumChannels);
    else if( rawIndex == &(header.m_instrument) )
      result = index( row, kInstrument);
    else if( rawIndex == &(header.m_serialNumber) )
      result = index( row, kSerialNumber);
    else if( rawIndex == &(header.m_locationName) )
      result = index( row, kLocationName);
  }//for( loop over file headers... )

  for( size_t i = 0; !result.isValid() && (i < m_spectra.size()); ++i )
  {
    const SpectraFileHeader &spectra = *(m_spectra[i].get());
    const int nsamples = static_cast<int>( spectra.m_samples.size());

    for( int row = 0; !result.isValid() && (row < nsamples); ++row )
    {
      const SpectraHeader &header = spectra.m_samples[row];
      if( rawIndex == &(header.live_time) )
        result = createIndex( row, kLiveTime,      (void *)&spectra);
      else if( rawIndex == &(header.real_time) )
        result = createIndex( row, kRealTime,      (void *)&spectra);
      else if( rawIndex == &(header.gamma_counts_) )
        result = createIndex( row, kGammaCounts,   (void *)&spectra);
      else if( rawIndex == &(header.neutron_counts_) )
        result = createIndex( row, kNeutronCounts, (void *)&spectra);
      else if( rawIndex == &(header.start_time) )
        result = createIndex( row, kSpectrumTime,  (void *)&spectra);
      else if( rawIndex == &(header.title) )
        result = createIndex( row, kTitle,         (void *)&spectra);
      else if( rawIndex == &(header.remarks) )
        result = createIndex( row, kDisplayName,   (void *)&spectra);
    }//for( int row = 0; row < nsamples; ++row )
  }//for( loop over sample-level items... )

  if( !result.isValid() )
  {
    cerr << "SpectraFileModel::fromRawIndex: Failed to find WModelIndex for void*=" << rawIndex << endl;
  }

#if( PERFORM_DEVELOPER_CHECKS )
  // Verify round-trip: toRawIndex(fromRawIndex(ptr)) should equal ptr
  if( result.isValid() )
  {
    void *roundTrip = toRawIndex( result);
    if( roundTrip != rawIndex )
    {
      char errormsg[512];
      snprintf( errormsg, sizeof(errormsg),
                "fromRawIndex/toRawIndex round-trip failed: input=%p, result index=(%d,%d), "
                "round-trip=%p", rawIndex, result.row(), result.column(), roundTrip);
      log_developer_error( __func__, errormsg);
    }
  }
#endif

  return result;
}//WModelIndex fromRawIndex( void *rawIndex ) const


Wt::WFlags<Wt::ItemFlag> SpectraFileModel::flags( const WModelIndex &index ) const
{
  WFlags<ItemFlag> answer = ItemFlag::Selectable;
  if( isEditable( index ) )
    answer |= ItemFlag::Editable;
  return answer;
}


bool SpectraFileModel::isEditable( const Wt::WModelIndex &index ) const
{
  const DisplayFields column = DisplayFields( index.column() );
  
  switch( level( index ) )
  {
    case FileHeaderLevel:
    {
      const int row = index.row();
      if( (row < 0) || (row >= static_cast<int>(m_spectra.size())) )
        return false;
      
      // A multi-sample files title is per-sample, so is only editable on the sample rows.
      return (column == kDisplayName)
             || ((column == kTitle) && (m_spectra[row]->numSamples() == 1));
    }//case FileHeaderLevel:
      
    case SampleLevel:
      return (column == kTitle);
      
    case InvalidLevel:
      break;
  }//switch( level( index ) )
  
  return false;
}//bool isEditable( const Wt::WModelIndex &index ) const


bool SpectraFileModel::setData( const Wt::WModelIndex &index, const Wt::cpp17::any &value,
                                Wt::ItemDataRole role )
{
  if( (role != ItemDataRole::Edit) || !isEditable( index ) )
    return false;
  
  const Level indexLevel = level( index );
  const int row = index.row();
  
  shared_ptr<SpectraFileHeader> header;
  if( indexLevel == FileHeaderLevel )
  {
    header = m_spectra[row];
  }else
  {
    const SpectraFileHeader * const parentHeader = (const SpectraFileHeader *)index.internalPointer();
    for( const shared_ptr<SpectraFileHeader> &h : m_spectra )
    {
      if( h.get() == parentHeader )
        header = h;
    }
    
    if( !header || (row < 0) || (row >= static_cast<int>(header->m_samples.size())) )
      return false;
  }//if( indexLevel == FileHeaderLevel ) / else
  
  // Called by the item view while closing its editor, so dont let exceptions escape.
  try
  {
    InterSpec * const viewer = InterSpec::instance();
    SpecMeasManager * const manager = viewer ? viewer->fileManager() : nullptr;
    const shared_ptr<SpecMeas> meas = header->parseFile();
    if( !manager || !meas )
      return false;
    
    const string text = Wt::asString( value ).toUTF8();
    
    if( index.column() == kDisplayName )
      return manager->setFileName( meas, text );
    
    assert( index.column() == kTitle );
    const set<int> &samples = meas->sample_numbers();
    if( samples.empty() )
      return false;
    
    const int sample = (indexLevel == SampleLevel) ? header->m_samples[row].sample_number : *begin(samples);
    
    return manager->setSampleTitle( meas, sample, text );
  }catch( std::exception &e )
  {
    passMessage( WString::fromUTF8( e.what() ), WarningWidget::WarningMsgHigh );
  }//try / catch
  
  return false;
}//bool setData(...)


const char *SpectraFileModel::columnKey( const DisplayFields field )
{
  switch( field )
  {
    case kDisplayName:     return "File";
    case kTitle:           return "Title";
    case kNumMeasurements: return "NumSamples";
    case kLiveTime:        return "LiveTime";
    case kRealTime:        return "RealTime";
    case kGammaCounts:     return "GammaCounts";
    case kGammaCps:        return "GammaCps";
    case kNeutronCounts:   return "NeutronCounts";
    case kNeutronCps:      return "NeutronCps";
    case kSpectrumTime:    return "StartTime";
    case kNumDetectors:    return "NumDets";
    case kSourceType:      return "SourceType";
    case kNumChannels:     return "NumChannels";
    case kInstrument:      return "Instrument";
    case kSerialNumber:    return "SerialNum";
    case kLocationName:    return "Location";
    case kRiidResult:      return "RidResult";
    case kUploadTime:      return "LoadTime";
    case NumDisplayFields: break;
  }//switch( field )
  
  assert( 0 );
  return "";
}//const char *columnKey( const DisplayFields field )


std::vector<bool> SpectraFileModel::visibleColumnsFromString( const std::string &keys )
{
  vector<bool> visible( NumDisplayFields, false );
  visible[kDisplayName] = true;
  
  vector<string> fields;
  SpecUtils::split( fields, keys, "," );
  for( string field : fields )
  {
    SpecUtils::trim( field );
    for( int i = 0; i < NumDisplayFields; ++i )
    {
      if( field == columnKey( DisplayFields(i) ) )
        visible[i] = true;
    }
  }//for( string field : fields )
  
  return visible;
}//visibleColumnsFromString(...)


std::string SpectraFileModel::visibleColumnsToString( const std::vector<bool> &visible )
{
  string answer;
  for( size_t i = kDisplayName + 1; (i < visible.size()) && (i < NumDisplayFields); ++i )
  {
    if( visible[i] )
      answer += (answer.empty() ? "" : ",") + string( columnKey( DisplayFields(i) ) );
  }
  
  return answer;
}//visibleColumnsToString(...)

