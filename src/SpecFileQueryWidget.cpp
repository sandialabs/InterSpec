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
#include <mutex>
#include <list>
#include <atomic>
#include <cerrno>
#include <limits>
#include <sstream>
#include <algorithm>

#include <boost/regex.hpp>
#include <boost/filesystem.hpp>

#include <Wt/WLink.h>
#include <Wt/WText.h>
#include <Wt/Utils.h>
#include <Wt/WLabel.h>
#include <Wt/WTheme.h>
#include <Wt/WAnchor.h>
#include <Wt/WServer.h>
#include <Wt/WSpinBox.h>
#include <Wt/WCheckBox.h>
#include <Wt/WComboBox.h>
#include <Wt/WResource.h>
#include <Wt/WLineEdit.h>
#include <Wt/WIOService.h>
#include <Wt/Json/Value.h>
#include <Wt/Json/Array.h>
#include <Wt/Json/Parser.h>
#include <Wt/Json/Object.h>
#include <Wt/WFileUpload.h>
#if( WT_VERSION >= 0x3030800 )
#include <Wt/WTimeEdit.h>
#endif
#include <Wt/WDatePicker.h>
#include <Wt/WTimePicker.h>
#include <Wt/WGridLayout.h>
#include <Wt/WPushButton.h>
#include <Wt/Http/Request.h>
#include <Wt/WApplication.h>
#include <Wt/WEnvironment.h>
#include <Wt/WStandardItem.h>
#include <Wt/Http/Response.h>
#include <Wt/Json/Serializer.h>
#include <Wt/WContainerWidget.h>
#include <Wt/WStandardItemModel.h>
#include <Wt/WSvgImage.h>

#include "SpecUtils/DateTime.h"
#include "SpecUtils/StringAlgo.h"
#include "SpecUtils/Filesystem.h"
#include "SpecUtils/SpecUtilsAsync.h"
#include "SpecUtils/EnergyCalibration.h"

#include "InterSpec/AppUtils.h"
#include "InterSpec/SpecMeas.h"
#include "InterSpec/PopupDiv.h"
#include "InterSpec/InterSpec.h"
#include "InterSpec/XmlUtils.hpp"
#include "InterSpec/HelpSystem.h"
#include "InterSpec/InterSpecApp.h"
#include "InterSpec/WarningWidget.h"
#include "InterSpec/SpecFileQuery.h"
#include "InterSpec/PhysicalUnits.h"
#include "InterSpec/PhysicalUnitsLocalized.h"
#include "InterSpec/SpecMeasManager.h"
#include "InterSpec/UserPreferences.h"
#include "InterSpec/DirectorySelector.h"
#include "InterSpec/RowStretchTreeView.h"
#include "InterSpec/SpecFileQueryWidget.h"
#include "InterSpec/DecayDataBaseServer.h"
#include "InterSpec/SpecFileQueryDbCache.h"
#include "InterSpec/PeakSearchGuiUtils.h"
#include "InterSpec/ColorTheme.h"

#include "src/js_inline/SpecFileQueryWidget.js"


#if( BUILD_AS_ELECTRON_APP )
#include "target/electron/ElectronUtils.h"
#endif


#if( BUILD_AS_OSX_APP )
#include "target/macos/macOsUtils.h"
#endif


#define INLINE_JAVASCRIPT(...) #__VA_ARGS__


using namespace Wt;
using namespace std;


namespace
{
  using namespace SpecFileQuery;
  
  /** The largest value of the "Max file size" option, in MB. */
  const int sm_max_file_size_mb = 2*1024;
  
  /** Converts the value of the "Max file size" option, to the maximum number of bytes a file can have.
   Both zero, and the largest value of the option, are for no limit.
   */
  size_t max_file_size_bytes( const int megabytes )
  {
    if( (megabytes <= 0) || (megabytes >= sm_max_file_size_mb) )
      return std::numeric_limits<size_t>::max();
    
    return static_cast<size_t>(megabytes) * 1024 * 1024;
  }
  
  bool file_smaller_than( const std::string &path, void *maxsizeptr )
  {
    const size_t *maxsize = (const size_t *)maxsizeptr;
    if( SpecUtils::file_size(path) > (*maxsize) )
      return false;
    
    return true;
  }
  
  bool maybe_spec_file( const std::string &path, void *maxsizeptr )
  {
    if( SpecUtils::likely_not_spec_file( path ) )
      return false;
    
    if( maxsizeptr )
      return file_smaller_than( path, maxsizeptr );
    
    return true;
  }
  
  
  void add_logic( SpecFileQuery::SpecLogicTest &test, const Json::Value &cond, const Json::Array &rules,
                  const std::vector<EventXmlFilterInfo> &eventXmlTests )
  {
    using namespace SpecFileQuery;
    
    if( cond.isNull() || rules==Json::Array::Empty )
      throw runtime_error( "Empty condition or logic array" );
    
    const std::string &condstr = cond;
    if( condstr != "AND" && condstr != "OR" )
      throw runtime_error( "Found condition that is not 'AND' or 'OR;" );
    
    const LogicType logic = ((condstr=="AND") ? LogicType::LogicalAnd : LogicType::LogicalOr);
    
    if( rules.size() > 1 )
      test.addLogic( LogicType::LogicalOpenParan );
    
    for( size_t i = 0; i < rules.size(); ++i )
    {
      if( i )
        test.addLogic( logic );
      
      const Json::Object &t = rules[i];
      if( t.contains("condition") && t.contains("rules") )
      {
        const Json::Value &subCond = t.get( "condition" );
        const Json::Array &subRules = t.get( "rules" );
        
        add_logic( test, subCond, subRules, eventXmlTests );
      }else if( t.contains("field") && t.contains("operator") && t.contains("value") )
      {
        const std::string &field_str = t.get("field");
        const std::string &operator_str = t.get("operator");
        
        FileDataField field;
        
        if( !from_string(field_str, field) )
        {
          const EventXmlFilterInfo *info = nullptr;
          
          for( size_t i = 0; !info && i < eventXmlTests.size(); ++i )
          {
            if( eventXmlTests[i].m_label == field_str )
              info = &(eventXmlTests[i]);
          }
          
          if( !info )
            throw runtime_error( "Could not convert field '" + Wt::Utils::htmlEncode(field_str) + "' to a testable field." );
          
          //If we are here it is an Event XML test
          const std::string &value_str = t.get("value");
          
          EventXmlTest testitem;
          
          switch( info->m_type )
          {
            case EventXmlFilterInfo::InputType::Text:
            case EventXmlFilterInfo::InputType::Select:
            {
              TextFieldSearchType type;
              if( !from_string(operator_str, type) )
                throw runtime_error( "Couldnt not map '" + Wt::Utils::htmlEncode(operator_str) + "' to a TextFieldSearchType." );
              
              testitem.set_string_test_info( info->m_label, value_str, type );
              break;
            }
              
            case EventXmlFilterInfo::InputType::Date:
            {
              NumericFieldMatchType type;
              if( !from_string(operator_str, type) )
                throw runtime_error( "Couldnt not map '" + Wt::Utils::htmlEncode(operator_str) + "' to a NumericFieldMatchType." );
              
              const SpecUtils::time_point_t test_time = AppUtils::time_from_user_text( value_str );
              if( SpecUtils::is_special(test_time) )
                throw runtime_error( "Could not convert string '" + Wt::Utils::htmlEncode(value_str) + "' to a time" );
              
              testitem.set_date_test_info( info->m_label, to_ptime(test_time), type );
              break;
            }
          }//switch( testinfo.m_type )
          
          test.addEventXmlTest( testitem );
          
          continue;
        }//if( !from_string(field_str, field) )
        
        SpecTest testitem;
        
        switch( field )
        {
          case FileDataField::SearchMode:
          case FileDataField::DetectionSystemType:
          case FileDataField::ContainedNuetronDetector:
          case FileDataField::ContainedDeviationPairs:
          case FileDataField::HasGps:
          case HasRIIDAnalysis:
          case FileDataField::EnergyCalibrationType:
          {
            int val = t.get("value");
          
            if( field == FileDataField::DetectionSystemType )
            {
              //The below switch must match whats in JS - a little brittle, but oh well for now
              switch( val )
              {
                case 0: val = static_cast<int>(SpecUtils::DetectorType::Exploranium); break;
                case 1: val = static_cast<int>(SpecUtils::DetectorType::IdentiFinder); break;
                case 2: val = static_cast<int>(SpecUtils::DetectorType::IdentiFinderNG); break;
                case 3: val = static_cast<int>(SpecUtils::DetectorType::IdentiFinderLaBr3); break;
                case 4: val = static_cast<int>(SpecUtils::DetectorType::IdentiFinderTungsten); break;
                case 5: val = static_cast<int>(SpecUtils::DetectorType::IdentiFinderR500NaI); break;
                case 6: val = static_cast<int>(SpecUtils::DetectorType::IdentiFinderR500LaBr); break;
                case 7: val = static_cast<int>(SpecUtils::DetectorType::IdentiFinderUnknown); break;
                case 8: val = static_cast<int>(SpecUtils::DetectorType::DetectiveUnknown); break;
                case 9: val = static_cast<int>(SpecUtils::DetectorType::DetectiveEx); break;
                case 10: val = static_cast<int>(SpecUtils::DetectorType::DetectiveEx100); break;
                case 11: val = static_cast<int>(SpecUtils::DetectorType::DetectiveEx200); break;
                case 12: val = static_cast<int>(SpecUtils::DetectorType::DetectiveX); break;
                case 13: val = static_cast<int>(SpecUtils::DetectorType::MicroDetective); break;
                case 14: val = static_cast<int>(SpecUtils::DetectorType::SAIC8); break;
                case 15: val = static_cast<int>(SpecUtils::DetectorType::Falcon5000); break;
                case 16: val = static_cast<int>(SpecUtils::DetectorType::MicroRaider); break;
                case 17: val = static_cast<int>(SpecUtils::DetectorType::Sam940); break;
                case 18: val = static_cast<int>(SpecUtils::DetectorType::Sam940LaBr3); break;
                case 19: val = static_cast<int>(SpecUtils::DetectorType::Sam945); break;
                case 20: val = static_cast<int>(SpecUtils::DetectorType::Rsi701); break;
                case 21: val = static_cast<int>(SpecUtils::DetectorType::Rsi705); break;
                case 22: val = static_cast<int>(SpecUtils::DetectorType::AvidRsi); break;
                case 23: val = static_cast<int>(SpecUtils::DetectorType::RadHunterNaI); break;
                case 24: val = static_cast<int>(SpecUtils::DetectorType::RadHunterLaBr3); break;
                case 25: val = static_cast<int>(SpecUtils::DetectorType::Interceptor); break;
                case 26: val = static_cast<int>(SpecUtils::DetectorType::RIIDEyeNaI); break;
                case 27: val = static_cast<int>(SpecUtils::DetectorType::RIIDEyeLaBr); break;
                case 28: val = static_cast<int>(SpecUtils::DetectorType::RadSeekerNaI); break;
                case 29: val = static_cast<int>(SpecUtils::DetectorType::RadSeekerLaBr); break;
                case 30: val = static_cast<int>(SpecUtils::DetectorType::OrtecRadEagleNai); break;
                case 31: val = static_cast<int>(SpecUtils::DetectorType::OrtecRadEagleCeBr2Inch); break;
                case 32: val = static_cast<int>(SpecUtils::DetectorType::OrtecRadEagleCeBr3Inch); break;
                case 33: val = static_cast<int>(SpecUtils::DetectorType::OrtecRadEagleLaBr); break;
                case 34: val = static_cast<int>(SpecUtils::DetectorType::Srpm210); break;
                case 35: val = static_cast<int>(SpecUtils::DetectorType::VerifinderNaI); break;
                case 36: val = static_cast<int>(SpecUtils::DetectorType::VerifinderLaBr); break;
                case 37: val = static_cast<int>(SpecUtils::DetectorType::KromekD3S); break;
                case 38: val = static_cast<int>(SpecUtils::DetectorType::RadiaCodeCsI10); break;
                case 39: val = static_cast<int>(SpecUtils::DetectorType::RadiaCodeCsI14); break;
                case 40: val = static_cast<int>(SpecUtils::DetectorType::RadiaCodeGAGG10); break;
                case 41: val = static_cast<int>(SpecUtils::DetectorType::Fulcrum); break;
                case 42: val = static_cast<int>(SpecUtils::DetectorType::Fulcrum40h); break;
                case 43: val = static_cast<int>(SpecUtils::DetectorType::IdentiFinderR425NaI); break;
                case 44: val = static_cast<int>(SpecUtils::DetectorType::IdentiFinderR425LaBr); break;
                case 45: val = static_cast<int>(SpecUtils::DetectorType::Sam950); break;
                case 46: val = static_cast<int>(SpecUtils::DetectorType::KromekD5); break;
                case 47: val = static_cast<int>(SpecUtils::DetectorType::KromekGR1); break;
                case 48: val = static_cast<int>(SpecUtils::DetectorType::Raysid); break;
                case 49: val = static_cast<int>(SpecUtils::DetectorType::H3D400); break;
                case 50: val = static_cast<int>(SpecUtils::DetectorType::Unknown); break;

                default:
                  throw runtime_error( "Unknown DetectionSystemType value type" );
              }//switch( val )
            }else if( field == FileDataField::EnergyCalibrationType )
            {
              //The below switch must match whats in JS - a little brittle, bu oh well for now
              switch( val )
              {
                case 0: val = static_cast<int>(SpecUtils::EnergyCalType::Polynomial); break;
                case 1: val = static_cast<int>(SpecUtils::EnergyCalType::FullRangeFraction); break;
                case 2: val = static_cast<int>(SpecUtils::EnergyCalType::LowerChannelEdge); break;
                case 3: val = static_cast<int>(SpecUtils::EnergyCalType::UnspecifiedUsingDefaultPolynomial); break;
                default:
                  throw runtime_error( "Unknown EnergyCalibrationType value type" );
              }//switch( val )
            }//if( DetectionSystemType ) / elif (EnergyCalibrationType)
          
            testitem.set_discreet_test( field, val );
            break;
          }//case FileDataField::SearchMode:
            
          case FileDataField::TotalLiveTime:
          case FileDataField::TotalRealTime:
          case FileDataField::IndividualSpectrumLiveTime:
          case FileDataField::IndividualSpectrumRealTime:
          {
            const std::string &value_str = t.get("value");
            
            NumericFieldMatchType matchtype;
            
            if( !from_string(operator_str, matchtype) ) //shouldnt ever happen!
              throw runtime_error( "Could not map '" + operator_str + "' to a NumericFieldMatchType" );
            
            double value = 0.0;
            try
            {
              value = PhysicalUnitsLocalized::stringToTimeDuration( value_str );
            }catch( std::exception & )
            {
              throw runtime_error( "Could not convert '" + Wt::Utils::htmlEncode(value_str) + "' to a time duration;"
                                  " it should be like \"300s\", \"1h 5 min 8 sec\", or \"01:14:16\"." );
            }
            
            testitem.set_numeric_test( field, value, matchtype );
            break;
          }//case( a float field )
            
          case FileDataField::NumberOfSamples:
          case FileDataField::NumberOfRecords:
          case FileDataField::NumberOfGammaChannels:
          case FileDataField::MaximumGammaEnergy:
          case FileDataField::Latitude:
          case FileDataField::Longitude:
          case FileDataField::NeutronCountRate:
          case FileDataField::GammaCountRate:
          {
            NumericFieldMatchType matchtype;
            if( !from_string(operator_str, matchtype) ) //shouldnt ever happen!
              throw runtime_error( "Could not map '" + operator_str + "' to a NumericFieldMatchType" );
            
            const double value = t.get("value");
            testitem.set_numeric_test( field, value, matchtype );
            break;
          }
            
          case FileDataField::ParentPath:
          case FileDataField::Filename:
          case FileDataField::DetectorName:
          case FileDataField::SerialNumber:
          case FileDataField::Manufacturer:
          case FileDataField::Model:
          case FileDataField::Uuid:
          case FileDataField::Remark:
          case FileDataField::LocationName:
          case FileDataField::AnalysisResultText:
          case FileDataField::AnalysisResultNuclide:
          {
            const std::string &value_str = t.get("value");
            
            TextFieldSearchType type;
            if( !from_string(operator_str, type) )
              throw runtime_error( "Couldnt not map '" + operator_str + "' to a TextFieldSearchType." );
            
            testitem.set_test( field, value_str, type );
            break;
          }//case( a string field )
            
          case FileDataField::StartTimeIoI:
          case FileDataField::MeasurementsStartTimes:
          {
            const std::string &value_str = t.get("value");
            
            NumericFieldMatchType matchtype;
            if( !from_string(operator_str, matchtype) ) //shouldnt ever happen!
              throw runtime_error( "Could not map '" + operator_str + "' to a NumericFieldMatchType for time comparison" );
            
            SpecUtils::time_point_t comptime = AppUtils::time_from_user_text( value_str );
            if( SpecUtils::is_special(comptime) ) //Can definetly happen!
              throw runtime_error( "The string '" + value_str + "' is not a valid date/time string." );
            
            testitem.set_time_test( field, to_ptime(comptime), matchtype );
            break;
          }//case StartTime
            
          case FileDataField::NumFileDataFields:
            assert( 0 );
            break;
        }//switch( field )
        
        test.addCondition( testitem );
      }else
      {
        throw runtime_error( "Unexpected query JSON of: " + Json::serialize(t) + "" );
      }
    }//for( size_t i = 0; i < rules.size(); ++i )
    
    if( rules.size() > 1 )
      test.addLogic( LogicType::LogicalCloseParan );
  }//void add_logic(...)
  
  
  //ToDo: this function is also implemented in MakeDrf.cpp - should
  //      put in a common place
  void output_csv_field( std::ostream &out, std::string s)
  {
    //adapted from http://darrendev.blogspot.com/2009/11/escaping-csv-in-c.html 20160623
    //There are two escaping rules for each field in a comma-separated value row:
    //  1. Change each double quote to two double quotes.
    //  2. Surround with double quotes if the field contains a comma or double quote.
    
    //ToDo: see if this agrees with boost::io::quoted(...)
    
    if( s.find('"') != std::string::npos ) //Escape double-quotes
    {
      std::string::size_type pos = 0;
      while( 1 )
      {
        pos = s.find( '"', pos );
        if( pos == std::string::npos )
          break;
        s.replace(pos,1,"\"\"");
        pos += 2; //Need to skip over those two quotes, to avoid an infinite loop!
      }
      
      out << '"' << s << '"';
    }else if( s.find(',') != std::string::npos
              || s.find('\n') != std::string::npos
              || s.find('\r') != std::string::npos )  //Need to surround with "..."
    {
      out << '"' << s << '"';
    }else
      out << s;
  }//output_csv_field
  
  
  
  class ResultCsvResource : public Wt::WResource
  {
  private:
    WAbstractItemModel *m_model;
    
  public:
    ResultCsvResource( WAbstractItemModel *model, WObject */*parent*/ )
     : WResource(),
       m_model( model )
    {
      // Wt4: handleRequest() runs on an I/O worker thread; reading the live m_model there races the
      //  session thread.  setTakesUpdateLock() makes Wt hold the session's UpdateLock for the
      //  duration of the request, serializing it with session-thread model mutations.
      setTakesUpdateLock( true );
    }
    
    virtual ~ResultCsvResource()
    {
      beingDeleted();
    }
    
  
    virtual void handleRequest( const Wt::Http::Request &request,
                                Wt::Http::Response &response )
    {
      suggestFileName( "FileSearchResults.csv", ContentDisposition::Attachment ); //WResource::NoDisposition
      response.setMimeType( "text/csv" );
      
      if( !m_model )
        return;
      
      Wt::cpp17::any description = m_model->headerData(0, Orientation::Horizontal, Wt::ItemDataRole::User);
      response.out() << asString(description).toUTF8() << "\r\n";
      
      const int ncol = m_model->columnCount();
      for( int col = 0; col < ncol; ++col )
      {
        const Wt::cpp17::any title = m_model->headerData( col, Orientation::Horizontal, Wt::ItemDataRole::Display );
        const WString titlestr = Wt::asString( title );
        string titlestr_utf8 = titlestr.toUTF8();
        
        switch( FileDataField(col) )
        {
          case FileDataField::TotalLiveTime:
          case FileDataField::TotalRealTime:
          case FileDataField::IndividualSpectrumLiveTime:
          case FileDataField::IndividualSpectrumRealTime:
#if( !SpecFileQuery_TIME_AS_SECONDS )
            titlestr_utf8 += " (s)";
#endif
            break;
            
          default:
            break;
        }//switch( FileDataField(col) )
        
        response.out() << (col ? "," : "");
        output_csv_field(	response.out(), titlestr_utf8 );
      }
      response.out() << "\r\n";
      
      auto to_excel_dt = []( const string &v ) -> string {
        try
        {
          const SpecUtils::time_point_t tp = SpecUtils::time_from_string( v );
          if( SpecUtils::is_special(tp) )
            throw runtime_error("");
          
          string timestr = SpecUtils::to_extended_iso_string( tp ); //"2014-04-14T14:12:01.621543"
          SpecUtils::ireplace_all(timestr, "T", " " );
          return (timestr.empty() ? v : timestr);
        }catch(...)
        {
        }
        return v;
      };//to_excel_dt
      
      const int nrow = m_model->rowCount();
      for( int row = 0; row < nrow; ++row )
      {
        for( int col = 0; col < ncol; ++col )
        {
          const Wt::cpp17::any txt = m_model->data( row, col, Wt::ItemDataRole::Display /* (col==FileDataField::Filename ? UserRole : DisplayRole)*/ );
          const WString txtstr = Wt::asString( txt );
          string utf8txt = txtstr.toUTF8();
          
          switch( FileDataField(col) )
          {
            case FileDataField::ParentPath:  //be lazy and just use full file path
            case FileDataField::Filename:
            case FileDataField::DetectorName:
            case FileDataField::SerialNumber:
            case FileDataField::Manufacturer:
            case FileDataField::Model:
            case FileDataField::Uuid:
            case FileDataField::Remark:
            case FileDataField::LocationName:
            case FileDataField::AnalysisResultText:
            case FileDataField::AnalysisResultNuclide:
            case FileDataField::HasRIIDAnalysis:
            case FileDataField::DetectionSystemType:
            case FileDataField::SearchMode:
            case FileDataField::ContainedNuetronDetector:
            case FileDataField::ContainedDeviationPairs:
            case FileDataField::HasGps:
            case FileDataField::EnergyCalibrationType:
            case FileDataField::NumberOfSamples:
            case FileDataField::NumberOfRecords:
            case FileDataField::NumberOfGammaChannels:
            case FileDataField::MaximumGammaEnergy:
            case FileDataField::Latitude:
            case FileDataField::Longitude:
            case FileDataField::NeutronCountRate:
            case FileDataField::GammaCountRate:
               break;
             
            case FileDataField::TotalLiveTime:
            case FileDataField::TotalRealTime:
#if( !SpecFileQuery_TIME_AS_SECONDS )
              try
              {
                // Convert to decimal number of seconds, for ease of use in Excel
                const double t = PhysicalUnits::stringToTimeDuration( utf8txt );
                utf8txt = SpecUtils::printCompact( t/PhysicalUnits::second, 7 );
              }catch(...)
              {
              }
#endif
              break;
              
            case FileDataField::IndividualSpectrumLiveTime:
            case FileDataField::IndividualSpectrumRealTime:
            {
#if( !SpecFileQuery_TIME_AS_SECONDS )
              // Convert to decimal number of seconds, for ease of use in Excel
              string answer;
              vector<string> fields;
              SpecUtils::split( fields, utf8txt, ";" );
              for( const string &v : fields )
              {
                answer += (answer.empty() ? "" : ";");
                
                try
                {
                  const double t = PhysicalUnits::stringToTimeDuration( v );
                  answer += SpecUtils::printCompact( t, 7 );
                }catch(...)
                {
                  answer += v;
                }
              }
              
              utf8txt = answer.empty() ? utf8txt : answer;
#endif
              break;
            }//case IndividualSpectrum{LiveTime|RealTime}
           
            case FileDataField::StartTimeIoI:
            {
              //Convert to like "2023-01-24 08:13:12.123", so Excel will accept
              utf8txt = to_excel_dt( utf8txt );
              break;
            }//case FileDataField::StartTimeIoI:
           
            case FileDataField::MeasurementsStartTimes:
            {
              //Convert to like "2023-01-24 08:13:12.123", so Excel will accept
              string answer;
              vector<string> fields;
               
              SpecUtils::split( fields, utf8txt, ";" );
              for( const string &v : fields )
                answer += (answer.empty() ? "" : ";") + to_excel_dt( v );
              
              utf8txt = answer.empty() ? utf8txt : answer;
               break;
             }//case StartTime:
               
             case NumFileDataFields:
               break;
              
            default:
              break;
           }//switch( FileDataField(column) )
          
          response.out() << (col ? "," : "");
          output_csv_field(	response.out(), utf8txt );
        }//for( int col = 0; col < ncol; ++col )
        
        response.out() << "\r\n";
      }//for( int row = 0; row < nrow; ++row )
    }//handleRequest

  };//class ResultCsvResource : public Wt::WResource

  
  /** The count rates of a result, like "1234.5;0.0341777", as they are shown: with at most six significant figures, and two
   decimals; but two significant figures for a rate below 0.1, so that it is not shown as zero. */
  string displayed_count_rates( const string &rates )
  {
    vector<string> parts;
    SpecUtils::split( parts, rates, ";" );

    string answer;
    for( const string &part : parts )
    {
      string text = part;
      double cps = 0.0;
      if( XmlUtils::parse_number( part, cps ) && (cps < 1.0E6) )
      {
        const int num_digits = (cps < 1.0) ? 0 : (1 + static_cast<int>( std::log10(cps) ));  //before the decimal point
        char buffer[64];
        snprintf( buffer, sizeof(buffer), ((cps < 0.1) ? "%.*g" : "%.*f"), std::min( 2, 6 - num_digits ), cps );
        text = buffer;
        if( (cps >= 0.1) && (text.find('.') != string::npos) )
        {
          text.erase( text.find_last_not_of('0') + 1 );
          if( text.back() == '.' )
            text.pop_back();
        }
      }//if( not the "..." at the end of a long list, or a rate that has an exponent )

      answer += (answer.empty() ? "" : ";") + text;
    }//for( const string &part : parts )

    return answer;
  }//string displayed_count_rates( const string &rates )


  vector<string> get_result_fields( const SpecFileInfoToQuery &meas, const string &base_search_dir,
                                    const std::vector<EventXmlFilterInfo> &xmlfilters )
  {
    const size_t max_cell_size = 1024;
    vector<string> row( NumFileDataFields + xmlfilters.size(), "" );
    
#if( SpecFileQuery_TIME_AS_SECONDS )
    auto print_to_milli = []( const double time ) -> string {
      //char buffer[64];
      //snprintf(buffer, sizeof(buffer), "%.3f", (time/PhysicalUnits::second) );
      
      const size_t precision = static_cast<size_t>( max(0.0, ceil(log10(time))) + 3 );
      return SpecUtils::printCompact(time, precision);
    };
#endif
    
    for( FileDataField f = FileDataField(0); f < NumFileDataFields; f = FileDataField(f+1) )
    {
      switch( f )
      {
        case FileDataField::ParentPath:
          try
          {
            row[f] = SpecUtils::fs_relative( base_search_dir, SpecUtils::parent_path(meas.file_path) );
          }catch(...)
          {
#if( PERFORM_DEVELOPER_CHECKS )
            log_developer_error( __func__, "Unexpected exception getting relative path between fi" );
#endif
            row[f] = SpecUtils::parent_path(meas.file_path);
            if( SpecUtils::starts_with(row[f], base_search_dir.c_str()) )
              row[f] = row[f].substr(base_search_dir.size());
          }
          break;
          
        case FileDataField::Filename:
          row[f] = SpecUtils::filename( meas.file_path );
          break;
          
        case FileDataField::DetectorName:
          for( const auto &name : meas.detector_names )
            row[f] += ((row[f].empty() || name.empty()) ? "" : ";") + name;
          break;
          
        case FileDataField::SerialNumber:
          row[f] = meas.serial_number;
          break;
          
        case FileDataField::Manufacturer:
          row[f] = meas.manufacturer;
          break;
          
        case FileDataField::Model:
          row[f] = meas.model;
          break;
          
        case FileDataField::Uuid:
          row[f] = meas.uuid;
          break;
          
        case FileDataField::Remark:
          for( const auto &remark : meas.file_remarks )
          {
            if( row[f].size() < max_cell_size && !remark.empty() )
              row[f] += (row[f].size() ? "\n" : "") + remark;
          }
          
          for( const auto &remark : meas.record_remarks )
          {
            if( row[f].size() < max_cell_size && !remark.empty() )
              row[f] += (row[f].size() ? "\n" : "") + remark;
          }
          break;
          
        case FileDataField::LocationName:
          row[f] = meas.location_name;
          break;
          
        case HasRIIDAnalysis:
          row[f] = (meas.has_riid_analysis ? "Has RIID Ana" : "No RIID Ana");
          break;
          
        case FileDataField::AnalysisResultText:
        {
          if( meas.has_riid_analysis )
          {
            const SpecUtils::DetectorAnalysis &anares = meas.riid_ana;
            for( size_t i = 0; i < anares.remarks_.size() && row[f].size() < max_cell_size; ++i )
            {
              if( anares.remarks_[i].size() )
                row[f] += (row[f].size() ? "\n" : "") + anares.remarks_[i];
            }
            
            for( size_t i = 0; i < anares.results_.size() && row[f].size() < max_cell_size; ++i )
            {
              string r;
              if( anares.results_[i].nuclide_type_.size() )
                r += anares.results_[i].nuclide_type_ + ";";
              if( anares.results_[i].id_confidence_.size() )
                r += (r.size() ? ";" : "") + anares.results_[i].id_confidence_ + ";";
              if( anares.results_[i].remark_.size() )
                r += (r.size() ? ";" : "") + anares.results_[i].remark_ + ";";
              if( r.size() )
                row[f] += (row[f].size() ? "\n" : "") + r;
            }
          }//if( have analysis results )
          break;
        }//case FileDataField::AnalysisResultText:
          
          
        case FileDataField::AnalysisResultNuclide:
        {
          if( meas.has_riid_analysis )
          {
            for( size_t i = 0; i < meas.riid_ana.results_.size() && row[f].size() < max_cell_size; ++i )
              if( meas.riid_ana.results_[i].nuclide_.size() )
                row[f] += (row[f].size() ? ";" : "") + meas.riid_ana.results_[i].nuclide_;
          }
          break;
        }//case FileDataField::AnalysisResultNuclide:
          
        case FileDataField::DetectionSystemType:
          row[f] = SpecUtils::detectorTypeToString( meas.detector_type );
          break;
          
        case FileDataField::SearchMode:
          row[f] = (meas.passthrough ? "Search/Passthrough" : "Dwell");
          break;
          
        case FileDataField::ContainedNuetronDetector:
          row[f] = (meas.contained_neutron ? "Has Neutron" : "No Neutron");
          break;
          
        case FileDataField::ContainedDeviationPairs:
          row[f] = (meas.contained_dev_pairs ? "Has Dev Pair" : "No Dev Pair");
          break;
          
        case FileDataField::HasGps:
          row[f] = (meas.contained_gps ? "Has GPS" : "No GPS");
          break;
          
        case FileDataField::EnergyCalibrationType:
        {
          for( const auto &caltype : meas.energy_cal_types )
          {
            row[f] += (row[f].size() ? ";" : "");
            switch( caltype )
            {
              case SpecUtils::EnergyCalType::Polynomial:          row[f] += "polynomial"; break;
              case SpecUtils::EnergyCalType::FullRangeFraction:   row[f] += "full range fraction"; break;
              case SpecUtils::EnergyCalType::LowerChannelEdge:    row[f] += "lower channel energy"; break;
              case SpecUtils::EnergyCalType::InvalidEquationType:
              case SpecUtils::EnergyCalType::UnspecifiedUsingDefaultPolynomial:
                row[f] += "unknown";
                break;
            }//switch( m->energy_calibration_model() )
          }//for( const auto &m : meas->measurements() )
          break;
        }//case FileDataField::EnergyCalibrationType:
          
        case FileDataField::TotalLiveTime:
#if( SpecFileQuery_TIME_AS_SECONDS )
          row[f] = print_to_milli( meas.total_livetime );
#else
          row[f] = PhysicalUnits::printToBestTimeUnits( meas.total_livetime );
#endif
          break;
          
        case FileDataField::TotalRealTime:
#if( SpecFileQuery_TIME_AS_SECONDS )
          row[f] = print_to_milli( meas.total_realtime );
#else
          row[f] = PhysicalUnits::printToBestTimeUnits( meas.total_realtime );
#endif
          break;
          
        case FileDataField::IndividualSpectrumLiveTime:
        {
          for( const auto lt : meas.individual_spectrum_live_time )
          {
#if( SpecFileQuery_TIME_AS_SECONDS )
            row[f] += (row[f].size()?";":"") + print_to_milli(lt);
#else
            row[f] += (row[f].size()?";":"") + PhysicalUnits::printToBestTimeUnits(lt);
#endif
            if( row[f].size() > max_cell_size )
              break;
          }
          break;
        }//case FileDataField::IndividualSpectrumLiveTime:
          
        case FileDataField::IndividualSpectrumRealTime:
        {
          for( const auto lt : meas.individual_spectrum_real_time )
          {
#if( SpecFileQuery_TIME_AS_SECONDS )
            row[f] += (row[f].size()?";":"") + print_to_milli(lt);
#else
            row[f] += (row[f].size()?";":"") + PhysicalUnits::printToBestTimeUnits(lt);
#endif
            
            if( row[f].size() > max_cell_size )
              break;
          }
          break;
        }//case FileDataField::IndividualSpectrumRealTime:
          
        case FileDataField::NumberOfSamples:
          row[f] = std::to_string( meas.number_of_samples );
          break;
          
        case FileDataField::NumberOfRecords:
          row[f] = std::to_string( meas.number_of_records );
          break;
          
        case FileDataField::NumberOfGammaChannels:
        {
          for( const auto nchan : meas.number_of_gamma_channels )
          {
            row[f] += (row[f].size()?";":"") + std::to_string(nchan);
            if( row[f].size() > max_cell_size )
              break;
          }
          break;
        }//case FileDataField::NumberOfGammaChannels:
          
        case FileDataField::MaximumGammaEnergy:
        {
          for( const auto ene : meas.max_gamma_energy )
          {
            char buff[64];
            snprintf( buff, sizeof(buff), "%.2f", ene);
            row[f] += (row[f].empty()?"":";") + string(buff);
            if( row[f].size() > max_cell_size )
              break;
          }
          break;
        }//case FileDataField::MaximumGammaEnergy:
          
        case FileDataField::Latitude:
          if( meas.contained_gps )
            row[f] = std::to_string( meas.mean_latitude );
          break;
          
        case FileDataField::Longitude:
          if( meas.contained_gps )
            row[f] = std::to_string( meas.mean_longitude );
          break;
          
        case FileDataField::NeutronCountRate:
        {
          for( const float cps : meas.neutron_count_rate )
          {
            char buff[64];
            snprintf( buff, sizeof(buff), "%.6g", cps);
            row[f] += (row[f].empty()?"":";") + string(buff);
            if( row[f].size() > max_cell_size )
              break;
          }
          break;
        }//case FileDataField::NeutronCountRate:
          
        case FileDataField::GammaCountRate:
        {
          for( const float cps : meas.gamma_count_rate )
          {
            char buff[64];
            snprintf( buff, sizeof(buff), "%.6g", cps);
            row[f] += (row[f].empty()?"":";") + string(buff);
            if( row[f].size() > max_cell_size )
              break;
          }
          break;
        }//case FileDataField::NeutronCountRate:
          
        case FileDataField::StartTimeIoI:
        {
          const boost::posix_time::ptime epoch(boost::gregorian::date(1970,1,1));
          row[f] = SpecUtils::to_iso_string(std::chrono::time_point_cast<std::chrono::microseconds>(to_time_point(epoch + boost::posix_time::seconds(meas.start_time_ioi))) );
          
          break;
        }//case FileDataField::StartTimeIoI:
          
        case FileDataField::MeasurementsStartTimes:
        {
          for( const auto &st : meas.start_times )
          {
            const boost::posix_time::ptime epoch(boost::gregorian::date(1970,1,1));
            row[f] += (row[f].size()?";":"") + SpecUtils::to_iso_string(std::chrono::time_point_cast<std::chrono::microseconds>(to_time_point(epoch + boost::posix_time::seconds(st))) );
            if( row[f].size() > max_cell_size )
              break;
          }
          break;
        }
          
        case FileDataField::NumFileDataFields:
          break;
      }//switch( f )
    }//for( FileDataField f = FileDataField(0); f < NumFileDataFields; f = FileDataField(f+1) )
    
    
    for( size_t i = 0; i < xmlfilters.size(); ++i )
    {
      const string &label = xmlfilters[i].m_label;
      const auto pos = meas.event_xml_filter_values.find(label);
      if( pos == end(meas.event_xml_filter_values) )
        continue;
      
      const int index = static_cast<int>(i) + NumFileDataFields;
      
      for( const string &res : pos->second )
      {
        row[index] += (row[index].size() ? "; " : "") + res;
      }//for( size_t result = 0; result < pos->second.size(); ++result )
    }//for( size_t i = 0; i < xmlfilters.size(); ++i )
    
    // The path of the file is made from the ParentPath and Filename columns, so these must not be altered (the CSV
    //  export quotes text when it needs to be)
    for( string &col : row )
    {
      if( col.size() > max_cell_size )
      {
        SpecUtils::utf8_limit_str_size( col, max_cell_size-5 ); //count '\n' as twoa characters for windows
        col += "\n...";
      }
    }//for( string &col : row )
    
    return row;
  }//vector<string> get_result_fields( const SpecFileInfoToQuery &meas )
  
  

  struct HaveSeenUuid
  {
    HaveSeenUuid( bool require )
      : m_require( require )
    {
    }
    
    const bool m_require;
    set<string> m_uuids;
    std::mutex m_mutex;
    
    bool have_seen( const string &uuid )
    {
      if( !m_require )
        return false;
      
      std::unique_lock<std::mutex> lock( m_mutex );
      const set<string>::iterator pos = m_uuids.find( uuid );
      
      if( pos == m_uuids.end() )
      {
        m_uuids.insert( uuid );
        return false;
      }
      
      return true;
    }
  };//struct HaveSeenUuid
}//namespace


/** Class made to hold results of the file query.  Had to specialized because
    WStandardItemModel requires you to add new data one row at a time, which 
    would cause a change in the RowStretchTreeView, so it would take over
    a minute just to insert new results for the Data file set that had
    ~20k rows.  This also allows us to be a little more memorry efficient as
    well.
 */
class ResultTableModel : public WAbstractItemModel
{
protected:
  std::shared_ptr< vector< vector<string> > > m_result;
  int m_sortcolumn;
  Wt::SortOrder m_sortorder;
  Wt::cpp17::any m_summary;
  std::vector<std::string> m_eventXmlColNames;
  std::string m_base_path;

  // LRU cache for parsed spectrum files (max 20 entries)
  struct LruCacheEntry
  {
    std::shared_ptr<SpecMeas> spec_meas;
    std::list<std::string>::iterator access_order_it;
  };
  mutable std::map<std::string, LruCacheEntry> m_preview_cache;
  mutable std::list<std::string> m_preview_cache_access_order;
  static const size_t MAX_PREVIEW_CACHE_SIZE = 20;
  
  std::string generatePreviewSvg( const std::string &filepath ) const;
  
  
  struct row_less_than_t
  {
    const int m_column;
    const SortOrder m_order;
    
    row_less_than_t( const int column, const SortOrder order )
    : m_column( column ), m_order( order )
    {
    }
    
    bool operator()( const vector<string> &first, const vector<string> &second ) const
    {
      const vector<string> &lhs = (m_order == Wt::SortOrder::Ascending) ? first : second;
      const vector<string> &rhs = (m_order == Wt::SortOrder::Ascending) ? second : first;
      
      if( m_column < 0 )
        return false;
      
      const int nlhs = static_cast<int>(lhs.size());
      const int nrhs = static_cast<int>(rhs.size());
      
      if( m_column >= nlhs )
        return true;
      
      if( m_column >= nrhs )
        return false;
      
      bool lesthan = false;
      
      //Take care of when it is an Event XML column
      if( m_column >= NumFileDataFields )
        return (lhs[m_column] < rhs[m_column]);
      
      
      switch( FileDataField(m_column) )
      {
        case FileDataField::ParentPath:  //be lazy and just use full file path
        case FileDataField::Filename:
          lesthan = (SpecUtils::filename(lhs[m_column]) < SpecUtils::filename(rhs[m_column]));
          break;
          
        case FileDataField::DetectorName: case FileDataField::SerialNumber:
        case FileDataField::Manufacturer:
        case FileDataField::Model: case FileDataField::Uuid:
        case FileDataField::Remark: case FileDataField::LocationName:
        case FileDataField::AnalysisResultText: case FileDataField::AnalysisResultNuclide:
        case FileDataField::HasRIIDAnalysis:
        case FileDataField::DetectionSystemType: case FileDataField::SearchMode:
        case FileDataField::ContainedNuetronDetector: case FileDataField::ContainedDeviationPairs:
        case FileDataField::HasGps: case FileDataField::EnergyCalibrationType:
          lesthan = (lhs[m_column] < rhs[m_column]);
          break;
        
        case FileDataField::TotalLiveTime:
        case FileDataField::TotalRealTime:
        case FileDataField::IndividualSpectrumLiveTime:
        case FileDataField::IndividualSpectrumRealTime:
        {
          const size_t lhssemi = lhs[m_column].find( ';' );
          const size_t rhssemi = rhs[m_column].find( ';' );
          const string lhsstr = ((lhssemi==string::npos) ? lhs[m_column] : lhs[m_column].substr(0,lhssemi));
          const string rhsstr = ((rhssemi==string::npos) ? rhs[m_column] : rhs[m_column].substr(0,rhssemi));
          
          bool pl = true, pr = true;
          double lhsval, rhsval;
#if( SpecFileQuery_TIME_AS_SECONDS )
          pl = !!(stringstream(lhsstr) >> lhsval);
          pr = !!(stringstream(rhsstr) >> rhsval);
#else
          try
          {
            lhsval = PhysicalUnits::stringToTimeDuration( lhsstr );
          }catch(...)
          {
            pl = false;
          }
          
          try
          {
            rhsval = PhysicalUnits::stringToTimeDuration( rhsstr );
          }catch(...)
          {
            pr = false;
          }
#endif
          
          if( pl && pr )
            lesthan = (lhsval < rhsval);
          else
            lesthan = (pl < pr);
          break;
        }
          
        case FileDataField::NumberOfSamples:
        case FileDataField::NumberOfRecords:
        case FileDataField::NumberOfGammaChannels:
        case FileDataField::MaximumGammaEnergy:
        case FileDataField::Latitude:
        case FileDataField::Longitude:
        case FileDataField::NeutronCountRate:
        case FileDataField::GammaCountRate:
        {
          const size_t lhssemi = lhs[m_column].find( ';' );
          const size_t rhssemi = rhs[m_column].find( ';' );
          const string lhsstr = ((lhssemi==string::npos) ? lhs[m_column] : lhs[m_column].substr(0,lhssemi));
          const string rhsstr = ((rhssemi==string::npos) ? rhs[m_column] : rhs[m_column].substr(0,rhssemi));
          
          double lhsval, rhsval;
          const bool pl = !!(stringstream(lhsstr) >> lhsval);
          const bool pr = !!(stringstream(rhsstr) >> rhsval);
          
          if( pl && pr )
            lesthan = (lhsval < rhsval);
          else
            lesthan = (pl < pr);
          break;
        }//
          
        case FileDataField::StartTimeIoI:
        {
          const auto l = SpecUtils::time_from_string( lhs[m_column] );
          const auto r = SpecUtils::time_from_string( rhs[m_column] );
          
          lesthan = (l < r);
          
          break;
        }//case FileDataField::StartTimeIoI:
          
        case FileDataField::MeasurementsStartTimes:
        {
          const size_t lhssemi = lhs[m_column].find( ';' );
          const size_t rhssemi = rhs[m_column].find( ';' );
          const string lhsstr = ((lhssemi==string::npos) ? lhs[m_column] : lhs[m_column].substr(0,lhssemi));
          const string rhsstr = ((rhssemi==string::npos) ? rhs[m_column] : rhs[m_column].substr(0,rhssemi));
          
          const auto l = SpecUtils::time_from_string( lhsstr.c_str() );
          const auto r = SpecUtils::time_from_string( rhsstr.c_str() );
          
          lesthan = (l < r);
          
          break;
        }
          
        case FileDataField::NumFileDataFields:
          break;
      }//switch( FileDataField(column) )
      
      return lesthan;
    }
  };
  
  
  
  
public:
  ResultTableModel( WObject */*parent*/ = 0 )
  : WAbstractItemModel(),
  m_sortcolumn( -1 ),
  m_sortorder( Wt::SortOrder::Ascending )
  {
    
  }
  
  void setEventXmlColumns( const std::vector<std::string> &collnames )
  {
    if( collnames == m_eventXmlColNames )
      return;
    
    const int norig = static_cast<int>( m_eventXmlColNames.size() );
    const int nafter = static_cast<int>( collnames.size() );
    
    if( nafter > norig )
      beginInsertColumns( WModelIndex(), NumFileDataFields+norig, NumFileDataFields+nafter-1 );
    else if( norig > nafter )
      beginRemoveColumns( WModelIndex(), NumFileDataFields+nafter, NumFileDataFields+norig-1 );
    else
      layoutAboutToBeChanged().emit();
      
    m_eventXmlColNames = collnames;
    
    if( nafter > norig )
      endInsertColumns();
    else if( norig > nafter )
      endRemoveColumns();
    else
      layoutChanged().emit();
  }//void setEventXmlColumns( const std::vector<std::string> &collnames )
  
  
  void appendResults( std::shared_ptr< vector< vector<string> > > result )
  {
    if( !result || result->empty() )
      return;
    
    if( !m_result )
      m_result = make_shared< vector<vector<string>> >();
    
    if( result && result->size() )
    {
      const int nprevrow = static_cast<int>( m_result->size() );
      const int nrowadd = static_cast<int>( result->size() );
      
      beginInsertRows( WModelIndex(), nprevrow, nprevrow + nrowadd - 1 );
      m_result->insert( end(*m_result), begin(*result), end(*result) );
      endInsertRows();
      
      if( m_sortcolumn >= 0 )
      {
        layoutAboutToBeChanged().emit();
        std::stable_sort( m_result->begin(), m_result->end(), row_less_than_t(m_sortcolumn,m_sortorder) );
        layoutChanged().emit();
      }
    }
  }//void appendResults( std::shared_ptr< vector< vector<string> > > result )

  void setbasePath( const std::string &basepath )
  {
    m_base_path = basepath;
  }

  void setResult( std::shared_ptr< vector< vector<string> > > result )
  {
    if( m_result && m_result->size() )
    {
      beginRemoveRows( WModelIndex(), 0, static_cast<int>(m_result->size() -1) );
      m_result.reset();
      endRemoveRows();
    }
    
    if( result && result->size() )
    {
      if( m_sortcolumn >= 0 )
        std::stable_sort( result->begin(), result->end(), row_less_than_t(m_sortcolumn,m_sortorder) );
      
      beginInsertRows( WModelIndex(), 0, static_cast<int>(result->size() - 1) );
      m_result = result;
      endInsertRows();
    }
  }
  
  virtual int columnCount( const WModelIndex &parent = WModelIndex() ) const
  {
    if( parent.isValid() )
      return 0;
    return NumFileDataFields + static_cast<int>( m_eventXmlColNames.size() );
  }
  
  virtual int rowCount( const WModelIndex &parent = WModelIndex() ) const
  {
    if( !m_result )
      return 0;
    return static_cast<int>(m_result->size());
  }
  
  
  virtual WModelIndex parent( const WModelIndex & ) const
  {
    return WModelIndex();
  }
  
  virtual WFlags<ItemFlag> flags( const WModelIndex &index ) const
  {
    if( !index.isValid() )
      return WFlags<ItemFlag>();

    if( (index.column() == FileDataField::Filename) || (index.column() == FileDataField::ParentPath) )
      return ItemFlag::DeferredToolTip | ItemFlag::XHTMLText | ItemFlag::Selectable;

    return ItemFlag::Selectable;
  }
  
  virtual Wt::cpp17::any data( const WModelIndex &index, ItemDataRole role = ItemDataRole::Display ) const
  {
    if( !index.isValid() || !m_result )
      return Wt::cpp17::any();
    
    const int row = index.row();
    const int col = index.column();
    if( row < 0 || col < 0 || row >= static_cast<int>(m_result->size()) )
      return Wt::cpp17::any();
    
    if( (col >= NumFileDataFields)
       && ((col - NumFileDataFields) >= static_cast<int>(m_eventXmlColNames.size())) )
    {
#if( PERFORM_DEVELOPER_CHECKS )
      log_developer_error( __func__, "Unexpected (to large of) column requested (larger than ever expected)" );
#endif
      return Wt::cpp17::any();
    }
    
    const vector<string> &fields = (*m_result)[row];
    
    if( col >= static_cast<int>(fields.size()) )
    {
#if( PERFORM_DEVELOPER_CHECKS )
      log_developer_error( __func__, "Unexpected (to large of) column requested we dont have data for" );
#endif
      return Wt::cpp17::any();
    }

    if( (role == ItemDataRole::ToolTip) && ((col == FileDataField::Filename) || (col == FileDataField::ParentPath)) )
    {
      // Get file path from Filename column (UserRole returns full path)
      const std::string parentpath = fields[FileDataField::ParentPath];
      const std::string filepath = fields[FileDataField::Filename];
      const std::string rel_path = SpecUtils::append_path(parentpath, filepath);
      const std::string full_path = SpecUtils::append_path(m_base_path, rel_path);
      const std::string svg_html = generatePreviewSvg( full_path );

      return WString::fromUTF8( svg_html );
    }else if( role != ItemDataRole::Display )
    {
      if( col == FileDataField::Filename )
      {
        if( role == ItemDataRole::User )
        {
          const std::string parentpath = fields[FileDataField::ParentPath];
          const std::string filepath = fields[FileDataField::Filename];
          const std::string rel_path = SpecUtils::append_path(parentpath, filepath);
          const std::string full_path = SpecUtils::append_path(m_base_path, rel_path);

          return WString::fromUTF8(full_path);
        }else if( role == ItemDataRole::Display )
        {
          return WString::fromUTF8(SpecUtils::filename(fields[col]));
        }
      }
      return Wt::cpp17::any();
    }
    
    if( (col == FileDataField::GammaCountRate) || (col == FileDataField::NeutronCountRate) )
      return WString::fromUTF8( displayed_count_rates( fields[col] ) );  //sorting uses all the digits

    return WString::fromUTF8( fields[col] );
  }//data(...)
  
  
  virtual bool setHeaderData( int section, Orientation orientation, const Wt::cpp17::any &value, ItemDataRole role = ItemDataRole::Edit )
  {
    if( section != 0 || orientation != Orientation::Horizontal || role != ItemDataRole::User )
      return false;
    m_summary = value;
    return true;
  }
  
  virtual Wt::cpp17::any headerData( int section, Orientation orientation = Orientation::Horizontal, ItemDataRole role = ItemDataRole::Display ) const
  {
    if( section < 0 || orientation != Orientation::Horizontal )
      return Wt::cpp17::any();
    
    if( section == 0 && role == ItemDataRole::User )
      return m_summary;

    if( role != ItemDataRole::Display )
      return Wt::cpp17::any();
    
    if( section >= NumFileDataFields )
    {
      const int index = section - NumFileDataFields;
      if( index >= static_cast<int>(m_eventXmlColNames.size()) )
      {
#if( PERFORM_DEVELOPER_CHECKS )
        log_developer_error( __func__, "Unexpected (to large of) column requested for header data" );
#endif
        return Wt::cpp17::any();
      }
      return WString(m_eventXmlColNames[index]);
    }//if( section >= NumFileDataFields )
    
    
    switch( SpecFileQuery::FileDataField(section) )
    {
      case FileDataField::ParentPath:                 return WString("Parent Path");
      case FileDataField::Filename:                   return WString("Filename");
      case FileDataField::DetectorName:               return WString("Detectors Name");
      case FileDataField::SerialNumber:               return WString("Serial Number");
      case FileDataField::Manufacturer:               return WString("Manufacturer");
      case FileDataField::Model:                      return WString("Model");
      case FileDataField::Uuid:                       return WString("UUID");
      case FileDataField::Remark:                     return WString("Remarks");
      case FileDataField::LocationName:               return WString("Location Name");
      case FileDataField::AnalysisResultText:         return WString("Analysis Txt");
      case FileDataField::HasRIIDAnalysis:            return WString("RIID Results");
      case FileDataField::AnalysisResultNuclide:      return WString("Analysis Nuclide");
      case FileDataField::DetectionSystemType:        return WString("Detector Type");
      case FileDataField::SearchMode:                 return WString("Acquisition Mode");
      case FileDataField::ContainedNuetronDetector:   return WString("Has Neutron");
      case FileDataField::ContainedDeviationPairs:    return WString("Dev. Pairs");
      case FileDataField::HasGps:                     return WString("GPS Info");
      case FileDataField::EnergyCalibrationType:      return WString("Energy Cal. Type");
#if( SpecFileQuery_TIME_AS_SECONDS )
      case FileDataField::TotalLiveTime:              return WString("Sum Live Time (s)");
      case FileDataField::TotalRealTime:              return WString("Sum Wall Time (s)");
      case FileDataField::IndividualSpectrumLiveTime: return WString("Spec Live Times (s)");
      case FileDataField::IndividualSpectrumRealTime: return WString("Spec Wall Times (s)");
#else
      case FileDataField::TotalLiveTime:              return WString("Sum Live Time");
      case FileDataField::TotalRealTime:              return WString("Sum Wall Time");
      case FileDataField::IndividualSpectrumLiveTime: return WString("Spec Live Times");
      case FileDataField::IndividualSpectrumRealTime: return WString("Spec Wall Times");
#endif //SpecFileQuery_TIME_AS_SECONDS
      case FileDataField::NumberOfSamples:            return WString("Num Samples");
      case FileDataField::NumberOfRecords:            return WString("Num Records");
      case FileDataField::NumberOfGammaChannels:      return WString("Num Gamma Channels");
      case FileDataField::MaximumGammaEnergy:         return WString("Max Gamma Energy");
      case FileDataField::Latitude:                   return WString("Latitude");
      case FileDataField::Longitude:                  return WString("Longitude");
      case FileDataField::NeutronCountRate:           return WString("Neutron CPS");
      case FileDataField::GammaCountRate:             return WString("Gamma CPS");
      case FileDataField::StartTimeIoI:               return WString("Start Time");
      case FileDataField::MeasurementsStartTimes:     return WString("Meas. Start Times");
        
      case SpecFileQuery::NumFileDataFields: break;
    }//switch( SpecFileQuery::FileDataField(section) )
      
    return Wt::cpp17::any();
  }//headerData
  
  virtual WModelIndex index(int row, int column, const WModelIndex &parent = WModelIndex() ) const
  {
    if( parent.isValid() )
      return WModelIndex();
    return WAbstractItemModel::createIndex( row, column, (void *)0 );
  }
  
  
  virtual void sort( int column, SortOrder order = SortOrder::Ascending )
  {
    if( column == m_sortcolumn && order == m_sortorder )
      return;
    
    m_sortcolumn = column;
    m_sortorder = order;
    
    if( !m_result || (m_result->size() < 2) )
      return;
    
    layoutAboutToBeChanged().emit();
    
    std::stable_sort( m_result->begin(), m_result->end(), row_less_than_t(m_sortcolumn,m_sortorder) );
    
    layoutChanged().emit();
  }
};//class ResultTableModel





SpecFileQueryWidget::SpecFileQueryWidget( InterSpec *viewer )
  : WContainerWidget( /*parent*/ ),
    m_stopUpdate( std::make_shared< std::atomic<bool> >(false) ),
    m_widgetDeleted( std::make_shared< std::atomic<bool> >(false) ),
    m_app( wApp ),
    m_viewer( viewer ),
    m_conditions( nullptr ),
    m_update( nullptr ),
    m_cancelUpdate( nullptr ),
    m_loadSelectedFile( nullptr ),
#if( BUILD_AS_ELECTRON_APP || BUILD_AS_OSX_APP || BUILD_AS_LOCAL_SERVER || BUILD_AS_WX_WIDGETS_APP )
    m_openSelectedDir( nullptr ),
#endif
    m_resultmodel( nullptr ),
    m_resultview( nullptr ),
    m_baseLocation( nullptr ),
    m_recursive( nullptr ),
    m_filterByExtension( nullptr ),
    m_maxFileSize( nullptr ),
    m_filterUnique( nullptr ),
    m_cacheParseResults( nullptr ),
    m_persistCacheResults( nullptr ),
    m_optionsBtn( nullptr ),
    m_optionsMenu( nullptr ),
    m_numberFiles( nullptr ),
    m_numberResults( nullptr ),
    m_csv( nullptr ),
    m_queryChanged( this, "fileSearchQueryChanged", false ),
    m_searchRequested( this, "fileSearchRequested", false )
{
  init();
}//SpecFileQueryWidget constructor


SpecFileQueryWidget::~SpecFileQueryWidget()
{
  m_widgetDeleted->store( true );

  if( m_stopUpdate )
    m_stopUpdate->store( true );

  for( auto &c : m_path_caches )
  {
    if( c.second )  //should always be true
      c.second->stop_caching();
  }

  // Nothing to do for m_optionsMenu: makePopupMenu() ends in `button->addChild(std::move(menu))`,
  //  so m_optionsBtn owns it and destroys it with the rest of our widget tree.  Deleting it here
  //  freed it while the buttons WObject::children_ unique_ptr still pointed at it, and the base
  //  ~WContainerWidget then destroyed it a second time -> SIGSEGV in ~WObject on closing this tool.
  //  (Under Wt3 the menu really was app-global-owned and did need the explicit delete.)
}//~SpecFileQueryWidget()


void SpecFileQueryWidget::init()
{
  wApp->useStyleSheet( "InterSpec_resources/SpecFileQueryWidget.css" );
  m_viewer->useMessageResourceBundle( "SpecFileQueryWidget" );
  
  wApp->useStyleSheet( "InterSpec_resources/assets/js/QueryBuilder2.5.2_no_jQuery/css/query-builder.default.min.css" );
  wApp->useStyleSheet( "InterSpec_resources/assets/js/QueryBuilder2.5.2_no_jQuery/css/QueryBuilderFakeBootstrap.css" );

  wApp->require( "InterSpec_resources/assets/js/QueryBuilder2.5.2_no_jQuery/js/query-builder.js" );
  
  LOAD_JAVASCRIPT(wApp, "src/js_inline/SpecFileQueryWidget.js", "SpecFileQueryWidget", wtjsFileQueryInit);
  
  const string addfilters = prepareEventXmlFilters();
  
  WGridLayout *layout = setLayout( std::make_unique<WGridLayout>() );
  layout->setContentsMargins( 9, 9, 9, 0 );

  auto line_owner = std::make_unique<WContainerWidget>();
  WContainerWidget *line = line_owner.get();
  WGridLayout *linelayout = line->setLayout( std::make_unique<WGridLayout>() );
  
  string defpath;
  int maxsize = 32;
  bool dofilter = true, dorecursive = true, docache = true, instantToolTip = true;
  if( m_viewer )
  {
    try
    {
      dofilter = UserPreferences::preferenceValue<bool>( "SpecFileQueryFilter", m_viewer );
      docache = UserPreferences::preferenceValue<bool>( "SpecFileQueryCacheParse", m_viewer );
      dorecursive = UserPreferences::preferenceValue<bool>( "SpecFileQueryRecursive", m_viewer );
      maxsize = UserPreferences::preferenceValue<int>( "SpecFileQueryMaxSize", m_viewer );
      defpath = UserPreferences::preferenceValue<string>( "SpecFileQueryPath", m_viewer );
      instantToolTip = UserPreferences::preferenceValue<bool>( "ShowTooltips", m_viewer );

      
      if( defpath == "None" )
        defpath = "";
      
      if( !SpecUtils::is_directory( defpath ) )
        defpath = "";
      
      maxsize = std::clamp( maxsize, 0, sm_max_file_size_mb );
    }catch(...)
    {
      cerr << "Failed to get def path" << endl;
    }
  }
  
  m_baseLocation = linelayout->addWidget( std::make_unique<DirectorySelector>(), 0, 0 );
  m_baseLocation->setLabelTxt( "Base Path:" );
  
  m_baseLocation->pathChanged().connect( this, &SpecFileQueryWidget::basePathChanged );  
  
  m_optionsBtn = linelayout->addWidget( std::make_unique<WPushButton>( WString::tr("sfqw-options") ), 0, 1, AlignmentFlag::Middle );
  m_optionsBtn->addStyleClass( "SpecFileQueryOptionsBtn" );

  m_optionsMenu = makePopupMenu( m_optionsBtn );
  
  auto item = m_optionsMenu->addMenuItem( "recursive" );
  item->setCheckable( true );
  const char *tooltip = "Recursively searches sub-directories or the selected directory.";
  HelpSystem::attachToolTipOn( item, tooltip, instantToolTip );
  
  m_recursive = item->checkBox();
  if( !m_recursive ) //This shouldnt ever happen, but JIC
  {
    m_recursive = item->addNew<WCheckBox>( "recursive" );
  }
  
  m_recursive->setChecked( dorecursive );
  m_recursive->checked().connect( this, &SpecFileQueryWidget::basePathChanged );
  m_recursive->unChecked().connect( this, &SpecFileQueryWidget::basePathChanged );
  
  linelayout->setColumnStretch( 0, 1 );

  layout->addWidget( std::move(line_owner), 0, 0 );

  {
    auto line2_owner = std::make_unique<WContainerWidget>();
    WContainerWidget *line2 = line2_owner.get();
    line2->setStyleClass( "SpecFileQueryConditions" );
    m_conditions = line2->addNew<WContainerWidget>();
    layout->addWidget( std::move(line2_owner), 1, 0 );
    layout->setRowStretch( 1, 3 );
  }

  line_owner = std::make_unique<WContainerWidget>();
  line = line_owner.get();
  linelayout = line->setLayout( std::make_unique<WGridLayout>() );
  
//  linelayout->addWidget( new WContainerWidget(), 0, linelayout->columnCount() );
//  linelayout->setColumnStretch( linelayout->columnCount()-1, 1 );

  auto maxFileSizeDiv_owner = std::make_unique<WContainerWidget>();
  WContainerWidget *maxFileSizeDiv = maxFileSizeDiv_owner.get();
  WLabel *label = maxFileSizeDiv->addNew<WLabel>( "Max file size:" );
  label->setMargin( 4, Wt::Side::Bottom );
  label->setMargin( 15, Wt::Side::Left );

  m_maxFileSize = maxFileSizeDiv->addNew<WSpinBox>();
  m_maxFileSize->setMaximum( sm_max_file_size_mb );
  m_maxFileSize->setMinimum( 0 );
  m_maxFileSize->setValue( maxsize );
  m_maxFileSize->setWidth( 55 );
  label->setBuddy( m_maxFileSize );
  m_maxFileSize->valueChanged().connect( this, &SpecFileQueryWidget::basePathChanged );

  label = maxFileSizeDiv->addNew<WLabel>( "MB" );
  label->setMargin( 6, Wt::Side::Right );
  label->setMargin( 4, Wt::Side::Bottom );
  label->setBuddy( m_maxFileSize );

  item = m_optionsMenu->addWidget( maxFileSizeDiv_owner.release() );
  tooltip = "Maximum size of file to attempt to parse as a spectrum file.";
  HelpSystem::attachToolTipOn( item, tooltip, instantToolTip );
  
  item = m_optionsMenu->addMenuItem( "pre-filter by extension" );
  item->setCheckable( true );
  tooltip = "Eliminates common file types (ex. zip, doc, avi, etc) from search to speed results up.";
  HelpSystem::attachToolTipOn( item, tooltip, instantToolTip );
  m_filterByExtension = item->checkBox();
  if( !m_filterByExtension ) //shouldnt ever happen
  {
    auto cb = std::make_unique<WCheckBox>( "pre-filter by extension" );
    m_filterByExtension = cb.get();
    item->addWidget( std::unique_ptr<Wt::WWidget>(cb.release()) );
  }
  
  m_filterByExtension->setChecked( dofilter );
  m_filterByExtension->checked().connect( this, &SpecFileQueryWidget::basePathChanged );
  m_filterByExtension->unChecked().connect( this, &SpecFileQueryWidget::basePathChanged );
  
  
  item = m_optionsMenu->addMenuItem( "filter duplicate files" );
  item->setCheckable( true );
  tooltip = "Filters duplicate spectrum files through use of a hash of spectral and meta-information.";
  HelpSystem::attachToolTipOn( item, tooltip, instantToolTip );
  m_filterUnique = item->checkBox();
  if( !m_filterUnique ) //shouldnt ever happen
  {
    auto cb2 = std::make_unique<WCheckBox>( "filter duplicate files" );
    m_filterUnique = cb2.get();
    item->addWidget( std::unique_ptr<Wt::WWidget>(cb2.release()) );
  }
  
  UserPreferences::associateWidget( "SpecFileQueryUnique", m_filterUnique, m_viewer );
  m_filterUnique->checked().connect( this, &SpecFileQueryWidget::setResultsStale );
  m_filterUnique->unChecked().connect( this, &SpecFileQueryWidget::setResultsStale );
  
  
  linelayout->addWidget( std::make_unique<WContainerWidget>(), 0, linelayout->columnCount() );
  linelayout->setColumnStretch( linelayout->columnCount()-1, 6 );
  
  
  item = m_optionsMenu->addMenuItem( "cache parse result" );
  item->setCheckable( true );
  tooltip = "Allows caching spectrum file parsing results for much faster subsequent searches of the same directory if you change search criteria.";
  HelpSystem::attachToolTipOn( item, tooltip, instantToolTip );
  m_cacheParseResults = item->checkBox();
  if( !m_cacheParseResults ) //shouldnt ever happen
  {
    auto cb3 = std::make_unique<WCheckBox>( "Cache parse result" );
    m_cacheParseResults = cb3.get();
    item->addWidget( std::unique_ptr<Wt::WWidget>(cb3.release()) );
  }
  
  m_cacheParseResults->setChecked( docache );
  m_cacheParseResults->checked().connect( this, &SpecFileQueryWidget::doCacheChanged );
  m_cacheParseResults->unChecked().connect( this, &SpecFileQueryWidget::doCacheChanged );
  
  
  
  item = m_optionsMenu->addMenuItem( "persist cache result" );
  item->setCheckable( true );
  tooltip = "Saves the results of parse caching to a file in the directory selected to be searched."
            " This allows the caching to persist across usages of this tool and InterSpec.";
  HelpSystem::attachToolTipOn( item, tooltip, instantToolTip );
  m_persistCacheResults = item->checkBox();
  if( !m_persistCacheResults ) //shouldnt ever happen
  {
    auto cb4 = std::make_unique<WCheckBox>( "Cache parse result" );
    m_persistCacheResults = cb4.get();
    item->addWidget( std::unique_ptr<Wt::WWidget>(cb4.release()) );
  }
  
  m_persistCacheResults->setChecked( false );
  m_persistCacheResults->checked().connect( this, &SpecFileQueryWidget::doPersistCacheChanged );
  m_persistCacheResults->unChecked().connect( this, &SpecFileQueryWidget::doPersistCacheChanged );
  
  
  
  m_cancelUpdate = linelayout->addWidget( std::make_unique<WPushButton>( WString::tr("Cancel") ), 0, linelayout->columnCount() );
  m_cancelUpdate->setHidden( true );
  m_cancelUpdate->clicked().connect( this, &SpecFileQueryWidget::cancelUpdate );

  m_update = linelayout->addWidget( std::make_unique<WPushButton>( WString::tr("sfqw-update") ), 0, linelayout->columnCount() );
  m_update->clicked().connect(
  "function(){"
    "var el = document.getElementById('" + m_conditions->id() + "');"
    "var qb = el._queryBuilder;"
    "var result = qb.getRules({ allow_invalid: true });"
    "var resultjson = (result && Object.keys(result).length > 0) ? JSON.stringify(result, null, 2) : 'empty';"
    "Wt.emit('" + id() + "', 'fileSearchRequested', resultjson);"
  "}" );

  m_queryChanged.connect( this, [this]( std::string a1 ){ queryChangedCallback( a1 ); } );
  m_searchRequested.connect( this, [this]( std::string a1 ){ searchRequestedCallback( a1 ); } );

  m_update->disable();
  
  layout->addWidget( std::move(line_owner), 2, 0 );

  m_resultview = layout->addWidget( std::make_unique<RowStretchTreeView>(), 3, 0 );
  m_resultview->addStyleClass( "SpecFileQueryResults" );
  m_resultview->setRootIsDecorated( false ); //makes the tree look like a table! :)
  m_resultview->setAlternatingRowColors( true );
  m_resultview->setColumnWidth( 0, WLength(20,WLength::Unit::FontEx) );
  layout->setRowStretch( 3, 5 );

  vector<string> collnames;
  for( const auto &filter : m_eventXmlFilters )
    collnames.push_back( filter.m_label );
  
  {
    auto modelOwner = std::make_unique<ResultTableModel>();
    m_resultmodel = modelOwner.get();
    m_resultmodel->setEventXmlColumns( collnames );
    m_resultview->setModel( std::shared_ptr<WAbstractItemModel>( std::move(modelOwner) ) );
  }
  m_resultview->setColumnHidden( DetectorName, true );
  m_resultview->setColumnHidden( Remark, true );
  m_resultview->setColumnHidden( LocationName, true );
  m_resultview->setColumnHidden( AnalysisResultText, true );
  m_resultview->setColumnHidden( HasRIIDAnalysis, true );
  
  for( size_t i = 0; i < m_eventXmlFilters.size(); ++i )
  {
    m_resultview->setColumnHidden( static_cast<int>(NumFileDataFields+i),
                                   !m_eventXmlFilters[i].show_in_gui_table );
  }
  
  m_resultview->selectionChanged().connect( this, &SpecFileQueryWidget::selectionChanged );
  m_resultview->setSelectionBehavior( Wt::SelectionBehavior::Rows );
  m_resultview->setSelectionMode( Wt::SelectionMode::Single );

  {
    auto line4_owner = std::make_unique<WContainerWidget>();
    WContainerWidget *line4 = line4_owner.get();
    WGridLayout *linelayout4 = line4->setLayout( std::make_unique<WGridLayout>() );

    m_numberFiles = linelayout4->addWidget( std::make_unique<WText>( "Select path to search" ), 0, 0 );
    m_numberResults = linelayout4->addWidget( std::make_unique<WText>(), 0, 1 );

    linelayout4->setColumnStretch( 0, 1 );
    linelayout4->setColumnStretch( 1, 2 );

    auto csvresource = std::make_shared<ResultCsvResource>( m_resultmodel, this );

#if( BUILD_AS_OSX_APP || IOS )
    {
      WLink lnk( std::static_pointer_cast<WResource>(csvresource) );
      lnk.setTarget( LinkTarget::NewWindow );
      m_csv = linelayout4->addWidget( std::make_unique<WAnchor>( lnk ), 0, linelayout4->columnCount(), AlignmentFlag::Bottom );
    }
#else
    {
      auto csvBtn = std::make_unique<WPushButton>();
      csvBtn->setIcon( "InterSpec_resources/images/download_small.svg" );
      WLink lnk( std::static_pointer_cast<WResource>(csvresource) );
      lnk.setTarget( LinkTarget::NewWindow );
      csvBtn->setLink( lnk );
      m_csv = linelayout4->addWidget( std::move(csvBtn), 0, linelayout4->columnCount(), AlignmentFlag::Bottom );
    }
#endif

    m_csv->setText( "CSV" );
    m_csv->setStyleClass( "LinkBtn" );
    m_csv->disable();

    m_loadSelectedFile = linelayout4->addWidget( std::make_unique<WPushButton>( WString::tr("sfqw-load-selected") ), 0, linelayout4->columnCount(), AlignmentFlag::Right );
    m_loadSelectedFile->clicked().connect( this, &SpecFileQueryWidget::loadSelected );
    m_loadSelectedFile->disable();

#if( BUILD_AS_ELECTRON_APP || BUILD_AS_OSX_APP || BUILD_AS_LOCAL_SERVER || BUILD_AS_WX_WIDGETS_APP )
#if( __APPLE__ )
    const char *show_msg = "Show in Finder...";
#else
    const char *show_msg = "Show in Explorer...";
#endif
    m_openSelectedDir = linelayout4->addWidget( std::make_unique<WPushButton>( show_msg ), 0, linelayout4->columnCount(), AlignmentFlag::Right );
    m_openSelectedDir->setToolTip( "Opens the directory containing the file in your operating systems file explorer." );
    m_openSelectedDir->clicked().connect( this, &SpecFileQueryWidget::openSelectedFilesParentDir );
    m_openSelectedDir->disable();
#endif

    layout->addWidget( std::move(line4_owner), 4, 0 );
  }
  
  const string init_js_call = "Wt.WT.FileQueryInit('" + m_conditions->id() + "','" + id() + "', " + addfilters
                              + ", " + WWebWidget::jsStringLiteral( PhysicalUnitsLocalized::timeUnitsRegex() ) + ");";
  
  doJavaScript( init_js_call );
  
#if( !BUILD_AS_OSX_APP && !BUILD_AS_ELECTRON_APP )
  if( defpath.size() )
  {
    //TODO: Should do this basePathChanged in a non-gui thread.  Not sure if all
    //  the protections against a non-null database is set up, or if there could
    //  maybe be a race condition, so not niavely doing now.
    //  The reason fo rthis is if there is a persisted database, it can take a
    //  few seconds on the main GUI thread to do the initial sanity query.
    m_baseLocation->setPath( defpath ); //calls basePathChanged()
  }
#endif
}//void init()


std::string SpecFileQueryWidget::prepareEventXmlFilters()
{
  //An example to check on unique values in event XMLs:
  //grep -o "<urgency>.*</urgency>" ~/Desktop/spectra/Data/ExportScriptDownloaded/TE-18-*/*.xml | cut -d '>' -f2 | cut -d '<' -f1 > tmp.txt
  //sort < tmp.txt | uniq
  //
  //To recursively remove a file type from set of directories:
  //  find . -iname '*.kml' -exec rm {} \;
  //To list all file extensions recursively in a directory
  //  find . -type f | perl -ne 'print $1 if m/\.([^.\/]+)$/' | sort -u
  //To find the largest directories in the current directory
  //  du -a . | sort -n -r | head -n 20
  //To unzip all zip files in current directory, and recursively in each subdirectory
  //  find . -iname '*.zip' -exec sh -c 'unzip -d "${1%.*}" "$1"' _ {} \;
  
  
  vector<string> jsonfilenames;
  const string default_file = SpecUtils::append_path( InterSpec::staticDataDirectory(), "file_query_event_xml_fields.json" );
  
#if( BUILD_AS_ELECTRON_APP || IOS || ANDROID || BUILD_AS_OSX_APP || (BUILD_AS_LOCAL_SERVER && (defined(WIN32) || defined(__APPLE__)) ) )
  try
  {
    //writableDataDirectory or make_canonical_path may throw
    const string user_file = SpecUtils::append_path( InterSpec::writableDataDirectory(), "file_query_event_xml_fields.json" );
    string user_file_cpy = user_file;
    string default_file_cpy = default_file;
  #if( SpecUtils_NO_BOOST_LIB || BOOST_VERSION >= 104500 )
    SpecUtils::make_canonical_path( user_file_cpy );
    SpecUtils::make_canonical_path( default_file_cpy );
  #endif
    if( SpecUtils::is_file(user_file) && (user_file_cpy!=default_file_cpy) )
      jsonfilenames.push_back( user_file );
  }catch( std::exception & )
  {
    
  }
#endif
  
  if( jsonfilenames.empty() && SpecUtils::is_file(default_file) )
    jsonfilenames.push_back( default_file );
  
  for( const string jsonfilename : jsonfilenames )
  {
#ifdef _WIN32
    const std::wstring wjsonfilename = SpecUtils::convert_from_utf8_to_utf16(jsonfilename);
    ifstream inputjsonfile( wjsonfilename.c_str() );
#else
    ifstream inputjsonfile( jsonfilename.c_str() );
#endif
  
    if( !inputjsonfile.is_open() )
    {
      if( !jsonfilename.empty() && !SpecUtils::icontains(jsonfilename,"ouo") )
        passMessage( "Unable to open JSON file '" + jsonfilename + "' defining fields to search in Event XML.",
                   WarningWidget::WarningMsgHigh );
      continue;
    }//if( couldnt open file )
  
    const istream::pos_type orig_pos = inputjsonfile.tellg();
    inputjsonfile.seekg( 0, ios::end );
    const istream::pos_type eof_pos = inputjsonfile.tellg();
    inputjsonfile.seekg( orig_pos, ios::beg );
    const size_t filelen = 0 + eof_pos - orig_pos;
  
    if( filelen < 2 )
    {
      passMessage( "JSON file '" + jsonfilename + "' defining fields to search in Event XML is empty.",
                  WarningWidget::WarningMsgHigh );
      continue;
    }
  
    if( filelen > 256*1024 )
    {
      passMessage( "JSON file '" + jsonfilename + "' defining fields to search in Event XML is larger than allowed 256 kb - not using.",
                  WarningWidget::WarningMsgHigh );
      continue;
    }
  
    string jsonsourcestr( filelen, ' ' );
    inputjsonfile.read( &jsonsourcestr[0], filelen );
  
    //Allow a comment section at the beggining of the file, e.g., /*....*/
    SpecUtils::trim( jsonsourcestr );
    if( jsonsourcestr.size() > 4 && jsonsourcestr[0]=='/' && jsonsourcestr[1]=='*' )
    {
      auto pos = jsonsourcestr.find("*/");
      if( pos != string::npos )
        jsonsourcestr = jsonsourcestr.substr(pos+2);
    }
  
    std::vector<EventXmlFilterInfo> these_filters;
    try
    {
      these_filters = EventXmlFilterInfo::parseJsonString( jsonsourcestr );
    }catch( std::exception &e )
    {
      passMessage( Wt::Utils::htmlEncode( string(e.what()) ), WarningWidget::WarningMsgHigh );
      continue;
    }
  

    for( const auto &et : these_filters )
    {
      //Lets filter out duplicates.
      bool hasfilter = false;
      for( const auto &f : m_eventXmlFilters )
      {
        if( f.m_xpath==et.m_xpath && f.m_label==et.m_label
           && f.m_base_node_test==et.m_base_node_test && f.m_type==et.m_type )
          hasfilter = true;
      }
      if( hasfilter )
        continue;
      
      m_eventXmlFilters.push_back( et );
    }//for( const auto &et : these_filters )
  }//for( const string jsonfilename : jsonfilenames )
  
  return eventXmlFiltersToJson( m_eventXmlFilters );
}//std::string prepareEventXmlFilters()


std::string SpecFileQueryWidget::eventXmlFiltersToJson( const std::vector<EventXmlFilterInfo> &filters )
{
  // The query builder puts the label, placeholder, and options into its HTML as they are.
  const auto to_html = []( const string &text ) -> Json::Value {
    string html = Wt::Utils::htmlEncode( text );
    SpecUtils::ireplace_all( html, "\"", "&quot;" );
    return Json::Value( WString::fromUTF8(html) );
  };//to_html
  
  Json::Array answer;
  for( size_t i = 0; i < filters.size(); ++i )
  {
    const EventXmlFilterInfo &et = filters[i];
    
    Json::Object filter;
    
    // The id is also put into the HTML, but is then compared to what the browser made of it, so it can not have any
    //  special characters.  The field is what identifies the filter in the JSON of the query, see `add_logic(...)`.
    filter["id"] = Json::Value( WString("EventXml{1}").arg( static_cast<int>(i) ) );
    filter["field"] = Json::Value( WString::fromUTF8(et.m_label) );
    filter["label"] = to_html( et.m_label );
    filter["type"] = Json::Value( "string" );
    
    switch( et.m_type )
    {
      case EventXmlFilterInfo::InputType::Select:
      {
        Json::Array values;
        for( const string &option : et.m_discreet_options )
          values.push_back( to_html(option) );
        filter["input"] = Json::Value( "select" );
        filter["values"] = Json::Value( std::move(values) );
        break;
      }//case EventXmlFilterInfo::InputType::Select:
        
      case EventXmlFilterInfo::InputType::Text:
        if( !et.m_placeholder.empty() )
          filter["placeholder"] = to_html( et.m_placeholder );
        filter["size"] = Json::Value( 65 );
        break;
        
      case EventXmlFilterInfo::InputType::Date:
        // We could use {type: 'date', validation: {format:'YYYY/MM/DD'}}, but this would require using moment.js, but
        //  since this is the only place that uses that library, we'll just do the validation on the server-side.
        filter["placeholder"] = Json::Value( "YYYY/MM/DD HH:mm:ss" );
        break;
    }//switch( et.m_type )
    
    Json::Array operators;
    for( const string &op : et.m_operators )
      operators.push_back( Json::Value( WString::fromUTF8(op) ) );
    filter["operators"] = Json::Value( std::move(operators) );
    
    answer.push_back( Json::Value( std::move(filter) ) );
  }//for( size_t i = 0; i < filters.size(); ++i )
  
  return Json::serialize( answer );
}//std::string eventXmlFiltersToJson(...)


void SpecFileQueryWidget::setResultsStale()
{
  m_stopUpdate->store( true );
  
  if( m_resultview->selectedIndexes().size() )
    m_resultview->setSelectedIndexes( WModelIndexSet() );
  
  if( m_resultmodel->rowCount() )
    m_resultmodel->setResult( std::shared_ptr< vector< vector<string> > >() );
  m_resultmodel->setbasePath( "" );

  m_resultview->disable();
  m_csv->disable();
  
  m_optionsBtn->enable();
  m_optionsMenu->enable();

#if( BUILD_AS_ELECTRON_APP || BUILD_AS_OSX_APP || BUILD_AS_LOCAL_SERVER || BUILD_AS_WX_WIDGETS_APP )
  if( m_openSelectedDir )
    m_openSelectedDir->disable();
#endif

  if( m_loadSelectedFile )
    m_loadSelectedFile->disable();
  
  //Validate logic, and give hint if something wrong, or else
  bool queryvalid = true;
  bool queryEmpty = false;
  string errormsg;
  try
  {
    const SpecFileQuery::SpecLogicTest test = queryFromJson( m_queryJson, m_eventXmlFilters );
    queryEmpty = test.summary().empty();
  }catch( std::exception &e )
  {
    errormsg = e.what();
    queryvalid = false;
  }

  if( queryvalid )
  {
    m_numberResults->removeStyleClass( "SpecFileQueryErrorTxt" );
    m_update->enable();
    if( queryEmpty )
      m_numberResults->setText( "No filter conditions - will match all files" );
    else
      m_numberResults->setText( "Tap Update to refresh results" );
  }else
  {
    m_numberResults->setText( errormsg );
    m_numberResults->addStyleClass( "SpecFileQueryErrorTxt" );
  }
}//void setResultsStale()



void SpecFileQueryWidget::doCacheChanged()
{
  const std::string basepath = baseDirectory();
  
  auto map_iter = m_path_caches.find( basepath );
  if( map_iter != end(m_path_caches) )
  {
    const bool docache = m_cacheParseResults->isChecked();
    
    m_persistCacheResults->setUnChecked();
    m_persistCacheResults->setDisabled( !docache );
    
    std::shared_ptr<SpecFileQueryDbCache> database = map_iter->second;
    if( database && (database->caching_enabled()==docache) )
      return;//probably shouldnt ever happen, but whatever.
    
    m_path_caches.erase(map_iter);
    if( !docache )
      database->stop_caching();
  }//if( map_iter != end(m_path_caches) )
  
  basePathChanged();
}//void doCacheChanged()


void SpecFileQueryWidget::doPersistCacheChanged()
{
  const bool persist = m_persistCacheResults->isChecked();
  const std::string basepath = baseDirectory();
  auto map_iter = m_path_caches.find( basepath );
  if( (map_iter != end(m_path_caches)) && map_iter->second )
  {
    try
    {
      map_iter->second->set_persist( persist );
    }catch( std::exception &e )
    {
      passMessage( e.what(), WarningWidget::WarningMsgHigh );
      m_cacheParseResults->setChecked( false );
      m_persistCacheResults->setChecked( false );
      m_persistCacheResults->disable();
    }
  }//if( we can find the correct cache )
}//void doPersistCacheChanged();


#if( BUILD_AS_ELECTRON_APP )
void SpecFileQueryWidget::newElectronPathSelected( std::string path )
{
  basePathChanged();
}
#elif( BUILD_AS_OSX_APP )
void SpecFileQueryWidget::newMacOsPathSelected( std::string path )
{
  basePathChanged();
}//void newMacOsPathSelected()
#endif


void SpecFileQueryWidget::basePathChanged()
{
  setResultsStale();
  
  m_numberFiles->setText( "" );
  m_numberResults->setText( "" );
  m_update->enable();


  // Save the options even if there is not a valid path, so they will be remembered
  const bool recursive = m_recursive->isChecked();
  const bool docache = m_cacheParseResults->isChecked();
  const bool filter = m_filterByExtension->isChecked();
  
  // A number that is typed in, is not limited to the range of the field
  const int maxsize = std::clamp( m_maxFileSize->value(), 0, sm_max_file_size_mb );
  if( maxsize != m_maxFileSize->value() )
    m_maxFileSize->setValue( maxsize );
  
  int prevmaxsize = 32;
  bool prevrecursive = true, prevfilter = true, prevcache = true;
  try
  {
    prevmaxsize = UserPreferences::preferenceValue<int>( "SpecFileQueryMaxSize", m_viewer );
    prevcache = UserPreferences::preferenceValue<bool>( "SpecFileQueryCacheParse", m_viewer );
    prevfilter = UserPreferences::preferenceValue<bool>( "SpecFileQueryFilter", m_viewer );
    prevrecursive = UserPreferences::preferenceValue<bool>( "SpecFileQueryRecursive", m_viewer );
  }catch(...)
  {
#if( PERFORM_DEVELOPER_CHECKS )
    log_developer_error( __func__, "Unexpected error grabbing prefefence value" );
#endif
  }
  
  try
  {
    if( prevrecursive != recursive )
      UserPreferences::setPreferenceValue( "SpecFileQueryRecursive", recursive, m_viewer );
    if( prevcache != docache )
      UserPreferences::setPreferenceValue( "SpecFileQueryCacheParse", docache, m_viewer );
    if( prevfilter != filter )
      UserPreferences::setPreferenceValue( "SpecFileQueryFilter", filter, m_viewer );
    if( maxsize != prevmaxsize )
      UserPreferences::setPreferenceValue( "SpecFileQueryMaxSize", maxsize, m_viewer );
  }catch( ... )
  {
#if( PERFORM_DEVELOPER_CHECKS )
    log_developer_error( __func__, "Unexpected error setting prefefence value" );
#endif
  }
  
  const std::string basepath = baseDirectory();

  if( basepath.empty() || !SpecUtils::is_directory( basepath ) )
  {
    m_numberResults->setText( "Not a valid base directory" );
    m_baseLocation->addStyleClass( "SpecFileQueryErrorTxt" );
    m_update->disable();
    return;
  }
  
#if( !BUILD_AS_OSX_APP && !BUILD_AS_ELECTRON_APP )
  try
  {
    if( UserPreferences::preferenceValue<string>( "SpecFileQueryPath", m_viewer ) != basepath )
      UserPreferences::setPreferenceValue( "SpecFileQueryPath", basepath, m_viewer );
  }catch( ... )
  {
#if( PERFORM_DEVELOPER_CHECKS )
    log_developer_error( __func__, "Unexpected error setting prefefence value" );
#endif
  }
#endif
  
#if( !BUILD_AS_OSX_APP  && !BUILD_AS_ELECTRON_APP )
  m_baseLocation->removeStyleClass( "SpecFileQueryErrorTxt" );
#endif
  
  for( auto &i : m_path_caches )
  {
    if( i.second )
      i.second->stop_caching();
  }
  
  const bool cache_in_db = m_cacheParseResults->isChecked();
  
  std::shared_ptr<SpecFileQueryDbCache> database;
  auto map_iter = m_path_caches.find( basepath );
  if( map_iter != end(m_path_caches) )
    database = map_iter->second;
  if( !database )
    database = m_path_caches[basepath] = make_shared<SpecFileQueryDbCache>( cache_in_db, basepath, m_eventXmlFilters );
  
  if( cache_in_db )
  {
    database->allow_start_caching();
    m_persistCacheResults->enable();
    m_persistCacheResults->setChecked( database->is_persistand() );
  }else
  {
    m_persistCacheResults->disable();
    m_persistCacheResults->setChecked( false );
  }
  
  WServer *server = WServer::instance();  //can this ever be NULL?
  if( server )
  {
    m_numberFiles->setText( "Updating # of files" );
    const size_t maxsize_bytes = max_file_size_bytes( maxsize );
    boost::asio::post( server->ioService(), [basepath, recursive, filter, maxsize_bytes,
        queryWidget = this, sessionId = wApp->sessionId(), widgetDeleted = m_widgetDeleted,
        database](){
      SpecFileQueryWidget::updateNumberFiles( basepath, recursive, filter, maxsize_bytes,
          queryWidget, sessionId, widgetDeleted, database );
    } );
  }else
  {
    cerr << "SpecFileQueryWidget::basePathChanged()\n\tWarning: couldnt get WServer to post to - not good" << endl << endl;
  }//if( server ) / else
}//void basePathChanged()



void SpecFileQueryWidget::updateNumberFiles( const string srcdir,
  const bool recursive, const bool extfilter,
  const size_t maxsize,
  SpecFileQueryWidget *querywidget,
  const std::string sessionid,
  std::shared_ptr< std::atomic<bool> > widgetdeleted,
  std::shared_ptr<SpecFileQueryDbCache> database )
{
  vector<string> files;

  SpecUtils::file_match_function_t filterfcn = extfilter ? &maybe_spec_file : &file_smaller_than;

  try
  {

#if( USE_DIRECTORY_ITERATOR_METHOD )
    double updatetime = SpecUtils::get_wall_time();
    const bool docache = (database && database->caching_enabled());

    size_t nfiles = 0;
#ifdef _WIN32
    const wstring wsrcdir = SpecUtils::convert_from_utf8_to_utf16( srcdir );
#if BOOST_VERSION >= 108400 && BOOST_FILESYSTEM_VERSION >= 3
    boost::filesystem::recursive_directory_iterator diriter( wsrcdir, boost::filesystem::directory_options::follow_directory_symlink );
#else
    boost::filesystem::recursive_directory_iterator diriter( wsrcdir, boost::filesystem::symlink_option::recurse );
#endif
#else
#if BOOST_VERSION >= 108400 && BOOST_FILESYSTEM_VERSION >= 3
    boost::filesystem::recursive_directory_iterator diriter( srcdir, boost::filesystem::directory_options::follow_directory_symlink );
#else
    boost::filesystem::recursive_directory_iterator diriter( srcdir, boost::filesystem::symlink_option::recurse );
#endif
#endif
    const boost::filesystem::recursive_directory_iterator dirend;

    while( diriter != dirend )
    {
      if( *widgetdeleted )
        return;

#ifdef _WIN32
      const wstring wfilename = diriter->path().string<std::wstring>();
      const string filename = SpecUtils::convert_from_utf16_to_utf8( wfilename );
#else
      string filename = diriter->path().string<std::string>();
#endif

      const bool is_dir = boost::filesystem::is_directory( diriter.status() ); //folows symlinks to see if target of symlink is a directory
      bool is_file = (diriter.status().type() == boost::filesystem::file_type::regular_file);  //folows symlinks

      if( !recursive && is_dir )
      {
        is_file = false; //JIC
#if BOOST_VERSION >= 108400 && BOOST_FILESYSTEM_VERSION >= 3
        diriter.disable_recursion_pending();
#else
        diriter.no_push();  //Dont recurse down into directories if we arent doing a recursive search
#endif
      }

      bool is_simlink_dir = false;
      if( is_dir && recursive )
      {
        //If this is a directory, check if we are actually on a symlink to a
        //  directory, because if so, we need to check for cyclical links.
        boost::system::error_code symec;
        const auto symstat = boost::filesystem::symlink_status( diriter->path(), symec );
        is_simlink_dir = (!symec && (symstat.type() == boost::filesystem::file_type::symlink_file));
      }

      if( is_simlink_dir )
      {
        auto resvedpath = boost::filesystem::read_symlink( diriter->path() );
        if( resvedpath.is_relative() )
          resvedpath = diriter->path().parent_path() / resvedpath;
        resvedpath = boost::filesystem::canonical( resvedpath );
        auto pcanon = boost::filesystem::canonical( diriter->path().parent_path() );
        if( SpecUtils::starts_with( pcanon.string<string>(), resvedpath.string<string>().c_str() ) )
        {
#if BOOST_VERSION >= 108400 && BOOST_FILESYSTEM_VERSION >= 3
          diriter.disable_recursion_pending();
#else
          diriter.no_push();  //Dont recurse down into directories
#endif
        }
      }//if( is_simlink_dir && recursive )


      if( is_file && filterfcn( filename, (void *)&maxsize ) )
      {
        if( docache && (files.size() < 100000) )
          files.push_back( filename );

        ++nfiles;
        if( (nfiles % 500) == 0 )
        {
          const double nowtime = SpecUtils::get_wall_time();
          if( (nowtime - updatetime) > 1.0 )
          {
            updatetime = nowtime;
            if( !(*widgetdeleted) )
              WServer::instance()->post( sessionid, [nfiles, srcdir, recursive, extfilter, querywidget, widgetdeleted](){
                SpecFileQueryWidget::updateNumberFilesInGui( nfiles, false, srcdir, recursive, extfilter, querywidget, widgetdeleted );
              } );
            else
              return;
          }
        }//if( (nfiles % 500) == 0 )
      }//if( this is a potential file we should check on )

      boost::system::error_code ec;
      diriter.increment( ec );
      while( ec && (diriter != dirend) )
      {
        std::cerr << "Error While Accessing : " << diriter->path().string() << " :: " << ec.message() << '\n';
        diriter.increment( ec );
      }
    }//while( diriter != dirend )

    if( !(*widgetdeleted) )
      WServer::instance()->post( sessionid, [nfiles, srcdir, recursive, extfilter, querywidget, widgetdeleted](){
        SpecFileQueryWidget::updateNumberFilesInGui( nfiles, true, srcdir, recursive, extfilter, querywidget, widgetdeleted );
      } );
#else
    if( recursive )
      files = SpecUtils::recursive_ls( srcdir, filterfcn, (void *)&maxsize );
    else
      files = SpecUtils::ls_files_in_directory( srcdir, filterfcn, (void *)&maxsize );

    const size_t nfiles = files.size();

    if( !(*widgetdeleted) )
      WServer::instance()->post( sessionid, [nfiles, srcdir, recursive, extfilter, querywidget, widgetdeleted](){
        SpecFileQueryWidget::updateNumberFilesInGui( nfiles, true, srcdir, recursive, extfilter, querywidget, widgetdeleted );
      } );

#endif
  } catch( std::exception &e )
  {
    std::cerr << "Error in updateNumberFiles; unexpected exception: " << e.what() << std::endl;

    if( !(*widgetdeleted) )
      WServer::instance()->post( sessionid, [srcdir, recursive, extfilter, querywidget, widgetdeleted](){
        SpecFileQueryWidget::updateNumberFilesInGui( 0, true, srcdir, recursive, extfilter, querywidget, widgetdeleted );
      } );
    return;
  }

  if( database && database->caching_enabled() )
    database->cache_results( std::move(files) );
}//updateNumberFiles


std::string SpecFileQueryWidget::baseDirectory()
{
  return m_baseLocation->path();
}//std::string baseDirectory()


void SpecFileQueryWidget::updateNumberFilesInGui( const size_t nfiles,
                            const bool completed,
                            const std::string srcdir,
                            const bool recursive,
                            const bool extfilter,
                            SpecFileQueryWidget *querywidget,
                            std::shared_ptr< std::atomic<bool> > widgetdeleted )
{
  //We should be operating in our main WApplication thread here
  assert( wApp );  //lets double check that.
  
  if( (*widgetdeleted) )
    return;
  
  const string newdir = querywidget->baseDirectory();
  
  //Check if the user has changed pre-filter chriteria since this search was
  //  launched, and if so dont update the GUI (another search has been launched
  //  and will update things)
  if( newdir != srcdir
      || newdir.empty()
      || recursive != querywidget->m_recursive->isChecked()
      || extfilter != querywidget->m_filterByExtension->isChecked() )
      return;
  
#if( USE_DIRECTORY_ITERATOR_METHOD )
  if( completed )
  {
    querywidget->m_numberFiles->setText( (to_string(nfiles) + " initial files").c_str() );
  }else
  {
    string msg = to_string(nfiles) + "+ files...";
    querywidget->m_numberFiles->setText( msg.c_str() );
  }
#else
  const string nfilesstr = (nfiles<99000 ? to_string(nfiles) : string(">100k"));
  querywidget->m_numberFiles->setText( (nfilesstr + " initial files").c_str() );
#endif //USE_DIRECTORY_ITERATOR_METHOD
  
  wApp->triggerUpdate();
}//updateNumberFilesInGui(...)


void SpecFileQueryWidget::setResultFieldVisibility( const SpecFileQuery::FileDataField field, const bool visible )
{
  m_resultview->setColumnHidden( field, visible );
}//void setResultFieldVisibility(...)


void SpecFileQueryWidget::queryChangedCallback( const std::string &queryJson )
{
  //should have been checked client side that the query has actually changed,
  //  so we'll skip doing that here.
  m_queryJson = queryJson;
  
  setResultsStale();
}//void queryChangedCallback( const std::string &queryJson );


SpecFileQuery::SpecLogicTest SpecFileQueryWidget::queryFromJson( const std::string &queryJson,
                const std::vector<EventXmlFilterInfo> &eventXml )
{
  SpecFileQuery::SpecLogicTest test;

  // An empty query (no conditions) is valid - it matches all files.
  // m_queryJson is empty on initial widget construction; the JS layer sends the
  // literal string "empty" if QueryBuilder ever returns an empty object (in
  // practice unreachable, but handled defensively).
  if( queryJson.empty() || SpecUtils::istarts_with(queryJson, "empty") )
    return test;

  try
  {
    Json::Object q;
    Wt::Json::parse( queryJson, q );

    const Json::Value &baseCond = q.get( "condition" );
    const Json::Array &baseRules = q.get( "rules" );

    // No rules => match all files (return default-constructed empty test).
    // QueryBuilder marks an empty rule set as valid:false, so this check must
    // come before the valid:false check below.
    if( baseRules == Json::Array::Empty )
      return test;

    const Json::Value &valid = q.get("valid");

    if( valid.isNull() )
      throw std::runtime_error( "Query logic is not formated as expected." );

    if( !valid )
      throw std::runtime_error( "Query is currently not valid, please fix errors." );

    if( baseCond.isNull() ) //shouldnt happen when rules are present
      throw std::runtime_error( "Error converting query to search logic: condition not available" );

    add_logic( test, baseCond, baseRules, eventXml );

    test.isvalid();  //throws exception giving description of issue
  }catch( Wt::Json::ParseError &e )
  {
    throw runtime_error( "Error parsing JSON from user interface: " + string(e.what()) );
  }catch( std::runtime_error & )
  {
    throw;
  }//try /catch

  return test;
}//SpecFileQuery::SpecLogicTest SpecFileQueryWidget::queryFromJson( const std::string &json )


void SpecFileQueryWidget::searchRequestedCallback( const std::string &queryJson )
{
  //cout << "Got query string: " << queryJson << endl;
  m_queryJson = queryJson;
  
  try
  {
    SpecFileQuery::SpecLogicTest test = queryFromJson( queryJson, m_eventXmlFilters );
    
    //cout << "Translated JSON to: " << test.summary() << endl;
    
    const std::string basepath = baseDirectory();
    const bool recursive = m_recursive->isChecked();
    const bool filter = m_filterByExtension->isChecked();
    const size_t maxsize = max_file_size_bytes( m_maxFileSize->value() );
    const bool filterUnique = m_filterUnique->isChecked();
    
    m_cancelUpdate->show();
    m_update->hide();
#if( BUILD_AS_ELECTRON_APP )
#else
    m_baseLocation->disable();
#endif
    m_conditions->disable();
    
    //ToDo: need to make it so you cant modify any of the QUeryBuilder widgets until the search is ended.  Maybe something like:
    //var rule = $('#builder').queryBuilder('getRules', { get_flags: true });
    // Then set 'readonly' flag to true
    //$('#builder').queryBuilder('setRules', rule);
    //  but for right now we'll just take the heavyhanded approach and manually siable all the widget.
    doJavaScript( "document.getElementById('" + m_conditions->id() + "').querySelectorAll('select, input, button, .btn').forEach(function(e){e.disabled=true;e.classList.add('Wt-disabled');});" );
    
    m_csv->disable();
    m_optionsBtn->disable();
    m_optionsMenu->disable();
    m_resultview->disable();
    m_numberResults->setText( "Updating results" );
    if( m_resultmodel->rowCount() )
      m_resultmodel->setResult( nullptr );
    m_resultmodel->setbasePath( basepath );

    unsigned long options = 0x0;
    if( recursive )
      options |= SearchRecursive;
    if( filter )
      options |= FilterByFilename;
    if( filterUnique )
      options |= FilterDuplicates;
    
    std::shared_ptr<SpecFileQueryDbCache> database;
    auto map_iter = m_path_caches.find( basepath );
    if( map_iter != end(m_path_caches) )
      database = map_iter->second;
    
    if( !database )
      database = std::make_shared<SpecFileQueryDbCache>( false, basepath, m_eventXmlFilters );
    
    m_stopUpdate->store( false );
    boost::asio::post( WServer::instance()->ioService(),
        [this, basepath, options, maxsize, test, sessionId = wApp->sessionId(),
         database, stopUpdate = m_stopUpdate, widgetDeleted = m_widgetDeleted](){
          doSearch( basepath, options, maxsize, test, sessionId, database, stopUpdate, widgetDeleted );
        } );
  }catch( std::runtime_error &e )
  {
    passMessage( "Current query is invalid: " + string(e.what()), WarningWidget::WarningMsgHigh );
  }//try /catch
}//void searchRequestedCallback( std::string queryJson )


void SpecFileQueryWidget::finishUpdate( std::shared_ptr< std::vector< std::vector<std::string> > > result,
                                        const std::string description,
                                        const double clock_seconds,
                                        const size_t num_not_checked,
                                        const bool wasCanceled,
                                        std::shared_ptr< std::atomic<bool> > widgetDeleted )
{
  if( widgetDeleted->load() )
    return;
  
  m_cancelUpdate->hide();
  m_update->show();
#if( BUILD_AS_ELECTRON_APP )
#else
  m_baseLocation->enable();
#endif
  m_conditions->enable();
  m_resultview->enable();
  m_csv->enable();
  m_optionsBtn->enable();
  m_optionsMenu->enable();
  doJavaScript( "document.getElementById('" + m_conditions->id() + "').querySelectorAll('select, input, button, .btn').forEach(function(e){e.disabled=false;e.classList.remove('Wt-disabled');});" );
  
  if( wasCanceled )
  {
    m_csv->disable();
    setResultsStale();
    if( !m_numberResults->hasStyleClass( "SpecFileQueryErrorTxt" ) )  //dont hide what is wrong with the query
      m_numberResults->setText( "Search Canceled" );
    wApp->triggerUpdate();
    return;
  }
  
  m_resultmodel->setHeaderData( 0, Orientation::Horizontal, Wt::cpp17::any(WString(description)), Wt::ItemDataRole::User );
  //m_resultmodel->setResult( result );
  m_resultmodel->appendResults( result );
  
  const string timestr = PhysicalUnits::printToBestTimeUnits( clock_seconds, 1, 1.0 );

  const int numRows = m_resultmodel->rowCount();
  if( num_not_checked )
    m_numberResults->setText( WString::tr("sfqw-files-not-checked").arg( numRows ).arg( std::to_string(num_not_checked) ).arg( timestr ) );
  else
    m_numberResults->setText( std::to_string(numRows) + " matching files. Took " + timestr + "." );
  
  wApp->triggerUpdate();
}//finishUpdate(...)


void SpecFileQueryWidget::cancelUpdate()
{
  m_stopUpdate->store( true );
  setResultsStale();
}//cancelUpdate(...)


void SpecFileQueryWidget::updateSearchStatus( const size_t nfilestotal,
                                              const size_t nfileschecked,
                                              const std::string specialmsg,
                                              std::shared_ptr< std::vector< std::vector<std::string> > > results,
                                              std::shared_ptr< std::atomic<bool> > widgetDeleted )
{
  if( widgetDeleted->load() )
    return;
  
  if( results && results->size() )
    m_resultmodel->appendResults( results );
  
  const int nfilesaccepted = m_resultmodel->rowCount();
  
  char buffer[256];
  if( nfilestotal == 0 )
  {
    snprintf( buffer, sizeof(buffer), "Checked %i files with %i passing%s",
             static_cast<int>(nfileschecked), nfilesaccepted, specialmsg.c_str() );
  }else
  {
    snprintf( buffer, sizeof(buffer), "%i of %i checked with %i passing%s",
              static_cast<int>(nfileschecked), static_cast<int>(nfilestotal),
              nfilesaccepted, specialmsg.c_str() );
  }
  m_numberResults->setText( buffer );
  
  
  wApp->triggerUpdate();
}//void updateSearchStatus(...)



void testfile( const string &filename, vector<string> &result,
               const SpecFileQuery::SpecLogicTest &query,
               HaveSeenUuid &uniquecheck,
               std::atomic<size_t> &num_not_checked,
               std::shared_ptr< SpecFileQueryDbCache > database,
               const string &base_search_dir )
{
  try
  {
    result.clear();
    
    std::unique_ptr<SpecFileInfoToQuery> db_test_info = database->spec_file_info( filename );
    
    if( !db_test_info || !db_test_info->is_spectrum_file /*&& !db_test_info.is_event_xml_file*/ )
      return;
    
    bool testresult = false;
    try
    {
      testresult = query.test( *db_test_info );
    }catch( std::exception & )
    {
      // The query is valid, so this is from boost giving up on a regular expression
      ++num_not_checked;
      throw;
    }
    
    // (a duplicate can have another filename, so only the ones that pass the query count)
    if( testresult && !uniquecheck.have_seen( db_test_info->uuid ) )
      result = get_result_fields( *db_test_info, base_search_dir, database->xml_filters() );
  }catch( ... )
  {
    cerr << "Caught exception testing file: " << filename << endl;
  }
}//testfile



void SpecFileQueryWidget::doSearch( const std::string basedir,
                                    unsigned long options,
                                    const size_t maxsize,
                                    const SpecFileQuery::SpecLogicTest query,
                                    const std::string sessionid,
                                    std::shared_ptr< SpecFileQueryDbCache > database,
                                    std::shared_ptr< std::atomic<bool> > stopUpdate,
                                    std::shared_ptr< std::atomic<bool> > widgetDeleted )
{
  std::shared_ptr< vector<vector<string> > > result;
 
  const bool recursive = (options & SearchRecursive);
  const bool extfilter = (options & FilterByFilename);
  const bool filterUnique = (options & FilterDuplicates);
  
  const double starttime = SpecUtils::get_wall_time();
  const double startcpu = SpecUtils::get_cpu_time();
  
  stringstream description;
  const chrono::system_clock::time_point utctime = chrono::system_clock::now();
  
  if( wApp )
  {
    const chrono::system_clock::time_point localtime = utctime + wApp->environment().timeZoneOffset();
    
    description << "Search performed at " << SpecUtils::to_extended_iso_string(std::chrono::time_point_cast<std::chrono::microseconds>(localtime) )
    << " local (" << SpecUtils::to_extended_iso_string(std::chrono::time_point_cast<std::chrono::microseconds>(utctime) )
    << " UTC)\r\n";
  }else
  {
    description << "Search performed at " << SpecUtils::to_extended_iso_string(std::chrono::time_point_cast<std::chrono::microseconds>(utctime) )
    << " UTC\r\n";
  }
  
  
  if( recursive )
    output_csv_field( description, "Recursive search of \"" + basedir + "\"" );
  else
    output_csv_field( description, "Non-recursive search of \"" + basedir + "\"" );
  description << "\r\n";
  
  if( extfilter )
    description << "Candidate files pre-filtered based on file extension and other niave properties to exclude common non-spectrum files\r\n";
  if( maxsize != std::numeric_limits<size_t>::max() )
    description << "Candidate files pre-filtered to have a size under " << (maxsize/1024/1024) << " MB\r\n";
  if( filterUnique )
    description << "Only considered unique spectrum files.\r\n";
  output_csv_field( description, "Search Query: " + query.summary() );
  description << "\r\n\r\n";
  
  HaveSeenUuid uniqueCheck( filterUnique );
  std::atomic<size_t> num_not_checked( 0 );
  
  //If we are currently caching files to the database, we should stop that
  //  so we dont end up stepping on eachothers toes when parsing the same file
  //  twice (which happens when the search catches up to the caching).
  if( database )
    database->stop_caching();
  
  size_t num_files_pass = 0;
  
  try
  {
    if( stopUpdate->load() )
      throw std::runtime_error( "" );
    
    result = std::make_shared< vector<vector<string> > >();
    
    
    typedef vector<string>(*ls_fcn_t)( const string &, SpecUtils::file_match_function_t, void * );
    SpecUtils::file_match_function_t filterfcn = extfilter ? &maybe_spec_file : &file_smaller_than;
    
    
#if( USE_DIRECTORY_ITERATOR_METHOD )
    if( stopUpdate->load() )
      throw std::runtime_error( "" );
    
    WServer::instance()->post( sessionid, [this, result, widgetDeleted](){
      updateSearchStatus( 0, 0, "", result, widgetDeleted );
    } );
#else
    ls_fcn_t lsfcn = &SpecUtils::recursive_ls;
    if( !recursive )
      lsfcn = &SpecUtils::ls_files_in_directory;
    
    const vector<string> files = lsfcn( basedir, filterfcn, (void *)&maxsize );
    const int nfiles = static_cast<int>( files.size() );
    
    description << "There were " << nfiles << " candidate files after pre-filtering\r\n";
    
    if( stopUpdate->load() )
      throw std::runtime_error( "" );
    
    WServer::instance()->post( sessionid, [this, nfiles, result, widgetDeleted](){
      updateSearchStatus( nfiles, 0, "", result, widgetDeleted );
    } );
#endif //USE_DIRECTORY_ITERATOR_METHOD
    
    int nupdates_sent = 0;
    double lastupdate = SpecUtils::get_wall_time();
    
    //We could choose something like 100 for nfile_at_a_time with the only
    //  downsides being N42 files would parse any faster due to not enough
    //  threads being available, and also the fact that when parsing multiple
    //  file, hard drive bandwidth is probably the main limiting factor.
    //
    // Note: the penalty of multiple seeks is ridiculous on spinning drives
    //  so I think the better solution would be to have SpecFileInfoToQuery::fill_info_from_file
    //  read files into a std::stringstream (in memory), and then try to parse from there.  This
    //  would really reduce the number of accesses, and speed things up.
    const int nfile_at_a_time = SpecUtilsAsync::num_physical_cpu_cores();
    
#if( USE_DIRECTORY_ITERATOR_METHOD )
    std::mutex result_mutex; //before `pool`, whose destructor waits for the jobs that use it (e.g., if canceled)
#endif
    SpecUtilsAsync::ThreadPool pool;
    
#if( USE_DIRECTORY_ITERATOR_METHOD )
    size_t ncheckssubmitted = 0;
    
#ifdef _WIN32
    const std::wstring wbasedir = SpecUtils::convert_from_utf8_to_utf16( basedir );
#if BOOST_VERSION >= 108400 && BOOST_FILESYSTEM_VERSION >= 3
    boost::filesystem::recursive_directory_iterator diriter( wbasedir, boost::filesystem::directory_options::follow_directory_symlink );
#else
    boost::filesystem::recursive_directory_iterator diriter( wbasedir, boost::filesystem::symlink_option::recurse );
#endif
#else
#if BOOST_VERSION >= 108400 && BOOST_FILESYSTEM_VERSION >= 3
    boost::filesystem::recursive_directory_iterator diriter( basedir, boost::filesystem::directory_options::follow_directory_symlink );
#else
    boost::filesystem::recursive_directory_iterator diriter( basedir, boost::filesystem::symlink_option::recurse );
#endif
#endif
    const boost::filesystem::recursive_directory_iterator dirend;
    
    while( diriter != dirend )
    {
      if( stopUpdate->load() )
        throw runtime_error("");
      
#ifdef _WIN32
      const wstring wfilename = diriter->path().string<std::wstring>();
      const std::string filename = SpecUtils::convert_from_utf16_to_utf8( wfilename );
#else
      string filename = diriter->path().string<std::string>();
#endif

      const bool is_dir = boost::filesystem::is_directory( diriter.status() ); //folows symlinks to see if target of symlink is a directory
      bool is_file = (diriter.status().type() == boost::filesystem::file_type::regular_file);  //folows symlinks
     
      if( !recursive && is_dir )
      {
        is_file = false; //JIC
#if BOOST_VERSION >= 108400 && BOOST_FILESYSTEM_VERSION >= 3
        diriter.disable_recursion_pending();
#else
        diriter.no_push();  //Dont recurse down into directories if we arent doing a recursive search
#endif
      }
      
      bool is_simlink_dir = false;
      if( is_dir && recursive )
      {
        //If this is a directory, check if we are actually on a symlink to a
        //  directory, because if so, we need to check for cyclical links.
        boost::system::error_code symec;
        const auto symstat = boost::filesystem::symlink_status( diriter->path(), symec );
        is_simlink_dir = (!symec && (symstat.type()==boost::filesystem::file_type::symlink_file));
      }
      
      if( is_simlink_dir )
      {
        auto resvedpath = boost::filesystem::read_symlink( diriter->path() );
        if( resvedpath.is_relative() )
          resvedpath = diriter->path().parent_path() / resvedpath;
        resvedpath = boost::filesystem::canonical( resvedpath );
        auto pcanon = boost::filesystem::canonical( diriter->path().parent_path() );
        if( SpecUtils::starts_with( pcanon.string<string>(), resvedpath.string<string>().c_str() ) )
        {
#if BOOST_VERSION >= 108400 && BOOST_FILESYSTEM_VERSION >= 3
          diriter.disable_recursion_pending();
#else
          diriter.no_push();  //Dont recurse down into directories
#endif
        }
      }//if( is_simlink_dir && recursive )
      
      
      if( is_file && filterfcn( filename, (void *)&maxsize ) )
      {
        if( (ncheckssubmitted % nfile_at_a_time) == 0 )
        {
          pool.join();
          
          const double now = SpecUtils::get_wall_time();
          if( now > (lastupdate + 1.0) || !nupdates_sent )
          {
            ++nupdates_sent;
            num_files_pass += result->size();
            
            std::unique_lock<std::mutex> lock( result_mutex );
            WServer::instance()->post( sessionid, [this, ncheckssubmitted, result, widgetDeleted](){
              updateSearchStatus( 0, ncheckssubmitted, "", result, widgetDeleted );
            } );
            result = std::make_shared< vector<vector<string> > >();
            lastupdate = now;
          }
        }
        
        pool.post( [filename,&query,&uniqueCheck,&num_not_checked,&database,&basedir,&result,&result_mutex](){
          vector<string> testres;
          testfile( filename, testres, query, uniqueCheck, num_not_checked, database, basedir );
          if( !testres.empty() )
          {
            std::unique_lock<std::mutex> lock( result_mutex );
            result->push_back( testres );
          }
        } );
        
        ++ncheckssubmitted;
      }//if( this is a potential file we should check on )
      
      boost::system::error_code ec;
      diriter.increment(ec);
      while( ec && (diriter!=dirend) )
      {
        std::cerr << "Error While Accessing : " << diriter->path().string() << " :: " << ec.message() << '\n';
        diriter.increment(ec);
      }
    }//while( diriter != dirend )
    
    pool.join();
    
#else
    
    for( int i = 0; i < nfiles; i += nfile_at_a_time )
    {
      if( stopUpdate->load() )
        throw runtime_error("");
      
      const int nfilethisone = std::min( nfiles-i, nfile_at_a_time );
      
      vector< vector<string> > testres( nfilethisone );
      
      for( int j = 0; j < nfilethisone; ++j )
        pool.post( [&file = files[i+j], &res = testres[j], &query, &uniqueCheck, &num_not_checked, database, &basedir](){
          testfile( file, res, query, uniqueCheck, num_not_checked, database, basedir );
        } );
      pool.join();
      
      for( int j = 0; j < nfilethisone; ++j )
        if( testres[j].size() )
          result->push_back( testres[j] );
      
      const double now = SpecUtils::get_wall_time();
      if( now > (lastupdate + 2.0) || !nupdates_sent )
      {
        ++nupdates_sent;
        num_files_pass += result->size();
        WServer::instance()->post( sessionid, [this, nfiles, filesChecked = i+nfilethisone, result, widgetDeleted](){
          updateSearchStatus( nfiles, filesChecked, "", result, widgetDeleted );
        } );
        result = std::make_shared< vector<vector<string> > >();
        lastupdate = now;
      }
    }//for( size_t i = 0; i < nfiles; ++i  )
#endif //USE_DIRECTORY_ITERATOR_METHOD
  }catch( ... )
  {
    const double total_clock_time = (SpecUtils::get_wall_time() - starttime);
    WServer::instance()->post( sessionid, [this, result, desc = description.str(), total_clock_time, widgetDeleted](){
      finishUpdate( result, desc, total_clock_time, 0, true, widgetDeleted );
    } );

    // Must not fall through into the completion path below: it posts a *second* finishUpdate (which
    //  overwrites the "Search Canceled" message and commits partial results), and dereferences
    //  `result`, which is still null if we threw before it was first assigned.
    return;
  }
  
  const double total_clock_time = (SpecUtils::get_wall_time() - starttime);
  const double finishtime = SpecUtils::get_wall_time();
  const double finishcpu = SpecUtils::get_cpu_time();
  
  description << "Search took " << (finishtime - starttime) << " wall seconds and " << (finishcpu - startcpu) << " cpu seconds \r\n";
  description << "There were " << (num_files_pass+result->size()) << " files that satisfied the test conditions\r\n";
  if( num_not_checked )
    description << "There were " << num_not_checked << " files that could not be checked because a regular expression is too complex for them\r\n";
  
  //ToDo: I guess there is, in principle, a slight chance that the previous post
  //      to updateSearchStatus() could happen _after_ this next post to
  //      finishUpdate().  But I guess life will go on for now (I dont think this
  //      will actually happen because although its not gaurnteed in the future,
  //      the underlying boost::asio scedules jobs serially - I think).
  WServer::instance()->post( sessionid, [this, result, desc = description.str(), total_clock_time,
                                          num_not_checked = num_not_checked.load(), widgetDeleted](){
    finishUpdate( result, desc, total_clock_time, num_not_checked, false, widgetDeleted );
  } );
}//doSearch(...)
  


void SpecFileQueryWidget::selectionChanged()
{
  if( !m_viewer )
    return;
  
  const bool sel = (m_resultview->selectedIndexes().size() == 1);
  if( m_loadSelectedFile )
    m_loadSelectedFile->setEnabled( sel );

#if( BUILD_AS_ELECTRON_APP || BUILD_AS_OSX_APP || BUILD_AS_LOCAL_SERVER || BUILD_AS_WX_WIDGETS_APP )
  if( m_openSelectedDir )
    m_openSelectedDir->setEnabled( sel );
#endif
}//selectionChanged()



#if( BUILD_AS_ELECTRON_APP || BUILD_AS_OSX_APP || BUILD_AS_LOCAL_SERVER || BUILD_AS_WX_WIDGETS_APP)
void SpecFileQueryWidget::openSelectedFilesParentDir()
{
  //Opens the directory and highlights file in operating system file manager
  
  const WModelIndexSet selected = m_resultview->selectedIndexes();
  if(selected.size() != 1 )
    return;
  
  const int row = selected.begin()->row();
  const WModelIndex fn_index = m_resultmodel->index( row, SpecFileQuery::Filename );
  // SpecFileQuery::Filename, with role=UserRole, returns full-path (DisplayRole returns just the name)
  const Wt::cpp17::any fn_any = m_resultmodel->data( fn_index, Wt::ItemDataRole::User );
  const std::string filepath = asString(fn_any).toUTF8();
  
  AppUtils::showFileInOsFileBrowser(filepath);
}//void SpecFileQueryWidget::openSelectedFilesParentDir()
#endif  //#if( BUILD_AS_ELECTRON_APP || BUILD_AS_OSX_APP || BUILD_AS_LOCAL_SERVER )


void SpecFileQueryWidget::loadSelected()
{
  if( !m_viewer || !m_viewer->fileManager() )
    return;
  
  const WModelIndexSet selected = m_resultview->selectedIndexes();
  if(selected.size() != 1 )
    return;
  
  const int row = selected.begin()->row();
  WModelIndex findex = m_resultmodel->index( row, SpecFileQuery::Filename );
  Wt::cpp17::any fnany = m_resultmodel->data( findex, Wt::ItemDataRole::User );
  const std::string filenameandy = asString(fnany).toUTF8();
  
  if( !SpecUtils::is_file(filenameandy) )
  {
    passMessage( "Sorry, '" + filenameandy + "' file appears to no longer be accessible.", WarningWidget::WarningMsgHigh );
    m_resultview->setSelectedIndexes( WModelIndexSet() );
    return;
  }
  
  
  const bool loaded = m_viewer->fileManager()->loadFromFileSystem( filenameandy, SpecUtils::SpectrumType::Foreground, SpecUtils::ParserType::Auto );
  
  if( !loaded )
    passMessage( "Sorry, '" + filenameandy + "' can not be displayed", WarningWidget::WarningMsgHigh );
}//loadSelected()


std::string ResultTableModel::generatePreviewSvg( const std::string &filepath ) const
{
  if( !SpecUtils::is_file(filepath) )
  {
    return "<div style=\"padding: 10px;\">File not found: " + Wt::Utils::htmlEncode(filepath) + "</div>";
  }
  
  // Check cache first
  std::shared_ptr<SpecMeas> spec_meas;
  auto cache_it = m_preview_cache.find( filepath );
  if( cache_it != m_preview_cache.end() )
  {
    // Found in cache, move to end of access order (most recently used)
    spec_meas = cache_it->second.spec_meas;
    m_preview_cache_access_order.erase( cache_it->second.access_order_it );
    m_preview_cache_access_order.push_back( filepath );
    cache_it->second.access_order_it = --m_preview_cache_access_order.end();
  }else
  {
    // Not in cache, load file
    spec_meas = std::make_shared<SpecMeas>();
    const bool loaded = spec_meas->load_file( filepath, SpecUtils::ParserType::Auto, filepath );
    
    if( !loaded || spec_meas->num_measurements() == 0 )
    {
      return "<div style=\"padding: 10px;\">Could not load spectrum file: " + Wt::Utils::htmlEncode(SpecUtils::filename(filepath)) + "</div>";
    }
    
    // Add to cache
    if( m_preview_cache.size() >= MAX_PREVIEW_CACHE_SIZE )
    {
      // Remove least recently used
      const std::string lru_path = m_preview_cache_access_order.front();
      m_preview_cache_access_order.pop_front();
      m_preview_cache.erase( lru_path );
    }
    
    m_preview_cache_access_order.push_back( filepath );
    LruCacheEntry entry;
    entry.spec_meas = spec_meas;
    entry.access_order_it = --m_preview_cache_access_order.end();
    m_preview_cache[filepath] = entry;
  }
  
  //TODO:
  // - see if we can find foreground/background from file, and potentually display both
  // - Apply color theme to tool tip background
  // - Simplify the cache
  
  // Get color theme and window dimensions
  InterSpec *interspec = InterSpec::instance();
  std::shared_ptr<const ColorTheme> theme = interspec ? interspec->getColorTheme() : nullptr;
  
  // Find the appropriate measurement(s) to display, similar to SpecMeasManager::displayFile
  std::shared_ptr<const SpecUtils::Measurement> measurement;
  const bool passthrough = spec_meas->passthrough();
  
  if( passthrough )
  {
    // For passthrough spectra, sum all foreground measurements together
    std::set<int> foreground_samples;
    const std::set<int> &all_samples = spec_meas->sample_numbers();
    const std::vector<std::string> &det_names = spec_meas->detector_names();
    
    // Find all foreground sample numbers (exclude background and calibration)
    for( const int sample_num : all_samples )
    {
      bool is_foreground = false;
      for( const std::string &det : det_names )
      {
        const std::shared_ptr<const SpecUtils::Measurement> m = spec_meas->measurement( sample_num, det );
        if( !m )
          continue;
        
        const SpecUtils::SourceType src_type = m->source_type();
        if( (src_type == SpecUtils::SourceType::Foreground)
            || (src_type == SpecUtils::SourceType::Unknown) )
        {
          is_foreground = true;
          break;
        }
        else if( (src_type == SpecUtils::SourceType::Background)
                 || (src_type == SpecUtils::SourceType::Calibration)
                 || (src_type == SpecUtils::SourceType::IntrinsicActivity) )
        {
          // Skip background, calibration, and intrinsic activity
          break;
        }
      }//for( const std::string &det : det_names )
      
      if( is_foreground )
        foreground_samples.insert( sample_num );
    }//for( const int sample_num : all_samples )
    
    // Sum all foreground measurements
    if( !foreground_samples.empty() && !det_names.empty() )
    {
      try
      {
        measurement = spec_meas->sum_measurements( foreground_samples, det_names, nullptr );
      }
      catch( std::exception &e )
      {
        return "<div style=\"padding: 10px;\">Error summing passthrough measurements: "
               + Wt::Utils::htmlEncode( string(e.what()) ) + "</div>";
      }
    }
    
    // If no foreground samples found, try summing all non-background/calibration samples
    if( !measurement )
    {
      std::set<int> non_background_samples;
      for( const int sample_num : all_samples )
      {
        bool skip_sample = false;
        for( const std::string &det : det_names )
        {
          const std::shared_ptr<const SpecUtils::Measurement> m = spec_meas->measurement( sample_num, det );
          if( !m )
            continue;
          
          const SpecUtils::SourceType src_type = m->source_type();
          if( (src_type == SpecUtils::SourceType::Background)
              || (src_type == SpecUtils::SourceType::Calibration) )
          {
            skip_sample = true;
            break;
          }
        }//for( const std::string &det : det_names )
        
        if( !skip_sample )
          non_background_samples.insert( sample_num );
      }//for( const int sample_num : all_samples )
      
      if( !non_background_samples.empty() && !det_names.empty() )
      {
        try
        {
          measurement = spec_meas->sum_measurements( non_background_samples, det_names, nullptr );
        }
        catch( std::exception &e )
        {
          return "<div style=\"padding: 10px;\">Error summing passthrough measurements: "
                 + Wt::Utils::htmlEncode( string(e.what()) ) + "</div>";
        }
      }
    }
  }
  else
  {
    // For non-passthrough spectra, find the first foreground measurement
    // Priority: Foreground > Unknown > Background
    std::shared_ptr<const SpecUtils::Measurement> first_fore, first_unk, first_back;
    const std::set<int> &all_samples = spec_meas->sample_numbers();
    const std::vector<std::string> &det_names = spec_meas->detector_names();
    
    for( const int sample_num : all_samples )
    {
      if( first_fore )
        break; // Found foreground, no need to continue
      
      std::shared_ptr<const SpecUtils::Measurement> sample_meas;
      try
      {
        if( det_names.size() == 1 )
        {
          sample_meas = spec_meas->measurement( sample_num, det_names.front() );
        }
        else
        {
          sample_meas = spec_meas->sum_measurements( {sample_num}, det_names, nullptr );
        }
      }
      catch( std::exception & )
      {
        continue;
      }
      
      if( !sample_meas )
        continue;
      
      switch( sample_meas->source_type() )
      {
        case SpecUtils::SourceType::IntrinsicActivity:
        case SpecUtils::SourceType::Calibration:
          break;
        
        case SpecUtils::SourceType::Background:
          if( !first_back )
            first_back = sample_meas;
          break;
        
        case SpecUtils::SourceType::Foreground:
          if( !first_fore )
            first_fore = sample_meas;
          break;
        
        case SpecUtils::SourceType::Unknown:
          if( !first_unk )
            first_unk = sample_meas;
          break;
      }//switch( sample_meas->source_type() )
    }//for( const int sample_num : all_samples )
    
    // Use first foreground, or first unknown, or first background
    if( first_fore )
      measurement = first_fore;
    else if( first_unk )
      measurement = first_unk;
    else if( first_back )
      measurement = first_back;
  }
  
  // Fallback to first measurement if we couldn't find anything
  if( !measurement )
  {
    const std::vector<std::shared_ptr<const SpecUtils::Measurement>> &measurements = spec_meas->measurements();
    if( measurements.empty() )
    {
      return "<div style=\"padding: 10px;\">No measurements found in file</div>";
    }
    measurement = measurements[0];
  }
  
  if( !measurement )
  {
    return "<div style=\"padding: 10px;\">Invalid measurement data</div>";
  }
  
  // Get energy range (use full range if measurement has valid calibration)
  double lower_energy = 0.0;
  double upper_energy = 0.0;
  const std::shared_ptr<const std::vector<float>> channel_energies = measurement->channel_energies();
  if( channel_energies && !channel_energies->empty() )
  {
    lower_energy = channel_energies->front();
    upper_energy = channel_energies->back();
  }
  
  // If no valid energy range, use 0,0 which will render full range
  if( lower_energy >= upper_energy )
  {
    lower_energy = 0.0;
    upper_energy = 0.0;
  }
  
  // Render to SVG - scale dimensions based on window size
  // Maintain 1.5:1 width:height ratio
  int width_px = 450;
  int height_px = 300;
  
  if( interspec )
  {
    const int window_width = interspec->renderedWidth();
    const int window_height = interspec->renderedHeight();
    
    // Scale tooltip to be reasonable size relative to window
    // Use up to 50% of window width, 40% of height, but cap at max 450x300
    // Maintain 1.5:1 width:height ratio
    if( window_width > 100 && window_height > 100 )
    {
      // Start with width based on window
      width_px = std::min( 450, std::max( 300, window_width / 2 ) );
      
      // Calculate height to maintain 1.5:1 ratio
      height_px = static_cast<int>( width_px / 1.5 );
      
      // Check if height exceeds window constraints
      const int max_height_from_window = std::min( 300, window_height * 2 / 5 );
      if( height_px > max_height_from_window )
      {
        // Recalculate width to maintain ratio while respecting height constraint
        height_px = std::max( 200, max_height_from_window );
        width_px = static_cast<int>( height_px * 1.5 );
        // Ensure width doesn't exceed max
        width_px = std::min( 450, width_px );
      }
    }
  }
  
  const bool compact = true;
  
  std::shared_ptr<const std::deque<std::shared_ptr<const PeakDef>>> empty_peaks( nullptr );
  std::vector<std::shared_ptr<const ReferenceLineInfo>> empty_reflines;
  
  std::shared_ptr<Wt::WSvgImage> svg = PeakSearchGuiUtils::renderChartToSvg(
    measurement,
    empty_peaks,
    empty_reflines,
    lower_energy,
    upper_energy,
    width_px,
    height_px,
    theme,
    compact
  );
  
  if( !svg )
  {
    return "<div style=\"padding: 10px;\">Failed to generate spectrum preview</div>";
  }
  
  // Write SVG to string
  std::stringstream strm;
  svg->write( strm );
  const std::string svg_str = strm.str();
  
  // Wrap in a container with the filename as a title above the chart
  const std::string filename_only = SpecUtils::filename( filepath );
  const std::string safe_title = Wt::Utils::htmlEncode( filename_only );
  
  std::ostringstream html;
  html << "<div class=\"specfile-preview-tooltip\" "
          "style=\"max-width:100%;padding:4px 6px;box-sizing:border-box;"
          "background-color:var(--interspec-background-color);\">"
       << "<div class=\"specfile-preview-title\" "
          "style=\"font-size:11px;font-weight:bold;margin-bottom:4px;white-space:nowrap;"
             "overflow:hidden;text-overflow:ellipsis;\">"
       << safe_title
       << "</div>"
       << svg_str
       << "</div>";
  
  return html.str();
}//generatePreviewSvg(...)
  
