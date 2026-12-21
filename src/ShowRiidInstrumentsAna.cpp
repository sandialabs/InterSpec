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

#include <Wt/Utils.h>
#include <Wt/WText.h>
#include <Wt/WLabel.h>
#include <Wt/WTable.h>
#include <Wt/WApplication.h>
#include <Wt/WContainerWidget.h>

#include "SpecUtils/SpecFile.h"

#include "InterSpec/SpecMeas.h"
#include "InterSpec/InterSpec.h"
#include "SpecUtils/StringAlgo.h"
#include "InterSpec/SimpleDialog.h"
#include "InterSpec/PhysicalUnits.h"
#include "InterSpec/InterSpecUser.h"
#include "InterSpec/UserPreferences.h"
#include "InterSpec/ShowRiidInstrumentsAna.h"

using namespace std;
using namespace Wt;

AnaResultDisplay::AnaResultDisplay()
  : WContainerWidget(),
  m_table( nullptr ),
  m_algoInfo{ nullptr },
  m_summary( nullptr )
{
  wApp->useStyleSheet( "InterSpec_resources/ShowRiidInstrumentsAna.css" );
  InterSpec::instance()->useMessageResourceBundle( "ShowRiidInstrumentsAna" );

  addStyleClass( "AnaResultDisplay" );

  WLabel *algoInfo = addNew<WLabel>( WString::tr("srria-algo-info-label") );
  algoInfo->addStyleClass( "AlgoInfoTitle" );
  algoInfo->setInline( false );

  m_table = addNew<WTable>();
  m_table->addStyleClass( "AlgoInfoTbl" );
  m_table->setHeaderCount( 1, Wt::Orientation::Vertical );

  const char * const labels[NumAlgorithmInfoRows] = {
    "Name", "srria-creator", "srria-version", "Desc.", "Desc.", "srria-remarks"
  };

  for( int row = 0; row < NumAlgorithmInfoRows; ++row )
  {
    WLabel *label = m_table->elementAt( row, 0 )->addNew<WLabel>( WString::tr(labels[row]) );
    label->setStyleClass( "AlgoInfoLabel" );

    m_algoInfo[row] = m_table->elementAt( row, 1 )->addNew<WText>();
    m_algoInfo[row]->setStyleClass( "AlgoInfoTxt" );
    m_algoInfo[row]->addStyleClass( "SelectableTxt" );
    // The remarks row is built as (encoded) HTML below; all others are file-supplied plain text.
    if( row != AlgorithmRemarks )
      m_algoInfo[row]->setTextFormat( Wt::TextFormat::Plain );
  }//for( loop over algorithm info rows )
}//AnaResultDisplay constructor


void AnaResultDisplay::updateDisplay( const std::shared_ptr<const SpecMeas> &meas )
{
  const std::shared_ptr<const SpecUtils::DetectorAnalysis> ana = meas ? meas->detectors_analysis()
                                                                       : nullptr;

  if( m_summary )
  {
    removeWidget( m_summary );
    m_summary = nullptr;
  }

  if( !ana )
  {
    for( int row = 0; row < NumAlgorithmInfoRows; ++row )
      m_algoInfo[row]->setText( "" );
    return;
  }

  string algovrsn;
  for( const auto &nv : ana->algorithm_component_versions_ )
    algovrsn += (algovrsn.empty() ? "" : ", ") + nv.first + ": " + nv.second;

  string remarktxt;
  for( string r : ana->remarks_ )
  {
    if( r.empty() )
      continue;

    // Lets make lines line "Top Line 1: Am241&#009;662.45&#009;400.81" semi-reasonable, and have
    //  displayed all on the same line.
    //  TODO: there are probably a lot better ways to do this, like first check if there are any
    //    lines like this, and if so, make a html table.
    SpecUtils::ireplace_all( r, "&#009;", "---mytab---" );
    r = Wt::Utils::htmlEncode( r, Wt::Utils::HtmlEncodingFlag::EncodeNewLines );
    SpecUtils::ireplace_all( r, "---mytab---", "&nbsp;&nbsp;&nbsp;" );
    SpecUtils::ireplace_all( r, ": ", ":&nbsp;" );
    SpecUtils::ireplace_all( r, "Top Line ", "Top&nbsp;Line&nbsp;" );

    remarktxt += "<div>" + r + "</div>";
  }//for( string r : ana->remarks_ )

  const string values[NumAlgorithmInfoRows] = {
    ana->algorithm_name_, ana->algorithm_creator_, algovrsn,
    ana->algorithm_description_, ana->algorithm_result_description_, remarktxt
  };

  for( int row = 0; row < NumAlgorithmInfoRows; ++row )
  {
    m_algoInfo[row]->setText( WString::fromUTF8( values[row] ) );
    m_table->rowAt( row )->setHidden( values[row].empty() );
  }

  // Now display the nuclide results.  Values are file-supplied, so are HTML encoded.
  const auto encode = []( const string &txt ) -> string {
    return Wt::Utils::htmlEncode( txt );
  };

  string anastr;
  for( const SpecUtils::DetectorAnalysisResult &res : ana->results_ )
  {
    string result;
    if( res.nuclide_.size() )
      result = "<tr><th>" + WString::tr("Nuclide").toUTF8() + "</th><td>" + encode(res.nuclide_) + "</td></tr>";
    if( res.nuclide_type_.size() )
      result += "<tr><th>" + WString::tr("srria-category").toUTF8() + "</th><td>" + encode(res.nuclide_type_) + "</td></tr>";
    if( res.id_confidence_.size() )
      result += "<tr><th>" + WString::tr("srria-confidence").toUTF8() + "</th><td>" + encode(res.id_confidence_) + "</td></tr>";
    if( res.detector_.size() )
      result += "<tr><th>" + WString::tr("Detector").toUTF8() + "</th><td>" + encode(res.detector_) + "</td></tr>";

    if( res.dose_rate_ > 0.0 )
      result += "<tr><th>" + WString::tr("Dose").toUTF8() + "</th><td>"
                + PhysicalUnits::printToBestEquivalentDoseRateUnits( 1.0E-6 * res.dose_rate_*PhysicalUnits::sievert/PhysicalUnits::hour )
                + "</td></tr>";
    if( res.distance_ > 0.0 )
      result += "<tr><th>" + WString::tr("Distance").toUTF8()
                   + "</th><td>" + PhysicalUnits::printToBestLengthUnits(res.distance_ * PhysicalUnits::mm,4) + "</td></tr>";
    if( res.activity_ > 0.0 )
    {
      const bool useBq = UserPreferences::preferenceValue<bool>( "DisplayBecquerel", InterSpec::instance() );
      result += "<tr><th>" + WString::tr("Activity").toUTF8() + "</th><td>"
                  + PhysicalUnits::printToBestActivityUnits( res.activity_, 2, !useBq, 1.0 ) + "</td></tr>";
    }
    if( res.remark_.size() > 0 )
      result += "<tr><th>" + WString::tr("Remark").toUTF8() + "</th><td>" + encode(res.remark_) + "</td></tr>";

    if( !result.empty() )
      anastr += "<table class=\"RiidNuclideTable\">" + result + "</table>";
  }//for( const SpecUtils::DetectorAnalysisResult &res : ana->results_ )

  if( ana->results_.empty() )
    anastr = "<div class=\"RiidNoResultsTxt\">" + WString::tr("srria-no-id-provided").toUTF8() + "</div>";

  if( anastr.size() > 2 )
  {
    anastr = "<div class=\"RiidNuclideResults\"><div class=\"AlgoInfoTitle\">"
              + WString::tr("srria-algo-results").toUTF8() + ":</div>" + anastr + "</div>";
    m_summary = addNew<WText>( WString::fromUTF8(anastr) );
    m_summary->addStyleClass( "SelectableTxt" );
    m_summary->setInline( false );
  }else
  {
    m_summary = addNew<WText>( WString::tr("srria-no-algo-results") );
    m_summary->addStyleClass( "AlgoInfoTitle" );
    m_summary->setInline( false );
  }
}//void AnaResultDisplay::updateDisplay(...)


std::string riidAnaSummary( const std::shared_ptr<const SpecMeas> &spec )
{
  string summary;
  
  shared_ptr<const SpecUtils::DetectorAnalysis> ana = spec ? spec->detectors_analysis() : nullptr;
  if( !ana )
    return summary;

  set<string> seen_nucs;
  for( const SpecUtils::DetectorAnalysisResult &res : ana->results_ )
  {
    if( !res.isEmpty() && !res.nuclide_.empty() )
    {
      if( !seen_nucs.count(res.nuclide_) )
      {
        seen_nucs.insert(res.nuclide_);
        summary += (summary.empty() ? "" : ", ") + res.nuclide_;
      }//if( we havent already seen this nuclide )
    }//if( we have a nuclide result )
  }//for( for over results )
  
  if( summary.length() > 64 )
    summary = summary.substr(0,61) + "...";
  
  if( summary.empty() && ana->results_.empty() )
  {
    InterSpec *viewer = InterSpec::instance();
    if( viewer )
    {
      viewer->useMessageResourceBundle( "ShowRiidInstrumentsAna" );
      summary = WString::tr("srria-no-nucs").toUTF8();
    }else
    {
      summary = "No nuclides identified.";
    }
  }
  
  return Wt::Utils::htmlEncode( WString::fromUTF8(summary) ).toUTF8();
}//riidAnaSummary(...)


SimpleDialog *showRiidInstrumentsAna( const std::shared_ptr<const SpecMeas> &spec )
{
  auto dialog = SimpleDialog::make();
  //dialog->setModal( false ); //doesnt seem to have any effect
  dialog->addButton( WString::tr("Close"), WidgetUtils::ButtonRole::Dismiss );
  
  WContainerWidget *contents = dialog->contents();
  WText *dialogTitle = contents->addNew<WText>( WString::tr("srria-inst-ana-window-title") );
  dialogTitle->addStyleClass( "title RiidDialogTitle" );
  dialogTitle->setInline( false );

  AnaResultDisplay *display = contents->addNew<AnaResultDisplay>();
  display->updateDisplay( spec );
  
  return dialog;
}//void showRiidInstrumentsAna( const std::shared_ptr<const SpecMeas> &spec )
