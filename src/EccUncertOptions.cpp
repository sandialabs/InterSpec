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
#include <memory>
#include <vector>
#include <cstdio>
#include <string>

#include <Wt/WText.h>
#include <Wt/WLabel.h>
#include <Wt/WTable.h>
#include <Wt/WComboBox.h>
#include <Wt/WCheckBox.h>
#include <Wt/WLineEdit.h>
#include <Wt/WTableCell.h>
#include <Wt/WApplication.h>
#include <Wt/WDoubleValidator.h>
#include <Wt/WContainerWidget.h>

#include "SpecUtils/StringAlgo.h"

#include "InterSpec/XmlUtils.hpp"
#include "InterSpec/InterSpec.h"
#include "InterSpec/HelpSystem.h"
#include "InterSpec/WidgetUtils.h"
#include "InterSpec/InterSpecApp.h"
#include "InterSpec/WarningWidget.h"
#include "InterSpec/EccUncertOptions.h"
#include "InterSpec/DetectorEfficiency.h"

using namespace Wt;
using namespace std;


namespace
{
WString corr_length_text( const double length )
{
  char buf[32] = { '\0' };
  snprintf( buf, sizeof(buf), "%.6g", length );
  return WString::fromUTF8( buf );
}//corr_length_text(...)
}//namespace


EccUncertOptions::EccUncertOptions( const vector<float> &energies,
                                    const vector<float> &baselineFrac,
                                    const vector<float> &convergenceFrac )
  : WContainerWidget(),
    m_energies( energies ),
    m_baselineFrac( baselineFrac ),
    m_convergenceFrac( convergenceFrac ),
    m_corrLength( DetectorEfficiencyUncert::sm_defaultEccCorrLength ),
    m_import( nullptr ),
    m_mode( nullptr ),
    m_corrLenLabel( nullptr ),
    m_corrLen( nullptr ),
    m_exampleTitle( nullptr ),
    m_exampleTable( nullptr ),
    m_changed()
{
  addStyleClass( "EccUncertOptions" );

  WApplication * const wapp = WApplication::instance();
  if( wapp )
    wapp->useStyleSheet( "InterSpec_resources/EccUncertOptions.css" );

  InterSpecApp *app = dynamic_cast<InterSpecApp *>( wapp );
  if( app )
    app->useMessageResourceBundle( "EccUncertOptions" );

  m_import = addNew<WCheckBox>( WString::tr("euo-import-cb") );
  m_import->setChecked( true );
  m_import->changed().connect( this, &EccUncertOptions::handleImportToggled );

  // The controls on the left, the worked example to the right of them: the example is only there to
  //  answer "what does this length mean", so it belongs beside the length rather than below
  //  everything.
  WContainerWidget *row = addNew<WContainerWidget>();
  row->addStyleClass( "EccUncertOptsRow" );

  WTable *table = row->addNew<WTable>();
  table->addStyleClass( "EccUncertOptsTable" );

  {
    table->elementAt( 0, 0 )->addNew<WLabel>( WString::tr("euo-mode-label") );
    m_mode = table->elementAt( 0, 1 )->addNew<WComboBox>();
    m_mode->addItem( WString::tr("euo-mode-fully-corr") );  //FullyCorrelated
    m_mode->addItem( WString::tr("euo-mode-gaussian") );    //Gaussian
    m_mode->addItem( WString::tr("euo-mode-uncorr") );      //Uncorrelated
    m_mode->setCurrentIndex( FullyCorrelated );
    m_mode->activated().connect( this, &EccUncertOptions::handleModeChanged );
    HelpSystem::attachToolTipOn( m_mode, WString::tr("euo-tt-mode"), true );
  }

  {
    m_corrLenLabel = table->elementAt( 1, 0 )->addNew<WLabel>( WString::tr("euo-corrlen-label") );
    m_corrLen = table->elementAt( 1, 1 )->addNew<WLineEdit>();
    m_corrLen->setTextSize( 6 );
    m_corrLen->setText( corr_length_text( m_corrLength ) );
    std::shared_ptr<WDoubleValidator> validator = std::make_shared<WDoubleValidator>( 0.0, 1.0E6 );
    validator->setMandatory( true );
    m_corrLen->setValidator( validator );
    WidgetUtils::acceptThousandsCommas( m_corrLen );
    m_corrLen->changed().connect( this, &EccUncertOptions::handleCorrLengthChanged );
    m_corrLenLabel->setBuddy( m_corrLen );
    HelpSystem::attachToolTipOn( m_corrLen, WString::tr("euo-tt-corrlen"), true );
    HelpSystem::attachToolTipOn( m_corrLenLabel, WString::tr("euo-tt-corrlen"), true );
  }

  WContainerWidget *exampleWrap = row->addNew<WContainerWidget>();
  exampleWrap->addStyleClass( "EccUncertExampleWrap" );

  m_exampleTitle = exampleWrap->addNew<WText>( WString::tr("euo-example-title") );
  m_exampleTitle->addStyleClass( "EccUncertExampleTitle" );

  m_exampleTable = exampleWrap->addNew<WTable>();
  m_exampleTable->addStyleClass( "EccUncertExampleTable" );
  m_exampleTable->setHeaderCount( 1 );  // Render the first row as <th> cells.

  handleModeChanged();
}//EccUncertOptions constructor


EccUncertOptions::~EccUncertOptions()
{
}


bool EccUncertOptions::importUncertainties() const
{
  return m_import->isChecked();
}//importUncertainties()


double EccUncertOptions::effectiveCorrLength() const
{
  switch( m_mode->currentIndex() )
  {
    case Uncorrelated:
      return -1.0;

    case Gaussian:
      return m_corrLength;

    case FullyCorrelated:
    default:
      break;
  }//switch( m_mode->currentIndex() )

  return DetectorEfficiencyUncert::sm_fullyCorrelatedLength;
}//effectiveCorrLength()


shared_ptr<DetectorEfficiencyUncert> EccUncertOptions::buildUncert() const
{
  if( !m_import->isChecked() || (m_energies.size() < 2) )
    return nullptr;

  try
  {
    return DetectorEfficiencyUncert::fromCorrelatedPlusDiagonal( m_energies,
                                        m_baselineFrac, m_convergenceFrac,
                                        effectiveCorrLength() );
  }catch( std::exception & )
  {
    return nullptr;
  }
}//buildUncert()


Wt::Signal<> &EccUncertOptions::changed()
{
  return m_changed;
}


void EccUncertOptions::handleImportToggled()
{
  m_mode->setEnabled( m_import->isChecked() );

  // Everything else (the length field, and whether the example is worth showing) is decided in one
  //  place, so re-checking the box cannot bring the example back in a mode that has nothing to show.
  updateModeWidgets();

  m_changed.emit();
}//handleImportToggled()


void EccUncertOptions::updateModeWidgets()
{
  const bool gaussian = (m_mode->currentIndex() == Gaussian);
  m_corrLenLabel->setHidden( !gaussian );
  m_corrLen->setHidden( !gaussian );
  m_corrLen->setEnabled( m_import->isChecked() && gaussian );

  rebuildExampleTable();
}//updateModeWidgets()


void EccUncertOptions::handleModeChanged()
{
  updateModeWidgets();

  m_changed.emit();
}//handleModeChanged()


void EccUncertOptions::handleCorrLengthChanged()
{
  double value = 0.0;
  if( !XmlUtils::parse_number( SpecUtils::trim_copy( m_corrLen->text().toUTF8() ), value ) || (value < 0.0) )
  {
    const WString prev_value = corr_length_text( m_corrLength );
    m_corrLen->setText( prev_value );
    passMessage( WString::tr("euo-err-corrlen").arg( prev_value ), WarningWidget::WarningMsgHigh );
    return;
  }

  m_corrLength = value;
  handleModeChanged();
}//handleCorrLengthChanged()


void EccUncertOptions::setPoints( const vector<float> &energies,
                                  const vector<float> &correlatedFrac,
                                  const vector<float> &uncorrelatedFrac )
{
  m_energies = energies;
  m_baselineFrac = correlatedFrac;
  m_convergenceFrac = uncorrelatedFrac;

  rebuildExampleTable();
}//setPoints(...)


void EccUncertOptions::setCorrelationLength( const double corrLength )
{
  if( corrLength <= 0.0 )
  {
    m_mode->setCurrentIndex( Uncorrelated );
  }else if( corrLength >= DetectorEfficiencyUncert::sm_fullyCorrelatedLength )
  {
    m_mode->setCurrentIndex( FullyCorrelated );
  }else
  {
    m_mode->setCurrentIndex( Gaussian );
    m_corrLength = corrLength;
    m_corrLen->setText( corr_length_text( corrLength ) );
  }

  updateModeWidgets();
}//setCorrelationLength(...)


void EccUncertOptions::setImportToggleVisible( const bool visible )
{
  m_import->setHidden( !visible );
  if( !visible )
    m_import->setChecked( true );  //importUncertainties() is then pinned true

  updateModeWidgets();
}//setImportToggleVisible(...)


void EccUncertOptions::rebuildExampleTable()
{
  m_exampleTable->clear();

  // Deliberately NOT gated on how many nodes this detector has: the example pairs below are fixed
  //  illustrations of what the correlation length means, and the one host that starts with no rows
  //  (a formula curve with no stored covariance) is exactly where the user most needs to see it.

  // Only the Gaussian mode has anything to illustrate: the other two are their own description
  //  ("everything moves together", "nothing does"), and a table of 1.000s or 0.000s is noise.
  const bool show = (m_import->isChecked() && (m_mode->currentIndex() == Gaussian));
  m_exampleTitle->setHidden( !show );
  m_exampleTable->setHidden( !show );
  if( !show )
    return;

  const double corrLength = effectiveCorrLength();

  // rho(E1,E2) for the current mode; matches DetectorEfficiencyUncert's kernel.
  auto rho = [corrLength]( const double e1, const double e2 ) -> double {
    if( corrLength <= 0.0 )
      return (e1 == e2) ? 1.0 : 0.0;
    const double dlne = std::log(e1) - std::log(e2);
    return std::exp( -0.5 * std::pow( dlne / corrLength, 2.0 ) );
  };

  // A few representative energy pairs (keV) illustrating the correlation.
  const std::vector<std::pair<float,float>> pairs = {
    { 59.0f, 122.0f },
    { 84.0f, 185.0f },
    { 185.0f, 1001.0f },
    { 356.0f, 661.0f },
  };

  m_exampleTable->elementAt( 0, 0 )->addNew<WText>( WString::tr("euo-example-e1") );
  m_exampleTable->elementAt( 0, 1 )->addNew<WText>( WString::tr("euo-example-e2") );
  m_exampleTable->elementAt( 0, 2 )->addNew<WText>( WString::tr("euo-example-rho") );

  int trow = 1;
  for( const std::pair<float,float> &p : pairs )
  {
    // Skip degenerate pairs (e.g., when there are very few nodes).
    if( p.first == p.second )
      continue;

    char e1buf[32] = { '\0' }, e2buf[32] = { '\0' }, rbuf[32] = { '\0' };
    snprintf( e1buf, sizeof(e1buf), "%.4g", p.first );
    snprintf( e2buf, sizeof(e2buf), "%.4g", p.second );
    snprintf( rbuf, sizeof(rbuf), "%.3f", rho( p.first, p.second ) );

    m_exampleTable->elementAt( trow, 0 )->addNew<WText>( WString::fromUTF8(e1buf) );
    m_exampleTable->elementAt( trow, 1 )->addNew<WText>( WString::fromUTF8(e2buf) );
    m_exampleTable->elementAt( trow, 2 )->addNew<WText>( WString::fromUTF8(rbuf) );
    ++trow;
  }//for( const std::pair<float,float> &p : pairs )
}//rebuildExampleTable()
