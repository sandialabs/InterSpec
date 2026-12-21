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

#include <Wt/WText.h>
#include <Wt/WLabel.h>
#include <Wt/WCheckBox.h>
#include <Wt/WLineEdit.h>
#include <Wt/WGridLayout.h>
#include <Wt/WPushButton.h>
#include <Wt/WApplication.h>
#include <Wt/WContainerWidget.h>
#include <Wt/WHBoxLayout.h>
#include <Wt/WRadioButton.h>
#include <Wt/WButtonGroup.h>

#include "SpecUtils/Filesystem.h"

#include "InterSpec/InterSpec.h"
#include "InterSpec/HelpSystem.h"
#include "InterSpec/WidgetUtils.h"
#include "InterSpec/UserPreferences.h"
#include "InterSpec/FarmOptionsWindow.h"

using namespace Wt;
using namespace std;


FarmOptionsWindow::FarmOptionsWindow( InterSpec *viewer )
  : AuxWindow( WString::tr("fow-window-title"),
               (Wt::WFlags<AuxWindowProperties>(AuxWindowProperties::IsModal)
                | AuxWindowProperties::TabletNotFullScreen
                | AuxWindowProperties::DisableCollapse) ),
    m_interspec( viewer ),
    m_enableFarm( nullptr ),
    m_enableGadras( nullptr ),
    m_gadrasExePath( nullptr ),
    m_synthesizeBackground( nullptr ),
    m_enableRelAct( nullptr ),
    m_enableFram( nullptr ),
    m_v6Fram( nullptr ),
    m_v7Fram( nullptr ),
    m_framExePath( nullptr ),
    m_framOutputPath( nullptr ),
    m_writeFertilized( nullptr )
{
  viewer->useMessageResourceBundle( "FarmOptionsWindow" );
  wApp->useStyleSheet( "InterSpec_resources/DirectorySelector.css" );
  init();
  loadFromPreferences();
}//FarmOptionsWindow constructor


FarmOptionsWindow::~FarmOptionsWindow()
{
}//~FarmOptionsWindow()


void FarmOptionsWindow::init()
{
  WContainerWidget *content = contents();

  WGridLayout *layout = content->setLayout( std::make_unique<WGridLayout>() );

  int row = 0;

  // Master enable checkbox
  m_enableFarm = layout->addWidget( std::make_unique<WCheckBox>( WString::tr("fow-enable-farm") ), row, 0, 1, 2 );
  m_enableFarm->changed().connect( this, &FarmOptionsWindow::handleEnableChanged );
  HelpSystem::attachToolTipOn( m_enableFarm, WString::tr("fow-tt-enable-farm"), true );
  row++;

  // Separator
  WText *sep1 = layout->addWidget( std::make_unique<WText>( "<hr />" ), row, 0, 1, 2 );
  sep1->setTextFormat( Wt::TextFormat::XHTML );
  row++;

  // GADRAS section header
  WText *gadrasHeader = layout->addWidget( std::make_unique<WText>( WString::tr("fow-gadras-header") ), row, 0, 1, 2 );
  gadrasHeader->addStyleClass( "FarmSectionHeader" );
  row++;

  // GADRAS enable checkbox
  m_enableGadras = layout->addWidget( std::make_unique<WCheckBox>( WString::tr("fow-enable-gadras") ), row, 0, 1, 2 );
  m_enableGadras->changed().connect( this, &FarmOptionsWindow::handleEnableChanged );
  HelpSystem::attachToolTipOn( m_enableGadras, WString::tr("fow-tt-enable-gadras"), true );
  row++;

  // GADRAS Full Spectrum exe path
  layout->addWidget( std::make_unique<WLabel>( WString::tr("fow-gadras-path") ), row, 0 );
  m_gadrasExePath = layout->addWidget( std::make_unique<WLineEdit>(), row, 1 );
  m_gadrasExePath->addStyleClass( "DirectorySelectorPathTxt" );
  m_gadrasExePath->setPlaceholderText( WString::tr("fow-gadras-path-placeholder") );
  m_gadrasExePath->changed().connect( this, &FarmOptionsWindow::validatePathInputs );
  m_gadrasExePath->keyPressed().connect( this, &FarmOptionsWindow::validatePathInputs );
  row++;

  // Synthesize background checkbox
  m_synthesizeBackground = layout->addWidget( std::make_unique<WCheckBox>( WString::tr("fow-synthesize-background") ), row, 0, 1, 2 );
  HelpSystem::attachToolTipOn( m_synthesizeBackground, WString::tr("fow-tt-synthesize-background"), true );
  row++;

  // RelActCalcAuto section header
  WText *relactHeader = layout->addWidget( std::make_unique<WText>( WString::tr("fow-relact-header") ), row, 0, 1, 2 );
  relactHeader->addStyleClass( "FarmSectionHeader" );
  row++;

  // RelActCalcAuto enable checkbox
  m_enableRelAct = layout->addWidget( std::make_unique<WCheckBox>( WString::tr("fow-enable-relact") ), row, 0, 1, 2 );
  HelpSystem::attachToolTipOn( m_enableRelAct, WString::tr("fow-tt-enable-relact"), true );
  row++;

  // FRAM section header
  WText *framHeader = layout->addWidget( std::make_unique<WText>( WString::tr("fow-fram-header") ), row, 0, 1, 2 );
  framHeader->addStyleClass( "FarmSectionHeader" );
  row++;

  // FRAM enable checkbox + version radio buttons on same row
  m_enableFram = layout->addWidget( std::make_unique<WCheckBox>( WString::tr("fow-enable-fram") ), row, 0 );
  m_enableFram->changed().connect( this, &FarmOptionsWindow::handleEnableChanged );
  HelpSystem::attachToolTipOn( m_enableFram, WString::tr("fow-tt-enable-fram"), true );

  WContainerWidget *framVersionsContainer = layout->addWidget( std::make_unique<WContainerWidget>(), row, 1 );
  WHBoxLayout *framVersionsLayout = framVersionsContainer->setLayout( std::make_unique<WHBoxLayout>() );
  framVersionsLayout->setContentsMargins( 0, 0, 0, 0 );
  framVersionsLayout->setSpacing( 20 );
  m_v6Fram = framVersionsLayout->addWidget( std::make_unique<WRadioButton>( WString::tr("fow-v6-fram") ) );
  m_v7Fram = framVersionsLayout->addWidget( std::make_unique<WRadioButton>( WString::tr("fow-v7-fram") ) );
  framVersionsLayout->addStretch( 1 );

  // Button ids are the index added in: 0 for v6, 1 for v7 - see onFramVersionToggled(...)
  m_framVersionGroup = std::make_shared<WButtonGroup>();
  m_framVersionGroup->addButton( m_v6Fram, 0 );
  m_framVersionGroup->addButton( m_v7Fram, 1 );
  m_framVersionGroup->checkedChanged().connect( this, &FarmOptionsWindow::onFramVersionToggled );
  // Pick a default
  m_v7Fram->setChecked( true );
  row++;

  // FRAM exe path
  layout->addWidget( std::make_unique<WLabel>( WString::tr("fow-fram-path") ), row, 0 );
  m_framExePath = layout->addWidget( std::make_unique<WLineEdit>(), row, 1 );
  m_framExePath->addStyleClass( "DirectorySelectorPathTxt" );
  m_framExePath->setPlaceholderText( WString::tr("fow-fram-path-placeholder") );
  m_framExePath->changed().connect( this, &FarmOptionsWindow::validatePathInputs );
  m_framExePath->keyPressed().connect( this, &FarmOptionsWindow::validatePathInputs );
  row++;

  // FRAM output path
  layout->addWidget( std::make_unique<WLabel>( WString::tr("fow-fram-output-path") ), row, 0 );
  m_framOutputPath = layout->addWidget( std::make_unique<WLineEdit>(), row, 1 );
  m_framOutputPath->addStyleClass( "DirectorySelectorPathTxt" );
  m_framOutputPath->setPlaceholderText( WString::tr("fow-fram-output-placeholder") );
  m_framOutputPath->changed().connect( this, &FarmOptionsWindow::validatePathInputs );
  m_framOutputPath->keyPressed().connect( this, &FarmOptionsWindow::validatePathInputs );
  row++;

  // Output section header
  WText *outputHeader = layout->addWidget( std::make_unique<WText>( WString::tr("fow-output-header") ), row, 0, 1, 2 );
  outputHeader->addStyleClass( "FarmSectionHeader" );
  row++;

  // Write fertilized N42 checkbox
  m_writeFertilized = layout->addWidget( std::make_unique<WCheckBox>( WString::tr("fow-write-fertilized") ), row, 0, 1, 2 );
  HelpSystem::attachToolTipOn( m_writeFertilized, WString::tr("fow-tt-write-fertilized"), true );
  row++;

  // Footer buttons
  WPushButton *cancelBtn = addFooterButton( WString::tr("Cancel"), WidgetUtils::ButtonRole::Dismiss );
  cancelBtn->clicked().connect( this, &FarmOptionsWindow::hide );

  WPushButton *saveBtn = addFooterButton( WString::tr("Save"), WidgetUtils::ButtonRole::Affirm );
  saveBtn->clicked().connect( this, &FarmOptionsWindow::closeAndSave );

  // Initialize enable/disable states
  handleEnableChanged();

  // Allow escape to close
  rejectWhenEscapePressed();

  // Set window size
  setWidth( 500 );
  centerWindow();
}//init()




Farm::FarmOptions FarmOptionsWindow::currentOptions() const
{
  Farm::FarmOptions opts;

  opts.enable_farm_analysis = m_enableFarm->isChecked();
  opts.enable_gadras_rid = m_enableGadras->isChecked();
  opts.gadras_exe_path = m_gadrasExePath->text().toUTF8();
  opts.synthesize_background_if_missing = m_synthesizeBackground->isChecked();
  opts.enable_relact_isotopics = m_enableRelAct->isChecked();
  opts.enable_fram_isotopics = m_enableFram->isChecked();
  opts.fram_v6 = m_v6Fram->isChecked();
  opts.fram_v7 = m_v7Fram->isChecked();
  opts.fram_exe_path = m_framExePath->text().toUTF8();
  opts.fram_output_path = m_framOutputPath->text().toUTF8();
  opts.write_fertilized_n42 = m_writeFertilized->isChecked();

  return opts;
}//currentOptions()


void FarmOptionsWindow::setOptions( const Farm::FarmOptions &opts )
{
  m_enableFarm->setChecked( opts.enable_farm_analysis );
  m_enableGadras->setChecked( opts.enable_gadras_rid );
  m_gadrasExePath->setText( WString::fromUTF8(opts.gadras_exe_path) );
  m_synthesizeBackground->setChecked( opts.synthesize_background_if_missing );
  m_enableRelAct->setChecked( opts.enable_relact_isotopics );
  m_enableFram->setChecked( opts.enable_fram_isotopics );
  m_v6Fram->setChecked( opts.fram_v6 );
  m_v7Fram->setChecked( opts.fram_v7 );
  m_framExePath->setText( WString::fromUTF8(opts.fram_exe_path) );
  m_framOutputPath->setText( WString::fromUTF8(opts.fram_output_path) );
  m_writeFertilized->setChecked( opts.write_fertilized_n42 );

  handleEnableChanged();
  validatePathInputs();
}//setOptions()


void FarmOptionsWindow::saveToPreferences()
{
  const Farm::FarmOptions opts = currentOptions();
  const std::string json = opts.toJson();

  UserPreferences::setPreferenceValue<std::string>( "FarmOptions", json, m_interspec );

  m_optionsChanged.emit( opts );
}//saveToPreferences()

void FarmOptionsWindow::closeAndSave()
{
  saveToPreferences();
  hide();
}


void FarmOptionsWindow::loadFromPreferences()
{
  try
  {
    const std::string json = UserPreferences::preferenceValue<std::string>( "FarmOptions", m_interspec );
    const Farm::FarmOptions opts = Farm::FarmOptions::fromJson( json );
    setOptions( opts );
  }catch( std::exception &e )
  {
    // Use defaults on error
    cerr << "Failed to load FARM preferences:" << e.what() << endl;
    setOptions( Farm::FarmOptions() );
  }
}//loadFromPreferences()


void FarmOptionsWindow::handleEnableChanged()
{
  const bool enabled = m_enableFarm->isChecked();

  // GADRAS controls
  m_enableGadras->setEnabled( enabled );
  const bool gadrasEnabled = enabled && m_enableGadras->isChecked();
  m_gadrasExePath->setEnabled( gadrasEnabled );
  m_synthesizeBackground->setEnabled( gadrasEnabled );

  // RelActCalcAuto controls
  m_enableRelAct->setEnabled( enabled );

  // FRAM controls
  m_enableFram->setEnabled( enabled );
  const bool framEnabled = enabled && m_enableFram->isChecked();
  m_v6Fram->setEnabled( framEnabled );
  m_v7Fram->setEnabled( framEnabled );
  m_framExePath->setEnabled( framEnabled );
  m_framOutputPath->setEnabled( framEnabled );

  // Output controls
  m_writeFertilized->setEnabled( enabled );
}//handleEnableChanged()


void FarmOptionsWindow::validatePathInputs()
{
  // Helper: applies valid/invalid styling to a WLineEdit following the same
  // pattern as DirectorySelector::validatePath().  InvalidPath class is only
  // applied when the field is non-empty (empty == no styling, field is optional).
  auto applyPathStyle = []( Wt::WLineEdit *edit, const bool isValid )
  {
    if( isValid )
    {
      if( edit->hasStyleClass( "DirectorySelectorInvalidPath" ) )
        edit->removeStyleClass( "DirectorySelectorInvalidPath" );
      if( !edit->hasStyleClass( "DirectorySelectorValidPath" ) )
        edit->addStyleClass( "DirectorySelectorValidPath" );
    }else
    {
      if( edit->hasStyleClass( "DirectorySelectorValidPath" ) )
        edit->removeStyleClass( "DirectorySelectorValidPath" );
      if( !edit->hasStyleClass( "DirectorySelectorInvalidPath" ) )
        edit->addStyleClass( "DirectorySelectorInvalidPath" );
    }
  };

  // GADRAS Full Spectrum exe: must be an existing file; empty clears styling (field is optional)
  {
    const std::string path = m_gadrasExePath->text().toUTF8();
    if( path.empty() )
    {
      m_gadrasExePath->removeStyleClass( "DirectorySelectorValidPath" );
      m_gadrasExePath->removeStyleClass( "DirectorySelectorInvalidPath" );
    }else
      applyPathStyle( m_gadrasExePath, SpecUtils::is_file( path ) );
  }

  // FRAM exe: same logic as GADRAS Full Spectrum exe
  {
    const std::string path = m_framExePath->text().toUTF8();
    if( path.empty() )
    {
      m_framExePath->removeStyleClass( "DirectorySelectorValidPath" );
      m_framExePath->removeStyleClass( "DirectorySelectorInvalidPath" );
    }else
      applyPathStyle( m_framExePath, SpecUtils::is_file( path ) );
  }

  // FRAM output path: the target file itself may not exist yet, so we validate
  // that its parent directory exists
  {
    const std::string path = m_framOutputPath->text().toUTF8();
    if( path.empty() )
    {
      m_framOutputPath->removeStyleClass( "DirectorySelectorValidPath" );
      m_framOutputPath->removeStyleClass( "DirectorySelectorInvalidPath" );
    }else
      applyPathStyle( m_framOutputPath, SpecUtils::is_directory( SpecUtils::parent_path( path ) ) );
  }
}//validatePathInputs()

std::optional<std::filesystem::path> FarmOptionsWindow::findLatestFramExe(int requestedMajor)
{
  const char* pf86 = std::getenv("ProgramFiles(x86)");
  if (!pf86) 
  {
    return std::nullopt;
  }
  std::filesystem::path root = pf86;
  std::regex framRegex(R"(^FRAM(\d)(\d+)$)", std::regex::icase);
  std::optional<FramInstall> best;
  for (const auto& entry : std::filesystem::directory_iterator(root)) 
  {
    if (!entry.is_directory()) continue;
    std::string name = entry.path().filename().string();
    std::smatch match;
    if (!std::regex_match(name, match, framRegex)) continue;
    int major = std::stoi(match[1].str());
    int minor = std::stoi(match[2].str());
    if (major != requestedMajor) continue;
    std::string versionText = match[1].str() + match[2].str();
    std::filesystem::path exe = entry.path() / ("FRAM" + versionText + ".exe");
    // Make sure the executable actually exists
    if (!std::filesystem::exists(exe)) continue;
    if (!best || minor > best->minor) 
    {
      best = FramInstall{exe, major, minor};
    }
  }
  if (!best) return std::nullopt;
  return best->path;
}

std::optional<std::filesystem::path> FarmOptionsWindow::findLatestFramOutputDir(int requestedMajor)
{
  std::filesystem::path root = "C:\\FRAMdata";
  if (!std::filesystem::exists(root) || !std::filesystem::is_directory(root)) 
  {
    return std::nullopt;
  }
  std::regex framRegex(R"(^FRAM(\d)(\d+)$)", std::regex::icase);
  std::optional<std::filesystem::path> bestPath;
  int bestMinor = -1;
  for (const auto& entry : std::filesystem::directory_iterator(root)) 
  {
    if (!entry.is_directory()) 
    {
      continue;
    }
    std::string name = entry.path().filename().string();
    std::smatch match;
    if (!std::regex_match(name, match, framRegex)) 
    {
      continue;
    }
    int major = std::stoi(match[1].str());
    int minor = std::stoi(match[2].str());
    if (major != requestedMajor) 
    {
      continue;
    }
    if (minor > bestMinor) 
    {
      bestMinor = minor;
      bestPath = entry.path();
    }
  }
  return bestPath;
}

void FarmOptionsWindow::onFramVersionToggled(Wt::WRadioButton* button) 
{
  if( !button )
    return;

  const int id = m_framVersionGroup->id(button);
  if( id < 0 )
    return;

  // FRAM may not be installed (or we may not be on Windows), in which case leave the paths alone.
  const std::optional<std::filesystem::path> exePath = findLatestFramExe( id + 6 );
  if( exePath )
    m_framExePath->setText( WString::fromUTF8( exePath->string() ) );

  const std::optional<std::filesystem::path> outPath = findLatestFramOutputDir( id + 6 );
  if( outPath )
    m_framOutputPath->setText( WString::fromUTF8( outPath->string() ) );

  validatePathInputs();
}//void onFramVersionToggled(Wt::WRadioButton* button)
