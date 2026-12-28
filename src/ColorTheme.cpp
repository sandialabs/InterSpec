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

#include <map>
#include <cmath>
#include <regex>
#include <chrono>
#include <algorithm>
#include <vector>
#include <string>
#include <iostream>
#include <typeinfo>

#include <Wt/WColor.h>
#include <Wt/WString.h>
#include <Wt/WDateTime.h>
#include <Wt/Json/Value.h>
#include <Wt/Json/Array.h>
#include <Wt/Json/Parser.h>
#include <Wt/Json/Object.h>
#include <Wt/Json/Serializer.h>

#include "InterSpec/AppUtils.h"
#include "InterSpec/ColorTheme.h"
#include "InterSpec/InterSpecUser.h"

#include "SpecUtils/DateTime.h"
#include "SpecUtils/Filesystem.h"
#include "SpecUtils/StringAlgo.h"

using namespace std;
using namespace Wt;

const char * const ColorTheme::sm_color_theme_json_version = "1";
const char * const ColorTheme::sm_dynamic_ref_line_medical_color = "#FF0000";
const char * const ColorTheme::sm_dynamic_ref_line_industrial_color = "#7e7e80";
const char * const ColorTheme::sm_dynamic_ref_line_norm_color = "#39a004";
const char * const ColorTheme::sm_dynamic_ref_line_snm_color = "#ff7600";
const char * const ColorTheme::sm_dynamic_ref_line_common_color = "#0033ff";
const char * const ColorTheme::sm_dynamic_ref_line_other_color = "#8055ef";

namespace
{
  /*
  void minimal_test()
  {
    ColorTheme theme;
    theme.backgroundLine = Wt::WColor(10,11,12,13);
    theme.foregroundLine = Wt::WColor(99,98,97,96);
    theme.referenceLineColorForSources["Th999"] = Wt::WColor(21,22,23,24);
    const std::string themestr = ColorTheme::toJson(theme);
    ColorTheme duplicate;
    ColorTheme::fromJson(themestr, duplicate);
    std::cout << "Original:\n" << themestr << "\n" << std::endl;
    std::cout << "Duplicate:\n" << ColorTheme::toJson(duplicate) << std::endl;
    assert( themestr == ColorTheme::toJson(duplicate) );
  }//void minimal_test()
   */

  /** Adds the `--interspec-<name>: <value>;` declarations found in the CSS file at `filePath`
   to `tokens` (later files override earlier ones).  Does nothing if the file does not exist.
   */
  void add_css_token_declarations( const string &filePath, map<string,string> &tokens )
  {
    if( !SpecUtils::is_file(filePath) )
      return;

    string css;
    try
    {
      css = AppUtils::file_contents( filePath );
    }catch( const std::exception &e )
    {
      // Only cosmetic (the editor shows the theme's default beside each colour), so an unreadable
      //  file must not take the dialog down with it.
      cerr << "Failed to read theme CSS '" << filePath << "': " << e.what() << endl;
      return;
    }

    // Strip comments, so a commented-out declaration is not picked up
    css = std::regex_replace( css, std::regex("/\\*[\\s\\S]*?\\*/"), "" );

    const std::regex declaration( "--interspec-([a-z0-9-]+)\\s*:\\s*([^;{}]+);" );
    const std::sregex_iterator end_it;
    for( std::sregex_iterator it( begin(css), end(css), declaration ); it != end_it; ++it )
    {
      string value = (*it)[2].str();
      SpecUtils::trim( value );
      tokens[(*it)[1].str()] = value;
    }
  }//void add_css_token_declarations(...)
}//namespace


const std::vector<ColorTheme::AppColorToken> &ColorTheme::appColorTokens()
{
  // Same order and grouping as InterSpec_resources/themes/default/default.css.
  static const vector<AppColorToken> tokens{
    // token name,                  legacy JSON key,       i18n stem,            editor group
    { "background-color",          "backgroundColor",     "background",         "surfaces" },
    { "input-background",          "inputBackground",     "input-bg",           "surfaces" },
    { "panel-background",          nullptr,               "panel-bg",           "surfaces" },
    { "header-background",         nullptr,               "header-bg",          "surfaces" },
    { "alt-row-background",        nullptr,               "alt-row-bg",         "surfaces" },
    { "popup-background",          nullptr,               "popup-bg",           "surfaces" },
    { "tooltip-background",        nullptr,               "tooltip-bg",         "surfaces" },
    { "tooltip-text-color",        nullptr,               "tooltip-text",       "surfaces" },
    { "tooltip-border-color",      nullptr,               "tooltip-border",     "surfaces" },
    { "dialog-cover-color",        nullptr,               "dialog-cover",       "surfaces" },
    { "titlebar-background",       nullptr,               "titlebar-bg",        "surfaces" },
    { "titlebar-hover-background", nullptr,               "titlebar-hover-bg",  "surfaces" },
    { "text-color",                "textColor",           "text",               "text" },
    { "label-color",               "labelColor",          "label",              "text" },
    { "secondary-text-color",      nullptr,               "secondary-text",     "text" },
    { "fainter-text-color",        nullptr,               "fainter-text",       "text" },
    { "disabled-text-color",       nullptr,               "disabled-text",      "text" },
    { "disabled-background",       nullptr,               "disabled-bg",        "text" },
    { "border-color",              "borderColor",         "border",             "lines" },
    { "outline-color",             nullptr,               "outline",            "lines" },
    { "link-color",                "linkColor",           "link",               "interactive" },
    { "accent-color",              nullptr,               "accent",             "interactive" },
    { "highlight-background",      nullptr,               "highlight-bg",       "interactive" },
    { "selected-background",       nullptr,               "selected-bg",        "interactive" },
    { "selected-text-color",       nullptr,               "selected-text",      "interactive" },
    { "hover-background",          nullptr,               "hover-bg",           "interactive" },
    { "button-background",         "buttonBackground",    "button-bg",          "interactive" },
    { "button-hover-background",   nullptr,               "button-hover-bg",    "interactive" },
    { "button-border-color",       "buttonBorderColor",   "button-border",      "interactive" },
    { "button-text-color",         "buttonTextColor",     "button-text",        "interactive" },
    { "menubar-background",        "menuBarBackground",   "menubar-bg",         "interactive" },
    { "menubar-active-color",      "menuBarActiveColor",  "menubar-active",     "interactive" },
    { "menubar-hover-color",       "menuBarHoverColor",   "menubar-hover",      "interactive" },
    { "warning-color",             nullptr,               "warning",            "semantic" },
    { "warning-background",        nullptr,               "warning-bg",         "semantic" },
    { "warning-border-color",      nullptr,               "warning-border",     "semantic" },
    { "error-color",               nullptr,               "error",              "semantic" },
    { "error-background",          nullptr,               "error-bg",           "semantic" },
    { "error-border-color",        nullptr,               "error-border",       "semantic" },
    { "success-color",             nullptr,               "success",            "semantic" },
    { "success-background",        nullptr,               "success-bg",         "semantic" },
    { "success-border-color",      nullptr,               "success-border",     "semantic" },
  };

  return tokens;
}//appColorTokens()


const ColorTheme::AppColorToken *ColorTheme::appColorToken( const std::string &name )
{
  for( const AppColorToken &token : appColorTokens() )
  {
    if( name == token.name )
      return &token;
  }

  return nullptr;
}//appColorToken( name )


std::map<std::string,std::string> ColorTheme::cssThemeTokenDefaults( const std::string &resourcesDir,
                                                                    const std::string &cssTheme )
{
  map<string,string> tokens;
  const string themesDir = SpecUtils::append_path( resourcesDir, "themes" );

  const string baseDir = SpecUtils::append_path( themesDir, "default" );
  add_css_token_declarations( SpecUtils::append_path( baseDir, "default.css" ), tokens );

  if( !cssTheme.empty() && !SpecUtils::iequals_ascii(cssTheme, "default") )
  {
    const string themeDir = SpecUtils::append_path( themesDir, cssTheme );
    add_css_token_declarations( SpecUtils::append_path( themeDir, cssTheme + ".css" ), tokens );
  }

  return tokens;
}//cssThemeTokenDefaults(...)


std::vector<std::string> ColorTheme::availableCssThemes( const std::string &resourcesDir )
{
  vector<string> themes{ "default" };

  const string themesDir = SpecUtils::append_path( resourcesDir, "themes" );
  vector<string> dirs = SpecUtils::ls_directories_in_directory( themesDir );
  std::sort( begin(dirs), end(dirs) );

  for( const string &dir : dirs )
  {
    const string name = SpecUtils::filename( dir );
    const string cssFile = SpecUtils::append_path( SpecUtils::append_path(themesDir, name), name + ".css" );
    if( (name != "default") && SpecUtils::is_file(cssFile) )
      themes.push_back( name );
  }

  return themes;
}//availableCssThemes(...)


std::shared_ptr<const ColorTheme> ColorTheme::themeForImage( const std::shared_ptr<const ColorTheme> &theme,
                                                             const std::string &resourcesDir )
{
  if( !theme || !theme->spectrumChartBackground.isDefault() || !theme->spectrumChartMargins.isDefault() )
    return theme;

  const string token = "background-color";
  string color;
  const map<string,WColor>::const_iterator app_color = theme->appColors.find( token );
  if( (app_color != end(theme->appColors)) && !app_color->second.isDefault() )
    color = app_color->second.cssText();
  else
    color = cssThemeTokenDefaults( resourcesDir, theme->nonChartAreaTheme )[token];

  // The light theme's "white" is what images have anyway; and paint devices need colors with numeric values.
  if( !SpecUtils::istarts_with( color, "#" ) && !SpecUtils::istarts_with( color, "rgb" ) )
    return theme;

  const auto image_theme = make_shared<ColorTheme>( *theme );
  image_theme->spectrumChartBackground = colorFromText( color );
  return image_theme;
}//themeForImage(...)


std::string ColorTheme::predefinedThemeName( const PredefinedColorTheme theme )
{
  switch( theme )
  {
    case DefaultColorTheme: return "default";
    case DarkColorTheme: return "dark";
    case NumPredefinedColorTheme: return "NumPredefinedColorTheme";
  }
  return "InvalidPredefinedColorTheme";
}//std::string ColorTheme::predefinedThemeName( const PredefinedColorTheme theme )


std::unique_ptr<ColorTheme> ColorTheme::predefinedTheme( const PredefinedColorTheme theme )
{
  unique_ptr<ColorTheme> themePtr;
  
  switch( theme )
  {
    case DefaultColorTheme:
      themePtr.reset( new ColorTheme() );
      break;
      
    case DarkColorTheme:
    {
      const string darkJson = R"delim(
      {
        "JsonVersion" : "1",
        "created" : "2018-12-24T07:02:39+0000",
        "defaultPeakLineColor" : "#cecfd0",
        "description" : "Dark InterSpec color scheme.",
        "modified" : "2018-12-26T02:58:03+0000",
        "name" : "Dark",
        "nonChartArea": { "cssTheme" : "dark" },
        "peaksTakeOnReferenceLineColor" : true,
        "referenceLines" : {
          "lineColors" : ["#c0c0c0", "#ffff99", "#b8d9f0", "#9933FF", "#FF66FF", "#CC3333", "#FF6633", "#FFFF99", "#CCFFCC", "#0000CC", "#666666", "#003333"],
          "specificSources" : {
            "Ba131" : "rgb(192,192,192)",
            "background" : "#967f55"
          },
          "dynamicRefLineMedicalColor" : "#FF0000",
          "dynamicRefLineIndustrialColor" : "#D7D7DA", 
          "dynamicRefLineNormColor" : "#39a004",
          "dynamicRefLineSnmColor" : "#ff7600",
          "dynamicRefLineCommonColor" : "#9da2f2",
          "dynamicRefLineOtherColor" : "#8055ef"
        },
        "spectrum" : {
          "axisLines" : "#cfced2",
          "backgroundColor" : "#a9ebdd",
          "chartText" : "#cfced2",
          "foregroundColor" : "#cfced2",
          "secondaryColor" : "#fd8273"
        },
        "timeChart" : {
          "axisLines" : "#cfced2",
          "backgroundHighlightColor" : "rgb(0,255,255)",
          "chartText" : "#cfced2",
          "foregroundHighlightColor" : "#f6f6ad",
          "gammaLine" : "#cfced2",
          "neutronLine" : "rgb(0,128,0)",
          "occIndicatorLines" : "rgb(128,128,128)",
          "secondaryHighlightColor" : "rgb(0,128,0)"
        }
      }
      )delim";
      
      themePtr.reset( new ColorTheme() );
      fromJson( darkJson, *themePtr );
      
      break;
    }//case DarkColorTheme:
      
    case NumPredefinedColorTheme:
      break;
  }
  
  if( themePtr )
    themePtr->dbIndex = -static_cast<long long>( theme );
  
  return themePtr;
}//predefinedTheme(...)


vector<unique_ptr<ColorTheme>> ColorTheme::predefinedThemes()
{
	vector<unique_ptr<ColorTheme>> answer;
  
  for( PredefinedColorTheme t = DefaultColorTheme;
      t < NumPredefinedColorTheme;
      t = PredefinedColorTheme(t+1) )
	answer.push_back( predefinedTheme(t) );
  
	return answer;
}

ColorTheme::ColorTheme()
{
  dbIndex = -1;

  theme_name = "Default";
  theme_description = "Default InterSpec color scheme.";
  creation_time = WDateTime( WDate(2018,11,1), WTime(22,56) );  //when I originally created this class
  modified_time = WDateTime( WDate(2022,8,3), WTime(14,00) );   //when I slightly modified it

  // The base (light) CSS theme is always loaded, and `appColors` stays empty: the app colours
  //  come from InterSpec_resources/themes/default/default.css unless a theme overrides them.
  nonChartAreaTheme = "";

  foregroundLine = Wt::WColor(0x00, 0x00, 0x00); //Wt::Wt::StandardColor::Black
  backgroundLine = Wt::WColor(0x00, 0xff, 0xff); //Wt::GlobalColor::cyan
  secondaryLine = Wt::WColor(0x00, 0x80, 0x00);  //Wt::Wt::StandardColor::DarkGreen
  
  timeHistoryForegroundHighlight = Wt::WColor( 255, 255, 0, 155 );
  timeHistoryBackgroundHighlight = Wt::WColor( 0, 255, 255, 75 );
  timeHistorySecondaryHighlight = Wt::WColor( 0, 128, 0, 75 );
  
  defaultPeakLine = WColor( 0, 51, 255 );
  
  spectrumAxisLines = WColor( Wt::StandardColor::Black );
  spectrumChartBackground = WColor();
  spectrumChartMargins = WColor();
  spectrumChartText = WColor( Wt::StandardColor::Black );
  
  spectrumPeakLabelSize = WString();
  spectrumPeakLabelRotation = 0.0;
  spectrumLogYAxisMin = 0.1;
  
  timeChartGammaLine = WColor( Wt::StandardColor::Black );
  timeChartNeutronLine = Wt::WColor( Wt::StandardColor::DarkGreen );
  
  timeAxisLines = WColor( Wt::StandardColor::Black );
  timeChartBackground = WColor();
  timeChartMargins = WColor();
  timeChartText = WColor( Wt::StandardColor::Black );
  
  occupancyIndicatorLines = WColor( 128, 128, 128 ); //alpha channel of 75
  
  peaksTakeOnReferenceLineColor = true;
  referenceLineColor = std::vector<Wt::WColor>{
    {"#00b9ff"},
    {"#006600"},
    {"#cc3333"},
    {"#9933FF"},
    {"#FF66FF"},
    {"#830808"},
    {"#FF6633"},
    {"#F1C232"},
    {"#CCFFCC"},
    {"#0000CC"},
    {"#666666"},
    {"#003333"}
  };
  
  referenceLineColorForSources["Ba131"] = WColor( "#800080" ); //Just an example
  referenceLineColorForSources["background"] = WColor( "#967f55" );  //brownish
  
  dynamicRefLineMedicalColor = WColor( sm_dynamic_ref_line_medical_color );
  dynamicRefLineIndustrialColor = WColor( sm_dynamic_ref_line_industrial_color );
  dynamicRefLineNormColor = WColor( sm_dynamic_ref_line_norm_color );
  dynamicRefLineSnmColor = WColor( sm_dynamic_ref_line_snm_color );
  dynamicRefLineCommonColor = WColor( sm_dynamic_ref_line_common_color );
  dynamicRefLineOtherColor = WColor( sm_dynamic_ref_line_other_color );
}//ColorTheme() constructor


std::string ColorTheme::toJson( const ColorTheme &info )
{
  Json::Object base;
  base["JsonVersion"] = WString(sm_color_theme_json_version);
  base["name"] = info.theme_name;
  base["description"] = info.theme_description;
  base["created"] = info.creation_time.toString( "yyyy-MM-ddThh:mm:ssZ" ); //"2018-11-01T22:56:00+0000"
  base["modified"] = info.modified_time.toString( "yyyy-MM-ddThh:mm:ssZ" );
  
  
  Json::Object &nonChartArea = base["nonChartArea"] = Json::Value(Json::Type::Object);
  if( info.nonChartAreaTheme.empty() )
    nonChartArea["cssTheme"] = WString("default");
  else
    nonChartArea["cssTheme"] = WString( info.nonChartAreaTheme );

  // Only explicit overrides are written, keyed by CSS token name.  Alpha is kept, since the
  //  hover/highlight colours are translucent.
  for( const auto &nameAndColor : info.appColors )
  {
    if( !nameAndColor.second.isDefault() )
      nonChartArea[nameAndColor.first] = WString( nameAndColor.second.cssText(true) );
  }

  Json::Object &spectrum = base["spectrum"] = Json::Value(Json::Type::Object);
  if( !info.foregroundLine.isDefault() )
    spectrum["foregroundColor"] = WString( info.foregroundLine.cssText(false) );
  if( !info.backgroundLine.isDefault() )
    spectrum["backgroundColor"] = WString( info.backgroundLine.cssText(false) );
  if( !info.secondaryLine.isDefault() )
    spectrum["secondaryColor"] = WString( info.secondaryLine.cssText(false) );
  if( !info.spectrumAxisLines.isDefault() )
   spectrum["axisLines"] = WString( info.spectrumAxisLines.cssText(false) );
  if( !info.spectrumChartBackground.isDefault() )
    spectrum["chartBackground"] = WString( info.spectrumChartBackground.cssText(false) );
  if( !info.spectrumChartMargins.isDefault() )
    spectrum["chartMargins"] = WString( info.spectrumChartMargins.cssText(false) );
  if( !info.spectrumChartText.isDefault() )
    spectrum["chartText"] = WString( info.spectrumChartText.cssText(false) );
  if( !info.spectrumPeakLabelSize.empty() )
    spectrum["peakLabelSize"] = info.spectrumPeakLabelSize;
  if( info.spectrumPeakLabelRotation != 0.0 )
    spectrum["peakLabelRotation"] = info.spectrumPeakLabelRotation;
  if( info.spectrumLogYAxisMin > 0.0 )
    spectrum["logYAxisMin"] = info.spectrumLogYAxisMin;
  
  // The highlight colours are translucent, so keep their alpha
  Json::Object &timechart = base["timeChart"] = Json::Value(Json::Type::Object);
  if( !info.timeHistoryForegroundHighlight.isDefault() )
    timechart["foregroundHighlightColor"] = WString( info.timeHistoryForegroundHighlight.cssText(true) );
  if( !info.timeHistoryBackgroundHighlight.isDefault() )
    timechart["backgroundHighlightColor"] = WString( info.timeHistoryBackgroundHighlight.cssText(true) );
  if( !info.timeHistorySecondaryHighlight.isDefault() )
    timechart["secondaryHighlightColor"] = WString( info.timeHistorySecondaryHighlight.cssText(true) );
  if( !info.timeChartGammaLine.isDefault() )
    timechart["gammaLine"] = WString( info.timeChartGammaLine.cssText(false) );
  if( !info.timeChartNeutronLine.isDefault() )
    timechart["neutronLine"] = WString( info.timeChartNeutronLine.cssText(false) );
  if( !info.timeAxisLines.isDefault() )
    timechart["axisLines"] = WString( info.timeAxisLines.cssText(false) );
  if( !info.timeChartBackground.isDefault() )
    timechart["chartBackground"] = WString( info.timeChartBackground.cssText(false) );
  if( !info.timeChartMargins.isDefault() )
    timechart["chartMargins"] = WString( info.timeChartMargins.cssText(false) );
  if( !info.timeChartText.isDefault() )
    timechart["chartText"] = WString( info.timeChartText.cssText(false) );
  if( !info.occupancyIndicatorLines.isDefault() )
    timechart["occIndicatorLines"] = WString( info.occupancyIndicatorLines.cssText(false) );
  
  
  base["peaksTakeOnReferenceLineColor"] = info.peaksTakeOnReferenceLineColor;
  if( !info.defaultPeakLine.isDefault() )
    base["defaultPeakLineColor"] = WString( info.defaultPeakLine.cssText(false) );
  
  // Always create the referenceLines object since we may need it for dynamic ref line colors
  Json::Object &refLines = base["referenceLines"] = Json::Value(Json::Type::Object);
  
  // Add dynamic reference line colors to the referenceLines section
  if( !info.dynamicRefLineMedicalColor.isDefault() )
    refLines["dynamicRefLineMedicalColor"] = WString( info.dynamicRefLineMedicalColor.cssText(false) );
  if( !info.dynamicRefLineIndustrialColor.isDefault() )
    refLines["dynamicRefLineIndustrialColor"] = WString( info.dynamicRefLineIndustrialColor.cssText(false) );
  if( !info.dynamicRefLineNormColor.isDefault() )
    refLines["dynamicRefLineNormColor"] = WString( info.dynamicRefLineNormColor.cssText(false) );
  if( !info.dynamicRefLineSnmColor.isDefault() )
    refLines["dynamicRefLineSnmColor"] = WString( info.dynamicRefLineSnmColor.cssText(false) );
  if( !info.dynamicRefLineCommonColor.isDefault() )
    refLines["dynamicRefLineCommonColor"] = WString( info.dynamicRefLineCommonColor.cssText(false) );
  if( !info.dynamicRefLineOtherColor.isDefault() )
    refLines["dynamicRefLineOtherColor"] = WString( info.dynamicRefLineOtherColor.cssText(false) );
  
  // Both lists are written even when empty, since #fromJson uses the default entries for a missing list.
  Json::Array &lineColors = refLines["lineColors"] = Json::Value(Json::Type::Array);
  for( const auto &c : info.referenceLineColor )
    lineColors.push_back( WString(c.cssText(false)) );
  
  Json::Object &srcs = refLines["specificSources"] = Json::Value(Json::Type::Object);
  for( const auto &p : info.referenceLineColorForSources )
    srcs[p.first] = WString( p.second.cssText(true) );
  
  return Json::serialize( base );
}//string toJson( const ColorThemeInfo &info )


Wt::WColor ColorTheme::colorFromText( const std::string &str )
{
  if( str.empty() )
    return Wt::WColor();

  for( const char c : str )
  {
    const bool ok = ((c >= 'a') && (c <= 'z')) || ((c >= 'A') && (c <= 'Z')) || ((c >= '0') && (c <= '9'))
                    || (std::string( "#(),.% -" ).find( c ) != std::string::npos);
    if( !ok )
    {
      std::cerr << "ColorTheme: ignoring invalid colour '" << str << "'" << std::endl;
      return Wt::WColor();
    }
  }//for( loop over characters )
  return Wt::WColor( Wt::WString::fromUTF8( str ) );
}//colorFromText(...)


namespace
{
  /** The color names of CSS, as 0xRRGGBB.  "transparent" is not here, so it keeps its name. */
  const map<string,int> &css_color_names()
  {
    static const map<string,int> names{
      { "aliceblue", 0xF0F8FF }, { "antiquewhite", 0xFAEBD7 }, { "aqua", 0x00FFFF }, { "aquamarine", 0x7FFFD4 },
      { "azure", 0xF0FFFF }, { "beige", 0xF5F5DC }, { "bisque", 0xFFE4C4 }, { "black", 0x000000 },
      { "blanchedalmond", 0xFFEBCD }, { "blue", 0x0000FF }, { "blueviolet", 0x8A2BE2 }, { "brown", 0xA52A2A },
      { "burlywood", 0xDEB887 }, { "cadetblue", 0x5F9EA0 }, { "chartreuse", 0x7FFF00 }, { "chocolate", 0xD2691E },
      { "coral", 0xFF7F50 }, { "cornflowerblue", 0x6495ED }, { "cornsilk", 0xFFF8DC }, { "crimson", 0xDC143C },
      { "cyan", 0x00FFFF }, { "darkblue", 0x00008B }, { "darkcyan", 0x008B8B }, { "darkgoldenrod", 0xB8860B },
      { "darkgray", 0xA9A9A9 }, { "darkgreen", 0x006400 }, { "darkgrey", 0xA9A9A9 }, { "darkkhaki", 0xBDB76B },
      { "darkmagenta", 0x8B008B }, { "darkolivegreen", 0x556B2F }, { "darkorange", 0xFF8C00 },
      { "darkorchid", 0x9932CC }, { "darkred", 0x8B0000 }, { "darksalmon", 0xE9967A },
      { "darkseagreen", 0x8FBC8F }, { "darkslateblue", 0x483D8B }, { "darkslategray", 0x2F4F4F },
      { "darkslategrey", 0x2F4F4F }, { "darkturquoise", 0x00CED1 }, { "darkviolet", 0x9400D3 },
      { "deeppink", 0xFF1493 }, { "deepskyblue", 0x00BFFF }, { "dimgray", 0x696969 }, { "dimgrey", 0x696969 },
      { "dodgerblue", 0x1E90FF }, { "firebrick", 0xB22222 }, { "floralwhite", 0xFFFAF0 },
      { "forestgreen", 0x228B22 }, { "fuchsia", 0xFF00FF }, { "gainsboro", 0xDCDCDC }, { "ghostwhite", 0xF8F8FF },
      { "gold", 0xFFD700 }, { "goldenrod", 0xDAA520 }, { "gray", 0x808080 }, { "green", 0x008000 },
      { "greenyellow", 0xADFF2F }, { "grey", 0x808080 }, { "honeydew", 0xF0FFF0 }, { "hotpink", 0xFF69B4 },
      { "indianred", 0xCD5C5C }, { "indigo", 0x4B0082 }, { "ivory", 0xFFFFF0 }, { "khaki", 0xF0E68C },
      { "lavender", 0xE6E6FA }, { "lavenderblush", 0xFFF0F5 }, { "lawngreen", 0x7CFC00 },
      { "lemonchiffon", 0xFFFACD }, { "lightblue", 0xADD8E6 }, { "lightcoral", 0xF08080 },
      { "lightcyan", 0xE0FFFF }, { "lightgoldenrodyellow", 0xFAFAD2 }, { "lightgray", 0xD3D3D3 },
      { "lightgreen", 0x90EE90 }, { "lightgrey", 0xD3D3D3 }, { "lightpink", 0xFFB6C1 },
      { "lightsalmon", 0xFFA07A }, { "lightseagreen", 0x20B2AA }, { "lightskyblue", 0x87CEFA },
      { "lightslategray", 0x778899 }, { "lightslategrey", 0x778899 }, { "lightsteelblue", 0xB0C4DE },
      { "lightyellow", 0xFFFFE0 }, { "lime", 0x00FF00 }, { "limegreen", 0x32CD32 }, { "linen", 0xFAF0E6 },
      { "magenta", 0xFF00FF }, { "maroon", 0x800000 }, { "mediumaquamarine", 0x66CDAA },
      { "mediumblue", 0x0000CD }, { "mediumorchid", 0xBA55D3 }, { "mediumpurple", 0x9370DB },
      { "mediumseagreen", 0x3CB371 }, { "mediumslateblue", 0x7B68EE }, { "mediumspringgreen", 0x00FA9A },
      { "mediumturquoise", 0x48D1CC }, { "mediumvioletred", 0xC71585 }, { "midnightblue", 0x191970 },
      { "mintcream", 0xF5FFFA }, { "mistyrose", 0xFFE4E1 }, { "moccasin", 0xFFE4B5 }, { "navajowhite", 0xFFDEAD },
      { "navy", 0x000080 }, { "oldlace", 0xFDF5E6 }, { "olive", 0x808000 }, { "olivedrab", 0x6B8E23 },
      { "orange", 0xFFA500 }, { "orangered", 0xFF4500 }, { "orchid", 0xDA70D6 }, { "palegoldenrod", 0xEEE8AA },
      { "palegreen", 0x98FB98 }, { "paleturquoise", 0xAFEEEE }, { "palevioletred", 0xDB7093 },
      { "papayawhip", 0xFFEFD5 }, { "peachpuff", 0xFFDAB9 }, { "peru", 0xCD853F }, { "pink", 0xFFC0CB },
      { "plum", 0xDDA0DD }, { "powderblue", 0xB0E0E6 }, { "purple", 0x800080 }, { "rebeccapurple", 0x663399 },
      { "red", 0xFF0000 }, { "rosybrown", 0xBC8F8F }, { "royalblue", 0x4169E1 }, { "saddlebrown", 0x8B4513 },
      { "salmon", 0xFA8072 }, { "sandybrown", 0xF4A460 }, { "seagreen", 0x2E8B57 }, { "seashell", 0xFFF5EE },
      { "sienna", 0xA0522D }, { "silver", 0xC0C0C0 }, { "skyblue", 0x87CEEB }, { "slateblue", 0x6A5ACD },
      { "slategray", 0x708090 }, { "slategrey", 0x708090 }, { "snow", 0xFFFAFA }, { "springgreen", 0x00FF7F },
      { "steelblue", 0x4682B4 }, { "tan", 0xD2B48C }, { "teal", 0x008080 }, { "thistle", 0xD8BFD8 },
      { "tomato", 0xFF6347 }, { "turquoise", 0x40E0D0 }, { "violet", 0xEE82EE }, { "wheat", 0xF5DEB3 },
      { "white", 0xFFFFFF }, { "whitesmoke", 0xF5F5F5 }, { "yellow", 0xFFFF00 }, { "yellowgreen", 0x9ACD32 }
    };

    return names;
  }//css_color_names()

  /** Fills in the red, green, blue, and alpha of, e.g., "rgb(r, g, b)", "rgb(r g b / alpha)", "hsl(h, s%, l%)" or
   "hsla(h, s%, l%, alpha)", in lower case; returns false if `text` is something else.
   */
  bool parse_color_function( const string &text, Wt::WColor &color )
  {
    vector<string> fields;
    SpecUtils::split( fields, text, "(), /" );
    if( (fields.size() != 4) && (fields.size() != 5) )
      return false;

    const bool is_rgb = ((fields[0] == "rgb") || (fields[0] == "rgba"));
    if( !is_rgb && (fields[0] != "hsl") && (fields[0] != "hsla") )
      return false;

    double vals[4] = { 0.0, 0.0, 0.0, 1.0 };
    for( size_t i = 1; i < fields.size(); ++i )
    {
      string &field = fields[i];
      const bool percent = (field.back() == '%');
      if( percent )
        field.pop_back();
      if( !SpecUtils::parse_double( field.c_str(), field.size(), vals[i-1] ) || IsNan(vals[i-1]) || IsInf(vals[i-1]) )
        return false;
      if( is_rgb && (i < 4) )
        vals[i-1] = std::clamp( (percent ? (vals[i-1] * 255 / 100) : vals[i-1]), 0.0, 255.0 );
      else if( percent || (i == 2) || (i == 3) )  //saturation and lightness are always percents
        vals[i-1] /= 100.0;
    }//for( loop over fields )

    const int alpha = static_cast<int>( std::round( 255.0*std::clamp( vals[3], 0.0, 1.0 ) ) );
    if( is_rgb )
    {
      // Wt does not round these either
      color = Wt::WColor( static_cast<int>(vals[0]), static_cast<int>(vals[1]), static_cast<int>(vals[2]), alpha );
      return true;
    }

    const double hue = std::fmod( std::fmod( vals[0], 360.0 ) + 360.0, 360.0 );
    const double saturation = std::clamp( vals[1], 0.0, 1.0 );
    const double lightness = std::clamp( vals[2], 0.0, 1.0 );

    // The conversion given in the CSS Color specification
    const auto channel = [hue, saturation, lightness]( const double n ) -> int {
      const double k = std::fmod( n + hue/30.0, 12.0 );
      const double a = saturation * std::min( lightness, 1.0 - lightness );
      const double value = lightness - a*std::max( -1.0, std::min( {k - 3.0, 9.0 - k, 1.0} ) );
      return static_cast<int>( std::round( 255.0*value ) );
    };

    color = Wt::WColor( channel(0.0), channel(8.0), channel(4.0), alpha );
    return true;
  }//bool parse_color_function(...)
}//namespace


Wt::WColor ColorTheme::withRgb( const Wt::WColor &color )
{
  if( color.name().empty() )
    return color;

  const string text = SpecUtils::to_lower_ascii_copy( SpecUtils::trim_copy( color.name().toUTF8() ) );

  const map<string,int>::const_iterator pos = css_color_names().find( text );
  if( pos != end(css_color_names()) )
    return Wt::WColor( (pos->second >> 16) & 0xFF, (pos->second >> 8) & 0xFF, pos->second & 0xFF );

  Wt::WColor answer;
  if( !parse_color_function( text, answer ) )
    return color;

  // Wt reads "rgb(1, 2, 3)" itself, but not, e.g., "RGB(1, 2, 3)" or "rgb(1 2 3)"
  const bool wt_read_it = SpecUtils::starts_with( text, "rgb" ) && (answer.red() == color.red())
                          && (answer.green() == color.green()) && (answer.blue() == color.blue())
                          && (answer.alpha() == color.alpha());
  return wt_read_it ? color : answer;
}//withRgb(...)


bool ColorTheme::isVisible( const Wt::WColor &color )
{
  return !color.isDefault() && color.alpha()
         && !SpecUtils::iequals_ascii( SpecUtils::trim_copy( color.name().toUTF8() ), "transparent" );
}//isVisible(...)


Wt::WColor ColorTheme::forPainting( const Wt::WColor &color )
{
  return (color.isDefault() || isVisible( color )) ? withRgb( color ) : Wt::WColor( 0, 0, 0, 0 );
}//forPainting(...)


bool ColorTheme::sameRgb( const Wt::WColor &lhs, const Wt::WColor &rhs )
{
  const Wt::WColor l = withRgb( lhs ), r = withRgb( rhs );
  return (l.red() == r.red()) && (l.green() == r.green()) && (l.blue() == r.blue());
}//sameRgb(...)


namespace
{
  Wt::WColor color_from_text( const Wt::WString &text )
  {
    return ColorTheme::withRgb( ColorTheme::colorFromText( text.toUTF8() ) );
  }
}//namespace


void ColorTheme::fromJson( const std::string &json, ColorTheme &info )
{
  info = ColorTheme();
  
  Json::Value baseValue;
  try
  {
    Json::parse( json, baseValue );  //Throws ParseError on failure
  }catch( Wt::Json::ParseError &e )
  {
    throw runtime_error( "Invalid JSON: " + string(e.what()) );
  }
  
  Json::Object &base = baseValue;
  
  auto &nameval = base.get("name");
  if( nameval.type() != Json::Type::String )//required!
    throw runtime_error( "JSON didnt contain string required property 'name'" );
  
  info.theme_name = nameval;
  if( base.contains("description") )
    info.theme_description = base.get("description");
  
  if( base.contains("created") )
  {
    const WString &createdstr = static_cast<const WString &>( base["created"] );
    //For some reason
    //info.creation_time = WDateTime::fromString( createdstr, "yyyy-MM-ddThh:mm:ssZ" );
    const SpecUtils::time_point_t created_time = SpecUtils::time_from_string( createdstr.toUTF8() );
    info.creation_time = WDateTime::fromTime_t( chrono::system_clock::to_time_t( created_time ) );
  }
  if( base.contains("modified") )
  {
    const WString &modifiedstr = static_cast<const WString &>( base["modified"] );
    //info.modified_time = WDateTime::fromString( modifiedstr, "yyyy-MM-ddThh:mm:ssZ" );
    const SpecUtils::time_point_t mod_time = SpecUtils::time_from_string( modifiedstr.toUTF8() );
    info.modified_time = WDateTime::fromTime_t( chrono::system_clock::to_time_t( mod_time ) );
  }
  
  
  info.nonChartAreaTheme = "";
  info.appColors.clear();
  const Json::Value &nonChartArea = base.get("nonChartArea");
  if( nonChartArea.type() == Json::Type::Object )
  {
    const Json::Object &nonChartAreaObj = nonChartArea;
    const Json::Value &cssThemeVal = nonChartAreaObj.get("cssTheme");  //Null if not specified, giving the base theme

    string val;
    if( cssThemeVal.type() == Wt::Json::Type::String )
    {
      if( cssThemeVal.hasType( typeid(Wt::WString) ) )
       val = static_cast<const WString &>(cssThemeVal).toUTF8();
      else if( cssThemeVal.hasType(typeid(std::string)) )
        val = static_cast<const std::string &>(cssThemeVal);
      else
        cout << "Json type is not string" << endl;
    }else if( !cssThemeVal.isNull() )
      cout << "CssThemeVal is type " << static_cast<int>(cssThemeVal.type()) << endl;

    // "default" is the always-loaded base theme, which is represented by an empty name
    if( SpecUtils::iequals_ascii(val, "default") )
      val = "";

    info.nonChartAreaTheme = val;

    // Only the colours the JSON lists become overrides; the rest keep the CSS theme's values.
    //  Older versions of InterSpec wrote camelCase keys, so those are accepted too.
    for( const AppColorToken &token : appColorTokens() )
    {
      const char *key = nullptr;
      if( nonChartAreaObj.contains(token.name) )
        key = token.name;
      else if( token.legacyJsonKey && nonChartAreaObj.contains(token.legacyJsonKey) )
        key = token.legacyJsonKey;

      if( !key )
        continue;

      const string colorStr = static_cast<const WString &>(nonChartAreaObj.get(key)).toUTF8();
      if( !colorStr.empty() )
        info.appColors[token.name] = colorFromText( colorStr );  //only used as CSS text
    }//for( const AppColorToken &token : appColorTokens() )
  }//if( nonChartArea is an object )
  
  if( base.contains("spectrum") /*&& base["spectrum"].type()==Json::Type::Object*/ )
  {
    Json::Object &spectrum = base["spectrum"];
    if( spectrum.contains("foregroundColor") )
      info.foregroundLine = color_from_text( spectrum["foregroundColor"] );
    if( spectrum.contains("backgroundColor") )
      info.backgroundLine = color_from_text( spectrum["backgroundColor"] );
    if( spectrum.contains("secondaryColor") )
      info.secondaryLine = color_from_text( spectrum["secondaryColor"] );
    if( spectrum.contains("axisLines") )
      info.spectrumAxisLines = color_from_text( spectrum["axisLines"] );
    if( spectrum.contains("chartBackground") )
      info.spectrumChartBackground = color_from_text( spectrum["chartBackground"] );
    if( spectrum.contains("chartMargins") )
      info.spectrumChartMargins = color_from_text( spectrum["chartMargins"] );
    if( spectrum.contains("chartText") )
      info.spectrumChartText = color_from_text( spectrum["chartText"] );
    if( spectrum.contains("peakLabelSize") )
      info.spectrumPeakLabelSize = spectrum["peakLabelSize"];
    if( spectrum.contains("peakLabelRotation") )
      info.spectrumPeakLabelRotation = spectrum["peakLabelRotation"];
    if( spectrum.contains("logYAxisMin") )
    {
      info.spectrumLogYAxisMin = spectrum["logYAxisMin"];
      if( info.spectrumLogYAxisMin <= 0.0 || IsNan(info.spectrumLogYAxisMin) || IsInf(info.spectrumLogYAxisMin) )
        info.spectrumLogYAxisMin = 0.1;
    }//
  }//if( spectrum node )
  
  if( base.contains("timeChart") )
  {
    Json::Object &timechart = base["timeChart"];
    
    // `WColor::cssText(false)` gives back the text a colour was made from, alpha included, but the time chart
    //  relies on it leaving the alpha out (it draws highlights with an opacity of its own); so a translucent
    //  colour is made from its components, the same as the default highlight colours are.
    const auto highlight_color = []( const WString &text ) -> WColor {
      const WColor color = color_from_text( text );
      if( color.alpha() == 255 )
        return color;
      return WColor( color.red(), color.green(), color.blue(), color.alpha() );
    };
    
    if( timechart.contains("foregroundHighlightColor") )
      info.timeHistoryForegroundHighlight = highlight_color( timechart["foregroundHighlightColor"] );
    if( timechart.contains("backgroundHighlightColor") )
      info.timeHistoryBackgroundHighlight = highlight_color( timechart["backgroundHighlightColor"] );
    if( timechart.contains("secondaryHighlightColor") )
      info.timeHistorySecondaryHighlight = highlight_color( timechart["secondaryHighlightColor"] );
    if( timechart.contains("gammaLine") )
      info.timeChartGammaLine = color_from_text( timechart["gammaLine"] );
    if( timechart.contains("neutronLine") )
      info.timeChartNeutronLine = color_from_text( timechart["neutronLine"] );
    if( timechart.contains("axisLines") )
      info.timeAxisLines = color_from_text( timechart["axisLines"] );
    if( timechart.contains("chartBackground") )
      info.timeChartBackground = color_from_text( timechart["chartBackground"] );
    if( timechart.contains("chartMargins") )
      info.timeChartMargins = color_from_text( timechart["chartMargins"] );
    if( timechart.contains("chartText") )
      info.timeChartText = color_from_text( timechart["chartText"] );
    if( timechart.contains("occIndicatorLines") )
      info.occupancyIndicatorLines = color_from_text( timechart["occIndicatorLines"] );
  }//if( timeChart node )
  
  
  if( base.contains("peaksTakeOnReferenceLineColor") )
    info.peaksTakeOnReferenceLineColor = base["peaksTakeOnReferenceLineColor"];
  
  if( base.contains("defaultPeakLineColor") )
    info.defaultPeakLine = color_from_text( base["defaultPeakLineColor"] );
  
  // Set default values for dynamic reference line colors
  info.dynamicRefLineMedicalColor = WColor( sm_dynamic_ref_line_medical_color );
  info.dynamicRefLineIndustrialColor = WColor( sm_dynamic_ref_line_industrial_color );
  info.dynamicRefLineNormColor = WColor( sm_dynamic_ref_line_norm_color );
  info.dynamicRefLineSnmColor = WColor( sm_dynamic_ref_line_snm_color );
  info.dynamicRefLineCommonColor = WColor( sm_dynamic_ref_line_common_color );
  info.dynamicRefLineOtherColor = WColor( sm_dynamic_ref_line_other_color );
  
  if( base.contains("referenceLines") )
  {
    Json::Object &refLines = base["referenceLines"];
    
    // Check for dynamic reference line colors
    if( refLines.contains("dynamicRefLineMedicalColor") )
      info.dynamicRefLineMedicalColor = color_from_text( refLines["dynamicRefLineMedicalColor"] );
    if( refLines.contains("dynamicRefLineIndustrialColor") )
      info.dynamicRefLineIndustrialColor = color_from_text( refLines["dynamicRefLineIndustrialColor"] );
    if( refLines.contains("dynamicRefLineNormColor") )
      info.dynamicRefLineNormColor = color_from_text( refLines["dynamicRefLineNormColor"] );
    if( refLines.contains("dynamicRefLineSnmColor") )
      info.dynamicRefLineSnmColor = color_from_text( refLines["dynamicRefLineSnmColor"] );
    if( refLines.contains("dynamicRefLineCommonColor") )
      info.dynamicRefLineCommonColor = color_from_text( refLines["dynamicRefLineCommonColor"] );
    if( refLines.contains("dynamicRefLineOtherColor") )
      info.dynamicRefLineOtherColor = color_from_text( refLines["dynamicRefLineOtherColor"] );
    
    if( refLines.contains("lineColors") )
    {
      info.referenceLineColor.clear();
      const Json::Array &lineColors = refLines["lineColors"];
      
      for( const auto &c : lineColors )
        info.referenceLineColor.push_back( color_from_text( c ) );
    }
    
    if( refLines.contains("specificSources") )
    {
      info.referenceLineColorForSources.clear();
      const Json::Object &srcs = refLines["specificSources"];
      for( const auto &p : srcs )
        info.referenceLineColorForSources[p.first] = color_from_text( p.second );
    }
  }//if( referenceLines node )
}//void fromJson( const std::string &json, ColorThemeInfo &info )


void ColorTheme::setFromDataBase( const ColorThemeInfo &db )
{
  ColorTheme::fromJson( db.json_data, *this );
  
  //this->dbIndex = [this isnt correct] db.user.id();
  
  //Should check if values from JSON match from ColorThemeInfo, but whatever for now.
  this->theme_name = db.theme_name;
  this->theme_description = db.theme_description;
  this->creation_time = db.creation_time;
  this->modified_time = db.modified_time;
}//void setFromDataBase( const ColorThemeInfo &db )
  

void ColorTheme::setToDataBase( ColorThemeInfo &db ) const
{
  db.json_data = ColorTheme::toJson( *this );
  db.theme_name = this->theme_name;
  db.theme_description = this->theme_description;
  db.creation_time = this->creation_time;
  db.modified_time = this->modified_time;
}//void setToDataBase( ColorThemeInfo &db ) const
