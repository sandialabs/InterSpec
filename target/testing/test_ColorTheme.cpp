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

// Must be defined before Windows.h (or any header that includes it) is included; see CLAUDE.md.
#ifdef _WIN32
  #define WIN32_LEAN_AND_MEAN
  #include <winsock2.h>
  #include <windows.h>
#endif

#include "InterSpec_config.h"

#include <map>
#include <set>
#include <regex>
#include <chrono>
#include <memory>
#include <thread>
#include <string>
#include <vector>
#include <cstdlib>
#include <fstream>
#include <sstream>
#include <iostream>

#define BOOST_TEST_MODULE TestColorTheme
#include <boost/test/included/unit_test.hpp>

#include <Wt/WMenu.h>
#include <Wt/WColor.h>
#include <Wt/WEvent.h>
#include <Wt/WCheckBox.h>
#include <Wt/WLineEdit.h>
#include <Wt/WMenuItem.h>
#include <Wt/WPushButton.h>
#include <Wt/WApplication.h>
#include <Wt/WStringStream.h>
#include <Wt/WCssStyleSheet.h>
#include <Wt/WContainerWidget.h>
#include <Wt/Test/WTestEnvironment.h>

#include "SpecUtils/SpecFile.h"
#include "SpecUtils/StringAlgo.h"
#include "SpecUtils/Filesystem.h"
#include "SpecUtils/EnergyCalibration.h"

#include "InterSpec/InterSpec.h"
#include "InterSpec/ColorTheme.h"
#include "InterSpec/ColorSelect.h"
#include "InterSpec/D3TimeChart.h"
#include "InterSpec/InterSpecApp.h"
#include "InterSpec/SimpleDialog.h"
#include "InterSpec/InterSpecUser.h"
#include "InterSpec/DataBaseUtils.h"
#include "InterSpec/UserPreferences.h"
#include "InterSpec/ColorThemeWidget.h"
#include "InterSpec/ColorThemeWindow.h"
#include "InterSpec/DetectionLimitCalc.h"
#include "InterSpec/DetectionLimitTool.h"
#include "InterSpec/D3SpectrumDisplayDiv.h"

using namespace std;
using namespace boost::unit_test;


/** Keeps the `--interspec-*` colour-token system consistent.

 The tokens are declared in CSS (InterSpec_resources/themes/default/default.css is the light
 palette, themes/<name>/<name>.css re-declares them for other themes), consumed by every other
 stylesheet with no fallback, and published as user overrides from the C++ `ColorTheme` table.
 Nothing at build time otherwise ties those three together: a token used in a stylesheet but
 declared in neither theme silently falls back to whatever the browser inherits, and a token missing
 from one theme silently keeps the other theme's value.  These checks catch that drift.
 */

namespace
{
  string g_source_dir;

  /** Stylesheets that are also used outside the app (embedded in standalone HTML reports, or
   shared with SpecUtils), where every `var()` keeps a fallback normalized to the light value.
   */
  const set<string> sm_keep_fallback_files{
    "SpectrumChartD3.css", "ShieldingSourceFitPlot.css", "RelEffPlot.css", "DrfChart.css",
    "DecayChainChart.css"
  };

  /** Tokens declared in CSS that are theme "mode" rather than colours; they are deliberately not
   user-overridable, so they are not in the ColorTheme table.  `modal-shadow` is a whole
   `box-shadow` value rather than a colour, so it cannot be a ColorTheme row either.
   */
  const set<string> sm_css_only_tokens{ "icon-filter", "color-scheme", "modal-shadow" };


  /** Derives the source tree from `--datadir` (the `data` directory sits at its root). */
  void set_source_dir()
  {
    if( !g_source_dir.empty() )
      return;

    const int argc = framework::master_test_suite().argc;
    const char * const * const argv = framework::master_test_suite().argv;

    string datadir;
    for( int i = 1; i < argc; ++i )
    {
      const string arg = argv[i];
      if( SpecUtils::istarts_with( arg, "--datadir=" ) )
        datadir = arg.substr( 10 );
    }
    SpecUtils::ireplace_all( datadir, "%20", " " );

    if( !datadir.empty() )
      g_source_dir = SpecUtils::parent_path( datadir );

    if( g_source_dir.empty() )
    {
      for( const char * const d : { ".", "..", "../..", "../../..", "../../../.." } )
      {
        if( SpecUtils::is_directory( SpecUtils::append_path( d, "InterSpec_resources" ) ) )
        {
          g_source_dir = d;
          break;
        }
      }
    }

    BOOST_REQUIRE_MESSAGE( !g_source_dir.empty(), "Could not find the source tree; pass --datadir=" );
    BOOST_REQUIRE_MESSAGE( SpecUtils::is_directory( SpecUtils::append_path( g_source_dir, "InterSpec_resources" ) ),
                          "'" << g_source_dir << "' has no InterSpec_resources directory" );
  }//void set_source_dir()


  string resources_dir()
  {
    set_source_dir();
    return SpecUtils::append_path( g_source_dir, "InterSpec_resources" );
  }


  string file_contents( const string &path )
  {
    ifstream input( path.c_str(), ios::in | ios::binary );
    BOOST_REQUIRE_MESSAGE( input.is_open(), "Failed to open '" << path << "'" );
    stringstream strm;
    strm << input.rdbuf();
    return strm.str();
  }


  string strip_comments( string css )
  {
    return regex_replace( css, regex("/\\*[\\s\\S]*?\\*/"), "" );
  }


  /** The `--interspec-<name>: <value>;` declarations of one stylesheet. */
  map<string,string> declared_tokens( const string &path )
  {
    map<string,string> tokens;
    const string css = strip_comments( file_contents(path) );
    const regex declaration( "--interspec-([a-z0-9-]+)\\s*:\\s*([^;{}]+);" );
    const sregex_iterator end_it;
    for( sregex_iterator it( begin(css), end(css), declaration ); it != end_it; ++it )
    {
      string value = (*it)[2].str();
      SpecUtils::trim( value );
      tokens[(*it)[1].str()] = value;
    }
    return tokens;
  }


  string normalize_value( string value )
  {
    SpecUtils::to_lower_ascii( value );
    SpecUtils::erase_any_character( value, " \t\r\n" );
    return value;
  }


  /** Every `var(--interspec-NAME[, FALLBACK])` use in `text`, as (name, fallback) pairs; fallback
   is empty when there is none.
   */
  vector<pair<string,string>> token_uses( const string &text )
  {
    vector<pair<string,string>> uses;
    const string opener = "var(--interspec-";
    size_t pos = text.find( opener );
    while( pos != string::npos )
    {
      const size_t paren = pos + 3;  // the "(" of "var("
      int depth = 0;
      size_t close = string::npos;
      for( size_t i = paren; i < text.size(); ++i )
      {
        if( text[i] == '(' )
          depth += 1;
        else if( text[i] == ')' )
        {
          depth -= 1;
          if( depth == 0 )
          {
            close = i;
            break;
          }
        }
      }
      if( close == string::npos )
        break;

      const string inner = text.substr( paren + 1, close - paren - 1 );  // "--interspec-x, fallback"
      const size_t comma = inner.find( ',' );
      string name = inner.substr( string("--interspec-").size(),
                                  (comma == string::npos) ? string::npos : comma - string("--interspec-").size() );
      string fallback = (comma == string::npos) ? string() : inner.substr( comma + 1 );
      SpecUtils::trim( name );
      SpecUtils::trim( fallback );
      uses.emplace_back( name, fallback );

      pos = text.find( opener, pos + opener.size() );
    }
    return uses;
  }


  /** All first-party stylesheets (third-party ones under assets/ excluded). */
  vector<string> first_party_css()
  {
    vector<string> files;
    for( const string &f : SpecUtils::recursive_ls( resources_dir(), ".css" ) )
    {
      if( f.find( "/assets/" ) == string::npos && f.find( "\\assets\\" ) == string::npos )
        files.push_back( f );
    }
    BOOST_REQUIRE_MESSAGE( files.size() > 50, "Found only " << files.size() << " stylesheets" );
    return files;
  }
}//namespace


BOOST_AUTO_TEST_CASE( TokenBlocksAgree )
{
  const string themes = SpecUtils::append_path( resources_dir(), "themes" );
  const map<string,string> light = declared_tokens( SpecUtils::append_path( themes, "default/default.css" ) );
  const map<string,string> dark = declared_tokens( SpecUtils::append_path( themes, "dark/dark.css" ) );

  BOOST_REQUIRE( light.size() > 30 );

  for( const auto &nameAndValue : light )
  {
    BOOST_CHECK_MESSAGE( !nameAndValue.second.empty(), "--interspec-" << nameAndValue.first << " is empty in default.css" );
    BOOST_CHECK_MESSAGE( dark.count(nameAndValue.first), "--interspec-" << nameAndValue.first << " is declared in default.css but not dark.css" );
  }
  for( const auto &nameAndValue : dark )
  {
    BOOST_CHECK_MESSAGE( !nameAndValue.second.empty(), "--interspec-" << nameAndValue.first << " is empty in dark.css" );
    BOOST_CHECK_MESSAGE( light.count(nameAndValue.first), "--interspec-" << nameAndValue.first << " is declared in dark.css but not default.css" );
  }

  // Every other CSS theme on disk must carry the full list too
  for( const string &theme : ColorTheme::availableCssThemes( resources_dir() ) )
  {
    if( theme == "default" )
      continue;
    const map<string,string> other = declared_tokens( SpecUtils::append_path( SpecUtils::append_path(themes, theme), theme + ".css" ) );
    for( const auto &nameAndValue : light )
      BOOST_CHECK_MESSAGE( other.count(nameAndValue.first), "--interspec-" << nameAndValue.first << " missing from theme '" << theme << "'" );
  }
}//BOOST_AUTO_TEST_CASE( TokenBlocksAgree )


BOOST_AUTO_TEST_CASE( TableMatchesCss )
{
  const map<string,string> light = declared_tokens( SpecUtils::append_path( resources_dir(), "themes/default/default.css" ) );

  set<string> table_names;
  for( const ColorTheme::AppColorToken &token : ColorTheme::appColorTokens() )
  {
    BOOST_CHECK_MESSAGE( table_names.insert( token.name ).second, "Duplicate table entry " << token.name );
    BOOST_CHECK_MESSAGE( light.count( token.name ), "Table token '" << token.name << "' is not declared in default.css" );
    BOOST_CHECK( ColorTheme::appColorToken( token.name ) == &token );
  }

  for( const auto &nameAndValue : light )
  {
    BOOST_CHECK_MESSAGE( table_names.count(nameAndValue.first) || sm_css_only_tokens.count(nameAndValue.first),
                        "--interspec-" << nameAndValue.first << " is declared in CSS but is neither in the"
                        " ColorTheme table nor in the CSS-only list" );
  }

  BOOST_CHECK( !ColorTheme::appColorToken( "no-such-token" ) );
}//BOOST_AUTO_TEST_CASE( TableMatchesCss )


// Images of charts get the background that is behind the chart in the app
BOOST_AUTO_TEST_CASE( ThemeForImage )
{
  const auto background = []( const shared_ptr<const ColorTheme> &theme ) -> string {
    return ColorTheme::themeForImage( theme, resources_dir() )->spectrumChartBackground.cssText();
  };

  BOOST_CHECK( !ColorTheme::themeForImage( nullptr, resources_dir() ) );

  // Nothing to do for the light theme, or one with a CSS theme that does not exist
  const auto light = make_shared<ColorTheme>();
  BOOST_CHECK( ColorTheme::themeForImage( light, resources_dir() ) == light );
  light->nonChartAreaTheme = "no-such-theme";
  BOOST_CHECK( ColorTheme::themeForImage( light, resources_dir() ) == light );

  // The dark theme has no chart background of its own; the rest of the theme is not changed
  const shared_ptr<ColorTheme> dark( ColorTheme::predefinedTheme( ColorTheme::DarkColorTheme ).release() );
  const string css_color = ColorTheme::cssThemeTokenDefaults( resources_dir(), "dark" ).at( "background-color" );
  BOOST_CHECK( dark->spectrumChartBackground.isDefault() && dark->spectrumChartMargins.isDefault() );
  BOOST_CHECK_EQUAL( background( dark ), css_color );
  BOOST_CHECK( dark->spectrumChartBackground.isDefault() );
  BOOST_CHECK( ColorTheme::themeForImage( dark, resources_dir() )->spectrumChartText == dark->spectrumChartText );

  // The user's own app background is used over the CSS theme's, and the chart's own over either
  dark->appColors["background-color"] = Wt::WColor( 1, 2, 3 );
  BOOST_CHECK_EQUAL( background( dark ), "rgb(1,2,3)" );

  dark->spectrumChartMargins = Wt::WColor( 4, 5, 6 );
  BOOST_CHECK( ColorTheme::themeForImage( dark, resources_dir() ) == dark );
  dark->spectrumChartMargins = Wt::WColor();
  dark->spectrumChartBackground = Wt::WColor( 7, 8, 9 );
  BOOST_CHECK( ColorTheme::themeForImage( dark, resources_dir() ) == dark );

  // With a transparent chart, the app's background shows through too
  dark->spectrumChartBackground = dark->spectrumChartMargins = Wt::WColor( Wt::WString("transparent") );
  BOOST_CHECK_EQUAL( background( dark ), "rgb(1,2,3)" );

  // The app background can be written in other ways than "rgb(1,2,3)"
  for( const string text : { "black", "hsl(0, 0%, 0%)", "rgb(0 0 0)", "#000000" } )
  {
    dark->appColors["background-color"] = ColorTheme::colorFromText( text );
    const Wt::WColor color = ColorTheme::themeForImage( dark, resources_dir() )->spectrumChartBackground;
    BOOST_CHECK_MESSAGE( ColorTheme::isVisible( color ) && ColorTheme::sameRgb( color, Wt::WColor( 0, 0, 0 ) ),
                         "App background '" << text << "' gives '" << color.cssText() << "'" );
  }
  dark->appColors["background-color"] = ColorTheme::colorFromText( "hsl(210, 10%, 18%)" );
  const Wt::WColor hsl = ColorTheme::themeForImage( dark, resources_dir() )->spectrumChartBackground;
  BOOST_CHECK_MESSAGE( (hsl.red() == 41) && (hsl.green() == 46) && (hsl.blue() == 50), hsl.cssText() );

  for( const string text : { "white", "#ffffff" } )
  {
    dark->appColors["background-color"] = ColorTheme::colorFromText( text );
    BOOST_CHECK( ColorTheme::themeForImage( dark, resources_dir() ) == dark );
  }
}//BOOST_AUTO_TEST_CASE( ThemeForImage )


BOOST_AUTO_TEST_CASE( EveryUsedTokenIsDeclared )
{
  const map<string,string> light = declared_tokens( SpecUtils::append_path( resources_dir(), "themes/default/default.css" ) );

  vector<string> files = first_party_css();
  for( const string &f : SpecUtils::ls_files_in_directory( resources_dir(), ".js" ) )
    files.push_back( f );
  for( const string &f : SpecUtils::ls_files_in_directory( SpecUtils::append_path( g_source_dir, "src" ), ".cpp" ) )
    files.push_back( f );

  size_t total_uses = 0;
  for( const string &path : files )
  {
    const string text = file_contents( path );
    for( const pair<string,string> &use : token_uses( text ) )
    {
      total_uses += 1;
      BOOST_CHECK_MESSAGE( light.count( use.first ),
                          SpecUtils::filename(path) << " uses undeclared token --interspec-" << use.first );
    }
    BOOST_CHECK_MESSAGE( text.find("--interspec-warning-text-color") == string::npos,
                        SpecUtils::filename(path) << " still uses the retired --interspec-warning-text-color" );
  }

  BOOST_CHECK_MESSAGE( total_uses > 300, "Only found " << total_uses << " token uses; the scan is probably broken" );
}//BOOST_AUTO_TEST_CASE( EveryUsedTokenIsDeclared )


BOOST_AUTO_TEST_CASE( FallbackPolicy )
{
  const map<string,string> light = declared_tokens( SpecUtils::append_path( resources_dir(), "themes/default/default.css" ) );

  for( const string &path : first_party_css() )
  {
    const string name = SpecUtils::filename( path );
    const bool keep = sm_keep_fallback_files.count( name );
    const string css = strip_comments( file_contents( path ) );

    for( const pair<string,string> &use : token_uses( css ) )
    {
      if( !keep )
      {
        BOOST_CHECK_MESSAGE( use.second.empty(), name << ": in-app stylesheets carry no fallback, but found"
                            " var(--interspec-" << use.first << ", " << use.second << ")" );
        continue;
      }

      const map<string,string>::const_iterator pos = light.find( use.first );
      if( pos == end(light) )
        continue;  // reported by EveryUsedTokenIsDeclared
      BOOST_CHECK_MESSAGE( normalize_value(use.second) == normalize_value(pos->second),
                          name << ": fallback for --interspec-" << use.first << " is '" << use.second
                          << "' but the light value is '" << pos->second << "'" );
    }
  }
}//BOOST_AUTO_TEST_CASE( FallbackPolicy )


BOOST_AUTO_TEST_CASE( JsonRoundTrip )
{
  ColorTheme theme;
  theme.theme_name = "Round trip";
  theme.nonChartAreaTheme = "dark";
  theme.appColors["text-color"] = Wt::WColor( "white" );
  theme.appColors["background-color"] = Wt::WColor( 44, 45, 48 );
  theme.appColors["menubar-hover-color"] = Wt::WColor( 18, 101, 200, 64 );  // alpha must survive

  const string json = ColorTheme::toJson( theme );
  ColorTheme parsed;
  ColorTheme::fromJson( json, parsed );

  BOOST_CHECK_EQUAL( parsed.nonChartAreaTheme, "dark" );
  BOOST_REQUIRE_EQUAL( parsed.appColors.size(), theme.appColors.size() );
  for( const auto &nameAndColor : theme.appColors )
  {
    BOOST_REQUIRE_MESSAGE( parsed.appColors.count(nameAndColor.first), "Lost " << nameAndColor.first );
    BOOST_CHECK_EQUAL( parsed.appColors[nameAndColor.first].cssText(true), nameAndColor.second.cssText(true) );
  }
  BOOST_CHECK_EQUAL( parsed.appColors["menubar-hover-color"].alpha(), 64 );

  // A theme with no overrides writes only the CSS theme name, and reads back empty
  ColorTheme bare;
  bare.theme_name = "Bare";
  ColorTheme parsed_bare;
  ColorTheme::fromJson( ColorTheme::toJson( bare ), parsed_bare );
  BOOST_CHECK( parsed_bare.appColors.empty() );
  BOOST_CHECK( parsed_bare.nonChartAreaTheme.empty() );
}//BOOST_AUTO_TEST_CASE( JsonRoundTrip )


BOOST_AUTO_TEST_CASE( HighlightAlphaRoundTrip )
{
  Wt::WColor ColorTheme::* const highlights[] = {
    &ColorTheme::timeHistoryForegroundHighlight,
    &ColorTheme::timeHistoryBackgroundHighlight,
    &ColorTheme::timeHistorySecondaryHighlight
  };

  const ColorTheme orig;
  ColorTheme parsed, reparsed;
  ColorTheme::fromJson( ColorTheme::toJson( orig ), parsed );
  ColorTheme::fromJson( ColorTheme::toJson( parsed ), reparsed );

  for( Wt::WColor ColorTheme::* const highlight : highlights )
  {
    const Wt::WColor &before = orig.*highlight, &after = parsed.*highlight;
    BOOST_REQUIRE( before.alpha() < 200 );
    BOOST_CHECK_LE( std::abs( after.alpha() - before.alpha() ), 1 );  // CSS text has alpha to two decimals
    BOOST_CHECK( (reparsed.*highlight) == after );

    // The time chart uses cssText(false), and draws with an opacity of its own, so must not get the alpha
    BOOST_CHECK_EQUAL( after.cssText(false), before.cssText(false) );
  }

  // An opaque colour keeps the text it was given as
  ColorTheme dark;
  ColorTheme::fromJson( ColorTheme::toJson( *ColorTheme::predefinedTheme( ColorTheme::DarkColorTheme ) ), dark );
  BOOST_CHECK_EQUAL( dark.timeHistoryForegroundHighlight.cssText(true), "#f6f6ad" );
  BOOST_CHECK_EQUAL( dark.timeHistoryBackgroundHighlight.alpha(), 255 );
}//BOOST_AUTO_TEST_CASE( HighlightAlphaRoundTrip )


BOOST_AUTO_TEST_CASE( EmptyReferenceLineColorsRoundTrip )
{
  ColorTheme theme;
  BOOST_REQUIRE( !theme.referenceLineColorForSources.empty() );
  BOOST_REQUIRE( !theme.referenceLineColor.empty() );
  theme.referenceLineColorForSources.clear();

  ColorTheme parsed;
  ColorTheme::fromJson( ColorTheme::toJson( theme ), parsed );
  BOOST_CHECK( parsed.referenceLineColorForSources.empty() );
  BOOST_CHECK_EQUAL( parsed.referenceLineColor.size(), theme.referenceLineColor.size() );

  theme.referenceLineColor.clear();
  ColorTheme::fromJson( ColorTheme::toJson( theme ), parsed );
  BOOST_CHECK( parsed.referenceLineColor.empty() );

  // A file that does not mention the lists still gets the default ones
  ColorTheme::fromJson( R"json({ "name" : "No lists", "referenceLines" : {} })json", parsed );
  BOOST_CHECK( parsed.referenceLineColorForSources == ColorTheme().referenceLineColorForSources );
  BOOST_CHECK( parsed.referenceLineColor == ColorTheme().referenceLineColor );
}//BOOST_AUTO_TEST_CASE( EmptyReferenceLineColorsRoundTrip )


BOOST_AUTO_TEST_CASE( LegacyJsonLoads )
{
  // The `nonChartArea` block older versions wrote (camelCase keys), from the old Dark literal
  const string legacy = R"json({
    "JsonVersion" : "1",
    "name" : "Legacy dark",
    "nonChartArea": {
      "cssTheme" : "dark",
      "backgroundColor": "rgb(44,45,48)",
      "textColor": "white",
      "borderColor": "rgb(136,136,136)",
      "linkColor": "rgb(18,101,200)",
      "labelColor": "rgb(197,198,201)",
      "inputBackground": "rgb(59,60,63)",
      "buttonBackground": "rgb(86,88,90)",
      "buttonBorderColor": "rgb(106,107,109)",
      "buttonTextColor": "rgb(230,230,230)"
    }
  })json";

  ColorTheme theme;
  ColorTheme::fromJson( legacy, theme );
  BOOST_CHECK_EQUAL( theme.nonChartAreaTheme, "dark" );
  BOOST_CHECK_EQUAL( theme.appColors.size(), 9 );
  BOOST_CHECK_EQUAL( theme.appColors["background-color"].cssText(), "rgb(44,45,48)" );
  BOOST_CHECK_EQUAL( theme.appColors["text-color"].cssText(), "white" );
  BOOST_CHECK_EQUAL( theme.appColors["button-text-color"].cssText(), "rgb(230,230,230)" );
  BOOST_CHECK( !theme.appColors.count("menubar-background") );  // absent stays absent (no fallback ladder)

  // "default" is the base theme, represented by an empty name
  const string light = R"json({ "name" : "Light", "nonChartArea": { "cssTheme" : "default", "text-color": "#123456" } })json";
  ColorTheme lightTheme;
  ColorTheme::fromJson( light, lightTheme );
  BOOST_CHECK( lightTheme.nonChartAreaTheme.empty() );
  BOOST_CHECK_EQUAL( lightTheme.appColors.size(), 1 );
  BOOST_CHECK_EQUAL( lightTheme.appColors["text-color"].cssText(), "#123456" );

  // Leaving out "cssTheme" also means the base theme, and the colours are still read
  const string unnamed = R"json({ "name" : "x", "nonChartArea": { "background-color": "#112233", "textColor": "#ffffff" } })json";
  ColorTheme unnamedTheme;
  ColorTheme::fromJson( unnamed, unnamedTheme );
  BOOST_CHECK( unnamedTheme.nonChartAreaTheme.empty() );
  BOOST_CHECK_EQUAL( unnamedTheme.appColors.size(), 2 );
  BOOST_CHECK_EQUAL( unnamedTheme.appColors["background-color"].cssText(), "#112233" );
  BOOST_CHECK_EQUAL( unnamedTheme.appColors["text-color"].cssText(), "#ffffff" );

  // The predefined dark theme now leaves the palette to dark.css
  const unique_ptr<ColorTheme> dark = ColorTheme::predefinedTheme( ColorTheme::DarkColorTheme );
  BOOST_REQUIRE( dark );
  BOOST_CHECK_EQUAL( dark->nonChartAreaTheme, "dark" );
  BOOST_CHECK( dark->appColors.empty() );
}//BOOST_AUTO_TEST_CASE( LegacyJsonLoads )


BOOST_AUTO_TEST_CASE( FuzzCorpusParses )
{
  // The corpus files are fuzz seeds, not all of them valid themes (minimal.json has no "name"), so
  //  the requirement is only that parsing either succeeds or reports failure by exception.
  set_source_dir();
  const string corpus = SpecUtils::append_path( g_source_dir, "target/fuzzing/corpus/color_theme" );
  const vector<string> files = SpecUtils::ls_files_in_directory( corpus, ".json" );
  BOOST_REQUIRE_MESSAGE( !files.empty(), "No corpus files in " << corpus );
  for( const string &path : files )
  {
    ColorTheme theme;
    try
    {
      ColorTheme::fromJson( file_contents(path), theme );
      BOOST_TEST_MESSAGE( SpecUtils::filename(path) << " parsed" );
    }catch( const std::exception &e )
    {
      BOOST_TEST_MESSAGE( SpecUtils::filename(path) << " rejected: " << e.what() );
    }
  }

  ColorTheme theme;
  BOOST_CHECK_NO_THROW( ColorTheme::fromJson( file_contents( SpecUtils::append_path(corpus, "default_theme.json") ), theme ) );

  // Exports of the built-in "Dark" theme, as written by this version and by v1.0.14 (camelCase
  //  `nonChartArea` keys), must import back as that theme.
  for( const char *name : { "dark_exported.json", "dark_exported_v1.0.14.json" } )
  {
    ColorTheme dark;
    BOOST_CHECK_NO_THROW( ColorTheme::fromJson( file_contents( SpecUtils::append_path(corpus, name) ), dark ) );
    BOOST_CHECK_MESSAGE( dark.theme_name == "Dark", name << " name is '" << dark.theme_name.toUTF8() << "'" );
    BOOST_CHECK_MESSAGE( dark.nonChartAreaTheme == "dark", name << " css theme is '" << dark.nonChartAreaTheme << "'" );
  }
}//BOOST_AUTO_TEST_CASE( FuzzCorpusParses )


namespace
{
  /** An InterSpec session, for the tests that need widgets. */
  struct AppFixture
  {
    unique_ptr<Wt::Test::WTestEnvironment> m_env;
    InterSpecApp *m_app;  //owned by the environment
    unique_ptr<Wt::WApplication::UpdateLock> m_lock;

    AppFixture()
      : m_env{}, m_app( nullptr ), m_lock{}
    {
      set_source_dir();
      if( !InterSpec::haveSetStaticDataDirectory() )
        BOOST_REQUIRE_NO_THROW( InterSpec::setStaticDataDirectory( SpecUtils::append_path( g_source_dir, "data" ) ) );

      m_env = make_unique<Wt::Test::WTestEnvironment>( "", "", Wt::EntryPointType::Application );
      m_env->setAppRoot( g_source_dir );
      m_app = new InterSpecApp( *m_env );
      m_lock = make_unique<Wt::WApplication::UpdateLock>( m_app );
      BOOST_REQUIRE( m_app->viewer() );
    }

    ~AppFixture()
    {
      m_lock.reset();
      m_env.reset();
    }
  };//struct AppFixture


  /** A spectrum chart that keeps the JavaScript it would send to the browser. */
  class JsRecordingChart : public D3SpectrumDisplayDiv
  {
  public:
    vector<string> m_js;

    virtual void doJavaScript( const string &js ) override
    {
      m_js.push_back( js );
    }

    /** Returns the JavaScript that sets the highlighted regions. */
    string highlightJs()
    {
      setRendered( true );  //the chart sends nothing before
      m_js.clear();
      setHighlightRegionsToClient();
      BOOST_REQUIRE_EQUAL( m_js.size(), 1 );
      return m_js.front();
    }
  };//class JsRecordingChart


  /** A color picker, with access to what the browser calls when the user selects a color. */
  class TestColorSelect : public ColorSelect
  {
  public:
    TestColorSelect() : ColorSelect( Wt::WFlags<ColorSelect::ColorSelectOptions>{} ) {}
    using ColorSelect::colorSetCallback;
  };//class TestColorSelect


  string rgba_str( const Wt::WColor &c )
  {
    return to_string(c.red()) + "," + to_string(c.green()) + "," + to_string(c.blue()) + "," + to_string(c.alpha());
  }
}//namespace


// The "Time Chart Margins" color of the theme editor, and its "Same as background" box, set the color of the
//  margins, and leave the background color of the chart as it is.
BOOST_AUTO_TEST_CASE( EditTimeChartMargins )
{
  AppFixture fixture;

  ColorTheme theme;
  theme.timeChartBackground = Wt::WColor( "#112233" );
  BOOST_REQUIRE( theme.timeChartMargins.isDefault() );

  ColorThemeWidget editor;
  editor.setTheme( &theme, true );
  BOOST_REQUIRE( editor.m_timeMarginSameAsBackground->isChecked() );

  editor.m_timeMarginSameAsBackground->setChecked( false );
  editor.m_timeMarginSameAsBackground->unChecked().emit();

  ColorSelect * const picker = editor.m_colorSelects[ColorThemeWidget::TimeChartMargins];
  picker->setColor( Wt::WColor("#445566") );
  picker->cssColorChanged().emit( picker->color() );

  BOOST_REQUIRE( editor.m_currentTheme );
  BOOST_CHECK_EQUAL( editor.m_currentTheme->timeChartMargins.cssText(), "#445566" );
  BOOST_CHECK_EQUAL( editor.m_currentTheme->timeChartBackground.cssText(), "#112233" );

  editor.m_timeMarginSameAsBackground->setChecked( true );
  editor.m_timeMarginSameAsBackground->checked().emit();
  BOOST_CHECK( editor.m_currentTheme->timeChartMargins.isDefault() );
  BOOST_CHECK_EQUAL( editor.m_currentTheme->timeChartBackground.cssText(), "#112233" );
}//BOOST_AUTO_TEST_CASE( EditTimeChartMargins )


// The "Same as ..." boxes start out ticked for the default theme; a color that is then picked for the margins must be
//  used, and clearing the color makes them the same again.
BOOST_AUTO_TEST_CASE( PickMarginsWithSameAsTicked )
{
  AppFixture fixture;

  ColorThemeWidget editor;
  ColorTheme theme;
  editor.setTheme( &theme, true );

  const auto check = [&editor]( const ColorThemeWidget::SelectableColor which, Wt::WCheckBox * const same_cb,
                                Wt::WColor ColorTheme::*member ){
    BOOST_REQUIRE( same_cb->isChecked() );

    editor.m_colorSelects[which]->setColor( Wt::WColor("#445566") );
    editor.m_colorSelects[which]->cssColorChanged().emit( Wt::WColor("#445566") );
    BOOST_REQUIRE( editor.m_currentTheme );
    BOOST_CHECK_EQUAL( ((*editor.m_currentTheme).*member).cssText(), "#445566" );
    BOOST_CHECK( !same_cb->isChecked() );

    editor.m_colorSelects[which]->setColor( Wt::WColor() );
    editor.m_colorSelects[which]->cssColorChanged().emit( Wt::WColor() );
    BOOST_CHECK( ((*editor.m_currentTheme).*member).isDefault() );
    BOOST_CHECK( same_cb->isChecked() );
  };//check lambda

  check( ColorThemeWidget::SpectrumChartMargins, editor.m_specMarginSameAsBackground, &ColorTheme::spectrumChartMargins );
  check( ColorThemeWidget::TimeChartMargins, editor.m_timeMarginSameAsBackground, &ColorTheme::timeChartMargins );

  // The box can be ticked for a theme that has a color for the margins
  theme.timeChartMargins = Wt::WColor( "#010203" );
  editor.setTheme( &theme, true );
  BOOST_CHECK( !editor.m_timeMarginSameAsBackground->isChecked() );
  BOOST_CHECK( !editor.m_timeMarginSameAsBackground->isHidden() );
}//BOOST_AUTO_TEST_CASE( PickMarginsWithSameAsTicked )


// The colors of the theme that was applied last are used for the time chart, and none of the ones before.
BOOST_AUTO_TEST_CASE( TimeChartMarginRules )
{
  AppFixture fixture;

  D3TimeChart chart;

  const auto chart_rules = [&chart]() -> string {
    Wt::WStringStream css;
    wApp->styleSheet().cssText( css, true );
    vector<string> lines;
    SpecUtils::split( lines, css.str(), "\r\n" );

    string answer;
    for( const string &line : lines )
    {
      if( SpecUtils::contains( line, ("#" + chart.id() + " ").c_str() ) )
        answer += line + "\n";
    }
    return answer;
  };//chart_rules lambda

  auto theme = make_shared<ColorTheme>();
  theme->timeChartMargins = Wt::WColor( "#aa0001" );
  theme->timeChartBackground = Wt::WColor( "#bb0002" );
  chart.applyColorTheme( theme );
  string rules = chart_rules();
  BOOST_CHECK_MESSAGE( SpecUtils::contains( rules, "#aa0001" ) && SpecUtils::contains( rules, "#bb0002" ), rules );

  // Without a color for the margins, they are the same as the background
  theme = make_shared<ColorTheme>();
  theme->timeChartBackground = Wt::WColor( "#cc0003" );
  chart.applyColorTheme( theme );
  rules = chart_rules();
  BOOST_CHECK_MESSAGE( SpecUtils::contains( rules, "background: #cc0003" ), rules );
  BOOST_CHECK_MESSAGE( SpecUtils::contains( rules, "fill: #cc0003" ), rules );
  BOOST_CHECK_MESSAGE( !SpecUtils::contains( rules, "#aa0001" ) && !SpecUtils::contains( rules, "#bb0002" ), rules );

  chart.applyColorTheme( make_shared<ColorTheme>() );
  rules = chart_rules();
  BOOST_CHECK_MESSAGE( !SpecUtils::contains( rules, "background:" ) && !SpecUtils::contains( rules, "0003" ), rules );
}//BOOST_AUTO_TEST_CASE( TimeChartMarginRules )


// Wt has zeros for the red, green and blue of a color given by name, or as "hsl(...)".
BOOST_AUTO_TEST_CASE( WithRgb )
{
  const vector<pair<string,string>> text_rgba{
    { "#010203", "1,2,3,255" }, { "rgba(1, 2, 3, 0.2)", "1,2,3,51" }, { "rgb(255, 153, 0)", "255,153,0,255" },
    { "yellow", "255,255,0,255" }, { " DarkGreen", "0,100,0,255" }, { "black", "0,0,0,255" },
    { "aliceblue", "240,248,255,255" }, { "yellowgreen", "154,205,50,255" },
    { "hsl(60, 100%, 50%)", "255,255,0,255" }, { "hsl(10, 69%, 47%)", "203,65,37,255" },
    { "hsl(210,50%,40%)", "51,102,153,255" }, { "hsl(360, 100%, 50%)", "255,0,0,255" },
    { "hsl(-120, 100%, 50%)", "0,0,255,255" }, { "hsl(0, 0%, 100%)", "255,255,255,255" },
    { "hsla(120, 100%, 25%, 0.6)", "0,128,0,153" }, { "HSL(120 100% 25%)", "0,128,0,255" },
    { "RGB(255,153,0)", "255,153,0,255" }, { "rgb(255 153 0)", "255,153,0,255" }, { "rgb(1, 2, 3, 0.2)", "1,2,3,51" },
    { "rgba(1 2 3 / 20%)", "1,2,3,51" }, { "Rgb(100% 40% 0%)", "255,102,0,255" }, { "rgb(300 -5 0)", "255,0,0,255" }
  };
  for( const pair<string,string> &expected : text_rgba )
    BOOST_CHECK_MESSAGE( rgba_str( ColorTheme::withRgb( Wt::WColor(expected.first) ) ) == expected.second, expected.first
                   << " gives " << rgba_str( ColorTheme::withRgb( Wt::WColor(expected.first) ) ) << ", not " << expected.second );

  // The text of a color that Wt understands is kept, as is the one of a color that is not known
  for( const string text : { "#aabbcc", "rgb(1, 2, 3)", "rgba(1, 2, 3, 0.2)", "rgb(50%, 33%, 1%)", "rgb(a b c)", "transparent", "inherit", "hsl(1, 2%)", "hsl(a, 2%, 3%)", "hsl(1, %, 3%)" } )
    BOOST_CHECK_EQUAL( ColorTheme::withRgb( Wt::WColor(text) ).cssText(), text );
  BOOST_CHECK( ColorTheme::withRgb( Wt::WColor() ).isDefault() );
  BOOST_CHECK_EQUAL( ColorTheme::withRgb( Wt::WColor(1,2,3,4) ).cssText(true), Wt::WColor(1,2,3,4).cssText(true) );

  BOOST_CHECK( ColorTheme::sameRgb( Wt::WColor("red"), Wt::WColor("#ff0000") ) );
  BOOST_CHECK( !ColorTheme::sameRgb( Wt::WColor("red"), Wt::WColor("blue") ) );
  BOOST_CHECK( !ColorTheme::sameRgb( Wt::WColor("red"), Wt::WColor("#000000") ) );

  for( const string text : { "transparent", " Transparent", "rgba(0, 0, 0, 0)", "#12345600" } )
    BOOST_CHECK_MESSAGE( !ColorTheme::isVisible( Wt::WColor(text) ), text );
  for( const string text : { "black", "#000000", "rgba(0, 0, 0, 0.1)" } )
    BOOST_CHECK_MESSAGE( ColorTheme::isVisible( Wt::WColor(text) ), text );
  BOOST_CHECK( !ColorTheme::isVisible( Wt::WColor() ) );
}//BOOST_AUTO_TEST_CASE( WithRgb )


// If the user selects the "HSL" format of the color picker, the browser sends, e.g., "hsl(210, 50%, 40%)".
BOOST_AUTO_TEST_CASE( PickerGivesRgb )
{
  AppFixture fixture;

  TestColorSelect picker;
  vector<string> picked;
  picker.cssColorChanged().connect( [&picked]( const Wt::WColor &c ){ picked.push_back( rgba_str(c) ); } );

  picker.colorSetCallback( "rgb(255, 153, 0)" );
  BOOST_CHECK_EQUAL( picker.color().cssText(), "rgb(255, 153, 0)" );

  picker.colorSetCallback( "hsl(210, 50%, 40%)" );
  BOOST_CHECK_EQUAL( rgba_str( picker.color() ), "51,102,153,255" );
  BOOST_CHECK_EQUAL( picker.valueText().toUTF8(), "rgb(51,102,153)" );

  picker.colorSetCallback( "hsl(210, 50%, 40%)" );  //not a change
  BOOST_CHECK( picked == (vector<string>{ "255,153,0,255", "51,102,153,255" }) );
}//BOOST_AUTO_TEST_CASE( PickerGivesRgb )


// Every way to write a color in CSS works for the highlighted regions of a spectrum chart, as it does for the other
//  colors of a theme; the color picker gives "hsl(...)", if the user selects its HSL format.
BOOST_AUTO_TEST_CASE( HighlightColorNotations )
{
  AppFixture fixture;

  for( const string color : { "#ffff00", "rgb(255, 255, 0)", "yellow", "hsl(60, 100%, 50%)" } )
  {
    ColorTheme theme;
    ColorTheme::fromJson( "{\"name\":\"x\",\"timeChart\":{\"foregroundHighlightColor\":\"" + color + "\"}}", theme );

    // The same call as for the "more info" window of the detection limit tools
    JsRecordingChart chart;
    chart.addDecorativeHighlightRegion( 100.0f, 200.0f, theme.timeHistoryForegroundHighlight,
                                        D3SpectrumDisplayDiv::HighlightRegionFill::BelowData, "12" );

    const string js = chart.highlightJs();
    BOOST_CHECK_MESSAGE( (js.find( "fill: 'rgba(255,255,0,1)'" ) != string::npos)
                         || (js.find( "fill: '" + color + "'" ) != string::npos), color << " gives " << js );
  }//for( loop over notations of yellow )
}//BOOST_AUTO_TEST_CASE( HighlightColorNotations )


// The regions of the "more info" chart of the detection limit tools are drawn over the peak and the grid, so must be
//  translucent also if the highlight colors of the theme are not: the color picker only gives opaque colors, and the
//  ones of the built-in "Dark" theme are opaque.
BOOST_AUTO_TEST_CASE( DetectionLimitRegionsAreTranslucent )
{
  AppFixture fixture;

  auto spectrum = make_shared<SpecUtils::Measurement>();
  spectrum->set_gamma_counts( make_shared<vector<float>>( 1024, 100.0f ), 60.0f, 60.0f );
  auto cal = make_shared<SpecUtils::EnergyCalibration>();
  cal->set_polynomial( 1024, {0.0f, 1.0f}, {} );
  spectrum->set_energy_calibration( cal );

  DetectionLimitCalc::CurrieMdaInput input;
  input.spectrum = spectrum;
  input.gamma_energy = 500.0f;
  input.roi_lower_energy = 490.0f;
  input.roi_upper_energy = 510.0f;
  input.num_lower_side_channels = 4;
  input.num_upper_side_channels = 4;
  input.detection_probability = 0.95;

  auto picked = make_shared<ColorTheme>();
  picked->timeHistoryForegroundHighlight = Wt::WColor( "rgb(255, 153, 0)" );
  picked->timeHistoryBackgroundHighlight = Wt::WColor( "#9900ff" );

  const vector<pair<string,shared_ptr<const ColorTheme>>> themes{
    { "default", make_shared<ColorTheme>() },
    { "Dark", ColorTheme::predefinedTheme( ColorTheme::DarkColorTheme ) },
    { "picked colors", picked }
  };

  for( const pair<string,shared_ptr<const ColorTheme>> &name_theme : themes )
  {
    fixture.m_app->viewer()->applyColorTheme( name_theme.second );

    JsRecordingChart chart;
    DetectionLimitTool::update_spectrum_for_currie_result( &chart, nullptr, input, nullptr, nullptr,
                                                   DetectionLimitTool::LimitType::Activity, 0.0, {} );
    const string js = chart.highlightJs();

    const std::regex fill( "fill: '([^']*)'" );
    size_t num_regions = 0;
    for( std::sregex_iterator it( begin(js), end(js), fill ); it != std::sregex_iterator(); ++it, ++num_regions )
    {
      const string color = (*it)[1].str();
      BOOST_CHECK_MESSAGE( Wt::WColor(color).alpha() < 200, name_theme.first << " theme: '" << color << "'" );
    }
    BOOST_CHECK_EQUAL( num_regions, 3 );
  }//for( loop over themes )
}//BOOST_AUTO_TEST_CASE( DetectionLimitRegionsAreTranslucent )


BOOST_AUTO_TEST_CASE( CssThemeHelpers )
{
  const vector<string> themes = ColorTheme::availableCssThemes( resources_dir() );
  BOOST_REQUIRE( !themes.empty() );
  BOOST_CHECK_EQUAL( themes.front(), "default" );
  BOOST_CHECK( std::find( begin(themes), end(themes), "dark" ) != end(themes) );

  const map<string,string> light = ColorTheme::cssThemeTokenDefaults( resources_dir(), "" );
  const map<string,string> dark = ColorTheme::cssThemeTokenDefaults( resources_dir(), "dark" );
  BOOST_CHECK_EQUAL( light.at("text-color"), "black" );
  BOOST_CHECK_EQUAL( dark.at("text-color"), "white" );
  BOOST_CHECK_EQUAL( dark.at("color-scheme"), "dark" );
  BOOST_CHECK_EQUAL( light.size(), dark.size() );

  // An unknown theme name just yields the base values
  const map<string,string> unknown = ColorTheme::cssThemeTokenDefaults( resources_dir(), "no-such-theme" );
  BOOST_CHECK( unknown == light );
}//BOOST_AUTO_TEST_CASE( CssThemeHelpers )


namespace
{
  /** The first widget of type T at or below `parent`, for which `matches` returns true. */
  template<class T, class F>
  T *find_widget( Wt::WWidget *parent, F matches )
  {
    T * const answer = dynamic_cast<T *>( parent );
    if( answer && matches( answer ) )
      return answer;
    for( Wt::WWidget *child : parent->children() )
    {
      if( T * const found = find_widget<T>( child, matches ) )
        return found;
    }
    return nullptr;
  }//find_widget(...)
}//namespace


// Clicking "Apply" in the Color Themes window applies the theme as edited, and has the next session start with it,
//  whether or not the theme had been saved before.
BOOST_AUTO_TEST_CASE( ApplySavesTheTheme )
{
  set_source_dir();
  if( !InterSpec::haveSetStaticDataDirectory() )
    BOOST_REQUIRE_NO_THROW( InterSpec::setStaticDataDirectory( SpecUtils::append_path( g_source_dir, "data" ) ) );

  Wt::Test::WTestEnvironment env( "", "", Wt::EntryPointType::Application );
  env.setAppRoot( g_source_dir );
  InterSpecApp * const app = new InterSpecApp( env );  //owned by the environment
  Wt::WApplication::UpdateLock lock( app );
  InterSpec * const viewer = app->viewer();
  BOOST_REQUIRE( viewer );

  ColorThemeWindow * const window = viewer->showColorThemeWindow();
  BOOST_REQUIRE( window );
  Wt::WContainerWidget * const copy = find_widget<Wt::WContainerWidget>( window, []( Wt::WContainerWidget *w ){
    return w->hasStyleClass( "AddColorTheme" );
  } );
  Wt::WPushButton * const apply = find_widget<Wt::WPushButton>( window, []( Wt::WPushButton *w ){
    return w->text().key() == "Apply";
  } );
  ColorThemeWidget * const editor = find_widget<ColorThemeWidget>( window, []( ColorThemeWidget * ){ return true; } );
  BOOST_REQUIRE( copy && apply && editor );
  Wt::WLineEdit * const title = find_widget<Wt::WLineEdit>( editor, []( Wt::WLineEdit * ){ return true; } );
  BOOST_REQUIRE( title );

  // The theme the next session will start with
  const auto preferred_theme = [viewer]() -> string {
    const int index = UserPreferences::preferenceValue<int>( "ColorThemeIndex", viewer );
    std::shared_ptr<DataBaseUtils::DbSession> sql = viewer->sql();
    DataBaseUtils::DbTransaction transaction( *sql );
    const Wt::Dbo::ptr<ColorThemeInfo> theme
              = sql->session()->find<ColorThemeInfo>().where( "id = ?" ).bind( index ).resultValue();
    const string answer = theme ? theme->theme_name.toUTF8() : ("no stored theme " + std::to_string(index));
    transaction.commit();
    return answer;
  };

  // A new copy, applied as it is
  copy->clicked().emit( Wt::WMouseEvent() );
  const string copy_name = window->currentThemeTitle();
  BOOST_CHECK( apply->isEnabled() );
  apply->clicked().emit( Wt::WMouseEvent() );
  BOOST_CHECK_EQUAL( preferred_theme(), copy_name );
  BOOST_CHECK_EQUAL( viewer->getColorTheme()->theme_name.toUTF8(), copy_name );
  BOOST_CHECK( !apply->isEnabled() );

  // An already stored theme, applied without saving the edits first
  title->setText( "Edited" );
  title->changed().emit();
  BOOST_CHECK( apply->isEnabled() );
  apply->clicked().emit( Wt::WMouseEvent() );
  BOOST_CHECK_EQUAL( preferred_theme(), "Edited" );
  BOOST_CHECK_EQUAL( viewer->getColorTheme()->theme_name.toUTF8(), "Edited" );

  // A new copy, edited
  copy->clicked().emit( Wt::WMouseEvent() );
  title->setText( "Edited copy" );
  title->changed().emit();
  apply->clicked().emit( Wt::WMouseEvent() );
  BOOST_CHECK_EQUAL( preferred_theme(), "Edited copy" );
  BOOST_CHECK_EQUAL( viewer->getColorTheme()->theme_name.toUTF8(), "Edited copy" );
}//BOOST_AUTO_TEST_CASE( ApplySavesTheTheme )


// If the edits can not be stored when choosing "Save" after closing the Color Themes window, they are kept.
BOOST_AUTO_TEST_CASE( FailedSaveOnCloseKeepsEdits )
{
  set_source_dir();
  if( !InterSpec::haveSetStaticDataDirectory() )
    BOOST_REQUIRE_NO_THROW( InterSpec::setStaticDataDirectory( SpecUtils::append_path( g_source_dir, "data" ) ) );

  Wt::Test::WTestEnvironment env( "", "", Wt::EntryPointType::Application );
  env.setAppRoot( g_source_dir );
  InterSpecApp * const app = new InterSpecApp( env );  //owned by the environment
  auto lock = make_unique<Wt::WApplication::UpdateLock>( app );
  InterSpec * const viewer = app->viewer();
  BOOST_REQUIRE( viewer );

  // Lets the session run what was posted to it
  const auto run_posted = [&lock, &env, app](){
    for( int i = 0; i < 5; ++i )
    {
      lock.reset();
      env.endRequest();
      std::this_thread::sleep_for( std::chrono::milliseconds(50) );
      env.startRequest();
      lock = make_unique<Wt::WApplication::UpdateLock>( app );
    }
  };//run_posted

  const auto execute = [viewer]( const string &sql ){
    DataBaseUtils::DbTransaction transaction( *viewer->sql() );
    viewer->sql()->session()->execute( sql );
    transaction.commit();
  };

  const Wt::Core::observing_ptr<ColorThemeWindow> window( viewer->showColorThemeWindow() );
  BOOST_REQUIRE( window );
  Wt::WContainerWidget * const copy = find_widget<Wt::WContainerWidget>( window.get(), []( Wt::WContainerWidget *w ){
    return w->hasStyleClass( "AddColorTheme" );
  } );
  Wt::WPushButton * const save = find_widget<Wt::WPushButton>( window.get(), []( Wt::WPushButton *w ){
    return w->text().key() == "Save";
  } );
  ColorThemeWidget * const editor = find_widget<ColorThemeWidget>( window.get(), []( ColorThemeWidget * ){ return true; } );
  BOOST_REQUIRE( copy && save && editor );
  Wt::WLineEdit * const title = find_widget<Wt::WLineEdit>( editor, []( Wt::WLineEdit * ){ return true; } );
  BOOST_REQUIRE( title );

  copy->clicked().emit( Wt::WMouseEvent() );
  title->setText( "My edits" );
  title->changed().emit();
  BOOST_REQUIRE( save->isEnabled() );

  // Closes the window, and chooses "Save" in the question that is then asked
  const auto close_and_save = [&window, &run_posted, app](){
    window->hide();
    run_posted();
    SimpleDialog * const prompt = find_widget<SimpleDialog>( app->domRoot(), []( SimpleDialog *d ){ return !d->isHidden(); } );
    BOOST_REQUIRE_MESSAGE( prompt, "The user was not asked about the edits" );
    Wt::WPushButton * const yes = find_widget<Wt::WPushButton>( prompt, []( Wt::WPushButton *w ){
      return w->text().key() == "Save";
    } );
    BOOST_REQUIRE( yes );
    yes->clicked().emit( Wt::WMouseEvent() );
    run_posted();
  };//close_and_save

  string messages;
  viewer->messageLogged().connect( [&messages]( Wt::WString msg, int ){ messages += msg.toUTF8() + "\n"; } );

  execute( "CREATE TRIGGER NoNewThemes BEFORE INSERT ON ColorThemeInfo BEGIN SELECT RAISE(ABORT,'database is locked'); END" );
  close_and_save();
  execute( "DROP TRIGGER NoNewThemes" );

  BOOST_CHECK_MESSAGE( messages.find( "Error writing new color theme" ) != string::npos, "The user was told: " << messages );
  BOOST_REQUIRE_MESSAGE( window, "The window with the edits is gone" );
  BOOST_CHECK( !window->isHidden() );
  BOOST_CHECK_EQUAL( window->currentThemeTitle(), "My edits" );
  BOOST_CHECK( save->isEnabled() );

  // Now it can be stored
  close_and_save();
  BOOST_CHECK( !window );
  DataBaseUtils::DbTransaction transaction( *viewer->sql() );
  const int num = viewer->sql()->session()->query<int>( "SELECT COUNT(*) FROM ColorThemeInfo WHERE ThemeName = 'My edits'" );
  BOOST_CHECK_EQUAL( num, 1 );
  transaction.commit();
}//BOOST_AUTO_TEST_CASE( FailedSaveOnCloseKeepsEdits )


// Edits to an already stored theme that could not be stored, and are then discarded, are not stored later on, with
//  whatever InterSpec stores next.
BOOST_AUTO_TEST_CASE( DiscardAfterFailedSave )
{
  AppFixture fixture;
  InterSpec * const viewer = fixture.m_app->viewer();

  const auto execute = [viewer]( const string &sql ){
    DataBaseUtils::DbTransaction transaction( *viewer->sql() );
    viewer->sql()->session()->execute( sql );
    transaction.commit();
  };
  const auto num_named = [viewer]( const string &name ) -> int {
    DataBaseUtils::DbTransaction transaction( *viewer->sql() );
    const int num = viewer->sql()->session()->query<int>( "SELECT COUNT(*) FROM ColorThemeInfo" )
                                             .where( "ThemeName = ?" ).bind( name );
    transaction.commit();
    return num;
  };

  ColorThemeWindow * const window = viewer->showColorThemeWindow();
  BOOST_REQUIRE( window );
  Wt::WContainerWidget * const copy = find_widget<Wt::WContainerWidget>( window, []( Wt::WContainerWidget *w ){
    return w->hasStyleClass( "AddColorTheme" );
  } );
  Wt::WPushButton * const save = find_widget<Wt::WPushButton>( window, []( Wt::WPushButton *w ){
    return w->text().key() == "Save";
  } );
  Wt::WMenu * const menu = find_widget<Wt::WMenu>( window, []( Wt::WMenu * ){ return true; } );
  ColorThemeWidget * const editor = find_widget<ColorThemeWidget>( window, []( ColorThemeWidget * ){ return true; } );
  BOOST_REQUIRE( copy && save && menu && editor );
  Wt::WLineEdit * const title = find_widget<Wt::WLineEdit>( editor, []( Wt::WLineEdit * ){ return true; } );
  BOOST_REQUIRE( title );
  const auto edit_title = [title]( const string &name ){
    title->setText( name );
    title->changed().emit();
  };

  copy->clicked().emit( Wt::WMouseEvent() );
  edit_title( "Stored theme" );
  save->clicked().emit( Wt::WMouseEvent() );
  BOOST_REQUIRE_EQUAL( num_named( "Stored theme" ), 1 );

  string messages;
  viewer->messageLogged().connect( [&messages]( Wt::WString msg, int ){ messages += msg.toUTF8() + "\n"; } );

  edit_title( "Discarded edits" );
  execute( "CREATE TRIGGER NoThemeChange BEFORE UPDATE ON ColorThemeInfo BEGIN SELECT RAISE(ABORT,'database is locked'); END" );
  save->clicked().emit( Wt::WMouseEvent() );
  BOOST_CHECK_MESSAGE( messages.find( "Error writing existing color theme" ) != string::npos, "The user was told: " << messages );
  BOOST_CHECK_EQUAL( window->currentThemeTitle(), "Discarded edits" );
  execute( "DROP TRIGGER NoThemeChange" );

  // Select another theme, and choose "Discard" in the question about the edits
  menu->select( 0 );
  SimpleDialog * const prompt = find_widget<SimpleDialog>( fixture.m_app->domRoot(), []( SimpleDialog *d ){ return !d->isHidden(); } );
  BOOST_REQUIRE_MESSAGE( prompt, "The user was not asked about the edits" );
  Wt::WPushButton * const discard = find_widget<Wt::WPushButton>( prompt, []( Wt::WPushButton *w ){
    return w->text().key() == "ctw-discard-btn";
  } );
  BOOST_REQUIRE( discard );
  discard->clicked().emit( Wt::WMouseEvent() );

  // Anything else that is stored
  UserPreferences::setPreferenceValue( "ColorThemeIndex", -2, viewer );

  BOOST_CHECK_EQUAL( num_named( "Discarded edits" ), 0 );
  BOOST_CHECK_EQUAL( num_named( "Stored theme" ), 1 );
}//BOOST_AUTO_TEST_CASE( DiscardAfterFailedSave )


// A theme that could not be removed stays in the list, and is not removed later on, with whatever InterSpec stores next.
BOOST_AUTO_TEST_CASE( FailedRemovalKeepsTheme )
{
  AppFixture fixture;
  InterSpec * const viewer = fixture.m_app->viewer();

  const auto execute = [viewer]( const string &sql ){
    DataBaseUtils::DbTransaction transaction( *viewer->sql() );
    viewer->sql()->session()->execute( sql );
    transaction.commit();
  };
  const auto num_stored = [viewer]() -> int {
    DataBaseUtils::DbTransaction transaction( *viewer->sql() );
    const int num = viewer->sql()->session()->query<int>( "SELECT COUNT(*) FROM ColorThemeInfo" );
    transaction.commit();
    return num;
  };

  ColorThemeWindow * const window = viewer->showColorThemeWindow();
  BOOST_REQUIRE( window );
  const auto click_icon = [window]( const char * const style_class ){
    Wt::WContainerWidget * const icon = find_widget<Wt::WContainerWidget>( window, [style_class]( Wt::WContainerWidget *w ){
      return w->hasStyleClass( style_class );
    } );
    BOOST_REQUIRE( icon );
    icon->clicked().emit( Wt::WMouseEvent() );
  };
  const auto remove_theme = [&](){
    click_icon( "DeleteColorTheme" );
    Wt::WPushButton * const yes = find_widget<Wt::WPushButton>( fixture.m_app->domRoot(), []( Wt::WPushButton *w ){
      return (w->text().key() == "Yes") && w->isVisible();
    } );
    BOOST_REQUIRE( yes );
    yes->clicked().emit( Wt::WMouseEvent() );
  };

  const int num_before = num_stored();
  click_icon( "AddColorTheme" );
  Wt::WPushButton * const save = find_widget<Wt::WPushButton>( window, []( Wt::WPushButton *w ){
    return w->text().key() == "Save";
  } );
  Wt::WMenu * const menu = find_widget<Wt::WMenu>( window, []( Wt::WMenu * ){ return true; } );
  BOOST_REQUIRE( save && menu );
  save->clicked().emit( Wt::WMouseEvent() );
  BOOST_REQUIRE_EQUAL( num_stored(), num_before + 1 );
  const int num_listed = menu->count();

  execute( "CREATE TRIGGER NoRemoval BEFORE DELETE ON ColorThemeInfo BEGIN SELECT RAISE(ABORT,'database is locked'); END" );
  remove_theme();
  execute( "DROP TRIGGER NoRemoval" );
  UserPreferences::setPreferenceValue( "ColorThemeIndex", -2, viewer );
  BOOST_CHECK_EQUAL( num_stored(), num_before + 1 );
  BOOST_CHECK_EQUAL( menu->count(), num_listed );

  remove_theme();
  BOOST_CHECK_EQUAL( num_stored(), num_before );
  BOOST_CHECK_EQUAL( menu->count(), num_listed - 1 );
}//BOOST_AUTO_TEST_CASE( FailedRemovalKeepsTheme )


// Selecting another theme in the Color Themes window does not lose edits: the user is asked about them first.
BOOST_AUTO_TEST_CASE( SelectingOtherThemeAsksAboutEdits )
{
  set_source_dir();
  if( !InterSpec::haveSetStaticDataDirectory() )
    BOOST_REQUIRE_NO_THROW( InterSpec::setStaticDataDirectory( SpecUtils::append_path( g_source_dir, "data" ) ) );

  Wt::Test::WTestEnvironment env( "", "", Wt::EntryPointType::Application );
  env.setAppRoot( g_source_dir );
  InterSpecApp * const app = new InterSpecApp( env );  //owned by the environment
  Wt::WApplication::UpdateLock lock( app );
  InterSpec * const viewer = app->viewer();
  BOOST_REQUIRE( viewer );

  const auto execute = [viewer]( const string &sql ){
    DataBaseUtils::DbTransaction transaction( *viewer->sql() );
    viewer->sql()->session()->execute( sql );
    transaction.commit();
  };

  ColorThemeWindow * const window = viewer->showColorThemeWindow();
  BOOST_REQUIRE( window );
  Wt::WContainerWidget * const copy = find_widget<Wt::WContainerWidget>( window, []( Wt::WContainerWidget *w ){
    return w->hasStyleClass( "AddColorTheme" );
  } );
  Wt::WMenu * const menu = find_widget<Wt::WMenu>( window, []( Wt::WMenu * ){ return true; } );
  ColorThemeWidget * const editor = find_widget<ColorThemeWidget>( window, []( ColorThemeWidget * ){ return true; } );
  BOOST_REQUIRE( copy && menu && editor );
  Wt::WLineEdit * const title = find_widget<Wt::WLineEdit>( editor, []( Wt::WLineEdit * ){ return true; } );
  BOOST_REQUIRE( title );

  const auto edit_title = [title]( const string &name ){
    title->setText( name );
    title->changed().emit();
  };

  // Selects the first theme, checks the edits are still shown, and answers the question about them
  const auto select_first = [window, menu, app]( const string &edits, const string &answer ){
    Wt::WMenuItem * const edited = menu->currentItem();
    menu->select( 0 );
    BOOST_CHECK( menu->currentItem() == edited );
    BOOST_CHECK_EQUAL( window->currentThemeTitle(), edits );
    // Dialogs answered before may not be deleted yet, so look for one that is not hidden
    SimpleDialog * const prompt = find_widget<SimpleDialog>( app->domRoot(), []( SimpleDialog *d ){ return !d->isHidden(); } );
    BOOST_REQUIRE_MESSAGE( prompt, "The user was not asked about the edits" );
    Wt::WPushButton * const button = find_widget<Wt::WPushButton>( prompt, [&answer]( Wt::WPushButton *w ){
      return w->text().key() == answer;
    } );
    BOOST_REQUIRE( button );
    button->clicked().emit( Wt::WMouseEvent() );
  };//select_first

  copy->clicked().emit( Wt::WMouseEvent() );
  const string copy_name = window->currentThemeTitle();
  const int copy_index = menu->currentIndex();
  BOOST_REQUIRE( copy_index > 0 );

  // Without edits, nothing is asked
  menu->select( 0 );
  BOOST_CHECK_EQUAL( menu->currentIndex(), 0 );
  menu->select( copy_index );
  BOOST_CHECK_EQUAL( window->currentThemeTitle(), copy_name );

  edit_title( "Dropped" );
  select_first( "Dropped", "ctw-discard-btn" );
  BOOST_CHECK_EQUAL( menu->currentIndex(), 0 );
  menu->select( copy_index );
  BOOST_CHECK_EQUAL( window->currentThemeTitle(), copy_name );

  // The edits stay if they can not be stored
  edit_title( "Kept" );
  execute( "CREATE TRIGGER NoNewThemes BEFORE INSERT ON ColorThemeInfo BEGIN SELECT RAISE(ABORT,'database is locked'); END" );
  select_first( "Kept", "Save" );
  execute( "DROP TRIGGER NoNewThemes" );
  BOOST_CHECK_EQUAL( menu->currentIndex(), copy_index );
  BOOST_CHECK_EQUAL( window->currentThemeTitle(), "Kept" );

  select_first( "Kept", "Save" );
  BOOST_CHECK_EQUAL( menu->currentIndex(), 0 );
  menu->select( copy_index );
  BOOST_CHECK_EQUAL( window->currentThemeTitle(), "Kept" );
}//BOOST_AUTO_TEST_CASE( SelectingOtherThemeAsksAboutEdits )
