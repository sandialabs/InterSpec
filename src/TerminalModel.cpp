//
//  TerminalModel.cpp
//  InterSpec
//
//  Created by Christian Kenneth Morte on 7/15/16.
//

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

// Need to make sure we have M_PI, etc
#define _USE_MATH_DEFINES

#include "InterSpec_config.h"

#include <cmath>
#include <regex>
#include <tuple>
#include <cstring>
#include <vector>
#include <memory>
#include <iomanip>
#include <utility>
#include <stdio.h>
#include <sstream>
#include <iostream>
#include <algorithm>
#include <stdexcept>
#include <functional>
#include <type_traits>

#include <boost/math/distributions/chi_squared.hpp>

#include "Wt/WModelIndex.h"

#include "InterSpec/PeakEdit.h"
#include "InterSpec/PeakModel.h"
#include "InterSpec/InterSpec.h"
#include "InterSpec/MathFormula.h"
#include "SpecUtils/StringAlgo.h"
#include "InterSpec/InterSpecApp.h"
#include "InterSpec/TerminalModel.h"
#include "InterSpec/DetectorPeakResponse.h"
#include "InterSpec/ReferencePhotopeakDisplay.h"



// The regex in GCC 4.8.x does not have working regex
#if( defined(__GLIBCXX__) && (__cplusplus < 201402L) )
static_assert( defined(_GLIBCXX_REGEX_DFS_QUANTIFIERS_LIMIT) \
              || defined(_GLIBCXX_REGEX_STATE_LIMIT) \
              || (defined(_GLIBCXX_RELEASE) && _GLIBCXX_RELEASE > 4), "GCC 4.8 is not supported due to buggy regex implementation" );
#endif


namespace {
    /* Regex Expressions */
    // "name = expression", but not "name == expression"
    const char * const ns_variableAssignmentRegexArg = "^\\s*([A-Za-z]\\w*)\\s*=(?!=)\\s*(\\S.*)$";
    const char * const ns_validVariableRegexArg = "^_?[a-zA-Z]\\w*$";
    
    // No formula or command needs to be anywhere near this long.  With the standard library of GCC, std::regex uses some
    //  hundred bytes of stack for each character it matches, so without a limit, the input could end the program.
    const size_t ns_maxInputLength = 4096;

    // Six digits, which is about as many as the single precision values of spectra have, but never less than all of the
    //  digits before the decimal point, so counts arent rounded.
    std::string convertDoubleTypeToString(const double value)
    {
        if( std::isnan(value) )
            return "nan";  // Windows would print, e.g., "-nan(ind)"
        
        std::ostringstream os;
        if( (std::fabs(value) >= 1.0E5) && (std::fabs(value) < 1.0E15) )
            os << std::fixed << std::setprecision(0);
        os << value;
        return os.str();
    }
    
    // Channel numbers are converted to an integer by dropping the fraction; SpecUtils checks if they are past the last channel.
    size_t channelIndex( const double channel )
    {
        if( !(channel > -1.0) )  // is also true for NaN
            throw std::runtime_error( convertDoubleTypeToString(channel) + " is not a channel; channel numbers start at zero" );
        return static_cast<size_t>( std::min( channel, 1.0E9 ) );
    }
    
    // Functions could give an answer that looks valid for an energy that is not a number.
    double checkedEnergy( const double energy )
    {
        if( std::isnan(energy) )
            throw std::runtime_error( "nan is not an energy" );
        return energy;
    }
    
    // Returns the position of the comma between the arguments of a command, or npos if there is only one argument.
    //  Commas in parentheses, like in "max(1,2)", are part of an argument.
    size_t argumentSeparator( const std::string &arguments )
    {
        int depth = 0;
        for( size_t i = 0; i < arguments.size(); ++i )
        {
            if( arguments[i] == '(' )
                ++depth;
            else if( arguments[i] == ')' )
                --depth;
            else if( (arguments[i] == ',') && (depth == 0) )
                return i;
        }
        return std::string::npos;
    }
}

/* To add a function that can be used in expressions:
     1. Add a member function to TerminalModel that returns a double, and whose arguments are all doubles or strings.
        It should throw a std::exception, with a message for the user, if it can not give an answer.
     2. In the TerminalModel constructor, call `addFunction( description, function, tags, toolTip )`, where:
          - description: how to call the function, e.g. "peakArea( energy )"; the part before the parenthesis is the name
            of the function, and the whole is what the command menu shows, and puts into the text input.
          - tags: words, separated by spaces, that will find the function when searching the command menu.
          - toolTip: (HTML) text for the tool-tip in the command menu.
        The functions are listed in the command menu in the order they are added.

   Arguments that are strings can be given as quoted text, or as one of the names in #MathFormula::Syntax::string_constants
   that the TerminalModel constructor defines; the user gets an error message if an argument is of the wrong type.
 */

namespace
{
  // What an argument of type T of a member function is, as an argument to a function in a formula.
  template<typename T>
  constexpr bool is_number_arg = std::is_same<typename std::decay<T>::type,double>::value;

  template<typename T>
  using FormulaArg = typename std::conditional<is_number_arg<T>,double,std::string>::type;

  template<typename... Args, size_t... I>
  double call_with( TerminalModel * const model, double (TerminalModel::*function)( Args... ),
                    const std::vector<MathFormula::Argument> &args, std::index_sequence<I...> )
  {
    return (model->*function)( std::get<FormulaArg<Args>>( args[I] )... );
  }//double call_with(...)
}//namespace


template<typename... Args>
void TerminalModel::addFunction( const std::string &description, double (TerminalModel::*function)( Args... ),
                                 const std::string &tags, const std::string &toolTip )
{
  addDropDownListItem( description, tags, toolTip );

  MathFormula::Function definition;
  definition.args = { (is_number_arg<Args> ? MathFormula::ArgType::Number : MathFormula::ArgType::Text)... };
  definition.eval = [this,function]( const std::vector<MathFormula::Argument> &args ) -> double {
    return call_with( this, function, args, std::index_sequence_for<Args...>{} );
  };

  m_syntax.functions[description.substr( 0, description.find('(') )] = definition;
}//void addFunction(...)



// Main Methods
// Constructor
TerminalModel::TerminalModel( InterSpec* viewer )
{
    m_viewer = viewer;
    
  m_foregroundHistogram = m_viewer->displayedHistogram( SpecUtils::SpectrumType::Foreground );
  m_backgroundHistogram = m_viewer->displayedHistogram( SpecUtils::SpectrumType::Background );
  m_secondaryHistogram  = m_viewer->displayedHistogram( SpecUtils::SpectrumType::SecondForeground );
    
    /* Note: The order you add functions/commands WILL MATTER for how it is displayed in the search menu!
             Commands are listed by the order the addCommand/addFunction methods are called. */
    
    m_commandMap = CommandMap();
    addDropDownListHeader( "Peak Commands" );
    addCommand( "searchPeak", SearchPeakCommand );
    addCommand( "deletePeak", DeletePeakCommand );
    addCommand( "refitPeak" , RefitPeakCommand  );
    
    addDropDownListHeader( "Spectrum Viewer Commands" );
    addCommand( "setRange"  , SetEnergyRangeCommand );
    addCommand( "setYRange"  , SetYaxisRangeCommand );
    addCommand( "setLogYAxisMin"  , SetLogYAxisMinCommand );
    addDropDownListSeparator();
    
    addDropDownListHeader( "Nuclide Commands" );
    addCommand( "setNuclide", SetNuclideCommand );
    addDropDownListSeparator();
    
    addDropDownListHeader( "Variable Commands" );
    addCommand( "showDefinedVariables"    , VarmapCommand );
    addCommand( "clearVariable"  , ClearVarCommand   );
    addDropDownListSeparator();
    
    addDropDownListHeader( "Terminal Commands" );
    addCommand( "darken"    , DarkenCommand     );
    addCommand( "lighten"   , LightenCommand    );
    addDropDownListSeparator();
    
    addCommand( "saveFile"  , SaveCommand       );      // currently unfinished
    
  m_syntax.integer_operators = true;

  addDropDownListHeader( "Live Time / Real Time Functions" );
  addFunction( "liveTime()", &TerminalModel::liveTimeWithoutArgument,
               "live_time live time spectra foreground fg background bg secondary sfg",
               "Automatically detects single spectrum and returns its <b>live time value</b>. Returns <b><span "
               "class='ErrorTxt'>error message</span></b> if multiple or no spectra detected." );
  addFunction( "liveTimeOf( spectrum )", &TerminalModel::liveTime,
               "live_time live time spectra foreground fg background bg secondary sfg",
               "Returns the <b>live time</b> (in seconds) of <i>spectrum</i>, or <b>0</b> if not known. Returns "
               "<b><span class='ErrorTxt'>error message</span></b> if <i>spectrum</i> was not detected." );
  addFunction( "realTime()", &TerminalModel::realTimeWithoutArgument,
               "real_time real time spectra foreground fg background bg secondary sfg",
               "Automatically detects single spectrum and returns its <b>real time value</b>. Returns <b><span "
               "class='ErrorTxt'>error message</span></b> if multiple or no spectra detected." );
  addFunction( "realTimeOf( spectrum )", &TerminalModel::realTime,
               "real_time real time spectra foreground fg background bg secondary sfg",
               "Returns the <b>real time</b> (in seconds) of <i>spectrum</i>, or <b>0</b> if not known. Returns "
               "<b><span class='ErrorTxt'>error message</span></b> if <i>spectrum</i> was not detected." );

  addDropDownListHeader( "Nuclide Functions" );
  addFunction( "nuclideIntensity( energy )", &TerminalModel::nuclideIntensity,
               "br B.R. energy nuclides age particles highest",
               "Gets the nuclide’s <b>intensity value</b> at a specified <i>energy</i>. Returns <b><span "
               "class='ErrorTxt'>error message</span></b> if no energy value could be matched with user’s "
               "specification or no nuclide is shown." );
  addFunction( "nuclideIntensityForParticle( particle, energy )", &TerminalModel::nuclideIntensityForParticle,
               "br B.R. energy nuclides age particles highest",
               "Gets nuclide’s <b>intensity value</b> at specified <i>energy</i> and <i>particle</i>. Returns "
               "<b><span class='ErrorTxt'>error message</span></b> if both of these parameters could not be "
               "matched." );

  addDropDownListHeader( "Gamma Functions - with Spectrum argument" );
  addFunction( "numGammasFor( spectrum )", &TerminalModel::numGammaChannelsFor,
               "number of gammas num_gammas gamma channels numbers for spectrum spectra",
               "Returns <b>minimum number of channels</b> of channel energies or gamma counts for spectrum. "
               "Returns 0 if neither is defined." );
  addFunction( "gammaChannelFor( spectrum, energy )", &TerminalModel::gammaChannelFor,
               "gammas channels gamma_channels for spectrum spectra",
               "Returns <b>gamma channel</b> containing energy. If <i>energy</i> is below zero, then 0 is "
               "returned. If the <i>energy</i> is above the last channel, the last channel is returned." );
  addFunction( "gammaContentFor( spectrum, energy )", &TerminalModel::gammaChannelCountFor,
               "gammas contents gamma_contents channel channels for spectrum spectra",
               "Returns <b>gamma channel contents</b> for a specified spectrum in a specified channel. Returns 0 "
               "if channel <i>energies</i> is not defined or <i>channel</i> is invalid (too large)." );
  addFunction( "gammaLowerFor( spectrum, energy )", &TerminalModel::gammaChannelLowerEnergyFor,
               "gammas lower_energy gamma_energy energies energy lower for spectrum spectra",
               "Returns <b>lower energy</b> of specified <i>gamma channel</i> for a specified spectrum." );
  addFunction( "gammaCenterFor( spectrum, energy )", &TerminalModel::gammaChannelCentralEnergyFor,
               "gammas center_energy gamma channels central energy energies for spectrum spectra",
               "Returns <b>central energy</b> of specified <i>gamma channel</i> for a specified spectrum. For "
               "last channel, returns width of second-to-last channel." );
  addFunction( "gammaUpperFor( spectrum, energy )", &TerminalModel::gammaChannelHigherEnergyFor,
               "gammas upper_energy gamma_channels channels upper higher bound energy energies for spectrum "
               "spectra",
               "Returns <b>energy</b> for a spectra just past energy range the specified <i>channel</i> "
               "contains. Returns error if channel is invalid." );
  addFunction( "gammaWidthFor( spectrum, energy )", &TerminalModel::gammaChannelWidthFor,
               "gammas widths gamma_channels channels width for spectrum spectra",
               "Returns <b>energy width</b> of a channel. If at last channel, then <b>width of second-to-last "
               "channel</b> is returned." );
  addFunction( "gammaIntegralFor( spectrum, energy_low, energy_high )", &TerminalModel::gammaIntegralFor,
               "gammas gamma channels integral integrate total lower bound upper higher x sum for spectrum "
               "spectra",
               "Get <b>integral of gamma counts</b> between <i>energy_low</i> and <i>energy_high</i> for a "
               "spectrum. Returns <b>0</b> if channel energies or gamma counts invalid." );
  addFunction( "gammaSumFor( spectrum, start_bin, end_bin )", &TerminalModel::gammaSumFor,
               "gammas gamma channels sum add added total two arguments for spectrum spectra",
               "Get the <b>sum of gamma channel contents</b> for all channels in between (inclusive) "
               "<i>start_bin</i> and <i>end_bin</i> for a spectrum. Returns 0 if start_bin too large or gamma "
               "counts invalid. If end_bin too large, then it will be clamped to number of channels." );
  addFunction( "gammaMinFor( spectrum )", &TerminalModel::gammaMinFor,
               "gammas gamma channels minimum min energy energies for spectrum spectra",
               "Returns <b>minimum gamma energy</b>." );
  addFunction( "gammaMaxFor( spectrum )", &TerminalModel::gammaMaxFor,
               "gammas gamma channels maximum max energy energies for spectrum spectra",
               "Returns <b>maximum gamma energy</b>." );
  addDropDownListSeparator();

  addDropDownListHeader( "Gamma Functions - without Spectrum argument" );
  addFunction( "numGammas()", &TerminalModel::numGammaChannels,
               "number of gammas num_gammas gamma channels numbers",
               "Returns <b>minimum number of channels</b> of channel energies or gamma counts for spectrum. "
               "Returns 0 if neither is defined. Automatically detects displayed spectrum, returns <b><span "
               "class='ErrorTxt'>error message</span></b> if multiple or no spectra detected." );
  addFunction( "gammaChannel( energy )", &TerminalModel::gammaChannelAt,
               "gammas channels gamma_channels",
               "Returns <b>gamma channel</b> containing energy. If <i>energy</i> is below zero, then 0 is "
               "returned. If the <i>energy</i> is above the last channel, the last channel is returned. "
               "Automatically detects displayed spectrum, returns <b><span class='ErrorTxt'>error "
               "message</span></b> if multiple or no spectra detected." );
  addFunction( "gammaContent( energy )", &TerminalModel::gammaChannelCountAt,
               "gammas contents gamma_contents channel channels",
               "Returns <b>gamma channel contents</b> for a specified spectrum in a specified channel. Returns 0 "
               "if channel <i>energies</i> is not defined or <i>channel</i> is invalid (too large). "
               "Automatically detects displayed spectrum, returns <b><span class='ErrorTxt'>error "
               "message</span></b> if multiple or no spectra detected." );
  addFunction( "gammaLower( energy )", &TerminalModel::gammaChannelLowerEnergyAt,
               "gammas lower_energy gamma_energy energies energy lower",
               "Returns <b>lower energy</b> of specified <i>gamma channel</i> for a specified spectrum. "
               "Automatically detects displayed spectrum, returns <b><span class='ErrorTxt'>error "
               "message</span></b> if multiple or no spectra detected." );
  addFunction( "gammaCenter( energy )", &TerminalModel::gammaChannelCentralEnergyAt,
               "gammas center_energy gamma channels central energy energies",
               "Returns <b>central energy</b> of specified <i>gamma channel</i> for a specified spectrum. For "
               "last channel, returns width of second-to-last channel. Automatically detects displayed spectrum, "
               "returns <b><span class='ErrorTxt'>error message</span></b> if multiple or no spectra detected." );
  addFunction( "gammaUpper( energy )", &TerminalModel::gammaChannelHigherEnergyAt,
               "gammas upper_energy gamma_channels channels upper higher bound energy energies",
               "Returns <b>energy</b> for a spectra just past energy range the specified <i>channel</i> "
               "contains. Returns error if channel is invalid. Automatically detects displayed spectrum, returns "
               "<b><span class='ErrorTxt'>error message</span></b> if multiple or no spectra detected." );
  addFunction( "gammaWidth( energy )", &TerminalModel::gammaChannelWidthAt,
               "gammas widths gamma_channels channels width",
               "Returns <b>energy width</b> of a channel. If at last channel, then <b>width of second-to-last "
               "channel</b> is returned. Automatically detects displayed spectrum, returns <b><span "
               "class='ErrorTxt'>error message</span></b> if multiple or no spectra detected." );
  addFunction( "gammaEnergyForChannel( energy )", &TerminalModel::gammaEnergyForChannelAt,
               "gammas gamma energy channels",
               "Returns the energy corresponding to the provided fractional channel; e.x., if you pass in "
               "integer, will return lower energy of the channel. Automatically detects displayed spectrum, "
               "returns <b><span class='ErrorTxt'>error message</span></b> if multiple or no spectra detected." );
  addFunction( "gammaIntegral( energy_low, energy_high )", &TerminalModel::gammaIntegralAt,
               "gammas gamma channels integral integrate total lower bound upper higher x sum",
               "Get <b>integral of gamma counts</b> between <i>energy_low</i> and <i>energy_high</i> for a "
               "spectrum. Returns <b>0</b> if channel energies or gamma counts invalid. Automatically detects "
               "displayed spectrum, returns <b><span class='ErrorTxt'>error message</span></b> if multiple or no "
               "spectra detected." );
  addFunction( "gammaSum( start_bin(int), end_bin(int) )", &TerminalModel::gammaSumAt,
               "gammas gamma channels sum add added total two arguments",
               "Get the <b>sum of gamma channel contents</b> for all channels in between (inclusive) "
               "<i>start_bin</i> and <i>end_bin</i> for a spectrum. Returns 0 if start_bin too large or gamma "
               "counts invalid. If end_bin too large, then it will be clamped to number of channels. "
               "Automatically detects displayed spectrum, returns <b><span class='ErrorTxt'>error "
               "message</span></b> if multiple or no spectra detected." );
  addFunction( "gammaMin()", &TerminalModel::gammaMin,
               "gammas gamma channels minimum min energy energies",
               "Returns <b>minimum gamma energy</b>. Automatically detects displayed spectrum, returns <b><span "
               "class='ErrorTxt'>error message</span></b> if multiple or no spectra detected." );
  addFunction( "gammaMax()", &TerminalModel::gammaMax,
               "gammas gamma channels maximum max energy energies",
               "Returns <b>maximum gamma energy</b>. Automatically detects displayed spectrum, returns <b><span "
               "class='ErrorTxt'>error message</span></b> if multiple or no spectra detected." );

  addDropDownListHeader( "Peak Functions" );
  addFunction( "peakArea( energy )", &TerminalModel::peakArea,
               "areas peaks peak area",
               "Returns a peak’s <b>area</b> at a specified <i>energy</i>. Returns <b>0</b> if no peak was found." );
  addFunction( "peakMean( energy )", &TerminalModel::peakMean,
               "mean peaks average middle mid-point top",
               "Returns a peak’s <b>mean</b> at a specified <i>energy</i>. Returns <b>0</b> if no peak was found." );
  addFunction( "peakSigma( energy )", &TerminalModel::peakSigma,
               "sigma peaks gaussian gauss",
               "Returns a peak’s <b>sigma</b> at a specified <i>energy</i>. Returns <b>0</b> if no peak "
               "found.</td><td><i>*Peak must be gaussian or else error is returned." );
  addFunction( "peakFwhm( energy )", &TerminalModel::peakFwhm,
               "fwhm peaks fullwidth halfmaximum full width at half maximum",
               "Returns a peak’s <b>full width at half-maximum (FWHM)</b> at a specified <i>energy</i>. Returns "
               "<b>0</b> if no peak found." );
  addFunction( "peakAmp( energy )", &TerminalModel::peakAmp,
               "amplitude peaks amps period periodic",
               "Returns a peak’s <b>amplitude</b> at a specified <i>energy</i>. Returns <b>0</b> if no peak "
               "found." );
  addFunction( "peakChi2Dof( energy )", &TerminalModel::peakChi2dof,
               "chi squared peaks chisquared chi-squared degree degrees of freedom dof chi^2",
               "Returns a peak’s <b>chi-squared degrees of freedom</b> at a specified <i>energy</i>. Returns "
               "<b>0</b> if no peak found." );
  addFunction( "peakGauss( energy, x0, x1 )", &TerminalModel::peakGaussianIntegral,
               "gaussian integral peaks euler-poisson",
               "Returns a peak’s <b>gaussian integral</b> at a specified <i>energy</i> and <i>bounds</i>. "
               "Returns <b>0</b> if no peak found or x-boundaries are equivalent." );

  addDropDownListHeader( "Detector Response Functions" );
  addFunction( "drfFWHM( energy )", &TerminalModel::drfFWHM,
               "drf detector response FWHM",
               "Returns the full-width-at-half-maximum according to the current detector response function, for "
               "the specified energy." );
  addFunction( "drfIntrinsicEff( energy )", &TerminalModel::drfIntrinsicEff,
               "drf detector response intrinsic efficiency",
               "Returns the intrinsic efficiency (i.e., probability of gamma striking the face of the detector "
               "crystal contributing towards a peak) for the specified energy." );
  addFunction( "drfGeometricEff( distance )", &TerminalModel::drfGeometricEff,
               "drf detector response geometric efficiency",
               "Returns the fraction of gammas emitted from a point source at the specified distance from the "
               "detector face, that will strike the face of the detector crystal (which is the setback behind "
               "the detector face)." );
  addFunction( "drfEfficiency( energy, distance )", &TerminalModel::drfEfficiency,
               "drf detector response efficiency",
               "Returns the fraction of gammas, at the specified energy and distance, that will contribute to a "
               "photo-peak." );

  addDropDownListHeader( "Statistical Functions" );
  addFunction( "pValueFromChiSquare( chiScore, df )", &TerminalModel::pValueFromChiSquare,
               "p-value pvals chi2 chi^2 chisquared chi-squared pvalues p value values stats statistics",
               "Returns the p-value from a specific chi-score and degrees of freedom." );

  addDropDownListHeader( "Trigonometric Functions" );
  addFunction( "toAngle( radians )", &TerminalModel::toAngle,
               "trig trigonometry trigonometric sin cos sin cosine angle radians to_angle to angle convert "
               "conversion pi 180 degrees",
               "Returns the <b>angle</b> value for a given <i>radian</i>." );
  addFunction( "toRadians( angle )", &TerminalModel::toRadians,
               "trig trigonometry trigonometric sin cos sin cosine angle radians to_angle to angle convert "
               "conversion pi 180 degrees",
               "Returns the <b>radian</b> value for a given <i>angle</i>." );

  m_syntax.constants["_sqrt2"] = 1.41421356237309504880;

  // Names for the arguments of functions, so quotes dont have to be used.
  m_syntax.string_constants["foreground"] = m_syntax.string_constants["fg"] = "fg";
  m_syntax.string_constants["secondaryforeground"] = m_syntax.string_constants["sfg"] = "sfg";
  m_syntax.string_constants["background"] = m_syntax.string_constants["bg"] = "bg";
  for( const char * const particle : {"xray", "gamma", "alpha", "beta"} )
    m_syntax.string_constants[particle] = particle;
}//TerminalModel( InterSpec* viewer )


// Set the Spectrum Viewer to extract data from it
void TerminalModel::setViewer( InterSpec* spectViewer )
{
    m_viewer = spectViewer;
}

// Determines input type of a user-inputted string
TerminalModel::InputType TerminalModel::inputType(const std::string& input)
{
  std::regex variableAssignmentRegex( ns_variableAssignmentRegexArg );
  
    if (std::regex_match(input, variableAssignmentRegex))
        return VariableAssignment;
    
    else if (std::regex_match(input, std::regex(commandRegex()) ) && m_commandMap.count( input.substr(0, input.find("(")) ))
        return Command;
    
    // Default input
    return Operation;
}

// Replace Unicode math symbols, and typographic quotes, with the ASCII equivalents we understand.
// On-screen keyboards (especially the Android Samsung keyboard) often present these as the
// "natural" math symbols when the user picks them from a math/symbols panel, so they show up
// in input where the user expected a plain * or / to work; iOS likewise changes quotes.
// Done as a UTF-8 byte replacement so we don't need a Unicode-aware string library here.
static void normalize_math_unicode( std::string &s )
{
    struct { const char *from; char to; } map[] = {
        { "\xC3\x97",     '*' }, // U+00D7 MULTIPLICATION SIGN
        { "\xC3\xB7",     '/' }, // U+00F7 DIVISION SIGN
        { "\xE2\x88\x92", '-' }, // U+2212 MINUS SIGN
        { "\xE2\x88\x97", '*' }, // U+2217 ASTERISK OPERATOR
        { "\xE2\x88\x95", '/' }, // U+2215 DIVISION SLASH
        { "\xE2\x80\x9C", '"' }, // U+201C LEFT DOUBLE QUOTATION MARK
        { "\xE2\x80\x9D", '"' }, // U+201D RIGHT DOUBLE QUOTATION MARK
    };
    for( const auto &m : map ) {
        const size_t flen = std::strlen( m.from );
        size_t pos = 0;
        while( (pos = s.find( m.from, pos )) != std::string::npos ) {
            s.replace( pos, flen, 1, m.to );
            pos += 1;
        }
    }
}


double TerminalModel::evaluateExpression( const std::string &expression )
{
  std::vector<double> values;
  m_syntax.variables.clear();
  for( const VariableMap::value_type &variable : m_variables )
  {
    m_syntax.variables.push_back( variable.first );
    values.push_back( variable.second );
  }

  return MathFormula( expression, m_syntax ).eval( values.data() );
}//double evaluateExpression( const std::string &expression )


double TerminalModel::evaluateCommandArgument( const std::string &expression )
{
  const double answer = evaluateExpression( expression );
  if( !std::isfinite(answer) )
    throw std::runtime_error( "'" + SpecUtils::trim_copy(expression) + "' does not give a finite number" );
  return answer;
}//double evaluateCommandArgument( const std::string &expression )


// Evalutes inputted string into a result string
std::string TerminalModel::evaluate( std::string input )
{
  SpecUtils::trim( input );
  normalize_math_unicode( input );

  if( input.empty() )
    return "";

  if( input.size() > ns_maxInputLength )
    return "Error: The input is too long; it can have up to " + std::to_string(ns_maxInputLength) + " characters";

  try
  {
    switch( inputType(input) )
    {
      case Command:             return doCommand( input );
      case VariableAssignment:  return assignVariable( input );
      case Operation:           return convertDoubleTypeToString( evaluateExpression(input) );
    }//switch( inputType(input) )
  }catch( const MathFormula::Error &e )
  {
    const std::string where = (e.position < input.size()) ? (" (at character " + std::to_string(e.position + 1) + ")")
                                                          : std::string();
    return "Error: " + std::string(e.what()) + where;
  }catch( const std::exception &e )
  {
    return "Error: " + std::string(e.what());
  }//try / catch

  return "";
}//std::string evaluate( std::string input )


void TerminalModel::addDropDownListItem( const std::string& item, const std::string& tags, const std::string& toolTip ) {
    m_dropDownList.push_back( CommandHelperTuple( item, tags, toolTip ) );
}
void TerminalModel::addDropDownListHeader( const std::string& header ) { addDropDownListItem( "<header:" + header ); }
void TerminalModel::addDropDownListSeparator()                         { addDropDownListItem( "<separator>" ); }
TerminalModel::CommandHelperList TerminalModel::commandsFunctionsList()               { return m_dropDownList; }


// Function helpers
// Updates all the spectra
void TerminalModel::updateHistograms()
{
    m_foregroundHistogram = m_viewer->displayedHistogram( SpecUtils::SpectrumType::Foreground );
    m_backgroundHistogram = m_viewer->displayedHistogram( SpecUtils::SpectrumType::Background );
    m_secondaryHistogram  = m_viewer->displayedHistogram( SpecUtils::SpectrumType::SecondForeground );
}

// These methods help extract the live/real time of the foreground, secondary foreground, background
double TerminalModel::foregroundLiveTime() {
    m_foregroundHistogram = m_viewer->displayedHistogram( SpecUtils::SpectrumType::Foreground );
    if (m_foregroundHistogram == nullptr) throw std::runtime_error( "Foreground could not be detected" );
    return m_foregroundHistogram->live_time();
}
double TerminalModel::foregroundRealTime() {
    m_foregroundHistogram = m_viewer->displayedHistogram( SpecUtils::SpectrumType::Foreground );
    if (m_foregroundHistogram == nullptr) throw std::runtime_error( "Foreground could not be detected" );
    return m_foregroundHistogram->real_time();
}
double TerminalModel::secondaryForegroundLiveTime() {
    m_foregroundHistogram = m_viewer->displayedHistogram( SpecUtils::SpectrumType::Foreground );
    if (m_secondaryHistogram == nullptr) throw std::runtime_error( "Secondary foreground could not be detected" );
    return m_secondaryHistogram->live_time();
}
double TerminalModel::secondaryForegroundRealTime() {
    m_secondaryHistogram = m_viewer->displayedHistogram( SpecUtils::SpectrumType::SecondForeground );
    if (m_secondaryHistogram == nullptr) throw std::runtime_error( "Secondary foreground could not be detected" );
    return m_secondaryHistogram->real_time();
}
double TerminalModel::backgroundLiveTime() {
    m_backgroundHistogram = m_viewer->displayedHistogram( SpecUtils::SpectrumType::Background );
    if (m_backgroundHistogram == nullptr) throw std::runtime_error( "Background could not be detected" );
    return m_backgroundHistogram->live_time();
}
double TerminalModel::backgroundRealTime() {
    m_backgroundHistogram = m_viewer->displayedHistogram( SpecUtils::SpectrumType::Background );
    if (m_backgroundHistogram == nullptr) throw std::runtime_error( "Background could not be detected" );
    return m_backgroundHistogram->real_time();
}

double TerminalModel::nuclideIntensity( const double energy )
{
  ReferencePhotopeakDisplay *nuclideReference = m_viewer->referenceLinesWidget();
  if( !nuclideReference )
    throw std::runtime_error( "ReferencePhotopeakDisplay is currently NULL." );
  
  const ReferenceLineInfo& nuclideInfo = nuclideReference->currentlyShowingNuclide();
        
  if( nuclideInfo.m_validity != ReferenceLineInfo::InputValidity::Valid )
    throw std::runtime_error( "No nuclide is currently being shown." );
  
  
  double nearest_intensity = -1.0, nearest_distance = 1.0E6;
  
  for( const ReferenceLineInfo::RefLine &line : nuclideInfo.m_ref_lines )
  {
    const double dist = fabs(line.m_energy - energy);
    if( dist < nearest_distance )
    {
      nearest_intensity = line.m_normalized_intensity; // TODO: do we want line.m_decay_intensity here?
      nearest_distance = dist;
    }
  }//
  
  if( nearest_distance > 0.1 )
    throw std::runtime_error( "Intensity value not found for nuclide at specified intensity." );
  
  return nearest_intensity;
}//TerminalModel::nuclideIntensity(...)


double TerminalModel::nuclideIntensityForParticle(  std::string particle, const double energy )
{
  ReferencePhotopeakDisplay *nuclideReference = m_viewer->referenceLinesWidget();
  if( !nuclideReference )
    throw std::runtime_error( "ReferencePhotopeakDisplay is currently NULL." );
  
  const ReferenceLineInfo& nuclideInfo = nuclideReference->currentlyShowingNuclide();
  
  if( nuclideInfo.m_validity != ReferenceLineInfo::InputValidity::Valid )
    throw std::runtime_error( "No nuclide is currently being shown." );
  
  SpecUtils::to_lower_ascii( particle );
  if( (particle == "x-ray") || (particle == "x ray") )
    particle = "xray";
  
  ReferenceLineInfo::RefLine::Particle particle_type;
  
  if( particle == "xray" )
    particle_type = ReferenceLineInfo::RefLine::Particle::Xray;
  else if( particle == "alpha" )
    particle_type = ReferenceLineInfo::RefLine::Particle::Alpha;
  else if( particle == "beta" )
    particle_type = ReferenceLineInfo::RefLine::Particle::Beta;
  else if( particle == "gamma")
    particle_type = ReferenceLineInfo::RefLine::Particle::Gamma;
  else
    throw std::runtime_error( "Particle type must be one of {'xray', 'alpha', 'beta', 'gamma'}" );
  
  double nearest_intensity = -1.0, nearest_distance = 1.0E6;
  
  for( const ReferenceLineInfo::RefLine &line : nuclideInfo.m_ref_lines )
  {
    if( line.m_particle_type != particle_type )
      continue;
    
    const double dist = fabs(line.m_energy - energy);
    if( dist < nearest_distance )
    {
      nearest_intensity = line.m_normalized_intensity; // TODO: do we want line.m_decay_intensity here?
      nearest_distance = dist;
    }
  }//
  
  if( nearest_distance > 0.1 )
    throw std::runtime_error( "Intensity value not found for nuclide at specified intensity." );
  
  return nearest_intensity;
}//nuclideIntensityForParticle(...)


double TerminalModel::nuclideEnergy( const double intensity )
{
  ReferencePhotopeakDisplay *nuclideReference = m_viewer->referenceLinesWidget();
  if( !nuclideReference )
    throw std::runtime_error( "ReferencePhotopeakDisplay is currently NULL." );
  
  const ReferenceLineInfo& nuclideInfo = nuclideReference->currentlyShowingNuclide();
  
  if( nuclideInfo.m_validity != ReferenceLineInfo::InputValidity::Valid )
    throw std::runtime_error( "No nuclide is currently being shown." );
  
  double nearest_energy = -1.0, nearest_distance = 1.0E6;
  for( const ReferenceLineInfo::RefLine &line : nuclideInfo.m_ref_lines )
  {
    const double dist = fabs(line.m_normalized_intensity - intensity); // TODO: do we want line.m_decay_intensity here?
    if( dist < nearest_distance )
    {
      nearest_energy = line.m_energy;
      nearest_distance = dist;
    }
  }//
  
  if( nearest_distance > 0.01 )
    throw std::runtime_error( "Intensity value within 0.01 of " + std::to_string(intensity) + " not found." );
  
  return nearest_energy;
}//nuclideEnergy(...)


// Return the live time of either the foreground, background, or secondary foreground (determined in argument by user)
// Throws error if invalid name is provided.
double TerminalModel::liveTime( const std::string& argument )
{
    const std::string& arg (argument);
    
    m_foregroundHistogram = m_viewer->displayedHistogram( SpecUtils::SpectrumType::Foreground );
    m_backgroundHistogram = m_viewer->displayedHistogram( SpecUtils::SpectrumType::Background );
    m_secondaryHistogram = m_viewer->displayedHistogram( SpecUtils::SpectrumType::SecondForeground );
    
    if ( std::regex_match( arg, std::regex( "^(\\s*(foreground|fg)\\s*)$", std::regex::icase ) ) )    // foreground
        return foregroundLiveTime();
    else if ( std::regex_match( arg, std::regex( "^(\\s*(secondary|sfg|secondaryforeground|secondforeground)\\s*)$", std::regex::icase ) ) )  // second foreground
        return secondaryForegroundLiveTime();
    else if ( std::regex_match( arg, std::regex( "^(\\s*(background|bg|background|back)\\s*)$", std::regex::icase ) ) )  // background
        return backgroundLiveTime();
    
    // Throw an ecINVALID_NAME error if argument user provided is not valid
    throw std::runtime_error( "Invalid argument for function 'live_time'" );
}

// Return the the live time of only single live time value.
// Throws error if multiple live time values are found.
double TerminalModel::liveTimeWithoutArgument()
{
    updateHistograms();
    
    if (!m_foregroundHistogram && !m_secondaryHistogram && !m_backgroundHistogram)
        throw std::runtime_error( "No spectra detected. Please add a spectrum to use." );
    
    if (m_foregroundHistogram && !m_secondaryHistogram && !m_backgroundHistogram)
        return m_foregroundHistogram->live_time();
    else if (!m_foregroundHistogram && m_secondaryHistogram && !m_backgroundHistogram)
        return m_secondaryHistogram->live_time();
    else if (!m_foregroundHistogram && !m_secondaryHistogram && m_backgroundHistogram)
        return m_backgroundHistogram->live_time();
    
    else if ( m_foregroundHistogram && m_secondaryHistogram && m_backgroundHistogram &&
                m_foregroundHistogram->live_time() == m_secondaryHistogram->live_time() && m_secondaryHistogram->live_time() == m_backgroundHistogram->live_time() )
        return m_foregroundHistogram->live_time();
    else if ( m_foregroundHistogram && !m_secondaryHistogram && m_backgroundHistogram && m_foregroundHistogram->live_time() == m_backgroundHistogram->live_time() )
        return m_foregroundHistogram->live_time();
    else if ( m_foregroundHistogram && m_secondaryHistogram && !m_backgroundHistogram && m_foregroundHistogram->live_time() == m_secondaryHistogram->live_time() )
        return m_foregroundHistogram->live_time();
    else if ( !m_foregroundHistogram && m_secondaryHistogram && m_backgroundHistogram && m_backgroundHistogram->live_time() == m_secondaryHistogram->live_time() )
        return m_backgroundHistogram->live_time();
    
    else
        throw std::runtime_error( "Multiple spectra detected. Please specify a spectrum to use." );
}

// Return the real time of either the foreground, background, or secondary foreground (determined in argument by user)
// Throws error if multiple live time values are found
double TerminalModel::realTime( const std::string& argument )
{
    const std::string& arg (argument);
    
    if ( std::regex_match( arg, std::regex( "^(\\s*(foreground|fg)\\s*)$", std::regex::icase ) ) )    // foreground
        return foregroundRealTime();
    else if ( std::regex_match( arg, std::regex( "^(\\s*(secondary|sfg|secondaryforeground|secondforeground)\\s*)$", std::regex::icase ) ) )  // second foreground
        return secondaryForegroundRealTime();
    else if ( std::regex_match( arg, std::regex( "^(\\s*(background|bg|background|back)\\s*)$", std::regex::icase ) ) )  // background
        return backgroundRealTime();
    
    // Throw an ecINVALID_NAME error if argument user provided is not valid
    throw std::runtime_error( "Invalid argument for function 'real_time'" );
}

// Return the the real time of only single real time value.
// Throws error if multiple real time values are found.
double TerminalModel::realTimeWithoutArgument()
{
    updateHistograms();
    
    if (!m_foregroundHistogram && !m_secondaryHistogram && !m_backgroundHistogram)
        throw std::runtime_error( "No spectra detected. Please add a spectrum to use." );
    
    if (m_foregroundHistogram && !m_secondaryHistogram && !m_backgroundHistogram)
        return m_foregroundHistogram->real_time();
    else if (!m_foregroundHistogram && m_secondaryHistogram && !m_backgroundHistogram)
        return m_secondaryHistogram->real_time();
    else if (!m_foregroundHistogram && !m_secondaryHistogram && m_backgroundHistogram)
        return m_backgroundHistogram->real_time();
    
    else if ( m_foregroundHistogram && m_secondaryHistogram && m_backgroundHistogram &&
             m_foregroundHistogram->real_time() == m_secondaryHistogram->real_time() && m_secondaryHistogram->real_time() == m_backgroundHistogram->real_time() )
        return m_foregroundHistogram->real_time();
    else if ( m_foregroundHistogram && !m_secondaryHistogram && m_backgroundHistogram && m_foregroundHistogram->real_time() == m_backgroundHistogram->real_time() )
        return m_foregroundHistogram->real_time();
    else if ( m_foregroundHistogram && m_secondaryHistogram && !m_backgroundHistogram && m_foregroundHistogram->real_time() == m_secondaryHistogram->real_time() )
        return m_foregroundHistogram->real_time();
    else if ( !m_foregroundHistogram && m_secondaryHistogram && m_backgroundHistogram && m_backgroundHistogram->real_time() == m_secondaryHistogram->real_time() )
        return m_backgroundHistogram->real_time();
    
    else
        throw std::runtime_error( "Multiple spectra detected. Please specify a spectrum to use." );
}

double TerminalModel::pValueFromChiSquare( const double chiSquareScore, const double df )
{
  try
  {
    const boost::math::chi_squared distribution( df );
    return 1 - boost::math::cdf( distribution, chiSquareScore );
  }catch( const std::exception & )
  {
    throw std::runtime_error( "Domain error calculating the p-value." );
  }
}//double pValueFromChiSquare( const double chiSquareScore, const double df )


double TerminalModel::toAngle( const double radians )
{
  return radians * (180.0/PhysicalUnits::pi);
}//double toAngle( const double radians )


double TerminalModel::toRadians( const double angle )
{
  return angle * (PhysicalUnits::pi/180.0);
}//double toRadians( const double angle )


float TerminalModel::gammaChannel( std::shared_ptr<const SpecUtils::Measurement> histogram, const double energy )
{
  auto cal = histogram ? histogram->energy_calibration() : nullptr;
  
  if( !cal || !cal->valid() )
    throw std::runtime_error( "No spectrum detected to gather corresponding gamma channel with energy." );
  
  return cal->channel_for_energy(energy);  //returns double
  //return histogram->find_gamma_channel( energy ); //returns int
}

// Gets the gamma channel count of a specific spectrum
float TerminalModel::gammaChannelContent( std::shared_ptr<const SpecUtils::Measurement> histogram, const double energy )
{
    if ( !histogram )
        throw std::runtime_error( "No spectrum detected to gather gamma channel count." );
    return histogram->gamma_channel_content( histogram->find_gamma_channel( checkedEnergy(energy) ) );
}

// Gets the lower energy of a gamma channel of a specific spectrum
float TerminalModel::gammaChannelLowerEnergy( std::shared_ptr<const SpecUtils::Measurement> histogram, const double channel )
{
    if ( !histogram )
        throw std::runtime_error( "No spectrum detected to gather gamma channel lower energy." );
    return histogram->gamma_channel_lower( channelIndex(channel) );
}

// Gets the central energy of a gamma channel of a specific spectrum
float TerminalModel::gammaChannelCentralEnergy( std::shared_ptr<const SpecUtils::Measurement> histogram, const double channel )
{
    if ( !histogram )
        throw std::runtime_error( "No spectrum detected to gather gamma channel central energy." );
    return histogram->gamma_channel_center( channelIndex(channel) );
}

// Gets the upper energy of a gamma channel of a specific spectrum
float TerminalModel::gammaChannelHigherEnergy( std::shared_ptr<const SpecUtils::Measurement> histogram, const double channel )
{
    if ( !histogram )
        throw std::runtime_error( "No spectrum detected to gather gamma channel lower energy." );
    return histogram->gamma_channel_upper( channelIndex(channel) );
}

float TerminalModel::gammaChannelWidth( std::shared_ptr<const SpecUtils::Measurement> histogram, const double channel )
{
    if ( !histogram )
        throw std::runtime_error( "No spectrum detected to gather gamma channel width." );
    return histogram->gamma_channel_width( channelIndex(channel) );
}


float TerminalModel::gammaEnergyForChannel( std::shared_ptr<const SpecUtils::Measurement> histogram, const double channel )
{
  auto cal = histogram ? histogram->energy_calibration() : nullptr;
  if ( !cal || !cal->valid() )
    throw std::runtime_error( "No spectrum or invalid energy calibration to convert channel to energy." );
  
  return cal->energy_for_channel( channel );
}


// Gets the gamma integral of a specific spectrum
double TerminalModel::gammaIntegral( std::shared_ptr<const SpecUtils::Measurement> histogram, double energyLow, double energyHigh )
{
    if ( !histogram )
        throw std::runtime_error( "No spectrum detected to gather gamma channel lower energy." );
    
    checkedEnergy( energyLow );
    checkedEnergy( energyHigh );
    
    if (energyLow > energyHigh)
        std::swap( energyLow, energyHigh );
    return histogram->gamma_integral( energyLow, energyHigh );
}

// Gets the gamma channel sum of a specific spectrum
double TerminalModel::gammaSum( std::shared_ptr<const SpecUtils::Measurement> histogram, const double startBin, const double endBin )
{
    if ( !histogram )
        throw std::runtime_error( "No spectrum detected to get gamma channel sum." );
  
    return histogram->gamma_channels_sum( channelIndex(startBin), channelIndex(endBin) );
}

double TerminalModel::numGammaChannels()
{
    updateHistograms();
    
    if (!m_foregroundHistogram && !m_secondaryHistogram && !m_backgroundHistogram)
        throw std::runtime_error( "No spectrum detected. Please add a spectrum to use." );
    
    if (m_foregroundHistogram && !m_secondaryHistogram && !m_backgroundHistogram)
        return m_foregroundHistogram->num_gamma_channels();
    else if (!m_foregroundHistogram && m_secondaryHistogram && !m_backgroundHistogram)
        return m_secondaryHistogram->num_gamma_channels();
    else if (!m_foregroundHistogram && !m_secondaryHistogram && m_backgroundHistogram)
        return m_backgroundHistogram->num_gamma_channels();
    
    else if ( m_foregroundHistogram && m_secondaryHistogram && m_backgroundHistogram &&
             m_foregroundHistogram->num_gamma_channels() == m_secondaryHistogram->num_gamma_channels() &&
             m_secondaryHistogram->num_gamma_channels() == m_backgroundHistogram->num_gamma_channels() )
        return m_foregroundHistogram->num_gamma_channels();
    else if ( m_foregroundHistogram && !m_secondaryHistogram && m_backgroundHistogram &&
             m_foregroundHistogram->num_gamma_channels() == m_backgroundHistogram->num_gamma_channels() )
        return m_foregroundHistogram->num_gamma_channels();
    else if ( m_foregroundHistogram && m_secondaryHistogram && !m_backgroundHistogram &&
             m_foregroundHistogram->num_gamma_channels() == m_secondaryHistogram->num_gamma_channels() )
        return m_foregroundHistogram->num_gamma_channels();
    else if ( !m_foregroundHistogram && m_secondaryHistogram && m_backgroundHistogram &&
             m_backgroundHistogram->num_gamma_channels() == m_secondaryHistogram->num_gamma_channels() )
        return m_backgroundHistogram->num_gamma_channels();
    
    else
        throw std::runtime_error( "Multiple spectra detected. Please specify a spectrum to use." );
}

// Automatically gets the gamma channel count for a specific spectrum, throws error if spectrum undetected
double TerminalModel::numGammaChannelsFor( const std::string& histogram )
{
    const std::string& hist (histogram);
    updateHistograms();
    
    if ( std::regex_match( hist, std::regex( "^(\\s*(foreground|fg)\\s*)$", std::regex::icase ) ) ) { // foreground
        if ( !m_foregroundHistogram ) throw std::runtime_error( "Foreground not detected." );
        else return m_foregroundHistogram->num_gamma_channels();
        
    } else if ( std::regex_match( hist, std::regex( "^(\\s*(secondary|sfg|secondaryforeground|secondforeground)\\s*)$", std::regex::icase ) ) ) { // second foreground
        if ( !m_secondaryHistogram ) throw std::runtime_error( "Secondary foreground not detected." );
        else return m_secondaryHistogram->num_gamma_channels();
        
    } else if ( std::regex_match( hist, std::regex( "^(\\s*(background|bg|background|back)\\s*)$", std::regex::icase ) ) ) { // background
        if ( !m_backgroundHistogram ) throw std::runtime_error( "Background not detected." );
        else return m_backgroundHistogram->num_gamma_channels();
    }
    
    throw std::runtime_error( "Invalid argument for function 'numGammaChannelsFor( spectrum )'" );
}

double TerminalModel::gammaChannelAt( const double energy ) { return gammaFunctionOneArg( energy, &TerminalModel::gammaChannel ); }

double TerminalModel::gammaChannelFor( const std::string& histogram, const double energy )
{ return gammaFunctionOneArgFor(histogram, energy, &TerminalModel::gammaChannel ); }

// Automatically gets the gamma channel count of a spectrum, throws error if multiple or no spectra detected
double TerminalModel::gammaChannelCountAt ( const double energy ) { return gammaFunctionOneArg( energy, &TerminalModel::gammaChannelContent ); }
double TerminalModel::gammaChannelCountFor( const std::string& histogram, const double energy )
{ return gammaFunctionOneArgFor(histogram, energy, &TerminalModel::gammaChannelContent ); }

// Automatically gets the lower energy of a gamma channel of a spectrum, throws error if multiple or no spectra detected
double TerminalModel::gammaChannelLowerEnergyAt( const double energy ) { return gammaFunctionOneArg( energy, &TerminalModel::gammaChannelLowerEnergy ); }

// Automatically gets the lower energy for a gamma channel for a specific spectrum, throws error if spectrum undetected
double TerminalModel::gammaChannelLowerEnergyFor( const std::string& histogram, const double energy )
{ return gammaFunctionOneArgFor(histogram, energy, &TerminalModel::gammaChannelLowerEnergy ); }

double TerminalModel::gammaChannelCentralEnergyAt( const double energy ) { return gammaFunctionOneArg( energy, &TerminalModel::gammaChannelCentralEnergy ); }

// Automatically gets the lower energy for a gamma channel for a specific spectrum, throws error if spectrum undetected
double TerminalModel::gammaChannelCentralEnergyFor( const std::string& histogram, const double energy )
{ return gammaFunctionOneArgFor(histogram, energy, &TerminalModel::gammaChannelCentralEnergy ); }

// Automatically gets the higher energy of a gamma channel of a spectrum, throws error if multiple or no spectra detected
double TerminalModel::gammaChannelHigherEnergyAt( const double energy ) { return gammaFunctionOneArg( energy, &TerminalModel::gammaChannelHigherEnergy ); }

// Automatically gets the higher energy for a gamma channel for a specific spectrum, throws error if spectrum undetected
double TerminalModel::gammaChannelHigherEnergyFor( const std::string& histogram, const double energy )
{ return gammaFunctionOneArgFor(histogram, energy, &TerminalModel::gammaChannelHigherEnergy ); }

double TerminalModel::gammaChannelWidthAt( const double energy ) { return gammaFunctionOneArg( energy, &TerminalModel::gammaChannelWidth ); }

double TerminalModel::gammaEnergyForChannelAt( const double energy ) { return gammaFunctionOneArg( energy, &TerminalModel::gammaEnergyForChannel ); }


// Automatically gets the higher energy for a gamma channel for a specific spectrum, throws error if spectrum undetected
double TerminalModel::gammaChannelWidthFor( const std::string& histogram, const double energy )
{ return gammaFunctionOneArgFor(histogram, energy, &TerminalModel::gammaChannelWidth ); }

// Automatically gets the integral of a gamma channel of a spectrum, throws error if multiple or no spectra detected
double TerminalModel::gammaIntegralAt( const double energyLow, const double energyHigh )
{ return gammaFunctionTwoArg( energyLow, energyHigh, &TerminalModel::gammaIntegral ); }

// Automatically gets the integral for a gamma channel for a specific spectrum, throws error if spectrum undetected
double TerminalModel::gammaIntegralFor( const std::string& histogram, const double energyLow, const double energyHigh )
{ return gammaFunctionTwoArgFor( histogram, energyLow, energyHigh, &TerminalModel::gammaIntegral ); }

// Automatically gets the sum of a gamma channels of a spectrum, throws error if multiple or no spectra detected
double TerminalModel::gammaSumAt( const double startBin, const double endBin )
{ return gammaFunctionTwoArg( startBin, endBin, &TerminalModel::gammaSum ); }

// Automatically gets the sum of gamma channels for a specific spectrum, throws error if spectrum undetected
double TerminalModel::gammaSumFor( const std::string& histogram, const double startBin, const double endBin )
{ return gammaFunctionTwoArgFor( histogram, startBin, endBin, &TerminalModel::gammaSum ); }

double TerminalModel::gammaMin()
{
    updateHistograms();
    
    if (!m_foregroundHistogram && !m_secondaryHistogram && !m_backgroundHistogram)
        throw std::runtime_error( "No spectra detected. Please add a spectrum to use." );
    
    if (m_foregroundHistogram && !m_secondaryHistogram && !m_backgroundHistogram)
        return m_foregroundHistogram->gamma_energy_min();
    else if (!m_foregroundHistogram && m_secondaryHistogram && !m_backgroundHistogram)
        return m_secondaryHistogram->gamma_energy_min();
    else if (!m_foregroundHistogram && !m_secondaryHistogram && m_backgroundHistogram)
        return m_backgroundHistogram->gamma_energy_min();
    
    else if ( m_foregroundHistogram && m_secondaryHistogram && m_backgroundHistogram &&
             m_foregroundHistogram->gamma_energy_min() == m_secondaryHistogram->gamma_energy_min() &&
             m_secondaryHistogram->gamma_energy_min() == m_backgroundHistogram->gamma_energy_min() )
        return m_foregroundHistogram->gamma_energy_min();
    else if ( m_foregroundHistogram && !m_secondaryHistogram && m_backgroundHistogram &&
             m_foregroundHistogram->gamma_energy_min() == m_backgroundHistogram->gamma_energy_min() )
        return m_foregroundHistogram->gamma_energy_min();
    else if ( m_foregroundHistogram && m_secondaryHistogram && !m_backgroundHistogram &&
             m_foregroundHistogram->gamma_energy_min() == m_secondaryHistogram->gamma_energy_min() )
        return m_foregroundHistogram->gamma_energy_min();
    else if ( !m_foregroundHistogram && m_secondaryHistogram && m_backgroundHistogram &&
             m_backgroundHistogram->gamma_energy_min() == m_secondaryHistogram->gamma_energy_min() )
        return m_backgroundHistogram->gamma_energy_min();
    
    else
        throw std::runtime_error( "Multiple spectra detected. Please specify a spectrum to use." );
}

// Automatically gets the gamma energy minimum for a specific spectrum, throws error if spectrum undetected
double TerminalModel::gammaMinFor( const std::string& histogram )
{
    const std::string& hist (histogram);
    updateHistograms();
    
    if ( std::regex_match( hist, std::regex( "^(\\s*(foreground|fg)\\s*)$", std::regex::icase ) ) ) { // foreground
        if ( !m_foregroundHistogram ) throw std::runtime_error( "Foreground not detected." );
        else return m_foregroundHistogram->gamma_energy_min();
        
    } else if ( std::regex_match( hist, std::regex( "^(\\s*(secondary|sfg|secondaryforeground|secondforeground)\\s*)$", std::regex::icase ) ) ) { // second foreground
        if ( !m_secondaryHistogram ) throw std::runtime_error( "Secondary foreground not detected." );
        else return m_secondaryHistogram->gamma_energy_min();
        
    } else if ( std::regex_match( hist, std::regex( "^(\\s*(background|bg|background|back)\\s*)$", std::regex::icase ) ) ) { // background
        if ( !m_backgroundHistogram ) throw std::runtime_error( "Background not detected." );
        else return m_backgroundHistogram->gamma_energy_min();
    }
    
    throw std::runtime_error( "Invalid argument for function 'gammaMinFor( spectrum )'" );
}

double TerminalModel::gammaMax()
{
    updateHistograms();
    
    if (!m_foregroundHistogram && !m_secondaryHistogram && !m_backgroundHistogram)
        throw std::runtime_error( "No spectra detected. Please add a spectrum to use." );
    
    if (m_foregroundHistogram && !m_secondaryHistogram && !m_backgroundHistogram)
        return m_foregroundHistogram->gamma_energy_max();
    else if (!m_foregroundHistogram && m_secondaryHistogram && !m_backgroundHistogram)
        return m_secondaryHistogram->gamma_energy_max();
    else if (!m_foregroundHistogram && !m_secondaryHistogram && m_backgroundHistogram)
        return m_backgroundHistogram->gamma_energy_max();
    
    else if ( m_foregroundHistogram && m_secondaryHistogram && m_backgroundHistogram &&
             m_foregroundHistogram->gamma_energy_max() == m_secondaryHistogram->gamma_energy_max() &&
             m_secondaryHistogram->gamma_energy_max() == m_backgroundHistogram->gamma_energy_max() )
        return m_foregroundHistogram->gamma_energy_max();
    else if ( m_foregroundHistogram && !m_secondaryHistogram && m_backgroundHistogram &&
             m_foregroundHistogram->gamma_energy_max() == m_backgroundHistogram->gamma_energy_max() )
        return m_foregroundHistogram->gamma_energy_max();
    else if ( m_foregroundHistogram && m_secondaryHistogram && !m_backgroundHistogram &&
             m_foregroundHistogram->gamma_energy_max() == m_secondaryHistogram->gamma_energy_max() )
        return m_foregroundHistogram->gamma_energy_max();
    else if ( !m_foregroundHistogram && m_secondaryHistogram && m_backgroundHistogram &&
             m_backgroundHistogram->gamma_energy_max() == m_secondaryHistogram->gamma_energy_max() )
        return m_backgroundHistogram->gamma_energy_max();
    
    else
        throw std::runtime_error( "Multiple spectra detected. Please specify a spectrum to use." );
}

// Automatically gets the gamma energy minimum for a specific spectrum, throws error if spectrum undetected
double TerminalModel::gammaMaxFor( const std::string& histogram )
{
    const std::string& hist (histogram);
    updateHistograms();
    
    if ( std::regex_match( hist, std::regex( "^(\\s*(foreground|fg)\\s*)$", std::regex::icase ) ) ) { // foreground
        if ( !m_foregroundHistogram ) throw std::runtime_error( "Foreground not detected." );
        else return m_foregroundHistogram->gamma_energy_max();
        
    } else if ( std::regex_match( hist, std::regex( "^(\\s*(secondary|sfg|secondaryforeground|secondforeground)\\s*)$", std::regex::icase ) ) ) { // second foreground
        if ( !m_secondaryHistogram ) throw std::runtime_error( "Secondary foreground not detected." );
        else return m_secondaryHistogram->gamma_energy_max();
        
    } else if ( std::regex_match( hist, std::regex( "^(\\s*(background|bg|background|back)\\s*)$", std::regex::icase ) ) ) { // background
        if ( !m_backgroundHistogram ) throw std::runtime_error( "Background not detected." );
        else return m_backgroundHistogram->gamma_energy_max();
    }
    
    throw std::runtime_error( "Invalid argument for function 'gammaMaxFor( spectrum )'" );
}



double TerminalModel::drfFWHM( const double energy )
{
  std::shared_ptr<SpecMeas> foreground = m_viewer->measurment(SpecUtils::SpectrumType::Foreground);
  if( !foreground )
    throw std::runtime_error( "Foreground not foreground loaded." );
  
  std::shared_ptr<const DetectorPeakResponse> det = foreground->detector();
  if( !det )
    throw std::runtime_error( "No detector response loaded." );
  
  if( !det->isValid() )
    throw std::runtime_error( "Detector response loaded is not valid." );
  
  if( !det->hasResolutionInfo() )
    throw std::runtime_error( "Detector response does not contain peak-resolution information." );
  
  try
  {
    return det->peakResolutionFWHM( static_cast<float>(energy) );
  }catch( std::exception &e )
  {
    throw std::runtime_error( "Error getting peak FWHM: " + std::string(e.what()) );
  }
  
  return 0.0;
}//drfFWHM(energy)


double TerminalModel::drfIntrinsicEff( const double energy )
{
  std::shared_ptr<SpecMeas> foreground = m_viewer->measurment(SpecUtils::SpectrumType::Foreground);
  if( !foreground )
    throw std::runtime_error( "Foreground not foreground loaded." );
  
  std::shared_ptr<const DetectorPeakResponse> det = foreground->detector();
  if( !det )
    throw std::runtime_error( "No detector response loaded." );
  
  if( !det->isValid() )
    throw std::runtime_error( "Detector response loaded is not valid." );
  
  try
  {
    // The intrinsic against the crystal #drfGeometricEff uses, so the two multiply back to
    //  #drfEfficiency (in the far field, for a geometry-modeled detector).  For a fixed-geometry
    //  DRF this is the per-decay efficiency, as before.
    return det->isFixedGeometry() ? det->farFieldIntrinsicEfficiency( static_cast<float>( checkedEnergy(energy) ) )
                                  : det->intrinsicEfficiencyEval( static_cast<float>( checkedEnergy(energy) ) ).value;
  }catch( std::exception &e )
  {
    throw std::runtime_error( "Error getting intrinsic efficiency: " + std::string(e.what()) );
  }
  
  return 0.0;
}//drfIntrinsicEff(energy)


double TerminalModel::drfGeometricEff( const std::string &distance_str )
{
  std::shared_ptr<SpecMeas> foreground = m_viewer->measurment(SpecUtils::SpectrumType::Foreground);
  if( !foreground )
    throw std::runtime_error( "Foreground not foreground loaded." );
  
  std::shared_ptr<const DetectorPeakResponse> det = foreground->detector();
  if( !det || !det->isValid() )
    throw std::runtime_error( "No valid detector response loaded." );
  
  double distance = 0;
  try
  {
    distance = PhysicalUnits::stringToDistance(distance_str);
  }catch(...)
  {
    throw std::runtime_error( "Could not convert '" + distance_str + "' to a distance" );
  }
  
  if( distance < 0.0 )
    throw std::runtime_error( "Distance must not be negative." );
  
  try
  {
    return det->geometricEfficiency( distance );
  }catch( std::exception &e )
  {
    throw std::runtime_error( "Error getting geometric efficiency: " + std::string(e.what()) );
  }
  
  return 0.0;
}//drfGeometricEff(energy)


double TerminalModel::drfEfficiency( const double energy, const std::string &distance_str )
{
  std::shared_ptr<SpecMeas> foreground = m_viewer->measurment(SpecUtils::SpectrumType::Foreground);
  if( !foreground )
    throw std::runtime_error( "Foreground not foreground loaded." );
  
  std::shared_ptr<const DetectorPeakResponse> det = foreground->detector();
  if( !det || !det->isValid() )
    throw std::runtime_error( "No valid detector response loaded." );
  
  const bool fixed_geom = det->isFixedGeometry();
  
  double distance = 0;
  try
  {
    distance = PhysicalUnits::stringToDistance(distance_str);
  }catch(...)
  {
    if( !fixed_geom )
      throw std::runtime_error( "Could not convert '" + distance_str + "' to a distance" );
  }
  
  if( fixed_geom && (distance > 0.0) )
    throw std::runtime_error( "DRF is for fixed geometry, so you must specify a distance of 0 or negative" );
  
  if( distance < 0.0 )
    throw std::runtime_error( "Distance must not be negative." );
  
  try
  {
    return det->efficiency( checkedEnergy(energy), distance );
  }catch( std::exception &e )
  {
    throw std::runtime_error( "Error getting geometric efficiency: " + std::string(e.what()) );
  }
  
  return 0.0;
}//double drfEfficiency( const double energy, const std::string &distance )



float TerminalModel::gammaFunctionOneArg( const double energy, float (TerminalModel::*func)(std::shared_ptr<const SpecUtils::Measurement> histogram, const double arg) )
{
    updateHistograms();
    
    if (!m_foregroundHistogram && !m_secondaryHistogram && !m_backgroundHistogram)
        throw std::runtime_error( "No spectra detected. Please add a spectrum to use." );
    
    const double energy_value ( energy );
    
    if (m_foregroundHistogram && !m_secondaryHistogram && !m_backgroundHistogram)
        return (this->*func)( m_foregroundHistogram, energy_value );
    else if (!m_foregroundHistogram && m_secondaryHistogram && !m_backgroundHistogram)
        return (this->*func)( m_secondaryHistogram, energy_value );
    else if (!m_foregroundHistogram && !m_secondaryHistogram && m_backgroundHistogram)
        return (this->*func)( m_backgroundHistogram, energy_value );
    
    else if ( m_foregroundHistogram && m_secondaryHistogram && m_backgroundHistogram &&
             (this->*func)( m_foregroundHistogram, energy_value ) == (this->*func)( m_secondaryHistogram, energy_value ) &&
             (this->*func)( m_secondaryHistogram, energy_value ) == (this->*func)( m_backgroundHistogram, energy_value ) )
        return (this->*func)( m_foregroundHistogram, energy_value );
    else if ( m_foregroundHistogram && !m_secondaryHistogram && m_backgroundHistogram &&
             (this->*func)( m_foregroundHistogram, energy_value ) == (this->*func)( m_backgroundHistogram, energy_value ) )
        return (this->*func)( m_foregroundHistogram, energy_value );
    else if ( m_foregroundHistogram && m_secondaryHistogram && !m_backgroundHistogram &&
             (this->*func)( m_foregroundHistogram, energy_value ) == (this->*func)( m_secondaryHistogram, energy_value ) )
        return (this->*func)( m_foregroundHistogram, energy_value );
    else if ( !m_foregroundHistogram && m_secondaryHistogram && m_backgroundHistogram &&
             (this->*func)( m_backgroundHistogram, energy_value ) == (this->*func)( m_secondaryHistogram, energy_value ) )
        return (this->*func)( m_backgroundHistogram, energy_value );
    
    else
        throw std::runtime_error( "Multiple spectra detected. Please specify a spectrum to use." );
}

double TerminalModel::gammaFunctionTwoArg( const double arg1, const double arg2, double (TerminalModel::*func)(std::shared_ptr<const SpecUtils::Measurement> histogram,
                                                                                                               const double arg1, const double arg2 ) )
{
    updateHistograms();
    
    if (!m_foregroundHistogram && !m_secondaryHistogram && !m_backgroundHistogram)
        throw std::runtime_error( "No spectra detected. Please add a spectrum to use." );
    
    const double argument1 ( arg1 );
    const double argument2 ( arg2 );
    
    if (m_foregroundHistogram && !m_secondaryHistogram && !m_backgroundHistogram)
        return (this->*func)( m_foregroundHistogram, argument1, argument2 );
    else if (!m_foregroundHistogram && m_secondaryHistogram && !m_backgroundHistogram)
        return (this->*func)( m_secondaryHistogram, argument1, argument2 );
    else if (!m_foregroundHistogram && !m_secondaryHistogram && m_backgroundHistogram)
        return (this->*func)( m_backgroundHistogram, argument1, argument2 );
    
    else if ( m_foregroundHistogram && m_secondaryHistogram && m_backgroundHistogram &&
             (this->*func)( m_foregroundHistogram, argument1, argument2 ) == (this->*func)( m_secondaryHistogram, argument1, argument2 ) &&
             (this->*func)( m_secondaryHistogram, argument1, argument2 ) == (this->*func)( m_backgroundHistogram, argument1, argument2 ) )
        return (this->*func)( m_foregroundHistogram, argument1, argument2 );
    else if ( m_foregroundHistogram && !m_secondaryHistogram && m_backgroundHistogram &&
             (this->*func)( m_foregroundHistogram, argument1, argument2 ) == (this->*func)( m_backgroundHistogram, argument1, argument2 ) )
        return (this->*func)( m_foregroundHistogram, argument1, argument2 );
    else if ( m_foregroundHistogram && m_secondaryHistogram && !m_backgroundHistogram &&
             (this->*func)( m_foregroundHistogram, argument1, argument2 ) == (this->*func)( m_secondaryHistogram, argument1, argument2 ) )
        return (this->*func)( m_foregroundHistogram, argument1, argument2 );
    else if ( !m_foregroundHistogram && m_secondaryHistogram && m_backgroundHistogram &&
             (this->*func)( m_backgroundHistogram, argument1, argument2 ) == (this->*func)( m_secondaryHistogram, argument1, argument2 ) )
        return (this->*func)( m_backgroundHistogram, argument1, argument2 );
    
    else
        throw std::runtime_error( "Multiple spectra detected. Please specify a spectrum to use." );
}

float TerminalModel::gammaFunctionOneArgFor( const std::string& histogram, const double energy,
                                            float (TerminalModel::*func)(std::shared_ptr<const SpecUtils::Measurement> histogram, const double arg) )
{
    const std::string& hist (histogram);
    const double energy_value ( energy );
    
    updateHistograms();
    
    if ( std::regex_match( hist, std::regex( "^(\\s*(foreground|fg)\\s*)$", std::regex::icase ) ) ) { // foreground
        if ( !m_foregroundHistogram ) throw std::runtime_error( "Foreground not detected." );
        else return (this->*func)( m_foregroundHistogram, energy_value );
        
    } else if ( std::regex_match( hist, std::regex( "^(\\s*(secondary|sfg|secondaryforeground|secondforeground)\\s*)$", std::regex::icase ) ) ) { // second foreground
        if ( !m_secondaryHistogram ) throw std::runtime_error( "Secondary foreground not detected." );
        else return (this->*func)( m_secondaryHistogram, energy_value );
        
    } else if ( std::regex_match( hist, std::regex( "^(\\s*(background|bg|background|back)\\s*)$", std::regex::icase ) ) ) { // background
        if ( !m_backgroundHistogram ) throw std::runtime_error( "Background not detected." );
        else return (this->*func)( m_backgroundHistogram, energy_value );
        
    }
    throw std::runtime_error( "Invalid argument for function." );
}

double TerminalModel::gammaFunctionTwoArgFor( const std::string& histogram, const double arg1, const double arg2,
                             double (TerminalModel::*func)(std::shared_ptr<const SpecUtils::Measurement> histogram, const double arg1, const double arg2) )
{
    const std::string& hist (histogram);
    const double arg_1 ( arg1 );
    const double arg_2 ( arg2 );
    
    updateHistograms();
    
    if ( std::regex_match( hist, std::regex( "^(\\s*(foreground|fg)\\s*)$", std::regex::icase ) ) ) { // foreground
        if ( !m_foregroundHistogram ) throw std::runtime_error( "Foreground not detected." );
        else return (this->*func)( m_foregroundHistogram, arg_1, arg_2 );
        
    } else if ( std::regex_match( hist, std::regex( "^(\\s*(secondary|sfg|secondaryforeground|secondforeground)\\s*)$", std::regex::icase ) ) ) { // second foreground
        if ( !m_secondaryHistogram ) throw std::runtime_error( "Secondary foreground not detected." );
        else return (this->*func)( m_secondaryHistogram, arg_1, arg_2 );
        
    } else if ( std::regex_match( hist, std::regex( "^(\\s*(background|bg|background|back)\\s*)$", std::regex::icase ) ) ) { // background
        if ( !m_backgroundHistogram ) throw std::runtime_error( "Background not detected." );
        else return (this->*func)( m_backgroundHistogram, arg_1, arg_2 );
        
    }
    throw std::runtime_error( "Invalid argument for function." );
}


// Command Methods
// Return a regex object of the current regex-string for checking commands
std::string TerminalModel::commandRegex() { return commandRegexStr;  }

void TerminalModel::addCommand(const std::string& command, CommandType type)
{
  commandRegexStr.insert(2, command + "|");              // insert new command into the command-checking regex
  m_commandMap.insert ( CommandPair (command, type) );     // add new command to the map of known commands
    
  switch( m_commandMap.at(command) )
  {                                  // add to helper list of commands
    case VarmapCommand:
      addDropDownListItem( "showDefinedVariables( optional_variable )",
                           "defined vars map varmap",
                           "Output <b>information about defined variables</b>."
                           " Can specify a <i>single</i> variable, if given as an argument,"
                           " or output <b>all variable values</b> if no argument is specified." );
    break;
      
    case SearchPeakCommand:
      addDropDownListItem( "searchPeak( energy )",
                           "addpeak add peaks searchfor",
                           "Searches for and <b>adds peak</b> onto the spectrum at the"
                           " specified <i>energy</i> value." );
    break;
    
    case DeletePeakCommand:
      addDropDownListItem( "deletePeak( energy )",
                           "removepeak remove peaks deletepeaks",
                           "Searches for and <b>deletes peak</b> at the specified <i>energy</i>"
                           " value in the spectrum." );
    break;
    
    case RefitPeakCommand:
      addDropDownListItem( "refitPeak( energy )",
                           "refitpeaks refitting",
                           "Searches for and <b>refits peak</b> at the specified <i>energy</i>"
                           " value in the spectrum." );
    break;
    
    case DarkenCommand:
      addDropDownListItem( "darken()",
                           "command line cli black interface",
                           "<b>Darkens</b> the text areas for the Terminal and"
                           " <b><span class='FainterTxt'>whitens</span></b> the text font." );
    break;
    
    case LightenCommand:
      addDropDownListItem( "lighten()",
                           "command line cli white interface",
                           "<b><span class='FainterTxt'>Whitens</span></b> the text areas for the"
                           " Terminal and <b>darkens</b> the font. Currently set to default." );
    break;
    
    case SetNuclideCommand:
      addDropDownListItem( "setNuclide( nuclide, optional_age )",
                           "nuclides age reference photopeaks",
                           "Sets the <i>nuclide</i> and <i>age</i> inside the"
                           " ‘Reference Photopeaks Tab’. If the <i>age</i> is not specified,"
                           " then the default age is provided. If the nuclide could not be found,"
                           " then nothing happens." );
    break;
    
    case ClearVarCommand:
      addDropDownListItem( "clearVariable( variable )",
                           "variables delete map vars variablemap varmap",
                           "Deletes a stored <i>variable</i>. If the <i>variable</i>"
                           " does not exist, then an <b><span class='ErrorTxt'>error message</span></b>"
                           " is returned." );
    break;
    
    case SetEnergyRangeCommand:
      addDropDownListItem( "setRange( lower_energy, upper_energy )",
                           "x zooming energy range energyrange axis zoom",
                           "Sets the displayed x-axis range of the current spectrum."
                           " Outputs if action was a success or not." );
    break;
        
        
    case SetYaxisRangeCommand:
      addDropDownListItem( "setYRange( lower_y_counts, upper_y_counts )",
                           "y axis zooming counts range yrange axis zoom",
                           "Sets the displayed y-axis range of the current spectrum."
                           " Outputs if action was a success or not." );
    break;
      
    case SetLogYAxisMinCommand:
      addDropDownListItem( "setLogYAxisMin( lower_y_counts )",
                          "y axis zooming counts range yrange axis zoom",
                           "Sets the minimum displayed y-axis value when there is zero counts." );
    break;
        
    default: break;
  }//switch( m_commandMap.at(command) )
  
}//void TerminalModel::addCommand(const std::string& command, CommandType type)

// Executes inputted command from user
std::string TerminalModel::doCommand(const std::string& input)
{
  std::smatch match;
  std::regex_match(input, match, std::regex(commandRegex()) );
    
    const std::string& command = match[1];
    const std::string& arguments = match[2];
    
    switch ( m_commandMap.at(command) ) {
        case VarmapCommand:          return variableMapStr( arguments );
        case SetEnergyRangeCommand:  return setEnergyRange( arguments );
        case SetYaxisRangeCommand:   return setYRange( arguments );
        case SetLogYAxisMinCommand:  return setLogYAxisMin( arguments );
        case SearchPeakCommand:      return searchforPeak ( arguments );
        case DeletePeakCommand:      return deletePeak    ( arguments );
        case RefitPeakCommand:       return refitPeak     ( arguments );
        case DarkenCommand:          return darken        ( arguments );
        case LightenCommand:         return lighten       ( arguments );
        case SetNuclideCommand:      return setNuclide    ( arguments );
        case SaveCommand:            return saveFile      ( arguments );
        case ClearVarCommand:        return clearVar      ( arguments );
        default: break;
    }
    return "Error: unsupported command";
}

std::string TerminalModel::saveFile( const std::string& arguments )
{
    // Takes in destination path and output type of file
    const std::regex argumentRegex = std::regex ( "^\\s*([\\s*\\S+\\s*]*)\\s*\\,\\s*([\\s*\\S+\\s*]*)\\s*$" );
    std::ostringstream os;
    
    if (!std::regex_match(arguments, argumentRegex)) {      // User provided invalid arguments, display proper error message
        os << "The arguments (" << arguments << ") are not valid arguments for the function saveFile( path, output_type )";
        return os.str();
    }
  std::smatch match;
  std::regex_match(arguments, match, argumentRegex);
    
    const std::string& path = match[1], outputType = match[2];
    
    return std::string("[:savefile:") + path + std::string(":") + outputType + std::string(":]");
}

// Command: darken - darkens the text input and historytxtdiv fields and whitens the text colors if arg set to 'true'
// Syntax: darken(bool)
// Return value: a string determining if the command was successful or not
std::string TerminalModel::darken( const std::string& arguments ) { return "[:darken:]"; }

// Command: lighten - lightens the text input and historytxtdiv fields and darkens the text colors if arg set to 'true'
// Syntax: lighten(bool)
// Return value: a string determining if the command was successful or not
std::string TerminalModel::lighten( const std::string& arguments ) { return "[:lighten:]"; }

// Command: varmap - prints out information about defined m_variables. Can specify a single variable, or all m_variables.
// Syntax: varmap() -->      returns string of all declared m_variables
//         varmap( var ) --> returns value of a single variable (in string format, so you can't use its result in an expression)
// Return value: a string-format of the variable map inside model
std::string TerminalModel::variableMapStr( const std::string& args )
{
    std::ostringstream os;
    std::string arguments (args);
    SpecUtils::trim(arguments);
    
    if (arguments.empty() || arguments.find_first_not_of(' ') == std::string::npos) {              // Print out all m_variables if the argument is empty
        os << "VariableMap = {";
        if (!m_variables.empty()) {
            auto i = m_variables.begin();
            os << i->first << ":" << convertDoubleTypeToString( i->second );                    // Format: VariableMap = { var1:val1, var2:val2, ... }
            
            for (++i; i != m_variables.end(); ++i)
                os << ", " << i->first << ":" << convertDoubleTypeToString( i->second );
        }
        os << "}";
        
    } else {                                                          // Provide value for a specified variable
      
      std::regex validVariableRegex( ns_validVariableRegexArg );
      
        if ( isVariable(arguments) )                                  os << "Current value for variable (" << arguments << ") = " << convertDoubleTypeToString( m_variables.at(arguments) );
        else if ( std::regex_match(arguments, validVariableRegex) )   os << "\"" << arguments << "\" is not a declared variable in the map";    // User specified undeclared variable
        else                                                          os << "\"" << arguments << "\" is not a valid variable";   // User specified an invalid variable
    }

    return os.str();
}

std::string TerminalModel::clearVar( const std::string& args )
{
    std::ostringstream os;
    std::string arguments (args);
    SpecUtils::trim(arguments);
    
    if ( arguments.empty() )
        return "Error: Please enter a variable to be removed.";
      
    if ( isVariable(arguments) ) {
        os << "Removing variable (" << arguments << ") that had value (" << convertDoubleTypeToString( m_variables.at(arguments) ) << ")";
        m_variables.erase( arguments );
    }else if ( std::regex_match(arguments, std::regex(ns_validVariableRegexArg)) ) {
      os << "\"" << arguments << "\" is not a declared variable in the map";    // User specified undeclared variable
    } else {
      os << "\"" << arguments << "\" is not a valid variable";   // User specified an invalid variable
    }
    
    return os.str();
}

// Command: setrange - zooms in or out of a graph inside a specific range of keV (or any other used unit)
// Syntax: setrange( lower, upper )
// Return value: string stating whether zoom was successful or unsuccessful
std::string TerminalModel::setEnergyRange( const std::string& arguments )
{
    std::ostringstream os;
    const size_t comma = argumentSeparator( arguments );   // must be two valid expressions separated by a comma
    
    if( comma == std::string::npos ) {      // User provided invalid arguments, display proper error message
        os << "The arguments (" << arguments << ") are not valid arguments for the function setRange( lowerBound, upperBound )";
        return os.str();
    }
    try {
        float lower = static_cast<float>( evaluateCommandArgument( arguments.substr(0, comma) ) );
        float upper = static_cast<float>( evaluateCommandArgument( arguments.substr(comma + 1) ) );
        
        if (lower > upper) std::swap(lower, upper);
        if (  std::abs(upper-lower) <= 1 )
            throw std::runtime_error( "Invalid arguments for function (setRange). Lower and upper bound must not have difference less than or equal to one." );
        
        m_viewer->setDisplayedEnergyRange(lower, upper);
        
        
        os << "Now setting energy range with lower bound (" << convertDoubleTypeToString(lower)
           << ") and upper bound (" << convertDoubleTypeToString(upper) << ").";
        
    } catch ( const std::exception& e ) {
        os << "Error: " << e.what();
    }
    return os.str();
}


std::string TerminalModel::setYRange( const std::string& arguments )
{
  std::ostringstream os;
  const size_t comma = argumentSeparator( arguments );  // must be two valid expressions separated by a comma
  
  if( comma == std::string::npos ) {
    // User provided invalid arguments, display proper error message
    os << "The arguments (" << arguments << ") are not valid arguments for the function setYRange( lower_counts, upper_counts )";
    return os.str();
  }
  
  try
  {
    double lower = evaluateCommandArgument( arguments.substr(0, comma) );
    double upper = evaluateCommandArgument( arguments.substr(comma + 1) );
    
    if (lower > upper)
      std::swap(lower, upper);
    
    //const float diff = upper - lower;
    //if( diff <= 0.0 )
    //  throw std::runtime_error( "Invalid arguments for function (setYRange). Lower and upper bound"
    //                           " must not have difference less than or equal to 0.01." );
    
    const std::tuple<double,double,Wt::WString> result = m_viewer->setYAxisRange(lower, upper);
    
    if( std::get<2>(result).empty() )
      os << "Setting y-range to [" << convertDoubleTypeToString(lower) << ", " << convertDoubleTypeToString(upper) << "].";
    else
      os << "Setting y-range to [" << convertDoubleTypeToString(lower) << ", " << convertDoubleTypeToString(upper)
         << "] not fully be fulfilled; set to [" << convertDoubleTypeToString( std::get<0>(result) ) << ", "
         << convertDoubleTypeToString( std::get<1>(result) ) << "]: "
         << std::get<2>(result).toUTF8();
  } catch ( const std::exception& e ) {
    os << "Error: " << e.what();
  }
  return os.str();
  
}//string TerminalModel::setYRange(string)


std::string TerminalModel::setLogYAxisMin( const std::string& arguments )
{
  try 
  {
    const double counts = evaluateCommandArgument( arguments );
    
    if( counts <= 0 )
      throw std::runtime_error( "value must be larger than zero" );
    
    if( !m_viewer->setLogYAxisMin(counts) )
      return "Failed to set lower value.";
  }catch( const std::exception &e )
  {
    return "Error: " + std::string(e.what());
  }
  
  return "";
}//string TerminalModel::setYRange(string)


// Command: searchpeak - does the work of double-clicking a peak inside the spectrum
// Syntax: searchpeak( x )
// Return value: none, basically highlights a peak on the spectrum and outputs whether or not it was successful or not  
std::string TerminalModel::searchforPeak( const std::string& arguments )
{
    std::ostringstream os;
    
    try {
        const double energy = evaluateCommandArgument( arguments );
        
        const std::shared_ptr<PeakModel> peakModel = m_viewer->peakModel();
        
        if ( !peakModel )
            throw std::runtime_error( "Peak model is not set." );
        if ( !(peakModel->peaks()) )
            throw std::runtime_error( "No peaks detected for peak model." );
        if ( energy == 0 )
            throw std::runtime_error( "Unable to add peak at energy (0)." );      // throw domain error if user is adding peak at 0 keV
        
        
        const int previousPeakVecSize = static_cast<int>( peakModel->peaks()->size() );
    
        m_viewer->searchForSinglePeak( energy, "", Wt::WFlags<Wt::KeyboardModifier>{} );
        const int currentPeakVecSize = static_cast<int>( peakModel->peaks()->size() );
        PeakModel::PeakShrdPtr peak = peakModel->nearestPeak( energy );
        
        if ( !peak || currentPeakVecSize <= previousPeakVecSize || energy == 0 )
            os << "Could not find a peak near " << energy << " keV";
        else
            os << "Successfully added peak near " << energy << " keV; actual mean value was at " << peak->mean() << " keV";
        
    } catch ( const std::exception& e ) {
        os << "Error: " << e.what();
    }
    
    return os.str();
}

// Command: deletepeak - does the work of double-clicking a peak inside the spectrum
// Syntax: deletepeak( x )
// Return value: none, basically deletes the specified peak on the spectrum and outputs whether or not it was successful or not
std::string TerminalModel::deletePeak( const std::string& arguments )
{
    std::ostringstream os;
    
    try {
        const double energy = evaluateCommandArgument( arguments );
        
        const std::shared_ptr<PeakModel> peakModel = m_viewer->peakModel();
        if (!peakModel)
            return "Error: Peak model is not set.";
        
        PeakModel::PeakShrdPtr peak = peakModel->nearestPeak( energy );
        
        if ( !peak )
            os << "Error: Could not delete peak at " << energy << " keV; no peaks available to delete";
        else if ( !energyIsWithinPeak( peak, energy ) )
            os << "Could not delete peak at " << energy << " keV; please try a different energy level";
        else {
            peakModel->removePeak( peak );
            os << "Successfully deleted peak near " << energy << " keV; " << "actual mean value was at " << peak->mean() << " keV";
        }
        
    } catch ( const std::exception& e ) {
        os << "Error: " << e.what();
    }
    
    return os.str();
}

// Command: refitpeak - does the work of refitting the peak through mouse-clicking
// Syntax: refitpeak( x )
// Return value: none, basically refits the specified peak on the spectrum and outputs whether or not it was successful or not
std::string TerminalModel::refitPeak ( const std::string& argument )
{
    std::ostringstream os;
    
    try {
        const double energy = evaluateCommandArgument( argument );
        
        const std::shared_ptr<PeakModel> peakModel = m_viewer->peakModel();
        PeakModel::PeakShrdPtr peak = peakModel->nearestPeak( energy );
        
        if ( !peak )
            os << "Error: Could not refit peak at " << energy << " keV; no peaks available to delete";
        else if ( !energyIsWithinPeak( peak, energy ) )
            os << "Could not refit peak at " << energy << " keV; no peaks detected near " << energy << " keV";
        else {
            os << "Peak refitting not yet implemented.";
//            os << "Successfully refitted peak near " << energy << " keV; " << "actual mean value was at " << peak->mean() << " keV";
        }
        
    } catch ( const std::exception& e ) {
        os << "Error: " << e.what();
    }
    
    return os.str();
}

std::string TerminalModel::setNuclide( const std::string& arguments )
{
    const std::regex argumentRegex = std::regex ( "^(.+)\\,(.+)$" );
    const std::regex argumentRegexWithoutAge = std::regex ( "^([^,]+)$" );
    
    if ( !std::regex_match(arguments, argumentRegex) && !std::regex_match(arguments, argumentRegexWithoutAge) )
        return "Error: failed to set nuclude and age because of invalid arguments.";
    
  std::smatch match;
  std::regex_match(arguments, match, argumentRegex);
    
    const bool argumentContainsAge = std::regex_match(arguments, argumentRegex);
    
    const std::string& nuclide = argumentContainsAge ? match[1] : arguments,
                        age = argumentContainsAge ? match[2] : std::string();
    
    // If the tool tabs are hidden, the reference photopeak tool only exists while its window is open
    if( !m_viewer->referenceLinesWidget() && !m_viewer->toolTabsVisible() )
    {
        m_viewer->showGammaLinesWindow();
        if( m_viewer->isPhone() )
            m_viewer->closeGammaLinesWindow();  // on phones, this only hides the window
    }
    
    ReferencePhotopeakDisplay * const nuclideReference = m_viewer->referenceLinesWidget();
    if( !nuclideReference )
        return "Error: the reference photopeak tool is not available.";
    
    try { nuclideReference->setNuclideAndAge( nuclide, age ); }   // not sure if this method throws an error, so just being on the safe side
    catch ( const std::exception& e ) { return std::string("Error: ") + e.what(); }
    
    return std::string("Setting nuclide (") + SpecUtils::trim_copy(nuclide) + ") and age ("
           + (argumentContainsAge ? SpecUtils::trim_copy(age) : std::string("default")) + ")";
}

// Command: peak_area - does the work of double-clicking a peak inside the spectrum
// Syntax: peak_area( x )
// Return value: area of the specified peak, 0 if no peak was found
double TerminalModel::peakArea( const double argument )
{
    const double energy = checkedEnergy( argument );
    
    const std::shared_ptr<PeakModel> peakModel = m_viewer->peakModel();
    PeakModel::PeakShrdPtr peak = peakModel->nearestPeak( energy );
    
    return peak && energyIsWithinPeak( peak, energy ) ? peak->peakArea() : 0;
}

// Command: peak_mean - gets the mean value of a peak
// Syntax: peak_mean( x )
// Return value: mean of the specified peak, 0 if no peak was found
double TerminalModel::peakMean( const double argument )
{
    const double energy = checkedEnergy( argument );
    
    const std::shared_ptr<PeakModel> peakModel = m_viewer->peakModel();
    PeakModel::PeakShrdPtr peak = peakModel->nearestPeak( energy );
    
    return peak && energyIsWithinPeak( peak, energy ) ? peak->mean() : 0;
}

// Command: peak_fwhm - gets the fwhm value of a peak
// Syntax: peak_fwhm( x )
// Return value: fwhm of the specified peak, 0 if no peak was found
double TerminalModel::peakFwhm( const double argument )
{
    const double energy = checkedEnergy( argument );
    
    const std::shared_ptr<PeakModel> peakModel = m_viewer->peakModel();
    PeakModel::PeakShrdPtr peak = peakModel->nearestPeak( energy );
    
    return peak && energyIsWithinPeak( peak, energy ) ? peak->fwhm() : 0;
}

// Command: peak_amp - gets the amplitude value of a peak
// Syntax: peak_amp( x )
// Return value: amplitude of the specified peak, 0 if no peak was found
double TerminalModel::peakAmp( const double argument )
{
    const double energy = checkedEnergy( argument );
    
    const std::shared_ptr<PeakModel> peakModel = m_viewer->peakModel();
    PeakModel::PeakShrdPtr peak = peakModel->nearestPeak( energy );
    
    return peak && energyIsWithinPeak( peak, energy ) ? peak->amplitude() : 0;
}

// Command: peak_sigma - gets the sigma value of a peak
// Syntax: peak_sigma( x )
// Return value: sigma value of the specified peak, 0 if no peak was found, throws error if peak is not Gaussian
double TerminalModel::peakSigma( const double argument )
{
    const double energy = checkedEnergy( argument );
    
    const std::shared_ptr<PeakModel> peakModel = m_viewer->peakModel();
    PeakModel::PeakShrdPtr peak = peakModel->nearestPeak( energy );
    
    if ( peak && energyIsWithinPeak( peak, energy ) ) {
        if ( !peak->gausPeak() )
            throw std::runtime_error( "Peak type must be Gaussian" );
        return peak->sigma();
    }
    return 0;
}

// Command: peak_chi2 - gets the chi2dof value of a peak
// Syntax: peak_chi2( x )
// Return value: chi2dof of the specified peak, 0 if no peak was found
double TerminalModel::peakChi2dof ( const double argument )
{
    const double energy = checkedEnergy( argument );
    
    const std::shared_ptr<PeakModel> peakModel = m_viewer->peakModel();
    PeakModel::PeakShrdPtr peak = peakModel->nearestPeak( energy );
    
    return peak && energyIsWithinPeak( peak, energy ) ? peak->chi2dof() : 0;
}

// Command: peak_gauss - gets the gaussian integral of a peak
// Syntax: peak_gauss( energy, x0, x1 )
// Return value: gaussian integral of the specified peak, 0 if no peak was found
double TerminalModel::peakGaussianIntegral ( const double argument, const double x0, const double x1 )
{
    const double energy = checkedEnergy( argument );
    
    const std::shared_ptr<PeakModel> peakModel = m_viewer->peakModel();
    PeakModel::PeakShrdPtr peak = peakModel->nearestPeak( energy );
    
    return peak && energyIsWithinPeak( peak, energy ) ? peak->gauss_integral( checkedEnergy(x0), checkedEnergy(x1) ) : 0;
}






// Variable Methods
// Assigns the value of the expression on the right side of the '=' sign, to the variable on its left.
std::string TerminalModel::assignVariable( const std::string &input )
{
  std::smatch match;
  if( !std::regex_match( input, match, std::regex(ns_variableAssignmentRegexArg) ) )
    return "No variable to assign";

  const std::string variable = match[1];
  if( m_syntax.is_reserved( variable ) )
    throw MathFormula::Error( "'" + variable + "' already has a meaning, so it can not be used as the name of a variable",
                              static_cast<size_t>( match.position(1) ) );

  double value = 0.0;
  try
  {
    value = evaluateExpression( match[2] );
  }catch( const MathFormula::Error &e )
  {
    throw MathFormula::Error( e.what(), static_cast<size_t>( match.position(2) ) + e.position );
  }

  std::ostringstream os;
  const std::string value_str = convertDoubleTypeToString( value );
  const VariableMap::iterator existing = m_variables.find( variable );
  if( existing == end(m_variables) )
  {
    os << "Assigned variable " << variable << " to value(" << value_str << ")";
    m_variables[variable] = value;
  }else if( existing->second == value )
  {
    os << "Variable " << variable << " already initialized with value(" << value_str << ")";
  }else
  {
    os << "Re-assigned variable " << variable << " from old value(" << convertDoubleTypeToString( existing->second )
       << ") to new value(" << value_str << ")";
    existing->second = value;
  }

  return os.str();
}//std::string assignVariable( const std::string &input )


// - Helper Methods
// Determines if a given energy is within a certain range in or near a peak.
bool TerminalModel::energyIsWithinPeak( PeakModel::PeakShrdPtr peak, const double energy )
{
    const double lowerBound =  peak->mean() - ( 3 * (peak->mean() - peak->lowerX()) );
    const double upperBound = peak->mean() + ( 3 * (peak->upperX() - peak->mean()) );
    return lowerBound <= energy && energy <= upperBound;
}

// Determines if argument string is was declared and defined in the calculator
bool TerminalModel::isVariable(const std::string& inputVariable)
{
    if (m_variables.count(inputVariable) <= 0)
        return false;
    
    return true;
}
