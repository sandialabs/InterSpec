//Note these units are NOT CLHEP compatible!

#ifndef PhysicalUnitsLocalized_h
#define PhysicalUnitsLocalized_h 1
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

#include <vector>
#include <string>
#include <utility>

#include <Wt/WString.h>

#include "InterSpec/PhysicalUnits.h"

namespace Wt
{
  class WMessageResourceBundle;
}

/** This file patches writing units to/from strings, to take into account the users current locale.
*/
namespace PhysicalUnitsLocalized
{
  Wt::WString timeDurationRegex();
  Wt::WString timeDurationHalfLiveOptionalRegex();
  Wt::WString timeDurationHalfLiveOptionalPosOrNegRegex();

  /** The units of time in the language of the user, for a regular expression; e.g., "secondes|seconde|s|minutes|...|jours|jour|j". */
  std::string timeUnitsRegex();

  /** If a comma that the user of the current session types may be taken to separate thousands, like in "1,500 cm".

   It may not if the user may mean 1.5 by it: if decimals are written with a comma in the language InterSpec is set to, or in the
   first language and region the browser asks for (InterSpec has no translation for many of these), or if that is not known.
   Always true if there is no session, i.e., for the command line.
   */
  bool typedCommaMayBeThousands();

  /** #PhysicalUnits::removeThousandsCommas, if #typedCommaMayBeThousands; else returns the text as it is. */
  std::string removeTypedThousandsCommas( const std::string &str );
 
  
  double stringToTimeDuration( std::string str, double second_def = PhysicalUnits::second );
  double stringToTimeDurationPossibleHalfLife( const std::string &str,
                                               const double halflife,
                                                double second_def = PhysicalUnits::second );

  /** The text of a time, or age, for a saved state or a link, so it can be read in any language: `str` as it is, if it can be read as English,
   or is not a time in the language of the user either; else the same time in English units.

   \param halflife The half-life, for a time like "2 half-lives"; negative if there is none.
   */
  std::string toEnglishTimeDuration( const std::string &str, const double halflife );

  std::string printToBestTimeUnits( double time,
                                    int maxNpostDecimal = 2,
                                    double second_definition = PhysicalUnits::second );
  
  
  // Some definitions to allow unit testing
  double stringToTimeDurationPossibleHalfLife( const std::string &str,
                                               const double halflife,
                                                double second_def,
                                              Wt::WMessageResourceBundle &bundle );
  std::string printToBestTimeUnits( double time,
                                    int maxNpostDecimal,
                                    double second_definition,
                                   Wt::WMessageResourceBundle &bundle );
 
}//namespace PhysicalUnits
#endif  //PhysicalUnitsLocalized_h
