#ifndef LlmDrfTool_h
#define LlmDrfTool_h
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

#include <string>
#include <vector>

#include "external_libs/SpecUtils/3rdparty/nlohmann/json.hpp"

#include "InterSpec/LlmToolRegistry.h"

class InterSpec;
class MakeDrfWorkspace;

namespace LlmTools
{

/** The tools that build a detector efficiency function (DRF) from calibration-source spectra.

 They work on a DRF workspace (MakeDrfWorkspace) that belongs to the session, and is independent of
 what is displayed: the detector is described (`drf_set_detector_geometry`); each calibration
 spectrum is displayed as the foreground, has its peaks fit and checked with the ordinary peak
 tools, and is then added with its sources (`drf_add_foreground`); and the efficiency and FWHM are
 fit to everything added (`drf_fit`), and looked at (`drf_chart_image`, `drf_geometry_image`).
 `drf_fit_peak_shape` fits the peaks' skew across all the spectra, and refits them with it.
 With a full geometry, `drf_generate_mc_response` gives the DRF a Monte Carlo response, in place of
 the instant one that carries the fitted curve to other positions.  The result is kept with `drf_save` - the
 detector response, and an N42 file that records the whole characterization, which
 `drf_workspace_load` picks the work up from again.
 */
namespace DrfTool
{
  /** Sets `tool`'s executor, if `toolName` is one of the DRF tools; returns whether it is. */
  bool bindExecutor( const std::string &toolName, SharedTool &tool );

  /** The names of the DRF tools - what #bindExecutor answers true for. */
  const std::vector<std::string> &toolNames();

  /** The DRF workspace of `interspec`'s session; made if there is none and `create`, else nullptr.

   It is owned by `interspec` (as a `Wt::WObject` child), so it goes when the session is cleared or
   ends; do not keep the pointer past the current event.
   */
  MakeDrfWorkspace *workspace( InterSpec *interspec, const bool create );
}//namespace DrfTool

}//namespace LlmTools

#endif //LlmDrfTool_h
