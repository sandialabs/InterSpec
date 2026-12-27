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

#ifndef SceneFit_h
#define SceneFit_h

/** Which peaks a scintillator or CZT spectrum shows for a set of sources, found by fitting whole nuclides rather
 than single lines.  An alternative to JointPeakPlanner::fit, with the same inputs and result.

 A "scene" is one nuclide behind a generic shield (none, a window, water, iron, lead; up to ~5 cm of lead), seen by
 a generic crystal of the detector's class.  Each scene predicts all of the nuclide's peak areas together, and the
 continuum they cause.  Nothing about the actual detector or shielding is assumed; the responses and scatter spectra
 are tabulated in data/scene_fit_tables.dat (CeeLo and a photon-scatter Monte Carlo).

   1. Tied fit: the spectrum is a non-negative mixture of scenes, wall scatter, smooth terms and the background
      (its own record, or K40 + Ra226 + Th232 scenes, less the lines a requested source has as well), over a
      Gaussian-process deviation whose length scales are in units of what the spectrum resolves (FWHM and channel
      width).  Widths, energy scale and a low-energy peak tail are fit along with it.
  1b. Curved energy scale: when a plain search peak is well off the line it seems to be, the fit is redone on the scale
      a smooth curve through all such pairs straightens, and that one is used if the whole spectrum fits clearly better.
   2. Hidden nuclides: when the search peaks show a line no requested source explains without heavy shielding,
      nuclides of a library, and an anonymous line, are tried as extra sources that are never reported.
   3. Loosened fit: each line's area may leave its prediction by about 30 %.  A line is reported when the data show
      it with its own prediction ignored, and its area would itself be visible.
   4. Support: a requested nuclide keeps its peaks only if the whole spectrum fits clearly worse without it (the best
      supported one always does).

 The tables end at 3 MeV: lines above are not looked for, and `fit` fails for a source that mostly emits there. */

#include <atomic>
#include <memory>
#include <string>
#include <vector>
#include <functional>

#include "InterSpec/PeakFitUtils.h"
#include "InterSpec/RelActCalcAuto.h"
#include "InterSpec/JointPeakPlanner.h"

class PeakDef;
class DetectorPeakResponse;

namespace SpecUtils
{
  class Measurement;
}

namespace SceneFit
{

struct Options
{
  bool find_hidden_nuclides = true;   // step 2
  bool test_nuclide_support = true;   // step 4
  bool fit_energy_scale = true;       // lines may move together (offset and gain, a fraction of a FWHM), and step 1b
  std::shared_ptr<std::atomic_bool> cancel_flag;  // checked before each whole-spectrum solve; set: fit fails "cancelled"
};//struct Options


/** The planner's interface.  `Result::peaks` are the reported peaks, with their source, at the areas of the
 whole-spectrum fit, sharing External continua.  An area includes a line the background record has under the peak;
 without a record, the background's share is left out where the fit can tell.  Clear lines of the background
 ("background" user label) and of hidden sources ("unidentified") beside a reported peak are given as well, with their
 mean and amplitude not to be fit: a refit that does not know them pulls the reported peak over.
 They must be refit with JointPeakPlanner::refit_in_policy_rois: the areas include the low-energy tail real CZT peaks
 have, which the Gaussian peaks do not.  Hidden and unsupported nuclides are named in `Result::trace`.
 Not for HPGe: fails for CoarseResolutionType::High. */
JointPeakPlanner::Result fit( const std::shared_ptr<const SpecUtils::Measurement> &foreground,
                              const std::shared_ptr<const SpecUtils::Measurement> &background,
                              const std::vector<RelActCalcAuto::SrcVariant> &sources,
                              const std::vector<std::shared_ptr<const PeakDef>> &auto_search_peaks,
                              const PeakFitUtils::CoarseResolutionType det_type,
                              const std::shared_ptr<const DetectorPeakResponse> &drf,
                              const Options &options );


/** The numerical core, on plain arrays; exposed for tests. */
namespace detail
{

struct Photon
{
  double energy = 0.0;   // keV
  double yield = 0.0;    // relative, per decay of the source
  bool xray = false;
};//struct Photon

struct Source
{
  std::string name;
  /** Isotopes of one element support each other (step 4); 0 for an anonymous line. */
  int atomic_number = 0;
  /** Only an element's x-rays: no heavy shielding, no support test. */
  bool is_element = false;
  /** Its lines are one shape: they keep their ratios in the loosened fit too, however far apart. */
  bool fixed_ratios = false;
  std::vector<Photon> photons;
};//struct Source

struct SearchPeak
{
  double mean = 0.0, fwhm = 0.0, area = 0.0, z = 0.0;
};//struct SearchPeak

struct Input
{
  /** Channel lower energies, plus the last channel's upper one. */
  std::vector<double> edges;
  std::vector<double> counts;
  /** Empty, or the background's counts on the same channels, and what multiplies them to the foreground's live time. */
  std::vector<double> background;
  double background_scale = 1.0;
  PeakFitUtils::CoarseResolutionType det_type = PeakFitUtils::CoarseResolutionType::Low;
  /** The FWHM (keV) to start from. */
  std::function<double(double)> start_fwhm;
  std::vector<Source> sources;
  std::vector<SearchPeak> search_peaks;
  /** Nuclides that may be hidden; see `nuclide_library()`. */
  std::vector<Source> library;
};//struct Input

struct Line
{
  static constexpr size_t sk_not_requested = static_cast<size_t>( -1 );
  size_t source = 0;             // index in Input::sources
  bool background = false;       // Output::neighbors only: of the background, else of a hidden source
  bool crystal = false;          // ... of the background: LaBr3's own La138
  double energy = 0.0;           // of the group of lines, on the lines' own scale
  double dominant_energy = 0.0;  // its strongest line's own energy
  double mean = 0.0;             // where the spectrum shows it, and how wide: of the whole shape, tail included
  double fwhm = 0.0;
  double area = 0.0;             // gross
  double net_area = 0.0;         // the source's own part
  double drawn_area = 0.0;       // of the Gaussian to draw for it: `area` less what is in the peak's tail
  double area_sigma = 0.0;
  double z = 0.0;                // presence, with its prediction ignored
  double predicted = 0.0;        // the tied fit's area
};//struct Line

struct Output
{
  std::vector<Line> lines;               // reported, in order of energy
  /** Clear lines of the background and of hidden sources beside a reported one: what a refit of its ROI must know. */
  std::vector<Line> neighbors;
  std::vector<std::string> hidden;       // accepted hidden sources
  std::vector<std::pair<size_t,double>> removed;   // unsupported sources, and their support
  /** Step 1b: the line furthest (FWHM) off the scale as calibrated, its energy, and where the spectrum shows it. */
  double scale_error = 0.0, scale_error_energy = 0.0, scale_error_measured = 0.0;
  double lower_energy = 0.0;             // where the detector starts to respond
  bool widths_are_seen = false;          // the lines' widths are not the detector class's, but those of plain peaks
  /** Per channel, over channels [first_channel, first_channel + model.size()): the whole model, and the part that is
   not a reported line. */
  size_t first_channel = 0;
  std::vector<double> model, continuum;
  std::vector<std::string> trace;
};//struct Output

/** Throws std::runtime_error on bad input, missing tables, or when cancelled. */
Output solve( const Input &input, const Options &options );

/** Photon lines of a source at the age InterSpec's GUI starts with. */
Source make_source( const RelActCalcAuto::SrcVariant &src );

/** The nuclides tried as hidden sources: those met in the field, in medicine and in industry. */
const std::vector<Source> &nuclide_library();

/** min 1/2 x'Ax - b'x with x_i >= 0 where `nonneg[i]`; A (n x n, row-major) positive semi-definite.  For tests. */
std::vector<double> solve_nonneg( const std::vector<double> &A, const std::vector<double> &b,
                                  const std::vector<bool> &nonneg );

}//namespace detail
}//namespace SceneFit

#endif //SceneFit_h
