#ifndef BatchRelActAuto_h
#define BatchRelActAuto_h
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

#include <set>
#include <memory>
#include <string>
#include <vector>
#include <optional>

#include "InterSpec/PeakDef.h"
#include "InterSpec/RelActCalcAuto.h"
#include "InterSpec/BatchSampleSelect.h"

class SpecMeas;
class DetectorPeakResponse;
namespace SpecUtils { class Measurement; }

/** Batch-mode driver for `RelActCalcAuto::solve`, parallel to `BatchActivity` and
 `BatchPeak`.  Reads an exemplar (an N42 with a stored `<RelActCalcAuto>` GUI
 state, or an external stand-alone XML config), runs `RelActCalcAuto::solve` on
 one or more input files, and renders per-file + summary reports via
 `RelActAutoReport`.
 */
namespace BatchRelActAuto
{
  /** Per-file options.  Does NOT inherit from `BatchPeak::BatchPeakFitOptions` —
   the peak-fit options (stat threshold, fit-all-peaks, refit-energy-cal, ...)
   don't apply to this analysis path; only the file/output and report bits are
   shared in spirit, declared here directly. */
  struct InterSpec_API Options
  {
    // -- Output bookkeeping (parallel to BatchPeakFitOptions output knobs) --
    std::string output_dir;
    bool overwrite_output_files = false;
    bool to_stdout = false;
    bool write_n42_with_results = false;
    bool create_json_output = false;

    // -- Reporting --
    /** One template per file.  Each entry is either a shorthand
     ("html", "txt", "json"), a filename to be resolved against
     `template_include_dir` (or the writable / bundled defaults), or an
     absolute path.  See `RelActAutoReport::render_template`. */
    std::vector<std::string> report_templates;
    std::vector<std::string> summary_report_templates;
    std::string template_include_dir;

    /** How to treat an input file that holds more than one candidate foreground spectrum.
     Defaults to the historical behaviour, so a caller that doesnt set it is unaffected. */
    BatchSampleSelect::MultiSampleHandling multi_sample_handling
                                    = BatchSampleSelect::MultiSampleHandling::Auto;

    // -- Background plumbing --
    /** If non-empty, this background spectrum file overrides whatever the
     exemplar's stored `RelActAutoGuiState` says.  Forces
     `state.background_subtract = true`.  May be the same path as the input
     foreground file or the exemplar. */
    std::string background_subtract_file;
    std::set<int> background_subtract_samples;
    std::shared_ptr<SpecMeas> cached_background_subtract_spec;

    // -- Override slots (each empty / nullopt = "use exemplar value") --
    /** Detector response function override.  Required when the exemplar's
     state has any `RelEffEqnForm::FramPhysicalModel` rel-eff curve, OR when
     the FWHM-estimation method needs a DRF to seed from. */
    std::shared_ptr<const DetectorPeakResponse> drf_override;

    /** If set, fully replaces the `RelActAutoGuiState` that would otherwise be
     loaded from the exemplar's N42 — every field (rel-eff curves, ROIs, FWHM
     and skew options, energy-cal type, `background_subtract`, display ranges)
     comes from this state. */
    std::shared_ptr<const RelActCalcAuto::RelActAutoGuiState> state_override;

    std::optional<RelActCalcAuto::EnergyCalFitType> energy_cal_type;
    std::optional<RelActCalcAuto::FwhmForm> fwhm_form;
    std::optional<PeakDef::SkewType> skew_type;

    /** Overrides automatic profile-likelihood evaluation of weak mass fractions.

     Only consulted when a robust solve is requested; see `robust_solve` below.  An explicit
     `profile_mass_fractions` entry is honored either way. */
    std::optional<bool> auto_profile_weak_mass_fractions;

    /** Overrides `RelActCalcAuto::Options::robust_solve`.  Batch runs are unattended, so the
     interactive time budget that makes this off by default does not apply the same way; set it
     explicitly when a run should spend the extra computation. */
    std::optional<bool> robust_solve;

    /** Nuclides whose mass fractions must be profiled.  Each selector is either a nuclide
     symbol (all matching curves) or `[curve:]Nuclide`, where curve is a one-based index or
     the configured curve name. */
    std::vector<std::string> profile_mass_fractions;

    /** When set, forces `RelActAutoGuiState::background_subtract` regardless of
     what the exemplar / state-override said.  `false` here means
     "no background subtract"; `true` requires a usable background to be
     resolvable (either via `background_subtract_file` / cached spec, or via
     the exemplar's stored background filename). */
    std::optional<bool> background_subtract;
  };//struct Options


  enum class InterSpec_API ResultCode
  {
    Success,
    NoExemplar,
    CouldntOpenExemplar,
    ExemplarMissingRelActState,
    CouldntOpenStateOverride,
    CouldntOpenInputFile,
    CouldntOpenBackgroundFile,
    ForegroundSampleNumberUnderSpecified,
    BackgroundSampleNumberUnderSpecified,
    FwhmMethodNeedsDrfButNoneAvailable,
    SolveFailedToSetup,
    SolveFailedToSolve,
    SolveUserCanceled,
    SolveThrewException,
    UnknownStatus,

    /** The exemplar / state-override held a `<RelActCalcAuto>` state, but it doesnt define enough
     of a problem to solve (no rel-eff curves, no nuclides, or no energy ranges) - e.g., the state
     of an "Isotopics by nuclides" tool that was opened but never configured.

     Note: new codes must be appended here, never inserted - the integer value is written into
     reports as `ResultCodeInt`, which user templates may compare against.
     */
    RelActStateNotUsable
  };//enum class ResultCode

  InterSpec_API const char *to_str( const ResultCode code );


  struct InterSpec_API Result
  {
    ResultCode m_result_code = ResultCode::UnknownStatus;
    std::string m_error_msg;
    std::vector<std::string> m_warnings;

    std::string m_filename;
    std::shared_ptr<const SpecMeas> m_foreground_file;
    std::set<int> m_foreground_sample_numbers;

    std::shared_ptr<const SpecMeas> m_exemplar_file;
    std::set<int> m_exemplar_sample_numbers;

    std::shared_ptr<const SpecMeas> m_background_file;
    std::set<int> m_background_sample_numbers;

    Options m_options;

    /** Will be default-constructed (Status::NotInitiated) on early-exit
     failures; on success, holds the full `RelActCalcAuto::solve` output. */
    RelActCalcAuto::RelActAutoSolution m_solution;
  };//struct Result


  struct InterSpec_API Summary
  {
    Options options;
    std::string exemplar_filename;
    std::shared_ptr<const SpecMeas> exemplar;
    std::set<int> exemplar_sample_nums;

    /** All the `file_*` vectors are kept the same length as the number of analyses performed;
     this equals the input file list length unless `Options::multi_sample_handling` split an
     input file into per-sample analyses. */
    std::vector<Result> file_results;
    std::vector<std::string> file_json;
    std::vector<std::vector<std::string>> file_reports;

    std::string summary_json;
    std::vector<std::string> summary_reports;
    std::vector<std::string> warnings;
  };//struct Summary


  /** Load a stand-alone `<RelActCalcAuto>` XML file (the exact format produced
   by `RelActAutoGui::guiStateToXml()` and read by
   `SpecMeas::getRelActAutoGuiState`) into an in-memory state struct.  Throws
   `std::runtime_error` on I/O / parse / schema failure. */
  InterSpec_API std::shared_ptr<RelActCalcAuto::RelActAutoGuiState>
    load_state_from_xml_file( const std::string &filename );


  /** Run a single-file analysis.  Mirrors
   `BatchActivity::fit_activities_in_file`.  Never throws on per-file errors —
   the failure is reported via `Result::m_result_code` / `m_error_msg`.

   @param requested_fore_samples The sample numbers to use as the foreground.  If empty, will try
          to automatically determine, and fail with
          `ResultCode::ForegroundSampleNumberUnderSpecified` if ambiguous.  More than one sample
          number means the samples will be summed together. */
  InterSpec_API Result run_on_file( const std::string &exemplar_filename,
                       std::set<int> exemplar_sample_nums,
                       std::shared_ptr<const SpecMeas> cached_exemplar,
                       const std::string &filename,
                       std::shared_ptr<SpecMeas> cached_file,
                       std::set<int> requested_fore_samples,
                       const Options &options );


  /** Run a multi-file batch.  Mirrors `BatchActivity::fit_activities_in_files`.
   Renders per-file and summary reports, writes them to disk if
   `options.output_dir` is non-empty, and (optionally) populates `summary` for
   programmatic consumers (the GUI builds its result dialog from this).
   Returns the number of analyses that succeeded. */
  InterSpec_API size_t run_in_files( const std::string &exemplar_filename,
                      std::shared_ptr<const SpecMeas> cached_exemplar,
                      const std::set<int> &exemplar_sample_nums,
                      const std::vector<std::string> &files,
                      std::vector<std::shared_ptr<SpecMeas>> cached_files,
                      const Options &options,
                      Summary *summary = nullptr );

}//namespace BatchRelActAuto

#endif //BatchRelActAuto_h
