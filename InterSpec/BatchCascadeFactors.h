#ifndef BatchCascadeFactors_h
#define BatchCascadeFactors_h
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

#include <memory>
#include <string>
#include <vector>
#include <iosfwd>
#include <optional>

// Forward declarations
class DetectorPeakResponse;
namespace SandiaDecay
{
  struct Nuclide;
}
namespace GammaInteractionCalc
{
  struct ShieldSourceConfig;
}

/** The `--batch-cascade-factors` batch mode: for a detector response (DRF), a source geometry and
 one or more nuclides, the per-peak-window detection efficiencies and true-coincidence (cascade)
 summing corrections the Activity/Shielding fit uses - for another program to correct its own
 results with.

 Every number comes from the Activity/Shielding fit's own model
 (`GammaInteractionCalc::ShieldingSourceChi2Fcn`, with `correct_for_cascade_summing`), evaluated once
 at the given geometry without fitting: one scene per nuclide, with one synthetic peak per window.
 Nothing about efficiency, attenuation or summing is computed here.  `--help` (#help_text)
 documents the options, the output fields and what is, and is not, modelled.
 */
namespace BatchCascadeFactors
{
  enum class OutputFormat : int
  {
    Json,
    Csv,
    JsonAndCsv
  };

  /** A nuclide to report, and the age it is evaluated at. */
  struct InterSpec_API NuclideInput
  {
    const SandiaDecay::Nuclide *nuclide = nullptr;

    /** Age, in PhysicalUnits (seconds). */
    double age = 0.0;

    /** Where the age came from: "command-line", "default", or "act-shield-file". */
    std::string age_source;
  };//struct NuclideInput


  /** A peak window the caller gives (`--window`, `--windows-file`), e.g. one of their fitted peaks. */
  struct InterSpec_API WindowInput
  {
    double energy_keV = 0.0;   //the energy of the line the peak is assigned to (or near it)
    double fwhm_keV = -1.0;    //the peak's FWHM; <= 0 to use the FWHM function (Inputs::fwhm)
    std::string label;         //echoed in the output
  };//struct WindowInput


  /** The resolved inputs of a run; produced by #parse_arguments. */
  struct InterSpec_API Inputs
  {
    /** Set when `--help` was given; nothing else is filled in then. */
    bool show_help = false;

    std::shared_ptr<const DetectorPeakResponse> drf;
    std::string drf_file, drf_name;  //as given on the command line

    /** Peak FWHM (keV) at an energy (keV), from the command line or the DRF; see #fwhm_source.
     Throws when there is no FWHM function (#fwhm_source "none"). */
    double fwhm( const double energy ) const;
    std::string fwhm_source;     //"command line", "detector response", or "none" (every window gives its FWHM)
    std::string fwhm_form;       //description of the functional form
    int fwhm_form_enum = -1;     //DetectorPeakResponse::ResolutionFnctForm, or -1 for a constant FWHM (or none)
    std::vector<float> fwhm_coefs;
    double constant_fwhm = -1.0; //keV; > 0 when `--fwhm` was used

    /** The windows to report, in this order, when given; otherwise the tool finds the windows itself. */
    std::vector<WindowInput> windows;
    std::string windows_file;    //the `--windows-file`, if any

    /** The scene: geometry, shields, sources with their ages, and fit options.  Every nuclide of
     #nuclides is in `config->sources`. */
    std::shared_ptr<const GammaInteractionCalc::ShieldSourceConfig> config;

    /** The `.act.shield.xml` file the scene came from; empty when built from the command line. */
    std::string act_shield_file;

    /** In the order given (or the file's order). */
    std::vector<NuclideInput> nuclides;

    bool shield_scatter = true;
    bool angular_correlation = true;
    std::string volumetric_eff_method;  //as requested: auto, mc-transfer, ...

    double min_intensity = 1.0E-6;   //photons per decay of the parent, for reporting a line
    double min_energy = 0.0;         //keV
    double max_energy = 0.0;         //keV; <= min_energy means no upper limit
    double min_sum_rate_rel = 1.0E-7;
    double min_sum_rate = 1.0E-7;    //detected counts per decay of the parent

    OutputFormat format = OutputFormat::Json;
    std::string out_file;            //empty: stdout
    bool overwrite_output_files = false;

    /** Informational notes on how the inputs were resolved; carried into the output. */
    std::vector<std::string> messages;
  };//struct Inputs


  /** One emission line of a window. */
  struct InterSpec_API LineResult
  {
    double energy_keV = 0.0;
    double intensity = 0.0;       //photons per decay of the parent nuclide, at its age
    std::string emitter;          //the nuclide that emits it (the parent or a progeny)
    std::string decay;            //"parent -> child (mode)"
    std::string type;             //"gamma", "xray", or "annihilation"
    bool below_min_intensity = false;
  };//struct LineResult


  /** One peak window.  Unset optionals are "does not apply" (JSON null). */
  struct InterSpec_API WindowResult
  {
    double energy_keV = 0.0;      //the window's centre
    double half_width_keV = 0.0;
    double fwhm_keV = 0.0;
    bool pure_sum = false;

    /** For a window the caller gave: the energy they gave, and their label.  Its centre, #energy_keV, is
     the line there (within 0.01 keV) of one of the run's nuclides, or else the nuclide's line in the window
     nearest it (see #help_text). */
    std::optional<double> requested_energy_keV;
    std::optional<std::string> label;

    std::vector<LineResult> lines;

    std::optional<double> fep_intrinsic, geometric_factor, transmission, fep_absolute, total_absolute;
    std::optional<double> summing_out, summing_in, summing_net, summing_factor_unc;
    std::optional<bool> summing_model_complete;
    std::optional<double> fep_rel_unc;

    double counts_per_bq_s = 0.0;
    std::optional<double> pure_sum_rate, pure_sum_energy_keV;
  };//struct WindowResult


  struct InterSpec_API NuclideResult
  {
    const SandiaDecay::Nuclide *nuclide = nullptr;
    double age = 0.0;
    std::string age_source;
    std::string source_type;      //"point", "trace", or "self-attenuating"
    std::string activity_units;
    double sum_rate_threshold = 0.0;  //the effective threshold sum windows were kept at
    std::vector<WindowResult> windows;
  };//struct NuclideResult


  struct InterSpec_API Results
  {
    Inputs inputs;
    std::string resolved_volumetric_eff_method;
    std::vector<std::string> messages;
    std::vector<NuclideResult> nuclides;
  };//struct Results


  /** The `--help` text. */
  InterSpec_API std::string help_text();

  /** Parses the mode's command-line arguments (everything after the executable name; the
   `--batch-cascade-factors` flag itself, and the launcher's own options, are accepted and ignored).

   Throws std::exception with a user-facing message on any invalid or inconsistent input.
   */
  InterSpec_API Inputs parse_arguments( const std::vector<std::string> &args );

  /** Evaluates every nuclide.  Throws on any error; there are no partial results. */
  InterSpec_API Results compute( const Inputs &inputs );

  InterSpec_API std::string to_json( const Results &results );
  InterSpec_API std::string to_csv( const Results &results );

  /** Parses, computes, and writes the output (to `out`, or the `--out-file` file(s)).
   Errors go to `err`, with nothing written to the output.
   @returns 0 on success, non-zero on error.
   */
  InterSpec_API int run( const std::vector<std::string> &args, std::ostream &out, std::ostream &err );
}//namespace BatchCascadeFactors

#endif //BatchCascadeFactors_h
