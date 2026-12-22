#ifndef FarmAnalysis_h
#define FarmAnalysis_h

#include "InterSpec_config.h"
#include "FramResults.h"

#include <atomic>
#include <string>
#include <memory>
#include <vector>
#include <filesystem>

// Forward declarations
class PeakDef;
class DetectorPeakResponse;
struct PeakFitDetPrefs;
struct SpecFileInfoToQuery;

namespace SpecUtils { class Measurement; class SpecFile; enum class DetectorType : int; }
namespace Farm { struct FarmOptions; struct EnrichmentResults; }

namespace Farm
{

/** Performs automated peak search and stores results as JSON in info.farm_peaks_json.

 @param foreground The foreground spectrum to search for peaks in
 @param drf Optional detector response function (can be nullptr)
 @param fit_prefs Peak fit preferences - mainly the coarse detector resolution type (which affects
        peak filtering); may be nullptr, in which case the type is guessed from the spectrum.
 @param info The SpecFileInfoToQuery to store results in (farm_peaks_json field)
 */
std::vector<std::shared_ptr<const PeakDef>> perform_peak_search(
    const std::shared_ptr<const SpecUtils::Measurement> &foreground,
    const std::shared_ptr<const DetectorPeakResponse> &drf,
    const std::shared_ptr<const PeakFitDetPrefs> &fit_prefs,
    SpecFileInfoToQuery &info );


/** Runs GADRAS Full Spectrum Isotope ID analysis.

 @param exe_path Path to the GADRAS executable
 @param spec_file SpecFile containing foreground (and optionally background)
 @param detector_type The detector type for DRF selection
 @param synthesize_background If true, synthesize background if not present
 @param cancel If non-null, and set to true while GADRAS is running, GADRAS is killed.
        GADRAS is also killed if it runs longer than #k_external_analysis_timeout_seconds.
 @returns JSON string of ExternalRidResults, or empty on failure
 */
std::string run_gadras_full_spectrum_id_analysis(
    const std::string &exe_path,
    std::shared_ptr<SpecUtils::SpecFile> spec_file,
    const SpecUtils::DetectorType detector_type,
    const bool synthesize_background,
    const std::shared_ptr<std::atomic<bool>> &cancel = nullptr );

/** How long GADRAS or FRAM may run on a single spectrum before it is killed. */
static const int k_external_analysis_timeout_seconds = 300;


/** Check if peaks indicate uranium isotopics should be performed.

 Checks for: 185 keV peak (within 0.75 FWHM) AND (205.3 OR 143.8 keV peak)

 @param peaks_json JSON array of peak objects with "mean" and "fwhm" fields
 @returns true if U isotopics should be performed
 */
bool should_do_uranium_isotopics( const std::string &peaks_json );


/** Check if peaks indicate plutonium isotopics should be performed.

 Checks for: 375 keV peak AND one of (129.3, 413.7, 662 keV)

 @param peaks_json JSON array of peak objects with "mean" and "fwhm" fields
 @returns true if Pu isotopics should be performed
 */
bool should_do_plutonium_isotopics( const std::string &peaks_json );


/** Run RelActCalcAuto isotopics using the given options XML file.

 @param foreground Foreground spectrum
 @param background Background spectrum (can be nullptr)
 @param peaks Peaks to use (can be empty for auto-detection)
 @param options_xml_path Full path to the RelActCalcAuto options XML file
 @param drf Detector response function (can be nullptr for auto-detection)
 @param fit_prefs Peak fit preferences, including the coarse detector resolution type; may be
        nullptr, in which case the type is guessed from the spectrum.
 @param cancel If non-null, and set to true during the fit, the fit is abandoned early.
 @returns EnrichmentResults struct (check warnings for errors)
 */
EnrichmentResults run_relact_isotopics(
    const std::shared_ptr<const SpecUtils::Measurement> &foreground,
    const std::shared_ptr<const SpecUtils::Measurement> &background,
    const std::vector<std::shared_ptr<const PeakDef>> &peaks,
    const std::string &options_xml_path,
    const std::shared_ptr<const DetectorPeakResponse> &drf,
    const std::shared_ptr<const PeakFitDetPrefs> &fit_prefs,
    const std::shared_ptr<std::atomic<bool>> &cancel = nullptr );


/** Run FRAM executable for isotopics analysis.

 TODO: This function signature will need to be refined once FRAM calling
 conventions are specified by the user.

 @param fram_exe_path Path to FRAM executable
 @param fram_output_path Directory where FRAM writes output
 @param input_n42_path Path to N42 file to analyze
 @param is_uranium true for uranium, false for plutonium
 @param cancel If non-null, and set to true while FRAM is running, FRAM is killed.  FRAM is also
        killed if it runs longer than #k_external_analysis_timeout_seconds.
 @returns EnrichmentResults struct (check warnings for errors)
 */
FRAMResults run_fram_isotopics(
    const std::string &fram_exe_path,
    const std::string &fram_output_path,
    const bool use_v6,
    const bool use_v7,
    std::shared_ptr<const SpecUtils::SpecFile> foreground,
    std::shared_ptr<const SpecUtils::SpecFile> background,
    const bool is_uranium,
    const bool is_plutonium ,
    const std::shared_ptr<std::atomic<bool>> &cancel = nullptr);


/** Maps SpecUtils::DetectorType to GADRAS DRF name.

 @param type The detector type
 @returns DRF name string, or empty if detector type is not known/supported
 */
std::string detector_type_to_gadras_drf( const SpecUtils::DetectorType type );



/** Write a .farm.fertilized.n42 file with FARM results as JSON remark.

 @param original_file_path Path to original spectrum file
 @param meas The SpecFile to write (should be copy with fore/back only)
 @param info The SpecFileInfoToQuery containing FARM results
 */
void write_fertilized_n42(
    const std::string &original_file_path,
    const SpecUtils::SpecFile &meas,
    const SpecFileInfoToQuery &info );

/**
 * Parse FRAM JSON results file into custom struct
 **/
FRAMResults parse_FRAM_json(std::filesystem::path a_filePath);

} // namespace Farm

#endif // FarmAnalysis_h
