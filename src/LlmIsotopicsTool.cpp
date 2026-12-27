#include "InterSpec_config.h"
#include "InterSpec/LlmIsotopicsTool.h"

#if( USE_LLM_INTERFACE )

#include <map>
#include <set>
#include <cmath>
#include <limits>
#include <algorithm>
#include <optional>
#include <sstream>
#include <iostream>
#include <stdexcept>

#include "rapidxml/rapidxml.hpp"

#include "InterSpec/InterSpec.h"
#include "InterSpec/LlmConfig.h"
#include "InterSpec/InterSpecApp.h"
#include "InterSpec/PeakDef.h"
#include "InterSpec/PeakModel.h"
#include "InterSpec/PeakFit.h"
#include "InterSpec/SpecMeas.h"
#include "InterSpec/MaterialDB.h"
#include "InterSpec/UserLibrary.h"
#include "InterSpec/PeakFitUtils.h"
#include "InterSpec/PhysicalUnits.h"
#include "InterSpec/PeakFitDetPrefs.h"
#include "InterSpec/DataBaseUtils.h"
#include "InterSpec/RelActAutoGui.h"
#include "InterSpec/InterSpecServer.h"
#include "InterSpec/LlmToolRegistry.h"
#include "InterSpec/UndoRedoManager.h"
#include "InterSpec/UserPreferences.h"
#include "InterSpec/DecayDataBaseServer.h"
#include "InterSpec/PhysicalUnitsLocalized.h"

#include "InterSpec/RelActCalc.h"
#include "InterSpec/RelActCalcAuto.h"

#include "SpecUtils/SpecFile.h"
#include "SpecUtils/Filesystem.h"
#include "SpecUtils/StringAlgo.h"

#include "SandiaDecay/SandiaDecay.h"

using namespace std;
using json = nlohmann::json;

namespace LlmTools {
namespace IsotopicsTool {

// ============================================================================
// Isotopics Tools Helper Functions
// ============================================================================

namespace {

/** Helper function to convert RelActAutoGuiState to a summary JSON representation.

 This provides a brief overview suitable for listing presets or showing what was loaded.

 @param state The state to convert
 @returns JSON object with summary information (note, description, config counts, basic options)
 */
nlohmann::json stateToJsonSummary( const RelActCalcAuto::RelActAutoGuiState &state )
{
  using namespace std;
  using json = nlohmann::json;

  json result;

  // Basic metadata
  if( !state.note.empty() )
    result["note"] = state.note;

  if( !state.description.empty() )
    result["description"] = state.description;

  // Configuration summary
  const RelActCalcAuto::Options &options = state.options;

  result["roi_count"] = options.rois.size();

  // Count nuclides across all rel eff curves
  size_t total_nuclides = 0;
  vector<string> nuclide_names;
  for( const RelActCalcAuto::RelEffCurveInput &curve : options.rel_eff_curves )
  {
    for( const RelActCalcAuto::NucInputInfo &nuc : curve.nuclides )
    {
      total_nuclides++;
      nuclide_names.push_back( nuc.name() );
    }
  }
  result["total_nuclides"] = total_nuclides;
  result["nuclides"] = nuclide_names;

  result["rel_eff_curve_count"] = options.rel_eff_curves.size();

  // Basic options
  result["energy_cal_type"] = RelActCalcAuto::to_str(options.energy_cal_type);
  result["fwhm_form"] = RelActCalcAuto::to_str(options.fwhm_form);
  result["background_subtract"] = state.background_subtract;

  return result;
}//stateToJsonSummary()


/** JSON for one ROI, using the same names `modify_isotopics_rois` accepts. */
nlohmann::json roiToJson( const RelActCalcAuto::RoiRange &roi )
{
  json roi_json;
  roi_json["lower_energy"] = roi.lower_energy;
  roi_json["upper_energy"] = roi.upper_energy;

  roi_json["continuum_type"] = roi.auto_continuum ? string("Auto") : string( PeakContinuum::offset_type_name(roi.continuum_type) );
  roi_json["range_type"] = RelActCalcAuto::RoiRange::to_str( roi.range_limits_type );

  if( roi.lower_edge.tail_fraction.has_value() )
    roi_json["lower_edge_peak_coverage_percent"] = 100.0*(1.0 - roi.lower_edge.tail_fraction.value());
  if( roi.lower_edge.sideband_fwhm.has_value() )
    roi_json["lower_edge_sideband_fwhm"] = roi.lower_edge.sideband_fwhm.value();
  if( roi.upper_edge.tail_fraction.has_value() )
    roi_json["upper_edge_peak_coverage_percent"] = 100.0*(1.0 - roi.upper_edge.tail_fraction.value());
  if( roi.upper_edge.sideband_fwhm.has_value() )
    roi_json["upper_edge_sideband_fwhm"] = roi.upper_edge.sideband_fwhm.value();

  return roi_json;
}//roiToJson(...)


/** Helper function to convert RelActAutoGuiState to a detailed JSON representation.

 This provides complete configuration details suitable for reviewing the full configuration.

 @param state The state to convert
 @returns JSON object with detailed configuration information
 */
nlohmann::json stateToJsonDetailed( const RelActCalcAuto::RelActAutoGuiState &state )
{
  using namespace std;
  using json = nlohmann::json;

  json result;

  // Basic metadata
  if( !state.note.empty() )
    result["note"] = state.note;

  if( !state.description.empty() )
    result["description"] = state.description;

  const RelActCalcAuto::Options &opts = state.options;

  // ROIs with full details
  result["rois"] = json::array();
  for( const auto &roi : opts.rois )
  {
    result["rois"].push_back( roiToJson( roi ) );
  }

  // Lambda to create JSON for a rel eff curve
  auto curveToJson = [](const RelActCalcAuto::RelEffCurveInput &curve, bool include_index, size_t index) -> json {
    json curve_json;
    
    curve_json["rel_eff_eqn_type"] = RelActCalc::to_str( curve.rel_eff_eqn_type );
    curve_json["nucs_of_el_same_age"] = curve.nucs_of_el_same_age;

    const bool is_physical = (curve.rel_eff_eqn_type == RelActCalc::RelEffEqnForm::FramPhysicalModel);

    if( is_physical )
    {
      // Physical model - include shielding info and Hoerl option
      // TODO: deal with Cheby correction functions, or at least make sure we cant get here with one.
      assert( curve.phys_model_corr.corr_fcn != RelActCalc::PhysModelCorrFcn::Chebyshev );
      curve_json["use_hoerl"] = (curve.phys_model_corr.corr_fcn == RelActCalc::PhysModelCorrFcn::Hoerl);

      if( curve.phys_model_self_atten )
      {
        json self_atten;
        if( curve.phys_model_self_atten->material )
          self_atten["material"] = curve.phys_model_self_atten->material->name;
        else
          self_atten["atomic_number"] = curve.phys_model_self_atten->atomic_number;
        self_atten["areal_density"] = round_to_sig_figs( curve.phys_model_self_atten->areal_density / PhysicalUnits::g_per_cm2, 6 );  // g/cm2, as input
        self_atten["fit_atomic_number"] = curve.phys_model_self_atten->fit_atomic_number;
        self_atten["fit_areal_density"] = curve.phys_model_self_atten->fit_areal_density;
        curve_json["self_attenuation"] = self_atten;
      }

      if( !curve.phys_model_external_atten.empty() )
      {
        json ext_atten_array = json::array();
        for( const auto &ext : curve.phys_model_external_atten )
        {
          if( ext )
          {
            json ext_json;
            if( ext->material )
              ext_json["material"] = ext->material->name;
            else
              ext_json["atomic_number"] = ext->atomic_number;
            ext_json["areal_density"] = round_to_sig_figs( ext->areal_density / PhysicalUnits::g_per_cm2, 6 );  // g/cm2, as input
            ext_json["fit_atomic_number"] = ext->fit_atomic_number;
            ext_json["fit_areal_density"] = ext->fit_areal_density;
            ext_atten_array.push_back( ext_json );
          }
        }
        if( !ext_atten_array.empty() )
          curve_json["external_attenuation"] = ext_atten_array;
      }
    }
    else
    {
      // Non-physical model - include equation order
      curve_json["rel_eff_eqn_order"] = curve.rel_eff_eqn_order;
    }

    if( include_index )
    {
      curve_json["index"] = index;
      curve_json["name"] = curve.name;
    }

    return curve_json;
  };

  const bool multiple_curves = opts.rel_eff_curves.size() > 1;

  // Rel eff curve(s) details
  if( multiple_curves )
  {
    // Multiple curves - use array with indices
    result["rel_eff_curves"] = json::array();
    for( size_t i = 0; i < opts.rel_eff_curves.size(); ++i )
      result["rel_eff_curves"].push_back( curveToJson(opts.rel_eff_curves[i], true, i) );
  }
  else if( !opts.rel_eff_curves.empty() )
  {
    // Single curve - use object (not array), no index needed
    result["rel_eff_curve"] = curveToJson( opts.rel_eff_curves[0], false, 0 );
  }

  // Nuclides with full details (from all rel eff curves)
  result["nuclides"] = json::array();
  for( size_t curve_idx = 0; curve_idx < opts.rel_eff_curves.size(); ++curve_idx )
  {
    const RelActCalcAuto::RelEffCurveInput &curve = opts.rel_eff_curves[curve_idx];
    for( const RelActCalcAuto::NucInputInfo &nuc_input : curve.nuclides )
    {
      json nuc_json;
      nuc_json["name"] = nuc_input.name();

      // Only include curve info if there are multiple curves
      if( multiple_curves )
      {
        nuc_json["rel_eff_curve"] = curve.name;
        nuc_json["rel_eff_index"] = curve_idx;
      }

      if( nuc_input.age >= 0.0 )
      {
        nuc_json["age_days"] = nuc_input.age / PhysicalUnits::day;
        nuc_json["age"] = PhysicalUnits::printToBestTimeUnits( nuc_input.age, 6 );
        nuc_json["fit_age"] = nuc_input.fit_age;
        if( nuc_input.fit_age_min.has_value() )
          nuc_json["age_min"] = PhysicalUnits::printToBestTimeUnits( nuc_input.fit_age_min.value(), 6 );
        if( nuc_input.fit_age_max.has_value() )
          nuc_json["age_max"] = PhysicalUnits::printToBestTimeUnits( nuc_input.fit_age_max.value(), 6 );
      }

      if( nuc_input.min_rel_act.has_value() )
        nuc_json["min_rel_act"] = nuc_input.min_rel_act.value();
      if( nuc_input.max_rel_act.has_value() )
        nuc_json["max_rel_act"] = nuc_input.max_rel_act.value();

      result["nuclides"].push_back( nuc_json );
    }
  }

  // All options
  result["energy_cal_type"] = RelActCalcAuto::to_str(opts.energy_cal_type);
  result["fwhm_form"] = RelActCalcAuto::to_str(opts.fwhm_form);
  result["fwhm_estimation_method"] = RelActCalcAuto::to_str(opts.fwhm_estimation_method);
  result["skew_type"] = PeakDef::to_string(opts.skew_type);
  if( opts.skew_from_peak_fit_prefs )
    result["skew_from_peak_fit_preferences"] = true;
  result["additional_br_uncert"] = opts.additional_br_uncert;
  result["background_subtract"] = state.background_subtract;
  result["show_ref_lines"] = state.show_ref_lines;

  if( state.lower_display_energy < state.upper_display_energy )
  {
    result["lower_display_energy"] = state.lower_display_energy;
    result["upper_display_energy"] = state.upper_display_energy;
  }

  if( !opts.spectrum_title.empty() )
    result["spectrum_title"] = opts.spectrum_title;

  return result;
}//stateToJsonDetailed()


/** Helper function to extract metadata from RelActAutoGuiState for listing purposes.

 @param state The state to extract info from
 @returns JSON object with metadata (description, sources, energy_range, rois, rel_eff_form)
 */
nlohmann::json extractStateMetadata( const RelActCalcAuto::RelActAutoGuiState &state )
{
  using namespace std;
  using json = nlohmann::json;

  json metadata;

  // Extract description
  if( !state.description.empty() )
    metadata["description"] = state.description;

  // Extract sources (nuclides) from all rel eff curves - remove duplicates
  set<string> unique_sources;
  for( const auto &curve : state.options.rel_eff_curves )
  {
    for( const auto &nuc_info : curve.nuclides )
    {
      // Extract source name from variant
      if( const SandiaDecay::Nuclide * const* nuc = std::get_if<const SandiaDecay::Nuclide*>(&nuc_info.source) )
      {
        if( *nuc )
          unique_sources.insert( (*nuc)->symbol );
      }
      else if( const SandiaDecay::Element * const* el = std::get_if<const SandiaDecay::Element*>(&nuc_info.source) )
      {
        if( *el )
          unique_sources.insert( (*el)->symbol );
      }
      else if( const ReactionGamma::Reaction * const* rxn = std::get_if<const ReactionGamma::Reaction*>(&nuc_info.source) )
      {
        if( *rxn )
          unique_sources.insert( (*rxn)->name() );
      }
    }
  }

  if( !unique_sources.empty() )
  {
    json sources_array = json::array();
    for( const string &source : unique_sources )
      sources_array.push_back( source );
    metadata["sources"] = sources_array;
  }

  // Extract energy range from ROIs
  double min_energy = std::numeric_limits<double>::max();
  double max_energy = std::numeric_limits<double>::lowest();

  for( const auto &roi : state.options.rois )
  {
    min_energy = std::min( min_energy, roi.lower_energy );
    max_energy = std::max( max_energy, roi.upper_energy );
  }

  if( min_energy < max_energy && !state.options.rois.empty() )
  {
    metadata["energy_range"] = SpecUtils::printCompact( min_energy, 5 ) + " - "
                              + SpecUtils::printCompact( max_energy, 5 ) + " keV";
  }

  // Extract ROIs list
  json rois_array = json::array();
  for( const auto &roi : state.options.rois )
  {
    json roi_obj;
    roi_obj["lower_energy"] = roi.lower_energy;
    roi_obj["upper_energy"] = roi.upper_energy;
    rois_array.push_back( roi_obj );
  }
  if( !rois_array.empty() )
    metadata["rois"] = rois_array;

  // Extract relative efficiency form(s)
  if( state.options.rel_eff_curves.size() == 1 )
  {
    // Single curve - return as string
    metadata["rel_eff_form"] = RelActCalc::to_str( state.options.rel_eff_curves[0].rel_eff_eqn_type );
  }
  else if( state.options.rel_eff_curves.size() > 1 )
  {
    // Multiple curves - return as array
    json rel_eff_forms_array = json::array();
    for( const auto &curve : state.options.rel_eff_curves )
      rel_eff_forms_array.push_back( RelActCalc::to_str( curve.rel_eff_eqn_type ) );
    metadata["rel_eff_forms"] = rel_eff_forms_array;
  }

  return metadata;
}//extractStateMetadata()


/** Helper function to get the current RelActAutoGuiState from SpecMeas XML.

 Returns a copy of the state, so modifications to the returned object will not affect
 the global state unless you explicitly save it back using saveRelActState().

 @param interspec InterSpec instance
 @param create_if_missing If true, creates a new empty state if none exists.
                          If false and no state exists, throws std::runtime_error.
 @returns RelActAutoGuiState by value (a copy of the current state)
 @throws std::runtime_error if interspec is null, no foreground spectrum loaded,
                            or if create_if_missing is false and no state exists
 */
RelActCalcAuto::RelActAutoGuiState getOrCreateRelActState(
  InterSpec* interspec,
  bool create_if_missing = true
)
{
  if( !interspec )
    throw std::runtime_error( "InterSpec instance required" );

  RelActAutoGui *gui = interspec->relActAutoWindow(false);
  if( gui )
  {
    try
    {
      RelActCalcAuto::RelActAutoGuiState state;
      gui->serialize( state );
      return state;
    }catch( std::exception &e )
    {
      cerr << "Failed to serialize RelActAutoGui to a state!" << endl;
    }
  }

  std::shared_ptr<SpecMeas> spec = interspec->measurment( SpecUtils::SpectrumType::Foreground );
  if( !spec )
    throw std::runtime_error( "No foreground spectrum loaded" );

  // The state saved for the displayed samples, or else the one these samples inherit (the most
  //  recently used one for the file).
  const std::set<int> &samples = interspec->displayedSamples( SpecUtils::SpectrumType::Foreground );
  std::unique_ptr<RelActCalcAuto::RelActAutoGuiState> state_ptr = spec->getRelActAutoGuiState( samples );

  if( !state_ptr )
  {
    if( create_if_missing )
      return RelActCalcAuto::RelActAutoGuiState();
    else
      throw std::runtime_error( "No isotopics configuration exists" );
  }

  // Return by value (move from unique_ptr)
  return std::move( *state_ptr );
}//getOrCreateRelActState()


/** Helper function to save RelActAutoGuiState to SpecMeas as XML.

 @param interspec InterSpec instance
 @param state The state to save
 @throws std::runtime_error if interspec is null or no foreground spectrum loaded
 */
void saveRelActState(
  InterSpec* interspec,
  const RelActCalcAuto::RelActAutoGuiState &state
)
{
  if( !interspec )
    throw std::runtime_error( "InterSpec instance required" );

  std::shared_ptr<SpecMeas> spec = interspec->measurment( SpecUtils::SpectrumType::Foreground );
  if( !spec )
    throw std::runtime_error( "No foreground spectrum loaded" );

  // Saved for the displayed foreground samples.
  spec->setRelActAutoGuiState( interspec->displayedSamples( SpecUtils::SpectrumType::Foreground ), &state );

  RelActAutoGui *gui = interspec->relActAutoWindow(false);
  if( gui )
    gui->deSerializeWithUndo( state, "Set 'Isotopics by nuclides' configuration." );
}//saveRelActState()


/** Build the "roi_info" result section: for each fit ROI, its bounds and data chi-square, and if `full`,
 its peaks.

 Every gamma line of each nuclide that falls in a ROI is fit, so most of a ROI's peaks have a negligible
 area; those are not listed (their total area is given when notable).  Peaks are positional rows, with
 the columns given by the section's "peak_columns".

 @param peaks Vector of fitted peaks (typically from solution.m_fit_peaks_in_spectrums_cal)
 @param solution The solution the peaks are from; gives each ROI's chi-square, and the input ROI(s) it
        was made from.
 @param full If true, each ROI also gets its number of channels, peak area, source areas, and peaks.
 @returns JSON object with "note", "rois" array, and if `full`, "peak_columns"
 */
nlohmann::json buildRoiInfo( const std::vector<PeakDef> &peaks,
                             const RelActCalcAuto::RelActAutoSolution &solution,
                             const bool full )
{
  using namespace std;

  const vector<RelActCalcAuto::RoiRange> &final_rois = solution.m_final_roi_ranges;
  const vector<RelActCalcAuto::RoiResolutionInfo> &final_info = solution.m_final_roi_info;
  const vector<RelActCalcAuto::RoiRange> &input_rois = solution.m_input_rois;
  const bool have_roi_chi2 = (solution.m_roi_chi2_data.size() == final_rois.size())
                             && (solution.m_roi_num_channels.size() == final_rois.size());

  // With more than one rel. eff. curve, each curve's gammas are separate peaks; find which curve a peak
  //  belongs to from the per-curve peaks (the same peaks, computed for one curve at a time).
  const vector<vector<PeakDef>> &curve_peaks = solution.m_fit_peaks_in_spectrums_cal_for_each_curve;
  const bool multiple_curves = (curve_peaks.size() > 1);
  const auto peak_curve = [&curve_peaks]( const PeakDef &peak ) -> json {
    for( size_t curve_index = 0; curve_index < curve_peaks.size(); ++curve_index )
    {
      for( const PeakDef &p : curve_peaks[curve_index] )
      {
        if( (fabs( p.mean() - peak.mean() ) < 1.0E-6)
            && (fabs( p.amplitude() - peak.amplitude() ) <= 1.0E-6*std::max( 1.0, fabs( peak.amplitude() ) ))
            && (p.sourceName() == peak.sourceName()) )
          return curve_index;
      }
    }
    return nullptr;  // e.g., a free-floating peak
  };//peak_curve lambda

  // Group peaks by shared PeakContinuum
  map<shared_ptr<const PeakContinuum>, vector<const PeakDef *>> roi_groups;

  for( const PeakDef &peak : peaks )
  {
    shared_ptr<const PeakContinuum> continuum = peak.continuum();
    if( continuum )
      roi_groups[continuum].push_back( &peak );
  }

  // Build array of ROI objects, sorted by lower energy
  vector<pair<double, json>> rois_with_energy;

  for( auto &roi_pair : roi_groups )
  {
    const shared_ptr<const PeakContinuum> &continuum = roi_pair.first;
    vector<const PeakDef *> &roi_peaks = roi_pair.second;

    if( roi_peaks.empty() )
      continue;

    std::sort( begin(roi_peaks), end(roi_peaks), []( const PeakDef *lhs, const PeakDef *rhs ){
      return lhs->mean() < rhs->mean();
    } );

    json roi_obj;
    roi_obj["lower_keV"] = round_to_decimal_places( continuum->lowerEnergy(), 2 );
    roi_obj["upper_keV"] = round_to_decimal_places( continuum->upperEnergy(), 2 );

    // The fit ROI is the one closest in energy (the peaks are in the spectrum's energy calibration,
    //  which a fit adjustment may differ from).
    size_t nearest = final_rois.size();
    double nearest_diff = std::numeric_limits<double>::infinity();
    for( size_t i = 0; i < final_rois.size(); ++i )
    {
      const double diff = fabs( final_rois[i].lower_energy - continuum->lowerEnergy() )
                          + fabs( final_rois[i].upper_energy - continuum->upperEnergy() );
      if( diff < nearest_diff )
      {
        nearest_diff = diff;
        nearest = i;
      }
    }//for( loop over final ROIs )

    // This ROI's part of the fit's data chi-square; the parameters are shared between ROIs, so there is
    //  no per-ROI DOF - chi2/num_channels is comparable to, but a little lower than, the overall chi2/dof.
    if( have_roi_chi2 && (nearest < final_rois.size()) )
    {
      const double chi2 = solution.m_roi_chi2_data[nearest];
      const size_t num_channels = solution.m_roi_num_channels[nearest];
      roi_obj["chi2"] = round_to_sig_figs( chi2, 4 );
      if( full )
        roi_obj["num_channels"] = num_channels;
      if( num_channels > 0 )
        roi_obj["chi2_per_channel"] = round_to_sig_figs( chi2 / num_channels, 3 );
    }//if( have_roi_chi2 )

    // The ROI(s) of the configuration this ROI was made from, when they differ from the fit ROI - e.g.,
    //  ROIs sized from the peak shape, or split by lines.
    if( (nearest < final_rois.size()) && (final_info.size() == final_rois.size()) )
    {
      const vector<size_t> &indices = final_info[nearest].input_roi_indices;
      bool same_as_fit = (indices.size() == 1);
      json from_rois = json::array();
      for( const size_t index : indices )
      {
        if( index >= input_rois.size() )
          continue;
        const RelActCalcAuto::RoiRange &input = input_rois[index];
        same_as_fit = same_as_fit
                      && (fabs( input.lower_energy - continuum->lowerEnergy() ) < 0.01)
                      && (fabs( input.upper_energy - continuum->upperEnergy() ) < 0.01);
        from_rois.push_back( json::array( { round_to_decimal_places( input.lower_energy, 2 ),
                                            round_to_decimal_places( input.upper_energy, 2 ),
                                            RelActCalcAuto::RoiRange::to_str( input.range_limits_type ) } ) );
      }
      if( !from_rois.empty() && !same_as_fit )
        roi_obj["from_input_rois"] = from_rois;
    }//if( nearest < final_rois.size() )

    if( !full )
    {
      rois_with_energy.push_back( make_pair( continuum->lowerEnergy(), roi_obj ) );
      continue;
    }

    double total_area = 0.0;
    for( const PeakDef *peak : roi_peaks )
      total_area += peak->amplitude();
    roi_obj["peak_area"] = compact_rate( total_area );

    // Area of each source in the ROI, including from its negligible peaks; sources with under 1% of the
    //  ROI's area (or under 1 count) are left out.
    map<string, double> source_areas;
    for( const PeakDef *peak : roi_peaks )
    {
      if( peak->hasSourceGammaAssigned() && !peak->sourceName().empty() )
        source_areas[peak->sourceName()] += peak->amplitude();
    }

    json source_areas_obj = json::object();
    for( const auto &source_pair : source_areas )
    {
      if( source_pair.second >= std::max( 1.0, 1.0E-2 * total_area ) )
        source_areas_obj[source_pair.first] = compact_rate( source_pair.second );
    }
    roi_obj["source_areas"] = source_areas_obj;

    // A peak is negligible if it has under 1% of the ROI's peak area, or is centered more than a FWHM
    //  outside the ROI (only its tail is in the ROI, and its area is mostly outside it).
    const double negligible_area = std::max( 1.0, 1.0E-2 * total_area );
    double omitted_area = 0.0;
    json peaks_array = json::array();
    for( const PeakDef *peak : roi_peaks )
    {
      const double margin = peak->gausPeak() ? peak->fwhm() : 0.0;
      const bool outside_roi = (peak->mean() < (continuum->lowerEnergy() - margin))
                               || (peak->mean() > (continuum->upperEnergy() + margin));
      if( outside_roi || (peak->amplitude() < negligible_area) )
      {
        omitted_area += peak->amplitude();
        continue;
      }

      const string source = peak->hasSourceGammaAssigned() ? peak->sourceName() : string();
      json row = json::array( {
        round_to_decimal_places( peak->mean(), 2 ),
        compact_rate( peak->amplitude() ),
        compact_rate( peak->amplitudeUncert() ),
        peak->gausPeak() ? json( round_to_sig_figs( peak->fwhm(), 3 ) ) : json( nullptr ),
        source.empty() ? json( nullptr ) : json( source )
      } );
      if( multiple_curves )
        row.push_back( peak_curve( *peak ) );
      peaks_array.push_back( std::move( row ) );
    }//for( const PeakDef *peak : roi_peaks )

    roi_obj["peaks"] = peaks_array;
    // The unlisted peaks' total area is only given when notable - e.g., from many weak lines in a
    //  low-statistics ROI, or large peaks centered outside the ROI.
    if( omitted_area >= std::max( 1.0, 0.1 * total_area ) )
      roi_obj["omitted_peak_area"] = compact_rate( omitted_area );

    rois_with_energy.push_back( make_pair( continuum->lowerEnergy(), roi_obj ) );
  }//for( auto &roi_pair : roi_groups )

  // Sort by lower energy
  sort( rois_with_energy.begin(), rois_with_energy.end(),
       []( const pair<double,json> &lhs, const pair<double,json> &rhs ) {
         return lhs.first < rhs.first;
       } );

  json rois_array = json::array();
  for( auto &pair : rois_with_energy )
    rois_array.push_back( std::move( pair.second ) );

  json roi_info;
  string note = "Fit ROIs; their chi2 values sum to quality.chi2, and chi2_per_channel is comparable to"
                " quality.chi2_per_dof, so shows the poorly fitting ROIs.  from_input_rois, when present, is the"
                " configured ROI(s) a ROI was made from - use those bounds with modify_isotopics_rois.";
  if( full )
  {
    note += "  Peaks with under 1% of the ROI's peak_area, or centered outside it, are not listed"
            " (omitted_peak_area gives their total if over 10%), nor are sources under 1% in source_areas.";
    if( multiple_curves )
      note += "  A peak's curve is its rel_eff_curves index.";
  }
  roi_info["note"] = note;
  if( full )
  {
    roi_info["peak_columns"] = json::array( {"energy_keV", "area", "area_uncert", "fwhm_keV", "source"} );
    if( multiple_curves )
      roi_info["peak_columns"].push_back( "curve" );
  }
  roi_info["rois"] = std::move( rois_array );

  return roi_info;
}//buildRoiInfo()


/** The columns of `buildObsEffRows(...)` rows: the points of the relative efficiency chart, with
 `curve_fraction_of_cluster` when more than one relative efficiency curve was fit, then if `full`, the
 more detailed columns. */
nlohmann::json obsEffColumns( const bool multiple_curves, const bool full )
{
  nlohmann::json columns = nlohmann::json::array( { "energy_keV", "solution_rel_eff", "observed_rel_eff",
    "observed_rel_eff_uncert", "deviation_sigma", "fraction_of_roi", "sources" } );
  if( multiple_curves )
    columns.push_back( "curve_fraction_of_cluster" );
  if( full )
  {
    for( const char *column : { "neighbor_tail_leak_fraction", "fit_amplitude", "fit_amplitude_uncert" } )
      columns.push_back( column );
  }
  return columns;
}//obsEffColumns(...)


/** Build the rows of observed efficiencies (as positional arrays; see `obsEffColumns(...)`).

 Includes only statistically significant measurements (using the RelEffChart display criteria).

 @param obs_effs Vector of ObsEff objects from solution
 @param multiple_curves If more than one rel. eff. curve was fit; adds the `curve_fraction_of_cluster`
        column.
 @param full If the more detailed columns should be included.
 @returns JSON array of rows
 */
nlohmann::json buildObsEffRows( const std::vector<RelActCalcAuto::RelActAutoSolution::ObsEff> &obs_effs,
                                const bool multiple_curves, const bool full )
{
  using namespace std;

  json rows = json::array();

  for( RelActCalcAuto::RelActAutoSolution::ObsEff obs_eff : obs_effs )  // a copy, as `show_obs_eff_point` sets its exclusion reason
  {
    // Same criteria as the rel. eff. chart uses to decide which points are trustworthy enough to show.
    if( !RelActCalcAuto::RelActAutoSolution::show_obs_eff_point( obs_eff ) )
      continue;

    // How many statistical sigma the freely-fit amplitude differs from the rel-eff solution amplitude
    json deviation_sigma = nullptr;
    if( obs_eff.fit_clustered_peak_amplitude_uncert > 0.0 )
    {
      const double amplitude_diff = obs_eff.fit_clustered_peak_amplitude - obs_eff.initial_clustered_peak_amplitude;
      deviation_sigma = round_to_sig_figs( amplitude_diff / obs_eff.fit_clustered_peak_amplitude_uncert, 3 );
    }

    // Fraction of the point's (this curve's) peak area from each source; only sources of at least 5%.
    map<string, double> source_contributions;
    double total_amplitude = 0.0;
    for( const PeakDef &peak : obs_eff.fit_peaks )
    {
      if( peak.hasSourceGammaAssigned() && !peak.sourceName().empty() )
      {
        source_contributions[peak.sourceName()] += peak.amplitude();
        total_amplitude += peak.amplitude();
      }
    }

    json sources = json::object();
    for( const auto &source_pair : source_contributions )
    {
      const double fraction = (total_amplitude > 0.0) ? (source_pair.second / total_amplitude) : 0.0;
      if( fraction >= 0.05 )
        sources[source_pair.first] = round_to_decimal_places( fraction, 3 );
    }

    json row = json::array( {
      round_to_decimal_places( obs_eff.energy, 2 ),
      round_to_sig_figs( obs_eff.orig_solution_eff, 3 ),
      round_to_sig_figs( obs_eff.observed_efficiency, 3 ),
      round_to_sig_figs( obs_eff.observed_efficiency_uncert, 2 ),
      deviation_sigma,
      round_to_decimal_places( obs_eff.fraction_roi_counts, 3 ),
      sources
    } );

    // When more than one rel. eff. curve has gammas in this cluster, the split between them is not
    //  resolved by this cluster itself - it is fitted through the attenuation physics / curve shapes,
    //  constrained by the rest of the spectrum.
    if( multiple_curves )
      row.push_back( round_to_decimal_places( obs_eff.curve_model_fraction, 3 ) );

    if( full )
    {
      row.push_back( round_to_decimal_places( obs_eff.neighbor_leak_fraction, 3 ) );
      row.push_back( compact_rate( obs_eff.fit_clustered_peak_amplitude ) );
      row.push_back( compact_rate( obs_eff.fit_clustered_peak_amplitude_uncert ) );
    }

    rows.push_back( std::move( row ) );
  }//for( loop over obs_effs )

  return rows;
}//buildObsEffRows(...)


/** The fitted relative efficiency curve(s): for Physical Model curves the fit shieldings (areal densities
 in g/cm2) and empirical-correction terms, and for other forms the equation with its coefficients.
 */
nlohmann::json buildRelEffCurves( const RelActCalcAuto::RelActAutoSolution &solution )
{
  using namespace std;
  using ShieldInfo = RelActCalcAuto::RelActAutoSolution::PhysicalModelFitInfo::ShieldInfo;

  const auto shield_to_json = []( const ShieldInfo &shield ) -> json {
    json answer;
    if( shield.material )
      answer["material"] = shield.material->name;
    else if( shield.atomic_number.has_value() )
      answer["atomic_number"] = round_to_sig_figs( *shield.atomic_number, 4 );
    if( shield.atomic_number_was_fit && shield.atomic_number_uncert.has_value() )
      answer["atomic_number_uncert"] = round_to_sig_figs( *shield.atomic_number_uncert, 2 );

    answer["areal_density_g_cm2"] = round_to_sig_figs( shield.areal_density / PhysicalUnits::g_per_cm2, 4 );
    if( shield.areal_density_uncert.has_value() )
      answer["areal_density_uncert_g_cm2"] = round_to_sig_figs( *shield.areal_density_uncert / PhysicalUnits::g_per_cm2, 2 );
    answer["areal_density_was_fit"] = shield.areal_density_was_fit;
    if( shield.material && (shield.material->density > 0.0f) )
      answer["thickness_mm"] = round_to_sig_figs( shield.areal_density / shield.material->density / PhysicalUnits::mm, 3 );
    return answer;
  };//shield_to_json

  const vector<RelActCalcAuto::RelEffCurveInput> &curves = solution.m_options.rel_eff_curves;
  const bool multiple_curves = (curves.size() > 1);

  json answer = json::array();
  for( size_t curve_index = 0; curve_index < curves.size(); ++curve_index )
  {
    const RelActCalcAuto::RelEffCurveInput &curve = curves[curve_index];

    json curve_json;
    if( multiple_curves )
    {
      curve_json["index"] = curve_index;
      curve_json["name"] = curve.name;
    }
    curve_json["form"] = RelActCalc::to_str( curve.rel_eff_eqn_type );

    const bool is_physical = (curve.rel_eff_eqn_type == RelActCalc::RelEffEqnForm::FramPhysicalModel);
    if( is_physical
       && (curve_index < solution.m_phys_model_results.size())
       && solution.m_phys_model_results[curve_index].has_value() )
    {
      const RelActCalcAuto::RelActAutoSolution::PhysicalModelFitInfo &info = *solution.m_phys_model_results[curve_index];
      if( info.self_atten.has_value() )
        curve_json["self_attenuation"] = shield_to_json( *info.self_atten );

      if( !info.ext_shields.empty() )
      {
        json ext_shields = json::array();
        for( const ShieldInfo &shield : info.ext_shields )
          ext_shields.push_back( shield_to_json( shield ) );
        curve_json["external_shields"] = std::move( ext_shields );
      }

      // These curves' shieldings also attenuate this curve's gammas; they are given with those curves.
      if( !curve.shielded_by_other_phys_model_curve_shieldings.empty() )
        curve_json["also_shielded_by_curves"] = curve.shielded_by_other_phys_model_curve_shieldings;

      curve_json["correction_function"] = RelActCalc::to_str( info.corr_fcn );
      const bool is_hoerl = (info.corr_fcn == RelActCalc::PhysModelCorrFcn::Hoerl);
      const char * const b_name = is_hoerl ? "hoerl_b" : "correction_a1";
      const char * const c_name = is_hoerl ? "hoerl_c" : "correction_a2";
      if( info.hoerl_b.has_value() )
        curve_json[b_name] = round_to_sig_figs( *info.hoerl_b, 4 );
      if( info.hoerl_b_uncert.has_value() )
        curve_json[string(b_name) + "_uncert"] = round_to_sig_figs( *info.hoerl_b_uncert, 2 );
      if( info.hoerl_c.has_value() )
        curve_json[c_name] = round_to_sig_figs( *info.hoerl_c, 4 );
      if( info.hoerl_c_uncert.has_value() )
        curve_json[string(c_name) + "_uncert"] = round_to_sig_figs( *info.hoerl_c_uncert, 2 );
    }else if( !is_physical )
    {
      curve_json["order"] = curve.rel_eff_eqn_order;
      try
      {
        curve_json["equation"] = solution.rel_eff_txt( false, curve_index );
      }catch( std::exception & )
      {
      }
    }//if( is_physical ) / else

    answer.push_back( std::move( curve_json ) );
  }//for( loop over curves )

  return answer;
}//buildRelEffCurves(...)


}//namespace (anonymous)


// ============================================================================
// Isotopics Discovery and State Management Tools
// ============================================================================

nlohmann::json executeListIsotopicsPresets(
  const nlohmann::json& params,
  InterSpec* interspec
)
{
  using namespace std;

  json result;
  result["presets"] = json::array();

  // Check if there's a current configuration
  try
  {
    RelActCalcAuto::RelActAutoGuiState state = getOrCreateRelActState( interspec, false );

    json current_preset;
    current_preset["name"] = "Current Configuration";
    current_preset["is_current"] = true;

    // Extract metadata from current state
    json metadata = extractStateMetadata( state );

    // Append description to base string if present
    string base_description = "Current isotopics configuration in memory";
    if( metadata.contains("description") && !metadata["description"].get<string>().empty() )
    {
      base_description += ": " + metadata["description"].get<string>();
      metadata.erase("description"); // Remove from metadata since we've merged it
    }
    current_preset["description"] = base_description;

    // Merge remaining metadata fields
    current_preset.update(metadata);

    result["presets"].push_back( current_preset );
  }catch( ... )
  {
    // No current state - that's fine (getOrCreateRelActState throws if create_if_missing=false and no state exists)
  }


  // The presets a lookup by name would load: the user's own, from user library packages, and
  //  InterSpec's own - one per name (a same-named preset that is not used is left out), without
  //  disabled ones or package presets that need a newer InterSpec.
  vector<UserLibrary::Item> preset_items;
  for( const UserLibrary::Item &item : UserLibrary::items( "rel_act_preset" ) )
  {
    if( item.inUse )
      preset_items.push_back( item );
  }

  if( preset_items.empty() )
  {
    result["warning"] = "No isotopics preset files found in data directories";
    return result;
  }

  // Filter out unwanted presets
  const vector<string> exclude_keywords = { "U inside U", "multiple U" };

  for( const UserLibrary::Item &item : preset_items )
  {
    const string filepath = item.found.path;
    const string filename = SpecUtils::filename(filepath);

    // Check if filename contains any exclude keywords (case-insensitive)
    bool should_exclude = false;
    for( const string &keyword : exclude_keywords )
    {
      if( SpecUtils::icontains(filename, keyword) )
      {
        should_exclude = true;
        break;
      }
    }

    if( should_exclude )
      continue;

    json preset;
    // Remove .xml extension from name for cleaner display
    string preset_name = item.names.empty() ? filename : item.names.front();
    if( SpecUtils::iends_with(preset_name, ".xml") )
      preset_name = preset_name.substr(0, preset_name.size() - 4);
    preset["name"] = preset_name;
    preset["is_current"] = false;
    // We wont include the full path to the XML file, as the LLM doesnt need to know that
    //preset["path"] = filepath;

    // Built-in, or added by the user (themselves, or from a package - which is not named here).
    preset["location"] = (item.source.kind == UserLibrary::SourceKind::BuiltIn) ? "built-in" : "user";

    // Try to extract basic info from filename
    if( SpecUtils::icontains(filename, "Pu") )
      preset["material_type"] = "Plutonium";
    else if( SpecUtils::icontains(filename, "U") )
      preset["material_type"] = "Uranium";

    // Try to parse the preset file to extract metadata
    try
    {
      // Parse XML file
      vector<char> xml_data;
      SpecUtils::load_file_data( filepath.c_str(), xml_data );

      rapidxml::xml_document<char> doc;
      const int flags = rapidxml::parse_normalize_whitespace | rapidxml::parse_trim_whitespace;
      doc.parse<flags>( &xml_data[0] );

      const rapidxml::xml_node<char> *base_node = doc.first_node( "RelActCalcAuto" );
      if( base_node )
      {
        // Deserialize as RelActAutoGuiState
        RelActCalcAuto::RelActAutoGuiState file_state;
        file_state.deSerialize( base_node );

        // Extract metadata
        json metadata = extractStateMetadata( file_state );

        // Merge metadata into preset
        preset.update( metadata );
      }
    }
    catch( std::exception &e )
    {
      // Failed to parse - that's okay, just skip the metadata extraction
      preset["parse_warning"] = string("Could not extract metadata: ") + e.what();
    }

    result["presets"].push_back( preset );
  }

  result["count"] = result["presets"].size();
  return result;
}//executeListIsotopicsPresets()


nlohmann::json executeGetIsotopicsConfig(
  const nlohmann::json& params,
  InterSpec* interspec
)
{
  using namespace std;

  try
  {
    RelActCalcAuto::RelActAutoGuiState state = getOrCreateRelActState( interspec, false );

    json result;
    result["has_config"] = true;

    // Use the detailed conversion helper
    json details = stateToJsonDetailed( state );
    result.update( details );

    return result;
  }catch( std::exception &e )
  {
    // No configuration exists
    json result;
    result["has_config"] = false;
    result["message"] = "No isotopics configuration exists";
    return result;
  }
}//executeGetIsotopicsConfig()


nlohmann::json executeResetIsotopicsConfig(
  const nlohmann::json& params,
  InterSpec* interspec
)
{
  if( !interspec )
    throw std::runtime_error( "InterSpec instance required" );

  std::shared_ptr<SpecMeas> spec = interspec->measurment( SpecUtils::SpectrumType::Foreground );
  if( !spec )
    throw std::runtime_error( "No foreground spectrum loaded" );

  // Remove the state for the displayed samples; if they would then inherit the state of other
  //  samples of the file, save a blank state for them instead.
  const std::set<int> &samples = interspec->displayedSamples( SpecUtils::SpectrumType::Foreground );
  spec->setRelActAutoGuiState( samples, nullptr );
  if( spec->toolState( SpecMeas::ToolState::RelActAuto, samples ) )
  {
    try
    {
      const RelActCalcAuto::RelActAutoGuiState blank_state;
      spec->setRelActAutoGuiState( samples, &blank_state );
    }catch( std::exception &e )
    {
      cerr << "Failed to serialize a blank Isotopics state: " << e.what() << endl;
    }
  }//if( the samples would inherit another samples state )
  
  RelActAutoGui *gui = interspec->relActAutoWindow(false);
  if( gui )
  {
    try
    {
      RelActCalcAuto::RelActAutoGuiState empty_state;
      gui->deSerializeWithUndo( empty_state, "Clear 'Isotopics by nuclides' configuration." );
    }catch( std::exception &e )
    {
      cerr << "Failed to deSerialize an empty state to RelActAutoGui!  " << e.what() << endl;
    }
  }

  json result;
  result["success"] = true;
  result["message"] = "Isotopics configuration cleared";

  return result;
}//executeResetIsotopicsConfig()


nlohmann::json executeLoadIsotopicsPreset(
  const nlohmann::json& params,
  InterSpec* interspec
)
{
  using namespace std;

  if( !interspec )
    throw runtime_error( "InterSpec instance required" );

  string preset_name = params.value( "preset", string() );

  if( preset_name.empty() )
    throw runtime_error( "preset parameter is required" );

  json result;

  // Extract just the filename (security: prevent directory traversal)
  preset_name = SpecUtils::filename( preset_name );

  if( preset_name.empty() )
    throw runtime_error( "Invalid preset name" );

  // Add .xml extension if not present
  if( !SpecUtils::iends_with(preset_name, ".xml") )
    preset_name += ".xml";


  // The preset a lookup by this name gets (the user's own, a package's, or InterSpec's own - per the
  //  user library's precedence and the user's choices).
  string preset_path;
  {
    const string stem = preset_name.substr( 0, preset_name.size() - 4 );
    const optional<UserLibrary::Item> item = UserLibrary::resolve( "rel_act_preset", stem );
    if( item )
      preset_path = item->found.path;
  }

  if( preset_path.empty() )
    throw runtime_error( "Could not find preset: " + preset_name );

  // Load and parse the XML file
  vector<char> xml_data;
  SpecUtils::load_file_data( preset_path.c_str(), xml_data );

  if( xml_data.size() < 10 )
    throw runtime_error( "Failed to read preset file: " + preset_path );

  // Parse XML into a new document
  auto xml_doc = make_unique<rapidxml::xml_document<char>>();

  try
  {
    const int flags = rapidxml::parse_normalize_whitespace | rapidxml::parse_trim_whitespace;
    xml_doc->parse<flags>( &(xml_data[0]) );
  }catch( std::exception &e )
  {
    throw runtime_error( "Failed to parse preset XML: " + string(e.what()) );
  }

  const rapidxml::xml_node<char> *base_node = xml_doc->first_node( "RelActCalcAuto" );
  if( !base_node )
    throw runtime_error( "Invalid preset file - missing RelActCalcAuto root node" );

  // Parse the state to provide summary (after we've saved the XML)
  RelActCalcAuto::RelActAutoGuiState state;

  try
  {
    state.deSerialize( base_node );
  }catch( std::exception &e )
  {
    throw runtime_error( "Failed to load preset configuration: " + string(e.what()) );
  }

  // Save XML document to SpecMeas
  shared_ptr<SpecMeas> spec = interspec->measurment( SpecUtils::SpectrumType::Foreground );
  if( !spec )
    throw runtime_error( "No foreground spectrum loaded" );

  spec->setRelActAutoGuiState( interspec->displayedSamples( SpecUtils::SpectrumType::Foreground ), &state );

  RelActAutoGui *gui = interspec->relActAutoWindow(false);
  if( gui )
  {
    try
    {
      gui->deSerializeWithUndo( state, "Load 'Isotopics by nuclides' preset." );
    }catch( std::exception &e )
    {
      cerr << "Failed to de-serialize preset '" << preset_name << "' to the GUI!  error: " << e.what() << endl;
    }
  }//if( gui )

  // Build result with configuration summary
  result["success"] = true;
  result["preset_name"] = SpecUtils::filename(preset_path);
  result["preset_path"] = preset_path;

  // Use summary helper to get configuration info
  //json summary = stateToJsonSummary( state );
  json summary = stateToJsonDetailed( state );
  result["configuration"] = summary;

  return result;
}//executeLoadIsotopicsPreset()


namespace ResultJsonDetail
{
/** Stable result-row membership for the first relative-efficiency curve.

 Pu-242 produced by a correlation is not an optimizer input and therefore has no
 `NuclideRelAct` row.  Append it exactly once so it receives the same structured
 mass-fraction serialization as fitted isotopes. */
std::vector<const SandiaDecay::Nuclide *> isotopicsResultNuclides(
    const std::vector<RelActCalcAuto::NuclideRelAct> &rel_activities,
    const SandiaDecay::Nuclide * const correlation_generated_pu242 )
{
  std::vector<const SandiaDecay::Nuclide *> result;
  result.reserve( rel_activities.size() + (correlation_generated_pu242 ? 1u : 0u) );
  for( const RelActCalcAuto::NuclideRelAct &activity : rel_activities )
  {
    const SandiaDecay::Nuclide * const nuclide = RelActCalcAuto::nuclide(activity.source);
    if( nuclide && (std::find(begin(result),end(result),nuclide) == end(result)) )
      result.push_back(nuclide);
  }
  if( correlation_generated_pu242
      && (std::find(begin(result),end(result),correlation_generated_pu242) == end(result)) )
    result.push_back(correlation_generated_pu242);
  return result;
}


/** Serialize the structured mass-fraction API identically for fitted and correlation-generated rows. */
nlohmann::json massFractionResultToJson(
    const RelActCalcAuto::RelActAutoSolution::MassFractionResult &mass_frac,
    const std::string &nuclide_symbol,
    const bool generated_by_correlation )
{
  using Solution = RelActCalcAuto::RelActAutoSolution;
  json result;
  result["nuclide"] = nuclide_symbol;
  result["generated_by_correlation"] = generated_by_correlation;
  result["mass_fraction"] = mass_frac.fraction;

  const bool gaussian_usable = mass_frac.covariance_one_sigma
    && (mass_frac.covariance_quality == Solution::MassFractionCovarianceQuality::Usable);
  // Keep an unreliable local Gaussian only as an explicitly diagnostic value; it must never be
  // presented to an LLM as the primary symmetric uncertainty.  (When usable, it is the uncertainty.)
  if( gaussian_usable )
    result["mass_fraction_uncert"] = *mass_frac.covariance_one_sigma;
  else if( mass_frac.covariance_one_sigma )
    result["mass_fraction_local_gaussian_one_sigma_diagnostic"]
        = *mass_frac.covariance_one_sigma;

  const char *covariance_quality = "unavailable";
  switch( mass_frac.covariance_quality )
  {
    case Solution::MassFractionCovarianceQuality::Usable:
      covariance_quality = "usable"; break;
    case Solution::MassFractionCovarianceQuality::Unavailable:
      covariance_quality = "unavailable"; break;
    case Solution::MassFractionCovarianceQuality::LocallyUnreliable:
      covariance_quality = "locally_unreliable"; break;
    case Solution::MassFractionCovarianceQuality::SpansFeasibleRange:
      covariance_quality = "spans_feasible_range"; break;
  }
  result["mass_fraction_covariance_quality"] = covariance_quality;
  result["mass_fraction_uncertainty_status"] = mass_frac.diagnostic;

  switch( mass_frac.status )
  {
    case Solution::MassFractionStatus::Complete:
      result["mass_fraction_status"] = "complete"; break;
    case Solution::MassFractionStatus::BoundaryLimited:
      result["mass_fraction_status"] = "boundary_limited"; break;
    case Solution::MassFractionStatus::NonIdentifiable:
      result["mass_fraction_status"] = "non_identifiable"; break;
    case Solution::MassFractionStatus::Failed:
      result["mass_fraction_status"] = "failed"; break;
  }

  result["pu242_correlation_extrapolated"] = mass_frac.pu242_correlation_extrapolated;
  if( mass_frac.uncorrected_fraction )
    result["uncorrected_mass_fraction"] = *mass_frac.uncorrected_fraction;

  if( mass_frac.profile )
  {
    const Solution::MassFractionProfileResult &profile = *mass_frac.profile;
    result["mass_fraction_profile_status"] = Solution::to_str( profile.status );
    result["mass_fraction_profile_reason"]
        = (profile.reason == Solution::MassFractionProfileReason::Forced)
          ? "forced" : "automatic_weak";
    result["mass_fraction_profile_message"] = profile.message;
    result["mass_fraction_profile_num_fits"] = profile.num_fits;
    result["mass_fraction_profile_intervals"] = json::array();

    const auto endpoint_name = []( const Solution::MassFractionProfileEndpointKind kind ){
      return Solution::to_str( kind );
    };
    for( const Solution::MassFractionProfileInterval &interval : profile.intervals )
      result["mass_fraction_profile_intervals"].push_back({
        {"confidence_level", interval.confidence_level},
        {"delta_chi2", interval.delta_chi2},
        {"lower", interval.lower}, {"upper", interval.upper},
        {"lower_endpoint", endpoint_name(interval.lower_kind)},
        {"upper_endpoint", endpoint_name(interval.upper_kind)}
      });
  }

  return result;
}
}//namespace ResultJsonDetail


nlohmann::json executePerformIsotopics(
  const nlohmann::json& params,
  InterSpec* interspec
)
{
  using namespace std;

  if( !interspec )
    throw runtime_error( "InterSpec instance required" );

  // Get current configuration - REQUIRED (throws if not present)
  RelActCalcAuto::RelActAutoGuiState state = getOrCreateRelActState( interspec, false );

  // "compact" gives what is usually needed to judge and report the result; "full" adds per-ROI peaks
  //  and more observed-efficiency detail.
  const string detail = (params.is_object() && params.contains( "detail" ))
                        ? params.at( "detail" ).get<string>() : string( "compact" );
  if( (detail != "compact") && (detail != "full") )
    throw runtime_error( "Invalid detail '" + detail + "': must be \"compact\" or \"full\"." );
  const bool full_detail = (detail == "full");

  json result;

  // Extract options from state
  const RelActCalcAuto::Options &options = state.options;

  // Get foreground spectrum
  shared_ptr<SpecMeas> spec = interspec->measurment( SpecUtils::SpectrumType::Foreground );
  if( !spec )
    throw runtime_error( "No foreground spectrum loaded" );

  shared_ptr<const SpecUtils::Measurement> foreground = interspec->displayedHistogram( SpecUtils::SpectrumType::Foreground );
  if( !foreground )
    throw runtime_error( "No foreground histogram available" );

  // Get background if requested
  shared_ptr<const SpecUtils::Measurement> background;
  if( state.background_subtract )
  {
    background = interspec->displayedHistogram( SpecUtils::SpectrumType::Background );
    // background can be null - solve() will handle it
  }

  // Get detector response function
  shared_ptr<const DetectorPeakResponse> drf = spec->detector();

  // Get peaks
  const std::shared_ptr<PeakModel> peakModel = interspec->peakModel();
  vector<shared_ptr<const PeakDef>> all_peaks;

  if( peakModel )
  {
    shared_ptr<const deque<shared_ptr<const PeakDef>>> peaks = peakModel->peaks();
    if( peaks )
    {
      for( const auto &peak : *peaks )
      {
        if( peak && peak->gausPeak() )  //a region peak has no width
          all_peaks.push_back( peak );
      }
    }
  }

  // Make sure the config actually defines a problem before solving; tools in this file can remove
  //  the last nuclide or clear the energy ranges, and `solve` would otherwise just report a
  //  setup failure with a less actionable message.
  const string why_unusable = options.why_not_usable();
  if( !why_unusable.empty() )
    throw runtime_error( "Cannot run the analysis: " + why_unusable );

  // Execute the solve
  try
  {
    const shared_ptr<const PeakFitDetPrefs> fitPrefs = spec->peakFitDetPrefs();
    // A spectrum's prefs default to an Unknown type, for it to be classified when used.
    const PeakFitUtils::CoarseResolutionType det_type
                          = PeakFitUtils::effective_det_type( fitPrefs, foreground, spec );

    RelActCalcAuto::RelActAutoSolution solution = RelActCalcAuto::solve(
      options,
      foreground,
      background,
      drf,
      all_peaks,
      det_type,
      InterSpecServer::closingFlag(),  // this holds the session, so InterSpec can not close before it is done
      fitPrefs
    );

    // Check if solve was successful
    if( !RelActCalcAuto::RelActAutoSolution::is_usable_status(solution.m_status) )
    {
      result["success"] = false;
      result["status"] = "Failed";
      result["error"] = solution.m_error_message;

      if( !solution.m_warnings.empty() )
        result["warnings"] = solution.m_warnings;

      return result;
    }

    // Build success result
    result["success"] = true;
    const bool usable_with_warnings
        = (solution.m_status == RelActCalcAuto::RelActAutoSolution::Status::UsableWithWarnings);
    result["status"] = usable_with_warnings ? "UsableWithWarnings" : "Success";
    result["usable_with_warnings"] = usable_with_warnings;

    // Quality metrics: the data-only chi2/dof, as the GUI and report show (and the reported
    //  uncertainties are scaled by); `prior_chi2` is what the parameter-prior rows add to the objective.
    json quality;
    quality["chi2"] = round_to_sig_figs( solution.m_chi2_data, 6 );
    quality["dof"] = solution.m_dof_data;
    quality["chi2_per_dof"] = (solution.m_dof_data > 0)
                                ? round_to_sig_figs( solution.m_chi2_data / solution.m_dof_data, 4 )
                                : -1.0;
    if( (solution.m_chi2 - solution.m_chi2_data) > 1.0E-6*solution.m_chi2_data )
      quality["prior_chi2"] = round_to_sig_figs( solution.m_chi2 - solution.m_chi2_data, 3 );
    quality["num_function_eval"] = solution.m_num_function_eval_solution;
    result["quality"] = quality;

    // Extract isotopics results (first rel eff curve)
    if( solution.m_rel_activities.empty() || solution.m_rel_activities[0].empty() )
      throw runtime_error( "No relative activities in solution" );

    const vector<RelActCalcAuto::NuclideRelAct> &rel_acts = solution.m_rel_activities[0];

    // Calculate mass fractions for every fitted isotope and for correlation-generated Pu-242.
    // The latter is not a NuclideRelAct because it was never an optimizer input, but it is a
    // first-class reported quantity with the same structured profile/covariance contract.
    json isotopics = json::array();
    const bool has_pu242_correlation
        = !solution.m_corrected_pu.empty() && solution.m_corrected_pu[0];
    const SandiaDecay::SandiaDecayDataBase * const decay_db
        = has_pu242_correlation ? DecayDataBaseServer::database() : nullptr;
    const SandiaDecay::Nuclide * const generated_pu242
        = decay_db ? decay_db->nuclide("Pu242") : nullptr;
    const vector<const SandiaDecay::Nuclide *> result_nuclides
        = ResultJsonDetail::isotopicsResultNuclides(rel_acts,generated_pu242);

    for( const SandiaDecay::Nuclide * const nuc : result_nuclides )
    {
      if( !nuc )
        continue;

      const auto activity = std::find_if(begin(rel_acts),end(rel_acts),
          [nuc]( const RelActCalcAuto::NuclideRelAct &candidate ) {
            return RelActCalcAuto::nuclide(candidate.source) == nuc;
          } );
      const bool generated_by_correlation
          = (nuc == generated_pu242) && (activity == end(rel_acts));

      json nuc_result;
      try
      {
        const RelActCalcAuto::RelActAutoSolution::MassFractionResult mass_frac
                                            = solution.mass_enrichment_result( nuc, 0 );
        nuc_result = ResultJsonDetail::massFractionResultToJson(
                                         mass_frac,nuc->symbol,generated_by_correlation);
      }catch( exception &e )
      {
        nuc_result["nuclide"] = nuc->symbol;
        nuc_result["generated_by_correlation"] = generated_by_correlation;
        nuc_result["mass_fraction_error"] = e.what();
      }

      // A generated Pu-242 row intentionally has no fitted activity or age.  Fitted rows retain
      // those fields unchanged for schema compatibility.
      if( activity != end(rel_acts) )
      {
        nuc_result["rel_activity"] = activity->rel_activity;
        nuc_result["rel_activity_uncert"] = activity->rel_activity_uncertainty;
        if( activity->age >= 0.0 )
        {
          nuc_result["age_days"] = activity->age / PhysicalUnits::day;
          nuc_result["age_uncert_days"] = activity->age_uncertainty / PhysicalUnits::day;
          nuc_result["age_was_fit"] = activity->age_was_fit;
        }
      }

      isotopics.push_back( nuc_result );
    }

    result["isotopics"] = isotopics;

    // Include Pu242 correction if available
    if( !solution.m_corrected_pu.empty() && solution.m_corrected_pu[0] )
    {
      json pu242_corr;
      const auto &corr_pu = solution.m_corrected_pu[0];

      pu242_corr["pu238"] = corr_pu->pu238_mass_frac;
      pu242_corr["pu239"] = corr_pu->pu239_mass_frac;
      pu242_corr["pu240"] = corr_pu->pu240_mass_frac;
      pu242_corr["pu241"] = corr_pu->pu241_mass_frac;
      pu242_corr["pu242"] = corr_pu->pu242_mass_frac;
      pu242_corr["is_within_validated_range"] = corr_pu->is_within_range;
      pu242_corr["correlation_extrapolated"] = !corr_pu->is_within_range;
      if( !corr_pu->is_within_range )
        pu242_corr["warning"]
            = "Pu-242 correlation extrapolated outside its validated Pu-239 range.";

      result["pu242_corrected"] = pu242_corr;

      if( !solution.m_uncorrected_pu.empty() && solution.m_uncorrected_pu[0] )
      {
        const auto &raw = solution.m_uncorrected_pu[0];
        result["pu242_uncorrected_fit"] = {
          {"pu238", raw->pu238_rel_mass}, {"pu239", raw->pu239_rel_mass},
          {"pu240", raw->pu240_rel_mass}, {"pu241", raw->pu241_rel_mass},
          {"pu_other", raw->other_pu_mass}
        };
      }
    }

    // Warnings
    if( !solution.m_warnings.empty() )
      result["warnings"] = solution.m_warnings;

    // Non-mass-fraction profile-likelihood results (RelativeActivity / ActivityRatio / Age
    // requests); mass-fraction profiles surface per nuclide via `mass_fraction_profile_*`.
    {
      json profile_results = json::array();
      for( const RelActCalcAuto::RelActAutoSolution::ProfileResultEntry &entry
                : solution.m_profile_results )
      {
        using ProfileTarget = RelActCalcAuto::Options::ProfileTarget;
        using Solution = RelActCalcAuto::RelActAutoSolution;
        if( entry.target.kind == ProfileTarget::Kind::MassFraction )
          continue;
        json row;
        row["kind"] = ProfileTarget::to_str( entry.target.kind );
        row["source"] = RelActCalcAuto::to_name( entry.target.source );
        row["rel_eff_curve_index"] = static_cast<int64_t>( entry.target.rel_eff_curve_index );
        if( entry.target.kind == ProfileTarget::Kind::ActivityRatio )
        {
          row["denominator"] = RelActCalcAuto::to_name( entry.target.denominator );
          row["denominator_curve_index"]
              = static_cast<int64_t>( entry.target.denominator_curve_index );
        }
        row["status"] = Solution::to_str( entry.profile.status );
        row["name"] = entry.target.display_name();
        row["num_fits"] = static_cast<int64_t>( entry.profile.num_fits );
        if( !entry.profile.message.empty() )
          row["message"] = entry.profile.message;
        row["intervals"] = json::array();
        for( const Solution::MassFractionProfileInterval &interval : entry.profile.intervals )
          row["intervals"].push_back({
            {"confidence_level", interval.confidence_level},
            {"delta_chi2", interval.delta_chi2},
            {"lower", interval.lower}, {"upper", interval.upper},
            {"lower_endpoint", Solution::to_str(interval.lower_kind)},
            {"upper_endpoint", Solution::to_str(interval.upper_kind)}
          });
        profile_results.push_back( row );
      }//for( solution.m_profile_results )
      if( !profile_results.empty() )
        result["profile_results"] = profile_results;
    }

    result["rel_eff_curves"] = buildRelEffCurves( solution );

    // Add ROI information, with the chi2 of each ROI
    if( !solution.m_fit_peaks_in_spectrums_cal.empty() )
      result["roi_info"] = buildRoiInfo( solution.m_fit_peaks_in_spectrums_cal, solution, full_detail );

    // Add observed efficiency information; one row per point, columns as given.
    const size_t num_obs_eff_curves = solution.m_obs_eff_for_each_curve.size();
    if( num_obs_eff_curves > 0 )
    {
      const bool multiple_curves = (num_obs_eff_curves > 1);
      json obs_eff_obj;
      string note = "The relative efficiency chart's points: freely-fit peak cluster areas compared to the fit"
        " relative efficiency.  deviation_sigma is (free-fit - solution area)/uncertainty, statistical only, so"
        " 4-5 sigma is not alarming; points with fraction_of_roi near 1 matter most.";
      if( full_detail )
        note += "  A neighbor_tail_leak_fraction near 1 means the point mostly reflects peak-shape modeling.";
      if( multiple_curves )
        note += "  rows_by_curve is indexed like rel_eff_curves; curve_fraction_of_cluster is the share of the"
                " cluster given to the curve by the attenuation physics, not resolved by the peak itself, so a"
                " point well below 1 says little about that curve on its own.";
      obs_eff_obj["note"] = note;
      obs_eff_obj["columns"] = obsEffColumns( multiple_curves, full_detail );
      if( !multiple_curves )
      {
        obs_eff_obj["rows"] = buildObsEffRows( solution.m_obs_eff_for_each_curve[0], false, full_detail );
      }else
      {
        json rows_by_curve = json::array();
        for( const vector<RelActCalcAuto::RelActAutoSolution::ObsEff> &obs_effs : solution.m_obs_eff_for_each_curve )
          rows_by_curve.push_back( buildObsEffRows( obs_effs, true, full_detail ) );
        obs_eff_obj["rows_by_curve"] = std::move( rows_by_curve );
      }
      result["observed_efficiencies"] = std::move( obs_eff_obj );
    }//if( num_obs_eff_curves > 0 )

    // Save updated state back to SpecMeas
    saveRelActState( interspec, state );

    // Add HTML report visual for display in LlmInteractionDisplay (not sent to LLM)
    try
    {
      ostringstream html_strm;
      solution.print_html_report( html_strm );
      const string htmlContent = html_strm.str();

      if( !htmlContent.empty() )
      {
        json visuals = json::array();
        json htmlVis;
        htmlVis["type"] = "html";
        htmlVis["title"] = "Isotopics Analysis Report";
        htmlVis["description"] = "Detailed results including relative efficiency curves and peak fits";
        htmlVis["data"] = htmlContent;
        htmlVis["heightPx"] = 500;
        visuals.push_back( std::move( htmlVis ) );
        result["_visuals"] = std::move( visuals );
      }
    }catch( exception &e )
    {
      cerr << "Error creating HTML report visual for isotopics: " << e.what() << endl;
    }

  }catch( exception &e )
  {
    result["success"] = false;
    result["error"] = e.what();
    return result;
  }

  return result;
}//executePerformIsotopics()


namespace
{
  // Helper to get the single relative efficiency curve from the state.
  // Throws if no curves exist or if multiple curves exist.
  RelActCalcAuto::RelEffCurveInput &getSingleCurve( RelActCalcAuto::RelActAutoGuiState &state )
  {
    if( state.options.rel_eff_curves.empty() )
      throw std::runtime_error( "No relative efficiency curves in configuration" );

    if( state.options.rel_eff_curves.size() > 1 )
      throw std::runtime_error( "Editing multi-curve configurations is not supported. "
                               "Current configuration has " + std::to_string( state.options.rel_eff_curves.size() ) + " curves." );

    return state.options.rel_eff_curves[0];
  }//getSingleCurve()


  /** Returns true if `nuc_json[key]` is absent, null, or a blank string - which LLMs commonly send
   for "no value" (and are forced to, by APIs that make every field required).
   */
  bool isUnsetValue( const nlohmann::json &nuc_json, const char * const key )
  {
    const nlohmann::json::const_iterator iter = nuc_json.find( key );
    if( (iter == nuc_json.end()) || iter->is_null() )
      return true;

    if( !iter->is_string() )
      return false;

    std::string val = iter->get<std::string>();
    SpecUtils::trim( val );
    return val.empty();
  }//isUnsetValue(...)


  /** Applies the "age" (or "age_days"), "fit_age", "age_min", and "age_max" fields of `nuc_json` to `nuc`.

   A null or blank "age_min"/"age_max" removes that bound.  Bounds only apply when fitting age, so
   if `nuc` ends up with `fit_age == false`, its bounds are removed (with a note, if bounds were given).

   @returns Whether any age field was given (i.e., the age settings of `nuc` were specified).
   */
  bool applyAgeFieldsFromJson( const nlohmann::json &nuc_json,
                               RelActCalcAuto::NucInputInfo &nuc,
                               std::vector<std::string> &notes )
  {
    using namespace std;

    const string name = nuc.name();
    const bool has_age_str = !isUnsetValue( nuc_json, "age" );
    const bool has_age_days = !isUnsetValue( nuc_json, "age_days" );
    const bool has_age = (has_age_str || has_age_days);
    const bool has_fit_age = !isUnsetValue( nuc_json, "fit_age" );
    const bool has_min = nuc_json.contains( "age_min" );
    const bool has_max = nuc_json.contains( "age_max" );
    const bool min_given = !isUnsetValue( nuc_json, "age_min" );
    const bool max_given = !isUnsetValue( nuc_json, "age_max" );

    // A non-boolean would otherwise give an opaque JSON type error, that doesn't name the field
    const auto fit_age_value = [&]() -> bool {
      const nlohmann::json &val = nuc_json.at( "fit_age" );
      if( !val.is_boolean() )
        throw runtime_error( "Invalid fit_age for '" + name + "': must be true or false (got " + val.dump() + ")." );
      return val.get<bool>();
    };

    if( !RelActCalcAuto::nuclide( nuc.source ) )
    {
      // X-ray and reaction sources have no age; tolerate "unset"-style values for these fields.
      const bool fit_age_true = has_fit_age && fit_age_value();
      if( has_age || fit_age_true || min_given || max_given )
        throw runtime_error( "Cannot set age, fit_age, age_min, or age_max for x-ray or reaction source '"
                             + name + "'" );
      return false;
    }//if( not a nuclide )

    // Converts a duration string, with errors naming the field and nuclide (the conversion's own
    //  messages, e.g. "cant identify label 'dayz' as a unit of time", don't say which input was bad).
    const auto parse_duration = [&name]( const nlohmann::json &val, const char * const field ) -> double {
      const string prefix = "Invalid " + string(field) + " for '" + name + "': ";
      if( !val.is_string() )
        throw runtime_error( prefix + "must be a string with units, e.g. '20 days' or '5 years' (got "
                             + val.dump() + ")." );

      const string str = val.get<string>();
      double duration = 0.0;
      try
      {
        duration = PhysicalUnitsLocalized::stringToTimeDuration( PhysicalUnits::removeThousandsCommas( str ) );
      }catch( const std::exception &e )
      {
        throw runtime_error( prefix + "could not interpret '" + str + "' as a time duration ("
                             + string( e.what() ) + "); use a number with units, e.g. '20 days' or '5 years'." );
      }

      if( duration < 0.0 )
        throw runtime_error( prefix + "must be zero or greater (got '" + str + "')." );
      return duration;
    };

    if( has_age_str )
      nuc.age = parse_duration( nuc_json.at( "age" ), "age" );

    if( has_age_days )
    {
      const nlohmann::json &val = nuc_json.at( "age_days" );
      if( !val.is_number() || !(val.get<double>() >= 0.0) )
        throw runtime_error( "Invalid age_days for '" + name + "': must be a number of days, zero or greater (got "
                             + val.dump() + ")." );

      // `get_isotopics_config` gives both, with "age" rounded
      const double age = val.get<double>() * PhysicalUnits::day;
      if( has_age_str && (fabs(age - nuc.age) > 1.0E-4*max(age, nuc.age)) )
        throw runtime_error( "The age (" + nuc_json.at( "age" ).dump() + ") and age_days (" + val.dump() + ") given for '"
                             + name + "' are not the same; give just one of them." );
      if( !has_age_str )
        nuc.age = age;
    }//if( has_age_days )

    if( has_fit_age )
      nuc.fit_age = fit_age_value();

    if( has_min )
      nuc.fit_age_min = min_given ? optional<double>( parse_duration( nuc_json.at( "age_min" ), "age_min" ) )
                                  : optional<double>();
    if( has_max )
      nuc.fit_age_max = max_given ? optional<double>( parse_duration( nuc_json.at( "age_max" ), "age_max" ) )
                                  : optional<double>();

    if( !nuc.fit_age && (nuc.fit_age_min.has_value() || nuc.fit_age_max.has_value()) )
    {
      if( min_given || max_given )
        notes.push_back( "age_min/age_max for " + name + " were ignored, since fit_age is false." );
      nuc.fit_age_min.reset();
      nuc.fit_age_max.reset();
    }

    return (has_age || has_fit_age || has_min || has_max);
  }//applyAgeFieldsFromJson(...)


  /** When `curve.nucs_of_el_same_age` is true, all nuclides of an element must have identical age
   settings; this makes them so, by copying them from one nuclide of each element to the others.

   The age settings are copied from (in order of preference): a nuclide in `specified` (whose age
   settings were given in this tool call), a nuclide not in `added`, or the first nuclide of the element.
   Throws if nuclides of an element in `specified` were given conflicting settings.

   @returns The names of the nuclides whose age settings were changed.
   */
  std::vector<std::string> syncSameElementAges( RelActCalcAuto::RelEffCurveInput &curve,
                                                const std::set<std::string> &specified,
                                                const std::set<std::string> &added )
  {
    using namespace std;

    vector<string> synced;
    if( !curve.nucs_of_el_same_age )
      return synced;

    const auto same_settings = []( const RelActCalcAuto::NucInputInfo &a, const RelActCalcAuto::NucInputInfo &b ) {
      return (a.age == b.age) && (a.fit_age == b.fit_age)
             && (a.fit_age_min == b.fit_age_min) && (a.fit_age_max == b.fit_age_max);
    };

    // Group the nuclides by element
    map<short, vector<RelActCalcAuto::NucInputInfo *>> by_element;
    for( RelActCalcAuto::NucInputInfo &nuc : curve.nuclides )
    {
      const SandiaDecay::Nuclide * const nuclide = RelActCalcAuto::nuclide( nuc.source );
      if( nuclide )
        by_element[nuclide->atomicNumber].push_back( &nuc );
    }

    for( const auto &z_nucs : by_element )
    {
      const vector<RelActCalcAuto::NucInputInfo *> &nucs = z_nucs.second;

      const RelActCalcAuto::NucInputInfo *src = nullptr;
      for( const RelActCalcAuto::NucInputInfo *nuc : nucs )
      {
        if( !specified.count( nuc->name() ) )
          continue;

        if( !src )
          src = nuc;
        else if( !same_settings( *src, *nuc ) )
          throw runtime_error( "nucs_of_el_same_age is true, so " + src->name() + " and " + nuc->name()
                               + " must have the same age, fit_age, age_min, and age_max - but different"
                               " values were given.  Either give them the same values, or specify them for"
                               " just one nuclide of the element (they are then applied to all of them)." );
      }//for( loop over nuclides of this element )

      for( size_t i = 0; !src && (i < nucs.size()); ++i )
      {
        if( !added.count( nucs[i]->name() ) )
          src = nucs[i];
      }

      if( !src )
        src = nucs.front();

      for( RelActCalcAuto::NucInputInfo *nuc : nucs )
      {
        if( (nuc == src) || same_settings( *src, *nuc ) )
          continue;

        nuc->age = src->age;
        nuc->fit_age = src->fit_age;
        nuc->fit_age_min = src->fit_age_min;
        nuc->fit_age_max = src->fit_age_max;
        synced.push_back( nuc->name() );
      }//for( loop over nuclides of this element )
    }//for( loop over elements )

    return synced;
  }//syncSameElementAges(...)


  // Helper to parse a nuclide/element/reaction from JSON and create a NucInputInfo entry.
  // Handles the "name" field which can be a nuclide symbol (e.g., "Pu239"),
  // an element symbol for x-rays (e.g., "Pu"), or a reaction name (e.g., "Fe(n,n')").
  // `age_specified` is set to whether any age field was given; notes about ignored input are added to `notes`.
  RelActCalcAuto::NucInputInfo parseNuclideFromJson( const nlohmann::json &nuc_json,
                                                     bool &age_specified,
                                                     std::vector<std::string> &notes )
  {
    using namespace std;

    const string source_name = nuc_json.at( "name" ).get<string>();

    // Try to parse as nuclide, element, or reaction
    RelActCalcAuto::SrcVariant source = RelActCalcAuto::source_from_string( source_name );

    if( RelActCalcAuto::is_null( source ) )
      throw runtime_error( "Unknown source '" + source_name + "'. Must be a valid nuclide (e.g., 'Pu239'), "
                          "element for x-rays (e.g., 'Pu'), or reaction (e.g., 'Fe(n,n')')." );

    RelActCalcAuto::NucInputInfo nuc_info;
    nuc_info.source = source;

    // Get the nuclide pointer to check if this is a nuclide vs element/reaction
    const SandiaDecay::Nuclide *nuc = RelActCalcAuto::nuclide( source );
    const SandiaDecay::Element *el = RelActCalcAuto::element( source );
    const ReactionGamma::Reaction *rxn = RelActCalcAuto::reaction( source );

    // Age is only applicable for nuclides; start from the default age, then apply any given fields
    if( nuc )
    {
      nuc_info.age = PeakDef::defaultDecayTime( nuc );
    }
    else if( el || rxn )
    {
      // For elements (x-rays) and reactions, age must be 0 or negative (indicating N/A)
      nuc_info.age = -1.0;
      nuc_info.fit_age = false;
    }

    age_specified = applyAgeFieldsFromJson( nuc_json, nuc_info, notes );

    // Handle activity bounds (applicable to all source types)
    if( nuc_json.contains( "min_rel_act" ) )
      nuc_info.min_rel_act = nuc_json.at( "min_rel_act" ).get<double>();

    if( nuc_json.contains( "max_rel_act" ) )
    {
      nuc_info.max_rel_act = nuc_json.at( "max_rel_act" ).get<double>();
      if( nuc_info.min_rel_act && (*nuc_info.max_rel_act < *nuc_info.min_rel_act) )
        throw runtime_error( "max_rel_act must be >= min_rel_act" );
    }

    return nuc_info;
  }//parseNuclideFromJson()


  /** Sets the continuum from a JSON string: a continuum type name (as `PeakContinuum::offset_type_name`
   gives, or the GUI label key, e.g. "pct-linear", that older versions of this tool reported), or
   "Auto" to have the continuum chosen automatically (starting from the current type). */
  void setContinuumFromJson( RelActCalcAuto::RoiRange &roi, const std::string &continuum_str )
  {
    if( SpecUtils::iequals_ascii( continuum_str, "Auto" ) )
    {
      roi.auto_continuum = true;
      return;
    }

    roi.auto_continuum = false;
    for( int i = 0; i <= static_cast<int>(PeakContinuum::OffsetType::External); ++i )
    {
      const PeakContinuum::OffsetType type = PeakContinuum::OffsetType(i);
      if( continuum_str == PeakContinuum::offset_type_label_tr( type ) )
      {
        roi.continuum_type = type;
        return;
      }
    }//for( loop over continuum types )

    roi.continuum_type = PeakContinuum::str_to_offset_type_str( continuum_str.c_str(), continuum_str.size() );
  }//setContinuumFromJson(...)


  /** Applies the optional ROI fields of `roi_json` (continuum, range type, and edge overrides). */
  void applyOptionalRoiFields( RelActCalcAuto::RoiRange &roi, const nlohmann::json &roi_json )
  {
    if( roi_json.contains( "continuum_type" ) )
      setContinuumFromJson( roi, roi_json.at( "continuum_type" ).get<std::string>() );

    if( roi_json.contains( "range_type" ) )
    {
      const std::string range_str = roi_json.at( "range_type" ).get<std::string>();
      roi.range_limits_type = RelActCalcAuto::RoiRange::range_limits_type_from_str( range_str.c_str() );
    }

    // Peak coverage is given in percent (e.g., 99.9), and stored as the fraction of the peak outside.
    const auto coverage = [&roi_json]( const char *key, std::optional<double> &tail_fraction ){
      if( !roi_json.contains( key ) )
        return;
      if( roi_json.at( key ).is_null() )
      {
        tail_fraction.reset();
        return;
      }
      const double percent = roi_json.at( key ).get<double>();
      if( !(percent > 50.0) || !(percent < 100.0) )
        throw std::runtime_error( std::string(key) + " must be greater than 50 and less than 100 (percent)" );
      tail_fraction = std::round( 1.0E10*(100.0 - percent) ) / 1.0E12; //Same rounding as the GUI, so 99.9 gives exactly 1E-3
    };//coverage

    const auto sideband = [&roi_json]( const char *key, std::optional<double> &value ){
      if( !roi_json.contains( key ) )
        return;
      if( roi_json.at( key ).is_null() )
      {
        value.reset();
        return;
      }
      value = roi_json.at( key ).get<double>();
      if( !(value.value() >= 0.0) || !(value.value() < 100.0) )
        throw std::runtime_error( std::string(key) + " must be between 0 and 100 (FWHM)" );
    };//sideband

    coverage( "lower_edge_peak_coverage_percent", roi.lower_edge.tail_fraction );
    sideband( "lower_edge_sideband_fwhm", roi.lower_edge.sideband_fwhm );
    coverage( "upper_edge_peak_coverage_percent", roi.upper_edge.tail_fraction );
    sideband( "upper_edge_sideband_fwhm", roi.upper_edge.sideband_fwhm );

    // A fixed range is used as given, so has no use for extent settings.
    if( roi.range_limits_type == RelActCalcAuto::RoiRange::RangeLimitsType::Fixed )
    {
      for( const char *key : { "lower_edge_peak_coverage_percent", "lower_edge_sideband_fwhm",
                               "upper_edge_peak_coverage_percent", "upper_edge_sideband_fwhm" } )
      {
        if( roi_json.contains( key ) && !roi_json.at( key ).is_null() )
          throw std::runtime_error( std::string(key) + " only applies to LineAnchored and CanBeBrokenUp ROIs,"
                                    " not Fixed ones" );
      }
      roi.lower_edge = roi.upper_edge = RelActCalcAuto::RoiRange::EdgeOverride{};
    }//if( a fixed range )
  }//applyOptionalRoiFields(...)


  /** Throws if the ROI's energies are inconsistent with its range type. */
  void validateRoiBounds( const RelActCalcAuto::RoiRange &roi )
  {
    // A line-anchored ROI may be a single line (lower == upper)
    const bool single_line_ok = (roi.range_limits_type == RelActCalcAuto::RoiRange::RangeLimitsType::LineAnchored);
    if( (roi.lower_energy > roi.upper_energy) || ((roi.lower_energy == roi.upper_energy) && !single_line_ok) )
      throw std::runtime_error( "lower_energy (" + std::to_string( roi.lower_energy )
                                + ") must be less than upper_energy (" + std::to_string( roi.upper_energy )
                                + "), or equal to it for a LineAnchored ROI" );
  }//validateRoiBounds(...)


  // Helper to parse an ROI from JSON
  RelActCalcAuto::RoiRange parseRoiFromJson( const nlohmann::json &roi_json )
  {
    RelActCalcAuto::RoiRange roi;

    roi.lower_energy = roi_json.at( "lower_energy" ).get<double>();
    roi.upper_energy = roi_json.at( "upper_energy" ).get<double>();
    roi.continuum_type = PeakContinuum::OffsetType::Linear;
    roi.range_limits_type = RelActCalcAuto::RoiRange::RangeLimitsType::Fixed;

    applyOptionalRoiFields( roi, roi_json );
    validateRoiBounds( roi );

    return roi;
  }//parseRoiFromJson()


  // Helper to validate that fixed ROIs do not overlap (ROIs sized from the peak shape are merged if
  //  they overlap, and a fixed ROI takes precedence over them).
  void validateRoisNonOverlapping( const std::vector<RelActCalcAuto::RoiRange> &rois )
  {
    if( rois.size() < 2 )
      return;

    // Create a sorted copy by lower_energy
    std::vector<const RelActCalcAuto::RoiRange *> sorted_rois;
    for( const auto &roi : rois )
    {
      if( roi.range_limits_type == RelActCalcAuto::RoiRange::RangeLimitsType::Fixed )
        sorted_rois.push_back( &roi );
    }

    std::sort( sorted_rois.begin(), sorted_rois.end(),
      []( const RelActCalcAuto::RoiRange *a, const RelActCalcAuto::RoiRange *b ) {
        return a->lower_energy < b->lower_energy;
      });

    for( size_t i = 1; i < sorted_rois.size(); ++i )
    {
      if( sorted_rois[i]->lower_energy < sorted_rois[i-1]->upper_energy )
      {
        throw std::runtime_error( "ROI [" + std::to_string( sorted_rois[i-1]->lower_energy )
                                 + ", " + std::to_string( sorted_rois[i-1]->upper_energy )
                                 + "] overlaps with ROI [" + std::to_string( sorted_rois[i]->lower_energy )
                                 + ", " + std::to_string( sorted_rois[i]->upper_energy ) + "]" );
      }
    }
  }//validateRoisNonOverlapping()


  /** Takes the names in the schema of the tools, as well as those of `RelActCalc::to_str(...)`, which `get_isotopics_config` gives. */
  RelActCalc::RelEffEqnForm parseEqnForm( const std::string &name )
  {
    if( SpecUtils::iequals_ascii( name, "FramPhysicalModel" ) )
      return RelActCalc::RelEffEqnForm::FramPhysicalModel;
    if( SpecUtils::iequals_ascii( name, "FramEmpirical" ) )
      return RelActCalc::RelEffEqnForm::FramEmpirical;

    try
    {
      return RelActCalc::rel_eff_eqn_form_from_str( name.c_str() );
    }catch( std::exception & )
    {
      throw std::runtime_error( "Invalid rel_eff_eqn_type '" + name + "'; must be LnX, LnY, LnXLnY, FramEmpirical, or"
                                " FramPhysicalModel" );
    }
  }//parseEqnForm(...)


  // Helper to parse shielding from JSON
  std::shared_ptr<RelActCalc::PhysicalModelShieldInput> parseShieldingFromJson(
    const nlohmann::json &shield_json )
  {
    auto shield = std::make_shared<RelActCalc::PhysicalModelShieldInput>();

    if( shield_json.contains( "material" ) )
    {
      const std::string mat_name = shield_json.at( "material" ).get<std::string>();
      const std::shared_ptr<const MaterialDB> materialDB = MaterialDB::instance();
      if( !materialDB )
        throw std::runtime_error( "Material database not available" );

      const std::shared_ptr<const Material> mat = materialDB->material( mat_name );
      if( !mat )
        throw std::runtime_error( "Unknown material '" + mat_name + "'" );
      shield->material = mat;
      shield->atomic_number = 0.0; // Must be 0 when material is specified

      // Handle thickness (only valid with material)
      if( shield_json.contains( "thickness" ) )
      {
        const std::string thickness_str = shield_json.at( "thickness" ).get<std::string>();
        const double thickness = PhysicalUnits::stringToDistance( PhysicalUnits::removeThousandsCommas( thickness_str ) );
        shield->areal_density = thickness * mat->density;
      }
      else if( shield_json.contains( "areal_density" ) )
      {
        shield->areal_density = shield_json.at( "areal_density" ).get<double>() * PhysicalUnits::g / PhysicalUnits::cm2;
      }
    }
    else if( shield_json.contains( "atomic_number" ) )
    {
      shield->atomic_number = shield_json.at( "atomic_number" ).get<double>();
      if( shield->atomic_number < 1.0 || shield->atomic_number > 98.0 )
        throw std::runtime_error( "atomic_number must be in range [1, 98]" );

      if( shield_json.contains( "areal_density" ) )
        shield->areal_density = shield_json.at( "areal_density" ).get<double>() * PhysicalUnits::g / PhysicalUnits::cm2;
    }
    else
    {
      throw std::runtime_error( "Shielding must specify either 'material' or 'atomic_number'" );
    }

    if( shield_json.contains( "fit_areal_density" ) )
      shield->fit_areal_density = shield_json.at( "fit_areal_density" ).get<bool>();

    if( shield_json.contains( "fit_atomic_number" ) )
    {
      shield->fit_atomic_number = shield_json.at( "fit_atomic_number" ).get<bool>();
      if( shield->fit_atomic_number && shield->material )
        throw std::runtime_error( "fit_atomic_number cannot be true when a material is specified" );
    }

    return shield;
  }//parseShieldingFromJson()

}//namespace


nlohmann::json executeModifyIsotopicsNuclides(
  const nlohmann::json& params,
  InterSpec* interspec )
{
  using namespace std;
  using json = nlohmann::json;

  if( !interspec )
    throw runtime_error( "InterSpec instance required" );

  // Get or create current state
  RelActCalcAuto::RelActAutoGuiState state = getOrCreateRelActState( interspec, true );

  // If we just created the state, add a default rel eff curve
  if( state.options.rel_eff_curves.empty() )
  {
    RelActCalcAuto::RelEffCurveInput default_curve;
    default_curve.rel_eff_eqn_type = RelActCalc::RelEffEqnForm::LnX;
    default_curve.rel_eff_eqn_order = 3;
    state.options.rel_eff_curves.push_back( default_curve );
  }

  // Get the single curve (throws if multiple)
  RelActCalcAuto::RelEffCurveInput &curve = getSingleCurve( state );

  const string action = params.at( "action" ).get<string>();

  if( !params.contains( "nuclides" ) || !params["nuclides"].is_array() )
    throw runtime_error( "nuclides array parameter is required" );

  const json &nuclides_array = params["nuclides"];

  json result;
  result["modified"] = json::array();

  vector<string> notes;
  set<string> age_specified_nucs, added_nucs;  //For keeping nuclides of an element the same age

  if( action == "add" )
  {
    for( const auto &nuc_json : nuclides_array )
    {
      bool age_specified = false;
      RelActCalcAuto::NucInputInfo nuc_info = parseNuclideFromJson( nuc_json, age_specified, notes );

      // Check if nuclide already exists
      const string nuc_name = nuc_info.name();
      bool found = false;
      for( const auto &existing : curve.nuclides )
      {
        if( existing.name() == nuc_name )
        {
          found = true;
          break;
        }
      }

      if( found )
        throw runtime_error( "Source '" + nuc_name + "' already exists in configuration. Use 'update' action to modify." );

      curve.nuclides.push_back( nuc_info );
      added_nucs.insert( nuc_name );
      if( age_specified )
        age_specified_nucs.insert( nuc_name );
      result["modified"].push_back( nuc_name );
    }
  }
  else if( action == "remove" )
  {
    for( const auto &nuc_json : nuclides_array )
    {
      const string nuc_name = nuc_json.at( "name" ).get<string>();

      auto it = std::find_if( curve.nuclides.begin(), curve.nuclides.end(),
        [&nuc_name]( const RelActCalcAuto::NucInputInfo &n ) {
          return n.name() == nuc_name;
        });

      if( it == curve.nuclides.end() )
        throw runtime_error( "Source '" + nuc_name + "' not found in configuration" );

      curve.nuclides.erase( it );
      result["modified"].push_back( nuc_name );
    }
  }
  else if( action == "update" )
  {
    for( const auto &nuc_json : nuclides_array )
    {
      const string nuc_name = nuc_json.at( "name" ).get<string>();

      auto it = std::find_if( curve.nuclides.begin(), curve.nuclides.end(),
        [&nuc_name]( const RelActCalcAuto::NucInputInfo &n ) {
          return n.name() == nuc_name;
        });

      if( it == curve.nuclides.end() )
      {
        string current;
        for( const RelActCalcAuto::NucInputInfo &n : curve.nuclides )
          current += (current.empty() ? "" : ", ") + n.name();
        throw runtime_error( "Source '" + nuc_name + "' not found in configuration (current sources: "
                             + (current.empty() ? string("none") : current )
                             + "). Use 'add' action to add new sources." );
      }

      // Update only the fields that are specified
      if( applyAgeFieldsFromJson( nuc_json, *it, notes ) )
        age_specified_nucs.insert( nuc_name );

      if( nuc_json.contains( "min_rel_act" ) )
        it->min_rel_act = nuc_json.at( "min_rel_act" ).get<double>();

      if( nuc_json.contains( "max_rel_act" ) )
        it->max_rel_act = nuc_json.at( "max_rel_act" ).get<double>();

      result["modified"].push_back( nuc_name );
    }
  }
  else
  {
    throw runtime_error( "Unknown action '" + action + "'. Valid actions: add, remove, update" );
  }

  // With nucs_of_el_same_age, age settings given for one nuclide apply to all nuclides of its element
  const vector<string> synced = syncSameElementAges( curve, age_specified_nucs, added_nucs );
  if( !synced.empty() )
  {
    string names;
    for( const string &name : synced )
      names += (names.empty() ? "" : ", ") + name;
    notes.push_back( "Since nucs_of_el_same_age is true, the age settings (age, fit_age, age_min, age_max)"
                     " were also applied to: " + names + "." );
    result["age_synced"] = synced;
  }

  // An age can only be fit if some nuclide sharing it has a spectrum that changes with age (the same
  //  rule the Activity/Shielding tool applies); the solver would otherwise turn the fit off itself.
  for( const RelActCalcAuto::NucInputInfo &nuc_info : curve.nuclides )
  {
    const SandiaDecay::Nuclide * const nuc = RelActCalcAuto::nuclide( nuc_info.source );
    if( !nuc || !nuc_info.fit_age || !PeakDef::ageFitNotAllowed( nuc ) )
      continue;

    bool group_ageable = false;
    for( const RelActCalcAuto::NucInputInfo &other : curve.nuclides )
    {
      const SandiaDecay::Nuclide * const other_nuc = RelActCalcAuto::nuclide( other.source );
      group_ageable = (group_ageable || (other_nuc && curve.nucs_of_el_same_age
                                         && (other_nuc->atomicNumber == nuc->atomicNumber)
                                         && !PeakDef::ageFitNotAllowed( other_nuc )));
    }

    if( !group_ageable )
      throw runtime_error( "Age can not be fit for '" + nuc->symbol + "' - its spectrum does not change"
                           " meaningfully with age" + string(curve.nucs_of_el_same_age ? ", nor does that of"
                           " any other nuclide of the element sharing its age." : ".") );
  }//for( const RelActCalcAuto::NucInputInfo &nuc_info : curve.nuclides )

  // Validate constraints after modification
  curve.check_nuclide_constraints();

  // Save state back
  saveRelActState( interspec, state );

  result["success"] = true;
  result["message"] = "Nuclides " + action + " successful";
  if( !notes.empty() )
    result["notes"] = notes;
  result["nuclide_count"] = curve.nuclides.size();

  return result;
}//executeModifyIsotopicsNuclides()


nlohmann::json executeModifyIsotopicsRois(
  const nlohmann::json& params,
  InterSpec* interspec )
{
  using namespace std;
  using json = nlohmann::json;

  if( !interspec )
    throw runtime_error( "InterSpec instance required" );

  RelActCalcAuto::RelActAutoGuiState state = getOrCreateRelActState( interspec, true );

  // If we just created the state, add a default rel eff curve
  if( state.options.rel_eff_curves.empty() )
  {
    RelActCalcAuto::RelEffCurveInput default_curve;
    default_curve.rel_eff_eqn_type = RelActCalc::RelEffEqnForm::LnX;
    default_curve.rel_eff_eqn_order = 3;
    state.options.rel_eff_curves.push_back( default_curve );
  }

  const string action = params.at( "action" ).get<string>();

  json result;
  result["modified"] = json::array();

  if( action == "add" )
  {
    if( !params.contains( "rois" ) || !params["rois"].is_array() )
      throw runtime_error( "rois array parameter is required for add action" );

    for( const auto &roi_json : params["rois"] )
    {
      RelActCalcAuto::RoiRange roi = parseRoiFromJson( roi_json );
      state.options.rois.push_back( roi );

      json roi_result;
      roi_result["lower_energy"] = roi.lower_energy;
      roi_result["upper_energy"] = roi.upper_energy;
      result["modified"].push_back( roi_result );
    }

    // Validate no overlaps
    validateRoisNonOverlapping( state.options.rois );
  }
  else if( action == "remove" )
  {
    if( !params.contains( "rois" ) || !params["rois"].is_array() )
      throw runtime_error( "rois array parameter is required for remove action" );

    for( const auto &roi_json : params["rois"] )
    {
      const double lower = roi_json.at( "lower_energy" ).get<double>();
      const double upper = roi_json.at( "upper_energy" ).get<double>();

      // Find ROI by energy bounds (with small tolerance)
      auto it = std::find_if( state.options.rois.begin(), state.options.rois.end(),
        [lower, upper]( const RelActCalcAuto::RoiRange &roi ) {
          return (fabs( roi.lower_energy - lower ) < 0.1) && (fabs( roi.upper_energy - upper ) < 0.1);
        });

      if( it == state.options.rois.end() )
        throw runtime_error( "ROI [" + to_string( lower ) + ", " + to_string( upper ) + "] not found" );

      json roi_result;
      roi_result["lower_energy"] = it->lower_energy;
      roi_result["upper_energy"] = it->upper_energy;
      result["modified"].push_back( roi_result );

      state.options.rois.erase( it );
    }
  }
  else if( action == "update" )
  {
    if( !params.contains( "rois" ) || !params["rois"].is_array() )
      throw runtime_error( "rois array parameter is required for update action" );

    for( const auto &roi_json : params["rois"] )
    {
      const double lower = roi_json.at( "lower_energy" ).get<double>();
      const double upper = roi_json.at( "upper_energy" ).get<double>();

      auto it = std::find_if( state.options.rois.begin(), state.options.rois.end(),
        [lower, upper]( const RelActCalcAuto::RoiRange &roi ) {
          return (fabs( roi.lower_energy - lower ) < 0.1) && (fabs( roi.upper_energy - upper ) < 0.1);
        });

      if( it == state.options.rois.end() )
        throw runtime_error( "ROI [" + to_string( lower ) + ", " + to_string( upper ) + "] not found" );

      // Update bounds if new values specified
      const bool new_bounds = roi_json.contains( "new_lower_energy" ) && roi_json.contains( "new_upper_energy" );
      if( roi_json.contains( "new_lower_energy" ) )
        it->lower_energy = roi_json.at( "new_lower_energy" ).get<double>();

      if( roi_json.contains( "new_upper_energy" ) )
        it->upper_energy = roi_json.at( "new_upper_energy" ).get<double>();

      const RelActCalcAuto::RoiRange::RangeLimitsType old_type = it->range_limits_type;
      applyOptionalRoiFields( *it, roi_json );

      // A LineAnchored ROI's energies are its lowest and highest lines, which as a range would cut the
      //  peaks of those lines (or be a single point).
      if( (old_type == RelActCalcAuto::RoiRange::RangeLimitsType::LineAnchored)
         && (it->range_limits_type != old_type) && !new_bounds )
        throw runtime_error( "Changing the LineAnchored ROI [" + to_string( lower ) + ", " + to_string( upper )
                             + "] to " + RelActCalcAuto::RoiRange::to_str( it->range_limits_type )
                             + " requires new_lower_energy and new_upper_energy, since its energies are"
                             " lines, not a range (roi_info from the last calculation gives the range it"
                             " was fit over)." );
      validateRoiBounds( *it );

      json roi_result;
      roi_result["lower_energy"] = it->lower_energy;
      roi_result["upper_energy"] = it->upper_energy;
      result["modified"].push_back( roi_result );
    }

    // Validate no overlaps after updates
    validateRoisNonOverlapping( state.options.rois );
  }
  else if( action == "replace_all" )
  {
    if( !params.contains( "rois" ) || !params["rois"].is_array() )
      throw runtime_error( "rois array parameter is required for replace_all action" );

    state.options.rois.clear();

    for( const auto &roi_json : params["rois"] )
    {
      RelActCalcAuto::RoiRange roi = parseRoiFromJson( roi_json );
      state.options.rois.push_back( roi );

      json roi_result;
      roi_result["lower_energy"] = roi.lower_energy;
      roi_result["upper_energy"] = roi.upper_energy;
      result["modified"].push_back( roi_result );
    }

    // Validate no overlaps
    validateRoisNonOverlapping( state.options.rois );
  }
  else
  {
    throw runtime_error( "Unknown action '" + action + "'. Valid actions: add, remove, update, replace_all" );
  }

  // Save state back
  saveRelActState( interspec, state );

  result["success"] = true;
  result["message"] = "ROIs " + action + " successful";
  result["roi_count"] = state.options.rois.size();

  return result;
}//executeModifyIsotopicsRois()


nlohmann::json executeModifyIsotopicsCurveSettings(
  const nlohmann::json& params,
  InterSpec* interspec )
{
  using namespace std;
  using json = nlohmann::json;

  if( !interspec )
    throw runtime_error( "InterSpec instance required" );

  // Get current configuration - REQUIRED (throws if not present)
  RelActCalcAuto::RelActAutoGuiState state = getOrCreateRelActState( interspec, false );

  // Get the single curve (throws if multiple)
  RelActCalcAuto::RelEffCurveInput &curve = getSingleCurve( state );

  json result;
  json changes = json::array();
  const bool was_physical = (curve.rel_eff_eqn_type == RelActCalc::RelEffEqnForm::FramPhysicalModel);

  // Handle rel_eff_eqn_type
  if( params.contains( "rel_eff_eqn_type" ) )
  {
    const string eqn_type_str = params.at( "rel_eff_eqn_type" ).get<string>();
    curve.rel_eff_eqn_type = parseEqnForm( eqn_type_str );
    changes.push_back( "rel_eff_eqn_type=" + eqn_type_str );
  }

  const bool is_physical = (curve.rel_eff_eqn_type == RelActCalc::RelEffEqnForm::FramPhysicalModel);

  // The physical model has no equation order, and the other models no shielding or cascade summing; the calculation refuses
  //  what is left over from before the type was changed.
  if( is_physical )
  {
    curve.rel_eff_eqn_order = 0;
  }else
  {
    if( curve.phys_model_self_atten || !curve.phys_model_external_atten.empty() )
      changes.push_back( "removed the shielding, which is only for FramPhysicalModel" );
    curve.phys_model_self_atten = nullptr;
    curve.phys_model_external_atten.clear();
    curve.cascade_summing = RelActCalcAuto::RelEffCurveInput::CascadeSummingInput{};

    if( was_physical && !params.contains( "rel_eff_eqn_order" ) )
    {
      curve.rel_eff_eqn_order = 3;  //as for a new configuration
      changes.push_back( "rel_eff_eqn_order=3" );
    }
  }//if( is_physical ) / else

  // Handle rel_eff_eqn_order (only for non-physical models)
  if( params.contains( "rel_eff_eqn_order" ) )
  {
    // Same upper limit the XML deserialization enforces; an absurd order costs a huge number of
    //  fit parameters, and makes printing the equation text arbitrarily slow.
    const size_t eqn_order = params.at( "rel_eff_eqn_order" ).get<size_t>();
    if( is_physical && (eqn_order != 0) )
      throw runtime_error( "rel_eff_eqn_order is not applicable for FramPhysicalModel. Use shielding settings instead." );
    if( eqn_order > 12 )
      throw runtime_error( "rel_eff_eqn_order must be 12 or less." );

    curve.rel_eff_eqn_order = eqn_order;
    changes.push_back( "rel_eff_eqn_order=" + to_string( curve.rel_eff_eqn_order ) );
  }

  // Handle nucs_of_el_same_age
  if( params.contains( "nucs_of_el_same_age" ) )
  {
    curve.nucs_of_el_same_age = params.at( "nucs_of_el_same_age" ).get<bool>();
    changes.push_back( string( "nucs_of_el_same_age=" ) + (curve.nucs_of_el_same_age ? "true" : "false") );
  }

  // Physical model specific settings
  if( params.contains( "use_hoerl" ) )
  {
    if( !is_physical )
      throw runtime_error( "use_hoerl is only applicable for FramPhysicalModel equation type" );

    const bool use_hoerl = params.at( "use_hoerl" ).get<bool>();
    curve.phys_model_corr.corr_fcn = use_hoerl ? RelActCalc::PhysModelCorrFcn::Hoerl
                                               : RelActCalc::PhysModelCorrFcn::None;
    changes.push_back( string( "use_hoerl=" ) + (use_hoerl ? "true" : "false") );
  }

  // Handle self_attenuation
  if( params.contains( "self_attenuation" ) )
  {
    if( !is_physical )
      throw runtime_error( "self_attenuation is only applicable for FramPhysicalModel equation type" );

    const json &self_atten_json = params["self_attenuation"];
    if( self_atten_json.is_null() )
    {
      curve.phys_model_self_atten = nullptr;
      changes.push_back( "self_attenuation=null" );
    }
    else
    {
      curve.phys_model_self_atten = parseShieldingFromJson( self_atten_json );
      changes.push_back( "self_attenuation updated" );
    }
  }

  // Handle external_attenuation
  if( params.contains( "external_attenuation" ) )
  {
    if( !is_physical )
      throw runtime_error( "external_attenuation is only applicable for FramPhysicalModel equation type" );

    json ext_atten_json = params["external_attenuation"];
    if( ext_atten_json.is_object() )  // Just one layer
      ext_atten_json = json::array( {ext_atten_json} );

    curve.phys_model_external_atten.clear();

    if( ext_atten_json.is_array() )
    {
      for( const auto &ext_json : ext_atten_json )
      {
        auto ext = parseShieldingFromJson( ext_json );
        curve.phys_model_external_atten.push_back( ext );
      }
      changes.push_back( "external_attenuation=" + to_string( curve.phys_model_external_atten.size() ) + " layers" );
    }
    else if( ext_atten_json.is_null() )
    {
      changes.push_back( "external_attenuation=null" );
    }
    else
    {
      throw runtime_error( "external_attenuation must be an array of shielding layers (got " + ext_atten_json.dump() + ")" );
    }
  }

  // Validate state after modifications
  state.options.check_same_corr_fcn_and_external_shielding_specifications();

  // Save state back
  saveRelActState( interspec, state );

  result["success"] = true;
  result["changes"] = changes;
  result["rel_eff_eqn_type"] = RelActCalc::to_str( curve.rel_eff_eqn_type );

  return result;
}//executeModifyIsotopicsCurveSettings()


nlohmann::json executeModifyIsotopicsOptions(
  const nlohmann::json& params,
  InterSpec* interspec )
{
  using namespace std;
  using json = nlohmann::json;

  if( !interspec )
    throw runtime_error( "InterSpec instance required" );

  // Get current configuration - REQUIRED (throws if not present)
  RelActCalcAuto::RelActAutoGuiState state = getOrCreateRelActState( interspec, false );

  json result;
  json changes = json::array();

  if( params.contains( "energy_cal_type" ) )
  {
    const string type_str = params.at( "energy_cal_type" ).get<string>();
    state.options.energy_cal_type = RelActCalcAuto::energy_cal_fit_type_from_str( type_str.c_str() );
    changes.push_back( string( "energy_cal_type=" ) + RelActCalcAuto::to_str(state.options.energy_cal_type) );
  }

  // Handle fwhm_form - map Polynomial_X to Berstein_X internally
  if( params.contains( "fwhm_form" ) )
  {
    string fwhm_str = params.at( "fwhm_form" ).get<string>();

    // Map Polynomial_X to Berstein_X - the same functional form, in a numerically stable basis
    if( fwhm_str.find( "Polynomial_" ) == 0 )
    {
      fwhm_str = "Berstein_" + fwhm_str.substr( 11 ); // Replace "Polynomial_" with "Berstein_"
    }

    state.options.fwhm_form = RelActCalcAuto::fwhm_form_from_str( fwhm_str.c_str() );
    changes.push_back( string( "fwhm_form=" ) + RelActCalcAuto::to_str( state.options.fwhm_form ) );
  }

  // Handle fwhm_estimation_method
  if( params.contains( "fwhm_estimation_method" ) )
  {
    const string method_str = params.at( "fwhm_estimation_method" ).get<string>();
    state.options.fwhm_estimation_method = RelActCalcAuto::fwhm_estimation_method_from_str( method_str.c_str() );
    changes.push_back( "fwhm_estimation_method=" + method_str );
  }

  // Handle skew_type
  if( params.contains( "skew_type" ) )
  {
    const string skew_str = params.at( "skew_type" ).get<string>();
    changes.push_back( "skew_type=" + skew_str );

    // An explicitly chosen skew type replaces using the one from the peak-fit preferences, which
    //  would otherwise override it.
    if( state.options.skew_from_peak_fit_prefs )
      changes.push_back( "no longer using the skew from the peak-fit preferences" );
    state.options.set_skew_type( PeakDef::skew_from_string( skew_str.c_str() ) );
  }

  // Handle background_subtract
  if( params.contains( "background_subtract" ) )
  {
    const bool bg_sub = params.at( "background_subtract" ).get<bool>();

    // Validate that a background spectrum is loaded if enabling
    if( bg_sub )
    {
      shared_ptr<const SpecMeas> bgMeas = interspec->measurment( SpecUtils::SpectrumType::Background );
      shared_ptr<const SpecUtils::Measurement> bgSpec = interspec->displayedHistogram( SpecUtils::SpectrumType::Background );
      if( !bgMeas || !bgSpec || bgSpec->num_gamma_channels() < 16 )
        throw runtime_error( "background_subtract=true requires a background spectrum to be loaded" );
    }

    state.background_subtract = bg_sub;
    changes.push_back( string( "background_subtract=" ) + (bg_sub ? "true" : "false") );
  }

  // Handle note
  if( params.contains( "note" ) )
  {
    state.note = params.at( "note" ).get<string>();
    changes.push_back( "note updated" );
  }

  // Handle description
  if( params.contains( "description" ) )
  {
    state.description = params.at( "description" ).get<string>();
    changes.push_back( "description updated" );
  }

  // Handle show_ref_lines
  if( params.contains( "show_ref_lines" ) )
  {
    state.show_ref_lines = params.at( "show_ref_lines" ).get<bool>();
    changes.push_back( string( "show_ref_lines=" ) + (state.show_ref_lines ? "true" : "false") );
  }

  // Handle additional_br_uncert
  if( params.contains( "additional_br_uncert" ) )
  {
    const double br_uncert = params.at( "additional_br_uncert" ).get<double>();
    if( !((br_uncert >= 0.0) && (br_uncert <= 1.0)) )
      throw runtime_error( "additional_br_uncert must be a fraction from 0 to 1 (e.g., 0.05 for 5%)." );

    state.options.additional_br_uncert = br_uncert;
    changes.push_back( "additional_br_uncert=" + to_string( state.options.additional_br_uncert ) );
  }

  // Save state back
  saveRelActState( interspec, state );

  result["success"] = true;
  result["changes"] = changes;

  return result;
}//executeModifyIsotopicsOptions()


nlohmann::json executeModifyIsotopicsConstraints(
  const nlohmann::json& params,
  InterSpec* interspec )
{
  using namespace std;
  using json = nlohmann::json;

  if( !interspec )
    throw runtime_error( "InterSpec instance required" );

  // Get current configuration - REQUIRED (throws if not present)
  RelActCalcAuto::RelActAutoGuiState state = getOrCreateRelActState( interspec, false );

  // Get the single curve (throws if multiple)
  RelActCalcAuto::RelEffCurveInput &curve = getSingleCurve( state );

  const string action = params.at( "action" ).get<string>();
  const string constraint_type = params.at( "constraint_type" ).get<string>();

  json result;
  result["modified"] = json::array();

  const SandiaDecay::SandiaDecayDataBase *db = DecayDataBaseServer::database();
  if( !db )
    throw runtime_error( "Decay database not available" );

  if( constraint_type == "activity_ratio" )
  {
    if( action == "add" )
    {
      if( !params.contains( "constraints" ) || !params["constraints"].is_array() )
        throw runtime_error( "constraints array parameter is required" );

      for( const auto &con_json : params["constraints"] )
      {
        const string constrained_name = con_json.at( "nuclide" ).get<string>();
        const string controlling_name = con_json.at( "relative_to" ).get<string>();
        const double ratio = con_json.at( "ratio" ).get<double>();

        RelActCalcAuto::SrcVariant constrained_src = RelActCalcAuto::source_from_string( constrained_name );
        RelActCalcAuto::SrcVariant controlling_src = RelActCalcAuto::source_from_string( controlling_name );

        if( RelActCalcAuto::is_null( constrained_src ) )
          throw runtime_error( "Unknown source: " + constrained_name );
        if( RelActCalcAuto::is_null( controlling_src ) )
          throw runtime_error( "Unknown source: " + controlling_name );

        // Check that nuclide doesn't already have a constraint
        for( const auto &existing : curve.act_ratio_constraints )
        {
          if( RelActCalcAuto::to_name( existing.constrained_source ) == constrained_name )
            throw runtime_error( "Source '" + constrained_name + "' already has an activity ratio constraint. Use 'update' to modify." );
        }

        RelActCalcAuto::RelEffCurveInput::ActRatioConstraint constraint;
        constraint.constrained_source = constrained_src;
        constraint.controlling_source = controlling_src;
        constraint.constrained_to_controlled_activity_ratio = ratio;

        curve.act_ratio_constraints.push_back( constraint );
        result["modified"].push_back( constrained_name );
      }
    }
    else if( action == "remove" )
    {
      if( !params.contains( "constraints" ) || !params["constraints"].is_array() )
        throw runtime_error( "constraints array parameter is required" );

      for( const auto &con_json : params["constraints"] )
      {
        const string constrained_name = con_json.at( "nuclide" ).get<string>();

        auto it = std::find_if( curve.act_ratio_constraints.begin(), curve.act_ratio_constraints.end(),
          [&constrained_name]( const RelActCalcAuto::RelEffCurveInput::ActRatioConstraint &c ) {
            return RelActCalcAuto::to_name( c.constrained_source ) == constrained_name;
          });

        if( it == curve.act_ratio_constraints.end() )
          throw runtime_error( "No activity ratio constraint found for '" + constrained_name + "'" );

        curve.act_ratio_constraints.erase( it );
        result["modified"].push_back( constrained_name );
      }
    }
    else if( action == "update" )
    {
      if( !params.contains( "constraints" ) || !params["constraints"].is_array() )
        throw runtime_error( "constraints array parameter is required" );

      for( const auto &con_json : params["constraints"] )
      {
        const string constrained_name = con_json.at( "nuclide" ).get<string>();

        auto it = std::find_if( curve.act_ratio_constraints.begin(), curve.act_ratio_constraints.end(),
          [&constrained_name]( const RelActCalcAuto::RelEffCurveInput::ActRatioConstraint &c ) {
            return RelActCalcAuto::to_name( c.constrained_source ) == constrained_name;
          });

        if( it == curve.act_ratio_constraints.end() )
          throw runtime_error( "No activity ratio constraint found for '" + constrained_name + "'" );

        if( con_json.contains( "relative_to" ) )
        {
          const string controlling_name = con_json.at( "relative_to" ).get<string>();
          RelActCalcAuto::SrcVariant controlling_src = RelActCalcAuto::source_from_string( controlling_name );
          if( RelActCalcAuto::is_null( controlling_src ) )
            throw runtime_error( "Unknown source: " + controlling_name );
          it->controlling_source = controlling_src;
        }

        if( con_json.contains( "ratio" ) )
          it->constrained_to_controlled_activity_ratio = con_json.at( "ratio" ).get<double>();

        result["modified"].push_back( constrained_name );
      }
    }
    else if( action == "clear_all" )
    {
      const size_t count = curve.act_ratio_constraints.size();
      curve.act_ratio_constraints.clear();
      result["cleared"] = count;
    }
    else
    {
      throw runtime_error( "Unknown action '" + action + "'. Valid actions: add, remove, update, clear_all" );
    }
  }
  else if( constraint_type == "mass_fraction" )
  {
    if( action == "add" )
    {
      if( !params.contains( "constraints" ) || !params["constraints"].is_array() )
        throw runtime_error( "constraints array parameter is required" );

      for( const auto &con_json : params["constraints"] )
      {
        const string nuc_name = con_json.at( "nuclide" ).get<string>();
        const double lower = con_json.value( "lower_fraction", 0.0 );
        const double upper = con_json.at( "upper_fraction" ).get<double>();

        const SandiaDecay::Nuclide *nuc = db->nuclide( nuc_name );
        if( !nuc )
          throw runtime_error( "Mass fraction constraints only apply to nuclides, not '" + nuc_name + "'" );

        // Check for existing constraint
        for( const auto &existing : curve.mass_fraction_constraints )
        {
          if( existing.nuclide && existing.nuclide->symbol == nuc_name )
            throw runtime_error( "Nuclide '" + nuc_name + "' already has a mass fraction constraint. Use 'update' to modify." );
        }

        RelActCalcAuto::RelEffCurveInput::MassFractionConstraint constraint;
        constraint.nuclide = nuc;
        constraint.lower_mass_fraction = lower;
        constraint.upper_mass_fraction = upper;

        curve.mass_fraction_constraints.push_back( constraint );
        result["modified"].push_back( nuc_name );
      }
    }
    else if( action == "remove" )
    {
      if( !params.contains( "constraints" ) || !params["constraints"].is_array() )
        throw runtime_error( "constraints array parameter is required" );

      for( const auto &con_json : params["constraints"] )
      {
        const string nuc_name = con_json.at( "nuclide" ).get<string>();

        auto it = std::find_if( curve.mass_fraction_constraints.begin(), curve.mass_fraction_constraints.end(),
          [&nuc_name]( const RelActCalcAuto::RelEffCurveInput::MassFractionConstraint &c ) {
            return c.nuclide && c.nuclide->symbol == nuc_name;
          });

        if( it == curve.mass_fraction_constraints.end() )
          throw runtime_error( "No mass fraction constraint found for '" + nuc_name + "'" );

        curve.mass_fraction_constraints.erase( it );
        result["modified"].push_back( nuc_name );
      }
    }
    else if( action == "update" )
    {
      if( !params.contains( "constraints" ) || !params["constraints"].is_array() )
        throw runtime_error( "constraints array parameter is required" );

      for( const auto &con_json : params["constraints"] )
      {
        const string nuc_name = con_json.at( "nuclide" ).get<string>();

        auto it = std::find_if( curve.mass_fraction_constraints.begin(), curve.mass_fraction_constraints.end(),
          [&nuc_name]( const RelActCalcAuto::RelEffCurveInput::MassFractionConstraint &c ) {
            return c.nuclide && c.nuclide->symbol == nuc_name;
          });

        if( it == curve.mass_fraction_constraints.end() )
          throw runtime_error( "No mass fraction constraint found for '" + nuc_name + "'" );

        if( con_json.contains( "lower_fraction" ) )
          it->lower_mass_fraction = con_json.at( "lower_fraction" ).get<double>();

        if( con_json.contains( "upper_fraction" ) )
          it->upper_mass_fraction = con_json.at( "upper_fraction" ).get<double>();

        result["modified"].push_back( nuc_name );
      }
    }
    else if( action == "clear_all" )
    {
      const size_t count = curve.mass_fraction_constraints.size();
      curve.mass_fraction_constraints.clear();
      result["cleared"] = count;
    }
    else
    {
      throw runtime_error( "Unknown action '" + action + "'. Valid actions: add, remove, update, clear_all" );
    }
  }
  else
  {
    throw runtime_error( "Unknown constraint_type '" + constraint_type + "'. Valid types: activity_ratio, mass_fraction" );
  }

  // Validate constraints after modification
  curve.check_nuclide_constraints();

  // Save state back
  saveRelActState( interspec, state );

  result["success"] = true;
  result["message"] = constraint_type + " constraints " + action + " successful";

  return result;
}//executeModifyIsotopicsConstraints()


nlohmann::json executeGetIsotopicsConfigSchema(
  const nlohmann::json& params,
  InterSpec* interspec )
{
  using namespace std;
  using json = nlohmann::json;

  json result;

  // ============================================================================
  // Configuration Structure Overview
  // ============================================================================
  result["structure"] = json::object();
  result["structure"]["description"] = "Isotopics configuration has these main sections: "
    "1) 'rel_eff_curve' - relative efficiency curve settings (equation type, shielding for physical model), "
    "2) 'nuclides' - list of nuclides/sources to analyze with ages and constraints, "
    "3) 'rois' - energy regions of interest to fit, "
    "4) Global options (fwhm_form, skew_type, energy_cal_type, etc.). "
    "Use get_isotopics_config to see the current configuration structure.";

  // ============================================================================
  // Relative Efficiency Curve Settings
  // ============================================================================
  result["rel_eff_curve"] = json::object();
  result["rel_eff_curve"]["description"] = "Settings for the relative efficiency curve. "
    "For non-physical models (LnX, LnY, LnXLnY), use rel_eff_eqn_order to set polynomial order. "
    "For FramPhysicalModel, use self_attenuation/external_attenuation for shielding and use_hoerl option.";

  result["rel_eff_curve"]["fields"] = json::object();
  result["rel_eff_curve"]["fields"]["rel_eff_eqn_type"] = "The relative efficiency equation form. "
    "Non-physical models (LnX, LnY, LnXLnY) fit a polynomial; FramPhysicalModel uses physics-based attenuation.";
  result["rel_eff_curve"]["fields"]["rel_eff_eqn_order"] = "Polynomial order for non-physical models (typically 2-6). "
    "Higher orders allow more flexibility but may overfit. Ignored for FramPhysicalModel.";
  result["rel_eff_curve"]["fields"]["nucs_of_el_same_age"] = "If true, nuclides of the same element are constrained to have the same age.";
  result["rel_eff_curve"]["fields"]["use_hoerl"] = "(FramPhysicalModel only) Whether to use Hoerl form for the relative efficiency equation.";
  result["rel_eff_curve"]["fields"]["self_attenuation"] = "(FramPhysicalModel only) Self-attenuation of the source material. "
    "Specify material+thickness or atomic_number+areal_density.";
  result["rel_eff_curve"]["fields"]["external_attenuation"] = "(FramPhysicalModel only) Array of external shielding layers between source and detector.";

  // Rel eff equation types
  result["rel_eff_eqn_types"] = json::array();
  result["rel_eff_eqn_types"].push_back( {{"value", "LnX"}, {"description", "Log of energy polynomial - efficiency = exp(sum of a_i * ln(E)^i)"}} );
  result["rel_eff_eqn_types"].push_back( {{"value", "LnY"}, {"description", "Log of efficiency polynomial - ln(efficiency) = sum of a_i * E^i"}} );
  result["rel_eff_eqn_types"].push_back( {{"value", "LnXLnY"}, {"description", "Log-log polynomial - ln(efficiency) = sum of a_i * ln(E)^i. Common for HPGe."}} );
  result["rel_eff_eqn_types"].push_back( {{"value", "FramPhysicalModel"}, {"description", "Physical model using self-attenuation and external shielding. "
    "Requires shielding parameters. Use when source material attenuation is significant."}} );

  // ============================================================================
  // Nuclide/Source Fields
  // ============================================================================
  result["nuclides"] = json::object();
  result["nuclides"]["description"] = "Array of sources (nuclides, x-ray elements, or reactions) to include in the analysis. "
    "Each source contributes gamma lines that are fit within the ROIs.";

  result["nuclides"]["fields"] = json::object();
  result["nuclides"]["fields"]["name"] = "Source identifier. Can be: "
    "nuclide symbol (e.g., 'Pu239', 'U235', 'Am241'), "
    "element for x-rays (e.g., 'Pu', 'U'), or "
    "reaction (e.g., 'Fe(n,n')', 'H(n,n')').";
  result["nuclides"]["fields"]["age"] = "(Nuclides only) Time since chemical purification, with units (e.g., '5 years', '20 days', '1826.25 days'). "
    "Affects relative intensities of gamma lines from decay chain. Not applicable for x-rays or reactions.";
  result["nuclides"]["fields"]["age_days"] = "(Nuclides only) Alternative to 'age' - numeric age in days.";
  result["nuclides"]["fields"]["fit_age"] = "(Nuclides only) If true, age will be fitted during analysis within age_min/age_max bounds.";
  result["nuclides"]["fields"]["age_min"] = "(Nuclides only) Optional minimum age bound for fitting (with units), when fit_age is true.";
  result["nuclides"]["fields"]["age_max"] = "(Nuclides only) Optional maximum age bound for fitting (with units), when fit_age is true.";
  result["nuclides"]["fields"]["min_rel_act"] = "Minimum relative activity constraint for fitting.";
  result["nuclides"]["fields"]["max_rel_act"] = "Maximum relative activity constraint for fitting.";

  // ============================================================================
  // ROI (Region of Interest) Fields
  // ============================================================================
  result["rois"] = json::object();
  result["rois"]["description"] = "Array of energy regions to fit. Each ROI defines an energy range containing peaks to be analyzed. "
    "Fixed ROIs must not overlap each other; ROIs sized from the peak shape that overlap are merged. Peaks within a ROI are fit simultaneously.";

  result["rois"]["fields"] = json::object();
  result["rois"]["fields"]["lower_energy"] = "Lower energy bound of the ROI in keV.";
  result["rois"]["fields"]["upper_energy"] = "Upper energy bound of the ROI in keV. Must be > lower_energy (or equal to it, for a single-line LineAnchored ROI).";
  result["rois"]["fields"]["continuum_type"] = "Type of continuum (background) model for this ROI.";
  result["rois"]["fields"]["range_type"] = "How the ROI bounds behave during fitting.";
  result["rois"]["fields"]["lower_edge_peak_coverage_percent"] = "Optional, non-Fixed ROIs: extend below the lowest line until this percent (more than 50, less than 100) of its peak is covered (default depends on the detector: 99.9, or 98 for CZT).";
  result["rois"]["fields"]["lower_edge_sideband_fwhm"] = "Optional, non-Fixed ROIs: extra continuum below the coverage limit, in FWHM (default depends on the detector: 1 for HPGe, 0.5 for NaI, LaBr and CZT).";
  result["rois"]["fields"]["upper_edge_peak_coverage_percent"] = "Optional, non-Fixed ROIs: extend above the highest line until this percent (more than 50, less than 100) of its peak is covered (default 99.9).";
  result["rois"]["fields"]["upper_edge_sideband_fwhm"] = "Optional, non-Fixed ROIs: extra continuum above the coverage limit, in FWHM (default depends on the detector: 1 for HPGe, 0.5 for NaI, LaBr and CZT).";

  // Continuum types
  result["continuum_types"] = json::array();
  result["continuum_types"].push_back( {{"value", "Auto"}, {"description", "Chosen automatically after an initial fit, from how well each candidate continuum describes the data (starting from Linear, or the ROI's current type)"}} );
  result["continuum_types"].push_back( {{"value", "Linear"}, {"description", "Linear continuum - 2 parameters"}} );
  result["continuum_types"].push_back( {{"value", "Quadratic"}, {"description", "Quadratic continuum - 3 parameters"}} );
  result["continuum_types"].push_back( {{"value", "Cubic"}, {"description", "Cubic continuum - 4 parameters"}} );
  result["continuum_types"].push_back( {{"value", "FlatStep"}, {"description", "Flat step continuum - accounts for Compton edge"}} );
  result["continuum_types"].push_back( {{"value", "LinearStep"}, {"description", "Linear step continuum"}} );
  result["continuum_types"].push_back( {{"value", "BiLinearStep"}, {"description", "Bi-linear step continuum"}} );
  result["continuum_types"].push_back( {{"value", "FlatStepCDF"}, {"description", "Flat continuum with a step proportional to the cumulative peak area (a physically motivated step, e.g. for large peaks)"}} );
  result["continuum_types"].push_back( {{"value", "LinearStepCDF"}, {"description", "Linear continuum with a peak-area-proportional step"}} );
  result["continuum_types"].push_back( {{"value", "BiLinearStepCDF"}, {"description", "Bi-linear continuum (different slopes either side of the peaks) with a peak-area-proportional step"}} );

  // ROI range types
  result["range_types"] = json::array();
  result["range_types"].push_back( {{"value", "Fixed"}, {"description", "ROI bounds are fixed at specified energies"}} );
  result["range_types"].push_back( {{"value", "LineAnchored"}, {"description", "lower_energy/upper_energy are the energies of the lowest and highest gamma lines to include (equal for a single line); the ROI extends past them based on the detector's peak width and shape, so it adapts to any detector resolution.  Preferred for new ROIs."}} );
  result["range_types"].push_back( {{"value", "CanBeBrokenUp"}, {"description", "ROI can be split into multiple regions, based on gamma lines of source and FWHM of detector, if needed"}} );

  // ============================================================================
  // Global Options
  // ============================================================================
  result["global_options"] = json::object();
  result["global_options"]["description"] = "Settings that apply to the entire analysis.";

  result["global_options"]["fields"] = json::object();
  result["global_options"]["fields"]["energy_cal_type"] = "Energy calibration fitting mode during analysis (NoFit, LinearFit, NonLinearFit). NonLinearFit is default and recommended.";
  result["global_options"]["fields"]["fwhm_form"] = "Functional form for peak FWHM vs energy.";
  result["global_options"]["fields"]["fwhm_estimation_method"] = "How initial FWHM parameters are determined.";
  result["global_options"]["fields"]["skew_type"] = "Peak shape skew model (asymmetry).";
  result["global_options"]["fields"]["additional_br_uncert"] = "Additional fractional uncertainty added to branching ratios (e.g., 0.05 for 5%).";
  result["global_options"]["fields"]["background_subtract"] = "If true, subtract background spectrum before analysis. Requires background to be loaded.";
  result["global_options"]["fields"]["show_ref_lines"] = "If true, show reference lines in the display.";
  result["global_options"]["fields"]["note"] = "User notes for this configuration.";
  result["global_options"]["fields"]["description"] = "Description of this configuration.";

  // FWHM forms
  result["fwhm_forms"] = json::array();
  result["fwhm_forms"].push_back( {{"value", "Gadras"}, {"description", "GADRAS functional form: sqrt(a + b*E + c/E)"}} );
  result["fwhm_forms"].push_back( {{"value", "SqrtEnergyPlusInverse"}, {"description", "sqrt(a + b*E + c/E) - similar to Gadras"}} );
  result["fwhm_forms"].push_back( {{"value", "ConstantPlusSqrtEnergy"}, {"description", "a + b*sqrt(E)"}} );
  for( int num_coefs = 2; num_coefs <= 6; ++num_coefs )
  {
    const string terms = (num_coefs == 2) ? string("A0 + A1*E") : ("A0 + A1*E + ... + A" + std::to_string(num_coefs - 1) + "*E^" + std::to_string(num_coefs - 1));
    result["fwhm_forms"].push_back( {{"value", "Berstein_" + std::to_string(num_coefs)},
      {"description", "sqrt(" + terms + "), in a numerically stable basis; 'Polynomial_" + std::to_string(num_coefs) + "' is accepted as the same form"}} );
  }
  result["fwhm_forms"].push_back( {{"value", "NoisePlusCurvedPower"}, {"description", "sqrt(noise^2 + (A*E^s(E))^2), monotonic in energy"}} );

  // FWHM estimation methods
  result["fwhm_estimation_methods"] = json::array();
  result["fwhm_estimation_methods"].push_back( {{"value", "StartFromDetEffOrPeaksInSpectrum"},
    {"description", "Use detector efficiency FWHM if available, otherwise estimate from peaks in spectrum, then refine during fit"}} );
  result["fwhm_estimation_methods"].push_back( {{"value", "StartFromPeaksInSpectrum"},
    {"description", "Estimate FWHM from peaks in spectrum, then refine during fit"}} );
  result["fwhm_estimation_methods"].push_back( {{"value", "StartFromDetectorEfficiency"},
    {"description", "Start from detector efficiency FWHM, then refine during fit"}} );
  result["fwhm_estimation_methods"].push_back( {{"value", "FixedToDetectorEfficiency"},
    {"description", "Use detector efficiency FWHM and keep fixed (do not fit)"}} );

  // Skew types
  result["skew_types"] = json::array();
  result["skew_types"].push_back( {{"value", "NoSkew"}, {"description", "Pure Gaussian peaks (symmetric)"}} );
  result["skew_types"].push_back( {{"value", "Bortel"}, {"description", "Bortel skew model - low-energy tail"}} );
  result["skew_types"].push_back( {{"value", "GaussExp"}, {"description", "Gaussian-Exponential hybrid - exponential tail on low side"}} );
  result["skew_types"].push_back( {{"value", "CrystalBall"}, {"description", "Crystal Ball function - power-law tail"}} );
  result["skew_types"].push_back( {{"value", "ExpGaussExp"}, {"description", "Exponential-Gaussian-Exponential - tails on both sides"}} );
  result["skew_types"].push_back( {{"value", "DoubleSidedCrystalBall"}, {"description", "Double-sided Crystal Ball - power-law tails on both sides"}} );

  // ============================================================================
  // Constraint Fields
  // ============================================================================
  result["constraints"] = json::object();
  result["constraints"]["description"] = "Activity ratio and mass fraction constraints between nuclides.";

  result["constraints"]["activity_ratio"] = json::object();
  result["constraints"]["activity_ratio"]["description"] = "Constrain activity ratio between two nuclides (e.g., Pu240/Pu239 = 0.06).";
  result["constraints"]["activity_ratio"]["fields"] = json::object();
  result["constraints"]["activity_ratio"]["fields"]["nuclide"] = "The constrained nuclide (e.g., 'Pu240').";
  result["constraints"]["activity_ratio"]["fields"]["relative_to"] = "The reference nuclide (e.g., 'Pu239').";
  result["constraints"]["activity_ratio"]["fields"]["ratio"] = "Activity ratio: constrained_activity / reference_activity.";

  result["constraints"]["mass_fraction"] = json::object();
  result["constraints"]["mass_fraction"]["description"] = "Constrain mass fraction of a nuclide within its element (e.g., U235 is 3-20% of total uranium).";
  result["constraints"]["mass_fraction"]["fields"] = json::object();
  result["constraints"]["mass_fraction"]["fields"]["nuclide"] = "The nuclide to constrain (e.g., 'U235').";
  result["constraints"]["mass_fraction"]["fields"]["lower_fraction"] = "Minimum mass fraction (0-1).";
  result["constraints"]["mass_fraction"]["fields"]["upper_fraction"] = "Maximum mass fraction (0-1).";

  // ============================================================================
  // Shielding Fields (for FramPhysicalModel)
  // ============================================================================
  result["shielding"] = json::object();
  result["shielding"]["description"] = "Shielding parameters for FramPhysicalModel. Can specify either material+thickness or atomic_number+areal_density.";

  result["shielding"]["fields"] = json::object();
  result["shielding"]["fields"]["material"] = "Material name from the materials database (e.g., 'Iron', 'Lead', 'plutonium_dioxide'). "
    "Use get_materials tool to list available materials.";
  result["shielding"]["fields"]["atomic_number"] = "Effective atomic number (1-98). Use instead of material for generic shielding. Cannot be used with 'material'.";
  result["shielding"]["fields"]["areal_density"] = "Areal density in g/cm2. This is mass per unit area = density * thickness.";
  result["shielding"]["fields"]["thickness"] = "Thickness with units (e.g., '1 cm', '2.54 mm'). Only valid when 'material' is specified. "
    "Internally converted to areal_density using material density.";
  result["shielding"]["fields"]["fit_areal_density"] = "If true, areal density will be fitted during analysis.";
  result["shielding"]["fields"]["fit_atomic_number"] = "If true, atomic number will be fitted. Only valid with 'atomic_number', not 'material'. "
    "Usually not recommended - prefer fitting areal_density instead.";

  result["success"] = true;  // consistent with the other isotopics tools' result envelope

  return result;
}//executeGetIsotopicsConfigSchema()


}//namespace IsotopicsTool
}//namespace LlmTools

#endif //USE_LLM_INTERFACE
