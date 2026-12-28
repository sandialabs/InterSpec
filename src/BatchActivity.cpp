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
#include <set>
#include <memory>
#include <string>
#include <vector>
#include <fstream>
#include <iostream>
#include <exception>

#include "rapidxml/rapidxml.hpp"


#include "external_libs/SpecUtils/3rdparty/inja/inja.hpp"

#include "SpecUtils/DateTime.h"
#include "SpecUtils/Filesystem.h"
#include "SpecUtils/StringAlgo.h"
#include "SpecUtils/RapidXmlUtils.hpp"

#include "SandiaDecay/SandiaDecay.h"

#include "InterSpec/PeakDef.h"
#include "InterSpec/AppUtils.h"
#include "InterSpec/SpecMeas.h"
#include "InterSpec/BatchPeak.h"
#include "InterSpec/DrfSelect.h"
#include "InterSpec/InterSpec.h"
#include "InterSpec/PeakModel.h"
#include "InterSpec/MaterialDB.h"
#include "InterSpec/BatchInfoLog.h"
#include "InterSpec/InterSpecApp.h"
#include "InterSpec/BatchActivity.h"
#include "InterSpec/BatchSampleSelect.h"
#include "InterSpec/PhysicalUnits.h"
#include "InterSpec/UserPreferences.h"
#include "InterSpec/DecayDataBaseServer.h"
#include "InterSpec/DetectorPeakResponse.h"
#include "InterSpec/GammaInteractionCalc.h"
#include "InterSpec/ShieldingSourceDisplay.h"


using namespace std;

namespace
{
/** Returns the thickness of a shielding along the line from the source to the detector.

 This is the usual 1-D through-the-center approximation the detection-limit tools use; for
 volumetric (self-attenuating or trace) sources it is only approximate.

 Returns zero for generic (atomic-number/areal-density) shieldings, which are handled separately.
 */
double shield_thickness_towards_detector( const ShieldingSourceFitCalc::ShieldingInfo &shield,
                                          const GammaInteractionCalc::GeometryType geometry )
{
  if( shield.m_isGenericMaterial )
    return 0.0;

  switch( geometry )
  {
    case GammaInteractionCalc::GeometryType::Spherical:
      return shield.m_dimensions[0];  // Thickness

    case GammaInteractionCalc::GeometryType::CylinderEndOn:
      return shield.m_dimensions[1];  // Length

    case GammaInteractionCalc::GeometryType::CylinderSideOn:
      return shield.m_dimensions[0];  // Radius

    case GammaInteractionCalc::GeometryType::Rectangular:
      return shield.m_dimensions[2];  // Depth

    case GammaInteractionCalc::GeometryType::NumGeometryType:
      break;
  }//switch( geometry )

  return 0.0;
}//double shield_thickness_towards_detector(...)


/** Returns the total thickness of the shieldings along the line from the source to the detector.

 Only needed to tell the deconvolution-style limit how much of the source-to-detector distance is
 shielding rather than air; the attenuation itself comes from the fitted model.
 */
double total_shield_thickness( const ShieldingSourceFitCalc::ModelFitResults &fit_results )
{
  double total_thickness = 0.0;

  for( const ShieldingSourceFitCalc::ShieldingInfo &shield : fit_results.final_shieldings )
  {
    if( !shield.m_isGenericMaterial && shield.m_material )
      total_thickness += shield_thickness_towards_detector( shield, fit_results.geometry );
  }

  return total_thickness;
}//double total_shield_thickness(...)
}//namespace


namespace BatchActivity
{

/** Converts the counts-based detection limits of exemplar peaks that could not be fit, into
 activities.

 The counts-to-activity conversion comes from evaluating the fitted shielding/source model at each
 peaks energy - the same forward model that produced the fit - so interference between sources,
 volumetric source geometry, and decay during the measurement are all accounted for.
 \sa ShieldingSourceFitCalc::compute_supplemental_peak_info

 Peaks whose nuclide was not one of the fitted sources keep their counts-based limit, and get a
 `NotFitPeakMda::no_activity_reason` explaining why no activity limit is given.

 @param mdas The limits to fill out.
 @param synthetic_peak_for_mda The peak that was put into the fit to stand in for each entry of
        `mdas`; parallel to `mdas`, and null where none was.
 */
void add_activity_info_to_not_fit_mdas( vector<BatchPeak::NotFitPeakMda> &mdas,
                          const vector<shared_ptr<const PeakDef>> &synthetic_peak_for_mda,
                          const ShieldingSourceFitCalc::ModelFitResults &fit_results,
                          const shared_ptr<const DetectorPeakResponse> &drf,
                          const shared_ptr<const SpecUtils::Measurement> &foreground,
                          const BatchActivityFitOptions &options,
                          vector<string> &warnings )
{
  if( mdas.empty() || !drf || !drf->isValid() || !foreground )
    return;

  assert( synthetic_peak_for_mda.size() == mdas.size() );
  if( synthetic_peak_for_mda.size() != mdas.size() )
    return;

  const bool fixed_geom = drf->isFixedGeometry();
  const double live_time = foreground->live_time();
  const double distance = fixed_geom ? 0.0 : fit_results.distance;
  const string act_postfix = DetectorPeakResponse::det_eff_geom_type_postfix( drf->geometryType() );
  const bool want_decon = (options.not_fit_peak_mda == BatchPeak::NotFitPeakMdaMethod::CurrieAndDecon);
  const double shield_thickness = total_shield_thickness( fit_results );

  for( size_t mda_index = 0; mda_index < mdas.size(); ++mda_index )
  {
    BatchPeak::NotFitPeakMda &mda = mdas[mda_index];

    mda.use_bq = options.use_bq;
    mda.activity_postfix = act_postfix;
    mda.live_time = live_time;

    if( !mda.currie.computed || !mda.exemplar_peak )
    {
      mda.no_activity_reason = "the counts-based detection limit could not be computed";
      continue;
    }

    const PeakDef &peak = *mda.exemplar_peak;
    const SandiaDecay::Nuclide * const nuclide = peak.parentNuclide();

    const auto no_activity = [&mda]( const string &reason ){
      mda.no_activity_reason = reason;
      mda.activity_summary = "No activity limit computed: " + reason + ".";
      BatchPeak::update_description( mda );
    };//no_activity lambda

    if( !nuclide )
    {
      no_activity( "peak has no source nuclide assigned" );
      continue;
    }

    // The model evaluation for the peak that stood in for this one in the fit.
    const shared_ptr<const PeakDef> &synthetic_peak = synthetic_peak_for_mda[mda_index];
    const ShieldingSourceFitCalc::SupplementalPeakInfo *supp = nullptr;
    for( const ShieldingSourceFitCalc::SupplementalPeakInfo &info : fit_results.supplemental_peak_info )
    {
      if( synthetic_peak && (info.peak == synthetic_peak) )
      {
        supp = &info;
        break;
      }
    }//for( loop over supplemental peak info )

    if( !supp )
    {
      no_activity( "the fitted model was not evaluated for this peak" );
      continue;
    }

    if( !supp->model_evaluated )
    {
      no_activity( supp->not_evaluated_reason.empty()
                  ? string("the fitted model could not be evaluated for this peak")
                  : supp->not_evaluated_reason );
      continue;
    }

    mda.nuclide = nuclide;
    mda.shield_transmission = supp->shield_transmission;
    mda.air_transmission = supp->air_transmission;
    mda.det_efficiency = supp->det_efficiency;
    mda.gammas_per_bq = supp->counts_per_bq;

    if( (mda.gammas_per_bq <= 0.0) || IsNan(mda.gammas_per_bq) || IsInf(mda.gammas_per_bq) )
    {
      no_activity( "the number of counts expected per unit activity worked out to be zero or"
                   " invalid" );
      continue;
    }

    mda.has_activity = true;

    const DetectionLimitCalc::CurrieMdaResult &res = mda.currie.result;
    const bool use_curie = !options.use_bq;
    const auto act_str = [use_curie,&act_postfix]( const double counts, const double per_bq ) -> string {
      return PhysicalUnits::printToBestActivityUnits( counts/per_bq, 4, use_curie ) + act_postfix;
    };

    switch( mda.currie.result_type )
    {
      case DetectionLimitCalc::PeakCurrieCheck::ResultType::NotDetected:
        // With an empty region the upper limit is zero and means nothing; quote only the MDA
        if( mda.currie.region_is_empty )
          mda.activity_summary = "The minimum detectable activity (MDA) is "
                             + act_str(res.detection_limit, mda.gammas_per_bq) + ".";
        else
          mda.activity_summary = "This corresponds to an activity less than "
                             + act_str(res.upper_limit, mda.gammas_per_bq)
                             + ", with a minimum detectable activity (MDA) of "
                             + act_str(res.detection_limit, mda.gammas_per_bq) + ".";
        break;

      case DetectionLimitCalc::PeakCurrieCheck::ResultType::Detected:
        // Being above the decision threshold does not stop the lower limit falling below zero.
        //
        // The activity quoted is the ISO 11929-1:2019 best estimate (Formula 44), not the primary
        //  result the detection decision was made on; see `CurrieMdaResult::best_estimate`.  It is
        //  named as such rather than said to "correspond to" the counts, because the sentence is
        //  rendered right after `PeakCurrieCheck::result_summary`, which quotes the primary result -
        //  the two are different quantities and a reader given both unlabelled cannot reconcile
        //  them (they differ by ~7% at the decision threshold, and more at low counts).
        mda.activity_summary = "The ISO 11929 best estimate of the activity is "
                           + act_str(res.best_estimate, mda.gammas_per_bq)
                           + ((res.lower_limit > 0.0f)
                                ? (" (between " + act_str(res.lower_limit, mda.gammas_per_bq)
                                    + " and " + act_str(res.upper_limit, mda.gammas_per_bq) + ")")
                                : (" (less than " + act_str(res.upper_limit, mda.gammas_per_bq) + ")"))
                           + ".";
        break;

      case DetectionLimitCalc::PeakCurrieCheck::ResultType::Deficit:
        mda.activity_summary = "The minimum detectable activity (MDA) is "
                           + act_str(res.detection_limit, mda.gammas_per_bq) + ".";
        break;

      case DetectionLimitCalc::PeakCurrieCheck::ResultType::Error:
        break;
    }//switch( mda.currie.result_type )

    if( supp->is_volumetric_source )
      mda.caveats += string(mda.caveats.empty() ? "" : "  ")
                     + "Note: " + nuclide->symbol + " is a volumetric source, so the attenuation and"
                       " efficiency used for this limit are averaged over the source, rather than a"
                       " single line of sight.";

    BatchPeak::update_description( mda );

    if( !want_decon )
      continue;

    // The deconvolution-style limit; for activity/shielding fits we limit the activity directly,
    //  rather than the peak counts, so that the shielding and detector response are folded in.
    // Leave `decon_attempted` false so `add_counts_decon_limits(...)` still gives this peak the
    //  counts-based limit - that path builds its own peak widths from the exemplar peaks, so it
    //  does not need the detector response to have resolution information.
    if( !drf->hasResolutionInfo() )
      continue;

    const double energy = peak.hasSourceGammaAssigned() ? peak.gammaParticleEnergy() : peak.mean();
    const double fwhm = DetectionLimitCalc::peak_width_for_currie_check( peak );
    const bool attenuate_air = (fit_results.options.attenuate_for_air && !fixed_geom
                                && (distance > shield_thickness));

    DetectionLimitCalc::DeconRoiInfo roi;
    roi.roi_start = res.input.roi_lower_energy;
    roi.roi_end = res.input.roi_upper_energy;
    roi.continuum_type = PeakContinuum::OffsetType::Linear;
    roi.cont_norm_method = DetectionLimitCalc::DeconContinuumNorm::Floating;
    const size_t num_side_channels = std::max( size_t(1), options.mda_num_side_channels );
    roi.num_lower_side_channels = num_side_channels;
    roi.num_upper_side_channels = num_side_channels;

    DetectionLimitCalc::DeconRoiInfo::PeakInfo peak_info;
    peak_info.energy = static_cast<float>( energy );
    peak_info.fwhm = static_cast<float>( fwhm );
    // Per `DeconRoiInfo::PeakInfo`, air attenuation and detector efficiency are applied by the
    //  calculation itself (DetectionLimitCalc's decon_trial_peak), so divide out exactly what it
    //  will multiply back in - not the fit's own efficiency and air factors, which come from the
    //  fit's model at the true, offset-aware distance, and need not match a plain on-axis
    //  `efficiency(energy, distance)`.  The decon peak then IS the fit's forward model.
    double decon_eff = 0.0, decon_air = 1.0;
    try
    {
      decon_eff = fixed_geom ? drf->farFieldIntrinsicEfficiency( static_cast<float>(energy) )
                             : drf->efficiency( static_cast<float>(energy), distance );
      if( attenuate_air )
        decon_air = std::exp( -GammaInteractionCalc::transmission_coefficient_air( energy,
                                                                  distance - shield_thickness ) );
    }catch( std::exception & )
    {
      continue;
    }
    const double air_and_eff = decon_air * decon_eff;
    if( !(air_and_eff > 0.0) || !std::isfinite(air_and_eff) )
      continue;
    peak_info.counts_per_bq_into_4pi = mda.gammas_per_bq / air_and_eff;
    roi.peak_infos.push_back( peak_info );

    DetectionLimitCalc::DeconComputeInput decon_input;
    decon_input.distance = distance;
    decon_input.activity = 0.0;
    decon_input.include_air_attenuation = attenuate_air;
    decon_input.shielding_thickness = attenuate_air ? shield_thickness : 0.0;
    decon_input.drf = drf;
    decon_input.measurement = foreground;
    decon_input.roi_info.push_back( roi );

    BatchPeak::compute_decon_limit( mda, decon_input, mda.gammas_per_bq, false,
                                    options.mda_confidence_level, !options.use_bq );

    if( !mda.decon_computed && !mda.decon_error.empty() )
      warnings.push_back( "Deconvolution-style detection limit failed for the "
                          + SpecUtils::printCompact(peak.mean(),5) + " keV peak: " + mda.decon_error );
  }//for( size_t mda_index = 0; mda_index < mdas.size(); ++mda_index )
}//void add_activity_info_to_not_fit_mdas(...)


const char *BatchActivityFitResult::to_str( const BatchActivityFitResult::ResultCode code )
{
  switch( code )
  {
    case ResultCode::CouldntInitializeStaticResources:     return "CouldntInitializeStaticResources";
    case ResultCode::NoExemplar:                           return "NoExemplar";
    case ResultCode::CouldntOpenExemplar:                  return "CouldntOpenExemplar";
    case ResultCode::ErrorPickingSpectrumFromExemplar:     return "ErrorPickingSpectrumFromExemplar";
    case ResultCode::CouldntOpenInputFile:                 return "CouldntOpenInputFile";
    case ResultCode::CouldntOpenBackgroundFile:            return "CouldntOpenBackgroundFile";
    case ResultCode::NoInputSrcShieldModel:                return "NoInputSrcShieldModel";
    case ResultCode::ForegroundSampleNumberUnderSpecified: return "ForegroundSampleNumberUnderSpecified";
    case ResultCode::BackgroundSampleNumberUnderSpecified: return "BackgroundSampleNumberUnderSpecified";
    case ResultCode::InvalidLiveTimeForHardBackSub:        return "InvalidLiveTimeForHardBackSub";
    case ResultCode::SpecifiedDistanceWithFixedGeomDet:    return "SpecifiedDistanceWithFixedGeomDet";
    case ResultCode::ErrorWithHardBackgroundSubtract:      return "ErrorWithHardBackgroundSubtract";
    case ResultCode::ErrorApplyingExemplarEneCalToFore:    return "ErrorApplyingExemplarEneCalToFore";
    case ResultCode::ForegroundPeakFitFailed:              return "ForegroundPeakFitFailed";
    case ResultCode::BackgroundPeakFitFailed:              return "BackgroundPeakFitFailed";
    case ResultCode::NoExistingBackgroundPeaks:            return "NoExistingBackgroundPeaks";
    case ResultCode::NoFitForegroundPeaks:                 return "NoFitForegroundPeaks";
    case ResultCode::NoDetEffFnct:                         return "NoDetEffFnct";
    case ResultCode::InvalidDistance:                      return "InvalidDistance";
    case ResultCode::InvalidGeometry:                      return "InvalidGeometry";
    case ResultCode::InvalidFitOptions:                    return "InvalidFitOptions";
    case ResultCode::ExemplarUsedBackSubButNoBackground:   return "ExemplarUsedBackSubButNoBackground";
    case ResultCode::NoShieldingsNode:                     return "NoShieldingsNode";
    case ResultCode::ErrorParsingShielding:                return "ErrorParsingShielding";
    case ResultCode::MissingNuclidesNode:                  return "MissingNuclidesNode";
    case ResultCode::InvalidNuclideNode:                   return "InvalidNuclideNode";
    case ResultCode::NoSourceNuclides:                     return "NoSourceNuclides";
    case ResultCode::FitNotSuccessful:                     return "FitNotSuccessful";
    case ResultCode::DidNotFitAllSources:                  return "DidNotFitAllSources";
    case ResultCode::FitThrewException:                    return "FitThrewException";
    case ResultCode::UnknownStatus:                        return "UnknownStatus";
    case ResultCode::Success:                              return "Success";
  }//switch( code )
  
  return "InvalidResultCode";
}//const char *BatchActivityFitResult::to_str( const ResultCode code )
  
/** Loads the detector for #init_drf_from_name; the only detector in a file is returned whatever its name is. */
static shared_ptr<DetectorPeakResponse> load_drf( const std::string &drf_file, const std::string &drf_name,
                                                  std::vector<std::string> *notes )
{
  vector<string> problems;  //why a file that is a DRF can not be used
    
  //  Check if we are over-riding the DRF to use
  if( !drf_file.empty() )
  {
    // If user specified a directory, assume its a GADRAS DRF
    if( SpecUtils::is_directory(drf_file) )
    {
      try
      {
        auto drf = make_shared<DetectorPeakResponse>();
        vector<string> dat_notes;
        drf->fromGadrasDirectory( drf_file, false, &dat_notes );
        if( notes )
          notes->insert( end(*notes), begin(dat_notes), end(dat_notes) );
        for( size_t i = 0; !notes && (i < dat_notes.size()); ++i )
          cerr << "Warning, from '" << drf_file << "': " << dat_notes[i] << endl;
        
        string name = SpecUtils::filename( drf_file );
        string full_path = drf_file;
        if( name.empty() && SpecUtils::make_canonical_path( full_path ) )  //ex. "detectors/HPGe 40%/", or "."
          name = SpecUtils::filename( full_path );
        if( !name.empty() )
          drf->setName( name );
        
        return drf;
      }catch( std::exception &e )
      {
        throw runtime_error( "Directory '" + drf_file + "' wasnt a GADRAS DRF: " + string(e.what()) );
      }
    }//if( SpecUtils::is_directory(drf_file) )
    
    
    // Try a URI file
    if( SpecUtils::is_file(drf_file) && (SpecUtils::file_size(drf_file) < 64*1024) )
    {
      try
      {
        std::vector<char> data;
        SpecUtils::load_file_data( drf_file.c_str(), data );
        string url_query( begin(data), end(data) );
        SpecUtils::trim( url_query );
        auto drf = DetectorPeakResponse::parseFromAppUrl( url_query, notes );
        if( drf )
          return drf;
      }catch( std::exception &e )
      {
        // Was not a file with URI as its contents
      }
    }else
    {
      try
      {
        string url_query = drf_file;
        SpecUtils::trim( url_query );
        auto drf = DetectorPeakResponse::parseFromAppUrl( url_query, notes );
        if( drf )
          return drf;
      }catch( std::exception &e )
      {
        // Was not a URI
      }
    }//if( was a small file ) / else


    // Try a stand-alone `<DetectorPeakResponse>` XML file (e.g. exported from InterSpec, or a
    //  MakeDrf result).  Not size-gated, unlike the URI path above, so large XML DRFs load here.
    //  The `first_node` check rules out non-DRF files, so this wont mis-claim a CSV/ECC/etc.
    try
    {
      vector<char> data;
      SpecUtils::load_file_data( drf_file.c_str(), data );
      if( !data.empty() )
      {
        rapidxml::xml_document<char> doc;
        doc.parse<rapidxml::parse_trim_whitespace>( &data[0] );
        const rapidxml::xml_node<char> *root = doc.first_node( "DetectorPeakResponse" );
        if( root )
        {
          auto drf = make_shared<DetectorPeakResponse>();
          try
          {
            drf->fromXml( root );
            return drf;
          }catch( std::exception &e )
          {
            problems.push_back( e.what() );
          }
        }
      }//if( !data.empty() )
    }catch( std::exception & )
    {
      // Was not a stand-alone `<DetectorPeakResponse>` XML file
    }


    // Try a CSV/TSV file that may have multiple DRF in it
#ifdef _WIN32
    fstream input( SpecUtils::convert_from_utf8_to_utf16( drf_file ).c_str(), ios::binary | ios::in );
#else
    fstream input( drf_file.c_str(), ios::binary | ios::in );
#endif
    if( !input )
      throw runtime_error( "Couldnt open DRF file '" + drf_file + "'." );
      
      
    vector<shared_ptr<DetectorPeakResponse>> drfs;
    try
    {
      vector<string> credits, table_notes;
        
      // This should also cover files that could be parsed by
      //  `DetectorPeakResponse::parseSingleCsvLineRelEffDrf(string &)`
        
      DetectorPeakResponse::parseMultipleRelEffDrfCsv( input, credits, drfs, &table_notes );
      if( drfs.empty() )
        problems.insert( end(problems), begin(table_notes), end(table_notes) );
      else if( notes )
        notes->insert( end(*notes), begin(table_notes), end(table_notes) );
      
      for( size_t i = 0; !notes && !drfs.empty() && (i < table_notes.size()); ++i )
        cerr << "Warning, from '" << drf_file << "': " << table_notes[i] << endl;
    }catch(...)
    {
    }//try / catch for parseMultipleRelEffDrfCsv
      
      
    if( drfs.size() == 1 )
    {
      return drfs[0];
    }else if( drfs.size() > 1 )
    {
      string names;
      for( size_t i = 0; i < drfs.size(); ++i )
      {
        names += string(names.empty() ? "" : ", ") + "'" + drfs[i]->name() + "'";
        if( !drf_name.empty() && (drfs[i]->name() == drf_name) )
          return drfs[i];  // TODO: check if multiple DRFs with same name
      }
        
      if( drf_name.empty() )
        throw runtime_error( "No DRF name specified; possible DRFs in '" + drf_file
                              + "', are: " + names );
      
      // No detector has the name, but it may be the description of one
      shared_ptr<DetectorPeakResponse> described;
      for( const shared_ptr<DetectorPeakResponse> &drf : drfs )
      {
        if( drf->description() != drf_name )
          continue;
        
        if( described )
          throw runtime_error( "More than one DRF in '" + drf_file + "' has the description '" + drf_name
                              + "'; please give its name instead.  Possible DRFs are: " + names );
        described = drf;
      }//for( loop over DRFs )
      
      if( !described )
        throw runtime_error( "There is no DRF named '" + drf_name + "' in '" + drf_file
                              + "'; possible DRFs are: " + names );
      
      return described;
    }//if( drfs.size() == 1 ) / else
    
    
    // Try a Rel Eff CSV file
    try
    {
      input.clear();
      input.seekg( 0, ios::beg );
      
      vector<string> csv_notes;  //already printed to stderr
      auto det = DrfSelect::parseInterSpecRelEffCsvFile( drf_file, &csv_notes );
      if( det && notes )
        notes->insert( end(*notes), begin(csv_notes), end(csv_notes) );
      if( det )
        return det;
      problems.insert( end(problems), begin(csv_notes), end(csv_notes) );
    }catch( std::exception &e )
    {
      
    }//try catch
    
    
    // Try a ECC file
    try
    {
      input.clear();
      input.seekg( 0, ios::beg );

      const DetectorPeakResponse::EccParseResult answer = DetectorPeakResponse::parseEccFile( input );
      if( answer.drf )
        return answer.drf;
    }catch( std::exception & )
    {
      // Not a .ECC file
    }

    // Try an ANGLE .outx file
    try
    {
      input.clear();
      input.seekg( 0, ios::beg );

      shared_ptr<DetectorPeakResponse> outx_det = DetectorPeakResponse::parseAngleOutxFile( input );
      if( outx_det )
        return outx_det;
    }catch( std::exception & )
    {
      // Not an .outx file
    }
  }else if( !drf_name.empty() )  //if( !drf_file.empty() )
  {
    // TODO: Look for previous DRFs in the DB, that the user has used
    return DrfSelect::detectorByName( drf_name );  //throws if not found, or if ambiguous
  }//if( !drf_file.empty() ) / else if( !drf_name.empty() )


  // Try to open as a spectrum file, and see if there is a detector saved with it.
  //  (untested as of 20250527)
  {//begin try to open as spectrum file
    SpecMeas spec;
    const bool sucess = spec.load_file( drf_file, SpecUtils::ParserType::Auto, drf_file );
    if( sucess && spec.detector() )
      return spec.detector();
  }//end try to open as spectrum file

  
  throw runtime_error( "Could not load specified detector efficiency function."
                        + (drf_file.empty() ? string("") : " Filename='" + drf_file + "'.")
                        + (drf_name.empty() ? string("") : " Name='" + drf_name + "'.")
                        + (problems.empty() ? string("") : "  " + problems.front()) );
  
  return nullptr;
}//shared_ptr<DetectorPeakResponse> load_drf( const std::string &drf_file, const std::string &drf_name )


shared_ptr<DetectorPeakResponse> init_drf_from_name( std::string drf_file, std::string drf_name,
                                                     std::vector<std::string> *notes )
{
  if( drf_file.empty() && drf_name.empty() )
    return nullptr;
  
  const shared_ptr<DetectorPeakResponse> drf = load_drf( drf_file, drf_name, notes );
  
  // The given name may match either the DRF's name or its description.
  if( drf && !drf_file.empty() && !drf_name.empty()
     && (drf->name() != drf_name) && (drf->description() != drf_name) )
    throw runtime_error( "The DRF in '" + drf_file + "' is named '" + drf->name()
                        + "', but you specified a name of '" + drf_name + "'" );
  
  return drf;
}//shared_ptr<DetectorPeakResponse> init_drf_from_name( std::string drf_file, std::string drf-name )

  
size_t fit_activities_in_files( const std::string &exemplar_filename,
                          std::shared_ptr<const SpecMeas> cached_exemplar_n42,
                          const std::set<int> &exemplar_sample_nums,
                          const std::vector<std::string> &files,
                          std::vector<std::shared_ptr<SpecMeas>> optional_cached_files,
                          const BatchActivityFitOptions &options,
                          BatchActivityFitSummary * const summary_results )
{
  vector<string> warnings;
  
  if( files.empty() )
    throw runtime_error( "No input files specified." );

  if( !optional_cached_files.empty() && (optional_cached_files.size() != files.size()) )
    throw runtime_error( "If you specify cached files, you must specify the same number of files." );
  
  if( !options.output_dir.empty() && !SpecUtils::is_directory(options.output_dir) )
    throw runtime_error( "Output directory ('" + options.output_dir + "'), is not a directory." );
    
  if( options.write_n42_with_results && options.output_dir.empty() )
    throw runtime_error( "If you specify to write N42 files with the fit peaks, you must specify an output directory." );
  
  const SandiaDecay::SandiaDecayDataBase *db = DecayDataBaseServer::database();
  if( !db )
  {
    const char *message = "Unable to load the nuclide decay database."
    " Run the executable from a working directory where the 'data' folder is "
    " located - the program expects to load data/sandia.decay.xml.";
    
    throw runtime_error( message );
  }//if( !db )
  
  
  const vector<pair<string,string>> spec_chart_js_and_css = BatchInfoLog::load_spectrum_chart_js_and_css();
  const vector<pair<string,string>> shielding_fit_plot_js_and_css = BatchInfoLog::load_shielding_fit_plot_js_and_css();

  // Load report templates, and setup inja::environment
  const string tmplt_dir = BatchInfoLog::template_include_dir( options );
  inja::Environment env = BatchInfoLog::get_default_inja_env( tmplt_dir );

  bool set_setup_info_to_summary_json = false;
  nlohmann::json summary_json;

  BatchInfoLog::add_exe_info_to_json( summary_json );
  BatchInfoLog::add_activity_fit_options_to_json( summary_json, options );

  for( const pair<string,string> &key_val : spec_chart_js_and_css )
    summary_json[key_val.first] = key_val.second;

  for( const pair<string,string> &key_val : shielding_fit_plot_js_and_css )
    summary_json[key_val.first] = key_val.second;
  
  summary_json["ExemplarFile"] = exemplar_filename;
  if( !exemplar_sample_nums.empty() )
    summary_json["ExemplarSampleNumbers"] = vector<int>{begin(exemplar_sample_nums), end(exemplar_sample_nums)};
  summary_json["InputFiles"] = files;

  if( summary_results )
  {
    summary_results->options = options;
    summary_results->exemplar_filename = exemplar_filename;
    summary_results->exemplar = cached_exemplar_n42;
    summary_results->exemplar_sample_nums = exemplar_sample_nums;
  }//if( summary_results )


  // Records for the optional concatenated N42; accumulated as we go, so the option works whether
  //  or not the caller asked for the full per-file results to be retained.
  vector<BatchPeak::ConcatRecord> concat_records;

  // Each input file becomes one or more work items; more than one when the user has asked for a
  //  file holding several foreground records to be analyzed record-by-record.  The expansion is
  //  done a file at a time so that only one input file is held parsed in memory at once.
  size_t num_analyses = 0, num_succeeded = 0;

  // The representative gamma line per nuclide, chosen once from the exemplar (its largest-amplitude
  //  peak used for the activity fit), so per-source detection-limit columns report a consistent
  //  line across every spectrum.  Built lazily the first time the exemplar is available.
  bool exemplar_rep_energy_built = false;
  std::map<std::string,double> exemplar_rep_energy;

  for( size_t input_index = 0; input_index < files.size(); ++input_index )
  {
   const shared_ptr<SpecMeas> input_cached_file
             = optional_cached_files.empty() ? nullptr : optional_cached_files[input_index];
   vector<BatchSampleSelect::InputWorkItem> work_items
      = BatchSampleSelect::expand_input_file( files[input_index], input_index, input_cached_file,
                                              options.multi_sample_handling );

   for( size_t item_index = 0; item_index < work_items.size(); ++item_index )
   {
    num_analyses += 1;
    BatchSampleSelect::InputWorkItem &item = work_items[item_index];
    const string &filename = item.filename;

    // `fit_activities_in_file` modifies the file handed to it, so work items that share a parsed
    //  file each need their own copy.  Only one copy is alive at a time.
    shared_ptr<SpecMeas> cached_file = item.source;
    if( item.needs_private_copy && item.source )
    {
      cached_file = make_shared<SpecMeas>();
      cached_file->uniqueCopyContents( *item.source );
    }

    const BatchActivityFitResult fit_results
                 = fit_activities_in_file( exemplar_filename, exemplar_sample_nums,
                                     cached_exemplar_n42, filename, cached_file,
                                     item.foreground_sample_numbers, options );

    // Release our reference to the parsed input file now that it has been analyzed, so that a run
    //  over many files doesnt hold every one of them in memory at once.
    item.source.reset();
    cached_file.reset();

    if( (fit_results.m_result_code == BatchActivityFitResult::ResultCode::CouldntOpenExemplar)
       || (fit_results.m_result_code == BatchActivityFitResult::ResultCode::CouldntOpenBackgroundFile) )
      throw runtime_error( fit_results.m_error_msg );
    
    if( !cached_exemplar_n42 )
      cached_exemplar_n42 = fit_results.m_exemplar_file;

    // Build the exemplar representative-line map once; the exemplar is invariant across input files.
    if( !exemplar_rep_energy_built && cached_exemplar_n42 )
    {
      exemplar_rep_energy_built = true;

      shared_ptr<const SpecUtils::Measurement> ex_spectrum;
      shared_ptr<const deque<shared_ptr<const PeakDef>>> ex_peaks;
      set<int> ex_samples = exemplar_sample_nums;
      try
      {
        BatchPeak::get_exemplar_spectrum_and_peaks( ex_spectrum, ex_peaks, ex_samples,
                                                   cached_exemplar_n42, false );
      }catch( std::exception & )
      {
        ex_peaks.reset();
      }

      if( ex_peaks )
      {
        map<string,double> best_amp;  // nuclide symbol -> largest amplitude seen
        for( const shared_ptr<const PeakDef> &p : *ex_peaks )
        {
          if( !p || !p->useForShieldingSourceFit() )
            continue;
          const SandiaDecay::Nuclide * const nuc = p->parentNuclide();
          if( !nuc )
            continue;

          const map<string,double>::const_iterator prev = best_amp.find( nuc->symbol );
          if( (prev == end(best_amp)) || (p->peakArea() > prev->second) )
          {
            best_amp[nuc->symbol] = p->peakArea();
            exemplar_rep_energy[nuc->symbol] = p->mean();
          }
        }//for( const shared_ptr<const PeakDef> &p : *ex_peaks )
      }//if( ex_peaks )
    }//if( build the exemplar representative-line map )

    for( const string &warn : fit_results.m_warnings )
      warnings.push_back( "File '" + item.label + "': " + warn );

    if( !set_setup_info_to_summary_json && fit_results.m_fit_results )
    {
      std::shared_ptr<const DetectorPeakResponse> drf = options.drf_override;
      if( !drf && cached_exemplar_n42 )
        drf = cached_exemplar_n42->detector();
      
      const double distance = fit_results.m_fit_results->distance;
      const GammaInteractionCalc::GeometryType geometry = fit_results.m_fit_results->geometry;
      const ShieldingSourceFitCalc::ShieldingSourceFitOptions &fit_opts = fit_results.m_fit_results->options;
      BatchInfoLog::add_act_shield_fit_options_to_json( fit_opts, distance, geometry, drf, summary_json );
      set_setup_info_to_summary_json = true;
    }//if( !set_setup_info_to_summary_json )
    
    
    // The goal is to create a template that prints out the exact same info as as the current GUI
    //  log file, and then upgrade from this to hit HTML with the charts and peak fits and stuff.
    nlohmann::json data;
    
    data["ExemplarFile"] = exemplar_filename;
    if( !exemplar_sample_nums.empty() )
      data["ExemplarSampleNumbers"] = vector<int>{begin(exemplar_sample_nums), end(exemplar_sample_nums)};
    data["Filepath"] = filename;
    // `Filename` identifies this analysis, and matches the output files written for it; for a file
    //  split into per-sample analyses it carries the same "_sampleN" infix the output files do.
    //  `SourceFilename` is always the unmodified input file leaf name.
    data["Filename"] = item.output_base_name;
    data["SourceFilename"] = SpecUtils::filename( filename );
    data["AnalysisLabel"] = item.label;
    data["IsSplitFromMultiSampleFile"] = (work_items.size() > 1);
    // Report the samples actually used, which are known even in `Auto` mode
    if( !fit_results.m_foreground_sample_numbers.empty() )
      data["ForegroundSampleNumbers"] = vector<int>{ begin(fit_results.m_foreground_sample_numbers),
                                                     end(fit_results.m_foreground_sample_numbers) };
    data["ParentDir"] = SpecUtils::parent_path( filename );
    data["HasWarnings"] = !fit_results.m_warnings.empty();
    data["Warnings"] = fit_results.m_warnings;
    
    data["HasErrorMessage"] = !fit_results.m_error_msg.empty();
    if( !fit_results.m_error_msg.empty() )
      data["ErrorMessage"] = fit_results.m_error_msg;
    data["ResultCodeInt"] = static_cast<int>( fit_results.m_result_code );
    data["ResultCode"] = BatchActivityFitResult::to_str( fit_results.m_result_code );
    //m_background_file, m_background_sample_numbers
    
    
    if( fit_results.m_foreground )
    {
      auto &spec_obj = data["foreground"];
      
      BatchInfoLog::add_hist_to_json( spec_obj, false, 1.0, fit_results.m_foreground,
                       fit_results.m_foreground_file,
                       fit_results.m_foreground_sample_numbers, fit_results.m_filename,
                       (fit_results.m_peak_fit_results ? &(fit_results.m_peak_fit_results->fit_peaks) : nullptr) );
    }//if( fit_results.m_foreground )
    
    if( fit_results.m_background && !fit_results.m_options.hard_background_sub )
    {
      string filename = fit_results.m_background_file ? fit_results.m_background_file->filename()
                        : string();
      
      // We'll only add background file info, if different than foreground file
      shared_ptr<const SpecMeas> back_file = (fit_results.m_background_file != fit_results.m_foreground_file)
                                                      ? fit_results.m_background_file : nullptr;
      const double normalization = fit_results.m_foreground->live_time() / fit_results.m_background->live_time();

      auto &spec_obj = data["background"];
      BatchInfoLog::add_hist_to_json( spec_obj, true, normalization, fit_results.m_background,
                       back_file,
                       fit_results.m_background_sample_numbers, filename,
                       (fit_results.m_background_peak_fit_results ? &(fit_results.m_background_peak_fit_results->fit_peaks) : nullptr) );
      
      data["background"]["Normalization"] = normalization;
    }//if( fit_results.m_background )
  
    
    BatchInfoLog::add_activity_fit_options_to_json( data, fit_results.m_options );

    for( const pair<string,string> &key_val : spec_chart_js_and_css )
      data[key_val.first] = key_val.second;

    for( const pair<string,string> &key_val : shielding_fit_plot_js_and_css )
      data[key_val.first] = key_val.second;
    
    const bool success = ((fit_results.m_result_code == BatchActivity::BatchActivityFitResult::ResultCode::Success)
                          && fit_results.m_fit_results);
    if( success )
    {
      num_succeeded += 1;
      cout << "Success analyzing '" << item.label << "'!" << endl;
      assert( fit_results.m_fit_results );
      assert( fit_results.m_peak_fit_results && fit_results.m_peak_fit_results->measurement );
    }else
    {
      cout << "Failure analyzing '" << item.label << "': " << fit_results.m_error_msg << endl;
      warnings.push_back( "Failed in analyzing '" + item.label + "': " + fit_results.m_error_msg );
    }
    
    data["Success"] = success;
    
    assert( (fit_results.m_result_code != BatchActivity::BatchActivityFitResult::ResultCode::Success)
             || fit_results.m_fit_results );
    
    const bool useBq = UserPreferences::preferenceValue<bool>( "DisplayBecquerel", InterSpec::instance() );
    
    
    shared_ptr<const DetectorPeakResponse> drf = fit_results.m_options.drf_override;
    if( !drf && fit_results.m_exemplar_file )
      drf = fit_results.m_exemplar_file->detector();
    const bool use_bq = fit_results.m_options.use_bq;
      
    // Some info about the compiled application
    BatchInfoLog::add_exe_info_to_json( data );
    
    //Now add info about the analysis setup
    data["HasFitResults"] = !!fit_results.m_fit_results;
    if( fit_results.m_fit_results )
    {
      BatchInfoLog::shield_src_fit_results_to_json( *fit_results.m_fit_results, drf, use_bq, data );

      // Per-source Lc/MDA/status from the exemplars representative line for each nuclide.
      BatchInfoLog::add_exemplar_detection_limit_rollup_to_sources( data,
                        fit_results.m_fit_results->supplemental_peak_info, exemplar_rep_energy );
    }//if( fit_results.m_fit_results )

    // Detection limits for the exemplar peaks that couldnt be fit; the peak fit results arent
    //  otherwise included in activity/shielding reports.
    if( fit_results.m_peak_fit_results )
      BatchInfoLog::add_not_fit_peaks_to_act_shield_json( data, *fit_results.m_peak_fit_results );


    if( summary_results )
    {
      summary_results->file_results.push_back( fit_results );
      summary_results->file_json.push_back( data.dump( -1, ' ', false, nlohmann::json::error_handler_t::replace ) );
      summary_results->file_peak_csvs.push_back( "" );              //We will fill this in below
      summary_results->file_reports.push_back( vector<string>() );  //We will fill this in below
      summary_results->exemplar = fit_results.m_exemplar_file;      //JIC we havent grabbed this yet
    }//if( summary_results )


    for( string tmplt : options.report_templates )
    {
      try
      {
        const string rpt = BatchInfoLog::render_template( tmplt, env,
                            BatchInfoLog::TemplateRenderType::ActShieldIndividual, options, data );
        
        if( summary_results )
          summary_results->file_reports.back().push_back( rpt );
        
        if( options.to_stdout && !SpecUtils::iequals_ascii(tmplt, "html" ) )
          cout << "\n\n" << rpt << endl << endl;
        
        if( !options.output_dir.empty() )
        {
          const string out_file
                    = BatchInfoLog::suggested_output_report_filename( item.output_base_name, tmplt,
                                  BatchInfoLog::TemplateRenderType::ActShieldIndividual, options );
          
          if( SpecUtils::is_file(out_file) && !options.overwrite_output_files )
          {
            warnings.push_back( "Not writing '" + out_file + "', as it would overwrite a file."
                               " See the '--overwrite-output-files' option to force writing." );
          }else
          {
#ifdef _WIN32
            const std::wstring woutcsv = SpecUtils::convert_from_utf8_to_utf16(out_file);
            std::ofstream output( woutcsv.c_str(), ios::binary | ios::out );
#else
            std::ofstream output( out_file.c_str(), ios::binary | ios::out);
#endif
            if( !output )
              warnings.push_back( "Failed to open report output '" + out_file + "', for writing.");
            else
              output.write( rpt.c_str(), rpt.size() );
          }//if( is file ) / else write file
        }//if( !options.output_dir.empty() )
      }catch( inja::InjaError &e )
      {
        const string msg = "Error templating results (" + e.type + ": line "
        + std::to_string(e.location.line) + ", column " + std::to_string(e.location.column)
        + " of '" + tmplt + "'): " + e.message + ". While processing '" + filename + "'.";
        
        cerr << msg << endl;
        warnings.push_back( msg );
      }catch( std::exception &e )
      {
        cerr << "Error templating results: " << e.what() << endl;
        warnings.push_back( "Error templating results: " + string(e.what()) );
      }
    }//for( const string &tmplt : options.report_templates )
    
    
    if( options.write_n42_with_results && fit_results.m_peak_fit_results
       && fit_results.m_peak_fit_results->measurement )
    {
      // `fit_activities_in_file` has already set the fit peaks, the fit Act/Shielding model, and
      //  the DRF used, into `m_peak_fit_results->measurement` - but the model and DRF are only set
      //  if the minimizer reached `FitStatus::Final`.  Note the input file may itself have had a
      //  Act/Shielding model in it, which we leave alone if we didnt fit one.
      const bool wrote_fit_model = (fit_results.m_fit_results
              && (fit_results.m_fit_results->successful == ShieldingSourceFitCalc::ModelFitResults::FitStatus::Final));

      const BatchPeak::BatchPeakFitResult &peak_fit_results = *fit_results.m_peak_fit_results;
      assert( peak_fit_results.measurement );
      
      string outn42 = SpecUtils::append_path(options.output_dir, item.output_base_name );
      if( !SpecUtils::iequals_ascii(SpecUtils::file_extension(item.output_base_name), ".n42") )
        outn42 += ".n42";
      
      if( SpecUtils::is_file(outn42) && !options.overwrite_output_files )
      {
        warnings.push_back( "Not writing '" + outn42 + "', as it would overwrite a file."
                           " See the '--overwrite-output-files' option to force writing." );
      }else
      {
        if( !peak_fit_results.measurement->save2012N42File( outn42 ) )
          warnings.push_back( "Failed to write '" + outn42 + "'.");
        else
          cout << "Have written '" << outn42 << "' with peaks"
               << (wrote_fit_model ? ", Act/Shielding model, and DRF" : "") << endl;
      }
    }//if( options.write_n42_with_results )
    
    if( !options.output_dir.empty() && options.create_json_output )
      BatchInfoLog::write_json( options, warnings, item.output_base_name, data );

    if( fit_results.m_peak_fit_results )
    {
      const BatchPeak::BatchPeakFitResult &peak_fit_res = *fit_results.m_peak_fit_results;
      deque<shared_ptr<const PeakDef>> fit_peaks = peak_fit_res.fit_peaks;
      if( options.show_nonfit_peaks )
      {
        for( const auto p : peak_fit_res.unfit_exemplar_peaks )
        {
          auto np = make_shared<PeakDef>(*p);
          np->setAmplitude( 0.0 );
          np->setAmplitudeUncert( 0.0 );
          np->setSigmaUncert( 0.0 );
          auto cont = make_shared<PeakContinuum>( *np->continuum() );
          const size_t num_cont_pars = PeakContinuum::num_parameters(cont->type());
          for( size_t i = 0; i < num_cont_pars; ++i )
          {
            cont->setPolynomialCoef( i, 0.0 );
            cont->setPolynomialUncert( i, -1.0 );
          }
          np->setContinuum( cont );
          np->set_coefficient( -1.0, PeakDef::Chi2DOF );
          fit_peaks.push_back(np);
        }
        std::sort( begin(fit_peaks), end(fit_peaks), &PeakDef::lessThanByMeanShrdPtr );
      }//if( make_nonfit_peaks_zero )
      
      if( !options.output_dir.empty() && options.create_csv_output )
      {
        string csv_base_name = item.output_base_name;
        const string file_ext = SpecUtils::file_extension(csv_base_name);
        if( !file_ext.empty() )
          csv_base_name = csv_base_name.substr(0, csv_base_name.size() - file_ext.size());

        string outcsv = SpecUtils::append_path(options.output_dir, csv_base_name) + "_peaks.CSV";

        if( SpecUtils::is_file(outcsv) && !options.overwrite_output_files )
        {
          warnings.push_back( "Not writing '" + outcsv + "', as it would overwrite a file."
                             " See the '--overwrite-output-files' option to force writing." );
        }else
        {
#ifdef _WIN32
          const std::wstring woutcsv = SpecUtils::convert_from_utf8_to_utf16(outcsv);
          std::ofstream output_csv( woutcsv.c_str(), ios::binary | ios::out );
#else
          std::ofstream output_csv( outcsv.c_str(), ios::binary | ios::out );
#endif
          
          if( !output_csv )
          {
            warnings.push_back( "Failed to open '" + outcsv + "', for writing.");
          }else
          {
            PeakModel::write_peak_csv( output_csv, csv_base_name, PeakModel::PeakCsvType::Full,
                                      fit_peaks, peak_fit_res.spectrum );
            cout << "Have written '" << outcsv << "'" << endl;
          }
        }//if( SpecUtils::is_file( outcsv ) ) / else
      }//if( !options.output_dir.empty() && options.create_csv_output )
      
      if( options.to_stdout )
      {
        cout << "peaks for '" << item.label << "':" << endl;
        PeakModel::write_peak_csv( cout, item.output_base_name, PeakModel::PeakCsvType::Full,
                                  fit_peaks, peak_fit_res.spectrum );
        cout << endl;
      }

      if( summary_results )
      {
        stringstream ss;
        PeakModel::write_peak_csv( ss, item.output_base_name, PeakModel::PeakCsvType::Full,
                                      fit_peaks, peak_fit_res.spectrum );
        summary_results->file_peak_csvs.back() = ss.str();
      }

      if( options.concatenate_to_n42 && !options.output_dir.empty() && peak_fit_res.spectrum )
      {
        BatchPeak::ConcatRecord record;
        record.source_file_path = filename;
        record.sample_numbers = fit_results.m_foreground_sample_numbers;
        record.spectrum = peak_fit_res.spectrum;
        record.peaks = fit_peaks;
        concat_records.push_back( record );
      }//if( options.concatenate_to_n42 ... )
    }//if( fit_results.m_peak_fit_results )
    
    for( const pair<string,string> &key_val : spec_chart_js_and_css )
      data.erase(key_val.first);

    // Lets the summary templates add their back-decay tables only when some file used back-decay.
    if( data.contains("BackDecay") )
      summary_json["AnyBackDecay"] = true;

    summary_json["Files"].push_back( data );
   }//for( loop over work items of this input file )
  }//for( loop over input files )

  // `Files` holds one entry per analysis performed; with multi-sample handling this may be more
  //  entries than there were input files.
  summary_json["NumInputFiles"] = static_cast<int>( files.size() );
  summary_json["NumAnalyses"] = static_cast<int>( num_analyses );

  // Add any encountered errors to output summary JSON
  for( const string &warn : warnings )
    summary_json["Warnings"].push_back( warn );
  
  // Now write summary report(s)
  for( const string &summary_tmplt : options.summary_report_templates )
  {
    try
    {
      const string rpt = BatchInfoLog::render_template( summary_tmplt, env,
                       BatchInfoLog::TemplateRenderType::ActShieldSummary, options, summary_json );

     if( summary_results )
      summary_results->summary_reports.push_back( rpt );

      if( options.to_stdout && !SpecUtils::iequals_ascii(summary_tmplt, "html" ) )
        cout << "\n\n" << rpt << endl << endl;
      
      if( !options.output_dir.empty() )
      {
        const string out_file
                    = BatchInfoLog::suggested_output_report_filename( "", summary_tmplt,
                                    BatchInfoLog::TemplateRenderType::ActShieldSummary, options );
        
        if( SpecUtils::is_file(out_file) && !options.overwrite_output_files )
        {
          warnings.push_back( "Not writing '" + out_file + "', as it would overwrite a file."
                             " See the '--overwrite-output-files' option to force writing." );
        }else
        {
#ifdef _WIN32
          const std::wstring woutcsv = SpecUtils::convert_from_utf8_to_utf16(out_file);
          std::ofstream output( woutcsv.c_str(), ios::binary | ios::out );
#else
          std::ofstream output( out_file.c_str(), ios::binary | ios::out );
#endif
          if( !output )
            throw runtime_error( "Failed to open summary report output, '" + out_file + "'" );
          
          output.write( rpt.c_str(), rpt.size() );
        }//if( file exists and dont overwrite ) / else
      }
    }catch( inja::InjaError &e )
    {
      const string msg = "Error templating summary output (" + e.type + ": line "
      + std::to_string(e.location.line) + ", column " + std::to_string(e.location.column)
      + " of '" + summary_tmplt + "'): " + e.message + ".";
      
      cerr << msg << endl;
      warnings.push_back( msg );
    }catch( std::exception &e )
    {
      warnings.push_back( "Error making summary output: " + string(e.what()) );
    }
  }//if( !options.summary_report_template.empty() )
  
  
  if( !options.output_dir.empty() && options.create_json_output )
    BatchInfoLog::write_json( options, warnings, "", summary_json );

  // Create concatenated N42 file if requested
  if( options.concatenate_to_n42 && !options.output_dir.empty() )
    BatchPeak::write_concatenated_n42( concat_records, options, warnings );
  
  if( !warnings.empty() )
    cerr << endl << endl;
  for( const auto warn : warnings )
    cerr << warn << endl;

  if( summary_results )
  {
    summary_results->summary_json = summary_json.dump( -1, ' ', false, nlohmann::json::error_handler_t::replace );
    summary_results->warnings = warnings;
  }//if( summary_results )

  return num_succeeded;
}//fit_activities_in_files(...)
  

BatchActivityFitResult fit_activities_in_file( const std::string &exemplar_filename,
                          std::set<int> exemplar_sample_nums,
                          std::shared_ptr<const SpecMeas> cached_exemplar_n42,
                          const std::string &filename,
                          std::shared_ptr<SpecMeas> specfile,
                          std::set<int> requested_fore_samples,
                          const BatchActivityFitOptions &options )
{
  //  TODO: allow specifying, not just in the exemplar N42.  Also note InterSpec defines a URL encoding for model as well
  BatchActivityFitResult result;
  result.m_options = options;
  result.m_result_code = BatchActivityFitResult::ResultCode::UnknownStatus;
  result.m_filename = filename;
  result.m_exemplar_sample_numbers = exemplar_sample_nums;
  
  
  if( !cached_exemplar_n42 )
  {
    auto tmp = make_shared<SpecMeas>();
    if( !tmp->load_file( exemplar_filename, SpecUtils::ParserType::Auto ) )
    {
      result.m_error_msg = "Could not load exemplar '" + exemplar_filename + "'.";
      result.m_result_code = BatchActivityFitResult::ResultCode::CouldntOpenExemplar;
      return result;
    }//if( !meas->load_file( filename, ParserType::Auto ) )
    
    cached_exemplar_n42 = tmp;
  }//if( !cached_exemplar_n42 )
  
  result.m_exemplar_file = cached_exemplar_n42;
  
  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
  if( !db )
  {
    result.m_error_msg = "Could not initialize nuclide DecayDataBase.";
    result.m_result_code = BatchActivityFitResult::ResultCode::CouldntInitializeStaticResources;
    return result;
  }
  
  const std::shared_ptr<const MaterialDB> matdb = MaterialDB::instance();
  if( !matdb )
  {
    result.m_error_msg = "Could not initialize shielding material database.";
    result.m_result_code = BatchActivityFitResult::ResultCode::CouldntInitializeStaticResources;
    return result;
  }

  const std::shared_ptr<const Material> iron = matdb->material("Fe (iron)");
  if( !iron )
  {
    result.m_error_msg = "Couldnt access materials from shielding database.";
    result.m_result_code = BatchActivityFitResult::ResultCode::CouldntInitializeStaticResources;
    return result;
  }
  
  if( !cached_exemplar_n42 )
  {
    result.m_error_msg = "No exemplar spectrum file provided";
    result.m_result_code = BatchActivityFitResult::ResultCode::NoExemplar;
    return result;
  }//if( !cached_exemplar_n42 )
  
  if( !specfile )
  {
    specfile = make_shared<SpecMeas>();
    if( !specfile->load_file( filename, SpecUtils::ParserType::Auto ) )
    {
      result.m_error_msg = "Could not load foreground '" + filename + "'.";
      result.m_result_code = BatchActivityFitResult::ResultCode::CouldntOpenInputFile;
      return result;
    }//if( !meas->load_file( filename, ParserType::Auto ) )
  }//if( !specfile )

  result.m_foreground_file = specfile;
  set<int> foreground_sample_numbers = result.m_foreground_sample_numbers;
  
  shared_ptr<SpecMeas> backfile;
  if( !options.background_subtract_file.empty() || options.cached_background_subtract_spec )
  {
    if( options.cached_background_subtract_spec )
    {
      backfile = options.cached_background_subtract_spec;
      result.m_background_file = backfile;
    }else if( options.background_subtract_file == filename )
    {
      backfile = specfile;
      result.m_background_file = specfile;
    }else if( options.background_subtract_file == exemplar_filename )
    {
      //backfile = cached_exemplar_n42;
      result.m_background_file = cached_exemplar_n42;
    }else
    {
      auto tmp = make_shared<SpecMeas>();
      if( !tmp->load_file(options.background_subtract_file, SpecUtils::ParserType::Auto) )
      {
        result.m_error_msg = "Could not load background '" + options.background_subtract_file + "'.";
        result.m_result_code = BatchActivityFitResult::ResultCode::CouldntOpenBackgroundFile;
        return result;
      }
      
      backfile = tmp;
      result.m_background_file = backfile;
    }//if( options.background_subtract_file == filename ) / else
  }//if( !options.background_subtract_file.empty() )
  
  
  // Find the sample number to use for either the foreground, or background measurement.
  //  The actual classification lives in `BatchSampleSelect`, shared with `BatchPeak` and
  //  `BatchRelActAuto`; this just keeps the previous behaviour of throwing on a null file.
  auto find_sample = []( shared_ptr<const SpecMeas> meas, const SpecUtils::SourceType wanted ) -> int {
    assert( (wanted == SpecUtils::SourceType::Foreground)
           || (wanted == SpecUtils::SourceType::Background) );

    if( (wanted != SpecUtils::SourceType::Foreground)
           && (wanted != SpecUtils::SourceType::Background) )
    {
      throw std::logic_error( "Invalid src type" );
    }

    if( !meas )
      throw runtime_error( "No SpecMeas passed in." );

    return (wanted == SpecUtils::SourceType::Foreground)
              ? BatchSampleSelect::single_foreground_sample( *meas )
              : BatchSampleSelect::single_background_sample( *meas );
  };//int find_sample(...)


  shared_ptr<const SpecUtils::Measurement> foreground;
  try
  {
    set<int> fore_samples = requested_fore_samples;
    if( fore_samples.empty() )
      fore_samples.insert( find_sample( specfile, SpecUtils::SourceType::Foreground ) );

    try
    {
      if( fore_samples.size() == 1 )
      {
        vector<shared_ptr<const SpecUtils::Measurement>> meass = specfile->sample_measurements( *begin(fore_samples) );
        if( meass.size() == 1 )
          foreground = meass[0];
        else
          foreground = specfile->sum_measurements( fore_samples, specfile->detector_names(), nullptr );
      }else
      {
        foreground = specfile->sum_measurements( fore_samples, specfile->detector_names(), nullptr );
      }

      if( !foreground )
        throw runtime_error( "Missing measurement." );
    }catch( std::exception &e )
    {
      result.m_error_msg = "Could getting foreground measurement: " + string(e.what());
      result.m_result_code = BatchActivityFitResult::ResultCode::ForegroundSampleNumberUnderSpecified;
      return result;
    }//Try / catch get

    result.m_foreground = foreground;
    result.m_foreground_sample_numbers = fore_samples;
    assert( result.m_foreground_file );
  }catch( std::exception &e )
  {
    result.m_error_msg = "Could not determine foreground: " + string(e.what());
    result.m_result_code = BatchActivityFitResult::ResultCode::ForegroundSampleNumberUnderSpecified;
    return result;
  }// try / catch (find foreground)

  // Make sure the peak fit below uses the samples we just resolved, rather than redundantly
  //  auto-detecting (with a slightly different ladder) on its own.
  foreground_sample_numbers = result.m_foreground_sample_numbers;

  
  set<int> background_sample_nums;
  shared_ptr<const SpecUtils::Measurement> background;
  try
  {
    if( (options.background_subtract_file == exemplar_filename) || (backfile == cached_exemplar_n42) )
    {
      if( options.background_subtract_samples.empty() )
      {
        const int sample_num = find_sample( cached_exemplar_n42, SpecUtils::SourceType::Background );
        background_sample_nums = set<int>{sample_num};
      }else
      {
        background_sample_nums = options.background_subtract_samples;
      }
      
      try
      {
        background = cached_exemplar_n42->sum_measurements( background_sample_nums, cached_exemplar_n42->detector_names(), nullptr );
      }catch( std::exception &e )
      {
        result.m_error_msg = "Error summing background measurements from exemplar: " + string(e.what());
        result.m_result_code = BatchActivityFitResult::ResultCode::BackgroundSampleNumberUnderSpecified;
        return result;
      }//Try / catch get
    }else if( backfile )
    {
      if( options.background_subtract_samples.empty() )
      {
        const SpecUtils::SourceType t = (backfile == specfile)
        ? SpecUtils::SourceType::Background
        : SpecUtils::SourceType::Foreground;
        
        const int sample_num = find_sample( backfile, t );
        
        background_sample_nums = set<int>{sample_num};
        
        try
        {
          vector<shared_ptr<const SpecUtils::Measurement>> meass = backfile->sample_measurements(sample_num);
          if( meass.size() == 1 )
            background = meass[0];
          else
            background = backfile->sum_measurements( background_sample_nums, backfile->detector_names(), nullptr );
          if( !background )
            throw runtime_error( "Missing measurement." );
        }catch( std::exception &e )
        {
          result.m_error_msg = "Could not get background measurement: " + string(e.what());
          result.m_result_code = BatchActivityFitResult::ResultCode::BackgroundSampleNumberUnderSpecified;
          return result;
        }//Try / catch get
      }else
      {
        background_sample_nums = options.background_subtract_samples;
        try
        {
          background = backfile->sum_measurements( background_sample_nums, backfile->detector_names(), nullptr );
          if( !background )
            throw runtime_error( "Missing measurement." );
        }catch( std::exception &e )
        {
          result.m_error_msg = "Could not sum background samples: " + string(e.what());
          result.m_result_code = BatchActivityFitResult::ResultCode::BackgroundSampleNumberUnderSpecified;
          return result;
        }//Try / catch get
      }//if( options.background_subtract_samples.empty() ) / else
    }//if( options.background_subtract_file == exemplar_filename ) / else
    
    result.m_background = background;
    result.m_background_sample_numbers = background_sample_nums;
    assert( (!!result.m_background_file) == (!!result.m_background) );
    assert( options.background_subtract_file.empty() == (!background) );
    assert( options.background_subtract_file.empty() == (!result.m_background_file) );
  }catch( std::exception &e )
  {
    result.m_error_msg = "Could not determine background: " + string(e.what());
    result.m_result_code = BatchActivityFitResult::ResultCode::BackgroundSampleNumberUnderSpecified;
    return result;
  }// try / catch (find foreground)
    
  
  // Apply exemplar energy cal - if wanted
  if( options.use_exemplar_energy_cal || options.use_exemplar_energy_cal_for_background )
  {
    // A copy, as `get_exemplar_spectrum_and_peaks` fills this in when the user did not specify the samples
    set<int> energy_cal_sample_nums = exemplar_sample_nums;
    shared_ptr<const SpecUtils::Measurement> exemplar_spectrum;
    shared_ptr<const deque<std::shared_ptr<const PeakDef>>> exemplar_peaks;
    
    try
    {
      BatchPeak::get_exemplar_spectrum_and_peaks( exemplar_spectrum, exemplar_peaks,
                                                 energy_cal_sample_nums, cached_exemplar_n42, true );
      if( !exemplar_spectrum )
        throw runtime_error( "Couldnt determine exemplar spectrum" );
      
      auto cal = exemplar_spectrum->energy_calibration();
      if( !cal || !cal->valid() )
        throw runtime_error( "Exemplar energy calibration invalid" );
    }catch( std::exception &e )
    {
      result.m_error_msg = "Error determining exemplar: " + string(e.what());
      result.m_result_code = BatchActivityFitResult::ResultCode::ErrorPickingSpectrumFromExemplar;
      return result;
    }
    
    shared_ptr<const SpecUtils::EnergyCalibration> exemplar_cal
                                                  = exemplar_spectrum->energy_calibration();
    // Make a copy of energy cal, jic, to keep things independednt (I dont think this is really necassary)
    if( options.use_exemplar_energy_cal || options.use_exemplar_energy_cal_for_background )
      exemplar_cal = make_shared<SpecUtils::EnergyCalibration>( *exemplar_cal );
    
    if( options.use_exemplar_energy_cal )
    {
      try
      {
        assert( foreground );
        auto fore = make_shared<SpecUtils::Measurement>( *foreground );
        
        BatchPeak::propagate_energy_cal( exemplar_cal, fore, specfile,
                                        result.m_foreground_sample_numbers );
        
        foreground = fore;
        result.m_foreground = fore;
      }catch( std::exception &e )
      {
        result.m_error_msg = "Error changing foreground energy calibration: " + string(e.what());
        result.m_result_code = BatchActivityFitResult::ResultCode::ErrorApplyingExemplarEneCalToFore;
        return result;
      }
    }//if( options.use_exemplar_energy_cal )
    
    if( background && options.use_exemplar_energy_cal_for_background )
    {
      try
      {
        assert( background );
        assert( options.background_subtract_file != exemplar_filename );
        auto back = make_shared<SpecUtils::Measurement>( *background );
        
        BatchPeak::propagate_energy_cal( exemplar_cal, back, backfile,
                                        result.m_background_sample_numbers );
        
        background = back;
        result.m_background = back;
      }catch( std::exception &e )
      {
        result.m_error_msg = "Error changing background energy calibration: " + string(e.what());
        result.m_result_code = BatchActivityFitResult::ResultCode::ErrorApplyingExemplarEneCalToFore;
        return result;
      }
    }
  }//if( options.use_exemplar_energy_cal || options.use_exemplar_energy_cal_for_background )
  
  
  if( options.hard_background_sub )
  {
    assert( background && result.m_foreground );
    try
    {
      if( !background )
        throw std::runtime_error( "no background spectrum" );
      if( !result.m_foreground )
        throw std::runtime_error( "no foreground spectrum" );
      
      // We _can_ subtract spectra with different number of channels, but its probably
      //  a mistake on the users part, so we'll throw an error
      if( background->num_gamma_channels() != result.m_foreground->num_gamma_channels() )
      {
        throw std::runtime_error( "Mis-match of channels between background ("
                                 + std::to_string(background->num_gamma_channels())
                                 + ") and foreground ("
                                 + std::to_string(result.m_foreground->num_gamma_channels())
                                 + ")" );
      }//if( background and foreground number of channels dont match )
  
      auto back_cal = background->energy_calibration();
      auto fore_cal = result.m_foreground->energy_calibration();
      
      if( !back_cal || !back_cal->valid() || !back_cal->channel_energies() )
        throw runtime_error( "Invalid background energy calibration" );
      
      if( !fore_cal || !fore_cal->valid() || !fore_cal->channel_energies() )
        throw runtime_error( "Invalid foreground energy calibration" );
      
  
      shared_ptr<const vector<float>> fore_counts = result.m_foreground->gamma_counts();
      shared_ptr<const vector<float>> back_counts = background->gamma_counts();
      
      // Make sure back_counts has the same energy calibration and fore_counts, so we can subtract
      //  on a bin-by-bin basis
      if( (back_cal != fore_cal) && (*back_cal) != (*fore_cal) )
      {
        auto new_backchan = make_shared<vector<float>>( fore_counts->size(), 0.0f );
        SpecUtils::rebin_by_lower_edge( *back_cal->channel_energies(), *back_counts,
                                       *fore_cal->channel_energies(), *new_backchan );
        back_counts = new_backchan;
      }
      
      // Create what will be the background subtracted foreground
      auto back_sub_counts = make_shared<vector<float>>( *fore_counts );
      
      //back_counts and fore_counts should always be the same size, but we'll be a bit verbose anyway
      assert( back_counts->size() == fore_counts->size() );
      const size_t nchann = std::min( back_counts->size(), fore_counts->size() );
      
      // Do the actual background subtraction
      const bool no_neg = true;
      const bool do_round = false;
      
      const float sf = result.m_foreground->live_time() / background->live_time();
      if( (sf <= 0.0) || IsNan(sf) || IsInf(sf) )
      {
        result.m_error_msg = "Could not determine live-times to perform hard background subtraction.";
        result.m_result_code = BatchActivityFitResult::ResultCode::InvalidLiveTimeForHardBackSub;
        return result;
      }
      
      for( size_t i = 0; i < nchann; ++i )
      {
        float &val = (*back_sub_counts)[i];
        val -= sf*(*back_counts)[i];
        
        if( no_neg )
          val = std::max( 0.0f, val );
        
        if( do_round )
          val = std::round( val );
      }//for( size_t i = 0; i < nchann; ++i )
      
      // Create a new Measurement object, based on the old foreground
      auto newspec = make_shared<SpecUtils::Measurement>( *result.m_foreground );
      newspec->set_gamma_counts( back_sub_counts, foreground->live_time(), foreground->real_time() );
      vector<string> remarks = foreground->remarks();
      remarks.push_back( "This spectrum has been background subtracted in InterSpec" );
      newspec->set_remarks( remarks );
      newspec->set_sample_number( 1 );
      
      // Create a new spectrum file object, and set new background subtracted Measurement as its only
      //  record
      auto newmeas = make_shared<SpecMeas>();
      
      // Copy just the SpecUtils::SpecFile stuff over to 'newmeas' so we dont copy things like
      //  displayed sample numbers, and uneeded peaks and stuff
      static_cast<SpecUtils::SpecFile &>(*newmeas) = static_cast<const SpecUtils::SpecFile &>(*result.m_foreground_file);
      newmeas->remove_measurements( newmeas->measurements() );
      newmeas->set_uuid( "" ); // Need to make sure UUID will get updated.
      newmeas->set_filename( "bkgsub_" + newmeas->filename() ); // Update filename
      newmeas->add_measurement( newspec, true ); // Actually add the measurement
      
      specfile = newmeas;
      foreground = newspec;
      result.m_foreground = newspec;
      foreground_sample_numbers.clear();
      foreground_sample_numbers.insert( newspec->sample_number() );
    }catch( std::exception &e )
    {
      result.m_error_msg = "Error performing hard background subtract: " + string(e.what());
      result.m_result_code = BatchActivityFitResult::ResultCode::ErrorWithHardBackgroundSubtract;
      return result;
    }//try / catch
  }//if( options.hard_background_sub )
  
  
  // Now need to figure out the foreground and possibly background sample numbers in the exemplar
  BatchPeak::BatchPeakFitOptions peak_fit_options = options;
  peak_fit_options.background_subtract_file = "";
  peak_fit_options.cached_background_subtract_spec = nullptr;
  peak_fit_options.use_exemplar_energy_cal = false;  //We've already applied this.
  peak_fit_options.use_exemplar_energy_cal_for_background = false;

  // The deconvolution-style detection limit is computed once, in activity space, after the
  //  shielding/source fit - so dont have the peak fit compute a counts-based one as well.
  if( peak_fit_options.not_fit_peak_mda == BatchPeak::NotFitPeakMdaMethod::CurrieAndDecon )
    peak_fit_options.not_fit_peak_mda = BatchPeak::NotFitPeakMdaMethod::Currie;

  const BatchPeak::BatchPeakFitResult foreground_peak_fit_result
              = BatchPeak::fit_peaks_in_file( exemplar_filename, exemplar_sample_nums,
                                            cached_exemplar_n42, filename, specfile,
                                             foreground_sample_numbers, peak_fit_options );

  const shared_ptr<BatchPeak::BatchPeakFitResult> peak_fit_results
                      = make_shared<BatchPeak::BatchPeakFitResult>( foreground_peak_fit_result );
  result.m_peak_fit_results = peak_fit_results;

  // Energy cal may have been modified - pick up these changes
  result.m_foreground = foreground_peak_fit_result.spectrum;
  result.m_foreground_file = foreground_peak_fit_result.measurement;
  

  if( !foreground_peak_fit_result.success )
  {
    result.m_error_msg = "Fitting of foreground peaks failed.";
    result.m_result_code = BatchActivityFitResult::ResultCode::ForegroundPeakFitFailed;
    
    return result;
  }//if( !foreground_peaks.success )
  
  
  if( (!options.background_subtract_file.empty() || background) && !options.hard_background_sub )
  {
    if( options.use_existing_background_peaks )
    {
      const set<int> &sample_nums = result.m_background_sample_numbers;
      const shared_ptr<const SpecMeas> &background = result.m_background_file;
      
      assert( background );
      assert( !options.hard_background_sub );
      
      shared_ptr<const deque<shared_ptr<const PeakDef>>> peaks
                                              = background->peaks( sample_nums );
      
      if( !peaks || !peaks->size() )
      {
        result.m_error_msg = "It was requested to use existing background peaks, but there"
                            " were none for the background spectrum (please fit in InterSpec,"
                            " then export N42-2012 file).";
        result.m_result_code = BatchActivityFitResult::ResultCode::NoExistingBackgroundPeaks;
        
        return result;
      }//if( !peaks || !peaks->size() )
      
      auto background_peaks = make_shared<BatchPeak::BatchPeakFitResult>();
      background_peaks->file_path = exemplar_filename;
      background_peaks->options = options;
      background_peaks->exemplar = background;
      background_peaks->exemplar_sample_nums = result.m_background_sample_numbers;
      background_peaks->exemplar_peaks = *peaks;
      //background_peaks->unfit_exemplar_peaks;  //Exemplar peaks not found in the spectrum
      const vector<string> &det_names = background->detector_names();
      background_peaks->measurement = std::make_shared<SpecMeas>();
      static_cast<SpecUtils::SpecFile &>((*background_peaks->measurement)) = static_cast<const SpecUtils::SpecFile &>(*background);
      background_peaks->spectrum = background->sum_measurements( sample_nums, det_names, nullptr );
      assert( background_peaks->spectrum );
      if( !background_peaks->spectrum )
      {
        result.m_error_msg = "Failed to get background spectrum from file.";
        result.m_result_code = BatchActivityFitResult::ResultCode::NoExistingBackgroundPeaks;
        
        return result;
      }
      background_peaks->exemplar_spectrum = make_shared<SpecUtils::Measurement>( *background_peaks->spectrum );
      background_peaks->sample_numbers = sample_nums;
      background_peaks->fit_peaks = *peaks;
      
      background_peaks->background = nullptr;
      background_peaks->success = true;
      background_peaks->warnings = {};
      
      result.m_background_peak_fit_results = background_peaks;
    }else
    {
      // Detection limits are only ever reported for the foreground, so dont spend time on them here
      BatchPeak::BatchPeakFitOptions back_peak_fit_options = peak_fit_options;
      back_peak_fit_options.not_fit_peak_mda = BatchPeak::NotFitPeakMdaMethod::None;

      const BatchPeak::BatchPeakFitResult background_peaks
      = BatchPeak::fit_peaks_in_file( exemplar_filename,
                                     exemplar_sample_nums,
                                     cached_exemplar_n42,
                                     options.background_subtract_file,
                                     backfile,
                                     result.m_background_sample_numbers,
                                     back_peak_fit_options );
      
      result.m_background_peak_fit_results = make_shared<BatchPeak::BatchPeakFitResult>( background_peaks );
      
      // Energy cal may have been modified - pick up these changes (as of 20250530, background is not )
      result.m_background = background_peaks.spectrum;
      result.m_background_file = background_peaks.measurement;
      
      if( !background_peaks.success )
      {
        result.m_error_msg = "Fitting of background peaks failed.";
        result.m_result_code = BatchActivityFitResult::ResultCode::BackgroundPeakFitFailed;
        
        return result;
      }//if( !foreground_peaks.success )
    }//if( options.use_existing_background_peaks )
  }//if( backfile )
  
  
  // The model saved for the exemplar samples, or else the one most recently used in the exemplar file.
  const shared_ptr<const rapidxml::xml_document<char>> model_xml
                                        = cached_exemplar_n42->shieldingSourceModel( exemplar_sample_nums );
  const rapidxml::xml_node<char> *base_node = model_xml ? model_xml->first_node() : nullptr;
  if( !base_node )
  {
    result.m_error_msg = "Exemplar file did not have a Shielding/Source fit model in it";
    result.m_result_code = BatchActivityFitResult::ResultCode::NoInputSrcShieldModel;
    return result;
  }
  
  
  deque<shared_ptr<const PeakDef>> foreground_peaks = foreground_peak_fit_result.fit_peaks;

  if( foreground_peaks.empty() )
  {
    result.m_error_msg = "No foreground peaks fit.";
    result.m_result_code = BatchActivityFitResult::ResultCode::NoFitForegroundPeaks;
    return result;
  }
  
  shared_ptr<const DetectorPeakResponse> detector = options.drf_override;
  if( !detector )
    detector = cached_exemplar_n42->detector();
  
  if( !detector )
  {
    result.m_error_msg = "No detector efficiency function specified.";
    result.m_result_code = BatchActivityFitResult::ResultCode::NoDetEffFnct;
    return result;
  }
  
  const bool specified_dist = options.distance_override.has_value();
  if( specified_dist && detector && detector->isFixedGeometry() )
  {
    result.m_error_msg = "You can not specify a distance and use a fixed geometry detector.";
    result.m_result_code = BatchActivityFitResult::ResultCode::SpecifiedDistanceWithFixedGeomDet;
    return result;
  }
  
  
  vector<ShieldingSourceFitCalc::ShieldingInfo> shield_definitions;
  vector<ShieldingSourceFitCalc::SourceFitDef> src_definitions;
  ShieldingSourceFitCalc::ShieldingSourceFitOptions fit_options;
  GammaInteractionCalc::GeometryType geometry = GammaInteractionCalc::GeometryType::NumGeometryType;
  double distance = 1.0 * PhysicalUnits::meter;
  double source_offsets[2] = { 0.0, 0.0 };
  {
    GammaInteractionCalc::ShieldSourceConfig config;
    try
    {
      config.deSerialize( base_node );
    }catch( std::exception &e )
    {
      const string msg = e.what();
      result.m_error_msg = "Exemplar file '" + exemplar_filename + "' " + msg;
      if( msg.find("ShieldingSourceFitOptions") != string::npos )
        result.m_result_code = BatchActivityFitResult::ResultCode::InvalidFitOptions;
      else if( msg.find("Geometry") != string::npos )
        result.m_result_code = BatchActivityFitResult::ResultCode::InvalidGeometry;
      else if( msg.find("Distance") != string::npos )
        result.m_result_code = BatchActivityFitResult::ResultCode::InvalidDistance;
      else if( msg.find("Shieldings") != string::npos )
        result.m_result_code = (msg.find("missing") != string::npos)
                                ? BatchActivityFitResult::ResultCode::NoShieldingsNode
                                : BatchActivityFitResult::ResultCode::ErrorParsingShielding;
      else if( msg.find("Shielding") != string::npos )
        result.m_result_code = BatchActivityFitResult::ResultCode::ErrorParsingShielding;
      else if( msg.find("Nuclide") != string::npos || msg.find("sources XML") != string::npos )
        result.m_result_code = (msg.find("missing") != string::npos)
                                ? BatchActivityFitResult::ResultCode::MissingNuclidesNode
                                : BatchActivityFitResult::ResultCode::InvalidNuclideNode;
      else
        result.m_result_code = BatchActivityFitResult::ResultCode::FitThrewException;
      return result;
    }
    
    geometry = config.geometry;
    if( geometry == GammaInteractionCalc::GeometryType::NumGeometryType )
    {
      result.m_error_msg = "Exemplar file '" + exemplar_filename + "' has invalid geometry.";
      result.m_result_code = BatchActivityFitResult::ResultCode::InvalidGeometry;
      return result;
    }
    
    distance = config.distance;
    source_offsets[0] = config.source_offsets[0];
    source_offsets[1] = config.source_offsets[1];
    fit_options = config.options;
    shield_definitions = config.shieldings;
    src_definitions = config.sources;
    
    for( const ShieldingSourceFitCalc::ShieldingInfo &shield : shield_definitions )
    {
      for( const pair<const SandiaDecay::Element * const,double> &el_sum : shield.m_scaledFractionSums )
        result.m_warnings.push_back( "The " + el_sum.first->symbol + " nuclide fractions of the exemplar, for the shielding '"
                + shield.m_material->name + "', add up to " + SpecUtils::printCompact(100.0*el_sum.second, 4) + "% of its "
                + el_sum.first->symbol + ", because earlier versions of InterSpec used them as fractions of the whole material."
                " They have been scaled to add up to 100%, so activities will be lower than earlier versions gave." );
    }//for( loop over shieldings )
  }
  
  if( specified_dist )
    distance = options.distance_override.value();

  shared_ptr<const deque<std::shared_ptr<const PeakDef>>> background_peaks;
  if( background 
     && result.m_background_peak_fit_results 
     && !options.hard_background_sub
     && result.m_background_peak_fit_results->success )
  {
    fit_options.background_peak_subtract = true; //Original exemplar may not have used background subtraction
    background_peaks = make_shared<deque<shared_ptr<const PeakDef>>>(result.m_background_peak_fit_results->fit_peaks);
  }
  
  
  // Check that if options said to use background-subtraction, that we actually can.
  //  I'm a little mixed here - perhaps if no background is specified, we should just ignore this,
  //  or just create a warning???
  //  For now - lets just warn if background subtraction isnt effective
  if( result.m_background_peak_fit_results 
     && !options.hard_background_sub
     && (!background_peaks || background_peaks->empty()) )
  {
    result.m_warnings.push_back( "No background peaks fit, although background subtraction requested" );
  }//if( result.m_background_peak_fit_results )
  
  
  if( fit_options.background_peak_subtract && (!background_peaks || background_peaks->empty()) )
  {
    fit_options.background_peak_subtract = false;
    string msg = "Exemplar file '" + exemplar_filename + "' Options indicated"
    " background-subtract, but either no background was given, or no background peaks fit.";
    result.m_warnings.push_back( msg );
    //result.m_error_msg = msg;
    //result.m_result_code = BatchActivityFitResult::ResultCode::ExemplarUsedBackSubButNoBackground;
    //return result;
  }
  if( src_definitions.empty() )
  {
    result.m_error_msg = "Exemplar file '" + exemplar_filename + "' no sources defined.";
    result.m_result_code = BatchActivityFitResult::ResultCode::NoSourceNuclides;
    return result;
  }//if( src_definitions.empty() )

  // A foreground peak drives the shielding/source fit for its parent nuclide only when it is
  //  non-null and flagged use-for-fit.  This MUST match the peak filter in
  //  ShieldingSourceChi2Fcn::create() (GammaInteractionCalc.cpp ~L1031): create() builds its
  //  fit-nuclide list from exactly these peaks, and setInitialSourceDefinitions() then requires
  //  one source definition per such nuclide.  Sharing one predicate keeps the source list and the
  //  fit-nuclide list from diverging (the cause of the numNuclides()!=sources crash).
  const auto peak_used_for_src_fit = []( const shared_ptr<const PeakDef> &p ) -> bool {
    return (p && p->useForShieldingSourceFit());
  };

  // We may not have fit peaks for all `src_definitions`.  Lets remove these sources,
  //  and add warnings about it
  {// Begin remove sources without peaks
    vector<ShieldingSourceFitCalc::SourceFitDef> srcs_with_peaks;
    for( const ShieldingSourceFitCalc::SourceFitDef &src : src_definitions )
    {
      const SandiaDecay::Nuclide * const nuclide = src.nuclide;
      assert( nuclide );
      if( !nuclide )
        continue;
      
      bool have_nuc_in_peak = false;
      for( const auto &p : foreground_peaks )
        have_nuc_in_peak |= (peak_used_for_src_fit(p) && (p->parentNuclide() == nuclide));

      if( have_nuc_in_peak )
        srcs_with_peaks.push_back( src );
      else
        result.m_warnings.push_back( "No peak used for the shielding/source fit is assigned to"
                                    " nuclide " + nuclide->symbol + "; not fitting for this"
                                    " nuclide." );
    }//for( const ShieldingSourceFitCalc::SourceFitDef &src : src_definitions )
    
    srcs_with_peaks.swap( src_definitions );

    // The nuclide that defined the age for others may be one of those removed (`srcs_with_peaks` is now the original list)
    ShieldingSourceFitCalc::reassign_age_definers( src_definitions, srcs_with_peaks );
  }// End remove sources without peaks

  if( src_definitions.empty() )
  {
    result.m_error_msg = "None of the exemplar's source nuclides had a peak marked to be used for"
                         " the shielding/source fit in this spectrum.";
    result.m_result_code = BatchActivityFitResult::ResultCode::NoSourceNuclides;
    return result;
  }//if( src_definitions.empty() ) after pruning

  // The pruned source list is now final.  A foreground peak still flagged use-for-fit but whose
  //  parent nuclide is not one of these sources would make create() add a fit nuclide with no
  //  SourceFitDef (numNuclides() > sources), throwing in
  //  ShieldingSourceChi2Fcn::setInitialSourceDefinitions().  This happens when the exemplar has a
  //  used peak whose nuclide was never a source (e.g. a duplicate assignment such as Pu241 at the
  //  Am241 59.54 keV line).  Clear the flag on a copy so the peak still contributes its data, but
  //  does not introduce an undefined source.
  {
    set<const SandiaDecay::Nuclide *> src_nucs;
    for( const ShieldingSourceFitCalc::SourceFitDef &src : src_definitions )
      src_nucs.insert( src.nuclide );

    set<const SandiaDecay::Nuclide *> warned_nucs;
    for( shared_ptr<const PeakDef> &p : foreground_peaks )
    {
      if( !peak_used_for_src_fit(p) )
        continue;

      const SandiaDecay::Nuclide * const nuc = p->parentNuclide();
      if( !nuc || src_nucs.count(nuc) )
        continue;

      auto neutralized = make_shared<PeakDef>( *p );
      neutralized->useForShieldingSourceFit( false );
      p = neutralized;  // deque holds shared_ptr<const PeakDef>; replaces the element in place

      if( !warned_nucs.count(nuc) )
      {
        warned_nucs.insert( nuc );
        result.m_warnings.push_back( "Peak(s) assigned to nuclide " + nuc->symbol + " are marked"
              " to be used for the shielding/source fit, but this nuclide is not a source in the"
              " exemplar model; not using these peaks in the fit." );
      }
    }//for( shared_ptr<const PeakDef> &p : foreground_peaks )
  }// End neutralize used peaks with no matching source

  try
  {
    // We have all the parts, lets do the computation:
    // A fixed-geometry DRF made by "Create MC Eff" already contains its scene's shielding; states
    //  saved before 2026-09-29 also serialized that scene's layers, which would be applied twice
    //  (ShieldingSourceChi2Fcn::create refuses them).  Drop them, as the GUI does.
    if( detector && detector->isFixedGeometry() && !detector->fixedGeometrySetupXml().empty()
        && !shield_definitions.empty() )
    {
      shield_definitions.clear();
      result.m_warnings.push_back( "The detector response already includes the source/shielding setup"
                                   " it was computed for; the exemplar's shieldings were not applied." );
    }

    // A fixed-geometry efficiency has no source position (ShieldingSourceChi2Fcn::create refuses
    //  offsets with one) - e.g., an exemplar fit off-axis, run with a fixed-geometry DRF override.
    if( detector && detector->isFixedGeometry()
        && ((source_offsets[0] != 0.0) || (source_offsets[1] != 0.0)) )
    {
      source_offsets[0] = source_offsets[1] = 0.0;
      result.m_warnings.push_back( "The exemplar's source offsets were not applied, as the detector"
                                   " response is for a fixed geometry." );
    }

    GammaInteractionCalc::ShieldingSourceChi2Fcn::ShieldSourceInput chi_input;
    chi_input.config.distance = distance;
    chi_input.config.source_offsets[0] = source_offsets[0];  //an off-axis exemplar stays off-axis
    chi_input.config.source_offsets[1] = source_offsets[1];
    chi_input.config.geometry = geometry;
    chi_input.config.shieldings = shield_definitions;
    chi_input.config.sources = src_definitions;
    chi_input.config.options = fit_options;
    chi_input.detector = detector;
    chi_input.foreground = foreground;
    chi_input.background = background;
    chi_input.foreground_peaks = foreground_peaks;
    chi_input.background_peaks = background_peaks;
    chi_input.background_sf = -1.0; // default to use live-time scaling.

    chi_input.supplemental_options.compute = (options.not_fit_peak_mda
                                              != BatchPeak::NotFitPeakMdaMethod::None);
    chi_input.supplemental_options.confidence_level = options.mda_confidence_level;
    chi_input.supplemental_options.num_side_channels = options.mda_num_side_channels;
    chi_input.supplemental_options.roi_num_fwhm = options.mda_roi_num_fwhm;
    chi_input.supplemental_options.use_curie = !options.use_bq;

    // Exemplar peaks that couldnt be fit are handed to the model as synthetic peaks, so it will
    //  predict the counts each would receive; that is what turns their counts-based detection
    //  limits into activities.  They must not be fit to, so the flag is cleared on the copies.
    //  `synthetic_peak_for_mda` keeps them lined up with the limits they belong to.
    vector<shared_ptr<const PeakDef>> synthetic_peak_for_mda;
    if( peak_fit_results && chi_input.supplemental_options.compute )
    {
      for( const BatchPeak::NotFitPeakMda &mda : peak_fit_results->not_fit_peak_mdas )
      {
        shared_ptr<const PeakDef> synthetic;
        if( mda.exemplar_peak && mda.exemplar_peak->parentNuclide() )
        {
          auto copy = make_shared<PeakDef>( *mda.exemplar_peak );
          copy->useForShieldingSourceFit( false );
          synthetic = copy;

          chi_input.foreground_peaks.push_back( synthetic );
          chi_input.synthetic_peaks.push_back( synthetic );
        }//if( the peak has a nuclide the model might know about )

        synthetic_peak_for_mda.push_back( synthetic );
      }//for( const BatchPeak::NotFitPeakMda &mda : peak_fit_results->not_fit_peak_mdas )
    }//if( there are limits to convert to activities )

    pair<shared_ptr<GammaInteractionCalc::ShieldingSourceChi2Fcn>, ShieldingSourceFitCalc::FitParameters> fcn_pars =
    GammaInteractionCalc::ShieldingSourceChi2Fcn::create( chi_input );
    
    const shared_ptr<ShieldingSourceFitCalc::FitParameters> inputPrams
                    = make_shared<ShieldingSourceFitCalc::FitParameters>( fcn_pars.second );
    
    auto progress = make_shared<ShieldingSourceFitCalc::ModelFitProgress>();
    auto fit_results = make_shared<ShieldingSourceFitCalc::ModelFitResults>();
    result.m_fit_results = fit_results;
    
    auto progress_fcn = [progress](){
      // We dont really care too much probably right now
    };
    
    bool finished_fit_called = false;
    auto finished_fcn = [fit_results, &finished_fit_called](){
      finished_fit_called = true;
    };
    
    ShieldingSourceFitCalc::fit_model( "", fcn_pars.first, inputPrams, progress, progress_fcn, fit_results, finished_fcn );
    
    assert( finished_fit_called );
    
    result.m_result_code = BatchActivityFitResult::ResultCode::Success;
    
    if( fit_results->successful != ShieldingSourceFitCalc::ModelFitResults::FitStatus::Final )
    {
      result.m_error_msg = "Fit not successful.";
      result.m_result_code = BatchActivityFitResult::ResultCode::FitNotSuccessful;
      return result;
    }

    for( const ShieldingSourceFitCalc::SourceFitDef insrc : src_definitions )
    {
      assert( insrc.nuclide );
      bool found_in_output = false;
      for( const ShieldingSourceFitCalc::SourceFitDef &fitsrc : fit_results->fit_src_info )
      {
        assert( fitsrc.nuclide );
        found_in_output = (fitsrc.nuclide == insrc.nuclide);
        if( found_in_output )
          break;
      }//for( const ShieldingSourceFitCalc::SourceFitDef &fitsrc : fit_results->fit_src_info )
      
      if( !found_in_output )
      {
        result.m_warnings.push_back( "Fit results does not include " + insrc.nuclide->symbol );
        result.m_result_code = BatchActivityFitResult::ResultCode::DidNotFitAllSources;
      }//if( !found_in_output )
    }//for( const ShieldingSourceFitCalc::SourceFitDef insrc : src_definitions )

    // Now that we know the shielding, distance, and source ages, we can turn the counts-based
    //  detection limits of the exemplar peaks that couldnt be fit, into activities.
    //  A failure here must not lose the fit results, so it is caught separately.
    if( peak_fit_results && !peak_fit_results->not_fit_peak_mdas.empty() )
    {
      try
      {
        add_activity_info_to_not_fit_mdas( peak_fit_results->not_fit_peak_mdas,
                                        synthetic_peak_for_mda, *fit_results,
                                        detector, result.m_foreground, options, result.m_warnings );

        // Peaks we couldnt turn into an activity still get the counts-based deconvolution limit,
        //  rather than no limit at all.
        if( options.not_fit_peak_mda == BatchPeak::NotFitPeakMdaMethod::CurrieAndDecon )
          BatchPeak::add_counts_decon_limits( peak_fit_results->not_fit_peak_mdas,
                                             result.m_foreground, detector, options );

        // The full-set list holds copies of these entries, so bring the activity information (and
        //  any limit the deconvolution added) across to keep the two consistent.
        for( BatchPeak::NotFitPeakMda &exemplar_mda : peak_fit_results->exemplar_peak_mdas )
        {
          for( const BatchPeak::NotFitPeakMda &mda : peak_fit_results->not_fit_peak_mdas )
          {
            if( mda.exemplar_peak && (mda.exemplar_peak == exemplar_mda.exemplar_peak) )
            {
              exemplar_mda = mda;
              break;
            }
          }
        }//for( BatchPeak::NotFitPeakMda &exemplar_mda : peak_fit_results->exemplar_peak_mdas )
      }catch( std::exception &e )
      {
        result.m_warnings.push_back( "Failed to compute detection limits for the peaks that could"
                                     " not be fit: " + string(e.what()) );
      }//try / catch
    }//if( there are detection limits to fill out )

    // Pass along anything the supplemental per-peak computation had to say.
    for( const string &warning : fit_results->warnings )
      result.m_warnings.push_back( warning );


    // Save the fit model, and the DRF it was fit with, into the file we may write out as a N42, so
    //  the results can be re-opened in InterSpec, or used as the exemplar of a later batch fit.
    //  Note the peaks have already been set into this file by `BatchPeak::fit_peaks_in_file(...)`.
    //  We only get here if the minimizer reached `FitStatus::Final`, but the result code may still
    //  be `DidNotFitAllSources` - the model is still worth saving in that case.
    const shared_ptr<SpecMeas> &out_meas = foreground_peak_fit_result.measurement;
    assert( out_meas );
    assert( detector );  //we returned above if we didnt have a DRF to fit with
    if( out_meas )
    {
      try
      {
        const ShieldingSourceDisplay::ShieldingSourceDisplayState state
             = ShieldingSourceDisplay::ShieldingSourceDisplayState::fromFitResults( *fit_results );

        unique_ptr<rapidxml::xml_document<char>> model_xml( new rapidxml::xml_document<char>() );
        state.serialize( model_xml.get() );

        // Keyed by the same sample numbers `BatchPeak::fit_peaks_in_file(...)` set the peaks for.
        const set<int> model_samples = (out_meas->num_measurements() == 1)
                                        ? out_meas->sample_numbers()
                                        : foreground_peak_fit_result.sample_numbers;
        out_meas->setToolState( SpecMeas::ToolState::ShieldingSourceFit, model_samples, std::move(model_xml) );

        // Without the DRF used for the fit, the model in the file isnt re-fittable.
        if( out_meas->detector() != detector )
          out_meas->setDetector( make_shared<DetectorPeakResponse>( *detector ) );
      }catch( std::exception &e )
      {
        result.m_warnings.push_back( "Failed to save the Act/Shielding model into the output"
                                     " file: " + string(e.what()) );
      }//try / catch
    }//if( out_meas )
  }catch( std::exception &e )
  {
    result.m_error_msg = e.what();
    result.m_result_code = BatchActivityFitResult::ResultCode::FitThrewException;
  }//try / catch to do the fit
  
  cout << "Finished fitting for '" << filename << "'" << endl;
  
  return result;
}//fit_activities_in_file(...)
  
}//namespace BatchPeak

