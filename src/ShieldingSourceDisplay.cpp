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

#include <regex>
#include <chrono>
#include <future>
#include <memory>
#include <vector>
#include <functional>
#include <cstdlib>
#include <limits>
#include <sstream>
#include <iostream>
#include <algorithm>

#include <boost/scope_exit.hpp>

#include "rapidxml/rapidxml.hpp"
#include "rapidxml/rapidxml_utils.hpp"
#include "rapidxml/rapidxml_print.hpp"



#include <Wt/WText.h>
#include <Wt/WImage.h>
#include <Wt/WAnchor.h>
#include <Wt/WTable.h>
#include <Wt/WTimer.h>
#include <Wt/WLabel.h>
#include <Wt/WTableCell.h>
#include <Wt/WServer.h>
#include <Wt/WPainter.h>
#include <Wt/WTextArea.h>
#include <Wt/WResource.h>
#include <Wt/WIOService.h>
#include <Wt/WTabWidget.h>
#include <Wt/WGridLayout.h>
#include <Wt/WPushButton.h>
#include <Wt/WProgressBar.h>
#include <Wt/WJavaScript.h>
#include <Wt/WAny.h>
#include <Wt/Utils.h>
#include <Wt/WFileUpload.h>
#include <Wt/Http/Response.h>
#include <Wt/WSplitButton.h>
#include <Wt/WComboBox.h>
#include <Wt/WLineEdit.h>
#include <Wt/WSelectionBox.h>
#include <Wt/WItemDelegate.h>
#include <Wt/WAbstractItemDelegate.h>
#include <Wt/Dbo/QueryModel.h>
#include <Wt/WSuggestionPopup.h>
#include <Wt/WRegExpValidator.h>
#include <Wt/WDoubleValidator.h>

#include "SandiaDecay/SandiaDecay.h"

#include "SpecUtils/StringAlgo.h"
#include "SpecUtils/Filesystem.h"
#include "SpecUtils/SpecUtilsAsync.h"

#include <nlohmann/json.hpp>

#include "io/DetectorResponse.h"  // ceelo::DetectorResponse::provenance for the volumetric-eff method preview

#include "external_libs/SpecUtils/3rdparty/inja/inja.hpp"

#include "InterSpec/AppUtils.h"
#include "InterSpec/WidgetUtils.h"
#include "InterSpec/PeakDef.h"
#include "InterSpec/AppUtils.h"
#include "InterSpec/PeakFit.h"
#include "InterSpec/SpecMeas.h"
#include "InterSpec/PopupDiv.h"
#include "InterSpec/PeakModel.h"
#include "InterSpec/InterSpec.h"
#include "InterSpec/XmlUtils.hpp"
#include "InterSpec/DrfSelect.h"
#include "InterSpec/ColorTheme.h"
#include "InterSpec/HelpSystem.h"
#include "InterSpec/MaterialDB.h"
#include "InterSpec/CeeLoUtils.h"
#include "InterSpec/BatchInfoLog.h"
#include "InterSpec/UserLibrary.h"
#include "InterSpec/InterSpecApp.h"
#include "InterSpec/SimpleDialog.h"
#include "InterSpec/InjaLogDialog.h"
#include "InterSpec/InterSpecUser.h"
#include "InterSpec/DataBaseUtils.h"
#include "InterSpec/DrfModifyCalc.h"
#include "InterSpec/WarningWidget.h"
#include "InterSpec/PhysicalUnits.h"
#include "InterSpec/SwitchCheckbox.h"
#include "InterSpec/ShieldingSelect.h"
#include "InterSpec/SpecMeasManager.h"
#include "InterSpec/UndoRedoManager.h"
#include "InterSpec/UserPreferences.h"
#include "InterSpec/RowStretchTreeView.h"
#include "InterSpec/NativeFloatSpinBox.h"
#include "InterSpec/MassAttenuationTool.h"
#include "InterSpec/DecayDataBaseServer.h"
#include "InterSpec/DetectorEffG2kPar.h"
#include "InterSpec/DetectorPeakResponse.h"
#include "InterSpec/PeakFitUtils.h"
#include "InterSpec/PeakFitDetPrefs.h"
#include "InterSpec/PeakSearchGuiUtils.h"
#include "InterSpec/GammaInteractionCalc.h"
#include "InterSpec/SumPeakUtils.h"
#include "InterSpec/CascadeSummingCalc.h"
#include "InterSpec/MakeFixedGeomResponse.h"
#include "InterSpec/IsotopeSelectionAids.h"
#include "InterSpec/D3SpectrumDisplayDiv.h"
#include "InterSpec/GammaInteractionCalc.h"
#include "InterSpec/NuclideAgeSensitivity.h"
#include "InterSpec/PhysicalUnitsLocalized.h"
#include "InterSpec/ShieldSourcePullTrend.h"
#include "InterSpec/ShieldingSourceDiagram.h"
#include "InterSpec/GroupBox.h"
#include "InterSpec/ShieldingSourceDisplay.h"
#include "InterSpec/SourceFitNuclideDisplay.h"

using namespace Wt;
using namespace std;

ShieldingSourceDisplay::ShieldingSourceDisplayState::ShieldingSourceDisplayState()
  : versionMajor( ShieldingSourceDisplay::sm_xmlSerializationMajorVersion ),
    versionMinor( ShieldingSourceDisplay::sm_xmlSerializationMinorVersion ),
    showChiOnChart( true ),
    config(),
    peaks(),
    chi2Elements()
{
}


bool ShieldingSourceDisplay::ShieldingSourceDisplayState::Peak::operator==( const Peak &rhs ) const
{
  return (use == rhs.use)
         && (nuclideSymbol == rhs.nuclideSymbol)
         && (fabs(energy - rhs.energy) < 0.01);  // Compare energies within 0.01 keV
}


bool ShieldingSourceDisplay::ShieldingSourceDisplayState::Chi2EvalPoint::operator==( const Chi2EvalPoint &rhs ) const
{
  return (fabs(energy - rhs.energy) < 0.01)
         && (fabs(chi - rhs.chi) < 1.0e-6)
         && (fabs(scale - rhs.scale) < 1.0e-6)
         && (colorCss == rhs.colorCss)
         && (fabs(scaleUncert - rhs.scaleUncert) < 1.0e-6);
}


bool ShieldingSourceDisplay::ShieldingSourceDisplayState::Chi2Elements::operator==( const Chi2Elements &rhs ) const
{
  return (fabs(chi2 - rhs.chi2) < 1.0e-6)
         && (numParametersFit == rhs.numParametersFit)
         && (evalPoints == rhs.evalPoints);
}


bool ShieldingSourceDisplay::ShieldingSourceDisplayState::operator==( const ShieldingSourceDisplayState &rhs ) const
{
  // Compare simple members
  if( versionMajor != rhs.versionMajor )
    return false;

  if( versionMinor != rhs.versionMinor )
    return false;

  if( showChiOnChart != rhs.showChiOnChart )
    return false;

  // Compare config - for now just compare pointers since we don't have operator== for ShieldSourceConfig
  // This means two states are only equal if they share the same config object
  if( config != rhs.config )
    return false;

  // Compare peaks vector
  if( peaks != rhs.peaks )
    return false;

  // Compare chi2Elements optional
  if( chi2Elements.has_value() != rhs.chi2Elements.has_value() )
    return false;

  if( chi2Elements.has_value() && !(chi2Elements.value() == rhs.chi2Elements.value()) )
    return false;

  return true;
}


rapidxml::xml_node<char> *ShieldingSourceDisplay::ShieldingSourceDisplayState::serialize( rapidxml::xml_node<char> *parent_node ) const
{
  if( !parent_node )
    throw runtime_error( "ShieldingSourceDisplayState::serialize: invalid parent node" );
  
  rapidxml::xml_document<char> *doc = parent_node->document();
  if( !doc )
    throw runtime_error( "ShieldingSourceDisplayState::serialize: parent node missing document" );
  
  rapidxml::xml_node<char> *base_node = doc->allocate_node( rapidxml::node_element, "ShieldingSourceFit" );
  parent_node->append_node( base_node );
  
  // For backward compatibility, only claim the version that added back-decay (and random summing)
  //  when one of them is actually in the XML; otherwise the XML is identical to what the previous
  //  version wrote.
  const bool uses_back_decay = config && (!config->options.back_decay.is_default()
                                          || !config->options.random_sum.is_default());
  const int minor_version = uses_back_decay
                ? std::max( versionMinor, ShieldingSourceDisplay::sm_xmlSerializationMinorVersion )
                : std::min( versionMinor, ShieldingSourceDisplay::sm_preBackDecayMinorVersion );
  const std::string version_str = std::to_string( versionMajor ) + "." + std::to_string( minor_version );
  char *version_value = doc->allocate_string( version_str.c_str() );
  rapidxml::xml_attribute<char> *version_attr = doc->allocate_attribute( "version", version_value );
  base_node->append_attribute( version_attr );
  
  assert( config );
  if( config )
    config->serialize( base_node );
  
  rapidxml::xml_node<char> *distance_node = base_node->first_node( "Distance", 8 );
  const char *show_name = "ShowChiOnChart";
  const std::string show_str = showChiOnChart ? "1" : "0";
  char *show_value = doc->allocate_string( show_str.c_str() );
  rapidxml::xml_node<char> *show_node = doc->allocate_node( rapidxml::node_element, show_name, show_value );
  if( distance_node )
    base_node->insert_node( distance_node, show_node );
  else
    base_node->append_node( show_node );
  
  rapidxml::xml_node<char> *peaks_node = doc->allocate_node( rapidxml::node_element, "Peaks" );
  base_node->append_node( peaks_node );
  for( const Peak &peak : peaks )
  {
    rapidxml::xml_node<char> *peak_node = doc->allocate_node( rapidxml::node_element, "Peak" );
    peaks_node->append_node( peak_node );
    
    const std::string use_str = peak.use ? "1" : "0";
    char *use_value = doc->allocate_string( use_str.c_str() );
    rapidxml::xml_attribute<char> *use_attr = doc->allocate_attribute( "Use", use_value );
    peak_node->append_attribute( use_attr );
    
    const std::string symbol = peak.nuclideSymbol;
    char *symbol_value = doc->allocate_string( symbol.c_str() );
    rapidxml::xml_node<char> *nuc_node = doc->allocate_node( rapidxml::node_element, "Nuclide", symbol_value );
    peak_node->append_node( nuc_node );
    
    const std::string energy_str = std::to_string( peak.energy );
    char *energy_value = doc->allocate_string( energy_str.c_str() );
    rapidxml::xml_node<char> *energy_node = doc->allocate_node( rapidxml::node_element, "Energy", energy_value );
    peak_node->append_node( energy_node );
  }
  
  if( chi2Elements )
  {
    rapidxml::xml_node<char> *chi2_node = doc->allocate_node( rapidxml::node_element, "Chi2Elements" );
    base_node->append_node( chi2_node );
    
    const std::string chi2_str = std::to_string( chi2Elements->chi2 );
    char *chi2_value = doc->allocate_string( chi2_str.c_str() );
    rapidxml::xml_node<char> *chi2_val_node = doc->allocate_node( rapidxml::node_element, "Chi2", chi2_value );
    chi2_node->append_node( chi2_val_node );
    
    const std::string num_param_str = std::to_string( chi2Elements->numParametersFit );
    char *num_param_value = doc->allocate_string( num_param_str.c_str() );
    rapidxml::xml_node<char> *num_param_node = doc->allocate_node( rapidxml::node_element, "NumParamFit", num_param_value );
    chi2_node->append_node( num_param_node );
    
    rapidxml::xml_node<char> *eval_node = doc->allocate_node( rapidxml::node_element, "EvaluatedEnergies" );
    chi2_node->append_node( eval_node );
    
    for( const Chi2EvalPoint &point : chi2Elements->evalPoints )
    {
      // E.g., a peak predicted to have no counts has an infinite scale; before 20261224, reading such a value failed.
      if( IsInf(point.chi) || IsNan(point.chi) || IsInf(point.scale) || IsNan(point.scale) )
        continue;
      
      rapidxml::xml_node<char> *point_node = doc->allocate_node( rapidxml::node_element, "EvalPoint" );
      eval_node->append_node( point_node );
      
      const std::string energy_str = std::to_string( point.energy );
      char *energy_value = doc->allocate_string( energy_str.c_str() );
      rapidxml::xml_node<char> *energy_node = doc->allocate_node( rapidxml::node_element, "Energy", energy_value );
      point_node->append_node( energy_node );
      
      const std::string chi_str = std::to_string( point.chi );
      char *chi_value = doc->allocate_string( chi_str.c_str() );
      rapidxml::xml_node<char> *chi_node = doc->allocate_node( rapidxml::node_element, "Chi", chi_value );
      point_node->append_node( chi_node );
      
      const std::string scale_str = std::to_string( point.scale );
      char *scale_value = doc->allocate_string( scale_str.c_str() );
      rapidxml::xml_node<char> *scale_node = doc->allocate_node( rapidxml::node_element, "Scale", scale_value );
      point_node->append_node( scale_node );
      
      char *color_value = doc->allocate_string( point.colorCss.c_str() );
      rapidxml::xml_node<char> *color_node = doc->allocate_node( rapidxml::node_element, "Color", color_value );
      point_node->append_node( color_node );
      
      if( !IsInf(point.scaleUncert) && !IsNan(point.scaleUncert) )
      {
        const std::string scale_uncert_str = std::to_string( point.scaleUncert );
        char *scale_uncert_value = doc->allocate_string( scale_uncert_str.c_str() );
        rapidxml::xml_node<char> *scale_uncert_node = doc->allocate_node( rapidxml::node_element, "ScaleUncert", scale_uncert_value );
        point_node->append_node( scale_uncert_node );
      }
    }
  }
  
  return base_node;
}


void ShieldingSourceDisplay::ShieldingSourceDisplayState::deSerialize( const rapidxml::xml_node<char> *base_node )
{
  if( !base_node )
    throw runtime_error( "No ShieldingSourceFit node" );
  
  if( !rapidxml::internal::compare( base_node->name(), base_node->name_size(), "ShieldingSourceFit", 18, true ) )
    throw runtime_error( "ShieldingSourceDisplay::deSerialize: invalid node name passed in: '"
                        + std::string( base_node->name(), base_node->name() + base_node->name_size() ) + "'" );
  
  const rapidxml::xml_attribute<char> *attr = base_node->first_attribute( "version", 7 );
  if( !attr || !attr->value() )
    throw runtime_error( "Deserializing requires a version" );
  
  const std::string version_text( attr->value(), attr->value() + attr->value_size() );
  size_t dot_pos = version_text.find( '.' );
  try
  {
    if( dot_pos == std::string::npos )
    {
      versionMajor = std::stoi( version_text );
      versionMinor = 0;
    }else
    {
      versionMajor = std::stoi( version_text.substr( 0, dot_pos ) );
      versionMinor = std::stoi( version_text.substr( dot_pos + 1 ) );
    }
  }catch( ... )
  {
    throw runtime_error( "Invalid version of ShieldingSourceDisplay XML" );
  }
  
  if( versionMajor > ShieldingSourceDisplay::sm_xmlSerializationMajorVersion )
    throw XmlUtils::FormatTooNew( "This Activity/Shielding Fit setup was written by a newer InterSpec." );
  if( versionMajor != ShieldingSourceDisplay::sm_xmlSerializationMajorVersion )
    throw runtime_error( "Invalid version of ShieldingSourceDisplay XML" );
  
  showChiOnChart = true;
  if( const rapidxml::xml_node<char> *chart_node = base_node->first_node( "ShowChiOnChart", 14 ) )
  {
    if( chart_node->value() )
    {
      std::stringstream ss;
      ss.write( chart_node->value(), chart_node->value_size() );
      bool temp = true;
      if( !(ss >> temp) )
        throw runtime_error( "Invalid ShowChiOnChart node" );
      showChiOnChart = temp;
    }
  }
  
  
  shared_ptr<GammaInteractionCalc::ShieldSourceConfig> config_ptr = make_shared<GammaInteractionCalc::ShieldSourceConfig>();
  config_ptr->deSerialize( base_node );
  
  config = config_ptr;
  
  peaks.clear();
  if( const rapidxml::xml_node<char> *peaks_node = base_node->first_node( "Peaks", 5 ) )
  {
    for( const rapidxml::xml_node<char> *peak_node = peaks_node->first_node( "Peak", 4 );
        peak_node; peak_node = peak_node->next_sibling( "Peak", 4 ) )
    {
      Peak peak;
      peak.use = true;
      if( const rapidxml::xml_attribute<char> *use_attr = peak_node->first_attribute( "Use", 3 ) )
      {
        if( use_attr->value() )
        {
          std::stringstream ss;
          ss.write( use_attr->value(), use_attr->value_size() );
          if( !(ss >> peak.use) )
            throw runtime_error( "Invalid 'Use' attribute in Peak XML element" );
        }
      }
      
      const rapidxml::xml_node<char> *symbol_node = peak_node->first_node( "Nuclide", 7 );
      const rapidxml::xml_node<char> *energy_node = peak_node->first_node( "Energy", 6 );
      if( !symbol_node || !symbol_node->value()
         || !energy_node || !energy_node->value() )
        throw runtime_error( "Invalid or missing node for Peak XML element" );
      
      peak.nuclideSymbol.assign( symbol_node->value(), symbol_node->value() + symbol_node->value_size() );
      std::stringstream energy_stream;
      energy_stream.write( energy_node->value(), energy_node->value_size() );
      if( !(energy_stream >> peak.energy) )
        throw runtime_error( "Invalid Energy value in Peak XML element" );
      
      peaks.push_back( peak );
    }
  }
  
  chi2Elements.reset();
  if( const rapidxml::xml_node<char> *chi2_node = base_node->first_node( "Chi2Elements", 12 ) )
  {
    // These values are only informational, so ones that can not be read (before 20261224, "inf" was written for a peak
    //  predicted to have no counts) are left out, rather than not loading the model.
    const auto read_value = []( const rapidxml::xml_node<char> * const node, auto &value ) -> bool {
      return node && (std::stringstream( SpecUtils::xml_value_str(node) ) >> value);
    };
    
    Chi2Elements info;
    if( const rapidxml::xml_node<char> *eval_node = chi2_node->first_node( "EvaluatedEnergies", 17 ) )
    {
      for( const rapidxml::xml_node<char> *point_node = eval_node->first_node( "EvalPoint", 9 );
          point_node; point_node = point_node->next_sibling( "EvalPoint", 9 ) )
      {
        Chi2EvalPoint point{};
        if( !read_value( point_node->first_node( "Energy", 6 ), point.energy )
           || !read_value( point_node->first_node( "Chi", 3 ), point.chi )
           || !read_value( point_node->first_node( "Scale", 5 ), point.scale ) )
          continue;
        
        if( !read_value( point_node->first_node( "ScaleUncert", 11 ), point.scaleUncert ) )
          point.scaleUncert = -1.0;
        
        point.colorCss = SpecUtils::xml_value_str( point_node->first_node( "Color", 5 ) );
        info.evalPoints.push_back( point );
      }
    }
    
    if( read_value( chi2_node->first_node( "Chi2", 4 ), info.chi2 )
       && read_value( chi2_node->first_node( "NumParamFit", 11 ), info.numParametersFit ) )
      chi2Elements = std::move( info );
  }
}


ShieldingSourceDisplay::ShieldingSourceDisplayState
  ShieldingSourceDisplay::ShieldingSourceDisplayState::fromFitResults(
                                        const ShieldingSourceFitCalc::ModelFitResults &results )
{
  // Keep this function in sync with `ShieldingSourceDisplay::serialize()`, which does the
  //  equivalent thing, but from the GUI widgets.
  ShieldingSourceDisplayState state;
  state.versionMajor = ShieldingSourceDisplay::sm_xmlSerializationMajorVersion;
  state.versionMinor = ShieldingSourceDisplay::sm_xmlSerializationMinorVersion;
  state.showChiOnChart = true;  //A display preference; fit results have no equivalent of this.

  shared_ptr<GammaInteractionCalc::ShieldSourceConfig> config
                                  = make_shared<GammaInteractionCalc::ShieldSourceConfig>();
  config->distance = results.distance;
  config->geometry = results.geometry;
  config->source_offsets[0] = results.source_offsets[0];
  config->source_offsets[1] = results.source_offsets[1];
  config->options = results.options;

  // `FitShieldingInfo` derives from `ShieldingInfo`, and only the base-class information is
  //  serialized - i.e., the fit dimension and mass-fraction uncertainties are not preserved.
  config->shieldings.assign( begin(results.final_shieldings), end(results.final_shieldings) );

  // Generic (AN/AD) shieldings have no geometry; the fit results stamp the models geometry onto
  //  every shielding, but both `ShieldingSelect::toShieldingInfo()` and `ShieldingInfo::deSerialize`
  //  use `NumGeometryType` for them - so normalize, or we wouldnt round-trip.
  for( ShieldingSourceFitCalc::ShieldingInfo &shield : config->shieldings )
  {
    if( shield.m_isGenericMaterial )
      shield.m_geometry = GammaInteractionCalc::GeometryType::NumGeometryType;
  }

  config->sources = results.fit_src_info;
  state.config = config;

  // `results.foreground_peaks` are the peaks actually used in the fit (already filtered down to
  //  peaks with `useForShieldingSourceFit()` set) - we'll apply the same additional guard the GUI
  //  applies when serializing.
  for( const PeakDef &peak : results.foreground_peaks )
  {
    const SandiaDecay::Nuclide * const nuclide = peak.parentNuclide();
    const SandiaDecay::RadParticle * const particle = peak.decayParticle();
    const bool annhilation = (peak.sourceGammaType() == PeakDef::AnnihilationGamma);

    if( nuclide && (particle || annhilation) )
    {
      ShieldingSourceDisplayState::Peak state_peak;
      state_peak.use = true;
      state_peak.nuclideSymbol = nuclide->symbol;
      state_peak.energy = peak.gammaParticleEnergy();
      state.peaks.push_back( state_peak );
    }//if( peak is usable in the fit )
  }//for( const PeakDef &peak : results.foreground_peaks )

  if( results.peak_comparisons && !results.peak_comparisons->empty() )
  {
    ShieldingSourceDisplayState::Chi2Elements chi_state;
    double chi2 = 0.0;
    chi_state.evalPoints.reserve( results.peak_comparisons->size() );

    for( const GammaInteractionCalc::PeakResultPlotInfo &p : *results.peak_comparisons )
    {
      ShieldingSourceDisplayState::Chi2EvalPoint point;
      point.energy = p.energy;
      point.chi = p.numSigmaOff;
      point.scale = p.observedOverExpected;
      point.colorCss = p.peakColor.isDefault() ? "" : p.peakColor.cssText();
      point.scaleUncert = p.observedOverExpectedUncert;
      if( !IsInf(point.chi) && !IsNan(point.chi) )
        chi2 += point.chi * point.chi;
      chi_state.evalPoints.push_back( point );
    }//for( loop over peak comparisons )

    chi_state.chi2 = chi2;

    // `Chi2Elements::numParametersFit` is the number of free fit parameters, but `ModelFitResults`
    //  only keeps the DOF (number of peaks, minus number of free parameters, floored at zero), so
    //  we back the parameter count out of it.  This value is only used for display, and will only
    //  be approximate for the degenerate case of more free parameters than peaks.
    const size_t npeaks = results.foreground_peaks.size();
    chi_state.numParametersFit = static_cast<unsigned int>( (npeaks > results.numDOF)
                                                            ? (npeaks - results.numDOF) : npeaks );

    state.chi2Elements = chi_state;
  }//if( we have per-peak comparisons to the model )

  return state;
}//ShieldingSourceDisplayState fromFitResults( const ModelFitResults & )


typedef std::shared_ptr<const PeakDef> PeakShrdPtr;

const int ShieldingSourceDisplay::sm_xmlSerializationMajorVersion = 0;

/** Change log:
 - 20211031, Version 1: added "SourceType" node under the <Nuclide> to say whether its a point, intrinsic, or trace source.
                  added "Geometry" node under the "ShieldingSourceFit" node
 - 20230712, no version change: split out to SourceFitDef::sm_xmlSerializationMinorVersion.
 - 20261107, Version 2: added the optional "BackDecay" node (see ShieldingSourceFitCalc::BackDecaySpec);
                  version 1 is still written when that node is not present.
 - 20261119, no version change: added the optional "RandomSumming" node under the options (see
                  ShieldingSourceFitCalc::RandomSumSpec), written with version 2 like "BackDecay".
 */
const int ShieldingSourceDisplay::sm_xmlSerializationMinorVersion = 2;
const int ShieldingSourceDisplay::sm_preBackDecayMinorVersion = 1;


using GammaInteractionCalc::GeometryType;

namespace
{
  /** Recomputes `results.back_decay` for back-decay setting `spec` (which is only applied if
   `enabled`, i.e., checked with a valid value entered), so the calc log reflects the current
   setting rather than the one the fit started with.  The caller must hold `results.m_mutex`. */
  void sync_back_decay_results( ShieldingSourceFitCalc::ModelFitResults &results,
                                const ShieldingSourceFitCalc::BackDecaySpec &spec,
                                const bool enabled )
  {
    results.options.back_decay = spec;
    results.options.back_decay.enabled = enabled;
    results.back_decay.reset();
    if( enabled && (results.successful == ShieldingSourceFitCalc::ModelFitResults::FitStatus::Final) )
      results.back_decay = ShieldingSourceFitCalc::compute_back_decay( results.fit_src_info, spec,
                                      results.foreground_start_time,
                                      results.options.multiple_nucs_contribute_to_peaks );
  }//void sync_back_decay_results(...)

  /** If a distance WLineEdit has a number, but no distance units, will add a " cm" to the text value. */
  void make_sure_distance_units_present( Wt::WLineEdit *edit )
  {
    if( !edit )
      return;
      
    string diststr = edit->text().toUTF8();
    SpecUtils::trim( diststr );
    
    if( diststr.empty() )
      return;
    
    if( diststr.find_first_not_of( " \t0123456789.eE+-\n" ) == string::npos )
    {
      diststr += " cm";
      edit->setText( diststr );
    }
  }//void make_sure_distance_units_present( Wt::WLineEdit *edit )


  /** The detector description a fit with `det` traces the detector's outside from, for the
   resolved volumetric `method` (as ShieldingSourceChi2Fcn::resolveVolumetricEffMethod picks it): an
   EFFTRAN transfer of an imported grid goes through the user's edited geometry, everything else
   through `geometry()` - which, with a response attached, is that response's own descriptor. */
  std::shared_ptr<const ceelo::GeometryDescriptor> fit_geometry( const DetectorPeakResponse &det,
                                                    const ShieldingSourceFitCalc::VolumetricEffMethod method )
  {
    if( (method == ShieldingSourceFitCalc::VolumetricEffMethod::EffTran)
        && DetEffG2kPar::isGridResponse( det.ceeloResponse() ) )
      return det.monteCarloGeometry();
    return det.geometry();
  }//fit_geometry(...)


  /** The state's per-peak chi values for `chis`, as #ShieldingSourceDisplay::serialize records them;
   none for no peaks. */
  std::optional<ShieldingSourceDisplay::ShieldingSourceDisplayState::Chi2Elements>
                      chi2_elements( const vector<GammaInteractionCalc::PeakResultPlotInfo> &chis,
                                     const unsigned int num_params_fit )
  {
    typedef ShieldingSourceDisplay::ShieldingSourceDisplayState State;
    if( chis.empty() )
      return std::nullopt;

    State::Chi2Elements chi_state;
    double chi2 = 0.0;
    chi_state.evalPoints.reserve( chis.size() );
    for( const GammaInteractionCalc::PeakResultPlotInfo &p : chis )
    {
      State::Chi2EvalPoint point;
      point.energy = p.energy;
      point.chi = p.numSigmaOff;
      point.scale = p.observedOverExpected;
      point.colorCss = p.peakColor.isDefault() ? "" : p.peakColor.cssText();
      point.scaleUncert = p.observedOverExpectedUncert;
      if( !IsInf(point.chi) && !IsNan(point.chi) )
        chi2 += point.chi * point.chi;
      chi_state.evalPoints.push_back( point );
    }
    chi_state.chi2 = chi2;
    chi_state.numParametersFit = num_params_fit;
    return chi_state;
  }//chi2_elements(...)
}//namespace


/** Runs work on the server's thread pool, one item at a time, for one widget.  While an item runs, at
 most one more waits: a newer one replaces it.  Nothing is cancelled - an item replaced while it runs,
 or whose result is no longer wanted, still runs to its end - so the work a session can have going at
 once stays bounded however fast the user changes things.

 Each item runs on a worker thread, where it must not touch the widget, and returns what to do on the
 session thread after.  That is only run while the queue exists - and the queue is a member of the
 widget that owns it - so it may use the widget.  Without a server, or in a test environment, an item
 runs where it is submitted.

 Session thread only, apart from the work itself.
 */
class ShieldingSourceDisplay::SerialWorkQueue
  : public std::enable_shared_from_this<ShieldingSourceDisplay::SerialWorkQueue>
{
public:
  /** Runs on a worker thread; returns what to then do on the session thread (may be empty). */
  typedef std::function<std::function<void()>()> Work;

  /** Starts `work` if nothing is running, else has it wait, replacing any work already waiting. */
  void submit( Work work )
  {
    assert( work );
    if( m_running )
      m_pending = std::move( work );
    else
      start( std::move( work ) );
  }//submit(...)

  /** Drops the work waiting, if any; work already running still finishes. */
  void dropPending()
  {
    m_pending = nullptr;
  }

  /** Waits, up to `max_wait`, for the work running, if any, to return. */
  void waitForRunning( const std::chrono::seconds max_wait ) const
  {
    if( !m_running || !m_running_future.valid() )
      return;

    try
    {
      if( m_running_future.wait_for( max_wait ) != std::future_status::ready )
        cerr << "ShieldingSourceDisplay::SerialWorkQueue: timed out waiting for work on a worker thread;"
                " proceeding anyway." << endl;
    }catch( std::exception &e )
    {
      cerr << "ShieldingSourceDisplay::SerialWorkQueue: error waiting for work: " << e.what() << endl;
    }
  }//waitForRunning(...)

private:
  void start( Work work )
  {
    Wt::WServer * const server = Wt::WServer::instance();
    Wt::WApplication * const app = Wt::WApplication::instance();
    // A Wt::Test::WTestEnvironment (tests, the stdio MCP server) has a server, but holds the session
    //  lock throughout, so nothing posted to the session would ever run.
    if( !server || !app || app->environment().isTest() )
    {
      const std::function<void()> on_session = run( work );
      if( on_session )
        on_session();
      return;
    }//if( no server to run it on )

    m_running = true;
    const std::weak_ptr<SerialWorkQueue> self = shared_from_this();
    const string sessionid = app->sessionId();
    const auto task = std::make_shared<std::packaged_task<void()>>( [self, sessionid, work](){
      // `run` lets nothing escape, so the queue always hears that the work is done.
      const std::function<void()> on_session = run( work );
      Wt::WServer * const server = Wt::WServer::instance();
      if( server )
        server->post( sessionid, [self, on_session](){
          const std::shared_ptr<SerialWorkQueue> queue = self.lock();
          if( queue )
            queue->finished( on_session );
          if( Wt::WApplication::instance() )
            wApp->triggerUpdate();
        } );
    } );
    m_running_future = task->get_future().share();
    boost::asio::post( server->ioService(), [task](){ (*task)(); } );
  }//start(...)

  static std::function<void()> run( const Work &work )
  {
    try
    {
      return work();
    }catch( std::exception &e )
    {
      cerr << "ShieldingSourceDisplay::SerialWorkQueue: work threw: " << e.what() << endl;
    }catch( ... )
    {
      cerr << "ShieldingSourceDisplay::SerialWorkQueue: work threw an unknown exception" << endl;
    }
    return nullptr;
  }//run(...)

  /** Session thread: the work started last has returned. */
  void finished( const std::function<void()> &on_session )
  {
    m_running = false;
    if( m_pending )
    {
      Work next = std::move( m_pending );
      m_pending = nullptr;
      start( std::move( next ) );
    }

    if( on_session )
      on_session();
  }//finished(...)

  bool m_running = false;
  Work m_pending;
  std::shared_future<void> m_running_future;
};//class ShieldingSourceDisplay::SerialWorkQueue


struct ShieldingSourceDisplay::ChartEval
{
  /** The value of #m_chartEvalGeneration it was asked for at. */
  std::size_t generation = 0;

  /** Why the model could not be evaluated; empty if it was. */
  std::string error;

  /** The chi2 function and parameter values evaluated; null for fit results. */
  std::shared_ptr<GammaInteractionCalc::ShieldingSourceChi2Fcn> fcn;
  std::vector<double> params;

  /** What the chart shows. */
  std::shared_ptr<const ShieldingSourceFitCalc::ModelFitResults> results;

  /** For #serialize. */
  std::optional<ShieldingSourceDisplayState::Chi2Elements> chi2;
};//struct ShieldingSourceDisplay::ChartEval


struct ShieldingSourceDisplay::FitLaunch
{
  /** Cancels the fit: now if its chi2 function exists, else as soon as it does - the fit then stops at
   its first evaluation, as one cancelled while running does. */
  void cancel()
  {
    std::lock_guard<std::mutex> lock( m_mutex );
    m_cancelled = true;
    if( m_fcn )
      m_fcn->cancelFit();
  }

  /** Any thread: the fit's chi2 function, once built. */
  void setFcn( const std::shared_ptr<GammaInteractionCalc::ShieldingSourceChi2Fcn> &fcn )
  {
    std::lock_guard<std::mutex> lock( m_mutex );
    m_fcn = fcn;
    if( m_cancelled && m_fcn )
      m_fcn->cancelFit();
  }

  std::shared_ptr<GammaInteractionCalc::ShieldingSourceChi2Fcn> fcn() const
  {
    std::lock_guard<std::mutex> lock( m_mutex );
    return m_fcn;
  }

  bool cancelled() const
  {
    std::lock_guard<std::mutex> lock( m_mutex );
    return m_cancelled;
  }

private:
  mutable std::mutex m_mutex;
  bool m_cancelled = false;
  std::shared_ptr<GammaInteractionCalc::ShieldingSourceChi2Fcn> m_fcn;
};//struct ShieldingSourceDisplay::FitLaunch


WT_DECLARE_WT_MEMBER
(ShowChi2Info, Wt::JavaScriptFunction, "ShowChi2Info",
function(id,info)
{
  var d = document.createElement('div');
  d.id = id + 'inf';
  d.className = 'ChartMouseOverInfo';
  d.innerHTML = info;
  document.getElementById(id).appendChild(d);
}
);


namespace
{
  class StringDownloadResource : public Wt::WResource
  {
    ShieldingSourceDisplay *m_display;
    Wt::WApplication *m_app;
    
  public:
    StringDownloadResource( ShieldingSourceDisplay *display )
      : WResource(), m_display( display ), m_app( WApplication::instance() )
    {
      assert( m_app );

      // Have Wt hold the session lock across handleRequest instead of dropping it for us: by
      //  default `WResource::handle` unlocks before invoking us, so the session thread can be
      //  inside `~WResource`'s `beingDeleted()` - waiting on our use-count - while we block
      //  acquiring the lock it holds.  That is a deadlock.  Free: the `WApplication::UpdateLock`
      //  in handleRequest already spanned the whole body, so this only moves it earlier.
      setTakesUpdateLock( true );
    }
    
    virtual ~StringDownloadResource()
    {
      beingDeleted();
    }
    
    virtual void handleRequest( const Wt::Http::Request &request,
                               Wt::Http::Response &response )
    {
      WApplication::UpdateLock lock( m_app );
      
      if( !lock )
      {
        log("error") << "Failed to WApplication::UpdateLock in StringDownloadResource.";
        response.out() << "Error grabbing application lock to form StringDownloadResource resource; please report to InterSpec@sandia.gov.";
        response.setStatus(500);
        assert( 0 );
        return;
      }//if( !lock )
      
      // "<foreground file name>.act.shield.xml" - like ".drf.xml" for detector efficiencies.
      string filename;
      InterSpec * const viewer = InterSpec::instance();
      const shared_ptr<SpecMeas> foreground = viewer ? viewer->measurment( SpecUtils::SpectrumType::Foreground ) : nullptr;
      if( foreground )
        filename = SpecUtils::filename( foreground->filename() );
      const string extension = SpecUtils::file_extension( filename );
      if( !extension.empty() && (extension.size() < filename.size()) )
        filename = filename.substr( 0, filename.size() - extension.size() );
      for( char &c : filename )
      {
        if( string( "\\/:?\"<>|*" ).find( c ) != string::npos )
          c = '_';
      }
      if( filename.empty() )
        filename = "activity_shielding_fit";
      suggestFileName( filename + ".act.shield.xml", ContentDisposition::Attachment );
      response.setMimeType( "application/xml" );
      if( !m_display )
        return;
      rapidxml::xml_document<char> doc;
      m_display->serialize( &doc );
      rapidxml::print( response.out(), doc, 0 );
    }
  };//class StringDownloadResource


  /** Display delegate for the Activity/Shielding peaks table's "Nuclide" column: renders a small
   colored swatch (the peak's line color, from PeakModel::kPeakLineColor) followed by the nuclide
   text.  Display-only - nuclide assignment is edited in the main Peak Manager, and the design
   shows the peaks here as read-only selection rows.
   */
  class PeakNuclideSwatchDelegate : public Wt::WAbstractItemDelegate
  {
    std::shared_ptr<PeakModel> m_peakModel;
  public:
    PeakNuclideSwatchDelegate( std::shared_ptr<PeakModel> peakModel )
      : Wt::WAbstractItemDelegate(), m_peakModel( peakModel ){}

    virtual std::unique_ptr<Wt::WWidget> update( Wt::WWidget *widget,
                                                 const Wt::WModelIndex &index,
                                                 Wt::WFlags<Wt::ViewItemRenderFlag> flags ) override
    {
      Wt::WText *text = dynamic_cast<Wt::WText *>( widget );
      std::unique_ptr<Wt::WWidget> created;
      if( !text )
      {
        auto t = std::make_unique<Wt::WText>();
        t->setTextFormat( Wt::TextFormat::XHTML );
        text = t.get();
        created = std::move( t );
      }//if( !text )

      if( !index.isValid() )
      {
        text->setText( "" );
        return created;
      }

      const std::string nuc = Wt::asString( index.data() ).toUTF8();

      std::string colorCss;
      if( m_peakModel )
      {
        const Wt::WModelIndex colIdx = m_peakModel->index( index.row(), PeakModel::kPeakLineColor );
        const Wt::cpp17::any colAny = colIdx.isValid() ? m_peakModel->data( colIdx ) : Wt::cpp17::any();
        if( colAny.has_value() )
          colorCss = Wt::asString( colAny ).toUTF8();
      }//if( m_peakModel )

      std::string html;
      if( !colorCss.empty() )
        html += "<span class=\"PeakSwatch\" style=\"background:" + Wt::Utils::htmlEncode(colorCss) + "\"></span>";
      html += Wt::Utils::htmlEncode( nuc );
      text->setText( Wt::WString::fromUTF8(html) );

      text->setToolTip( Wt::asString( index.data( Wt::ItemDataRole::ToolTip ) ) );

      std::string sc = "PeakNucCell";
      if( flags.test( Wt::ViewItemRenderFlag::Selected ) )
        sc += " Wt-selected";
      text->setStyleClass( Wt::WString::fromUTF8(sc) );

      return created;
    }//update(...)
  };//class PeakNuclideSwatchDelegate


  /** Struct that saves the ShieldingSourceDisplay state to XML, when this struct is first constructed, and then again
   when the struct destructs; it then uses these two XML states to create a undo/redo point.
   If blocks all other undo/redo step insertions until this object is destructed.
   
   You are looking at at least about 15 kb memory for each undo/redo step, just for the XML; for small things, it may be more
   efficient to not use this mechanism.
   */
  struct ShieldSourceChange
  {
    ShieldingSourceDisplay *m_display;
    string m_description;
    shared_ptr<const ShieldingSourceDisplay::ShieldingSourceDisplayState> m_pre_state;
    
    // Make sure we dont insert multiple undo/redo steps, so using a BlockUndoRedoInserts.
    unique_ptr<UndoRedoManager::BlockUndoRedoInserts> m_block;
    
    ShieldSourceChange( ShieldingSourceDisplay *display, const string &descrip )
      : m_display( display ),
        m_description( descrip ),
        m_pre_state( nullptr ),
        m_block( nullptr )
    {
      UndoRedoManager *undoRedo = UndoRedoManager::instance();
      if( undoRedo && undoRedo->canAddUndoRedoNow() )
      {
        m_block = make_unique<UndoRedoManager::BlockUndoRedoInserts>();
        
        try
        {
          // Without the chi values: #deSerialize does not use them, and they cost a model evaluation.
          ShieldingSourceDisplay::ShieldingSourceDisplayState state = m_display->serialize( false );
          m_pre_state = make_shared<ShieldingSourceDisplay::ShieldingSourceDisplayState>( std::move(state) );
        }catch( std::exception &e )
        {
          passMessage( "Error adding undo step for " + m_description + ": "
                      + string(e.what()), WarningWidget::WarningMsgHigh );
          m_pre_state.reset(); //JIC
        }
      }
    }//ShieldSourceChange
    
    
    void doSerialization( std::string &xmldoc )
    {
      try
      {
        rapidxml::xml_document<char> doc;
        m_display->serialize( &doc );
        rapidxml::print( std::back_inserter(xmldoc), doc, rapidxml::print_no_indenting );
      }catch( std::exception &e )
      {
        passMessage( "Error adding undo step for " + m_description + ": "
                    + string(e.what()), WarningWidget::WarningMsgHigh );
        xmldoc.clear(); //jic
      }
    }//void doSerialization( std::string &xmldoc )
    
    
    static void doDeSerialization( ShieldingSourceDisplay *display,
                                   const shared_ptr<const ShieldingSourceDisplay::ShieldingSourceDisplayState> state )
    {
      if( !display || !state )
        throw logic_error( "Error with input logic" );
      
      display->cancelModelFitWithNoUpdate();
      
      display->deSerialize( *state, ShieldingSourceDisplay::DeserializeOptions::UpdatePeaksUseForFittingFromState );
    }//static void doDeSerialization( ShieldingSourceDisplay *display, const shared_ptr<const string> xml_doc )
    
    
    ~ShieldSourceChange()
    {
      UndoRedoManager *undoRedo = UndoRedoManager::instance();
      if( !m_display || !m_pre_state || !undoRedo )
        return;
      
      shared_ptr<const ShieldingSourceDisplay::ShieldingSourceDisplayState> post_state;
      try
      {
        ShieldingSourceDisplay::ShieldingSourceDisplayState state = m_display->serialize( false );
        post_state = make_shared<ShieldingSourceDisplay::ShieldingSourceDisplayState>( std::move(state) );
      }catch( std::exception &e )
      {
        passMessage( "Error adding undo/redo step for " + m_description + ": "
                    + string(e.what()), WarningWidget::WarningMsgHigh );
        return;
      }
      
      const string descrip = std::move( m_description );
      const shared_ptr<const ShieldingSourceDisplay::ShieldingSourceDisplayState> pre_state = m_pre_state;
      
      if( (*pre_state) == (*post_state) )
      {
        Wt::log("debug") << "ShieldSourceChange: no changes found; not inserting undo/redo step";
        return;
      }
      
      // Now need to remove the block to inserting undo/redo steps
      m_block.reset();
      
      //cout << "Adding undo/redo step will take approx "
      //     << (m_description.size() + pre_doc->size() + post_doc->size())
      //     << " bytes of memory" << endl;
      
      auto undo = [pre_state, descrip](){
        ShieldingSourceDisplay *display = InterSpec::instance()->shieldingSourceFit();
        if( !display || !pre_state )
          return;
        
        try
        {
          doDeSerialization( display, pre_state );
        }catch( std::exception &e )
        {
          passMessage( "Error undoing " + descrip + ": " + string(e.what()),
                      WarningWidget::WarningMsgHigh );
        }
      };
      
      auto redo = [post_state, descrip](){
        ShieldingSourceDisplay *display = InterSpec::instance()->shieldingSourceFit();
        if( !display || !post_state )
          return;
        
        try
        {
          doDeSerialization( display, post_state );
        }catch( std::exception &e )
        {
          passMessage( "Error redoing" + descrip + ": " + string(e.what()),
                      WarningWidget::WarningMsgHigh );
        }
      };
      
      undoRedo->addUndoRedoStep( std::move(undo), std::move(redo), descrip );
    }//~ShieldSourceChange()
    
    ShieldSourceChange( const ShieldSourceChange & ) = delete; // non construction-copyable
    ShieldSourceChange &operator=( const ShieldSourceChange & ) = delete; // non copyable
  };//struct ShieldSourceChange
}//namespace



SourceFitModel::SourceFitModel( std::shared_ptr<PeakModel> peakModel,
                                const bool sameAgeIsotopes )
  : WAbstractItemModel(),
    m_sortOrder( Wt::SortOrder::Ascending ),
    m_sortColumn( kIsotope ),
    m_peakModel( peakModel ),
    m_sameAgeForIsotopes( sameAgeIsotopes ),
    m_det_type( DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic ),
    m_photopeak_cluster_sigma( 1.25 )
{
  auto interspec = InterSpec::instance();
  if( !interspec )
  {
    m_displayCuries = true;
  }else
  {
    interspec->useMessageResourceBundle( "ShieldingSourceDisplay" ); //jic
    m_displayCuries = !UserPreferences::preferenceValue<bool>( "DisplayBecquerel", interspec );
    interspec->preferences()->addCallbackWhenChanged( "DisplayBecquerel",
                                          this, &SourceFitModel::displayUnitsChanged );
  }//if( !interspec ) / else
  
  peakModel->rowsAboutToBeRemoved().connect( this, &SourceFitModel::peakModelRowsRemovedCallback );
  peakModel->rowsInserted().connect( this, &SourceFitModel::peakModelRowsInsertedCallback );
  peakModel->dataChanged().connect( this, &SourceFitModel::peakModelDataChangedCallback );
  peakModel->modelReset().connect( this, &SourceFitModel::peakModelResetCallback );
  repopulateIsotopes();
}//SourceFitModel(...)


SourceFitModel::~SourceFitModel()
{
  //nothing to do here
}//~SourceFitModel()


void SourceFitModel::displayUnitsChanged( bool useBq )
{
  //cout << "in SourceFitModel::displayUnitsChanged" << endl;
  try
  {
    if( useBq == m_displayCuries )
    {
      m_displayCuries = !useBq;
      const int nrow = rowCount();
      if( nrow > 0 )
        dataChanged().emit( createIndex(0,0,nullptr), createIndex(nrow-1,kNumColumns-1,nullptr) );
    }
  }catch( std::exception &e )
  {
    //Shouldnt ever happen, but print a little something out JIC
    cerr << "SourceFitModel::displayUnitsChanged: Failed to convert boost any: " << e.what() << endl;
  }
  
  //cout << "m_displayCuries is now: " << m_displayCuries << endl;
}//void SourceFitModel::displayUnitsChanged( Wt::cpp17::any value )


const std::vector<ShieldingSourceFitCalc::SourceFitDef> &SourceFitModel::underlyingData() const
{
  return m_nuclides;
}


void SourceFitModel::setUnderlyingData( const std::vector<ShieldingSourceFitCalc::SourceFitDef> &input_data )
{
  auto blocker = make_shared<UndoRedoManager::BlockUndoRedoInserts>();
  
  const vector<ShieldingSourceFitCalc::SourceFitDef> orig_rows = m_nuclides;
  
  vector<ShieldingSourceFitCalc::SourceFitDef> data;
  shared_ptr<const deque<PeakModel::PeakShrdPtr>> peaks = m_peakModel->peaks();
  const size_t npeaks = peaks ? peaks->size() : size_t(0);
  for( ShieldingSourceFitCalc::SourceFitDef in : input_data )
  {
    bool hasNuc = false;
    for( size_t i = 0; i < npeaks; ++i )
    {
      const auto &p = (*peaks)[i];
      if( p->useForShieldingSourceFit() && (in.nuclide == p->parentNuclide()) )
      {
        hasNuc = true;
        break;
      }
    }//for( size_t i = 0; i < npeaks; ++i )
    
    if( hasNuc )
      data.push_back( in );
  }//for( const ShieldingSourceFitCalc::SourceFitDef &in : input_data )
  
  ShieldingSourceFitCalc::reassign_age_definers( data, input_data );
  
  std::sort( begin(data), end(data),
             [this]( const ShieldingSourceFitCalc::SourceFitDef &lhs,
                     const ShieldingSourceFitCalc::SourceFitDef &rhs ){
               return SourceFitModel::compare( lhs, rhs, m_sortColumn, m_sortOrder );
             } );
  
  
  if( data.empty() && m_nuclides.empty() )
    return;
  
  const bool changingNumRows = (data.size() != m_nuclides.size());
  
  if( changingNumRows && m_nuclides.size() )
  {
    const int lastrow = static_cast<int>(m_nuclides.size() - 1);
    beginRemoveRows( WModelIndex(), 0, lastrow );
    m_nuclides.clear();
    endRemoveRows();
  }//if( changingNumRows && m_nuclides.size() )
  
  if( data.empty() )
    return;
  
  if( changingNumRows )
  {
    beginInsertRows( WModelIndex(), 0, static_cast<int>(data.size() - 1) );
    m_nuclides = data;
    endInsertRows();
  }else
  {
    m_nuclides = data;
    const WModelIndex topLeft = index( 0, 0 );
    const WModelIndex bottomRight = index( static_cast<int>(data.size() - 1), columnCount() - 1 );
    dataChanged().emit( topLeft, bottomRight );
  }
  
  blocker.reset();
  
  UndoRedoManager *undoRedo = UndoRedoManager::instance();
  if( undoRedo && undoRedo->canAddUndoRedoNow() )
  {
    auto undo = [orig_rows](){
      InterSpec *viewer = InterSpec::instance();
      ShieldingSourceDisplay *srcfit = viewer ? viewer->shieldingSourceFit() : nullptr;
      SourceFitModel *srcmodel = srcfit ? srcfit->sourceFitModel() : nullptr;
      if( srcmodel )
        srcmodel->setUnderlyingData( orig_rows );
    };
    
    auto redo = [data](){
      InterSpec *viewer = InterSpec::instance();
      ShieldingSourceDisplay *srcfit = viewer ? viewer->shieldingSourceFit() : nullptr;
      SourceFitModel *srcmodel = srcfit ? srcfit->sourceFitModel() : nullptr;
      if( srcmodel )
        srcmodel->setUnderlyingData( data );
    };
    
    undoRedo->addUndoRedoStep( undo, redo, "Update Shielding/Source nuclide info" );
  }//if( undoRedo && !undoRedo->isInUndoOrRedo() )
}//void setUnderlyingData( std::vector<ShieldingSourceFitCalc::SourceFitDef> &data )


void SourceFitModel::setDetectorType( const DetectorPeakResponse::EffGeometryType det_type )
{
  if( m_det_type == det_type )
    return;
  
  m_det_type = det_type;
  headerDataChanged().emit( Orientation::Horizontal,
                           static_cast<int>(kActivity), static_cast<int>(kActivity) );
  
  if( !m_nuclides.empty() )
  {
    int col = static_cast<int>(kActivity);
    const WModelIndex act_first = index( 0, col );
    const WModelIndex act_second = index( static_cast<int>(m_nuclides.size()-1), col );
    dataChanged().emit(act_first, act_second);
    
    col = static_cast<int>(kActivityUncertainty);
    const WModelIndex uncert_first = index( 0, col );
    const WModelIndex uncert_second = index( static_cast<int>(m_nuclides.size()-1), col );
    dataChanged().emit(uncert_first, uncert_second);
    
    switch( det_type )
    {
      case DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic:
      case DetectorPeakResponse::EffGeometryType::FarFieldAbsolute:
        break;
        
      case DetectorPeakResponse::EffGeometryType::FixedGeomTotalAct:
      case DetectorPeakResponse::EffGeometryType::FixedGeomActPerCm2:
      case DetectorPeakResponse::EffGeometryType::FixedGeomActPerM2:
      case DetectorPeakResponse::EffGeometryType::FixedGeomActPerGram:
      {
        for( const ShieldingSourceFitCalc::SourceFitDef &iso : m_nuclides )
        {
          switch( iso.sourceType )
          {
            case ShieldingSourceFitCalc::ModelSourceType::Point:
              break;
              
            case ShieldingSourceFitCalc::ModelSourceType::Intrinsic:
            case ShieldingSourceFitCalc::ModelSourceType::Trace:
              setSourceType( iso.nuclide, ShieldingSourceFitCalc::ModelSourceType::Point );
              break;
          }//switch( iso.sourceType )
        }//for( loop over m_nuclides )
        
        break;
      }//case Fixed Geometry
    }//switch( det_type )
  }//if( !m_nuclides.empty() )
}//void setDetectorType( const int detector_EffGeometryType )


DetectorPeakResponse::EffGeometryType SourceFitModel::detType() const
{
  return m_det_type;
}

int SourceFitModel::numNuclides() const
{
  return static_cast<int>( m_nuclides.size() );
}//int numNuclides() const


int SourceFitModel::row( const SandiaDecay::Nuclide *nuclide ) const
{
  if( !nuclide )
    return -1;

  const int nrow = static_cast<int>( m_nuclides.size() );
  for( int i = 0; i < nrow; ++i )
    if( m_nuclides[i].nuclide == nuclide )
      return i;
  return -1;
}//int row( const SandiaDecay::Nuclide *nuclide ) const;


int SourceFitModel::nuclideIndex( const SandiaDecay::Nuclide *nuc ) const
{
  for( size_t i = 0; i < m_nuclides.size(); ++i )
    if( m_nuclides[i].nuclide == nuc )
      return static_cast<int>(i);
  throw std::runtime_error( "SourceFitModel::nuclideIndex with invalid nuclide (" + (nuc ? nuc->symbol : string("null")) + ")" );
  return -1;
}//int nuclideNumber( const SandiaDecay::Nuclide *nuc ) const


const SandiaDecay::Nuclide *SourceFitModel::nuclide( int nuc ) const
{
  if( nuc<0 || nuc>=static_cast<int>(m_nuclides.size()) )
    throw std::runtime_error( "SourceFitModel: called with invalid index" );
  return m_nuclides[nuc].nuclide;
}//const SandiaDecay::Nuclide *nuclide( int nuc ) const


double SourceFitModel::activity( int nuc ) const
{
  if( nuc<0 || nuc>=static_cast<int>(m_nuclides.size()) )
    throw std::runtime_error( "SourceFitModel: called with invalid index" );
  return m_nuclides[nuc].activity;
}//double activity( int nuc ) const

double SourceFitModel::activityUncert( int nuc ) const
{
  if( nuc<0 || nuc>=static_cast<int>(m_nuclides.size()) )
    throw std::runtime_error( "SourceFitModel: called with invalid index" );
  return m_nuclides[nuc].activityUncertainty.value_or(-1.0);
}//double activityUncert( int nuc ) const


bool SourceFitModel::fitActivity( int nuc ) const
{
  if( (nuc < 0) || (nuc >= static_cast<int>(m_nuclides.size())) )
    throw std::runtime_error( "SourceFitModel: called with invalid index" );
  
  switch( m_nuclides[nuc].sourceType )
  {
    case ShieldingSourceFitCalc::ModelSourceType::Point:
    case ShieldingSourceFitCalc::ModelSourceType::Trace:
      return m_nuclides[nuc].fitActivity;
      
    case ShieldingSourceFitCalc::ModelSourceType::Intrinsic:
      return false;
  }//switch( m_nuclides[nuc].sourceType )
  
  assert( 0 );
  return false;
}//bool fitActivity( int nuc ) const


double SourceFitModel::age( int nuc ) const
{
  if( nuc<0 || nuc>=static_cast<int>(m_nuclides.size()) )
    throw std::runtime_error( "SourceFitModel: called with invalid index" );
  return m_nuclides[nuc].age;
}//double age( int nuc ) const


double SourceFitModel::ageUncert( int nuc ) const
{
  if( nuc<0 || nuc>=static_cast<int>(m_nuclides.size()) )
    throw std::runtime_error( "SourceFitModel: called with invalid index" );
  return m_nuclides[nuc].ageUncertainty.value_or(-1.0);
}//double ageUncert( int nuc ) const


bool SourceFitModel::fitAge( int nuc ) const
{
  if( nuc<0 || nuc>=static_cast<int>(m_nuclides.size()) )
    throw std::runtime_error( "SourceFitModel: called with invalid index" );
  
  const ShieldingSourceFitCalc::SourceFitDef &iso = m_nuclides[nuc];
  if( !iso.fitAge )
    return false;

  // A nuclide whose age is defined by another nuclide just follows the flag it was given
  const bool own_age = (ShieldingSourceFitCalc::age_definer( iso ) == iso.nuclide);
  return !own_age || ageFitPossible( nuc );
}//bool fitAge( int nuc ) const

#if( INCLUDE_ANALYSIS_TEST_SUITE )
boost::optional<double> SourceFitModel::truthActivity( int nuc ) const
{
  if( nuc<0 || nuc>=static_cast<int>(m_nuclides.size()) )
    throw std::runtime_error( "SourceFitModel: called with invalid index" );
  return m_nuclides[nuc].truthActivity;
}

boost::optional<double> SourceFitModel::truthActivityTolerance( int nuc ) const
{
  if( nuc<0 || nuc>=static_cast<int>(m_nuclides.size()) )
    throw std::runtime_error( "SourceFitModel: called with invalid index" );
  return m_nuclides[nuc].truthActivityTolerance;
}

boost::optional<double> SourceFitModel::truthAge( int nuc ) const
{
  if( nuc<0 || nuc>=static_cast<int>(m_nuclides.size()) )
    throw std::runtime_error( "SourceFitModel: called with invalid index" );
  return m_nuclides[nuc].truthAge;
}

boost::optional<double> SourceFitModel::truthAgeTolerance( int nuc ) const
{
  if( (nuc < 0) || (nuc >= static_cast<int>(m_nuclides.size())) )
    throw std::runtime_error( "SourceFitModel: called with invalid index" );
  return m_nuclides[nuc].truthAgeTolerance;
}
#endif  //#if( INCLUDE_ANALYSIS_TEST_SUITE )


const SandiaDecay::Nuclide *SourceFitModel::ageDefiningNuclide(
                                  const SandiaDecay::Nuclide *dependantNuc ) const
{
  const int nuc = nuclideIndex( dependantNuc );
  if( (nuc < 0) || (nuc >= static_cast<int>(m_nuclides.size())) )
    throw std::runtime_error( "SourceFitModel: called with invalid index" );
  
  if( m_nuclides[nuc].ageDefiningNuc )
    return m_nuclides[nuc].ageDefiningNuc;
  return m_nuclides[nuc].nuclide;
}//bool ageDefiningNuclide( int nuc ) const

AgeSensitivity::AgeConstraint SourceFitModel::ageConstraint( int row ) const
{
  if( (row < 0) || (row >= static_cast<int>(m_nuclides.size())) )
    throw std::runtime_error( "SourceFitModel: called with invalid index" );

  vector<const PeakDef *> peaks;
  const std::shared_ptr<const std::deque<PeakModel::PeakShrdPtr>> all_peaks
                                              = m_peakModel ? m_peakModel->peaks() : nullptr;
  if( all_peaks )
  {
    for( const PeakModel::PeakShrdPtr &peak : *all_peaks )
      peaks.push_back( peak.get() );
  }

  const SandiaDecay::Nuclide * const definer = ShieldingSourceFitCalc::age_definer( m_nuclides[row] );
  return ShieldingSourceFitCalc::shared_age_constraint( definer, m_nuclides, peaks,
                                                        m_photopeak_cluster_sigma, -1.0 );
}//AgeSensitivity::AgeConstraint ageConstraint( int row ) const


bool SourceFitModel::ageFitPossible( int row ) const
{
  if( (row < 0) || (row >= static_cast<int>(m_nuclides.size())) )
    throw std::runtime_error( "SourceFitModel: called with invalid index" );

  const ShieldingSourceFitCalc::SourceFitDef &iso = m_nuclides[row];
  if( !ageIsSettable(iso) || (ShieldingSourceFitCalc::age_definer(iso) != iso.nuclide) )
    return false;

  // Peaks too weak to determine the age well still allow fitting it (with a caution in the tooltip, and
  //  after the fit); only peaks that can't determine it at all don't.
  const AgeSensitivity::AgeConstraint constraint = ageConstraint( row );
  return !constraint.no_sensitivity && !constraint.structurally_degenerate;
}//bool ageFitPossible( int row ) const


std::optional<double> SourceFitModel::ageLowerLimit( int row ) const
{
  if( (row < 0) || (row >= static_cast<int>(m_nuclides.size())) )
    throw std::runtime_error( "SourceFitModel: called with invalid index" );

  const int def_row = this->row( ShieldingSourceFitCalc::age_definer( m_nuclides[row] ) );
  return (def_row >= 0) ? m_nuclides[def_row].ageLowerLimit : m_nuclides[row].ageLowerLimit;
}//std::optional<double> ageLowerLimit( int row ) const


void SourceFitModel::setPhotopeakClusterSigma( const double sigma )
{
  if( sigma == m_photopeak_cluster_sigma )
    return;

  m_photopeak_cluster_sigma = sigma;
  emitAgeColumnsChanged();
}//void setPhotopeakClusterSigma( const double sigma )


void SourceFitModel::emitAgeColumnsChanged()
{
  static_assert( (kFitAge < kAge) && (kAge - kFitAge) <= 2, "Age columns expected to be adjacent" );
  if( !m_nuclides.empty() )
  {
    // (The column as an int: a literal row of 0 could also be a null nuclide, of the other `index`.)
    const int last_row = static_cast<int>( m_nuclides.size() ) - 1;
    dataChanged().emit( index( 0, static_cast<int>(kFitAge) ), index( last_row, static_cast<int>(kAge) ) );
  }
}//void emitAgeColumnsChanged()


bool SourceFitModel::ageIsSettable( const ShieldingSourceFitCalc::SourceFitDef &iso ) const
{
  return iso.nuclide ? !PeakDef::ageSetNotAllowed( iso.nuclide ) : false;
}


ShieldingSourceFitCalc::ModelSourceType SourceFitModel::sourceType( int nuc ) const
{
  if( nuc<0 || nuc>=static_cast<int>(m_nuclides.size()) )
    throw std::runtime_error( "SourceFitModel: called with invalid index" );
  
  return m_nuclides[nuc].sourceType;
}//ModelSourceType sourceType( int nuc ) const



bool SourceFitModel::isVolumetricSource( int nuc ) const
{
  if( nuc<0 || nuc>=static_cast<int>(m_nuclides.size()) )
    throw std::runtime_error( "SourceFitModel: called with invalid index" );
  
  switch( m_nuclides[nuc].sourceType )
  {
    case ShieldingSourceFitCalc::ModelSourceType::Point:
      return false;
      
    case ShieldingSourceFitCalc::ModelSourceType::Intrinsic:
    case ShieldingSourceFitCalc::ModelSourceType::Trace:
      return true;
  }//switch( m_nuclides[nuc].sourceType )
  
  assert( 0 );
  return false;
}//bool isVolumetricSource(...)


void SourceFitModel::setSharedAgeNuclide( const SandiaDecay::Nuclide *dependantNuc,
                                           const SandiaDecay::Nuclide *definingNuc )
{
  const int row = nuclideIndex( dependantNuc );
  if( row < 0 )
    return;
  
  if( PeakDef::ageSetNotAllowed( dependantNuc ) )
    definingNuc = nullptr;
  
  if( definingNuc )
  {
    const int definingRow = nuclideIndex( definingNuc );
    if( definingRow < 0 )
      throw runtime_error( "SourceFitModel::setSharedAgeNuclide: defining"
                           " nuclide must also be in the model" );
  }//if( definingNuc )
 
  if( definingNuc == dependantNuc )
    definingNuc = nullptr;
  
  ShieldingSourceFitCalc::SourceFitDef &iso = m_nuclides[row];
  if( iso.ageDefiningNuc == definingNuc )
    return;
  
  if( definingNuc && dependantNuc && (definingNuc->atomicNumber != dependantNuc->atomicNumber) )
    throw runtime_error( "SourceFitModel::setSharedAgeNuclide: dependant and"
                         " defining nuclides must have same atomic number" );
  
  iso.ageDefiningNuc = definingNuc;
  dataChanged().emit( createIndex(row,kFitAge,(void *)0),
                      createIndex(row,kAgeUncertainty,(void *)0) );
}//void makeAgeFitable( const SandiaDecay::Nuclide *nuc, bool fit )


void SourceFitModel::setSourceType( const SandiaDecay::Nuclide *nuc, ShieldingSourceFitCalc::ModelSourceType type )
{
  const int nrows = static_cast<int>( m_nuclides.size() );

  for( int row = 0; row < nrows; ++row )
  {
    ShieldingSourceFitCalc::SourceFitDef &iso = m_nuclides[row];

    if( iso.nuclide && (iso.nuclide==nuc) )
    {
      if( iso.sourceType != type )
      {
        iso.sourceType = type;
        dataChanged().emit( createIndex(row,0,nullptr), createIndex(row,columnCount()-1,nullptr) );
        return;
      }
    }//if( this is the nuclide we want )
  }//for( const ShieldingSourceFitCalc::SourceFitDef &iso : m_nuclides )
}//void setSourceType( const SandiaDecay::Nuclide *nuc, ShieldingSourceFitCalc::ModelSourceType type )


void SourceFitModel::setUseSameAgeForIsotopes( bool useSame )
{
  if( m_sameAgeForIsotopes == useSame )
    return;

  m_sameAgeForIsotopes = useSame;
  
  if( !m_sameAgeForIsotopes )
  {
    for( size_t i = 0; i < m_nuclides.size(); ++i )
      setSharedAgeNuclide( m_nuclides[i].nuclide, nullptr );
    return;
  }//if( !m_sameAgeForIsotopes )
  
  shareAgesOfIsotopes();
}//void setUseSameAgeForIsotopes( bool useSame )


void SourceFitModel::shareAgesOfIsotopes()
{
  //construct map from element number to isotopes being fit for
  //if there is more than one isotope, choose the youngest age to assign to
  //all of the isotopes.  Do the assignment and update the chart
  typedef map< int, vector<const SandiaDecay::Nuclide *> > ElToNucMap_t;
  ElToNucMap_t elToNucMap;
  
  for( const ShieldingSourceFitCalc::SourceFitDef &n : m_nuclides )
  {
    if( n.nuclide )
      elToNucMap[n.nuclide->atomicNumber].push_back( n.nuclide );
  }
  
  for( const ElToNucMap_t::value_type &vt : elToNucMap )
  {
    const vector<const SandiaDecay::Nuclide *> &nucs = vt.second;
    if( nucs.size() < 2 )
    {
      if( !nucs.empty() )
        setSharedAgeNuclide( nucs[0], nullptr );
      continue;
    }
    
    bool fitAgeWanted = false;
    size_t minIndex = 0, numSharingAge = 0, numAges = 0;
    double minAge = std::numeric_limits<double>::infinity();
    for( size_t i = 0; i < nucs.size(); ++i )
    {
      const SandiaDecay::Nuclide *nuc = nucs[i];
      if( PeakDef::ageSetNotAllowed( nuc ) )
      {
        setSharedAgeNuclide( nuc, nullptr ); // jic, I guess, but not really needed, probably
        continue;
      }
      
      numSharingAge += 1;
      if( ageDefiningNuclide( nuc ) != nuc )
        continue;  //It has the age of another one of `nucs`
      
      numAges += 1;
      const int ind = nuclideIndex( nuc );
      const double thisage = age( ind );
      if( thisage < minAge )
      {
        minIndex = i;
        minAge = thisage;
      }//if( age < minAge )
      
      fitAgeWanted = (fitAgeWanted || fitAge(ind));
    }//for( const SandiaDecay::Nuclide *nuc : nucs )
    
    if( (numSharingAge > 1) && (numAges == 1) )
      continue;  //They already share an age
    
    for( size_t i = 0; i < nucs.size(); ++i )
    {
      const SandiaDecay::Nuclide *nuc = nucs[i];
      if( PeakDef::ageSetNotAllowed( nuc ) )
        continue;
        
      if( numSharingAge < 2 )
      {
        setSharedAgeNuclide( nuc, nullptr );
      }else if( i == minIndex )
      {
        WModelIndex ind = index( nuc, SourceFitModel::kFitAge );
        setData( ind, fitAgeWanted );
        ind = index( nuc, SourceFitModel::kAgeUncertainty );
        setData( ind, Wt::cpp17::any() );
        setSharedAgeNuclide( nuc, NULL );
      }else
      {
        setSharedAgeNuclide( nuc, nucs[minIndex] );
      }//if( i == 0 )
    }//for( const SandiaDecay::Nuclide *nuc : nucs )
  }//for( const ElToNucMap_t::value_type &vt : elToNucMap )
}//void shareAgesOfIsotopes()


void SourceFitModel::insertPeak( const PeakShrdPtr peak )
{
  if( !peak )
  {  //probably wont ever happen
    cerr << "SourceFitModel::insertPeak(...)\n\tNot a valid row being added" << endl;
    return;
  }//if( !peak )

  const SandiaDecay::Nuclide *nuclide = peak->parentNuclide();
  if( !nuclide )
    return;
  
  if( !peak->useForShieldingSourceFit() )
    return;

  for( const ShieldingSourceFitCalc::SourceFitDef &iso : m_nuclides )
    if( iso.nuclide == peak->parentNuclide() )
      return;

  ShieldingSourceFitCalc::SourceFitDef newIso;
  newIso.activity = 0.001*PhysicalUnits::curie;
  newIso.fitActivity = true;
  newIso.nuclide = peak->parentNuclide();
  newIso.age = PeakDef::defaultDecayTime( newIso.nuclide );
  newIso.ageDefiningNuc = nullptr;
  newIso.fitAge = false;
  
  std::map<const SandiaDecay::Nuclide *, ShieldingSourceFitCalc::SourceFitDef>::iterator oldval
                                    = m_previousResults.find( newIso.nuclide );
  if( oldval != m_previousResults.end() )
  {
    const ShieldingSourceFitCalc::SourceFitDef &oldIso = oldval->second;
    newIso.activity = oldIso.activity;
    newIso.fitActivity = oldIso.fitActivity;
    newIso.age = oldIso.age;
    newIso.fitAge = oldIso.fitAge;
    
    m_previousResults.erase( oldval );
  }//if( m_previousResults.count(newIso.nuclide) )
  
  if( m_previousResults.size() > 100 )
    m_previousResults.clear();
  
  if( m_sameAgeForIsotopes && ageIsSettable(newIso) )
  {
    vector<size_t> thisElementIndexs;
    for( size_t i = 0; i < m_nuclides.size(); ++i )
    {
      const ShieldingSourceFitCalc::SourceFitDef &iso = m_nuclides[i];
      if( ageIsSettable(iso) && (iso.nuclide->atomicNumber == newIso.nuclide->atomicNumber) )
      {
        thisElementIndexs.push_back( i );
        if( !iso.ageDefiningNuc )
          newIso.ageDefiningNuc = iso.nuclide;
      }
    }//for( const ShieldingSourceFitCalc::SourceFitDef &iso : m_nuclides )
    
    if( !newIso.ageDefiningNuc && !thisElementIndexs.empty() )
    {
      const ShieldingSourceFitCalc::SourceFitDef &previso = m_nuclides[thisElementIndexs[0]];
      newIso.ageDefiningNuc = previso.nuclide;
      //There is a slight hickup with emitting a datachanged and then inserting
      //  a row; if there wasnt this hickup, it would be nice to use the below
//      if( newIso.age < previso.age )
//        setSharedAgeNuclide( previso.nuclide, newIso.nuclide );
//      else
//        newIso.ageDefiningNuc = previso.nuclide;
    }//if( !newIso.ageDefiningNuc && !thisElementIndexs.empty() )
  }//if( m_sameAgeForIsotopes && ageIsSettable(newIso) )
  
  
  
  std::vector<ShieldingSourceFitCalc::SourceFitDef>::iterator pos;
  const Columns sortColumn = m_sortColumn;
  const Wt::SortOrder sortOrder = m_sortOrder;
  pos = std::lower_bound( m_nuclides.begin(), m_nuclides.end(), newIso,
                          [sortColumn, sortOrder]( const ShieldingSourceFitCalc::SourceFitDef &a,
                                                   const ShieldingSourceFitCalc::SourceFitDef &b ){
                            return SourceFitModel::compare( a, b, sortColumn, sortOrder );
                          } );

  const int row = static_cast<int>( pos - m_nuclides.begin() );
  beginInsertRows( WModelIndex(), row, row );
  m_nuclides.insert( pos, newIso );
  endInsertRows();
}//void SourceFitModel::insertPeak( const PeakShrdPtr peak )


void SourceFitModel::peakModelRowsInsertedCallback( Wt::WModelIndex /*parent*/,
                                                     int firstRow, int lastRow )
{
//  if( firstRow != lastRow )
//  {
//    WStringStream msg;
//    msg << "SourceFitModel::peakModelRowsInsertedCallback(...)"
//            " first row should equal last row: "
//         << firstRow << " != " << lastRow;
//    cerr << msg.str() << endl;
//    throw std::runtime_error( msg.str() );
//  }//if( firstRow != lastRow )

  for( int row = firstRow; row <= lastRow; ++row )
  {
    const PeakShrdPtr peak = m_peakModel->peak( m_peakModel->index(row,0) );
    if( peak && peak->parentNuclide() )
      insertPeak( peak );
   }//for( int row = firstRow; row <= lastRow; ++row )

  // A peak added for a nuclide already in the model can change whether its age can be fit
  emitAgeColumnsChanged();
}//void peakModelRowsInsertedCallback(...)


void SourceFitModel::removeNuclideRow( const int row )
{
  const ShieldingSourceFitCalc::SourceFitDef removed = m_nuclides.at( row );
  m_previousResults[removed.nuclide] = removed;
  
  beginRemoveRows( WModelIndex(), row, row );
  m_nuclides.erase( begin(m_nuclides) + row );
  
  // Before telling the views, as they get the age of a nuclide from the one that defines it
  ShieldingSourceFitCalc::reassign_age_definers( m_nuclides, {removed} );
  endRemoveRows();
}//void removeNuclideRow( const int row )


void SourceFitModel::peakModelRowsRemovedCallback( Wt::WModelIndex /*index*/,
                                                    int firstRow, int lastRow )
{
  if( m_nuclides.empty() )
    return;

  vector<PeakShrdPtr> livingPeaks;
  const int nrow = m_peakModel->rowCount();
  
//  for( int row = firstRow; row <= lastRow; ++row )
  for( int row = 0; row < nrow; ++row )
  {
    if( row >= firstRow && row <= lastRow )
      continue;

    const PeakShrdPtr peak = m_peakModel->peak( m_peakModel->index(row,0) );

    if( !peak )
    {  //probably wont ever happen
      cerr << "SourceFitModel::peakModelRowsRemovedCallback(...)\n\tNot a valid row being removed" << endl;
      continue;
    }//if( !peak )

    livingPeaks.push_back( peak );
  }//for( int row = firstRow; row <= lastRow; ++row )
  
  vector<const SandiaDecay::Nuclide *> removed;
  
  for( int row = firstRow; row <= lastRow; ++row )
  {
    const PeakShrdPtr peak = m_peakModel->peak( m_peakModel->index(row,0) );

    if( !peak )
      continue;

    const SandiaDecay::Nuclide *nuc = peak->parentNuclide();

    // Only nuclides with a peak used for the fit are in this model
    if( !nuc || !peak->useForShieldingSourceFit() )
      continue;

    bool shouldRemove = true;
    for( PeakShrdPtr p : livingPeaks )
    {
      if( (p != peak) && (p->parentNuclide() == nuc) && p->useForShieldingSourceFit() )
      {
        shouldRemove = false;
        break;
      }//if( another peak of the nuclide is used )
    }//for( PeakShrdPtr p : livingPeaks )

    if( !shouldRemove )
      continue;

    if( std::find(removed.begin(), removed.end(), nuc) != removed.end() )
      continue;

    size_t index = m_nuclides.size();
    for( size_t i = 0; i < index; ++i )
      if( m_nuclides[i].nuclide == peak->parentNuclide() )
        index = i;
    
    if( index == m_nuclides.size() )
    {
      cerr << "SourceFitModel::peakModelRowsRemovedCallback(...)\n\tSerious logic error, fix this ish" << endl;
      cerr << "m_nuclides.size()=" << m_nuclides.size()
           << ", m_peakModel->npeaks()=" << m_peakModel->npeaks()
           << " nuc->symbol=" << nuc->symbol << endl;
      continue;
    }//if( index == m_nuclides.size() )

    removed.push_back( nuc );
    removeNuclideRow( static_cast<int>(index) );
  }//for( int row = firstRow; row <= lastRow; ++row )

  // Removing a peak can change whether the age of the remaining nuclides can be fit
  emitAgeColumnsChanged();
}//void peakModelRowsRemovedCallback( Wt::WModelIndex index, int firstRow, int lastRow )


bool is_within( int a, int start, int end )
{
  return (a>=start && a<=end);
}


void SourceFitModel::peakModelDataChangedCallback( Wt::WModelIndex topLeft,
                                                    Wt::WModelIndex bottomRight )
{
  const PeakModel::Columns colstart = PeakModel::Columns( topLeft.column() );
  const PeakModel::Columns colend = PeakModel::Columns( bottomRight.column() );
  const bool changedIso = is_within( PeakModel::kIsotope, colstart, colend);
  const bool changedFit = is_within( PeakModel::kUseForShieldingSourceFit, colstart, colend);
  
  const bool dirty = (changedIso || changedFit);
  
  if( !dirty )
  {
    const bool changedPhotoPeak
                    = is_within( PeakModel::kPhotoPeakEnergy, colstart, colend);
    const bool changedAmp = is_within( PeakModel::kAmplitude, colstart, colend);
    
    //Not dirty as far as this SourceFitModel is concerned, but as a convience
    //  to things hooked to this model, lets see if we chould redraw the chi2
    //  chart, and if do, emit a dataChanged() signal to indicate this.
    if( changedAmp || changedPhotoPeak )
    {
      try
      {
        cerr << "topLeft.isValid()=" << topLeft.isValid() << endl;
        const PeakModel::PeakShrdPtr peak = m_peakModel->peak(topLeft);
        cerr << "!!peak=" << !!peak << endl;
        if( !!peak )
          cerr << "peak->useForShieldingSourceFit()=" << peak->useForShieldingSourceFit() << endl;
        
        const bool beingUsed = (!!peak && peak->useForShieldingSourceFit());
        if( beingUsed )
        {
          dataChanged().emit( WModelIndex(), WModelIndex() );
          emitAgeColumnsChanged();  //peak significance can change whether age can be fit
        }
      }catch(...)
      {
        cerr << "Unexpected exception" << endl;
      }
    }//if( peak amplitude changed )
    
    return;
  }//if( !dirty )

  set<const SandiaDecay::Nuclide *> prenucs, postnucs;
  
  vector<const SandiaDecay::Nuclide *> preisotopes, postisotopes;
  for( const ShieldingSourceFitCalc::SourceFitDef &ifs : m_nuclides )
  {
    prenucs.insert( ifs.nuclide );
    preisotopes.push_back( ifs.nuclide );
  }
  
  const size_t npreisotopes = m_nuclides.size();
  
  repopulateIsotopes();
  
  for( const ShieldingSourceFitCalc::SourceFitDef &ifs : m_nuclides )
  {
    postnucs.insert( ifs.nuclide );
    postisotopes.push_back( ifs.nuclide );
  }
  
  
  if( m_sameAgeForIsotopes && (prenucs != postnucs) )
  {
    vector<const SandiaDecay::Nuclide *> addednucs;
    for( const SandiaDecay::Nuclide *nuc : postisotopes )
    {
      if( !std::count(preisotopes.begin(),preisotopes.end(),nuc) )
        addednucs.push_back( nuc );
    }
    
    for( const SandiaDecay::Nuclide *nuc : addednucs )
    {
      if( PeakDef::ageSetNotAllowed( nuc ) )
        continue;
      
      // The youngest age is used, but not a default instead of what the user may have entered: if there already were nuclides of
      //  the element, only theirs count, and of these only the ones that are shown (i.e., not of ones that share another age).
      const auto was_used = [&]( const ShieldingSourceFitCalc::SourceFitDef &ifs ) -> bool {
        return ageIsSettable(ifs) && (ifs.nuclide->atomicNumber == nuc->atomicNumber) && prenucs.count(ifs.nuclide)
               && (ShieldingSourceFitCalc::age_definer(ifs) == ifs.nuclide);
      };
      const bool any_were_used = std::any_of( begin(m_nuclides), end(m_nuclides), was_used );
      
      const SandiaDecay::Nuclide *defining = NULL;
      double minage = std::numeric_limits<double>::infinity();
      
      for( ShieldingSourceFitCalc::SourceFitDef &ifs : m_nuclides )
      {
        if( ageIsSettable(ifs)
           && (ifs.age < minage)
           && (ifs.nuclide->atomicNumber == nuc->atomicNumber)
           && (!any_were_used || was_used(ifs)) )
        {
          minage = ifs.age;
          defining = ifs.nuclide;
        }
      }//for( ShieldingSourceFitCalc::SourceFitDef &ifs : m_nuclides )
      
      if( !defining )
        defining = nuc;
      
      for( ShieldingSourceFitCalc::SourceFitDef &ifs : m_nuclides )
      {
        if( ageIsSettable(ifs) && (ifs.nuclide->atomicNumber == nuc->atomicNumber) )
          setSharedAgeNuclide( ifs.nuclide, defining );
      }
    }//for( const SandiaDecay::Nuclide *nuc : addednucs )
  }//if( m_sameAgeForIsotopes && (preisotopes != postisotopes) )
  
  
  if( npreisotopes == m_nuclides.size() )
  { //No signals got emmited to update the chi2Chart, so lets check if we should
    try
    {
      const PeakModel::PeakShrdPtr &peak = m_peakModel->peak(topLeft);
      if( changedFit || (peak && peak->useForShieldingSourceFit()) )
        dataChanged().emit( index(0,0), index(rowCount()-1,columnCount()-1) );
      
    }catch(...){}
  }else
  {
    emitAgeColumnsChanged();
  }//if( npreisotopes == m_nuclides.size() ) / else
  
}//void peakModelDataChangedCallback(...);


void SourceFitModel::peakModelResetCallback()
{
  if( m_nuclides.empty() )
    return;

  for( const ShieldingSourceFitCalc::SourceFitDef &iss : m_nuclides )
    m_previousResults[iss.nuclide] = iss;
  
  beginRemoveRows( WModelIndex(), 0, static_cast<int>(m_nuclides.size())-1 );
  m_nuclides.clear();
  endRemoveRows();
}//void peakModelResetCallback();


void SourceFitModel::repopulateIsotopes()
{
  //go through and see if we have to delete any peaks
  vector<int> indexs_to_remove;
  const int norigoiso = static_cast<int>( m_nuclides.size() );

  for( int ison = 0; ison < norigoiso; ++ison )
  {
    ShieldingSourceFitCalc::SourceFitDef &isof = m_nuclides[ison];

    size_t numSourcePeaks = 0;
    const int npeaks = m_peakModel->rowCount();
    for( int peakn = 0; peakn < npeaks; ++peakn )
    {
      const PeakShrdPtr peak = m_peakModel->peak( m_peakModel->index(peakn,0) );

      if( (peak->parentNuclide() == isof.nuclide) && peak->useForShieldingSourceFit() )
      {
        numSourcePeaks += 1;
      }
    }//for( loop over peaks)
    
    if( numSourcePeaks == 0 )
      indexs_to_remove.push_back( ison );
  }//for( const ShieldingSourceFitCalc::SourceFitDef &isof : m_nuclides )

//  cerr << "indexs_to_remove.size()=" << indexs_to_remove.size() << endl;

  for( vector<int>::reverse_iterator iter = indexs_to_remove.rbegin();
       iter != indexs_to_remove.rend(); ++iter )
  {
    removeNuclideRow( *iter );
  }//if( found != m_peakModel->rowCount() )


  //go through and see if we have to add any peaks
  for( int peakn = 0; peakn < m_peakModel->rowCount(); ++peakn )
  {
    const PeakShrdPtr peak = m_peakModel->peak( m_peakModel->index(peakn,0) );
    if( !peak || !peak->useForShieldingSourceFit() )
       continue;

    bool found = false;
    for( const ShieldingSourceFitCalc::SourceFitDef &isof : m_nuclides )
    {
      found = (peak->parentNuclide() == isof.nuclide);
      if( found )
        break;
    }//for( const ShieldingSourceFitCalc::SourceFitDef &isof : m_nuclides )

    if( !found )
      insertPeak( peak );
  }//for( loop over peaks)
    
  // Double check that things get refreshed.
  //reset();
  layoutAboutToBeChanged().emit();
  layoutChanged().emit();
}//void SourceFitModel::repopulateIsotopes()



int SourceFitModel::columnCount( const Wt::WModelIndex & ) const
{
  return static_cast<int>( kNumColumns );
}//int columnCount( const Wt::WModelIndex & ) const


int SourceFitModel::rowCount( const Wt::WModelIndex & parent) const
{
  if (parent.isValid())
  {
    return 0;
  } //parent.isValid()
  return static_cast<int>( m_nuclides.size() );
}//int rowCount( const Wt::WModelIndex & ) const


Wt::WFlags<Wt::ItemFlag> SourceFitModel::flags( const Wt::WModelIndex &index ) const
{
  const int row = index.row();
  const int nrow = static_cast<int>( m_nuclides.size() );

  if( row>=nrow || row<0 )
    return WFlags<ItemFlag>();

  const ShieldingSourceFitCalc::SourceFitDef &iso = m_nuclides[row];

  switch( index.column() )
  {
    case kIsotope:
      break;
    case kActivity:
      switch( iso.sourceType )
      {
        case ShieldingSourceFitCalc::ModelSourceType::Point:
          return WFlags<ItemFlag>(Wt::ItemFlag::Editable);
          
        case ShieldingSourceFitCalc::ModelSourceType::Intrinsic:
        case ShieldingSourceFitCalc::ModelSourceType::Trace:
          return WFlags<ItemFlag>();
      }//switch( iso.sourceType )
      break;
      
    case kFitActivity:
      switch( iso.sourceType )
      {
        case ShieldingSourceFitCalc::ModelSourceType::Point:
          return WFlags<ItemFlag>(ItemFlag::UserCheckable);
          
        case ShieldingSourceFitCalc::ModelSourceType::Intrinsic:
        case ShieldingSourceFitCalc::ModelSourceType::Trace:
          return WFlags<ItemFlag>();
      }//switch( iso.sourceType )
      break;
      
    case kAge:
      if( !ageIsSettable(iso) && !iso.ageDefiningNuc )
        return WFlags<ItemFlag>();
      
      if( iso.ageDefiningNuc )
      {
        for( const ShieldingSourceFitCalc::SourceFitDef &isodef : m_nuclides )
        {
          if( isodef.nuclide == iso.ageDefiningNuc )
            return ageIsSettable(isodef) ? WFlags<ItemFlag>(Wt::ItemFlag::Editable) : WFlags<ItemFlag>();
        }
        return WFlags<ItemFlag>();
      }//if( iso.ageDefiningNuc )
      
      return WFlags<ItemFlag>(Wt::ItemFlag::Editable);
    case kFitAge:
//      if( iso.shieldingIsSource )
//        return WFlags<ItemFlag>();
      return WFlags<ItemFlag>(ItemFlag::UserCheckable);
    case kIsotopeMass:
      return WFlags<ItemFlag>();
    case kActivityUncertainty:
    case kAgeUncertainty:
      return WFlags<ItemFlag>();
      
#if( INCLUDE_ANALYSIS_TEST_SUITE )
    case kTruthActivity:
    case kTruthActivityTolerance:
    case kTruthAge:
    case kTruthAgeTolerance:
      return WFlags<ItemFlag>(Wt::ItemFlag::Editable);
#endif
      
    case kNumColumns:
      break;
  }//switch( section )

  return WFlags<ItemFlag>();
}//Wt::WFlags<Wt::ItemFlag> flags( const Wt::WModelIndex &index ) const




Wt::cpp17::any SourceFitModel::headerData( int section, Orientation orientation, Wt::ItemDataRole role ) const
{
  //When orientation is Horizontal, section is a column number,
  //  when orientation is Vertical, section is a row (peak) number.

  if( role == ItemDataRole::Level )
    return 0;

  if( (orientation != Orientation::Horizontal)
      || ((role != ItemDataRole::Display)
           &&  (role != Wt::ItemDataRole::ToolTip))  )
    return WAbstractItemModel::headerData( section, orientation, role );

  if( role == Wt::ItemDataRole::ToolTip )
  {
    const char *tooltip_key = nullptr;
    switch( section )
    {
      case kIsotope:             tooltip_key = "sfm-tt-header-isotope";    break;
      case kActivity:            tooltip_key = "sfm-tt-header-activity";   break;
      case kAge:                 tooltip_key = "sfm-tt-header-age";        break;
      case kFitActivity:         tooltip_key = "sfm-tt-header-fit-act";    break;
      case kFitAge:              tooltip_key = "sfm-tt-header-fit-age";    break;
      case kIsotopeMass:         tooltip_key = "sfm-tt-header-iso-mass";   break;
      case kActivityUncertainty: tooltip_key = "sfm-tt-header-act-uncert"; break;
      case kAgeUncertainty:      tooltip_key = "sfm-tt-header-age-uncert"; break;

#if( INCLUDE_ANALYSIS_TEST_SUITE )
      case kTruthActivity:
      case kTruthActivityTolerance:
      case kTruthAge:
      case kTruthAgeTolerance:
        break;
#endif
        
      case kNumColumns:
        break;
    }//switch( section )
    if( !tooltip_key )
      return Wt::cpp17::any();
    
    return Wt::cpp17::any( WString::tr(tooltip_key) );
  }//if( role == Wt::ItemDataRole::ToolTip )

  //If we're here, role==ItemDataRole::Display
  switch( section )
  {
    case kIsotope:     return Wt::cpp17::any( WString::tr("Nuclide") );
    case kActivity:
      switch( m_det_type )
      {
        case DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic:
        case DetectorPeakResponse::EffGeometryType::FarFieldAbsolute:
        case DetectorPeakResponse::EffGeometryType::FixedGeomTotalAct:
          return Wt::cpp17::any( WString::tr("Activity") );
          
        case DetectorPeakResponse::EffGeometryType::FixedGeomActPerCm2:
        case DetectorPeakResponse::EffGeometryType::FixedGeomActPerM2:
        case DetectorPeakResponse::EffGeometryType::FixedGeomActPerGram:
          return Wt::cpp17::any( WString("{1}{2}")
                            .arg( WString::tr("Activity"))
                            .arg( DetectorPeakResponse::det_eff_geom_type_postfix(m_det_type) ) );
      }//switch( m_det_type )
      assert( 0 );
      break;
      
    case kAge:         return Wt::cpp17::any( WString::tr("Age") );
    case kFitActivity: return Wt::cpp17::any( WString::tr("sfm-header-fit-act") );
    case kFitAge:      return Wt::cpp17::any( WString::tr("sfm-header-fit-age") );
    case kIsotopeMass: return Wt::cpp17::any( WString::tr("Mass") );
    case kActivityUncertainty: return Wt::cpp17::any( WString::tr("sfm-header-act-uncert") );
    case kAgeUncertainty:      return Wt::cpp17::any( WString::tr("sfm-header-age-uncert") );
#if( INCLUDE_ANALYSIS_TEST_SUITE )
    case kTruthActivity:          return Wt::cpp17::any( WString("Truth Act.") );
    case kTruthActivityTolerance: return Wt::cpp17::any( WString("Truth Act. Tol.") );
    case kTruthAge:               return Wt::cpp17::any( WString("Truth Age") );
    case kTruthAgeTolerance:      return Wt::cpp17::any( WString("Truth Age Tol.") );
#endif
    case kNumColumns:  return Wt::cpp17::any();
  }//switch( section )

  return Wt::cpp17::any();
}//headerData(...)


Wt::WModelIndex SourceFitModel::parent( const Wt::WModelIndex &index ) const
{
  return WModelIndex();
}//Wt::WModelIndex parent(...) const


Wt::cpp17::any SourceFitModel::data( const Wt::WModelIndex &index, Wt::ItemDataRole role ) const
{
  //should consider implementing ToolTipRole
  if( (role != Wt::ItemDataRole::Display) && (role != Wt::ItemDataRole::Edit) && (role != Wt::ItemDataRole::ToolTip)
     && (role != (Wt::ItemDataRole::User + 10))
    && !((role==Wt::ItemDataRole::Checked) && ((index.column()==kFitActivity) || (index.column()==kFitAge))) )
  {
    return Wt::cpp17::any();
  }

  
  const int row = index.row();
  const int column = index.column();
  const int nrows = static_cast<int>( m_nuclides.size() );
  
  if( row<0 || column<0 || column>=kNumColumns || row>=nrows )
    return Wt::cpp17::any();

  const bool extra_precision = (role == (Wt::ItemDataRole::User + 10));
  const ShieldingSourceFitCalc::SourceFitDef &isof = m_nuclides[row];

  if( role == Wt::ItemDataRole::ToolTip )
  {
    if( column == kIsotope )
    {
      WString msg = WString("{1}={2}")
                      .arg( WString::tr("T1/2") )
                      .arg( PhysicalUnitsLocalized::printToBestTimeUnits( isof.nuclide->halfLife, 2, PhysicalUnits::second ) );
      // TODO: should put in dominant photopeaks or other information here
      return Wt::cpp17::any( msg );
    }else if( (column == kAge) || (column == kFitAge) )
    {
      if( !ageIsSettable(isof) )
        return Wt::cpp17::any( WString::tr("sfm-tt-aging-not-allowed") );

      const SandiaDecay::Nuclide * const definer = ShieldingSourceFitCalc::age_definer( isof );
      const int def_row = this->row( definer );
      if( def_row < 0 )
        return Wt::cpp17::any();
      const ShieldingSourceFitCalc::SourceFitDef &def_iso = m_nuclides[def_row];

      if( def_iso.ageLowerLimit )
      {
        const string limit = AgeSensitivity::lower_limit_age_str( *def_iso.ageLowerLimit, false );
        return Wt::cpp17::any( WString::tr("sfm-tt-age-lower-limit")
                                .arg( limit )
                                .arg( PhysicalUnitsLocalized::printToBestTimeUnits( def_iso.age, 2 ) ) );
      }//if( def_iso.ageLowerLimit )

      if( def_row != row )
        return Wt::cpp17::any( WString::tr("sfm-tt-age-shared").arg( definer->symbol ) );

      // Why the option to fit age isn't shown, and when the spectrum stops changing with age
      const AgeSensitivity::AgeConstraint constraint = ageConstraint( row );
      bool group_fittable = false;
      for( const ShieldingSourceFitCalc::SourceFitDef &iso : m_nuclides )
        group_fittable |= ((ShieldingSourceFitCalc::age_definer( iso ) == definer)
                           && !PeakDef::ageFitNotAllowed( iso.nuclide ));
      WString msg;
      if( !group_fittable )
        msg = WString::tr("sfm-tt-age-not-fittable");
      else if( constraint.no_sensitivity )
        msg = WString::tr("sfm-tt-age-no-peaks");
      else if( constraint.structurally_degenerate )
        msg = WString::tr("sfm-tt-age-degenerate");
      else if( !constraint.constrainable )
        msg = WString::tr("sfm-tt-age-weak");

      const std::optional<double> saturation = AgeSensitivity::saturation_age( isof.nuclide );
      if( saturation )
      {
        const WString sat_msg = WString::tr("sfm-tt-age-saturation")
                    .arg( PhysicalUnitsLocalized::printToBestTimeUnits( *saturation, 2 ) );
        msg = msg.empty() ? sat_msg : WString("{1} {2}").arg( msg ).arg( sat_msg );
      }

      if( !msg.empty() )
        return Wt::cpp17::any( msg );
    }//if / else to determine column

    return Wt::cpp17::any();
  }//if( role == Wt::ItemDataRole::ToolTip )

  switch( column )
  {
    case kIsotope:
      return Wt::cpp17::any( WString(isof.nuclide->symbol) );
      
    case kActivity:
    {
      const double act = isof.activity;
      string ans = PhysicalUnits::printToBestActivityUnits( act, (extra_precision ? 8 : 3), m_displayCuries );
      ans += DetectorPeakResponse::det_eff_geom_type_postfix(m_det_type);
      
      // We'll require the uncertainty to be non-zero to show it - 1 micro-bq is an arbitrary cutoff to
      //  consider anything below it zero.
      const double uncert = isof.activityUncertainty.value_or(-1.0);
      
      bool shouldHaveUncert = ( (uncert > 1.0E-6*PhysicalUnits::bq)
                               || ((uncert > 0.0) && (uncert > 1.0E-6*fabs(act)) ) );
      
      switch( isof.sourceType )
      {
        case ShieldingSourceFitCalc::ModelSourceType::Intrinsic:
          // TODO: check if dimensions are being fit - but I *think* uncert will only be >0 if this is the case - so we are good?
          break;
          
        case ShieldingSourceFitCalc::ModelSourceType::Trace:
          // TODO: check if activity is being fit, and if not, then if dimensions are being fit - but I *think* uncert will only be >0 if one of these is the case anyway - so we are good?
          break;
          
        case ShieldingSourceFitCalc::ModelSourceType::Point:
          // Dont show uncertainty unless we fit for it - although in principle it should be zero, right
          if( !fitActivity(row) )
            shouldHaveUncert = false;
          break;
      }//switch( iso.sourceType )
      
      if( shouldHaveUncert )
      {
        ans += " \xC2\xB1 " + PhysicalUnits::printToBestActivityUnits( uncert, (extra_precision ? 5 : 2), m_displayCuries );
        ans += DetectorPeakResponse::det_eff_geom_type_postfix(m_det_type);
      }//if( shouldHaveUncert )
      
      return Wt::cpp17::any( WString(ans) );
    }//case kActivity:

    case kFitActivity:
    {
      switch( isof.sourceType )
      {
        case ShieldingSourceFitCalc::ModelSourceType::Point:
          return Wt::cpp17::any( isof.fitActivity );
          
        case ShieldingSourceFitCalc::ModelSourceType::Intrinsic:
        case ShieldingSourceFitCalc::ModelSourceType::Trace:
          return Wt::cpp17::any();
      }//switch( iso.sourceType )
    }//case kFitActivity:

    case kAge:
    {
//      if( isof.shieldingIsSource )
//        return Wt::cpp17::any();
      double age = 0.0, uncert = 0.0;
      const SandiaDecay::Nuclide *nuc = nullptr;
      std::optional<double> lower_limit;
      if( isof.ageDefiningNuc && (isof.ageDefiningNuc != isof.nuclide) )
      {
        const int ind = this->row( isof.ageDefiningNuc );
        if( ind >= 0 )
        {
          nuc = isof.ageDefiningNuc;
          age = m_nuclides[ind].age;
          lower_limit = m_nuclides[ind].ageLowerLimit;
          if( ageIsSettable(m_nuclides[ind]) && fitAge(ind) )
            uncert = m_nuclides[ind].ageUncertainty.value_or(-1.0);
        }else
        {
          nuc = isof.nuclide;
          age = isof.age;
          lower_limit = isof.ageLowerLimit;
          if( ageIsSettable(isof) && fitAge(row) )
            uncert = isof.ageUncertainty.value_or(-1.0);
          cerr << "SourceFitModel::data: ran into error when retrieving"
               << " age for a nuclide with a defining age isotope that isnt in"
               << " the model; charging on!" << endl;
        }//if( ind >= 0 )
      }else
      {
        nuc = isof.nuclide;
        age = isof.age;
        lower_limit = isof.ageLowerLimit;
        if( ageIsSettable(isof) && fitAge(row) )
          uncert = isof.ageUncertainty.value_or(-1.0);
      }//if( isof.ageDefiningNuc && (isof.ageDefiningNuc!=isof.nuclide) )
      
      if( !ageIsSettable(isof) )
        return Wt::cpp17::any( WString::tr("NA") );

      // A fitted age that is only a lower limit is shown like "60+ y"; editing still gets the number
      if( lower_limit && (role == Wt::ItemDataRole::Display) )
        return Wt::cpp17::any( WString::fromUTF8( AgeSensitivity::lower_limit_age_str( *lower_limit ) ) );
      
      string ans = PhysicalUnitsLocalized::printToBestTimeUnits( age, (extra_precision ? 8 : 2) );
      if( uncert > 0.0 )
        ans += " \xC2\xB1 " + PhysicalUnitsLocalized::printToBestTimeUnits( uncert, (extra_precision ? 8 : 1) );
      
      return Wt::cpp17::any( WString(ans) );
    }//case kAge:

    case kFitAge:
    {
//      if( isof.shieldingIsSource )
//        return Wt::cpp17::any();
      // Only offer fitting the age if the peaks used can constrain it
      if( !ageFitPossible( row ) )
        return Wt::cpp17::any();
      
      return Wt::cpp17::any( isof.fitAge );
    }//case kFitAge:

    case kIsotopeMass:
    {
      const double act = isof.activity;
      const double mass_grams = act / isof.nuclide->activityPerGram();

      if( IsInf(mass_grams) || IsNan(mass_grams) )
        return Wt::cpp17::any();

      return Wt::cpp17::any( WString(PhysicalUnits::printToBestMassUnits(mass_grams,(extra_precision ? 8 : 3),1.0)) );
    }//case kIsotopeMass:

    case kActivityUncertainty:
    {
      if( !isof.activityUncertainty || (isof.activityUncertainty.value() <= 0.0) )
        return Wt::cpp17::any();
      
      const double act = isof.activityUncertainty.value();
      string ans = PhysicalUnits::printToBestActivityUnits( act, (extra_precision ? 8 : 2), m_displayCuries );
      ans += DetectorPeakResponse::det_eff_geom_type_postfix(m_det_type);
      
      return Wt::cpp17::any( WString(ans) );
    }//case kActivityUncertainty:

    case kAgeUncertainty:
    {
      if( (!ageIsSettable(isof)) || !isof.ageUncertainty || (isof.ageUncertainty.value() <= 0.0) )
        return Wt::cpp17::any();
      const string ans = PhysicalUnitsLocalized::printToBestTimeUnits( isof.ageUncertainty.value(), (extra_precision ? 8 : 2) );
      return Wt::cpp17::any( WString(ans) );
    }//case kAgeUncertainty:

#if( INCLUDE_ANALYSIS_TEST_SUITE )
    case kTruthActivity:
    {
      if( !isof.truthActivity )
        return Wt::cpp17::any();
      
      string ans = PhysicalUnits::printToBestActivityUnits( *isof.truthActivity, (extra_precision ? 8 : 4), m_displayCuries );
      ans += DetectorPeakResponse::det_eff_geom_type_postfix(m_det_type);
      
      return Wt::cpp17::any( WString(ans) );
    }
      
    case kTruthActivityTolerance:
    {
      if( !isof.truthActivityTolerance )
        return Wt::cpp17::any();
      string ans = PhysicalUnits::printToBestActivityUnits( *isof.truthActivityTolerance, (extra_precision ? 8 : 4), m_displayCuries );
      ans += DetectorPeakResponse::det_eff_geom_type_postfix(m_det_type);
      
      return Wt::cpp17::any( WString(ans) );
    }
      
    case kTruthAge:
    {
      if( !isof.truthAge )
        return Wt::cpp17::any();
      const string ans = PhysicalUnitsLocalized::printToBestTimeUnits( *isof.truthAge, (extra_precision ? 8 : 4) );
      return Wt::cpp17::any( WString(ans) );
    }
      
    case kTruthAgeTolerance:
    {
      if( !isof.truthAgeTolerance )
        return Wt::cpp17::any();
      const string ans = PhysicalUnitsLocalized::printToBestTimeUnits( *isof.truthAgeTolerance, (extra_precision ? 8 : 4) );
      return Wt::cpp17::any( WString(ans) );
    }
#endif  //#if( INCLUDE_ANALYSIS_TEST_SUITE )
      
    case kNumColumns:
      return Wt::cpp17::any();
  }//switch( column )

  return Wt::cpp17::any();
}//Wt::cpp17::any data(...) const


Wt::WModelIndex SourceFitModel::index( int row, int column,
                                        const Wt::WModelIndex &/*parent*/ ) const
{
  return WAbstractItemModel::createIndex( row, column, (void *)0 );
}//Wt::WModelIndex index(...) const



WModelIndex SourceFitModel::index( const SandiaDecay::Nuclide *nuc,
                                       SourceFitModel::Columns column ) const
{
  const int nrow = static_cast<int>( m_nuclides.size() );
  for( int row = 0; row < nrow; ++row )
    if( m_nuclides[row].nuclide == nuc )
      return index( row, column );
  return WModelIndex();
}//WModelIndex index(...) const


WModelIndex SourceFitModel::index( const string &symbol,
                                   SourceFitModel::Columns column ) const
{
  const int nrow = static_cast<int>( m_nuclides.size() );
  for( int row = 0; row < nrow; ++row )
    if( m_nuclides[row].nuclide && (m_nuclides[row].nuclide->symbol == symbol) )
      return index( row, column );
  return WModelIndex();
}//WModelIndex index(...) const


bool SourceFitModel::setData( const Wt::WModelIndex &index, const Wt::cpp17::any &value, Wt::ItemDataRole role )
{
  try
  {
    if( !index.isValid() )
      return false;

    if( (role != Wt::ItemDataRole::Edit) && (role != Wt::ItemDataRole::Checked) )
      return false;

    const int row = index.row();
    const int column = index.column();
    const int nrows = static_cast<int>( m_nuclides.size() );

#if( INCLUDE_ANALYSIS_TEST_SUITE )
    if( !value.has_value() )
    {
      switch( SourceFitModel::Columns(column) )
      {
        case kTruthActivity:
        case kTruthActivityTolerance:
        case kTruthAge:
        case kTruthAgeTolerance:
        case kActivityUncertainty:
        case kAgeUncertainty:
          break;
        default:
          return false;
      }//switch( column )
    }//if( !value.has_value() )
#else
    if( !value.has_value() && (column != kAgeUncertainty) && (column != kActivityUncertainty) )
      return false;
#endif  //#if( INCLUDE_ANALYSIS_TEST_SUITE )
    
    
    if( (row < 0) || (column < 0) || (column >= kNumColumns) || (row >= nrows) )
      return false;
    
    if( (role == Wt::ItemDataRole::Checked) && (column != kFitActivity) && (column != kFitAge) )
      return false;
    
    // In principle we should only let (role == Wt::ItemDataRole::Checked) allow to change this value,
    //  but it doesnt seem any harm in also allowing EditRole (the default value for the fcn call)
    //  affect this value, as long as a bool is passed in.
    bool boolean_val = false;
    if( (column == kFitActivity) || (column == kFitAge) )
    {
      if( value.type() != typeid(bool) )
        return false;
      
      boolean_val = Wt::cpp17::any_cast<bool>( value );
    }//if( (column==kFitActivity) || (column==kFitAge) )

    const WString txt_val = asString( value );
    string utf_str = txt_val.toUTF8();

    if( (column != kFitActivity) && (column != kFitAge) && (column != kActivityUncertainty) && txt_val.empty() )
      return false;

    // filter out the +- and everything after.
    if( (column == kActivity) || (column == kIsotopeMass) || (column == kAge) )
    {
      const auto pos = utf_str.find( "\xC2\xB1" );
      if( pos != string::npos )
        utf_str = utf_str.substr(0, pos);
    }//if( we might have the +- )
    
    ShieldingSourceFitCalc::SourceFitDef &iso = m_nuclides[row];
    
    
    // To facilitate undo/redo we could grab value for the row/column we are changing, and then
    //  set things back, but if we do this we will lose uncertainty, and maybe other stuff; we
    //  could work around this, but instead for the moment we will just copy all the data
#define SOURCE_FIT_MODEL_FULL_COPY_UNDO_REDO 1
#if( SOURCE_FIT_MODEL_FULL_COPY_UNDO_REDO )
    const auto prev_data = make_shared<const vector<ShieldingSourceFitCalc::SourceFitDef>>( m_nuclides );
#else
    const Wt::cpp17::any prev_value = SourceFitModel::data( index, Wt::ItemDataRole::User + 10 );
    const Wt::cpp17::any new_value = value;
#endif
    

    //If were here, all is fine
    switch( column )
    {
      case kIsotope:
        return false;
        
      case kActivity:
      {
        iso.activity = PhysicalUnits::stringToActivity( utf_str );
        
        if( iso.activityUncertainty && (iso.activityUncertainty.value() > 0.0) ) // For activity we will emit the whole row changed below
          iso.activityUncertainty.reset();
      
        break;
      }//case kActivity:

      case kFitActivity:
        iso.fitActivity = boolean_val;
      break;

      case kAge:
      {
        if( !ageIsSettable(iso) )
        {
          break;
        }else
        {
          const double hl = (iso.nuclide ? iso.nuclide->halfLife : -1.0);
          iso.age = PhysicalUnitsLocalized::stringToTimeDurationPossibleHalfLife( utf_str, hl );
          iso.ageLowerLimit.reset();

          if( iso.ageUncertainty && (iso.ageUncertainty.value() > 0.0) )
          {
            iso.ageUncertainty.reset();
            WModelIndex uncertIndex = createIndex(row, kAgeUncertainty,(void *)0);
            dataChanged().emit( uncertIndex, uncertIndex );
          }//if( iso.ageUncertainty had value )
          
          if( m_sameAgeForIsotopes )
          {
            const SandiaDecay::Nuclide *ageNuc = iso.ageDefiningNuc ? iso.ageDefiningNuc : iso.nuclide;
            assert( ageNuc );
            
            for( size_t i = 0; i < m_nuclides.size(); ++i )
            {
              const int thisrow = static_cast<int>(i);
              
              if( (m_nuclides[i].ageDefiningNuc == ageNuc) || (m_nuclides[i].nuclide == ageNuc) )
              {
                const bool had_uncert = m_nuclides[i].ageUncertainty.has_value();
                m_nuclides[i].age = iso.age;
                m_nuclides[i].ageUncertainty.reset();
                m_nuclides[i].ageLowerLimit.reset();
                
                WModelIndex ind = createIndex( thisrow, kAge, (void *)0 );
                if( thisrow != row )  // We'll emit for 'row' later on
                  dataChanged().emit( ind, ind );
                
                if( had_uncert )
                {
                  ind = createIndex( thisrow, kAgeUncertainty, (void *)0 );
                  dataChanged().emit( ind, ind );
                }//if( had_uncert )
              }//if( nuc.ageDefiningNuc == iso.nuclide )
            }//for( ShieldingSourceFitCalc::SourceFitDef *nuc : m_nuclides )
          }//if( m_sameAgeForIsotopes )
        }//if( decays to stable children / else )
        break;
      }//case kAge:

      case kFitAge:
        if( !ageIsSettable(iso) )
        {
          if( iso.fitAge )
            iso.fitAge = false;
          else
            return false;
        }else
        {
          if(  boolean_val == iso.fitAge )  //dont change this if we dont have to
            return false;
          iso.fitAge = boolean_val;
          if( !iso.fitAge )
            iso.ageLowerLimit.reset();
        }//if( !ageIsSettable ) / else
      break;

      case kIsotopeMass:
        cerr << "SourceFitModel::setData(...)\n\tYou shouldnt be trying to set kIsotopeMass"
             << endl;
      break;

      case kActivityUncertainty:
      {
        iso.activityUncertainty.reset();
        if( value.has_value() )
        {
          const double uncert = PhysicalUnits::stringToActivity( utf_str );
          if( uncert > 0.0 )
            iso.activityUncertainty = uncert;
        }//if( value.has_value() )
      break;
      }

      case kAgeUncertainty:
      {
        iso.ageUncertainty.reset();
        if( ageIsSettable(iso) && value.has_value() )
        {
          const double hl = (iso.nuclide ? iso.nuclide->halfLife : -1.0);
          const double parsed = PhysicalUnitsLocalized::stringToTimeDurationPossibleHalfLife( utf_str, hl );
          if( parsed > 0.0 )
            iso.ageUncertainty = parsed;
        }//if( decays to stable children / else )
        
        if( m_sameAgeForIsotopes )
        {
          for( size_t i = 0; i < m_nuclides.size(); ++i )
          {
            if( m_nuclides[i].ageDefiningNuc == iso.nuclide )
            {
              WModelIndex ind = createIndex( static_cast<int>(i), kAgeUncertainty, (void *)0);
              dataChanged().emit( ind, ind );
            }//if( nuc.ageDefiningNuc == iso.nuclide )
          }//for( ShieldingSourceFitCalc::SourceFitDef *nuc : m_nuclides )
        }//if( m_sameAgeForIsotopes )
        
        break;
      }//case kAgeUncertainty:

#if( INCLUDE_ANALYSIS_TEST_SUITE )
      case kTruthActivity:
        if( !value.has_value() )
          iso.truthActivity.reset();
        else
          iso.truthActivity = PhysicalUnits::stringToActivity( utf_str );
        break;
        
      case kTruthActivityTolerance:
        if( !value.has_value() )
          iso.truthActivityTolerance.reset();
        else
          iso.truthActivityTolerance = PhysicalUnits::stringToActivity( utf_str );
        break;
        
      case kTruthAge:
      {
        const double hl = (iso.nuclide ? iso.nuclide->halfLife : -1.0);
        if( !value.has_value() )
          iso.truthAge.reset();
        else
          iso.truthAge = PhysicalUnitsLocalized::stringToTimeDurationPossibleHalfLife( utf_str, hl );
        break;
      }
         
      case kTruthAgeTolerance:
      {
        const double hl = (iso.nuclide ? iso.nuclide->halfLife : -1.0);
        if( !value.has_value() )
          iso.truthAgeTolerance.reset();
        else
          iso.truthAgeTolerance = PhysicalUnitsLocalized::stringToTimeDurationPossibleHalfLife( utf_str, hl );
        break;
      }
#endif
        
      case kNumColumns:
        return false;
    }//switch( column )

    // We will emit that all columns have been updated, since setting activity uncert will mean
    //  we have to set activity text again (since it might have a +- entry), and similar
    {
      UndoRedoManager::BlockUndoRedoInserts block;
      dataChanged().emit( createIndex(row,0,nullptr), createIndex(row,kNumColumns-1,nullptr) );
    }
    //
    // We could be more selective and do something like:
    //if( column == kActivity )
    //  dataChanged().emit( createIndex(row,0,nullptr), createIndex(row,kNumColumns-1,nullptr) );
    //else
    //  dataChanged().emit( index, index );
    
    UndoRedoManager *undoRedo = UndoRedoManager::instance();
    if( undoRedo && undoRedo->canAddUndoRedoNow() )
    {
#if( SOURCE_FIT_MODEL_FULL_COPY_UNDO_REDO )
      const auto current_data = make_shared<const vector<ShieldingSourceFitCalc::SourceFitDef>>( m_nuclides );
      auto undo_redo = [prev_data, current_data]( const bool is_undo ){
        InterSpec *viewer = InterSpec::instance();
        ShieldingSourceDisplay *srcfit = viewer ? viewer->shieldingSourceFit() : nullptr;
        SourceFitModel *srcmodel = srcfit ? srcfit->sourceFitModel() : nullptr;
        if( !srcmodel )
          return;
        
        srcmodel->layoutAboutToBeChanged().emit();
        srcmodel->m_nuclides = *(is_undo ? prev_data : current_data);
        const SourceFitModel::Columns col = srcmodel->m_sortColumn;
        const Wt::SortOrder order = srcmodel->m_sortOrder;
        std::sort( begin(srcmodel->m_nuclides), end(srcmodel->m_nuclides),
                   [col, order]( const ShieldingSourceFitCalc::SourceFitDef &a,
                                 const ShieldingSourceFitCalc::SourceFitDef &b ){
                     return SourceFitModel::compare( a, b, col, order );
                   } );
        srcmodel->layoutChanged().emit();
      };
      undoRedo->addUndoRedoStep( [=](){ undo_redo(true); }, [=](){ undo_redo(false); },
                                "Set Shielding/Source nuclide info" );
#else
      auto undo = [prev_value,index,role](){
        InterSpec *viewer = InterSpec::instance();
        ShieldingSourceDisplay *srcfit = viewer ? viewer->shieldingSourceFit() : nullptr;
        SourceFitModel *srcmodel = srcfit ? srcfit->sourceFitModel() : nullptr;
        if( srcmodel )
          srcmodel->setData( index, prev_value, role );
      };
      
      auto redo = [new_value,index,role](){
        InterSpec *viewer = InterSpec::instance();
        ShieldingSourceDisplay *srcfit = viewer ? viewer->shieldingSourceFit() : nullptr;
        SourceFitModel *srcmodel = srcfit ? srcfit->sourceFitModel() : nullptr;
        if( srcmodel )
          srcmodel->setData( index, new_value, role );
      };
      
      undoRedo->addUndoRedoStep( undo, redo, "Set Shielding/Source nuclide info" );
  #endif
    }//if( undoRedo && !undoRedo->isInUndoOrRedo() )
    
  }catch( exception &e )
  {
    cerr << "SourceFitModel::setData(...)\n\tWarning: exception caught; what="
         << e.what() << endl;
    return false;
  }//try/catch

  return true;
}//bool setData(...)


bool SourceFitModel::compare( const ShieldingSourceFitCalc::SourceFitDef &lhs_input,
                             const ShieldingSourceFitCalc::SourceFitDef &rhs_input,
                             Columns sortColumn, Wt::SortOrder order )
{
#if( INCLUDE_ANALYSIS_TEST_SUITE )
  auto optionalLess = []( const boost::optional<double> &olhs, const boost::optional<double> &orhs) -> bool{
    if( (!olhs) != (!orhs) )
      return !olhs;
    
    if( !olhs )
      return false;
    
    return ((*olhs) < (*orhs));
  };
#endif
  
  const bool ascend = (order == Wt::SortOrder::Ascending);
  const ShieldingSourceFitCalc::SourceFitDef &lhs = ascend ? lhs_input : rhs_input;
  const ShieldingSourceFitCalc::SourceFitDef &rhs = ascend ? rhs_input : lhs_input;
  
  switch( sortColumn )
  {
    case kIsotope:     return (lhs.nuclide->symbol < rhs.nuclide->symbol);
    case kActivity:    return (lhs.activity < rhs.activity);
    case kFitActivity: return (lhs.fitActivity < rhs.fitActivity);
    case kAge:         return (lhs.age < rhs.age);
    case kFitAge:      return (lhs.fitAge < rhs.fitAge);
    case kIsotopeMass: return ((lhs.activity/lhs.nuclide->activityPerGram())
                               < (rhs.activity/rhs.nuclide->activityPerGram()) );
    case kActivityUncertainty:
    {
      const double lhs_unc = lhs.activityUncertainty.value_or(-1.0);
      const double rhs_unc = rhs.activityUncertainty.value_or(-1.0);
      return (lhs_unc < rhs_unc);
    }
    case kAgeUncertainty:
    {
      const double lhs_unc = lhs.ageUncertainty.value_or(-1.0);
      const double rhs_unc = rhs.ageUncertainty.value_or(-1.0);
      return (lhs_unc < rhs_unc);
    }
      
#if( INCLUDE_ANALYSIS_TEST_SUITE )
    case kTruthActivity:          return optionalLess( lhs.truthActivity, rhs.truthActivity );
    case kTruthActivityTolerance: return optionalLess( lhs.truthActivityTolerance, rhs.truthActivityTolerance );
    case kTruthAge:               return optionalLess( lhs.truthAge, rhs.truthAge );
    case kTruthAgeTolerance:      return optionalLess( lhs.truthAgeTolerance, rhs.truthAgeTolerance );
#endif
      
    case kNumColumns:  return false;
  }//switch( sortColumn )
  assert( 0 );
  return false;
}//bool compare(...);

void SourceFitModel::sort( int column, Wt::SortOrder order )
{
  layoutAboutToBeChanged().emit();
  m_sortOrder = order;
  m_sortColumn = Columns( column );
  const Columns sortCol = m_sortColumn;
  const Wt::SortOrder sortOrd = m_sortOrder;
  std::sort( m_nuclides.begin(), m_nuclides.end(),
             [sortCol, sortOrd]( const ShieldingSourceFitCalc::SourceFitDef &a,
                                 const ShieldingSourceFitCalc::SourceFitDef &b ){
               return SourceFitModel::compare( a, b, sortCol, sortOrd );
             } );
  layoutChanged().emit();
}//void sort(...)


const double ShieldingSourceDisplay::sm_maxInitialWindowWidth = 1024.0;


pair<ShieldingSourceDisplay *,AuxWindow *> ShieldingSourceDisplay::createWindow( InterSpec *viewer )
{
  assert( viewer );
  
  // Its fine to not call `viewer->useMessageResourceBundle( "ShieldingSourceDisplay" );` yet
  //  - just needs to be done by render time
  
  AuxWindow *window = nullptr;
  ShieldingSourceDisplay *disp = nullptr;
  
  try
  {
    const std::shared_ptr<PeakModel> peakModel = viewer->peakModel();

    window = AuxWindow::make( WString::tr("window-title-act-shield-fit"),
                           (AuxWindowProperties::SetCloseable | AuxWindowProperties::EnableResize) );
    // We have to set minimum size before calling setResizable, or else Wt's Resizable.js functions
    //  will be called first, which will then default to using the initial size as minimum allowable
    if( !viewer->isPhone() )
    {
      window->setMinimumSize( 800, 480 );
      window->setResizable( true );
    }

    window->contents()->setOffsets(WLength(0,WLength::Unit::Pixel));
    disp = window->stretcher()->addWidget( std::make_unique<ShieldingSourceDisplay>( peakModel, viewer ), 0, 0 );
    window->stretcher()->setContentsMargins(0,0,0,0);
  //    window->footer()->resize(WLength::Auto, WLength(50.0));
      
    WPushButton *closeButton = window->addCloseButtonToFooter();
    closeButton->clicked().connect(window, &AuxWindow::hide);
      
    AuxWindow::addHelpInFooter( window->footer(), "activity-shielding-dialog" );

    // Footer model controls (replace the old upper-right "..." menu): export (download),
    //  import (upload), and a single database icon whose menu does open/save/clone.
    //  createWindow() is a static member of ShieldingSourceDisplay, so it may set disp's
    //  private members directly.
    {
      const bool showToolTips = UserPreferences::preferenceValue<bool>( "ShowTooltips", viewer );
      WContainerWidget *footer = window->footer();

      // Desktop: float the model icons (export/import/database) to the left, just after the help
      //  icon, so the Close button stays the rightmost footer control (see .SsdModelFooterDesktop
      //  CSS).  Not on phone, where these same buttons live in the top app bar.
      if( !viewer->isPhone() )
        footer->addStyleClass( "SsdModelFooterDesktop" );

      WLink exportLink( disp->m_xmlDownloadResource->url() );
      exportLink.setTarget( Wt::LinkTarget::NewWindow );
#if( BUILD_AS_OSX_APP || IOS )
      // The macOS and iOS web views only download from an anchor, not a button with a link.
      WAnchor *exportAnchor = footer->addNew<WAnchor>( exportLink );
      exportAnchor->setImage( std::make_unique<WImage>( WLink("InterSpec_resources/images/download_small.svg") ) );
      exportAnchor->setStyleClass( "SsdFooterIcon" );
      disp->m_exportModelBtn = exportAnchor;
#else
      WPushButton *exportBtn = footer->addNew<WPushButton>();
      exportBtn->setStyleClass( "SsdFooterIcon" );
      exportBtn->setIcon( WLink("InterSpec_resources/images/download_small.svg") );
      exportBtn->setLink( exportLink );
      disp->m_exportModelBtn = exportBtn;
#endif
      HelpSystem::attachToolTipOn( disp->m_exportModelBtn, WString::tr("ssd-tt-export-model"), showToolTips );

      disp->m_importModelBtn = footer->addNew<WPushButton>();
      disp->m_importModelBtn->setStyleClass( "SsdFooterIcon" );
      disp->m_importModelBtn->setIcon( WLink("InterSpec_resources/images/upload_small.svg") );
      disp->m_importModelBtn->clicked().connect( disp, &ShieldingSourceDisplay::startModelUpload );
      HelpSystem::attachToolTipOn( disp->m_importModelBtn, WString::tr("ssd-tt-import-model"), showToolTips );

      // Presets, in place of the old database menu: setups saved as "<name>.act.shield.xml" files (the
      //  user's own, and from installed packages), plus - until a database upgrade writes them out as
      //  files - those saved in the database.  Nothing is saved to the database any more.
      bool use_presets = false;
#if( USE_USER_LIBRARY )
      use_presets = UserLibrary::available();
      if( use_presets )
      {
        disp->m_savePresetBtn = footer->addNew<WPushButton>();
        disp->m_savePresetBtn->setStyleClass( "SsdFooterIcon" );
        disp->m_savePresetBtn->setIcon( WLink("InterSpec_resources/images/disk.svg") );
        disp->m_savePresetBtn->clicked().connect( disp, &ShieldingSourceDisplay::startSavePreset );
        HelpSystem::attachToolTipOn( disp->m_savePresetBtn, WString::tr("ssd-tt-save-preset"), showToolTips );
      }
#endif

#if( USE_DB_TO_STORE_SPECTRA )
      // Without a user data folder (e.g., a web deployment) there are no preset files: setups are
      //  opened from, and saved to, the database as before.
      if( !use_presets )
      {
        disp->m_dbButton = footer->addNew<WPushButton>();
        disp->m_dbButton->setStyleClass( "SsdFooterIcon" );
        disp->m_dbButton->setIcon( WLink("InterSpec_resources/images/db_small.png") );
        HelpSystem::attachToolTipOn( disp->m_dbButton, WString::tr("ssd-tt-database"), showToolTips );

        disp->m_dbMenu = makePopupMenu( disp->m_dbButton );
        PopupDivMenuItem *dbItem = disp->m_dbMenu->addMenuItem( WString::tr("ssd-mi-from-db") );
        dbItem->triggered().connect( disp, &ShieldingSourceDisplay::startBrowseDatabaseModels );
        dbItem = disp->m_dbMenu->addMenuItem( WString::tr("ssd-mi-save-to-db") );
        dbItem->triggered().connect( disp, [disp](){ disp->startSaveModelToDatabase( false ); } );
        disp->m_saveAsNewModelInDb = disp->m_dbMenu->addMenuItem( WString::tr("ssd-mi-clone-db-entry") );
        disp->m_saveAsNewModelInDb->triggered().connect( disp, &ShieldingSourceDisplay::saveCloneModelToDatabase );
        disp->m_saveAsNewModelInDb->disable();
      }//if( !use_presets )
#endif //#if( USE_DB_TO_STORE_SPECTRA )

      if( use_presets )
      {
        disp->m_presetRow = footer->addNew<WContainerWidget>();
        disp->m_presetRow->addStyleClass( "SsdPresetRow" );
        WLabel *presetLabel = disp->m_presetRow->addNew<WLabel>( WString::tr("ssd-preset") );
        disp->m_presetSelect = disp->m_presetRow->addNew<WComboBox>();
        presetLabel->setBuddy( disp->m_presetSelect );
        HelpSystem::attachToolTipOn( disp->m_presetSelect, WString::tr("ssd-tt-preset"), showToolTips );
        disp->m_presetSelect->activated().connect( disp, [disp]( int ){ disp->presetSelected(); } );
        disp->refreshPresets();
        viewer->userLibraryChanged().connect( disp, &ShieldingSourceDisplay::refreshPresets );
      }//if( use_presets )
    }

    window->rejectWhenEscapePressed();
      
    //Should take lock on m_dataMeasurement->mutex_
    
    // Load the model saved for the displayed foreground samples - or if none, the model most recently
    //  used for another sample of this file, which these samples inherit (it is only saved for these
    //  samples if the user then changes it; see InterSpec::saveShieldingSourceModelToForegroundSpecMeas).
    shared_ptr<SpecMeas> meas = viewer->measurment(SpecUtils::SpectrumType::Foreground);
    const set<int> &samples = viewer->displayedSamples(SpecUtils::SpectrumType::Foreground);
    bool is_exact_state = false;
    const shared_ptr<const rapidxml::xml_document<char>> shield_source
                                        = meas ? meas->shieldingSourceModel( samples, &is_exact_state ) : nullptr;
    if( meas && is_exact_state )
      meas->markToolStateUsed( SpecMeas::ToolState::ShieldingSourceFit, samples );
      
    if( shield_source && shield_source->first_node() )
    {
      //string msg = "Will try to deserailize: \n";
      //rapidxml::print( std::back_inserter(msg), *shield_source->first_node(), 0 );
      //cout << msg << endl << endl;
      try
      {
        disp->deSerialize( shield_source->first_node(), Wt::WFlags<ShieldingSourceDisplay::DeserializeOptions>{} );
      }catch( std::exception &e )
      {
        string xmlstring;
        rapidxml::print(std::back_inserter(xmlstring), *shield_source, 0);
        stringstream debugmsg;
        debugmsg << "Error loading Shielding/Source model: "
                    "\n\tError Message: " << e.what()
                 << "\n\tModel XML: " << xmlstring;
  #if( PERFORM_DEVELOPER_CHECKS )
        log_developer_error( __func__, debugmsg.str().c_str() );
  #else
        cerr << debugmsg.str() << endl;
  #endif
        passMessage( "There was an error loading the previous shielding/source model for this file - model state is suspect!",
                      WarningWidget::WarningMsgHigh );

#if( BUILD_AS_UNIT_TEST_SUITE )
        throw;
#endif
      }
    }//if( shield_source )

    // Nothing the user did yet - constructing and loading the model dont count as changes.
    disp->markStateSaved();
    
  //    m_shieldingSourceFitWindow->resizeScaledWindow( 0.75, 0.75 );
      
    double windowWidth = viewer->renderedWidth();
    double windowHeight = viewer->renderedHeight();
    
  //    double footerheight = m_shieldingSourceFitWindow->footer()->height().value();
  //    m_shieldingSourceFitWindow->setMinimumSize( WLength(200), WLength(windowHeight) );
      
    if( (windowHeight > 110) && (windowWidth > 110) )
    {
      if( !viewer->isPhone() )
      {
        // A size of 1050px by 555px is about the smallest that renders everything nicely.
        if( (windowWidth > (1050.0/0.8)) && (windowHeight > (555.0/0.8)) )
        {
          windowWidth = 0.8*windowWidth;
          windowHeight = 0.8*windowHeight;
        }else
        {
          windowWidth = 0.9*windowWidth;
          windowHeight = 0.9*windowHeight;
        }

        // Nothing in the tool reads better for being wider than this, and on a wide monitor the
        //  scaled width just strands the content across the dialog.  Only the size the window
        //  opens at is capped - the user can still drag it wider.
        windowWidth = std::min( windowWidth, sm_maxInitialWindowWidth );

        window->resizeWindow( windowWidth, windowHeight );
      }//if( !viewer->isPhone() )

      //Give the m_shieldingSourceFitWindow a hint about what size it will be
      //  rendered at so it can decide what widgets should be rendered - acounting
      //  for borders and stuff (roughly)
      disp->initialSizeHint( windowWidth - 12, windowHeight - 28 - 50 );
    }else if( !viewer->isPhone() )
    {
      //When loading an application state that is showing this window, we may
      //  not know the window size (e.g., windowWidth==windowHeight==0), so
      //  instead skip giving the initial size hint, and instead size things
      //  client side (maybe we should just do this always?)
      window->resizeScaledWindow( 0.90, 0.90 );
    }
        
#if( INCLUDE_ANALYSIS_TEST_SUITE )
    WPushButton *setTruth = window->footer()->insertWidget( 0, std::make_unique<WPushButton>( "Set Truth Values" ) );
    setTruth->clicked().connect( disp, &ShieldingSourceDisplay::showInputTruthValuesWindow );
#endif
    
    window->centerWindow();
  //   m_shieldingSourceFitWindow->contents()->  setHeight(WLength(windowHeight));
    window->finished().connect( viewer, &InterSpec::closeShieldingSourceFit );
      
    window->WDialog::setHidden(false);
    window->show();
    window->centerWindow();

    // In live mode, fit right away rather than waiting for the first edit (construction and
    //  deserialization are deliberately ignored by markModelChanged()).  Skipped when there are no
    //  source nuclides, to not greet the user with a "No peaks" error.  The button shows
    //  "Updating…" until the results arrive.
    if( disp->autoFitEnabled() && (disp->m_sourceModel->numNuclides() > 0) )
      disp->startAutoFit();
  }catch( std::exception &e )
  {
    passMessage( WString::tr("ssd-error-create-tool").tr(e.what()), WarningWidget::WarningMsgHigh );
    
    // Wt4: `disp` is owned by window->stretcher() once added (line ~2592); deleteAuxWindow(window)
    //  below destroys it - an explicit `delete disp` would double-free.
    disp = nullptr;

    if( window )
      AuxWindow::deleteAuxWindow( window );
    window = nullptr;
  }//try / catch

  return make_pair( disp, window );
}//createWindow( InterSpec *viewer  )




/** The in-progress values `showProvisionalFitValues(...)` wrote into the GUI, and the values they
 replaced.  Widgets are observed, as the user may delete a shielding while a live fit runs.
 */
struct ShieldingSourceDisplay::ProvisionalFitDisplay
{
  /** The provisional results last shown. */
  std::shared_ptr<const ShieldingSourceFitCalc::ModelFitResults> m_shown;

  /** The source rows before the first write, and as last written. */
  std::vector<ShieldingSourceFitCalc::SourceFitDef> m_orig_sources, m_written_sources;

  struct LengthValue
  {
    Wt::Core::observing_ptr<Wt::WLineEdit> edit;
    Wt::WString orig, written;
  };
  std::vector<LengthValue> m_lengths;

  struct FloatValue
  {
    Wt::Core::observing_ptr<NativeFloatSpinBox> edit;
    float orig = 0.0f, written = 0.0f;
  };
  std::vector<FloatValue> m_floats;

  struct TraceValue
  {
    Wt::Core::observing_ptr<ShieldingSelect> select;
    Wt::Core::observing_ptr<Wt::WLineEdit> edit;   //the activity edit; only styled
    const SandiaDecay::Nuclide *nuc = nullptr;
    double orig = 0.0, orig_uncert = -1.0, written = 0.0;
  };
  std::vector<TraceValue> m_traces;

  /** If the user changed a value we wrote, it is no longer ours to put back. */
  static bool same_value( const double a, const double b )
  {
    return (a == b) || (fabs(a - b) <= 1.0E-6*std::max( fabs(a), fabs(b) ));
  }

  void set_length( Wt::WLineEdit *edit, const Wt::WString &txt )
  {
    auto pos = std::find_if( begin(m_lengths), end(m_lengths),
                             [edit]( const LengthValue &v ){ return v.edit.get() == edit; } );
    if( pos == end(m_lengths) )
    {
      m_lengths.push_back( LengthValue{ edit, edit->text(), txt } );
      pos = end(m_lengths) - 1;
      edit->addStyleClass( "SsdProvisionalVal" );
    }
    edit->setText( txt );
    pos->written = edit->text();
  }//set_length(...)

  void set_float( NativeFloatSpinBox *edit, const float value )
  {
    auto pos = std::find_if( begin(m_floats), end(m_floats),
                             [edit]( const FloatValue &v ){ return v.edit.get() == edit; } );
    if( pos == end(m_floats) )
    {
      m_floats.push_back( FloatValue{ edit, edit->value(), value } );
      pos = end(m_floats) - 1;
      edit->addStyleClass( "SsdProvisionalVal" );
    }
    edit->setValue( value );
    pos->written = edit->value();
  }//set_float(...)
};//struct ShieldingSourceDisplay::ProvisionalFitDisplay


ShieldingSourceDisplay::ShieldingSourceDisplay( std::shared_ptr<PeakModel> peakModel,
                                                InterSpec *specViewer )
  : WContainerWidget(),
    m_chi2ChartNeedsUpdating( true ),
    m_width( 0 ),
    m_height( 0 ),
    m_nResizeSinceHint( 0 ),
    m_stateNeedsSaving( false ),
    m_peakModel( peakModel ),
    m_specViewer( specViewer ),
    m_sourceModel( nullptr ),
    m_peakView( nullptr ),
    m_nuclideDisplay( nullptr ),
    m_detectorDisplay( nullptr ),
    m_distanceLabel( nullptr ),
    m_prevDistStr(),
    m_distanceEdit( nullptr ),
    m_useOffsetCheck( nullptr ),
    m_offsetLabel1( nullptr ),
    m_offsetLabel2( nullptr ),
    m_prevOffset1Str( "0 cm" ),
    m_prevOffset2Str( "0 cm" ),
    m_offsetEdit1( nullptr ),
    m_offsetEdit2( nullptr ),
    m_addShieldingBtn( nullptr ),
    m_showDiagramBtn( nullptr ),
    m_layout( nullptr ),
    m_importModelBtn( nullptr ),
    m_exportModelBtn( nullptr ),
    m_xmlDownloadResource( nullptr ),
#if( USE_DB_TO_STORE_SPECTRA )
    m_dbButton( nullptr ),
    m_dbMenu( nullptr ),
    m_saveAsNewModelInDb( nullptr ),
#endif
    m_savePresetBtn( nullptr ),
    m_presetRow( nullptr ),
    m_presetSelect( nullptr ),
    m_presetChoices(),
    m_shieldingSelects( nullptr ),
    m_geometryLabel( nullptr ),
    m_prevGeometry( GammaInteractionCalc::GeometryType::Spherical ),
    m_geometrySelect( nullptr ),
    m_fixedGeometryTxt( nullptr ),
    m_showChi2Text( nullptr ),
    m_chi2Plot( nullptr ),
    m_trendTxt( nullptr ),
    m_multiIsoPerPeak( nullptr ),
    m_clusterWidth( nullptr ),
    m_attenForAir( nullptr ),
    m_backgroundPeakSub( nullptr ),
    m_sameIsotopesAge( nullptr ),
    m_decayCorrect( nullptr ),
    m_showChiOnChart( nullptr ),
    m_optionsDiv( nullptr ),
    m_photopeak_cluster_sigma( 1.25 ),
    m_multithread_computation( true ),
    m_skipBackgroundPeakCheck( false ),
    m_showLog( nullptr ),
    m_logDiv( nullptr ),
    m_diagramDialog( nullptr ),
    m_modelUploadWindow( nullptr ),
#if( USE_DB_TO_STORE_SPECTRA )
    m_modelDbBrowseWindow( nullptr ),
    m_modelDbSaveWindow( nullptr ),
#endif
    m_fitMessage( nullptr ),
    m_fitSplitButton( nullptr ),
    m_fitModelButton( nullptr ),
    m_autoFitItem( nullptr ),
    m_manualFitItem( nullptr ),
    m_fitProgressTxt( nullptr ),
    m_cancelfitModelButton( nullptr ),
    m_phoneFitBar( nullptr ),
    m_phoneDistChip( nullptr ),
    m_phoneActStrip( nullptr ),
    m_phoneWarnPill( nullptr ),
    m_phoneTabs( nullptr ),
    m_phonePhysicalTabIndex( -1 ),
    m_autoFitTimer( nullptr ),
    m_autoFitEpoch( 0 ),
    m_fitInProgress( false ),
    m_modelNeedsFit( false ),
    m_applyingFitResults( false ),
    m_autoFitArmed( false ),
    m_lastFitWasAuto( false ),
    m_provisional{},
    m_modelChangedDuringFit( false ),
    m_provisionalStopped( false ),
    m_provisionalInteractionJS{},
    m_currentFitFcn(),
    m_currentFitLaunch(),
    m_fitQueue( std::make_shared<SerialWorkQueue>() ),
    m_chartQueue( std::make_shared<SerialWorkQueue>() ),
    m_diagramQueue( std::make_shared<SerialWorkQueue>() ),
    m_diagramLinesGeneration( 0 ),
    m_chartEvalGeneration( 0 ),
    m_chartEval()
{
  wApp->useStyleSheet( "InterSpec_resources/ShieldingSourceDisplay.css" );
  
  addStyleClass( "ShieldingSourceDisplay" );
  
  assert( m_specViewer );
  m_specViewer->useMessageResourceBundle( "ShieldingSourceDisplay" );
      
  const bool showToolTips = UserPreferences::preferenceValue<bool>( "ShowTooltips", m_specViewer );
  
  setLayoutSizeAware( true );
  const bool isotopesHaveSameAge = true;
  m_sourceModel = addChild( std::make_unique<SourceFitModel>( m_peakModel, isotopesHaveSameAge ) );
  m_peakView = new RowStretchTreeView();
  m_peakView->setRootIsDecorated	(	false); //makes the tree look like a table! :)
  
  m_peakView->setAlternatingRowColors( true );
  m_peakView->setEditTriggers( EditTrigger::SingleClicked | EditTrigger::DoubleClicked );
  // m_peakModel is a shared_ptr<PeakModel>; the view co-owns it directly (the old no-op-deleter alias
  //  was only needed when m_peakModel was a raw pointer).
  m_peakView->setModel( m_peakModel );
  m_peakView->addStyleClass( "PeakView" );

  for( PeakModel::Columns col = PeakModel::Columns(0);
       col < PeakModel::kNumColumns;
       col = PeakModel::Columns(col+1) )
  {
    switch( col )
    {
      case PeakModel::kMean: case PeakModel::kUseForShieldingSourceFit:
      case PeakModel::kPhotoPeakEnergy: case PeakModel::kIsotope:
        m_peakView->setColumnHidden( col, false );
      break;
      default:
        m_peakView->setColumnHidden( col, true );
      break;
    }//switch( col )
  }//for( loop over peak columns )

  auto dblDelagate = std::make_shared<SaveChangedOnBlurDelegate>();
  dblDelagate->setTextFormat( "%.2f" );
  m_peakView->setItemDelegateForColumn( PeakModel::kMean, dblDelagate );

  m_peakView->setColumnWidth( PeakModel::kMean, WLength(7.5,WLength::Unit::FontEx) );
  m_peakView->setColumnWidth( PeakModel::kPhotoPeakEnergy, WLength(10,WLength::Unit::FontEx) );
  m_peakView->setColumnWidth( PeakModel::kIsotope, WLength(9,WLength::Unit::FontEx) );
  m_peakView->setColumnWidth( PeakModel::kUseForShieldingSourceFit, WLength(7,WLength::Unit::FontEx) );


  // The Nuclide column shows a peak-color swatch + the nuclide name (display only; nuclide
  //  assignment is edited in the main Peak Manager).
  auto nuclideDelegate = std::make_shared<PeakNuclideSwatchDelegate>( m_peakModel );
  m_peakView->setItemDelegateForColumn( PeakModel::kIsotope, nuclideDelegate );


  // The Nuclides column is a custom per-nuclide "card" display (replacing the old MVC table
  //  view); SourceFitModel remains the single source of truth behind it.
  //  On phone, the cards become accordions that nest each nuclide's peak rows (the user toggles a
  //  peak's use-in-fit right inside the card), so the separate peak table is omitted there.
  m_nuclideDisplay = new SourceFitNuclideDisplay( m_sourceModel, m_peakModel, m_specViewer,
                                                  m_specViewer->isPhone() );

  
  m_detectorDisplay = new DetectorDisplay( m_specViewer );
  m_detectorDisplay->setInline( true );

  //this validates floating point numbers followed by a distance unit
  auto distValidator = std::make_shared<WRegExpValidator>( PhysicalUnits::sm_distanceUnitOptionalRegex );
  distValidator->setFlags( Wt::RegExpFlag::MatchCaseInsensitive );
  m_distanceLabel = new WLabel( WString::tr("distance-label") );

  m_distanceEdit = new WLineEdit( "100 cm" );
  
#if( BUILD_AS_OSX_APP || IOS )
  m_distanceEdit->setAttributeValue( "autocorrect", "off" );
  m_distanceEdit->setAttributeValue( "spellcheck", "off" );
#endif
  m_distanceEdit->setTextSize( 5 );

  m_distanceLabel->setBuddy( m_distanceEdit );
  m_distanceEdit->setValidator( distValidator );
  WidgetUtils::acceptThousandsCommas( m_distanceEdit );
  HelpSystem::attachToolTipOn( m_distanceEdit, WString::tr("ssd-tt-distance"), showToolTips );

  // Off-axis source offsets; like distances, but may be negative
  //  (the validators decimal part already allows a sign; parsing handles it).
  //  The whole row is gated behind the "Offset" checkbox, and the number of
  //  edits and their labels depend on geometry - see updateOffsetVisibility().
  m_useOffsetCheck = new WCheckBox( WString::tr("ssd-offset-check") );
  m_useOffsetCheck->setChecked( false );
  // Vertically center the label with the checkbox, like the other checkboxes (.CbNoLineBreak).  This
  //  one sits in a WGridLayout cell added with an alignment flag, so Wt positions it absolutely with
  //  an inline display:block that beats the stylesheet; .SsdOffAxisCb re-asserts the flex (see CSS).
  m_useOffsetCheck->addStyleClass( "CbNoLineBreak" );
  m_useOffsetCheck->addStyleClass( "SsdOffAxisCb" );
  HelpSystem::attachToolTipOn( m_useOffsetCheck, WString::tr("ssd-tt-offset-check"), showToolTips );

  m_offsetLabel1 = new WLabel( WString::tr("ssd-offset-spherical") );
  m_offsetLabel2 = new WLabel( WString::tr("ssd-offset-axial") );
  m_offsetEdit1 = new WLineEdit( "0 cm" );
  m_offsetEdit2 = new WLineEdit( "0 cm" );

  for( WLineEdit *edit : { m_offsetEdit1, m_offsetEdit2 } )
  {
#if( BUILD_AS_OSX_APP || IOS )
    edit->setAttributeValue( "autocorrect", "off" );
    edit->setAttributeValue( "spellcheck", "off" );
#endif
    edit->setTextSize( 5 );
    edit->setValidator( distValidator );
    WidgetUtils::acceptThousandsCommas( edit );
  }//for( both offset edits )

  m_offsetLabel1->setBuddy( m_offsetEdit1 );
  m_offsetLabel2->setBuddy( m_offsetEdit2 );
  // Per-geometry labels/tool-tips and visibility are applied by updateOffsetVisibility();
  //  start hidden (offsets off, geometry Spherical).
  m_offsetLabel1->hide();
  m_offsetLabel2->hide();
  m_offsetEdit1->hide();
  m_offsetEdit2->hide();

  m_geometryLabel = new WLabel( WString::tr("ssd-geometry-label") );
  m_geometrySelect = new WComboBox();
  
  // We want the current index of m_geometrySelect to correspond to the GeometryType enum value
  for( GeometryType type = GeometryType(0);
      type != GeometryType::NumGeometryType;
      type = GeometryType( static_cast<int>(type) + 1) )
  {
    const char *lbl_key = "";
    switch( GeometryType(type) )
    {
      case GeometryType::Spherical:      lbl_key = "ssd-geom-point";    break;
      case GeometryType::CylinderEndOn:  lbl_key = "ssd-geom-cyl-end";  break;
      case GeometryType::CylinderSideOn: lbl_key = "ssd-geom-cyl-side"; break;
      case GeometryType::Rectangular:    lbl_key = "ssd-rectangular";   break;
      case GeometryType::NumGeometryType: assert( 0 ); break;
      default: assert( 0 ); throw runtime_error(""); break;
    }//switch( GeometryType(type) )
    
    m_geometrySelect->addItem( WString::tr(lbl_key) );
  }//for( int type = 0; type < 10; ++type )
  
  m_prevGeometry = GeometryType::Spherical;
  m_geometrySelect->setCurrentIndex( static_cast<int>(GeometryType::Spherical) );
  m_geometrySelect->changed().connect( this, &ShieldingSourceDisplay::handleGeometryTypeChange );

  m_fixedGeometryTxt = new WText( WString::tr("ssd-fixed-geom-notification") );
  m_fixedGeometryTxt->hide();

  m_shieldingSelects = new WContainerWidget();
  m_shieldingSelects->setStyleClass( "ShieldingSelectContainer" );

  HelpSystem::attachToolTipOn( m_shieldingSelects, WString::tr("ssd-tt-shieldings"), showToolTips );

  // "Add shielding" footer control.  The "+" always adds a material shielding (the user can
  //  toggle it to generic); it uses the same icon/style as the "Isotopics by nuclides" tool's
  //  add button.  The "Show Diagram" link sits beside it (placed in the layout below).
  m_addShieldingBtn = new WPushButton();
  m_addShieldingBtn->setStyleClass( "AddShieldingBtn Wt-icon" );
  m_addShieldingBtn->setIcon( "InterSpec_resources/images/plus_min_black.svg" );
  HelpSystem::attachToolTipOn( m_addShieldingBtn, WString::tr("ssd-tt-add-shield"), showToolTips );
  m_addShieldingBtn->clicked().connect( this, &ShieldingSourceDisplay::doAddShielding );

  m_showDiagramBtn = new WPushButton( WString::tr("ssd-show-diagram") );
  m_showDiagramBtn->addStyleClass( "SsdLink ShowDiagramLink" );
  m_showDiagramBtn->clicked().connect( this, &ShieldingSourceDisplay::showShieldSourceDiagram );
  m_showDiagramBtn->hide();  // shown by handleShieldingChange() once there is >=1 shielding


  // The fit control is a split button: the action half performs/shows the fit, and the
  //  dropdown half lets the user choose "Live" (auto-update) vs "Manual" fitting.  We keep
  //  m_fitModelButton pointing at the action half so existing show/hide/clicked() call-sites
  //  keep working.  The Live/Manual choice is the app-level "AutoActShieldFit" preference.
  m_fitSplitButton = new WSplitButton( WString::tr("ssd-perform-fit-btn") );
  m_fitModelButton = m_fitSplitButton->actionButton();
  // Tag the split button (desktop + phone) so the state classes set in updateFitButtonState() can
  //  style it as one cohesive pill.  On phone .SsdPhone CSS applies; on desktop .FitActions CSS does.
  m_fitSplitButton->addStyleClass( "SsdFitSplit" );
  m_fitModelButton->clicked().connect( this, [this](){
    // In manual mode this performs the fit; in live mode it forces a fresh recompute.
    if( autoFitEnabled() )
      startAutoFit();
    else
      doModelFit( true, true );
  } );

  {
    // Use a plain WPopupMenu (NOT PopupDivMenu): a compact dropdown that pops up next to the
    //  button on both desktop and phone.  PopupDivMenu renders as a full-height slide-in mobile
    //  menu on phones, which is out of place for this little 2-item Live/Manual chooser.
    auto fitMenuOwner = std::make_unique<WPopupMenu>();
    WPopupMenu *fitMenu = fitMenuOwner.get();
    m_autoFitItem = fitMenu->addItem( WString::tr("ssd-fit-mode-auto") );
    m_autoFitItem->setCheckable( true );
    m_manualFitItem = fitMenu->addItem( WString::tr("ssd-fit-mode-manual") );
    m_manualFitItem->setCheckable( true );

    // Set the preference; handleAutoFitPrefChanged() reacts to an actual change.  We also call
    //  updateFitButtonState() directly so re-selecting the current mode still corrects the menu's
    //  own click-toggle (the pref-changed callback doesn't fire when the value is unchanged).
    m_autoFitItem->triggered().connect( this, [this](){
      UserPreferences::setPreferenceValue<bool>( "AutoActShieldFit", true, m_specViewer );
      updateFitButtonState();
    } );
    m_manualFitItem->triggered().connect( this, [this](){
      UserPreferences::setPreferenceValue<bool>( "AutoActShieldFit", false, m_specViewer );
      updateFitButtonState();
    } );

    // WSplitButton::setMenu takes unique_ptr<WPopupMenu> - the button owns the menu.
    m_fitSplitButton->setMenu( std::unique_ptr<WPopupMenu>( std::move(fitMenuOwner) ) );
    if( m_fitSplitButton->dropDownButton() )
      HelpSystem::attachToolTipOn( m_fitSplitButton->dropDownButton(), WString::tr("ssd-tt-fit-mode"), showToolTips );
  }

  // Debounce timer for live/auto fitting: each model change restarts it, so a flurry of edits
  //  collapses into a single (re)launch ~400 ms after the last change.
  m_autoFitTimer = addChild( std::make_unique<WTimer>() );
  m_autoFitTimer->setSingleShot( true );
  m_autoFitTimer->setInterval( std::chrono::milliseconds(400) );
  m_autoFitTimer->timeout().connect( this, &ShieldingSourceDisplay::startAutoFit );

  m_provisionalInteractionJS = std::make_unique<JSignal<>>( this, "provInteract", false );
  m_provisionalInteractionJS->connect( this, &ShieldingSourceDisplay::stopProvisionalDisplay );

  m_fitProgressTxt = new WText();
  m_fitProgressTxt->addStyleClass( "SsdFitProgress" );
  m_fitProgressTxt->hide();

  m_cancelfitModelButton = new WPushButton( WString::tr("ssd-cancel-fit") );
  m_cancelfitModelButton->clicked().connect( this, [this](){ cancelModelFit(); } );
  m_cancelfitModelButton->hide();

  // "calc. log" link, shown to the left of "Perform Model Fit"; only visible once a
  //  fit has produced results (toggled in updateChi2Chart()).
  m_showLog = new WPushButton( WString::tr("ssd-calc-log") );
  m_showLog->addStyleClass( "SsdLink CalcLogLink" );
  m_showLog->clicked().connect( this, &ShieldingSourceDisplay::showCalcLog );
  m_showLog->hide();

  // Dedicated inline message area above "Perform Model Fit" (replaces toast for this tool).
  m_fitMessage = new WText();
  m_fitMessage->setInline( false );
  m_fitMessage->addStyleClass( "FitMessage" );
  m_fitMessage->addStyleClass( "SelectableTxt" );
  m_fitMessage->hide();

  // The XML export resource the footer "Export Model" link points to (footer built in
  //  createWindow()).  Import/Export/Database controls now live in the window footer.
  m_xmlDownloadResource = addChild( std::make_unique<StringDownloadResource>( this ) );

  m_showChi2Text = new WText( WString::tr("ssd-to-small-for-chart"), TextFormat::XHTML );
  m_showChi2Text->setInline( false );
  m_showChi2Text->hide();

  m_chi2Plot = new ShieldingSourceFitPlot();
  m_chi2Plot->setContentMargins( 5, 5, 4, 5 ); //top, right, bottom, left; small bottom so the
  //  trend/toggle strip sits just under the x-axis title without a large empty gap.

  // Passive, always-current interpretation of the pull-trend chart (too much/little
  //  shielding, wrong effective atomic number).  Hidden when there is no conclusion.
  // Held here until it is handed to whichever layout the (phone / regular) branch below builds.
  auto trendTxtOwned = std::make_unique<WText>();
  m_trendTxt = trendTxtOwned.get();
  m_trendTxt->setInline( false );
  m_trendTxt->addStyleClass( "ShieldSourceTrendMsg" );
  m_trendTxt->addStyleClass( "SelectableTxt" );
  m_trendTxt->setTextFormat( TextFormat::XHTML );
  m_trendTxt->hide();
      
  // Connect to display mode change signal to update m_showChiOnChart
  m_chi2Plot->displayModeChanged().connect( this, [this]( bool showChi ){ handleChi2ChartDisplayModeChanged( showChi ); } );

#if( SHIELD_SOURCE_FIT_SHOW_UNUSED_SRC_PEAKS )
  // Not on touch devices, where tapping a point to see its tooltip would also toggle it
  m_chi2Plot->setClickToToggle( !(m_specViewer && m_specViewer->isMobile()) );
  m_chi2Plot->dataPointClicked().connect( this, &ShieldingSourceDisplay::handleChi2ChartPeakClicked );
#endif

  //The next line is kinda inefficient because if all that changed was
  //  fit activity or fit age, then we dont really need to update the chi2 chart
  m_sourceModel->dataChanged().connect( this, &ShieldingSourceDisplay::updateChi2Chart );

  //XXX -
  //  When the below is connected, the order the isotpes are added to
  //  m_sourceModel is somewhat off, so there is an issue updating the
  //  m_chi2Graphic because of a mismatch, in what isotopes are actually in
  //  m_sourceModel
  m_sourceModel->rowsInserted().connect( this, &ShieldingSourceDisplay::updateChi2Chart );
  
  //XXX - this next line causes a runtime_exception to be raised under some
  //      circumstances, causing the Chi2 chart to not be updated - leaving for
  //      now, but I'm not really sure as to the sequence of events that causes
  //      this to happen (model gets out of sync with the chi2 functions)
  m_sourceModel->rowsRemoved().connect( this, &ShieldingSourceDisplay::updateChi2Chart );

  m_sourceModel->rowsInserted().connect( this, &ShieldingSourceDisplay::addSourceIsotopesToShieldings );
  m_sourceModel->rowsAboutToBeRemoved().connect( this, &ShieldingSourceDisplay::removeSourceIsotopesFromShieldings );

  // Which nuclides are fit (and so whether point sources sit alongside a volumetric one) gates the
  //  "Create MC Eff" link.
  m_sourceModel->rowsInserted().connect( this, [this](){ updateFixedGeomMcAvailability(); } );
  m_sourceModel->rowsRemoved().connect( this, [this](){ updateFixedGeomMcAvailability(); } );
  m_sourceModel->modelReset().connect( this, [this](){ updateFixedGeomMcAvailability(); } );

  m_sourceModel->layoutChanged().connect( this, &ShieldingSourceDisplay::updateChi2Chart );
  
  m_distanceEdit->changed().connect( this, &ShieldingSourceDisplay::handleUserDistanceChange );
  m_distanceEdit->enterPressed().connect( this, &ShieldingSourceDisplay::handleUserDistanceChange );
  m_offsetEdit1->changed().connect( this, &ShieldingSourceDisplay::handleUserOffsetChange );
  m_offsetEdit1->enterPressed().connect( this, &ShieldingSourceDisplay::handleUserOffsetChange );
  m_offsetEdit2->changed().connect( this, &ShieldingSourceDisplay::handleUserOffsetChange );
  m_offsetEdit2->enterPressed().connect( this, &ShieldingSourceDisplay::handleUserOffsetChange );
  m_useOffsetCheck->changed().connect( this, &ShieldingSourceDisplay::handleOffsetCheckChange );

  m_specViewer->detectorChanged().connect( this, [this]( std::shared_ptr<DetectorPeakResponse> det ){ handleDetectorChanged( det ); } );
  m_specViewer->detectorModified().connect( this, [this]( std::shared_ptr<DetectorPeakResponse> det ){ handleDetectorChanged( det ); } );
  
  m_showChiOnChart = new SwitchCheckbox( "Mult.", "&chi;" );
  m_showChiOnChart->setChecked();
  HelpSystem::attachToolTipOn( m_showChiOnChart, WString::tr("ssd-tt-chi2-switch"),
                                  showToolTips );
  //m_showChiOnChart->setToolTip( WString::tr("ssd-tt-chi2-switch") );
  m_showChiOnChart->checked().connect( this, &ShieldingSourceDisplay::showGraphicTypeChanged );
  m_showChiOnChart->unChecked().connect( this, &ShieldingSourceDisplay::showGraphicTypeChanged );
  
  WContainerWidget *allPeaksDiv = new WContainerWidget();
  WCheckBox *allpeaks = allPeaksDiv->addNew<WCheckBox>( WString::tr("ssd-cb-all-peaks") );
  allpeaks->addStyleClass( "CbNoLineBreak AllPeaksCb" );
  allpeaks->setTristate( true );
  allpeaks->changed().connect( this, [this, allpeaks](){ toggleUseAll( allpeaks ); } );
  m_peakModel->dataChanged().connect( this, [this, allpeaks](){ updateAllPeaksCheckBox( allpeaks ); } );
  updateAllPeaksCheckBox( allpeaks ); //initialize
  
  
  m_optionsDiv = new GroupBox( WString::tr("ssd-options-title") );
  m_optionsDiv->addStyleClass( "FitOptions" );
      
  // "Interference correct" and its "grouping width" entry are logically connected, so they share
  //  one row (InterfRow): the checkbox, then "grouping width [N] σ".  (On phone this keeps them on
  //  a single line.)  ToolTips attach to the widgets directly since they only fire over the box.
  WContainerWidget *interfRow = m_optionsDiv->addNew<WContainerWidget>();
  interfRow->addStyleClass( "FitOptionsRow InterfRow" );

  m_multiIsoPerPeak = interfRow->addNew<WCheckBox>( WString::tr("ssd-multi-iso-per-peak") );
  m_multiIsoPerPeak->addStyleClass( "CbNoLineBreak" );
  HelpSystem::attachToolTipOn( m_multiIsoPerPeak, WString::tr("ssd-tt-multi-iso-per-peak"), showToolTips );
  m_multiIsoPerPeak->setChecked();
  m_multiIsoPerPeak->checked().connect( this, &ShieldingSourceDisplay::multiNucsPerPeakChanged );
  m_multiIsoPerPeak->unChecked().connect( this, &ShieldingSourceDisplay::multiNucsPerPeakChanged );

  // The grouping-width entry the checkbox controls: short "grouping width" label, then the value,
  //  then a "σ" suffix (units).
  WContainerWidget *gwDiv = interfRow->addNew<WContainerWidget>();
  gwDiv->addStyleClass( "NumInputOptLine GroupingWidth" );
  WLabel *clusterWidthLabel = gwDiv->addNew<WLabel>( WString::tr("ssd-grouping-width-label") );
  m_clusterWidth = gwDiv->addNew<NativeFloatSpinBox>();
  m_clusterWidth->setRange( 0.0f, 10.0f );
  m_clusterWidth->setWidth( 36 );
  m_clusterWidth->setSpinnerHidden();
  clusterWidthLabel->setBuddy( m_clusterWidth );
  WText *sigmaLbl = gwDiv->addNew<WText>( WString::fromUTF8("\xcf\x83") );  //"σ", placed after the entry
  sigmaLbl->addStyleClass( "GwSigma" );
  HelpSystem::attachToolTipOn( gwDiv, WString::tr("ssd-tt-cluster-width"), showToolTips );
  m_clusterWidth->setValue( m_photopeak_cluster_sigma );
  m_clusterWidth->valueChanged().connect( this, &ShieldingSourceDisplay::clusterWidthChanged );
  m_clusterWidth->setDisabled( !m_multiIsoPerPeak->isChecked() );
  if( m_clusterWidth->label() )
    m_clusterWidth->label()->setDisabled( !m_multiIsoPerPeak->isChecked() );

  WContainerWidget *lineDiv = nullptr;

  lineDiv = m_optionsDiv->addNew<WContainerWidget>();
  lineDiv->addStyleClass( "FitOptionsRow" );
  m_attenForAir = lineDiv->addNew<WCheckBox>( WString::tr("ssd-cb-atten-for-air") );
  m_attenForAir->addStyleClass( "CbNoLineBreak" );
  //lineDiv->setToolTip( WString::tr("ssd-tt-atten-for-air") );
  HelpSystem::attachToolTipOn( lineDiv, WString::tr("ssd-tt-atten-for-air"),
                              showToolTips );
  m_attenForAir->setChecked();
  m_attenForAir->checked().connect( this, &ShieldingSourceDisplay::attenuateForAirChanged );
  m_attenForAir->unChecked().connect( this, &ShieldingSourceDisplay::attenuateForAirChanged );
  
  
  lineDiv = m_optionsDiv->addNew<WContainerWidget>();
  lineDiv->addStyleClass( "FitOptionsRow" );
  m_backgroundPeakSub = lineDiv->addNew<WCheckBox>( WString::tr("ssd-cb-sub-back-peaks") );
  m_backgroundPeakSub->addStyleClass( "CbNoLineBreak" );
  lineDiv->setToolTip( WString::tr("ssd-tt-sub-back-peaks") );
  HelpSystem::attachToolTipOn( lineDiv, WString::tr("ssd-tt-sub-back-peaks"),
                                  showToolTips );
  m_backgroundPeakSub->checked().connect( this, &ShieldingSourceDisplay::backgroundPeakSubChanged );
  m_backgroundPeakSub->unChecked().connect( this, &ShieldingSourceDisplay::backgroundPeakSubChanged );
  
  
  lineDiv = m_optionsDiv->addNew<WContainerWidget>();
  lineDiv->addStyleClass( "FitOptionsRow" );
  m_sameIsotopesAge = lineDiv->addNew<WCheckBox>( WString::tr("ssd-cb-same-el-same-age") );
  m_sameIsotopesAge->addStyleClass( "CbNoLineBreak" );
  //lineDiv->setToolTip( WString::tr("ssd-tt-same-el-same-age") );
  HelpSystem::attachToolTipOn( lineDiv, WString::tr("ssd-tt-same-el-same-age"),
                                showToolTips );
  m_sameIsotopesAge->setChecked( isotopesHaveSameAge );
  m_sameIsotopesAge->checked().connect( this, &ShieldingSourceDisplay::sameIsotopesAgeChanged );
  m_sameIsotopesAge->unChecked().connect( this, &ShieldingSourceDisplay::sameIsotopesAgeChanged );

      
  lineDiv = m_optionsDiv->addNew<WContainerWidget>();
  lineDiv->addStyleClass( "FitOptionsRow" );
  m_decayCorrect = lineDiv->addNew<WCheckBox>( WString::tr("ssd-cb-corr-for-decay") );
  m_decayCorrect->addStyleClass( "CbNoLineBreak" );
  //lineDiv->setToolTip( WString::tr("ssd-tt-corr-for-decay") );
  HelpSystem::attachToolTipOn( lineDiv, WString::tr("ssd-tt-corr-for-decay"),
                                showToolTips );
  
  // We'll set decay correction on by default, only if the measurement time is at least
  //  0.5% (arbitrary) of any of the nuclide half-lives.
  //  This isnt actually super great, because it wont catch if nuclides are added later,
  //  or something.
  bool decayCorrectActivity = false;
  const auto foreground = m_specViewer->displayedHistogram(SpecUtils::SpectrumType::Foreground);
  const float real_time = foreground ? foreground->real_time() : 0.0f;
  if( real_time > 0.0f )
  {
    for( int nuc_index = 0; nuc_index < m_sourceModel->numNuclides(); ++nuc_index )
    {
      const SandiaDecay::Nuclide * const nuc = m_sourceModel->nuclide(nuc_index);
      decayCorrectActivity |= (nuc && (real_time > 0.005*nuc->halfLife));
    }//for( loop over nuclides )
  }//if( we have a foreground with non-zero real time )
      
  m_decayCorrect->setChecked( decayCorrectActivity );
  m_decayCorrect->checked().connect( this, &ShieldingSourceDisplay::decayCorrectChanged );
  m_decayCorrect->unChecked().connect( this, &ShieldingSourceDisplay::decayCorrectChanged );


  // Detector-efficiency-uncertainty handling: a 3-option dropdown (None / propagate-to-results /
  //  use-in-likelihood) mapping 1:1 onto ShieldingSourceFitCalc::DrfUncertaintyMethod, an opt-in for
  //  an assumed uncertainty, and a status line saying what is used - see
  //  #updateDrfUncertMethodAvailability.
  m_drfUncertMethodRow = m_optionsDiv->addNew<WContainerWidget>();
  m_drfUncertMethodRow->addStyleClass( "FitOptionsRow DrfUncertRow" );
  WLabel *drfUncertLabel = m_drfUncertMethodRow->addNew<WLabel>( WString::tr("ssd-drf-uncert-label") );
  HelpSystem::attachToolTipOn( m_drfUncertMethodRow, WString::tr("ssd-tt-drf-uncert"), showToolTips );
  m_drfUncertMethodCombo = m_drfUncertMethodRow->addNew<WComboBox>();
  drfUncertLabel->setBuddy( m_drfUncertMethodCombo );
  // Items must match the DrfUncertaintyMethod enum order (None, ErrorPropagation, Likelihood).
  m_drfUncertMethodCombo->addItem( WString::tr("ssd-drf-uncert-none") );
  m_drfUncertMethodCombo->addItem( WString::tr("ssd-drf-uncert-prop") );
  m_drfUncertMethodCombo->addItem( WString::tr("ssd-drf-uncert-like") );
  m_drfUncertMethodCombo->setCurrentIndex( 1 );  //matches ShieldingSourceFitOptions default (ErrorPropagation)
  m_lastDrfUncertMethodIndex = 1;
  m_drfUncertMethodCombo->changed().connect( this, &ShieldingSourceDisplay::drfUncertMethodChanged );

  // Only shown for a DRF that states no efficiency uncertainty of its own, yet reports an assumed one.
  m_drfUncertAssumedCb = m_drfUncertMethodRow->addNew<WCheckBox>( WString::tr("ssd-cb-drf-uncert-assumed") );
  m_drfUncertAssumedCb->addStyleClass( "CbNoLineBreak DrfUncertAssumedCb" );
  m_drfUncertAssumedCb->setChecked( false );  //matches ShieldingSourceFitOptions default
  m_drfUncertAssumedCb->setHidden( true );
  HelpSystem::attachToolTipOn( m_drfUncertAssumedCb, WString::tr("ssd-tt-drf-uncert-assumed"), showToolTips );
  m_drfUncertAssumedCb->checked().connect( this, &ShieldingSourceDisplay::drfUncertAssumedChanged );
  m_drfUncertAssumedCb->unChecked().connect( this, &ShieldingSourceDisplay::drfUncertAssumedChanged );

  m_drfUncertStatus = m_drfUncertMethodRow->addNew<WText>();
  m_drfUncertStatus->addStyleClass( "DrfUncertStatus" );
  m_drfUncertStatus->addStyleClass( "SelectableTxt" );
  updateDrfUncertMethodAvailability();  //the detector display and distance already exist

  lineDiv = m_optionsDiv->addNew<WContainerWidget>();
  lineDiv->addStyleClass( "FitOptionsRow" );
  m_correctForCascade = lineDiv->addNew<WCheckBox>( WString::tr("ssd-cb-cascade-corr") );
  m_correctForCascade->addStyleClass( "CbNoLineBreak" );
  HelpSystem::attachToolTipOn( lineDiv, WString::tr("ssd-tt-cascade-corr"), showToolTips );
  m_correctForCascade->setChecked( false );  //matches ShieldingSourceFitOptions default
  m_correctForCascade->checked().connect( this, &ShieldingSourceDisplay::correctForCascadeChanged );
  m_correctForCascade->unChecked().connect( this, &ShieldingSourceDisplay::correctForCascadeChanged );

  // Random (pile-up) summing: the resolving time is fit from the sum peaks marked for the fit, or
  //  else the entered value is used - see ShieldingSourceFitCalc::RandomSumSpec.
  lineDiv = m_optionsDiv->addNew<WContainerWidget>();
  lineDiv->addStyleClass( "FitOptionsRow RandomSumRow" );
  m_randomSumCb = lineDiv->addNew<WCheckBox>( WString::tr("ssd-cb-random-sum") );
  m_randomSumCb->addStyleClass( "CbNoLineBreak" );
  HelpSystem::attachToolTipOn( lineDiv, WString::tr("ssd-tt-random-sum"), showToolTips );
  m_randomSumCb->checked().connect( this, &ShieldingSourceDisplay::randomSumInputChanged );
  m_randomSumCb->unChecked().connect( this, &ShieldingSourceDisplay::randomSumInputChanged );

  m_randomSumTimeEdit = lineDiv->addNew<WLineEdit>();
  m_randomSumTimeEdit->addStyleClass( "RandomSumTimeEdit" );
  m_randomSumTimeEdit->setAutoComplete( false );
  WidgetUtils::acceptThousandsCommas( m_randomSumTimeEdit );
  m_randomSumTimeEdit->setPlaceholderText( WString::tr("ssd-random-sum-time-placeholder") );
  m_randomSumTimeEdit->changed().connect( this, &ShieldingSourceDisplay::randomSumInputChanged );
  m_randomSumTimeEdit->enterPressed().connect( this, &ShieldingSourceDisplay::randomSumInputChanged );
  lineDiv->addNew<WText>( WString::tr("ssd-random-sum-time-units") )->addStyleClass( "RandomSumTimeUnits" );

  m_randomSumFitCb = lineDiv->addNew<WCheckBox>( WString::tr("ssd-cb-random-sum-fit") );
  m_randomSumFitCb->addStyleClass( "CbNoLineBreak" );
  m_randomSumFitCb->setChecked( true );  //matches RandomSumSpec default
  m_randomSumFitCb->checked().connect( this, &ShieldingSourceDisplay::randomSumInputChanged );
  m_randomSumFitCb->unChecked().connect( this, &ShieldingSourceDisplay::randomSumInputChanged );

  m_randomSumStatus = lineDiv->addNew<WText>( WString(), TextFormat::Plain );
  m_randomSumStatus->addStyleClass( "RandomSumStatus" );
  m_randomSumStatus->addStyleClass( "SelectableTxt" );

  m_randomSumAssignBtn = lineDiv->addNew<WPushButton>();
  m_randomSumAssignBtn->setStyleClass( "LinkBtn RandomSumAssignBtn" );
  m_randomSumAssignBtn->clicked().connect( this, &ShieldingSourceDisplay::assignSumPeaks );
  m_randomSumAssignBtn->hide();

  // A peak edit emits several signals (a refit of k peaks, 2k), so update once, at the next render
  const auto schedule_random_sum_update = [this](){
    m_randomSumDisplayNeedsUpdate = true;
    scheduleRender();
  };
  m_peakModel->dataChanged().connect( this, schedule_random_sum_update );
  m_peakModel->rowsInserted().connect( this, schedule_random_sum_update );
  m_peakModel->rowsRemoved().connect( this, schedule_random_sum_update );
  updateRandomSumDisplay();

  lineDiv = m_optionsDiv->addNew<WContainerWidget>();
  lineDiv->addStyleClass( "FitOptionsRow" );
  WLabel *volEffLabel = lineDiv->addNew<WLabel>( WString::tr("ssd-lbl-vol-eff") );
  HelpSystem::attachToolTipOn( lineDiv, WString::tr("ssd-tt-vol-eff"), showToolTips );
  m_volEffMethodCombo = lineDiv->addNew<WComboBox>();
  volEffLabel->setBuddy( m_volEffMethodCombo );
  // Items must match the VolumetricEffMethod enum order (Auto, MCTransfer, EffTran, FlatDisk); the
  //  ImportedGrid item is appended only when it applies (see updateVolEffMethodAvailability).
  m_volEffMethodCombo->addItem( WString::tr("ssd-vol-eff-auto") );
  m_volEffMethodCombo->addItem( WString::tr("ssd-vol-eff-mc") );
  m_volEffMethodCombo->addItem( WString::tr("ssd-vol-eff-efftran") );
  m_volEffMethodCombo->addItem( WString::tr("ssd-vol-eff-flatdisk") );
  m_volEffMethodCombo->setCurrentIndex( 0 );  //matches ShieldingSourceFitOptions default (Auto)
  m_volEffMethodCombo->changed().connect( this, &ShieldingSourceDisplay::volEffMethodChanged );
  m_volEffMethodStatus = lineDiv->addNew<WText>();
  m_volEffMethodStatus->addStyleClass( "VolEffMethodStatus" );
  m_volEffMethodStatus->addStyleClass( "SelectableTxt" );

  // "Back decay": also quote the activities at another time (end of irradiation, a release, another
  //  measurement, ...), entered as a duration before the measurement or as a date/time.  Does not
  //  affect the fit - see ShieldingSourceFitCalc::BackDecaySpec.
  lineDiv = m_optionsDiv->addNew<WContainerWidget>();
  lineDiv->addStyleClass( "FitOptionsRow BackDecayRow" );
  m_backDecayCb = lineDiv->addNew<WCheckBox>( WString::tr("ssd-cb-back-decay") );
  m_backDecayCb->addStyleClass( "CbNoLineBreak" );
  HelpSystem::attachToolTipOn( lineDiv, WString::tr("ssd-tt-back-decay"), showToolTips );
  m_backDecayCb->checked().connect( this, &ShieldingSourceDisplay::backDecayInputChanged );
  m_backDecayCb->unChecked().connect( this, &ShieldingSourceDisplay::backDecayInputChanged );

  m_backDecayMode = lineDiv->addNew<WComboBox>();
  m_backDecayMode->addStyleClass( "BackDecayMode" );
  // Items must match the BackDecaySpec::Mode enum order (DurationBeforeMeas, DateTime).
  m_backDecayMode->addItem( WString::tr("ssd-back-decay-mode-duration") );
  m_backDecayMode->addItem( WString::tr("ssd-back-decay-mode-date") );
  m_backDecayMode->setCurrentIndex( 0 );
  m_backDecayMode->changed().connect( this, &ShieldingSourceDisplay::backDecayModeChanged );

  m_backDecayEdit = lineDiv->addNew<WLineEdit>();
  m_backDecayEdit->addStyleClass( "BackDecayEdit" );
  m_backDecayEdit->setAutoComplete( false );
  WidgetUtils::acceptThousandsCommas( m_backDecayEdit );
  m_backDecayEdit->changed().connect( this, &ShieldingSourceDisplay::backDecayInputChanged );
  m_backDecayEdit->enterPressed().connect( this, &ShieldingSourceDisplay::backDecayInputChanged );

  // Plain text, as it may quote what the user typed.
  m_backDecayStatus = lineDiv->addNew<WText>( WString(), TextFormat::Plain );
  m_backDecayStatus->addStyleClass( "BackDecayStatus" );
  m_backDecayStatus->addStyleClass( "SelectableTxt" );

  // The nuclide cards show each activity at the reference time, computed from the model as it is.
  m_nuclideDisplay->setBackDecayProvider( [this](){ return currentBackDecayResults(); } );

  // A different foreground can have a different start time, which a reference date/time is relative to.
  m_specViewer->displayedSpectrumChanged().connect( this, [this]( SpecUtils::SpectrumType type,
                                std::shared_ptr<SpecMeas>, std::set<int>, std::vector<std::string> ){
    if( (type == SpecUtils::SpectrumType::Foreground) && m_backDecaySpec.enabled )
      updateBackDecayDisplay();

    // The last fit's result was for the previous spectrum, and the likely-sum-peak count depends
    //  on this one's live time and counts (the peak-model signals came before it was set).
    if( type == SpecUtils::SpectrumType::Foreground )
    {
      m_randomSumLastResultTxt = WString();
      updateRandomSumDisplay();
    }
  } );

  updateBackDecayDisplay();


  WContainerWidget *detectorDiv = new WContainerWidget();
  WGridLayout *detectorLayout = detectorDiv->setLayout( std::make_unique<WGridLayout>() );


  WContainerWidget* smallerContainer = new WContainerWidget();
  WGridLayout *smallLayout = smallerContainer->setLayout( std::make_unique<WGridLayout>() );

  smallLayout->addWidget( std::unique_ptr<WWidget>(m_distanceLabel),        0, 0, AlignmentFlag::Right | AlignmentFlag::Middle );
  smallLayout->addWidget( std::unique_ptr<WWidget>(m_distanceEdit),         0, 1);
  smallLayout->addWidget( std::unique_ptr<WWidget>(m_useOffsetCheck),       0, 2, AlignmentFlag::Left | AlignmentFlag::Middle );
  smallLayout->addWidget( std::unique_ptr<WWidget>(m_offsetLabel1),         1, 0, AlignmentFlag::Right | AlignmentFlag::Middle );
  smallLayout->addWidget( std::unique_ptr<WWidget>(m_offsetEdit1),          1, 1);
  smallLayout->addWidget( std::unique_ptr<WWidget>(m_offsetLabel2),         2, 0, AlignmentFlag::Right | AlignmentFlag::Middle );
  smallLayout->addWidget( std::unique_ptr<WWidget>(m_offsetEdit2),          2, 1);
  smallLayout->addWidget( std::unique_ptr<WWidget>(m_geometryLabel),        3, 0, AlignmentFlag::Right | AlignmentFlag::Middle );
  smallLayout->addWidget( std::unique_ptr<WWidget>(m_geometrySelect),       3, 1, 1, 2);
  smallLayout->addWidget( std::unique_ptr<WWidget>(m_fixedGeometryTxt),     4, 0, 1, 3, AlignmentFlag::Center );

  m_fixedGeomLockedNote = new WText( WString::tr("ssd-fixed-geom-locked-note") );
  m_fixedGeomLockedNote->addStyleClass( "FixedGeomLockedNote" );
  m_fixedGeomLockedNote->addStyleClass( "SelectableTxt" );
  m_fixedGeomLockedNote->setInline( false );  //holds block content (the embedded-scene summary)
  m_fixedGeomLockedNote->hide();
  smallLayout->addWidget( std::unique_ptr<WWidget>(m_fixedGeomLockedNote),  5, 0, 1, 3, AlignmentFlag::Center );

  // A small link to the right of the "Shielding" caption (placed there below); only shown when
  //  it can be used - see updateFixedGeomMcAvailability().
  m_fixedGeomMcBtn = new WPushButton( WString::tr("ssd-fixed-geom-mc-btn") );
  m_fixedGeomMcBtn->addStyleClass( "SsdLink FixedGeomMcLink" );
  HelpSystem::attachToolTipOn( m_fixedGeomMcBtn, WString::tr("ssd-tt-fixed-geom-mc"), showToolTips );
  m_fixedGeomMcBtn->clicked().connect( this, &ShieldingSourceDisplay::computeFixedGeomDrfRequested );
  m_fixedGeomMcBtn->hide();

  smallLayout->setContentsMargins( 0, 5, 0, 5 );
  smallerContainer->setPadding(0);

  //m_geometryLabel->setText( "Shield Geometry" );
  HelpSystem::attachToolTipOn( m_geometrySelect, WString::tr("ssd-tt-geometry"), showToolTips );

  //---------------

  WContainerWidget *peakDiv = new WContainerWidget();

  WGridLayout *peakGrid = peakDiv->setLayout( std::make_unique<WGridLayout>() );
  peakGrid->setContentsMargins( 0, 0, 0, 0 );
  peakGrid->setVerticalSpacing( 0 );
  peakGrid->setHorizontalSpacing( 0 );
  WText *peakCap = new WText( WString::tr("ssd-cap-peaks") );
  peakCap->addStyleClass( "SsdCap" );
  peakCap->setInline( false );
  peakGrid->addWidget( std::unique_ptr<WWidget>(peakCap),    0, 0 );
  peakGrid->addWidget( std::unique_ptr<WWidget>(m_peakView), 1, 0 );
  peakGrid->addWidget( std::unique_ptr<WWidget>(allPeaksDiv), 2, 0 );
  peakGrid->setRowStretch( 1, 1 );
  peakGrid->setColumnStretch( 0, 1 );


  m_layout = setLayout( std::make_unique<WGridLayout>() );
  m_layout->setContentsMargins( 0, 0, 0, 0 );

  WContainerWidget *peaksDiv = new WContainerWidget();
  WGridLayout *peaksLayout = peaksDiv->setLayout( std::make_unique<WGridLayout>() );
  peaksLayout->addWidget( std::unique_ptr<WWidget>(peakDiv), 0, 0 );
  peaksLayout->setRowStretch( 0, 1 );
  peaksLayout->setVerticalSpacing( 0 );
  peaksLayout->setHorizontalSpacing( 0 );
  peaksLayout->setContentsMargins( 0, 0, 0, 0 );

  WContainerWidget *sourceDiv = new WContainerWidget();
  WGridLayout *sourceGrid = sourceDiv->setLayout( std::make_unique<WGridLayout>() );
  // On phone the "Nuclides" caption is redundant with the tab label, so it is omitted there
  //  (leaving grid row 0 empty, which collapses to zero height).
  if( !m_specViewer->isPhone() )
  {
    WText *srcCap = new WText( WString::tr("ssd-cap-nuclides") );
    srcCap->addStyleClass( "SsdCap" );
    srcCap->setInline( false );
    sourceGrid->addWidget( std::unique_ptr<WWidget>(srcCap),       0, 0 );
  }
  sourceGrid->addWidget( std::unique_ptr<WWidget>(m_nuclideDisplay), 1, 0 );
  sourceGrid->setRowStretch(1, 1);
  sourceGrid->setColumnStretch(0, 1);
  sourceGrid->setContentsMargins( 0, 0, 0, 0 );
  sourceGrid->setVerticalSpacing( 0 );
  sourceGrid->setHorizontalSpacing( 0 );


  // Shielding section: borderless caption + bordered scrolling box of ShieldingSelects +
  //  an add-footer ("+ Add Shielding" menu and a "Show Diagram" link).  Used by both the
  //  desktop and phone layouts.
  WContainerWidget *shieldSection = new WContainerWidget();
  shieldSection->addStyleClass( "ShieldSection" );
  WGridLayout *shieldSectionLayout = shieldSection->setLayout( std::make_unique<WGridLayout>() );
  shieldSectionLayout->setContentsMargins( 0, 0, 0, 0 );
  shieldSectionLayout->setVerticalSpacing( 3 );
  shieldSectionLayout->setHorizontalSpacing( 0 );

  // Caption row: "Shielding" on the left, the "Create MC Eff" link on the right.
  WContainerWidget *shieldCap = new WContainerWidget();
  shieldCap->addStyleClass( "ShieldCapRow" );
  WText *shieldCapTxt = shieldCap->addNew<WText>( WString::tr("ssd-cap-shielding") );
  shieldCapTxt->addStyleClass( "SsdCap" );
  shieldCap->addWidget( std::unique_ptr<WWidget>(m_fixedGeomMcBtn) );

  // Bordered box holding the scrollable shielding cards plus a bottom footer bar with a
  //  round "+" add-button (left) and the "Show Diagram" link (right) - styled after the
  //  "Isotopics by nuclides" tool's nuclide box.
  WContainerWidget *shieldBox = new WContainerWidget();
  shieldBox->addStyleClass( "ShieldBox" );
  WGridLayout *shieldBoxLayout = shieldBox->setLayout( std::make_unique<WGridLayout>() );
  shieldBoxLayout->setContentsMargins( 0, 0, 0, 0 );
  shieldBoxLayout->setVerticalSpacing( 0 );
  shieldBoxLayout->setHorizontalSpacing( 0 );

  WContainerWidget *shieldFoot = new WContainerWidget();
  shieldFoot->addStyleClass( "ShieldFoot" );
  shieldFoot->addWidget( std::unique_ptr<WWidget>(m_addShieldingBtn) );
  shieldFoot->addWidget( std::unique_ptr<WWidget>(m_showDiagramBtn) );

  shieldBoxLayout->addWidget( std::unique_ptr<WWidget>(m_shieldingSelects), 0, 0 );
  shieldBoxLayout->addWidget( std::unique_ptr<WWidget>(shieldFoot),         1, 0 );
  shieldBoxLayout->setRowStretch( 0, 1 );
  shieldBoxLayout->setColumnStretch( 0, 1 );

  shieldSectionLayout->addWidget( std::unique_ptr<WWidget>(shieldCap),  0, 0 );
  shieldSectionLayout->addWidget( std::unique_ptr<WWidget>(shieldBox),  1, 0 );
  shieldSectionLayout->setRowStretch( 1, 1 );
  shieldSectionLayout->setColumnStretch( 0, 1 );

  // Fit zone: inline message area, an action row (calc.log link + Perform Model Fit),
  //  then the progress text and cancel button.  Used by both layouts.
  WContainerWidget *fitZone = new WContainerWidget();
  fitZone->addStyleClass( "FitZone" );
  fitZone->addWidget( std::unique_ptr<WWidget>(m_fitMessage) );
  WContainerWidget *fitActions = fitZone->addNew<WContainerWidget>();
  fitActions->addStyleClass( "FitActions" );
  fitActions->addWidget( std::unique_ptr<WWidget>(m_showLog) );
  // On phone the fit split-button is the primary control and lives in the sticky bottom bar
  //  (added there in createPhoneFitBar); on desktop it sits here next to the calc-log link.
  if( !m_specViewer->isPhone() )
    fitActions->addWidget( std::unique_ptr<WWidget>(m_fitSplitButton) );
  fitZone->addWidget( std::unique_ptr<WWidget>(m_fitProgressTxt) );
  fitZone->addWidget( std::unique_ptr<WWidget>(m_cancelfitModelButton) );


  if( m_specViewer->isPhone() )
  {
    // Phone layout (redesign): a pinned chart at top, then 3 tabs (Nuclides / Physical / Options),
    //  then a sticky bottom status/fit bar.  peaksDiv (the separate peak table) is not used here -
    //  peaks are nested inside each nuclide card (m_nuclideDisplay was built in nest-peaks mode).
    addStyleClass( "SsdPhone" );

    // The separate peak table (peaksDiv -> ... -> m_peakView) is not displayed on phone, but
    //  m_peakView must stay alive (the fit start/done handlers disable/enable it).  Park peaksDiv
    //  on the tool via addChild so it is owned (no leak) and hidden, without being in the layout.
    peaksDiv->hide();
    addChild( std::unique_ptr<WWidget>(peaksDiv) );

    // Physical tab: detector pill, then distance/offset/geometry, then the shielding box.
    detectorLayout->addWidget( std::unique_ptr<WWidget>(m_detectorDisplay), 0, 0, AlignmentFlag::Left );
    detectorLayout->addWidget( std::unique_ptr<WWidget>(smallerContainer),  1, 0 );
    detectorLayout->addWidget( std::unique_ptr<WWidget>(shieldSection),     2, 0 );
    detectorLayout->setRowStretch( 2, 1 );
    detectorLayout->setColumnStretch( 0, 1 );
    detectorLayout->setHorizontalSpacing( 0 );
    detectorLayout->setVerticalSpacing( 5 );
    detectorLayout->setContentsMargins( 4, 6, 4, 4 );

    // The Options tab also carries the inline fit-message area, the calc-log link, and the
    //  (now-secondary) fit split-button, so all existing fit controls remain reachable.  The
    //  primary fit affordance on phone is the sticky bottom bar below.
    WContainerWidget *optionsTab = new WContainerWidget();
    optionsTab->addStyleClass( "SsdPhoneOptionsTab" );
    WGridLayout *optionsTabLayout = optionsTab->setLayout( std::make_unique<WGridLayout>() );
    optionsTabLayout->setContentsMargins( 4, 6, 4, 4 );
    optionsTabLayout->setVerticalSpacing( 6 );
    optionsTabLayout->addWidget( std::unique_ptr<WWidget>(m_optionsDiv), 0, 0 );
    optionsTabLayout->addWidget( std::unique_ptr<WWidget>(fitZone),      1, 0 );
    optionsTabLayout->setRowStretch( 0, 1 );
    optionsTabLayout->setColumnStretch( 0, 1 );

    // Pinned chart at the top (deviation drawn on the chart itself; Mult/χ toggle under it).
    WContainerWidget *chartZone = new WContainerWidget();
    chartZone->addStyleClass( "SsdPhoneChartZone" );
    WGridLayout *chartLayout = chartZone->setLayout( std::make_unique<WGridLayout>() );
    chartLayout->setContentsMargins( 4, 2, 4, 2 );
    chartLayout->setVerticalSpacing( 0 );
    chartLayout->addWidget( std::unique_ptr<WWidget>(m_chi2Plot),       0, 0 );
    // The toolbar under the chart carries the pull-trend message (left, ellipsized) and the
    //  Mult./chi switch (right).  It spans the full width so the message has room to ellipsize;
    //  `.ChartToolbar` keeps the switch flush right whether or not a message is showing.
    WContainerWidget *chartToolbar = new WContainerWidget();
    chartToolbar->addStyleClass( "ChartToolbar" );
    chartToolbar->addWidget( std::move(trendTxtOwned) );
    chartToolbar->addWidget( std::unique_ptr<WWidget>(m_showChiOnChart) );
    chartLayout->addWidget( std::unique_ptr<WWidget>(chartToolbar), 1, 0 );
    chartLayout->setRowStretch( 0, 1 );

    // The 3 tabs.
    m_phoneTabs = new WTabWidget();
    m_phoneTabs->setMargin( 0 );
    m_phoneTabs->addStyleClass( "SsdPhoneTabs" );
    m_phoneTabs->addTab( std::unique_ptr<WWidget>(sourceDiv),   WString::tr("ssd-phone-tab-nuclides"), ContentLoading::Eager );
    m_phoneTabs->addTab( std::unique_ptr<WWidget>(detectorDiv), WString::tr("ssd-phone-tab-physical"), ContentLoading::Eager );
    m_phoneTabs->addTab( std::unique_ptr<WWidget>(optionsTab),  WString::tr("ssd-phone-tab-options"),  ContentLoading::Eager );
    m_phonePhysicalTabIndex = 1;

    // Sticky bottom status/fit bar.
    m_phoneFitBar = createPhoneFitBar();

    m_layout->addWidget( std::unique_ptr<WWidget>(chartZone),    0, 0 );
    m_layout->addWidget( std::unique_ptr<WWidget>(m_phoneTabs),  1, 0 );
    m_layout->addWidget( std::unique_ptr<WWidget>(m_phoneFitBar), 2, 0 );
    m_layout->setColumnStretch( 0, 1 );
    m_layout->setRowStretch( 1, 1 );
    m_layout->setRowResizable( 0, true, WLength(33.0,WLength::Unit::Percentage) );
    m_layout->setVerticalSpacing( 0 );
    m_layout->setHorizontalSpacing( 0 );
  }else
  {
    //regular layout

    // The detector display sits at the top of the right column (the old upper-right
    //  "..." menu has moved to the window footer).
    WContainerWidget *toprow = new WContainerWidget();
    toprow->addStyleClass( "DetAndMenu" );
    toprow->addWidget( std::unique_ptr<WWidget>(m_detectorDisplay) );


    detectorLayout->addWidget( std::unique_ptr<WWidget>(toprow),           0, 0 );
    detectorLayout->addWidget( std::unique_ptr<WWidget>(smallerContainer), 1, 0 );
    detectorLayout->addWidget( std::unique_ptr<WWidget>(shieldSection),    2, 0 );
    detectorLayout->addWidget( std::unique_ptr<WWidget>(fitZone),          3, 0 );
    detectorLayout->addWidget( std::unique_ptr<WWidget>(m_showChi2Text),   4, 0 );

    detectorLayout->setRowStretch( 2, 1 );
    detectorLayout->setHorizontalSpacing( 0 );
    detectorLayout->setVerticalSpacing( 0 );
    detectorLayout->setContentsMargins( 1, 1, 1, 1 );

    auto tablesLayout = std::make_unique<WGridLayout>();
    WGridLayout *tablesLayoutPtr = tablesLayout.get();

    tablesLayoutPtr->addWidget( std::unique_ptr<WWidget>(peaksDiv),  0, 0 );
    tablesLayoutPtr->addWidget( std::unique_ptr<WWidget>(sourceDiv), 0, 1 );
    tablesLayoutPtr->setColumnResizable( 0, true, WLength(340,WLength::Unit::Pixel) ); //335px seems to be the limit where the peak table will get horizontal scroll-bars
    tablesLayoutPtr->setHorizontalSpacing( 5 );
    tablesLayoutPtr->setVerticalSpacing( 0 );
    tablesLayoutPtr->setContentsMargins( 0, 0, 0, 0 );


    // Chart, with the Mult./Chi segmented switch in a toolbar *under* the chart (the
    //  <dev>=… value is drawn on the chart itself by ShieldingSourceFitPlot).
    WContainerWidget *chartHolder = new WContainerWidget();
    WGridLayout *chartLayout = chartHolder->setLayout( std::make_unique<WGridLayout>() );
    chartLayout->setVerticalSpacing( 0 );
    chartLayout->setHorizontalSpacing( 0 );
    chartLayout->setContentsMargins( 0, 0, 0, 0 );
    chartLayout->addWidget( std::unique_ptr<WWidget>(m_chi2Plot), 0, 0 );

    // A compact strip just below the chart holding the pull-trend message (left, ellipsized) and
    //  the Mult./chi switch (right), inline.  It sits above the resize handle and just below the
    //  x-axis title (rather than overlaying the chart), so the message can't cover the title.
    WContainerWidget *switchHolder = new WContainerWidget();
    switchHolder->addStyleClass( "ChartToolbar" );
    switchHolder->addWidget( std::move(trendTxtOwned) );
    switchHolder->addWidget( std::unique_ptr<WWidget>(m_showChiOnChart) );
    chartLayout->addWidget( std::unique_ptr<WWidget>(switchHolder), 1, 0 );
    chartLayout->setRowStretch( 0, 1 );

    WContainerWidget *leftDiv = new WContainerWidget();
    WGridLayout *leftLayout = leftDiv->setLayout( std::make_unique<WGridLayout>() );
    leftLayout->addWidget( std::unique_ptr<WWidget>(chartHolder),   0, 0 );
    leftLayout->addLayout( std::move(tablesLayout),                 1, 0 );
    leftLayout->addWidget( std::unique_ptr<WWidget>(m_optionsDiv),  2, 0 );
    leftLayout->setRowResizable( 0, true, WLength(40.0,WLength::Unit::Percentage) );
    leftLayout->setRowStretch( 1, 1 );
    leftLayout->setHorizontalSpacing( 5 );
    leftLayout->setVerticalSpacing( 5 );
    leftLayout->setContentsMargins( 0, 0, 0, 0 );

    leftDiv->setOverflow(Overflow::Hidden);

    detectorDiv->setOverflow( Overflow::Hidden );
    detectorDiv->setWidth( 290 );

    m_layout->addWidget( std::unique_ptr<WWidget>(leftDiv),     0, 0);
    m_layout->addWidget( std::unique_ptr<WWidget>(detectorDiv), 0, 1 );
    m_layout->setColumnStretch( 0, 1 );
    m_layout->setHorizontalSpacing( 0 );
    m_layout->setVerticalSpacing( 0 );

    setOverflow( Overflow::Visible );
    setOffsets( WLength(0,WLength::Unit::Pixel) );
  } //regular layout
  
  handleDetectorChanged( m_detectorDisplay->detector() ); // Will also call updateChi2Chart()

  // Live/manual fit: react to the app-level preference changing (menu selection, state load, etc.)
  m_specViewer->preferences()->addCallbackWhenChanged( "AutoActShieldFit",
                                      this, &ShieldingSourceDisplay::handleAutoFitPrefChanged );
  updateFitButtonState();  // set the split-button's initial text/check-state for the current mode

  // Nothing else calls this during construction (its only other entry point is
  //  updateFixedGeomMcAvailability(), first reached long after), so without this the volumetric-eff
  //  combo would start enabled with an empty status even when no volumetric source exists.
  updateVolEffMethodAvailability();

  // Everything is built; from here on, user-driven changes may (re)launch the auto-fit.
  m_autoFitArmed = true;
}//ShieldingSourceDisplay constructor


//When the button is triggered, update model
void ShieldingSourceDisplay::toggleUseAll( Wt::WCheckBox *button )
{
  // Single batch update + one model refresh (see PeakModel::setAllPeaksUseForShieldingSourceFit):
  //  toggling each peak individually via setData caused a re-sort/dataChanged storm that left some
  //  of the tree view's "use" checkboxes visually stale.
  m_peakModel->setAllPeaksUseForShieldingSourceFit( button->isChecked() );
}//void ShieldingSourceDisplay::toggleUseAll(Wt::WCheckBox* button)


//When model is changed, update checkbox tristate
void ShieldingSourceDisplay::updateAllPeaksCheckBox( WCheckBox *but)
{
    bool allon=true;
    bool alloff=true;
    
    for( int peakn = 0; peakn < m_peakModel->rowCount(); ++peakn )
    {
        WModelIndex index = m_peakModel->index( peakn,
                                               PeakModel::kUseForShieldingSourceFit );
        const PeakModel::PeakShrdPtr &peak = m_peakModel->peak( index);
        if( peak->useForShieldingSourceFit() && alloff)
        {
            alloff=false;
        } //if( peak->useForShieldingSourceFit() && alloff)
        else if( !peak->useForShieldingSourceFit() && allon)
        {
            allon=false;
        } //if( !peak->useForShieldingSourceFit() && allon)
    }//for
    
    if (alloff && !allon)
        but->setCheckState( CheckState::Unchecked );
    else if (allon && !alloff)
        but->setCheckState( CheckState::Checked );
    else
        but->setCheckState( CheckState::PartiallyChecked );
} //updateAllPeaksCheckBox( WCheckBox *but)


void ShieldingSourceDisplay::render( Wt::WFlags<Wt::RenderFlag> flags )
{
  const bool renderFull = !!(flags & Wt::RenderFlag::Full);
  
  if( m_chi2ChartNeedsUpdating )
  {
    // Cleared first: an evaluation that finishes while the flag is set is of a model since edited
    //  (see chartEvalFinished), and without a server it finishes inside this call.
    m_chi2ChartNeedsUpdating = false;
    updateChi2ChartActual( nullptr );
  }

  if( m_randomSumDisplayNeedsUpdate )
  {
    m_randomSumDisplayNeedsUpdate = false;
    updateRandomSumDisplay();
  }
  
  WContainerWidget::render( flags );
}//void render( Wt::WFlags<Wt::RenderFlag> flags )


SourceFitModel *ShieldingSourceDisplay::sourceFitModel()
{
  return m_sourceModel;
}


CeeLoUtils::McUseNeeds ShieldingSourceDisplay::detectorUseNeeds() const
{
  const GammaInteractionCalc::GeometryType geom = geometry();
  if( geom == GammaInteractionCalc::GeometryType::NumGeometryType )
    return CeeLoUtils::McUseNeeds();

  double distance = 0.0;
  try
  {
    distance = PhysicalUnits::stringToSignedDistance( m_distanceEdit->text().toUTF8() );
  }catch( std::exception & )
  {
    return CeeLoUtils::McUseNeeds();
  }

  double dx = 0.0, dy = 0.0;
  sourceOffsets( dx, dy );

  // The outermost material shell's cumulative extents, as the fit accumulates them.
  double outer[3] = { 0.0, 0.0, 0.0 };
  for( const WWidget *widget : m_shieldingSelects->children() )
  {
    const ShieldingSelect *select = dynamic_cast<const ShieldingSelect *>( widget );
    if( !select )
      continue;
    const ShieldingSourceFitCalc::ShieldingInfo info = select->toShieldingInfo( true );
    if( info.m_isGenericMaterial || !info.m_material )
      continue;
    for( int i = 0; i < 3; ++i )
      outer[i] += std::max( 0.0, info.m_dimensions[i] );
  }//for( each shielding )

  try
  {
    return GammaInteractionCalc::detector_use_needs( geom, outer, distance, dx, dy,
                                                     fitOptions().correct_for_cascade_summing );
  }catch( std::exception & )
  {
    return CeeLoUtils::McUseNeeds();
  }
}//detectorUseNeeds()


ShieldingSourceFitCalc::ShieldingSourceFitOptions ShieldingSourceDisplay::fitOptions() const
{
  const shared_ptr<const DetectorPeakResponse> det = m_detectorDisplay->detector();
  const bool fixed_geom = (det && det->isFixedGeometry());
  assert( (m_photopeak_cluster_sigma - m_photopeak_cluster_sigma) < 1.0E-6 );
  
  ShieldingSourceFitCalc::ShieldingSourceFitOptions options;
  options.multiple_nucs_contribute_to_peaks = m_multiIsoPerPeak->isChecked();
  options.attenuate_for_air = (!fixed_geom && m_attenForAir->isChecked());
  options.account_for_decay_during_meas = m_decayCorrect->isChecked();
  options.multithread_self_atten = m_multithread_computation;
  options.photopeak_cluster_sigma = m_photopeak_cluster_sigma;
  options.background_peak_subtract = m_backgroundPeakSub->isChecked();
  options.same_age_isotopes = m_sameIsotopesAge->isChecked();
  options.correct_for_cascade_summing = (m_correctForCascade->isChecked()
                                         && m_correctForCascade->isEnabled());

  // Combo index maps directly to the DrfUncertaintyMethod enum (None, ErrorPropagation, Likelihood).
  //  Read as chosen, whatever the DRF: this preserves the user's choice across DRF swaps and into
  //  serialization.  A non-None choice against a DRF reporting no uncertainty runs statistics-only
  //  and the calc warns (check_for_fit_warnings); the row stays visible and enabled, with a status
  //  line saying the detector reports none, so the user can act on that warning.
  options.drf_uncert_method = static_cast<ShieldingSourceFitCalc::DrfUncertaintyMethod>(
                                std::max( 0, m_drfUncertMethodCombo->currentIndex() ) );
  options.drf_uncert_include_assumed = m_drfUncertAssumedCb->isChecked();  //read even when hidden

  // Combo index maps directly to the VolumetricEffMethod enum (Auto, MCTransfer, EffTran, FlatDisk,
  //  ImportedGrid).
  //  Read unconditionally: fitOptions() also feeds serialization, so gating on the widget's enabled
  //  state would silently rewrite a saved "Flat-disk" to "Auto" whenever the model happens to have
  //  no volumetric source (and WWidget::isEnabled() is ancestor-sensitive besides).
  options.volumetric_eff_method = static_cast<ShieldingSourceFitCalc::VolumetricEffMethod>(
                                    std::max( 0, m_volEffMethodCombo->currentIndex() ) );

  // The last valid values entered; only enabled if what is entered now is valid, so a fit, save, or
  //  batch run never uses a value the user is being told is invalid.
  options.back_decay = m_backDecaySpec;
  options.back_decay.enabled = (m_backDecaySpec.enabled && m_backDecayInputError.empty());

  options.random_sum = m_randomSumSpec;

  return options;
}//ShieldingSourceFitOptions fitOptions() const



ShieldingSourceDisplay::~ShieldingSourceDisplay() noexcept(true)
{
  // The nuclide cards ask us for back-decay values as they refresh (see currentBackDecayResults);
  //  make sure they no longer can, as our members are destroyed before our child widgets are.
  if( m_nuclideDisplay )
    m_nuclideDisplay->setBackDecayProvider( nullptr );

  {//begin make sure calculation is cancelled
    std::lock_guard<std::mutex> lock( m_currentFitFcnMutex );
    try
    {
      if( m_currentFitLaunch )
        m_currentFitLaunch->cancel();
      if( m_currentFitFcn )
        m_currentFitFcn->cancelFit();
    }catch( ... )
    {
      cerr << "Caught exception call m_currentFitFcn->cancelFit(), which probably shouldnt happen" << endl;
    }
  }//end make sure calculation is cancelled

  // Work that has not started never will.  The chart's evaluation, and the diagram's lines, dont
  //  touch this widget, and are not waited for: they cant be interrupted, and would hold up the
  //  session for seconds.  A running fit is waited for, so the worker on `WServer::ioService()` has
  //  fully returned (see m_fitQueue): it stops at its next chi2 evaluation (`cancelFit()` makes
  //  `DoEval` throw `CancelException`), once its chi2 function is built.  The wait is capped so that if
  //  anything goes pear-shaped (e.g., the worker is somehow blocked on a thread we'd need to release
  //  ourselves) the destructor still returns in bounded time instead of hanging.
  m_chartQueue->dropPending();
  m_diagramQueue->dropPending();
  m_fitQueue->dropPending();
  m_fitQueue->waitForRunning( std::chrono::seconds(10) );


  // m_dbMenu is owned (via WObject::addChild) by m_dbButton in the window footer, so it is
  //  torn down with that button - no explicit menu cleanup is needed here.
  
  // Wt4: m_diagramDialog is a SimpleDialog owned by wApp via addChild(); removeFromParent() is a
  //  no-op for a global widget and would leak it (and can leave a modal cover stuck).  removeChild()
  //  on the true owner (wApp) destroys it exactly once.
  if( m_diagramDialog )
    wApp->removeChild( m_diagramDialog );
  m_diagramDialog = nullptr;
  
  closeModelUploadWindow();
#if( USE_DB_TO_STORE_SPECTRA )
  closeBrowseDatabaseModelsWindow();
  closeSaveModelToDatabaseWindow();
#endif
}//ShieldingSourceDisplay destructor constructor


pair<shared_ptr<GammaInteractionCalc::ShieldingSourceChi2Fcn>, ShieldingSourceFitCalc::FitParameters>
                                                      ShieldingSourceDisplay::shieldingFitnessFcn()
{
  return shieldingFitnessFcnBuilder()();
}//shieldingFitnessFcn()


std::function<pair<shared_ptr<GammaInteractionCalc::ShieldingSourceChi2Fcn>, ShieldingSourceFitCalc::FitParameters>()>
                                                      ShieldingSourceDisplay::shieldingFitnessFcnBuilder()
{
  //make sure fitting for at least one nuclide:
  std::vector<ShieldingSourceFitCalc::ShieldingInfo> initial_shieldings;
  
  for( WWidget *widget : m_shieldingSelects->children() )
  {
    ShieldingSelect *select = dynamic_cast<ShieldingSelect *>( widget );
    if( select )
    {
      ShieldingSourceFitCalc::ShieldingInfo info = select->toShieldingInfo();
      
      if( !info.m_isGenericMaterial && !info.m_material )
        info.m_material = MaterialDB::instance()->material( "void" );
      
      initial_shieldings.push_back( info );
    }//if( select )
  }//for( WWidget *widget : m_shieldingSelects->children() )
    
  const GeometryType geom = geometry();
  const string distanceStr = m_distanceEdit->text().toUTF8();
  const double distance = PhysicalUnits::stringToSignedDistance( distanceStr );
  shared_ptr<SpecMeas> meas_file = m_specViewer->measurment(SpecUtils::SpectrumType::Foreground);
  shared_ptr<const SpecUtils::Measurement> foreground = m_specViewer->displayedHistogram(SpecUtils::SpectrumType::Foreground);
  shared_ptr<const SpecUtils::Measurement> background = m_specViewer->displayedHistogram(SpecUtils::SpectrumType::Background);
  shared_ptr<const DetectorPeakResponse> detector = meas_file ? meas_file->detector() : nullptr;
  shared_ptr<const deque< PeakModel::PeakShrdPtr > > peaks = m_peakModel->peaks();
  if( !peaks )
    throw runtime_error( "No peaks." );
    
  shared_ptr<const deque<shared_ptr<const PeakDef>>> background_peaks;
    
  if( m_backgroundPeakSub->isChecked() )
  {
    shared_ptr<const SpecMeas> back = m_specViewer->measurment(SpecUtils::SpectrumType::Background);
      
    if( back && background )
    {
      const auto &displayed = m_specViewer->displayedSamples(SpecUtils::SpectrumType::Background);
      background_peaks = back->peaks( displayed );
    }//if( back )
      
    if( !background_peaks || background_peaks->empty() )
    {
      m_backgroundPeakSub->setUnChecked();
      passMessage( WString::tr("ssd-warn-no-back-peaks"), WarningWidget::WarningMsgInfo );
    }//if( !peaks || peaks->empty() )
  }//if( m_backgroundPeakSub->isChecked() )
    
  vector<ShieldingSourceFitCalc::SourceFitDef> src_definitions;
  // Could we instead just directly use m_sourceModel->underlyingData()?
  //  Maybe with trace sources getting slightly modified to be quantity being fit, and not total activity
  for( int ison = 0; ison < m_sourceModel->numNuclides(); ++ison )
  {
    const SandiaDecay::Nuclide * const nuclide = m_sourceModel->nuclide(ison);
    assert( nuclide );
    if( !nuclide )
      throw runtime_error( "Invalid source file nuclide" );
      
    ShieldingSourceFitCalc::SourceFitDef srcdef;
    srcdef.nuclide = nuclide;
    srcdef.age = m_sourceModel->age( ison );
    srcdef.fitAge = m_sourceModel->fitAge( ison );
    srcdef.activity = m_sourceModel->activity( ison );
    srcdef.ageDefiningNuc = m_sourceModel->ageDefiningNuclide( nuclide );
    srcdef.sourceType = m_sourceModel->sourceType(ison);
      
#if( INCLUDE_ANALYSIS_TEST_SUITE || PERFORM_DEVELOPER_CHECKS || BUILD_AS_UNIT_TEST_SUITE )
    for( const ShieldingSourceFitCalc::SourceFitDef &underdata : m_sourceModel->underlyingData() )
    {
      if( underdata.nuclide == nuclide )
      {
        srcdef.truthActivity = underdata.truthActivity;
        srcdef.truthActivityTolerance = underdata.truthActivityTolerance;
        srcdef.truthAge = underdata.truthAge;
        srcdef.truthAgeTolerance = underdata.truthAgeTolerance;
        break;
      }
    }//for( const ShieldingSourceFitCalc::SourceFitDef &underdata : m_sourceModel->underlyingData() )
#endif
    
    
    switch( srcdef.sourceType )
    {
      case ShieldingSourceFitCalc::ModelSourceType::Point:
        srcdef.fitActivity = m_sourceModel->fitActivity( ison );
        break;
          
      case ShieldingSourceFitCalc::ModelSourceType::Intrinsic:
        srcdef.fitActivity = false;
        break;
        
      case ShieldingSourceFitCalc::ModelSourceType::Trace:
      {
        // Go through shieldings and get display activity, so we can fit for that.
        //  Note: this isnt necassary as `ShieldingSourceChi2Fcn::create(...)` (or really implemented in
        //        `ShieldingSourceChi2Fcn::setInitialSourceDefinitions(...)`) will use the activity from the actual
        //        trace-source definition to set the parameter value.  So in some sense, to remain consistent
        // TODO: right now when fitting from the GUI, we set this activity to the trace source type activity, but when fitting from file, we may have it in total activity - need to rectify this ambigutity, or over-specification that leads to inconsistencies
        
        int numShieldingsTraceSrcFor = 0;
        for( const ShieldingSourceFitCalc::ShieldingInfo &shield : initial_shieldings )
        {
          const ShieldingSourceFitCalc::TraceSourceInfo *trace_info = nullptr;
          for( size_t i = 0; !trace_info && (i < shield.m_traceSources.size()); ++i )
            trace_info = (shield.m_traceSources[i].m_nuclide == srcdef.nuclide) ? &(shield.m_traceSources[i]) : nullptr;
          
          if( trace_info )
          {
            numShieldingsTraceSrcFor += 1;
            srcdef.activity = trace_info->m_activity;
            srcdef.fitActivity = trace_info->m_fitActivity;
            
            // Even though it doesnt really matter, lets try to keep the model in sync with trace
            //  widget, so we'll toss in a development check for it
            if( srcdef.fitActivity != m_sourceModel->fitActivity(static_cast<int>(ison)) )
            {
              cerr << "\n\n\n\nTemporarily disabling assert 'fitAct=" << srcdef.fitActivity << "'- reaenable\n\n\n" << endl;
  //           assert( srcdef.fitActivity == m_sourceModel->fitActivity(static_cast<int>(ison)) );
            }
          }//if( this shielding has the nuclide as a trace source )
        }//for( WWidget *w : m_shieldingSelects->children() )
          
        assert( numShieldingsTraceSrcFor == 1 );
          
        if( numShieldingsTraceSrcFor != 1 )
          throw runtime_error( "Unexpected inconsistent state - couldnt find trace source widget for " + nuclide->symbol );
        break;
      }//case ShieldingSourceFitCalc::ModelSourceType::Trace:
    }//switch( m_sourceModel->sourceType(ison) )
      
    // If we are fitting activity or age, we can possibly get into a situation where the
    //  values have become NaN - if this is the case, lets put in a number, to hopefully
    //  help get out of this badness
    if( srcdef.fitAge && (IsInf(srcdef.age) || IsNan(srcdef.age)) )
      srcdef.age = PeakDef::defaultDecayTime( nuclide, nullptr );
    
    if( srcdef.fitActivity && (IsInf(srcdef.activity) || IsNan(srcdef.activity)) )
      srcdef.activity = 1.0E-6 * PhysicalUnits::curie;
    
    src_definitions.push_back( srcdef );
  }//for( const SandiaDecay::Nuclide *nuc : nuclides )
    
  const ShieldingSourceFitCalc::ShieldingSourceFitOptions options = fitOptions();
  
  GammaInteractionCalc::ShieldingSourceChi2Fcn::ShieldSourceInput chi_input;
  chi_input.config.distance = distance;
  sourceOffsets( chi_input.config.source_offsets[0], chi_input.config.source_offsets[1] );
  chi_input.config.geometry = geom;
  chi_input.config.shieldings = initial_shieldings;
  chi_input.config.sources = src_definitions;
  chi_input.config.options = options;
  chi_input.detector = detector;
  chi_input.foreground = foreground;
  chi_input.background = background;
  if( background )
    chi_input.background_sf = m_specViewer->displayScaleFactor( SpecUtils::SpectrumType::Background );
  chi_input.foreground_peaks.assign( peaks->begin(), peaks->end() );
  chi_input.background_peaks = background_peaks;

  // The per-peak detection limit checks, and the activities implied by peaks not used in the fit,
  //  are computed by `fit_model(...)`; all that is needed here is the users activity units, so the
  //  descriptions match the rest of the GUI.
  chi_input.supplemental_options.use_curie
      = !UserPreferences::preferenceValue<bool>( "DisplayBecquerel", m_specViewer );

  typedef GammaInteractionCalc::ShieldingSourceChi2Fcn::ShieldSourceInput Input;
  const std::shared_ptr<const Input> input = std::make_shared<const Input>( std::move(chi_input) );
  return [input](){
    return GammaInteractionCalc::ShieldingSourceChi2Fcn::create( *input );
  };
}//shieldingFitnessFcnBuilder()

  
#if( INCLUDE_ANALYSIS_TEST_SUITE )
void ShieldingSourceDisplay::showInputTruthValuesWindow()
{
  //The error handling and display quality is minimal since this is a developer-only tool, and will
  //  not be used by end-users.
  //Also, if you change the model any while this window is open - bad things will happen.
  
  AuxWindow *window = AuxWindow::make( "Input Truth Values",
                                     (AuxWindowProperties::IsModal | AuxWindowProperties::TabletNotFullScreen) );
  
  WContainerWidget *contents = window->contents();
  
  try
  {
    WTable *table = contents->addNew<WTable>();
    table->addStyleClass( "TruthValueTable" );
    table->setHeaderCount( 1 );
    table->elementAt(0, 0)->addNew<WLabel>( "Quantity" );
    table->elementAt(0, 1)->addNew<WLabel>( "Value" );
    table->elementAt(0, 2)->addNew<WLabel>( "Tolerance" );
    
    const int nnuc = m_sourceModel->numNuclides();
    for( int i = 0; i < nnuc; ++i )
    {
      const SandiaDecay::Nuclide *nuc = m_sourceModel->nuclide( i );
      assert( nuc );
      
      const SandiaDecay::Nuclide *ageNuc = m_sourceModel->ageDefiningNuclide( nuc );
      const ShieldingSourceFitCalc::ModelSourceType sourceType = m_sourceModel->sourceType( i );
      const bool selfAttNuc = (sourceType == ShieldingSourceFitCalc::ModelSourceType::Intrinsic);
      
      // For self-attenuating shieldings, we'll just test the shielding thickness
      // For nuclides whose age is controlled by another nuclide, we dont need to test age.
      if( selfAttNuc || (ageNuc && (ageNuc != nuc)) )
        continue;
      
      const bool fitAct = m_sourceModel->fitActivity(i);
      const bool fitAge = m_sourceModel->fitAge(i);
      
      auto setFieldValue = [nuc,this]( WLineEdit *valuefld, const SourceFitModel::Columns type ){
        const int srcrow = m_sourceModel->nuclideIndex(nuc);
        auto index = m_sourceModel->index( srcrow, type );
        valuefld->setText( asString( m_sourceModel->data(index) ) );
      };//setFieldValue(...)
      
      auto fieldUpdate = [this,nuc]( WLineEdit *valuefld, const SourceFitModel::Columns type ){
        const string valtxt = valuefld->text().toUTF8();
        
        const int srcrow = m_sourceModel->nuclideIndex(nuc);
        WModelIndex index = m_sourceModel->index( srcrow, type );
        
        try
        {
          m_sourceModel->setData(index, valtxt);
        }catch(...)
        {
          passMessage( "'" + valtxt + "' is not a valid entry", WarningWidget::WarningMsgHigh );
          valuefld->setText( asString( m_sourceModel->data(index) ) );
        }
      };//fieldUpdate
      
      if( fitAct )
      {
        const int row = table->rowCount();
        WLabel *label = table->elementAt(row, 0)->addNew<WLabel>( nuc->symbol + " Activity" );
        WLineEdit *value = table->elementAt(row, 1)->addNew<WLineEdit>();
        label->setBuddy( value );
        
        value->setAutoComplete( false );
#if( BUILD_AS_OSX_APP || IOS )
        value->setAttributeValue( "autocorrect", "off" );
        value->setAttributeValue( "spellcheck", "off" );
#endif
        setFieldValue( value, SourceFitModel::Columns::kTruthActivity );
        WidgetUtils::acceptThousandsCommas( value );
        
        auto valueUpdate = [fieldUpdate,value](){
          fieldUpdate( value, SourceFitModel::Columns::kTruthActivity );
        };
        
        value->changed().connect( this, valueUpdate );
        value->enterPressed().connect( this, valueUpdate );


        WLineEdit *tolerance = table->elementAt(row, 2)->addNew<WLineEdit>();

        tolerance->setAutoComplete( false );
#if( BUILD_AS_OSX_APP || IOS )
        tolerance->setAttributeValue( "autocorrect", "off" );
        tolerance->setAttributeValue( "spellcheck", "off" );
#endif
        setFieldValue( tolerance, SourceFitModel::Columns::kTruthActivityTolerance );
        WidgetUtils::acceptThousandsCommas( tolerance );
        auto toleranceUpdate = [fieldUpdate,tolerance](){
          fieldUpdate( tolerance, SourceFitModel::Columns::kTruthActivityTolerance );
        };

        tolerance->changed().connect( this, toleranceUpdate );
        tolerance->enterPressed().connect( this, toleranceUpdate );
      }//if( fitAct )
      
      
      if( fitAge )
      {
        const int row = table->rowCount();
        table->elementAt(row, 0)->addNew<WLabel>( nuc->symbol + " Age" );
        WLineEdit *value = table->elementAt(row, 1)->addNew<WLineEdit>();
        
        value->setAutoComplete( false );
#if( BUILD_AS_OSX_APP || IOS )
        value->setAttributeValue( "autocorrect", "off" );
        value->setAttributeValue( "spellcheck", "off" );
#endif
        setFieldValue( value, SourceFitModel::Columns::kTruthAge );
        WidgetUtils::acceptThousandsCommas( value );
        
        auto valueUpdate = [fieldUpdate,value](){
          fieldUpdate( value, SourceFitModel::Columns::kTruthAge );
        };
        
        value->changed().connect( this, valueUpdate );
        value->enterPressed().connect( this, valueUpdate );


        WLineEdit *tolerance = table->elementAt(row, 2)->addNew<WLineEdit>();

        tolerance->setAutoComplete( false );
#if( BUILD_AS_OSX_APP || IOS )
        tolerance->setAttributeValue( "autocorrect", "off" );
        tolerance->setAttributeValue( "spellcheck", "off" );
#endif
        setFieldValue( tolerance, SourceFitModel::Columns::kTruthAgeTolerance );
        WidgetUtils::acceptThousandsCommas( tolerance );
        auto toleranceUpdate = [fieldUpdate,tolerance](){
          fieldUpdate( tolerance, SourceFitModel::Columns::kTruthAgeTolerance );
        };

        tolerance->changed().connect( this, toleranceUpdate );
        tolerance->enterPressed().connect( this, toleranceUpdate );
      }//if( fitAge )
    }//for( int i = 0; i < nnuc; ++i )
    
    
    for( WWidget *widget : m_shieldingSelects->children() )
    {
      ShieldingSelect *select = dynamic_cast<ShieldingSelect *>(widget);
      if( !select )
        continue;
      
      if( select->isGenericMaterial() )
      {
        if( select->fitArealDensity() )
        {
          const int row = table->rowCount();
          WLabel *label = table->elementAt(row, 0)->addNew<WLabel>( "Areal Density" );
          WLineEdit *value = table->elementAt(row, 1)->addNew<WLineEdit>();

          value->setAutoComplete( false );
#if( BUILD_AS_OSX_APP || IOS )
          value->setAttributeValue( "autocorrect", "off" );
          value->setAttributeValue( "spellcheck", "off" );
#endif
          auto dblValidator = std::make_shared<WDoubleValidator>( 0.0, 500.0 );
          value->setValidator( dblValidator );
          value->addStyleClass( "numberValidator"); //used to detect mobile keyboard
          label->setBuddy( value );
          
          if( select->truthAD )
            value->setText( std::to_string(*select->truthAD) );
          
          auto updateVal = [select,value](){
            double answer = 0;
            if( (stringstream(value->text().toUTF8()) >> answer) )
              select->truthAD = answer;
            else if( select->truthAD )
              value->setText( std::to_string(*select->truthAD) );
            else
              value->setText( "" );
          };//updateVal(...)
          
          value->changed().connect( this, updateVal );
          value->enterPressed().connect( this, updateVal );

          WLineEdit *tolerance = table->elementAt(row, 2)->addNew<WLineEdit>();

          tolerance->setAutoComplete( false );
#if( BUILD_AS_OSX_APP || IOS )
          tolerance->setAttributeValue( "autocorrect", "off" );
          tolerance->setAttributeValue( "spellcheck", "off" );
#endif
          auto adTolValidator = std::make_shared<WDoubleValidator>( 0.0, 100.0 );
          tolerance->setValidator( adTolValidator );
          tolerance->addStyleClass( "numberValidator"); //used to detect mobile keyboard

          auto updateTolerance = [select,tolerance](){
            double answer = 0;
            if( (stringstream(tolerance->text().toUTF8()) >> answer) )
              select->truthADTolerance = answer;
            else if( select->truthADTolerance )
              tolerance->setText( std::to_string(*select->truthADTolerance) );
            else
              tolerance->setText( "" );
          };//updateVal(...)

          if( select->truthADTolerance )
            tolerance->setText( std::to_string(*select->truthADTolerance) );

          tolerance->changed().connect( this, updateTolerance );
          tolerance->enterPressed().connect( this, updateTolerance );
        }//if( fit AD )
        
        if( select->fitAtomicNumber() )
        {
          const int row = table->rowCount();
          WLabel *label = table->elementAt(row, 0)->addNew<WLabel>( "Atomic Number" );
          WLineEdit *value = table->elementAt(row, 1)->addNew<WLineEdit>();

          value->setAutoComplete( false );
#if( BUILD_AS_OSX_APP || IOS )
          value->setAttributeValue( "autocorrect", "off" );
          value->setAttributeValue( "spellcheck", "off" );
#endif
          auto dblValidator = std::make_shared<WDoubleValidator>( MassAttenuation::sm_min_xs_atomic_number,
                                                                   MassAttenuation::sm_max_xs_atomic_number );
          value->setValidator( dblValidator );
          value->addStyleClass( "numberValidator"); //used to detect mobile keyboard
          label->setBuddy( value );
          
          if( select->truthAN )
            value->setText( std::to_string(*select->truthAN) );
          
          auto updateVal = [select,value](){
            double answer = 0;
            if( (stringstream(value->text().toUTF8()) >> answer) )
              select->truthAN = answer;
            else if( select->truthAN )
              value->setText( std::to_string(*select->truthAN) );
            else
              value->setText( "" );
          };//updateVal(...)
          
          value->changed().connect( this, updateVal );
          value->enterPressed().connect( this, updateVal );

          WLineEdit *tolerance = table->elementAt(row, 2)->addNew<WLineEdit>();

          tolerance->setAutoComplete( false );
#if( BUILD_AS_OSX_APP || IOS )
          tolerance->setAttributeValue( "autocorrect", "off" );
          tolerance->setAttributeValue( "spellcheck", "off" );
#endif
          auto anTolValidator = std::make_shared<WDoubleValidator>( 0.0, 100.0 );
          tolerance->setValidator( anTolValidator );
          tolerance->addStyleClass( "numberValidator"); //used to detect mobile keyboard

          auto updateTolerance = [select,tolerance](){
            double answer = 0;
            const string txt = tolerance->text().toUTF8();
            if( txt.empty() )
            {
              select->truthANTolerance.reset();
            }else if( (stringstream(txt) >> answer) )
            {
              select->truthANTolerance = answer;
            }else if( select->truthANTolerance )
            {
              tolerance->setText( std::to_string(*select->truthANTolerance) );
            }else
            {
              select->truthANTolerance.reset();
              tolerance->setText( "" );
            }
          };//updateVal(...)
          
          if( select->truthANTolerance )
            tolerance->setText( std::to_string(*select->truthANTolerance) );
          
          tolerance->changed().connect( this, updateTolerance );
          tolerance->enterPressed().connect( this, updateTolerance );
        }//if( fit AN )
      }else
      {
        shared_ptr<const Material> mat = select->material();
        if( !mat )
          throw runtime_error( "There is a non-generic material that is blank" );
        
//        vector<const SandiaDecay::Nuclide *> srcnucs = select->selfAttenNuclides();
//        if( !srcnucs.empty() )
//          throw runtime_error( "A shieldings used as sources is not yet implemented" );
        
        const auto geom = geometry();
        
        auto setupLength = [this, select, table, geom]( const int dim ){
          assert( (dim >= 0) && (dim <= 2) );
          
          const char *labeltxt = "Thickness";
          
          switch( geom )
          {
            case GammaInteractionCalc::GeometryType::Spherical:
              assert( dim == 0 );
              labeltxt = "Thickness";
              if( (dim != 0) || !select->fitThickness() )
                return;
              break;
              
            case GammaInteractionCalc::GeometryType::CylinderEndOn:
            case GammaInteractionCalc::GeometryType::CylinderSideOn:
              assert( (dim == 0) || (dim == 1) );
              if( (dim != 0) && (dim != 1) )
                return;
              
              if( (dim == 0) && !select->fitCylindricalRadiusThickness() )
                return;
              
              if( (dim == 1) && !select->fitCylindricalLengthThickness() )
                return;
              
              labeltxt = (dim == 0) ? "Rad. Thick." : "Cyl. Len.";
              break;
              
            case GammaInteractionCalc::GeometryType::Rectangular:
              assert( (dim == 0) || (dim == 1) || (dim == 2) );
              if( (dim != 0) && (dim != 1) && (dim != 2) )
                return;
              
              if( (dim == 0) && !select->fitRectangularWidthThickness() )
                return;
              
              if( (dim == 1) && !select->fitRectangularHeightThickness() )
                return;
              
              if( (dim == 2) && !select->fitRectangularDepthThickness() )
                return;
              
              labeltxt = (dim == 0) ? "Width" : ((dim == 1) ? "Height" : "Depth");
              break;
              
            case GammaInteractionCalc::GeometryType::NumGeometryType:
              assert( 0 );
              return;
              break;
          }//switch( geom )
      
          
          boost::optional<double> *thicknessVal = nullptr;
          boost::optional<double> *toleranceVal = nullptr;
          
          
          switch( dim )
          {
            case 0:
              thicknessVal = &(select->truthThickness);
              toleranceVal = &(select->truthThicknessTolerance);
              break;
              
            case 1:
              thicknessVal = &(select->truthThicknessD2);
              toleranceVal = &(select->truthThicknessD2Tolerance);
              break;
              
            case 2:
              thicknessVal = &(select->truthThicknessD3);
              toleranceVal = &(select->truthThicknessD3Tolerance);
              break;
              
            default:
              throw std::logic_error( "Invalid truth dim" );
          }//switch( dim )
          
          assert( thicknessVal && toleranceVal );
          
          const int row = table->rowCount();
          WLabel *label = table->elementAt(row, 0)->addNew<WLabel>( labeltxt );
          WLineEdit *value = table->elementAt(row, 1)->addNew<WLineEdit>();

          value->setAutoComplete( false );
#if( BUILD_AS_OSX_APP || IOS )
          value->setAttributeValue( "autocorrect", "off" );
          value->setAttributeValue( "spellcheck", "off" );
#endif
          auto validator = std::make_shared<WRegExpValidator>( PhysicalUnits::sm_distanceUnitOptionalRegex );
          validator->setFlags( Wt::RegExpFlag::MatchCaseInsensitive );
          value->setValidator( validator );
          WidgetUtils::acceptThousandsCommas( value );
          WidgetUtils::addMissingDistanceUnit( value );
          label->setBuddy( value );
          
          if( *thicknessVal )
            value->setText( PhysicalUnits::printToBestLengthUnits( **thicknessVal, 4 ) );
          
          auto updateVal = [value,thicknessVal](){
            const string txt = value->text().toUTF8();
            if( txt.empty() )
            {
              thicknessVal->reset();
              return;
            }
            
            try
            {
              (*thicknessVal) = PhysicalUnits::stringToDistance( txt );
            }catch( ... )
            {
              if( *thicknessVal )
                value->setText( PhysicalUnits::printToBestLengthUnits( **thicknessVal, 4) );
              else
                value->setText( "" );
              
              passMessage( "Invalid distance: '" + txt + "'", WarningWidget::WarningMsgHigh );
            }//try / catch
          };//updateVal(...)
          
          value->changed().connect( this, updateVal );
          value->enterPressed().connect( this, updateVal );

          WLineEdit *tolerance = table->elementAt(row, 2)->addNew<WLineEdit>();

          tolerance->setAutoComplete( false );
#if( BUILD_AS_OSX_APP || IOS )
          tolerance->setAttributeValue( "autocorrect", "off" );
          tolerance->setAttributeValue( "spellcheck", "off" );
#endif

          auto tolValidator = std::make_shared<WRegExpValidator>( PhysicalUnits::sm_distanceUnitOptionalRegex );
          tolValidator->setFlags( Wt::RegExpFlag::MatchCaseInsensitive );
          tolerance->setValidator( tolValidator );
          WidgetUtils::acceptThousandsCommas( tolerance );
          WidgetUtils::addMissingDistanceUnit( tolerance );
          
          auto updateTolerance = [tolerance,toleranceVal](){
            const string txt = tolerance->text().toUTF8();
            if( txt.empty() )
            {
              toleranceVal->reset();
              return;
            }
            
            try
            {
              (*toleranceVal) = PhysicalUnits::stringToDistance( txt );
            }catch( ... )
            {
              if( *toleranceVal )
                tolerance->setText( PhysicalUnits::printToBestLengthUnits( **toleranceVal,4) );
              else
                tolerance->setText( "" );
              
              passMessage( "Invalid tolerance distance: '" + txt + "'", WarningWidget::WarningMsgHigh );
            }//try / catch
          };//updateVal(...)
          
          if( *toleranceVal )
            tolerance->setText( PhysicalUnits::printToBestLengthUnits( **toleranceVal ) );
          
          tolerance->changed().connect( this, updateTolerance );
          tolerance->enterPressed().connect( this, updateTolerance );
        };//setupLength lamda
        
        switch( geom )
        {
          case GammaInteractionCalc::GeometryType::Spherical:
            setupLength(0);
            break;
            
          case GammaInteractionCalc::GeometryType::CylinderEndOn:
          case GammaInteractionCalc::GeometryType::CylinderSideOn:
            setupLength(0);
            setupLength(1);
            break;
            
          case GammaInteractionCalc::GeometryType::Rectangular:
            setupLength(0);
            setupLength(1);
            setupLength(2);
            break;
            
          case GammaInteractionCalc::GeometryType::NumGeometryType:
            assert( 0 );
            break;
        }//switch( geometry() )
        
        
        if( select->fitForAnyMassFractions() )
        {
          const map<const SandiaDecay::Element *,vector<ShieldingSelect::NucMasFrac>> el_currentMassFractions
                                                        = select->sourceNuclideMassFractions();
          
          // Get rid of any truth mass-fractions, that are no longer self-attenuating sources
          set<const SandiaDecay::Nuclide *> nonexistent_nucs;
          
          for( const auto &prev_el_to_nuc_fracs : select->truthFitMassFractions )
          {
            const SandiaDecay::Element * const el = prev_el_to_nuc_fracs.first;
            const map<const SandiaDecay::Nuclide *,pair<double,double>> &prev_nuc_fracs = prev_el_to_nuc_fracs.second;
            
            const auto current_pos = el_currentMassFractions.find(el);
            if( current_pos == end(el_currentMassFractions) )
            {
              // The material no longer has this element, so we'll remove all its nuclides.
              const map<const SandiaDecay::Nuclide *,pair<double,double>> &prev_nucs = prev_el_to_nuc_fracs.second;
              for( const auto &prev_nuc_frac : prev_nucs )
                nonexistent_nucs.insert( prev_nuc_frac.first );
            }else
            {
              const vector<ShieldingSelect::NucMasFrac> &current_mass_fracs = current_pos->second;
              for( const auto &prev_nuc_frac : prev_nuc_fracs )
              {
                const SandiaDecay::Nuclide * const prev_nuc = prev_nuc_frac.first;
                const auto current_nuc_pos = std::find_if( begin(current_mass_fracs), end(current_mass_fracs),
                  [prev_nuc]( const ShieldingSelect::NucMasFrac &val ){
                    return prev_nuc == std::get<0>(val);
                });
                if( current_nuc_pos == end(current_mass_fracs) )
                  nonexistent_nucs.insert( prev_nuc );
              }
            }
          }//for( const auto &prev_el_to_nuc_fracs : select->truthFitMassFractions )
          
          
          for( const auto nuc : nonexistent_nucs )
          {
            for( auto &el_vals : select->truthFitMassFractions )
              el_vals.second.erase( nuc ); //a little wasteful to cal for every element, but whatever
          }
          
          for( const auto &el_nucfracs : el_currentMassFractions )
          {
            const SandiaDecay::Element *el = el_nucfracs.first;
            const vector<ShieldingSelect::NucMasFrac> &currentMassFractions = el_nucfracs.second;
            
            for( const tuple<const SandiaDecay::Nuclide *,double,bool> &mass_frac : currentMassFractions )
            {
              const SandiaDecay::Nuclide * const nuclide = get<0>(mass_frac);
              
              const int row = table->rowCount();
              WLabel *label = table->elementAt(row, 0)->addNew<WLabel>( (nuclide ? nuclide->symbol : "Other") + " mass frac." );

              NativeFloatSpinBox *value = table->elementAt(row, 1)->addNew<NativeFloatSpinBox>();
              value->setSpinnerHidden( true );
              value->setRange( 0.0, 1.0 );
              value->setText( "" );
              label->setBuddy( value );

              NativeFloatSpinBox *tolerance = table->elementAt(row, 2)->addNew<NativeFloatSpinBox>();
              tolerance->setSpinnerHidden( true );
              tolerance->setRange( 0.0, 1.0 );
              tolerance->setText( "" );
              
              map<const SandiaDecay::Nuclide *,pair<double,double>> &truthNucs = select->truthFitMassFractions[el];
              
              const auto pos = truthNucs.find(nuclide);
              if( pos != end(truthNucs) )
              {
                const double truthval = pos->second.first;
                const double truthtol = pos->second.second;
                value->setValue( truthval );
                tolerance->setValue( truthtol );
              }
              
              auto updateValAndTol = [select,value,tolerance,nuclide,&truthNucs](){
                if( value->text().empty() || tolerance->text().empty() )
                {
                  truthNucs.erase(nuclide);
                  return;
                }
                
                const double truthval = value->value();
                const double truthtol = tolerance->value();
                truthNucs[nuclide] = make_pair(truthval, truthtol);
              };//updateValAndTol(...)
              
              value->valueChanged().connect( this, updateValAndTol );
              tolerance->valueChanged().connect( this, updateValAndTol );
            }//for( const pair<const SandiaDecay::Nuclide *,double> &mass_frac : currentMassFractions )
          }//for( const auto &el_nucfracs : el_currentMassFractions )
        }//if( select->fitForAnyMassFractions() )
      }//if( generic material ) / else
    }//for( WWidget *widget : m_shieldingSelects->children() )
  }catch( std::exception &e )
  {
    contents->clear();
    WText *txt = contents->addNew<WText>( e.what() );
    txt->setInline( false );
  }//try / catch

  
  WPushButton *button = window->addCloseButtonToFooter("Okay", WidgetUtils::ButtonRole::Affirm );
  button->clicked().connect( window, [window](){ AuxWindow::deleteAuxWindow( window ); } );

  window->centerWindow();
  window->disableCollapse();
  window->rejectWhenEscapePressed();
  window->finished().connect( window, [window](){ AuxWindow::deleteAuxWindow( window ); } );
  window->resizeToFitOnScreen();
  window->show();
}//showInputTruthValuesWindow()


void ShieldingSourceDisplay::setFitQuantitiesToDefaultValues()
{
  const int nnuc = m_sourceModel->numNuclides();
  for( int i = 0; i < nnuc; ++i )
  {
    const SandiaDecay::Nuclide *nuc = m_sourceModel->nuclide( i );
    assert( nuc );
    
    const SandiaDecay::Nuclide *ageNuc = m_sourceModel->ageDefiningNuclide( nuc );
    const ShieldingSourceFitCalc::ModelSourceType sourceType = m_sourceModel->sourceType( i );
    const bool selfAttNuc = (sourceType == ShieldingSourceFitCalc::ModelSourceType::Intrinsic);
    
    // For self-attenuating shieldings, we'll just test the shielding thickness
    // For nuclides whose age is controlled by another nuclide, we dont need to test age.
    if( selfAttNuc || (ageNuc && (ageNuc != nuc)) )
      continue;
    
    if( m_sourceModel->fitActivity(i) )
    {
      WModelIndex index = m_sourceModel->index( i, SourceFitModel::kActivity );
      const bool useCi = !UserPreferences::preferenceValue<bool>( "DisplayBecquerel", m_specViewer );
      if( useCi )
        m_sourceModel->setData( index, "1 mCi" );
      else
        m_sourceModel->setData( index, "37 MBq" );
    }//if( fit activity )
    
    if( m_sourceModel->fitAge(i) )
    {
      string agestr;
      PeakDef::defaultDecayTime( nuc, &agestr );
      WModelIndex index = m_sourceModel->index( i, SourceFitModel::kAge );
      m_sourceModel->setData( index, agestr );
    }//if( fit age )
  }//for( int i = 0; i < nnuc; ++i )
  
  
  for( WWidget *widget : m_shieldingSelects->children() )
  {
    ShieldingSelect *select = dynamic_cast<ShieldingSelect *>(widget);
    if( !select )
      continue;
    
    if( select->isGenericMaterial() )
    {
      if( select->fitArealDensity() )
        select->arealDensityEdit()->setText( "0" );
      if( select->fitAtomicNumber() )
        select->atomicNumberEdit()->setText( "26" );
    }else
    {
      shared_ptr<const Material> mat = select->material();
      if( !mat || select->fitForAnyMassFractions() )
        continue;
      
      switch( geometry() )
      {
        case GammaInteractionCalc::GeometryType::Spherical:
          if( select->fitThickness() )
            select->setSphericalThickness( 1.0*PhysicalUnits::cm );
          break;
          
        case GammaInteractionCalc::GeometryType::CylinderEndOn:
        case GammaInteractionCalc::GeometryType::CylinderSideOn:
          if( select->fitCylindricalRadiusThickness() )
            select->setCylindricalRadiusThickness( 0.5*PhysicalUnits::cm );
          if( select->fitCylindricalLengthThickness() )
            select->setCylindricalLengthThickness( 0.5*PhysicalUnits::cm );
          break;
          
        case GammaInteractionCalc::GeometryType::Rectangular:
          if( select->fitRectangularWidthThickness() )
            select->setRectangularWidthThickness( 0.5*PhysicalUnits::cm );
          if( select->fitRectangularHeightThickness() )
            select->setRectangularHeightThickness( 0.5*PhysicalUnits::cm );
          if( select->fitRectangularDepthThickness() )
            select->setRectangularDepthThickness( 0.5*PhysicalUnits::cm );
          break;
          
        case GammaInteractionCalc::GeometryType::NumGeometryType:
          assert( 0 );
          break;
      }//switch( geometry() )
    }//if( generic material ) / else
  }//for( WWidget *widget : m_shieldingSelects->children() )
}//void setFitQuantitiesToDefaultValues()



std::tuple<int,int,bool> ShieldingSourceDisplay::numTruthValuesForFitValues()
{
  bool isValid = true;
  int nFitQuantities = 0, nQuantitiesCan = 0;
  
  const int nnuc = m_sourceModel->numNuclides();
  for( int i = 0; i < nnuc; ++i )
  {
    const SandiaDecay::Nuclide *nuc = m_sourceModel->nuclide( i );
    assert( nuc );
    
    const SandiaDecay::Nuclide *ageNuc = m_sourceModel->ageDefiningNuclide( nuc );
    const ShieldingSourceFitCalc::ModelSourceType sourceType = m_sourceModel->sourceType( i );
    const bool selfAttNuc = (sourceType == ShieldingSourceFitCalc::ModelSourceType::Intrinsic);
    
    // For self-attenuating shieldings, we'll just test the shielding thickness
    // For nuclides whose age is controlled by another nuclide, we dont need to test age.
    if( selfAttNuc || (ageNuc && (ageNuc != nuc)) )
      continue;
    
    if( m_sourceModel->fitActivity(i) )
    {
      const boost::optional<double> activity = m_sourceModel->truthActivity(i);
      const boost::optional<double> tolerance = m_sourceModel->truthActivityTolerance(i);
      nFitQuantities += 1;
      nQuantitiesCan += (activity && tolerance);
      if( !(activity && tolerance) )
      {
        auto actindex = m_sourceModel->index( i, SourceFitModel::kTruthActivity );
        auto tolindex = m_sourceModel->index( i, SourceFitModel::kTruthActivityTolerance );
        
        cerr << "Dont have: (activity && tolerance): (" << !!activity << " && " << !!tolerance << ") -> via data -> ("
        << asString(actindex.data()) << ", " << asString(tolindex.data()) << ")" << endl;
      }
    }//if( fit activity )
    
    if( m_sourceModel->fitAge(i) )
    {
      const boost::optional<double> age = m_sourceModel->truthAge(i);
      const boost::optional<double> tolerance = m_sourceModel->truthAgeTolerance(i);
      nFitQuantities += 1;
      nQuantitiesCan += (age && tolerance);
      if( !(age && tolerance) )
        cerr << "Dont have: (age && tolerance)" << endl;
    }//if( fit age )
  }//for( int i = 0; i < nnuc; ++i )
  
  
  for( WWidget *widget : m_shieldingSelects->children() )
  {
    ShieldingSelect *select = dynamic_cast<ShieldingSelect *>(widget);
    if( !select )
      continue;
    
    if( select->isGenericMaterial() )
    {
      if( select->fitArealDensity() )
      {
        if( select->truthAD && select->truthADTolerance )
          nQuantitiesCan += 1;
        nFitQuantities += 1;
      }//if( fit AD )
      
      if( select->fitAtomicNumber() )
      {
        if( select->truthAN && select->truthANTolerance )
          nQuantitiesCan += 1;
        nFitQuantities += 1;
      }//if( fit AN )
    }else
    {
      shared_ptr<const Material> mat = select->material();
      if( !mat )
      {
        cerr << "Dont have: Couldnt get material" << endl;
        isValid = false;
        continue;
      }
      
      switch( geometry() )
      {
        case GammaInteractionCalc::GeometryType::Spherical:
          if( select->fitThickness() )
          {
            if( select->truthThickness && select->truthThicknessTolerance )
              nQuantitiesCan += 1;
            nFitQuantities += 1;
          }//if( fit thickness )
          break;
          
        case GammaInteractionCalc::GeometryType::CylinderEndOn:
        case GammaInteractionCalc::GeometryType::CylinderSideOn:
          if( select->fitCylindricalRadiusThickness() )
          {
            if( select->truthThickness && select->truthThicknessTolerance )
              nQuantitiesCan += 1;
            nFitQuantities += 1;
          }//if( fit thickness )
          
          if( select->fitCylindricalLengthThickness() )
          {
            if( select->truthThicknessD2 && select->truthThicknessD2Tolerance )
              nQuantitiesCan += 1;
            nFitQuantities += 1;
          }//if( fit thickness )
          break;
          
          
        case GammaInteractionCalc::GeometryType::Rectangular:
          if( select->fitRectangularWidthThickness() )
          {
            if( select->truthThickness && select->truthThicknessTolerance )
              nQuantitiesCan += 1;
            nFitQuantities += 1;
          }
          
          if( select->fitRectangularHeightThickness() )
          {
            if( select->truthThicknessD2 && select->truthThicknessD2Tolerance )
              nQuantitiesCan += 1;
            nFitQuantities += 1;
          }
          
          if( select->fitRectangularDepthThickness() )
          {
            if( select->truthThicknessD3 && select->truthThicknessD3Tolerance )
              nQuantitiesCan += 1;
            nFitQuantities += 1;
          }
          break;
          
        case GammaInteractionCalc::GeometryType::NumGeometryType:
          assert( 0 );
          break;
      }//switch( geometry() )
      
      
      map<const SandiaDecay::Element *,vector<ShieldingSelect::NucMasFrac>> currentElAndMassFractions
                                                            = select->sourceNuclideMassFractions();
        
      for( const auto &el_nucs : currentElAndMassFractions )
      {
        const SandiaDecay::Element * const el = el_nucs.first;
        const vector<ShieldingSelect::NucMasFrac> &currentMassFractions = el_nucs.second;
        for( const auto &current_nuc_frac : currentMassFractions )
        {
          nFitQuantities += 1;
          
          const auto is0To1 = []( const double v ) -> bool { return (v >= 0.0) && (v <= 1.0); };
          if( select->truthFitMassFractions.count(el) )
          {
            const auto &nucs = select->truthFitMassFractions[el];
            auto pos = nucs.find( get<0>(current_nuc_frac) );
            nQuantitiesCan += ((pos != end(nucs))
                               && is0To1(pos->second.first) && is0To1(pos->second.second) );
          }
        }//for( const auto &prev_nuc_frac : select->truthFitMassFractions )
      }//for( const auto &el_nucs : currentMassFractions )
    }//if( generic material ) / else
  }//for( WWidget *widget : m_shieldingSelects->children() )
  
  if( nQuantitiesCan != nFitQuantities )
  {
    cerr << "Dont have: nQuantitiesCan != nFitQuantities (" << nQuantitiesCan << " != " << nFitQuantities << ")" << endl;
    isValid = false;
  }
  
  if( !nQuantitiesCan )
  {
    cerr << "Dont have: !nQuantitiesCan: " << nQuantitiesCan << endl;
    isValid = false;
  }
  
  return std::tuple<int,int,bool>( nQuantitiesCan, nFitQuantities, isValid );
}//bool haveTruthValuesForAllFitValues()


tuple<bool,int,int,vector<string>> ShieldingSourceDisplay::testCurrentFitAgainstTruth()
{
  bool successful = true;
  int numCorrect = 0, numTested = 0;
  vector<string> textInfoLines;

  try
  {
    const int nnuc = m_sourceModel->numNuclides();
    for( int i = 0; i < nnuc; ++i )
    {
      const SandiaDecay::Nuclide *nuc = m_sourceModel->nuclide( i );
      assert( nuc );
      
      const SandiaDecay::Nuclide *ageNuc = m_sourceModel->ageDefiningNuclide( nuc );
      const ShieldingSourceFitCalc::ModelSourceType sourceType = m_sourceModel->sourceType( i );
      const bool selfAttNuc = (sourceType == ShieldingSourceFitCalc::ModelSourceType::Intrinsic);
      
      // For self-attenuating shieldings, we'll just test the shielding thickness
      // For nuclides whose age is controlled by another nuclide, we dont need to test age.
      if( selfAttNuc || (ageNuc && (ageNuc != nuc)) )
        continue;
      
      if( m_sourceModel->fitActivity(i) )
      {
        boost::optional<double> truthAct = m_sourceModel->truthActivity(i);
        boost::optional<double> tolerance = m_sourceModel->truthActivityTolerance(i);
        
        if( !truthAct || !tolerance )
        {
          successful = false;
          textInfoLines.push_back( "Did not have truth value for " + nuc->symbol + " activity." );
          continue;
        }
        
        const double fitAct = m_sourceModel->activity(i);
        const bool closeEnough = (fabs(*truthAct - fitAct) < *tolerance);
        
        numTested += 1;
        numCorrect += closeEnough;
        
        textInfoLines.push_back( "For " + nuc->symbol + " fit activity "
                                + PhysicalUnits::printToBestActivityUnits(fitAct)
                                + DetectorPeakResponse::det_eff_geom_type_postfix(m_sourceModel->detType()) + " with the"
                                " truth value of "
                                + PhysicalUnits::printToBestActivityUnits(*truthAct)
                                + DetectorPeakResponse::det_eff_geom_type_postfix(m_sourceModel->detType())
                                + " and tolerance "
                                + PhysicalUnits::printToBestActivityUnits(*tolerance)
                                + DetectorPeakResponse::det_eff_geom_type_postfix(m_sourceModel->detType())
                                + (closeEnough ? " - within tolerance." : " - out of tolerance." )
                                );
      }//if( fit activity )
      
      if( m_sourceModel->fitAge(i) )
      {
        const boost::optional<double> truthAge = m_sourceModel->truthAge(i);
        const boost::optional<double> tolerance = m_sourceModel->truthAgeTolerance(i);
        
        if( !truthAge || !tolerance )
        {
          successful = false;
          textInfoLines.push_back( "Did not have truth value for " + nuc->symbol + " age." );
          continue;
        }
        
        const double fitAge = m_sourceModel->age(i);
        const bool closeEnough = (fabs(*truthAge - fitAge) < *tolerance);
        
        numTested += 1;
        numCorrect += closeEnough;
        
        textInfoLines.push_back( "For " + nuc->symbol + " fit age "
                                + PhysicalUnits::printToBestTimeUnits(fitAge) + " with the"
                                " truth value of "
                                + PhysicalUnits::printToBestTimeUnits(*truthAge)
                                + " and tolerance "
                                + PhysicalUnits::printToBestTimeUnits(*tolerance)
                                + (closeEnough ? " - within tolerance." : " - out of tolerance." )
                                );
      }//if( fit age )
    }//for( int i = 0; i < nnuc; ++i )
    
    
    for( WWidget *widget : m_shieldingSelects->children() )
    {
      ShieldingSelect *select = dynamic_cast<ShieldingSelect *>(widget);
      if( !select )
        continue;
      
      if( select->isGenericMaterial() )
      {
        if( select->fitArealDensity() )
        {
          if( !select->truthAD || !select->truthADTolerance )
          {
            successful = false;
            textInfoLines.push_back( "Did not have truth AD for generic shielding" );
            continue;
          }
          
          // `arealDensity()` is in InterSpec internal units, while `truthAD` is the raw g/cm2
          //  number the user typed in - so convert before comparing (cf. the same check in
          //  test_ShieldingSourceFitCalc.cpp's FitAnalystShieldingSourcecases).
          const double fitAD = select->arealDensity() / (PhysicalUnits::g/PhysicalUnits::cm2);
          const bool closeEnough = (fabs(*select->truthAD - fitAD) < *select->truthADTolerance);

          numTested += 1;
          numCorrect += closeEnough;

          textInfoLines.push_back( "For Generic Shielding fit AD " + std::to_string(fitAD)
                                  + " with the truth value of " + std::to_string(*select->truthAD)
                                  + " and tolerance " + std::to_string(*select->truthADTolerance)
                                  + (closeEnough ? " - within tolerance." : " - out of tolerance." )
                                  );
        }//if( fit AD )
        
        if( select->fitAtomicNumber() )
        {
          if( !select->truthAN || !select->truthANTolerance )
          {
            successful = false;
            textInfoLines.push_back( "Did not have truth AN for generic shielding" );
            continue;
          }
          
          const double fitAN = select->atomicNumber();
          const bool closeEnough = (fabs(*select->truthAN - fitAN) < *select->truthANTolerance);
          
          numTested += 1;
          numCorrect += closeEnough;
          
          textInfoLines.push_back( "For Generic Shielding fit AN " + std::to_string(fitAN)
                                  + " with the truth value of " + std::to_string(*select->truthAN)
                                  + " and tolerance " + std::to_string(*select->truthANTolerance)
                                  + (closeEnough ? " - within tolerance." : " - out of tolerance." )
                                  );
        }//if( fit AN )
      }else
      {
        shared_ptr<const Material> mat = select->material();
        if( !mat )
        {
          successful = false;
          textInfoLines.push_back( "There was an invalid material." );
          continue;
        }
        
        const auto geom = geometry();
        auto checkDimension = [select, geom, mat, &successful, &textInfoLines, &numTested, &numCorrect]( const int dim ){
          
          string labeltxt;
          bool fitdim = false;
          double fitValue = 0.0;
          boost::optional<double> *thicknessVal = nullptr;
          boost::optional<double> *toleranceVal = nullptr;
          
          switch( geom )
          {
            case GammaInteractionCalc::GeometryType::Spherical:
              labeltxt = "thickness";
              fitdim = select->fitThickness();
              fitValue = select->thickness();
              thicknessVal = &(select->truthThickness);
              toleranceVal = &(select->truthThicknessTolerance);
              break;
              
            case GammaInteractionCalc::GeometryType::CylinderEndOn:
            case GammaInteractionCalc::GeometryType::CylinderSideOn:
              if( dim == 0 )
              {
                labeltxt = "cyl. radius";
                fitdim = select->fitCylindricalRadiusThickness();
                fitValue = select->cylindricalRadiusThickness();
                thicknessVal = &(select->truthThickness);
                toleranceVal = &(select->truthThicknessTolerance);
              }else if( dim == 1 )
              {
                labeltxt = "cyl. length";
                fitdim = select->fitCylindricalLengthThickness();
                fitValue = select->cylindricalLengthThickness();
                thicknessVal = &(select->truthThicknessD2);
                toleranceVal = &(select->truthThicknessD2Tolerance);
              }else
              {
                assert( 0 );
                throw std::logic_error( "invalid dim" );
              }
              break;
              
            case GammaInteractionCalc::GeometryType::Rectangular:
              if( dim == 0 )
              {
                labeltxt = "rect. width";
                fitdim = select->fitRectangularWidthThickness();
                fitValue = select->rectangularWidthThickness();
                thicknessVal = &(select->truthThickness);
                toleranceVal = &(select->truthThicknessTolerance);
              }else if( dim == 1 )
              {
                labeltxt = "rect. height";
                fitdim = select->fitRectangularHeightThickness();
                fitValue = select->rectangularHeightThickness();
                thicknessVal = &(select->truthThicknessD2);
                toleranceVal = &(select->truthThicknessD2Tolerance);
              }else if( dim == 2 )
              {
                labeltxt = "rect. depth";
                fitdim = select->fitRectangularDepthThickness();
                fitValue = select->rectangularDepthThickness();
                thicknessVal = &(select->truthThicknessD3);
                toleranceVal = &(select->truthThicknessD3Tolerance);
              }else
              {
                assert( 0 );
                throw std::logic_error( "invalid dim" );
              }
              break;
              
            case GammaInteractionCalc::GeometryType::NumGeometryType:
              assert( 0 );
              break;
          }//switch( geometry() )
          
          assert( thicknessVal && toleranceVal );
          
          if( !fitdim || !thicknessVal || !toleranceVal )
            return;
          
          if( !(*thicknessVal) || !(*toleranceVal) )
          {
            successful = false;
            textInfoLines.push_back( "Missing truth " + labeltxt + " for shielding '" + mat->name + "'" );
            return;
          }
          
          const bool closeEnough = (fabs((**thicknessVal) - fitValue) < (**toleranceVal));
          
          numTested += 1;
          numCorrect += closeEnough;
          
          textInfoLines.push_back( "For shielding '" + mat->name + "' fit " + labeltxt + " "
                                  + PhysicalUnits::printToBestLengthUnits(fitValue,4)
                                  + " with the truth value of "
                                  + PhysicalUnits::printToBestLengthUnits(**thicknessVal,4)
                                  + " and tolerance "
                                  + PhysicalUnits::printToBestLengthUnits(**toleranceVal)
                                  + (closeEnough ? " - within tolerance." : " - out of tolerance." )
                                  );
        };//auto checkDimension
        
        
        switch( geometry() )
        {
          case GammaInteractionCalc::GeometryType::Spherical:
            checkDimension(0);
            break;
            
          case GammaInteractionCalc::GeometryType::CylinderEndOn:
          case GammaInteractionCalc::GeometryType::CylinderSideOn:
            checkDimension(0);
            checkDimension(1);
            break;
            
          case GammaInteractionCalc::GeometryType::Rectangular:
            checkDimension(0);
            checkDimension(1);
            checkDimension(2);
            break;
            
          case GammaInteractionCalc::GeometryType::NumGeometryType:
            break;
        }//switch( geometry() )
        
        
        {//Begin check mass-fractions
          auto checkMassFrac = [select, mat, &successful, &textInfoLines, &numTested, &numCorrect](
                                    const SandiaDecay::Element * const el,
                                    const SandiaDecay::Nuclide * const nuc, const double value ){
            assert( el );
            const auto el_pos = select->truthFitMassFractions.find(el);
            if( el_pos == end(select->truthFitMassFractions) )
            {
              successful = false;
              textInfoLines.push_back( "Missing truth mass-fraction for element " + (el ? el->symbol : string("nullptr")) );
              return;
            }
            
            const string nuc_name = (nuc ? nuc->symbol : string("other nucs"));
            const map<const SandiaDecay::Nuclide *,pair<double,double>> &nucs = el_pos->second;
            const auto truth_pos = nucs.find(nuc);
            if( truth_pos == end(nucs) )
            {
              successful = false;
              textInfoLines.push_back( "Missing truth mass-fraction for " + nuc_name );
              return;
            }
                                  
            const double truthval = truth_pos->second.first;
            const double truthtol = truth_pos->second.second;
            if( (truthval < 0.0) || (truthval > 1.0) || (truthtol < 0.0) || (truthtol > 1.0) )
            {
              successful = false;
              textInfoLines.push_back( "Invalid truth mass-fraction for " + nuc_name );
              return;
            }
            
            numTested += 1;
            const bool closeEnough = ((value >= (truthval - truthtol)) && (value <= (truthval + truthtol)));
            numCorrect += closeEnough;
            
            textInfoLines.push_back( "For shielding '" + mat->name + "' fit " + nuc_name
                                     + " to have mass fraction " + SpecUtils::printCompact(value, 5)
                                     + " with the truth value of " + SpecUtils::printCompact(truthval,5)
                                     + " and tolerance " + SpecUtils::printCompact(truthtol,5)
                                     + (closeEnough ? " - within tolerance." : " - out of tolerance." ) );
          };//checkMassFrac( ... )
          
          const map<const SandiaDecay::Element *,vector<ShieldingSelect::NucMasFrac>> gui_mass_fracs
                                        = select->sourceNuclideMassFractions();
          for( const auto &el_nucs : gui_mass_fracs )
          {
            const SandiaDecay::Element * const el = el_nucs.first;
            const vector<ShieldingSelect::NucMasFrac> &nucs = el_nucs.second;
            for( const auto &nuc_frac : nucs )
            {
              const SandiaDecay::Nuclide * const nuc = std::get<0>(nuc_frac);
              const double frac = std::get<1>(nuc_frac);
              const bool fit = std::get<2>(nuc_frac);
              if( fit )
                checkMassFrac( el, nuc, frac );
            }//for( const auto &prev_nuc_frac : select->truthFitMassFractions )
          }//for( const auto &el_nucs : gui_mass_fracs )
        }//End check mass-fractions
        
      }//if( generic material ) / else
    }//for( WWidget *widget : m_shieldingSelects->children() )
    
    successful = (successful && numTested);
  }catch( std::exception &e )
  {
    successful = false;
    textInfoLines.push_back( "Caught exception during testing: " + string(e.what()) );
  }//try / catch
  
  return tuple<bool,int,int,vector<string>>( successful, numCorrect, numTested, textInfoLines );
}//std::tuple<bool,int,int,std::vector<std::string>> testCurrentFitAgainstTruth();



#endif //INCLUDE_ANALYSIS_TEST_SUITE



void ShieldingSourceDisplay::multiNucsPerPeakChanged()
{
  UndoRedoManager *undoRedo = UndoRedoManager::instance();
  if( undoRedo && !undoRedo->isInUndoOrRedo() )
  {
    auto undo_redo = [](){
      ShieldingSourceDisplay *display = InterSpec::instance()->shieldingSourceFit();
      if( display )
      {
        display->m_multiIsoPerPeak->setChecked( !display->m_multiIsoPerPeak->isChecked() );
        display->multiNucsPerPeakChanged();
      }
    };
    
    undoRedo->addUndoRedoStep( undo_redo, undo_redo, "Multiple nuclides per peak changed" );
  }//if( undoRedo )
  
  m_clusterWidth->setDisabled( !m_multiIsoPerPeak->isChecked() );
  if( m_clusterWidth->label() )
    m_clusterWidth->label()->setDisabled( !m_multiIsoPerPeak->isChecked() );

  // Whether a fitted nuclide's activity includes in-growth from other fitted sources changes.
  if( m_backDecaySpec.enabled )
    updateBackDecayDisplay();

  updateChi2Chart();
}//void multiNucsPerPeakChanged()


void ShieldingSourceDisplay::clusterWidthChanged()
{
  const double prev_width = m_photopeak_cluster_sigma;

  const double new_width = std::min( 10.0, std::max( 0.0, static_cast<double>(m_clusterWidth->value()) ) );
  if( new_width == m_clusterWidth->value() )
    m_clusterWidth->setValue( new_width );

  m_photopeak_cluster_sigma = new_width;
  m_sourceModel->setPhotopeakClusterSigma( new_width );

  
  UndoRedoManager *undoRedo = UndoRedoManager::instance();
  if( undoRedo && !undoRedo->isInUndoOrRedo() )
  {
    auto undo_redo = [prev_width, new_width]( const bool undo ){
      ShieldingSourceDisplay *display = InterSpec::instance()->shieldingSourceFit();
      if( display )
      {
        display->m_photopeak_cluster_sigma = undo ? prev_width : new_width;
        display->m_clusterWidth->setValue( display->m_photopeak_cluster_sigma );
        display->m_sourceModel->setPhotopeakClusterSigma( display->m_photopeak_cluster_sigma );
        display->updateChi2Chart();
      }
    };
    
    undoRedo->addUndoRedoStep( [undo_redo](){undo_redo(true);},
                              [undo_redo](){undo_redo(false);},
                              "Cluster width changed" );
  }//if( undoRedo )

  updateChi2Chart();
}//void clusterWidthChanged()

void ShieldingSourceDisplay::attenuateForAirChanged()
{
  UndoRedoManager *undoRedo = UndoRedoManager::instance();
  if( undoRedo && !undoRedo->isInUndoOrRedo() )
  {
    auto undo_redo = [](){
      ShieldingSourceDisplay *display = InterSpec::instance()->shieldingSourceFit();
      if( display )
      {
        display->m_attenForAir->setChecked( !display->m_attenForAir->isChecked() );
        display->attenuateForAirChanged();
      }
    };
    
    undoRedo->addUndoRedoStep( undo_redo, undo_redo, "Attenuate for air changed" );
  }//if( undoRedo )
  
  updateChi2Chart();
}


void ShieldingSourceDisplay::backgroundPeakSubChanged()
{
  UndoRedoManager *undoRedo = UndoRedoManager::instance();
  if( undoRedo && !undoRedo->isInUndoOrRedo() )
  {
    auto undo_redo = [](){
      ShieldingSourceDisplay *display = InterSpec::instance()->shieldingSourceFit();
      if( display )
      {
        display->m_backgroundPeakSub->setChecked( !display->m_backgroundPeakSub->isChecked() );
        display->backgroundPeakSubChanged();
      }
    };
    
    undoRedo->addUndoRedoStep( undo_redo, undo_redo, "Background peak subtraction changed." );
  }//if( undoRedo )
  
  
  if( m_backgroundPeakSub->isChecked() )
  {
    std::shared_ptr<const SpecMeas> back = m_specViewer->measurment(SpecUtils::SpectrumType::Background);
    
    if( !back )
    {
      m_backgroundPeakSub->setUnChecked();
      passMessage( WString::tr("ssd-warn-no-back-spec"), WarningWidget::WarningMsgHigh );
      return;
    }//if( !back )
    
    std::shared_ptr<const std::deque< std::shared_ptr<const PeakDef> > > peaks;
    
    const set<int> &displayed = m_specViewer->displayedSamples(SpecUtils::SpectrumType::Background);
    peaks = back->peaks( displayed );
    
    // Check for missing background peaks (including the case of no peaks at all).
    // If auto-search finds candidates, a dialog will be shown offering to add them.
    if( checkForMissingBackgroundPeaks( false ) )
      return;

    if( !peaks || peaks->empty() )
    {
      m_backgroundPeakSub->setUnChecked();
      passMessage( WString::tr("ssd-warn-no-back-peaks-toggle"), WarningWidget::WarningMsgHigh );
      return;
    }//if( !peaks || peaks->empty() )
  }else
  {
    // We could reset the skip flag when unchecking, so the check runs next time
    //m_skipBackgroundPeakCheck = false;
  }//if( m_backgroundPeakSub->isChecked() ) / else

  updateChi2Chart();
}//void backgroundPeakSubChanged()


bool ShieldingSourceDisplay::checkForMissingBackgroundPeaks( const bool triggeredFromFit )
{
  if( m_skipBackgroundPeakCheck )
    return false;

  if( !m_backgroundPeakSub->isChecked() )
    return false;

  const shared_ptr<const deque<PeakModel::PeakShrdPtr>> foreground_peaks = m_peakModel->peaks();
  if( !foreground_peaks || foreground_peaks->empty() )
    return false;

  // Only the peaks used in the fit matter
  vector<shared_ptr<const PeakDef>> fit_peaks;
  for( const shared_ptr<const PeakDef> &fg_peak : *foreground_peaks )
  {
    if( fg_peak && fg_peak->useForShieldingSourceFit() )
      fit_peaks.push_back( fg_peak );
  }

  // Saying "no" stops us asking again for this foreground; whatever the user does, a fit that was
  //  waiting on the answer then carries on.  The dialogs handlers are tied to `this`, so are
  //  disconnected if this tool is closed first.
  const auto on_done = [this, triggeredFromFit]( const PeakSearchGuiUtils::MissingBackPeaksOutcome outcome ){
    const bool skip = (outcome == PeakSearchGuiUtils::MissingBackPeaksOutcome::Declined)
                      || (triggeredFromFit && (outcome == PeakSearchGuiUtils::MissingBackPeaksOutcome::NoBackground));
    setSkipBackgroundPeakCheckAndOrDoFit( skip ? std::optional<bool>(true) : std::nullopt, triggeredFromFit );
  };

  return PeakSearchGuiUtils::prompt_to_add_missing_background_peaks( m_specViewer, fit_peaks, this, on_done );
}//bool checkForMissingBackgroundPeaks( bool )


void ShieldingSourceDisplay::setSkipBackgroundPeakCheckAndOrDoFit( const std::optional<bool> setSkip, const std::optional<bool> doFit )
{
  if( setSkip.has_value() )
    m_skipBackgroundPeakCheck = setSkip.value();
  if( doFit.has_value() && doFit.value() )
    doModelFit( true, false );
}


void ShieldingSourceDisplay::sameIsotopesAgeChanged()
{
  UndoRedoManager *undoRedo = UndoRedoManager::instance();
  if( undoRedo && !undoRedo->isInUndoOrRedo() )
  {
    auto undo_redo = [](){
      ShieldingSourceDisplay *display = InterSpec::instance()->shieldingSourceFit();
      if( display )
      {
        display->m_sameIsotopesAge->setChecked( !display->m_sameIsotopesAge->isChecked() );
        display->sameIsotopesAgeChanged();
      }
    };
    
    undoRedo->addUndoRedoStep( undo_redo, undo_redo, "Isotope age grouping changed." );
  }//if( undoRedo )
  
  
  m_sourceModel->setUseSameAgeForIsotopes( m_sameIsotopesAge->isChecked() );
  updateChi2Chart();
}//void sameIsotopesAgeChanged()


void ShieldingSourceDisplay::decayCorrectChanged()
{
  UndoRedoManager *undoRedo = UndoRedoManager::instance();
  if( undoRedo && !undoRedo->isInUndoOrRedo() )
  {
    auto undo_redo = [](){
      ShieldingSourceDisplay *display = InterSpec::instance()->shieldingSourceFit();
      if( display )
      {
        display->m_decayCorrect->setChecked( !display->m_decayCorrect->isChecked() );
        display->decayCorrectChanged();
      }
    };
    
    undoRedo->addUndoRedoStep( undo_redo, undo_redo, "Decay correct activity changed." );
  }//if( undoRedo )
  
  updateChi2Chart();
}//void decayCorrectChanged()


void ShieldingSourceDisplay::drfUncertMethodChanged()
{
  const int new_index = m_drfUncertMethodCombo->currentIndex();
  const int old_index = m_lastDrfUncertMethodIndex;
  m_lastDrfUncertMethodIndex = new_index;

  UndoRedoManager *undoRedo = UndoRedoManager::instance();
  if( undoRedo && !undoRedo->isInUndoOrRedo() && (old_index != new_index) )
  {
    auto set_to = []( const int index ){
      ShieldingSourceDisplay *display = InterSpec::instance()->shieldingSourceFit();
      if( display )
      {
        display->m_drfUncertMethodCombo->setCurrentIndex( index );
        display->drfUncertMethodChanged();
      }
    };
    undoRedo->addUndoRedoStep( std::bind(set_to, old_index), std::bind(set_to, new_index),
                               "Detector-efficiency uncertainty method changed." );
  }//if( undoRedo )

  updateChi2Chart();
}//void drfUncertMethodChanged()


void ShieldingSourceDisplay::drfUncertAssumedChanged()
{
  UndoRedoManager *undoRedo = UndoRedoManager::instance();
  if( undoRedo && !undoRedo->isInUndoOrRedo() )
  {
    auto undo_redo = [](){
      ShieldingSourceDisplay *display = InterSpec::instance()->shieldingSourceFit();
      if( display )
      {
        display->m_drfUncertAssumedCb->setChecked( !display->m_drfUncertAssumedCb->isChecked() );
        display->drfUncertAssumedChanged();
      }
    };

    undoRedo->addUndoRedoStep( undo_redo, undo_redo, "Use assumed detector-efficiency uncertainty changed." );
  }//if( undoRedo )

  updateChi2Chart();
}//void drfUncertAssumedChanged()


void ShieldingSourceDisplay::correctForCascadeChanged()
{
  using GammaInteractionCalc::CascadeSummingCalc;

  // Checking the option requires the DRF to carry total-efficiency info; if it
  //  does not, un-check and point the user at the detector editor.
  const shared_ptr<const DetectorPeakResponse> det = m_detectorDisplay->detector();
  if( m_correctForCascade->isChecked() && !CascadeSummingCalc::drfHasNeededInfo(det) )
  {
    m_correctForCascade->setChecked( false );

    // The detector editor can't add total efficiency to a fixed-geometry DRF.
    if( det && det->isFixedGeometry() )
    {
      SimpleDialog::make<SimpleDialog>( WString::tr("ssd-cascade-need-total-eff-title"),
                                        WString::tr("ssd-cascade-fixed-geom-no-info-msg") );
      updateFixedGeomMcAvailability();
      return;
    }

    SimpleDialog *dialog = SimpleDialog::make<SimpleDialog>(
                              WString::tr("ssd-cascade-need-total-eff-title"),
                              WString::tr("ssd-cascade-need-total-eff-msg") );
    WPushButton *edit_btn = dialog->addButton( WString::tr("ssd-cascade-open-drf-editor"), WidgetUtils::ButtonRole::Affirm );
    edit_btn->clicked().connect( std::bind( [](){
      InterSpec * const viewer = InterSpec::instance();
      if( viewer )
        viewer->showDrfModifyWindow( nullptr );
    } ) );
    dialog->addButton( WString::tr("Cancel"), WidgetUtils::ButtonRole::Dismiss );

    updateFixedGeomMcAvailability();
    return;
  }//if( checked, but DRF doesnt have the info )

  UndoRedoManager *undoRedo = UndoRedoManager::instance();
  if( undoRedo && !undoRedo->isInUndoOrRedo() )
  {
    auto undo_redo = [](){
      ShieldingSourceDisplay *display = InterSpec::instance()->shieldingSourceFit();
      if( display )
      {
        display->m_correctForCascade->setChecked( !display->m_correctForCascade->isChecked() );
        display->correctForCascadeChanged();
      }
    };

    undoRedo->addUndoRedoStep( undo_redo, undo_redo, "Cascade summing correction changed." );
  }//if( undoRedo )

  updateFixedGeomMcAvailability();  //summing + a volumetric source blocks the button
  updateChi2Chart();

  m_randomSumDisplayNeedsUpdate = true;  //its status says whether sum peaks' cascade part is modelled
  scheduleRender();
}//void correctForCascadeChanged()


void ShieldingSourceDisplay::updateCascadeAvailability()
{
  using GammaInteractionCalc::CascadeSummingCalc;

  const shared_ptr<const DetectorPeakResponse> det = m_detectorDisplay->detector();

  bool enable = CascadeSummingCalc::drfHasNeededInfo( det );

  if( enable && !det->isFixedGeometry() )
  {
    // Predicted maximum summing magnitude: solid angle x total intrinsic
    //  efficiency; below ~0.3% the correction is negligible for this geometry.
    double distance = 1.0*PhysicalUnits::meter;
    try
    {
      distance = PhysicalUnits::stringToSignedDistance( m_distanceEdit->text().toUTF8() );
    }catch( std::exception & )
    {
    }

    // The closest any source material comes to the detector face, not the assembly centre: a
    //  large source close to the detector sums strongly at its near surface.
    try
    {
      double outer[3] = { 0.0, 0.0, 0.0 };
      for( WWidget *widget : m_shieldingSelects->children() )
      {
        const ShieldingSelect * const select = dynamic_cast<const ShieldingSelect *>( widget );
        if( !select || select->isGenericMaterial() )
          continue;
        const ShieldingSourceFitCalc::ShieldingInfo info = select->toShieldingInfo();
        for( int i = 0; i < 3; ++i )
          outer[i] += std::max( 0.0, info.m_dimensions[i] );
      }//for( shieldings )

      double offset_x = 0.0, offset_y = 0.0;
      sourceOffsets( offset_x, offset_y );
      double clearance = GammaInteractionCalc::detector_face_clearance( geometry(), outer,
                                                                    distance, offset_x, offset_y );
      // Beside or behind the detector, what matters is how near the source comes to the detector's
      //  outside, not to the centre of its face.
      using ShieldingSourceFitCalc::VolumetricEffMethod;
      const VolumetricEffMethod requested = m_volEffMethodCombo
            ? static_cast<VolumetricEffMethod>( std::max(0, m_volEffMethodCombo->currentIndex()) )
            : VolumetricEffMethod::Auto;
      const shared_ptr<const ceelo::GeometryDescriptor> gd = fit_geometry( *det,
                  GammaInteractionCalc::ShieldingSourceChi2Fcn::resolveVolumetricEffMethodForDrf( det, requested ) );
      if( gd && ((distance <= 0.0)
                 || (GammaInteractionCalc::detector_face_plane_clearance( geometry(), outer, distance ) < 0.0)) )
        clearance = GammaInteractionCalc::detector_enclosure_clearance( *gd, geometry(), outer, distance,
                                                                        offset_x, offset_y );
      distance = std::max( 0.1*PhysicalUnits::cm, clearance );
    }catch( std::exception & )
    {
      //Incomplete shielding input; the centre distance is a fine estimate meanwhile
    }

    // A marked sum peak that may be partly a cascade sum needs the option to model that part,
    //  however small the effect on the lines is (both random and cascade sums go as the product of
    //  the two efficiencies, so a sum peak's cascade share does not shrink with distance).
    const double predicted = CascadeSummingCalc::estimateMaxSummingMagnitude( det, distance );
    enable = ((predicted >= 0.003) || m_randomSumCascadePeaks);
  }//if( enable && !det->isFixedGeometry() )

  if( !enable && m_correctForCascade->isChecked() )
    m_correctForCascade->setChecked( false );

  if( enable != m_correctForCascade->isEnabled() )
  {
    m_correctForCascade->setDisabled( !enable );
    m_correctForCascade->setToolTip( enable ? WString()
                                     : WString::tr("ssd-tt-cascade-negligible") );
  }

  updateFixedGeomMcAvailability();
}//void updateCascadeAvailability()


std::string ShieldingSourceDisplay::fixedGeomMcBlockReason() const
{
  const shared_ptr<const DetectorPeakResponse> det = m_detectorDisplay->detector();

  // Needs a CeeLo detector model, and must not already be a fixed-geometry DRF.
  if( !det || !det->isValid() || !det->ceeloResponse() || det->isFixedGeometry() )
    return "ssd-fixed-geom-mc-needs-model";

  // The scene has no off-axis placement (and a fixed-geometry DRF allows none).
  double offset_x = 0.0, offset_y = 0.0;
  sourceOffsets( offset_x, offset_y );
  if( (offset_x != 0.0) || (offset_y != 0.0) )
    return "ssd-fixed-geom-mc-blocked-offset";

  size_t num_volumetric_layers = 0;
  for( WWidget *widget : m_shieldingSelects->children() )
  {
    const ShieldingSelect * const select = dynamic_cast<const ShieldingSelect *>( widget );
    if( !select )
      continue;

    // Nothing geometric may be getting fit (activity-only fits), and generic shieldings have no
    //  physical extent to transport through.
    if( select->isGenericMaterial() )
      return "ssd-fixed-geom-mc-blocked-fitting";

    const ShieldingSourceFitCalc::ShieldingInfo info = select->toShieldingInfo( true );
    if( info.m_fitDimensions[0] || info.m_fitDimensions[1] || info.m_fitDimensions[2] )
      return "ssd-fixed-geom-mc-blocked-fitting";

    if( !info.m_traceSources.empty() || !info.m_nuclideFractions_.empty() )
      num_volumetric_layers += 1;
  }//for( shieldings )

  // The response describes ONE emission distribution: a point at the centre, or a single source
  //  layer.  A second source layer, or point sources alongside a volumetric one, would all be fit
  //  with that one distribution's efficiency.
  if( num_volumetric_layers > 1 )
    return "ssd-fixed-geom-mc-blocked-multi-src-layer";

  if( num_volumetric_layers == 1 )
  {
    for( int nuc = 0; nuc < m_sourceModel->numNuclides(); ++nuc )
    {
      if( m_sourceModel->sourceType( nuc ) == ShieldingSourceFitCalc::ModelSourceType::Point )
        return "ssd-fixed-geom-mc-blocked-mixed-src";
    }
  }//if( a volumetric source )

  // A fixed-geometry response only carries volume-AVERAGED efficiencies, so summing for an extended
  //  source would be corrected with c_net(<eps_fep>,<eps_tot>) rather than per position, which
  //  under-corrects near the detector.  Point sources are exact, so they keep the button.
  if( (num_volumetric_layers > 0) && m_correctForCascade && m_correctForCascade->isChecked() )
    return "ssd-fixed-geom-mc-blocked-cascade-vol";

  return "";
}//std::string fixedGeomMcBlockReason() const


void ShieldingSourceDisplay::updateFixedGeomMcAvailability()
{
  if( !m_fixedGeomMcBtn )  //source-model signals can fire before the widgets exist
    return;

  // Only offered when it can be used (fixedGeomMcBlockReason() is also re-checked on click).
  m_fixedGeomMcBtn->setHidden( !fixedGeomMcBlockReason().empty() );

  updateVolEffMethodAvailability();
}//void updateFixedGeomMcAvailability()


void ShieldingSourceDisplay::volEffMethodChanged()
{
  const int new_index = m_volEffMethodCombo->currentIndex();
  const int old_index = m_lastVolEffMethodIndex;
  m_lastVolEffMethodIndex = new_index;

  UndoRedoManager *undoRedo = UndoRedoManager::instance();
  if( undoRedo && !undoRedo->isInUndoOrRedo() && (old_index != new_index) )
  {
    auto set_to = []( const int index ){
      ShieldingSourceDisplay *display = InterSpec::instance()->shieldingSourceFit();
      if( display )
      {
        display->setVolEffMethodIndex( index );
        display->volEffMethodChanged();
      }
    };
    undoRedo->addUndoRedoStep( std::bind(set_to, old_index), std::bind(set_to, new_index),
                               "Volumetric efficiency method changed." );
  }//if( undoRedo )

  updateVolEffMethodAvailability();
  updateChi2Chart();
}//void volEffMethodChanged()


void ShieldingSourceDisplay::randomSumInputChanged()
{
  using ShieldingSourceFitCalc::RandomSumSpec;

  const RandomSumSpec before = m_randomSumSpec;
  RandomSumSpec spec = m_randomSumSpec;
  spec.enabled = m_randomSumCb->isChecked();
  spec.fit_time = m_randomSumFitCb->isChecked();

  // The resolving time: a number, in microseconds unless a unit (ns, us, ms, s) follows.  An entry
  //  that can not be read, or that is longer than the dead time per recorded count (so physically
  //  impossible - most likely a wrong unit), keeps the previous value.
  const string txt = SpecUtils::trim_copy( m_randomSumTimeEdit->text().toUTF8() );
  if( txt.empty() )
  {
    spec.resolving_time = 0.0;
  }else
  {
    static const std::regex time_regex( "^\\s*([0-9]*\\.?[0-9]+(?:[eE][-+]?[0-9]+)?)\\s*(ns|us|\xC2\xB5s|\xCE\xBCs|ms|s)?\\s*$",
                                        std::regex::ECMAScript | std::regex::icase );
    std::smatch match;
    double value_us = -1.0;
    if( std::regex_match( txt, match, time_regex ) )
    {
      double value = 0.0;
      if( SpecUtils::parse_double( match[1].str().c_str(), match[1].length(), value ) )
      {
        const string unit = SpecUtils::to_lower_ascii_copy( match[2].str() );
        const double scale = (unit == "ns") ? 1.0E-3 : (unit == "ms") ? 1.0E3 : (unit == "s") ? 1.0E6 : 1.0;
        value_us = value * scale;
      }
    }//if( std::regex_match( txt, match, time_regex ) )

    double limit_us = 50.0;
    const shared_ptr<const SpecUtils::Measurement> fore
                    = m_specViewer->displayedHistogram( SpecUtils::SpectrumType::Foreground );
    if( fore )
    {
      const std::optional<double> ub = SumPeakUtils::tau_upper_bound( fore->live_time(), fore->real_time(),
                                                                      fore->gamma_count_sum() );
      if( ub )
        limit_us = std::min( limit_us, *ub / (1.0E-6 * PhysicalUnits::second) );
    }//if( fore )

    if( !(value_us >= 0.0) || !std::isfinite(value_us) )
    {
      passMessage( WString::tr("ssd-random-sum-invalid-time").arg( txt ), WarningWidget::WarningMsgHigh );
    }else if( value_us > limit_us )
    {
      passMessage( WString::tr("ssd-random-sum-time-too-long").arg( txt )
                     .arg( SpecUtils::printCompact( limit_us, 3 ) ), WarningWidget::WarningMsgHigh );
    }else
    {
      spec.resolving_time = value_us * 1.0E-6 * PhysicalUnits::second;
    }
  }//if( txt.empty() ) / else

  if( spec != before )
  {
    m_randomSumSpec = spec;
    m_randomSumLastResultTxt = WString();
    m_stateNeedsSaving = true;

    UndoRedoManager *undoRedo = UndoRedoManager::instance();
    if( undoRedo && !undoRedo->isInUndoOrRedo() )
    {
      auto set_to = []( const RandomSumSpec &value ){
        ShieldingSourceDisplay *display = InterSpec::instance()->shieldingSourceFit();
        if( display )
        {
          display->setRandomSumSpec( value );
          display->updateChi2Chart();
        }
      };
      undoRedo->addUndoRedoStep( std::bind(set_to, before), std::bind(set_to, spec),
                                 "Random-summing correction changed." );
    }//if( undoRedo )

    updateChi2Chart();
  }//if( spec != before )

  setRandomSumSpec( m_randomSumSpec );  //normalizes the shown text
}//void randomSumInputChanged()


void ShieldingSourceDisplay::setRandomSumSpec( const ShieldingSourceFitCalc::RandomSumSpec &spec )
{
  m_randomSumSpec = spec;
  m_randomSumLastResultTxt = WString();  //a restored or undone setting is not the last fit's
  m_randomSumCb->setChecked( spec.enabled );
  m_randomSumFitCb->setChecked( spec.fit_time );
  const double value_us = spec.resolving_time / (1.0E-6 * PhysicalUnits::second);
  m_randomSumTimeEdit->setText( (value_us > 0.0) ? WString::fromUTF8( SpecUtils::printCompact( value_us, 4 ) )
                                                 : WString() );
  updateRandomSumDisplay();
}//void setRandomSumSpec(...)


void ShieldingSourceDisplay::updateRandomSumDisplay()
{
  if( !m_randomSumCb || !m_randomSumTimeEdit || !m_randomSumFitCb || !m_randomSumStatus )
    return;

  const bool enabled = m_randomSumSpec.enabled;
  m_randomSumTimeEdit->setDisabled( !enabled );

  // With no time entered, the detector's own (DetectorPeakResponse::pileupResolvingTime) is used - and
  //  shown in place of one, so it can be seen, and typed over
  const shared_ptr<const DetectorPeakResponse> det = m_detectorDisplay ? m_detectorDisplay->detector() : nullptr;
  const double det_tau_us = (det && det->pileupResolvingTime())
                            ? (det->pileupResolvingTime()->value / (1.0E-6 * PhysicalUnits::second)) : 0.0;
  const bool use_det_tau = (det_tau_us > 0.0) && !(m_randomSumSpec.resolving_time > 0.0);
  m_randomSumTimeEdit->setPlaceholderText( (det_tau_us > 0.0)
                                           ? WString::fromUTF8( SpecUtils::printCompact( det_tau_us, 4 ) )
                                           : WString::tr("ssd-random-sum-time-placeholder") );

  if( !enabled )
  {
    m_randomSumStatus->setText( WString() );
    m_randomSumAssignBtn->hide();
    m_randomSumFitCb->hide();
    if( m_randomSumCascadePeaks )
    {
      m_randomSumCascadePeaks = false;
      updateCascadeAvailability();
    }
    return;
  }

  m_randomSumDisplayNeedsUpdate = false;

  // The marked sum peaks, and how many of them may be partly cascade summing: those whose two lines
  //  their labelled nuclide emits together (the fit's own test, with the source geometry, can still
  //  find that part negligible).  Cascade summing of a sum peak is only modelled with cascade
  //  summing correction on, so keep that option available while there are any.
  const shared_ptr<const deque<PeakModel::PeakShrdPtr>> all_peaks = m_peakModel ? m_peakModel->peaks() : nullptr;
  size_t num_marked = 0, num_cascade = 0;
  vector<shared_ptr<const PeakDef>> peaks;
  if( all_peaks )
  {
    for( const PeakModel::PeakShrdPtr &p : *all_peaks )
    {
      if( !p )
        continue;
      peaks.push_back( p );
      if( !p->useForShieldingSourceFitAsSumPeak() )
        continue;

      num_marked += 1;
      const std::array<float,2> energies = p->sumPeakEnergies();
      const SandiaDecay::Nuclide * const nuc = p->sumPeakNuclide();
      const bool cascade = nuc && (SumPeakUtils::cascade_pair_probability( SumPeakUtils::nuclide_cascades( nuc ),
                                                         energies[0], 1.0, energies[1], 1.0 ) > 0.0);
      num_cascade += cascade;
    }
  }//if( all_peaks )

  if( m_randomSumCascadePeaks != (num_cascade > 0) )
  {
    m_randomSumCascadePeaks = (num_cascade > 0);
    updateCascadeAvailability();
  }

  // The resolving time can only be fit from a marked sum peak, so only offer "Fit" when there is
  //  one; the remembered fit_time choice is left as it is.
  m_randomSumFitCb->setHidden( !num_marked );

  // The last fit's result, if it used random summing, else what will be used
  WString status;
  if( !m_randomSumLastResultTxt.empty() )
  {
    status = m_randomSumLastResultTxt;
  }else if( num_cascade && !m_correctForCascade->isChecked() )
  {
    status = WString::tr( "ssd-random-sum-n-marked-cascade-off" ).arg( static_cast<int>(num_marked) )
                                                                 .arg( static_cast<int>(num_cascade) );
  }else if( num_marked )
  {
    status = WString::tr( "ssd-random-sum-n-marked" ).arg( static_cast<int>(num_marked) );
  }else if( m_randomSumSpec.resolving_time > 0.0 )
  {
    status = WString::tr( "ssd-random-sum-none-marked" );
  }else if( use_det_tau )
  {
    status = WString::tr( "ssd-random-sum-detector-time" ).arg( SpecUtils::printCompact( det_tau_us, 4 ) );
  }else
  {
    status = WString::tr( "ssd-random-sum-need-time" );
  }
  m_randomSumStatus->setText( status );

  // Offer to mark the likely sum peaks among the peaks with no source
  size_t num_candidates = 0;
  const shared_ptr<const SpecUtils::Measurement> fore
                        = m_specViewer->displayedHistogram( SpecUtils::SpectrumType::Foreground );
  if( fore && !peaks.empty() )
  {
    try
    {
      num_candidates = SumPeakUtils::find_sum_peaks( peaks, fore->live_time(), fore->real_time(),
                                                     fore->gamma_count_sum(), true ).size();
    }catch( std::exception & )
    {
    }
  }//if( fore && !peaks.empty() )

  if( num_candidates )
    m_randomSumAssignBtn->setText( WString::tr("ssd-random-sum-assign").arg( static_cast<int>(num_candidates) ) );
  m_randomSumAssignBtn->setHidden( !num_candidates );
}//void updateRandomSumDisplay()


void ShieldingSourceDisplay::assignSumPeaks()
{
  const shared_ptr<const SpecUtils::Measurement> fore
                        = m_specViewer->displayedHistogram( SpecUtils::SpectrumType::Foreground );
  const shared_ptr<const deque<PeakModel::PeakShrdPtr>> all_peaks = m_peakModel ? m_peakModel->peaks() : nullptr;
  if( !fore || !all_peaks || all_peaks->empty() )
    return;

  vector<PeakModel::PeakShrdPtr> originals;
  vector<PeakDef> values;
  for( const PeakModel::PeakShrdPtr &p : *all_peaks )
  {
    if( p )
    {
      originals.push_back( p );
      values.push_back( *p );
    }
  }//for( const PeakModel::PeakShrdPtr &p : *all_peaks )

  const size_t nassigned = SumPeakUtils::assign_sum_peak_relationships( values, fore->live_time(),
                                                        fore->real_time(), fore->gamma_count_sum() );
  if( !nassigned )
    return;

  vector<PeakModel::PeakShrdPtr> changed_orig;
  vector<PeakDef> changed_new;
  for( size_t i = 0; i < originals.size(); ++i )
  {
    if( values[i].isSumPeak() && !originals[i]->isSumPeak() )
    {
      changed_orig.push_back( originals[i] );
      changed_new.push_back( values[i] );
    }
  }//for( size_t i = 0; i < originals.size(); ++i )

  UndoRedoManager::PeakModelChange peak_undo_creator;
  m_peakModel->updatePeaks( changed_orig, changed_new );
  updateRandomSumDisplay();
}//void assignSumPeaks()


void ShieldingSourceDisplay::backDecayInputChanged()
{
  using ShieldingSourceFitCalc::BackDecaySpec;

  const BackDecaySpec before = m_backDecaySpec;
  BackDecaySpec spec = m_backDecaySpec;
  spec.enabled = m_backDecayCb->isChecked();
  spec.mode = (m_backDecayMode->currentIndex() == 1) ? BackDecaySpec::Mode::DateTime
                                                     : BackDecaySpec::Mode::DurationBeforeMeas;

  // Read the entered value; one that can not be interpreted leaves the previous (valid) value.
  m_backDecayInputError = WString();
  const string txt = SpecUtils::trim_copy( m_backDecayEdit->text().toUTF8() );
  if( txt.empty() )
  {
    if( spec.mode == BackDecaySpec::Mode::DateTime )
      spec.date = SpecUtils::time_point_t{};
    else
      spec.duration = 0.0;
    m_backDecayInputError = WString::tr( "ssd-back-decay-enter-value" );
  }else if( spec.mode == BackDecaySpec::Mode::DurationBeforeMeas )
  {
    try
    {
      spec.duration = PhysicalUnitsLocalized::stringToTimeDuration( txt );
    }catch( std::exception & )
    {
      m_backDecayInputError = WString::tr( "ssd-back-decay-err-duration" ).arg( txt );
    }
  }else
  {
    const SpecUtils::time_point_t date = AppUtils::time_from_user_text( txt );
    if( SpecUtils::is_special(date) )
      m_backDecayInputError = WString::tr( "ssd-back-decay-err-date" ).arg( txt );
    else
      spec.date = date;
  }//if( txt.empty() ) / else duration / else date

  if( spec != before )
  {
    m_backDecaySpec = spec;
    m_stateNeedsSaving = true;

    UndoRedoManager *undoRedo = UndoRedoManager::instance();
    if( undoRedo && !undoRedo->isInUndoOrRedo() )
    {
      auto set_to = []( const BackDecaySpec &value ){
        ShieldingSourceDisplay *display = InterSpec::instance()->shieldingSourceFit();
        if( display )
          display->setBackDecaySpec( value );
      };
      undoRedo->addUndoRedoStep( std::bind(set_to, before), std::bind(set_to, spec),
                                 "Back-decay changed." );
    }//if( undoRedo )
  }//if( spec != before )

  // Back-decay does not affect the fit, so no re-fit; just update what is shown.
  updateBackDecayDisplay();
}//void backDecayInputChanged()


void ShieldingSourceDisplay::backDecayModeChanged()
{
  using ShieldingSourceFitCalc::BackDecaySpec;

  // Show the value previously entered for the new mode, or else the equivalent of the value in the
  //  other mode (e.g., the date/time a duration before the measurement corresponds to).
  const shared_ptr<const SpecUtils::Measurement> fore
                      = m_specViewer->displayedHistogram( SpecUtils::SpectrumType::Foreground );
  const SpecUtils::time_point_t meas_start = fore ? fore->start_time() : SpecUtils::time_point_t{};

  if( m_backDecayMode->currentIndex() == 1 )
  {
    SpecUtils::time_point_t date = m_backDecaySpec.date;
    if( SpecUtils::is_special(date) )
    {
      BackDecaySpec from_duration = m_backDecaySpec;
      from_duration.mode = BackDecaySpec::Mode::DurationBeforeMeas;
      date = from_duration.reference_time( meas_start );
    }//if( no date entered yet )

    m_backDecayEdit->setText( WString::fromUTF8( ShieldingSourceFitCalc::back_decay_time_str(date) ) );
  }else
  {
    double duration = m_backDecaySpec.duration;
    if( (duration == 0.0) && !SpecUtils::is_special(m_backDecaySpec.date) && !SpecUtils::is_special(meas_start) )
    {
      BackDecaySpec from_date = m_backDecaySpec;
      from_date.mode = BackDecaySpec::Mode::DateTime;
      duration = from_date.time_before_meas( meas_start );
    }//if( no duration entered yet )

    m_backDecayEdit->setText( (duration == 0.0) ? WString()
                                                : WString::fromUTF8( backDecayDurationText(duration) ) );
  }//if( to date/time mode ) / else

  backDecayInputChanged();
}//void backDecayModeChanged()


void ShieldingSourceDisplay::setBackDecaySpec( const ShieldingSourceFitCalc::BackDecaySpec &spec )
{
  using ShieldingSourceFitCalc::BackDecaySpec;

  m_backDecaySpec = spec;
  m_backDecayCb->setChecked( spec.enabled );

  const bool is_date = (spec.mode == BackDecaySpec::Mode::DateTime);
  m_backDecayMode->setCurrentIndex( is_date ? 1 : 0 );
  if( is_date )
    m_backDecayEdit->setText( WString::fromUTF8( ShieldingSourceFitCalc::back_decay_time_str(spec.date) ) );
  else
    m_backDecayEdit->setText( (spec.duration == 0.0) ? WString()
                                                     : WString::fromUTF8( backDecayDurationText(spec.duration) ) );

  m_backDecayInputError = WString();
  if( m_backDecayEdit->text().empty() )
    m_backDecayInputError = WString::tr( "ssd-back-decay-enter-value" );

  updateBackDecayDisplay();
}//void setBackDecaySpec( const ShieldingSourceFitCalc::BackDecaySpec &spec )


std::string ShieldingSourceDisplay::backDecayDurationText( const double duration )
{
  const string txt = PhysicalUnitsLocalized::printToBestTimeUnits( fabs(duration), 6 );
  const string::size_type sp = txt.find( ' ' );
  string value = txt.substr( 0, sp );
  const string unit = (sp == string::npos) ? string() : txt.substr( sp );
  // (Very long times are printed with an exponent, whose zeros must be kept.)
  if( (value.find( '.' ) != string::npos) && (value.find_first_of( "eE" ) == string::npos) )
  {
    value.erase( value.find_last_not_of( '0' ) + 1 );
    if( !value.empty() && (value.back() == '.') )
      value.pop_back();
  }//if( value has a decimal point, and no exponent )

  return string( (duration < 0.0) ? "-" : "" ) + value + unit;
}//std::string backDecayDurationText( const double duration )


std::shared_ptr<const ShieldingSourceFitCalc::BackDecayResults> ShieldingSourceDisplay::currentBackDecayResults() const
{
  if( !m_backDecaySpec.enabled || !m_backDecayInputError.empty() || !m_sourceModel )
    return nullptr;

  // (The model holds total activities, also for trace sources - see deSerializeShieldings.)
  const vector<ShieldingSourceFitCalc::SourceFitDef> &sources = m_sourceModel->underlyingData();

  const shared_ptr<const SpecUtils::Measurement> fore
                      = m_specViewer->displayedHistogram( SpecUtils::SpectrumType::Foreground );
  const SpecUtils::time_point_t meas_start = fore ? fore->start_time() : SpecUtils::time_point_t{};
  const bool interference = m_multiIsoPerPeak ? m_multiIsoPerPeak->isChecked() : true;

  return make_shared<const ShieldingSourceFitCalc::BackDecayResults>(
           ShieldingSourceFitCalc::compute_back_decay( sources, m_backDecaySpec, meas_start, interference ) );
}//currentBackDecayResults()


void ShieldingSourceDisplay::updateBackDecayDisplay()
{
  using ShieldingSourceFitCalc::BackDecaySpec;

  if( !m_backDecayCb || !m_backDecayMode || !m_backDecayEdit || !m_backDecayStatus )
    return;  //Still being constructed

  const bool enabled = m_backDecayCb->isChecked();
  const bool is_date = (m_backDecayMode->currentIndex() == 1);
  m_backDecayMode->setHidden( !enabled );
  m_backDecayEdit->setHidden( !enabled );
  m_backDecayEdit->setPlaceholderText( WString::tr( is_date ? "ssd-back-decay-ph-date"
                                                            : "ssd-back-decay-ph-duration" ) );

  // The status says what the entered value means - or what is wrong with it.
  WString status;
  bool is_error = false;
  if( enabled && !m_backDecayInputError.empty() )
  {
    status = m_backDecayInputError;
    is_error = true;
  }else if( enabled )
  {
    const shared_ptr<const SpecUtils::Measurement> fore
                        = m_specViewer->displayedHistogram( SpecUtils::SpectrumType::Foreground );
    const SpecUtils::time_point_t meas_start = fore ? fore->start_time() : SpecUtils::time_point_t{};

    try
    {
      const double before_meas = m_backDecaySpec.time_before_meas( meas_start );
      const WString span = WString::tr( (before_meas >= 0.0) ? "ssd-back-decay-before" : "ssd-back-decay-after" )
                              .arg( backDecayDurationText( fabs(before_meas) ) );
      // (In date/time mode this shows how the entered text was read.)
      const string ref_str = ShieldingSourceFitCalc::back_decay_time_str( m_backDecaySpec.reference_time(meas_start) );
      if( ref_str.empty() )
        status = WString::tr( "ssd-back-decay-status-undated" ).arg( span );
      else
        status = WString::tr( "ssd-back-decay-status-dated" ).arg( ref_str ).arg( span );
    }catch( std::exception & )
    {
      status = WString::tr( "ssd-back-decay-err-no-start" );
      is_error = true;
    }//try / catch
  }//if( enabled && error ) / else if( enabled )

  // The nuclides' footer shows the reference time, so on desktop the status is only needed for an
  //  error (the footer is hidden then); on phones the options are on a tab of their own, away from it.
  const bool is_phone = m_specViewer && m_specViewer->isPhone();
  m_backDecayStatus->setHidden( !enabled || (!is_error && !is_phone) );
  m_backDecayStatus->setText( status );
  m_backDecayStatus->toggleStyleClass( "ErrorTxt", is_error );

  // The nuclide cards' act(T_ref) - they ask currentBackDecayResults() as they refresh.
  if( m_nuclideDisplay )
    m_nuclideDisplay->reconcileCards();

  // Keep the last fit's back-decay results (used by the calc log) in line with the setting.
  //  (Never called while the results mutex is held: updateGuiWithModelFitResults, which holds it,
  //  calls sync_back_decay_results directly.)
  if( m_lastFitResults )
  {
    std::lock_guard<std::mutex> lock( m_lastFitResults->m_mutex );
    sync_back_decay_results( *m_lastFitResults, m_backDecaySpec,
                             (m_backDecaySpec.enabled && m_backDecayInputError.empty()) );
  }//if( m_lastFitResults )

  updatePhoneFitBar();
}//void updateBackDecayDisplay()


void ShieldingSourceDisplay::setVolEffMethodIndex( const int index )
{
  if( index >= m_volEffMethodCombo->count() )  //the on-demand "Imported efficiency grid" item
    m_volEffMethodCombo->addItem( WString::tr("ssd-vol-eff-grid") );
  m_volEffMethodCombo->setCurrentIndex( index );
}//void setVolEffMethodIndex( const int index )


void ShieldingSourceDisplay::updateVolEffMethodAvailability()
{
  using GammaInteractionCalc::ShieldingSourceChi2Fcn;
  using ShieldingSourceFitCalc::VolumetricEffMethod;

  // Enabled for ANY usable DRF, not just when a volumetric source is present: the model governs
  //  every emitter in the fit - a point source needs the same near-field / off-axis treatment, and
  //  the flat-disk fallback is theta-blind.
  const shared_ptr<const DetectorPeakResponse> det = m_detectorDisplay->detector();
  const bool enable = ( det && det->isValid() && !det->isFixedGeometry() );

  // "Imported efficiency grid" is only listed for a DRF imported from a .par grid, or while selected.
  const int grid_index = static_cast<int>( VolumetricEffMethod::ImportedGrid );
  const bool list_grid = (det && det->hasImportedGrid())
                         || (m_volEffMethodCombo->currentIndex() == grid_index);
  if( list_grid && (m_volEffMethodCombo->count() <= grid_index) )
    m_volEffMethodCombo->addItem( WString::tr("ssd-vol-eff-grid") );
  else if( !list_grid && (m_volEffMethodCombo->count() > grid_index) )
    m_volEffMethodCombo->removeItem( grid_index );

  if( enable != m_volEffMethodCombo->isEnabled() )
    m_volEffMethodCombo->setDisabled( !enable );

  if( !enable )
  {
    m_volEffMethodStatus->setText( WString() );
    return;
  }

  // What the fit will actually use, from the SAME resolution the fit runs - so this status can never
  //  claim one method while the fit quietly picks another.  (The fit can still downgrade further if
  //  *building* the transfer response or its ray sets throws; that shows up as a note or error on
  //  the results.)  The resolution depends only on the DRF: one model per fit, at any distance.
  const VolumetricEffMethod requested
        = static_cast<VolumetricEffMethod>( std::max(0, m_volEffMethodCombo->currentIndex()) );
  const VolumetricEffMethod resolved
        = ShieldingSourceChi2Fcn::resolveVolumetricEffMethodForDrf( det, requested );

  const char *resolvedKey = "ssd-vol-eff-name-flatdisk";
  switch( resolved )
  {
    case VolumetricEffMethod::MCTransfer: resolvedKey = "ssd-vol-eff-name-mc";       break;
    case VolumetricEffMethod::EffTran:    resolvedKey = "ssd-vol-eff-name-efftran";  break;
    case VolumetricEffMethod::ImportedGrid: resolvedKey = "ssd-vol-eff-name-grid";   break;
    case VolumetricEffMethod::FlatDisk:
    case VolumetricEffMethod::Auto:       resolvedKey = "ssd-vol-eff-name-flatdisk"; break;
  }//switch( resolved )

  // Show the resolved method for Auto, or whenever the selection falls back to something else.
  if( (requested == VolumetricEffMethod::Auto) || (resolved != requested) )
    m_volEffMethodStatus->setText( WString::tr("ssd-vol-eff-resolved").arg( WString::tr(resolvedKey) ) );
  else
    m_volEffMethodStatus->setText( WString() );
}//void updateVolEffMethodAvailability()


void ShieldingSourceDisplay::computeFixedGeomDrfRequested()
{
  using GammaInteractionCalc::GeometryType;

  const shared_ptr<const DetectorPeakResponse> det = m_detectorDisplay->detector();

  // The button's enabled state can lag the model, so apply the rule again here.
  const string block_reason = fixedGeomMcBlockReason();
  if( !block_reason.empty() )
  {
    passMessage( WString::tr(block_reason), WarningWidget::WarningMsgHigh );
    updateFixedGeomMcAvailability();
    return;
  }

  MakeFixedGeomResponse::Setup setup;
  setup.geometry = geometry();
  try
  {
    setup.distance = PhysicalUnits::stringToSignedDistance( m_distanceEdit->text().toUTF8() );
  }catch( std::exception & )
  {
    passMessage( "Invalid distance.", WarningWidget::WarningMsgHigh );
    return;
  }

  for( WWidget *widget : m_shieldingSelects->children() )
  {
    ShieldingSelect *select = dynamic_cast<ShieldingSelect *>( widget );
    if( !select )
      continue;

    // Nothing is fit against an embedded scene; don't let stale fit flags ride along in the blob.
    try
    {
      ShieldingSourceFitCalc::ShieldingInfo info = select->toShieldingInfo();
      info.m_fitDimensions[0] = info.m_fitDimensions[1] = info.m_fitDimensions[2] = false;
      setup.shieldings.push_back( info );
    }catch( std::exception &e )
    {
      passMessage( WString::fromUTF8( Wt::Utils::htmlEncode( string(e.what()) ) ), WarningWidget::WarningMsgHigh );
      return;
    }
  }

  string why;
  if( !MakeFixedGeomResponse::sceneRepresentable( setup, &why ) )
  {
    passMessage( WString::fromUTF8(why), WarningWidget::WarningMsgHigh );
    return;
  }

  // Fit-peak gamma lines get exact MC nodes.
  vector<double> extra_energies;
  {
    const vector<PeakDef> peaks = m_peakModel ? m_peakModel->peakVec() : vector<PeakDef>();
    for( const PeakDef &peak : peaks )
    {
      if( peak.useForShieldingSourceFit()
          && (peak.decayParticle() || (peak.sourceGammaType() == PeakDef::AnnihilationGamma)) )
        extra_energies.push_back( peak.gammaParticleEnergy() );
    }
  }

  // The fit's nuclides, so the MC's total curve spans their cascade-summing partners (enumerated
  //  on the worker - it can take a moment for a decay chain).
  vector<pair<const SandiaDecay::Nuclide *,double>> nuc_ages;
  for( int nuc = 0; nuc < m_sourceModel->numNuclides(); ++nuc )
  {
    if( m_sourceModel->nuclide( nuc ) )
      nuc_ages.emplace_back( m_sourceModel->nuclide( nuc ), m_sourceModel->age( nuc ) );
  }

  // Progress dialog with cancel; worker thread does the MC.
  SimpleDialog *dialog = SimpleDialog::make<SimpleDialog>(
                              WString::tr("ssd-fixed-geom-mc-running-title"),
                              WString::tr("ssd-fixed-geom-mc-running-msg") );
  WProgressBar *progress_bar = dialog->contents()->addNew<WProgressBar>();
  progress_bar->setRange( 0.0, 1.0 );

  auto cancel_flag = make_shared<std::atomic<bool>>( false );
  WPushButton *cancel_btn = dialog->addButton( WString::tr("Cancel"), WidgetUtils::ButtonRole::Dismiss );
  cancel_btn->clicked().connect( std::bind( [cancel_flag](){
    cancel_flag->store( true );
  } ) );

  const string session_id = wApp->sessionId();
  const string bar_id = progress_bar->id();
  const string dialog_id = dialog->id();
  const shared_ptr<const DetectorPeakResponse> base_drf = det;

  auto worker = [setup, extra_energies, nuc_ages, base_drf, cancel_flag, session_id, bar_id, dialog_id](){
    shared_ptr<DetectorPeakResponse> new_drf;
    string errmsg;
    try
    {
      auto last_pct = make_shared<std::atomic<int>>( -1 );
      const auto progress_fcn = [session_id, bar_id, last_pct]( const double frac ){
        const int pct = static_cast<int>( 100.0 * frac );
        if( last_pct->exchange(pct) == pct )
          return;
        WServer::instance()->post( session_id, [bar_id, frac](){
          WProgressBar *bar = dynamic_cast<WProgressBar *>( wApp->domRoot()->findById(bar_id) );
          if( bar )
            bar->setValue( frac );
          wApp->triggerUpdate();
        } );
      };

      vector<double> partner_energies;
      try
      {
        partner_energies = GammaInteractionCalc::CascadeSummingCalc::partnerEnergies( nuc_ages );
      }catch( std::exception & )
      {
        // Only widens the energy grid; without it the grid is the DRF's own range.
      }

      new_drf = MakeFixedGeomResponse::computeFixedGeomDrf( base_drf, setup, extra_energies,
                                  partner_energies, 0.005, progress_fcn, cancel_flag );
    }catch( std::exception &e )
    {
      errmsg = e.what();
    }

    WServer::instance()->post( session_id, [new_drf, errmsg, dialog_id](){
      SimpleDialog *dlg = dynamic_cast<SimpleDialog *>( wApp->domRoot()->findById(dialog_id) );
      if( dlg )
        dlg->accept();

      InterSpecApp *app = dynamic_cast<InterSpecApp *>( wApp );
      InterSpec *viewer = app ? app->viewer() : nullptr;
      if( !viewer )
        return;

      if( new_drf )
        viewer->detectorChanged().emit( new_drf );
      else if( errmsg != "cancelled" )
        passMessage( "Fixed-geometry MC failed: " + errmsg, WarningWidget::WarningMsgHigh );

      wApp->triggerUpdate();
    } );
  };//worker

  wApp->enableUpdates( true );
  boost::asio::post( WServer::instance()->ioService(), worker );
}//void computeFixedGeomDrfRequested()


void ShieldingSourceDisplay::showGraphicTypeChanged()
{
  UndoRedoManager *undoRedo = UndoRedoManager::instance();
  if( undoRedo && !undoRedo->isInUndoOrRedo() )
  {
    auto undo_redo = [](){
      ShieldingSourceDisplay *display = InterSpec::instance()->shieldingSourceFit();
      if( display )
      {
        display->m_showChiOnChart->setChecked( !display->m_showChiOnChart->isChecked() );
        display->showGraphicTypeChanged();
      }
    };
    
    undoRedo->addUndoRedoStep( undo_redo, undo_redo, "Isotope age grouping changed." );
  }//if( undoRedo )
  
  
  const bool chi = m_showChiOnChart->isChecked();
  m_chi2Plot->setShowChi( chi );
  // Pure display change (Mult. vs χ): redraw the chart, but do NOT mark the model as needing a
  //  re-fit (so it never triggers a live/auto-fit or the manual "needs update" hint).
  m_chi2ChartNeedsUpdating = true;
  scheduleRender();
}

void ShieldingSourceDisplay::handleUserDistanceChange()
{
  string distanceStr = m_distanceEdit->text().toUTF8();
  
  //Default to cm if no distance is given
  SpecUtils::trim( distanceStr );
  if( distanceStr.find_first_not_of( " \t0123456789.eE+-\n" ) == string::npos )
  {
    distanceStr += " cm";
    m_distanceEdit->setText( distanceStr );
  }
  
  try
  {
    // Zero or negative puts the source centre beside or behind the detector-face plane, which the
    //  fit accepts only for a detector response that models the detector - it checks that.
    PhysicalUnits::stringToSignedDistance( distanceStr );   //throws on an unparsable distance
    
    UndoRedoManager *undoRedo = UndoRedoManager::instance();
    if( undoRedo && !undoRedo->isInUndoOrRedo() )
    {
      const string prevValue = m_prevDistStr;
      auto undo_redo = [prevValue, distanceStr](){
        UndoRedoManager *undoRedo = UndoRedoManager::instance();
        ShieldingSourceDisplay *display = InterSpec::instance()->shieldingSourceFit();
        if( display && undoRedo )
        {
          const string &value = undoRedo->isInUndo() ? prevValue : distanceStr;
          display->m_distanceEdit->setText( WString::fromUTF8(value) );
          display->handleUserDistanceChange();
        }
      };
      
      undoRedo->addUndoRedoStep( undo_redo, undo_redo, "Change source distance." );
    }//if( undoRedo )
    
    m_prevDistStr = distanceStr;
  }catch(...)
  {
    m_distanceEdit->setText( m_prevDistStr );
  }
  
  updateCascadeAvailability();  //the summing-magnitude gate depends on distance
  updateChi2Chart();
}//void ShieldingSourceDisplay::handleUserDistanceChange()


namespace
{
  /** Parses an off-axis offset distance which, unlike normal distances, may be
   negative; throws on invalid input.
   */
  double offset_text_to_distance( std::string txt )
  {
    SpecUtils::trim( txt );
    if( txt.empty() )
      return 0.0;

    bool negative = false;
    if( (txt[0] == '-') || (txt[0] == '+') )
    {
      negative = (txt[0] == '-');
      txt = txt.substr( 1 );
      SpecUtils::trim( txt );
    }

    if( txt.empty() )
      return 0.0;

    const double value = PhysicalUnits::stringToDistance( txt );
    return negative ? -value : value;
  }//offset_text_to_distance(...)
}//namespace


void ShieldingSourceDisplay::handleUserOffsetChange()
{
  auto normalize = []( WLineEdit *edit, string &prevStr ){
    string txt = edit->text().toUTF8();
    SpecUtils::trim( txt );

    if( txt.empty() )
      txt = "0 cm";

    //Default to cm if no unit is given
    if( txt.find_first_not_of( " \t0123456789.eE+-\n" ) == string::npos )
      txt += " cm";

    try
    {
      offset_text_to_distance( txt );  //throws if invalid
      edit->setText( WString::fromUTF8(txt) );
      prevStr = txt;
    }catch( std::exception & )
    {
      edit->setText( WString::fromUTF8(prevStr) );
    }
  };//normalize lambda

  const string prev1 = m_prevOffset1Str, prev2 = m_prevOffset2Str;
  normalize( m_offsetEdit1, m_prevOffset1Str );
  normalize( m_offsetEdit2, m_prevOffset2Str );

  if( (prev1 != m_prevOffset1Str) || (prev2 != m_prevOffset2Str) )
  {
    UndoRedoManager *undoRedo = UndoRedoManager::instance();
    if( undoRedo && !undoRedo->isInUndoOrRedo() )
    {
      const string cur1 = m_prevOffset1Str, cur2 = m_prevOffset2Str;
      auto undo_redo = [prev1, prev2, cur1, cur2](){
        UndoRedoManager *undoRedo = UndoRedoManager::instance();
        ShieldingSourceDisplay *display = InterSpec::instance()->shieldingSourceFit();
        if( display && undoRedo )
        {
          const bool isUndo = undoRedo->isInUndo();
          display->m_offsetEdit1->setText( WString::fromUTF8(isUndo ? prev1 : cur1) );
          display->m_offsetEdit2->setText( WString::fromUTF8(isUndo ? prev2 : cur2) );
          display->handleUserOffsetChange();
        }
      };//undo_redo lambda

      undoRedo->addUndoRedoStep( undo_redo, undo_redo, "Change source off-axis offset." );
    }//if( undoRedo )
  }//if( either offset changed )

  updateCascadeAvailability();  //how close the source comes; also: an off-axis source can't get an MC fixed-geometry DRF
  updateChi2Chart();
}//void ShieldingSourceDisplay::handleUserOffsetChange()


std::vector<ShieldingSourceDisplay::OffsetFieldSpec>
ShieldingSourceDisplay::offsetFieldsForGeometry( GeometryType geom ) const
{
  switch( geom )
  {
    case GeometryType::Spherical:
      return { { WString::tr("ssd-offset-spherical"), "ssd-tt-offset-spherical" } };

    case GeometryType::CylinderEndOn:
      // Detector is on the cylinder axis, so only the (magnitude of the) radial
      //  offset perpendicular to the axis matters - a single field.
      return { { WString::tr("ssd-offset-radial"), "ssd-tt-offset-radial" } };

    case GeometryType::CylinderSideOn:
      // source_offsets[0] is the radial (perpendicular) offset, [1] is along the axis.
      return { { WString::tr("ssd-offset-radial"), "ssd-tt-offset-radial" },
               { WString::tr("ssd-offset-axial"),  "ssd-tt-offset-axial"  } };

    case GeometryType::Rectangular:
      // source_offsets[0] is the width (horizontal) offset, [1] is the height (vertical).
      return { { WString::tr("ssd-offset-width"),  "ssd-tt-offset-width"  },
               { WString::tr("ssd-offset-height"), "ssd-tt-offset-height" } };

    case GeometryType::NumGeometryType:
      break;
  }//switch( geom )

  assert( 0 );
  return { { WString::tr("ssd-offset-spherical"), "ssd-tt-offset-spherical" } };
}//offsetFieldsForGeometry(...)


void ShieldingSourceDisplay::updateOffsetVisibility()
{
  // Fixed-geometry DRFs hide the distance row entirely; offsets are meaningless then.
  const bool fixed_geom = m_distanceEdit->isHidden();
  m_useOffsetCheck->setHidden( fixed_geom );

  const bool showToolTips = UserPreferences::preferenceValue<bool>( "ShowTooltips", m_specViewer );
  const std::vector<OffsetFieldSpec> fields = offsetFieldsForGeometry( geometry() );
  const bool show = !fixed_geom && m_useOffsetCheck->isChecked();

  // Field 1 (always used by every geometry when offsets are shown).
  m_offsetLabel1->setText( fields[0].label );
  HelpSystem::attachToolTipOn( m_offsetEdit1, WString::tr(fields[0].toolTip), showToolTips );
  m_offsetLabel1->setHidden( !show );
  m_offsetEdit1->setHidden( !show );

  // Field 2 (only geometries that use two offsets: side-on cylinder, rectangular).
  const bool has_two = (fields.size() > 1);
  if( has_two )
  {
    m_offsetLabel2->setText( fields[1].label );
    HelpSystem::attachToolTipOn( m_offsetEdit2, WString::tr(fields[1].toolTip), showToolTips );
  }
  m_offsetLabel2->setHidden( !show || !has_two );
  m_offsetEdit2->setHidden( !show || !has_two );
}//void updateOffsetVisibility()


void ShieldingSourceDisplay::handleOffsetCheckChange()
{
  updateOffsetVisibility();

  UndoRedoManager *undoRedo = UndoRedoManager::instance();
  if( undoRedo && !undoRedo->isInUndoOrRedo() )
  {
    const bool checked = m_useOffsetCheck->isChecked();
    auto undo_redo = [checked](){
      UndoRedoManager *undoRedo = UndoRedoManager::instance();
      ShieldingSourceDisplay *display = InterSpec::instance()->shieldingSourceFit();
      if( display && undoRedo )
      {
        const bool isUndo = undoRedo->isInUndo();
        display->m_useOffsetCheck->setChecked( isUndo ? !checked : checked );
        display->updateOffsetVisibility();
        display->updateChi2Chart();
      }
    };//undo_redo lambda

    undoRedo->addUndoRedoStep( undo_redo, undo_redo, "Toggle source off-axis offset." );
  }//if( undoRedo )

  updateCascadeAvailability();  //how close the source comes; also: an off-axis source can't get an MC fixed-geometry DRF
  updateChi2Chart();
}//void handleOffsetCheckChange()


void ShieldingSourceDisplay::sourceOffsets( double &dx, double &dy ) const
{
  dx = dy = 0.0;

  // Offsets only apply when enabled, and only for non-fixed geometries.
  if( !m_useOffsetCheck->isChecked() || m_distanceEdit->isHidden() )
    return;

  // edit1 -> source_offsets[0], edit2 -> source_offsets[1]; the number of fields
  //  the current geometry uses tells us whether the second slot is meaningful.
  const std::vector<OffsetFieldSpec> fields = offsetFieldsForGeometry( geometry() );

  try
  {
    if( fields.size() >= 1 )
      dx = offset_text_to_distance( m_offsetEdit1->text().toUTF8() );
  }catch( std::exception & )
  {
  }

  try
  {
    if( fields.size() >= 2 )
      dy = offset_text_to_distance( m_offsetEdit2->text().toUTF8() );
  }catch( std::exception & )
  {
  }
}//void sourceOffsets( double &dx, double &dy ) const


GeometryType ShieldingSourceDisplay::geometry() const
{
  int currentIndex = m_geometrySelect->currentIndex();
  if( currentIndex < 0 || currentIndex >= static_cast<int>(GeometryType::NumGeometryType) )
    currentIndex = static_cast<int>(GeometryType::Spherical);
  
  return GeometryType(currentIndex);
}//GeometryType geometry() const;


void ShieldingSourceDisplay::handleGeometryTypeChange()
{
  const GeometryType type = geometry();
  
  //cout << "ShieldingSourceDisplay::handleGeometryTypeChange(): Changing to "
  //     << GammaInteractionCalc::to_str(type) << endl;
  
  UndoRedoManager *undoRedo = UndoRedoManager::instance();
  unique_ptr<ShieldSourceChange> state_undo_creator;
  
  const bool is_same_geometry = (type == m_prevGeometry);
  
  if( !is_same_geometry && undoRedo && !undoRedo->isInUndoOrRedo() )
  {
    m_geometrySelect->setCurrentIndex( static_cast<int>(m_prevGeometry) );
    
    state_undo_creator = make_unique<ShieldSourceChange>( this, "Change geometry" );
    
    m_geometrySelect->setCurrentIndex( static_cast<int>(type) );
  }//if( (type != m_prevGeometry) && undoRedo && !undoRedo->isInUndoOrRedo() )
  
  m_prevGeometry = type;
  
  // Update the offset row labels/visibility for the new geometry (field count + labels).
  updateOffsetVisibility();

  for( WWidget *widget : m_shieldingSelects->children() )
  {
    ShieldingSelect *select = dynamic_cast<ShieldingSelect *>(widget);
    assert( select );
    
    if( select )
      select->setGeometry( type );
  }//for( WWidget *widget : m_shieldingSelects->children() )
  
  if( !is_same_geometry )
  {
    try
    {
      checkDistanceAndThicknessConsistent();
      if( !m_dimConsistencyMsg.empty() )
        setFitMessage( WString::fromUTF8(m_dimConsistencyMsg), FitMsgType::Warning );
    }catch( std::exception &e )
    {
      setFitMessage( WString::fromUTF8(e.what()), FitMsgType::Error );
    }//try / catch
  }//if( !is_same_geometry )
  
  handleShieldingChange();
  
  updateChi2Chart(); //I think this should have already been called, but JIC since its a cheap call
  updateCascadeAvailability();
}//void handleGeometryTypeChange()


void ShieldingSourceDisplay::checkDistanceAndThicknessConsistent()
{
  const char * const scaled_err_msg_key = "ssd-scaled-shield-to-be-less-dist";

  // Informational notice (currently only "shielding scaled to fit inside the detector distance")
  //  that callers surface in the inline fit-message area / end-of-fit warnings, rather than as a
  //  toast.  Cleared on every call; genuine input errors are still thrown.
  m_dimConsistencyMsg.clear();


  // TODO: We should probably check that we arent trying to fit multiple AN of generic shieldings,
  //       or the AD of two generic shieldings that have similar AN, or many other potentially
  //       degenerate cases.
  
  const GeometryType type = geometry();

  // For fixed-geometry DRFs, distance is not meaningful - shielding can be any thickness
  const std::shared_ptr<const DetectorPeakResponse> det = m_detectorDisplay->detector();
  if( det && det->isFixedGeometry() )
    return;

  // Lets grab the shielding's we care about
  vector<ShieldingSelect *> shieldings;
  shieldings.reserve( m_shieldingSelects->children().size() );
  for( WWidget *widget : m_shieldingSelects->children() )
  {
    ShieldingSelect *select = dynamic_cast<ShieldingSelect *>(widget);
    assert( select );
    if( select && !select->isGenericMaterial() )
      shieldings.push_back( select );
  }//for( WWidget *widget : m_shieldingSelects->children() )
  
  
  // Dont let geometry dimensions be fit for, that we know we dont have the power to fit for
  //  e.g., rectangular width/height outside of last source shell
  int outer_source_shell = -1;
  for( int i = 0; i < static_cast<size_t>(shieldings.size()); ++i )
  {
    if( !shieldings[i]->traceSourceNuclides().empty()
       || !shieldings[i]->selfAttenNuclides().empty() )
      outer_source_shell = i;
  }//for( int i = 0; i < static_cast<size_t>(shieldings.size()); ++i )
  
  
  for( int i = 0; i < static_cast<size_t>(shieldings.size()); ++i )
  {
    const bool enable = (i <= outer_source_shell);
    switch( type )
    {
      case GammaInteractionCalc::GeometryType::Spherical:
        break;
        
      case GammaInteractionCalc::GeometryType::CylinderEndOn:
        shieldings[i]->setFitCylindricalRadiusEnabled( enable );
        shieldings[i]->setFitCylindricalLengthEnabled( true );
        break;
        
      case GammaInteractionCalc::GeometryType::CylinderSideOn:
        shieldings[i]->setFitCylindricalLengthEnabled( enable );
        shieldings[i]->setFitCylindricalRadiusEnabled( true );
        break;
        
      case GammaInteractionCalc::GeometryType::Rectangular:
        shieldings[i]->setFitRectangularWidthEnabled( enable );
        shieldings[i]->setFitRectangularHeightEnabled( enable );
        shieldings[i]->setFitRectangularDepthEnabled( true );
        break;
        
      case GammaInteractionCalc::GeometryType::NumGeometryType:
        assert( 0 );
        break;
    }//switch( type )
  }//for( int i = outer_source_shell + 1; i < static_cast<size_t>(shieldings.size()); ++i )
  
  
  
  // Now check shielding doesnt go past detector, and if it does, shrink things down.
  //  Zero-thickness shieldings are allowed: a plain attenuator with zero thickness contributes no
  //  attenuation, and a source-bearing shell with zero volume simply contributes no activity (and
  //  earns a fit warning).  The volumetric calc guards the resulting zero-volume divisions (see
  //  GammaInteractionCalc), so we no longer clamp dimensions up to a minimum thickness here.
  double shieldrad = 0.0, distance = 0.0;

  for( ShieldingSelect *select : shieldings )
  {
    assert( type == select->geometry() );
    if( type != select->geometry() )
      throw runtime_error( "A shieldings geometry didnt match expected." );

    for( WLineEdit *edit : select->distanceEdits() )
      make_sure_distance_units_present( edit );

    // Get the extent of the shielding, in the direction of the detector
    switch( type )
    {
      case GeometryType::Spherical:
        shieldrad += select->thickness();
        break;
        
      case GeometryType::CylinderEndOn:
        shieldrad += select->cylindricalLengthThickness();
        break;
        
      case GeometryType::CylinderSideOn:
        shieldrad += select->cylindricalRadiusThickness();
        break;
        
      case GeometryType::Rectangular:
        shieldrad += select->rectangularDepthThickness();
        break;
        
      case GeometryType::NumGeometryType:
        assert( 0 );
        break;
    }//switch( type )
  }//for( WWidget *widget : m_shieldingSelects->children() )

  const string distanceStr = m_distanceEdit->text().toUTF8();
  distance = PhysicalUnits::stringToSignedDistance( distanceStr );

  // Past the detector-face plane - beside or behind the detector.  With a detector response that
  //  models the detector, that is a valid scene so long as it stays clear of the detector itself,
  //  and shrinking along the axis would only change what the user set up; the fit checks the
  //  clearance against the detector's outside again as it runs.
  const bool in_front = (distance > 0.0) && (shieldrad <= distance);
  if( !in_front && det )
  {
    using ShieldingSourceFitCalc::VolumetricEffMethod;
    const VolumetricEffMethod requested
          = static_cast<VolumetricEffMethod>( std::max(0, m_volEffMethodCombo->currentIndex()) );
    const VolumetricEffMethod method
          = GammaInteractionCalc::ShieldingSourceChi2Fcn::resolveVolumetricEffMethodForDrf( det, requested );
    const shared_ptr<const ceelo::GeometryDescriptor> gd = fit_geometry( *det, method );
    if( gd && (method != VolumetricEffMethod::FlatDisk) )
    {
      double outer[3] = { 0.0, 0.0, 0.0 };
      for( ShieldingSelect *select : shieldings )
      {
        const ShieldingSourceFitCalc::ShieldingInfo info = select->toShieldingInfo();
        for( int i = 0; i < 3; ++i )
          outer[i] += std::max( 0.0, info.m_dimensions[i] );
      }
      double offset_x = 0.0, offset_y = 0.0;
      sourceOffsets( offset_x, offset_y );
      const double clearance = GammaInteractionCalc::detector_enclosure_clearance( *gd, type,
                                 (shieldings.empty() ? nullptr : outer), distance, offset_x, offset_y );
      if( clearance > 0.0 )
        return;

      // Overlapping it: a source centred in front of the face is shrunk back in front of the face
      //  plane, as always; beside or behind the face there is nothing along the axis to shrink to.
      if( distance <= 0.0 )
        throw runtime_error( WString::tr("ssd-err-overlaps-detector").toUTF8() );
    }//if( the fit will use the response )

    if( distance <= 0.0 )
      throw runtime_error( WString::tr("ssd-err-behind-needs-response").toUTF8() );
  }//if( beside or behind the detector )

  if( distance <= 0.0 )
    throw runtime_error( "Distance must be greater than zero" );

  if( shieldrad > distance )
  {
    const double scale = 0.95*distance/shieldrad;
    for( ShieldingSelect *select : shieldings )
    {
      switch( type )
      {
        case GeometryType::Spherical:
          select->setSphericalThickness( scale * select->thickness() );
          break;
          
        case GeometryType::CylinderEndOn:
          select->setCylindricalLengthThickness( scale * select->cylindricalLengthThickness() );
          break;
          
        case GeometryType::CylinderSideOn:
          select->setCylindricalRadiusThickness( scale * select->cylindricalRadiusThickness() );
          break;
          
        case GeometryType::Rectangular:
          select->setRectangularDepthThickness( scale * select->rectangularDepthThickness() );
          break;
          
        case GeometryType::NumGeometryType:
          assert( 0 );
          break;
      }//switch( type )
    }//for( WWidget *widget : m_shieldingSelects->children() )

    handleShieldingChange();

    // Not an error: record the (informational) notice for callers to surface alongside the other
    //  fit warnings, instead of throwing/toasting it.
    m_dimConsistencyMsg = WString::tr(scaled_err_msg_key).toUTF8();
  }//if( shieldrad > distance )
}//void checkDistanceAndThicknessConsistent()


void ShieldingSourceDisplay::checkForMultipleGenericMaterials()
{
  int num_fit_for_ad = 0;
  for( WWidget *widget : m_shieldingSelects->children() )
  {
    ShieldingSelect *thisSelect = dynamic_cast<ShieldingSelect *>(widget);
    if( thisSelect && thisSelect->isGenericMaterial()
       && thisSelect->fitAtomicNumber() )
    {
      num_fit_for_ad += 1;
    }
  }//for( WWidget *widget : m_shieldingSelects->children() )
  
  if( num_fit_for_ad > 1 )
    throw runtime_error( WString::tr("ssd-err-fit-only-one-an").toUTF8() );
}//void checkForMultipleGenericMaterials()


void ShieldingSourceDisplay::checkAndWarnZeroMassFraction()
{
  //ToDo: will needs to implement, the point of this function will be to allow
  //  making sure the user hasnt selected a shielding to be a self attenuating
  //  source, but only allowed the source isotopes to be a mass fraction of zero.
  //  Should through std::exception with a use-friendly descriptive message on
  //  error.
  
  cerr << "ShieldingSourceDisplay::checkAndWarnZeroMassFraction() unimplemented!" << endl;
  
  
  
}//void checkAndWarnZeroMassFraction()


void ShieldingSourceDisplay::handleShieldingChange()
{
  UndoRedoManager::BlockUndoRedoInserts undo_blocker;
  
  // A radius inside a trace or self-attenuating source could have changed, potentially changing
  //  the trace/intrinsic activity, so we'll go through and update every shielding widget, on every
  //  change to any of them
  for( WWidget *widget : m_shieldingSelects->children() )
  {
    ShieldingSelect *select = dynamic_cast<ShieldingSelect *>(widget);
    if( !select || select->isGenericMaterial() )
      continue;
    
    const vector<const SandiaDecay::Nuclide *> trace_srcs = select->traceSourceNuclides();
    const vector<const SandiaDecay::Nuclide *> self_atten_srcs = select->selfAttenNuclides();
    
    for( const SandiaDecay::Nuclide *nuc : trace_srcs )
      updateActivityOfShieldingIsotope( select, nuc );
    
    for( const SandiaDecay::Nuclide *nuc : self_atten_srcs )
      updateActivityOfShieldingIsotope( select, nuc );
  }//for( WWidget *widget : m_shieldingSelects->children() )

  // "Show Diagram" is only meaningful with at least one shielding layer.
  if( m_showDiagramBtn )
    m_showDiagramBtn->setHidden( m_embeddedSetupXml.empty() && (numberShieldings() == 0) );

  updateCascadeAvailability();  //the summing gate depends on how close the source comes; updates the MC availability too
  updateChi2Chart();
}//void handleShieldingChange()


namespace
{
  /** Read-only XHTML summary of the scene a fixed-geometry DRF was computed for (see
   MakeFixedGeomResponse): geometry, distance, then each layer innermost first, with its sources.
   */
  WString embeddedSceneSummary( const MakeFixedGeomResponse::Setup &setup )
  {
    using GammaInteractionCalc::GeometryType;

    const auto len = []( const double val ) -> string {
      return PhysicalUnits::printToBestLengthUnitsCompact( val, 4 );
    };

    string layers;
    for( size_t i = 0; i < setup.shieldings.size(); ++i )
    {
      const ShieldingSourceFitCalc::ShieldingInfo &info = setup.shieldings[i];
      string item = Wt::Utils::htmlEncode( info.m_material ? info.m_material->name : string("?") );

      // The innermost layer's dimensions are its radius / half-lengths; outer layers' are thicknesses.
      const bool inner = (i == 0);
      switch( setup.geometry )
      {
        case GeometryType::Spherical:
          item += WString::tr( inner ? "ssd-emb-dims-sphere-inner" : "ssd-emb-dims-sphere" )
                                .arg( len(info.m_dimensions[0]) ).toUTF8();
          break;
        case GeometryType::CylinderEndOn:
        case GeometryType::CylinderSideOn:
          item += WString::tr( inner ? "ssd-emb-dims-cyl-inner" : "ssd-emb-dims-cyl" )
                                .arg( len(info.m_dimensions[0]) )
                                .arg( len(info.m_dimensions[1]) ).toUTF8();
          break;
        case GeometryType::Rectangular:
          item += WString::tr( inner ? "ssd-emb-dims-rect-inner" : "ssd-emb-dims-rect" )
                                .arg( len(info.m_dimensions[0]) )
                                .arg( len(info.m_dimensions[1]) )
                                .arg( len(info.m_dimensions[2]) ).toUTF8();
          break;
        case GeometryType::NumGeometryType:
          break;
      }//switch( setup.geometry )

      string srcs;
      for( const ShieldingSourceFitCalc::TraceSourceInfo &trace : info.m_traceSources )
      {
        if( trace.m_nuclide )
          srcs += (srcs.empty() ? "" : ", ") + trace.m_nuclide->symbol;
      }
      typedef std::tuple<const SandiaDecay::Nuclide *,double,bool> NucFrac;
      for( const pair<const SandiaDecay::Element * const,vector<NucFrac>> &el_nucs : info.m_nuclideFractions_ )
      {
        for( const NucFrac &nuc : el_nucs.second )
        {
          if( std::get<0>(nuc) )
            srcs += (srcs.empty() ? "" : ", ") + std::get<0>(nuc)->symbol;
        }
      }
      if( !srcs.empty() )
        item += WString::tr("ssd-emb-layer-srcs").arg( srcs ).toUTF8();

      layers += "<li>" + item + "</li>";
    }//for( layers )

    if( layers.empty() )
      layers = "<li>" + WString::tr("ssd-emb-no-layers").toUTF8() + "</li>";

    const char *geom_key = "ssd-geom-point";  //same labels as the Geometry combo
    switch( setup.geometry )
    {
      case GeometryType::Spherical:       geom_key = "ssd-geom-point";    break;
      case GeometryType::CylinderEndOn:   geom_key = "ssd-geom-cyl-end";  break;
      case GeometryType::CylinderSideOn:  geom_key = "ssd-geom-cyl-side"; break;
      case GeometryType::Rectangular:     geom_key = "ssd-rectangular";   break;
      case GeometryType::NumGeometryType: break;
    }

    return WString::tr("ssd-emb-scene").arg( WString::tr(geom_key) )
                                       .arg( len(setup.distance) )
                                       .arg( "<ul>" + layers + "</ul>" );
  }//embeddedSceneSummary(...)
}//namespace


void ShieldingSourceDisplay::handleDetectorChanged( std::shared_ptr<DetectorPeakResponse> det )
{
  // `m_detectorDisplay` probably hasnt been updated yet, because of the order in signal/slot,
  //  so we'll update it now, even though everything wont be updated until render, so it
  //  would probably be fine anyway
  m_detectorDisplay->setDetector( det );
  
  unique_ptr<ShieldSourceChange> state_undo_creator;
  
  const bool fixed_geom = (det && det->isFixedGeometry());
  const DetectorPeakResponse::EffGeometryType det_type = det ? det->geometryType()
                                                 : DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic;
  m_sourceModel->setDetectorType( det_type );
  
  if( fixed_geom /* && !m_distanceLabel->isHidden() */ )
  {
    // If there are any self-attenuating, or trace sources defined, or geometry is non-spherical,
    //  we should add an undo step, to go along with the change of detector undo.
    //  But this is a little tenuous, as it relies on the undo step of this function being inserted
    //  before the undo of the changed detector, and even then it will appear as an extra step to
    //  the user.
    
    bool any_volume_src = false;
    for( int nuc_num = 0; nuc_num < m_sourceModel->numNuclides(); ++nuc_num )
      any_volume_src |= m_sourceModel->isVolumetricSource( nuc_num );
    
    UndoRedoManager *undoRedo = UndoRedoManager::instance();
    if( undoRedo && undoRedo->canAddUndoRedoNow()
       && (any_volume_src || (geometry() != GeometryType::Spherical)) )
    {
      state_undo_creator = make_unique<ShieldSourceChange>( this, "Change to fixed-geometry DRF" );
    }
    
    m_attenForAir->hide();
    m_distanceLabel->hide();
    m_distanceEdit->hide();
    m_geometryLabel->hide();
    m_geometrySelect->hide();
    m_fixedGeometryTxt->show();

    m_geometrySelect->setCurrentIndex( static_cast<int>(GeometryType::Spherical) );
    // The offset checkbox + row(s) are hidden by updateOffsetVisibility() (invoked from
    //  handleGeometryTypeChange() below), since the now-hidden distance edit marks fixed geometry.
    handleGeometryTypeChange();
    
    for( WWidget *widget : m_shieldingSelects->children() )
    {
      ShieldingSelect *select = dynamic_cast<ShieldingSelect *>(widget);
      if( !select )
        continue;
      
      // If we were fitting a nuclide via trace source, or self-attenuation (fitting dimensions),
      //  then we will need to tell the nuclide model to fit for the activity there as well.
      set<const SandiaDecay::Nuclide *> nucs_fitting_act;
      
      if( !select->isGenericMaterial() )
      {
        for( const SandiaDecay::Nuclide *nuc : select->traceSourceNuclides() )
        {
          if( select->fitTraceSourceActivity(nuc) )
            nucs_fitting_act.insert( nuc );
        }
        
        bool fitting_dims = false;
        switch( select->geometry() )
        {
          case GammaInteractionCalc::GeometryType::Spherical:
            fitting_dims |= select->fitThickness();
            break;
            
          case GammaInteractionCalc::GeometryType::CylinderEndOn:
          case GammaInteractionCalc::GeometryType::CylinderSideOn:
            fitting_dims |= select->fitCylindricalRadiusThickness();
            fitting_dims |= select->fitCylindricalLengthThickness();
            break;
            
          case GammaInteractionCalc::GeometryType::Rectangular:
            fitting_dims |= select->fitRectangularWidthThickness();
            fitting_dims |= select->fitRectangularHeightThickness();
            fitting_dims |= select->fitRectangularDepthThickness();
            break;
            
          case GammaInteractionCalc::GeometryType::NumGeometryType:
            break;
        }//switch( select->geometry() )
        
        if( fitting_dims )
        {
          const vector<const SandiaDecay::Nuclide *> self_atten_nucs = select->selfAttenNuclides();
          nucs_fitting_act.insert( begin(self_atten_nucs), end(self_atten_nucs) );
        }//if( fitting_dims )
      }//if( !select->isGenericMaterial() )
      
      // This next call removed all intrinsic and trace sources
      select->setFixedGeometry( true );
      
      assert( select->traceSourceNuclides().empty() );
      assert( select->selfAttenNuclides().empty() );
      
      for( const SandiaDecay::Nuclide *nuc : nucs_fitting_act )
      {
        WModelIndex index = m_sourceModel->index( nuc, SourceFitModel::Columns::kFitActivity );
        m_sourceModel->setData( index, Wt::cpp17::any(true), Wt::ItemDataRole::Checked );
      }
    }//for( WWidget *widget : m_shieldingSelects->children() )
    
    
    const int nnuc = m_sourceModel->numNuclides();
    for( int nucn = 0; nucn < nnuc; ++nucn )
    {
      const SandiaDecay::Nuclide *nuc = m_sourceModel->nuclide(nucn);
      if( nuc )
        m_sourceModel->setSourceType( nuc, ShieldingSourceFitCalc::ModelSourceType::Point );
    }
  }//if( DRF is fixed geometry, but layout is for non-fixed geometry )
  
  if( !fixed_geom /* && m_distanceLabel->isHidden() */ )
  {
    m_attenForAir->show();
    m_distanceLabel->show();
    m_distanceEdit->show();
    m_geometryLabel->show();
    m_geometrySelect->show();
    m_fixedGeometryTxt->hide();
    // Distance is now shown again, so the offset checkbox + row(s) can be (re)shown
    //  per the checkbox state and current geometry.
    updateOffsetVisibility();
    
    for( WWidget *widget : m_shieldingSelects->children() )
    {
      ShieldingSelect *thisSelect = dynamic_cast<ShieldingSelect *>(widget);
      if( thisSelect )
        thisSelect->setFixedGeometry( false );
    }//for( WWidget *widget : m_shieldingSelects->children() )

    // Coming off a DRF that embedded its scene: put that scene back, sources included, so the
    //  user is left with the model the fixed-geometry response was computed for.
    if( !m_embeddedSetupXml.empty() && (numberShieldings() == 0) )
    {
      try
      {
        // Part of the DRF change the user made (its undo re-runs this), not steps of its own.
        UndoRedoManager::BlockUndoRedoInserts undo_blocker;

        MakeFixedGeomResponse::Setup setup;
        setup.fromXmlString( m_embeddedSetupXml );

        m_geometrySelect->setCurrentIndex( static_cast<int>(setup.geometry) );
        m_prevGeometry = setup.geometry;  //else handleGeometryTypeChange() makes its own undo step
        handleGeometryTypeChange();

        m_prevDistStr = PhysicalUnits::printToBestLengthUnitsCompact( setup.distance, 6 );
        m_distanceEdit->setValueText( WString::fromUTF8(m_prevDistStr) );

        deSerializeShieldings( setup.shieldings );
      }catch( std::exception &e )
      {
        cerr << "handleDetectorChanged: could not restore embedded scene: " << e.what() << endl;
      }
    }//if( coming off a DRF with an embedded scene )
  }//if( DRF is non-fixed geometry, but layout is for fixed geometry )
  
  // A fixed-geometry DRF computed for a specific scene (MakeFixedGeomResponse) embeds it: its
  //  source, shielding, and air are already in the response's curves, so no shielding layer may
  //  be applied on top - it would be applied twice.  The scene is shown as a read-only summary
  //  instead, and remembered so switching back to a non-fixed DRF can restore it.
  m_embeddedSetupXml.clear();
  WString embedded_summary;
  if( fixed_geom && det && !det->fixedGeometrySetupXml().empty() )
  {
    try
    {
      MakeFixedGeomResponse::Setup setup;
      setup.fromXmlString( det->fixedGeometrySetupXml() );
      embedded_summary = embeddedSceneSummary( setup );

      const vector<WWidget *> old_shields = m_shieldingSelects->children();
      for( WWidget *child : old_shields )
      {
        if( dynamic_cast<ShieldingSelect *>( child ) )
          m_shieldingSelects->removeWidget( child );
      }

      m_embeddedSetupXml = det->fixedGeometrySetupXml();
    }catch( std::exception &e )
    {
      cerr << "handleDetectorChanged: invalid FixedGeomSourceSetup blob: "
           << e.what() << endl;
    }
  }//if( fixed-geometry DRF with an embedded scene )

  const bool locked_setup = !m_embeddedSetupXml.empty();
  if( locked_setup )
    m_fixedGeomLockedNote->setText( WString::tr("ssd-fixed-geom-locked-note").arg( embedded_summary ) );
  m_fixedGeomLockedNote->setHidden( !locked_setup );
  m_addShieldingBtn->setHidden( locked_setup );
  if( m_showDiagramBtn )
    m_showDiagramBtn->setHidden( !locked_setup && (numberShieldings() == 0) );

  updateChi2Chart();  //also updates the efficiency-uncertainty controls
  updateCascadeAvailability();
  updateRandomSumDisplay();  //the detector's resolving time stands in for an entered one
}//void handleDetectorChanged()


void ShieldingSourceDisplay::updateDrfUncertMethodAvailability()
{
  if( !m_drfUncertMethodCombo || !m_drfUncertAssumedCb || !m_drfUncertStatus || !m_detectorDisplay )
    return;  //still being constructed

  // What the DRF reports, asked the way the fit asks (DetectorPeakResponse::efficiencyFracCovariance
  //  / efficiencyEval): at a representative energy, and at the source distance when it is known, so
  //  a response's near-field allowance shows.
  const shared_ptr<const DetectorPeakResponse> det = m_detectorDisplay->detector();
  DrfModifyCalc::UncertSummary summary;
  if( det && det->isValid() )
  {
    summary = DrfModifyCalc::uncertSummary( *det );
    if( summary.valid && !det->isFixedGeometry() )
    {
      try
      {
        // The summary is asked on the axis, so beside or behind the detector (distance <= 0) it
        //  would land inside it; the far-field summary will do there.
        const double distance = PhysicalUnits::stringToSignedDistance( m_distanceEdit->text().toUTF8() );
        if( distance > 0.0 )
          summary = DrfModifyCalc::uncertSummary( *det, summary.energy, distance );
      }catch( std::exception & )
      {
        //Unparsable distance - the far-field summary will do
      }
    }//if( not fixed geometry )
  }//if( det && det->isValid() )

  const bool has_uncert = (summary.valid && (summary.total > 0.0));

  // The row stays visible and enabled either way, so it is plain whether an uncertainty is used, and
  //  a "requested but none available" fit warning can be answered by choosing "Don't use".

  // First-load default: if the very first DRF we see has no efficiency uncertainty, start on None
  //  rather than the struct default (ErrorPropagation), per the requested first-load behavior.  This
  //  fires once; later DRF swaps only toggle availability, and a subsequent state restore overrides it.
  if( !m_drfUncertMethodDefaultApplied )
  {
    m_drfUncertMethodDefaultApplied = true;
    if( !has_uncert )
    {
      m_drfUncertMethodCombo->setCurrentIndex( static_cast<int>(ShieldingSourceFitCalc::DrfUncertaintyMethod::None) );
      m_lastDrfUncertMethodIndex = m_drfUncertMethodCombo->currentIndex();
    }
  }//if( !m_drfUncertMethodDefaultApplied )

  const auto pct = []( const double frac ) -> string {
    return SpecUtils::printCompact( 100.0*frac, 2 );
  };

  m_drfUncertAssumedCb->setHidden( !summary.dataIsAssumed );
  if( summary.dataIsAssumed )
    m_drfUncertAssumedCb->setText( WString::tr("ssd-cb-drf-uncert-assumed").arg( pct(summary.data) ) );

  char energy[32] = { '\0' };
  snprintf( energy, sizeof(energy), "%.0f", summary.energy );

  const bool include_assumed = m_drfUncertAssumedCb->isChecked();
  const bool method_none = (m_drfUncertMethodCombo->currentIndex()
                            == static_cast<int>(ShieldingSourceFitCalc::DrfUncertaintyMethod::None));
  WString status;
  if( !has_uncert )
    status = WString::tr("ssd-drf-uncert-status-none");
  else if( method_none )
    status = WString::tr("ssd-drf-uncert-status-off");
  else if( summary.usedFrac( include_assumed ) <= 0.0 )
    status = WString::tr("ssd-drf-uncert-status-assumed-unused").arg( pct(summary.data) );
  else if( summary.statesOwn && (summary.model > 0.0) )
    status = WString::tr("ssd-drf-uncert-status-stated-model").arg( pct(summary.total) ).arg( energy )
                                                               .arg( pct(summary.model) );
  else if( summary.statesOwn )
    status = WString::tr("ssd-drf-uncert-status-stated").arg( pct(summary.total) ).arg( energy );
  else if( summary.dataIsAssumed && include_assumed )
    status = WString::tr("ssd-drf-uncert-status-assumed").arg( pct(summary.total) ).arg( energy )
                                                         .arg( pct(summary.data) );
  else
    status = WString::tr("ssd-drf-uncert-status-model-only").arg( pct(summary.model) ).arg( energy )
                                                           .arg( pct(summary.data) );
  m_drfUncertStatus->setText( status );
}//void updateDrfUncertMethodAvailability()

void ShieldingSourceDisplay::updateChi2Chart()
{
  m_chi2ChartNeedsUpdating = true;
  scheduleRender(); //trigger re-render

  // Every fit-input change (DRF, distance, method) can change what efficiency uncertainty is used.
  updateDrfUncertMethodAvailability();

  // Single chokepoint for "the user changed a fit input": drives live/auto-fit (re)launch, or
  //  the manual-mode "needs update" button hint.  No-op during construction and while applying
  //  fit results (guarded inside markModelChanged()).
  markModelChanged();
}//void updateChi2Chart()


void ShieldingSourceDisplay::handleChi2ChartDisplayModeChanged( const bool showChi )
{
  if( m_showChiOnChart )
    m_showChiOnChart->setChecked( showChi );
}//void handleChi2ChartDisplayModeChanged( bool showChi )


void ShieldingSourceDisplay::handleChi2ChartPeakClicked( const double peak_mean )
{
  // A manual fit locks the rest of the tool (setWidgetStateForFitStarting), and its results would
  //  overwrite this edit, so ignore clicks until it finishes.
  if( m_fitInProgress && !m_lastFitWasAuto )
    return;

  // The chart sends the full-precision mean, so a match is normally exact; a miss means the chart
  //  is stale, so do nothing.
  PeakModel::PeakShrdPtr peak;
  WModelIndex index;
  double best_diff = 0.01;  //keV
  for( int row = 0; row < m_peakModel->rowCount(); ++row )
  {
    const WModelIndex row_index = m_peakModel->index( row, PeakModel::kUseForShieldingSourceFit );
    const PeakModel::PeakShrdPtr p = m_peakModel->peak( row_index );
    const double diff = p ? fabs( p->mean() - peak_mean ) : best_diff;
    if( diff < best_diff )
    {
      best_diff = diff;
      peak = p;
      index = row_index;
    }
  }//for( loop over peaks )

  if( !peak )
    return;

  // Other edits during a fit end the provisional display first (see showProvisionalFitValues), but
  //  clicks on the chart are excluded from that, so do it here.
  if( m_provisional )
    stopProvisionalDisplay();

  // Same as clicking the peaks "Use" checkbox: PeakModel adds the undo step, and the source model,
  //  chart, and (live) fit all update from its signal.
  const bool currently_used = peak->isSumPeak() ? peak->useForShieldingSourceFitAsSumPeak()
                                                : peak->useForShieldingSourceFit();
  m_peakModel->setData( index, !currently_used, ItemDataRole::Checked );
}//void handleChi2ChartPeakClicked( const double peak_mean )


void ShieldingSourceDisplay::updateTrendMessage( const std::shared_ptr<const ShieldSourcePullTrend::TrendResult> &trend,
                                                 const bool from_completed_fit )
{
  if( !m_trendTxt )
    return;

  // The pull-trend interpretation is only valid when the shielding/source model is at an actual
  //  fit optimum.  During live editing (e.g. the user changed the atomic number but hasn't re-fit),
  //  the model is stale - the activity/areal-density were not re-optimized - so a conclusion like
  //  "a trend remains despite fitting shielding" is misleading.  Keep the trend CURVE updating live
  //  (drawn from setData), but hide the interpretive TEXT until the model is re-fit.
  const char * const key = (trend && from_completed_fit)
                              ? ShieldSourcePullTrend::conclusion_txt_key( trend->conclusion )
                              : nullptr;
  if( !key )
  {
    m_trendTxt->hide();
    m_trendTxt->setText( WString() );
    m_trendTxt->setToolTip( WString() );
    return;
  }

  // The driving statistics (likelihood-ratio sigmas, atomic-number discrimination power) are not
  //  shown here - the reports carry them, from `ModelFitResults::pull_trend`.
  const char * const conf_key = ShieldSourcePullTrend::confidence_txt_key( trend->confidence );
  const ShieldSourcePullTrend::MessageHint hint = ShieldSourcePullTrend::message_hint( *trend );
  WString hint_txt;
  if( hint.key )
  {
    hint_txt = WString::tr( hint.key ).arg( WString::fromUTF8( hint.value_txt ) );
    if( hint.zclass_key )
      hint_txt.arg( WString::tr( hint.zclass_key ) );
  }

  WString msg = WString::tr(key).arg( WString::tr(conf_key) ).arg( hint_txt );
  if( trend->possibleCascadeSumming )
    msg = WString("{1} {2}").arg( msg ).arg( WString::tr( ShieldSourcePullTrend::summing_caveat_txt_key() ) );
  m_trendTxt->setText( msg );
  m_trendTxt->setToolTip( msg );  //the line may be clamped to two lines
  m_trendTxt->show();
}//updateTrendMessage(...)


void ShieldingSourceDisplay::updateChi2ChartActual( std::shared_ptr<const ShieldingSourceFitCalc::ModelFitResults> results )
{
  try
  {
    checkDistanceAndThicknessConsistent();
    // Interactive refreshes (results==null) surface the informational notice (e.g. shielding
    //  scaled to fit inside the detector distance) in the inline message area here.  When applying
    //  fit results, updateGuiWithModelFitResults() folds m_dimConsistencyMsg into the combined
    //  fit-warning list instead, so don't touch the message area in that case.
    if( !results && !m_dimConsistencyMsg.empty() )
      setFitMessage( WString::fromUTF8(m_dimConsistencyMsg), FitMsgType::Warning );
  }catch( exception &e )
  {
    if( !results )
      setFitMessage( WString::fromUTF8(e.what()), FitMsgType::Error );
  }//try / catch

  try
  {
    if( m_logDiv )
    {
      m_logDiv->contents()->clear();
      m_logDiv->hide();
    }//if( m_logDiv )

    m_showLog->setHidden( !m_lastFitResults );

    if( results && results->peak_comparisons && results->peak_calc_details
       && (results->successful == ShieldingSourceFitCalc::ModelFitResults::FitStatus::Final) )
    {
      // The fit's own results: an evaluation asked for before them must not replace them.
      supersedeChartEval();

      // `Chi2Elements::numParametersFit` is the number of free fit parameters, but `ModelFitResults`
      //  only keeps the DOF; see ShieldingSourceDisplayState::fromFitResults.
      const size_t npeaks = results->foreground_peaks.size();
      const unsigned int num_params = static_cast<unsigned int>( (npeaks > results->numDOF)
                                                                 ? (npeaks - results->numDOF) : npeaks );
      auto eval = std::make_shared<ChartEval>();
      eval->generation = m_chartEvalGeneration;
      eval->results = results;
      eval->chi2 = chi2_elements( *results->peak_comparisons, num_params );
      m_chartEval = eval;

      m_chi2Plot->setData( *results );
      updateTrendMessage( results->pull_trend, true );
      return;
    }//if( final fit results )

    // With no peaks selected for the fit, shieldingFitnessFcn()/ShieldingSourceChi2Fcn::create()
    //  throws "no peaks selected", which would leave the chart showing stale chi/pull points.
    //  Detect that here (same test create() applies) and clear the chart and interpretive text instead.
    bool any_peak_selected = false;
    const std::shared_ptr<const std::deque<PeakModel::PeakShrdPtr>> current_peaks = m_peakModel->peaks();
    if( current_peaks )
    {
      for( const PeakModel::PeakShrdPtr &p : *current_peaks )
      {
        if( p && p->useForShieldingSourceFit() )
        {
          any_peak_selected = true;
          break;
        }
      }//for( const PeakModel::PeakShrdPtr &p : *current_peaks )
    }//if( current_peaks )

    // What to show when the model as entered can't be evaluated: nothing, not the last model's values.
    const auto show_nothing = [this](){
      supersedeChartEval();
      ShieldingSourceFitCalc::ModelFitResults empty_results;  // non-const: POD members default-init
      m_chi2Plot->setData( empty_results );
      updateTrendMessage( nullptr, false );
    };

    if( !any_peak_selected )
    {
      show_nothing();
      return;
    }//if( !any_peak_selected )

    std::function<pair<shared_ptr<GammaInteractionCalc::ShieldingSourceChi2Fcn>,ShieldingSourceFitCalc::FitParameters>()> builder;
    try
    {
      builder = shieldingFitnessFcnBuilder();
    }catch( std::exception &e )
    {
      cerr << "ShieldingSourceDisplay::updateChi2ChartActual(): model not evaluated: " << e.what() << endl;
      show_nothing();
      return;
    }//try / catch

    // Building the chi2 function can take seconds (the cascade-summing scatter correction of a dense
    //  source), so the model is evaluated on a worker thread.  Until that lands the chart is marked as
    //  calculating, which after a short delay (so quick evaluations dont flash) hides the values of the
    //  model it shows, as that is no longer the one entered.
    m_chartEval.reset();
    const std::size_t generation = ++m_chartEvalGeneration;
    m_chi2Plot->setAttributeValue( "data-calc-txt", WString::tr("ssd-calculating") );
    m_chi2Plot->addStyleClass( "SsdChartCalc" );

    // The work runs on a worker thread, and must not touch this widget; it only hands `this` to what
    //  then runs on the session thread (see SerialWorkQueue).
    m_chartQueue->submit( [this, builder, generation]() -> std::function<void()> {
      const std::shared_ptr<ChartEval> eval = std::make_shared<ChartEval>();
      eval->generation = generation;
      try
      {
        const pair<shared_ptr<GammaInteractionCalc::ShieldingSourceChi2Fcn>,ShieldingSourceFitCalc::FitParameters>
                                                                                fcn_pars = builder();
        const shared_ptr<GammaInteractionCalc::ShieldingSourceChi2Fcn> &chi2Fcn = fcn_pars.first;
        const ShieldingSourceFitCalc::FitParameters &inputPrams = fcn_pars.second;

        const vector<double> params = inputPrams.values();
        const vector<double> errors = inputPrams.stepSizes();
        GammaInteractionCalc::ShieldingSourceChi2Fcn::NucMixtureCache mixcache;

        vector<GammaInteractionCalc::PeakDetail> peak_details;
        const vector<GammaInteractionCalc::PeakResultPlotInfo> chis
                = chi2Fcn->energy_chi_contributions( params, errors, mixcache, &peak_details );

        // Build temporary results object for the chart
        const auto temp_results = std::make_shared<ShieldingSourceFitCalc::ModelFitResults>();
        temp_results->numDOF = inputPrams.numVariable();
        temp_results->peak_comparisons.reset( new vector<GammaInteractionCalc::PeakResultPlotInfo>( chis ) );
        temp_results->peak_calc_details.reset( new vector<GammaInteractionCalc::PeakDetail>( peak_details ) );

#if( SHIELD_SOURCE_FIT_SHOW_UNUSED_SRC_PEAKS )
        try
        {
          ShieldingSourceFitCalc::compute_unused_peak_comparisons( *chi2Fcn, params, errors, *temp_results );
        }catch( std::exception &e )
        {
          cerr << "updateChi2ChartActual: failed to evaluate peaks not used in the fit: " << e.what() << endl;
        }
#endif

        // Diagnose the pull trend from the live (interactive) fit configuration, so the trend
        //  curve and message update as the user edits.  Uses the current fit-checkbox states.
        try
        {
          const ShieldSourcePullTrend::FitConfigSummary trend_config =
            ShieldSourcePullTrend::summarize_fit_config( chi2Fcn->initialShieldings(),
                                                         chi2Fcn->initialSourceDefinitions() );
          // Sum peaks are not lines of the sources, so leave them out, as fill_fit_results does
          vector<GammaInteractionCalc::PeakResultPlotInfo> trend_comparisons;
          vector<GammaInteractionCalc::PeakDetail> trend_details;
          for( const GammaInteractionCalc::PeakResultPlotInfo &pc : *temp_results->peak_comparisons )
          {
            if( !pc.isSumPeak )
              trend_comparisons.push_back( pc );
          }
          for( const GammaInteractionCalc::PeakDetail &pd : *temp_results->peak_calc_details )
          {
            if( !pd.isSumPeak )
              trend_details.push_back( pd );
          }
          temp_results->pull_trend = make_shared<const ShieldSourcePullTrend::TrendResult>(
            ShieldSourcePullTrend::fit_pull_trend( trend_comparisons, trend_details,
                                                   chi2Fcn->initialShieldings(), trend_config ) );
        }catch( std::exception & )
        {
          temp_results->pull_trend = nullptr;
        }

        eval->fcn = chi2Fcn;
        eval->params = params;
        eval->results = temp_results;
        eval->chi2 = chi2_elements( chis, inputPrams.numVariable() );
      }catch( std::exception &e )
      {
        eval->error = e.what();
        if( eval->error.empty() )
          eval->error = "unknown error";
      }catch( ... )
      {
        eval->error = "unknown error";
      }//try / catch

      return [this, eval](){ chartEvalFinished( eval ); };
    } );
  }catch( std::exception &e )
  {
    cerr << "ShieldingSourceDisplay::updateChi2ChartActual()\n\tCaught:" << e.what() << endl;
  }
}//void ShieldingSourceDisplay::updateChi2ChartActual()


void ShieldingSourceDisplay::chartEvalFinished( const std::shared_ptr<const ChartEval> &eval )
{
  // A newer evaluation was asked for since this one, or other values went on the chart, or the model
  //  has been edited since (the next render asks for its evaluation; the chart stays "calculating").
  if( !eval || (eval->generation != m_chartEvalGeneration) || m_chi2ChartNeedsUpdating )
    return;

  m_chi2Plot->removeStyleClass( "SsdChartCalc" );

  if( !eval->error.empty() )
  {
    // The model as entered can't be evaluated (e.g., no detector): show nothing, not the last model's
    //  values.
    cerr << "ShieldingSourceDisplay: model not evaluated for the chart: " << eval->error << endl;
    ShieldingSourceFitCalc::ModelFitResults empty_results;  // non-const: POD members default-init
    m_chi2Plot->setData( empty_results );
    updateTrendMessage( nullptr, false );
    return;
  }//if( the model could not be evaluated )

  m_chartEval = eval;
  m_chi2Plot->setData( *eval->results );

  // Only show the interpretive text for a completed fit; on this live-edit path it is stale, so the
  //  text is hidden while the curve keeps updating.
  updateTrendMessage( eval->results->pull_trend, false );
}//void chartEvalFinished(...)


void ShieldingSourceDisplay::supersedeChartEval()
{
  ++m_chartEvalGeneration;
  m_chartEval.reset();
  if( m_chartQueue )
    m_chartQueue->dropPending();
  if( m_chi2Plot )
    m_chi2Plot->removeStyleClass( "SsdChartCalc" );
}//void supersedeChartEval()


std::shared_ptr<const ShieldingSourceDisplay::ChartEval> ShieldingSourceDisplay::currentChartEval() const
{
  // An edit marks the chart as needing an update, and asking for the update resets m_chartEval.
  return m_chi2ChartNeedsUpdating ? nullptr : m_chartEval;
}//currentChartEval()


void ShieldingSourceDisplay::showCalcLog()
{
  if( !m_lastFitResults )
  {
    passMessage( WString::tr("ssd-no-fit-results"), WarningWidget::WarningMsgHigh );
    return;
  }

  try
  {
    // Get detector response
    const shared_ptr<const DetectorPeakResponse> drf = m_detectorDisplay->detector();

    // Get activity units preference
    const bool useBq = UserPreferences::preferenceValue<bool>( "DisplayBecquerel", InterSpec::instance() );

    // Get foreground spectrum
    shared_ptr<const SpecMeas> foreground_file = m_specViewer->measurment( SpecUtils::SpectrumType::Foreground );
    shared_ptr<const SpecUtils::Measurement> foreground = m_specViewer->displayedHistogram( SpecUtils::SpectrumType::Foreground );
    set<int> foreground_samples = m_specViewer->displayedSamples( SpecUtils::SpectrumType::Foreground );

    // Get background spectrum (if any)
    shared_ptr<const SpecMeas> background_file = m_specViewer->measurment( SpecUtils::SpectrumType::Background );
    shared_ptr<const SpecUtils::Measurement> background = m_specViewer->displayedHistogram( SpecUtils::SpectrumType::Background );
    set<int> background_samples = m_specViewer->displayedSamples( SpecUtils::SpectrumType::Background );

    // Create JSON data
    nlohmann::json data;

    // Add basic file information
    const string filename = foreground_file ? foreground_file->filename() : string("Unknown");
    data["Filepath"] = filename;
    data["Filename"] = SpecUtils::filename( filename );
    data["ParentDir"] = SpecUtils::parent_path( filename );
    data["Success"] = (m_lastFitResults->successful == ShieldingSourceFitCalc::ModelFitResults::FitStatus::Final);
    data["HasFitResults"] = true;
    // "HasWarnings"/"Warnings" are populated from m_lastFitResults->warnings by
    //  BatchInfoLog::shield_src_fit_results_to_json() below (shared with the batch report path).
    data["HasErrorMessage"] = !m_lastFitResults->errormsgs.empty();
    if( !m_lastFitResults->errormsgs.empty() )
    {
      string combined_errors;
      for( const string &err : m_lastFitResults->errormsgs )
        combined_errors += (combined_errors.empty() ? "" : "; ") + err;
      data["ErrorMessage"] = combined_errors;
    }

    // Add spectrum chart JS and CSS
    const vector<pair<string,string>> spec_chart_js_and_css = BatchInfoLog::load_spectrum_chart_js_and_css();
    for( const pair<string,string> &key_val : spec_chart_js_and_css )
      data[key_val.first] = key_val.second;

    // Add ShieldingSourceFitPlot JS and CSS
    const vector<pair<string,string>> shielding_fit_plot_js_and_css = BatchInfoLog::load_shielding_fit_plot_js_and_css();
    for( const pair<string,string> &key_val : shielding_fit_plot_js_and_css )
      data[key_val.first] = key_val.second;

    // Add foreground spectrum info
    if( foreground )
    {
      auto &spec_obj = data["foreground"];
      deque<std::shared_ptr<const PeakDef>> fore_peaks_deque;
      for( const PeakDef &peak : m_lastFitResults->foreground_peaks )
        fore_peaks_deque.push_back( make_shared<const PeakDef>( peak ) );
      BatchInfoLog::add_hist_to_json( spec_obj, false, 1.0, foreground, foreground_file,
                                       foreground_samples, filename, &fore_peaks_deque );
    }

    // Add background spectrum info (if any)
    if( background )
    {
      string back_filename = background_file ? background_file->filename() : string();
      shared_ptr<const SpecMeas> back_file = (background_file != foreground_file) ? background_file : nullptr;

      auto &spec_obj = data["background"];
      deque<std::shared_ptr<const PeakDef>> back_peaks_deque;

      // `m_lastFitResults->background_peaks` were scaled for normalization time (see `ShieldingSourceChi2Fcn::setBackgroundPeaks(...)`)
      //  (We _should_ change this in the future).
      // `background_normalization_factor` is only set when there are background peaks; if
      //  there are none (e.g., background spectrum loaded but no peaks fit) it remains -1.0.
      double back_norm = m_lastFitResults->background_normalization_factor;
      const bool back_norm_valid = (back_norm > 0.0) && !IsInf(back_norm) && !IsNan(back_norm);
      assert( m_lastFitResults->background_peaks.empty() || back_norm_valid );

      if( back_norm_valid )
      {
        for( PeakDef peak : m_lastFitResults->background_peaks )
        {
          peak.setPeakArea( peak.peakArea() / back_norm );
          peak.setPeakAreaUncert( peak.peakAreaUncert() / back_norm );
          back_peaks_deque.push_back( make_shared<const PeakDef>(peak) );
        }//for( PeakDef peak : m_lastFitResults->background_peaks )
      }else
      {
        // No background peaks were subtracted, so use the live times (without them, the background is drawn as it is)
        const float fore_lt = foreground ? foreground->live_time() : 0.0f;
        const float back_lt = background->live_time();
        back_norm = ((fore_lt > 0.0f) && (back_lt > 0.0f)) ? (fore_lt / back_lt) : 1.0f;
      }//if( back_norm_valid ) / else

      BatchInfoLog::add_hist_to_json( spec_obj, true, back_norm, background, back_file,
                                       background_samples, back_filename, &back_peaks_deque );

      data["background"]["Normalization"] = back_norm;
    }//if( background )

    // Add activity fit options
    BatchInfoLog::add_act_shield_fit_options_to_json( m_lastFitResults->options, m_lastFitResults->distance,
                                                        m_lastFitResults->geometry, drf, data );

    // Add exe info
    BatchInfoLog::add_exe_info_to_json( data );

    // Add fit results
    BatchInfoLog::shield_src_fit_results_to_json( *m_lastFitResults, drf, useBq, data );

    // If m_lastFitResults doesn't have peak_comparisons, we need to calculate them
    // and override the ShieldingSourceFitPlotData in the JSON
    if( !m_lastFitResults->peak_comparisons || !m_lastFitResults->peak_calc_details )
    {
      cerr << "ShieldingSourceDisplay::showCalcLog(): peak_comparisons missing, calculating them..." << endl;
      // Need to calculate the peak comparisons for the plot
      try
      {
        auto fcnAndPars = shieldingFitnessFcn();
        std::shared_ptr<GammaInteractionCalc::ShieldingSourceChi2Fcn> &chi2Fcn = fcnAndPars.first;
        ShieldingSourceFitCalc::FitParameters &inputPrams = fcnAndPars.second;

        const vector<double> params = inputPrams.values();
        const vector<double> errors = inputPrams.stepSizes();
        GammaInteractionCalc::ShieldingSourceChi2Fcn::NucMixtureCache mixcache;

        vector<GammaInteractionCalc::PeakDetail> peak_details;
        const vector<GammaInteractionCalc::PeakResultPlotInfo> chis
                = chi2Fcn->energy_chi_contributions( params, errors, mixcache, &peak_details );

        // Create a temporary results object with just the peak comparison data for the plot
        ShieldingSourceFitCalc::ModelFitResults temp_results;
        temp_results.peak_comparisons.reset( new vector<GammaInteractionCalc::PeakResultPlotInfo>( chis ) );
        temp_results.peak_calc_details.reset( new vector<GammaInteractionCalc::PeakDetail>( peak_details ) );

        // Generate the plot JSON and add it to data
        const string plot_json_str = ShieldingSourceFitPlot::jsonForData( temp_results );
        cerr << "ShieldingSourceDisplay::showCalcLog(): Generated plot JSON with " << chis.size() << " data points" << endl;
        try
        {
          data["ShieldingSourceFitPlotData"] = nlohmann::json::parse( plot_json_str );
          cerr << "ShieldingSourceDisplay::showCalcLog(): Successfully set ShieldingSourceFitPlotData in JSON" << endl;
        }catch( std::exception &e )
        {
          cerr << "ShieldingSourceDisplay::showCalcLog(): Error parsing ShieldingSourceFitPlot JSON: " << e.what() << endl;
          data["ShieldingSourceFitPlotData"] = nlohmann::json::object();
        }
      }catch( std::exception &e )
      {
        cerr << "ShieldingSourceDisplay::showCalcLog(): Error calculating peak comparisons: " << e.what() << endl;
      }
    }

    // Create template options vector
    vector<tuple<WString, string, InjaLogDialog::LogType, function<string(inja::Environment&, const nlohmann::json&)>>> templates;

    // Add HTML template
    templates.push_back( make_tuple(
      WString::tr( "ssd-template-html-report" ),
      "_act_fit.html",
      InjaLogDialog::LogType::Html,
      []( inja::Environment &env, const nlohmann::json &data ) -> string {
        return env.render_file( "act_fit.tmplt.html", data );
      }
    ) );

    // Add text template
    templates.push_back( make_tuple(
      WString::tr( "ssd-template-text-log" ),
      "_std_fit_log.txt",
      InjaLogDialog::LogType::Text,
      []( inja::Environment &env, const nlohmann::json &data ) -> string {
        return env.render_file( "std_fit_log.tmplt.txt", data );
      }
    ) );

    // The user's own templates, and those from user library packages (each rendered with its own
    //  folder as the Inja include folder, so its includes resolve beside it).
    for( const UserLibrary::Item &item : UserLibrary::items( "act_shield_template" ) )
    {
      if( item.source.kind == UserLibrary::SourceKind::BuiltIn )
        continue;

      const string filename = SpecUtils::filename( item.found.path );

      // Inja assumes trailing path seperator.
#if( defined(_WIN32) )
      const char path_sep = '\\';
#else
      const char path_sep = '/';
#endif
      const string tmplts_dir = SpecUtils::parent_path( item.found.path );
      const string tmplts_dir_inja = (!tmplts_dir.empty() && (tmplts_dir.back() == path_sep)) ? tmplts_dir : (tmplts_dir + path_sep);

      const string outname = BatchInfoLog::report_name_from_template( filename );

      InjaLogDialog::LogType rpt_type = InjaLogDialog::LogType::Text;
      if( SpecUtils::icontains( SpecUtils::file_extension(outname), "html") )
        rpt_type = InjaLogDialog::LogType::Html;

      WString label = WString::fromUTF8( outname );
      if( item.source.kind == UserLibrary::SourceKind::Package )
        label = WString::tr( "ssd-template-from-package" ).arg( label ).arg( WString::fromUTF8( item.source.label ) );

      const bool from_package = (item.source.kind == UserLibrary::SourceKind::Package);
      const string tmplt_path = item.found.path;
      templates.push_back( make_tuple( label, "_" + outname, rpt_type,
                                      [filename,tmplts_dir_inja,from_package,tmplt_path]( inja::Environment &dummy_env, const nlohmann::json &data ) -> string {
        inja::Environment env = BatchInfoLog::get_default_inja_env( tmplts_dir_inja );
        if( from_package )
          UserLibrary::confineTemplateIncludes( env, tmplt_path );  //includes only from its own folder
        return env.render_file( filename, data );
      }
                                      ) );
    }//for( loop over user and package templates )

    // Create and show the dialog, store in m_logDiv
    m_logDiv = SimpleDialog::make<InjaLogDialog>( WString::tr( "ssd-calc-log-html-title" ), data, templates );
    m_logDiv->finished().connect( this, &ShieldingSourceDisplay::closeCalcLogWindow );
    m_logDiv->show();

    // Add undo/redo support
    UndoRedoManager *undoRedo = UndoRedoManager::instance();
    if( undoRedo && undoRedo->canAddUndoRedoNow() )
    {
      auto undo = [](){
        ShieldingSourceDisplay *shieldSourceFit = InterSpec::instance()->shieldingSourceFit();
        if( shieldSourceFit )
          shieldSourceFit->closeCalcLogWindow();
      };

      auto redo = [](){
        ShieldingSourceDisplay *shieldSourceFit = InterSpec::instance()->shieldingSourceFit();
        if( shieldSourceFit )
          shieldSourceFit->showCalcLog();
      };

      undoRedo->addUndoRedoStep( undo, redo, "Show calculation log." );
    }//if( undoRedo && undoRedo->canAddUndoRedoNow() )

  } catch( std::exception &e )
  {
    passMessage( WString::tr("ssd-error-creating-html-log").arg( e.what() ), WarningWidget::WarningMsgHigh );
    cerr << "Error creating HTML calculation log: " << e.what() << endl;
  }
}//void showCalcLog()


void ShieldingSourceDisplay::closeCalcLogWindow()
{
  if( !m_logDiv )
    return;

  // SimpleDialog::make() gave ownership to WApplication and connected
  //  finished() -> startDeleteSelf() (which posts a deferred removeChild).
  //  We must NOT delete here: when closeCalcLogWindow() runs as a finished()
  //  handler, startDeleteSelf has already been queued, and a synchronous
  //  delete would double-free. Just clear our observer pointer; the deferred
  //  removeChild will destroy the dialog. If we ever need to close the log
  //  programmatically, call m_logDiv->done(...) instead and let the same
  //  finished() chain handle teardown.
  m_logDiv = nullptr;

  UndoRedoManager *undoRedo = UndoRedoManager::instance();
  if( undoRedo && undoRedo->canAddUndoRedoNow() )
  {
    auto undo = [](){
      ShieldingSourceDisplay *shieldSourceFit = InterSpec::instance()->shieldingSourceFit();
      if( shieldSourceFit )
        shieldSourceFit->showCalcLog();
    };

    auto redo = [](){
      ShieldingSourceDisplay *shieldSourceFit = InterSpec::instance()->shieldingSourceFit();
      if( shieldSourceFit )
        shieldSourceFit->closeCalcLogWindow();
    };

    undoRedo->addUndoRedoStep( undo, redo, "Close calculation log." );
  }//if( undoRedo && undoRedo->canAddUndoRedoNow() )
}//void closeCalcLogWindow()


const ShieldingSelect *ShieldingSourceDisplay::innerShielding( const ShieldingSelect * const select ) const
{
  const ShieldingSelect *previous = nullptr;
  for( WWidget *widget : m_shieldingSelects->children() )
  {
    ShieldingSelect *thisSelect = dynamic_cast<ShieldingSelect *>(widget);
    if( !thisSelect || thisSelect->isGenericMaterial() )
      continue;

    if( thisSelect == select )
      return previous;

    previous = thisSelect;
  }//for( WWidget *widget : m_shieldingSelects->children() )

  throw runtime_error( "innerShielding(ShieldingSelect *): invalid select passed in" );
  
  return nullptr;
}//const ShieldingSelect *innerShielding( const ShieldingSelect * const select ) const


void ShieldingSourceDisplay::closeModelUploadWindow()
{
  AuxWindow::deleteAuxWindow( m_modelUploadWindow.get() );
  m_modelUploadWindow = nullptr;
}//void closeModelUploadWindow()


void ShieldingSourceDisplay::finishModelUpload( WFileUpload *upload )
{
  const std::string filename = AppUtils::utf8_spool_path( upload->spoolFileName() );
  if( SpecUtils::file_size( filename ) > 50 * 1024 * 1024 )
  {
    passMessage( WString::tr("ssd-err-opening-import-model").arg( "Uploaded file is too large (max 50 MB)." ),
                 WarningWidget::WarningMsgHigh );
  }else
  {
    loadModelFromFile( filename, "Upload Activity/Shielding fit model." );
  }

  closeModelUploadWindow();
}//void finishModelUpload(...)


bool ShieldingSourceDisplay::loadModelFromFile( const std::string &path, const std::string &undo_label )
{
  ShieldSourceChange change( this, undo_label );
  
  shared_ptr<const ShieldingSourceDisplay::ShieldingSourceDisplayState> pre_state;
  if( change.m_pre_state )
  {
    pre_state = change.m_pre_state;
  }else
  {
    try
    {
      ShieldingSourceDisplay::ShieldingSourceDisplayState state = serialize( false );
      pre_state = make_shared<ShieldingSourceDisplay::ShieldingSourceDisplayState>( std::move(state) );
      change.m_pre_state = pre_state;
    }catch( std::exception &e )
    {
      passMessage( "Error adding undo step for '" + undo_label + "': " + string(e.what()), WarningWidget::WarningMsgHigh );
    }
  }//if( change.m_pre_state ) / else
  
  try
  {
    std::vector<char> data;
    SpecUtils::load_file_data( path.c_str(), data );
    if( data.empty() )
      throw runtime_error( "Could not read the file." );
    
    rapidxml::xml_document<char> new_doc;
    const int flags = rapidxml::parse_normalize_whitespace
                      | rapidxml::parse_trim_whitespace;
    new_doc.parse<flags>( &data.front() );
    deSerialize( new_doc.first_node(), DeserializeOptions::UpdatePeaksUseForFittingFromState );
    
    m_stateNeedsSaving = true;
  }catch( std::exception &e )
  {
    passMessage( WString::tr("ssd-err-opening-import-model").arg( Wt::Utils::htmlEncode( string( e.what() ) ) ),
                WarningWidget::WarningMsgHigh );
    
    try
    {
      ShieldSourceChange::doDeSerialization( this, pre_state );
    }catch( std::exception & )
    {
      passMessage( "Even worse, there was an error trying to recover",
                   WarningWidget::WarningMsgHigh );
    }//try / catch
    
    // Keep the ShieldSourceChange from inserting an undo/redo step for a change that did not happen.
    change.m_pre_state.reset();
    return false;
  }//try / catch

  return true;
}//bool loadModelFromFile(...)


void ShieldingSourceDisplay::refreshPresets()
{
  if( !m_presetSelect || !m_presetRow )
    return;

  m_presetSelect->clear();
  m_presetChoices.clear();
  m_presetSelect->addItem( WString::tr("ssd-preset-choose") );
  m_presetChoices.push_back( PresetChoice() );

  // The user's own preset files, then those from installed packages (labelled with the package).
  const vector<UserLibrary::Item> items = UserLibrary::items( "act_shield_setup" );
  for( const UserLibrary::SourceKind kind : { UserLibrary::SourceKind::User, UserLibrary::SourceKind::Package } )
  {
    for( const UserLibrary::Item &item : items )
    {
      if( item.source.kind != kind )
        continue;
      const WString name = WString::fromUTF8( item.names.empty() ? SpecUtils::filename( item.found.path ) : item.names.front() );
      m_presetSelect->addItem( (kind == UserLibrary::SourceKind::Package)
                                ? WString::tr("ssd-preset-from-package").arg( name ).arg( WString::fromUTF8( item.source.label ) )
                                : name );
      PresetChoice choice;
      choice.path = item.found.path;
      m_presetChoices.push_back( choice );
    }//for( loop over items )
  }//for( user's, then packages' )

#if( USE_DB_TO_STORE_SPECTRA )
  // Setups saved in the database (before presets were files): still offered, but never saved to.
  try
  {
    std::shared_ptr<DataBaseUtils::DbSession> sql = m_specViewer ? m_specViewer->sql() : nullptr;
    if( sql && m_specViewer->user() )
    {
      DataBaseUtils::DbTransaction transaction( *sql );
      const Wt::Dbo::collection<Wt::Dbo::ptr<ShieldingSourceModel>> models
                    = sql->session()->find<ShieldingSourceModel>()
                                     .where( "InterSpecUser_id = ?" ).bind( m_specViewer->user().id() )
                                     .orderBy( "name" );
      for( const Wt::Dbo::ptr<ShieldingSourceModel> &model : models )
      {
        m_presetSelect->addItem( WString::tr("ssd-preset-from-db").arg( model->name ) );
        PresetChoice choice;
        choice.dbId = model.id();
        m_presetChoices.push_back( choice );
      }
      transaction.commit();
    }//if( sql && user )
  }catch( std::exception &e )
  {
    cerr << "ShieldingSourceDisplay::refreshPresets(): reading the database: " << e.what() << endl;
  }
#endif //#if( USE_DB_TO_STORE_SPECTRA )

  m_presetSelect->setCurrentIndex( 0 );
  m_presetRow->setHidden( m_presetChoices.size() <= 1 );
}//void refreshPresets()


void ShieldingSourceDisplay::presetSelected()
{
  const int index = m_presetSelect ? m_presetSelect->currentIndex() : -1;
  if( (index <= 0) || (index >= static_cast<int>( m_presetChoices.size() )) )
    return;

  const PresetChoice choice = m_presetChoices[index];
  if( !choice.path.empty() )
  {
    loadModelFromFile( choice.path, "Load Activity/Shielding preset." );
    return;
  }

#if( USE_DB_TO_STORE_SPECTRA )
  if( choice.dbId >= 0 )
  {
    Wt::Dbo::ptr<ShieldingSourceModel> model;
    try
    {
      std::shared_ptr<DataBaseUtils::DbSession> sql = m_specViewer->sql();
      DataBaseUtils::DbTransaction transaction( *sql );
      model = sql->session()->load<ShieldingSourceModel>( choice.dbId );
      transaction.commit();
    }catch( std::exception &e )
    {
      passMessage( WString::tr("ssd-err-opening-db-model").arg( e.what() ), WarningWidget::WarningMsgHigh );
      return;
    }

    ShieldSourceChange change( this, "Load Activity/Shielding preset." );
    if( loadModelFromDb( model ) )
      m_stateNeedsSaving = true;
    else
      change.m_pre_state.reset();
  }//if( choice.dbId >= 0 )
#endif
}//void presetSelected()


void ShieldingSourceDisplay::startSavePreset()
{
#if( USE_USER_LIBRARY )
  SimpleDialog * const dialog = SimpleDialog::make( WString::tr("ssd-save-preset-title"), WString::tr("ssd-save-preset-msg") );
  WLineEdit *edit = dialog->contents()->addNew<WLineEdit>();
  edit->addStyleClass( "SsdPresetName" );
  edit->setInline( false );
  edit->setWidth( WLength( 100, WLength::Unit::Percentage ) );
  edit->setPlaceholderText( WString::tr("ssd-save-preset-placeholder") );

  // The name of the preset last loaded, as a starting point.
  const int index = m_presetSelect ? m_presetSelect->currentIndex() : -1;
  if( (index > 0) && (index < static_cast<int>( m_presetChoices.size() )) && !m_presetChoices[index].path.empty() )
  {
    string name = SpecUtils::filename( m_presetChoices[index].path );
    if( SpecUtils::iends_with( name, ".act.shield.xml" ) )
      name = name.substr( 0, name.size() - 15 );
    edit->setText( WString::fromUTF8( name ) );
  }
  edit->setFocus();

  WPushButton *save = dialog->addButton( WString::tr("Save"), WidgetUtils::ButtonRole::Affirm );
  dialog->addButton( WString::tr("Cancel"), WidgetUtils::ButtonRole::Dismiss );

  // The dialog can outlive this tool, so find the tool again when clicked.
  auto do_save = [edit](){
    InterSpec * const viewer = InterSpec::instance();
    ShieldingSourceDisplay * const display = viewer ? viewer->shieldingSourceFit( false ) : nullptr;
    const string name = SpecUtils::trim_copy( edit->text().toUTF8() );
    if( display && !name.empty() )
      display->savePreset( name, false );
  };
  save->clicked().connect( std::bind( do_save ) );
  edit->enterPressed().connect( std::bind( [save](){ save->clicked().emit( Wt::WMouseEvent() ); } ) );
#endif
}//void startSavePreset()


void ShieldingSourceDisplay::savePreset( const std::string &name, const bool overwrite )
{
#if( USE_USER_LIBRARY )
  try
  {
    const string dir = SpecUtils::append_path( InterSpec::writableDataDirectory(), "act_shield_setups" );
    const string filename = UserLibrary::sanitizeFileName( name, "preset" ) + ".act.shield.xml";
    const string path = SpecUtils::append_path( dir, filename );

    if( !overwrite && SpecUtils::is_file( path ) )
    {
      SimpleDialog * const dialog = SimpleDialog::make( WString::tr("ssd-save-preset-title"),
                        WString::tr("ssd-save-preset-replace").arg( WString::fromUTF8( Wt::Utils::htmlEncode( filename ) ) ) );
      WPushButton *replace = dialog->addButton( WString::tr("ssd-save-preset-replace-btn"), WidgetUtils::ButtonRole::Destructive );
      dialog->addButton( WString::tr("Cancel"), WidgetUtils::ButtonRole::Dismiss );
      replace->clicked().connect( std::bind( [name](){
        InterSpec * const viewer = InterSpec::instance();
        ShieldingSourceDisplay * const display = viewer ? viewer->shieldingSourceFit( false ) : nullptr;
        if( display )
          display->savePreset( name, true );
      } ) );
      return;
    }//if( a preset of that name exists )

    rapidxml::xml_document<char> doc;
    serialize( &doc );
    string xml;
    rapidxml::print( std::back_inserter( xml ), doc, 0 );

    if( SpecUtils::create_directory( dir ) == 0 )
      throw runtime_error( "Could not create the folder '" + dir + "'" );

    // Written to a temporary file, then renamed, so a failed write never leaves half a preset.
    const string tmp_path = path + ".partial";
    {
#ifdef _WIN32
      std::ofstream output( SpecUtils::convert_from_utf8_to_utf16( tmp_path ).c_str(), ios::out | ios::binary | ios::trunc );
#else
      std::ofstream output( tmp_path.c_str(), ios::out | ios::binary | ios::trunc );
#endif
      output << xml;
      if( !output )
        throw runtime_error( "Could not write '" + tmp_path + "'" );
    }
    SpecUtils::remove_file( path );
    if( !SpecUtils::rename_file( tmp_path, path ) )
    {
      SpecUtils::remove_file( tmp_path );
      throw runtime_error( "Could not write '" + path + "'" );
    }

    // Every tool listing presets re-reads (this one included, via the signal), then show the new one.
    UserLibrary::notifyChanged();
    if( m_specViewer )
      m_specViewer->userLibraryChanged().emit();
    else
      refreshPresets();
    for( size_t i = 0; i < m_presetChoices.size(); ++i )
    {
      if( SpecUtils::lexically_normalize_path( m_presetChoices[i].path ) == SpecUtils::lexically_normalize_path( path ) )
        m_presetSelect->setCurrentIndex( static_cast<int>( i ) );
    }

    passMessage( WString::tr("ssd-save-preset-done").arg( WString::fromUTF8( Wt::Utils::htmlEncode( name ) ) ),
                 WarningWidget::WarningMsgInfo );
  }catch( std::exception &e )
  {
    passMessage( WString::tr("ssd-save-preset-error").arg( WString::fromUTF8( Wt::Utils::htmlEncode( string( e.what() ) ) ) ),
                 WarningWidget::WarningMsgHigh );
  }
#endif
}//void savePreset(...)


void ShieldingSourceDisplay::modelUploadError( const ::int64_t size_tried )
{
  stringstream msg;
  const int max_size = static_cast<int>( wApp->maximumRequestSize() );
  msg << "Error uploading Source Shielding Fit Model.  Tried to upload "
      << size_tried << " (max size " << max_size << ")";
  passMessage( msg.str(), WarningWidget::WarningMsgHigh );
  
  closeModelUploadWindow();
}//void modelUploadError( const ::int64_t size_tried );


void ShieldingSourceDisplay::startModelUpload()
{
  if( m_modelUploadWindow )
    return;
  
  m_modelUploadWindow = AuxWindow::make( WString::tr("ssd-import-model-window-title"),
                      (AuxWindowProperties::IsModal | AuxWindowProperties::TabletNotFullScreen) );
  
  WContainerWidget *contents = m_modelUploadWindow->contents();
  WFileUpload *upload = contents->addNew<WFileUpload>();
  upload->setInline( false );
  
  upload->uploaded().connect( this, [this, upload](){ finishModelUpload( upload ); } );
  upload->fileTooLarge().connect( this, [this]( ::int64_t size ){ modelUploadError( size ); } );
  upload->changed().connect( upload, &WFileUpload::upload );
  
  
  WPushButton *button = m_modelUploadWindow->addCloseButtonToFooter( WString::tr("Cancel") );
  button->clicked().connect( m_modelUploadWindow.get(), &AuxWindow::hide );
  
  m_modelUploadWindow->centerWindow();
  m_modelUploadWindow->disableCollapse();
  
  m_modelUploadWindow->rejectWhenEscapePressed();
  m_modelUploadWindow->finished().connect( this, &ShieldingSourceDisplay::closeModelUploadWindow );

  m_modelUploadWindow->show();
  
  UndoRedoManager *undoRedo = UndoRedoManager::instance();
  if( undoRedo && undoRedo->canAddUndoRedoNow() )
  {
    auto undo = [](){
      ShieldingSourceDisplay *display = InterSpec::instance()->shieldingSourceFit();
      if( display )
        display->closeModelUploadWindow();
    };
    
    auto redo = [](){
      ShieldingSourceDisplay *display = InterSpec::instance()->shieldingSourceFit();
      if( display )
        display->startModelUpload();
    };
    
    undoRedo->addUndoRedoStep( undo, redo, "Open model upload window." );
  }//if( can insert undo/redo step )
}//void startModelUpload()


#if( USE_DB_TO_STORE_SPECTRA )
typedef Dbo::QueryModel< Dbo::ptr<ShieldingSourceModel> > QueryModel_t;

void updateDescription( WSelectionBox *select,
                        WSelectionBox *other_select,
                        WTextArea *summary,
                        WPushButton *button,
                        InterSpec *specViewer )
{
  button->disable();
  summary->setValueText( "" );
  if( other_select )
    other_select->clearSelection();
  
  const int row = select->currentIndex();
  if( row < 0 )
    return;
  
  QueryModel_t *querymodel = dynamic_cast<QueryModel_t *>( select->model().get() );
  if( !querymodel )
    throw runtime_error( "updateDescription(...): invalid input" );
  
  Dbo::ptr<ShieldingSourceModel> shieldmodel = querymodel->resultRow( row );
  if( !shieldmodel )
  {
    cerr << "updateDescription(): Unable to load selected model - sorry :(\n";
    return;
  }//if( !shieldmodel )
  
  WString descrip = shieldmodel->description;
  
  //XXX - I dont understand why the date isnt always valid, unless there is a
  //  bug in Wt with serializing dates to the database somehow.
  if( shieldmodel->creationTime.isValid() )
  {
    descrip += (WString("\nCreated ")
               + shieldmodel->creationTime.toString(DATE_TIME_FORMAT_STR));
    if( abs(shieldmodel->creationTime.secsTo( shieldmodel->serializeTime )) > 30 )
      descrip += (WString(", Saved ")
                 + shieldmodel->serializeTime.toString(DATE_TIME_FORMAT_STR));
  }//if( shieldmodel->creationTime.isValid() )
  
  
  {//begin interact with database
    std::shared_ptr<DataBaseUtils::DbSession> sql = specViewer->sql();
    DataBaseUtils::DbTransaction transaction( *sql );
    const Dbo::collection<Dbo::ptr<UserFileInDb> > &files
                                                  = shieldmodel->filesUsedWith;
    if( files.size() )
    {
      descrip += "\nSaved while working with spectra:";
      for( Dbo::collection<Dbo::ptr<UserFileInDb> >::const_iterator iter = files.begin();
           iter != files.end(); ++iter )
      {
        descrip += "\n    " + (*iter)->filename;
//                + " (" + (*iter)->serializeTime.toString(DATE_TIME_FORMAT_STR)
//                + ")";
      }//for( loop over files )
    }//if( files.size() )
    transaction.commit();
  }//end interact with database
  
  summary->setValueText( descrip );
  
  button->enable();
}//updateDescription(...)


void ShieldingSourceDisplay::removeModelFromDb( WSelectionBox *selec1,
                                                WSelectionBox *selec2 )
{
  WSelectionBox *selec = selec1;
  int row = selec ? selec->currentIndex() : -1;
  if( row < 0 )
  {
    selec = selec2;
    row = selec ? selec->currentIndex() : -1;
  }

  if( !selec || row < 0 )
    return;

  QueryModel_t *querymodel = dynamic_cast<QueryModel_t *>( selec->model().get() );
  if( !querymodel )
    throw runtime_error( "removeModelFromDb(...): invalid input" );
  
  Dbo::ptr<ShieldingSourceModel> shieldmodel = querymodel->resultRow( row );
  if( !shieldmodel || !shieldmodel.session() )
  {
    cerr << "Error removeModelFromDb: shieldmodel=" << shieldmodel << " and "
         << " session " << shieldmodel.session() << endl;
    return;
  }

  try
  {
    std::shared_ptr<DataBaseUtils::DbSession> sql = m_specViewer->sql();
    DataBaseUtils::DbTransaction transaction( *sql );
    shieldmodel.remove();
    transaction.commit();
    if( shieldmodel == m_modelInDb )
      setModelInDb( {} );  //so saving the setup again stores a new entry
    querymodel->reload();
  }catch( std::exception & )
  {
    DataBaseUtils::forgetChanges( shieldmodel );
    passMessage( WString::tr("ssd-err-saving-to-db"), WarningWidget::WarningMsgHigh );
  }
  
  
  if( selec1 )
    querymodel = dynamic_cast<QueryModel_t *>( selec1->model().get() );
  if( querymodel )
    querymodel->reload();
  if( selec2 )
    querymodel = dynamic_cast<QueryModel_t *>( selec2->model().get() );
  if( querymodel )
    querymodel->reload();
}//void ShieldingSourceDisplay::removeModelFromDb( WSelectionBox *selec )

bool ShieldingSourceDisplay::loadModelFromDb( Dbo::ptr<ShieldingSourceModel> shieldmodel )
{
  if( !shieldmodel )
    return false;
  
  const Dbo::ptr<ShieldingSourceModel> original_entry = m_modelInDb;
  rapidxml::xml_document<char> original_doc;
  try
  {
    serialize( &original_doc, false );  //only to restore the model, if loading fails
    rapidxml::xml_document<char> new_doc;
    const int flags = rapidxml::parse_normalize_whitespace
                      | rapidxml::parse_trim_whitespace;
    string data = shieldmodel->xmlData;
    if( data.size() )
      new_doc.parse<flags>( &(data[0]) );
    
    deSerialize( new_doc.first_node(), DeserializeOptions::UpdatePeaksUseForFittingFromState );
    if( shieldmodel == original_entry )
      setModelInDb( original_entry );  //still the same setup, only as it was stored
  }catch( std::exception &e )
  {
    passMessage( WString::tr("ssd-err-opening-db-model").arg(e.what()), 
                WarningWidget::WarningMsgHigh );
    
    try
    {
      deSerialize( original_doc.first_node(), DeserializeOptions::UpdatePeaksUseForFittingFromState );
      setModelInDb( original_entry );
    }catch( std::exception & )
    {
      passMessage( "Even worse, there was an error trying to recover",
                  WarningWidget::WarningMsgHigh );
    }//try / catch
    
    return false;
  }//try / catch
  
  return true;
}//void loadModelFromDb( Wt::Dbo::ptr<ShieldingSourceModel> entry )

void ShieldingSourceDisplay::finishLoadModelFromDatabase( WSelectionBox *first_selct,
                                                          WSelectionBox *other_select )
{
  ShieldSourceChange change( this, "Load model from database." );
  
  WSelectionBox *selec = first_selct;
  int row = selec ? selec->currentIndex() : -1;
  if( row < 0 )
  {
    selec = other_select;
    row = selec ? selec->currentIndex() : -1;
  }//if( row < 0 )
  
  if( !selec )
    throw runtime_error( "finishLoadModelFromDatabase(...): invalid slection box" );
  
  QueryModel_t *querymodel = dynamic_cast<QueryModel_t *>( selec->model().get() );

  if( row < 0 )
    return;
  if( !querymodel )
    throw runtime_error( "finishLoadModelFromDatabase(...): invalid input" );
    
  Dbo::ptr<ShieldingSourceModel> shieldmodel = querymodel->resultRow( row );
  if( !shieldmodel )
  {
    passMessage( WString::tr("ssd-err-loading-model"), WarningWidget::WarningMsgHigh );
    return;
  }//if( !shieldmodel )
  
  if( !loadModelFromDb( shieldmodel ) )
    change.m_pre_state.reset(); //keep ShieldSourceChange from inserting undo/redo step
  
  closeBrowseDatabaseModelsWindow();
}//void finishLoadModelFromDatabase()


void ShieldingSourceDisplay::closeBrowseDatabaseModelsWindow()
{
  AuxWindow::deleteAuxWindow( m_modelDbBrowseWindow.get() );
  m_modelDbBrowseWindow = nullptr;
}//void closeBrowseDatabaseModelsWindow();


void ShieldingSourceDisplay::startBrowseDatabaseModels()
{
  if( !m_specViewer || !m_specViewer->user() )
    throw runtime_error( "startBrowseDatabaseModels(): invalid user" );
  
  if( m_modelDbBrowseWindow )
    return;
  
  WTextArea *summary = NULL;
  WPushButton *accept = NULL, *cancel = NULL, *del = NULL;
  m_modelDbBrowseWindow = AuxWindow::make( WString::tr("ssd-prev-saved-window-title"),
              (AuxWindowProperties::IsModal | AuxWindowProperties::TabletNotFullScreen) );
  m_modelDbBrowseWindow->finished().connect( this, &ShieldingSourceDisplay::closeBrowseDatabaseModelsWindow );
  
  try
  {
    WContainerWidget *contents = m_modelDbBrowseWindow->contents();
    summary = new WTextArea();
//    summary->setColumns( 30 );
    summary->setWidth( 316 );
    summary->setHeight( 50 );
    summary->disable();
    accept = new WPushButton( WString::tr("Load") );
    accept->disable();

    cancel = new WPushButton( WString::tr("Cancel") );
    cancel->clicked().connect( m_modelDbBrowseWindow.get(), &AuxWindow::hide );

    del = new WPushButton( WString::tr("Delete") );
    del->setIcon( "InterSpec_resources/images/minus_min_white.png" );
    del->disable();

    Dbo::ptr<UserFileInDb> dbmeas;
    try
    {
      dbmeas = m_specViewer->measurementFromDb( SpecUtils::SpectrumType::Foreground, false );
    }catch( std::exception & )
    {
    }
    
    size_t nfileprev[2];
    WSelectionBox *selections[2] = { (WSelectionBox *)0, (WSelectionBox *)0 };
    
    {//begin codeblock for database interaction
      std::shared_ptr<DataBaseUtils::DbSession> sql = m_specViewer->sql();
      DataBaseUtils::DbTransaction transaction( *sql );
      nfileprev[0] = dbmeas ? dbmeas->modelsUsedWith.size() : 0;
      nfileprev[1] = m_specViewer->user()->shieldSrcModels().size();
      transaction.commit();
    }//end codeblock for database interaction
    
    
    for( size_t i = 0; i < 2; ++i )
    {
      if( !nfileprev[i] )
        continue;
      
      WSelectionBox *selection = new WSelectionBox();
      selections[i] = selection;
      auto model = std::make_shared<QueryModel_t>();
      if( i == 0 )
        model->setQuery( dbmeas->modelsUsedWith.find() );
      else
        model->setQuery( m_specViewer->user()->shieldSrcModels().find() );
      model->addColumn( "Name" );
      selection->setModel( model );
      selection->setModelColumn( 0 );
      selection->setHeight( 100 );
      selection->setWidth( 320 );
      selection->setMaximumSize( 320, 100 );
      selection->setSelectionMode( SelectionMode::Single );
      
      const char *msg_key = ((i==0) ? "ssd-models-prev-for-fore"
                                : "ssd-models-prev-saved");
      WText *title = contents->addNew<WText>( WString::tr(msg_key) );
      title->setAttributeValue( "style", "font-weight:bold;" );
      title->setMargin( (i?8:12), Wt::Side::Top );
      title->setInline( false );
      selection->setInline( false );
      selection->setMargin( 3, Wt::Side::Top );
      selection->setMargin( 9, Wt::Side::Left );
      contents->addWidget( std::unique_ptr<WWidget>(selection) );
    }//for( size_t i = 0; i < 2; ++i )
  
    if( selections[0] )
    {
      selections[0]->activated().connect( this, [sel0=selections[0], sel1=selections[1], summary, accept, specViewer=m_specViewer]( int ){
        updateDescription( sel0, sel1, summary, accept, specViewer );
      } );
      selections[0]->doubleClicked().connect( this, [this, sel0=selections[0], sel1=selections[1]]( Wt::WMouseEvent ){
        finishLoadModelFromDatabase( sel0, sel1 );
      } );
      accept->clicked().connect( this, [this, sel0=selections[0], sel1=selections[1]](){
        finishLoadModelFromDatabase( sel0, sel1 );
      } );
    }//if( selections[0] )

    if( selections[1] )
    {
      selections[1]->activated().connect( this, [sel1=selections[1], sel0=selections[0], summary, accept, specViewer=m_specViewer]( int ){
        updateDescription( sel1, sel0, summary, accept, specViewer );
      } );
      selections[1]->doubleClicked().connect( this, [this, sel1=selections[1], sel0=selections[0]]( Wt::WMouseEvent ){
        finishLoadModelFromDatabase( sel1, sel0 );
      } );
      accept->clicked().connect( this, [this, sel1=selections[1], sel0=selections[0]](){
        finishLoadModelFromDatabase( sel1, sel0 );
      } );
    }//if( selections[1] )

    del->clicked().connect( this, [this, sel0=selections[0], sel1=selections[1]](){
      removeModelFromDb( sel0, sel1 );
    } );
    
    if( nfileprev[0] || nfileprev[1] )
    {
      WText *title = new WText( WString::tr("ssd-model-desc") );
      title->setAttributeValue( "style", "font-weight:bold;margin-top:12px;" );

      WCheckBox *cb = new WCheckBox( WString::tr("ssd-cb-allow-del") );

      m_modelDbBrowseWindow->footer()->addWidget( std::unique_ptr<WWidget>(cb) );

      if( !m_specViewer->isMobile() )
      {
        cb->setFloatSide( Wt::Side::Left );
        del->setFloatSide( Wt::Side::Left );
      }

      m_modelDbBrowseWindow->footer()->addWidget( std::unique_ptr<WWidget>(del) );

      cb->checked().connect( del, &WPushButton::enable );
      cb->unChecked().connect( del, &WPushButton::disable );
      m_modelDbBrowseWindow->footer()->addWidget( std::unique_ptr<WWidget>(cancel) );

      m_modelDbBrowseWindow->footer()->addWidget( std::unique_ptr<WWidget>(accept) );

      title->setInline( false );
      summary->setInline( false );
      summary->setMargin( 3, Wt::Side::Top );
      summary->setMargin( 9, Wt::Side::Left );

      contents->addWidget( std::unique_ptr<WWidget>(title) );
      contents->addWidget( std::unique_ptr<WWidget>(summary) );
    }else
    {
      WText *info = new WText( WString::tr("ssd-no-model-in-db") );
      info->setInline( false );
      contents->addWidget( std::unique_ptr<WWidget>(info) );
      contents->addWidget( std::unique_ptr<WWidget>(cancel) );

      if( accept )
      {
        delete accept;
        accept = NULL;
      }//if( accept )
      if( summary )
      {
        delete summary;
        summary = NULL;
      }
      if( del )  // not shown when there are no models to delete; would otherwise leak (unparented)
      {
        delete del;
        del = NULL;
      }
    }//if( nfileprev[0] || nfileprev[1] )
    
    m_modelDbBrowseWindow->rejectWhenEscapePressed();
    
    m_modelDbBrowseWindow->setWidth( 350 );
    m_modelDbBrowseWindow->disableCollapse();
    m_modelDbBrowseWindow->centerWindow();
    m_modelDbBrowseWindow->show();
    
    UndoRedoManager *undoRedo = UndoRedoManager::instance();
    if( undoRedo && undoRedo->canAddUndoRedoNow() )
    {
      auto undo = [](){
        ShieldingSourceDisplay *display = InterSpec::instance()->shieldingSourceFit();
        if( display )
          display->closeBrowseDatabaseModelsWindow();
      };
      
      auto redo = [](){
        ShieldingSourceDisplay *display = InterSpec::instance()->shieldingSourceFit();
        if( display )
          display->startBrowseDatabaseModels();
      };
      
      undoRedo->addUndoRedoStep( undo, redo, "Show Activity/Shielding fit model browser." );
    }//if( undoRedo && undoRedo->canAddUndoRedoNow() )
  }catch( std::exception &e )
  {
    // Wt4: any of these buttons already added to the window's footer/contents are owned by it,
    //  and deleteAuxWindow() below destroys them.  Only delete the ones still orphaned (no parent
    //  yet, e.g. if we threw before adding them); deleting a parented one would double-free.
    if( accept && !accept->parent() )
      delete accept;
    if( cancel && !cancel->parent() )
      delete cancel;
    if( summary && !summary->parent() )
      delete summary;
    if( del && !del->parent() )
      delete del;

    AuxWindow::deleteAuxWindow( m_modelDbBrowseWindow.get() );
    m_modelDbBrowseWindow = nullptr;

    passMessage( WString::tr("ssd-err-creating-db-browser"), WarningWidget::WarningMsgHigh );
    cerr << "\n\nShieldingSourceDisplay::startBrowseDatabaseModels() caught: "
         << e.what() << endl << endl;
  }//try / catch
}//void ShieldingSourceDisplay::startBrowseDatabaseModels()


Wt::Dbo::ptr<ShieldingSourceModel> ShieldingSourceDisplay::modelInDb()
{
  saveModelIfAlreadyInDatabase();
  if( m_modelInDb )
    return m_modelInDb;
  
  finishSaveModelToDatabase( defaultModelName(), defaultModelDescription() );
  
  return m_modelInDb;
}//Wt::Dbo::ptr<ShieldingSourceModel> modelInDb()
#endif //#if( USE_DB_TO_STORE_SPECTRA )

std::string ShieldingSourceDisplay::defaultModelName() const
{
  std::shared_ptr<const SpecMeas> meas = m_specViewer->measurment( SpecUtils::SpectrumType::Foreground );
  string name;
  if( meas && !meas->filename().empty() )
  {
    name = "1D model for " + meas->filename() + " ";
    name +=  WDateTime::currentDateTime().toString( "yyyyMMdd" ).toUTF8();
    if( name.length() > 255 )
      name = name.substr( 0, 255 );
  }//if( meas && !meas->filename().empty() )
  return name;
}//defaultModelName()


std::string ShieldingSourceDisplay::defaultModelDescription() const
{
  string descrip;
  for( int row = 0; row < m_sourceModel->rowCount(); ++row )
  {
    const SandiaDecay::Nuclide *nuc = m_sourceModel->nuclide( row );
    if( nuc )
    {
      if( row )
        descrip += ", ";
      descrip += nuc->symbol;
    }//if( nuc )
  }//for( int row = 0; row < m_sourceModel->rowCount(); ++row )
  
  descrip += "; shielded by ";
  
  int nshield = 0;
  for( WWidget *w : m_shieldingSelects->children() )
  {
    ShieldingSelect *select = dynamic_cast<ShieldingSelect *>( w );
    if( select && select->material() )
    {
      if( nshield )
        descrip += " and ";
      descrip += "'" + select->material()->name + "'";
      ++nshield;
    }//if( select )
  }//for( WWidget *w : m_shieldingSelects->children() )
  
  if( descrip.size() > 511 )
    descrip = descrip.substr( 0, 511 );
  
  return descrip;
}//std::string ShieldingSourceDisplay::defaultModelDescription() 

#if( USE_DB_TO_STORE_SPECTRA )
void ShieldingSourceDisplay::closeSaveModelToDatabaseWindow()
{
  AuxWindow::deleteAuxWindow( m_modelDbSaveWindow.get() );
  m_modelDbSaveWindow = nullptr;
}//void closeSaveModelToDatabaseWindow()


void ShieldingSourceDisplay::startSaveModelToDatabase( bool prompt )
{
  if( m_modelInDb && !prompt )
  {
    // It is stored with the name it already has, so there is no window for it
    if( finishSaveModelToDatabase( "", "" ) )
    {
      passMessage( WString::tr("ssd-saved-to-db").arg( Wt::Utils::htmlEncode( m_modelInDb->name ) ), WarningWidget::WarningMsgInfo );
    }else
    {
      passMessage( WString::tr("ssd-err-saving-to-db"), WarningWidget::WarningMsgHigh );
    }
    return;
  }//if( m_modelInDb && !prompt )
  
  if( m_modelDbSaveWindow )
    return;
  
  WString name, description;
  if( m_modelInDb )
  {
    try
    {
      // After a failed save, the entry is read from the database again here, which must be in a transaction
      std::shared_ptr<DataBaseUtils::DbSession> sql = m_specViewer->sql();
      DataBaseUtils::DbTransaction transaction( *sql );
      name = m_modelInDb->name;
      description = m_modelInDb->description;
      transaction.commit();
    }catch( std::exception &e )
    {
      passMessage( WString::tr("ssd-err-opening-db-model").arg(e.what()), WarningWidget::WarningMsgHigh );
      return;
    }//try / catch
  }//if( m_modelInDb )
  
  m_modelDbSaveWindow = AuxWindow::make( WString::tr("ssd-save-model-to-db-window-title"),
                  (AuxWindowProperties::IsModal
                   | AuxWindowProperties::TabletNotFullScreen
                   | AuxWindowProperties::DisableCollapse) );
  WContainerWidget *contents = m_modelDbSaveWindow->contents();
  m_modelDbSaveWindow->centerWindow();
  
  m_modelDbSaveWindow->rejectWhenEscapePressed();
  m_modelDbSaveWindow->finished().connect( this, &ShieldingSourceDisplay::closeSaveModelToDatabaseWindow );
  m_modelDbSaveWindow->show();
 
  WLabel *label = contents->addNew<WLabel>( WString::tr("ssd-save-to-db-name") );
  label->setInline( false );

  WLineEdit *nameEdit = contents->addNew<WLineEdit>();
  nameEdit->setInline( false );
  nameEdit->setValueText( name );

  if( nameEdit->valueText().empty() )
    nameEdit->setValueText( defaultModelName() );

  label = contents->addNew<WLabel>( WString::tr("ssd-save-to-db-desc") );
  label->setInline( false );

  WLineEdit *descEdit = contents->addNew<WLineEdit>();
  descEdit->setInline( false );
  descEdit->setValueText( description );
  
  if( descEdit->valueText().empty() )
    descEdit->setValueText( defaultModelDescription() );
  
  nameEdit->enterPressed().connect( descEdit, [descEdit](){ descEdit->setFocus( true ); } );
  
  descEdit->setTextSize( 32 );
  nameEdit->setTextSize( 32 );

 

  WPushButton *button = m_modelDbSaveWindow->footer()->addNew<WPushButton>( WString::tr("Save") );
  WidgetUtils::applyButtonRole( button, WidgetUtils::ButtonRole::Affirm );
  button->setIcon( "InterSpec_resources/images/disk2.png" );
  
  button->clicked().connect( this, [this, nameEdit, descEdit](){ finishGuiSaveModelToDatabase( nameEdit, descEdit ); } );
  descEdit->enterPressed().connect( button, [button](){ button->setFocus( true ); } );
  
  
  UndoRedoManager *undoRedo = UndoRedoManager::instance();
  if( undoRedo && undoRedo->canAddUndoRedoNow() )
  {
    auto undo = [](){
      ShieldingSourceDisplay *shieldSourceFit = InterSpec::instance()->shieldingSourceFit();
      if( shieldSourceFit )
        shieldSourceFit->closeSaveModelToDatabaseWindow();
    };
    
    auto redo = [](){
      ShieldingSourceDisplay *shieldSourceFit = InterSpec::instance()->shieldingSourceFit();
      if( shieldSourceFit )
        shieldSourceFit->startSaveModelToDatabase( true );  //the setup may be stored by now, but this step only shows the dialog
    };
    
    undoRedo->addUndoRedoStep( undo, redo, "Show model save to database dialog." );
  }//if( undoRedo && undoRedo->canAddUndoRedoNow() )
  
}//void startSaveModelToDatabase()


void ShieldingSourceDisplay::finishGuiSaveModelToDatabase( WLineEdit *name_edit,
                                                        WLineEdit *desc_edit )
{
  if( !m_modelDbSaveWindow )
    return;
  
  if( name_edit && name_edit->valueText().empty() )
  {
    WText *txt = m_modelDbSaveWindow->contents()->addNew<WText>( WString::tr("ssd-must-enter-name") );
    txt->setInline( false );
    txt->addStyleClass( "ErrorTxt" );
    return;
  }//if( name_edit && name_edit->valueText().empty() )
  
  //Check that the name is unique
  //  I'm not sure if I want to actually enforce this, or at a minimum should
  //  give a way to overide this
//  if( !m_modelInDb )
//  {
//    DbTransaction transaction( viewer );
//    const size_t nexisting = m_specViewer->m_user->m_shieldSrcModels.find()
//                            .where( "Name = ?" ).bind( name_edit->valueText() )
//                            .resultList().size();
//    transaction.commit();
//    
//    if( nexisting )
//    {
//      vector<WWidget *> children = window->contents()->children();
//      WText *txt = children.size() ? dynamic_cast<WText *>(children.back()) : 0;
//      if( !txt )
//      {
//        txt = new WText( window->contents() );
//        txt->setInline( false );
//        txt->setAttributeValue( "style", "color:red;" );
//      }//if( !txt )
//      txt->setText( "You already have a model with this name" );
//      return;
//    }//if( nexisting )
//  }//if( check if a unique name )
  
  WString name, description;
  if( name_edit )
    name = name_edit->valueText();
  if( desc_edit )
    description = desc_edit->valueText();
  
  if( !finishSaveModelToDatabase( name, description ) )
  {
    passMessage( WString::tr("ssd-err-saving-to-db"), WarningWidget::WarningMsgHigh );
    return;  //keep what was entered, so the user can try again
  }
  
  closeSaveModelToDatabaseWindow();
}//finishGuiSaveModelToDatabase(...)


void ShieldingSourceDisplay::setModelInDb( const Dbo::ptr<ShieldingSourceModel> &entry )
{
  m_modelInDb = entry;
  if( m_saveAsNewModelInDb )
    m_saveAsNewModelInDb->setDisabled( !m_modelInDb );
}//void setModelInDb( const Dbo::ptr<ShieldingSourceModel> &entry )


bool ShieldingSourceDisplay::finishSaveModelToDatabase( const Wt::WString &name,
                                                       const Wt::WString &desc )
{
  ShieldingSourceModel *model = NULL;
  
  std::shared_ptr<DataBaseUtils::DbSession> sql = m_specViewer->sql();
  DataBaseUtils::DbTransaction transaction( *sql );

  try
  {
    if( !m_modelInDb )
    {
      model = new ShieldingSourceModel();
      model->user = m_specViewer->user();
      model->serializeTime = WDateTime::currentDateTime();
      m_modelInDb = sql->session()->add( std::unique_ptr<ShieldingSourceModel>(model) );
    }//if( m_modelInDb ) / else
    
    model = m_modelInDb.modify();
    model->serializeTime = WDateTime::currentDateTime();
    
    if( !name.empty() )
      model->name = name;
    if( !desc.empty() )
      model->description = desc;
    
    const string utfname = model->name.toUTF8();
    const string utfdesc = model->description.toUTF8();
    if( utfname.size() > 255 )
      model->name.fromUTF8( utfname.substr( 0, 255 ) );
    if( utfdesc.size() > 511 )
      model->description.fromUTF8( utfdesc.substr( 0, 511 ) );
    
    rapidxml::xml_document<char> doc;
    serialize( &doc );
    model->xmlData.clear();
    rapidxml::print(std::back_inserter(model->xmlData), doc, 0);

    Dbo::ptr<UserFileInDb> dbmeas;
    try
    {
      dbmeas = m_specViewer->measurementFromDb( SpecUtils::SpectrumType::Foreground, false );
    }catch( std::exception & )
    {
    }
    
    // Adding a link that is already stored would make the database refuse the whole save
    if( dbmeas && !model->filesUsedWith.count( dbmeas ) )
      model->filesUsedWith.insert( dbmeas );
    
    transaction.commit();
    if( m_saveAsNewModelInDb ) m_saveAsNewModelInDb->enable();
  }catch( std::exception &e )
  {
    transaction.rollback();
    DataBaseUtils::forgetChanges( m_modelInDb );
    
    // An entry that was stored before is kept, so trying again changes it, and does not add another one
    const bool was_stored = (m_modelInDb.id() != Dbo::dbo_traits<ShieldingSourceModel>::invalidId());
    const bool is_gone = !!dynamic_cast<const Dbo::ObjectNotFoundException *>( &e );
    if( !was_stored || is_gone )
    {
      m_modelInDb.reset();
      if( m_saveAsNewModelInDb ) m_saveAsNewModelInDb->disable();
    }
    return false;
  }//try / catch
  
  return true;
}//void finishSaveModelToDatabase( AxuWindow *window, Wt::WLineEdit *edit )


void ShieldingSourceDisplay::saveCloneModelToDatabase()
{
  if( !m_modelInDb )
    return;
  
  const Dbo::ptr<ShieldingSourceModel> original = m_modelInDb;
  std::shared_ptr<DataBaseUtils::DbSession> sql = m_specViewer->sql();
  DataBaseUtils::DbTransaction transaction( *sql );

  try
  {
    m_modelInDb.reread();
    ShieldingSourceModel *model = new ShieldingSourceModel();
    model->shallowEquals( *m_modelInDb );
    
    model->user = m_specViewer->user();
    model->serializeTime = WDateTime::currentDateTime();
    model->name = model->name + " Clone";
    
    const string utfname = model->name.toUTF8();
    if( utfname.size() > 255 )
      model->name.fromUTF8( utfname.substr(0,255) );
    
    m_modelInDb = sql->session()->add( std::unique_ptr<ShieldingSourceModel>(model) );

    Dbo::ptr<UserFileInDb> dbmeas;
    try
    {
      dbmeas = m_specViewer->measurementFromDb( SpecUtils::SpectrumType::Foreground, false );
    }catch( std::exception & )
    {
    }
    
    if( dbmeas )
      m_modelInDb.modify()->filesUsedWith.insert( dbmeas );
    transaction.commit();
  }catch( std::exception &e )
  {
    transaction.rollback();
    DataBaseUtils::forgetChanges( m_modelInDb );
    m_modelInDb = original;  //so the user can try again
    if( dynamic_cast<const Dbo::ObjectNotFoundException *>( &e ) )  //the original is gone
    {
      m_modelInDb.reset();
      if( m_saveAsNewModelInDb ) m_saveAsNewModelInDb->disable();
    }
    cerr << "\n\nException caught in ShieldingSourceDisplay::saveCloneModelToDatabase(): "
         << e.what() << endl;
    passMessage( WString::tr("ssd-err-saving-to-db"), WarningWidget::WarningMsgHigh );
    return;
  }//try / catch
  
  cerr << "\n\nFinishing in ShieldingSourceDisplay::saveCloneModelToDatabase()" << endl;
  startSaveModelToDatabase( true );
}//void saveCloneModelToDatabase()


void ShieldingSourceDisplay::saveModelIfAlreadyInDatabase()
{
  if( !m_modelInDb )
    return;
  
  std::shared_ptr<DataBaseUtils::DbSession> sql = m_specViewer->sql();
  DataBaseUtils::DbTransaction transaction( *sql );
  
  try
  {
//    m_modelInDb.reread();
    m_modelInDb.modify()->serializeTime = WDateTime::currentDateTime();
    rapidxml::xml_document<char> doc;
    serialize( &doc );
    m_modelInDb.modify()->xmlData.clear();
    rapidxml::print(std::back_inserter(m_modelInDb.modify()->xmlData), doc, 0);
    transaction.commit();
    cerr << "\n\nFinishing in ShieldingSourceDisplay::saveModelIfAlreadyInDatabase()" << endl;
  }catch( std::exception &e )
  {
    cerr << "\n\nException caught in ShieldingSourceDisplay::saveModelIfAlreadyInDatabase(): "
    << e.what() << endl;
    transaction.rollback();
  }//try / catch
}//void saveModelIfAlreadyInDatabase()
#endif //#if( USE_DB_TO_STORE_SPECTRA )



void ShieldingSourceDisplay::deSerializePeaksToUse( const std::vector<ShieldingSourceDisplayState::Peak> &peaks )
{
  for( const ShieldingSourceDisplayState::Peak &state_peak : peaks )
  {
    if( !state_peak.use )
      continue;
    
    auto find_peak = [&]( const bool require_symbol, double &nearestE, WModelIndex &nearest_index,
                          PeakModel::PeakShrdPtr &nearest_peak )->bool
    {
      nearestE = std::numeric_limits<double>::max();
      nearest_peak.reset();
      for( int peakn = 0; peakn < m_peakModel->rowCount(); ++peakn )
      {
        WModelIndex index = m_peakModel->index( peakn, PeakModel::kUseForShieldingSourceFit );
        PeakModel::PeakShrdPtr peak = m_peakModel->peak( index );
        const SandiaDecay::Nuclide *nuclide = peak->parentNuclide();
        
        if( !nuclide )
          continue;
        
        if( require_symbol
           && !state_peak.nuclideSymbol.empty()
           && !SpecUtils::iequals_ascii( state_peak.nuclideSymbol, nuclide->symbol ) )
          continue;
        
        try
        {
          const float gamenergy = peak->gammaParticleEnergy();
          const double dE = fabs( gamenergy - state_peak.energy );
          if( dE < nearestE )
          {
            nearestE = dE;
            nearest_peak = peak;
            nearest_index = index;
          }
        }catch( std::exception & )
        {
        }
      }
      return static_cast<bool>(nearest_peak);
    };
    
    double nearestE = std::numeric_limits<double>::max();
    WModelIndex nearest_index;
    PeakModel::PeakShrdPtr nearest_peak;
    
    bool found = find_peak( true, nearestE, nearest_index, nearest_peak );
    if( !found )
      found = find_peak( false, nearestE, nearest_index, nearest_peak );
    
    if( found && (nearestE < 0.1) )
      m_peakModel->setData( nearest_index, true );
  }
}//void deSerializePeaksToUse(...)


void ShieldingSourceDisplay::deSerializeSourcesToFitFor( const std::vector<ShieldingSourceFitCalc::SourceFitDef> &sources )
{
  std::vector<ShieldingSourceFitCalc::SourceFitDef> &model_isos = m_sourceModel->m_nuclides;
  std::vector<bool> model_row_modded( model_isos.size(), false );

  // The state may be from when there were peaks of other nuclides
  std::vector<ShieldingSourceFitCalc::SourceFitDef> sources_with_peaks;
  for( const ShieldingSourceFitCalc::SourceFitDef &src : sources )
  {
    if( m_sourceModel->row( src.nuclide ) >= 0 )
      sources_with_peaks.push_back( src );
  }
  ShieldingSourceFitCalc::reassign_age_definers( sources_with_peaks, sources );

  for( const ShieldingSourceFitCalc::SourceFitDef &row : sources_with_peaks )
  {
    for( size_t i = 0; i < model_isos.size(); ++i )
    {
      ShieldingSourceFitCalc::SourceFitDef &cand = model_isos[i];
      if( model_row_modded[i] || (cand.nuclide != row.nuclide) )
        continue;
      cand = row;
      model_row_modded[i] = true;
      break;
    }
  }

  // And there may now be peaks of nuclides that are not in the state.  If isotopes should have the same age, these get the age
  //  of the ones in the state, the same as if their peaks were added after opening it (see `insertPeak(...)`).
  for( size_t i = 0; m_sourceModel->m_sameAgeForIsotopes && (i < model_isos.size()); ++i )
  {
    ShieldingSourceFitCalc::SourceFitDef &added = model_isos[i];
    if( model_row_modded[i] || !m_sourceModel->ageIsSettable(added) )
      continue;

    for( size_t j = 0; j < model_isos.size(); ++j )
    {
      const ShieldingSourceFitCalc::SourceFitDef &iso = model_isos[j];
      if( model_row_modded[j] && m_sourceModel->ageIsSettable(iso)
         && (iso.nuclide->atomicNumber == added.nuclide->atomicNumber)
         && (ShieldingSourceFitCalc::age_definer(iso) == iso.nuclide) )
        added.ageDefiningNuc = iso.nuclide;
    }
  }//for( loop over nuclides that may not be in the state )

  if( m_sourceModel->rowCount() )
  {
    WModelIndex topLeft = m_sourceModel->index( 0, 0 );
    WModelIndex bottomRight = m_sourceModel->index( m_sourceModel->rowCount()-1,
                                              m_sourceModel->columnCount()- 1 );
    m_sourceModel->dataChanged().emit( topLeft, bottomRight );
  }
}//void deSerializeSourcesToFitFor(...)


void ShieldingSourceDisplay::restoreSourceValues( const std::vector<ShieldingSourceFitCalc::SourceFitDef> &sources )
{
  for( ShieldingSourceFitCalc::SourceFitDef &current : m_sourceModel->m_nuclides )
  {
    for( ShieldingSourceFitCalc::SourceFitDef src : sources )
    {
      // If the types differ, the state was not consistent, and what the shieldings say is used
      if( (src.nuclide != current.nuclide) || (src.sourceType != current.sourceType) )
        continue;
      
      if( src.sourceType == ShieldingSourceFitCalc::ModelSourceType::Trace )
      {
        // The layer defines the activity of a trace source.  If it is given there per volume, mass, or area, then the total can
        //  be a little different than what was saved, as the dimensions are saved rounded.
        src.fitActivity = current.fitActivity;
        if( fabs(src.activity - current.activity) > 1.0E-5*std::max(src.activity, current.activity) )
        {
          if( src.activityUncertainty && (src.activity > 0.0) )
            src.activityUncertainty = (*src.activityUncertainty) * current.activity / src.activity;
          src.activity = current.activity;
        }
      }//if( a trace source )
      
      current = src;
    }//for( ShieldingSourceFitCalc::SourceFitDef src : sources )
  }//for( ShieldingSourceFitCalc::SourceFitDef &current : m_sourceModel->m_nuclides )
  
  if( m_sourceModel->rowCount() )
    m_sourceModel->dataChanged().emit( m_sourceModel->index( 0, 0 ),
                                       m_sourceModel->index( m_sourceModel->rowCount()-1, m_sourceModel->columnCount()-1 ) );
}//void restoreSourceValues(...)


void ShieldingSourceDisplay::deSerializeShieldings( const std::vector<ShieldingSourceFitCalc::ShieldingInfo> &shieldings )
{
  const shared_ptr<const DetectorPeakResponse> det = m_detectorDisplay->detector();
  const bool is_fixed_geom = det && det->isFixedGeometry();

  for( const auto &info : shieldings )
  {
    ShieldingSelect *select = addShielding( nullptr, false );
    if( !select )
      continue;
    
    if( is_fixed_geom )
    {
      // A fixed-geometry DRF can't have trace (volumetric) or self-attenuating sources,
      //  and is always spherical.  Strip them before building widgets so we don't trigger
      //  the trace-source signal chain (which asserts !m_fixedGeometry).  Mirrors
      //  ShieldingSelect::deSerialize( node, is_fixed_geom_det ).
      ShieldingSourceFitCalc::ShieldingInfo fixedInfo = info;
      fixedInfo.m_nuclideFractions_.clear();
      fixedInfo.m_traceSources.clear();
      fixedInfo.m_geometry = GammaInteractionCalc::GeometryType::Spherical;
      select->fromShieldingInfo( fixedInfo );
    }else
    {
      select->fromShieldingInfo( info );

      for( const pair<const SandiaDecay::Element * const,double> &el_sum : info.m_scaledFractionSums )
        passMessage( WString::tr("ssd-warn-fractions-scaled").arg( el_sum.first->symbol )
                       .arg( Wt::Utils::htmlEncode(info.m_material->name) ).arg( SpecUtils::printCompact(100.0*el_sum.second, 4) ),
                     WarningWidget::WarningMsgMedium );
    }

    select->handleUserChangeForUndoRedoWorker( false );

#if( PERFORM_DEVELOPER_CHECKS )
    for( const SandiaDecay::Nuclide *nuc : select->traceSourceNuclides() )
    {
      const int nucIndex = m_sourceModel->nuclideIndex(nuc);
      const bool guiFit = select->fitTraceSourceActivity(nuc);
      const bool modelFit = m_sourceModel->fitActivity( nucIndex );
      assert( guiFit == modelFit );

      const double modelActivity = m_sourceModel->activity(nucIndex);
      const double guiActivity = select->traceSourceTotalActivity(nuc);
      assert( fabs(modelActivity - guiActivity) <= 0.0001*std::max(modelActivity, guiActivity) );  //both may be zero
    }
#endif
  }
}//void deSerializeShieldings(...)


void ShieldingSourceDisplay::reset( const bool set_use_peaks_false )
{
  m_prevDistStr = "100 cm";
  m_distanceEdit->setValueText( m_prevDistStr );
  m_prevOffset1Str = m_prevOffset2Str = "0 cm";
  m_useOffsetCheck->setChecked( false );
  m_offsetEdit1->setValueText( WString::fromUTF8(m_prevOffset1Str) );
  m_offsetEdit2->setValueText( WString::fromUTF8(m_prevOffset2Str) );
  // Offset row visibility is refreshed by the handleDetectorChanged() call at the end of reset().
  const vector<WWidget *> shieldings = m_shieldingSelects->children();
  for( WWidget *child : shieldings )
  {
    // Wt4: m_shieldingSelects owns each child via a unique_ptr - `delete` would double-free.
    if( dynamic_cast<ShieldingSelect *>( child ) )
      m_shieldingSelects->removeWidget( child );
  }//for( WWebWidget *child : shieldings )
  
  m_embeddedSetupXml.clear();

  if( set_use_peaks_false )
    m_peakModel->setAllPeaksUseForShieldingSourceFit( false );
  
  //We shouldnt actually need the next line
//  m_sourceModel->repopulateIsotopes();
  handleDetectorChanged( m_detectorDisplay->detector() );
}//void reset()


void ShieldingSourceDisplay::newForegroundSet()
{
  m_skipBackgroundPeakCheck = false;
}//void newForegroundSet()


bool ShieldingSourceDisplay::stateNeedsSaving() const
{
  return m_stateNeedsSaving;
}//bool stateNeedsSaving() const


void ShieldingSourceDisplay::markStateSaved()
{
  m_stateNeedsSaving = false;
}//void markStateSaved()


void ShieldingSourceDisplay::deSerialize( const rapidxml::xml_node<char> *base_node,
                                         const Wt::WFlags<ShieldingSourceDisplay::DeserializeOptions> &flags )
{
  UndoRedoManager::BlockUndoRedoInserts undo_blocker;
  
  if( !base_node )
    throw runtime_error( "No ShieldingSourceFit node" );
  
  if( !rapidxml::internal::compare( base_node->name(), base_node->name_size(), "ShieldingSourceFit", 18, true) )
    throw runtime_error( "ShieldingSourceDisplay::deSerialize: invalid node name passed in: '"
                        + std::string(base_node->name(),base_node->name()+base_node->name_size()) + "'" );
  
  
  ShieldingSourceDisplayState state;
  state.deSerialize( base_node );
  
  deSerialize( state, flags );
  
#if( USE_DB_TO_STORE_SPECTRA )
  // This is another setup now, so saving it, or closing this tool, must not change the database entry of the previous one
  setModelInDb( {} );
#endif
}//void deSerialize( const rapidxml::xml_node<char> *base_node )


void ShieldingSourceDisplay::deSerialize( const ShieldingSourceDisplayState &state,
                                         const Wt::WFlags<ShieldingSourceDisplay::DeserializeOptions> &flags )
{
  UndoRedoManager::BlockUndoRedoInserts undo_blocker;
  
  if( !state.config )
    throw runtime_error( "ShieldingSourceDisplay::deSerialize: somehow ShieldingSourceDisplayState::config is invalid");

  // Drop any in-progress values first, so they cant be "restored" over the loaded model later.
  restorePreFitValues();

  ShieldingSourceFitCalc::ShieldingSourceFitOptions options = state.config->options;
  
  options.background_peak_subtract = (options.background_peak_subtract
                                 && m_specViewer->measurment(SpecUtils::SpectrumType::Background));
  
  m_multithread_computation = options.multithread_self_atten;
  m_photopeak_cluster_sigma = options.photopeak_cluster_sigma;
  
  const bool update_use_peaks = bool( flags & DeserializeOptions::UpdatePeaksUseForFittingFromState );
  
  //clear out the GUI
  reset( update_use_peaks );
  
  
  m_prevGeometry = state.config->geometry;
  m_geometrySelect->setCurrentIndex( static_cast<int>(state.config->geometry) );
  
  m_multiIsoPerPeak->setChecked( options.multiple_nucs_contribute_to_peaks );
  m_clusterWidth->setValue( options.photopeak_cluster_sigma );
  m_clusterWidth->setDisabled( !options.multiple_nucs_contribute_to_peaks );
  if( m_clusterWidth->label() )
    m_clusterWidth->label()->setDisabled( !m_multiIsoPerPeak->isChecked() );
  m_photopeak_cluster_sigma = options.photopeak_cluster_sigma;
  m_sourceModel->setPhotopeakClusterSigma( m_photopeak_cluster_sigma );
  m_attenForAir->setChecked( options.attenuate_for_air );
  m_backgroundPeakSub->setChecked( options.background_peak_subtract );
  m_sameIsotopesAge->setChecked( options.same_age_isotopes );
  m_sourceModel->setUseSameAgeForIsotopes( options.same_age_isotopes );
  m_decayCorrect->setChecked( options.account_for_decay_during_meas );

  // Restore the detector-efficiency-uncertainty method (a restore is authoritative - mark the
  //  first-load default as already applied so it never clobbers the restored choice), then
  //  re-evaluate the row's visibility against the current DRF.
  m_drfUncertMethodDefaultApplied = true;
  m_drfUncertMethodCombo->setCurrentIndex( static_cast<int>( options.drf_uncert_method ) );
  m_lastDrfUncertMethodIndex = m_drfUncertMethodCombo->currentIndex();  //else the next user change undoes to a stale index
  m_drfUncertAssumedCb->setChecked( options.drf_uncert_include_assumed );
  updateDrfUncertMethodAvailability();
  setVolEffMethodIndex( static_cast<int>( options.volumetric_eff_method ) );
  m_lastVolEffMethodIndex = m_volEffMethodCombo->currentIndex();  //else the next user change undoes to a stale index
  updateVolEffMethodAvailability();
  setBackDecaySpec( options.back_decay );
  setRandomSumSpec( options.random_sum );
  m_showChiOnChart->setChecked( state.showChiOnChart );
  m_chi2Plot->setShowChi( state.showChiOnChart );
  string dist_str = PhysicalUnits::printToBestLengthUnitsCompact( state.config->distance );  //e.g. "1 m", not "1.000000 m"
  m_distanceEdit->setValueText( WString::fromUTF8(dist_str) );
  m_prevDistStr = dist_str;
  
  auto offset_to_text = []( const double value ) -> string {
    if( value == 0.0 )
      return "0 cm";
    const string txt = PhysicalUnits::printToBestLengthUnits( fabs(value), 3 );
    return (value < 0.0) ? ("-" + txt) : txt;
  };
  m_prevOffset1Str = offset_to_text( state.config->source_offsets[0] );
  m_prevOffset2Str = offset_to_text( state.config->source_offsets[1] );
  m_offsetEdit1->setValueText( WString::fromUTF8(m_prevOffset1Str) );
  m_offsetEdit2->setValueText( WString::fromUTF8(m_prevOffset2Str) );
  // The checkbox state isn't serialized separately: a stored non-zero offset means
  //  offsets were enabled.  Offset labels/visibility are applied by the
  //  handleDetectorChanged() call below (which runs updateOffsetVisibility()).
  m_useOffsetCheck->setChecked( (state.config->source_offsets[0] != 0.0)
                                || (state.config->source_offsets[1] != 0.0) );

  if( update_use_peaks && !state.peaks.empty() )
    deSerializePeaksToUse( state.peaks );
  m_sourceModel->repopulateIsotopes();
  deSerializeSourcesToFitFor( state.config->sources );
  const vector<ShieldingSourceFitCalc::SourceFitDef> sources = m_sourceModel->m_nuclides;
  deSerializeShieldings( state.config->shieldings );
  restoreSourceValues( sources );
  
  m_stateNeedsSaving = true;

  // The restored state is authoritative: don't let a previously displayed embedded scene be
  //  "restored" over it.  (If the DRF embeds a scene, handleDetectorChanged() drops the restored
  //  layers - states saved before 2026-09-29 serialized the scene's layers - and shows the scene.)
  m_embeddedSetupXml.clear();

  // Restored only now that distance and shieldings are: the availability gate (evaluated in
  //  handleDetectorChanged() below) depends on them, and against reset()'s default 100 cm with no
  //  shielding it would uncheck the box.
  m_correctForCascade->setChecked( options.correct_for_cascade_summing );

  // Make sure if DRF is fixed/not-fixed, that the GUI state will be consistent with this
  //  (it may not have been the same when serialized)
  handleDetectorChanged( m_detectorDisplay->detector() );
  
  updateChi2Chart();
}//void deSerialize( const ShieldingSourceDisplayState &state )


::rapidxml::xml_node<char> *ShieldingSourceDisplay::serialize( rapidxml::xml_node<char> *parent_node,
                                                               const bool include_chi2 )
{
  ShieldingSourceDisplayState state = serialize( include_chi2 );
  state.serialize( parent_node );
  return parent_node;
}//::rapidxml::xml_node<char> * serialize()


ShieldingSourceDisplay::ShieldingSourceDisplayState ShieldingSourceDisplay::serialize( const bool include_chi2 )
{
  // In-progress fit values must never be saved, or recorded as an undo state; a running fit shows
  //  them again at its next update.
  restorePreFitValues();

  ShieldingSourceDisplayState state;
  state.versionMajor = ShieldingSourceDisplay::sm_xmlSerializationMajorVersion;
  state.versionMinor = ShieldingSourceDisplay::sm_xmlSerializationMinorVersion;
  state.showChiOnChart = m_showChiOnChart->isChecked();
  
  shared_ptr<GammaInteractionCalc::ShieldSourceConfig> config = make_shared<GammaInteractionCalc::ShieldSourceConfig>();
  config->geometry = geometry();
  config->options = fitOptions();
  const std::string dist_text = m_distanceEdit->valueText().toUTF8();
  try
  {
    config->distance = PhysicalUnits::stringToSignedDistance( dist_text );
  }catch( const std::exception & )
  {
    config->distance = 0.0;
  }

  sourceOffsets( config->source_offsets[0], config->source_offsets[1] );

  const vector<WWidget *> shielding_widgets = m_shieldingSelects->children();
  config->shieldings.reserve( shielding_widgets.size() );
  for( WWidget *child : shielding_widgets )
  {
    const ShieldingSelect *select = dynamic_cast<ShieldingSelect *>( child );
    if( select )
      config->shieldings.push_back( select->toShieldingInfo( true ) );
  }

  config->sources = m_sourceModel->underlyingData();
  state.config = config;

  state.peaks.clear();
  for( int peakn = 0; peakn < m_peakModel->rowCount(); ++peakn )
  {
    const PeakDef &peak = m_peakModel->peak( peakn );
    const SandiaDecay::Nuclide *nuclide = peak.parentNuclide();
    const SandiaDecay::RadParticle *particle = peak.decayParticle();
    const bool annhilation = peak.sourceGammaType()==PeakDef::AnnihilationGamma;
    
    if( peak.useForShieldingSourceFit() && nuclide && (particle || annhilation) )
    {
      ShieldingSourceDisplayState::Peak state_peak;
      state_peak.use = true;
      state_peak.nuclideSymbol = nuclide->symbol;
      state_peak.energy = peak.gammaParticleEnergy();
      state.peaks.push_back( state_peak );
    }//if( peak.useForShieldingSourceFit() )
  }//for( int peakn = 0; peakn < m_peakModel->rowCount(); ++peakn )
  
  
  // The chart's per-peak values, if it shows the model as it is now.  Not otherwise: building the chi2
  //  function can take seconds, and they are only informational (deSerialize does not use them).
  const shared_ptr<const ChartEval> chart_eval = include_chi2 ? currentChartEval() : nullptr;
  if( chart_eval && chart_eval->chi2 )
    state.chi2Elements = *chart_eval->chi2;

  return state;
}//ShieldingSourceDisplayState serialize() const


void ShieldingSourceDisplay::layoutSizeChanged( int width, int height )
{
    //If phone, we just force to show since we don't care about the screen size
    if (m_specViewer->isPhone())
      return;
    
  m_width = width;
  m_height = height;

  if( m_nResizeSinceHint > 3 )
  {
    if( m_height < 320 && !m_chi2Plot->isHidden() )
    {
      m_chi2Plot->hide();
//      m_layout->setRowStretch( 1, 0 );
      m_showChi2Text->show();
    }else if( m_chi2Plot->isHidden() && m_height >= 320 )
    {
      m_chi2Plot->show();
      m_showChi2Text->hide();
//      m_layout->setRowStretch( 1, 6 );
//      leftLayout->setRowResizable( 0, true );
//      leftLayout->setRowResizable( 1, true );
    }//if / else
  }//if( m_nResizeSinceHint > 3 )

  ++m_nResizeSinceHint;
}//void layoutSizeChanged( int width, int height )


void ShieldingSourceDisplay::initialSizeHint( int width, int height )
{
  m_nResizeSinceHint = 5;
  layoutSizeChanged( width, height );
  m_nResizeSinceHint = 0;
}//void initialSizeHint( int width, int height )


void ShieldingSourceDisplay::doAddShielding()
{
  addShielding( nullptr, true );
}

void ShieldingSourceDisplay::doAddShieldingBefore( ShieldingSelect *select )
{
  addShielding( select, true );
}


void ShieldingSourceDisplay::doAddShieldingAfter( ShieldingSelect *select )
{
  const vector<WWidget *> selects = m_shieldingSelects->children();
  
  int index = -1;
  for( size_t i = 0; i < selects.size(); ++i )
  {
    ShieldingSelect *s = dynamic_cast<ShieldingSelect *>( selects[i] );
      
    if( s == select )
      index = static_cast<int>( i );
    
    if( s && index>=0 && (i < (selects.size()-1)) )
    {
      ShieldingSelect *next = dynamic_cast<ShieldingSelect *>( selects[i+1] );
      addShielding( next, true );
      return;
    }
  }//for( size_t i = 0; i < selects.size(); ++i )
  
  if( index < 0 )
    cerr << "ShieldingSourceDisplay::doAddShieldingAfter(): Warning, failed to"
    << " find passed in select" << endl;
  
  //if index is >= 0, then user requested to add a shielding after the last
  //  shielding
  addShielding( nullptr, true );
}//void doAddShieldingAfter( ShieldingSelect *select )


size_t ShieldingSourceDisplay::numberShieldings() const
{
  // A simple count of children widgets should be good enough, but maybe to just be thorough,
  //  we'll do a dynamic cast to make sure each child is a ShieldingSelect
  //return m_shieldingSelects->children().size();
  
  size_t nwidgets = 0;
  for( WWidget *w : m_shieldingSelects->children() )
    nwidgets += (dynamic_cast<ShieldingSelect *>(w) != nullptr);
    
  assert( nwidgets == m_shieldingSelects->children().size() );
  
  return nwidgets;
}//size_t numberShieldings() const;


void ShieldingSourceDisplay::addGenericShielding()
{
  ShieldSourceChange state_undo_creator( this, "Add generic shielding" );
  
  ShieldingSelect *temp = addShielding( nullptr, false );
  if( !temp->isGenericMaterial() )
    temp->handleToggleGeneric();
}//void addGenericShielding()



ShieldingSelect *ShieldingSourceDisplay::addShielding( ShieldingSelect *before,
                                                       const bool addUndoRedo )
{
  // Handle undo/redo if the user clicked a button to add a shielding (all paths to here
  //  will have `addUndoRedo == true` in this case, and all paths to here
  //  not from a user explicitly clicking a button, will have this as false).
  unique_ptr<ShieldSourceChange> state_undo_creator;
  if( addUndoRedo )
    state_undo_creator = make_unique<ShieldSourceChange>( this, "Add Shielding" );
  
  m_stateNeedsSaving = true;
  
  ShieldingSelect *select = new ShieldingSelect( m_sourceModel, this );

  if( before && m_shieldingSelects->indexOf(before) >= 0 )
    m_shieldingSelects->insertBefore( std::unique_ptr<WWidget>(select), before );
  else
    m_shieldingSelects->addWidget( std::unique_ptr<WWidget>(select) );
  
  select->setGeometry( geometry() );
  
  const auto det = m_detectorDisplay->detector();
  select->setFixedGeometry( det && det->isFixedGeometry() );
  
  
  select->addShieldingBefore().connect( this, [this]( ShieldingSelect *sel ){ doAddShieldingBefore( sel ); } );
  select->addShieldingAfter().connect( this, [this]( ShieldingSelect *sel ){ doAddShieldingAfter( sel ); } );
  
  //connect up signals of select and such
  select->m_arealDensityEdit->valueChanged().connect( this, &ShieldingSourceDisplay::updateChi2Chart );
  select->m_atomicNumberEdit->valueChanged().connect( this, &ShieldingSourceDisplay::updateChi2Chart );

  select->materialChanged().connect( this, &ShieldingSourceDisplay::handleShieldingChange );
  select->materialModified().connect( this, &ShieldingSourceDisplay::handleShieldingChange );
  
  select->remove().connect( this, &ShieldingSourceDisplay::removeShielding );
  select->materialModified().connect( this, &ShieldingSourceDisplay::materialModifiedCallback );
  select->materialChanged().connect( this, &ShieldingSourceDisplay::materialChangedCallback );

  select->addingIsotopeAsSource().connect( this, [this, select]( const SandiaDecay::Nuclide *nuc, ShieldingSourceFitCalc::ModelSourceType type ){
    isotopeIsBecomingVolumetricSourceCallback( select, nuc, type );
  } );
  select->removingIsotopeAsSource().connect( this, [this, select]( const SandiaDecay::Nuclide *nuc, ShieldingSourceFitCalc::ModelSourceType type ){
    isotopeRemovedAsVolumetricSourceCallback( select, nuc, type );
  } );
  select->activityFromVolumeNeedUpdating().connect( this, [this]( ShieldingSelect *sel, const SandiaDecay::Nuclide *nuc ){
    updateActivityOfShieldingIsotope( sel, nuc );
  } );

  
  Signal<ShieldingSelect *, shared_ptr<const string>, shared_ptr<const string>> &
      undoSignal = select->userChangedStateSignal();
  undoSignal.connect( this, [this]( ShieldingSelect *sel,
                              shared_ptr<const string> prev,
                              shared_ptr<const string> curr ){
    handleShieldingUndoRedoPoint( sel, prev, curr );
    updateFixedGeomMcAvailability();  //e.g., a "Fit" checkbox was toggled
    // Any user change to a shielding (including toggling a "Fit" checkbox for thickness / AN / AD,
    //  which doesn't fire materialModified()) should refresh the chart and, in live mode, kick off
    //  a re-fit.  updateChi2Chart() -> markModelChanged() does both; it's debounced so the extra
    //  call when a change also fired materialModified() is harmless.
    updateChi2Chart();
  } );
  
  
  handleShieldingChange();
  select->setTraceSourceBtnStatus();
  
  updateChi2Chart();
  
  return select;
}//void addShielding()



void ShieldingSourceDisplay::addSourceIsotopesToShieldings( Wt::WModelIndex, int firstRow, int lastRow )
{
//  m_stateNeedsSaving = true;
  
  firstRow = max( 0, firstRow );
  lastRow = min( lastRow, m_sourceModel->rowCount() );

  vector<const SandiaDecay::Nuclide *> isotopes;
  for( int row = firstRow; row <= lastRow; ++row )
  {
    const SandiaDecay::Nuclide *nuc = m_sourceModel->nuclide( row );
    if( nuc )
      isotopes.push_back( nuc );
  }//for( int row = firstRow; row <= lastRow; ++row )

  if( isotopes.empty() )
    return;

  for( WWidget *widget : m_shieldingSelects->children() )
  {
    ShieldingSelect *thisSelect = dynamic_cast<ShieldingSelect *>(widget);
    if( !thisSelect || thisSelect->isGenericMaterial() )
      continue;
    
    for( const SandiaDecay::Nuclide *iso : isotopes )
      thisSelect->modelNuclideAdded( iso );
  }//for( WWidget *widget : m_shieldingSelects->children() )
}//void addSourceIsotopesToShieldings( Wt::WModelIndex, int firstRow, int lastRow )


void ShieldingSourceDisplay::removeSourceIsotopesFromShieldings( Wt::WModelIndex, int firstRow, int lastRow )
{
//  m_stateNeedsSaving = true;
  
  const int nrow = m_sourceModel->rowCount();
  if( firstRow<0 || firstRow>lastRow || lastRow<0 || lastRow>=nrow )
  {
    stringstream msg;
    msg << "ShieldingSourceDisplay::removeSourceIsotopesFromShieldings(...)\n\tfunction called with invalid argument "
        << "- this is a major logic error I think";
    throw std::runtime_error( msg.str() );
  }//if( invalid row )

  vector<const SandiaDecay::Nuclide *> isotopes;
  for( int row = firstRow; row <= lastRow; ++row )
  {
    const SandiaDecay::Nuclide *nuc = m_sourceModel->nuclide( row );
    if( nuc )
      isotopes.push_back( nuc );
  }//for( int row = firstRow; row <= lastRow; ++row )


  for( WWidget *widget : m_shieldingSelects->children() )
  {
    ShieldingSelect *thisSelect = dynamic_cast<ShieldingSelect *>(widget);
    if( !thisSelect || thisSelect->isGenericMaterial() )
      continue;

    for( const SandiaDecay::Nuclide *iso : isotopes )
      thisSelect->sourceRemovedFromModel( iso );
  }//for( WWidget *widget : m_shieldingSelects->children() )
}//void removeSourceIsotopesFromShieldings( Wt::WModelIndex, int firstRow, int lastRow )


void ShieldingSourceDisplay::materialModifiedCallback( ShieldingSelect *select )
{
  if( !select )
  {
    cerr << "ShieldingSourceDisplay::materialModifiedCallback(...)\n\tShouldnt be here!" << endl;
    return;
  }//if( !select )

  
  m_stateNeedsSaving = true;
  
  //I meant to do some more work here, but dont recall what

  updateChi2Chart();
}//void materialModifiedCallback( ShieldingSelect *select )



void ShieldingSourceDisplay::materialChangedCallback( ShieldingSelect *select )
{
  if( !select )
  {
    cerr << "ShieldingSourceDisplay::materialChangedCallback(...)\n\tShouldnt be here!" << endl;
    return;
  }//if( !select )
  
  //The select has already removed any isotopes as sources which arent in the
  //  current material, however, we have to add in all other candidate isotopes

  m_stateNeedsSaving = true;
  
  const int nrow = m_sourceModel->rowCount();
  for( int row = 0; row < nrow; ++row )
  {
    const SandiaDecay::Nuclide *nuc = m_sourceModel->nuclide( row );
    if( nuc )
      select->modelNuclideAdded( nuc );
  }//for( int row = 0; row < nrow; ++row )

  updateChi2Chart();
}//void materialChangedCallback( ShieldingSelect *select )



void ShieldingSourceDisplay::updateActivityOfShieldingIsotope( ShieldingSelect *select,
                                       const SandiaDecay::Nuclide *nuc )
{
  // This function gets called when shielding changes for either self-attenuating or trace sources.
  if( !nuc ) //This can happen if fitting for "other" non-source nuclides fraction.
    return;
  
  shared_ptr<const Material> material = select ? select->material() : nullptr;
  
  if( !select || select->isGenericMaterial() || !material || !nuc )
  {
    assert(0);
    cerr << "updateActivityOfShieldingIsotope()\n\tShould not be here!" << endl;
    return;
  }//if( !select || select->isGenericMaterial() )

  const shared_ptr<const DetectorPeakResponse> det = m_detectorDisplay->detector();
  if( det && det->isFixedGeometry() )
  {
    // This happens during deSerialization, if we serialized with a non-fixed geometry DRF
    //  but then are deSerializing with a fixed geometry DRF
    return;
  }
  
  char buffer[64] = { '\0' };
  const int row = m_sourceModel->row( nuc );
  const WModelIndex index = m_sourceModel->index( row, SourceFitModel::kActivity );
  
  if( select->isTraceSourceForNuclide(nuc) )
  {
    // JIC there were any geometry changes, force the ShieldingSelect to update its total activity
    const double activity = select->updateTotalTraceSourceActivityForGeometryChange(nuc);
    
    // Setting the activity to the model will clear the uncertatnty
    //   If user is typing in activty to the widget, we probably want this.
    //   But if this path is some autoamted update, then this would be bad (and hopefully we're avoiding)
    snprintf( buffer, sizeof(buffer), "%1.8E ci", activity/PhysicalUnits::curie );
    m_sourceModel->setData( index, string(buffer) );
    
    return;
  }//if( select->isTraceSourceForNuclide(nuc) )
  
  const double density = material->density;
  const double volume = select->shieldingVolume();
  
  bool foundNucInMaterial = false;
  double weight = density * volume;
  
  const map<const SandiaDecay::Element *,vector<ShieldingSelect::NucMasFrac>> srcNucFracs
                                               = select->sourceNuclideMassFractions();
  for( const auto &el_nucs : srcNucFracs )
  {
    for( const ShieldingSelect::NucMasFrac &nuc_frac : el_nucs.second )
    {
      if( get<0>(nuc_frac) == nuc )
      {
        foundNucInMaterial = true;
        weight *= get<1>(nuc_frac) * material->massFractionOfElementInMaterial( el_nucs.first );
        break;
      }
    }//for( const auto &nuc_frac : srcNucFracs )
  }//for( const auto &el_nucs : srcNucFracs )
  
  if( !foundNucInMaterial )
  {
    const string msg = "ShieldingSourceDisplay::updateActivityOfShieldingIsotope(...)\n"
                       "\tShould not be here! nuc=" + nuc->symbol
                       + " and material=" + material->name;
    throw std::runtime_error( msg );
  }//if( !nuclide )

  const double weight_in_grams = weight / PhysicalUnits::gram;
  const double activity_per_gram = nuc->activityPerGram();
  const double activity = activity_per_gram * weight_in_grams / PhysicalUnits::curie;

//  cerr << "updateActivityOfShieldingIsotope: weight_in_grams=" << weight_in_grams
//  << ", activity_per_gram=" << activity_per_gram
//  << ", activity=" << activity << " ci" << endl;
  
  if( row < 0 )
  {
    const char *msg = "ShieldingSourceDisplay::updateActivityOfShieldingIsotope(...)\n\tShould not be here!";
    throw std::runtime_error( msg );
  }//if( row < 0 )

  
  if( IsNan(activity) || IsInf(activity) )
  {
    string msg = "An invalid activity was calculated for " + nuc->symbol
                 + ", other results may be invalid";
    passMessage( msg, WarningWidget::WarningMsgHigh );
    return;
  }//if( IsNan(p.second) || IsInf(p.second) )
  
  
  snprintf( buffer, sizeof(buffer), "%1.8E ci", activity );
  m_sourceModel->setData( index, string(buffer) );
}//void updateActivityOfShieldingIsotope(..)


void ShieldingSourceDisplay::isotopeIsBecomingVolumetricSourceCallback(
                                                ShieldingSelect *caller,
                                                const SandiaDecay::Nuclide *nuc,
                                                const ShieldingSourceFitCalc::ModelSourceType type )
{
  assert( nuc );
  assert( caller );
  if( !caller )
    return;
  
  UndoRedoManager::BlockUndoRedoInserts undo_blocker;
  
  const vector<WWidget *> &children = m_shieldingSelects->children();
  
  if( !caller->material() )
  {
    
  }//if( !caller->material() )
  
  //Make sure no other selects have this isotope selected
  for( WWidget *widget : children )
  {
    ShieldingSelect *select = dynamic_cast<ShieldingSelect *>( widget );
    if( !select || (select==caller) )
      continue;

    select->uncheckSourceIsotopeCheckBox( nuc );
  }//for( WWidget *widget : children )

  //Set appropriate flags in the SourceFitModel so activity wont be editiable
  m_sourceModel->setSourceType( nuc, type );
  
  switch( type )
  {
    case ShieldingSourceFitCalc::ModelSourceType::Point:
      break;
      
    case ShieldingSourceFitCalc::ModelSourceType::Intrinsic:
      break;
      
    case ShieldingSourceFitCalc::ModelSourceType::Trace:
    {
      // Sync the model up so fitting activity is same as trace-source widget
      const bool fitAct = caller->fitTraceSourceActivity(nuc);
      WModelIndex fitActIndex = m_sourceModel->index( nuc, SourceFitModel::kFitActivity );
      m_sourceModel->setData( fitActIndex, fitAct, Wt::ItemDataRole::Checked );
      break;
    }
  }//switch( type )
  
  // Update if other shieldings can have add trace source menu item enabled
  for( WWidget *widget : children )
  {
    ShieldingSelect *select = dynamic_cast<ShieldingSelect *>( widget );
    if( select )
      select->setTraceSourceBtnStatus();
  }//for( WWidget *widget : children )
  
  
  //Update activity displayed
  updateActivityOfShieldingIsotope( caller, nuc );

  //A volumetric source now exists: refresh the volumetric-efficiency method + MC-button availability/indicator.
  updateFixedGeomMcAvailability();  //also refreshes the volumetric-efficiency method

  //Update the Chi2
  updateChi2Chart();
}//isotopeIsBecomingVolumetricSourceCallback(...)


void ShieldingSourceDisplay::isotopeRemovedAsVolumetricSourceCallback(
                                            ShieldingSelect *select,
                                            const SandiaDecay::Nuclide *nuc,
                                            const ShieldingSourceFitCalc::ModelSourceType type )
{
  //Set appropriate flags in the SourceFitModel so activity will be editiable
  
  assert( !nuc || (m_sourceModel->sourceType(m_sourceModel->nuclideIndex(nuc)) == type) );

  m_sourceModel->setSourceType( nuc, ShieldingSourceFitCalc::ModelSourceType::Point );
  
  const vector<WWidget *> &children = m_shieldingSelects->children();
  for( WWidget *widget : children )
  {
    ShieldingSelect *select = dynamic_cast<ShieldingSelect *>( widget );
    if( select )
      select->setTraceSourceBtnStatus();
  }//for( WWidget *widget : children )

  //A volumetric source may no longer exist: refresh the volumetric-efficiency method + MC-button availability.
  updateFixedGeomMcAvailability();  //also refreshes the volumetric-efficiency method

  //Update the Chi2
  updateChi2Chart();
}//isotopeRemovedAsVolumetricSourceCallback(...)


void ShieldingSourceDisplay::handleShieldingUndoRedoPoint( const ShieldingSelect * const select,
                                  const shared_ptr<const string> &prev_state,
                                  const shared_ptr<const string> &current_state )
{
  if( !select )
    return;
  
  UndoRedoManager *undoRedo = UndoRedoManager::instance();
  if( !undoRedo || !undoRedo->canAddUndoRedoNow() )
    return;
  
  //Find index of the select
  const vector<WWidget *> &kids = m_shieldingSelects->children();
  size_t index = 0;
  for( ; index < kids.size(); ++index )
  {
    if( select == dynamic_cast<ShieldingSelect *>( kids[index] ) )
      break;
  }
  
  if( index >= kids.size() )
  {
    Wt::log("error") << "ShieldingSourceDisplay::handleShieldingUndoRedoPoint: couldnt find passed in ShieldingSelect.";
    return;
  }
  
  
  const shared_ptr<const DetectorPeakResponse> det = m_detectorDisplay->detector();
  const bool is_fixed_geom = det && det->isFixedGeometry();
  
  auto undo_redo = [prev_state, current_state, index, is_fixed_geom]( const bool is_undo ){
    
    // TODO: We arent totally getting things right for trace and self-attenuating sources.
    // TODO: I think we are getting multiple undo/redo steps for a single user action for some things related to trace and self-attenuating sources.
    
    try
    {
      const auto xml_state = is_undo ? prev_state : current_state;
      
      ShieldingSourceDisplay *display = InterSpec::instance()->shieldingSourceFit();
      if( !xml_state || xml_state->empty() || !display || !display->m_shieldingSelects )
      {
        Wt::log("error") << "ShieldingSourceDisplay undo/redo - invalid step???";
        return;
      }
      
      const vector<WWidget *> &kids = display->m_shieldingSelects->children();
      
      ShieldingSelect * const select = (index < kids.size())
      ? dynamic_cast<ShieldingSelect *>( kids[index] ) : nullptr;
      
      if( !select )
      {
        Wt::log("error") << "ShieldingSourceDisplay undo/redo - not enough shieldings???";
        return;
      }
      
      const vector<const SandiaDecay::Nuclide *> pre_trace_nucs = select->traceSourceNuclides();
      const vector<const SandiaDecay::Nuclide *> pre_self_att_nucs = select->selfAttenNuclides();
      const vector<ShieldingSourceFitCalc::SourceFitDef> sources = display->m_sourceModel->m_nuclides;
      
      string xml_state_cpy = *xml_state;
      
      rapidxml::xml_document<char> doc;
      const int flags = rapidxml::parse_normalize_whitespace | rapidxml::parse_trim_whitespace;
      doc.parse<flags>( &(xml_state_cpy[0]) );
      select->deSerialize( doc.first_node(), is_fixed_geom );
      display->restoreSourceValues( sources );  //`handleShieldingChange()` below updates the activities of sources in layers
      
      const vector<const SandiaDecay::Nuclide *> post_trace_nucs = select->traceSourceNuclides();
      const vector<const SandiaDecay::Nuclide *> post_self_att_nucs = select->selfAttenNuclides();
      
      assert( !is_fixed_geom || post_trace_nucs.empty() );
      assert( !is_fixed_geom || post_self_att_nucs.empty() );
      
      for( auto *pre_nuc : pre_trace_nucs )
      {
        if( std::find(begin(post_trace_nucs), end(post_trace_nucs), pre_nuc) == end(post_trace_nucs) )
        {
          // Somehow maybe things have already been in display->m_sourceModel...
          const auto nuc_index = display->m_sourceModel->nuclideIndex(pre_nuc);
          const ShieldingSourceFitCalc::ModelSourceType type = display->m_sourceModel->sourceType( nuc_index );
          if( type != ShieldingSourceFitCalc::ModelSourceType::Point )
            display->isotopeRemovedAsVolumetricSourceCallback( select, pre_nuc, ShieldingSourceFitCalc::ModelSourceType::Trace );
        }
      }//for( auto *pre_nuc : pre_trace_nucs )
      
      for( auto *post_nuc : post_trace_nucs )
      {
        if( std::find(begin(pre_trace_nucs), end(pre_trace_nucs), post_nuc) == end(pre_trace_nucs) )
          display->isotopeIsBecomingVolumetricSourceCallback( select, post_nuc, ShieldingSourceFitCalc::ModelSourceType::Trace );
      }
      
      for( auto *pre_nuc : pre_self_att_nucs )
      {
        if( std::find(begin(post_self_att_nucs), end(post_self_att_nucs), pre_nuc) == end(post_self_att_nucs) )
        {
          // Somehow maybe things have already been in display->m_sourceModel...
          const auto nuc_index = display->m_sourceModel->nuclideIndex(pre_nuc);
          const ShieldingSourceFitCalc::ModelSourceType type = display->m_sourceModel->sourceType( nuc_index );
          if( type != ShieldingSourceFitCalc::ModelSourceType::Point )
            display->isotopeRemovedAsVolumetricSourceCallback( select, pre_nuc, ShieldingSourceFitCalc::ModelSourceType::Intrinsic );
        }
      }//for( auto *pre_nuc : pre_self_att_nucs )
      
      for( auto *post_nuc : post_self_att_nucs )
      {
        if( std::find(begin(pre_self_att_nucs), end(pre_self_att_nucs), post_nuc) == end(pre_self_att_nucs) )
          display->isotopeIsBecomingVolumetricSourceCallback( select, post_nuc, ShieldingSourceFitCalc::ModelSourceType::Intrinsic );
      }

      display->handleShieldingChange();
    }catch( std::exception &e )
    {
      Wt::log("error") << "Error executing ShieldingSelect undo/redo: " << e.what();
    }//try / catch
  };//auto undo_redo
  
  auto undo = [undo_redo](){ undo_redo(true); };
  auto redo = [undo_redo](){ undo_redo(false); };
  
  undoRedo->addUndoRedoStep( undo, redo, "Update shielding" );
}//void handleShieldingUndoRedoPoint(...)


void ShieldingSourceDisplay::removeShielding( ShieldingSelect *select )
{
  if( !select )
    return;

  ShieldSourceChange state_undo_creator( this, "Remove Shielding" );
  
  // Only now that the state for undo has been kept, so that it still has these sources in the shielding
  select->releaseSources();
  
  m_stateNeedsSaving = true;
  
  bool foundShielding = false;
  // Iterate a copy and pointer-compare (don't dynamic_cast every entry): we mutate the live
  //  children() below, and `select` is the widget we were handed.
  const vector<WWidget *> children = m_shieldingSelects->children();
  for( WWidget *widget : children )
  {
    if( widget == select )
    {
      // Wt4: m_shieldingSelects owns this child via a unique_ptr (so `delete` would double-free),
      //  AND we are currently inside `select`'s own remove() signal emission - destroying it now
      //  would free that signal while it is still emitting (use-after-free).  So detach it from the
      //  container now (so the model/UI updates immediately) but defer its destruction to the next
      //  event-loop iteration, by which time the emit has unwound.
      WidgetUtils::removeWidgetLater( m_shieldingSelects, widget );
      handleShieldingChange();
      foundShielding = true;
      break;
    }//if( widget == select )
  }//for( WWidget *widget : children )

  // Now go through and update if we can add a trace source to the other shieldings (re-fetch the
  //  live children, which no longer includes the just-removed one).
  const vector<WWidget *> remaining = m_shieldingSelects->children();
  for( WWidget *widget : remaining )
  {
    ShieldingSelect *shielding = dynamic_cast<ShieldingSelect *>( widget );
    if( shielding )
      shielding->setTraceSourceBtnStatus();
  }//for( WWidget *widget : remaining )
  
  assert( foundShielding );
  if( !foundShielding )
    cerr << "\n\nCouldnt finding select to delete" << endl;
}//void removeShielding( ShieldingSelect *select )








void ShieldingSourceDisplay::setFitMessage( const WString &msg, const FitMsgType type )
{
  if( !m_fitMessage )
    return;

  if( (type == FitMsgType::None) || msg.empty() )
  {
    clearFitMessage();
    return;
  }

  m_fitMessage->removeStyleClass( "FitMsgInfo" );
  m_fitMessage->removeStyleClass( "FitMsgWarn" );
  m_fitMessage->removeStyleClass( "FitMsgError" );

  const char *cls = "FitMsgInfo";
  switch( type )
  {
    case FitMsgType::None:    case FitMsgType::Info: cls = "FitMsgInfo";  break;
    case FitMsgType::Warning:                        cls = "FitMsgWarn";  break;
    case FitMsgType::Error:                          cls = "FitMsgError"; break;
  }//switch( type )

  m_fitMessage->addStyleClass( cls );
  m_fitMessage->setText( msg );
  m_fitMessage->show();
}//void setFitMessage( const WString &msg, const FitMsgType type )


void ShieldingSourceDisplay::clearFitMessage()
{
  if( !m_fitMessage )
    return;
  m_fitMessage->setText( "" );
  m_fitMessage->hide();
}//void clearFitMessage()


Wt::WString ShieldingSourceDisplay::fitMessage() const
{
  return m_fitMessage ? m_fitMessage->text() : WString();
}//WString fitMessage() const


bool ShieldingSourceDisplay::autoFitEnabled() const
{
  return UserPreferences::preferenceValue<bool>( "AutoActShieldFit", m_specViewer );
}//bool autoFitEnabled() const


void ShieldingSourceDisplay::markModelChanged()
{
  // Ignore changes during construction/deserialization (m_autoFitArmed) and changes we cause
  //  ourselves while writing fit results back into the model (m_applyingFitResults).
  if( !m_autoFitArmed || m_applyingFitResults )
    return;

  if( m_fitInProgress )
    m_modelChangedDuringFit = true;

  // The user changed a fit input, so the model should be saved for the displayed samples.  (Peaks
  //  changing because other samples are displayed also land here, but InterSpec calls
  //  markStateSaved() right after the swap; see InterSpec::reloadToolStatesForDisplayedForeground().)
  m_stateNeedsSaving = true;

  if( autoFitEnabled() )
  {
    // Live mode: (re)start the debounce timer so rapid edits collapse into a single (re)launch.
    if( m_autoFitTimer )
    {
      m_autoFitTimer->stop();
      m_autoFitTimer->start();
    }
  }else
  {
    // Manual mode: flag the button so the user knows the showing results are now stale.
    m_modelNeedsFit = true;
    updateFitButtonState();
  }
}//void markModelChanged()


void ShieldingSourceDisplay::startAutoFit()
{
  if( !autoFitEnabled() )
    return;

  // doModelFit() cancels/supersedes any in-flight fit itself (see its top), so we just launch.
  //  The superseded fit's eventual result is dropped by the epoch guard in its gui_updater.
  const std::shared_ptr<ShieldingSourceFitCalc::ModelFitResults> res
        = doModelFit( true /*fitInBackground*/, false /*checkForMissingBackPeaks*/, true /*autoTriggered*/ );

  // If the relaunch couldn't start (e.g., the edit left the model invalid), restore the idle button
  //  so it isn't stuck on "Updating…".
  if( !res && m_fitInProgress )
    setWidgetStateForFitBeingDone();
  else if( !res )
    updateFitButtonState();
}//void startAutoFit()


void ShieldingSourceDisplay::updateFitButtonState()
{
  if( !m_fitModelButton || !m_fitSplitButton )
    return;

  const bool autoMode = autoFitEnabled();
  const bool phone = (m_specViewer && m_specViewer->isPhone());
  // A pending live relaunch (debounce timer running, e.g., after a stale fit was discarded) is not
  //  "Up to date".
  const bool working = m_fitInProgress || (autoMode && m_autoFitTimer && m_autoFitTimer->isActive());

  // Keep the dropdown menu's check marks in sync with the current mode (the preference is the
  //  authoritative source - this corrects the WMenuItem's own click-toggle behavior too).
  if( m_autoFitItem )
    m_autoFitItem->setChecked( autoMode );
  if( m_manualFitItem )
    m_manualFitItem->setChecked( !autoMode );

  // Reset the state classes we manage, then apply the one for the current mode/state.  On phone
  //  the same classes drive a *compact* footer pill (icon-only) via the .SsdFitBar CSS, so the
  //  text is left empty for the icon states and short ("Fit") for manual idle.
  m_fitModelButton->removeStyleClass( "FitLive" );
  m_fitModelButton->removeStyleClass( "FitUpToDate" );
  m_fitModelButton->removeStyleClass( "FitUpdating" );
  m_fitModelButton->removeStyleClass( "FitNeeded" );

  if( working )
  {
    // Working: a pulsing "Updating…" pill (desktop/auto) or just a spinner glyph (phone).
    m_fitModelButton->addStyleClass( "FitLive" );
    m_fitModelButton->addStyleClass( "FitUpdating" );
    m_fitModelButton->setText( phone ? WString() : WString::tr("ssd-fit-updating") );
  }else if( autoMode )
  {
    // Live + idle: green "Up to date" pill (desktop) or just the green status dot (phone).
    m_fitModelButton->addStyleClass( "FitLive" );
    m_fitModelButton->addStyleClass( "FitUpToDate" );
    m_fitModelButton->setText( phone ? WString() : WString::tr("ssd-fit-up-to-date") );
  }else
  {
    // Manual idle: the action button performs the fit; flag it when the showing results are stale.
    m_fitModelButton->setText( phone ? WString::tr("ssd-phone-fit-btn")
                                     : WString::tr("ssd-perform-fit-btn") );
    if( m_modelNeedsFit )
      m_fitModelButton->addStyleClass( "FitNeeded" );
  }

  // Set a state class on the WSplitButton container so both halves (action + dropdown caret) read as
  //  one cohesive pill (see .SsdFitSplit CSS - phone: .SsdPhone scope; desktop: .FitActions scope):
  //  working while fitting, green+● when live & up-to-date, default when manual.  Set on both phone
  //  and desktop (desktop previously had a disjoint grey caret in the live states).
  if( m_fitSplitButton )
  {
    m_fitSplitButton->toggleStyleClass( "SsdFitWorking", working );
    m_fitSplitButton->toggleStyleClass( "SsdFitLiveOk", !working && autoMode );
    m_fitSplitButton->toggleStyleClass( "SsdFitManual", !working && !autoMode );
    // Manual + stale: accent the WHOLE split button (action half + dropdown caret) via one ring on
    //  the container, instead of just the action half (which read as discontinuous from the caret).
    m_fitSplitButton->toggleStyleClass( "SsdFitNeeded", m_modelNeedsFit && !m_fitInProgress && !autoMode );
  }

  // Keep the phone bottom bar (distance chip / activity strip / warning pill) in sync.
  updatePhoneFitBar();
}//void updateFitButtonState()


void ShieldingSourceDisplay::handleAutoFitPrefChanged( bool enabled )
{
  if( enabled )
  {
    // Entering live mode: if there were pending manual-mode edits, fit now.
    const bool wasStale = m_modelNeedsFit;
    m_modelNeedsFit = false;
    updateFitButtonState();
    if( wasStale )
      markModelChanged();  // schedules the debounced auto-fit
  }else
  {
    // Entering manual mode: cancel any pending debounce (an in-flight fit is left to finish).
    if( m_autoFitTimer )
      m_autoFitTimer->stop();
    updateFitButtonState();
  }
}//void handleAutoFitPrefChanged( bool enabled )


Wt::WContainerWidget *ShieldingSourceDisplay::createPhoneFitBar()
{
  WContainerWidget *bar = new WContainerWidget();
  bar->addStyleClass( "SsdFitBar" );

  // Left: pinned, accent-tinted distance chip - tap to jump to the Physical tab + focus distance.
  m_phoneDistChip = bar->addNew<WPushButton>();
  m_phoneDistChip->addStyleClass( "SsdDistChip" );
  m_phoneDistChip->setTextFormat( TextFormat::XHTML );
  HelpSystem::attachToolTipOn( m_phoneDistChip, WString::tr("ssd-phone-dist-tt"), true );
  m_phoneDistChip->clicked().connect( this, &ShieldingSourceDisplay::showPhoneDistanceInput );

  // Middle: a horizontally-scrollable strip of fitted-activity chips (stays visible during a fit,
  //  showing the latest values; the right-edge fade cues that more may be off-screen).  Tapping it
  //  opens the full results sheet.
  m_phoneActStrip = bar->addNew<WContainerWidget>();
  m_phoneActStrip->addStyleClass( "SsdActStrip" );
  m_phoneActStrip->clicked().connect( this, &ShieldingSourceDisplay::showPhoneFitResults );

  // Amber warning pill (shown when the last fit had warnings or a large deviation).
  m_phoneWarnPill = bar->addNew<WPushButton>();
  m_phoneWarnPill->addStyleClass( "SsdWarnPill" );
  m_phoneWarnPill->setTextFormat( TextFormat::XHTML );
  m_phoneWarnPill->clicked().connect( this, &ShieldingSourceDisplay::showPhoneFitResults );
  m_phoneWarnPill->hide();

  // Right: the (shared) fit split-button - on phone it is the primary fit control and lives here in
  //  the footer (not in the Options tab).  Its compact appearance is driven by updateFitButtonState()
  //  + the .SsdFitBar CSS: a "Fit" button (manual), a spinner (while fitting), or a green dot +
  //  Live/Manual dropdown (auto).  m_fitModelButton == m_fitSplitButton->actionButton().
  //  (The "SsdFitSplit" class is added once at construction.)
  bar->addWidget( std::unique_ptr<WWidget>(m_fitSplitButton) );

  // Whenever the source model changes (incl. a finished fit writing results back), refresh the
  //  activity strip; this keeps the chips current independent of the fit-button state path.
  m_sourceModel->dataChanged().connect( this, &ShieldingSourceDisplay::updatePhoneFitBar );
  m_sourceModel->rowsInserted().connect( this, &ShieldingSourceDisplay::updatePhoneFitBar );
  m_sourceModel->rowsRemoved().connect( this, &ShieldingSourceDisplay::updatePhoneFitBar );
  m_sourceModel->modelReset().connect( this, &ShieldingSourceDisplay::updatePhoneFitBar );

  return bar;
}//Wt::WContainerWidget *createPhoneFitBar()


void ShieldingSourceDisplay::updatePhoneFitBar()
{
  if( !m_phoneFitBar )
    return;  // desktop, or not yet built

  // Distance chip (m_distanceEdit stays the single source of truth).
  if( m_phoneDistChip )
  {
    const string dist = Wt::Utils::htmlEncode( m_distanceEdit->text().toUTF8() );
    m_phoneDistChip->setText( WString::fromUTF8(
        "<span class=\"SsdDistIcon\"></span><span class=\"SsdDistVal\">" + dist + "</span>" ) );
  }//if( m_phoneDistChip )

  // Fitted-activity chips (the strip stays visible during a fit; the split button shows the
  //  "working" state).
  if( m_phoneActStrip )
  {
    m_phoneActStrip->clear();

    const vector<SourceFitNuclideDisplay::NucActivitySummary> sums
                  = m_nuclideDisplay ? m_nuclideDisplay->activitySummaries()
                                     : vector<SourceFitNuclideDisplay::NucActivitySummary>{};
    for( const SourceFitNuclideDisplay::NucActivitySummary &s : sums )
    {
      WContainerWidget *chip = m_phoneActStrip->addNew<WContainerWidget>();
      chip->addStyleClass( "SsdActChip" );

      WContainerWidget *cdot = chip->addNew<WContainerWidget>();
      cdot->addStyleClass( "SsdActDot" );
      cdot->setAttributeValue( "style", "background:" + (s.colorCss.empty() ? string("var(--interspec-fainter-text-color)") : s.colorCss) + ";" );

      WText *nuc = chip->addNew<WText>( WString::fromUTF8(s.symbol) );
      nuc->addStyleClass( "SsdActNuc" );
      WText *val = chip->addNew<WText>( WString::fromUTF8(s.activity) );
      val->addStyleClass( "SsdActVal" );
    }//for( const NucActivitySummary &s : sums )
  }//if( m_phoneActStrip )

  // Warning pill: shows the number of non-fatal "issues" from the last fit (poor average deviation,
  //  x-ray peaks, ...), read straight from m_lastFitResults->warnings.  This read is intentionally
  //  lock-free: the fit worker fills `warnings` before m_lastFitResults is published on the session
  //  thread, and this method can be re-entered (via updateFitButtonState()) while the results mutex
  //  is held during fit-result application, so it must never take that mutex.
  if( m_phoneWarnPill )
  {
    const size_t nwarn = m_lastFitResults ? m_lastFitResults->warnings.size() : static_cast<size_t>(0);
    if( nwarn > 0 )
    {
      m_phoneWarnPill->setText( WString::tr("ssd-phone-warn-pill").arg( static_cast<int>(nwarn) ) );
      m_phoneWarnPill->setHidden( m_fitInProgress );
    }else
    {
      m_phoneWarnPill->hide();
    }
  }//if( m_phoneWarnPill )

  // The fit control itself (the split button in the footer) is styled by updateFitButtonState();
  //  nothing else to do here for it.
}//void updatePhoneFitBar()


void ShieldingSourceDisplay::showPhoneDistanceInput()
{
  if( m_phoneTabs && (m_phonePhysicalTabIndex >= 0) )
    m_phoneTabs->setCurrentIndex( m_phonePhysicalTabIndex );
  if( m_distanceEdit )
    m_distanceEdit->setFocus();
}//void showPhoneDistanceInput()


void ShieldingSourceDisplay::showPhoneFitResults()
{
  // A bottom-sheet-style dialog with a results table (nuclide / activity ± uncert / age), plus any
  //  fit warnings and a "View calculation log" link when a log is available.
  SimpleDialog *dialog = SimpleDialog::make( WString::tr("ssd-phone-results-title") );
  dialog->addStyleClass( "SsdResultsSheet" );
  WContainerWidget *contents = dialog->contents();

  const vector<SourceFitNuclideDisplay::NucActivitySummary> sums
                = m_nuclideDisplay ? m_nuclideDisplay->activitySummaries()
                                   : vector<SourceFitNuclideDisplay::NucActivitySummary>{};

  if( sums.empty() )
  {
    contents->addNew<WText>( WString::tr("ssd-phone-results-none") );
  }else
  {
    WTable *table = contents->addNew<WTable>();
    table->addStyleClass( "SsdResultsTable" );
    table->addStyleClass( "SelectableTxt" );
    table->setHeaderCount( 1 );
    table->elementAt(0,0)->addNew<WText>( WString::tr("ssd-phone-col-nuclide") );
    table->elementAt(0,1)->addNew<WText>( WString::tr("ssd-phone-col-activity") );
    table->elementAt(0,2)->addNew<WText>( WString::tr("ssd-phone-col-age") );

    // Activity at the back-decay reference time, when that option is in use.
    bool show_back_decay = false;
    for( const SourceFitNuclideDisplay::NucActivitySummary &s : sums )
      show_back_decay |= !s.backDecayActivity.empty();
    if( show_back_decay )
      table->elementAt(0,3)->addNew<WText>( WString::tr("ssd-phone-col-act-tref") );

    int r = 1;
    for( const SourceFitNuclideDisplay::NucActivitySummary &s : sums )
    {
      // Nuclide cell: color swatch + symbol.
      WText *nuc = table->elementAt(r,0)->addNew<WText>();
      nuc->setTextFormat( TextFormat::XHTML );
      const string col = s.colorCss.empty() ? string("#888") : s.colorCss;
      nuc->setText( WString::fromUTF8( "<span class=\"PeakSwatch\" style=\"background:"
                       + Wt::Utils::htmlEncode(col) + "\"></span>" + Wt::Utils::htmlEncode(s.symbol) ) );

      string actStr = s.activity;
      if( !s.activityUncert.empty() )
        actStr += " \xC2\xB1 " + s.activityUncert;  //UTF-8 plus-minus
      WText *act = table->elementAt(r,1)->addNew<WText>( WString::fromUTF8(actStr) );
      act->addStyleClass( "SsdResultMono" );

      WText *age = table->elementAt(r,2)->addNew<WText>( WString::fromUTF8( s.age.empty() ? string("—") : s.age ) );
      age->addStyleClass( "SsdResultMono" );

      if( show_back_decay )
      {
        const string bd = s.backDecayActivity.empty() ? string("—") : s.backDecayActivity;
        WText *bdtxt = table->elementAt(r,3)->addNew<WText>( WString::fromUTF8(bd), TextFormat::Plain );
        bdtxt->addStyleClass( "SsdResultMono" );
      }//if( show_back_decay )
      ++r;
    }//for( const NucActivitySummary &s : sums )
  }//if( sums.empty() ) / else

  // Fit warnings (if any), then a calc-log link if a log exists.
  if( m_lastFitResults )
  {
    vector<string> msgs;
    {
      std::lock_guard<std::mutex> lock( m_lastFitResults->m_mutex );
      msgs = m_lastFitResults->warnings;  // the "issues" the pill counts...
      msgs.insert( msgs.end(), m_lastFitResults->errormsgs.begin(),
                   m_lastFitResults->errormsgs.end() );  // ...plus any lower-level fit messages
    }
    if( !msgs.empty() )
    {
      WContainerWidget *box = contents->addNew<WContainerWidget>();
      box->addStyleClass( "SsdResultsWarn" );
      box->addStyleClass( "SelectableTxt" );
      string warn;
      for( const string &m : msgs )
        warn += (warn.empty() ? string() : string("<br />")) + Wt::Utils::htmlEncode(m);
      WText *t = box->addNew<WText>( WString::fromUTF8(warn) );
      t->setTextFormat( TextFormat::XHTML );
    }//if( !msgs.empty() )
  }//if( m_lastFitResults )

  // `showCalcLog()` requires fit results, same as the desktop `m_showLog` button.
  if( m_lastFitResults )
  {
    WPushButton *logBtn = contents->addNew<WPushButton>( WString::tr("ssd-phone-view-log") );
    logBtn->addStyleClass( "LinkBtn SsdViewLog" );
    logBtn->clicked().connect( this, &ShieldingSourceDisplay::showCalcLog );
  }//if( m_lastFitResults )

  dialog->addButton( WString::tr("ssd-phone-done"), WidgetUtils::ButtonRole::Affirm );
}//void showPhoneFitResults()


void ShieldingSourceDisplay::setWidgetStateForFitStarting( const bool autoTriggered )
{
  m_fitInProgress = true;
  m_fitProgressTxt->show();
  m_fitProgressTxt->setText("");

  // Reflect the "fitting" state on the split button (auto: pill -> "Updating…").
  updateFitButtonState();

  // Keep the UI interactive (no widget-disable, no hiding the split button) for live/auto fits
  //  AND on phone - on phone the split button lives in the always-visible bottom bar and shows the
  //  working state there, so locking the UI / hiding it would be wrong.
  if( autoTriggered || (m_specViewer && m_specViewer->isPhone()) )
  {
    m_cancelfitModelButton->hide();
    return;
  }//if( keep interactive )

  // Manual fit: hide the split button, show a cancel button, and lock the rest of the UI down
  //  while the (blocking-feeling) fit runs.
  m_fitSplitButton->hide();
  m_cancelfitModelButton->show();

  m_peakView->disable();
  m_nuclideDisplay->disable();
  m_optionsDiv->disable();
  m_distanceEdit->disable();
  m_useOffsetCheck->disable();
  m_offsetEdit1->disable();
  m_offsetEdit2->disable();
  m_detectorDisplay->disable();
  m_shieldingSelects->disable();
  m_addShieldingBtn->disable();
  // Footer controls (created in createWindow()); may be null on code paths without a window.
  if( m_importModelBtn ) m_importModelBtn->disable();
  if( m_exportModelBtn ) m_exportModelBtn->disable();
  if( m_savePresetBtn ) m_savePresetBtn->disable();
  if( m_presetSelect ) m_presetSelect->disable();
#if( USE_DB_TO_STORE_SPECTRA )
  if( m_dbButton ) m_dbButton->disable();
  if( m_saveAsNewModelInDb ) m_saveAsNewModelInDb->disable();
#endif
}//void setWidgetStateForFitStarting()


void ShieldingSourceDisplay::setWidgetStateForFitBeingDone()
{
  m_fitInProgress = false;
  m_fitSplitButton->show();
  m_fitProgressTxt->setText("");
  m_fitProgressTxt->hide();
  m_cancelfitModelButton->hide();

  // Reflect the idle state on the split button (auto: pill -> "Up to date"; manual: "Perform
  //  Model Fit", possibly with the needs-update hint).  The enable() calls below are no-ops for
  //  auto fits (which never disabled anything).
  updateFitButtonState();

  m_peakView->enable();
  m_nuclideDisplay->enable();
  m_optionsDiv->enable();
  m_distanceEdit->enable();
  m_useOffsetCheck->enable();
  m_offsetEdit1->enable();
  m_offsetEdit2->enable();
  m_detectorDisplay->enable();
  m_shieldingSelects->enable();
  m_addShieldingBtn->enable();
  if( m_importModelBtn ) m_importModelBtn->enable();
  if( m_exportModelBtn ) m_exportModelBtn->enable();
  if( m_savePresetBtn ) m_savePresetBtn->enable();
  if( m_presetSelect ) m_presetSelect->enable();
#if( USE_DB_TO_STORE_SPECTRA )
  if( m_dbButton ) m_dbButton->enable();
  if( m_saveAsNewModelInDb ) m_saveAsNewModelInDb->setDisabled( !m_modelInDb );
#endif
}//void setWidgetStateForFitBeingDone();



void ShieldingSourceDisplay::cancelModelFit()
{
  bool building = false;
  {
    std::lock_guard<std::mutex> lock( m_currentFitFcnMutex );
    if( m_currentFitLaunch )
      m_currentFitLaunch->cancel();
    if( m_currentFitFcn )
      m_currentFitFcn->cancelFit();
    building = (m_currentFitLaunch && !m_currentFitLaunch->fcn());
  }

  // A fit still waiting, or building its chi2 function (which cant be interrupted), has nothing to
  //  report: end it now, rather than when its function is built.
  if( building )
    cancelModelFitWithNoUpdate();
}//void cancelModelFit()


void ShieldingSourceDisplay::cancelModelFitWithNoUpdate()
{
  {// begin lock on m_currentFitFcnMutex
    std::lock_guard<std::mutex> lock( m_currentFitFcnMutex );
    // A fit in the background is in flight from when it is launched (its chi2 function is built on
    //  the fit's thread); a blocking fit, from when its chi2 function exists.
    if( m_currentFitLaunch || m_currentFitFcn )
    {
      if( m_currentFitLaunch )
        m_currentFitLaunch->cancel();
      if( m_currentFitFcn )
        m_currentFitFcn->cancelFit();
      m_currentFitLaunch = nullptr;
      m_currentFitFcn = nullptr;
      m_fitQueue->dropPending();

      // Bump the epoch so the cancelled fit's queued gui_updater is dropped silently by its guard,
      //  rather than reaching updateGuiWithModelFitResults() (which would warn about a null fcn).
      ++m_autoFitEpoch;

      setWidgetStateForFitBeingDone();
    }//if( a fit is in flight )
  }// end lock on m_currentFitFcnMutex

  restorePreFitValues();
}//void cancelModelFitWithNoUpdate()


void ShieldingSourceDisplay::updateGuiWithModelFitProgress( std::shared_ptr<ShieldingSourceFitCalc::ModelFitProgress> progress )
{
  ShieldingSourceFitCalc::ModelFitProgress status;
  
  {
    std::lock_guard<std::mutex> lock( progress->m_mutex );
    status.chi2 = progress->chi2;
    status.numFcnCalls = progress->numFcnCalls;
    status.elapsedTime = progress->elapsedTime;
    status.parameters = progress->parameters;
    status.provisional = progress->provisional;
  }

  if( status.provisional )
    showProvisionalFitValues( status.provisional );

  status.chi2 = floor(10.0*status.chi2 + 0.5) / 10.0;
  status.elapsedTime = floor(10.0*status.elapsedTime + 0.5) / 10.0;
  
  char buffer[128];
  snprintf( buffer, sizeof(buffer),
            "%s &chi;&sup2;: %.1f, %i fcn calls in %.1fs",
            WString::tr("ssd-Best").toUTF8().c_str(),
            status.chi2, static_cast<int>(status.numFcnCalls), status.elapsedTime );
  
  m_fitProgressTxt->setText( buffer );
  
  wApp->triggerUpdate();
}//void updateGuiWithModelFitProgress( std::shared_ptr<ModelFitProgress> progress )


void ShieldingSourceDisplay::showProvisionalFitValues( const std::shared_ptr<const ShieldingSourceFitCalc::ModelFitResults> &prov )
{
  // Once the user changes the model, the running fit is stale (a live fit gets relaunched).
  if( !prov || !m_fitInProgress || m_modelChangedDuringFit || m_provisionalStopped )
    return;

  if( m_provisional && (m_provisional->m_shown == prov) )
    return;

  vector<ShieldingSelect *> selects;
  for( WWidget *widget : m_shieldingSelects->children() )
  {
    ShieldingSelect * const select = dynamic_cast<ShieldingSelect *>( widget );
    if( select )
      selects.push_back( select );
  }

  if( (prov->final_shieldings.size() != selects.size()) || (prov->geometry != geometry()) )
    return;

  // Writing into the model fires dataChanged -> updateChi2Chart -> markModelChanged; this guard
  //  makes that a no-op, so no auto-fit is triggered, and no undo step is made.
  const bool prev_applying = m_applyingFitResults;
  m_applyingFitResults = true;
  BOOST_SCOPE_EXIT( this_, prev_applying ){
    this_->m_applyingFitResults = prev_applying;
  } BOOST_SCOPE_EXIT_END
  UndoRedoManager::BlockUndoRedoInserts undo_blocker;

  if( !m_provisional )
  {
    m_provisional = std::make_unique<ProvisionalFitDisplay>();
    m_provisional->m_orig_sources = m_sourceModel->underlyingData();
    addStyleClass( "SsdProvisional" );
    m_chi2Plot->setAttributeValue( "data-prov-txt", WString::tr("ssd-fit-in-progress") );

    // A live (or phone) fit leaves the tool editable; the user's first click, key or focus in it,
    //  other than on the chart, calls stopProvisionalDisplay() before that event is processed.
    if( m_lastFitWasAuto || (m_specViewer && m_specViewer->isPhone()) )
      doJavaScript( "(function(){"
                      "const el=" + jsRef() + ";"
                      "if(!el) return;"
                      "el.ssdProvArmed=true;"
                      "if(el.ssdProvLsn) return;"
                      "el.ssdProvLsn=function(e){"
                        "if(!el.ssdProvArmed) return;"
                        "const c=" + m_chi2Plot->jsRef() + ";"
                        "if(c && c.contains(e.target)) return;"
                        "el.ssdProvArmed=false;"
                        + m_provisionalInteractionJS->createCall( {} ) + ";"
                      "};"
                      "['mousedown','touchstart','keydown','focusin'].forEach(function(t){"
                        "el.addEventListener(t,el.ssdProvLsn,true);"
                      "});"
                    "})();" );
  }

  ProvisionalFitDisplay &rec = *m_provisional;
  rec.m_shown = prov;

  // The writes below emit signals; defensively, stop if a handler dropped the record (e.g., by
  //  serializing, which restores the pre-fit values).
  const auto record_gone = [this,&rec]() -> bool { return (m_provisional.get() != &rec); };

  // Best effort: dont overwrite a field the user may be typing in (Wt only knows the focus as of the
  //  last client event).
  const auto focus_within = []( const WWidget * const ancestor ) -> bool {
    for( const WWidget *w = wApp->focusedWidget(); ancestor && w; w = w->parent() )
    {
      if( w == ancestor )
        return true;
    }
    return false;
  };

  // Sources: only the values change, so fit-flag changes stay as they are.
  if( !focus_within( m_nuclideDisplay ) )
  {
    vector<ShieldingSourceFitCalc::SourceFitDef> rows = m_sourceModel->underlyingData();
    for( ShieldingSourceFitCalc::SourceFitDef &row : rows )
    {
      for( const ShieldingSourceFitCalc::SourceFitDef &src : prov->fit_src_info )
      {
        if( src.nuclide != row.nuclide )
          continue;
        row.activity = src.activity;
        row.age = src.age;
        row.activityUncertainty.reset();
        row.ageUncertainty.reset();
        row.ageLowerLimit.reset();
      }
    }//for( loop over source rows )

    m_sourceModel->setUnderlyingData( rows );
    if( record_gone() )
      return;
    rec.m_written_sources = m_sourceModel->underlyingData();
  }//if( user not in a nuclide field )

  for( size_t i = 0; i < selects.size(); ++i )
  {
    if( record_gone() )
      return;

    ShieldingSelect * const select = selects[i];
    const ShieldingSourceFitCalc::FitShieldingInfo &fit = prov->final_shieldings[i];
    if( select->isGenericMaterial() != fit.m_isGenericMaterial )
      continue;

    if( fit.m_isGenericMaterial )
    {
      const double ad_units = PhysicalUnits::gram / PhysicalUnits::cm2;
      if( fit.m_fitDimensions[0] && !select->m_atomicNumberEdit->hasFocus() )
        rec.set_float( select->m_atomicNumberEdit, static_cast<float>(fit.m_dimensions[0]) );
      if( fit.m_fitDimensions[1] && !select->m_arealDensityEdit->hasFocus() )
        rec.set_float( select->m_arealDensityEdit, static_cast<float>(fit.m_dimensions[1] / ad_units) );
    }else
    {
      WLineEdit *edits[3] = { nullptr, nullptr, nullptr };
      switch( fit.m_geometry )
      {
        case GeometryType::Spherical:
          edits[0] = select->m_thicknessEdit;
          break;
        case GeometryType::CylinderEndOn:
        case GeometryType::CylinderSideOn:
          edits[0] = select->m_cylRadiusEdit;
          edits[1] = select->m_cylLengthEdit;
          break;
        case GeometryType::Rectangular:
          edits[0] = select->m_rectWidthEdit;
          edits[1] = select->m_rectHeightEdit;
          edits[2] = select->m_rectDepthEdit;
          break;
        case GeometryType::NumGeometryType:
          break;
      }//switch( fit.m_geometry )

      for( size_t dim = 0; dim < 3; ++dim )
      {
        if( edits[dim] && fit.m_fitDimensions[dim] && !edits[dim]->hasFocus() )
          rec.set_length( edits[dim], PhysicalUnits::printToBestLengthUnits( fit.m_dimensions[dim] ) );
      }
    }//if( generic ) / else

    // Trace source activities are shown in the shielding.
    for( const ShieldingSourceFitCalc::SourceFitDef &src : prov->fit_src_info )
    {
      if( (src.sourceType != ShieldingSourceFitCalc::ModelSourceType::Trace)
         || !select->isTraceSourceForNuclide( src.nuclide ) )
        continue;

      Wt::WLineEdit * const act_edit = select->traceSourceActivityEdit( src.nuclide );
      if( act_edit && act_edit->hasFocus() )
        continue;  //don't overwrite what the user is typing

      auto pos = std::find_if( begin(rec.m_traces), end(rec.m_traces),
                               [select,&src]( const ProvisionalFitDisplay::TraceValue &v ){
                                 return (v.select.get() == select) && (v.nuc == src.nuclide);
                               } );
      if( pos == end(rec.m_traces) )
      {
        ProvisionalFitDisplay::TraceValue value;
        value.select = select;
        value.edit = act_edit;
        value.nuc = src.nuclide;
        if( act_edit )
          act_edit->addStyleClass( "SsdProvisionalVal" );
        value.orig = select->traceSourceTotalActivity( src.nuclide );
        for( const ShieldingSourceFitCalc::SourceFitDef &orig : rec.m_orig_sources )
        {
          if( (orig.nuclide == src.nuclide) && orig.activityUncertainty.has_value() )
            value.orig_uncert = *orig.activityUncertainty;
        }
        rec.m_traces.push_back( value );
        pos = end(rec.m_traces) - 1;
      }//if( first write to this trace source )

      select->setTraceSourceTotalActivity( src.nuclide, src.activity, -1.0, false );
      if( record_gone() )
        return;
      pos->written = select->traceSourceTotalActivity( src.nuclide );
    }//for( loop over sources )
  }//for( loop over shieldings )

  // Show the provisional chart directly, rather than recomputing one from the GUI.
  supersedeChartEval();
  m_chi2Plot->setData( *prov );
  m_chi2ChartNeedsUpdating = false;
}//void showProvisionalFitValues(...)


void ShieldingSourceDisplay::restorePreFitValues()
{
  if( !m_provisional )
    return;

  const std::unique_ptr<ProvisionalFitDisplay> rec = std::move( m_provisional );
  typedef ProvisionalFitDisplay PFD;

  const bool prev_applying = m_applyingFitResults;
  m_applyingFitResults = true;
  BOOST_SCOPE_EXIT( this_, prev_applying ){
    this_->m_applyingFitResults = prev_applying;
  } BOOST_SCOPE_EXIT_END
  UndoRedoManager::BlockUndoRedoInserts undo_blocker;

  removeStyleClass( "SsdProvisional" );
  doJavaScript( "{const el=" + jsRef() + "; if(el) el.ssdProvArmed=false;}" );

  // Each value is put back only if it is still what we wrote.
  if( !rec->m_written_sources.empty() )
  {
    bool changed = false;
    vector<ShieldingSourceFitCalc::SourceFitDef> rows = m_sourceModel->underlyingData();
    for( ShieldingSourceFitCalc::SourceFitDef &row : rows )
    {
      const ShieldingSourceFitCalc::SourceFitDef *written = nullptr, *orig = nullptr;
      for( const ShieldingSourceFitCalc::SourceFitDef &w : rec->m_written_sources )
        written = (w.nuclide == row.nuclide) ? &w : written;
      for( const ShieldingSourceFitCalc::SourceFitDef &o : rec->m_orig_sources )
        orig = (o.nuclide == row.nuclide) ? &o : orig;

      if( !written || !orig
         || !PFD::same_value( row.activity, written->activity )
         || !PFD::same_value( row.age, written->age ) )
        continue;

      row.activity = orig->activity;
      row.activityUncertainty = orig->activityUncertainty;
      row.age = orig->age;
      row.ageUncertainty = orig->ageUncertainty;
      row.ageLowerLimit = orig->ageLowerLimit;
      changed = true;
    }//for( loop over source rows )

    if( changed )
      m_sourceModel->setUnderlyingData( rows );
  }//if( we wrote any sources )

  for( const PFD::LengthValue &value : rec->m_lengths )
  {
    if( !value.edit )
      continue;
    value.edit->removeStyleClass( "SsdProvisionalVal" );
    if( value.edit->text() == value.written )
      value.edit->setText( value.orig );
  }

  for( const PFD::FloatValue &value : rec->m_floats )
  {
    if( !value.edit )
      continue;
    value.edit->removeStyleClass( "SsdProvisionalVal" );
    if( PFD::same_value( value.edit->value(), value.written ) )
      value.edit->setValue( value.orig );
  }

  for( const PFD::TraceValue &value : rec->m_traces )
  {
    if( value.edit )
      value.edit->removeStyleClass( "SsdProvisionalVal" );

    try
    {
      if( value.select && value.select->isTraceSourceForNuclide( value.nuc )
         && PFD::same_value( value.select->traceSourceTotalActivity( value.nuc ), value.written ) )
        value.select->setTraceSourceTotalActivity( value.nuc, value.orig, value.orig_uncert, false );
    }catch( std::exception &e )
    {
      cerr << "restorePreFitValues: trace source: " << e.what() << endl;
    }
  }//for( loop over trace sources )

  // The chart is recomputed from the (restored) GUI, unless fit results are applied next.
  m_chi2ChartNeedsUpdating = true;
  scheduleRender();
}//void restorePreFitValues()


void ShieldingSourceDisplay::stopProvisionalDisplay()
{
  if( !m_fitInProgress )
    return;

  m_provisionalStopped = true;
  restorePreFitValues();
}//void stopProvisionalDisplay()


void ShieldingSourceDisplay::updateGuiWithModelFitResults( std::shared_ptr<ShieldingSourceFitCalc::ModelFitResults> results )
{
  WApplication *app = wApp;
  WApplication::UpdateLock applock( app );

  if( !applock )
  {
    // Shouldnt ever get here
    cerr << "Failed to get application lock!" << endl;
    return;
  }

  // Make sure we trigger a app update
  BOOST_SCOPE_EXIT(app){
    if( app )
      app->triggerUpdate();
  } BOOST_SCOPE_EXIT_END

  // Writing the fit results back into the model below fires dataChanged -> updateChi2Chart ->
  //  markModelChanged; this guard makes markModelChanged() a no-op so applying results can't
  //  re-trigger an auto-fit.  Cleared on every exit path (including early returns).
  bool * const applyingFlag = &m_applyingFitResults;
  *applyingFlag = true;
  BOOST_SCOPE_EXIT(applyingFlag){
    *applyingFlag = false;
  } BOOST_SCOPE_EXIT_END

  // For live/auto fits, suppress the per-fit undo step: a debounced live fit fires repeatedly and
  //  would otherwise flood the undo stack.  Blocking inserts *before* constructing
  //  state_undo_creator makes its ctor see canAddUndoRedoNow()==false, so it captures no
  //  pre-state and its dtor adds no step.  (Declared first so it outlives state_undo_creator.)
  std::unique_ptr<UndoRedoManager::BlockUndoRedoInserts> block_auto_undo;
  if( m_lastFitWasAuto )
  {
    UndoRedoManager * const undoRedo = UndoRedoManager::instance();
    if( undoRedo )
      block_auto_undo = std::make_unique<UndoRedoManager::BlockUndoRedoInserts>();
  }

  // Put the pre-fit values back first, so the undo step below records them (not in-progress
  //  values) as the "before" state, and a failed or cancelled fit leaves the original values.
  restorePreFitValues();

  // A live fit whose model the user changed while it ran is stale, and its relaunch is pending (the
  //  debounce timer is running) - applying it would overwrite the user's edit.
  if( m_lastFitWasAuto && m_modelChangedDuringFit )
  {
    {
      std::lock_guard<std::mutex> lock( m_currentFitFcnMutex );
      m_currentFitFcn.reset();
    }
    m_modelNeedsFit = true;
    setWidgetStateForFitBeingDone();
    return;
  }//if( stale live fit )

  ShieldSourceChange state_undo_creator( this, "Fit activity/shielding" );

  assert( results );

  // Cache the fit results for HTML log display
  m_lastFitResults = results;

  // Reset the dimension-consistency notice; the post-fit consistency check (updateChi2ChartActual)
  //  re-sets it if needed, and it is folded into the fit warnings near the end of this function.
  m_dimConsistencyMsg.clear();


  setWidgetStateForFitBeingDone();
  
  std::lock( results->m_mutex, m_currentFitFcnMutex );
  std::lock_guard<std::mutex> result_lock( results->m_mutex, std::adopt_lock );
  std::lock_guard<std::mutex> lock( m_currentFitFcnMutex, std::adopt_lock );
  
  const ShieldingSourceFitCalc::ModelFitResults::FitStatus status = results->successful;
  const vector<ShieldingSourceFitCalc::ShieldingInfo> &initial_shieldings = results->initial_shieldings;
  const vector<ShieldingSourceFitCalc::FitShieldingInfo> &final_shieldings = results->final_shieldings;
  const vector<double> &paramValues = results->paramValues;
  const vector<double> &paramErrors = results->paramErrors;
  const vector<string> &errormsgs = results->errormsgs;
  
  assert( (status != ShieldingSourceFitCalc::ModelFitResults::FitStatus::Final)
         || (initial_shieldings.size() == final_shieldings.size()) );
  
  if( !m_currentFitFcn )
  {
    passMessage( "Programming Logic Error - received model fit results at an invalid time.", WarningWidget::WarningMsgHigh );
#if( PERFORM_DEVELOPER_CHECKS )
    log_developer_error( __func__, "Programming Logic Error - received model fit results at an invalid time." );
#endif
    return;
  }//if( !m_currentFitFcn )
  
  vector<ShieldingSelect *> gui_shieldings;
  for( WWidget *widget : m_shieldingSelects->children() )
  {
    ShieldingSelect *select = dynamic_cast<ShieldingSelect *>(widget);
    if( select )
      gui_shieldings.push_back( select );
  }//for( WWidget *widget : m_shieldingSelects->children() )
  
  
  if( initial_shieldings.size() != gui_shieldings.size() )
  {
    passMessage( "Programming Logic Error - number of shieldings have changed from "
                + std::to_string(initial_shieldings.size())
                + " to "
                + std::to_string(gui_shieldings.size())
                , WarningWidget::WarningMsgHigh );
#if( PERFORM_DEVELOPER_CHECKS )
    log_developer_error( __func__, "Programming Logic Error - number of shieldings changed - fit results when model was no longer valid." );
#endif
    m_currentFitFcn.reset();
    return;
  }//if( initial_shieldings.size() != gui_shieldings.size() )

  // The random-summing result: a fit time becomes the entered value (so the next fit starts there,
  //  and it is saved), and is shown in the option's row.  Done after the checks above, so the
  //  results of a fit that no longer matches the model are not used.
  m_randomSumLastResultTxt = WString();
  if( results->random_sum && (results->successful == ShieldingSourceFitCalc::ModelFitResults::FitStatus::Final) )
  {
    const ShieldingSourceFitCalc::RandomSumResults &rs = *results->random_sum;
    const double us = 1.0E-6 * PhysicalUnits::second;
    const string time_str = (rs.resolving_time_uncert > 0.0)
              ? PhysicalUnits::printValueWithUncertainty( rs.resolving_time / us, rs.resolving_time_uncert / us, 2 )
              : SpecUtils::printCompact( rs.resolving_time / us, 3 );
    m_randomSumLastResultTxt = WString::tr( rs.time_was_fit ? "ssd-random-sum-result-fit" : "ssd-random-sum-result-fixed" )
                                 .arg( WString::fromUTF8(time_str) )
                                 .arg( WString::fromUTF8( SpecUtils::printCompact( 100.0*rs.loss_fraction, 2 ) ) );
    // Only if the settings are still the ones the fit ran with: a live fit can finish after the user
    //  changed them, and must not overwrite what they entered.
    if( rs.time_was_fit && (results->options.random_sum == m_randomSumSpec) )
    {
      ShieldingSourceFitCalc::RandomSumSpec spec = m_randomSumSpec;
      spec.resolving_time = rs.resolving_time;
      const WString result_txt = m_randomSumLastResultTxt;
      setRandomSumSpec( spec );
      m_randomSumLastResultTxt = result_txt;
    }
  }//if( results->random_sum )
  updateRandomSumDisplay();
  
#if( PERFORM_DEVELOPER_CHECKS || BUILD_AS_UNIT_TEST_SUITE )
  for( size_t i = 0; i < initial_shieldings.size(); ++i )
  {
    const ShieldingSourceFitCalc::ShieldingInfo now_info = gui_shieldings[i]->toShieldingInfo();
    const ShieldingSourceFitCalc::ShieldingInfo orig_info = initial_shieldings[i];
    
    try
    {
      ShieldingSourceFitCalc::ShieldingInfo::equalEnough( now_info, orig_info );
    }catch( std::exception &e )
    {
      // This is a developer diagnostic (e.g., can trip for a shielding left with no material
      //  selected); log it, but do NOT assert(0)/abort - crashing the whole app on a user's
      //  "Perform Model Fit" is far worse than applying results, and release builds (where this
      //  whole block is compiled out) proceed anyway.
      cerr << "shieldings changed: " << e.what() << endl;
#if( PERFORM_DEVELOPER_CHECKS )
      log_developer_error( __func__, ("shieldings changed during fit (continuing anyway): "
                                      + string(e.what())).c_str() );
#endif
    }//try / catch
  }//for( size_t i = 0; i < initial_shieldings.size(); ++i )
#endif
  
  
  switch( status )
  {
    case ShieldingSourceFitCalc::ModelFitResults::FitStatus::TimedOut:
      // TODO: check if best fit Chi2 is better than current, and if so, use new values, if available.
      //       Note that the chi2 on the chart is sqrt(results->chi2) / number_peaks
      
    case ShieldingSourceFitCalc::ModelFitResults::FitStatus::UserCancelled:
    case ShieldingSourceFitCalc::ModelFitResults::FitStatus::InvalidOther:
    {
      string msg = "<b>" + WString::tr("ssd-fit-failed").toUTF8() + "</b>.";
      for( auto &s : errormsgs )
        msg += "<div>&nbsp;&nbsp;" + s + "</div>";

      setFitMessage( WString::fromUTF8(msg), FitMsgType::Error );

      m_currentFitFcn.reset();
      return;
    }//
     
    case ShieldingSourceFitCalc::ModelFitResults::FitStatus::InterMediate:
    {
      passMessage( "Intermediate Fit status not handled yet.", WarningWidget::WarningMsgHigh );
      return;
    }//case ModelFitResults::FitStatus::InterMediate:
      
    case ShieldingSourceFitCalc::ModelFitResults::FitStatus::Final:
      break;
  }//switch( status )
  
  
  // Collect non-fatal fit warnings + lower-level fit messages now, but defer showing them until
  //  after the post-fit consistency check has run (in updateChi2ChartActual, below) so its
  //  informational notice - e.g. shielding scaled to fit inside the detector distance - is folded
  //  in and they all appear together in the dedicated inline area at once (replaces the old toast).
  //  results->warnings holds the curated warnings (poor average deviation, x-ray peaks, ...) from
  //  fill_fit_results; errormsgs holds lower-level fit messages.  The phone fit bar's warning pill
  //  reads results->warnings directly, so the dimension notice is appended to it too, below.
  vector<string> shown_msgs = results->warnings;
  shown_msgs.insert( shown_msgs.end(), errormsgs.begin(), errormsgs.end() );

  try
  {
    const size_t nshieldings = gui_shieldings.size();
    assert( gui_shieldings.size() == final_shieldings.size() );
    if( gui_shieldings.size() != final_shieldings.size() )
      throw logic_error( "Number of shieldings changed during fitting - should not happen." );
    
    // First we'll update mass-fractions of self-attenuating sources, if we were fitting any of them
    for( size_t shielding_index = 0; shielding_index < nshieldings; ++shielding_index )
    {
      ShieldingSelect *select = gui_shieldings[shielding_index];
      assert( select );

      if( select->isGenericMaterial() )
        continue;

      shared_ptr<const Material> usrmaterial = select->material();
      if( !usrmaterial )  //e.g., a material shielding with no material selected - just skip it
        continue;

      // Ask by shielding index, not by material identity: the widget may hold a different Material
      //  object than the fit started with (e.g., the user edited its density during a live fit).
      const bool calcFitMassFrac = m_currentFitFcn->hasVariableMassFraction( shielding_index );
      if( calcFitMassFrac != select->fitForAnyMassFractions() )
      {
        throw logic_error( "GUI fit mass fraction for material '" + usrmaterial->name
                                 + "' doesn't match calculation fit mass fraction status." );
      }
      
      if( !calcFitMassFrac )
        continue;
      
      
      const map<const SandiaDecay::Element *,vector<const SandiaDecay::Nuclide *>> fit_el_to_nucs
                                    = m_currentFitFcn->nuclideFittingMassFracFor( shielding_index );
                                  
      const vector<const SandiaDecay::Element *> fitOtherEls
                                = m_currentFitFcn->elementsFittingOtherFracFor( shielding_index );
      
      vector<const SandiaDecay::Nuclide *> guiNucsFittingFrac;
      vector<const SandiaDecay::Element *> guiElFittingOtherFrac;
      
      const map<const SandiaDecay::Element *,vector<ShieldingSelect::NucMasFrac>> all_gui_self_atten
                                                             = select->sourceNuclideMassFractions();
      for( const auto &el_nucs : all_gui_self_atten )
      {
        const SandiaDecay::Element * const this_el = el_nucs.first;
        assert( this_el );
        if( !this_el )
          continue;
        
        for( const ShieldingSelect::NucMasFrac &nuc_mass_frac : el_nucs.second )
        {
          const SandiaDecay::Nuclide * const this_nuc = get<0>(nuc_mass_frac);
          const double this_frac = get<1>(nuc_mass_frac);
          const bool this_fit = get<2>(nuc_mass_frac);
          
          if( this_fit )
          {
            if( this_nuc )
              guiNucsFittingFrac.push_back( this_nuc );
            else
              guiElFittingOtherFrac.push_back( this_el );
          }//if( this_fit )
        }//for( const ShieldingSelect::NucMasFrac &nuc_mass_frac : all_gui_self_atten )
      }//for( const auto &el_nucs : all_gui_self_atten )
      
      vector<const SandiaDecay::Nuclide *> fitnucs; //Will not include "other" non-srce components
      // Since not all self-attenuating nuclides will have mass-fractions fit for, we will remove
      //  the ones we are fitting for from this next variable, to get down to what we want.
      vector<const SandiaDecay::Nuclide *> selfAttenNotFitNucs
                                      = m_currentFitFcn->selfAttenuatingNuclides( shielding_index );
      for( const auto &el_nucs : fit_el_to_nucs )
      {
        for( const SandiaDecay::Nuclide * nuc : el_nucs.second )
        {
          if( nuc )
            fitnucs.push_back( nuc );
          const auto new_end = std::remove(begin(selfAttenNotFitNucs), end(selfAttenNotFitNucs), nuc);
          selfAttenNotFitNucs.erase( new_end, end(selfAttenNotFitNucs) );
        }//for( const SandiaDecay::Nuclide * nuc : el_nucs.second )
      }//for( const auto &el_nucs : fitnucs )
      
      
      //We'll do some sanity checks to make sure the model we fit is consistent with the GUI - which
      //  it should always be
      if( fitnucs.size() != guiNucsFittingFrac.size() )  //never expect this to happen
        throw logic_error( "Number of calc self-atten nuclides does not equal num GUI self-atten nucs." );
        
      if( fitOtherEls.size() != guiElFittingOtherFrac.size() ) //never expect this to happen
        throw logic_error( "Number of non-source element being fit does not equal the GUI." );
      
      for( const SandiaDecay::Nuclide *nuc : fitnucs )
      {
        assert( nuc );
        if( !nuc )
          throw logic_error( "Null nuclide in fit result." );
        
        const auto pos = std::find( begin(guiNucsFittingFrac), end(guiNucsFittingFrac), nuc );
        if( pos == end(guiNucsFittingFrac) )
          throw logic_error( "The fit and GUI nuclides are not equal." ); //never expect this to happen
      }//for( const SandiaDecay::Nuclide *nuc : fitnucs )
      
      for( const SandiaDecay::Element *el : fitOtherEls )
      {
        assert( el );
        if( !el )
          throw logic_error( "Null element in fit result." );
        
        const auto pos = std::find( begin(guiElFittingOtherFrac), end(guiElFittingOtherFrac), el );
        if( pos == end(guiElFittingOtherFrac) )
          throw logic_error( "The fit and GUI other element components are not equal." ); //never expect this to happen
        
        //Make sure elements have at least one nuclide matching them.
        size_t num_nucs_of_el = 0;
        for( const SandiaDecay::Nuclide *nuc : fitnucs )
          num_nucs_of_el += (nuc->atomicNumber == el->atomicNumber);
        
        if( num_nucs_of_el < 1 )
          throw logic_error( "Element " + el->symbol + " fit non-source component, but didnt have"
                              " any source nuclides of this element." );
      }//for( const SandiaDecay::Element *el : fitOtherEls )

      
      map<short int,double> prefitsums, postfitsums; //atomic number to sum
      
      // The double is a fundamental type, so they would be initialized to 0.0 the first time
      //  they are accessed, but this makes me queasy, so we'll explicitly do it
      for( const SandiaDecay::Nuclide *nuc : fitnucs )
      {
        prefitsums[nuc->atomicNumber] = 0.0;
        postfitsums[nuc->atomicNumber] = 0.0;
      }

      const map<const SandiaDecay::Element *,vector<tuple<const SandiaDecay::Nuclide *,double,bool>>>
          guiMassFracs = select->sourceNuclideMassFractions();
      
      for( const auto &el_nucs : guiMassFracs )
      {
        const SandiaDecay::Element * const el = el_nucs.first;
        assert( el );
        if( !el )
          throw std::logic_error( "nullptr Element???" );
        
        for( const tuple<const SandiaDecay::Nuclide *,double,bool> &nuc_frac_fit : el_nucs.second )
        {
          if( get<2>(nuc_frac_fit) )
            prefitsums[el->atomicNumber] += get<1>(nuc_frac_fit);
        }//for( const auto &nuc_frac_fit : guiMassFracs )
      }//for( const auto &el_nucs : guiMassFracs )
      
      const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
      map<const SandiaDecay::Element *,vector<ShieldingSelect::MassFracInfo>> fitMassFracs;
      
      for( const auto &el_nucs : fit_el_to_nucs )
      {
        const SandiaDecay::Element * const el = el_nucs.first;
        assert( el );
        
        for( const SandiaDecay::Nuclide * nuc : el_nucs.second )
        {
          double frac, uncert;
          m_currentFitFcn->massFractionOfElement( frac, uncert, shielding_index, nuc, el, paramValues, paramErrors );
          
          postfitsums[el->atomicNumber] += frac;
          const bool isFit = nuc ? m_currentFitFcn->isVariableMassFraction( shielding_index, nuc )
                                 : m_currentFitFcn->isVariableOtherMassFraction( shielding_index, el );
          
          ShieldingSelect::MassFracInfo info;
          info.m_nuclide = nuc;
          info.m_fraction = frac;
          info.m_frac_uncert = uncert;
          info.m_fit_mass_frac = isFit;
          info.m_use_as_source = true;
          
          fitMassFracs[el].push_back( info );
        }//for( const SandiaDecay::Nuclide * nuc : el_nucs.second )
      }//for( const auto &el_nucs : fit_el_to_nucs )
      
      for( const SandiaDecay::Element *el : fitOtherEls )
      {
        double frac, uncert;
        const SandiaDecay::Nuclide * const nuc = nullptr;
        
        m_currentFitFcn->massFractionOfElement( frac, uncert, shielding_index, nuc, el,
                                      paramValues, paramErrors );
      
        postfitsums[el->atomicNumber] += frac;
        
        ShieldingSelect::MassFracInfo info;
        info.m_nuclide = nuc;
        info.m_fraction = frac;
        info.m_frac_uncert = uncert;
        info.m_fit_mass_frac = true;
        info.m_use_as_source = true;
        
        fitMassFracs[el].push_back( info );
      }//for( const SandiaDecay::Element *el : fitOtherEls )
      
      for( const SandiaDecay::Nuclide *nuc : selfAttenNotFitNucs )
      {
        const SandiaDecay::Element * const el = db->element( nuc->atomicNumber );
        assert( el );
        
        const double frac = m_currentFitFcn->massFractionOfElement( shielding_index, nuc, paramValues );
        
        ShieldingSelect::MassFracInfo info;
        info.m_nuclide = nuc;
        info.m_fraction = frac;
        info.m_frac_uncert = 0.0;
        info.m_fit_mass_frac = false;
        info.m_use_as_source = true;
        
        fitMassFracs[el].push_back( info );
      }//for( const SandiaDecay::Nuclide *nuc : selfAttenNotFitNucs )
      
      
      select->setMassFractions( fitMassFracs );
      
      assert( postfitsums.size() == prefitsums.size() );
      
      for( const auto &el_sum : prefitsums )
      {
        short int atomic_number = el_sum.first;
        assert( postfitsums.count(atomic_number) );
        if( !postfitsums.count(atomic_number) )
          throw logic_error( "postfitsums is missing an entry prefitsum has." );
        
        const double prefitsum = el_sum.second;
        const double sumfracs = postfitsums[atomic_number];
        
        const double frac_diff = fabs(sumfracs - prefitsum);
        assert( fabs(frac_diff) < 1.0E-5*std::max(sumfracs,prefitsum) );
        
        if( (frac_diff > 1.0E-12) && ((frac_diff/std::max(sumfracs,prefitsum)) > 1.0E-5) ) //limits chosen arbitrarily
          throw logic_error( "Mass fraction for of self-atten src atomic number " + std::to_string(atomic_number)
                            + " should be " + to_string(prefitsum) + " but calculation yielded "
                            + to_string(sumfracs) );
      }//for( const auto &el_sum : prefitsums )
    }//for( int i = 0; i < nshieldings; ++i )
    
    
    // Next we'll update shielding thicknesses, as this could affect setting trace source values
    for( int i = 0; i < nshieldings; ++i )
    {
      ShieldingSelect *select = gui_shieldings[i];
      if( select->isGenericMaterial() )
      {
        const double adUnits = PhysicalUnits::gram / PhysicalUnits::cm2;
        const double an = m_currentFitFcn->atomicNumber( i, paramValues );
        const double ad = m_currentFitFcn->arealDensity( i, paramValues ) / adUnits;
        
        select->m_atomicNumberEdit->setValue( static_cast<float>(an) );
        select->m_arealDensityEdit->setValue( static_cast<float>(ad) );
      }else
      {
        
        assert( geometry() == m_currentFitFcn->geometry() );
        if( geometry() != m_currentFitFcn->geometry() )
          throw runtime_error( "Geometry somehow changed during fitting process" );
        
        auto setEditTxt = []( WLineEdit *edit, const double val, const double err ){
          WString txt;
          if( err > 0.0 )
            txt = PhysicalUnits::printToBestLengthUnits( val, err );
          else
            txt = PhysicalUnits::printToBestLengthUnits( val );
          
          edit->setText( txt );
        };//setEditTxt lambda
        
        
        switch( geometry() )
        {
          case GeometryType::Spherical:
          {
            const double thickness = final_shieldings[i].m_dimensions[0];
            const double thicknessErr = final_shieldings[i].m_dimensionUncerts[0];
            assert( thickness == m_currentFitFcn->sphericalThickness(i, paramValues) );
            assert( std::max(0.0,thicknessErr) == std::max(0.0,m_currentFitFcn->sphericalThickness(i,paramErrors)) );
            
            //const double thickness = m_currentFitFcn->sphericalThickness( i, paramValues );
            //const double thicknessErr = m_currentFitFcn->sphericalThickness( i, paramErrors );
            
            setEditTxt( select->m_thicknessEdit, thickness, thicknessErr );
            
            break;
          }//case GeometryType::Spherical:
            
          case GeometryType::CylinderEndOn:
          case GeometryType::CylinderSideOn:
          {
            const double dr = final_shieldings[i].m_dimensions[0];
            const double drErr = final_shieldings[i].m_dimensionUncerts[0];
            assert( dr == m_currentFitFcn->cylindricalRadiusThickness( i, paramValues ) );
            
            //const double dr = m_currentFitFcn->cylindricalRadiusThickness( i, paramValues );
            //const double drErr = m_currentFitFcn->cylindricalRadiusThickness( i, paramErrors );
            
            setEditTxt( select->m_cylRadiusEdit, dr, drErr );
            
            const double dz = final_shieldings[i].m_dimensions[1];
            const double dzErr = final_shieldings[i].m_dimensionUncerts[1];
            assert( dz == m_currentFitFcn->cylindricalLengthThickness( i, paramValues ) );
            
            //const double dz = m_currentFitFcn->cylindricalLengthThickness( i, paramValues );
            //const double dzErr = m_currentFitFcn->cylindricalLengthThickness( i, paramErrors );
            setEditTxt( select->m_cylLengthEdit, dz, dzErr );
            
            break;
          }//case GeometryType::CylinderEndOn or CylinderSideOn:
            
            
          case GeometryType::Rectangular:
          {
            const double dw = final_shieldings[i].m_dimensions[0];
            const double dwErr = final_shieldings[i].m_dimensionUncerts[0];
            assert( dw == m_currentFitFcn->rectangularWidthThickness( i, paramValues ) );
            
            //const double dw = m_currentFitFcn->rectangularWidthThickness( i, paramValues );
            //const double dwErr = m_currentFitFcn->rectangularWidthThickness( i, paramErrors );
            setEditTxt( select->m_rectWidthEdit, dw, dwErr );
            
            const double dh = final_shieldings[i].m_dimensions[1];
            const double dhErr = final_shieldings[i].m_dimensionUncerts[1];
            assert( dh == m_currentFitFcn->rectangularHeightThickness( i, paramValues ) );
            
            //const double dh = m_currentFitFcn->rectangularHeightThickness( i, paramValues );
            //const double dhErr = m_currentFitFcn->rectangularHeightThickness( i, paramErrors );
            setEditTxt( select->m_rectHeightEdit, dh, dhErr );
            
            const double dd = final_shieldings[i].m_dimensions[2];
            const double ddErr = final_shieldings[i].m_dimensionUncerts[2];
            assert( dd == m_currentFitFcn->rectangularDepthThickness( i, paramValues ) );
            
            //const double dd = m_currentFitFcn->rectangularDepthThickness( i, paramValues );
            //const double ddErr = m_currentFitFcn->rectangularDepthThickness( i, paramErrors );
            setEditTxt( select->m_rectDepthEdit, dd, ddErr );
            
            break;
          }//case GeometryType::Rectangular:
            
          case GeometryType::NumGeometryType:
            assert( 0 );
            break;
        }//switch( geometry() )
        
        
        //        const double volume = (PhysicalUnits::pi*4.0/3.0) * ( pow(radius + thickness,3) - pow(radius,3) );
        //        const double density = select->material()->density;
        //        cerr << "From Geometry, material " << select->material()->name << " has "
        //             << "mass " << (volume*density)/PhysicalUnits::gram << " g" << endl;
        //        radius += thickness;
      }//if( genericMaterial ) / else
    }//for( size_t i = 0; i < shieldings.size(); ++i )
    

    
    // Finally we'll set activities and ages
    assert( results->fit_src_info.size() == m_sourceModel->underlyingData().size() );
    m_sourceModel->setUnderlyingData( results->fit_src_info );
    
    const size_t nnucs = m_currentFitFcn->numNuclides();
    
    // Go through and update trace source activities displayed in the shieldings
    for( const ShieldingSourceFitCalc::SourceFitDef &src : results->fit_src_info )
    {
      if( src.sourceType != ShieldingSourceFitCalc::ModelSourceType::Trace )
        continue;
      
      for( WWidget *widget : m_shieldingSelects->children() )
      {
        ShieldingSelect *select = dynamic_cast<ShieldingSelect *>(widget);
        if( select && select->isTraceSourceForNuclide(src.nuclide) )
        {
          select->setTraceSourceTotalActivity( src.nuclide, src.activity, src.activityUncertainty.value_or(-1.0), false );
          break;
        }
      }//for( WWidget *widget : m_shieldingSelects->children() )
    }//for( const ShieldingSourceFitCalc::SourceFitDef &src : results->fit_src_info )
    
    
    /*
    //Go through and set the ages and activities fit for
    for( int nucn = 0; nucn < static_cast<int>(nnucs); ++nucn )
    {
      // TODO: 20230712: do we need to set ShieldingSelect TraceSource activities? Its possible they got set in the setUnderlyingData(...) call
      //
      const SandiaDecay::Nuclide * const nuc = m_sourceModel->nuclide(nucn);
      const ShieldingSourceFitCalc::ModelSourceType sourceType = m_sourceModel->sourceType(nucn);
      
      //Even if we didnt explicitly fit for the activity parameter, we may still have effectively
      //  fit for the activity if we fit for any shielding dimensions, so rather than trying to
      //  detect when we may have effectively fit for activity, we'll just set for anything more
      //  then the most obvios "we didnt fit for it" sceneriou.
      bool effectivelyFitActivity = true;
      switch( sourceType )
      {
        case ShieldingSourceFitCalc::ModelSourceType::Point:
          effectivelyFitActivity = m_sourceModel->fitActivity(nucn);
          break;
          
        case ShieldingSourceFitCalc::ModelSourceType::Intrinsic:
          break;
          
        case ShieldingSourceFitCalc::ModelSourceType::Trace:
        {
          success = false;
          for( WWidget *widget : m_shieldingSelects->children() )
          {
            ShieldingSelect *select = dynamic_cast<ShieldingSelect *>(widget);
            
            if( select && select->isTraceSourceForNuclide(nuc) )
            {
              success = true;
              select->setTraceSourceTotalActivity( nuc, total_activity );
            }
          }//for( WWidget *widget : m_shieldingSelects->children() )
          
          break;
        }
      }//switch( sourceType )
          
      if( effectivelyFitActivity )
      {
        switch( sourceType )
        {
          case ShieldingSourceFitCalc::ModelSourceType::Point:
          case ShieldingSourceFitCalc::ModelSourceType::Intrinsic:
            break;
            
          case ShieldingSourceFitCalc::ModelSourceType::Trace:
          {
            
            break;
          }//case ShieldingSourceFitCalc::ModelSourceType::Trace:
        }//switch( m_sourceModel->sourceType(ison) )
        
        if( !success )
        {
          const string msg = "An invalid activity was calculated for " + nuc->symbol
          + ", other results may be invalid to";
          passMessage( msg, WarningWidget::WarningMsgHigh );
        }//if( we failed to set activity value. )
        
        
        try
        {
          const double activityUncert = m_currentFitFcn->totalActivityUncertainty( nuc, paramValues, paramErrors );
          
          if( activityUncert < FLT_EPSILON )
          {
            m_sourceModel->setData( actUncertIndex, Wt::cpp17::any() );
          }else
          {
            char actUncertStr[64] = { '\0' };
            snprintf( actUncertStr, sizeof(actUncertStr), "%f bq", (activityUncert/PhysicalUnits::becquerel) );
            
            success = m_sourceModel->setData( actUncertIndex, WString(actUncertStr) );
            if( !success )
            {
              const string msg = "Calculated activity uncertainty for " + nuc->symbol
              + " is invalid, other results may be invalid to.";
              passMessage( msg, WarningWidget::WarningMsgHigh );
            }//if( IsNan(p.second) || IsInf(p.second) )
          }//if( activity uncert < 0 ) / else
        }catch( std::exception &e )
        {
          const string msg = "Unexpected error calculating activity uncertainty for " + nuc->symbol
          + ": " + string(e.what());
          passMessage( msg, WarningWidget::WarningMsgHigh );
        }
      }else if( m_sourceModel->activityUncert(ison) >= 0.0 )
      {
        m_sourceModel->setData( actUncertIndex, Wt::cpp17::any() );
      }//if( effectivelyFitActivity )
    }//for( int ison = 0; ison < niso; ++ison )
    */
    
    
    updateChi2ChartActual( results );
    m_chi2ChartNeedsUpdating = false;
  }catch( std::exception &e )
  {
    passMessage( "Programming issue - caught exception: " + string(e.what())
                 + "<br />Application state may be suspect!", WarningWidget::WarningMsgHigh );
#if( PERFORM_DEVELOPER_CHECKS )
    log_developer_error( __func__, ("Programming Issue - caught exception: " + string(e.what())).c_str() );
#endif
  }//try / catch

  // Fold the post-fit dimension-consistency notice (set by updateChi2ChartActual, above) into the
  //  fit-warning list - in results->warnings so the phone fit-bar pill and reports pick it up, and
  //  in the inline message we compose now - then show everything together, or clear if nothing.
  if( !m_dimConsistencyMsg.empty() )
  {
    results->warnings.push_back( m_dimConsistencyMsg );
    shown_msgs.push_back( m_dimConsistencyMsg );
  }

  if( !shown_msgs.empty() )
  {
    string warn;
    for( const string &s : shown_msgs )
      warn += (warn.empty() ? string() : string("<br />")) + Wt::Utils::htmlEncode(s);  //(ex. "Geom & MC")
    warn += "<br />" + WString::tr("ssd-using-fit-anyway").toUTF8();
    setFitMessage( WString::fromUTF8(warn), FitMsgType::Warning );
  }else
  {
    clearFitMessage();
  }

  // The fit computed its back-decay values with the setting it started with; make them match the
  //  current setting (we already hold results->m_mutex, so must not call updateBackDecayDisplay()).
  sync_back_decay_results( *results, m_backDecaySpec,
                           (m_backDecaySpec.enabled && m_backDecayInputError.empty()) );

  // A successful fit means the showing results now match the model: clear the manual-mode
  //  "needs update" hint and refresh the button/pill to its idle state.
  m_modelNeedsFit = false;
  updateFitButtonState();

  // This function runs from the fit worker thread's post back into the session, so the client
  //  needs an explicit push for any of the above to be seen.
  wApp->triggerUpdate();

  m_currentFitFcn.reset();
}//void updateGuiWithModelFitResults( std::vector<double> paramValues, paramErrors )


std::shared_ptr<ShieldingSourceFitCalc::ModelFitResults> ShieldingSourceDisplay::doModelFit( const bool fitInBackground,
                                                                                           const bool checkForMissingBackPeaks,
                                                                                           const bool autoTriggered )
{
  // Clear any prior message; fit warnings/errors are shown in the dedicated inline area.
  clearFitMessage();

  // Supersede any in-flight fit up front (before any early-return validation), so a fit we are
  //  replacing is always invalidated: bump the epoch (its result is dropped by the gui_updater
  //  guard) and signal it to stop wasting CPU.  In manual mode the UI is locked while a fit runs,
  //  so there is never an in-flight fit here; this matters for live-mode cancel-and-relaunch.
  {
    std::lock_guard<std::mutex> lock( m_currentFitFcnMutex );
    if( m_currentFitLaunch )
      m_currentFitLaunch->cancel();
    m_currentFitLaunch.reset();
    if( m_currentFitFcn )
      m_currentFitFcn->cancelFit();
  }
  m_fitQueue->dropPending();   //a fit still waiting to start is superseded too
  const std::size_t launch_epoch = ++m_autoFitEpoch;

  // Put back any in-progress values of a fit being replaced, so they never become fit inputs (a fit's
  //  answer must not depend on when it was started).
  restorePreFitValues();
  m_modelChangedDuringFit = false;
  m_provisionalStopped = false;

  // Remember whether this launch was auto-triggered so updateGuiWithModelFitResults() can suppress
  //  the per-fit undo step (live fits debounce many times and would otherwise flood the stack).
  m_lastFitWasAuto = autoTriggered;

  // A material shielding with no material selected can't be fit (and trips internal
  //  consistency checks); flag it and don't start the fit.
  for( WWidget *w : m_shieldingSelects->children() )
  {
    ShieldingSelect * const select = dynamic_cast<ShieldingSelect *>( w );
    if( select && !select->isGenericMaterial() && !select->material() )
    {
      setFitMessage( WString::tr("ssd-err-empty-material"), FitMsgType::Error );
      return nullptr;
    }
  }//for( WWidget *w : m_shieldingSelects->children() )

  try
  {
    checkAndWarnZeroMassFraction();
  }catch( std::exception &e )
  {
    setFitMessage( WString::tr("ssd-err-fit-not-performed").arg(e.what()), FitMsgType::Error );
    return nullptr;
  }

  try
  {
    checkForMultipleGenericMaterials();
  }catch( exception &e )
  {
    setFitMessage( WString::tr("ssd-err-fit-not-performed").arg(e.what()), FitMsgType::Error );
    return nullptr;
  }//try / catch

  // An explicit fit is a user action; automatic (live-mode) fits alone dont make the model need saving.
  if( !autoTriggered )
    m_stateNeedsSaving = true;

  try
  {
    checkDistanceAndThicknessConsistent();
    // Give immediate feedback if the pre-fit consistency check adjusted dimensions (e.g. scaled the
    //  shielding to fit inside the detector distance); the post-fit results display re-surfaces it.
    if( !m_dimConsistencyMsg.empty() )
      setFitMessage( WString::tr("ssd-err-before-fit").arg(WString::fromUTF8(m_dimConsistencyMsg)), FitMsgType::Warning );
  }catch( exception &e )
  {
    setFitMessage( WString::tr("ssd-err-before-fit").arg(e.what()), FitMsgType::Warning );
  }//try / catch

  if( checkForMissingBackPeaks && m_backgroundPeakSub->isChecked() )
  {
    if( checkForMissingBackgroundPeaks( true ) )
      return nullptr;
  }//if( background subtract is checked )

  // The model is read from the GUI here.  For a fit in the background its chi2 function is built on
  //  the fit's thread, as that can take seconds (the cascade-summing scatter correction of a dense
  //  source); a blocking fit builds it here.
  Wt::WServer * const server = Wt::WServer::instance();
  const bool build_on_fit_thread = (fitInBackground && server);
  std::function<pair<shared_ptr<GammaInteractionCalc::ShieldingSourceChi2Fcn>,ShieldingSourceFitCalc::FitParameters>()> fcn_builder;
  shared_ptr<GammaInteractionCalc::ShieldingSourceChi2Fcn> chi2Fcn;
  auto inputPrams = make_shared<ShieldingSourceFitCalc::FitParameters>();
  
  try
  {
    fcn_builder = shieldingFitnessFcnBuilder();
    if( !build_on_fit_thread )
    {
      auto fcnAndPars = fcn_builder();
      chi2Fcn = fcnAndPars.first;
      *inputPrams = fcnAndPars.second;
    }
  }catch( std::exception &e )
  {
    
    setFitMessage( WString::tr("ssd-err-couldnt-make-chi2-fcn").arg(e.what()), FitMsgType::Error );
    return nullptr;
  }//try / catch

  setWidgetStateForFitStarting( autoTriggered );

  //Need to disable "All Peaks", Detector, Distance, and "Material", and "Generic"

  const shared_ptr<FitLaunch> launch = make_shared<FitLaunch>();
  launch->setFcn( chi2Fcn );
  {
    std::lock_guard<std::mutex> lock( m_currentFitFcnMutex );
    m_currentFitFcn = chi2Fcn;  //null until its results arrive, for a fit in the background
    m_currentFitLaunch = launch;
  }

  auto results = make_shared<ShieldingSourceFitCalc::ModelFitResults>();
  results->successful = ShieldingSourceFitCalc::ModelFitResults::FitStatus::InvalidOther;

  auto progress = std::make_shared<ShieldingSourceFitCalc::ModelFitProgress>();
  // Best-so-far values are only shown for background fits (a blocking fit can't show them anyway).
  progress->want_provisional = fitInBackground;

  // Wt4: these updaters are dispatched to the session thread via WServer::post() from fit_model(),
  //  possibly after this widget is destroyed (the dtor waits for the worker thread, but updaters
  //  already queued to the session thread can still run post-destruction).  Re-resolve via
  //  findById() instead of capturing a raw `this` -> avoids use-after-free.
  const string thisid = id();
  std::function<void()> progress_updater = [thisid, progress, launch_epoch](){
    ShieldingSourceDisplay *self = dynamic_cast<ShieldingSourceDisplay *>( wApp->domRoot() ? wApp->domRoot()->findById(thisid) : nullptr );
    if( self && (self->m_autoFitEpoch == launch_epoch) )
      self->updateGuiWithModelFitProgress( progress );
  };

  std::function<void()> gui_updater = [thisid, results, launch_epoch, autoTriggered, launch](){
    ShieldingSourceDisplay *self = dynamic_cast<ShieldingSourceDisplay *>( wApp->domRoot() ? wApp->domRoot()->findById(thisid) : nullptr );
    if( !self )
      return;
    // Discard a stale/superseded fit's result: a newer fit was launched after this one (live-mode
    //  cancel-and-relaunch), so applying this would clobber the newer state.  Epoch is only
    //  touched on the session thread, so this read needs no lock.
    if( self->m_autoFitEpoch != launch_epoch )
      return;

    {
      // For a fit in the background, the chi2 function was built on the fit's thread.
      std::lock_guard<std::mutex> lock( self->m_currentFitFcnMutex );
      self->m_currentFitFcn = launch->fcn();
    }

    self->updateGuiWithModelFitResults( results );

    if( self->m_currentFitLaunch == launch )
      self->m_currentFitLaunch.reset();

    // The results of a fit the user asked for need saving - even if the model was saved (e.g., for
    //  an export) while the fit was running.
    if( !autoTriggered )
      self->m_stateNeedsSaving = true;
  };
  
  const string sessionid = wApp->sessionId();
  if( build_on_fit_thread )
  {
    // One fit at a time: a fit replaced by a newer one is cancelled (above), and stops at its first
    //  chi2 evaluation, once its chi2 function is built - which is not interruptible.  A newer fit
    //  waits for it, rather than running alongside; a fit that is still waiting is replaced.
    //  The work does not touch this widget; it only hands `this` to what then runs on the session
    //  thread (see SerialWorkQueue).
    m_fitQueue->submit( [this, sessionid, fcn_builder, inputPrams, progress, progress_updater, results,
                         gui_updater, launch, launch_epoch]() -> std::function<void()> {
      // Ends the fit in the GUI, with message `msg_id` given `why`, if it is still the current one.
      const auto fit_ended = [this, launch, launch_epoch]( const char *msg_id, const string &why ) -> std::function<void()> {
        const string id = msg_id;
        return [this, launch, launch_epoch, id, why](){
          if( m_autoFitEpoch != launch_epoch )
            return;
          if( m_currentFitLaunch == launch )
            m_currentFitLaunch.reset();
          setWidgetStateForFitBeingDone();
          setFitMessage( WString::tr(id).arg(why), FitMsgType::Error );
        };
      };

      // Cancelled while it waited: whatever cancelled it has already put the GUI right.
      if( launch->cancelled() )
        return nullptr;

      shared_ptr<GammaInteractionCalc::ShieldingSourceChi2Fcn> fcn;
      try
      {
        auto fcnAndPars = fcn_builder();
        fcn = fcnAndPars.first;
        *inputPrams = fcnAndPars.second;
      }catch( std::exception &e )
      {
        return fit_ended( "ssd-err-couldnt-make-chi2-fcn", e.what() );
      }catch( ... )
      {
        return fit_ended( "ssd-err-couldnt-make-chi2-fcn", "unknown error" );
      }//try / catch

      // A fit cancelled while its chi2 function was built stops at its first evaluation, and reports
      //  as one cancelled while running does.
      launch->setFcn( fcn );
      try
      {
        ShieldingSourceFitCalc::fit_model( sessionid, fcn, inputPrams, progress, progress_updater,
                                           results, gui_updater );
      }catch( std::exception &e )
      {
        return fit_ended( "ssd-err-fit-not-performed", e.what() );
      }catch( ... )
      {
        return fit_ended( "ssd-err-fit-not-performed", "unknown error" );
      }//try / catch

      return nullptr;
    } );
  }else
  {
    ShieldingSourceFitCalc::fit_model( sessionid, chi2Fcn, inputPrams, progress, progress_updater, results, gui_updater );
  }

  return results;
}//void doModelFit()




void ShieldingSourceDisplay::showShieldSourceDiagram()
{
  std::vector<ShieldingSourceFitCalc::ShieldingInfo> shieldings;
  
  for( WWidget *widget : m_shieldingSelects->children() )
  {
    ShieldingSelect *select = dynamic_cast<ShieldingSelect *>( widget );
    if( select )
      shieldings.push_back( select->toShieldingInfo( true ) );
  }

  string distanceStr = m_distanceEdit->text().toUTF8();
  double distance = 100.0 * PhysicalUnits::cm; // Default
  try {
     distance = PhysicalUnits::stringToSignedDistance( distanceStr );
  } catch(...) {
     // Ignore, use default or what was parsed.
  }

  GeometryType geom_type = geometry();

  // A DRF that embeds its scene: draw that scene (it has no layers in m_shieldingSelects).
  if( !m_embeddedSetupXml.empty() )
  {
    try
    {
      MakeFixedGeomResponse::Setup setup;
      setup.fromXmlString( m_embeddedSetupXml );
      shieldings = setup.shieldings;
      distance = setup.distance;
      geom_type = setup.geometry;
    }catch( std::exception & )
    {
    }
  }//if( !m_embeddedSetupXml.empty() )
  
  std::shared_ptr<const DetectorPeakResponse> det = m_detectorDisplay->detector();
  double detDiameter = 3.0 * 2.54 * PhysicalUnits::cm; // Default 3 inches
  if( det && det->detectorDiameter() > 0.0 )
    detDiameter = det->detectorDiameter();

  std::vector<ShieldingSourceFitCalc::SourceFitDef> sources = m_sourceModel->underlyingData();

  // User-set off-axis offsets (zero when the offset checkbox is unchecked).
  double offset0 = 0.0, offset1 = 0.0;
  sourceOffsets( offset0, offset1 );

  if( m_diagramDialog )
  {
    // Dialog already exists, update its data and show it
    m_diagramDialog->updateData( shieldings, sources, geom_type, distance, detDiameter, offset0, offset1, det );
    m_diagramDialog->show();
    return;
  }

  m_diagramDialog = ShieldingDiagramDialog::createShieldingDiagram( shieldings, sources, geom_type, distance, detDiameter, offset0, offset1, det );
  
  //m_diagramDialog->destroyed().connect( std::bind([dialog_ptr]( Wt::WObject * ){
  //  InterSpec *viewer = InterSpec::instance();
  //  ShieldingSourceDisplay *shieldSourceFit = viewer ? viewer->shieldingSourceFit() : nullptr;
  //  if( shieldSourceFit && shieldSourceFit->m_diagramDialog == dialog_ptr )
  //    shieldSourceFit->m_diagramDialog = nullptr;
  //}, std::placeholders::_1 ) );
  
  m_diagramDialog->finished().connect( this, &ShieldingSourceDisplay::handleShieldSourceDiagramClosed );
  m_diagramDialog->volumetricLinesRequested().connect( this, &ShieldingSourceDisplay::handleDiagramLinesRequested );

  UndoRedoManager *undoRedo = UndoRedoManager::instance();
  if( undoRedo && undoRedo->canAddUndoRedoNow() )
  {
    auto undo = [](){
      ShieldingSourceDisplay *shieldSourceFit = InterSpec::instance()->shieldingSourceFit();
      if( shieldSourceFit )
        shieldSourceFit->closeShieldSourceDiagram();
    };

    auto redo = [](){
      ShieldingSourceDisplay *shieldSourceFit = InterSpec::instance()->shieldingSourceFit();
      if( shieldSourceFit )
        shieldSourceFit->showShieldSourceDiagram();
    };

    undoRedo->addUndoRedoStep( undo, redo, "Show shielding diagram." );
  }//if( undoRedo && undoRedo->canAddUndoRedoNow() )
}//void showShieldSourceDiagram()


void ShieldingSourceDisplay::handleDiagramLinesRequested( const double energy )
{
  if( !m_diagramDialog )
    return;

  // Only the newest request's answer is shown: one still computing, or queued, is superseded.
  const size_t generation = ++m_diagramLinesGeneration;

  // The lines follow the model as the GUI currently has it, so they come from a fit function for it:
  //  the chart's, if that is of the model as it is now, else one built for it now - the same
  //  construction a fit starts from - on a worker thread, as that can take seconds.
  const size_t max_lines = 300;
  typedef GammaInteractionCalc::ShieldingSourceChi2Fcn Fcn;
  const shared_ptr<const ChartEval> chart_eval = currentChartEval();
  const shared_ptr<Fcn> chart_fcn = chart_eval ? chart_eval->fcn : nullptr;
  const vector<double> chart_params = chart_eval ? chart_eval->params : vector<double>();
  std::function<pair<shared_ptr<Fcn>,ShieldingSourceFitCalc::FitParameters>()> builder;
  if( !chart_fcn )
  {
    try
    {
      builder = shieldingFitnessFcnBuilder();
    }catch( std::exception &e )
    {
      m_diagramDialog->setVolumetricLinesError( WString::tr("ssd-diag-lines-err").arg( e.what() ) );
      return;
    }
  }//if( !chart_fcn )

  // The work does not touch this widget; it only hands `this` to what then runs on the session
  //  thread (see SerialWorkQueue).
  m_diagramQueue->submit( [this, chart_fcn, chart_params, builder, energy, max_lines, generation]() -> std::function<void()> {
    try
    {
      shared_ptr<Fcn> fcn = chart_fcn;
      vector<double> params = chart_params;
      if( !fcn )
      {
        const pair<shared_ptr<Fcn>,ShieldingSourceFitCalc::FitParameters> fcn_pars = builder();
        fcn = fcn_pars.first;
        params = fcn_pars.second.values();
      }
      const GammaInteractionCalc::VolumetricLineSample sample
                                            = fcn->sampleVolumetricLines( params, energy, max_lines );
      return [this, sample, generation](){
        if( m_diagramDialog && (generation == m_diagramLinesGeneration) )
          m_diagramDialog->setVolumetricLines( sample );
      };
    }catch( std::exception &e )
    {
      const string msg = e.what();
      return [this, msg, generation](){
        if( m_diagramDialog && (generation == m_diagramLinesGeneration) )
          m_diagramDialog->setVolumetricLinesError( WString::tr("ssd-diag-lines-err").arg( msg ) );
      };
    }catch( ... )
    {
      return [this, generation](){
        if( m_diagramDialog && (generation == m_diagramLinesGeneration) )
          m_diagramDialog->setVolumetricLinesError( WString::tr("ssd-diag-lines-err").arg( "unknown error" ) );
      };
    }//try / catch
  } );
}//handleDiagramLinesRequested(...)


void ShieldingSourceDisplay::handleShieldSourceDiagramClosed()
{
  m_diagramDialog = nullptr;
  ++m_diagramLinesGeneration;      //lines still computing are for the dialog just closed
  m_diagramQueue->dropPending();
  
  UndoRedoManager *undoRedo = UndoRedoManager::instance();
  if( !undoRedo || !undoRedo->canAddUndoRedoNow() )
    return;
  
  auto undo = [](){
    ShieldingSourceDisplay *shieldSourceFit = InterSpec::instance()->shieldingSourceFit();
    if( shieldSourceFit )
      shieldSourceFit->showShieldSourceDiagram();
  };
  
  auto redo = [](){
    ShieldingSourceDisplay *shieldSourceFit = InterSpec::instance()->shieldingSourceFit();
    if( shieldSourceFit )
      shieldSourceFit->closeShieldSourceDiagram();
  };
  
  undoRedo->addUndoRedoStep( undo, redo, "Close shielding diagram." );
}//void handleShieldSourceDiagramClosed();


void ShieldingSourceDisplay::closeShieldSourceDiagram()
{
  if( !m_diagramDialog )
    return;

  // Delete the ShieldingDiagramDialog (it's a SimpleDialog, which is a WDialog subclass)
  m_diagramDialog->accept();
  assert( !m_diagramDialog );
  m_diagramDialog = nullptr;
}//void closeShieldSourceDiagram()










