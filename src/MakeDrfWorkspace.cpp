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
#include <cmath>
#include <deque>
#include <atomic>
#include <chrono>
#include <cstdio>
#include <limits>
#include <memory>
#include <string>
#include <vector>
#include <cassert>
#include <cstddef>
#include <iterator>
#include <optional>
#include <algorithm>
#include <stdexcept>

#include "SpecUtils/DateTime.h"
#include "SpecUtils/SpecFile.h"
#include "SpecUtils/StringAlgo.h"

#include "SandiaDecay/SandiaDecay.h"

// CeeLo (external_libs/CeeLo/src)
#include "io/DetectorResponse.h"

#include "InterSpec/PeakDef.h"
#include "InterSpec/PeakFitLM.h"
#include "InterSpec/CeeLoUtils.h"
#include "InterSpec/MakeDrfFit.h"
#include "InterSpec/MaterialDB.h"
#include "InterSpec/MakeDrfCalc.h"
#include "InterSpec/PeakFitUtils.h"
#include "InterSpec/PhysicalUnits.h"
#include "InterSpec/PeakFitDetPrefs.h"
#include "InterSpec/MakeDrfWorkspace.h"
#include "InterSpec/DetectorEfficiency.h"
#include "InterSpec/DecayDataBaseServer.h"
#include "InterSpec/DetectorPeakResponse.h"
#include "InterSpec/NuclideAgeSensitivity.h"

using namespace std;

namespace
{
  /** Each workspace, and each time one is emptied, is a new one to work started for another. */
  std::uint64_t next_epoch()
  {
    static std::atomic<std::uint64_t> s_epoch{ 0 };
    return ++s_epoch;
  }//next_epoch()


  /** Takes away the backgrounds no entry uses: a background is kept for its entries. */
  void remove_unused_backgrounds( std::vector<MakeDrfWorkspace::Background> &backgrounds,
                                  const std::vector<MakeDrfWorkspace::Entry> &entries )
  {
    backgrounds.erase( std::remove_if( begin(backgrounds), end(backgrounds),
      [&entries]( const MakeDrfWorkspace::Background &b ){
        return std::none_of( begin(entries), end(entries),
                             [&b]( const MakeDrfWorkspace::Entry &e ){ return e.backgroundId == b.id; } );
      } ), end(backgrounds) );
  }//remove_unused_backgrounds(...)


  /** A copy of `peak` to fit in another spectrum: its mean, width and skew held, its area free. */
  shared_ptr<PeakDef> shape_held_copy( const PeakDef &peak, const shared_ptr<PeakContinuum> &continuum )
  {
    shared_ptr<PeakDef> copy = make_shared<PeakDef>( peak );
    copy->setContinuum( continuum );
    copy->setFitFor( PeakDef::Mean, false );
    copy->setFitFor( PeakDef::Sigma, false );
    copy->setFitFor( PeakDef::GaussAmplitude, true );
    for( int par = PeakDef::SkewPar0; par <= PeakDef::SkewPar5; ++par )
      copy->setFitFor( static_cast<PeakDef::CoefficientType>(par), false );

    return copy;
  }//shape_held_copy(...)


  /** The continuum to fit a background's ROI with: the foreground ROI's energy range, with a
   polynomial of its order (a background has no peak to make a step under), started from the
   background's own counts at the edges of the range. */
  shared_ptr<PeakContinuum> background_continuum( const PeakContinuum &foreground,
                                                  const shared_ptr<const SpecUtils::Measurement> &background,
                                                  const double reference_energy )
  {
    shared_ptr<PeakContinuum> continuum = make_shared<PeakContinuum>( foreground );

    PeakContinuum::OffsetType type = foreground.type();
    switch( type )
    {
      case PeakContinuum::NoOffset:
      case PeakContinuum::External:
      case PeakContinuum::Constant:
      case PeakContinuum::Linear:
      case PeakContinuum::Quadratic:
      case PeakContinuum::Cubic:
        break;

      case PeakContinuum::FlatStep:
      case PeakContinuum::FlatStepCDF:
        type = PeakContinuum::Constant;
        break;

      case PeakContinuum::LinearStep:
      case PeakContinuum::BiLinearStep:
      case PeakContinuum::LinearStepCDF:
      case PeakContinuum::BiLinearStepCDF:
        type = PeakContinuum::Linear;
        break;
    }//switch( type )

    if( (type == PeakContinuum::NoOffset) || (type == PeakContinuum::External) )
      type = PeakContinuum::Linear;

    // Start from a line through the background at the ROI's edges, then the order wanted
    continuum->setType( PeakContinuum::Linear );
    continuum->calc_linear_continuum_eqn( background, reference_energy,
                                          foreground.lowerEnergy(), foreground.upperEnergy(), 2, 2 );
    continuum->setType( type );

    return continuum;
  }//background_continuum(...)
}//namespace


bool MakeDrfWorkspace::FitOptions::entryInFit( const int id ) const
{
  return (!onlyEntries || onlyEntries->count( id )) && !excludedEntries.count( id );
}//FitOptions::entryInFit(...)


bool MakeDrfWorkspace::isSourcePeak( const PeakDef &peak, const SandiaDecay::Nuclide * const nuclide )
{
  return nuclide && (peak.parentNuclide() == nuclide) && peak.nuclearTransition()
         && peak.useForDrfIntrinsicEffFit();
}//isSourcePeak(...)


bool MakeDrfWorkspace::Geometry::defined() const
{
  return descriptor || (diameter > 0.0);
}//Geometry::defined()


MakeDrfWorkspace::SourceAtMeasurement MakeDrfWorkspace::sourceAtMeasurement( const SourceSpec &spec,
                                                      const SpecUtils::time_point_t &measurementStart,
                                                      std::string *error )
{
  SourceAtMeasurement answer;
  MakeDrfCalc::CalSource &cs = answer.source;

  if( error )
    error->clear();

  const auto fail = [&answer, error]( const string &why ) -> SourceAtMeasurement {
    answer.source.usable = false;
    if( error )
      *error = why;
    return answer;
  };//fail lambda

  cs.nuclide = spec.nuclide;
  cs.activity = spec.activity;
  cs.fracActivityUncert = spec.fracActivityUncert();
  cs.distance = spec.distance;
  cs.distanceUncert = std::max( 0.0, spec.distanceUncert );

  if( !(spec.activity > 0.0) || std::isinf(spec.activity) )
    return fail( "The activity must be greater than zero." );

  if( !(spec.distance > 0.0) || std::isinf(spec.distance) )
    return fail( "The source to detector-face distance must be greater than zero." );

  // The time to decay over
  double elapsed = 0.0;  //seconds
  if( spec.referenceTime )
  {
    if( !spec.nuclide )
      return fail( "A reference date needs a nuclide to decay." );

    if( SpecUtils::is_special( measurementStart ) )
      return fail( "The spectrum has no start time to decay the source to." );

    if( spec.referenceHasTimeOfDay )
    {
      elapsed = std::chrono::duration<double>( measurementStart - (*spec.referenceTime) ).count();
    }else
    {
      // Whole days between the two dates, as Make Detector Response counts them
      const auto meas_day = std::chrono::floor<std::chrono::days>( measurementStart );
      const auto ref_day = std::chrono::floor<std::chrono::days>( *spec.referenceTime );
      elapsed = 24.0 * 3600.0 * static_cast<double>( (meas_day - ref_day).count() );
      answer.wholeDays = true;
    }

    if( elapsed < 0.0 )
      return fail( "The reference date is after the start of the measurement." );

    try
    {
      cs.activity = MakeDrfCalc::decayedActivity( spec.nuclide, spec.activity, elapsed );
    }catch( std::exception &e )
    {
      return fail( e.what() );
    }

    if( !(cs.activity > 0.0) )
      return fail( "The source has decayed away by the measurement." );
  }//if( spec.referenceTime )

  answer.elapsedSeconds = elapsed;

  // Its age at the measurement; only matters for a nuclide whose spectrum changes as it ages
  if( spec.nuclide )
  {
    const double elapsed_time = elapsed * PhysicalUnits::second;
    if( PeakDef::ageSetNotAllowed( spec.nuclide ) )
    {
      cs.age = AgeSensitivity::fixed_age( spec.nuclide );
    }else if( spec.ageAtReference >= 0.0 )
    {
      cs.age = spec.ageAtReference + elapsed_time;
    }else if( spec.referenceTime )
    {
      cs.age = MakeDrfCalc::typicalAgeAtAssay( spec.nuclide ) + elapsed_time;
      answer.ageAssumed = true;
    }else
    {
      cs.age = PeakDef::defaultDecayTime( spec.nuclide, nullptr );
      answer.ageAssumed = true;
    }
  }//if( spec.nuclide )

  // Shielding
  if( !spec.shieldMaterial.empty() )
  {
    cs.shieldMaterial = MaterialDB::materialFromNameOrFormula( spec.shieldMaterial,
                                                               DecayDataBaseServer::database() );
    if( !cs.shieldMaterial )
      return fail( "Shielding material '" + spec.shieldMaterial + "' was not found." );

    if( !(spec.shieldThickness > 0.0) )
      return fail( "The shielding thickness must be greater than zero." );

    cs.shieldThickness = spec.shieldThickness;
  }else if( (spec.shieldAtomicNumber != 0.0) || (spec.shieldArealDensity != 0.0) )
  {
    if( (spec.shieldAtomicNumber < 1.0) || (spec.shieldAtomicNumber > 100.0) )
      return fail( "The shielding atomic number must be from 1 to 100." );

    if( spec.shieldArealDensity < 0.0 )
      return fail( "The shielding areal density must not be negative." );

    cs.shieldAtomicNumber = spec.shieldAtomicNumber;
    cs.shieldArealDensity = spec.shieldArealDensity;
  }//if( a material ) / else if( generic shielding )

  // A record of what the activity was decayed from
  if( spec.referenceTime )
  {
    string when = SpecUtils::to_extended_iso_string( *spec.referenceTime );
    if( !spec.referenceHasTimeOfDay && (when.size() > 10) )
      when = when.substr( 0, 10 );  //"yyyy-mm-dd"

    answer.assayInfo = "Reference " + when + ": "
                       + PhysicalUnits::printToBestActivityUnits( spec.activity, 5, false );
    if( spec.activityUncert > 0.0 )
      answer.assayInfo += " +- "
            + (spec.activityUncertIsFraction ? (SpecUtils::printCompact( 100.0*spec.activityUncert, 4 ) + "%")
                                             : PhysicalUnits::printToBestActivityUnits( spec.activityUncert, 3, false ))
            + " (k=" + SpecUtils::printCompact( spec.coverageFactor, 3 ) + ")";
  }//if( spec.referenceTime )

  if( !spec.note.empty() )
    answer.assayInfo += (answer.assayInfo.empty() ? "" : "; ") + spec.note;

  return answer;
}//sourceAtMeasurement(...)


std::vector<MakeDrfWorkspace::BackgroundPeakFit> MakeDrfWorkspace::fitBackgroundPeaks(
                              const std::vector<std::shared_ptr<const PeakDef>> &sourcePeaks,
                              const std::vector<std::shared_ptr<const PeakDef>> &allForegroundPeaks,
                              const std::shared_ptr<const SpecUtils::Measurement> &background,
                              const PeakFitUtils::CoarseResolutionType detType,
                              const double minSignificance )
{
  vector<BackgroundPeakFit> answer( sourcePeaks.size() );

  for( size_t i = 0; i < sourcePeaks.size(); ++i )
  {
    const shared_ptr<const PeakDef> &peak = sourcePeaks[i];
    if( !peak )
    {
      answer[i].error = "No peak.";
      continue;
    }

    answer[i].energy = MakeDrfCalc::peakGammaEnergy( *peak );
    if( peak->parentNuclide() )
      answer[i].nuclide = peak->parentNuclide()->symbol;
  }//for( size_t i = 0; i < sourcePeaks.size(); ++i )

  if( !background || (background->num_gamma_channels() < 8) )
  {
    for( BackgroundPeakFit &fit : answer )
      fit.error = "No background spectrum.";
    return answer;
  }

  /** Fits the source peaks `indices` (which share a foreground continuum), with `neighbors` held
   alongside them, and fills in their results; throws if the fit could not be done. */
  const auto fit_roi = [&]( const vector<size_t> &indices,
                            const vector<shared_ptr<const PeakDef>> &neighbors ){
    assert( !indices.empty() );
    const shared_ptr<const PeakContinuum> fore_continuum = sourcePeaks[indices.front()]->continuum();
    if( !fore_continuum || !fore_continuum->energyRangeDefined() )
      throw runtime_error( "The source peak has no ROI." );

    if( (fore_continuum->upperEnergy() <= background->gamma_energy_min())
        || (fore_continuum->lowerEnergy() >= background->gamma_energy_max()) )
      throw runtime_error( "The background spectrum does not cover this energy." );

    const shared_ptr<PeakContinuum> continuum
            = background_continuum( *fore_continuum, background, sourcePeaks[indices.front()]->mean() );

    vector<shared_ptr<const PeakDef>> to_fit;
    for( const size_t index : indices )
      to_fit.push_back( shape_held_copy( *sourcePeaks[index], continuum ) );
    for( const shared_ptr<const PeakDef> &neighbor : neighbors )
      to_fit.push_back( shape_held_copy( *neighbor, continuum ) );

    const vector<shared_ptr<const PeakDef>> fit_peaks
                            = PeakFitLM::fit_peaks_in_roi_LM( to_fit, background, detType, {} );
    if( fit_peaks.size() != to_fit.size() )
      throw runtime_error( "The fit did not return every peak." );

    /** Takes the results for the source peaks from the peaks of a fit of the ROI; false (changing
     nothing) if they are not all there.  A fit may reorder its peaks, so each is found by where
     it is. */
    const auto record = [&]( const vector<shared_ptr<const PeakDef>> &roi_fit ) -> bool {
      vector<size_t> matches;
      vector<bool> taken( roi_fit.size(), false );
      for( const size_t index : indices )
      {
        const double mean = sourcePeaks[index]->mean();
        size_t best = roi_fit.size();
        for( size_t j = 0; j < roi_fit.size(); ++j )
        {
          if( !taken[j] && ((best == roi_fit.size())
                            || (fabs(roi_fit[j]->mean() - mean) < fabs(roi_fit[best]->mean() - mean))) )
            best = j;
        }
        if( (best == roi_fit.size()) || (fabs(roi_fit[best]->mean() - mean) > sourcePeaks[index]->sigma()) )
          return false;
        taken[best] = true;
        matches.push_back( best );
      }//for( const size_t index : indices )

      for( size_t i = 0; i < indices.size(); ++i )
      {
        const size_t index = indices[i];
        const shared_ptr<const PeakDef> &fit_peak = roi_fit[matches[i]];
        BackgroundPeakFit &result = answer[index];
        result.area = fit_peak->amplitude();
        result.areaUncert = fit_peak->amplitudeUncert();
        result.significance = PeakFitLM::peak_detection_significance( *fit_peak, roi_fit, background );
        if( !std::isfinite(result.significance) )
          result.significance = 0.0;
        result.meanShift = fit_peak->mean() - sourcePeaks[index]->mean();

        // The peak to record: what is fit for is again as it was for the source peak
        const shared_ptr<PeakDef> final_peak = make_shared<PeakDef>( *fit_peak );
        for( int par = PeakDef::Mean; par < PeakDef::NumCoefficientTypes; ++par )
        {
          const PeakDef::CoefficientType type = static_cast<PeakDef::CoefficientType>( par );
          if( type != PeakDef::Chi2DOF )
            final_peak->setFitFor( type, sourcePeaks[index]->fitFor( type ) );
        }
        result.peak = final_peak;
        result.kept = (result.area > 0.0) && (result.significance >= minSignificance);
        result.error.clear();
      }//for( loop over the source peaks )

      return true;
    };//record lambda

    if( !record( fit_peaks ) )
      throw runtime_error( "The fit did not return every peak." );

    // A clear peak shows where it is: a background taken when the energy calibration had drifted
    //  has its peaks a little off the source's, and a shape held in the wrong place cuts into
    //  them.  So a ROI with a clear source peak is fit again with the positions of its clear peaks
    //  free - by no more than half a sigma, and all else still held.  (A peak that is not clear is
    //  left where it is: free, it would find the largest fluctuation within reach.)
    const double clear_significance = 5.0;
    const bool has_clear_peak = std::any_of( begin(indices), end(indices),
                [&]( const size_t index ){ return answer[index].significance >= clear_significance; } );
    if( has_clear_peak )
    {
      try
      {
        const shared_ptr<PeakContinuum> refit_continuum = make_shared<PeakContinuum>( *fit_peaks.front()->continuum() );
        vector<shared_ptr<const PeakDef>> to_refit;
        for( const shared_ptr<const PeakDef> &peak : fit_peaks )
        {
          const double significance = PeakFitLM::peak_detection_significance( *peak, fit_peaks, background );
          const shared_ptr<PeakDef> copy = make_shared<PeakDef>( *peak );
          copy->setContinuum( refit_continuum );
          copy->setFitFor( PeakDef::Mean, (significance >= clear_significance) );
          to_refit.push_back( copy );
        }

        const vector<shared_ptr<const PeakDef>> refit_peaks = PeakFitLM::fit_peaks_in_roi_LM( to_refit, background, detType,
                                                      PeakFitLM::PeakFitLMOptions::MediumAmplitudeRefinementOnly );
        if( refit_peaks.size() == to_refit.size() )
          record( refit_peaks );
      }catch( std::exception & )
      {
        //The fit with the positions held stands
      }
    }//if( has_clear_peak )
  };//fit_roi lambda


  // Source peaks that share a continuum are fit together
  vector<bool> done( sourcePeaks.size(), false );
  for( size_t i = 0; i < sourcePeaks.size(); ++i )
  {
    if( done[i] || !sourcePeaks[i] )
      continue;

    const shared_ptr<const PeakContinuum> continuum = sourcePeaks[i]->continuum();

    vector<size_t> indices;
    for( size_t j = i; j < sourcePeaks.size(); ++j )
    {
      if( !done[j] && sourcePeaks[j] && (sourcePeaks[j]->continuum() == continuum) )
      {
        indices.push_back( j );
        done[j] = true;
      }
    }//for( size_t j = i; j < sourcePeaks.size(); ++j )

    // The ROI's other peaks, which are not source peaks
    vector<shared_ptr<const PeakDef>> neighbors;
    for( const shared_ptr<const PeakDef> &other : allForegroundPeaks )
    {
      if( !other || (other->continuum() != continuum) || !other->gausPeak() )
        continue;

      const bool is_source = std::any_of( begin(indices), end(indices),
                                  [&]( const size_t index ){ return sourcePeaks[index] == other; } );
      if( !is_source )
        neighbors.push_back( other );
    }//for( loop over the foreground's peaks )

    // A data-defined source peak has no shape to hold
    const bool all_gaussian = std::all_of( begin(indices), end(indices),
                                  [&]( const size_t index ){ return sourcePeaks[index]->gausPeak(); } );
    if( !all_gaussian )
    {
      for( const size_t index : indices )
        answer[index].error = "Not fit: a data-defined peak has no shape to hold.";
      continue;
    }

    try
    {
      fit_roi( indices, neighbors );
      continue;
    }catch( std::exception &e )
    {
      for( const size_t index : indices )
        answer[index].error = e.what();
    }

    // The ROI as a whole did not fit; each source peak on its own may
    if( (indices.size() + neighbors.size()) > 1 )
    {
      for( const size_t index : indices )
      {
        try
        {
          fit_roi( { index }, {} );
        }catch( std::exception &e )
        {
          answer[index].error = e.what();
        }
      }//for( const size_t index : indices )
    }//if( more than one peak in the ROI )
  }//for( size_t i = 0; i < sourcePeaks.size(); ++i )

  for( BackgroundPeakFit &fit : answer )
  {
    if( !fit.peak && fit.error.empty() )
      fit.error = "Not fit.";
  }

  return answer;
}//fitBackgroundPeaks(...)


std::string MakeDrfWorkspace::spectrumKey( const std::string &fileUuid, const std::set<int> &samples,
                                           const std::vector<std::string> &detectors )
{
  vector<string> dets = detectors;
  std::sort( begin(dets), end(dets) );

  string key = fileUuid + "|samples:" + SpecUtils::sequencesToBriefString( samples ) + "|dets:";
  for( size_t i = 0; i < dets.size(); ++i )
    key += (i ? "," : "") + dets[i];

  return key;
}//spectrumKey(...)


MakeDrfWorkspace::MakeDrfWorkspace()
  : m_epoch( next_epoch() ),
    m_nextEntryId( 1 ),
    m_nextBackgroundId( 1 ),
    m_entries(),
    m_backgrounds(),
    m_geometry(),
    m_fitOptions(),
    m_fit(),
    m_mcResponse()
{
}


MakeDrfWorkspace::~MakeDrfWorkspace()
{
}


void MakeDrfWorkspace::clear()
{
  m_epoch = next_epoch();
  m_entries.clear();
  m_backgrounds.clear();
  m_geometry = Geometry();
  m_fitOptions = FitOptions();
  m_fit.reset();
  m_mcResponse.reset();
  m_peakShapePrefs.reset();
}//clear()


const MakeDrfWorkspace::Entry *MakeDrfWorkspace::entry( const int id ) const
{
  for( const Entry &e : m_entries )
  {
    if( e.id == id )
      return &e;
  }
  return nullptr;
}//entry(...)


const MakeDrfWorkspace::Entry *MakeDrfWorkspace::entryForKey( const std::string &key ) const
{
  for( const Entry &e : m_entries )
  {
    if( e.key == key )
      return &e;
  }
  return nullptr;
}//entryForKey(...)


const MakeDrfWorkspace::Background *MakeDrfWorkspace::background( const int id ) const
{
  for( const Background &b : m_backgrounds )
  {
    if( b.id == id )
      return &b;
  }
  return nullptr;
}//background(...)


int MakeDrfWorkspace::addOrReplaceEntry( Entry entry, bool *replaced )
{
  m_fit.reset();

  for( Entry &existing : m_entries )
  {
    if( existing.key != entry.key )
      continue;

    entry.id = existing.id;
    existing = std::move( entry );
    if( replaced )
      *replaced = true;

    // The background it used before may now be used by nothing
    remove_unused_backgrounds( m_backgrounds, m_entries );

    return existing.id;
  }//for( Entry &existing : m_entries )

  entry.id = m_nextEntryId++;
  if( replaced )
    *replaced = false;
  m_entries.push_back( std::move(entry) );
  remove_unused_backgrounds( m_backgrounds, m_entries );

  return m_entries.back().id;
}//addOrReplaceEntry(...)


int MakeDrfWorkspace::addBackground( Background background )
{
  for( const Background &existing : m_backgrounds )
  {
    if( existing.key == background.key )
      return existing.id;
  }

  background.id = m_nextBackgroundId++;
  m_backgrounds.push_back( std::move(background) );

  return m_backgrounds.back().id;
}//addBackground(...)


bool MakeDrfWorkspace::removeEntry( const int id )
{
  const vector<Entry>::iterator pos = std::find_if( begin(m_entries), end(m_entries),
                                                    [id]( const Entry &e ){ return e.id == id; } );
  if( pos == end(m_entries) )
    return false;

  m_entries.erase( pos );
  m_fit.reset();
  remove_unused_backgrounds( m_backgrounds, m_entries );

  // The fit options name entries by id, and ids are not used again: what named this one goes
  if( m_fitOptions.onlyEntries )
  {
    m_fitOptions.onlyEntries->erase( id );
    if( m_fitOptions.onlyEntries->empty() )
      m_fitOptions.onlyEntries.reset();
  }
  m_fitOptions.excludedEntries.erase( id );
  std::vector<FitOptions::ExcludedPoint> &points = m_fitOptions.excludedPoints;
  points.erase( std::remove_if( begin(points), end(points),
                                [id]( const FitOptions::ExcludedPoint &p ){ return p.entry == id; } ),
                end(points) );

  return true;
}//removeEntry(...)


bool MakeDrfWorkspace::setSources( const int id, std::vector<SourceSpec> sources )
{
  for( Entry &e : m_entries )
  {
    if( e.id == id )
    {
      e.sources = std::move( sources );

      // A source now given for a nuclide replaces the one the file recorded, but the fit did not use
      std::vector<MakeDrfCalc::CalFileSource> &held = e.heldSources;
      held.erase( std::remove_if( begin(held), end(held), [&e]( const MakeDrfCalc::CalFileSource &h ){
          return std::any_of( begin(e.sources), end(e.sources),
                              [&h]( const SourceSpec &s ){ return s.nuclide == h.spec.nuclide; } );
        } ), end(held) );

      m_fit.reset();
      return true;
    }
  }//for( Entry &e : m_entries )

  return false;
}//setSources(...)


MakeDrfWorkspace::PeakShapeJob MakeDrfWorkspace::peakShapeJob( const PeakDef::SkewType skewType,
                                                   const bool onlySourceRois,
                                                   const std::optional<std::set<int>> &fitEntries,
                                                   const size_t maxRois,
                                                   const std::optional<std::set<int>> &applyEntries ) const
{
  PeakShapeJob job;
  job.epoch = m_epoch;
  job.skewType = skewType;
  job.forAllEntries = !applyEntries.has_value();

  // A ROI the skew could be fit to: how significant its strongest peak is, and where that is
  struct Candidate
  {
    shared_ptr<const PeakContinuum> roi;
    double significance = 0.0;
    double energy = 0.0;
  };//struct Candidate

  // The fit starts from the detector's shape, if it has one of this type
  job.startPrefs = m_peakShapePrefs;

  vector<Candidate> candidates;
  for( const Entry &entry : m_entries )
  {
    if( !job.startPrefs && entry.peakFitPrefs )
      job.startPrefs = entry.peakFitPrefs;

    MakeDrfCalc::SkewFitSpectrum spectrum;
    spectrum.spectrum = entry.spectrum;
    spectrum.peaks = entry.peaks;
    spectrum.refit = (!applyEntries.has_value() || applyEntries->count( entry.id ));
    job.entryIds.push_back( entry.id );
    job.spectra.push_back( std::move(spectrum) );

    if( fitEntries.has_value() && !fitEntries->count( entry.id ) )
      continue;

    // Whole ROIs: every peak that shares a continuum with a peak of one of the sources
    set<shared_ptr<const PeakContinuum>> source_rois;
    for( const shared_ptr<const PeakDef> &peak : entry.peaks )
    {
      const bool of_source = peak && std::any_of( begin(entry.sources), end(entry.sources),
                   [&peak]( const SourceSpec &s ){ return isSourcePeak( *peak, s.nuclide ); } );
      if( of_source )
        source_rois.insert( peak->continuum() );
    }

    map<shared_ptr<const PeakContinuum>,Candidate> entry_rois;
    for( const shared_ptr<const PeakDef> &peak : entry.peaks )
    {
      if( !peak || (onlySourceRois && !source_rois.count( peak->continuum() )) )
        continue;

      const double uncert = (peak->amplitudeUncert() > 0.0) ? peak->amplitudeUncert()
                                                            : sqrt( std::max( peak->amplitude(), 1.0 ) );
      const double significance = peak->amplitude() / uncert;
      Candidate &candidate = entry_rois[peak->continuum()];
      if( !candidate.roi || (significance > candidate.significance) )
      {
        candidate.roi = peak->continuum();
        candidate.significance = significance;
        candidate.energy = peak->mean();
      }
    }//for( loop over the entry's peaks )

    for( const pair<const shared_ptr<const PeakContinuum>,Candidate> &roi : entry_rois )
      candidates.push_back( roi.second );
  }//for( const Entry &entry : m_entries )

  if( candidates.empty() )
    throw runtime_error( "There are no peaks to fit the peak shape to." );

  job.numCandidateRois = candidates.size();

  // The strongest of them, from across the energy range: the best of each of a few bands of
  //  energy (even in its logarithm) first, then the best of the rest.
  set<shared_ptr<const PeakContinuum>> chosen;
  if( candidates.size() <= maxRois )
  {
    for( const Candidate &c : candidates )
      chosen.insert( c.roi );
  }else
  {
    std::sort( begin(candidates), end(candidates),
               []( const Candidate &lhs, const Candidate &rhs ){ return lhs.significance > rhs.significance; } );

    const size_t num_bands = 8;
    double low = candidates.front().energy, high = candidates.front().energy;
    for( const Candidate &c : candidates )
    {
      low = std::min( low, c.energy );
      high = std::max( high, c.energy );
    }
    low = std::max( low, 1.0 );
    high = std::max( high, 1.001*low );

    const size_t per_band = std::max( size_t(1), maxRois / num_bands );
    vector<size_t> num_in_band( num_bands, 0 );
    for( const Candidate &c : candidates )
    {
      const double frac = std::log( std::max( c.energy, low ) / low ) / std::log( high / low );
      const size_t band = std::min( num_bands - 1, static_cast<size_t>( frac * num_bands ) );
      if( (num_in_band[band] < per_band) && (chosen.size() < maxRois) )
      {
        num_in_band[band] += 1;
        chosen.insert( c.roi );
      }
    }//for( the best of each band )

    for( const Candidate &c : candidates )
    {
      if( chosen.size() >= maxRois )
        break;
      chosen.insert( c.roi );
    }
  }//if( all of them ) / else

  for( MakeDrfCalc::SkewFitSpectrum &spectrum : job.spectra )
  {
    for( const shared_ptr<const PeakDef> &peak : spectrum.peaks )
    {
      if( peak && chosen.count( peak->continuum() ) )
        spectrum.fitPeaks.push_back( peak );
    }
  }//for( loop over the spectra )

  return job;
}//peakShapeJob(...)


std::vector<MakeDrfWorkspace::PeakShapeChange> MakeDrfWorkspace::applyPeakShape( const PeakShapeJob &job,
                                                                   const MakeDrfCalc::SkewFit &fit )
{
  if( !fit.error.empty() )
    throw runtime_error( fit.error );

  const char * const changed_msg = "The spectra, or their peaks, were changed while the peak shape was being"
                                   " fit, so it was not applied.";
  if( (job.epoch != m_epoch) || !fit.prefs
      || (fit.peaks.size() != job.entryIds.size()) || (job.spectra.size() != job.entryIds.size()) )
    throw runtime_error( changed_msg );

  // Nothing is changed unless every entry is as it was
  if( job.entryIds.size() != m_entries.size() )
    throw runtime_error( changed_msg );

  for( size_t i = 0; i < job.entryIds.size(); ++i )
  {
    const Entry &entry = m_entries[i];
    if( (entry.id != job.entryIds[i]) || (entry.peaks != job.spectra[i].peaks)
        || (fit.peaks[i].size() != entry.peaks.size()) )
      throw runtime_error( changed_msg );
  }//for( loop over the job's entries )

  vector<PeakShapeChange> changes;
  for( size_t i = 0; i < m_entries.size(); ++i )
  {
    Entry &entry = m_entries[i];
    const vector<shared_ptr<const PeakDef>> &new_peaks = fit.peaks[i];
    if( !job.spectra[i].refit )
      continue;  //only fit to

    PeakShapeChange change;
    change.entry = entry.id;
    change.numPeaks = entry.peaks.size();

    vector<shared_ptr<const PeakDef>> source_peaks;
    double sum_change = 0.0;
    for( size_t p = 0; p < entry.peaks.size(); ++p )
    {
      const shared_ptr<const PeakDef> &was = entry.peaks[p];
      const shared_ptr<const PeakDef> &now = new_peaks[p];
      const bool of_source = was && now && std::any_of( begin(entry.sources), end(entry.sources),
                   [&now]( const SourceSpec &s ){ return isSourcePeak( *now, s.nuclide ); } );
      if( !of_source )
        continue;

      source_peaks.push_back( now );
      if( !(was->amplitude() > 0.0) )
        continue;

      const double frac = now->amplitude()/was->amplitude() - 1.0;
      change.numSourcePeaks += 1;
      sum_change += frac;
      if( fabs(frac) > fabs(change.largestAreaChange) )
      {
        change.largestAreaChange = frac;
        change.largestAreaChangeEnergy = now->mean();
      }
    }//for( loop over the entry's peaks )

    if( change.numSourcePeaks )
      change.meanAreaChange = sum_change / change.numSourcePeaks;

    entry.peaks = new_peaks;

    // A shape for only some of the spectra is not the detector's: the DRF is not to record it
    entry.ownPeakShape = !job.forAllEntries;
    if( job.forAllEntries )
      entry.peakFitPrefs = fit.prefs;

    // What the background has at the source peaks, with their new shapes
    const Background * const back = background( entry.backgroundId );
    if( back && back->spectrum )
    {
      // As they were fit when the entry was added (a peak shape does not change the detector type)
      const PeakFitUtils::CoarseResolutionType det_type
            = (entry.backgroundDetType != PeakFitUtils::CoarseResolutionType::Unknown)
              ? entry.backgroundDetType
              : PeakFitUtils::effective_det_type( fit.prefs, entry.spectrum, nullptr );
      entry.backgroundFits = fitBackgroundPeaks( source_peaks, entry.peaks, back->spectrum, det_type,
                                                 entry.backgroundMinSignificance );
    }//if( the entry has a background )

    changes.push_back( change );
  }//for( loop over entries )

  if( job.forAllEntries )
    m_peakShapePrefs = fit.prefs;

  m_fit.reset();

  return changes;
}//applyPeakShape(...)


std::shared_ptr<const PeakFitDetPrefs> MakeDrfWorkspace::peakShapePrefs() const
{
  // (a skew type with no values is fit anew for each ROI: not a shape of the detector's)
  const bool has_shape = m_peakShapePrefs && (m_peakShapePrefs->m_peak_skew_type != PeakDef::NoSkew)
       && std::any_of( std::begin(m_peakShapePrefs->m_lower_energy_skew), std::end(m_peakShapePrefs->m_lower_energy_skew),
                       []( const std::optional<double> &value ){ return value.has_value(); } );
  return has_shape ? m_peakShapePrefs : nullptr;
}//peakShapePrefs()


bool MakeDrfWorkspace::peaksHaveShape( const std::vector<std::shared_ptr<const PeakDef>> &peaks,
                                       const std::shared_ptr<const SpecUtils::Measurement> &spectrum,
                                       const PeakFitDetPrefs &prefs )
{
  const size_t num_params = PeakDef::num_skew_parameters( prefs.m_peak_skew_type );

  for( const shared_ptr<const PeakDef> &peak : peaks )
  {
    if( !peak || !peak->gausPeak() )
      continue;

    if( peak->skewType() != prefs.m_peak_skew_type )
      return false;

    PeakDef expected = *peak;
    apply_prefs_skew_to_peak( expected, prefs, spectrum, nullptr );

    for( size_t p = 0; p < num_params; ++p )
    {
      if( !prefs.m_lower_energy_skew[p].has_value() )
        continue;  //fit for each ROI

      // (a value that depends on energy was set where the peak was before it was refit with it)
      const PeakDef::CoefficientType coef = PeakDef::CoefficientType( PeakDef::SkewPar0 + p );
      const double want = expected.coefficient( coef ), have = peak->coefficient( coef );
      if( fabs( want - have ) > 2.0E-3*std::max( 1.0, fabs( want ) ) )
        return false;
    }//for( loop over the skew parameters )
  }//for( loop over the peaks )

  return true;
}//peaksHaveShape(...)


void MakeDrfWorkspace::setGeometry( Geometry geometry )
{
  // A Monte Carlo response is of the geometry it was generated for
  const bool same_shape = m_mcResponse && m_geometry.descriptor && geometry.descriptor
              && (m_geometry.descriptor->to_xml_string() == geometry.descriptor->to_xml_string());
  if( !same_shape )
    m_mcResponse.reset();

  m_geometry = std::move( geometry );
  m_fit.reset();
}//setGeometry(...)


void MakeDrfWorkspace::setMcResponse( McResponse response )
{
  if( !response.response )
    throw runtime_error( "No Monte Carlo response." );

  if( !m_geometry.descriptor )
    throw runtime_error( "A Monte Carlo response needs the detector's full geometry." );

  if( response.response->descriptor.to_xml_string() != m_geometry.descriptor->to_xml_string() )
    throw runtime_error( "The Monte Carlo response is of another detector geometry." );

  m_mcResponse = std::make_unique<McResponse>( std::move(response) );

  // The summing factors are computed with the response's total efficiency
  if( m_fitOptions.summing.enabled )
    m_fit.reset();
}//setMcResponse(...)


MakeDrfCalc::GeometryChoice MakeDrfWorkspace::geometryChoice() const
{
  if( !m_geometry.defined() )
    throw runtime_error( "The detector has not been described yet: give at least its diameter." );

  MakeDrfCalc::GeometryChoice choice;
  choice.efficiencyMultiple = m_geometry.efficiencyMultiple;

  if( m_geometry.descriptor )
  {
    // As Make Detector Response's geometry mode: the DRF is quoted against the active crystal face,
    //  as far behind the detector face as the geometry places it.
    choice.geometry = m_geometry.descriptor;
    choice.diameter = 2.0 * CeeLoUtils::activeFaceRadius( *m_geometry.descriptor ) * PhysicalUnits::cm;
    choice.setback = CeeLoUtils::activeFaceSetback( *m_geometry.descriptor ) * PhysicalUnits::cm;
  }else
  {
    choice.diameter = m_geometry.diameter;
    choice.setback = std::max( 0.0, m_geometry.setback );
  }

  return choice;
}//geometryChoice()


std::vector<MakeDrfWorkspace::EntrySource> MakeDrfWorkspace::entrySources( const Entry &entry )
{
  vector<EntrySource> answer( entry.sources.size() );
  for( size_t i = 0; i < entry.sources.size(); ++i )
    answer[i].atMeasurement = sourceAtMeasurement( entry.sources[i], entry.startTime, &(answer[i].error) );

  return answer;
}//entrySources(...)


MakeDrfCalc::SampleInput MakeDrfWorkspace::sampleInput( const Entry &entry,
                                                        const std::vector<EntrySource> &sources )
{
  assert( sources.size() == entry.sources.size() );

  MakeDrfCalc::SampleInput input;
  input.liveTime = entry.liveTime;
  input.realTime = entry.realTime;

  for( const EntrySource &src : sources )
    input.sources.push_back( src.atMeasurement.source );

  for( const shared_ptr<const PeakDef> &peak : entry.peaks )
  {
    MakeDrfCalc::SamplePeak sp;
    sp.peak = peak;

    // The first declared source the peak is of; a peak of no declared source still takes gammas
    for( size_t i = 0; peak && (sp.source < 0) && (i < entry.sources.size()); ++i )
    {
      if( isSourcePeak( *peak, entry.sources[i].nuclide ) )
        sp.source = static_cast<int>( i );
    }

    input.peaks.push_back( sp );
  }//for( loop over the entry's peaks )

  return input;
}//sampleInput(...)


MakeDrfWorkspace::Computed MakeDrfWorkspace::compute( const bool airAttenuation ) const
{
  Computed answer;
  answer.sources.resize( m_entries.size() );

  // Source keys number the sources in the order their first point comes, across all the entries,
  //  as Make Detector Response does; each source of each entry is its own.
  size_t num_keyed_sources = 0;

  for( size_t entry_index = 0; entry_index < m_entries.size(); ++entry_index )
  {
    const Entry &entry = m_entries[entry_index];
    vector<EntrySource> &sources = answer.sources[entry_index];
    sources = entrySources( entry );

    const MakeDrfCalc::SampleInput input = sampleInput( entry, sources );

    vector<MakeDrfCalc::BackgroundPeak> background_peaks;
    const Background * const back = (entry.backgroundId >= 0) ? background( entry.backgroundId ) : nullptr;
    if( back )
    {
      // Only what was fit for this entry's own source peaks: another entry's are other peaks
      for( const BackgroundPeakFit &fit : entry.backgroundFits )
      {
        if( !fit.kept || !fit.peak )
          continue;

        MakeDrfCalc::BackgroundPeak bp;
        bp.peak = fit.peak;
        bp.liveTime = back->liveTime;
        bp.spectrum = 0;  //the one background of this entry
        background_peaks.push_back( bp );
      }//for( loop over the background's fits )
    }//if( back )

    const MakeDrfCalc::SampleResult result = MakeDrfCalc::samplePoints( input, background_peaks, airAttenuation );

    for( const pair<size_t,string> &err : result.sourceErrors )
    {
      if( (err.first < sources.size()) && sources[err.first].error.empty() )
        sources[err.first].error = err.second;
    }

    for( const MakeDrfCalc::PeakPoint &pt : result.points )
    {
      assert( pt.peak < input.peaks.size() );
      const int src_index = input.peaks[pt.peak].source;
      assert( (src_index >= 0) && (static_cast<size_t>(src_index) < sources.size()) );

      Point point;
      point.entry = entry.id;
      point.source = static_cast<size_t>( src_index );
      point.peak = pt.peak;
      point.point = pt;

      if( pt.status == MakeDrfCalc::PeakPoint::Status::Used )
      {
        EntrySource &src = sources[point.source];
        if( src.sourceKey.empty() )
        {
          const SandiaDecay::Nuclide * const nuc = entry.sources[point.source].nuclide;
          src.sourceKey = (nuc ? nuc->symbol : string("user")) + "#" + std::to_string( num_keyed_sources );
          ++num_keyed_sources;
        }

        point.point.measured.sourceKey = src.sourceKey;
        point.point.measured.fileName = entry.fileName;
        point.point.measured.sampleNumbers = entry.sampleNumbers;

        point.data = MakeDrfCalc::effDataPoint( pt, input );
        const SandiaDecay::Nuclide * const nuc = entry.sources[point.source].nuclide;
        char buffer[128] = { '\0' };
        snprintf( buffer, sizeof(buffer), "%s %.1f keV, %s", (nuc ? nuc->symbol.c_str() : "peak"),
                  pt.energy, entry.fileName.c_str() );
        point.data.source_information = buffer;
      }//if( the peak gave an efficiency )

      answer.points.push_back( std::move(point) );
    }//for( const MakeDrfCalc::PeakPoint &pt : result.points )
  }//for( loop over entries )

  return answer;
}//compute(...)


const MakeDrfWorkspace::Fit &MakeDrfWorkspace::fit( const FitOptions &options )
{
  // Nothing of the workspace is changed until the fit is made: one that can not be leaves the
  //  last one, and its options, as they were.
  std::unique_ptr<Fit> fit = std::make_unique<Fit>();
  fit->options = options;
  fit->geometry = geometryChoice();
  fit->computed = compute( options.airAttenuation );

  vector<Point> &points = fit->computed.points;

  // Which points the curve is fit to
  vector<bool> exclusion_matched( options.excludedPoints.size(), false );
  for( Point &point : points )
  {
    if( point.point.status != MakeDrfCalc::PeakPoint::Status::Used )
      continue;

    point.inFit = true;
    if( !options.entryInFit( point.entry ) )
    {
      point.inFit = false;
      point.excludedWhy = "entry not in fit";
    }
  }//for( Point &point : points )

  // Each point left out is the one of its entry nearest the energy given, if within 0.5 keV: a
  //  neighbor of it, closer than that, is not left out with it.
  for( size_t i = 0; i < options.excludedPoints.size(); ++i )
  {
    const FitOptions::ExcludedPoint &ex = options.excludedPoints[i];
    Point *nearest = nullptr;
    for( Point &point : points )
    {
      if( (point.point.status != MakeDrfCalc::PeakPoint::Status::Used) || (point.entry != ex.entry) )
        continue;

      const double diff = fabs( ex.energy - point.point.energy );
      if( (diff < 0.5) && (!nearest || (diff < fabs( ex.energy - nearest->point.energy ))) )
        nearest = &point;
    }//for( Point &point : points )

    if( !nearest )
      continue;

    exclusion_matched[i] = true;
    if( nearest->inFit )
    {
      nearest->inFit = false;
      nearest->excludedWhy = "point excluded";
    }
  }//for( loop over excluded points )

  for( size_t i = 0; i < options.excludedPoints.size(); ++i )
  {
    if( !exclusion_matched[i] )
      fit->unmatchedExclusions.push_back( options.excludedPoints[i] );
  }

  fitEfficiency( *fit );

  // The coincidence-summing correction: the factors from the DRF of the fit just made, then the
  //  curve fit again to the points with them divided out
  if( options.summing.enabled )
    correctForSumming( *fit );

  MakeDrfCalc::FitResults &results = fit->results;

  // How the peaks were fit: with the detector's peak shape, if one was fit; else as the first of the
  //  spectra fit to says (a shape that is one spectrum's alone is never in its preferences)
  results.peakFitPrefs = m_peakShapePrefs;
  for( const Entry &e : m_entries )
  {
    if( !results.peakFitPrefs && e.peakFitPrefs && options.entryInFit( e.id ) )
      results.peakFitPrefs = e.peakFitPrefs;
  }

  // The FWHM, from the peaks of the points fit to that have a width to give
  vector<shared_ptr<const PeakDef>> fwhm_peaks;
  for( const Point &point : points )
  {
    const Entry * const e = entry( point.entry );
    assert( e );
    if( !e || !point.point.useForFwhm || (point.peak >= e->peaks.size()) )
      continue;

    const bool gives_width = (point.point.status == MakeDrfCalc::PeakPoint::Status::Used) ? point.inFit
                              : ((point.point.status == MakeDrfCalc::PeakPoint::Status::NoSourceGammas)
                                 || (point.point.status == MakeDrfCalc::PeakPoint::Status::NoNetArea));
    if( gives_width && options.entryInFit( point.entry ) )
      fwhm_peaks.push_back( e->peaks[point.peak] );
  }//for( const Point &point : points )

  results.fwhmForm = DetectorPeakResponse::kNumResolutionFnctForm;
  if( !fwhm_peaks.empty() )
  {
    try
    {
      int sqrt_terms = -1;
      if( options.fwhmForm == DetectorPeakResponse::kSqrtPolynomial )
      {
        const int nfwhm = static_cast<int>( fwhm_peaks.size() );
        sqrt_terms = (options.sqrtTerms > 0) ? std::min( options.sqrtTerms, std::min( nfwhm, 6 ) )
                                             : MakeDrfCalc::defaultEquationTerms( nfwhm, 5 );
      }

      const shared_ptr<deque<shared_ptr<const PeakDef>>> peak_deque
              = make_shared<deque<shared_ptr<const PeakDef>>>( begin(fwhm_peaks), end(fwhm_peaks) );
      results.fwhm = MakeDrfFit::performResolutionFitEx( peak_deque, options.fwhmForm, sqrt_terms, {} );
      if( !results.fwhm.coefs.empty() )
        results.fwhmForm = options.fwhmForm;
      if( !results.fwhm.warnings.empty() )
        fit->warnings.push_back( results.fwhm.warnings );
    }catch( std::exception &e )
    {
      results.fwhm = MakeDrfFit::FwhmFitResult();
      fit->warnings.push_back( "The FWHM could not be fit: " + string(e.what()) );
    }
  }else
  {
    fit->warnings.push_back( "No peaks to fit the FWHM to." );
  }//if( !fwhm_peaks.empty() ) / else

  m_fitOptions = options;
  m_fit = std::move( fit );

  return *m_fit;
}//fit(...)


void MakeDrfWorkspace::fitEfficiency( Fit &fit ) const
{
  vector<Point> &points = fit.computed.points;

  // All the points that gave an efficiency go through the conversion to the curve's footing
  //  together, so each has a residual against the curve whether or not it was fit to.
  vector<MeasuredEffPoint> all_measured;
  for( const Point &point : points )
  {
    if( point.point.status == MakeDrfCalc::PeakPoint::Status::Used )
      all_measured.push_back( point.point.measured );
  }

  if( all_measured.empty() )
    throw runtime_error( "There are no efficiency points: add a calibration source spectrum with"
                         " fit peaks of its declared sources." );

  MeasuredDrfPoints all_points;
  all_points.setPoints( all_measured );

  const FitOptions &options = fit.options;
  const bool in_mev = options.efficiencyInMeV;
  const vector<MakeDrfFit::EffFitPoint> all_fit_points
                               = MakeDrfCalc::intrinsicFitPoints( all_points, fit.geometry, in_mev );

  // Match each fit point back to its point by source key and energy (converted exactly as
  //  intrinsicFitPoints does); points sharing both keep their order.
  map<pair<string,float>,deque<size_t>> fit_point_indices;
  for( size_t i = 0; i < all_fit_points.size(); ++i )
    fit_point_indices[{all_fit_points[i].sourceKey, all_fit_points[i].energy}].push_back( i );

  vector<int> point_of_fit_point( all_fit_points.size(), -1 );
  for( size_t i = 0; i < points.size(); ++i )
  {
    const Point &point = points[i];
    if( point.point.status != MakeDrfCalc::PeakPoint::Status::Used )
      continue;

    const float energy = in_mev ? (point.point.measured.energy / 1000.0f) : point.point.measured.energy;
    const map<pair<string,float>,deque<size_t>>::iterator pos
                                  = fit_point_indices.find( {point.point.measured.sourceKey, energy} );
    if( (pos != end(fit_point_indices)) && !pos->second.empty() )
    {
      point_of_fit_point[pos->second.front()] = static_cast<int>( i );
      pos->second.pop_front();
    }
  }//for( size_t i = 0; i < points.size(); ++i )

  vector<bool> used_in_fit( all_fit_points.size(), false );
  vector<MakeDrfFit::EffFitPoint> fit_points;
  vector<MeasuredEffPoint> fit_measured;
  float lower_energy = std::numeric_limits<float>::max(), upper_energy = 0.0f;
  for( size_t i = 0; i < all_fit_points.size(); ++i )
  {
    const int point_index = point_of_fit_point[i];
    if( (point_index < 0) || !points[static_cast<size_t>(point_index)].inFit )
      continue;

    used_in_fit[i] = true;
    fit_points.push_back( all_fit_points[i] );

    const MeasuredEffPoint &measured = points[static_cast<size_t>(point_index)].point.measured;
    fit_measured.push_back( measured );
    lower_energy = std::min( lower_energy, measured.energy );
    upper_energy = std::max( upper_energy, measured.energy );
  }//for( loop over the fit points )

  // A point that could not be put on the curve's footing is in neither
  for( size_t i = 0; i < points.size(); ++i )
  {
    Point &point = points[i];
    if( !point.inFit )
      continue;

    const bool converted = std::find( begin(point_of_fit_point), end(point_of_fit_point),
                                      static_cast<int>(i) ) != end(point_of_fit_point);
    if( !converted )
    {
      point.inFit = false;
      point.data.used_in_fit = false;
      point.excludedWhy = "could not be converted to an intrinsic efficiency";
    }
  }//for( size_t i = 0; i < points.size(); ++i )

  fit.numFitPoints = fit_points.size();
  fit.numOtherPoints = all_fit_points.size() - fit_points.size();

  if( fit_points.empty() )
    throw runtime_error( "No efficiency points are left to fit to: every one is excluded." );

  // The efficiency
  const int npoints = static_cast<int>( fit_points.size() );
  const int nterms = (options.efficiencyTerms > 0) ? options.efficiencyTerms
                                                   : MakeDrfCalc::defaultEfficiencyTerms( fit_points, 7 );
  if( nterms > 8 )
    throw runtime_error( "The efficiency equation can have at most 8 terms." );
  if( nterms > npoints )
    throw runtime_error( "The efficiency equation can not have more terms (" + std::to_string(nterms)
                         + ") than there are points to fit to (" + std::to_string(npoints) + ")." );

  MakeDrfCalc::FitResults &results = fit.results;
  results.eff = MakeDrfFit::performEfficiencyFit( fit_points, nterms, (in_mev ? 1.0 : 1000.0) );
  results.effInMeV = in_mev;
  results.lowerEnergy = lower_energy;
  results.upperEnergy = upper_energy;
  results.geometryType = DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic;
  if( !results.eff.warnings.empty() )
    fit.warnings.push_back( results.eff.warnings );

  // How each point compares with the curve
  const vector<MakeDrfCalc::EffResidual> residuals
                         = MakeDrfCalc::efficiencyResiduals( all_fit_points, results.eff, used_in_fit );
  assert( residuals.size() == all_fit_points.size() );
  for( size_t i = 0; i < all_fit_points.size(); ++i )
  {
    const int point_index = point_of_fit_point[i];
    if( point_index < 0 )
      continue;

    Point &point = points[static_cast<size_t>(point_index)];
    point.data.residual = residuals[i];
    point.data.used_in_fit = used_in_fit[i];
  }//for( loop over fit points )

  // What the DRF records: the points the curve was fit to, and their sources
  fit.measured.setPoints( fit_measured );
  vector<MeasuredSourceInfo> source_infos;
  for( size_t entry_index = 0; entry_index < m_entries.size(); ++entry_index )
  {
    const vector<EntrySource> &sources = fit.computed.sources[entry_index];
    for( const EntrySource &src : sources )
    {
      if( src.sourceKey.empty() )
        continue;

      const bool has_fit_point = std::any_of( begin(fit_measured), end(fit_measured),
                         [&src]( const MeasuredEffPoint &p ){ return p.sourceKey == src.sourceKey; } );
      if( has_fit_point )
        source_infos.push_back( MakeDrfCalc::measuredSourceInfo( src.atMeasurement.source, src.sourceKey,
                                                                src.atMeasurement.assayInfo ) );
    }//for( loop over the entry's sources )
  }//for( loop over entries )
  fit.measured.setSources( source_infos );

}//fitEfficiency(...)


void MakeDrfWorkspace::correctForSumming( Fit &fit ) const
{
  const shared_ptr<const ceelo::DetectorResponse> mc_response = m_mcResponse ? m_mcResponse->response : nullptr;

  // The DRF of the fit to the points as measured - with the Monte Carlo response, whose total
  //  efficiency is what the cascade summing goes by
  shared_ptr<const DetectorPeakResponse> drf
          = MakeDrfCalc::summingDrf( fit.measured, fit.geometry, fit.results, mc_response );

  const string why_not = MakeDrfCalc::whyNoSummingCorrection( drf );
  if( !why_not.empty() )
    throw runtime_error( "The points can not be corrected for summing: " + why_not + "." );

  // Every entry that gave a point, fit to or not, so all are compared with the curve alike
  vector<MakeDrfCalc::SummingSpectrum> spectra;
  vector<int> spectrum_entry_ids;
  for( size_t entry_index = 0; entry_index < m_entries.size(); ++entry_index )
  {
    const Entry &entry = m_entries[entry_index];
    const bool has_point = std::any_of( begin(fit.computed.points), end(fit.computed.points),
      [&entry]( const Point &p ){
        return (p.entry == entry.id) && (p.point.status == MakeDrfCalc::PeakPoint::Status::Used);
    } );
    if( !has_point )
      continue;

    MakeDrfCalc::SummingSpectrum spec;
    spec.input = sampleInput( entry, fit.computed.sources[entry_index] );
    spec.spectrum = entry.spectrum;

    // The random sum-in is a fraction of the area each point came from, after any background subtraction
    spec.netAreas.resize( spec.input.peaks.size(), 0.0 );
    for( const Point &p : fit.computed.points )
    {
      if( (p.entry == entry.id) && (p.peak < spec.netAreas.size()) )
        spec.netAreas[p.peak] = p.point.measured.peakArea;
    }

    spec.label = "entry " + std::to_string( entry.id ) + " (" + entry.fileName
                 + (entry.sampleNumbers.empty() ? string() : (", sample " + entry.sampleNumbers)) + ")";
    spectra.push_back( std::move(spec) );
    spectrum_entry_ids.push_back( entry.id );
  }//for( loop over entries )

  // The factors from that DRF - and, when the correction is large enough to change the efficiency
  //  they go by, once more from the corrected fit's - each pass applied to the points as measured
  const vector<Point> measured_points = fit.computed.points;
  MakeDrfCalc::SummingResult result;
  for( int pass = 0; pass < 2; ++pass )
  {
    if( pass )
    {
      drf = MakeDrfCalc::summingDrf( fit.measured, fit.geometry, fit.results, mc_response );
      fit.computed.points = measured_points;
    }

    result = MakeDrfCalc::summingFactors( spectra, drf, fit.options.summing, fit.options.airAttenuation );

    for( Point &point : fit.computed.points )
    {
      if( point.point.status != MakeDrfCalc::PeakPoint::Status::Used )
        continue;

      const auto pos = std::find( begin(spectrum_entry_ids), end(spectrum_entry_ids), point.entry );
      assert( pos != end(spectrum_entry_ids) );
      if( pos == end(spectrum_entry_ids) )
        continue;

      const vector<MakeDrfCalc::SummingFactor> &factors = result.factors[pos - begin(spectrum_entry_ids)];
      assert( point.peak < factors.size() );
      if( point.peak >= factors.size() )
        continue;

      point.summing = factors[point.peak];
      MakeDrfCalc::applySummingFactor( point.point.measured, point.summing );
      point.data.summing_factor = point.point.measured.summingFactor;
      point.data.cascade_factor = point.point.measured.cascadeFactor;
      point.data.pileup_loss = point.point.measured.pileupLoss;
    }//for( Point &point : fit.computed.points )

    // The curve again, now to the corrected points (its warnings are the new fit's)
    fit.warnings.clear();
    fitEfficiency( fit );

    if( !MakeDrfCalc::summingSecondPassWanted( result ) )
      break;
  }//for( int pass = 0; pass < 2; ++pass )

  if( result.resolvingTime > 0.0 )
  {
    DetectorPeakResponse::PileupResolvingTime tau;
    tau.value = result.resolvingTime;
    tau.uncert = result.resolvingTimeUncert;
    tau.fromSumPeaks = result.resolvingTimeFit;
    if( tau.fromSumPeaks )
    {
      tau.fitValue = tau.value;
      tau.fitUncert = tau.uncert;
    }
    fit.results.pileupResolvingTime = tau;
  }

  fit.summing = std::move( result );
}//correctForSumming(...)


const MakeDrfWorkspace::Fit *MakeDrfWorkspace::lastFit() const
{
  return m_fit.get();
}//lastFit()


void MakeDrfWorkspace::setFitOptions( const FitOptions &options )
{
  m_fitOptions = options;
  m_fit.reset();
}//setFitOptions(...)


const MakeDrfWorkspace::Fit &MakeDrfWorkspace::currentFit( bool *refit )
{
  if( refit )
    *refit = !m_fit;

  if( m_fit )
    return *m_fit;

  return fit( m_fitOptions );
}//currentFit(...)


std::shared_ptr<DetectorPeakResponse> MakeDrfWorkspace::assembleDrf( const std::string &name,
                                                                    const std::string &description )
{
  const Fit &current = currentFit();

  return MakeDrfCalc::assembleDrf( name, description, current.measured, current.geometry,
                                   current.results, m_mcResponse ? m_mcResponse->response : nullptr );
}//assembleDrf(...)


MakeDrfCalc::CalFileInput MakeDrfWorkspace::calFileInput( std::shared_ptr<DetectorPeakResponse> drf,
                                                          std::vector<std::string> *warnings )
{
  const Fit &current = currentFit();
  assert( current.computed.sources.size() == m_entries.size() );

  MakeDrfCalc::CalFileInput input;
  input.fixedGeometry = false;
  input.drf = drf;
  input.airAttenuation = current.options.airAttenuation;

  // The entries, then the backgrounds
  const auto background_index = [this]( const int background_id ) -> int {
    for( size_t i = 0; i < m_backgrounds.size(); ++i )
    {
      if( m_backgrounds[i].id == background_id )
        return static_cast<int>( m_entries.size() + i );
    }
    return -1;
  };//background_index lambda

  for( size_t entry_index = 0; entry_index < m_entries.size(); ++entry_index )
  {
    const Entry &entry = m_entries[entry_index];
    const vector<EntrySource> &sources = current.computed.sources[entry_index];
    assert( sources.size() == entry.sources.size() );

    MakeDrfCalc::CalFileSample sample;
    sample.spectrum = entry.spectrum;

    // The file's spectrum says what the efficiencies were computed with - a start time that was
    //  given for a spectrum with none, and the times of the samples and detectors it sums - and,
    //  if it has no title, the file it is from: the spectra of the file are then told apart.
    const bool other_times = entry.spectrum
        && ((!SpecUtils::is_special( entry.startTime ) && (entry.spectrum->start_time() != entry.startTime))
            || (fabs( entry.spectrum->live_time() - entry.liveTime ) > 1.0E-6*entry.liveTime)
            || (fabs( entry.spectrum->real_time() - entry.realTime ) > 1.0E-6*entry.realTime));
    // (Make Detector Response takes a spectrum whose title has "back" or "bgr" in it to be a
    //  background, and reads a distance after a '@' in one; a file name with either is not used.)
    const bool untitled = entry.spectrum && SpecUtils::trim_copy( entry.spectrum->title() ).empty()
                          && !entry.fileName.empty() && (entry.fileName.find( '@' ) == string::npos)
                          && !SpecUtils::icontains( entry.fileName, "back" )
                          && !SpecUtils::icontains( entry.fileName, "bgr" );
    if( other_times || untitled )
    {
      const shared_ptr<SpecUtils::Measurement> spectrum = make_shared<SpecUtils::Measurement>( *entry.spectrum );
      if( other_times )
      {
        if( !SpecUtils::is_special( entry.startTime ) )
          spectrum->set_start_time( entry.startTime );
        spectrum->set_gamma_counts( spectrum->gamma_counts(), static_cast<float>( entry.liveTime ),
                                    static_cast<float>( entry.realTime ) );
      }
      if( untitled )
        spectrum->set_title( entry.fileName );
      sample.spectrum = spectrum;
    }//if( the spectrum is not as the file should have it )

    sample.isBackground = false;
    sample.manufacturer = entry.manufacturer;
    sample.instrumentId = entry.instrumentId;
    sample.instrumentType = entry.instrumentType;
    sample.instrumentModel = entry.instrumentModel;
    sample.detectorType = entry.detectorType;
    sample.background = (entry.backgroundId >= 0) ? background_index( entry.backgroundId ) : -1;

    sample.inFit = current.options.entryInFit( entry.id );

    // The peaks the curve was fit to...
    set<size_t> fit_peaks;
    for( const Point &point : current.computed.points )
    {
      if( (point.entry == entry.id) && point.inFit )
        fit_peaks.insert( point.peak );
    }

    // ...and, by source, the energies of its other candidates: left out of the fit, or giving no
    //  efficiency - even those of a source that can not be used as it is described, which give one
    //  once it is corrected.
    vector<vector<double>> not_fit( entry.sources.size() );
    for( size_t i = 0; i < entry.peaks.size(); ++i )
    {
      const shared_ptr<const PeakDef> &peak = entry.peaks[i];
      if( !peak )
        continue;

      const bool fit_to = (fit_peaks.count( i ) != 0);
      sample.peaks.emplace_back( peak, fit_to );

      for( size_t j = 0; !fit_to && (j < entry.sources.size()); ++j )
      {
        if( isSourcePeak( *peak, entry.sources[j].nuclide ) )
        {
          not_fit[j].push_back( MakeDrfCalc::peakGammaEnergy( *peak ) );
          break;  //a peak is of the first source it can be, as in #sampleInput
        }
      }
    }//for( loop over the entry's peaks )

    for( size_t i = 0; i < entry.sources.size(); ++i )
    {
      const SourceSpec &spec = entry.sources[i];
      const MakeDrfCalc::CalSource &at_meas = sources[i].atMeasurement.source;

      MakeDrfCalc::CalFileSource source;
      source.spec = spec;
      source.peaksNotFitTo = not_fit[i];

      if( sources[i].error.empty() )
      {
        source.activityAtMeasurement = at_meas.activity;

        // What other programs read of a source
        MakeDrfCalc::SourceRemarkInput remark;
        remark.nuclide = at_meas.nuclide;
        remark.activity = at_meas.activity;
        remark.useCurie = false;
        if( at_meas.shieldMaterial )
        {
          remark.hasShielding = true;
          remark.shieldAtomicNumber = at_meas.shieldMaterial->massWeightedAtomicNumber();
          remark.shieldArealDensity = at_meas.shieldMaterial->density * at_meas.shieldThickness;
        }else if( (at_meas.shieldAtomicNumber >= 1.0) && (at_meas.shieldArealDensity > 0.0) )
        {
          remark.hasShielding = true;
          remark.shieldAtomicNumber = at_meas.shieldAtomicNumber;
          remark.shieldArealDensity = at_meas.shieldArealDensity;
        }
        if( at_meas.nuclide && !PeakDef::ageSetNotAllowed( at_meas.nuclide ) && (at_meas.age >= 0.0) )
          remark.ageText = PhysicalUnits::printToBestTimeUnits( at_meas.age, 4 );
        remark.distance = at_meas.distance;
        remark.distanceUncert = at_meas.distanceUncert;
        sample.sourceRemarks.push_back( "Source: " + MakeDrfCalc::gadrasLikeSourceString( remark ) );
      }//if( the source is usable )

      sample.titleDistance = spec.distance;
      sample.sources.push_back( std::move(source) );
    }//for( loop over the entry's sources )

    // The sources the file recorded but the fit did not use, as they were (no remark: other
    //  programs would take one as a source of the spectrum)
    for( const MakeDrfCalc::CalFileSource &held : entry.heldSources )
    {
      const bool replaced = std::any_of( begin(entry.sources), end(entry.sources),
                    [&held]( const SourceSpec &s ){ return s.nuclide == held.spec.nuclide; } );
      if( !replaced )
        sample.sources.push_back( held );
    }

    input.samples.push_back( std::move(sample) );
  }//for( loop over entries )

  for( const Background &background : m_backgrounds )
  {
    MakeDrfCalc::CalFileSample sample;
    sample.spectrum = background.spectrum;
    sample.isBackground = true;

    // The peaks of one entry are each a peak of their own - the two of a doublet, say - and all
    //  are kept.  One of another entry at the place of one already there is the same background
    //  peak fit again, which anything reading the file would add to the first: it is left out.
    bool shared_peak = false;
    for( const Entry &entry : m_entries )
    {
      if( entry.backgroundId != background.id )
        continue;

      sample.manufacturer = entry.manufacturer;
      sample.instrumentId = entry.instrumentId;
      sample.instrumentType = entry.instrumentType;
      sample.instrumentModel = entry.instrumentModel;
      sample.detectorType = entry.detectorType;

      const size_t num_of_other_entries = sample.peaks.size();
      for( const BackgroundPeakFit &fit : entry.backgroundFits )
      {
        if( !fit.kept || !fit.peak )
          continue;

        const bool have = std::any_of( begin(sample.peaks), begin(sample.peaks) + static_cast<std::ptrdiff_t>( num_of_other_entries ),
          [&fit]( const pair<shared_ptr<const PeakDef>,bool> &other ){
            return fabs( other.first->mean() - fit.peak->mean() ) < 1.5*other.first->sigma();
          } );

        shared_peak = (shared_peak || have);
        if( !have )
          sample.peaks.emplace_back( fit.peak, true );
      }//for( loop over what was fit in the background for the entry )
    }//for( loop over entries )

    if( shared_peak && warnings )
      warnings->push_back( "Background '" + background.fileName + "' was subtracted from more than one"
                           " spectrum with peaks at the same energies; the file keeps one fit of each of its"
                           " peaks, so those spectra's efficiencies may differ slightly when it is loaded again." );

    input.samples.push_back( std::move(sample) );
  }//for( loop over backgrounds )

  return input;
}//calFileInput(...)


MakeDrfCalc::CsvSummaryInput MakeDrfWorkspace::csvSummaryInput( const std::string &name,
                                                         const std::string &description,
                                                         std::shared_ptr<const DetectorPeakResponse> drf )
{
  const Fit &current = currentFit();

  MakeDrfCalc::CsvSummaryInput input;
  input.name = name;
  input.description = description;
  input.fit = current.results;
  for( const Point &point : current.computed.points )
  {
    if( point.inFit )
      input.dataPoints.push_back( point.data );
  }
  input.measured = current.measured;
  input.efficiencyMultiple = current.geometry.efficiencyMultiple;
  input.diameter = current.geometry.diameter;
  input.setback = current.geometry.setback;
  input.geometry = current.geometry.geometry;
  input.drf = drf;

  return input;
}//csvSummaryInput(...)


std::vector<std::string> MakeDrfWorkspace::loadCalFile( const MakeDrfCalc::CalFileContents &contents,
                                                        const std::string &fileKey,
                                                        const std::string &fileName )
{
  vector<string> warnings = contents.warnings;

  const auto usable = []( const MakeDrfCalc::CalFileContents::Sample &sample ) -> bool {
    return !sample.isBackground && sample.spectrum && !sample.sources.empty() && !sample.peaks.empty();
  };

  if( std::none_of( begin(contents.samples), end(contents.samples), usable ) )
    throw runtime_error( "The file has no spectrum with both peaks and the sources they are of recorded,"
                         " so is not a detector characterization that can be loaded." );

  // Nothing below fails
  clear();

  // The peak shape the file's DRF records is the detector's
  m_peakShapePrefs = contents.drf ? contents.drf->peakFitDetPrefs() : nullptr;

  const size_t num_backgrounds = static_cast<size_t>( std::count_if( begin(contents.samples), end(contents.samples),
           []( const MakeDrfCalc::CalFileContents::Sample &sample ){ return sample.isBackground; } ) );
  const bool links_recorded = std::any_of( begin(contents.samples), end(contents.samples),
           []( const MakeDrfCalc::CalFileContents::Sample &sample ){ return sample.background >= 0; } );
  if( (num_backgrounds > 1) && !links_recorded )
    warnings.push_back( "The file has " + std::to_string(num_backgrounds) + " background spectra, and does"
                        " not say which is of which spectrum, so none was subtracted." );

  FitOptions options;
  options.airAttenuation = contents.airAttenuation.value_or( true );

  // The entry and energy (keV) of each peak the file says the curve was not fit to
  vector<pair<int,double>> not_fit_to;

  for( const MakeDrfCalc::CalFileContents::Sample &sample : contents.samples )
  {
    if( sample.isBackground )
      continue;

    if( !usable( sample ) )
    {
      warnings.push_back( "Sample " + std::to_string(sample.sampleNumber) + " has no "
                          + string( sample.sources.empty() ? "sources recorded" : "peaks" ) + ", so was not loaded." );
      continue;
    }

    const auto key_of = [&fileKey]( const MakeDrfCalc::CalFileContents::Sample &s ){
      return spectrumKey( fileKey, { s.sampleNumber }, { s.spectrum->detector_name() } );
    };

    Entry entry;
    entry.key = key_of( sample );
    entry.fileName = fileName;
    entry.sampleNumbers = std::to_string( sample.sampleNumber );
    entry.detectorNames = { sample.spectrum->detector_name() };
    entry.spectrum = sample.spectrum;
    entry.liveTime = sample.spectrum->live_time();
    entry.realTime = sample.spectrum->real_time();
    entry.startTime = sample.spectrum->start_time();
    entry.manufacturer = contents.manufacturer;
    entry.instrumentId = contents.instrumentId;
    entry.instrumentType = contents.instrumentType;
    entry.instrumentModel = contents.instrumentModel;
    entry.detectorType = contents.detectorType;
    entry.peakFitPrefs = contents.drf ? contents.drf->peakFitDetPrefs() : nullptr;

    // Make Detector Response fits with only the sources of used peaks: one none of whose peaks are
    //  used, in a spectrum where another source's are, it hides and leaves out (yet saves).  Fitting
    //  with it here would add its lines to the other sources' peaks, so it is held, not loaded.  One
    //  that can not be used as recorded (e.g. dated after the measurement) adds no lines, but leaves
    //  out the peaks it would add to (MakeDrfCalc::samplePoints).  So it is loaded, to be corrected -
    //  as this workspace saved it - unless that would leave out a used peak, changing the fit.
    const auto has_used_peak = [&sample]( const MakeDrfCalc::CalFileSource &source ) -> bool {
      return std::any_of( begin(sample.peaks), end(sample.peaks), [&source]( const shared_ptr<const PeakDef> &p ){
        return p && isSourcePeak( *p, source.spec.nuclide );
      } );
    };
    const bool any_used = std::any_of( begin(sample.sources), end(sample.sources), has_used_peak );

    // Whether `nuc` has a line at a used peak of another nuclide, as MakeDrfCalc::samplePoints judges it
    const auto at_used_peak = [&sample]( const SandiaDecay::Nuclide * const nuc ) -> bool {
      SandiaDecay::NuclideMixture mix;
      mix.addAgedNuclideByActivity( nuc, 1.0, PeakDef::defaultDecayTime( nuc, nullptr ) );
      const vector<SandiaDecay::EnergyRatePair> lines
                      = mix.photons( 0.0, SandiaDecay::NuclideMixture::HowToOrder::OrderByEnergy );
      double max_rate = 0.0;
      for( const SandiaDecay::EnergyRatePair &line : lines )
        max_rate = std::max( max_rate, line.numPerSecond );

      for( const shared_ptr<const PeakDef> &p : sample.peaks )
      {
        if( !p || !p->useForDrfIntrinsicEffFit() || (p->parentNuclide() == nuc) )
          continue;

        const double energy = MakeDrfCalc::peakGammaEnergy( *p );
        const double width = MakeDrfCalc::sm_photopeakClusterSigma * (p->gausPeak() ? p->sigma() : 0.25*p->roiWidth());
        for( const SandiaDecay::EnergyRatePair &line : lines )
        {
          if( (fabs( line.energy - energy ) < width) && (line.numPerSecond > 1.0E-3*max_rate) )
            return true;
        }
      }//for( loop over peaks )
      return false;
    };//at_used_peak

    // The peaks the curve was not fit to were written as not for the efficiency; those of a source
    //  are candidates again here, with the fit options saying to leave them out.
    vector<pair<const SandiaDecay::Nuclide *,double>> not_fit;
    for( const MakeDrfCalc::CalFileSource &source : sample.sources )
    {
      if( any_used && source.spec.nuclide && !has_used_peak( source ) )
      {
        string error;
        sourceAtMeasurement( source.spec, entry.startTime, &error );
        if( error.empty() || at_used_peak( source.spec.nuclide ) )
        {
          entry.heldSources.push_back( source );
          warnings.push_back( "Sample " + std::to_string(sample.sampleNumber) + ": none of the peaks of its "
                              + source.spec.nuclide->symbol + " source are used, so - as in Make Detector"
                              " Response - that source is not part of the fit (it is kept in the file)."
                              + (error.empty() ? string() : (" It also can not be used as recorded: " + error)) );
          continue;
        }
      }//if( no peak of the source is used )

      entry.sources.push_back( source.spec );
      for( const double energy : source.peaksNotFitTo )
        not_fit.emplace_back( source.spec.nuclide, energy );
    }//for( loop over the sample's sources )

    for( const shared_ptr<const PeakDef> &peak : sample.peaks )
    {
      if( !peak )
        continue;

      const double energy = MakeDrfCalc::peakGammaEnergy( *peak );
      const bool was_candidate = std::any_of( begin(not_fit), end(not_fit),
        [&peak, energy]( const pair<const SandiaDecay::Nuclide *,double> &nuc_energy ){
          return (peak->parentNuclide() == nuc_energy.first) && (fabs( energy - nuc_energy.second ) < 0.01);
        } );

      if( was_candidate && !peak->useForDrfIntrinsicEffFit() )
      {
        const shared_ptr<PeakDef> candidate = make_shared<PeakDef>( *peak );
        candidate->setUseForDrfIntrinsicEffFit( true );
        entry.peaks.push_back( candidate );
      }else
      {
        entry.peaks.push_back( peak );
      }
    }//for( loop over the sample's peaks )

    // (a file has one set of preferences: a shape fit to this spectrum alone is only in its peaks)
    const shared_ptr<const PeakFitDetPrefs> detector_shape = peakShapePrefs();
    entry.ownPeakShape = (detector_shape && !peaksHaveShape( entry.peaks, entry.spectrum, *detector_shape ));

    // Its background: the one the file says, or the file's only one
    const MakeDrfCalc::CalFileContents::Sample *back = nullptr;
    if( (sample.background >= 0) && (static_cast<size_t>(sample.background) < contents.samples.size()) )
    {
      back = &(contents.samples[sample.background]);
    }else if( !links_recorded && (num_backgrounds == 1) )
    {
      for( const MakeDrfCalc::CalFileContents::Sample &other : contents.samples )
        back = other.isBackground ? &other : back;
    }

    if( back && back->spectrum && (back->spectrum->live_time() > 0.0f) )
    {
      Background background;
      background.key = key_of( *back );
      background.fileName = fileName;
      background.sampleNumbers = std::to_string( back->sampleNumber );
      background.spectrum = back->spectrum;
      background.liveTime = back->spectrum->live_time();

      // What was subtracted is what the file has of the background at this entry's source peaks:
      //  each of its peaks once, with the source peak it is nearest
      for( const shared_ptr<const PeakDef> &back_peak : back->peaks )
      {
        if( !back_peak || !back_peak->useForDrfIntrinsicEffFit() )
          continue;

        shared_ptr<const PeakDef> nearest;
        for( const shared_ptr<const PeakDef> &peak : entry.peaks )
        {
          const bool of_source = std::any_of( begin(entry.sources), end(entry.sources),
                         [&peak]( const SourceSpec &s ){ return isSourcePeak( *peak, s.nuclide ); } );
          const double diff = fabs( back_peak->mean() - peak->mean() );
          if( of_source && (diff < 1.5*peak->sigma())
              && (!nearest || (diff < fabs( back_peak->mean() - nearest->mean() ))) )
            nearest = peak;
        }//for( loop over the entry's peaks )

        if( !nearest )
          continue;

        BackgroundPeakFit fit;
        fit.energy = MakeDrfCalc::peakGammaEnergy( *nearest );
        fit.nuclide = nearest->parentNuclide() ? nearest->parentNuclide()->symbol : string();
        fit.area = back_peak->peakArea();
        fit.areaUncert = back_peak->peakAreaUncert();
        fit.significance = (fit.areaUncert > 0.0) ? (fit.area / fit.areaUncert) : 0.0;
        fit.meanShift = back_peak->mean() - nearest->mean();
        fit.kept = true;
        fit.peak = back_peak;
        entry.backgroundFits.push_back( std::move(fit) );
      }//for( loop over the background's peaks )

      entry.backgroundId = addBackground( std::move(background) );
    }//if( it has a background )

    const int entry_id = addOrReplaceEntry( std::move(entry) );
    if( !sample.inFit )
      options.excludedEntries.insert( entry_id );
    for( const pair<const SandiaDecay::Nuclide *,double> &nuc_energy : not_fit )
      not_fit_to.emplace_back( entry_id, nuc_energy.second );
  }//for( loop over the file's samples )

  // What the curve was compared with, but not fit to: the peaks not fit to that give an efficiency
  //  (one that does not - nothing left of it after its background, say - is not fit to anyway)
  {
    const Computed computed = compute( options.airAttenuation );
    for( const pair<int,double> &entry_energy : not_fit_to )
    {
      const bool gives_point = std::any_of( begin(computed.points), end(computed.points),
        [&entry_energy]( const Point &point ){
          return (point.entry == entry_energy.first)
                 && (point.point.status == MakeDrfCalc::PeakPoint::Status::Used)
                 && (fabs( point.point.energy - entry_energy.second ) < 0.01);
        } );

      // The points of a spectrum left out as a whole are left out with it
      if( gives_point && !options.excludedEntries.count( entry_energy.first ) )
      {
        FitOptions::ExcludedPoint excluded;
        excluded.entry = entry_energy.first;
        excluded.energy = entry_energy.second;
        options.excludedPoints.push_back( excluded );
      }
    }//for( loop over the peaks not fit to )
  }

  // The equations, as the file's DRF has them
  if( contents.drf )
  {
    const DetectorPeakResponse &drf = *contents.drf;
    if( drf.efficiencyFcnType() == DetectorPeakResponse::kExpOfLogPowerSeries )
    {
      options.efficiencyTerms = static_cast<int>( drf.efficiencyExpOfLogsCoeffs().size() );
      options.efficiencyInMeV = (drf.efficiencyEnergyUnits() > 10.0f*static_cast<float>(PhysicalUnits::keV));
    }

    if( drf.hasResolutionInfo() )
    {
      options.fwhmForm = drf.resolutionFcnType();
      if( options.fwhmForm == DetectorPeakResponse::kSqrtPolynomial )
        options.sqrtTerms = static_cast<int>( drf.resolutionFcnCoefficients().size() );
    }

    // The coincidence-summing correction, if its points had one, with the resolving time it used
    const shared_ptr<const MeasuredDrfPoints> drf_points = drf.measuredPoints();
    if( drf_points && std::any_of( begin(drf_points->points()), end(drf_points->points()),
                                   []( const MeasuredEffPoint &p ){ return p.summingCorrected(); } ) )
    {
      const optional<DetectorPeakResponse::PileupResolvingTime> &tau = drf.pileupResolvingTime();
      options.summing.enabled = true;
      options.summing.fitResolvingTime = (!tau || tau->fromSumPeaks);  //as Make Detector Response re-seeds it
      options.summing.resolvingTime = tau ? tau->value : 0.0;
    }
  }//if( contents.drf )

  setFitOptions( options );

  return warnings;
}//loadCalFile(...)
