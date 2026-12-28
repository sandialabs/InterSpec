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
#include <mutex>
#include <atomic>
#include <thread>
#include <iostream>
#include <algorithm>

#include <boost/bind/bind.hpp>
#include <boost/math/tools/roots.hpp>
#include <boost/math/tools/minima.hpp>
#include <boost/math/distributions/chi_squared.hpp>

#include <Wt/Utils.h>
#include <Wt/WText.h>
#include <Wt/WImage.h>
#include <Wt/WLabel.h>
#include <Wt/WTable.h>
#include <Wt/WComboBox.h>
#include <Wt/WCheckBox.h>
#include <Wt/WLineEdit.h>
#include <Wt/WTableCell.h>
#include <Wt/WPushButton.h>
#include <Wt/WServer.h>
#include <boost/asio/post.hpp>
#include <Wt/WIOService.h>
#include <Wt/WApplication.h>
#include <Wt/WRegExpValidator.h>
#include <Wt/WSuggestionPopup.h>

#include <Wt/Json/Array.h>
#include <Wt/Json/Value.h>
#include <Wt/Json/Object.h>
#include <Wt/Json/Serializer.h>

#include "SpecUtils/SpecFile.h"
#include "SpecUtils/StringAlgo.h"
#include "SpecUtils/SpecUtilsAsync.h"
#include "SpecUtils/D3SpectrumExport.h"


#include "InterSpec/PeakDef.h"
#include "InterSpec/PeakFit.h"
#include "InterSpec/AppUtils.h"
#include "InterSpec/SpecMeas.h"
#if( USE_QR_CODES )
#include "InterSpec/QrCode.h"
#endif
#include "InterSpec/AuxWindow.h"
#include "InterSpec/DrfSelect.h"
#include "InterSpec/DrfModifyCalc.h"
#include "InterSpec/InterSpec.h"
#include "InterSpec/PeakModel.h"
#include "InterSpec/ColorTheme.h"
#include "InterSpec/HelpSystem.h"
#include "InterSpec/MaterialDB.h"
#include "InterSpec/WidgetUtils.h"
#include "InterSpec/SimpleDialog.h"
#include "InterSpec/PhysicalUnits.h"
#include "InterSpec/MakeFwhmForDrf.h"
#include "InterSpec/SwitchCheckbox.h"
#include "InterSpec/ShieldingSelect.h"
#include "InterSpec/UndoRedoManager.h"
#include "InterSpec/UserPreferences.h"
#include "InterSpec/ReferenceLineInfo.h"
#include "InterSpec/DetectionLimitTool.h"
#include "InterSpec/DetectionLimitCalc.h"
#include "InterSpec/NativeFloatSpinBox.h"
#include "InterSpec/MassAttenuationTool.h"
#include "InterSpec/DecayDataBaseServer.h"
#include "InterSpec/GammaInteractionCalc.h"
#include "InterSpec/D3SpectrumDisplayDiv.h"
#include "InterSpec/DetectorPeakResponse.h"
#include "InterSpec/IsotopeNameFilterModel.h"
#include "InterSpec/PhysicalUnitsLocalized.h"
#include "InterSpec/ShieldingSourceDisplay.h"
#include "InterSpec/ReferencePhotopeakDisplay.h"

using namespace std;
using namespace Wt;

#define MU_CHARACTER "\xCE\xBC"

namespace
{

bool use_curie_units()
{
  InterSpec *interspec = InterSpec::instance();
  if( !interspec )
    return true;
  
  return !UserPreferences::preferenceValue<bool>( "DisplayBecquerel", interspec );
}//bool use_curie_units()

}//namespace

// We cant have MdaPeakRow in a private namespace since we forward declare it in the header.
class MdaPeakRow : public WContainerWidget
{
protected:
  DetectionLimitTool::MdaPeakRowInput m_input;
  
  const SandiaDecay::Nuclide *const m_nuclide;
  
  WText *m_title;
  WText *m_title_info;
  
  SwitchCheckbox *m_use_for_likelihood;
  
  /** The energy, in keV that the ROI starts at.
   When the user enters a value, it will be rounded to cover a whole channel; however, even if this wasnt done, I *think* things would
   work out okay (e.g., uncertainties should be calculated correctly, I think).
   */
  NativeFloatSpinBox *m_roi_start;
  
  /** Upper range of the ROI - again rounded when users change the value. */
  NativeFloatSpinBox *m_roi_end;
  
  /** These are the number of channels outside the ROI to use to compute the ROI line for Curie-style limits.  */
  NativeFloatSpinBox *m_num_side_channels;
  
  
  WComboBox *m_continuum;
  WText *m_poisonLimit;
  
  /** The upper-limits of activity.
   
   If computing for activity limits, then will be at the specified distance.
   If computing for distance limits, will be at 1-meter.
   */
  double m_simple_mda;
  double m_simple_excess_counts;
  
  /** The maximum detection distance - only filled out if computing for distance limits.  */
  double m_simple_max_det_dist;
  
  /** Wether of not to fix the continuum for the likelihood based limit to the bins on either side of the ROI, the full ROI, or let float
   and change dependent on the activity. */
  Wt::WComboBox *m_decon_cont_norm_method;
  
  Wt::Signal<> m_changed;
  
  
  void handleUseForLikelihoodChanged()
  {
    const bool use = m_use_for_likelihood->isChecked();
    m_decon_cont_norm_method->setEnabled( use );
    
    const bool fixed_at_edges
      = (DetectionLimitCalc::continuum_norm_from_index( m_decon_cont_norm_method->currentIndex() )
         == DetectionLimitCalc::DeconContinuumNorm::FixedByEdges);
    m_continuum->setEnabled( use && !fixed_at_edges );
    if( fixed_at_edges )
    {
      assert( m_continuum->currentIndex() == 0 );
      assert( m_input.decon_continuum_type == PeakContinuum::OffsetType::Linear );
      m_continuum->setCurrentIndex( 0 );
      m_input.decon_continuum_type = PeakContinuum::OffsetType::Linear;
    }
    
    m_input.use_for_likelihood = use;
    emitChanged();
  }
  
  
  void setSimplePoisonTxt()
  {
    try
    {
      const bool fixed_geom = m_input.drf->isFixedGeometry();
      const DetectorPeakResponse::EffGeometryType det_geom = m_input.drf->geometryType();
      const float &energy = m_input.energy;
      const double &distance = m_input.distance;
      const bool useCuries = use_curie_units();
      const double det_eff = fixed_geom ? m_input.drf->farFieldIntrinsicEfficiency(energy)
      : m_input.drf->efficiency(energy, distance);
      const double counts_4pi = ((m_input.do_air_attenuation && !fixed_geom)
                                 ? m_input.counts_per_bq_into_4pi_with_air
                                 : m_input.counts_per_bq_into_4pi__);
      // `counts_per_bq_into_4pi__` is at the REFERENCE exposure while the Currie result below is for
      //  the projected measurement; without lining them up the activity would be wrong by the ratio.
      //  Exactly 1 unless a background reference is being projected.  \sa MdaPeakRowInput::exposure_ratio
      const double gammas_per_bq = counts_4pi * det_eff * m_input.exposure_ratio;

      const DetectionLimitCalc::CurrieMdaInput input = currieInput();
      
      const DetectionLimitCalc::CurrieMdaResult result = DetectionLimitCalc::currie_mda_calc( input );
      //print_summary( cout, result, -1.0f );
      
      m_simple_excess_counts = result.source_counts;
      m_simple_mda = result.upper_limit / gammas_per_bq;
      m_simple_max_det_dist = -1;
      
      switch( m_input.limit_type )
      {
        case DetectionLimitTool::LimitType::Activity:
        {
          if( result.source_counts > result.decision_threshold )
          {
            // There is enough excess counts that we would reliably detect this activity, so we will
            //  give the activity range.
            //
            // The nominal value quoted is the ISO 11929-1:2019 best estimate, Formula (44), not the
            //  primary result `source_counts` - see `CurrieMdaResult::best_estimate`.  The decision
            //  just above is still made on the primary result, per clause 10.  The range is already
            //  the truncated interval from the same distribution, so it does not change.
            const float lower_act = result.lower_limit / gammas_per_bq;
            const float upper_act = result.upper_limit / gammas_per_bq;
            const float nominal_act = result.best_estimate / gammas_per_bq;

            const string lowerstr = PhysicalUnits::printToBestActivityUnits( lower_act, 2, useCuries )
            + DetectorPeakResponse::det_eff_geom_type_postfix( det_geom );
            const string upperstr = PhysicalUnits::printToBestActivityUnits( upper_act, 2, useCuries )
            + DetectorPeakResponse::det_eff_geom_type_postfix( det_geom );
            const string nomstr = PhysicalUnits::printToBestActivityUnits( nominal_act, 2, useCuries )
            + DetectorPeakResponse::det_eff_geom_type_postfix( det_geom );
            
            //cout << "At " << m_input.energy << "keV observed " << result.source_counts
            //     << " counts, at distance " << PhysicalUnits::printToBestLengthUnits(m_input.distance)
            //     << ", leading to nominal activity " << nomstr
            //     << endl;
            
            m_poisonLimit->setText( WString("<table><tr><td style=\"padding-right:5px\">{1}</td><td>{2}</td></tr>"
                                   "<tr><td>{3}</td><td>[{4}, {5}]</td></tr></table>")
                                   .arg(WString::tr("dlt-nominal"))
                                   .arg(nomstr)
                                   .arg(WString::tr("dlt-range"))
                                   .arg(lowerstr)
                                   .arg(upperstr) );
            m_poisonLimit->setToolTip( WString::tr("dlt-detected-activity-tt") );
          }else if( result.upper_limit < 0 )
          {
            // This can happen when there are a lot fewer counts in the peak region than predicted
            //  from the sides - since this is non-sensical, we'll just say zero.
            const string unitstr = (useCuries ? "Ci" : "Bq") + DetectorPeakResponse::det_eff_geom_type_postfix( det_geom );
            m_poisonLimit->setText( WString("<div>{1}</div><div>{2}</div>")
                                   .arg(WString::tr("dlt-limit-lt-zero").arg(unitstr))
                                   .arg(WString::tr("dlt-sig-fewer-counts")) );
            m_poisonLimit->setToolTip( WString::tr("dlt-fewer-counts-tt") );
          }else
          {
            // We will provide the upper bound on activity.
            const double simple_mda = result.upper_limit / gammas_per_bq;
            const string mdastr = PhysicalUnits::printToBestActivityUnits( simple_mda, 2, useCuries )
            + DetectorPeakResponse::det_eff_geom_type_postfix( det_geom );
            
            // A systematic uncertainty at or above 1/k_beta leaves no finite detection limit (-999)
            const double det_limit = result.detection_limit / gammas_per_bq;
            const string det_limit_str = (result.detection_limit <= -999.0f)
                        ? WString::tr("n/a").toUTF8()
                        : (PhysicalUnits::printToBestActivityUnits( det_limit, 2, useCuries )
                           + DetectorPeakResponse::det_eff_geom_type_postfix( det_geom ));
           
            const WString txt = WString("<table><tr><td style=\"padding-right: 5px\">{1}</td><td>{2}</td></tr>"
            "<tr><td style=\"padding-right: 5px\">{3}</td><td>{4}</td></tr></table>")
            .arg(WString::tr("dlt-upper-limit"))
            .arg(mdastr)
            .arg(WString::tr("dlt-critical-limit"))
            .arg(det_limit_str);
            
            m_poisonLimit->setText( txt );
            m_poisonLimit->setToolTip( WString::tr("dlt-limit-tt") );
          }
          
          break;
        }//case DetectionLimitTool::LimitType::Activity:
          
        case DetectionLimitTool::LimitType::Distance:
        {
          // We will iterate to find the distance in the below.
          //  If we arent taking into account attenuation in the air, its easy to solve for the
          //  distance.
          //  But, even if taking into account the air attenuation, the distance is still solvable
          //  in something like Mathematica, but the equation is like
          //   x^{-2}*exp(-0.000942*x) = A_{lim}  (where exp(-0.000942*x) is attenuation in air
          //    for 661 keV, and A_{lim} is for at one meter, and x is meters)
          //  so, for the moment its easier to just be consistent and use an iterative approach
          //  always.
          shared_ptr<const DetectorPeakResponse> drf = m_input.drf;
          if( !drf || !drf->isValid() )
            throw runtime_error( "DRF invalid" );
          
          // Round detection probability to nearest 1 decimal place.
          const double rnd_cl_percent = std::round(1000.0*input.detection_probability) / 10.0;
          
          const double activity = m_input.activity;
          if( activity <= 0.0 )
            throw runtime_error( "No activity specified" );
          
          // The DRF's own efficiency at a distance, as the activity limit and the deconvolution
          //  distance limit use.  For a geometry-modeled response each query is a ray trace (~ms),
          //  and the searches below make dozens, so it is taken as the flat-disk efficiency times the
          //  response's correction to it, k(d) = efficiency / flatDiskEfficiency - which varies
          //  slowly with distance, and not at all far away - evaluated as needed at 5 nodes per
          //  decade from 1 cm to 100 m, and interpolated in log-distance between them.
          const bool interpolate_eff = drf->ceeloResponse() && !drf->isFixedGeometry();
          map<int,double> k_at_node;  //node n is at 10^(n/5) cm
          auto det_eff_at = [this, &drf, &k_at_node, interpolate_eff]( const double dist ) -> double {
            const float energy = m_input.energy;
            if( !interpolate_eff )
              return drf->efficiency( energy, dist );

            const auto k_node = [&]( const int n ) -> double {
              map<int,double>::const_iterator pos = k_at_node.find( n );
              if( pos == end(k_at_node) )
              {
                const double node_dist = std::pow( 10.0, n / 5.0 ) * PhysicalUnits::cm;
                const double flat = drf->flatDiskEfficiency( energy, node_dist );
                const double k = (flat > 0.0) ? (drf->efficiency( energy, node_dist ) / flat) : 1.0;
                pos = k_at_node.emplace( n, k ).first;
              }
              return pos->second;
            };//k_node

            const double dist_cm = std::max( dist / PhysicalUnits::cm, 1.0E-9 );
            const double x = std::min( std::max( 5.0*std::log10( dist_cm ), 0.0 ), 20.0 );
            const int n = std::min( static_cast<int>( std::floor( x ) ), 19 );
            const double frac = x - n;
            const double k = (1.0 - frac)*k_node( n ) + frac*k_node( n + 1 );
            return k * drf->flatDiskEfficiency( energy, dist );
          };//det_eff_at

          // Make a convenience lambda that returns the expected counts, taking into account both the
          //  detector efficiency and attenuation in the air.
          auto counts_at_distance = [this,activity,&det_eff_at]( const double dist ) -> double {
            const double counts_4pi_no_air = m_input.counts_per_bq_into_4pi__;
            const double det_eff = det_eff_at( dist );
            double air_eff = 1.0;
            if( m_input.do_air_attenuation )
            {
              const double coef = GammaInteractionCalc::transmission_coefficient_air( m_input.energy, dist );
              air_eff = exp( -1.0 * coef );
            }
            
            // `counts_per_bq_into_4pi__` is at the REFERENCE exposure, while every quantity this is
            //  compared against (source_counts, lower/upper_limit) comes from the Currie result on
            //  the PROJECTED spectrum.  Exactly 1 unless a background reference is being projected.
            //  \sa MdaPeakRowInput::exposure_ratio
            return activity * counts_4pi_no_air * det_eff * air_eff * m_input.exposure_ratio;
          };//counts_at_distance(...)
          
          if( result.source_counts > counts_at_distance(0.0) )
          {
            cout << "For " << input.gamma_energy << ", observe " << result.source_counts
            << ", but expect " << counts_at_distance(0.0) << " at R=0" << endl;
            throw runtime_error( "More counts observed than would be on contact." );
          }
          
          if( result.source_counts > result.decision_threshold )
          {
            // There is enough excess counts that we would reliably detect this activity, at the
            //  measured distance, so we will calculate the range of distances the measurement
            //  may have happened at (e.x., when you take a measurement, and dont know how far
            //  away the source is; e.g., source behind wall).
            
            
            // We need to find the distance corresponding to the amount of counts given by both
            //  result.lower_limit and result.upper_limit
            // We will provide: "To the 95% CL, the measurement was taken between X and Y meters"
            
            if( result.lower_limit < 0.0 )
              throw runtime_error( "Lower limit of counts is less than zero, but counts observed is greater than L_d." );
            
            double max_distance = 1.0*PhysicalUnits::meter;
            
            while( max_distance < 100000.0*PhysicalUnits::meter ) //100 km is getting towards limits of numerical accuracy for DRF efficiency
            {
              const double n_expected_counts = counts_at_distance(max_distance);
              if( n_expected_counts < result.lower_limit )
                break;
              
              max_distance *= 2.0;
            }
            
            if( counts_at_distance(max_distance) >= result.upper_limit )
              throw runtime_error( WString::tr("dlt-err-max-distance-too-large").toUTF8() );
            
            auto lower_limit_dist = [&]( double dist ) -> double {
              return fabs( counts_at_distance(dist) - result.lower_limit );
            };
            
            auto upper_limit_dist = [&]( double dist ) -> double {
              return fabs( counts_at_distance(dist) - result.upper_limit );
            };
            
            // The nominal distance is inverted from the reported signal, so it uses the best
            //  estimate for the same reason the activity above does.  `brent_find_minima` just
            //  returns the closest point in [0, max_distance], so the degenerate case of a best
            //  estimate above the on-contact counts reports zero distance rather than failing.
            auto nominal_dist = [&]( double dist ) -> double {
              return fabs( counts_at_distance(dist) - result.best_estimate );
            };
            
            using boost::math::tools::brent_find_minima;
            
            /* brent_find_minima will use the following tolerances for the given bits:
             
             bits | Tolerance   | Remark
             _____|_____________|_________
             8    | 0.0078125   |
             10   | 0.00195312  |
             12   | 0.000488281 | Max for float (e.g., half std::numeric_limits<float>::digits)
             16   | 3.05176e-05 |
             20   | 1.90735e-06 |
             26   | 2.98023e-08 | Max for double (e.g., half std::numeric_limits<double>::digits)
             
             There might be a factor of 1/2 or something in brent_find_minima, I didnt follow its
             code super close.
             
             With 12 bits it looks like we are still almost always below 20 iterations.
             */
            const int bits = 12;
            
            boost::uintmax_t max_iter = 100;  //this variable gets changed each use, so you need to reset it afterwards
            const pair<double, double> lower_crossing
            = brent_find_minima( lower_limit_dist, 0.0, max_distance, bits, max_iter );
            
            max_iter = 100;  //this variable gets changed each use, so you need to reset it afterwards
            const pair<double, double> upper_crossing
            = brent_find_minima( upper_limit_dist, 0.0, max_distance, bits, max_iter );
            
            max_iter = 100;  //this variable gets changed each use, so you need to reset it afterwards
            const pair<double, double> nominal_crossing
            = brent_find_minima( nominal_dist, 0.0, max_distance, bits, max_iter );
            
            //cout << "Energy " << m_input.energy << "keV: nominal_dist={"
            //     << PhysicalUnits::printToBestLengthUnits(nominal_crossing.first)
            //     << ", " << nominal_crossing.second << "}, searched between 0 and "
            //     << PhysicalUnits::printToBestLengthUnits(max_distance)
            //     << " with " << max_iter << " iterations, and source activity "
            //     << PhysicalUnits::printToBestActivityUnits(activity, 2, useCuries)
            //     << "; source counts were " << result.source_counts
            //<< endl;
            
            const double lower_distance = lower_crossing.first;
            const double upper_distance = upper_crossing.first;
            const double nominal_distance = nominal_crossing.first;
            
            m_simple_max_det_dist = upper_distance;
            
            const string lowerstr = PhysicalUnits::printToBestLengthUnits( lower_distance, 2 );
            const string upperstr = PhysicalUnits::printToBestLengthUnits( upper_distance, 2 );
            const string nomstr = PhysicalUnits::printToBestLengthUnits( nominal_distance, 2 );
            
            // TODO: double check that this double-sided limit is correct, and we dont need to
            //  convert to a single sided or something
            
            //char buffer[256];
            //snprintf( buffer, sizeof(buffer),
            //         "<div>Nominal distance %s</div><div>%.1f%% CL range [%s, %s]</div>",
            //         nomstr.c_str(), rnd_cl_percent, upperstr.c_str(), lowerstr.c_str() );
            m_poisonLimit->setText( WString("<table><tr><td style=\"padding-right:5px\">{1}</td><td>{2}</td></tr>"
                                   "<tr><td>{3}</td><td>[{4}, {5}]</td></tr></table>")
                                   .arg(WString::tr("dlt-nominal"))
                                   .arg(nomstr)
                                   .arg(WString::tr("dlt-range"))
                                   .arg(lowerstr)
                                   .arg(upperstr) );
          }else if( result.upper_limit < 0 )
          {
            // This can happen when there are a lot fewer counts in the peak region than predicted
            //  from the sides - since this is non-sensical ...
            m_poisonLimit->setText( WString::tr("dlt-large-deficit") );
          }else
          {
            // We will provide a "Distance >=X meters at 95% CL" answer
            //
            // result.upper_limit, is the number of expected signal counts that we can be 95%
            //  certain the true signal is less than.
            // So we will find the distance where we would expect this many counts
            //  (result.upper_limit), from the source at the given activity, and this is the
            //  distance we can be 95% sure the detector is that distance, or farther from the
            //  source
            
            if( result.upper_limit < 0.0 )
              throw runtime_error( WString::tr("dlt-err-upper-limit-negative").toUTF8() );
            
            double max_distance = 1.0*PhysicalUnits::meter;
            
            while( max_distance < 100000.0*PhysicalUnits::meter )
            {
              if( counts_at_distance(max_distance) < result.upper_limit )
                break;
              max_distance *= 2.0;
            }
            
            if( counts_at_distance(max_distance) >= result.upper_limit )
              throw runtime_error( "Maximum distance to large (>100km)" );
            
            auto upper_limit_dist = [&]( double dist ) -> double {
              return fabs( counts_at_distance(dist) - result.upper_limit );
            };
            
            using boost::math::tools::brent_find_minima;
            const int bits = 12; //Float has 24 bits of mantisa, so 12 would be its max precision
            boost::uintmax_t max_iter = 100;  //this variable gets changed each use, so you need to reset it afterwards
            const pair<double, double> upper_crossing
            = brent_find_minima( upper_limit_dist, 0.0, max_distance, bits, max_iter );
            
            const double upper_distance = upper_crossing.first;
            m_simple_max_det_dist = upper_distance;
            
            const string upperstr = PhysicalUnits::printToBestLengthUnits( upper_distance, 2 );
            
            char buffer[256];
            //snprintf( buffer, sizeof(buffer), "Distance ≥%s @%.1f%% CL", upperstr.c_str(), rnd_cl_percent );
            snprintf( buffer, sizeof(buffer), "Distance ≥%s", upperstr.c_str() );
            
            m_poisonLimit->setText( buffer );
          }
          
          break;
        }//case DetectionLimitTool::LimitType::Distance:
      }//switch( m_input.limit_type )
      
    }catch( std::exception &e )
    {
      m_poisonLimit->setText( WString::tr("dlt-err-calculating-limit").arg(e.what()) );
    }
  }//void setSimplePoisonTxt()
  
  
  void emitChanged()
  {
    setSimplePoisonTxt();
    m_changed.emit();
  }
  
  void handleContinuumNormMethodChange()
  {
    DetectionLimitCalc::DeconContinuumNorm norm_type
      = DetectionLimitCalc::continuum_norm_from_index( m_decon_cont_norm_method->currentIndex() );
    switch( norm_type )
    {
      case DetectionLimitCalc::DeconContinuumNorm::Floating:
      case DetectionLimitCalc::DeconContinuumNorm::FixedByFullRange:
        m_continuum->setEnabled( true );
        break;
        
      case DetectionLimitCalc::DeconContinuumNorm::FixedByEdges:
        m_continuum->setCurrentIndex( 0 );
        m_input.decon_continuum_type = PeakContinuum::OffsetType::Linear;
        m_continuum->setEnabled( false );
        break;
        
      default:
        assert(0);
        norm_type = DetectionLimitCalc::DeconContinuumNorm::Floating;
        m_decon_cont_norm_method->setCurrentIndex(
              DetectionLimitCalc::index_from_continuum_norm( norm_type ) );
        break;
    }//switch( norm_type )
    
    m_input.decon_cont_norm_method = norm_type;
    
    emitChanged();
  }//void handleContinuumNormMethodChange()
  
  
  void roiChanged()
  {
    // We'll validate/check user quantities here, even though this should have already all been done
    setRoiStart( m_roi_start->value() );
    setRoiEnd( m_roi_end->value() );
    
    float numSideChannel = m_num_side_channels->value();
    if( numSideChannel < 1.0f )
    {
      m_num_side_channels->setValue(1.0f);
      numSideChannel = 1.0;
    }else if( std::round(numSideChannel) != numSideChannel )
    {
      numSideChannel = std::round(numSideChannel);
      m_num_side_channels->setValue(numSideChannel);
    }
    
    assert( numSideChannel > 0.0 );
    m_input.num_side_channels = static_cast<size_t>( std::round(numSideChannel) );
    
    switch( m_continuum->currentIndex() )
    {
      case 0:
        m_input.decon_continuum_type = PeakContinuum::OffsetType::Linear;
        break;
      case 1:
        m_input.decon_continuum_type = PeakContinuum::OffsetType::Quadratic;
        break;
      default:
        assert( 0 );
        m_input.decon_continuum_type = PeakContinuum::OffsetType::Linear;
        m_continuum->setCurrentIndex( 0 );
        break;
    }//switch( m_continuum->currentIndex() )
    
    const DetectionLimitCalc::DeconContinuumNorm norm_method
      = DetectionLimitCalc::continuum_norm_from_index( m_decon_cont_norm_method->currentIndex() );
    switch( norm_method )
    {
      case DetectionLimitCalc::DeconContinuumNorm::Floating:
      case DetectionLimitCalc::DeconContinuumNorm::FixedByFullRange:
        break;
        
      case DetectionLimitCalc::DeconContinuumNorm::FixedByEdges:
        m_continuum->setCurrentIndex( 0 );
        m_input.decon_continuum_type = PeakContinuum::OffsetType::Linear;
        break;
        
      default:
        m_input.decon_cont_norm_method = DetectionLimitCalc::DeconContinuumNorm::Floating;
        m_continuum->setCurrentIndex( 0 );
        m_decon_cont_norm_method->setCurrentIndex( 0 );
        m_input.decon_continuum_type = PeakContinuum::OffsetType::Linear;
        break;
    }//switch( m_decon_cont_norm_method->currentIndex() )
    
    m_input.decon_cont_norm_method = norm_method;
    
    emitChanged();
  }//void roiChanged()
  
  
  float roundToNearestChannelEdge( const float energy ) const
  {
    if( !m_input.measurement )
      return energy;
    
    auto cal = m_input.measurement->energy_calibration();
    
    if( !cal || !cal->valid() )
      return energy;
    
    const double channel = std::max( 0.0, cal->channel_for_energy(energy) ); //std::max isnt necessary, but JIC
    const double whole = std::floor(channel);
    const double frac = channel - whole;
    
    if( (frac >= 0.5) && ((whole+1) < cal->num_channels()) )
      return static_cast<float>( cal->energy_for_channel(whole + 1.0) );
    
    return static_cast<float>( cal->energy_for_channel(whole) );
  }//float roundToNearestChannelEdge( float energy )
  
  
public:
  MdaPeakRow( const DetectionLimitTool::MdaPeakRowInput &input,
             const SandiaDecay::Nuclide *nuclide )
  : WContainerWidget(),
  m_input( input ),
  m_nuclide( nuclide ),
  m_title( nullptr ),
  m_title_info( nullptr ),
  m_use_for_likelihood( nullptr ),
  m_roi_start( nullptr ),
  m_roi_end( nullptr ),
  m_num_side_channels( nullptr ),
  m_continuum( nullptr ),
  m_poisonLimit( nullptr ),
  m_simple_mda( -1.0 ),
  m_simple_excess_counts( -1.0 ),
  m_simple_max_det_dist( -1.0 ),
  m_decon_cont_norm_method( nullptr ),
  m_changed()
  {
    addStyleClass( "MdaPeakRow" );
    
    assert( input.measurement );
    assert( input.drf && input.drf->isValid() && input.drf->hasResolutionInfo() );
    assert( input.confidence_level > 0.5 && input.confidence_level < 1.0 );
    assert( input.roi_start < input.roi_end );
    assert( input.decon_continuum_type == PeakContinuum::OffsetType::Linear
           || input.decon_continuum_type == PeakContinuum::OffsetType::Quadratic );
    
    const bool fixed_geom = input.drf->isFixedGeometry();
    const DetectorPeakResponse::EffGeometryType det_geom = input.drf->geometryType();
    
    const bool do_air_atten = (input.do_air_attenuation && !fixed_geom);
    const double fwhm = input.drf->peakResolutionFWHM( input.energy );
    const double det_eff = fixed_geom ? input.drf->farFieldIntrinsicEfficiency(input.energy)
    : input.drf->efficiency( input.energy, input.distance );
    const double counts_4pi = (do_air_atten ? input.counts_per_bq_into_4pi_with_air
                               : input.counts_per_bq_into_4pi__);
    
    char buffer[64] = { '\0' };
    
    WContainerWidget *leftColumn = addNew<WContainerWidget>();
    leftColumn->addStyleClass( "MdaRowSettings" );

    WContainerWidget *rightColumn = addNew<WContainerWidget>();
    rightColumn->addStyleClass( "MdaRowCurrieMda" );
    
    const string br_str = SpecUtils::printCompact(input.branch_ratio, 3);
    snprintf( buffer, sizeof(buffer), "%.2f keV, br=%s", input.energy, br_str.c_str() );
    m_title = leftColumn->addNew<WText>( buffer );
    m_title->addStyleClass( "MdaRowTitle GridFirstCol GridFirstRow GridSpanTwoCol" );
    
    
    const string fwhm_str = SpecUtils::printCompact(fwhm,3);
    const string cnts_per_bq_str = SpecUtils::printCompact(counts_4pi*det_eff, 3);
    const string act_postfix = DetectorPeakResponse::det_eff_geom_type_postfix( det_geom );
    
    
    snprintf( buffer, sizeof(buffer), "FWHM=%s, %s cnts/bq%s",
             fwhm_str.c_str(), cnts_per_bq_str.c_str(), act_postfix.c_str() );
    m_title_info = rightColumn->addNew<WText>( buffer );
    m_title_info->addStyleClass( "MdaRowDetInfo" );
    
    
    m_use_for_likelihood = leftColumn->addNew<SwitchCheckbox>( WString::tr("dlt-use-for-multi-peak") );
    m_use_for_likelihood->setChecked( input.use_for_likelihood );
    m_use_for_likelihood->addStyleClass( "GridFirstCol GridSecondRow GridSpanTwoCol UseForLiklihood" );
    
    
    WLabel *label = leftColumn->addNew<WLabel>( WString::tr("dlt-roi-lower-label") );
    label->addStyleClass( "GridFirstCol GridThirdRow" );
    m_roi_start = leftColumn->addNew<NativeFloatSpinBox>();
    m_roi_start->addStyleClass( "GridSecondCol GridThirdRow MdaRoiInput" );
    m_roi_start->setSpinnerHidden( true );
    m_roi_start->setFormatString( "%.2f" );
    label->setBuddy( m_roi_start );

    label = leftColumn->addNew<WLabel>( WString::tr("dlt-roi-upper-label") );
    label->addStyleClass( "GridFirstCol GridFourthRow" );
    m_roi_end = leftColumn->addNew<NativeFloatSpinBox>();
    m_roi_end->addStyleClass( "GridSecondCol GridFourthRow MdaRoiInput" );
    m_roi_end->setSpinnerHidden( true );
    m_roi_end->setFormatString( "%.2f" );
    label->setBuddy( m_roi_end );

    label = leftColumn->addNew<WLabel>( WString::tr("dlt-continuum-label") );
    label->addStyleClass( "GridFirstCol GridFifthRow" );
    m_continuum = leftColumn->addNew<WComboBox>();
    m_continuum->addStyleClass( "GridSecondCol GridFifthRow" );
    m_continuum->addItem( WString::tr( PeakContinuum::offset_type_label_tr(PeakContinuum::OffsetType::Linear) ) );
    m_continuum->addItem( WString::tr( PeakContinuum::offset_type_label_tr(PeakContinuum::OffsetType::Quadratic) ) );
    m_continuum->setCurrentIndex( 0 );
    label->setBuddy( m_continuum );
    
    
    label = leftColumn->addNew<WLabel>( WString::tr("dl-cont-norm-label") );
    label->addStyleClass( "GridFirstCol GridSixthRow" );
    m_decon_cont_norm_method = leftColumn->addNew<WComboBox>();
    m_decon_cont_norm_method->addStyleClass( "GridSecondCol GridSixthRow" );

    // Only the two selectable treatments; `FixedByFullRange` is deprecated.  A stored state that
    //  named it is migrated before any row is built, so it can never reach here - if it did,
    //  `index_from_continuum_norm` throws rather than displaying it as some other treatment.
    m_decon_cont_norm_method->addItem( WString::tr("dl-cont-norm-floating") );
    m_decon_cont_norm_method->addItem( WString::tr("dl-cont-norm-edges") );
    assert( m_decon_cont_norm_method->count()
            == DetectionLimitCalc::num_selectable_continuum_norms() );
    m_decon_cont_norm_method->setCurrentIndex(
          DetectionLimitCalc::index_from_continuum_norm( m_input.decon_cont_norm_method ) );

    const bool showToolTips = UserPreferences::preferenceValue<bool>( "ShowTooltips", InterSpec::instance() );
    const WString tooltip = WString::tr("dl-cont-norm-tt");

    HelpSystem::attachToolTipOn( {label, m_decon_cont_norm_method},
                                tooltip, showToolTips,
                                HelpSystem::ToolTipPrefOverride::RespectPreference );
    
    if( m_input.decon_cont_norm_method == DetectionLimitCalc::DeconContinuumNorm::FixedByEdges )
    {
      assert( input.decon_continuum_type == PeakContinuum::OffsetType::Linear );
      m_input.decon_continuum_type = PeakContinuum::OffsetType::Linear;
    }
    
    switch( m_input.decon_continuum_type )
    {
      case PeakContinuum::Linear:
        m_continuum->setCurrentIndex( 0 );
        break;
      case PeakContinuum::Quadratic:
        m_continuum->setCurrentIndex( 1 );
        break;
        
      case PeakContinuum::NoOffset:
      case PeakContinuum::Constant:
      case PeakContinuum::Cubic:
      case PeakContinuum::FlatStep:
      case PeakContinuum::LinearStep:
      case PeakContinuum::BiLinearStep:
      case PeakContinuum::FlatStepCDF:
      case PeakContinuum::LinearStepCDF:
      case PeakContinuum::BiLinearStepCDF:
      case PeakContinuum::External:
        assert( 0 );
        m_continuum->setCurrentIndex( 0 );
        m_input.decon_continuum_type = PeakContinuum::Linear;
        break;
    }//switch( input.offset_type )
    
    
    WContainerWidget *currieLimitContent = rightColumn->addNew<WContainerWidget>();
    currieLimitContent->addStyleClass( "MdaRowCurrieLimitContent" );

    WLabel *currie_label = currieLimitContent->addNew<WLabel>( WString::tr("dlt-single-peak-currie-limit") );
    currie_label->addStyleClass( "MdaCurrieLimitTitle" );

    m_poisonLimit = currieLimitContent->addNew<WText>( "&nbsp;" );
    m_poisonLimit->addStyleClass( "CurrieTxt");
    m_poisonLimit->addStyleClass( "SelectableTxt" );

    WContainerWidget *num_side_chan_row = currieLimitContent->addNew<WContainerWidget>();
    num_side_chan_row->addStyleClass( "CurrieNSideChanRow" );
    label = num_side_chan_row->addNew<WLabel>( WString::tr("dlt-num-side-channels-label") );
    m_num_side_channels = num_side_chan_row->addNew<NativeFloatSpinBox>();
    m_num_side_channels->setFormatString( "%.0f" );
    m_num_side_channels->setSingleStep( 1.0 );
    m_num_side_channels->setRange( 1.0f, 50.0f );
    m_num_side_channels->setValue( input.num_side_channels );
    label->setBuddy( m_continuum );
    
    switch( m_input.limit_type )
    {
      case DetectionLimitTool::LimitType::Activity:
      {
        WPushButton *moreInfoButton = currieLimitContent->addNew<WPushButton>( WString::tr("dlt-further-details-link") );
        moreInfoButton->setStyleClass( "LinkBtn CurrieMoreInfoBtn" );
        moreInfoButton->clicked().connect( this, &MdaPeakRow::createMoreInfoWindow );
        
        break;
      }//case DetectionLimitTool::LimitType::Activity:
        
      case DetectionLimitTool::LimitType::Distance:
        // Not implemented
        break;
    }//switch( m_input.limit_type )
    
    
    m_use_for_likelihood->checked().connect( this, &MdaPeakRow::handleUseForLikelihoodChanged );
    m_use_for_likelihood->unChecked().connect( this, &MdaPeakRow::handleUseForLikelihoodChanged );
    m_roi_start->valueChanged().connect( this, &MdaPeakRow::roiChanged );
    m_roi_end->valueChanged().connect( this, &MdaPeakRow::roiChanged );
    m_num_side_channels->valueChanged().connect( this, &MdaPeakRow::roiChanged );
    m_continuum->activated().connect( this, &MdaPeakRow::roiChanged );
    m_continuum->changed().connect( this, &MdaPeakRow::roiChanged );
    m_decon_cont_norm_method->activated().connect( this, &MdaPeakRow::handleContinuumNormMethodChange );
    m_decon_cont_norm_method->changed().connect( this, &MdaPeakRow::handleContinuumNormMethodChange );
    
    
    setRoiStart( input.roi_start );
    setRoiEnd( input.roi_end );
    
    const bool use = m_input.use_for_likelihood;
    const bool fixed_at_edges = (m_input.decon_cont_norm_method == DetectionLimitCalc::DeconContinuumNorm::FixedByEdges);
    m_decon_cont_norm_method->setEnabled( use );
    m_continuum->setEnabled( use && !fixed_at_edges );

    setSimplePoisonTxt();
    
    //Right now we are just having DetectionLimitTool completely refresh on activity units change,
    //  but we could be a little more fine-grained about this.
    //InterSpec *viewer = InterSpec::instance();
    //viewer->preferences()->addCallbackWhenChanged( "DisplayBecquerel",
    //                                      boost::bind(&MdaPeakRow::setSimplePoisonTxt, this) );
  }//MdaPeakRow constructor
  
  
  double simple_excess_counts() const
  {
    return m_simple_excess_counts;
  }
  
  double simple_mda() const
  {
    return m_simple_mda;
  }
  
  double simple_max_det_dist() const
  {
    return m_simple_max_det_dist;
  }
  
  Wt::Signal<> &changed()
  {
    return m_changed;
  }
  
  void setRoiStart( const float energy )
  {
    const float value = roundToNearestChannelEdge(energy);
    assert( roundToNearestChannelEdge(value) == value );
    const float oldval = m_roi_start->value();
    m_roi_start->setValue( value );
    m_input.roi_start = value;
    if( value != oldval )
      emitChanged();
  }//void setRoiStart( float energy )
  
  
  void setRoiEnd( const float energy )
  {
    const float value = roundToNearestChannelEdge(energy);
    assert( roundToNearestChannelEdge(value) == value );
    const float oldval = m_roi_end->value();
    m_roi_end->setValue( value );
    m_input.roi_end = value;
    if( value != oldval )
      emitChanged();
  }//void setRoiEnd( float energy )
  
  
  const DetectionLimitTool::MdaPeakRowInput &input() const
  {
    // Some sanity checks to make sure `m_input` has been kept in=sync with GUI widgets
    assert( fabs( m_input.roi_start - m_roi_start->value() ) < 0.1 );
    assert( fabs( m_input.roi_end - m_roi_end->value() ) < 0.1 );
    
    //roi_start/roi_end should already be rounded to nearest bin edge
    assert( fabs(m_input.roi_start - roundToNearestChannelEdge( m_roi_start->value() ) ) < 0.01 );
    assert( fabs(m_input.roi_end - roundToNearestChannelEdge( m_roi_end->value() ) ) < 0.01 );
    
    assert( DetectionLimitCalc::index_from_continuum_norm( m_input.decon_cont_norm_method )
            == m_decon_cont_norm_method->currentIndex() );
    assert( m_input.num_side_channels == m_num_side_channels->value() );
    assert( (m_continuum->currentIndex() == 0)
           || (m_continuum->currentIndex() == 1) );
    assert( ((m_continuum->currentIndex() == 0) && (m_input.decon_continuum_type == PeakContinuum::OffsetType::Linear))
           || ((m_continuum->currentIndex() == 1) && (m_input.decon_continuum_type == PeakContinuum::OffsetType::Quadratic)) );
    assert( m_input.use_for_likelihood == m_use_for_likelihood->isChecked() );
    
    return m_input;
  }
  
  DetectionLimitCalc::CurrieMdaInput currieInput() const
  {
    auto m = m_input.measurement;
    if( !m || (m->num_gamma_channels() < 16) )
      throw runtime_error( "No measurement." );
    
    const float roi_lower_energy = m_roi_start->value();
    const float roi_upper_energy = m_roi_end->value();
    
    const size_t nsidebin = static_cast<size_t>( std::round( std::max( 1.0f, m_num_side_channels->value() ) ) );
    const size_t nchannels = m->num_gamma_channels();
    
    DetectionLimitCalc::CurrieMdaInput input;
    input.spectrum = m;
    input.gamma_energy = m_input.energy;
    input.roi_lower_energy = m_roi_start->value();
    input.roi_upper_energy = m_roi_end->value();
    input.num_lower_side_channels = nsidebin;
    input.num_upper_side_channels = nsidebin;
    input.detection_probability = m_input.confidence_level;

    // The detector efficiency uncertainty it states (plus any geometry-model part; never an assumed
    //  one) - at the entered distance for an activity limit; a distance limit has no distance yet,
    //  so there the far-field value stands in.
    input.additional_uncertainty = 0.0f;
    const shared_ptr<const DetectorPeakResponse> &drf = m_input.drf;
    if( drf && drf->isValid() )
    {
      const bool at_distance = (m_input.limit_type == DetectionLimitTool::LimitType::Activity)
                               || drf->isFixedGeometry();
      const DrfModifyCalc::UncertSummary drf_uncert
                    = at_distance ? DrfModifyCalc::uncertSummary( *drf, m_input.energy, std::max( 0.0, m_input.distance ) )
                                  : DrfModifyCalc::uncertSummary( *drf, m_input.energy );
      // Kept below 1, which currie_mda_calc requires; at or above 1/k_beta (~61%) it reports no finite
      //  detection limit, which the row and dialog show as such.
      input.additional_uncertainty = static_cast<float>( std::min( 0.99, drf_uncert.usedFrac( false ) ) );
    }//if( drf && drf->isValid() )
    
    return input;
  }//DetectionLimitCalc::CurrieMdaInput currieInput() const
  
  void createMoreInfoWindow()
  {
    try
    {
      if( !m_input.measurement )
        throw runtime_error( "No measurement" );
      
      if( !m_input.drf )
        throw runtime_error( "No detector efficiency function" );
      
      const DetectionLimitCalc::CurrieMdaInput input = currieInput();
      const DetectionLimitCalc::CurrieMdaResult result = DetectionLimitCalc::currie_mda_calc( input );
      
      
      DetectionLimitTool::createCurrieRoiMoreInfoWindow( m_nuclide,
                                 result,
                                 m_input.drf,
                                 m_input.limit_type,
                                 m_input.distance,
                                 m_input.do_air_attenuation,                           
                                 m_input.branch_ratio,
                                 m_input.shield_transmission );
    }catch( std::exception &e )
    {
      const string nuc_str = (m_nuclide ? m_nuclide->symbol : "null");
      SimpleDialog *dialog = SimpleDialog::make(
                                              WString::tr("dlt-err-computing-info").arg(nuc_str).arg(m_input.energy),
                                              WString::tr("dlt-err-computing-currie-info").arg(e.what()) );
      dialog->addButton( WString::tr("Close"), WidgetUtils::ButtonRole::Dismiss );
    }//try / catch
  }//void createMoreInfoWindow()
  
};//class MdaPeakRow




DetectionLimitWindow::DetectionLimitWindow( InterSpec *viewer )
: AuxWindow( WString::tr("dlt-window-title"),
  (AuxWindowProperties::TabletNotFullScreen
   | AuxWindowProperties::SetCloseable
   | AuxWindowProperties::DisableCollapse) ),
  m_tool( nullptr )
{
  assert( viewer );
  rejectWhenEscapePressed( true );

  WContainerWidget *content = contents();
  content->addStyleClass( "DetectionLimitWindowContent" );
  m_tool = content->addNew<DetectionLimitTool>( viewer );
  
  AuxWindow::addHelpInFooter( footer(), "detection-confidence-tool" );

#if( USE_QR_CODES )
  WPushButton *qr_btn = footer()->addNew<WPushButton>();
  qr_btn->setText( WString::tr("QR Code") );
  qr_btn->setIcon( "InterSpec_resources/images/qr-code.svg" );
  qr_btn->setStyleClass( "LinkBtn DownloadBtn DialogFooterQrBtn" );
  qr_btn->clicked().preventPropagation();
  qr_btn->clicked().connect( std::bind( [this](){
    try
    {
      const string url = "interspec://detection-limit/?"
                       + Wt::Utils::urlEncode( m_tool->encodeStateToUrl() );
      QrCode::displayTxtAsQrCode( url, WString::tr("dlt-qr-tool-state-title"),
                                 WString::tr("dlt-qr-tool-state-txt") );
    }catch( std::exception &e )
    {
      passMessage( WString::tr("app-qr-err").arg(e.what()), WarningWidget::WarningMsgHigh );
    }
  }) );
#endif //USE_QR_CODES

  WPushButton *closeButton = addCloseButtonToFooter();
  closeButton->clicked().connect( this, &AuxWindow::hide );
  
  show();
  
  const int screenW = viewer->renderedWidth();
  const int screenH = viewer->renderedHeight();
  const int width = ((screenW < 906) ? screenW : 0.75*screenW );
  const int height = ((screenH < 525) ? screenH : 0.95*screenH );
  resizeWindow( width, height );
  
  resizeToFitOnScreen();
  centerWindowHeavyHanded();
}//DetectionLimitWindow(...) constructor


DetectionLimitWindow::~DetectionLimitWindow()
{
}


DetectionLimitTool *DetectionLimitWindow::tool()
{
  return m_tool;
}




DetectionLimitTool::DetectionLimitTool( InterSpec *viewer )
  : WContainerWidget(),
    m_interspec( viewer ),
    m_needsUpdate( true ),
    m_chart( nullptr ),
    m_peakModel( nullptr ),
    m_nuclideEdit( nullptr ),
    m_ageEdit( nullptr ),
    m_currentNuclide( nullptr ),
    m_currentAge( -1.0 ),
    m_nuclideSuggest( nullptr ),
    m_detectorDisplay( nullptr ),
    m_distOrActivity( nullptr ),
    m_activityLabel( nullptr ),
    m_distanceLabel( nullptr ),
    m_distanceForActivityLimit( nullptr ),
    m_activityForDistanceLimit( nullptr ),
    m_shieldingSelect( nullptr ),
    m_minRelIntensity( nullptr ),
    m_attenuateForAir( nullptr ),
    m_displayActivityLabel( nullptr ),
    m_displayDistanceLabel( nullptr ),
    m_displayActivity( nullptr ),
    m_displayDistance( nullptr ),
    m_confidenceLevel( nullptr ),
    m_results( nullptr ),
    m_chi2Chart( nullptr ),
    m_bestChi2Act( nullptr ),
    m_upperLimit( nullptr ),
    m_bandTxt( nullptr ),
    m_bandInput{},
    m_bandCalcNumber( 0 ),
    m_bandCancel( nullptr ),
    m_errorMsg( nullptr ),
    m_warningMsg( nullptr ),
    m_fitFwhmBtn( nullptr ),
    m_origSpec( nullptr ),
    m_planTimeCb( nullptr ),
    m_planTimeEdit( nullptr ),
    m_planTimeDiv( nullptr ),
    m_confidenceLevelLabel( nullptr ),
    m_measurementModelLabel( nullptr ),
    m_measurementModel( nullptr ),
    m_limitTypeLabel( nullptr ),
    m_limitType( nullptr )
{
  WApplication * const app = wApp;
  assert( app );
  
  app->useStyleSheet( "InterSpec_resources/DetectionLimitTool.css" );
  viewer->useMessageResourceBundle( "DetectionLimitTool" );
  viewer->useMessageResourceBundle( "DetectionLimit" );
  app->require( "InterSpec_resources/d3.v3.min.js", "d3.v3.js" );
  app->require( "InterSpec_resources/DetectionLimitTool.js" );
  
  addStyleClass( "DetectionLimitTool" );
  
  
  //new WLabel( "DetectionLimitTool", this );
  const WLength fieldWidth(4,WLength::Unit::FontEm);
  const WLength optionWidth(5.25,WLength::Unit::FontEm), buttonWidth(5.25,WLength::Unit::FontEm);
  
  // Container to hold and m_chart and m_results (which itself holds m_chi2Chart,  m_bestChi2Act,
  //  and m_upperLimit).
  WContainerWidget *upperCharts = addNew<WContainerWidget>();
  upperCharts->addStyleClass( "MdaCharts" );


  m_chart = upperCharts->addNew<D3SpectrumDisplayDiv>();
  
  /*
  //const int screenW = viewer->renderedWidth();
  const int screenH = viewer->renderedHeight();
  //const int width = ((screenW < 906) ? screenW : 0.75*screenW ); // maybe cap width off at 1800 px?
  const int height = ((screenH < 525) ? screenH : 0.8*screenH );
  //m_chart->resize( WLength(width-20,WLength::Unit::Pixel), WLength(std::min(0.3*height,300.0),WLength::Unit::Pixel) );
  //m_chart->resize( WLength::Auto, WLength(300,WLength::Unit::Pixel) );
  cout << "height-->" << 1.0*height << endl;
  m_chart->setMinimumSize( WLength::Auto, WLength( std::max(200.0,0.4*height),WLength::Unit::Pixel) );
  */
  
  /** \TODO: Right now the user can drag the ROI around, and if the peak amplitude becaomes
             insignificant or under an area of 5, then the old peak is used, just with ROI range
             altered.  So what we'll do is just catch when the peak ROI drag is final, and then
             adjust the ROI, and re-due our fit - we should probably do something more intuitive
             so the user knows whats going on.
   */
  m_chart->existingRoiEdgeDragUpdate().connect( this, [this]( double a, double b, double c, double d, std::string e, bool f ){
    roiDraggedCallback( a, b, c, d, e, f );
  } );
  
  
  m_chart->setCompactAxis( true );
  m_chart->disableLegend();
  m_chart->showHistogramIntegralsInLegend( true );

  //m_chart->xAxisSliderShown().connect(...)
  
  m_peakModel = PeakModel::create();
  m_chart->setPeakModel( m_peakModel );

  // Create the user-input area under the spectrum and liklihood chart
  WContainerWidget *inputTable = addNew<WContainerWidget>();
  inputTable->addStyleClass( "Inputs" );


  // Create nuclide label and input
  WLabel *label = inputTable->addNew<WLabel>( WString::tr("nuclide-label") );
  label->addStyleClass( "GridFirstCol GridFirstRow GridVertCenter" );


  m_nuclideEdit = inputTable->addNew<WLineEdit>();
  m_nuclideEdit->setMargin( 1 );
  m_nuclideEdit->addStyleClass( "GridSecondCol GridFirstRow" );
  m_nuclideEdit->setMinimumSize( fieldWidth, WLength::Auto );
  m_nuclideEdit->setAutoComplete( false );
  m_nuclideEdit->changed().connect( this, &DetectionLimitTool::handleUserNuclideChange );
  label->setBuddy( m_nuclideEdit );
  
  // Create nuclide suggestions
  string replacerJs, matcherJs;
  IsotopeNameFilterModel::replacerJs( replacerJs );
  IsotopeNameFilterModel::nuclideNameMatcherJs( matcherJs );
  auto isoSuggestModel = std::make_shared<IsotopeNameFilterModel>();
  isoSuggestModel->excludeReactions( true );
  isoSuggestModel->excludeEscapes( true );
  isoSuggestModel->excludeXrays( true );
  m_nuclideSuggest = addChild( std::make_unique<WSuggestionPopup>( matcherJs, replacerJs ) );
  m_nuclideSuggest->setJavaScriptMember("wtNoReparent", "true");
  m_nuclideSuggest->addStyleClass( "nuclide-suggest" );

  IsotopeNameFilterModel::setQuickTypeFixHackjs( m_nuclideSuggest );
  IsotopeNameFilterModel::setEnterKeyMatchFixJs( m_nuclideSuggest, m_nuclideEdit );

  isoSuggestModel->filter( "" );
  m_nuclideSuggest->setFilterLength( -1 );

  m_nuclideSuggest->setModel( isoSuggestModel );
  m_nuclideSuggest->filterModel().connect( isoSuggestModel.get(), &IsotopeNameFilterModel::filter );
  m_nuclideSuggest->forEdit( m_nuclideEdit, PopupTrigger::Editing );  // | PopupTrigger::DropDownIcon
  
  
  // Create age input and time input validator
  label = inputTable->addNew<WLabel>( WString::tr("age-label") );
  label->addStyleClass( "GridFirstCol GridSecondRow GridVertCenter" );

  m_ageEdit = inputTable->addNew<WLineEdit>();
  m_ageEdit->addStyleClass( "GridSecondCol GridSecondRow" );
  auto validator = std::make_shared<WRegExpValidator>( PhysicalUnitsLocalized::timeDurationHalfLiveOptionalRegex() );
  validator->setFlags(Wt::RegExpFlag::MatchCaseInsensitive);
  m_ageEdit->setValidator(validator);
  WidgetUtils::acceptThousandsCommas( m_ageEdit );
  m_ageEdit->setAutoComplete( false );
  label->setBuddy( m_ageEdit );
  
  const bool showToolTips = UserPreferences::preferenceValue<bool>( "ShowTooltips", InterSpec::instance() );
  HelpSystem::attachToolTipOn( {label, m_ageEdit},
                              WString::tr("dlt-tt-age-edit"), showToolTips,
                              HelpSystem::ToolTipPrefOverride::RespectPreference );
  
  m_ageEdit->changed().connect( this, &DetectionLimitTool::handleUserAgeChange );
  m_ageEdit->blurred().connect( this, &DetectionLimitTool::handleUserAgeChange );
  m_ageEdit->enterPressed().connect( this, &DetectionLimitTool::handleUserAgeChange );
  
  
  
  // Create distance input
  label = inputTable->addNew<WLabel>( WString::tr("distance-label") );
  label->addStyleClass( "GridFirstCol GridThirdRow GridVertCenter" );
  m_distanceLabel = label;

  m_distanceForActivityLimit = inputTable->addNew<WLineEdit>( "100 cm" );
  m_distanceForActivityLimit->addStyleClass( "GridSecondCol GridThirdRow" );
  label->setBuddy( m_distanceForActivityLimit );
  WidgetUtils::addMissingDistanceUnit( m_distanceForActivityLimit );
  m_distanceForActivityLimit->changed().connect( this, &DetectionLimitTool::handleInputChange );
  m_distanceForActivityLimit->enterPressed().connect( this, &DetectionLimitTool::handleInputChange );

  auto distValidator = std::make_shared<WRegExpValidator>( PhysicalUnits::sm_distanceUnitOptionalRegex );
  distValidator->setFlags( Wt::RegExpFlag::MatchCaseInsensitive );
  m_distanceForActivityLimit->setValidator( distValidator );
  WidgetUtils::acceptThousandsCommas( m_distanceForActivityLimit );
  HelpSystem::attachToolTipOn( m_distanceForActivityLimit, WString::tr("app-tt-distance-from-face"),
                               showToolTips );


  // We will but the activity label/input right next to the distance stuff, but since we default to
  //  calculating activity limit, we'll hide the activity stuff.
  label = inputTable->addNew<WLabel>( WString::tr("activity-label") );
  label->addStyleClass( "GridFirstCol GridThirdRow GridVertCenter" );
  m_activityLabel = label;
  label->hide();

  m_activityForDistanceLimit = inputTable->addNew<WLineEdit>( "0 uCi" );
  m_activityForDistanceLimit->addStyleClass( "GridSecondCol GridThirdRow" );
  label->setBuddy( m_activityForDistanceLimit );
  m_activityForDistanceLimit->changed().connect( this, &DetectionLimitTool::handleInputChange );
  m_activityForDistanceLimit->enterPressed().connect( this, &DetectionLimitTool::handleInputChange );

  auto actvalidator = std::make_shared<WRegExpValidator>( PhysicalUnits::sm_activityRegex );
  actvalidator->setFlags(Wt::RegExpFlag::MatchCaseInsensitive);
  m_activityForDistanceLimit->setValidator( actvalidator );
  WidgetUtils::acceptThousandsCommas( m_activityForDistanceLimit );
  m_activityForDistanceLimit->hide();
  
  
  
  m_detectorDisplay = inputTable->addNew<DetectorDisplay>( viewer );
  m_detectorDisplay->addStyleClass( "GridThirdCol GridFirstRow" );
  viewer->detectorChanged().connect( this, [this]( std::shared_ptr<DetectorPeakResponse> drf ){ handleDrfSelected( drf ); } );
  viewer->detectorModified().connect( this, [this]( std::shared_ptr<DetectorPeakResponse> drf ){ handleDrfSelected( drf ); } );


  m_shieldingSelect = inputTable->addNew<ShieldingSelect>();
  m_shieldingSelect->addStyleClass( "GridThirdCol GridSecondRow GridSpanTwoRows" );
  m_shieldingSelect->materialEdit()->setPlaceholderText( WString("<{1}>").arg( WString::tr("dlt-shield-empty-text") ) );

  

  m_shieldingSelect->materialChanged().connect( this, &DetectionLimitTool::handleInputChange );
  m_shieldingSelect->materialModified().connect( this, &DetectionLimitTool::handleInputChange );
  m_shieldingSelect->setMinimumSize( WLength(250), WLength::Auto );
  
  
  SwitchCheckbox *loglin = inputTable->addNew<SwitchCheckbox>( WString::tr("dlt-log"), WString::tr("dlt-lin") );
  loglin->addStyleClass( "MdaChartLogLin GridFourthCol GridFirstRow GridSpanTwoCol" );
  loglin->unChecked().connect( this, [this](){ handleChartYAxisLogLinChange( true ); } );
  loglin->checked().connect( this, [this](){ handleChartYAxisLogLinChange( false ); } );
  m_chart->yAxisLogLinChanged().connect( loglin, [loglin]( bool isLog ){ loglin->setUnChecked( isLog ); } );
  
  m_attenuateForAir = inputTable->addNew<WCheckBox>( WString::tr("dlt-attenuate-for-air") );
  m_attenuateForAir->addStyleClass( "CbNoLineBreak GridFourthCol GridSecondRow GridSpanTwoCol" );
  m_attenuateForAir->setChecked( true );
  m_attenuateForAir->checked().connect(this, &DetectionLimitTool::handleUserChangedUseAirAttenuate );
  m_attenuateForAir->unChecked().connect(this, &DetectionLimitTool::handleUserChangedUseAirAttenuate );
  
  
  m_distOrActivity = inputTable->addNew<SwitchCheckbox>( WString::tr("dlt-activity-limit"), WString::tr("dlt-distance-limit") );
  m_distOrActivity->addStyleClass( "GridFourthCol GridThirdRow GridSpanTwoCol" );

  m_distOrActivity->checked().connect( this, &DetectionLimitTool::handleUserChangedToComputeActOrDist );
  m_distOrActivity->unChecked().connect( this, &DetectionLimitTool::handleUserChangedToComputeActOrDist );
  
  
  label = inputTable->addNew<WLabel>( WString::tr("dlt-peaks-disp-act-label") );
  label->addStyleClass( "GridSixthCol GridFirstRow GridVertCenter" );
  m_displayActivityLabel = label;

  m_displayActivity = inputTable->addNew<WLineEdit>();
  m_displayActivity->addStyleClass( "GridSeventhCol GridFirstRow" );
  label->setBuddy( m_displayActivity );
  
  m_displayActivity->setValidator( actvalidator );
  WidgetUtils::acceptThousandsCommas( m_displayActivity );
  m_displayActivity->setTextSize( 10 );
  m_displayActivity->setText( "0 uCi" );
  m_displayActivity->enterPressed().connect( this, &DetectionLimitTool::updateShownPeaks );
  m_displayActivity->changed().connect( this, &DetectionLimitTool::updateShownPeaks );
  
  
  // Like with user input, we will put the put the display distance stuff right next to activity,
  //  and hide the display distance stuff
  label = inputTable->addNew<WLabel>( WString::tr("dlt-peaks-disp-dist-label") );
  label->addStyleClass( "GridSixthCol GridFirstRow GridVertCenter" );
  m_displayDistanceLabel = label;

  m_displayDistance = inputTable->addNew<WLineEdit>();
  m_displayDistance->addStyleClass( "GridSeventhCol GridFirstRow" );
  label->setBuddy( m_displayDistance );
  
  m_displayDistance->setValidator( distValidator );
  WidgetUtils::acceptThousandsCommas( m_displayDistance );
  m_displayDistance->setTextSize( 10 );
  m_displayDistance->setText( "1m" );
  WidgetUtils::addMissingDistanceUnit( m_displayDistance );
  m_displayDistance->enterPressed().connect( this, &DetectionLimitTool::updateShownPeaks );
  m_displayDistance->changed().connect( this, &DetectionLimitTool::updateShownPeaks );
  
  m_displayDistanceLabel->hide();
  m_displayDistance->hide();
  
  
  m_confidenceLevelLabel = inputTable->addNew<WLabel>( WString::tr("dl-conf-level-one-sided") );
  m_confidenceLevelLabel->addStyleClass( "GridSixthCol GridSecondRow GridVertCenter" );
  m_confidenceLevel = inputTable->addNew<WComboBox>();
  m_confidenceLevel->addStyleClass( "GridSeventhCol GridSecondRow GridVertCenter" );
  HelpSystem::attachToolTipOn( {m_confidenceLevelLabel, m_confidenceLevel},
                              WString::tr("dl-conf-level-tt"), showToolTips );

  for( auto cl = ConfidenceLevel(0); cl < NumConfidenceLevel; cl = ConfidenceLevel(cl+1) )
  {
    WString txt;
    switch( cl )
    {
      case ConfidenceLevel::NinetyFivePercent: txt = WString::tr("dl-conf-95");        break;
      case ConfidenceLevel::NinetyNinePercent: txt = WString::tr("dl-conf-99");        break;
      case ConfidenceLevel::OneSigma:          txt = WString::tr("dl-conf-1sigma"); break;
      case ConfidenceLevel::TwoSigma:          txt = WString::tr("dl-conf-2sigma"); break;
      case ConfidenceLevel::ThreeSigma:        txt = WString::tr("dl-conf-3sigma"); break;
      case ConfidenceLevel::FourSigma:         txt = WString::tr("dl-conf-4sigma");         break;
      case ConfidenceLevel::FiveSigma:         txt = WString::tr("dl-conf-5sigma");         break;
      case ConfidenceLevel::NumConfidenceLevel: break;
    }//switch( cl )
    
    m_confidenceLevel->addItem( txt );
  }//for( loop over confidence levels )
  
  m_confidenceLevel->setCurrentIndex( ConfidenceLevel::NinetyFivePercent );

  m_confidenceLevel->activated().connect(this, &DetectionLimitTool::handleUserChangedConfidenceLevel );


  // Row 4 - which measurement the limit describes, which quantity to report, and the planned
  //  measurement time.  Measurement model and limit type are tool-level rather than per-ROI: they
  //  are statements about the whole calculation, and mixing two measurement models inside one
  //  likelihood is not meaningful.
  m_measurementModelLabel = inputTable->addNew<WLabel>( WString::tr("dl-model-label") );
  m_measurementModelLabel->addStyleClass( "GridFirstCol GridFourthRow GridVertCenter" );
  m_measurementModel = inputTable->addNew<WComboBox>();
  m_measurementModel->addStyleClass( "GridSecondCol GridFourthRow GridVertCenter" );
  m_measurementModel->addItem( WString::tr("dl-model-current") );
  m_measurementModel->addItem( WString::tr("dl-model-backref") );
  m_measurementModel->setCurrentIndex(
        DetectionLimitCalc::index_from_measurement_model(
              DetectionLimitCalc::DeconMeasurementModel::CurrentSpectrum ) );
  m_measurementModel->activated().connect( this, &DetectionLimitTool::handleMeasurementModelChanged );
  HelpSystem::attachToolTipOn( {m_measurementModelLabel, m_measurementModel},
                              WString::tr("dl-model-tt"), showToolTips );

  m_limitTypeLabel = inputTable->addNew<WLabel>( WString::tr("dl-limittype-label") );
  m_limitTypeLabel->addStyleClass( "GridFourthCol GridFourthRow GridVertCenter" );
  m_limitType = inputTable->addNew<WComboBox>();
  m_limitType->addStyleClass( "GridFifthCol GridFourthRow GridVertCenter" );
  m_limitType->addItem( WString::tr("dl-limittype-upper") );
  m_limitType->addItem( WString::tr("dl-limittype-central") );
  m_limitType->setCurrentIndex(
        DetectionLimitCalc::index_from_limit_type(
              DetectionLimitCalc::DeconLimitType::OneSidedUpperLimit ) );
  m_limitType->activated().connect( this, &DetectionLimitTool::handleLimitTypeChanged );
  HelpSystem::attachToolTipOn( {m_limitTypeLabel, m_limitType},
                              WString::tr("dl-limittype-tt"), showToolTips );

  // The planned measurement time.  Shown only under a background-reference model: this tool always
  //  displays per-ROI Currie limits alongside the deconvolution scan, and projecting one but not
  //  the other would put two different dwells side by side on one screen.  Asserting the spectrum
  //  is a background reference is exactly what makes the question well posed for both.
  m_planTimeCb = inputTable->addNew<WCheckBox>( WString::tr("dl-plan-time-cb") );
  m_planTimeCb->setWordWrap( false );
  m_planTimeCb->addStyleClass( "CbNoLineBreak GridSixthCol GridFourthRow GridVertCenter" );
  m_planTimeCb->checked().connect( this, &DetectionLimitTool::handlePlanTimeChanged );
  m_planTimeCb->unChecked().connect( this, &DetectionLimitTool::handlePlanTimeChanged );

  m_planTimeDiv = inputTable->addNew<WContainerWidget>();
  m_planTimeDiv->addStyleClass( "ScaleEntryDiv GridSeventhCol GridFourthRow GridVertCenter" );

  m_planTimeEdit = m_planTimeDiv->addNew<WLineEdit>();
  m_planTimeEdit->setPlaceholderText( WString::tr("dl-plan-time-empty-text") );
  m_planTimeEdit->setDisabled( true );
  {
    auto planTimeValidator
              = std::make_shared<WRegExpValidator>( PhysicalUnitsLocalized::timeDurationRegex() );
    planTimeValidator->setFlags( Wt::RegExpFlag::MatchCaseInsensitive );
    m_planTimeEdit->setValidator( planTimeValidator );
    WidgetUtils::acceptThousandsCommas( m_planTimeEdit );
  }
  m_planTimeEdit->changed().connect( this, &DetectionLimitTool::handlePlanTimeChanged );
  m_planTimeEdit->blurred().connect( this, &DetectionLimitTool::handlePlanTimeChanged );
  m_planTimeEdit->enterPressed().connect( this, &DetectionLimitTool::handlePlanTimeChanged );

  {
    WImage *img = m_planTimeDiv->addNew<WImage>();
    img->setImageLink( Wt::WLink("InterSpec_resources/images/help_minimal.svg") );
    img->resize( 16, 16 );
    img->decorationStyle().setCursor( Wt::Cursor::WhatsThis );
    HelpSystem::attachToolTipOn( img, WString::tr("dl-plan-time-tt"), true,
                                HelpSystem::ToolTipPrefOverride::AlwaysShow );
  }

  m_planTimeCb->hide();
  m_planTimeDiv->hide();

  if( !loadCurrentForeground() )
    m_planTimeCb->setDisabled( true );

  // Track the foreground so swaps in the main window propagate into this tool.
  m_interspec->displayedSpectrumChanged().connect( this, &DetectionLimitTool::handleForegroundChanged );

  m_results = upperCharts->addNew<WContainerWidget>();
  m_results->addStyleClass( "MdaResults" );
  m_results->hide();

  m_chi2Chart = m_results->addNew<WContainerWidget>();
  m_chi2Chart->addStyleClass( "MdaChi2Chart" );

  //////////////////////////////////////////////////////////////////////
  m_bestChi2Act = m_results->addNew<WText>( "&nbsp;" );
  m_bestChi2Act->setInline( false );
  m_bestChi2Act->addStyleClass( "MdaResultTxt" );
  m_bestChi2Act->addStyleClass( "SelectableTxt" );

  m_upperLimit = m_results->addNew<WText>( "&nbsp;" );
  m_upperLimit->setInline( false );
  m_upperLimit->addStyleClass( "MdaResultTxt" );
  m_upperLimit->addStyleClass( "SelectableTxt" );

  m_bandTxt = m_results->addNew<WText>( "&nbsp;" );
  m_bandTxt->setInline( false );
  m_bandTxt->addStyleClass( "MdaResultTxt" );
  m_bandTxt->hide();

  m_drfUncertTxt = m_results->addNew<WText>( "" );
  m_drfUncertTxt->setInline( false );
  m_drfUncertTxt->addStyleClass( "MdaDrfUncertTxt" );
  m_drfUncertTxt->hide();
  
  m_errorMsg = this->addNew<WText>( "&nbsp;" );
  m_errorMsg->addStyleClass( "MdaErrMsg" );
  m_errorMsg->hide();

  // A warning qualifies a limit that was produced; an error means there is no limit.  They must
  //  not look the same, and must not share a widget - see the note on `m_warningMsg`.
  m_warningMsg = this->addNew<WText>( "&nbsp;" );
  m_warningMsg->addStyleClass( "MdaWarnMsg" );
  m_warningMsg->hide();
  
  m_fitFwhmBtn = this->addNew<WPushButton>( WString::tr("dlt-fit-fwhm-btn") );
  m_fitFwhmBtn->addStyleClass( "MdaFitFwhm LightButton" );
  m_fitFwhmBtn->clicked().connect( this, &DetectionLimitTool::handleFitFwhmRequested );
  m_fitFwhmBtn->hide();

  WContainerWidget *peaksHolder = addNew<WContainerWidget>();
  peaksHolder->addStyleClass( "MdaPeaksArea" );

  WContainerWidget *titleBar = peaksHolder->addNew<WContainerWidget>();
  titleBar->addStyleClass( "MdaPeaksTitleBar" );

  WText *peaksTitle = titleBar->addNew<WText>( WString::tr("dlt-gamma-lines-to-use") );
  peaksTitle->addStyleClass( "MdaPeaksTitle" );

  WContainerWidget *filterDiv = titleBar->addNew<WContainerWidget>();
  filterDiv->addStyleClass( "MdaPeaksFilter" );
  label = filterDiv->addNew<WLabel>( WString::tr("dlt-min-rel-intensity-label") );
  label->addStyleClass( "GridFourthCol GridSecondRow" );
  m_minRelIntensity = filterDiv->addNew<NativeFloatSpinBox>();
  m_minRelIntensity->addStyleClass( "GridFifthCol GridSecondRow" );
  m_minRelIntensity->setMinimum( 0.0f );
  m_minRelIntensity->setMaximum( 0.999f );
  m_minRelIntensity->setSpinnerHidden( true );
  label->setBuddy( m_minRelIntensity );
  m_minRelIntensity->valueChanged().connect(this, &DetectionLimitTool::handleUserMinRelativeIntensityChange );


  m_peaks = peaksHolder->addNew<WContainerWidget>();
  m_peaks->addStyleClass( "MdaPeaks" );
  
  
  ReferencePhotopeakDisplay *reflines = viewer->referenceLinesWidget();
  if( reflines )
  {
    const ReferenceLineInfo &current = reflines->currentlyShowingNuclide();
    if( current.m_nuclide )
      m_nuclideEdit->setText( current.m_nuclide->symbol );
    
    m_ageEdit->setText( current.m_input.m_age ); // I think this should be non-empty
    
    const ShieldingSelect *shielding = reflines->shieldingSelect();
    if( shielding )
    {
      const bool isGeneric = shielding->isGenericMaterial();
      if( isGeneric && (shielding->arealDensity() > 0.0) && (shielding->atomicNumber() >= 1.0) ) //a blank atomic number is zero
      {
        const double an = shielding->atomicNumber();
        const double ad = shielding->arealDensity();
        m_shieldingSelect->setAtomicNumberAndArealDensity( an, ad );
      }
      
      if( !isGeneric && shielding->materialEdit() && shielding->thicknessEdit() )
      {
        const string material = SpecUtils::trim_copy( shielding->materialEdit()->text().toUTF8() );
        const string thick = shielding->thicknessEdit()->text().toUTF8();
        
        // The text may not be a material, which the user has already been told
        if( shielding->currentMaterial() && !thick.empty() )
        {
          try
          {
            m_shieldingSelect->setMaterialNameAndThickness( material, thick );
          }catch( std::exception & )
          {
            // The user may not have finished entering the thickness, e.g. "1 c"; leave it blank, so we will tell them it is needed
            m_shieldingSelect->setMaterialNameAndThickness( material, "" );
          }
        }//if( shielding->currentMaterial() && !thick.empty() )
      }//if( generic ) / else
    }//if( shielding )
  }//if( reflines )
  
  initChi2Chart();
  
  // Incase we do have an initial nuclide set, treat as if user entered new info.
  handleUserNuclideChange();
  
  // Update the displayed activity units, when the user changes this preference.
  viewer->preferences()->addCallbackWhenChanged( "DisplayBecquerel", this,
                                        &DetectionLimitTool::handleDisplayBecquerelChanged );
  
  
#if( PERFORM_DEVELOPER_CHECKS )
  // A quick sanity check to make sure looked-up definition of "Air" matches the statically compiled
  //  one
  const std::shared_ptr<const MaterialDB> matDB = MaterialDB::instance();
  const std::shared_ptr<const Material> air_ptr = matDB ? matDB->material( "Air" ) : nullptr;
  const Material *air = air_ptr.get();
  assert( air );
  
  /*
   Expected coefs:{
     {25.0keV,0.0545}, {37.5keV,0.0301}, {56.3keV,0.0230}, {84.4keV,0.0201}, {126.5keV,0.0180},
     {189.8keV,0.0160}, {284.8keV,0.0139}, {427.2keV,0.0119}, {640.7keV,0.0101}, {961.1keV,0.00834},
     {1441.6keV,0.00680}, {2162.4keV,0.00549}, {3243.7keV,0.00442}, {4865.5keV,0.00359},
     {7298.2keV,0.00297}
   }
   */
  
  
  for( float energy = 25; energy < 10000; energy *= 1.5 )
  {
    const double air_coef = GammaInteractionCalc::transmission_coefficient_air( energy, 1.0*PhysicalUnits::m );
    const double mat_coef = GammaInteractionCalc::transmition_coefficient_material( air, energy, 1.0*PhysicalUnits::m );
    
    const double diff = fabs(air_coef - mat_coef);
    if( diff > 0.00001*(std::max)(air_coef,mat_coef) )
    {
      char msg[512];
      snprintf( msg, sizeof(msg),
               "Static 'Air' definition differed from database: static=%f, database=%f, diff=%f",
               air_coef, mat_coef, diff );
      log_developer_error( __func__, msg );
      assert( 0 );
    }
  }
#endif  //PERFORM_DEVELOPER_CHECKS
}//DetectionLimitTool constructor
  

  
DetectionLimitTool::~DetectionLimitTool()
{
  // Tell any in-flight band calculation to stop.  `wApp->bind` already stops the callback firing
  //  into a destroyed tool, but without this the work itself runs to completion.
  if( m_bandCancel )
    m_bandCancel->store( true );

}



void DetectionLimitTool::update_spectrum_for_currie_result( D3SpectrumDisplayDiv *chart,
                                       const std::shared_ptr<PeakModel> &pmodel,
                                       const DetectionLimitCalc::CurrieMdaInput &input,
                                       const DetectionLimitCalc::CurrieMdaResult * const result,
                                       std::shared_ptr<const DetectorPeakResponse> drf,
                                       DetectionLimitTool::LimitType limitType,
                                       const double gammas_per_bq,
                                       const vector<DetectionLimitTool::CurrieResultPeak> &peaks )
{
  InterSpec * const viewer = InterSpec::instance();
  assert( viewer );
  if( viewer )
  {
    viewer->useMessageResourceBundle( "DetectionLimitTool" );
    viewer->useMessageResourceBundle( "DetectionLimit" );
  }
  
  assert( chart );
  if( !chart )
    return;
  
  chart->removeAllDecorativeHighlightRegions();
  if( pmodel )
    pmodel->removeAllPeaks();
  
  shared_ptr<const SpecUtils::Measurement> spectrum = input.spectrum;
  if( !spectrum )
    spectrum = chart->data();
  
  assert( spectrum );
  if( !spectrum )
    return;
  
  shared_ptr<const ColorTheme> theme = viewer ? viewer->getColorTheme() : nullptr;
  assert( theme );
  if( !theme )
    return;
  
  const bool useCuries = use_curie_units();
  
  const double confidence_level = input.detection_probability;
  
  // We should only get an exception if the ROI goes of the spectrum, or invalid energy cal or something
  try
  {
    double lower_continuum_counts_sum, peak_region_counts_sum, upper_continuum_counts_sum;
    double lower_lower_energy, lower_upper_energy, upper_lower_energy, upper_upper_energy;
    
    // If number of of side channels is zero, then we expect the following
    //  variables to all be zero
    assert( !result
           || (result->input.num_lower_side_channels != 0)
           || ((result->first_lower_continuum_channel == 0)
               && (result->last_lower_continuum_channel == 0)
               && (result->lower_continuum_counts_sum == 0)
               && (result->first_upper_continuum_channel == 0)
               && (result->last_upper_continuum_channel == 0)
               && (result->upper_continuum_counts_sum == 0))
           );
    
    const bool assertedNoSignal = (input.num_lower_side_channels == 0);
    
    // We will prefer to set the highlight regions from the results, but if we dont have results
    //  we'll do it from the input.
    if( result )
    {
      if( assertedNoSignal )
      {
        lower_upper_energy = spectrum->gamma_channel_upper( result->last_peak_region_channel );
        upper_upper_energy = lower_upper_energy;
        upper_lower_energy = spectrum->gamma_channel_lower( result->first_peak_region_channel );
        lower_lower_energy = upper_lower_energy;
        
        lower_continuum_counts_sum = 0;
        peak_region_counts_sum = result->peak_region_counts_sum;
        upper_continuum_counts_sum = 0;
      }else
      {
        lower_lower_energy = spectrum->gamma_channel_lower( result->first_lower_continuum_channel );
        lower_upper_energy = spectrum->gamma_channel_lower( result->first_upper_continuum_channel ); //need
        upper_lower_energy = spectrum->gamma_channel_upper( result->last_lower_continuum_channel );  //need
        upper_upper_energy = spectrum->gamma_channel_upper( result->last_upper_continuum_channel );
        
        lower_continuum_counts_sum = result->lower_continuum_counts_sum;
        peak_region_counts_sum = result->peak_region_counts_sum;
        upper_continuum_counts_sum = result->upper_continuum_counts_sum;
      }
    }else
    {
      const pair<size_t,size_t> channels 
            = DetectionLimitCalc::round_roi_to_channels( spectrum, input.roi_lower_energy, input.roi_upper_energy );
      
      const size_t first_peak_region_channel = channels.first;
      const size_t last_peak_region_channel = channels.second;
      
      if( assertedNoSignal )
      {
        lower_upper_energy = spectrum->gamma_channel_upper( last_peak_region_channel );
        upper_upper_energy = lower_upper_energy;
        upper_lower_energy = spectrum->gamma_channel_lower( first_peak_region_channel );
        lower_lower_energy = upper_lower_energy;
        
        lower_continuum_counts_sum = 0;
        peak_region_counts_sum = spectrum->gamma_channels_sum(first_peak_region_channel, last_peak_region_channel);
        upper_continuum_counts_sum = 0;
      }else
      {
        if( first_peak_region_channel < (input.num_lower_side_channels + 1) )
          throw std::runtime_error( "mda_counts_calc: lower peak region is outside spectrum energy range" );
        
        const size_t last_lower_continuum_channel = first_peak_region_channel - 1;
        const size_t first_lower_continuum_channel = last_lower_continuum_channel - input.num_lower_side_channels + 1;
        
        const size_t first_upper_continuum_channel = last_peak_region_channel + 1;
        const size_t last_upper_continuum_channel = first_upper_continuum_channel + input.num_upper_side_channels - 1;
        
        if( last_upper_continuum_channel >= spectrum->num_gamma_channels() )
          throw std::runtime_error( "mda_counts_calc: upper peak region is outside spectrum energy range" );
        
        lower_lower_energy = spectrum->gamma_channel_lower( first_lower_continuum_channel );
        lower_upper_energy = spectrum->gamma_channel_lower( first_upper_continuum_channel ); //need
        upper_lower_energy = spectrum->gamma_channel_upper( last_lower_continuum_channel ); //need
        upper_upper_energy = spectrum->gamma_channel_upper( last_upper_continuum_channel );
        
        lower_continuum_counts_sum = spectrum->gamma_channels_sum(first_lower_continuum_channel, last_lower_continuum_channel);
        peak_region_counts_sum =     spectrum->gamma_channels_sum(first_peak_region_channel, last_peak_region_channel);
        upper_continuum_counts_sum = spectrum->gamma_channels_sum(first_upper_continuum_channel, last_upper_continuum_channel);
      }//if( assertedNoSignal )
    }//if( result ) / else
    
    assert( !assertedNoSignal
           || ((lower_continuum_counts_sum == 0)
               && (upper_continuum_counts_sum == 0))
           );
    
    const double dx = upper_upper_energy - lower_lower_energy;
    chart->setXAxisRange( lower_lower_energy - 0.5*dx, upper_upper_energy + 0.5*dx );
    
    const int lower_ndec = 1 + static_cast<int>( std::ceil( fabs( std::log10( fabs(lower_continuum_counts_sum) ) ) ) );
    const int mid_ndec = 1 + static_cast<int>( std::ceil( fabs( std::log10( fabs(peak_region_counts_sum) ) ) ) );
    const int upper_ndec = 1 + static_cast<int>( std::ceil( fabs( std::log10( fabs(upper_continuum_counts_sum) ) ) ) );
    
    shared_ptr<const ColorTheme> theme = viewer->getColorTheme();
    assert( theme );
    if( !theme )
      throw runtime_error( "Invalid color theme" );
    
    // The regions are drawn over the grid and the peak, so must be translucent; but only the default theme gives its
    //  highlight colors an opacity, as the time chart uses one of its own.
    const auto region_color = []( const WColor &color, const int alpha ) -> WColor {
      return (color.alpha() == 255) ? WColor( color.red(), color.green(), color.blue(), alpha ) : color;
    };
    const WColor peak_region_color = region_color( theme->timeHistoryForegroundHighlight, 155 );
    const WColor side_region_color = region_color( theme->timeHistoryBackgroundHighlight, 75 );
    
    if( !assertedNoSignal )
    {
      const string lower_txt = SpecUtils::printCompact( lower_continuum_counts_sum, lower_ndec );
      chart->addDecorativeHighlightRegion( lower_lower_energy, upper_lower_energy,
                                          side_region_color,
                                          D3SpectrumDisplayDiv::HighlightRegionFill::BelowData,
                                          lower_txt );
    }//if( !assertedNoSignal )
    
    const string mid_txt = SpecUtils::printCompact( peak_region_counts_sum, mid_ndec );
    chart->addDecorativeHighlightRegion( upper_lower_energy, lower_upper_energy,
                                        peak_region_color,
                                        D3SpectrumDisplayDiv::HighlightRegionFill::BelowData,
                                        mid_txt );
    
    if( !assertedNoSignal )
    {
      const string upper_txt = SpecUtils::printCompact( upper_continuum_counts_sum, upper_ndec );
      chart->addDecorativeHighlightRegion( lower_upper_energy, upper_upper_energy,
                                          side_region_color,
                                          D3SpectrumDisplayDiv::HighlightRegionFill::BelowData,
                                          upper_txt );
    }//if( !assertedNoSignal )
    
    // We will only put the peak on the chart if there is a result
    if( result && pmodel )
    {
      const double peak_sigma = (drf && drf->hasResolutionInfo())
                                ? drf->peakResolutionSigma(input.gamma_energy)
                                : 0.25*(lower_upper_energy - upper_lower_energy);
      
      const DetectorPeakResponse::EffGeometryType det_geom = drf ? drf->geometryType() : DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic;
      
      PeakDef generic_peak( input.gamma_energy, peak_sigma, 0.0 );
      generic_peak.continuum()->setRange( upper_lower_energy, lower_upper_energy );
      generic_peak.continuum()->setType(PeakContinuum::OffsetType::Linear);
      generic_peak.continuum()->setParameters( input.gamma_energy, {result->continuum_eqn[0], result->continuum_eqn[1]}, {} );
      
      double sum_counts_4pi = 0.0;
      vector<PeakDef> specific_peaks( peaks.size() );
      for( size_t i = 0; i < peaks.size(); ++i )
      {
        sum_counts_4pi += peaks[i].counts_4pi;
        specific_peaks[i].setMean( peaks[i].energy );
        specific_peaks[i].setSigma( peaks[i].fwhm/2.35482 );
        specific_peaks[i].setContinuum( generic_peak.continuum() );
      }
      
      WString chart_title;
      const string cl_str = DetectionLimitCalc::confidence_level_pct_str( confidence_level );

      switch( limitType )
      {
        case DetectionLimitTool::LimitType::Activity:
        {
          if( result->source_counts > result->decision_threshold )
          {
            assert( !assertedNoSignal );
            
            // There is enough excess counts that we would reliably detect this activity, so we will
            //  give the activity range.
            string lowerstr, upperstr, nomstr;
            
            // The quoted title is the ISO best estimate, as elsewhere; the peak drawn below is not -
            //  it overlays the data, so its area has to stay the excess actually observed.
            if( gammas_per_bq > 0.0 )
            {
              const float lower_act = result->lower_limit / gammas_per_bq;
              const float upper_act = result->upper_limit / gammas_per_bq;
              const float nominal_act = result->best_estimate / gammas_per_bq;

              lowerstr = PhysicalUnits::printToBestActivityUnits( lower_act, 2, useCuries )
              + DetectorPeakResponse::det_eff_geom_type_postfix( det_geom );
              upperstr = PhysicalUnits::printToBestActivityUnits( upper_act, 2, useCuries )
              + DetectorPeakResponse::det_eff_geom_type_postfix( det_geom );
              nomstr = PhysicalUnits::printToBestActivityUnits( nominal_act, 2, useCuries )
              + DetectorPeakResponse::det_eff_geom_type_postfix( det_geom );

              chart_title = WString::tr("dlt-chart-title-estimated-activity").arg(nomstr);
            }else
            {
              lowerstr = SpecUtils::printCompact(result->lower_limit, 4);
              upperstr = SpecUtils::printCompact(result->upper_limit, 4);
              nomstr = SpecUtils::printCompact(result->best_estimate, 4);

              chart_title = WString::tr("dlt-chart-title-excess-counts").arg(nomstr);
            }

            //const string cl_str = SpecUtils::printCompact( 100.0*confidence_level, 3 );

            generic_peak.setPeakArea( result->source_counts );
            
            for( size_t i = 0; i < peaks.size(); ++i )
            {
              const double area = result->source_counts * peaks[i].counts_4pi / sum_counts_4pi;
              specific_peaks[i].setAmplitude( area );
            }
          }else if( result->upper_limit < 0 )
          {
            assert( !assertedNoSignal );
            
            // This can happen when there are a lot fewer counts in the peak region than predicted
            //  from the sides - since this is non-sensical, we'll just say zero.
            const string unitstr = useCuries ? "Ci" : "Bq";
            
            chart_title = WString::tr("dlt-chart-title-activity-lt-zero").arg(unitstr);
            
            generic_peak.setPeakArea( 0.0 );
            for( size_t i = 0; i < peaks.size(); ++i )
              specific_peaks[i].setAmplitude( 0.0 );
          }else
          {
            if( assertedNoSignal )
            {
              // We will provide minimum counts reliably detectable - when there is a finite one
              const double det_limit_counts = std::max( 0.0f, result->detection_limit );
              string mdastr;
              if( result->detection_limit <= -999.0f )
                mdastr = WString::tr("n/a").toUTF8();
              else if( gammas_per_bq > 0.0 )
              {
                const double simple_mda = result->detection_limit / gammas_per_bq;
                mdastr = PhysicalUnits::printToBestActivityUnits( simple_mda, 2, useCuries )
                      + DetectorPeakResponse::det_eff_geom_type_postfix( det_geom );
              }else
              {
                mdastr = SpecUtils::printCompact( result->detection_limit, 4 ) + " counts";
              }
              
              chart_title = WString::tr("dlt-chart-title-data-peak").arg(mdastr);
              
              generic_peak.setPeakArea( det_limit_counts );
              for( size_t i = 0; i < peaks.size(); ++i )
              {
                const double area = det_limit_counts * peaks[i].counts_4pi / sum_counts_4pi;
                specific_peaks[i].setAmplitude( area );
              }
            }else
            {
              // We will provide the upper bound on activity.
              string mdastr;
              if( gammas_per_bq > 0.0 )
              {
                const double simple_mda = result->upper_limit / gammas_per_bq;
                mdastr = PhysicalUnits::printToBestActivityUnits( simple_mda, 2, useCuries )
                      + DetectorPeakResponse::det_eff_geom_type_postfix( det_geom );
              }else
              {
                mdastr = SpecUtils::printCompact( result->upper_limit, 4 ) + " counts";
              }
              
              chart_title = WString::tr("dlt-chart-title-peak-upper-bound").arg(mdastr).arg(cl_str);
              
              generic_peak.setPeakArea( result->upper_limit );
              for( size_t i = 0; i < peaks.size(); ++i )
              {
                const double area = result->upper_limit * peaks[i].counts_4pi / sum_counts_4pi;
                specific_peaks[i].setAmplitude( area );
              }
            }//if( assertedNoSignal ) / else
          }//if( detected ) / else if( ....)
          
          break;
        }//case DetectionLimitTool::LimitType::Activity:
          
        case DetectionLimitTool::LimitType::Distance:
        {
          // Distance not supported yet
          break;
        }
      }//switch( limitType )
      
      chart->setChartTitle( chart_title );
      
      vector<PeakDef> peaks = (specific_peaks.size() > 0) ? std::move(specific_peaks) : vector<PeakDef>{generic_peak};
      
      if( assertedNoSignal )
      {
        for( PeakDef &p : peaks )
        {
          p.continuum()->setType( PeakContinuum::OffsetType::External );
          p.continuum()->setExternalContinuum( spectrum );
        }
      }//if( specIsBackground )
      
      set_chi2_dof( spectrum, peaks, 0, peaks.size() ); // Compute Chi2 for peaks
      
      pmodel->addPeaks( peaks );
    }//if( result )
  }catch( std::exception &e )
  {
    cerr << "update_spectrum_for_currie_result, Caught exception:" << e.what() << endl;
  }//try / catch
}//void update_spectrum_for_currie_result( D3SpectrumDisplayDiv *chart, PeakModel *pmodel )


SimpleDialog *DetectionLimitTool::createCurrieRoiMoreInfoWindow( const SandiaDecay::Nuclide *const nuclide,
                                const DetectionLimitCalc::CurrieMdaResult &result,
                                std::shared_ptr<const DetectorPeakResponse> drf,
                                DetectionLimitTool::LimitType limitType,
                                const double distance,
                                const bool do_air_attenuation,
                                const double branch_ratio,
                                double shield_transmission )
{
  const DetectionLimitCalc::CurrieMdaInput &input = result.input;
  const float &energy = input.gamma_energy;
  
  assert( (shield_transmission > 0.0) && (shield_transmission <= 1.0) );
  if( (shield_transmission <= 0.0) || (shield_transmission > 1.0) )
    shield_transmission = 1.0;
  
  char buffer[32] = {'\0'};
  snprintf(buffer, sizeof(buffer), "%.2f", energy);
  const string energy_str = buffer;
  
  const string nuc_str = (nuclide ? (nuclide->symbol + " ") : "");
  SimpleDialog *dialog = SimpleDialog::make( WString::tr("dlt-currie-info-dialog-title").arg(nuc_str).arg(energy_str) );
  dialog->addButton( WString::tr("Close"), WidgetUtils::ButtonRole::Dismiss );
  
  if( drf && !drf->isValid() )
    drf.reset();
  
  const float live_time = result.input.spectrum ? result.input.spectrum->live_time() : 1.0f;
  
  
  try
  {
    wApp->useStyleSheet( "InterSpec_resources/DetectionLimitTool.css" ); // JIC
    
    InterSpec * const viewer = InterSpec::instance();
    assert( viewer );
    viewer->useMessageResourceBundle( "DetectionLimitTool" );
    viewer->useMessageResourceBundle( "DetectionLimit" );
    
    
    if( !input.spectrum )
      throw runtime_error( "No measurement" );
      
    const double conf_level = input.detection_probability;
    
    const bool useCuries = use_curie_units();
    const bool fixed_geom = drf ? drf->isFixedGeometry() : false;
    const DetectorPeakResponse::EffGeometryType det_geom = drf ? drf->geometryType()
                                                : DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic;
    const bool air_atten = (do_air_attenuation && !fixed_geom && (distance > 0.0));
    // Display only: the intrinsic efficiency against the crystal the efficiency is modeled for, and
    //  that crystal's solid angle - the decomposition of `det_eff` (exact for a flat-disk DRF; in
    //  the far field for a geometry-modeled one).  For fixed geometry, the per-decay efficiency.
    const double intrinsic_eff = !drf ? 1.0
                                 : (fixed_geom ? drf->farFieldIntrinsicEfficiency( energy )
                                               : drf->intrinsicEfficiencyEval( energy ).value);
    const double geom_eff = (drf && (distance >= 0.0)) ? drf->geometricEfficiency( distance ) : 1.0;
    const double det_eff = fixed_geom ? intrinsic_eff : (drf ? drf->efficiency(energy, distance) : 1.0);
     
    const double gammas_per_bq_into_4pi = branch_ratio * live_time * shield_transmission;
    
    double gammas_per_bq_into_4pi_with_air = gammas_per_bq_into_4pi;
    if( distance > 0.0 )
    {
      const double air_atten_coef = GammaInteractionCalc::transmission_coefficient_air( energy, distance );
      gammas_per_bq_into_4pi_with_air = gammas_per_bq_into_4pi * exp( -1.0*air_atten_coef );
    }
    
    const double counts_4pi = air_atten ? gammas_per_bq_into_4pi_with_air : gammas_per_bq_into_4pi;
    
    const double gammas_per_bq = counts_4pi * det_eff;
    
    char buffer[256];
    const string confidence_level = DetectionLimitCalc::confidence_level_pct_str( conf_level );

    const bool assertedNoSignal = (result.input.num_lower_side_channels == 0);
    
    const double lower_upper_energy = input.spectrum->gamma_channel_lower( result.first_peak_region_channel );
    const double lower_lower_energy = assertedNoSignal ? lower_upper_energy : input.spectrum->gamma_channel_lower( result.first_lower_continuum_channel );
    const double upper_lower_energy = input.spectrum->gamma_channel_upper( result.last_peak_region_channel );
    const double upper_upper_energy = assertedNoSignal ? upper_lower_energy : input.spectrum->gamma_channel_upper( result.last_upper_continuum_channel );
    
    // Add chart
    D3SpectrumDisplayDiv *chart = dialog->contents()->addNew<D3SpectrumDisplayDiv>();
    chart->addStyleClass( "MdaCurrieChart" );
    chart->setXAxisTitle( "" );
    chart->setYAxisTitle( "", "" );
    shared_ptr<const SpecUtils::Measurement> hist = viewer->displayedHistogram(SpecUtils::SpectrumType::Foreground);
    chart->setData( hist, true );
    chart->setYAxisLog( false );
    chart->disableLegend();
    const double dx = upper_upper_energy - lower_lower_energy;
    chart->setXAxisRange( lower_lower_energy - 0.5*dx, upper_upper_energy + 0.5*dx );
    chart->setShowPeakLabel( PeakLabelType::ShowPeakUserLabel, true );
    
    //TODO: set no interaction, and implement drawing the various areas...
    
    const std::shared_ptr<PeakModel> pmodel = PeakModel::create();
    pmodel->setNoSpecMeasBacking();
    chart->setPeakModel( pmodel );
    pmodel->setForeground( hist );

    vector<CurrieResultPeak> dummy_peaks; //We'll pass empty vector, so the function will create a single peak for us
    update_spectrum_for_currie_result( chart, pmodel, input, &result, drf, limitType, gammas_per_bq, dummy_peaks );
    chart->setChartTitle( "" );


    //Gross Counts in Peak Foreground: 1389.813
    WTable *table = dialog->contents()->addNew<WTable>();
    table->addStyleClass( "MdaCurrieMoreInfoTable" );
    table->addStyleClass( "SelectableTxt" );
    
    WTableCell *cell = nullptr;
    
    /** A helper lambda to add tool tips to both columns of the most recently created row of the table */
    auto addTooltipToRow = [table]( const WString &tt ){
      WTableCell *cell = table->elementAt( table->rowCount() - 1, 2 );
      
      WImage *img = cell->addNew<WImage>();
      img->setImageLink(Wt::WLink("InterSpec_resources/images/help_minimal.svg") );
      img->setStyleClass("Wt-icon GridFourthRow GridThirdCol GridJustifyEnd");
      img->decorationStyle().setCursor( Wt::Cursor::WhatsThis );
      
      HelpSystem::attachToolTipOn( img, tt, true,
                                  HelpSystem::ToolTipPrefOverride::AlwaysShow );
    };//addTooltipToRow
    
    
    switch( limitType )
    {
      case DetectionLimitTool::LimitType::Activity:
      {
        if( result.source_counts > result.decision_threshold )
        {
          assert( !assertedNoSignal );
          
          // There is enough excess counts that we would reliably detect this activity, so we will
          //  give the activity range.
          if( drf && (distance >= 0.0) && (gammas_per_bq > 0.0) )
          {
            WString obs_label = WString::tr("dlt-observed-activity");
            const double nominal_act = result.best_estimate / gammas_per_bq;
            const string nomstr = PhysicalUnits::printToBestActivityUnits( nominal_act, 2, useCuries )
                                  + DetectorPeakResponse::det_eff_geom_type_postfix( det_geom );

            cell = table->elementAt( table->rowCount(), 0 );
            cell->addNew<WText>( obs_label );
            cell = table->elementAt( table->rowCount() - 1, 1 );
            cell->addNew<WText>( nomstr );
            addTooltipToRow( WString::tr("dlt-tt-greater-than-lc") );
          }

          {
            WString obs_label = WString::tr("dlt-observed-counts");
            const string nomstr = SpecUtils::printCompact(result.best_estimate, 4);

            cell = table->elementAt( table->rowCount(), 0 );
            cell->addNew<WText>( obs_label );
            cell = table->elementAt( table->rowCount() - 1, 1 );
            cell->addNew<WText>( nomstr );
            addTooltipToRow( WString::tr("dlt-tt-greater-than-lc") );
          }


          if( drf && (distance >= 0.0) && (gammas_per_bq > 0.0) )
          {
            WString range_label = WString::tr("dlt-activity-range");
            const double lower_act = result.lower_limit / gammas_per_bq;
            const double upper_act = result.upper_limit / gammas_per_bq;
            const string lowerstr = PhysicalUnits::printToBestActivityUnits( lower_act, 2, useCuries )
                        + DetectorPeakResponse::det_eff_geom_type_postfix( det_geom );
            const string upperstr = PhysicalUnits::printToBestActivityUnits( upper_act, 2, useCuries )
                        + DetectorPeakResponse::det_eff_geom_type_postfix( det_geom );
            cell = table->elementAt( table->rowCount(), 0 );
            cell->addNew<WText>( range_label );
            cell = table->elementAt( table->rowCount() - 1, 1 );
            cell->addNew<WText>( "[" + lowerstr + ", " + upperstr + "]" );
            addTooltipToRow( WString::tr("dlt-tt-activity-range").arg(confidence_level) );
          }

          {
            WString range_label = WString::tr("dlt-counts-range");
            const string lowerstr = SpecUtils::printCompact(result.lower_limit, 4);
            const string upperstr = SpecUtils::printCompact(result.upper_limit, 4);
            cell = table->elementAt( table->rowCount(), 0 );
            cell->addNew<WText>( range_label );
            cell = table->elementAt( table->rowCount() - 1, 1 );
            cell->addNew<WText>( "[" + lowerstr + ", " + upperstr + "]" );
            addTooltipToRow( WString::tr("dlt-tt-counts-range").arg(confidence_level) );
          }//if( drf ) / else
        }else if( result.upper_limit < 0 )
        {
          assert( !assertedNoSignal );

          // This can happen when there are a lot fewer counts in the peak region than predicted
          //  from the sides - since this is non-sensical, we'll just say zero.
          const string unitstr = drf ? (useCuries ? "Ci" : "Bq") : " counts";
          cell = table->elementAt( table->rowCount(), 1 );
          cell->setColumnSpan( 2 );
          if( drf && (distance >= 0.0) && (gammas_per_bq > 0.0) )
          {
            cell->addNew<WText>( WString::tr("dlt-activity-le-zero").arg(unitstr) );
          }else
          {
            cell->addNew<WText>( WString::tr("dlt-counts-le-zero") );
          }

          addTooltipToRow( WString::tr("dlt-tt-fewer-than-predicted") );
        }else
        {
          // We will provide the upper bound on activity.
          if( drf && (distance >= 0.0) && (gammas_per_bq > 0.0) )
          {
            WString label_txt = WString::tr("dlt-activity-upper-bound");

            const double simple_mda = result.upper_limit / gammas_per_bq;
            const string mdastr = PhysicalUnits::printToBestActivityUnits( simple_mda, 2, useCuries )
                      + DetectorPeakResponse::det_eff_geom_type_postfix( det_geom );

            cell = table->elementAt( table->rowCount(), 0 );
            cell->addNew<WText>( label_txt );
            cell = table->elementAt( table->rowCount() - 1, 1 );
            cell->addNew<WText>( mdastr );

            addTooltipToRow( WString::tr("dlt-tt-upper-bound").arg(confidence_level) );
          }


          {
            WString label_txt = WString::tr("dlt-counts-upper-bound");
            const string mdastr = SpecUtils::printCompact( result.upper_limit, 4 ) + " counts";

            cell = table->elementAt( table->rowCount(), 0 );
            cell->addNew<WText>( label_txt );
            cell = table->elementAt( table->rowCount() - 1, 1 );
            cell->addNew<WText>( mdastr );

            addTooltipToRow( WString::tr("dlt-tt-upper-bound").arg(confidence_level) );
          }


        }

        break;
      }//case DetectionLimitTool::LimitType::Activity:

      case DetectionLimitTool::LimitType::Distance:
      {
        WText *msg = dialog->contents()->addNew<WText>( WString::tr("dlt-distance-not-supported") );
        msg->addStyleClass( "content" );
        msg->setInline( false );
        break;
      }
    }//switch( limitType )

    // Add a blank row
    string val;
    cell = table->elementAt( table->rowCount(), 0 );
    cell->addNew<WText>( "&nbsp;", TextFormat::XHTML );

    if( !assertedNoSignal )
    {
      cell = table->elementAt( table->rowCount(), 0 );
      cell->addNew<WText>( WString::tr("dlt-lower-region-channels") );
      val = "[" + std::to_string(result.first_lower_continuum_channel) + ", "
            + std::to_string(result.last_lower_continuum_channel) + "]";
      cell = table->elementAt( table->rowCount() - 1, 1 );
      cell->addNew<WText>( val );


      addTooltipToRow( WString::tr("dlt-tt-lower-region-channels").arg(lower_lower_energy).arg(lower_upper_energy) );


      cell = table->elementAt( table->rowCount(), 0 );
      cell->addNew<WText>( WString::tr("dlt-lower-region-counts") );
      val = SpecUtils::printCompact( result.lower_continuum_counts_sum, 5 );
      cell = table->elementAt( table->rowCount() - 1, 1 );
      cell->addNew<WText>( val );
      addTooltipToRow( WString::tr("dlt-tt-lower-region-counts") );

      cell = table->elementAt( table->rowCount(), 0 );
      cell->addNew<WText>( WString::tr("dlt-upper-region-channels") );
      val = "[" + std::to_string(result.first_upper_continuum_channel) + ", "
      + std::to_string(result.last_upper_continuum_channel) + "]";
      cell = table->elementAt( table->rowCount() - 1, 1 );
      cell->addNew<WText>( val );
      addTooltipToRow( WString::tr("dlt-tt-upper-region-channels").arg(upper_lower_energy).arg(upper_upper_energy) );

      cell = table->elementAt( table->rowCount(), 0 );
      cell->addNew<WText>( WString::tr("dlt-upper-region-counts") );
      val = SpecUtils::printCompact( result.upper_continuum_counts_sum, 5 );
      cell = table->elementAt( table->rowCount() - 1, 1 );
      cell->addNew<WText>( val );
      addTooltipToRow( WString::tr("dlt-tt-upper-region-counts") );
    }else
    {
      cell = table->elementAt( table->rowCount(), 0 );
      cell->setColumnSpan( 2 );
      cell->addNew<WText>( WString::tr("dlt-using-roi-as-background") );
    }//if( !assertedNoSignal ) / else

    cell = table->elementAt( table->rowCount(), 0 );
    cell->addNew<WText>( assertedNoSignal ? WString::tr("dlt-roi-area-channels") : WString::tr("dlt-peak-area-channels") );
    val = "[" + std::to_string(result.first_peak_region_channel) + ", "
                  + std::to_string(result.last_peak_region_channel) + "]";
    cell = table->elementAt( table->rowCount() - 1, 1 );
    cell->addNew<WText>( val );

    const double peak_lower_energy = input.spectrum->gamma_channel_lower( result.first_peak_region_channel );
    const double peak_upper_energy = input.spectrum->gamma_channel_upper( result.last_peak_region_channel );
    addTooltipToRow( WString::tr("dlt-tt-peak-area-channels").arg(peak_lower_energy).arg(peak_upper_energy) );


    cell = table->elementAt( table->rowCount(), 0 );
    cell->addNew<WText>( assertedNoSignal ? WString::tr("dlt-roi-region-counts") : WString::tr("dlt-peak-region-counts") );
    val = SpecUtils::printCompact( result.peak_region_counts_sum, 5 );
    cell = table->elementAt( table->rowCount() - 1, 1 );
    cell->addNew<WText>( val );
    addTooltipToRow( WString::tr("dlt-tt-peak-region-counts") );

    cell = table->elementAt( table->rowCount(), 0 );
    cell->addNew<WText>( assertedNoSignal ? WString::tr("dlt-roi-region-null-est") : WString::tr("dlt-peak-region-null-est") );
    val = SpecUtils::printCompact( result.estimated_peak_continuum_counts, 5 )
          + " &plusmn; " + SpecUtils::printCompact( result.estimated_peak_continuum_uncert, 5 );
    cell = table->elementAt( table->rowCount() - 1, 1 );
    cell->addNew<WText>( val, TextFormat::XHTML );
    addTooltipToRow( WString::tr("dlt-tt-peak-region-null-est") );

    // I believe this quantity corresponds to Currie's "critical level" ( L_c ),
    //   the net signal level (instrument response) above which an observed signal may be
    //   reliably recognized as "detected"
    cell = table->elementAt( table->rowCount(), 0 );
    cell->addNew<WText>( WString::tr("dlt-peak-critical-limit") );
    if( drf && (distance >= 0.0) && (gammas_per_bq > 0.0) )
    {
      const double decision_threshold_act = result.decision_threshold / gammas_per_bq;
      val = SpecUtils::printCompact( result.decision_threshold, 4 )
            + " <span style=\"font-size: smaller;\">("
            + PhysicalUnits::printToBestActivityUnits( decision_threshold_act, 2, useCuries )
            + DetectorPeakResponse::det_eff_geom_type_postfix( det_geom )
            + ")</span>";
    }else
    {
      val = SpecUtils::printCompact( result.decision_threshold, 4 ) + " counts";
    }

    cell = table->elementAt( table->rowCount() - 1, 1 );
    cell->addNew<WText>( val );
    addTooltipToRow( WString::tr("dlt-tt-critical-limit") );


    // Note: I believe this quantity corresponds to Currie's "detection limit" (L_d) that
    //       is the "true" net signal level which may be a priori expected to lead to detection.
    cell = table->elementAt( table->rowCount(), 0 );
    cell->addNew<WText>( WString::tr("dlt-peak-detection-limit") );

    if( result.detection_limit <= -999.0f )
    {
      val = WString::tr("n/a").toUTF8();  //systematic uncertainty at or above 1/k_beta
    }else if( drf && (distance >= 0.0) && (gammas_per_bq > 0.0) )
    {
      const double detection_limit_act = result.detection_limit / gammas_per_bq;
      val = SpecUtils::printCompact( result.detection_limit, 4 )
            + " <span style=\"font-size: smaller;\">("
            + PhysicalUnits::printToBestActivityUnits( detection_limit_act, 2, useCuries )
            + DetectorPeakResponse::det_eff_geom_type_postfix( det_geom )
            + ")</span>";
    }else
    {
      val = SpecUtils::printCompact( result.detection_limit, 4 ) + " counts";
    }

    cell = table->elementAt( table->rowCount() - 1, 1 );
    cell->addNew<WText>( val );
    addTooltipToRow( WString::tr("dlt-tt-detection-limit") );


    switch( limitType )
    {
      case DetectionLimitTool::LimitType::Activity:
      {
        if( result.source_counts <= result.decision_threshold )
        {
          // There is NOT enough excess counts that we would reliably detect this activity, so we
          //  didnt give nominal activity above, so we'll do that here
          if( !assertedNoSignal )
          {
            // ISO 11929-1:2019 clause 10 NOTE 2 - the best estimate may also be given when the
            //  primary result is below the decision threshold, and ISO 11929-4:2020 clause 7 does
            //  exactly that for its own not-detected example.  It is the bigger change here than in
            //  the detected case (the two diverge most at low signal), and it is what removes the
            //  "< 0 counts" reading: a truncated-at-zero estimate cannot be negative, so the
            //  impossible value no longer has to be papered over.  The "(below Lc)" tag stays, so
            //  the detection decision - still made on the primary result - is not misread.
            WString obs_counts_label = WString::tr("dlt-observed-counts");
            string nom_counts_str = SpecUtils::printCompact(result.best_estimate, 4);

            nom_counts_str = Wt::Utils::htmlEncode( nom_counts_str, Wt::Utils::HtmlEncodingFlag::EncodeNewLines );

            nom_counts_str += " <span style=\"font-size: smaller;\">" + WString::tr("dlt-below-lc").toUTF8() + "</span>";
            cell = table->elementAt( table->rowCount(), 0 );
            cell->addNew<WText>( obs_counts_label );
            cell = table->elementAt( table->rowCount() - 1, 1 );
            cell->addNew<WText>( WString::fromUTF8(nom_counts_str) );
            addTooltipToRow( WString::tr("dlt-tt-below-lc-counts") );

            if( drf && (distance >= 0.0) && (gammas_per_bq > 0.0) )
            {
              WString obs_act_label = WString::tr("Activity");
              const float nominal_act = result.best_estimate / gammas_per_bq;

              string nom_act_str = PhysicalUnits::printToBestActivityUnits( nominal_act, 2, useCuries )
                        + DetectorPeakResponse::det_eff_geom_type_postfix( det_geom );

              nom_act_str = Wt::Utils::htmlEncode( nom_act_str, Wt::Utils::HtmlEncodingFlag::EncodeNewLines );

              nom_act_str += " <span style=\"font-size: smaller;\">" + WString::tr("dlt-below-lc").toUTF8() + "</span>";
              cell = table->elementAt( table->rowCount(), 0 );
              cell->addNew<WText>( obs_act_label );
              cell = table->elementAt( table->rowCount() - 1, 1 );
              cell->addNew<WText>( WString::fromUTF8(nom_act_str) );
              addTooltipToRow( WString::tr("dlt-tt-below-lc-activity") );
            }//if( !nom_act_str.empty() )
          }//if( !assertedNoSignal )
        }//if( result.source_counts <= result.decision_threshold )
      }//case DetectionLimitTool::LimitType::Activity:

      case DetectionLimitTool::LimitType::Distance:
        break;
    }//switch( limitType )


    // Add a blank row
    cell = table->elementAt( table->rowCount(), 0 );
    cell->addNew<WText>( "&nbsp;", TextFormat::XHTML );
    if( drf )
    {
      cell = table->elementAt( table->rowCount(), 0 );
      cell->addNew<WText>( WString::tr("dlt-detector-intrinsic-eff") );
      val = SpecUtils::printCompact( intrinsic_eff, 5 );
      cell = table->elementAt( table->rowCount() - 1, 1 );
      cell->addNew<WText>( val );
      addTooltipToRow( WString::tr("dlt-tt-detector-intrinsic-eff") );

      if( !fixed_geom && (distance >= 0.0) )
      {
        cell = table->elementAt( table->rowCount(), 0 );
        cell->addNew<WText>( WString::tr("dlt-solid-angle-fraction") );
        val = SpecUtils::printCompact( geom_eff, 5 );
        cell = table->elementAt( table->rowCount() - 1, 1 );
        cell->addNew<WText>( val );
        addTooltipToRow( WString::tr("dlt-tt-solid-angle-fraction") );
      }//if( !fixed_geom && (distance >= 0.0) )

      // The efficiency actually used - which the two factors above need not multiply to.
      if( !fixed_geom && (distance >= 0.0) )
      {
        cell = table->elementAt( table->rowCount(), 0 );
        cell->addNew<WText>( WString::tr("dlt-detector-eff-used") );
        val = SpecUtils::printCompact( det_eff, 5 );
        cell = table->elementAt( table->rowCount() - 1, 1 );
        cell->addNew<WText>( val );
        addTooltipToRow( WString::tr("dlt-tt-detector-eff-used") );
      }//if( !fixed_geom && (distance >= 0.0) )

      // The efficiency uncertainty the detector response states (plus any geometry-model part).
      if( fixed_geom || (distance >= 0.0) )
      {
        // A distance limit has no distance to evaluate at, so the far-field value - as MdaPeakRow::currieInput
        const bool at_distance = fixed_geom || (limitType != DetectionLimitTool::LimitType::Distance);
        const DrfModifyCalc::UncertSummary drf_uncert
                    = at_distance ? DrfModifyCalc::uncertSummary( *drf, energy, std::max( 0.0, distance ) )
                                  : DrfModifyCalc::uncertSummary( *drf, energy );
        const double used = drf_uncert.usedFrac( false );
        WString uncert_txt;
        if( used <= 0.0 )
          uncert_txt = WString::tr("dlt-det-eff-uncert-none");
        else if( !drf_uncert.statesOwn )
          uncert_txt = WString::tr("dlt-det-eff-uncert-model").arg( SpecUtils::printCompact( 100.0*used, 2 ) );
        else
          uncert_txt = WString::tr("dlt-det-eff-uncert-stated").arg( SpecUtils::printCompact( 100.0*used, 2 ) );

        cell = table->elementAt( table->rowCount(), 0 );
        cell->addNew<WText>( WString::tr("dlt-det-eff-uncert") );
        cell = table->elementAt( table->rowCount() - 1, 1 );
        cell->addNew<WText>( uncert_txt );
        addTooltipToRow( WString::tr("dlt-tt-det-eff-uncert") );
      }
    }//if( drf )

    if( input.additional_uncertainty > 0.0f )
    {
      cell = table->elementAt( table->rowCount(), 0 );
      cell->addNew<WText>( WString::tr("dlt-systematic-uncert-used") );
      val = SpecUtils::printCompact( 100.0*input.additional_uncertainty, 3 ) + "%";
      cell = table->elementAt( table->rowCount() - 1, 1 );
      cell->addNew<WText>( val );
      addTooltipToRow( WString::tr("dlt-tt-systematic-uncert-used") );
    }//if( input.additional_uncertainty > 0.0f )

    if( shield_transmission != 1.0 )
    {
      const double shield_trans = gammas_per_bq_into_4pi / branch_ratio / input.spectrum->live_time();
      cell = table->elementAt( table->rowCount(), 0 );
      cell->addNew<WText>( WString::tr("dlt-shielding-transmission") );
      val = SpecUtils::printCompact( shield_transmission, 5 );
      cell = table->elementAt( table->rowCount() - 1, 1 );
      cell->addNew<WText>( val );
      addTooltipToRow( WString::tr("dlt-tt-shielding-transmission") );
    }//if( branch_ratio != counts_per_bq_into_4pi )

    if( air_atten )
    {
      const double air_trans = gammas_per_bq_into_4pi_with_air / gammas_per_bq_into_4pi;
      cell = table->elementAt( table->rowCount(), 0 );
      cell->addNew<WText>( WString::tr("dlt-air-transmission") );
      val = SpecUtils::printCompact( air_trans, 5 );
      cell = table->elementAt( table->rowCount() - 1, 1 );
      cell->addNew<WText>( val );
      addTooltipToRow( WString::tr("dlt-tt-air-transmission") );
    }//if( air_atten )

    if( branch_ratio > 0.0 )
    {
      cell = table->elementAt( table->rowCount(), 0 );
      cell->addNew<WText>( WString::tr("dlt-nuclide-branching-ratio") );
      val = SpecUtils::printCompact( branch_ratio, 5 );
      cell = table->elementAt( table->rowCount() - 1, 1 );
      cell->addNew<WText>( val );
      addTooltipToRow( WString::tr("dlt-tt-branching-ratio") );
    }//if( branch_ratio > 0.0 )
  }catch( std::exception &e )
  {
    cerr << "Error computing Currie limit information: " << e.what() << endl;
    WText *msg = dialog->contents()->addNew<WText>( WString::tr("dlt-err-computing-currie-info").arg(e.what()) );
    msg->addStyleClass( "content" );
    msg->setInline( false );
  }//try / catch
  
  return dialog;
}//SimpleDialog *createCurrieRoiMoreInfoWindow()


WString DetectionLimitTool::limitResultText(
                    const DetectionLimitCalc::DeconActivityOrDistanceLimitResult &result,
                    const std::function<WString(double)> &format_quantity )
{
  using DetectionLimitCalc::DeconLimitTextKind;

  const string cl_str = DetectionLimitCalc::confidence_level_pct_str( result.confidenceLevel );

  // The statistic at the reported limit; for a two-crossing result the two should agree, and the
  //  English text prints both when they do not.  One number is enough here.
  const auto stat_str = []( const double value ) -> WString {
    char buffer[32] = { '\0' };
    snprintf( buffer, sizeof(buffer), "%.1f", value );
    return WString::fromUTF8( buffer );
  };

  switch( result.limitTextKind )
  {
    case DeconLimitTextKind::CentralIntervalUpperBound:
      // Lower endpoint pinned at zero; must not be worded as a one-sided bound at this CL.
      return WString::tr("dl-limit-central-upper")
                .arg( format_quantity(result.upperLimit) )
                .arg( cl_str )
                .arg( stat_str(result.upperLimitChi2) );

    case DeconLimitTextKind::OneSidedUpper:
      return WString::tr("dl-limit-upper")
                .arg( format_quantity(result.upperLimit) )
                .arg( cl_str )
                .arg( stat_str(result.upperLimitChi2) );

    case DeconLimitTextKind::PredictedSensitivity:
      return WString::tr("dl-limit-predicted")
                .arg( format_quantity(result.upperLimit) )
                .arg( cl_str )
                .arg( WString::fromUTF8(
                        PhysicalUnits::printToBestTimeUnits( result.sampleRealTime, 3 ) ) )
                .arg( stat_str(result.upperLimitChi2) );

    case DeconLimitTextKind::CentralInterval:
      return WString::tr("dl-limit-central")
                .arg( format_quantity(result.lowerLimit) )
                .arg( format_quantity(result.upperLimit) )
                .arg( cl_str )
                .arg( stat_str(result.upperLimitChi2) );

    case DeconLimitTextKind::TwoOneSidedBounds:
      // Two roots of a one-sided threshold, which together cover only about 2*CL-1 centrally.
      return WString::tr("dl-limit-two-one-sided")
                .arg( cl_str )
                .arg( format_quantity(result.lowerLimit) )
                .arg( format_quantity(result.upperLimit) )
                .arg( DetectionLimitCalc::confidence_level_pct_str( 2.0*result.confidenceLevel - 1.0 ) )
                .arg( stat_str(result.upperLimitChi2) );

    case DeconLimitTextKind::DistanceLowerBound:
      return WString::tr("dl-limit-distance-lower")
                .arg( format_quantity(result.lowerLimit) )
                .arg( cl_str )
                .arg( stat_str(result.lowerLimitChi2) );

    case DeconLimitTextKind::None:
      break;
  }//switch( result.limitTextKind )

  // No statement could be made.  `errorMessage` is not localized - it comes from the calculation
  //  layer, which has no message bundles - but it is the only thing that says what went wrong.
  const string why = result.errorMessage.empty() ? result.limitText : result.errorMessage;
  return WString::tr("dl-limit-none").arg( WString::fromUTF8(why) );
}//DetectionLimitTool::limitResultText(...)


WString DetectionLimitTool::bestStatisticText(
                    const DetectionLimitCalc::DeconActivityOrDistanceLimitResult &result,
                    const std::function<WString(double)> &format_quantity )
{
  char stat_buffer[32] = { '\0' };
  snprintf( stat_buffer, sizeof(stat_buffer), "%.1f", result.overallBestChi2 );

  const int numDOF = result.overallBestResults ? result.overallBestResults->num_degree_of_freedom : 0;

  if( result.isDistanceLimit && !result.foundUpperCl )
    return WString::tr("dl-best-stat-flat")
              .arg( WString::fromUTF8(stat_buffer) )
              .arg( numDOF );

  return WString::tr("dl-best-stat")
            .arg( WString::fromUTF8(stat_buffer) )
            .arg( format_quantity(result.overallBestQuantity) )
            .arg( numDOF );
}//DetectionLimitTool::bestStatisticText(...)


WString DetectionLimitTool::statisticTooltip(
                    const DetectionLimitCalc::DeconActivityOrDistanceLimitResult &result )
{
  // `statistic_name` lives on the per-point results, which a failed scan may not have.
  const string name = (result.overallBestResults
                       && !result.overallBestResults->statistic_name.empty())
                        ? result.overallBestResults->statistic_name : string("Cash");

  return WString::tr("dl-stat-is-cash-tt").arg( WString::fromUTF8(name) );
}//DetectionLimitTool::statisticTooltip(...)


Wt::Json::Object DetectionLimitTool::generateChartJson( const DetectionLimitCalc::DeconActivityOrDistanceLimitResult &result, const bool is_dist_limit )
{
  
  const bool useCurie = use_curie_units();
  const vector<pair<double,double>> &chi2s = result.chi2s;

  // A scan that produced no points has nothing to chart, and `front()` on it is undefined.  Return
  //  an empty series rather than nothing, so the chart JS still finds the field it requires.
  if( chi2s.empty() )
  {
    Wt::Json::Object empty;
    empty["data"] = Wt::Json::Array();
    return empty;
  }

  const double avrg_quantity = 0.5*(chi2s.front().first + chi2s.back().first);
  const pair<string,double> &units = is_dist_limit
  ? PhysicalUnits::bestLengthUnitHtml( avrg_quantity )
  : PhysicalUnits::bestActivityUnitHtml( avrg_quantity, useCurie );
  
  double minchi2 = std::numeric_limits<double>::infinity();
  for( size_t i = 0; i < chi2s.size(); ++i )
    minchi2 = std::min( minchi2, chi2s[i].second );
  
  double maxchi2 = -std::numeric_limits<double>::infinity();
  
  // The first/last statistic value may be huge (like when distance approaches 0), so we'll protect
  //  against this.
  // TODO: use `result.foundUpperCl` and `result.foundLowerCl` to see if we need this, and also, perhaps maybe we should be smarter in picking which points to compute the Chi2 for
  //
  // Must clear the threshold the limit was taken at, or the chart omits the very level being
  //  reported.  The 4-sigma and 5-sigma choices use deltas of 16 and 25, well past the 15 this
  //  used to be fixed at.  Matches the sampling range `get_activity_or_distance_limits(...)` uses.
  const double maxYRange = (std::max)( 15.0, result.limitDelta + 5.0 );
  
  
  Wt::Json::Object json;
  Wt::Json::Array chi2_xy;
  for( size_t i = 0; i < chi2s.size(); ++i )
  {
    if( chi2s[i].second > (minchi2 + maxYRange) )
      continue;
    
    maxchi2 = std::max( maxchi2, chi2s[i].second );
    
    Wt::Json::Object datapoint;
    datapoint["x"] = (chi2s[i].first / units.second);
    datapoint["y"] = chi2s[i].second;
    chi2_xy.push_back( std::move(datapoint) );
  }
  
  if( result.foundLowerCl && (result.lowerLimit > 0.0) )
  {
    //display lower limit to user...
  }
  
  json["data"] = chi2_xy;
  
  
  double chi2range = maxchi2 - minchi2;
  if( IsInf(minchi2) || IsInf(maxchi2) ) //JIC
  {
    minchi2 = 0;
    maxchi2 = 100;
    chi2range = 0;
  }
  
  //json["xunits"] = WString::fromUTF8(units.first);
  
  string unit_str = units.first;
  SpecUtils::ireplace_all( unit_str, "&mu;", MU_CHARACTER );
  WString xaxis_prefix = is_dist_limit ? WString::tr("dlt-chart-x-axis-distance") : WString::tr("dlt-chart-x-axis-activity");
  json["xtitle"] = xaxis_prefix.arg(unit_str);
  // Kept as "chi squared" for continuity with the reports and with what users already recognise,
  //  even though the quantity is a Cash statistic; `statisticTooltip()` says so where it is shown.
  json["ytitle"] = WString::tr("dl-chart-y-axis-chi2");
  
  double xstart = (chi2s.front().first/units.second);
  double xend = (chi2s.back().first/units.second);
  //Blah blah blah, coarse labels to be round numbers
  //const double initialrange = xend - xstart;
  
  //json["xrange"] = Wt::Json::Array{ Wt::Json::Array( Wt::Json::Value(xstart), Wt::Json::Value(xend) ) };
  //json["yrange"] = Wt::Json::Array{ Wt::Json::Array( Wt::Json::Value(minchi2 - 0.1*chi2range), Wt::Json::Value(maxchi2 + 0.1*chi2range) ) };

  // The level the limit is actually read off at.  Without it the curve shows the statistic rising
  //  but gives no way to see where the reported number came from, or how sharply it is determined -
  //  a nearly flat crossing and a steep one look identical.  `maxYRange` above is what keeps this
  //  level inside the plotted band.
  //
  //  Only drawn when a crossing was found: on a scan that never crossed, a threshold line with no
  //  intersection reads as "the limit is off the right edge" rather than "there is no limit".
  if( result.foundUpperCl || result.foundLowerCl )
  {
    // Measured from `overallBestChi2`, not from the plotted grid's minimum.  The scan solves the
    //  crossing against the Brent-refined minimum, whose abscissa is generally not one of the
    //  points sampled for display, so `minchi2 >= overallBestChi2`.  Using the grid minimum drew
    //  the line slightly high, and its intersection with the curve then sat at a larger quantity
    //  than the number being reported - which is precisely the discrepancy this line exists to
    //  make visible.
    json["thresholdY"] = (result.overallBestChi2 + result.limitDelta);

    char delta_buffer[32] = { '\0' };
    snprintf( delta_buffer, sizeof(delta_buffer), "%.3f", result.limitDelta );

    const string cl_str = DetectionLimitCalc::confidence_level_pct_str( result.confidenceLevel );

    json["thresholdText"] = WString::tr("dl-chart-threshold-label")
                              .arg( WString::fromUTF8(cl_str) )
                              .arg( WString::fromUTF8(delta_buffer) );
  }//if( a crossing was found )

  // TODO: draw line at upperLimit.
  InterSpec *interspec = InterSpec::instance();
  std::shared_ptr<const ColorTheme> theme = interspec ? interspec->getColorTheme() : nullptr;
  if( theme )
  {
    auto csstxt = []( const Wt::WColor &c, const char * defcolor ) -> WString {
      return WString::fromUTF8( (c.isDefault() ? string(defcolor) : c.cssText()) );
    };
    
    json["lineColor"] = csstxt(theme->foregroundLine, "black");
    //json["axisColor"] = csstxt(theme->spectrumAxisLines, "black");
    json["chartBackgroundColor"] = csstxt(theme->spectrumChartBackground, "rgba(0,0,0,0)");
    //json["textColor"] = csstxt(theme->spectrumChartText, "black");
  }//if( theme )
  
  return json;
};//generateChartJson lambda



void DetectionLimitTool::render( Wt::WFlags<Wt::RenderFlag> flags )
{
  const bool renderFull = flags.test( Wt::RenderFlag::Full );
  //const bool renderUpdate = (flags & Wt::RenderFlag::RenderUpdate);
  
  if( renderFull || m_needsUpdate )
    doCalc();
  
  m_needsUpdate = false;

  // Establish the undo/redo baseline once, after the first render (the tool's state has settled by
  //  now), so construction / initial load don't generate spurious undo steps.  See checkAddUndoRedoStep.
  if( m_stateUri.empty() )
  {
    try
    {
      m_stateUri = encodeStateToUrl();
    }catch( std::exception & )
    {
      // leave empty; will retry on a later render
    }
  }//if( m_stateUri.empty() )

  WContainerWidget::render( flags );
}//render( flags )


void DetectionLimitTool::initChi2Chart()
{
  m_chi2Chart->setJavaScriptMember( "chart", "new MdaChi2Chart(" + m_chi2Chart->jsRef() + ", {});");
  const string jsgraph = m_chi2Chart->jsRef() + ".chart";
  
  m_chi2Chart->setJavaScriptMember( "resizeObserver",
    "new ResizeObserver(entries => {"
      "for (let entry of entries) {"
        "if( entry.target && (entry.target.id === '" + m_chi2Chart->id() + "') && "
             + m_chi2Chart->jsRef() + " && " + jsgraph + " )"
          + jsgraph + ".redraw();"
        "}"
      "});"
  );
  
  m_chi2Chart->callJavaScriptMember( "resizeObserver.observe", m_chi2Chart->jsRef() );
}



void DetectionLimitTool::roiDraggedCallback( double new_roi_lower_energy,
                                            double new_roi_upper_energy,
                                            double new_roi_px,
                                            double original_lower_energy,
                                            const std::string &spectrum_type,
                                            bool is_final_range )
{
  if( !is_final_range )
    return;
  
  if( !m_peakModel )  //Shouldnt ever happen
    return;
  
  shared_ptr<const deque<PeakModel::PeakShrdPtr>> origpeaks = m_peakModel->peaks();
  if( !origpeaks || origpeaks->empty() )
    return;  //shouldnt ever happen
  
  
  for( auto w : m_peaks->children() )
  {
    auto rw = dynamic_cast<MdaPeakRow *>( w );
    assert( rw );
    
    const DetectionLimitTool::MdaPeakRowInput &input = rw->input();
    
    const float this_roi_start = input.roi_start;
    if( fabs(this_roi_start - original_lower_energy) < 0.1 )
    {
      rw->setRoiStart( new_roi_lower_energy );
      rw->setRoiEnd( new_roi_upper_energy );
      
      cout << "Updated ROI of peak at " << rw->input().energy << " keV to go from "
           << new_roi_lower_energy << " to " << new_roi_upper_energy << " keV" << endl;
      return;
    }
  }//for( auto w : m_peaks->children() )
  
  #if( PERFORM_DEVELOPER_CHECKS )
    char msg[512];
    snprintf( msg, sizeof(msg), "Failed to find a ROI that started at %f keV", new_roi_lower_energy );
    log_developer_error( __func__, msg );
  #endif

  cerr << "Failed to find a ROI that started at " << new_roi_lower_energy <<  " keV" << endl;
}//void roiDraggedCallback(...)


void DetectionLimitTool::handleUserAgeChange()
{
  handleNuclideChange( false );
}//void handleUserAgeChange();



void DetectionLimitTool::handleUserNuclideChange()
{
  handleNuclideChange( true );
}//void handleUserNuclideChange()


void DetectionLimitTool::handleNuclideChange( const bool update_to_default_age )
{
  double age = -1.0;
  const string isotxt = m_nuclideEdit->text().toUTF8();
  const SandiaDecay::SandiaDecayDataBase *db = DecayDataBaseServer::database();
  const SandiaDecay::Nuclide *nuc = db->nuclide( isotxt );

  if( !nuc || nuc->isStable() || nuc->decaysToChildren.empty() || nuc->decaysToStableChildren() )
  {
    age = 0.0;
    m_ageEdit->setText( "0y" );
    m_ageEdit->disable();
    
    if( !nuc || nuc->isStable() )
    {
      nuc = nullptr;
      m_ageEdit->setText( "" );
      m_nuclideEdit->setText( "" );
      
      if( nuc )
        passMessage( isotxt + " is stable", WarningWidget::WarningMsgHigh );
    }
  }else if( update_to_default_age )
  {
    m_ageEdit->enable();
    
    string agestr;
    age = PeakDef::defaultDecayTime( nuc, &agestr );
    m_ageEdit->setText( agestr );
  }else
  {
    // We will check that the input age is reasonable, and if not, modify it; this isnt 100%,
    //  but good enough for now.
    m_ageEdit->enable();
    const string agestr = m_ageEdit->text().toUTF8();
    
    try
    {
      age = PhysicalUnitsLocalized::stringToTimeDurationPossibleHalfLife( agestr, nuc->halfLife );
      if( age > 100.0*nuc->halfLife || age < 0.0 )
        throw std::runtime_error( "" );
    }catch(...)
    {
      string def_age_str;
      age = PeakDef::defaultDecayTime( nuc, &def_age_str );
      passMessage( "Changed age to a more reasonable value for " + nuc->symbol
            + " from '" + agestr + "' to '" + def_age_str + "'", WarningWidget::WarningMsgLow );
      
      m_ageEdit->setText( def_age_str );
    }//try / catch
  }//if( !nuc ... ) / else else
  
  const bool newNuclide = (nuc != m_currentNuclide);
  const bool newAge = (age != m_currentAge);
  if( !newNuclide && !newAge )
    return;
  
  m_currentNuclide = nuc;
  m_currentAge = age;
  
  if( newNuclide )
    calcAndSetDefaultMinRelativeIntensity();
  
  handleInputChange();
}//void handleNuclideChange()


void DetectionLimitTool::handleUserMinRelativeIntensityChange()
{
  if( m_minRelIntensity->valueText().empty() )
    calcAndSetDefaultMinRelativeIntensity();
  
  float value = m_minRelIntensity->value();
  if( value < 0 || value >= 1.0 )
  {
    calcAndSetDefaultMinRelativeIntensity();
    value = m_minRelIntensity->value();
  }
  
  handleInputChange();
}//void handleUserMinRelativeIntensityChange()



void DetectionLimitTool::handleUserChangedConfidenceLevel()
{
  handleInputChange();
}


void DetectionLimitTool::handleUserChangedUseAirAttenuate()
{
  handleInputChange();
}


bool DetectionLimitTool::loadCurrentForeground()
{
  const shared_ptr<SpecMeas> primaryMeas
                          = m_interspec->measurment( SpecUtils::SpectrumType::Foreground );
  const shared_ptr<const SpecUtils::Measurement> spec
                          = m_interspec->displayedHistogram( SpecUtils::SpectrumType::Foreground );
  if( !primaryMeas || !spec )
    return false;

  // Make a copy so this tool can't perturb the user's measurement; eventually
  // we may want to fully copy the SpecMeas.
  shared_ptr<SpecUtils::Measurement> ourspec = make_shared<SpecUtils::Measurement>( *spec );
  ourspec->set_detector_name( "Aa1" );
  m_our_meas = make_shared<SpecMeas>();
  m_our_meas->setDetector( primaryMeas->detector() );
  m_our_meas->add_measurement( ourspec, true );
  m_peakModel->setPeakFromSpecMeas( m_our_meas, {ourspec->sample_number()},
                                    SpecUtils::SpectrumType::Foreground );
  m_chart->setData( ourspec, false );
  m_origSpec = ourspec;

  // Refresh Scale-input state to track the new foreground.  Mirror the
  // DetectionLimitSimple behavior: if the field is empty, or the user is not
  // currently scaling, repopulate with the new real time; preserve a typed-in
  // target dwell when the user is actively scaling so they can compare across
  // spectra.
  if( m_planTimeCb && m_planTimeEdit )
  {
    if( ourspec->real_time() > 0.0f )
    {
      m_planTimeCb->setDisabled( false );
      const bool field_empty
                  = SpecUtils::trim_copy( m_planTimeEdit->text().toUTF8() ).empty();
      if( !m_planTimeCb->isChecked() || field_empty )
      {
        m_planTimeEdit->setText( WString::fromUTF8(
            PhysicalUnitsLocalized::printToBestTimeUnits( ourspec->real_time(), 3 ) ) );
      }
    }else
    {
      m_planTimeCb->setChecked( false );
      m_planTimeCb->setDisabled( true );
      m_planTimeEdit->setEnabled( false );
      m_planTimeEdit->setText( "" );
    }
  }

  return true;
}//loadCurrentForeground()


void DetectionLimitTool::handleForegroundChanged( const SpecUtils::SpectrumType type )
{
  if( type != SpecUtils::SpectrumType::Foreground )
    return;

  // If the new foreground is null, leave the prior state in place so the user
  // can keep working with what they had open.
  if( !loadCurrentForeground() )
    return;

  // Rerun the chart's effective-spectrum logic and the calc against the new
  // foreground.  If a planned time is set but no longer parses against the new
  // spectrum, fall back to the unprojected foreground.
  shared_ptr<const SpecUtils::Measurement> eff;
  try { eff = effectiveSpectra().decon; } catch( std::exception & ) {}
  if( !eff )
    eff = m_origSpec;
  if( eff )
    m_chart->setData( eff, false );

  handleInputChange();
}//handleForegroundChanged()


void DetectionLimitTool::handlePlanTimeChanged()
{
  if( !m_planTimeCb )
    return;

  const bool checked = m_planTimeCb->isChecked();
  m_planTimeEdit->setEnabled( checked );

  // Whenever the field is empty (whitespace-only counts), or the checkbox is off,
  // repopulate it with the current foreground's real time so the displayed value
  // is always meaningful and `effectiveSpectrum()` won't see an empty string.
  const bool field_empty
              = SpecUtils::trim_copy( m_planTimeEdit->text().toUTF8() ).empty();
  if( (!checked || field_empty) && m_origSpec && (m_origSpec->real_time() > 0.0f) )
  {
    m_planTimeEdit->setText( WString::fromUTF8(
        PhysicalUnitsLocalized::printToBestTimeUnits( m_origSpec->real_time(), 3 ) ) );
  }

  // Show the spectrum the likelihood will actually see, then recompute.  Under a background
  //  reference that is the UNSCALED spectrum - the projection is carried as an exposure instead.
  shared_ptr<const SpecUtils::Measurement> eff;
  try { eff = effectiveSpectra().decon; } catch( std::exception & ) {}
  if( !eff )
    eff = m_origSpec;
  if( eff )
    m_chart->setData( eff, false );

  handleInputChange();
}//handlePlanTimeChanged()


DetectionLimitCalc::DeconMeasurementModel DetectionLimitTool::currentMeasurementModel() const
{
  if( !m_measurementModel )
    return DetectionLimitCalc::DeconMeasurementModel::CurrentSpectrum;
  return DetectionLimitCalc::measurement_model_from_index( m_measurementModel->currentIndex() );
}


DetectionLimitCalc::DeconLimitType DetectionLimitTool::currentLimitType() const
{
  if( !m_limitType )
    return DetectionLimitCalc::DeconLimitType::OneSidedUpperLimit;
  return DetectionLimitCalc::limit_type_from_index( m_limitType->currentIndex() );
}


double DetectionLimitTool::currentPlanTimeSeconds() const
{
  // Hidden, unchecked, or blank all mean "not asked for"; none of them is an error.
  if( !m_planTimeCb || !m_planTimeEdit || m_planTimeCb->isHidden() || !m_planTimeCb->isChecked() )
    return 0.0;

  const string txt = SpecUtils::trim_copy( m_planTimeEdit->text().toUTF8() );
  if( txt.empty() )
    return 0.0;

  const double t = PhysicalUnitsLocalized::stringToTimeDuration( txt );  //throws on parse error
  if( t <= 0.0 )
    throw runtime_error( WString::tr("dl-err-bad-plan-time").toUTF8() );

  return t;
}//currentPlanTimeSeconds()


DetectionLimitCalc::PlannedMeasurement DetectionLimitTool::effectiveSpectra() const
{
  return DetectionLimitCalc::plan_measurement( m_origSpec, currentPlanTimeSeconds(),
                                               currentMeasurementModel() );
}//effectiveSpectra()


void DetectionLimitTool::updateMeasurementModelAvailability()
{
  // A predicted sensitivity forces `foundLowerCl` false, and a DISTANCE scan reports from its lower
  //  crossing - so distance + background reference is structurally incapable of producing an
  //  answer.  Offering it would only yield a scan-failure message for a question that cannot be
  //  asked.  \sa DetectionLimitCalc::decon_limit_text_kind
  if( !m_measurementModel || !m_measurementModelLabel )
    return;

  const bool dist_limit = (m_distOrActivity && m_distOrActivity->isChecked());

  if( dist_limit
     && (currentMeasurementModel()
         == DetectionLimitCalc::DeconMeasurementModel::BackgroundReference) )
  {
    m_measurementModel->setCurrentIndex(
          DetectionLimitCalc::index_from_measurement_model(
                DetectionLimitCalc::DeconMeasurementModel::CurrentSpectrum ) );
    handleMeasurementModelChanged();
  }

  m_measurementModel->setDisabled( dist_limit );
  m_measurementModelLabel->setDisabled( dist_limit );
}//updateMeasurementModelAvailability()


void DetectionLimitTool::handleMeasurementModelChanged()
{
  const bool backref = (currentMeasurementModel()
                        == DetectionLimitCalc::DeconMeasurementModel::BackgroundReference);

  // See the note on `m_planTimeCb`: this tool shows Currie limits beside the deconvolution scan, so
  //  the planned time is only well posed once the spectrum has been asserted to be a background.
  m_planTimeCb->setHidden( !backref );
  m_planTimeDiv->setHidden( !backref );

  // The rows have to be rebuilt - `counts_per_bq_into_4pi__` and the per-row Currie limits are
  //  computed against whichever measurement is being described.
  handleInputChange();
}//handleMeasurementModelChanged()


void DetectionLimitTool::handleLimitTypeChanged()
{
  const bool central = (currentLimitType() == DetectionLimitCalc::DeconLimitType::CentralInterval);
  m_confidenceLevelLabel->setText( WString::tr( central ? "dl-conf-level-central"
                                                        : "dl-conf-level-one-sided" ) );

  // Only the threshold changes; the row inputs do not depend on the limit type.
  scheduleCalcUpdate();
}//handleLimitTypeChanged()


void DetectionLimitTool::handleUserChangedToComputeActOrDist()
{
  const bool distanceLimit = m_distOrActivity->isChecked();

  updateMeasurementModelAvailability();
  
  m_activityLabel->setHidden( !distanceLimit );
  m_activityForDistanceLimit->setHidden( !distanceLimit );
  
  m_displayActivityLabel->setHidden( distanceLimit );
  m_displayActivity->setHidden( distanceLimit );
  
  m_distanceLabel->setHidden( distanceLimit );
  m_distanceForActivityLimit->setHidden( distanceLimit );
  
  m_displayDistanceLabel->setHidden( !distanceLimit );
  m_displayDistance->setHidden( !distanceLimit );
  
  const bool useCurie = use_curie_units();
  
  // A lamda to set the distance from one WLineEdit, to another, defaulting to "1m" if the
  //  input edit is invalid
  auto updateDistance = []( WLineEdit *fromEdit, WLineEdit *toEdit ){
    string diststr = fromEdit->text().toUTF8();
    
    try
    {
      if( PhysicalUnits::stringToDistance(diststr) <= PhysicalUnits::mm )
        throw std::exception();
    }catch( std::exception & )
    {
      diststr = "1 m";
    }
    
    toEdit->setText( diststr );
  };//updateDistance( from, to );
  
  
  // Similar to updateDistance, but for activity
  auto updateActivity = [useCurie]( WLineEdit *fromEdit, WLineEdit *toEdit ){
    string actstr = fromEdit->text().toUTF8();
    
    try
    {
      if( PhysicalUnits::stringToActivity(actstr) <= PhysicalUnits::bq )
        throw std::exception();
    }catch( std::exception & )
    {
      actstr = useCurie ? "1 uCi" : "37.0 kBq";
    }
    
    toEdit->setText( actstr );
  };//updateActivity( from, to );
  
  
  
  if( distanceLimit )
  {
    // Since we are switching from distance limit, lets start with the activity peaks are
    //  currently displayed for, if available, or 1 uCi otherwise.  Similarly for distance.
    updateActivity( m_displayActivity, m_activityForDistanceLimit );
    updateDistance( m_distanceForActivityLimit, m_displayDistance );
  }else //if( distanceLimit )
  {
    updateActivity( m_activityForDistanceLimit, m_displayActivity );
    updateDistance( m_displayDistance, m_distanceForActivityLimit );
  }// if( distanceLimit ) / else
  
  
  handleInputChange();
}//void handleUserChangedToComputeActOrDist()


void DetectionLimitTool::handleDrfSelected( std::shared_ptr<DetectorPeakResponse> new_drf )
{
  m_drf_cache = new_drf;
  
  // The DetectorDisplay::setDetector(...) function may not have been called yet because of
  //  the order of signal/slot connections - so we'll set that here to make sure we are up
  //  to date.
  m_detectorDisplay->setDetector( new_drf );
  
  handleInputChange();
}//void handleDrfChange()


void DetectionLimitTool::handleFitFwhmRequested()
{
  const bool use_auto_fit_peaks_too = true;
  m_interspec->fwhmFromForegroundWindow( use_auto_fit_peaks_too );
}//void handleFitFwhmRequested()


void DetectionLimitTool::calcAndSetDefaultMinRelativeIntensity()
{
  vector<GammaLineInfo> lines;
  
  try
  {
    lines = gammaLines();
  }catch( std::exception & )
  {
    // The shielding thickness may be blank, or not finished being entered, so then choose the lines as if there is no shielding.
    //  Without a nuclide, leave lines blank so value of 0.0 will be used
    if( m_currentNuclide )
      lines = gammaLines( false );
  }
  
  const size_t max_wanted_lines = 20;
  
  if( lines.size() <= max_wanted_lines )
  {
    m_minRelIntensity->setValue( 0.0f );
    return;
  }
  
  
  const shared_ptr<const DetectorPeakResponse> drf = detector();
  
  if( !drf || !drf->isValid() )
  {
    m_minRelIntensity->setValue( 0.0f );
    return;
  }
  
  double distance = -1.0;
  try
  {
    distance = currentDisplayDistance();
  }catch(...)
  {
  }
  
  const bool fixed_geom = drf->isFixedGeometry();
  const bool air_atten = (!fixed_geom && m_attenuateForAir->isChecked());
  
  if( (distance > 0.0) || fixed_geom )
  {
    for( GammaLineInfo &line : lines )
    {
      if( air_atten )
        line.gammas_into_4pi = line.gammas_4pi_after_air_attenuation;
      line.gammas_into_4pi *= (fixed_geom ? drf->farFieldIntrinsicEfficiency(line.energy)
                                          : drf->efficiency( line.energy, distance ) );
    }//for( GammaLineInfo &line : lines )
  }//if( distance > 0.0 )
  
  // Sort 'lines' so the largest intensities come first
  std::sort( begin(lines), end(lines),
    []( const GammaLineInfo &lhs, const GammaLineInfo &rhs ) -> bool {
    return lhs.gammas_into_4pi > rhs.gammas_into_4pi;
  } );
  
  const double maxLineIntensity = lines.front().gammas_into_4pi;
  const double minWantedIntensity = lines[max_wanted_lines-1].gammas_into_4pi;
  
  // maxLineIntensity should always be valid, but jic
  if( IsInf(maxLineIntensity)
     || IsNan(maxLineIntensity)
     || (maxLineIntensity <= 0.0)
     || IsInf(minWantedIntensity)
     || IsNan(minWantedIntensity) )
  {
    m_minRelIntensity->setValue( 0.0f );
    return;
  }
  
  const double minRelIntensity = minWantedIntensity / maxLineIntensity;
   
  m_minRelIntensity->setValue( static_cast<float>(minRelIntensity) );
}//void calcAndSetDefaultMinRelativeIntensity()


void DetectionLimitTool::updateShownGammaLinesFromMinIntensity()
{
  handleInputChange();
}//void updateShownGammaLinesFromMinIntensity()


vector<DetectionLimitTool::GammaLineInfo> DetectionLimitTool::gammaLines( const bool use_shielding ) const
{
  if( !m_currentNuclide )
    throw runtime_error( "No nuclide specified" );
  
  double distance = 1.0 * PhysicalUnits::m;
  try
  {
    distance = currentDisplayDistance();
  }catch(...)
  {
  }
  
  //const shared_ptr<const DetectorPeakResponse> drf = m_our_meas->detector();
  //if( !drf || !drf->isValid() )
    //throw runtime_error( "DetectionLimitTool::gammaLines(): no DRF" );
  
  double air_distance = distance; //!< will potentially get corrected for shielding thickness
  
  float shielding_an = 0.0f, shielding_ad = 0.0f, shielding_thickness = 0.0f;
  shared_ptr<const Material> shielding_material;
  const bool generic_shielding = (use_shielding && m_shieldingSelect->isGenericMaterial());
  if( generic_shielding )
  {
    if( m_shieldingSelect->isIncompleteGeneric() )
      throw runtime_error( "The atomic number, or areal density, of the shielding is blank" );
    
    shielding_an = m_shieldingSelect->atomicNumber();
    shielding_ad = m_shieldingSelect->arealDensity();
  }else if( use_shielding )
  {
    // Without a material the thickness is not used, and may be blank, or not finished being entered
    shielding_material = m_shieldingSelect->material();
    if( shielding_material )
    {
      shielding_thickness = m_shieldingSelect->thickness();
      air_distance -= shielding_thickness;
    }//if( shielding_material )
  }//if( generic shielding ) / else
  
  
  SandiaDecay::NuclideMixture mixture;
  mixture.addNuclideByActivity( m_currentNuclide, 1.0E-3 * SandiaDecay::curie );
  
  const vector<SandiaDecay::NuclideActivityPair> activities = mixture.activity( m_currentAge );
  const double parent_activity = mixture.activity( m_currentAge, m_currentNuclide );
  
  vector<SandiaDecay::EnergyRatePair> gammas = mixture.gammas( m_currentAge, SandiaDecay::NuclideMixture::HowToOrder::OrderByEnergy, true );
  
  std::function<double(float)> att_coef_fcn, air_atten_fcn;
    
  if( generic_shielding )
  {
    att_coef_fcn = [shielding_an, shielding_ad]( float energy ){
      return GammaInteractionCalc::transmition_coefficient_generic( shielding_an, shielding_ad, energy );
    };
  }else if( shielding_material && shielding_thickness > 0.0 )
  {
    att_coef_fcn = [mat = shielding_material.get(), shielding_thickness]( float energy ){
      return GammaInteractionCalc::transmition_coefficient_material( mat, energy, shielding_thickness );
    };
  }

  if( air_distance > 0.0 )
    air_atten_fcn = [air_distance]( float energy ){
      return GammaInteractionCalc::transmission_coefficient_air( energy, air_distance );
    };
  
  
  vector<GammaLineInfo> lines;
  for( const auto &erp : gammas )
  {
    const double energy = erp.energy;
    const double decay_br = erp.numPerSecond / parent_activity;
    
    //br *= drf->efficiency( static_cast<float>(energy), static_cast<float>(distance) );
    const double shield_transmission = !att_coef_fcn ? 1.0 : exp( -1.0*att_coef_fcn(energy) );
    const double air_transmission = !air_atten_fcn ? 1.0 : exp( -1.0*air_atten_fcn(energy) );
      
    GammaLineInfo info;
    info.energy = energy;
    info.branching_ratio = decay_br;
    info.gammas_into_4pi = decay_br * shield_transmission;
    info.gammas_4pi_after_air_attenuation = decay_br * shield_transmission * air_transmission;
    info.air_transmission = air_transmission;
    info.shield_transmission = shield_transmission;
    
    lines.push_back( std::move(info) );
  }//for( const auto &erp : gammas )
  
  return lines;
}//vector<GammaLineInfo> gammaLines() const


void DetectionLimitTool::handleDisplayBecquerelChanged( const bool becquerel )
{
  handleInputChange();
}//void DetectionLimitTool::handleDisplayBecquerelChanged( const bool )


void DetectionLimitTool::handleInputChange()
{
  // Grab currently displayed values incase its the same nuclide as before, and we are just updating
  //  things.
  for( auto w : m_peaks->children() )
  {
    auto rw = dynamic_cast<MdaPeakRow *>( w );
    assert( rw );
    m_previousRoiValues[rw->input().energy] = rw->input();
  }
  
  // Clear out all the old results - we will replace all the widgets at the moment
  m_peaks->clear();
  m_results->hide();
  m_errorMsg->setText( "&nbsp;" );
  m_errorMsg->hide();
  m_warningMsg->setText( "&nbsp;" );
  m_warningMsg->hide();
  
  // If there is an error below, the chart must not keep showing the peaks and lines of the previous inputs
  m_chart->clearAllReferncePhotoPeakLines();
  if( m_our_meas )
    m_peakModel->removeAllPeaks();
  
  DetectionLimitCalc::PlannedMeasurement eff;
  shared_ptr<const SpecUtils::Measurement> spec;
  try
  {
    eff = effectiveSpectra();
    spec = eff.currie;
  }catch( std::exception &e )
  {
    m_errorMsg->setText( WString::fromUTF8(e.what()) );
    m_errorMsg->show();
    return;
  }

  if( !m_our_meas || !spec )
  {
    m_errorMsg->setText( WString::tr("dlt-err-no-data") );
    m_errorMsg->show();
    return;
  }
  
  
  std::shared_ptr<const DetectorPeakResponse> drf = detector();
  
  if( !drf )
  {
    m_errorMsg->setText( WString::tr("dlt-err-no-drf") );
    m_errorMsg->show();
    return;
  }
  
  if( !drf->hasResolutionInfo() || !drf->isValid() )
  {
    m_errorMsg->setText( WString::tr("dlt-err-no-fwhm") );
    m_errorMsg->show();
    m_fitFwhmBtn->show();
    return;
  }
  m_fitFwhmBtn->hide();

  if( !m_currentNuclide )
  {
    m_errorMsg->setText( WString::tr("dlt-err-no-nuclide") );
    m_errorMsg->show();
    return;
  }
  
  const bool fixed_geom = drf->isFixedGeometry();
  const LimitType type = limitType();
  const bool do_air_atten = (!fixed_geom && m_attenuateForAir->isChecked());
  
  if( fixed_geom )
  {
    if( m_distOrActivity->isChecked() ) //checked means distance limit
    {
      m_distOrActivity->setUnChecked();
      m_distOrActivity->disable();
      handleUserChangedToComputeActOrDist();
      
      //`handleUserChangedToComputeActOrDist()` will call this function
      //  (`DetectionLimitTool::handleInputChange()`), but we wont get here, but we
      //  do have no need to continue on in our current function call.
      return;
    }//
  }else
  {
    m_distOrActivity->enable();
  }//if( m_distOrActivity->isChecked() ) / else
  
  double distance = 0.0, activity = 0.0;
  
  switch( type )
  {
    case LimitType::Distance:
    {
      // Currently using `MdaPeakRow::m_simple_mda` for distance @ 1 meter, is what we are doing
      //  so be careful if we change things.
      distance = 1.0*PhysicalUnits::meter;  //currentDisplayDistance();
      
      try
      {
        const string acttxt = m_activityForDistanceLimit->text().toUTF8();
        activity = PhysicalUnits::stringToActivity(acttxt);
        
        if( activity <= 0.0 )
          throw runtime_error( WString::tr("dlt-err-activity-zero-negative").toUTF8() );
      }catch( std::exception & )
      {
        m_errorMsg->setText( WString::tr("dlt-err-activity-invalid") );
        m_errorMsg->show();
        return;
      }//try / catch
      
      break;
    }//case LimitType::Activity:
      
      
    case LimitType::Activity:
    {
      try
      {
        const string disttxt = m_distanceForActivityLimit->text().toUTF8();
        distance = PhysicalUnits::stringToDistance(disttxt);
        
        if( distance <= 0.0 )
          throw runtime_error( WString::tr("dlt-err-distance-zero-negative").toUTF8() );
      }catch( std::exception & )
      {
        m_errorMsg->setText( WString::tr("dlt-err-distance-invalid") );
        m_errorMsg->show();
        return;
      }//try / catch
      
      break;
    }//case LimitType::Distance:
  }//switch( type )
  
  
  // We should have value min rel intensity value if we're here, but JIC, we'll check
  const float minDisplayIntensity = m_minRelIntensity->value();
  if( IsNan(minDisplayIntensity) || IsInf(minDisplayIntensity)
     || (minDisplayIntensity < 0.0f) || (minDisplayIntensity > 1.0f) )
  {
    m_errorMsg->setText( WString::tr("dlt-err-min-rel-intensity") );
    m_errorMsg->show();
    return;
  }

  
  vector<GammaLineInfo> lines; //{energy, br, gammas_into_4pi, gammas_4pi_after_air_attenuation, air_transmission, shield_transmission}

  try
  {
    // Both of these throw if the shielding thickness is blank, or not finished being entered, or if only one of the atomic number and
    //  areal density is entered
    setRefLinesAndGetLineInfo();
    lines = gammaLines();
  }catch(...)
  {
    m_chart->clearAllReferncePhotoPeakLines();
    m_errorMsg->setText( WString::tr("dlt-err-shielding") );
    m_errorMsg->show();
    return;
  }// try / catch
  
  double maxLineIntensity = 0.0;
  for( const auto &line : lines )
  {
    const double det_eff = fixed_geom ? drf->farFieldIntrinsicEfficiency(line.energy)
                                      : drf->efficiency( line.energy, distance);
    
    // Note that line.gammas_into_4pi and line.gammas_4pi_after_air_attenuation already have
    //  shielding attenuation accounted for.
    const double intensity = det_eff * (do_air_atten ? line.gammas_4pi_after_air_attenuation : line.gammas_into_4pi);
    
    maxLineIntensity = std::max( maxLineIntensity, intensity );
  }//for( const auto &line : lines )
  
  if( maxLineIntensity <= 0.0 || IsInf(maxLineIntensity) || IsNan(maxLineIntensity) )
  {
    m_errorMsg->setText( WString::tr("dlt-err-gamma-yields") );
    m_errorMsg->show();
    return;
  }
  
  const double confLevel = currentConfidenceLevel();
  
  for( const auto &line : lines )
  {
    const double energy = line.energy;
    const double br = line.branching_ratio;
    const double det_eff = fixed_geom ? drf->farFieldIntrinsicEfficiency(energy)
                                      : drf->efficiency( energy, distance);
    const double intensity = det_eff * (do_air_atten ? line.gammas_4pi_after_air_attenuation : line.gammas_into_4pi);
    
    const double relIntensity = intensity / maxLineIntensity;
    
    if( (relIntensity < minDisplayIntensity) || (relIntensity <= 0.0) )
    {
      continue;
    }
    
    const float fwhm = drf->peakResolutionFWHM(energy);
    
    MdaPeakRowInput input;
    input.use_for_likelihood = false;
    input.limit_type = type;
    input.do_air_attenuation = do_air_atten;
    input.measurement = spec;
    input.drf = drf;
    
    input.energy = energy;
    input.branch_ratio = br;
    input.shield_transmission = line.shield_transmission;
    // From the DECON spectrum's live time, not the projected one.  `decon_compute_peaks` multiplies
    //  the trial signal by `sample_exposure/live_time` itself, so a per-Bq yield built from an
    //  already-projected live time would apply the projection twice - silently, and quadratically.
    //  Display code that pairs this with a Currie number uses `exposure_ratio` to line them up.
    input.counts_per_bq_into_4pi__ = line.gammas_into_4pi*eff.decon->live_time();
    input.counts_per_bq_into_4pi_with_air = line.gammas_4pi_after_air_attenuation*eff.decon->live_time();
    input.exposure_ratio = eff.exposure_ratio;
    input.distance = distance;
    input.activity = activity;
    input.roi_start = energy - 1.25*fwhm; // recommended by ISO 11929:2010, could instead use 1.19
    input.roi_end = energy + 1.25*fwhm;
    input.num_side_channels = 4;
    input.confidence_level = confLevel;
    //input.trans_through_air = line.air_transmission;
    //input.trans_through_shielding = line.shield_transmission;
    input.decon_cont_norm_method = DetectionLimitCalc::DeconContinuumNorm::Floating;
    input.decon_continuum_type = PeakContinuum::OffsetType::Linear;
    
    auto oldValPos = m_previousRoiValues.find( energy );
    if( oldValPos == end(m_previousRoiValues) )
    {
      // Older URLs have the energy rounded to six digits, so use the values this line is the closest one to
      oldValPos = std::find_if( begin(m_previousRoiValues), end(m_previousRoiValues),
                    [energy,&lines]( const std::pair<const float,MdaPeakRowInput> &val ) -> bool {
        const double diff = fabs( val.first - energy );
        return (diff < 1.0E-5*energy)
               && std::none_of( begin(lines), end(lines), [&val,diff]( const GammaLineInfo &other ) -> bool {
                 return fabs( val.first - other.energy ) < diff;
               } );
      } );
    }//if( no values for exactly this energy )
    
    if( oldValPos != end(m_previousRoiValues) )
    {
      // We will re-use the old user-selectable quantities from the MdaPeakRow widget, but we do not
      //  want to use re-use the options/values set outside of the MdaPeakRow widget.
      const MdaPeakRowInput &oldval = oldValPos->second;
      
      input.use_for_likelihood = oldval.use_for_likelihood;
      input.roi_start = oldval.roi_start;
      input.roi_end = oldval.roi_end;
      input.num_side_channels = oldval.num_side_channels;
      input.decon_cont_norm_method = oldval.decon_cont_norm_method;
      input.decon_continuum_type = oldval.decon_continuum_type;
      if( input.decon_cont_norm_method == DetectionLimitCalc::DeconContinuumNorm::FixedByEdges )
      {
        assert( input.decon_continuum_type == PeakContinuum::OffsetType::Linear );
        input.decon_continuum_type = PeakContinuum::OffsetType::Linear;
      }
    }//if( we have seen this energy before )
    
    MdaPeakRow *row = m_peaks->addNew<MdaPeakRow>( input, m_currentNuclide );
    
    row->changed().connect( this, &DetectionLimitTool::scheduleCalcUpdate );
  }//for( const auto &line : lines )
  
  m_results->show();

  scheduleCalcUpdate();
}//void handleInputChange()


void DetectionLimitTool::checkAddUndoRedoStep()
{
  // Baseline is established in render() after the first event loop; until then dont track changes
  //  (avoids spurious steps during construction / initial load).
  if( m_stateUri.empty() )
    return;

  string newState;
  try
  {
    newState = encodeStateToUrl();
  }catch( std::exception &e )
  {
    cerr << "DetectionLimitTool::checkAddUndoRedoStep: failed to encode state: " << e.what() << endl;
    return;
  }

  if( newState == m_stateUri )
    return;

  UndoRedoManager *undoRedo = UndoRedoManager::instance();
  if( undoRedo && undoRedo->canAddUndoRedoNow() )
  {
    const string prevState = m_stateUri;

    // Look the tool up fresh on execution (never capture the widget pointer); handleAppUrl restores
    //  the full state and is itself wrapped in BlockUndoRedoInserts, so undo/redo wont nest steps.
    auto restore = []( const string &state ){
      InterSpec *viewer = InterSpec::instance();
      DetectionLimitWindow *win = viewer ? viewer->createDetectionLimitTool() : nullptr;
      DetectionLimitTool *tool = win ? win->tool() : nullptr;
      if( tool )
        tool->handleAppUrl( state );
    };

    auto undo = [restore,prevState](){ restore( prevState ); };
    auto redo = [restore,newState](){ restore( newState ); };
    undoRedo->addUndoRedoStep( std::move(undo), std::move(redo), "Change detection limit input." );
  }//if( undoRedo && canAddUndoRedoNow )

  m_stateUri = newState;
}//void checkAddUndoRedoStep()


double DetectionLimitTool::currentConfidenceLevel()
{
  const auto cl = ConfidenceLevel( m_confidenceLevel->currentIndex() );
  switch( cl )
  {
    case NinetyFivePercent: return 0.95;
    case NinetyNinePercent: return 0.99;
    case OneSigma:          return 0.682689492137086;
    case TwoSigma:          return 0.954499736103642;
    case ThreeSigma:        return 0.997300203936740;
    case FourSigma:         return 0.999936657516334;
    case FiveSigma:         return 0.999999426696856;
    case NumConfidenceLevel: break;
  }//switch( cl )
  
  assert( 0 );
  return 0.95;
}//float DetectionLimitTool::currentConfidenceLevel()


double DetectionLimitTool::currentDisplayDistance() const
{
  string diststr;
  
  switch( limitType() )
  {
    case LimitType::Activity:
      diststr = m_distanceForActivityLimit->text().toUTF8();
      break;
   
    case LimitType::Distance:
      diststr = m_displayDistance->text().toUTF8();
      break;
  }//switch( limitType() )
  
  const double dist = PhysicalUnits::stringToDistance(diststr);
  if( dist <= 0.0 || IsNan(dist) || IsInf(dist) )
    throw runtime_error( "invalid distance" );
  
  return dist;
}//double currentDisplayDistance() const


double DetectionLimitTool::currentDisplayActivity() const
{
  string actstr;
  
  switch( limitType() )
  {
    case LimitType::Activity:
      actstr = m_displayActivity->text().toUTF8();
      break;
   
    case LimitType::Distance:
      actstr = m_activityForDistanceLimit->text().toUTF8();
      break;
  }//switch( limitType() )
  
  const double act = PhysicalUnits::stringToActivity(actstr);
  if( act <= 0.0 || IsNan(act) || IsInf(act) )
    throw runtime_error( "invalid activity" );
  
  return act;
}//double currentDisplayActivity() const


DetectionLimitTool::LimitType DetectionLimitTool::limitType() const
{
  return m_distOrActivity->isChecked() ? LimitType::Distance : LimitType::Activity;
}


void DetectionLimitTool::scheduleCalcUpdate()
{
  m_needsUpdate = true;
  scheduleRender();

  // All user input changes funnel through here: directly for per-ROI MdaPeakRow edits (select a
  //  line, ROI bounds, continuum type / norm), and via handleInputChange for the other inputs.
  //  This runs before the deferred doCalc, so encodeStateToUrl reflects the user inputs - not the
  //  computed limit that doCalc writes back into the display-activity/-distance fields.
  checkAddUndoRedoStep();
}//void scheduleCalcUpdate()


void DetectionLimitTool::handleChartYAxisLogLinChange( const bool logY )
{
  m_chart->setYAxisLog( logY );

  // The chart log/lin toggle isnt part of encodeStateToUrl, so register its own undo/redo step.
  UndoRedoManager *undoRedo = UndoRedoManager::instance();
  if( undoRedo && undoRedo->canAddUndoRedoNow() )
  {
    auto set_log = []( const bool log ){
      InterSpec *viewer = InterSpec::instance();
      DetectionLimitWindow *win = viewer ? viewer->createDetectionLimitTool() : nullptr;
      DetectionLimitTool *tool = win ? win->tool() : nullptr;
      if( tool )
        tool->m_chart->setYAxisLog( log );  // the log/lin checkbox syncs via yAxisLogLinChanged
    };

    auto undo = [set_log,logY](){ set_log( !logY ); };
    auto redo = [set_log,logY](){ set_log( logY ); };
    undoRedo->addUndoRedoStep( std::move(undo), std::move(redo), "Toggle MDA chart log/lin." );
  }//if( undoRedo && canAddUndoRedoNow )
}//void handleChartYAxisLogLinChange( const bool logY )


std::string DetectionLimitTool::encodeStateToUrl() const
{
  // Format mirrors DetectionLimitSimple's encoder: raw (non-url-encoded) text values,
  //  '&' separating fields, '=' separating key from value.  Caller is expected to wrap
  //  with `Wt::Utils::urlEncode` before stuffing into a URI.  Per-row state for each
  //  `MdaPeakRow` is emitted as `ROW<i>=...` with `,`/`:` as inner separators.  The
  //  shielding state is appended last via the `&SHIELD=&` sentinel pattern from
  //  `DoseCalcWidget` so the nested ShieldingSelect URL (which contains its own '&'/'='
  //  separators) round-trips intact.

  string answer = "VER=2";

  if( m_currentNuclide )
  {
    answer += "&NUC=" + m_currentNuclide->symbol;

    const string origAge = m_ageEdit->text().toUTF8();
    if( !origAge.empty() )
    {
      answer += "&AGE=";

      // Make sure the age string is in English so it round-trips on a system with a
      //  different locale.  If the current text already parses against English units,
      //  use it as-is; otherwise emit the parsed value formatted in English.
      try
      {
        PhysicalUnits::stringToTimeDurationPossibleHalfLife( origAge, m_currentNuclide->halfLife );
        answer += origAge;
      }catch( std::exception & )
      {
        int num_sig_fig = 0;
        for( const char &c : origAge )
          num_sig_fig += ((c >= '0') && (c <= '9'));
        num_sig_fig = std::max( 3, num_sig_fig );
        answer += PhysicalUnits::printToBestTimeUnits( m_currentAge, num_sig_fig );
      }
    }//if( !origAge.empty() )
  }//if( m_currentNuclide )

  const LimitType type = limitType();
  answer += "&LIM=";
  answer += (type == LimitType::Distance) ? "DIST" : "ACT";

  if( m_distanceForActivityLimit && !m_distanceForActivityLimit->text().empty() )
    answer += "&DIST=" + m_distanceForActivityLimit->text().toUTF8();

  if( m_activityForDistanceLimit && !m_activityForDistanceLimit->text().empty() )
    answer += "&ACT=" + m_activityForDistanceLimit->text().toUTF8();

  if( m_displayActivity && !m_displayActivity->text().empty() )
    answer += "&DISPACT=" + m_displayActivity->text().toUTF8();

  if( m_displayDistance && !m_displayDistance->text().empty() )
    answer += "&DISPDIST=" + m_displayDistance->text().toUTF8();

  answer += "&CL=";
  switch( ConfidenceLevel( m_confidenceLevel->currentIndex() ) )
  {
    case NinetyFivePercent:    answer += "95"; break;
    case NinetyNinePercent:    answer += "99"; break;
    case OneSigma:             answer += "1";  break;
    case TwoSigma:             answer += "2";  break;
    case ThreeSigma:           answer += "3";  break;
    case FourSigma:            answer += "4";  break;
    case FiveSigma:            answer += "5";  break;
    case NumConfidenceLevel:   assert( 0 );    break;
  }//switch( m_confidenceLevel->currentIndex() )

  if( m_minRelIntensity )
  {
    const float minInt = m_minRelIntensity->value();
    if( !IsNan(minInt) && !IsInf(minInt) && (minInt >= 0.0f) )
      answer += "&MININT=" + SpecUtils::printCompact( minInt, 6 );
  }

  if( m_attenuateForAir )
    answer += string("&AIRATTN=") + (m_attenuateForAir->isChecked() ? "1" : "0");

  // Which measurement the limit describes, and which quantity it reports.  Both default on decode,
  //  so a URI written by an older build still means what it did.
  if( m_measurementModel )
  {
    answer += string("&MODEL=")
              + ((currentMeasurementModel()
                    == DetectionLimitCalc::DeconMeasurementModel::BackgroundReference)
                   ? "BACKREF" : "CUR");
  }

  if( m_limitType )
  {
    answer += string("&LIMTYPE=")
              + ((currentLimitType() == DetectionLimitCalc::DeconLimitType::CentralInterval)
                   ? "CENTRAL" : "UPPER");
  }

  // The planned measurement time - encoded as the absolute target dwell in seconds, so reloading
  //  the URL against a different foreground preserves "the dwell I asked about".  Under a migrated
  //  legacy state this is the exposure of the predicted measurement rather than a rescaling.
  // Hidden means the calculation ignores it, so it must not be persisted either.
  if( m_planTimeCb && m_planTimeCb->isChecked() && !m_planTimeCb->isHidden() && m_planTimeEdit )
  {
    try
    {
      const double t = PhysicalUnitsLocalized::stringToTimeDuration( m_planTimeEdit->text().toUTF8() );
      if( t > 0.0 )
        answer += "&SCALE=" + SpecUtils::printCompact( t / PhysicalUnits::second, 6 ) + "s";
    }catch( std::exception & )
    {
      // Invalid time string - skip; SCALE absent from URL signals "off".
    }
  }//if( scale-to-dwell active )

  // Per-row state.  Emit ROW<i> only when the row deviates from the freshly-computed
  //  defaults (use_for_likelihood=false, num_side_channels=4, decon_cont_norm=Floating,
  //  decon_continuum_type=Linear, ROI = energy +/- 1.25*FWHM).
  size_t row_index = 0;
  for( WWidget *w : m_peaks->children() )
  {
    const MdaPeakRow * const rw = dynamic_cast<const MdaPeakRow *>( w );
    if( !rw )
      continue;

    const MdaPeakRowInput &in = rw->input();

    const bool nondefault_discrete
              = in.use_for_likelihood
             || (in.num_side_channels != 4)
             || (in.decon_cont_norm_method != DetectionLimitCalc::DeconContinuumNorm::Floating)
             || (in.decon_continuum_type != PeakContinuum::OffsetType::Linear);

    bool roi_modified = false;
    if( in.drf && in.drf->hasResolutionInfo() )
    {
      const float fwhm = in.drf->peakResolutionFWHM( in.energy );
      if( fwhm > 0.0f )
      {
        const float def_lo = static_cast<float>( in.energy - 1.25*fwhm );
        const float def_hi = static_cast<float>( in.energy + 1.25*fwhm );
        const float tol = std::max( 0.1f*fwhm, 0.1f );
        roi_modified = (std::fabs(in.roi_start - def_lo) > tol)
                    || (std::fabs(in.roi_end   - def_hi) > tol);
      }
    }//if( drf has resolution info )

    if( !nondefault_discrete && !roi_modified )
      continue;

    answer += "&ROW" + std::to_string(row_index++) + "=";
    answer += "E:"  + SpecUtils::printCompact( in.energy, 9 );  // 9 digits, to get back the same float
    answer += ",U:" + string( in.use_for_likelihood ? "1" : "0" );
    answer += ",L:" + SpecUtils::printCompact( in.roi_start, 6 );
    answer += ",H:" + SpecUtils::printCompact( in.roi_end, 6 );
    answer += ",N:" + std::to_string( in.num_side_channels );

    // Decoding migrates the deprecated value before any row is built, so it can never reach here.
    answer += ",CN:" + DetectionLimitCalc::continuum_norm_token( in.decon_cont_norm_method );

    answer += ",CT:";
    switch( in.decon_continuum_type )
    {
      case PeakContinuum::OffsetType::Linear:    answer += "LIN";  break;
      case PeakContinuum::OffsetType::Quadratic: answer += "QUAD"; break;
      default:
        // MdaPeakRow's UI only exposes Linear/Quadratic; if a future code path stores
        // a different type in m_input.decon_continuum_type, surface it loudly so the
        // missing case gets added rather than silently round-tripping as Linear.
        assert( 0 );
        answer += "LIN";
        break;
    }//switch( in.decon_continuum_type )
  }//for( child of m_peaks )

  // Shielding goes last (sentinel pattern from DoseCalcWidget); skip if no shielding.
  if( m_shieldingSelect && !m_shieldingSelect->isNoShielding() )
    answer += "&SHIELD=&" + m_shieldingSelect->encodeStateToUrl();

  return answer;
}//std::string DetectionLimitTool::encodeStateToUrl() const


void DetectionLimitTool::handleAppUrl( std::string query_str )
{
  // Forgiving parser: required fields throw, but missing/invalid optional fields just
  //  log to cerr and fall back to defaults.  Mirrors DetectionLimitSimple::handleAppUrl.

  UndoRedoManager::BlockUndoRedoInserts undo_blocker;

  // Pull off the trailing "&SHIELD=&<raw shielding URL>" before tokenizing the query.
  //  See DoseCalcWidget::handleAppUrl for the precedent of this sentinel pattern.
  string shielding_uri;
  const string shield_marker = "&SHIELD=&";
  const size_t shieldpos = query_str.find( shield_marker );
  if( shieldpos != string::npos )
  {
    shielding_uri = query_str.substr( shieldpos + shield_marker.size() );
    query_str.resize( shieldpos );
  }

  const map<string,string> values = AppUtils::query_str_key_values( query_str );

  auto qpos = values.find( "VER" );
  const string ver = ((qpos != end(values)) && !qpos->second.empty()) ? qpos->second : "1";
  // Accept the major version only, so a later "2.1" that adds an optional token is still readable
  //  by this build.  An unknown major means tokens whose meaning cannot be guessed.
  // Major version only, so a later "2.1" adding an optional token stays readable - but "10"/"27"
  //  are different majors, not v1/v2, so match the separator too.
  const bool known_ver = (ver == "1") || (ver == "2")
                         || SpecUtils::istarts_with(ver, "1.")
                         || SpecUtils::istarts_with(ver, "2.");
  if( !known_ver )
    throw runtime_error( "DetectionLimitTool::handleAppUrl: invalid URI version '" + ver + "'" );

  // Collected while decoding, shown once at the end - never applied silently.
  bool migrated_deprecated_norm = false;
  string shielding_error;

  // Tool-level settings; a migrated row token can move the model, so it is decoded before the rows.
  DetectionLimitCalc::DeconMeasurementModel decoded_model
        = DetectionLimitCalc::DeconMeasurementModel::CurrentSpectrum;
  DetectionLimitCalc::DeconLimitType decoded_limit_type
        = DetectionLimitCalc::DeconLimitType::OneSidedUpperLimit;

  qpos = values.find( "MODEL" );
  if( qpos != end(values) )
  {
    if( SpecUtils::iequals_ascii(qpos->second, "CUR") )
      decoded_model = DetectionLimitCalc::DeconMeasurementModel::CurrentSpectrum;
    else if( SpecUtils::iequals_ascii(qpos->second, "BACKREF") )
      decoded_model = DetectionLimitCalc::DeconMeasurementModel::BackgroundReference;
    else
      cerr << "DetectionLimitTool::handleAppUrl: unrecognized 'MODEL' value '" << qpos->second << "'" << endl;
  }

  qpos = values.find( "LIMTYPE" );
  if( qpos != end(values) )
  {
    if( SpecUtils::iequals_ascii(qpos->second, "UPPER") )
      decoded_limit_type = DetectionLimitCalc::DeconLimitType::OneSidedUpperLimit;
    else if( SpecUtils::iequals_ascii(qpos->second, "CENTRAL") )
      decoded_limit_type = DetectionLimitCalc::DeconLimitType::CentralInterval;
    else
      cerr << "DetectionLimitTool::handleAppUrl: unrecognized 'LIMTYPE' value '" << qpos->second << "'" << endl;
  }

  // --- Apply scalar widget values (no signal handlers fire from programmatic setText/setChecked/etc).
  qpos = values.find( "LIM" );
  if( qpos != end(values) && m_distOrActivity )
  {
    if( SpecUtils::iequals_ascii(qpos->second, "DIST") )
      m_distOrActivity->setChecked();
    else if( SpecUtils::iequals_ascii(qpos->second, "ACT") )
      m_distOrActivity->setUnChecked();
    else
      cerr << "DetectionLimitTool::handleAppUrl: invalid 'LIM' value '" << qpos->second << "'" << endl;
  }

  qpos = values.find( "DIST" );
  if( qpos != end(values) && m_distanceForActivityLimit )
    m_distanceForActivityLimit->setText( WString::fromUTF8(qpos->second) );

  qpos = values.find( "ACT" );
  if( qpos != end(values) && m_activityForDistanceLimit )
    m_activityForDistanceLimit->setText( WString::fromUTF8(qpos->second) );

  qpos = values.find( "DISPACT" );
  if( qpos != end(values) && m_displayActivity )
    m_displayActivity->setText( WString::fromUTF8(qpos->second) );

  qpos = values.find( "DISPDIST" );
  if( qpos != end(values) && m_displayDistance )
    m_displayDistance->setText( WString::fromUTF8(qpos->second) );

  qpos = values.find( "CL" );
  if( qpos != end(values) && m_confidenceLevel )
  {
    int cl = -1;
    if( qpos->second == "95" )      cl = NinetyFivePercent;
    else if( qpos->second == "99" ) cl = NinetyNinePercent;
    else if( qpos->second == "1" )  cl = OneSigma;
    else if( qpos->second == "2" )  cl = TwoSigma;
    else if( qpos->second == "3" )  cl = ThreeSigma;
    else if( qpos->second == "4" )  cl = FourSigma;
    else if( qpos->second == "5" )  cl = FiveSigma;

    if( cl >= 0 )
      m_confidenceLevel->setCurrentIndex( cl );
    else
      cerr << "DetectionLimitTool::handleAppUrl: invalid 'CL' value '" << qpos->second << "'" << endl;
  }

  qpos = values.find( "AIRATTN" );
  if( qpos != end(values) && m_attenuateForAir )
  {
    const bool on = (qpos->second == "1") || SpecUtils::iequals_ascii(qpos->second, "YES")
                                          || SpecUtils::iequals_ascii(qpos->second, "TRUE");
    m_attenuateForAir->setChecked( on );
  }

  // --- Shielding.  Apply now so subsequent rebuilds see the right shielding state.
  if( m_shieldingSelect )
  {
    if( shielding_uri.empty() )
    {
      m_shieldingSelect->setToNoShielding();
    }else
    {
      try
      {
        m_shieldingSelect->handleAppUrl( shielding_uri );
      }catch( std::exception &e )
      {
        shielding_error = e.what();
        m_shieldingSelect->setToNoShielding();
      }
    }
  }//if( m_shieldingSelect )

  // --- Scale-to-dwell.  Encoded as an absolute target dwell (e.g. "60s", "5 min").
  qpos = values.find( "SCALE" );
  bool scale_set_ok = false;
  if( qpos != end(values) && m_planTimeCb && m_planTimeEdit )
  {
    try
    {
      const double t = PhysicalUnits::stringToTimeDuration( qpos->second );
      if( t > 0.0 )
      {
        m_planTimeCb->setChecked( true );
        m_planTimeEdit->setEnabled( true );
        m_planTimeEdit->setText( WString::fromUTF8(
            PhysicalUnitsLocalized::printToBestTimeUnits( t, 4 ) ) );
        scale_set_ok = true;
      }
    }catch( std::exception & ){ }

    if( !scale_set_ok )
      cerr << "DetectionLimitTool::handleAppUrl: invalid 'SCALE' value '" << qpos->second << "'" << endl;
  }
  if( !scale_set_ok && m_planTimeCb && m_planTimeEdit )
  {
    m_planTimeCb->setChecked( false );
    m_planTimeEdit->setEnabled( false );
    if( m_origSpec && (m_origSpec->real_time() > 0.0f) )
      m_planTimeEdit->setText( WString::fromUTF8(
          PhysicalUnitsLocalized::printToBestTimeUnits( m_origSpec->real_time(), 3 ) ) );
  }

  // --- Per-row state.  Pre-populate `m_previousRoiValues` from any ROW<i> entries so the
  //  upcoming row rebuild (triggered by `handleNuclideChange`) picks them up automatically.
  //  Clearing `m_peaks` first prevents `handleInputChange`'s save-loop from overwriting our
  //  pre-populated entries with the (about-to-be-discarded) prior rows' state.
  //  Rows at their defaults have no entry, so values from before must not be left for them.
  m_previousRoiValues.clear();
  for( const auto &kv : values )
  {
    if( !SpecUtils::istarts_with(kv.first, "ROW") )
      continue;

    MdaPeakRowInput row_input;
    row_input.use_for_likelihood = false;
    row_input.num_side_channels = 4;
    row_input.decon_cont_norm_method = DetectionLimitCalc::DeconContinuumNorm::Floating;
    row_input.decon_continuum_type = PeakContinuum::OffsetType::Linear;
    row_input.energy = -1.0f;
    row_input.roi_start = 0.0f;
    row_input.roi_end = 0.0f;

    vector<string> fields;
    SpecUtils::split( fields, kv.second, "," );
    for( string field : fields )
    {
      SpecUtils::trim( field );
      const size_t colon = field.find( ':' );
      if( (colon == string::npos) || (colon == 0) )
        continue;
      string sub_key = field.substr( 0, colon );
      SpecUtils::to_upper_ascii( sub_key );
      const string sub_val = field.substr( colon + 1 );

      try
      {
        if( sub_key == "E" )
          row_input.energy = std::stof( sub_val );
        else if( sub_key == "U" )
          row_input.use_for_likelihood = (sub_val == "1");
        else if( sub_key == "L" )
          row_input.roi_start = std::stof( sub_val );
        else if( sub_key == "H" )
          row_input.roi_end = std::stof( sub_val );
        else if( sub_key == "N" )
          row_input.num_side_channels = static_cast<size_t>( std::max(0, std::stoi(sub_val)) );
        else if( sub_key == "CN" )
        {
          // Migration happens HERE, before any MdaPeakRow is constructed: the row asserts its combo
          //  index matches its stored treatment, and the deprecated value has no combo index.
          DetectionLimitCalc::DeconContinuumNorm norm = row_input.decon_cont_norm_method;
          DetectionLimitCalc::DeconMeasurementModel model = decoded_model;
          bool migrated = false;
          if( DetectionLimitCalc::decode_continuum_norm_token( sub_val, norm, model, migrated ) )
          {
            row_input.decon_cont_norm_method = norm;
            if( migrated )
            {
              // A retired option was reinterpreted; the model is a tool-level setting, so the
              //  migration has to move it too, and the user has to be told.
              decoded_model = model;
              migrated_deprecated_norm = true;
            }
          }else
          {
            cerr << "DetectionLimitTool::handleAppUrl: unrecognized 'CN' value '" << sub_val
                 << "'; keeping " << static_cast<int>(row_input.decon_cont_norm_method) << endl;
          }
        }else if( sub_key == "CT" )
        {
          if( SpecUtils::iequals_ascii(sub_val, "LIN") )
            row_input.decon_continuum_type = PeakContinuum::OffsetType::Linear;
          else if( SpecUtils::iequals_ascii(sub_val, "QUAD") )
            row_input.decon_continuum_type = PeakContinuum::OffsetType::Quadratic;
        }
      }catch( std::exception &e )
      {
        cerr << "DetectionLimitTool::handleAppUrl: invalid ROW field '" << field
             << "': " << e.what() << endl;
      }
    }//for( field of comma-separated ROW value )

    if( row_input.energy > 0.0f )
      m_previousRoiValues[row_input.energy] = row_input;
  }//for( ROW<i> entries )

  if( m_peaks )
    m_peaks->clear();

  // --- Nuclide + age last, since handleNuclideChange triggers handleInputChange which
  //  rebuilds rows from `m_previousRoiValues` (now containing our URL data).  Note: a
  //  new-nuclide change resets m_minRelIntensity to a tool-computed default, so we apply
  //  any URL MININT after this step.
  qpos = values.find( "NUC" );
  const string nuc_text = (qpos != end(values)) ? qpos->second : string();
  if( m_nuclideEdit )
    m_nuclideEdit->setText( WString::fromUTF8(nuc_text) );

  qpos = values.find( "AGE" );
  if( qpos != end(values) && m_ageEdit )
    m_ageEdit->setText( WString::fromUTF8(qpos->second) );

  // Parse nuclide text -> set m_currentNuclide/m_currentAge.  This may trigger
  //  handleInputChange internally (rebuilding rows from m_previousRoiValues), but if
  //  the nuclide+age are unchanged it early-returns - so we always follow up with an
  //  explicit handleInputChange to guarantee the cleared m_peaks gets repopulated.
  handleNuclideChange( false );

  // --- MININT applied after nuclide change so it isn't overwritten by the auto-default
  //  computed in handleNuclideChange's calcAndSetDefaultMinRelativeIntensity().
  qpos = values.find( "MININT" );
  if( qpos != end(values) && m_minRelIntensity )
  {
    try
    {
      const float v = std::stof( qpos->second );
      if( !IsNan(v) && !IsInf(v) && (v >= 0.0f) && (v < 1.0f) )
        m_minRelIntensity->setValue( v );
    }catch( std::exception &e )
    {
      cerr << "DetectionLimitTool::handleAppUrl: invalid MININT '" << qpos->second
           << "': " << e.what() << endl;
    }
  }

  // Tool-level statistical settings, applied after the rows so a migrated row token has already
  //  had its say about the measurement model.
  if( m_measurementModel )
    m_measurementModel->setCurrentIndex( DetectionLimitCalc::index_from_measurement_model( decoded_model ) );
  if( m_limitType )
    m_limitType->setCurrentIndex( DetectionLimitCalc::index_from_limit_type( decoded_limit_type ) );

  // These only set widget state, so drive the handlers to get the dependent visibility and labels.
  handleMeasurementModelChanged();
  handleLimitTypeChanged();

  // A saved state can name a combination the UI will not let a user build - `LIM=DIST` with
  //  `MODEL=BACKREF` - so the same guard the activity/distance toggle applies has to run here too.
  //  Without it a restored state lands directly in the structurally-impossible case, and the
  //  combo is left enabled so the user can walk back into it.
  updateMeasurementModelAvailability();

  // Final rebuild: guarantees rows reflect URL state regardless of which path the
  //  upstream handlers took.
  handleInputChange();

  // A retired option was reinterpreted.  Loading it as something else without saying so would
  //  change what a saved number means without telling anyone, so this is never silent.
  if( migrated_deprecated_norm )
    passMessage( WString::tr("dl-migrate-nosig-notice"), WarningWidget::WarningMsgMedium );

  if( !shielding_error.empty() )
    passMessage( WString::tr("dlt-err-state-shielding").arg( Wt::Utils::htmlEncode(shielding_error) ),
                 WarningWidget::WarningMsgHigh );
}//void DetectionLimitTool::handleAppUrl( std::string query_str )


void DetectionLimitTool::cancelBandCalculation()
{
  // Bumping the number is what makes an in-flight result stale; the flag lets the worker give up
  //  early rather than finish work nobody will look at.
  m_bandCalcNumber += 1;

  if( m_bandCancel )
    m_bandCancel->store( true );
  m_bandCancel = nullptr;

  if( m_bandTxt )
  {
    m_bandTxt->setText( "&nbsp;" );
    m_bandTxt->hide();
  }

}//void DetectionLimitTool::cancelBandCalculation()


void DetectionLimitTool::startBandCalculation()
{
  if( !m_bandInput.valid || !m_bandInput.input )
    return;

  // Supersede anything already running, then take this run's identity.
  cancelBandCalculation();

  const size_t calc_number = m_bandCalcNumber;
  auto cancel_calc = make_shared<std::atomic_bool>( false );
  m_bandCancel = cancel_calc;

  // Set after the last early return below, so a bail-out cannot strand the placeholder on screen.

  // Everything the worker needs, by value: it runs off the GUI thread and must not read a widget
  //  or a member, either of which the user could change while it works.
  const BandCalcInput job = m_bandInput;

  // Hundreds of profile scans, each of which is milliseconds; enough realisations that the
  //  percentiles are stable, and the deterministic seed means the same inputs give the same band.
  const size_t num_trials = 128;

  // Sized over *realisations* - that is what `decon_projected_limit` parallelizes over; all regions
  //  of interest are handled inside a single scan, so the region count is not the relevant bound.
  //  The pool it creates is private, so these threads do not come out of the Wt io service.
  const unsigned hardware_threads = std::thread::hardware_concurrency();
  const size_t num_threads = (std::min)( num_trials,
                                static_cast<size_t>( (std::max)( 4u, hardware_threads ) ) );

  auto result = make_shared<DetectionLimitCalc::ProjectedLimit>();
  auto error_msg = make_shared<string>();

  WApplication * const app = WApplication::instance();
  assert( app );
  if( !app )
    return;
  const string sessionId = app->sessionId();

  m_bandTxt->setText( WString::tr("dlt-estimating-spread") );
  m_bandTxt->show();

  // Wt4 removed WApplication::bind().  Its replacement, `bindSafe`, is a captured
  //  Wt::Core::observing_ptr, and `worker` below is copied to - and destroyed on - an ioService
  //  thread; copying/destroying an observing_ptr off the session thread mutates the target's
  //  unsynchronized observer list.  So only an inert widget id crosses the thread
  //  boundary, and it is resolved back to the widget inside the session-thread continuation,
  //  which yields nullptr if the tool was closed while the calculation ran.
  const string widget_id = id();

  auto worker = [=](){
    try
    {
      const DetectionLimitCalc::ProjectedLimit answer
          = DetectionLimitCalc::decon_projected_limit( job.input, job.wantedCl,
                                job.planned_real_time, job.max_search_quantity, job.useCurie,
                                job.limit_type,
                                DetectionLimitCalc::ProjectedLimitScoring::JointWithReference,
                                num_trials, num_threads, cancel_calc );

      if( cancel_calc->load() )
        return;

      WServer::instance()->post( sessionId, [=](){
        WApplication * const inner_app = WApplication::instance();
        if( !inner_app )
        {
          cerr << "Failed to get WApplication::instance() for DetectionLimitTool band worker" << endl;
          assert( 0 );
          return;
        }

        DetectionLimitTool * const tool
              = dynamic_cast<DetectionLimitTool *>( inner_app->domRoot()->findById( widget_id ) );
        if( !tool )
          return;  //tool was closed while the calculation ran

        *result = answer;
        tool->updateBandFromCalc( result, cancel_calc, calc_number );
        inner_app->triggerUpdate();
      } );
    }catch( std::exception &e )
    {
      const string msg = e.what();

      WServer::instance()->post( sessionId, [=](){
        WApplication * const inner_app = WApplication::instance();
        if( !inner_app )
        {
          cerr << "Failed to get WApplication::instance() for DetectionLimitTool band worker" << endl;
          assert( 0 );
          return;
        }

        DetectionLimitTool * const tool
              = dynamic_cast<DetectionLimitTool *>( inner_app->domRoot()->findById( widget_id ) );
        if( !tool )
          return;  //tool was closed while the calculation ran

        *error_msg = msg;
        tool->handleBandCalcError( error_msg, cancel_calc );
        inner_app->triggerUpdate();
      } );
    }//try / catch
  };//auto worker

  boost::asio::post( WServer::instance()->ioService(), worker );
}//void DetectionLimitTool::startBandCalculation()


void DetectionLimitTool::updateBandFromCalc( shared_ptr<DetectionLimitCalc::ProjectedLimit> result,
                                             shared_ptr<std::atomic_bool> cancel_flag,
                                             const size_t calc_number )
{
  // Writing widgets from a computation can trip signal handlers that would otherwise record undo
  //  steps the user never took.
  UndoRedoManager::BlockUndoRedoInserts undo_blocker;

  // Three ways a result can be stale, and all three are cheap to check: a newer run replaced the
  //  flag, this run was cancelled, or the number moved on.
  if( !result || (cancel_flag != m_bandCancel) )
    return;
  if( cancel_flag && cancel_flag->load() )
    return;
  if( calc_number != m_bandCalcNumber )
    return;

  m_bandCancel = nullptr;

  // As a multiple of the quoted limit: counts and activity differ by a constant factor, so the
  //  fraction is the same number in either, and it anchors the band on the figure on screen.
  string low_multiple, high_multiple;
  if( !DetectionLimitCalc::projected_band_endpoints( *result, low_multiple, high_multiple ) )
  {
    if( result->valid && (result->median > 0.0) )
    {
      // A band too tight to print at two decimals.  A limit that firm needs no caveat, so the line
      //  goes away entirely rather than sitting there empty.
      m_bandTxt->setText( "&nbsp;" );
      m_bandTxt->hide();
    }else
    {
      m_bandTxt->setText( WString::tr("dlt-spread-unavailable") );
      m_bandTxt->show();
    }

    return;
  }

  m_bandTxt->setText( WString::tr("dlt-spread-band")
                        .arg( low_multiple )
                        .arg( high_multiple ) );
  m_bandTxt->show();
}//void DetectionLimitTool::updateBandFromCalc(...)


void DetectionLimitTool::handleBandCalcError( shared_ptr<string> message,
                                              shared_ptr<std::atomic_bool> cancel_flag )
{
  UndoRedoManager::BlockUndoRedoInserts undo_blocker;

  if( cancel_flag != m_bandCancel )
    return;

  m_bandCancel = nullptr;

  cerr << "DetectionLimitTool band calculation failed: " << (message ? *message : string("?")) << endl;

  m_bandTxt->setText( WString::tr("dlt-spread-unavailable") );
  m_bandTxt->show();
}//void DetectionLimitTool::handleBandCalcError(...)


void DetectionLimitTool::doCalc()
{
  // Every exit from here must leave the band consistent with what is displayed - including the
  //  early returns below, which used to skip this and leave a superseded run working.
  cancelBandCalculation();
  m_bandInput = BandCalcInput{};

  try
  {
    const bool useCurie = use_curie_units();
  
    const bool is_dist_limit = (limitType() == DetectionLimitTool::LimitType::Distance);
  
    // If we are computing activity, then this next variable will be distance.
    // If we are computing distance, then it will be activity
    const double other_quantity = is_dist_limit ? currentDisplayActivity() : currentDisplayDistance();
    
    // We may be searching for either activity, or distance.  We'll shoehorn searching for either
    //  of these into this same function
    double min_search_quantity = std::numeric_limits<double>::infinity(), max_search_quantity = 0.0;
  
    int nused = 0;
    DetectorPeakResponse::EffGeometryType det_geom = DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic;
    
    for( auto w : m_peaks->children() )
    {
      auto rw = dynamic_cast<MdaPeakRow *>( w );
      assert( rw );
      if( !rw->input().use_for_likelihood )
        continue;
    
      const MdaPeakRowInput &input = rw->input();
      const bool fixed_geom = input.drf->isFixedGeometry();
      const bool air_atten = (!fixed_geom && input.do_air_attenuation);
      det_geom = input.drf->geometryType(); //assumes all peaks have same DRF - which they should
      
      const double row_limit = std::max( 0.0, (is_dist_limit ? rw->simple_max_det_dist() : rw->simple_mda()) );
    
      ++nused;
    
      if( (row_limit > 0.0) && !IsInf(row_limit) && !IsNan(row_limit)  )
      {
        min_search_quantity = std::min( min_search_quantity, row_limit );
        max_search_quantity = std::max( max_search_quantity, row_limit );
        
        if( rw->simple_excess_counts() > 0.0 )
        {
          // `row_limit` is the upper limit, but we'll compute nominal value, to help increase range
          if( is_dist_limit )
          {
            // Ignore air attenuation for the moment; this is valid for finding the
            //  upper distance, and currently below we are setting the min distance
            //  to `min_allowed_quantity`, so it wont have any effect on that
            assert( !fixed_geom );
            const double def_dist = 1.0*PhysicalUnits::meter;
            const double det_eff_1m = fixed_geom ? input.drf->farFieldIntrinsicEfficiency(input.energy)
            : input.drf->efficiency(input.energy, def_dist);
            // Reference-exposure yield vs a projected Currie count; line them up.
            //  \sa MdaPeakRowInput::exposure_ratio
            const double counts_4pi = input.counts_per_bq_into_4pi__ * input.exposure_ratio;
            
            const double activity = other_quantity;
            
            const double nominal_dist = sqrt(counts_4pi * det_eff_1m * activity * def_dist * def_dist / rw->simple_excess_counts());
            
            min_search_quantity = std::min( min_search_quantity, nominal_dist );
            max_search_quantity = std::max( max_search_quantity, nominal_dist );
          }else
          {
            const double det_eff = fixed_geom ? input.drf->farFieldIntrinsicEfficiency(input.energy)
            : input.drf->efficiency(input.energy, input.distance);
            const double counts_4pi = (air_atten ? input.counts_per_bq_into_4pi_with_air
                                       : input.counts_per_bq_into_4pi__);
            // Reference-exposure yield vs a projected excess-counts number; line them up.
            //  \sa MdaPeakRowInput::exposure_ratio
            const double gammas_per_bq = det_eff * counts_4pi * input.exposure_ratio;
            
            const double nominalActivity = rw->simple_excess_counts() / gammas_per_bq;
            min_search_quantity = std::min( min_search_quantity, nominalActivity );
            max_search_quantity = std::max( max_search_quantity, nominalActivity );
          }//if( is_dist_limit ) / else
        }
      }
    }//for( auto w : m_peaks->children() )
    
    if( !nused )
    {
      m_results->hide();
      if( m_errorMsg->isHidden() || m_errorMsg->text().empty() )
      {
        m_errorMsg->setText( WString::tr("dlt-err-no-peaks-selected") );
        m_errorMsg->show();
      }
      m_peakModel->removeAllPeaks();
      
      return;
    }//if( !nused )
    
    const bool shielding_has_thick = (!m_shieldingSelect->isGenericMaterial() && m_shieldingSelect->material());
    const double shield_thickness = (shielding_has_thick ? m_shieldingSelect->thickness() : 0.0);
    
    // A one week measurement, with a fully efficient detector, would be 0.6 counts
    //  for a uBq - a limit low enough its not likely to ever be encountered
    //const double min_allowed_quantity = 1.0E-6*PhysicalUnits::bq;
    const double min_allowed_quantity = is_dist_limit
                              ? (shielding_has_thick ? shield_thickness : 0.1*PhysicalUnits::mm)
                              : 0.0;
    
    if( min_search_quantity < min_allowed_quantity )
      min_search_quantity = min_allowed_quantity;
    
    if( IsInf(min_search_quantity) || (max_search_quantity == 0.0) )
    {
      min_search_quantity = min_allowed_quantity;
      //10 km or 1 kCi seem like reasonable large limits, but I'm sure at some point they wont be...
      max_search_quantity = is_dist_limit ? 10000.0*PhysicalUnits::meter : 1000.0*PhysicalUnits::curie;
    }else
    {
      // I *think* if we are here, there is a nominal activity
      //min_search_quantity *= 0.01;
      
      // It looks like multiplying `min_search_quantity` by something like 0.01 doesnt work super
      //  well since we are computing from very basic gross counts, but we want to find the limits
      //  using the peak-shape, which can vary wildly, say if we are right next to another peak,
      //  so for the time being, we'll just always start from `min_allowed_quantity`.
      min_search_quantity = min_allowed_quantity;
      max_search_quantity *= 100.0;
    }
    
    m_errorMsg->hide();
    m_warningMsg->hide();

    // The deconvolution limit does not (yet) account for the detector efficiency uncertainty; say so
    //  when there is one to leave out - the largest over the lines used.
    {
      double max_drf_uncert = 0.0;
      for( auto w : m_peaks->children() )
      {
        const MdaPeakRow * const rw = dynamic_cast<const MdaPeakRow *>( w );
        try
        {
          if( rw && rw->input().use_for_likelihood )
            max_drf_uncert = std::max( max_drf_uncert, static_cast<double>(rw->currieInput().additional_uncertainty) );
        }catch( std::exception & )
        {
          //No measurement - nothing to say
        }
      }//for( auto w : m_peaks->children() )

      m_drfUncertTxt->setText( WString::tr("dlt-drf-uncert-decon-excluded")
                                  .arg( SpecUtils::printCompact( 100.0*max_drf_uncert, 2 ) ) );
      m_drfUncertTxt->setHidden( max_drf_uncert <= 0.0 );
    }

    const double mid_search_quantity = 0.5*(min_search_quantity + max_search_quantity);
    const double base_act = is_dist_limit ?  other_quantity : mid_search_quantity;
    const double base_dist = is_dist_limit ? mid_search_quantity : other_quantity;
    vector<PeakDef> dummy_peaks{};
    const shared_ptr<const DetectionLimitCalc::DeconComputeInput> base_input
                    = getComputeForActivityInput( base_act, base_dist, dummy_peaks );
    
    
    const float wantedCl = currentConfidenceLevel();
    DetectionLimitCalc::DeconActivityOrDistanceLimitResult result
                  = DetectionLimitCalc::get_activity_or_distance_limits( wantedCl, base_input,
                                                                  is_dist_limit, min_search_quantity,
                                                                    max_search_quantity, useCurie,
                                                                    currentLimitType() );
    
    // Same statements as `result.limitText` / `result.bestCh2Text`, but localized; those stay
    //  English because the calculation layer feeds batch reports, which have no message bundles.
    const std::function<WString(double)> format_quantity
              = [is_dist_limit,useCurie,det_geom]( const double quantity ) -> WString {
      if( is_dist_limit )
        return WString::fromUTF8( PhysicalUnits::printToBestLengthUnits(quantity,2) );
      return WString::fromUTF8( PhysicalUnits::printToBestActivityUnits(quantity,2,useCurie)
                                + DetectorPeakResponse::det_eff_geom_type_postfix(det_geom) );
    };//format_quantity

    // TODO: This `m_upperLimit` text could be moved to where the warnings is, ot the title area where the "Gamma lines to use" is
    //       This would give us more room, and maybe be more obvious to the user
    m_upperLimit->setText( limitResultText( result, format_quantity ) );

    // Snapshot what a band calculation would need, while everything is in hand and on the GUI
    //  thread.  Offered only for a background reference: that is the mode whose whole output is a
    //  prediction about a measurement nobody has taken, so it is the one where a single number
    //  says nothing about how far the answer could land from it.
    // (already cancelled and cleared at the top of doCalc)
    if( !is_dist_limit
       && (base_input->measurement_model
             == DetectionLimitCalc::DeconMeasurementModel::BackgroundReference)
       && base_input->measurement
       && (base_input->measurement->real_time() > 0.0f)
       && result.foundUpperCl )
    {
      m_bandInput.input = base_input;
      m_bandInput.wantedCl = wantedCl;
      m_bandInput.planned_real_time = (result.sampleRealTime > 0.0)
                        ? result.sampleRealTime
                        : static_cast<double>( base_input->measurement->real_time() );
      m_bandInput.max_search_quantity = max_search_quantity;
      m_bandInput.useCurie = useCurie;
      m_bandInput.limit_type = currentLimitType();
      m_bandInput.valid = true;
    }//if( a background-reference limit that a band would describe )

    // Started automatically: the limit on its own says nothing about how far a real measurement of
    //  that length could land from it, and the user should not have to ask.  Runs off the GUI
    //  thread, and supersedes any calculation still running for an older set of inputs.
    if( m_bandInput.valid )
      startBandCalculation();

    if( is_dist_limit )
      m_displayDistance->setText( WString::fromUTF8(result.quantityLimitStr) );
    else
      m_displayActivity->setText( WString::fromUTF8(result.quantityLimitStr) );

    m_bestChi2Act->setText( bestStatisticText( result, format_quantity ) );

    // The displayed value is a Cash statistic, not a chi-square; say so where it is shown.
    HelpSystem::attachToolTipOn( m_bestChi2Act, statisticTooltip(result), true,
                                HelpSystem::ToolTipPrefOverride::RespectPreference );

    // Anything that qualifies the limit without preventing it - overlapping regions of interest
    //  being combined, the search range having to be extended, or a profile that crosses the
    //  threshold more than twice.  Each changes how the number should be read, so none of them
    //  may be dropped just because the calculation succeeded.
    if( !result.warnings.empty() )
    {
      string warning_text;
      for( const string &warning : result.warnings )
        warning_text += (warning_text.empty() ? "" : "<br />") + warning;
      m_warningMsg->setText( WString::fromUTF8(warning_text) );
      m_warningMsg->show();
    }

    m_results->show();

    const string jsgraph = m_chi2Chart->jsRef() + ".chart";
    const Wt::Json::Object chartJson = generateChartJson( result, is_dist_limit );
    const string datajson = Wt::Json::serialize(chartJson);
    m_chi2Chart->doJavaScript( jsgraph + ".setData(" + datajson + ");" );
    
    
    updateShownPeaks();
  }catch( std::exception &e )
  {
    m_bestChi2Act->setText( "" );
    m_upperLimit->setText( "" );
    m_results->hide();
    m_peakModel->removeAllPeaks();
    m_errorMsg->setText( WString::tr("dlt-err-calculating-chi2").arg(e.what()) );
    
    const string jsgraph = m_chi2Chart->jsRef() + ".chart";
    m_chi2Chart->doJavaScript( jsgraph + ".setData(null);" );
    
    m_errorMsg->show();
    return;
  }//try / catch
}//void doCalc()


void DetectionLimitTool::updateShownPeaks()
{
  cout << "Need to upgrade DetectionLimitTool::updateShownPeaks() for toggle between activity and distance" << endl;
#ifndef _WIN32
  #warning "Need to upgrade DetectionLimitTool::updateShownPeaks() for toggle between activity and distance"
#endif

  m_peakModel->removeAllPeaks();
  
  const bool distanceLimit = (limitType() == DetectionLimitTool::LimitType::Distance);
  
  string actStr;
  if( distanceLimit )
  {
    actStr = m_activityForDistanceLimit->text().toUTF8();
  }else
  {
    actStr = m_displayActivity->text().toUTF8();
  }
  
  double activity = 0;
  try
  {
    activity = PhysicalUnits::stringToActivity(actStr);
    
    if( activity <= 0.0 )
      throw runtime_error( "zero or negative activity." );
  }catch(...)
  {
    return;
  }//try / catch
  
  
  double distance = 0.0, air_distance = 0.0;
  
  try
  {
    distance = air_distance = currentDisplayDistance();
    
    if( !m_shieldingSelect->isGenericMaterial() && m_shieldingSelect->material() )
      air_distance -= m_shieldingSelect->thickness();
  }catch(...)
  {
    return;
  }
  
  
  int numDOF;
  double chi2;
  std::vector<PeakDef> peaks;

  try
  {
    computeForActivity( activity, distance, peaks, chi2, numDOF );
  }catch( std::exception &e )
  {
    // A DRF extrapolated outside its calibration range can give a non-finite or zero FWHM, which
    //  the decon peak model rejects; without this the exception unwinds into Wt's event loop.
    //  Peaks were already cleared above, so returning leaves a consistent (empty) display.
    passMessage( "Could not compute peaks for this activity: " + string(e.what()),
                 WarningWidget::WarningMsgHigh );
    return;
  }//try / catch

  // With no spectrum loaded there are no peaks, and #PeakModel::setPeaks would throw
  if( peaks.empty() )
    return;

  m_peakModel->setPeaks( peaks );
    
  cout << "Done in updateShownPeaks()" << endl;
}//void DetectionLimitTool::updateShownPeaks()


shared_ptr<DetectionLimitCalc::DeconComputeInput> DetectionLimitTool::getComputeForActivityInput(
                                                                  const double activity,
                                                                  const double distance,
                                                                  std::vector<PeakDef> &peaks )
{
  peaks.clear();

  DetectionLimitCalc::PlannedMeasurement eff;
  try
  {
    eff = effectiveSpectra();
  }catch( std::exception &e )
  {
    cerr << "getComputeForActivityInput: bad planned measurement time - " << e.what() << endl;
    return nullptr;
  }

  if( !eff.decon )
  {
    cerr << "No displayed histogram!" << endl;
    return nullptr;
  }

  auto input = make_shared<DetectionLimitCalc::DeconComputeInput>();
  // The deconvolution sees the unscaled reference under a background-reference model; the planned
  //  dwell rides along as `sample_exposure`.  \sa DetectionLimitCalc::plan_measurement
  input->measurement = eff.decon;
  input->measurement_model = currentMeasurementModel();
  input->sample_exposure = eff.sample_exposure;
  input->drf = detector();

  input->include_air_attenuation = m_attenuateForAir->isChecked();
  input->distance = distance;
  input->activity = activity;
  if( !m_shieldingSelect->isGenericMaterial() && m_shieldingSelect->material() )
    input->shielding_thickness = m_shieldingSelect->thickness();
  
  /*
   vector<DetectionLimitTool::MdaPeakRowInput> input_rois;
   
   for( auto w : m_peaks->children() )
   {
     auto rw = dynamic_cast<MdaPeakRow *>( w );
     assert( rw );
     if( rw && rw->input().use_for_likelihood )
       input_rois.push_back( rw->input() );
   }//for( auto w : m_peaks->children() )
   */
  
  for( auto w : m_peaks->children() )
  {
    auto rw = dynamic_cast<MdaPeakRow *>( w );
    assert( rw );
    
    if( !rw->input().use_for_likelihood )
      continue;
    
    const DetectionLimitTool::MdaPeakRowInput &row_input = rw->input();
    const float roi_start = row_input.roi_start;
    const float roi_end = row_input.roi_end;
    
    const size_t nsidebin = std::max( size_t(1), row_input.num_side_channels );
    
    shared_ptr<PeakContinuum> peak_continuum;
    
    const DetectionLimitCalc::DeconContinuumNorm cont_norm = row_input.decon_cont_norm_method;
    
    const PeakContinuum::OffsetType continuum_type = row_input.decon_continuum_type;
    switch( continuum_type )
    {
      case PeakContinuum::Linear:
      case PeakContinuum::Quadratic:
        break;
        
      case PeakContinuum::NoOffset:   case PeakContinuum::Constant:
      case PeakContinuum::Cubic:      case PeakContinuum::FlatStep:
      case PeakContinuum::LinearStep: case PeakContinuum::BiLinearStep:
      case PeakContinuum::FlatStepCDF: case PeakContinuum::LinearStepCDF:
      case PeakContinuum::BiLinearStepCDF:
      case PeakContinuum::External:
        throw logic_error( "DetectionLimitTool::computeForActivity: Unexpected continuum type" );
        break;
    }//switch( continuum_type )
    
    
    DetectionLimitCalc::DeconRoiInfo roi_info;
    
    roi_info.roi_start = roi_start;
    roi_info.roi_end = roi_end;
    roi_info.continuum_type = continuum_type;
    roi_info.cont_norm_method = cont_norm;
    roi_info.num_lower_side_channels = nsidebin;
    roi_info.num_upper_side_channels = nsidebin;
    
    // TODO: have all this peak-specific stuff go inside a loop
    DetectionLimitCalc::DeconRoiInfo::PeakInfo peak_info;
    
    peak_info.energy = row_input.energy;
    peak_info.fwhm = input->drf->peakResolutionFWHM(row_input.energy);
    peak_info.counts_per_bq_into_4pi = row_input.counts_per_bq_into_4pi__;
    
    roi_info.peak_infos.push_back( peak_info );
    
    input->roi_info.push_back( roi_info );
  }//for( size_t i = 0; i < energies.size(); ++i )
  
  if( input->roi_info.empty() )
  {
    cerr << "No peaks to do calc for!" << endl;
    return nullptr;
  }
  
  return input;
}//getComputeForActivityInput(...)
 

void DetectionLimitTool::computeForActivity( const double activity,
                                              const double distance,
                                                   std::vector<PeakDef> &peaks,
                                                   double &chi2, int &numDOF )
{
  chi2 = 0.0;
  numDOF = 0;
  
  auto input = getComputeForActivityInput(activity, distance, peaks );
  
  if( !input )
    return;
  
  const DetectionLimitCalc::DeconComputeResults results
                                        = DetectionLimitCalc::decon_compute_peaks( *input );
  
  peaks = results.fit_peaks;
  chi2 = results.chi2;
  numDOF = results.num_degree_of_freedom;
}//void DetectionLimitTool::computeForActivity(...)


std::shared_ptr<const DetectorPeakResponse> DetectionLimitTool::detector()
{
  std::shared_ptr<DetectorPeakResponse> drf = m_detectorDisplay->detector();
  if( drf && drf->isValid() && drf->hasResolutionInfo() )
    return drf;
  
  if( !m_our_meas )
    return drf;
  
  
  if( m_our_meas->detector()
     && m_our_meas->detector()->isValid()
     && m_our_meas->detector()->hasResolutionInfo() )
  {
    drf = m_our_meas->detector();
    m_detectorDisplay->setDetector( drf );
    return drf;
  }
  
  //m_detectorDisplay->setDetector( nullptr );
  return drf;
}//detector()


void DetectionLimitTool::setRefLinesAndGetLineInfo()
{
  if( !m_currentNuclide )
    return;
  
  // m_chart->data() may be a Scale-to-dwell scaled copy of m_origSpec; only the
  // energy axis (channel count + calibration) is consumed below, so this is OK.
  auto spec = m_chart->data();
  if( !m_our_meas || !spec )
    return;

  std::shared_ptr<const DetectorPeakResponse> drf = detector();
  if( !drf || !drf->hasResolutionInfo() || !drf->isValid() )
    return;

  
  double distance = 0.0, air_distance = 0.0;
  try
  {
    air_distance = distance = currentDisplayDistance();
  }catch( std::exception & )
  {
    // For the sake of displaying *something*, we'll just use a meter if the user hasnt entered a
    //  valid distance
    air_distance = distance = 1.0*PhysicalUnits::meter;
  }//try / catch
  
  
  if( m_currentAge < 0.0 )
    return;
  
  const double brCutoff = 0.0;
  double shielding_an = 0.0, shielding_ad = 0.0, shielding_thickness = 0.0;
  std::shared_ptr<const Material> shielding_material;
  const bool generic_shielding = m_shieldingSelect->isGenericMaterial();
  if( generic_shielding )
  {
    if( m_shieldingSelect->isIncompleteGeneric() )
      throw runtime_error( "The atomic number, or areal density, of the shielding is blank" );
    
    shielding_an = m_shieldingSelect->atomicNumber();
    shielding_ad = m_shieldingSelect->arealDensity();
  }else
  {
    // Without a material the thickness is not used, and may be blank, or not finished being entered
    shielding_material = m_shieldingSelect->material();
    if( shielding_material )
    {
      shielding_thickness = m_shieldingSelect->thickness();
      air_distance -= shielding_thickness;
    }//if( shielding_material )
  }//if( generic shielding ) / else
  
  auto theme = m_interspec->getColorTheme();
  
  
  
  RefLineInput ref_input;
  ref_input.m_input_txt = m_currentNuclide->symbol;
  ref_input.m_age = m_ageEdit->text().toUTF8();
    
  if( theme && theme->referenceLineColor.size() )
    ref_input.m_color = theme->referenceLineColor[0];
  
  ref_input.m_lower_br_cutt_off = 0.0;
  ref_input.m_promptLinesOnly = false;
    
  ref_input.m_showGammas = true;
  ref_input.m_showXrays = false;
  ref_input.m_showAlphas = false;
  ref_input.m_showBetas = false;
  ref_input.m_showCascades = false;
  ref_input.m_showEscapes = false;
    
  ref_input.m_detector_name = drf->name();
  
  const std::function<float( float )> intrinsic_eff = drf->farFieldIntrinsicEfficiencyFcn();
  
  if( m_attenuateForAir->isChecked() && (air_distance > 0.0) )
  {
    if( !MaterialDB::instance() )
      throw std::runtime_error( "DetectionLimitTool::setRefLinesAndGetLineInfo(): no material DB" );
    
    const auto air_atten_fcn = [air_distance]( float energy ){
      return GammaInteractionCalc::transmission_coefficient_air( energy, air_distance );
    };
    
    ref_input.m_det_intrinsic_eff = [intrinsic_eff,air_atten_fcn]( float energy ) -> float {
      return intrinsic_eff(energy) * exp( -1.0 * air_atten_fcn( energy ) );
    };
  }else
  {
    ref_input.m_det_intrinsic_eff = intrinsic_eff;
  }

  
  if( generic_shielding )
  {
    ref_input.m_shielding_an = m_shieldingSelect->atomicNumberEdit()->text().toUTF8();
    ref_input.m_shielding_ad = m_shieldingSelect->arealDensityEdit()->text().toUTF8();
  }else if( shielding_material )
  {
    ref_input.m_shielding_name = m_shieldingSelect->materialEdit()->text().toUTF8();
    ref_input.m_shielding_thickness = m_shieldingSelect->thicknessEdit()->text().toUTF8();
  }
  
  
  std::shared_ptr<ReferenceLineInfo> reflines = ReferenceLineInfo::generateRefLineInfo( ref_input );
  if( reflines )
    m_chart->setReferncePhotoPeakLines( *reflines );
  else
    m_chart->clearAllReferncePhotoPeakLines();
}//std::vector<std::tuple<float,double,bool>> setRefLinesAndGetLineInfo();
