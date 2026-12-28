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

#include <cmath>
#include <deque>
#include <limits>
#include <vector>
#include <string>
#include <memory>
#include <sstream>

#define BOOST_TEST_MODULE PeakFitDetPrefs_suite
#include <boost/test/included/unit_test.hpp>

#include "rapidxml/rapidxml.hpp"
#include "rapidxml/rapidxml_print.hpp"
#include "rapidxml/rapidxml_utils.hpp"

#include "SpecUtils/SpecFile.h"
#include "SpecUtils/StringAlgo.h"
#include "SpecUtils/EnergyCalibration.h"

#include "InterSpec/PeakDef.h"
#include "InterSpec/AppUtils.h"
#include "InterSpec/PeakFitUtils.h"
#include "InterSpec/PeakFitDetPrefs.h"

using namespace std;


BOOST_AUTO_TEST_CASE( test_default_construction )
{
  PeakFitDetPrefs prefs;
  BOOST_CHECK( prefs.m_det_type == PeakFitUtils::CoarseResolutionType::Unknown );
  BOOST_CHECK( prefs.m_peak_skew_type == PeakDef::NoSkew );
  BOOST_CHECK( prefs.m_source == PeakFitDetPrefs::LoadingSource::Default );

  for( int i = 0; i < 4; ++i )
  {
    BOOST_CHECK( !prefs.m_lower_energy_skew[i].has_value() );
    BOOST_CHECK( !prefs.m_upper_energy_skew[i].has_value() );
  }

#if( ALLOW_USE_LEGACY_ROI_CONTINUUM_RULES )
  BOOST_CHECK( !prefs.m_legacy_roi_rules );
#endif
}//test_default_construction


BOOST_AUTO_TEST_CASE( test_equality_operators )
{
  PeakFitDetPrefs a, b;
  BOOST_CHECK( a == b );
  BOOST_CHECK( !(a != b) );

  a.m_det_type = PeakFitUtils::CoarseResolutionType::High;
  BOOST_CHECK( a != b );

  b.m_det_type = PeakFitUtils::CoarseResolutionType::High;
  BOOST_CHECK( a == b );

  a.m_lower_energy_skew[0] = 1.5;
  BOOST_CHECK( a != b );

  b.m_lower_energy_skew[0] = 1.5;
  BOOST_CHECK( a == b );

  a.m_source = PeakFitDetPrefs::LoadingSource::UserInputInGui;
  BOOST_CHECK( a != b );

#if( ALLOW_USE_LEGACY_ROI_CONTINUUM_RULES )
  b.m_source = a.m_source;
  BOOST_CHECK( a == b );
  a.m_legacy_roi_rules = true;
  BOOST_CHECK( a != b );
#endif
}//test_equality_operators


BOOST_AUTO_TEST_CASE( test_coarse_res_str_roundtrip )
{
  using CRT = PeakFitUtils::CoarseResolutionType;

  const CRT types[] = { CRT::Low, CRT::LaBr, CRT::CZT, CRT::MedRes, CRT::LowOrMedRes, CRT::High, CRT::Unknown };
  for( const CRT t : types )
  {
    const char *s = PeakFitDetPrefs::to_str( t );
    BOOST_CHECK( s != nullptr );
    const CRT parsed = PeakFitDetPrefs::coarse_res_from_str( s );
    BOOST_CHECK( parsed == t );
  }

  // Test aliases
  BOOST_CHECK( PeakFitDetPrefs::coarse_res_from_str( "NaI" ) == CRT::Low );
  BOOST_CHECK( PeakFitDetPrefs::coarse_res_from_str( "LaBr3" ) == CRT::LaBr );
  BOOST_CHECK( PeakFitDetPrefs::coarse_res_from_str( "HPGe" ) == CRT::High );

  // Test invalid
  BOOST_CHECK_THROW( PeakFitDetPrefs::coarse_res_from_str( "InvalidType" ), std::exception );
}//test_coarse_res_str_roundtrip


BOOST_AUTO_TEST_CASE( test_loading_source_str_roundtrip )
{
  using LS = PeakFitDetPrefs::LoadingSource;

  const LS sources[] = { LS::Default, LS::UserInputInGui, LS::FromDetectorPeakResponse,
                          LS::DefaultForDetectorType, LS::FromSpectralData };
  for( const LS s : sources )
  {
    const char *str = PeakFitDetPrefs::to_str( s );
    BOOST_CHECK( str != nullptr );
    const LS parsed = PeakFitDetPrefs::loading_source_from_str( str );
    BOOST_CHECK( parsed == s );
  }

  BOOST_CHECK_THROW( PeakFitDetPrefs::loading_source_from_str( "BadSource" ), std::exception );
}//test_loading_source_str_roundtrip


BOOST_AUTO_TEST_CASE( test_xml_roundtrip_full )
{
  PeakFitDetPrefs orig;
  orig.m_det_type = PeakFitUtils::CoarseResolutionType::High;
  orig.m_peak_skew_type = PeakDef::DoubleSidedCrystalBall;
  orig.m_lower_energy_skew[0] = 1.5;
  orig.m_upper_energy_skew[0] = 2.5;
  orig.m_lower_energy_skew[1] = 3.0;
  // SkewPar1 for DSCB is not energy dependent, so upper not needed
  orig.m_lower_energy_skew[2] = 0.8;
  orig.m_upper_energy_skew[2] = 1.2;
  orig.m_lower_energy_skew[3] = 5.0;
  // SkewPar3 for DSCB is not energy dependent
  orig.m_source = PeakFitDetPrefs::LoadingSource::UserInputInGui;
#if( ALLOW_USE_LEGACY_ROI_CONTINUUM_RULES )
  orig.m_legacy_roi_rules = true;
#endif

  // Serialize to XML
  rapidxml::xml_document<char> doc;
  rapidxml::xml_node<char> *root = doc.allocate_node( rapidxml::node_element, "Root" );
  doc.append_node( root );

  orig.toXml( root, &doc );

  // Print to string and re-parse
  string xml_str;
  rapidxml::print( back_inserter( xml_str ), doc, 0 );

  rapidxml::xml_document<char> doc2;
  // Need to make a non-const copy for rapidxml parsing
  vector<char> xml_copy( xml_str.begin(), xml_str.end() );
  xml_copy.push_back( '\0' );
  doc2.parse<rapidxml::parse_default>( xml_copy.data() );

  const rapidxml::xml_node<char> *root2 = doc2.first_node( "Root" );
  BOOST_REQUIRE( root2 );
  const rapidxml::xml_node<char> *pfp_node = root2->first_node( "PeakFitDetPrefs" );
  BOOST_REQUIRE( pfp_node );

  PeakFitDetPrefs parsed;
  parsed.fromXml( pfp_node );

  BOOST_CHECK( parsed == orig );
#if( ALLOW_USE_LEGACY_ROI_CONTINUUM_RULES )
  BOOST_CHECK( parsed.m_legacy_roi_rules );
#endif
}//test_xml_roundtrip_full


BOOST_AUTO_TEST_CASE( test_xml_roundtrip_minimal )
{
  PeakFitDetPrefs orig;
  orig.m_det_type = PeakFitUtils::CoarseResolutionType::Low;
  orig.m_peak_skew_type = PeakDef::NoSkew;
  orig.m_source = PeakFitDetPrefs::LoadingSource::Default;
  // No skew params set

  rapidxml::xml_document<char> doc;
  rapidxml::xml_node<char> *root = doc.allocate_node( rapidxml::node_element, "Root" );
  doc.append_node( root );

  orig.toXml( root, &doc );

  string xml_str;
  rapidxml::print( back_inserter( xml_str ), doc, 0 );

  // The legacy ROI rules are only written when set, so files saved without them are unchanged
  BOOST_CHECK( xml_str.find( "LegacyRoiRules" ) == string::npos );

  rapidxml::xml_document<char> doc2;
  vector<char> xml_copy( xml_str.begin(), xml_str.end() );
  xml_copy.push_back( '\0' );
  doc2.parse<rapidxml::parse_default>( xml_copy.data() );

  const rapidxml::xml_node<char> *root2 = doc2.first_node( "Root" );
  BOOST_REQUIRE( root2 );
  const rapidxml::xml_node<char> *pfp_node = root2->first_node( "PeakFitDetPrefs" );
  BOOST_REQUIRE( pfp_node );

  PeakFitDetPrefs parsed;
  parsed.fromXml( pfp_node );

  BOOST_CHECK( parsed == orig );
}//test_xml_roundtrip_minimal


BOOST_AUTO_TEST_CASE( test_xml_roundtrip_roi_independent_skew )
{
  // ROI-independent skew is written as "true"; it must read back as true (it once only accepted "1").
  PeakFitDetPrefs orig;
  orig.m_det_type = PeakFitUtils::CoarseResolutionType::High;
  orig.m_peak_skew_type = PeakDef::ExpGaussExp;
  orig.m_roi_independent_skew = true;

  rapidxml::xml_document<char> doc;
  rapidxml::xml_node<char> *root = doc.allocate_node( rapidxml::node_element, "Root" );
  doc.append_node( root );
  orig.toXml( root, &doc );

  string xml_str;
  rapidxml::print( back_inserter( xml_str ), doc, 0 );

  rapidxml::xml_document<char> doc2;
  vector<char> xml_copy( xml_str.begin(), xml_str.end() );
  xml_copy.push_back( '\0' );
  doc2.parse<rapidxml::parse_default>( xml_copy.data() );

  const rapidxml::xml_node<char> *root2 = doc2.first_node( "Root" );
  BOOST_REQUIRE( root2 );
  const rapidxml::xml_node<char> *pfp_node = root2->first_node( "PeakFitDetPrefs" );
  BOOST_REQUIRE( pfp_node );

  PeakFitDetPrefs parsed;
  parsed.fromXml( pfp_node );

  BOOST_CHECK( parsed.m_roi_independent_skew );
  BOOST_CHECK( parsed == orig );
}//test_xml_roundtrip_roi_independent_skew


BOOST_AUTO_TEST_CASE( test_url_roundtrip_full )
{
  PeakFitDetPrefs orig;
  orig.m_det_type = PeakFitUtils::CoarseResolutionType::LaBr;
  orig.m_peak_skew_type = PeakDef::Bortel;
  orig.m_lower_energy_skew[0] = 1.23;
  orig.m_upper_energy_skew[0] = 4.56;
  orig.m_source = PeakFitDetPrefs::LoadingSource::FromDetectorPeakResponse;
#if( ALLOW_USE_LEGACY_ROI_CONTINUUM_RULES )
  orig.m_legacy_roi_rules = true;
#endif

  const string url_parts = orig.toUrlQueryParts();
  BOOST_CHECK( !url_parts.empty() );

  // Parse back the URL parts
  // Simple parser: split by '&', then by '='
  map<string, string> parts;
  {
    istringstream iss( url_parts );
    string token;
    while( getline( iss, token, '&' ) )
    {
      const size_t eq = token.find( '=' );
      if( eq != string::npos )
        parts[token.substr( 0, eq )] = token.substr( eq + 1 );
    }
  }

  PeakFitDetPrefs parsed;
  parsed.fromUrlQueryParts( parts );

  // Source is not preserved in URL format (defaults to Default)
  BOOST_CHECK( parsed.m_det_type == orig.m_det_type );
  BOOST_CHECK( parsed.m_peak_skew_type == orig.m_peak_skew_type );
#if( ALLOW_USE_LEGACY_ROI_CONTINUUM_RULES )
  BOOST_CHECK( parsed.m_legacy_roi_rules );
#endif

  // Check skew params
  BOOST_REQUIRE( parsed.m_lower_energy_skew[0].has_value() );
  BOOST_CHECK_CLOSE( parsed.m_lower_energy_skew[0].value(), 1.23, 1e-5 );
  BOOST_REQUIRE( parsed.m_upper_energy_skew[0].has_value() );
  BOOST_CHECK_CLOSE( parsed.m_upper_energy_skew[0].value(), 4.56, 1e-5 );
}//test_url_roundtrip_full


BOOST_AUTO_TEST_CASE( test_url_roundtrip_minimal )
{
  PeakFitDetPrefs orig;
  orig.m_det_type = PeakFitUtils::CoarseResolutionType::Unknown;
  orig.m_peak_skew_type = PeakDef::NoSkew;

  const string url_parts = orig.toUrlQueryParts();
  BOOST_CHECK( !url_parts.empty() );
  BOOST_CHECK( url_parts.find( "LR=" ) == string::npos );  // only written when set

  map<string, string> parts;
  {
    istringstream iss( url_parts );
    string token;
    while( getline( iss, token, '&' ) )
    {
      const size_t eq = token.find( '=' );
      if( eq != string::npos )
        parts[token.substr( 0, eq )] = token.substr( eq + 1 );
    }
  }

  PeakFitDetPrefs parsed;
  parsed.fromUrlQueryParts( parts );

  BOOST_CHECK( parsed.m_det_type == orig.m_det_type );
  BOOST_CHECK( parsed.m_peak_skew_type == orig.m_peak_skew_type );

  for( int i = 0; i < 4; ++i )
  {
    BOOST_CHECK( !parsed.m_lower_energy_skew[i].has_value() );
    BOOST_CHECK( !parsed.m_upper_energy_skew[i].has_value() );
  }
}//test_url_roundtrip_minimal


BOOST_AUTO_TEST_CASE( test_url_roundtrip_roi_independent_skew )
{
  PeakFitDetPrefs orig;
  orig.m_det_type = PeakFitUtils::CoarseResolutionType::High;
  orig.m_peak_skew_type = PeakDef::ExpGaussExp;
  orig.m_source = PeakFitDetPrefs::LoadingSource::Default;

  for( const bool independent : { true, false } )
  {
    orig.m_roi_independent_skew = independent;
    const string url_parts = orig.toUrlQueryParts();
    BOOST_CHECK_EQUAL( (url_parts.find( "RI=" ) != string::npos), independent );  // only written when set

    PeakFitDetPrefs parsed;
    parsed.fromUrlQueryParts( AppUtils::query_str_key_values( url_parts ) );
    BOOST_CHECK_EQUAL( parsed.m_roi_independent_skew, independent );
    BOOST_CHECK( parsed == orig );
  }//for( const bool independent : { true, false } )

  // Values for the skew only apply if it is shared between ROIs, so, like for XML, they are not kept otherwise
  PeakFitDetPrefs parsed;
  parsed.fromUrlQueryParts( { {"DT", "HPGe"}, {"SK", "ExpGaussExp"}, {"RI", "1"}, {"LS0", "1.5"} } );
  BOOST_CHECK( parsed.m_roi_independent_skew );
  BOOST_CHECK( !parsed.m_lower_energy_skew[0].has_value() );
}//test_url_roundtrip_roi_independent_skew


BOOST_AUTO_TEST_CASE( test_default_for_detector_type )
{
  using DT = SpecUtils::DetectorType;

  // HPGe detectors should return High
  {
    auto prefs = PeakFitDetPrefs::defaultForDetectorType( static_cast<int>( DT::DetectiveEx ), "", "" );
    BOOST_REQUIRE( prefs );
    BOOST_CHECK( prefs->m_det_type == PeakFitUtils::CoarseResolutionType::High );
    BOOST_CHECK( prefs->m_source == PeakFitDetPrefs::LoadingSource::DefaultForDetectorType );
  }

  // NaI detectors should return Low
  {
    auto prefs = PeakFitDetPrefs::defaultForDetectorType( static_cast<int>( DT::IdentiFinder ), "", "" );
    BOOST_REQUIRE( prefs );
    BOOST_CHECK( prefs->m_det_type == PeakFitUtils::CoarseResolutionType::Low );
  }

  // LaBr3 detectors
  {
    auto prefs = PeakFitDetPrefs::defaultForDetectorType( static_cast<int>( DT::IdentiFinderLaBr3 ), "", "" );
    BOOST_REQUIRE( prefs );
    BOOST_CHECK( prefs->m_det_type == PeakFitUtils::CoarseResolutionType::LaBr );
  }

  // CZT detectors
  {
    auto prefs = PeakFitDetPrefs::defaultForDetectorType( static_cast<int>( DT::KromekGR1 ), "", "" );
    BOOST_REQUIRE( prefs );
    BOOST_CHECK( prefs->m_det_type == PeakFitUtils::CoarseResolutionType::CZT );
  }

  // Unknown with no keywords should return nullptr
  {
    auto prefs = PeakFitDetPrefs::defaultForDetectorType( static_cast<int>( DT::Unknown ), "", "" );
    BOOST_CHECK( !prefs );
  }

  // Unknown with HPGe keyword should return High
  {
    auto prefs = PeakFitDetPrefs::defaultForDetectorType( static_cast<int>( DT::Unknown ), "Canberra", "HPGe coaxial" );
    BOOST_REQUIRE( prefs );
    BOOST_CHECK( prefs->m_det_type == PeakFitUtils::CoarseResolutionType::High );
  }

  // Unknown with LaBr keyword
  {
    auto prefs = PeakFitDetPrefs::defaultForDetectorType( static_cast<int>( DT::Unknown ), "", "LaBr detector" );
    BOOST_REQUIRE( prefs );
    BOOST_CHECK( prefs->m_det_type == PeakFitUtils::CoarseResolutionType::LaBr );
  }
}//test_default_for_detector_type


BOOST_AUTO_TEST_CASE( test_guess_from_spectral_data_stub )
{
  auto prefs = PeakFitDetPrefs::guessFromSpectralData( nullptr );
  BOOST_CHECK( !prefs );
}//test_guess_from_spectral_data_stub


/** Pins the contract that the ROI-edge-drag refit relies on.

 `PeakFitDetPrefs::m_peak_skew_type` is the skew to give *new* peaks.  When refitting peaks
 that already exist - e.g. `D3SpectrumDisplayDiv::performExistingRoiEdgeDragWork()` - only the
 FWHM method may be applied, otherwise a skew the user explicitly chose gets silently reverted
 (skew reaches the fitter only via the input peaks; `refitPeaksThatShareROI` takes no skew
 argument).  So `apply_fwhm_method_to_peaks` must leave skew alone, while
 `apply_fit_prefs_to_peaks` must keep overriding it for its new-peak callers.
 */
BOOST_AUTO_TEST_CASE( test_apply_prefs_skew_handling )
{
  const shared_ptr<const SpecUtils::Measurement> null_data;
  const shared_ptr<const DetectorPeakResponse> null_drf;

  PeakFitDetPrefs prefs;
  prefs.m_det_type = PeakFitUtils::CoarseResolutionType::High;
  prefs.m_peak_skew_type = PeakDef::NoSkew;
  prefs.m_fwhm_method = PeakFitDetPrefs::FwhmMethod::Normal;

  // A peak the user gave an explicit skew to, with a distinctive skew parameter value.
  const double orig_skew_par = 1.25;
  auto make_skewed_peak = [orig_skew_par]() -> shared_ptr<PeakDef> {
    auto peak = make_shared<PeakDef>( 661.7, 3.0, 1000.0 );
    peak->setSkewType( PeakDef::Bortel );
    peak->set_coefficient( orig_skew_par, PeakDef::CoefficientType::SkewPar0 );
    peak->setFitFor( PeakDef::CoefficientType::SkewPar0, true );
    return peak;
  };

  // apply_fwhm_method_to_peaks(): skew must survive untouched (the refit path).
  {
    vector<shared_ptr<PeakDef>> peaks{ make_skewed_peak() };
    Wt::WFlags<PeakFitLM::PeakFitLMOptions> fit_options;
    apply_fwhm_method_to_peaks( peaks, null_drf, prefs, fit_options );

    BOOST_CHECK( peaks[0]->skewType() == PeakDef::Bortel );
    BOOST_CHECK_CLOSE( peaks[0]->coefficient(PeakDef::CoefficientType::SkewPar0),
                       orig_skew_par, 1.0e-6 );
    BOOST_CHECK( peaks[0]->fitFor(PeakDef::CoefficientType::SkewPar0) );
  }

  // apply_fit_prefs_to_peaks(): still overrides skew with the prefs value (the new-peak path).
  {
    vector<shared_ptr<PeakDef>> peaks{ make_skewed_peak() };
    Wt::WFlags<PeakFitLM::PeakFitLMOptions> fit_options;
    apply_fit_prefs_to_peaks( peaks, null_data, null_drf, prefs, fit_options );

    BOOST_CHECK( peaks[0]->skewType() == PeakDef::NoSkew );
  }

  // And when prefs pin a skew parameter, apply_fit_prefs_to_peaks fixes it, while
  //  apply_fwhm_method_to_peaks leaves the peak's own value alone.
  prefs.m_peak_skew_type = PeakDef::Bortel;
  prefs.m_lower_energy_skew[0] = 7.5;

  {
    vector<shared_ptr<PeakDef>> peaks{ make_skewed_peak() };
    Wt::WFlags<PeakFitLM::PeakFitLMOptions> fit_options;
    apply_fwhm_method_to_peaks( peaks, null_drf, prefs, fit_options );

    BOOST_CHECK_CLOSE( peaks[0]->coefficient(PeakDef::CoefficientType::SkewPar0),
                       orig_skew_par, 1.0e-6 );
    BOOST_CHECK( peaks[0]->fitFor(PeakDef::CoefficientType::SkewPar0) );
  }

  {
    vector<shared_ptr<PeakDef>> peaks{ make_skewed_peak() };
    Wt::WFlags<PeakFitLM::PeakFitLMOptions> fit_options;
    apply_fit_prefs_to_peaks( peaks, null_data, null_drf, prefs, fit_options );

    BOOST_CHECK( peaks[0]->skewType() == PeakDef::Bortel );
    BOOST_CHECK_CLOSE( peaks[0]->coefficient(PeakDef::CoefficientType::SkewPar0), 7.5, 1.0e-6 );
    BOOST_CHECK( !peaks[0]->fitFor(PeakDef::CoefficientType::SkewPar0) );
  }
}//test_apply_prefs_skew_handling


// The preferences may come from a file or URL with values outside of what a skew can have; peaks get the nearest limit
BOOST_AUTO_TEST_CASE( test_prefs_skew_outside_of_range )
{
  const shared_ptr<const SpecUtils::Measurement> null_data;
  for( const double value : { -3.0, 500.0, std::numeric_limits<double>::quiet_NaN() } )
  {
    PeakFitDetPrefs prefs;
    prefs.m_peak_skew_type = PeakDef::CrystalBall;
    prefs.m_lower_energy_skew[0] = value;
    prefs.m_lower_energy_skew[1] = value;

    PeakDef peak( 661.7, 1.0, 1000.0 );
    apply_prefs_skew_to_peak( peak, prefs, null_data, nullptr );
    for( const PeakDef::CoefficientType coef : { PeakDef::CoefficientType::SkewPar0, PeakDef::CoefficientType::SkewPar1 } )
    {
      double lower, upper, starting, step;
      BOOST_REQUIRE( PeakDef::skew_parameter_range( PeakDef::CrystalBall, coef, lower, upper, starting, step ) );
      BOOST_CHECK( (peak.coefficient(coef) >= lower) && (peak.coefficient(coef) <= upper) );
    }
  }//for( const double value : ... )
}//test_prefs_skew_outside_of_range


// The spectrum-file metadata search for detector-type keywords must match whole words; "Original"
//  (as in "Original file by ...", which InterSpec writes to N42 files) used to match "Nal", making
//  HPGe files be classified as NaI.
// The type guessed for a spectrum of an unknown detector, from its peaks' widths
BOOST_AUTO_TEST_CASE( test_guess_type_from_search_peaks )
{
  typedef PeakFitUtils::CoarseResolutionType T;
  // Peaks of these widths, and a spectrum of them on a flat continuum
  const auto guess = []( const vector<pair<double,double>> &energies_and_widths, const bool with_data = true ) -> T {
    const size_t num_channel = 8192;
    auto cal = make_shared<SpecUtils::EnergyCalibration>();
    cal->set_polynomial( num_channel, { 0.0f, 3000.0f/num_channel }, {} );
    auto counts = make_shared<vector<float>>( num_channel, 10.0f );
    deque<shared_ptr<const PeakDef>> peaks;
    for( const pair<double,double> &p : energies_and_widths )
    {
      auto peak = make_shared<PeakDef>( p.first, p.second/2.35482, 5000.0 );
      peak->setAmplitudeUncert( 80.0 );
      auto continuum = make_shared<PeakContinuum>();
      continuum->setType( PeakContinuum::OffsetType::Constant );
      continuum->setRange( p.first - 2.0*p.second, p.first + 2.0*p.second );
      continuum->setParameters( p.first, vector<double>{ 10.0*num_channel/3000.0 }, vector<double>{ 1.0 } );
      peak->setContinuum( continuum );
      for( size_t i = 0; i < num_channel; ++i )
        (*counts)[i] += static_cast<float>( peak->gauss_integral( cal->energy_for_channel( i ), cal->energy_for_channel( i + 1 ) ) );
      peaks.push_back( peak );
    }
    for( float &c : *counts )
      c = std::round( c );
    auto data = make_shared<SpecUtils::Measurement>();
    data->set_gamma_counts( counts, 300.0f, 300.0f );
    data->set_energy_calibration( cal );
    return PeakFitUtils::guess_type_from_search_peaks( peaks, with_data ? data : nullptr );
  };

  // An H3D M400 (measured): closer to germanium than to a usual CZT, in keV, but far wider than any germanium detector
  const vector<pair<double,double>> h3d{ { 153.0, 2.6 }, { 239.0, 3.3 }, { 584.0, 4.4 }, { 766.0, 6.1 }, { 1001.0, 8.6 }, { 2634.0, 50.0 } };
  BOOST_CHECK( guess( h3d ) == T::CZT );
  BOOST_CHECK( guess( h3d, false ) == T::High );    // (without the spectrum, as before)

  const double energies[] = { 122.0, 356.0, 662.0, 1173.0, 1461.0, 2614.0 };
  const auto scaled = [&]( float (*fwhm)( const float ), const double scale ) -> vector<pair<double,double>> {
    vector<pair<double,double>> answer;
    for( const double e : energies )
      answer.emplace_back( e, scale*fwhm( static_cast<float>( e ) ) );
    return answer;
  };
  for( const double scale : { 0.8, 1.0, 1.5, 1.9 } )
    BOOST_CHECK_MESSAGE( guess( scaled( PeakFitUtils::hpge_fwhm_fcn, scale ) ) == T::High, "germanium, widths times " << scale );
  BOOST_CHECK( guess( scaled( PeakFitUtils::labr_fwhm_fcn, 1.0 ) ) == T::LaBr );
  BOOST_CHECK( guess( scaled( PeakFitUtils::czt_fwhm_fcn, 1.0 ) ) == T::CZT );
  BOOST_CHECK( guess( scaled( PeakFitUtils::nai_fwhm_fcn, 1.0 ) ) == T::Low );
}//test_guess_type_from_search_peaks


BOOST_AUTO_TEST_CASE( test_contains_keyword )
{
  using PeakFitUtils::contains_keyword;

  BOOST_CHECK( !contains_keyword( "Original file by .", "Nal" ) );
  BOOST_CHECK( !contains_keyword( "Original Software", "NaI" ) );
  BOOST_CHECK( !contains_keyword( "Unicsi", "CsI" ) );

  BOOST_CHECK( contains_keyword( "3x3 NaI", "NaI" ) );
  BOOST_CHECK( contains_keyword( "3x3NaI(Tl)", "NaI" ) );
  BOOST_CHECK( contains_keyword( "nai", "NaI" ) );
  BOOST_CHECK( contains_keyword( "Detector: HPGe-50%", "HPGe" ) );
  BOOST_CHECK( contains_keyword( "LaBr3 probe", "LaBr" ) );
  BOOST_CHECK( contains_keyword( "Coaxial Germanium", "germanium" ) );
  BOOST_CHECK( contains_keyword( "a sodium iodide crystal", "sodium iodide" ) );

  BOOST_CHECK( !contains_keyword( "", "NaI" ) );
  BOOST_CHECK( !contains_keyword( "NaI", "" ) );
}//test_contains_keyword
