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
#include <map>
#include <deque>
#include <tuple>
#include <cmath>
#include <random>
#include <string>
#include <vector>
#include <cstdlib>
#include <fstream>
#include <sstream>


//#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE RefLines_suite
//#include <boost/test/unit_test.hpp>
#include <boost/test/included/unit_test.hpp>

#include "rapidxml/rapidxml.hpp"

#include "SandiaDecay/SandiaDecay.h"

#include "SpecUtils/StringAlgo.h"
#include "SpecUtils/Filesystem.h"

#include "io/DetectorResponse.h"

#include "InterSpec/DrfSelect.h"
#include "InterSpec/InterSpec.h"
#include "InterSpec/MaterialDB.h"
#include "InterSpec/PhysicalUnits.h"
#include "InterSpec/ReferenceLineInfo.h"
#include "InterSpec/CascadeSummingCalc.h"
#include "InterSpec/DecayDataBaseServer.h"
#include "InterSpec/DetectorPeakResponse.h"

#include "external_libs/SpecUtils/3rdparty/nlohmann/json.hpp"


using namespace std;
using namespace boost::unit_test;

namespace SetDataDirs
{
// The "InterSpec/data" directory that contains all the cross-sections, reactions, etc
std::string sm_static_data_dir = "";

// The sandia.decay.xml file in InterSpec/data is usually the minimized (~6MB) version of the file
//  without coincidences and stuff - we want to use the full ~30MB version of the file that is in
//  the SandiaDecay repository.
std::string sm_sandia_decay_file = "";

void set_data_dir()
{
  // We only need to initialize things once
  static bool s_have_set = false;
  if( s_have_set )
    return;
  
  s_have_set = true;
  
  int argc = boost::unit_test::framework::master_test_suite().argc;
  char **argv = boost::unit_test::framework::master_test_suite().argv;
  
  std::string datadir, test_file_dir;
  
  for( int i = 1; i < argc; ++i )
  {
    const std::string arg = argv[i];
    if( SpecUtils::istarts_with( arg, "--datadir=" ) )
      datadir = arg.substr( 10 );
    
    if( SpecUtils::istarts_with( arg, "--testfiledir=" ) )
      test_file_dir = arg.substr( 14 );
  }//for( int arg = 1; arg < argc; ++ arg )
  
  SpecUtils::ireplace_all( datadir, "%20", " " );
  SpecUtils::ireplace_all( test_file_dir, "%20", " " );
  
  // Search around a little for the data directory, if it wasnt specified
  if( datadir.empty() )
  {
    for( const auto &d : { "data", "../data", "../../data", "../../../data", "/Users/wcjohns/rad_ana/InterSpec/data" } )
    {
      if( SpecUtils::is_file( SpecUtils::append_path(d, "sandia.reactiongamma.xml") ) )
      {
        datadir = d;
        break;
      }
    }//for( loop over candidate dirs )
  }//if( datadir.empty() )
  
  const std::string sandia_reaction_file = SpecUtils::append_path(datadir, "sandia.reactiongamma.xml");
  BOOST_REQUIRE_MESSAGE( SpecUtils::is_file( sandia_reaction_file ), "sandia.reactiongamma.xml not at '" << sandia_reaction_file << "'" );
  
  // Set the static data directory so we have cross-sections, reactions, and all that
  BOOST_REQUIRE_NO_THROW( InterSpec::setStaticDataDirectory( datadir ) );
  
  // Now find the full-version of sandia.decay.xml
  
  // What we actually want is the InterSpec code base-path - we'll search around a little for it
  const string decay_xml = "external_libs/SandiaDecay/sandia.decay.xml";
  string potential_code_dirs[] = {
    SpecUtils::append_path( test_file_dir, "../../../" ),
    "..", "../..", "../../..", "/Users/wcjohns/rad_ana/InterSpec/"
  };
  
  for( const auto &d : potential_code_dirs )
  {
    const string candidate = SpecUtils::append_path( d, decay_xml );
    if( SpecUtils::is_file(candidate) )
    {
      sm_sandia_decay_file = candidate;
      break;
    }
  }
  
  BOOST_REQUIRE_MESSAGE( !sm_sandia_decay_file.empty() && SpecUtils::is_file(sm_sandia_decay_file),
                        "Error finding the full version of sandia.decay.xml" );
  
  BOOST_REQUIRE_NO_THROW( DecayDataBaseServer::setDecayXmlFile( sm_sandia_decay_file ) );
  
  sm_static_data_dir = datadir;
  
  // Make sure we can actually init the decay database
  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
  BOOST_REQUIRE_MESSAGE( db, "Error initing full SandiaDecayDataBase" );
  const SandiaDecay::Nuclide * const u238 = db->nuclide("U238");
  BOOST_REQUIRE_MESSAGE( u238, "Full SandiaDecayDataBase empty?" );
  
  // Now make sure we have the full database with x-rays and coincidences
  bool has_coincidences = false, has_xray = false;
  
  SandiaDecay::NuclideMixture mixture;
  mixture.addNuclideByActivity( u238, 1.0E-3 * SandiaDecay::curie );
  
  for( const SandiaDecay::NuclideActivityPair &nap : mixture.activity( 20*SandiaDecay::year ) )
  {
    for( const SandiaDecay::Transition *transition : nap.nuclide->decaysToChildren )
    {
      for( const SandiaDecay::RadParticle &particle : transition->products )
      {
        has_xray |= (particle.type == SandiaDecay::ProductType::XrayParticle);
        
        if( particle.type == SandiaDecay::GammaParticle )
          has_coincidences |= !particle.coincidences.empty();
      }//for( const SandiaDecay::RadParticle &particle : transition->products )
    }//for( const SandiaDecay::Transition *transition : nap.nuclide->decaysToChildren )
  }//for( const SandiaDecay::NuclideActivityPair &nap : activities )
  
  BOOST_REQUIRE_MESSAGE( has_coincidences, "U238 decay in SandiaDecay didnt have coincidences" );
  BOOST_REQUIRE_MESSAGE( has_xray, "U238 decay in SandiaDecay didnt have x-rays" );
}//void set_data_dir()

}//namespace


struct NumPartSum
{
  size_t ngamma = 0, nxray = 0, nalpha = 0, nbeta = 0, ncoinc = 0, nrandsum = 0, nde = 0, nse = 0, nannih = 0, nnormal = 0;
};

NumPartSum get_part_summary( const std::vector<ReferenceLineInfo::RefLine> &lines )
{
  NumPartSum answer;
  
  for( const ReferenceLineInfo::RefLine &line : lines )
  {
    //line.m_drf_factor
    switch( line.m_particle_type )
    {
      case ReferenceLineInfo::RefLine::Particle::Alpha:  answer.nalpha += 1; break;
      case ReferenceLineInfo::RefLine::Particle::Beta:   answer.nbeta += 1;  break;
      case ReferenceLineInfo::RefLine::Particle::Gamma:  answer.ngamma += 1; break;
      case ReferenceLineInfo::RefLine::Particle::Xray:   answer.nxray += 1;  break;
    }//switch( line.m_particle_type )
    
    switch( line.m_source_type )
    {
      case ReferenceLineInfo::RefLine::RefGammaType::Normal:             answer.nnormal += 1;  break;
      case ReferenceLineInfo::RefLine::RefGammaType::Annihilation:       answer.nannih += 1;   break;
      case ReferenceLineInfo::RefLine::RefGammaType::SingleEscape:       answer.nse += 1;      break;
      case ReferenceLineInfo::RefLine::RefGammaType::DoubleEscape:       answer.nde += 1;      break;
      case ReferenceLineInfo::RefLine::RefGammaType::CoincidenceSumPeak: answer.ncoinc += 1;   break;
      case ReferenceLineInfo::RefLine::RefGammaType::SumGammaPeak:       answer.nrandsum += 1; break;
    }//switch( line.m_source_type )
  }//for( const ReferenceLineInfo::RefLine &line : ref_lines->m_ref_lines )
  
  return answer;
}//NumPartSum get_part_summary( const std::vector<ReferenceLineInfo::RefLine> &lines )




// Checks the fields that shouldnt be changed by #ReferenceLineInfo::generateRefLineInfo, are
// not changed
void check_most_input_same( const RefLineInput &lhs, const RefLineInput &rhs )
{
  BOOST_CHECK( lhs.m_color == rhs.m_color );
  BOOST_CHECK_EQUAL( lhs.m_promptLinesOnly, rhs.m_promptLinesOnly );
  BOOST_CHECK_EQUAL( lhs.m_lower_br_cutt_off, rhs.m_lower_br_cutt_off );
  BOOST_CHECK_EQUAL( lhs.m_showGammas, rhs.m_showGammas );
  BOOST_CHECK_EQUAL( lhs.m_showXrays, rhs.m_showXrays );
  BOOST_CHECK_EQUAL( lhs.m_showAlphas, rhs.m_showAlphas );
  BOOST_CHECK_EQUAL( lhs.m_showBetas, rhs.m_showBetas );
  BOOST_CHECK_EQUAL( lhs.m_showCascades, rhs.m_showCascades );
  BOOST_CHECK_EQUAL( lhs.m_showRandomSums, rhs.m_showRandomSums );
}//check_most_input_same(...)


// Attaches the shipped example HPGe response (the one the tool falls back to when
//  no detector is loaded) to `input`, so cascade summing actually runs.  Summing
//  needs an ABSOLUTE efficiency, which only a full Monte-Carlo response provides.
void set_example_summing_detector( RefLineInput &input, const double distance )
{
  static std::shared_ptr<DetectorPeakResponse> s_det;
  if( !s_det )
  {
    const string path = SpecUtils::append_path( InterSpec::staticDataDirectory(),
                                                "cascade_summing_example_response.xml" );
    ifstream in( path.c_str(), ios::in | ios::binary );
    BOOST_REQUIRE_MESSAGE( in.is_open(), "Missing " << path );
    stringstream strm;
    strm << in.rdbuf();

    auto drf = make_shared<DetectorPeakResponse>( "Example", "example" );
    drf->setIntrinsicEfficiencyFormula( "1.0", 5.0*PhysicalUnits::cm, PhysicalUnits::keV,
                        0.0f, 0.0f, DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic );
    drf->setCeeloResponse( ceelo::DetectorResponse::from_xml_string( strm.str() ) );
    BOOST_REQUIRE( drf->ceeloResponse() );
    s_det = drf;
  }//if( !s_det )

  const std::shared_ptr<const DetectorPeakResponse> det = s_det;
  input.m_summing_fep_eff = [det,distance]( double e ){
    return GammaInteractionCalc::CascadeSummingCalc::detectorFepEffAbs( det, e, 0, 0, distance ); };
  input.m_summing_total_eff = [det,distance]( double e ){
    return GammaInteractionCalc::CascadeSummingCalc::detectorTotEffAbs( det, e, 0, 0, distance ); };
  input.m_do_cascade_summing = true;
}//set_example_summing_detector(...)


// Checks that the specified energy is the largest amplitude line, of the specified
//  particle and line type
void check_largest_line( const float energy,
                        ReferenceLineInfo::RefLine::Particle particle_type,
                        ReferenceLineInfo::RefLine::RefGammaType line_type,
                        const vector<ReferenceLineInfo::RefLine> &lines )
{
  const ReferenceLineInfo::RefLine *current_line = nullptr;
  for( const ReferenceLineInfo::RefLine &line : lines )
  {
    if( (line.m_source_type == line_type)
       && (line.m_particle_type == particle_type)
       && (!current_line || (line.m_normalized_intensity > current_line->m_normalized_intensity)) )
    {
      current_line = &line;
    }
  }
  
  BOOST_CHECK_MESSAGE( current_line, "There was no reference lines with specified Particle and RefGammaType values " );
  if( !current_line )
    return;
  
  BOOST_CHECK_MESSAGE( fabs(energy - current_line->m_energy) < 0.1,
                      "The largest intensity line is not " << energy << " keV, but " << current_line->m_energy << " keV" );
}//check_largest_line(...)


BOOST_AUTO_TEST_CASE( basicRefLineTest )
{
  SetDataDirs::set_data_dir();
  
  RefLineInput input;
  input.m_input_txt = "137-Cs";
  input.m_age = "2.5 HL";
  input.m_color = Wt::WColor("red");
  input.m_lower_br_cutt_off = 0.0;
  input.m_promptLinesOnly = false;
  
  input.m_showGammas = true;
  input.m_showXrays = true;
  input.m_showAlphas = false;
  input.m_showBetas = false;
  input.m_showCascades = false;
  
  input.m_detector_name = "";
  input.m_det_intrinsic_eff = nullptr;
  
  input.m_shielding_name = "";
  input.m_shielding_thickness = "";
  input.m_shielding_an = "";
  input.m_shielding_ad = "";
  input.m_shielding_att = nullptr;
    
   
  std::shared_ptr<ReferenceLineInfo> ref_lines;
  input.m_input_txt = "";
  input.m_age = "";
  BOOST_REQUIRE_NO_THROW( ref_lines = ReferenceLineInfo::generateRefLineInfo(input) );
  BOOST_REQUIRE_MESSAGE( ref_lines, "Ref lines for '" << input.m_input_txt << "' should not be null");
  BOOST_CHECK( ref_lines->m_validity == ReferenceLineInfo::InputValidity::Blank );
  BOOST_CHECK( ref_lines->m_source_type == ReferenceLineInfo::SourceType::None );
  check_most_input_same( input, ref_lines->m_input );
  
  input.m_input_txt = "Tl201";
  input.m_age = "An Invalid Age";
  BOOST_REQUIRE_NO_THROW( ref_lines = ReferenceLineInfo::generateRefLineInfo(input) );
  BOOST_REQUIRE_MESSAGE( ref_lines, "Ref lines for '" << input.m_input_txt << "' should not be null");
  BOOST_CHECK( ref_lines->m_validity == ReferenceLineInfo::InputValidity::InvalidAge );
  BOOST_CHECK( ref_lines->m_source_type == ReferenceLineInfo::SourceType::None );
  check_most_input_same( input, ref_lines->m_input );
  
  input.m_input_txt = "Invalid Source";
  input.m_age = "20 y";
  BOOST_REQUIRE_NO_THROW( ref_lines = ReferenceLineInfo::generateRefLineInfo(input) );
  BOOST_REQUIRE_MESSAGE( ref_lines, "Ref lines for '" << input.m_input_txt << "' should not be null");
  BOOST_CHECK( ref_lines->m_validity == ReferenceLineInfo::InputValidity::InvalidSource );
  BOOST_CHECK( ref_lines->m_source_type == ReferenceLineInfo::SourceType::None );
  check_most_input_same( input, ref_lines->m_input );
  
  
  input.m_input_txt = "137-Cs";
  input.m_age = "2 HL";
  BOOST_REQUIRE_NO_THROW( ref_lines = ReferenceLineInfo::generateRefLineInfo(input) );
  BOOST_REQUIRE_MESSAGE( ref_lines, "Ref lines for '" << input.m_input_txt << "' should not be null");
  BOOST_CHECK( ref_lines->m_validity == ReferenceLineInfo::InputValidity::Valid );
  BOOST_CHECK( ref_lines->m_source_type == ReferenceLineInfo::SourceType::Nuclide );
  
  // Check that the name is actually normalized
  BOOST_CHECK_EQUAL( ref_lines->m_input.m_input_txt, "Cs137" );
  check_most_input_same( input, ref_lines->m_input );
  
  BOOST_CHECK( ref_lines->m_nuclide );
  BOOST_CHECK( !ref_lines->m_element );
  BOOST_CHECK( ref_lines->m_reactions.empty() );
  if( ref_lines->m_nuclide )
  {
    BOOST_CHECK( ref_lines->m_nuclide->symbol == "Cs137" );
  }
  
  NumPartSum summary = get_part_summary( ref_lines->m_ref_lines );
  
  BOOST_CHECK_GT( summary.ngamma, 1 );
  BOOST_CHECK_GT( summary.nxray, 1 );
  BOOST_CHECK_EQUAL( summary.nalpha, 0 );
  BOOST_CHECK_EQUAL( summary.nbeta, 0 );
  BOOST_CHECK_EQUAL( summary.nse, 0 );
  BOOST_CHECK_EQUAL( summary.nde, 0 );
  BOOST_CHECK_EQUAL( summary.ncoinc, 0 );
  BOOST_CHECK_EQUAL( summary.nrandsum, 0 );
  
  check_largest_line( 661.66, ReferenceLineInfo::RefLine::Particle::Gamma,
                          ReferenceLineInfo::RefLine::RefGammaType::Normal,
                     ref_lines->m_ref_lines );
  
  check_largest_line( 32.19, ReferenceLineInfo::RefLine::Particle::Xray,
                     ReferenceLineInfo::RefLine::RefGammaType::Normal,
                     ref_lines->m_ref_lines );
  
  for( const ReferenceLineInfo::RefLine &line : ref_lines->m_ref_lines )
  {
    BOOST_CHECK( line.m_parent_nuclide && line.m_parent_nuclide->symbol == ref_lines->m_input.m_input_txt );
    BOOST_CHECK( line.m_energy > 0 );
    BOOST_CHECK( !line.m_element );
    BOOST_CHECK( !line.m_reaction );
    BOOST_CHECK( line.m_transition );
    BOOST_CHECK_EQUAL( line.m_drf_factor, 1.0 );
    BOOST_CHECK_EQUAL( line.m_shield_atten, 1.0 );
    BOOST_CHECK( (line.m_particle_type == ReferenceLineInfo::RefLine::Particle::Xray)
                || (line.m_particle_type == ReferenceLineInfo::RefLine::Particle::Gamma) );
    BOOST_CHECK( line.m_source_type == ReferenceLineInfo::RefLine::RefGammaType::Normal );
    BOOST_CHECK_GE( line.m_normalized_intensity, 0.0 );
    BOOST_CHECK_LE( line.m_normalized_intensity, 1.00001 );
  }//for( const ReferenceLineInfo::RefLine &line : ref_lines->m_ref_lines )
  
  
  // Check if we dont want gammas, we dont get them
  input.m_input_txt = "U238";
  input.m_age = "20 y";
  input.m_showGammas = false;
  input.m_showXrays = true;
  BOOST_REQUIRE_NO_THROW( ref_lines = ReferenceLineInfo::generateRefLineInfo(input) );
  BOOST_REQUIRE_MESSAGE( ref_lines, "Ref lines for '" << input.m_input_txt << "' should not be null");
  BOOST_CHECK( ref_lines->m_validity == ReferenceLineInfo::InputValidity::Valid );
  BOOST_CHECK( ref_lines->m_source_type == ReferenceLineInfo::SourceType::Nuclide );
  
  summary = get_part_summary( ref_lines->m_ref_lines );
  
  BOOST_CHECK_EQUAL( summary.ngamma, 0 );
  BOOST_CHECK_GT( summary.nxray, 10 );  //Actual value is 194
  BOOST_CHECK_EQUAL( summary.nalpha, 0 );
  BOOST_CHECK_EQUAL( summary.nbeta, 0 );
  BOOST_CHECK_EQUAL( summary.nse, 0 );
  BOOST_CHECK_EQUAL( summary.nde, 0 );
  BOOST_CHECK_EQUAL( summary.ncoinc, 0 );
  BOOST_CHECK_EQUAL( summary.nrandsum, 0 );
  
  
  // Check if we dont want anything, we dont get anything.
  input.m_input_txt = "U238";
  input.m_age = "20 y";
  input.m_showGammas = false;
  input.m_showXrays = false;
  BOOST_REQUIRE_NO_THROW( ref_lines = ReferenceLineInfo::generateRefLineInfo(input) );
  BOOST_REQUIRE_MESSAGE( ref_lines, "Ref lines for '" << input.m_input_txt << "' should not be null");
  BOOST_CHECK( ref_lines->m_validity == ReferenceLineInfo::InputValidity::Valid );
  BOOST_CHECK( ref_lines->m_source_type == ReferenceLineInfo::SourceType::Nuclide );
  
  summary = get_part_summary( ref_lines->m_ref_lines );
  
  BOOST_CHECK_EQUAL( summary.ngamma, 0 );
  BOOST_CHECK_EQUAL( summary.nxray, 0 );
  BOOST_CHECK_EQUAL( summary.nalpha, 0 );
  BOOST_CHECK_EQUAL( summary.nbeta, 0 );
  BOOST_CHECK_EQUAL( summary.nse, 0 );
  BOOST_CHECK_EQUAL( summary.nde, 0 );
  BOOST_CHECK_EQUAL( summary.ncoinc, 0 );
  BOOST_CHECK_EQUAL( summary.nrandsum, 0 );
}//BOOST_AUTO_TEST_CASE( basicRefLineTest )


BOOST_AUTO_TEST_CASE( testFissionSourceParsing )
{
  SetDataDirs::set_data_dir();

  const SandiaDecay::Nuclide *nuc = nullptr;
  FissionType type = FissionType::Thermal;
  double buildup = -1.0;

  BOOST_REQUIRE( parse_fission_source_text( "Fission U238 Fast, 1y buildup", nuc, type, buildup ) );
  BOOST_REQUIRE( nuc );
  BOOST_CHECK_EQUAL( nuc->symbol, "U238" );
  BOOST_CHECK( type == FissionType::Fast );
  BOOST_CHECK_CLOSE( buildup, PhysicalUnits::stringToTimeDuration("1y"), 1.0E-6 );

  BOOST_REQUIRE( parse_fission_source_text( "Fission Pu239 14 MeV, 3 days buildup", nuc, type, buildup ) );
  BOOST_CHECK_EQUAL( nuc->symbol, "Pu239" );
  BOOST_CHECK( type == FissionType::FourteenMeV );
  BOOST_CHECK_CLOSE( buildup, 3.0*24.0*3600.0*PhysicalUnits::second, 1.0E-6 );

  BOOST_REQUIRE( parse_fission_source_text( "Cf252 + Spontaneous Fission", nuc, type, buildup ) );
  BOOST_CHECK_EQUAL( nuc->symbol, "Cf252" );
  BOOST_CHECK( type == FissionType::Spontaneous );
  BOOST_CHECK_EQUAL( buildup, 0.0 );

  BOOST_REQUIRE( parse_fission_source_text( "Fission U235 Thermal", nuc, type, buildup ) );
  BOOST_CHECK( type == FissionType::Thermal );
  BOOST_CHECK_EQUAL( buildup, 0.0 ); //caller picks a default

  BOOST_CHECK( !parse_fission_source_text( "U235", nuc, type, buildup ) );
  BOOST_CHECK( !parse_fission_source_text( "Fission U235", nuc, type, buildup ) );
  BOOST_CHECK( !parse_fission_source_text( "Fission Thermal", nuc, type, buildup ) );

  // The reference-line path should still produce fission lines, with normalized input text
  RefLineInput input;
  input.m_input_txt = "Fission U235 Thermal";
  input.m_age = "1 day";
  input.m_showGammas = true;
  std::shared_ptr<ReferenceLineInfo> ref_lines;
  BOOST_REQUIRE_NO_THROW( ref_lines = ReferenceLineInfo::generateRefLineInfo(input) );
  BOOST_REQUIRE( ref_lines );
  BOOST_CHECK( ref_lines->m_validity == ReferenceLineInfo::InputValidity::Valid );
  BOOST_CHECK( ref_lines->m_source_type == ReferenceLineInfo::SourceType::FissionRefLines );
  BOOST_CHECK_EQUAL( ref_lines->m_input.m_input_txt, "Fission U235 Thermal 1d buildup" );
  BOOST_CHECK( !ref_lines->m_ref_lines.empty() );

  input.m_input_txt = "Fission U235 Sideways";
  BOOST_REQUIRE_NO_THROW( ref_lines = ReferenceLineInfo::generateRefLineInfo(input) );
  BOOST_CHECK( ref_lines->m_validity == ReferenceLineInfo::InputValidity::InvalidSource );

  // fission_photons directly
  const SandiaDecay::SandiaDecayDataBase *db = DecayDataBaseServer::database();
  std::shared_ptr<const std::vector<FissionLine>> lines;
  BOOST_REQUIRE_NO_THROW( lines = fission_photons( db->nuclide("U235"), FissionType::Thermal,
                                                     3600.0*PhysicalUnits::second, 24.0*3600.0*PhysicalUnits::second ) );
  BOOST_REQUIRE( lines && !lines->empty() );
  for( size_t i = 1; i < lines->size(); ++i )
    BOOST_CHECK_LE( (*lines)[i-1].energy, (*lines)[i].energy );
}//BOOST_AUTO_TEST_CASE( testFissionSourceParsing )


BOOST_AUTO_TEST_CASE( testReaction )
{
  SetDataDirs::set_data_dir();
  
  RefLineInput input;
  input.m_input_txt = "Fe(n,g)";
  input.m_showGammas = true;
  input.m_showXrays = true;
  
  std::shared_ptr<ReferenceLineInfo> ref_lines;
  BOOST_REQUIRE_NO_THROW( ref_lines = ReferenceLineInfo::generateRefLineInfo(input) );
  BOOST_REQUIRE_MESSAGE( ref_lines, "Ref lines for '" << input.m_input_txt << "' should not be null");
  BOOST_CHECK( ref_lines->m_validity == ReferenceLineInfo::InputValidity::Valid );
  BOOST_CHECK( ref_lines->m_source_type == ReferenceLineInfo::SourceType::Reaction );
  BOOST_CHECK( !ref_lines->m_reactions.empty() );
  BOOST_CHECK( !ref_lines->m_element );
  BOOST_CHECK( !ref_lines->m_nuclide );
  BOOST_CHECK( !ref_lines->m_has_coincidences );
  BOOST_CHECK_EQUAL( ref_lines->m_input.m_input_txt, "Fe(n,g)" );
  BOOST_CHECK_EQUAL( ref_lines->m_input.m_age, "" );
  check_most_input_same( input, ref_lines->m_input );
  
  
  NumPartSum summary = get_part_summary( ref_lines->m_ref_lines );
  
  BOOST_CHECK_GT( summary.ngamma, 1 );
  BOOST_CHECK_EQUAL( summary.nxray, 0 );
  BOOST_CHECK_EQUAL( summary.nalpha, 0 );
  BOOST_CHECK_EQUAL( summary.nbeta, 0 );
  BOOST_CHECK_EQUAL( summary.nse, 0 );
  BOOST_CHECK_EQUAL( summary.nde, 0 );
  BOOST_CHECK_EQUAL( summary.ncoinc, 0 );
  BOOST_CHECK_EQUAL( summary.nrandsum, 0 );
  
  check_largest_line( 7631.13, ReferenceLineInfo::RefLine::Particle::Gamma,
                     ReferenceLineInfo::RefLine::RefGammaType::Normal,
                     ref_lines->m_ref_lines );
}//BOOST_AUTO_TEST_CASE( testReaction )


BOOST_AUTO_TEST_CASE( testXRay )
{
  SetDataDirs::set_data_dir();
  
  RefLineInput input;
  input.m_input_txt = "Pb";
  input.m_showGammas = true;
  input.m_showXrays = true;
  
  std::shared_ptr<ReferenceLineInfo> ref_lines;
  BOOST_REQUIRE_NO_THROW( ref_lines = ReferenceLineInfo::generateRefLineInfo(input) );
  BOOST_REQUIRE_MESSAGE( ref_lines, "Ref lines for '" << input.m_input_txt << "' should not be null");
  BOOST_CHECK( ref_lines->m_validity == ReferenceLineInfo::InputValidity::Valid );
  BOOST_CHECK( ref_lines->m_source_type == ReferenceLineInfo::SourceType::FluorescenceXray );
  BOOST_CHECK( ref_lines->m_reactions.empty() );
  BOOST_CHECK( ref_lines->m_element );
  BOOST_CHECK( !ref_lines->m_nuclide );
  BOOST_CHECK( !ref_lines->m_has_coincidences );
  BOOST_CHECK_EQUAL( ref_lines->m_input.m_input_txt, "Pb" );
  BOOST_CHECK_EQUAL( ref_lines->m_input.m_age, "" );
  check_most_input_same( input, ref_lines->m_input );
  
  
  NumPartSum summary = get_part_summary( ref_lines->m_ref_lines );
  
  BOOST_CHECK_EQUAL( summary.ngamma, 0 );
  BOOST_CHECK_GT( summary.nxray, 1 );
  BOOST_CHECK_EQUAL( summary.nalpha, 0 );
  BOOST_CHECK_EQUAL( summary.nbeta, 0 );
  BOOST_CHECK_EQUAL( summary.nse, 0 );
  BOOST_CHECK_EQUAL( summary.nde, 0 );
  BOOST_CHECK_EQUAL( summary.ncoinc, 0 );
  BOOST_CHECK_EQUAL( summary.nrandsum, 0 );
  
  check_largest_line( 75.0, ReferenceLineInfo::RefLine::Particle::Xray,
                     ReferenceLineInfo::RefLine::RefGammaType::Normal,
                     ref_lines->m_ref_lines );
  
  for( const ReferenceLineInfo::RefLine &line : ref_lines->m_ref_lines )
  {
    BOOST_CHECK( line.m_element && line.m_element->symbol == ref_lines->m_input.m_input_txt );
    BOOST_CHECK( (line.m_energy > 0) && (line.m_energy < 200) );
    BOOST_CHECK( !line.m_parent_nuclide );
    BOOST_CHECK( !line.m_reaction );
    BOOST_CHECK( !line.m_transition );
    BOOST_CHECK_EQUAL( line.m_drf_factor, 1.0 );
    BOOST_CHECK_EQUAL( line.m_shield_atten, 1.0 );
    BOOST_CHECK( line.m_particle_type == ReferenceLineInfo::RefLine::Particle::Xray );
    BOOST_CHECK( line.m_source_type == ReferenceLineInfo::RefLine::RefGammaType::Normal );
    BOOST_CHECK_GE( line.m_normalized_intensity, 0.0 );
    BOOST_CHECK_LE( line.m_normalized_intensity, 1.00001 );
  }

  // The data carries no fluorescence x-rays below 10 keV, so the elements whose whole K series is
  //  under that cut have no x-ray lines at all.  Those must be rejected outright rather than
  //  accepted into an empty reference-line set, which would just look like a broken display.
  const SandiaDecay::SandiaDecayDataBase * const decay_db = DecayDataBaseServer::database();
  BOOST_REQUIRE_MESSAGE( decay_db, "Error initing SandiaDecayDataBase" );

  for( const char * const sym : { "Sc", "Ti", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn" } )
  {
    const SandiaDecay::Element * const el = decay_db->element( sym );
    BOOST_REQUIRE_MESSAGE( el, "No element '" << sym << "' in the database" );
    BOOST_CHECK_MESSAGE( el->xrays.empty(),
                         sym << " unexpectedly has fluorescence x-rays; if the sub-10 keV cut in"
                         " the decay data changed, this test and the rejection in"
                         " ReferenceLineInfo.cpp need revisiting" );

    RefLineInput el_input;
    el_input.m_input_txt = sym;
    el_input.m_showXrays = true;

    std::shared_ptr<ReferenceLineInfo> el_lines;
    BOOST_REQUIRE_NO_THROW( el_lines = ReferenceLineInfo::generateRefLineInfo( el_input ) );
    BOOST_REQUIRE( el_lines );
    BOOST_CHECK_MESSAGE( el_lines->m_validity == ReferenceLineInfo::InputValidity::InvalidSource,
                         sym << " has no x-rays, so it should not be accepted as a source" );
    BOOST_CHECK_MESSAGE( !el_lines->m_input_warnings.empty(),
                         sym << " was rejected without saying why" );
  }//for( elements whose x-rays are all below the 10 keV cut )

  // ...while an isotope of one of those elements is still a perfectly good nuclide source.
  {
    RefLineInput fe59;
    fe59.m_input_txt = "Fe59";
    fe59.m_showGammas = true;
    std::shared_ptr<ReferenceLineInfo> fe59_lines;
    BOOST_REQUIRE_NO_THROW( fe59_lines = ReferenceLineInfo::generateRefLineInfo( fe59 ) );
    BOOST_REQUIRE( fe59_lines );
    BOOST_CHECK( fe59_lines->m_validity == ReferenceLineInfo::InputValidity::Valid );
    BOOST_CHECK( fe59_lines->m_nuclide && (fe59_lines->m_nuclide->symbol == "Fe59") );
  }
}//BOOST_AUTO_TEST_CASE( testXRay )


// The K x-rays per decay Reference Photopeaks shows for nuclides whose x-rays SandiaDecay's old "first transition
//  into a daughter element only" de-duplication dropped (I-123, In-111 and Se-75 list a tiny branch to a daughter
//  isomer first), that had none (Cs-131), or whose 2019 data repeated a daughter isomer's IT x-rays on the parent
//  (Mo-99, Cd-109, Bi-207: these three, and Cs-131, fail if the pre-2026-12 data is read without the de-dup).
//  Expected values are IAEA LiveChart / ENSDF, K lines >= 10 keV, of the parent's own decay (age 0: no daughter
//  isomer yet).
BOOST_AUTO_TEST_CASE( testNuclideXrayYields )
{
  SetDataDirs::set_data_dir();

  struct Expect { const char *nuc; double lo_keV, hi_keV, k_per_decay, ka1_keV, ka1_per_decay, tol; };
  const Expect expectations[] = {
    { "I123",  26.0, 33.0, 0.8646, 27.472, 0.4586, 0.05 },  //Te K
    { "In111", 22.0, 27.0, 0.8250, 23.174, 0.4433, 0.05 },  //Cd K
    { "Se75",  10.0, 12.0, 0.5624, 10.544, 0.3210, 0.05 },  //As K
    { "Cs131", 29.0, 35.0, 0.7405, 29.782, 0.3901, 0.05 },  //Xe K
    { "Kr83m", 12.0, 15.0, 0.1617, 12.651, 0.0907, 0.10 },  //Kr K from the 41.6 keV IT (library 6-8 % above ENSDF)
    { "Mo99",  17.0, 21.5, 0.0325, 18.367, 0.01771, 0.15 }, //Tc K of Mo-99's own decay (Tc-99m's are on Tc-99m)
    { "Cd109", 21.0, 26.0, 0.6760, 22.163, 0.3623, 0.05 },  //Ag K of the EC (ENDF 0.680; Ag-109m's are on Ag-109m)
    { "Bi207", 72.0, 88.0, 0.6642, 74.969, 0.3256, 0.05 }   //Pb K of the EC (IAEA/ENDF less Pb-207m's IT x-rays)
  };

  for( const Expect &expect : expectations )
  {
    RefLineInput input;
    input.m_input_txt = expect.nuc;
    input.m_age = "0 s";
    input.m_lower_br_cutt_off = 0.0;
    input.m_promptLinesOnly = false;
    input.m_showGammas = true;
    input.m_showXrays = true;
    input.m_showAlphas = false;
    input.m_showBetas = false;
    input.m_showCascades = false;

    std::shared_ptr<ReferenceLineInfo> ref_lines;
    BOOST_REQUIRE_NO_THROW( ref_lines = ReferenceLineInfo::generateRefLineInfo(input) );
    BOOST_REQUIRE( ref_lines && ref_lines->m_nuclide );

    double k_sum = 0.0, ka1 = -1.0;
    for( const ReferenceLineInfo::RefLine &line : ref_lines->m_ref_lines )
    {
      if( line.m_particle_type != ReferenceLineInfo::RefLine::Particle::Xray )
        continue;
      if( (line.m_energy >= expect.lo_keV) && (line.m_energy <= expect.hi_keV) )
        k_sum += line.m_decay_intensity;
      if( fabs(line.m_energy - expect.ka1_keV) < 0.01 )
      {
        BOOST_CHECK_MESSAGE( ka1 < 0.0, expect.nuc << ": more than one K-alpha1 line" );
        ka1 = line.m_decay_intensity;
      }
    }//for( const ReferenceLineInfo::RefLine &line : ref_lines->m_ref_lines )

    BOOST_CHECK_MESSAGE( fabs(k_sum - expect.k_per_decay) <= expect.tol*expect.k_per_decay,
                         expect.nuc << ": " << k_sum << " K x-rays per decay, ENSDF " << expect.k_per_decay );
    BOOST_CHECK_MESSAGE( fabs(ka1 - expect.ka1_per_decay) <= expect.tol*expect.ka1_per_decay,
                         expect.nuc << ": K-alpha1 " << ka1 << " per decay, ENSDF " << expect.ka1_per_decay );
  }//for( const Expect &expect : expectations )
}//BOOST_AUTO_TEST_CASE( testNuclideXrayYields )


BOOST_AUTO_TEST_CASE( testCustomEnergy )
{
  SetDataDirs::set_data_dir();
  
  RefLineInput input;
  input.m_input_txt = "511 keV";
  input.m_showGammas = true;
  input.m_showXrays = true;
  
  std::shared_ptr<ReferenceLineInfo> ref_lines;
  BOOST_REQUIRE_NO_THROW( ref_lines = ReferenceLineInfo::generateRefLineInfo(input) );
  BOOST_REQUIRE_MESSAGE( ref_lines, "Ref lines for '" << input.m_input_txt << "' should not be null");
  BOOST_CHECK( ref_lines->m_validity == ReferenceLineInfo::InputValidity::Valid );
  BOOST_CHECK( ref_lines->m_source_type == ReferenceLineInfo::SourceType::CustomEnergy );
  BOOST_CHECK( ref_lines->m_reactions.empty() );
  BOOST_CHECK( !ref_lines->m_element );
  BOOST_CHECK( !ref_lines->m_nuclide );
  BOOST_CHECK( !ref_lines->m_has_coincidences );
  BOOST_CHECK_EQUAL( ref_lines->m_input.m_input_txt, "511 keV" );
  BOOST_CHECK_EQUAL( ref_lines->m_input.m_age, "" );
  check_most_input_same( input, ref_lines->m_input );
  
  
  NumPartSum summary = get_part_summary( ref_lines->m_ref_lines );
  
  BOOST_CHECK_EQUAL( summary.ngamma, 1 );
  BOOST_CHECK_EQUAL( summary.nxray, 0 );
  BOOST_CHECK_EQUAL( summary.nalpha, 0 );
  BOOST_CHECK_EQUAL( summary.nbeta, 0 );
  BOOST_CHECK_EQUAL( summary.nse, 0 );
  BOOST_CHECK_EQUAL( summary.nde, 0 );
  BOOST_CHECK_EQUAL( summary.ncoinc, 0 );
  BOOST_CHECK_EQUAL( summary.nrandsum, 0 );
  
  check_largest_line( 511, ReferenceLineInfo::RefLine::Particle::Gamma,
                     ReferenceLineInfo::RefLine::RefGammaType::Normal,
                     ref_lines->m_ref_lines );
  
  BOOST_REQUIRE_MESSAGE( ref_lines->m_ref_lines.size() == 1,
                        "We expect exactly 1 ref line from custom energy input" );
  
  BOOST_CHECK( ref_lines->m_ref_lines[0].m_source_type == ReferenceLineInfo::RefLine::RefGammaType::Normal );
  
  for( const ReferenceLineInfo::RefLine &line : ref_lines->m_ref_lines )
  {
    BOOST_CHECK( !line.m_element );
    BOOST_CHECK( fabs(line.m_energy - 511) < 0.0001 );
    BOOST_CHECK( !line.m_parent_nuclide );
    BOOST_CHECK( !line.m_reaction );
    BOOST_CHECK( !line.m_transition );
    BOOST_CHECK_EQUAL( line.m_drf_factor, 1.0 );
    BOOST_CHECK_EQUAL( line.m_shield_atten, 1.0 );
    BOOST_CHECK( line.m_particle_type == ReferenceLineInfo::RefLine::Particle::Gamma );
    BOOST_CHECK( line.m_source_type == ReferenceLineInfo::RefLine::RefGammaType::Normal );
    BOOST_CHECK_GE( line.m_normalized_intensity, 0.0 );
    BOOST_CHECK_LE( line.m_normalized_intensity, 1.00001 );
  }
}//BOOST_AUTO_TEST_CASE( testCustomEnergy )


BOOST_AUTO_TEST_CASE( testBackground )
{
  SetDataDirs::set_data_dir();
  
  RefLineInput input;
  input.m_input_txt = "Background";
  input.m_showGammas = true;
  input.m_showXrays = true;
  
  std::shared_ptr<ReferenceLineInfo> ref_lines;
  BOOST_REQUIRE_NO_THROW( ref_lines = ReferenceLineInfo::generateRefLineInfo(input) );
  BOOST_REQUIRE_MESSAGE( ref_lines, "Ref lines for '" << input.m_input_txt << "' should not be null");
  BOOST_CHECK( ref_lines->m_validity == ReferenceLineInfo::InputValidity::Valid );
  BOOST_CHECK( ref_lines->m_source_type == ReferenceLineInfo::SourceType::Background );
  BOOST_CHECK( ref_lines->m_reactions.empty() );
  BOOST_CHECK( !ref_lines->m_element );
  BOOST_CHECK( !ref_lines->m_nuclide );
  BOOST_CHECK( !ref_lines->m_has_coincidences );
  BOOST_CHECK_EQUAL( ref_lines->m_input.m_input_txt, "background" );
  BOOST_CHECK_EQUAL( ref_lines->m_input.m_age, "" );
  check_most_input_same( input, ref_lines->m_input );
  
  // We will just make sure we get some lines - wont be too detailed.
  NumPartSum summary = get_part_summary( ref_lines->m_ref_lines );
  
  BOOST_CHECK_GT( summary.ngamma, 50 ); //should be 77
  BOOST_CHECK_GT( summary.nxray, 5 );   //should be 12
  BOOST_CHECK_EQUAL( summary.nalpha, 0 );
  BOOST_CHECK_EQUAL( summary.nbeta, 0 );
  BOOST_CHECK_GE( summary.nse, 1 );  //should be 1
  BOOST_CHECK_GE( summary.nde, 1 );  //should be 1
  BOOST_CHECK_EQUAL( summary.ncoinc, 0 );
  BOOST_CHECK_EQUAL( summary.nrandsum, 0 );
}//BOOST_AUTO_TEST_CASE( testBackground )


BOOST_AUTO_TEST_CASE( testDrfEffect )
{
  SetDataDirs::set_data_dir();
  
  // Init a generic DRF, to make sure it gets applied
  const string drf_dir = SpecUtils::append_path( SetDataDirs::sm_static_data_dir, "GenericGadrasDetectors/HPGe 10%/" );
  BOOST_CHECK_MESSAGE( SpecUtils::is_directory(drf_dir), "Default DRF somehow missing? '" << drf_dir << "'" );
  std::shared_ptr<DetectorPeakResponse> drf;
  BOOST_REQUIRE_NO_THROW( drf = DrfSelect::initAGadrasDetectorFromDirectory(drf_dir) );
  BOOST_REQUIRE_MESSAGE( drf, "Default DRF somehow missing? '" << drf_dir << "'" );
  
  RefLineInput input;
  input.m_input_txt = "Co60";
  input.m_showGammas = true;
  
  std::shared_ptr<ReferenceLineInfo> ref_lines;
  BOOST_REQUIRE_NO_THROW( ref_lines = ReferenceLineInfo::generateRefLineInfo(input) );
  BOOST_REQUIRE_MESSAGE( ref_lines, "Ref lines for '" << input.m_input_txt << "' should not be null");
  check_most_input_same( input, ref_lines->m_input );
  
  // With no DRF, the 1332 keV line is the largest.
  check_largest_line( 1332.49,
                      ReferenceLineInfo::RefLine::Particle::Gamma,
                      ReferenceLineInfo::RefLine::RefGammaType::Normal,
                     ref_lines->m_ref_lines );

  // With a DRF, the 1173.23 line becomes largest
  input.m_detector_name = drf->name();
  input.m_det_intrinsic_eff = drf->farFieldIntrinsicEfficiencyFcn();
  BOOST_REQUIRE_NO_THROW( ref_lines = ReferenceLineInfo::generateRefLineInfo(input) );
  BOOST_REQUIRE_MESSAGE( ref_lines, "Ref lines for '" << input.m_input_txt << "' should not be null");
  check_most_input_same( input, ref_lines->m_input );
  
  check_largest_line( 1173.23,
                     ReferenceLineInfo::RefLine::Particle::Gamma,
                     ReferenceLineInfo::RefLine::RefGammaType::Normal,
                     ref_lines->m_ref_lines );
  
  // TODO: go through and check the DRF values are getting applied correctly
}//BOOST_AUTO_TEST_CASE( testDrfEffect )


BOOST_AUTO_TEST_CASE( testShieldingEffect )
{
  SetDataDirs::set_data_dir();
  
  // We will do a basic sanity check that shielding is actually getting aplied
  const SandiaDecay::SandiaDecayDataBase *db = DecayDataBaseServer::database();
  BOOST_REQUIRE( db );
  BOOST_REQUIRE_NO_THROW( MaterialDB::initialize() );
  BOOST_REQUIRE( MaterialDB::initialized() );
  
  
  RefLineInput input;
  input.m_input_txt = "U238";
  input.m_age = "20 y";
  
  input.m_showGammas = true;
  input.m_showXrays = true;

  std::shared_ptr<ReferenceLineInfo> ref_lines;
  BOOST_REQUIRE_NO_THROW( ref_lines = ReferenceLineInfo::generateRefLineInfo(input) );
  BOOST_REQUIRE_MESSAGE( ref_lines, "Ref lines for '" << input.m_input_txt << "' should not be null");
  BOOST_CHECK( ref_lines->m_validity == ReferenceLineInfo::InputValidity::Valid );
  BOOST_CHECK( ref_lines->m_source_type == ReferenceLineInfo::SourceType::Nuclide );
  BOOST_CHECK( ref_lines->m_nuclide && (ref_lines->m_nuclide->symbol == "U238") );
  check_most_input_same( input, ref_lines->m_input );
  
  check_largest_line( 63.29,
                    ReferenceLineInfo::RefLine::Particle::Gamma,
                    ReferenceLineInfo::RefLine::RefGammaType::Normal,
                    ref_lines->m_ref_lines );
  
  input.m_shielding_name = "Pb (lead)";
  input.m_shielding_thickness = "1 cm";
  input.m_shielding_an = "";
  input.m_shielding_ad = "";
  input.m_shielding_att = nullptr;
  
  BOOST_REQUIRE_NO_THROW( input.setShieldingAttFcn() );
  BOOST_REQUIRE_NO_THROW( ref_lines = ReferenceLineInfo::generateRefLineInfo(input) );
  BOOST_REQUIRE_MESSAGE( ref_lines, "Ref lines for '" << input.m_input_txt << "' should not be null");
  BOOST_CHECK( ref_lines->m_validity == ReferenceLineInfo::InputValidity::Valid );
  
  check_largest_line( 1000.99,
                     ReferenceLineInfo::RefLine::Particle::Gamma,
                     ReferenceLineInfo::RefLine::RefGammaType::Normal,
                     ref_lines->m_ref_lines );
  
  // TODO: go through and check the attenuation gets applied correctly
}//BOOST_AUTO_TEST_CASE( testShieldingEffect )


BOOST_AUTO_TEST_CASE( testAge )
{
  SetDataDirs::set_data_dir();
  
  RefLineInput input;
  input.m_input_txt = "U238";
  input.m_age = "0 y";
  
  input.m_showGammas = true;
  input.m_showXrays = true;
  
  std::shared_ptr<ReferenceLineInfo> ref_lines;
  BOOST_REQUIRE_NO_THROW( ref_lines = ReferenceLineInfo::generateRefLineInfo(input) );
  BOOST_REQUIRE_MESSAGE( ref_lines, "Ref lines for '" << input.m_input_txt << "' should not be null");
  BOOST_CHECK( ref_lines->m_validity == ReferenceLineInfo::InputValidity::Valid );
  BOOST_CHECK( ref_lines->m_source_type == ReferenceLineInfo::SourceType::Nuclide );
  BOOST_CHECK( ref_lines->m_nuclide && (ref_lines->m_nuclide->symbol == "U238") );
  check_most_input_same( input, ref_lines->m_input );
  
  check_largest_line( 49.55,
                     ReferenceLineInfo::RefLine::Particle::Gamma,
                     ReferenceLineInfo::RefLine::RefGammaType::Normal,
                     ref_lines->m_ref_lines );
  
  
  input.m_age = "20 y";
  BOOST_REQUIRE_NO_THROW( ref_lines = ReferenceLineInfo::generateRefLineInfo(input) );
  BOOST_REQUIRE_MESSAGE( ref_lines, "Ref lines for '" << input.m_input_txt << "' should not be null");
  BOOST_CHECK( ref_lines->m_validity == ReferenceLineInfo::InputValidity::Valid );
  check_largest_line( 63.29,
                     ReferenceLineInfo::RefLine::Particle::Gamma,
                     ReferenceLineInfo::RefLine::RefGammaType::Normal,
                     ref_lines->m_ref_lines );
  
  input.m_age = "1 HL";
  BOOST_REQUIRE_NO_THROW( ref_lines = ReferenceLineInfo::generateRefLineInfo(input) );
  BOOST_REQUIRE_MESSAGE( ref_lines, "Ref lines for '" << input.m_input_txt << "' should not be null");
  BOOST_CHECK( ref_lines->m_validity == ReferenceLineInfo::InputValidity::Valid );
  check_largest_line( 609.31,
                     ReferenceLineInfo::RefLine::Particle::Gamma,
                     ReferenceLineInfo::RefLine::RefGammaType::Normal,
                     ref_lines->m_ref_lines );
}//BOOST_AUTO_TEST_CASE( testAge )



BOOST_AUTO_TEST_CASE( testCascade )
{
  SetDataDirs::set_data_dir();
  
  RefLineInput input;
  input.m_input_txt = "U238";
  input.m_age = "20 y";
  
  // Check we can get cascades with gammas/x-rays
  input.m_showGammas = true;
  input.m_showXrays = true;
  input.m_showCascades = true;
  set_example_summing_detector( input, 2.54*PhysicalUnits::cm );
  
  std::shared_ptr<ReferenceLineInfo> ref_lines;
  BOOST_REQUIRE_NO_THROW( ref_lines = ReferenceLineInfo::generateRefLineInfo(input) );
  BOOST_REQUIRE_MESSAGE( ref_lines, "Ref lines for '" << input.m_input_txt << "' should not be null");
  BOOST_CHECK( ref_lines->m_validity == ReferenceLineInfo::InputValidity::Valid );
  BOOST_CHECK( ref_lines->m_source_type == ReferenceLineInfo::SourceType::Nuclide );
  BOOST_CHECK( ref_lines->m_nuclide && (ref_lines->m_nuclide->symbol == "U238") );
  check_most_input_same( input, ref_lines->m_input );
  
  
  NumPartSum summary = get_part_summary( ref_lines->m_ref_lines );
  
  BOOST_CHECK_GT( summary.ngamma, 100 );
  BOOST_CHECK_GT( summary.nxray, 50 );
  BOOST_CHECK_EQUAL( summary.nalpha, 0 );
  BOOST_CHECK_EQUAL( summary.nbeta, 0 );
  BOOST_CHECK_EQUAL( summary.nse, 0 );
  BOOST_CHECK_EQUAL( summary.nde, 0 );
  BOOST_CHECK_GT( summary.ncoinc, 10 );
  BOOST_CHECK_EQUAL( summary.nrandsum, 0 );
  
  
  // Check we dont get gammas/xrays if we dont want them
  input.m_showGammas = false;
  input.m_showXrays = false;
  input.m_showCascades = true;
  BOOST_REQUIRE_NO_THROW( ref_lines = ReferenceLineInfo::generateRefLineInfo(input) );
  BOOST_REQUIRE_MESSAGE( ref_lines, "Ref lines for '" << input.m_input_txt << "' should not be null");
  BOOST_CHECK( ref_lines->m_validity == ReferenceLineInfo::InputValidity::Valid );
  BOOST_CHECK( ref_lines->m_source_type == ReferenceLineInfo::SourceType::Nuclide );
  
  summary = get_part_summary( ref_lines->m_ref_lines );
  //Cascade-sum lines are typed as gammas, and with the real lines suppressed they
  //  are the only gammas left.
  BOOST_CHECK_EQUAL( summary.ngamma, summary.ncoinc );
  BOOST_CHECK_EQUAL( summary.nxray, 0 );
  BOOST_CHECK_EQUAL( summary.nalpha, 0 );
  BOOST_CHECK_EQUAL( summary.nbeta, 0 );
  BOOST_CHECK_EQUAL( summary.nse, 0 );
  BOOST_CHECK_EQUAL( summary.nde, 0 );
  BOOST_CHECK_GT( summary.ncoinc, 10 );
  BOOST_CHECK_EQUAL( summary.nrandsum, 0 );
  
  //Every sum peak must be labelled with the two (or three) lines that made it.
  for( const ReferenceLineInfo::RefLine &line : ref_lines->m_ref_lines )
  {
    if( line.m_source_type != ReferenceLineInfo::RefLine::RefGammaType::CoincidenceSumPeak )
      continue;
    BOOST_CHECK_MESSAGE( SpecUtils::istarts_with( line.m_decaystr, "Cascade sum" ),
                        "Unexpected cascade sum description: '" << line.m_decaystr << "'" );
    BOOST_CHECK_GT( line.m_decay_intensity, 0.0 );
    BOOST_CHECK_GT( line.m_energy, 10.0 );
  }
  
  // Cascade summing must not be offered, or computed, without an efficiency.
  RefLineInput no_drf = input;
  no_drf.m_do_cascade_summing = false;
  no_drf.m_summing_fep_eff = nullptr;
  no_drf.m_summing_total_eff = nullptr;
  BOOST_REQUIRE_NO_THROW( ref_lines = ReferenceLineInfo::generateRefLineInfo(no_drf) );
  BOOST_REQUIRE( ref_lines );
  BOOST_CHECK( ref_lines->m_has_coincidences );  //the option is still offered
  BOOST_CHECK_EQUAL( get_part_summary( ref_lines->m_ref_lines ).ncoinc, 0 );
  
  // TODO: check actual values, as well as check actual effects of DRF and shielding
}//BOOST_AUTO_TEST_CASE( testCascade )



BOOST_AUTO_TEST_CASE( testCascadeAnnihilation )
{
  SetDataDirs::set_data_dir();

  // Na-22's 1274.5 keV gamma has no SandiaDecay coincidences, but its positron's annihilation
  //  photons come with it, so the option is offered and the 511 + 1274.5 keV sum shows.
  RefLineInput input;
  input.m_input_txt = "Na22";
  input.m_showGammas = true;
  input.m_showXrays = true;
  input.m_showCascades = true;
  set_example_summing_detector( input, 2.54*PhysicalUnits::cm );

  std::shared_ptr<ReferenceLineInfo> ref_lines;
  BOOST_REQUIRE_NO_THROW( ref_lines = ReferenceLineInfo::generateRefLineInfo(input) );
  BOOST_REQUIRE( ref_lines && (ref_lines->m_validity == ReferenceLineInfo::InputValidity::Valid) );
  BOOST_CHECK( ref_lines->m_has_coincidences );
  BOOST_CHECK( ref_lines->m_input.m_showCascades );

  bool have_sum = false;
  for( const ReferenceLineInfo::RefLine &line : ref_lines->m_ref_lines )
  {
    have_sum = have_sum || ((line.m_source_type == ReferenceLineInfo::RefLine::RefGammaType::CoincidenceSumPeak)
                            && (fabs( line.m_energy - (510.999 + 1274.537) ) < 1.0));
  }
  BOOST_CHECK_MESSAGE( have_sum, "No Na-22 511 + 1274.5 keV cascade sum" );

  // Pure beta- emitters with gammas still offer it from their gamma coincidences, and Cs-137
  //  (one gamma, no positron) still does not
  input.m_input_txt = "Cs137";
  BOOST_REQUIRE_NO_THROW( ref_lines = ReferenceLineInfo::generateRefLineInfo(input) );
  BOOST_REQUIRE( ref_lines );
  BOOST_CHECK( !ref_lines->m_has_coincidences );
}//BOOST_AUTO_TEST_CASE( testCascadeAnnihilation )


BOOST_AUTO_TEST_CASE( testRandomSums )
{
  SetDataDirs::set_data_dir();

  const auto random_sums = []( const string &src ) -> vector<ReferenceLineInfo::RefLine> {
    RefLineInput input;
    input.m_input_txt = src;
    input.m_showGammas = true;
    input.m_showXrays = true;
    input.m_showRandomSums = true;

    std::shared_ptr<ReferenceLineInfo> ref_lines;
    BOOST_REQUIRE_NO_THROW( ref_lines = ReferenceLineInfo::generateRefLineInfo(input) );
    BOOST_REQUIRE( ref_lines && (ref_lines->m_validity == ReferenceLineInfo::InputValidity::Valid) );
    BOOST_CHECK( ref_lines->m_input.m_showRandomSums );

    vector<ReferenceLineInfo::RefLine> answer;
    for( const ReferenceLineInfo::RefLine &line : ref_lines->m_ref_lines )
    {
      if( line.m_source_type == ReferenceLineInfo::RefLine::RefGammaType::SumGammaPeak )
        answer.push_back( line );
    }
    return answer;
  };//random_sums lambda

  const auto has_sum_near = []( const vector<ReferenceLineInfo::RefLine> &sums, const double energy ) -> bool {
    for( const ReferenceLineInfo::RefLine &line : sums )
    {
      if( fabs( line.m_energy - energy ) < 0.5 )
        return true;
    }
    return false;
  };

  // Eu-152: lines from its EC and beta- branches never come together, so their sums are pile-up
  //  only; 121.8 + 244.7 keV are in cascade, so 366.5 keV is not offered.
  const vector<ReferenceLineInfo::RefLine> eu = random_sums( "Eu152" );
  BOOST_CHECK( has_sum_near( eu, 121.7817 + 344.2785 ) );
  BOOST_CHECK( has_sum_near( eu, 344.2785 + 1408.006 ) );
  BOOST_CHECK( !has_sum_near( eu, 121.7817 + 244.6974 ) );
  // Sums on one of its real lines are left out (344.3 + 344.3 on 688.7 keV, 121.8 + 121.8 next
  //  to 244.7 keV)
  BOOST_CHECK( !has_sum_near( eu, 2.0*344.2785 ) );
  BOOST_CHECK( !has_sum_near( eu, 2.0*121.7817 ) );

  // With no detector the example HPGe's efficiency weights the sums, so U-238's L x-rays (13-20
  //  keV), which barely reach a real detector, make no sums
  for( const ReferenceLineInfo::RefLine &line : random_sums( "U238" ) )
    BOOST_CHECK_MESSAGE( line.m_energy > 50.0, "U238 random sum at " << line.m_energy << " keV" );
  for( const ReferenceLineInfo::RefLine &line : eu )
  {
    BOOST_CHECK( SpecUtils::istarts_with( line.m_decaystr, "Random sum Eu152" ) );
    BOOST_CHECK( (line.m_normalized_intensity > 0.0) && (line.m_normalized_intensity <= 0.1 + 1.0E-9) );
    BOOST_CHECK_CLOSE( line.m_sum_energies[0] + line.m_sum_energies[1], line.m_energy, 1.0E-3 );
  }

  // Ba-133: 356 + 356 keV is pile-up only; 81 + 356 = 437 keV is a cascade
  const vector<ReferenceLineInfo::RefLine> ba = random_sums( "Ba133" );
  BOOST_CHECK( has_sum_near( ba, 2.0*356.0129 ) );
  BOOST_CHECK( !has_sum_near( ba, 80.9979 + 356.0129 ) );

  // Cs-137: just the self sum
  const vector<ReferenceLineInfo::RefLine> cs = random_sums( "Cs137" );
  BOOST_CHECK( has_sum_near( cs, 2.0*661.657 ) );

  // Am-241's 59.5 keV with itself: a rare cascade (98.97 keV with an L x-ray, ~0.02% of decays)
  //  lands near it, but is far too weak to matter, so it is offered
  const vector<ReferenceLineInfo::RefLine> am = random_sums( "Am241" );
  BOOST_CHECK( has_sum_near( am, 2.0*59.5409 ) );

  // The same sums whichever other lines are shown - even with neither gammas nor x-rays
  for( const pair<bool,bool> &shown : vector<pair<bool,bool>>{ {false,false}, {true,false}, {false,true} } )
  {
    RefLineInput only;
    only.m_input_txt = "Eu152";
    only.m_showGammas = shown.first;
    only.m_showXrays = shown.second;
    only.m_showRandomSums = true;
    std::shared_ptr<ReferenceLineInfo> only_lines;
    BOOST_REQUIRE_NO_THROW( only_lines = ReferenceLineInfo::generateRefLineInfo(only) );
    BOOST_REQUIRE( only_lines );
    size_t nsums = 0, nother_photons = 0;
    for( const ReferenceLineInfo::RefLine &line : only_lines->m_ref_lines )
    {
      if( line.m_source_type == ReferenceLineInfo::RefLine::RefGammaType::SumGammaPeak )
      {
        nsums += 1;
        BOOST_CHECK( has_sum_near( eu, line.m_energy ) );
      }else if( line.m_particle_type == ReferenceLineInfo::RefLine::Particle::Gamma )
      {
        nother_photons += !shown.first;
      }else if( line.m_particle_type == ReferenceLineInfo::RefLine::Particle::Xray )
      {
        nother_photons += !shown.second;
      }
    }//for( const ReferenceLineInfo::RefLine &line : only_lines->m_ref_lines )
    BOOST_CHECK_EQUAL( nsums, eu.size() );
    BOOST_CHECK_EQUAL( nother_photons, 0 );   //only the kinds asked for
  }//for( which other lines are shown )

  // Off by default
  RefLineInput input;
  input.m_input_txt = "Eu152";
  input.m_showGammas = true;
  std::shared_ptr<ReferenceLineInfo> ref_lines;
  BOOST_REQUIRE_NO_THROW( ref_lines = ReferenceLineInfo::generateRefLineInfo(input) );
  BOOST_REQUIRE( ref_lines );
  BOOST_CHECK_EQUAL( get_part_summary( ref_lines->m_ref_lines ).nrandsum, 0 );

  // Not for an element's x-rays
  input.m_input_txt = "Pb";
  input.m_showRandomSums = true;
  BOOST_REQUIRE_NO_THROW( ref_lines = ReferenceLineInfo::generateRefLineInfo(input) );
  BOOST_REQUIRE( ref_lines );
  BOOST_CHECK( !ref_lines->m_input.m_showRandomSums );
  BOOST_CHECK_EQUAL( get_part_summary( ref_lines->m_ref_lines ).nrandsum, 0 );
}//BOOST_AUTO_TEST_CASE( testRandomSums )



BOOST_AUTO_TEST_CASE( testSerialization )
{
  SetDataDirs::set_data_dir();
  
  RefLineInput input;
  input.m_input_txt = "Cs137";
  input.m_age = "4 y";
  input.m_color = Wt::WColor("red");
  input.m_lower_br_cutt_off = 0.1;
  input.m_promptLinesOnly = false;
  
  input.m_showGammas = true;
  input.m_showXrays = true;
  input.m_showAlphas = false;
  input.m_showBetas = false;
  input.m_showCascades = true;
  input.m_showRandomSums = true;
  
  input.m_detector_name = "";
  input.m_det_intrinsic_eff = nullptr;
  
  input.m_shielding_name = "Pb (iron)";
  input.m_shielding_thickness = "1 cm";
  input.m_shielding_an = "";
  input.m_shielding_ad = "";
  input.m_shielding_att = nullptr;
  
  auto check_serialization = []( const RefLineInput &lhs ){
    rapidxml::xml_document<char> doc;
    BOOST_REQUIRE_NO_THROW( lhs.serialize( &doc ) );
    
    RefLineInput rhs;
    BOOST_REQUIRE_NO_THROW( rhs.deSerialize( doc.first_node() ) );
    
    check_most_input_same( lhs, rhs );
    BOOST_CHECK_EQUAL( lhs.m_input_txt, rhs.m_input_txt );
    BOOST_CHECK_EQUAL( lhs.m_age, rhs.m_age );
  };//check_serialization lambda
  
  check_serialization( input );
  
  
  input.m_lower_br_cutt_off = 0.0;
  input.m_shielding_name = "";
  input.m_shielding_thickness = "";
  input.m_shielding_an = "26";
  input.m_shielding_ad = "10";
  
  check_serialization( input );
}//BOOST_AUTO_TEST_CASE( testSerialization )


BOOST_AUTO_TEST_CASE( testMajorLines )
{
  SetDataDirs::set_data_dir();
  
  RefLineInput input;
  input.m_input_txt = "Co60";
  input.m_age = "20 y";
  input.m_showGammas = true;
  input.m_showXrays = true;
  
  std::shared_ptr<ReferenceLineInfo> ref_lines;
  BOOST_REQUIRE_NO_THROW( ref_lines = ReferenceLineInfo::generateRefLineInfo(input) );
  BOOST_REQUIRE_MESSAGE( ref_lines, "Ref lines for '" << input.m_input_txt << "' should not be null");
  BOOST_CHECK( ref_lines->m_validity == ReferenceLineInfo::InputValidity::Valid );
  
  // Check that the 1173.228 and 1332.4919 keV lines are marked as major
  bool found_1173_major = false;
  bool found_1332_major = false;
  size_t total_major_lines = 0;
  
  for( const ReferenceLineInfo::RefLine &line : ref_lines->m_ref_lines )
  {
    if( line.m_major_line )
    {
      total_major_lines++;
      
      if( std::abs(line.m_energy - 1173.228) < 0.1 )
        found_1173_major = true;
      else if( std::abs(line.m_energy - 1332.4919) < 0.1 )
        found_1332_major = true;
    }
  }
  
  BOOST_CHECK_MESSAGE( found_1173_major, "1173.228 keV line should be marked as major" );
  BOOST_CHECK_MESSAGE( found_1332_major, "1332.4919 keV line should be marked as major" );
  BOOST_CHECK_MESSAGE( total_major_lines == 2, 
                      "Only the two main Co60 gamma lines should be major, found " << total_major_lines );
  
  // Check JSON serialization includes major field for these two lines
  std::string json;
  BOOST_REQUIRE_NO_THROW( ref_lines->toJson(json) );
  
  // Validate JSON is parseable
  nlohmann::json parsed_json;
  BOOST_REQUIRE_NO_THROW( parsed_json = nlohmann::json::parse(json) );
  BOOST_CHECK_MESSAGE( parsed_json.is_object(), "Generated JSON should be a valid object" );
  
  // Check that the JSON contains a "lines" array
  BOOST_REQUIRE_MESSAGE( parsed_json.contains("lines"), "JSON should contain 'lines' array" );
  BOOST_REQUIRE_MESSAGE( parsed_json["lines"].is_array(), "JSON 'lines' should be an array" );
  
  // Count major lines in the parsed JSON and verify they match expected energies
  size_t json_major_count = 0;
  bool found_1173_in_json = false;
  bool found_1332_in_json = false;
  
  for( const auto& line : parsed_json["lines"] )
  {
    if( line.contains("major") && line["major"] == 1 )
    {
      json_major_count++;
      
      // Check if this major line corresponds to our expected energies
      if( line.contains("e") )
      {
        double energy = line["e"];
        if( std::abs(energy - 1173.228) < 0.1 )
          found_1173_in_json = true;
        else if( std::abs(energy - 1332.4919) < 0.1 )
          found_1332_in_json = true;
      }
    }
  }
  
  BOOST_CHECK_EQUAL( json_major_count, 2 );
  BOOST_CHECK_MESSAGE( found_1173_in_json, "1173.228 keV line should be marked as major in JSON" );
  BOOST_CHECK_MESSAGE( found_1332_in_json, "1332.4919 keV line should be marked as major in JSON" );
  
  
  // Test with custom energy (single line should be marked as major due to intensity)
  input.m_input_txt = "511 keV";
  input.m_age = "";
  BOOST_REQUIRE_NO_THROW( ref_lines = ReferenceLineInfo::generateRefLineInfo(input) );
  BOOST_REQUIRE_MESSAGE( ref_lines, "Ref lines for custom energy should not be null");
  BOOST_CHECK( ref_lines->m_validity == ReferenceLineInfo::InputValidity::Valid );
  BOOST_REQUIRE_EQUAL( ref_lines->m_ref_lines.size(), 1 );
  
  // Custom energy lines have m_attenuation_applies=true by default
  const ReferenceLineInfo::RefLine &custom_line = ref_lines->m_ref_lines[0];
  BOOST_CHECK_EQUAL( custom_line.m_attenuation_applies, true );
  // Since there's only one line, it should be marked as major (100% intensity coverage)
  BOOST_CHECK_EQUAL( custom_line.m_major_line, true );
  
  // Check JSON for custom energy
  json.clear();
  BOOST_REQUIRE_NO_THROW( ref_lines->toJson(json) );
  
  // Validate JSON is parseable and contains major line
  BOOST_REQUIRE_NO_THROW( parsed_json = nlohmann::json::parse(json) );
  BOOST_CHECK_MESSAGE( parsed_json.is_object(), "Generated JSON should be a valid object" );
  BOOST_REQUIRE_MESSAGE( parsed_json.contains("lines") && parsed_json["lines"].is_array(),
                        "Custom energy JSON should contain lines array" );
  
  // Verify the 511 keV line is marked as major in JSON
  bool found_511_major = false;
  for( const auto& line : parsed_json["lines"] )
  {
    if( line.contains("major") && line["major"] == 1 && line.contains("e") )
    {
      double energy = line["e"];
      if( std::abs(energy - 511.0) < 0.1 )
        found_511_major = true;
    }
  }
  BOOST_CHECK_MESSAGE( found_511_major, "511 keV line should be marked as major in JSON" );
  
  
  // Test edge case: I125 with 3 days age has very low energy gammas (~27-35 keV)
  // that will be heavily attenuated by the 1cm Pb shielding in the algorithm
  input.m_input_txt = "I125";
  input.m_age = "3 days";
  input.m_showGammas = true;
  input.m_showXrays = true;
  BOOST_REQUIRE_NO_THROW( ref_lines = ReferenceLineInfo::generateRefLineInfo(input) );
  BOOST_REQUIRE_MESSAGE( ref_lines, "Ref lines for I125 should not be null");
  BOOST_CHECK( ref_lines->m_validity == ReferenceLineInfo::InputValidity::Valid );
  
  // I125 should have major lines marked from the unshielded pass,
  // even though the Pb shielding pass will heavily attenuate them
  size_t i125_major_count = 0;
  for( const ReferenceLineInfo::RefLine &line : ref_lines->m_ref_lines )
  {
    if( line.m_major_line )
      i125_major_count++;
  }
  
  BOOST_CHECK_GT( i125_major_count, 0 );
  BOOST_CHECK_MESSAGE( i125_major_count <= ref_lines->m_ref_lines.size(),
                      "Not more major lines than total lines for I125" );
  
  // Verify the algorithm handles the case where shielding makes intensities very small
  // without crashing and still produces valid JSON with major lines marked
  json.clear();
  BOOST_REQUIRE_NO_THROW( ref_lines->toJson(json) );
  BOOST_REQUIRE_NO_THROW( parsed_json = nlohmann::json::parse(json) );
  BOOST_CHECK_MESSAGE( parsed_json.is_object(), "I125 JSON should be valid despite heavy attenuation" );
  
  // Verify that some lines are marked as major in the JSON despite potential zero intensities
  if( parsed_json.contains("lines") && parsed_json["lines"].is_array() )
  {
    size_t i125_json_major_count = 0;
    for( const auto& line : parsed_json["lines"] )
    {
      if( line.contains("major") && line["major"] == 1 )
        i125_json_major_count++;
    }
    
    BOOST_CHECK_EQUAL( i125_json_major_count, i125_major_count );
    BOOST_CHECK_MESSAGE( i125_json_major_count > 0, 
                        "I125 should have major lines marked in JSON despite heavy attenuation" );
  }
}//BOOST_AUTO_TEST_CASE( testMajorLines )


