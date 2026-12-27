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

// Must be defined before Windows.h (or any header that includes it) is included.
#ifdef _WIN32
  #define WIN32_LEAN_AND_MEAN
  #include <winsock2.h>
  #include <windows.h>
#endif

#include "InterSpec_config.h"

#include <map>
#include <deque>
#include <tuple>
#include <cmath>
#include <chrono>
#include <random>
#include <string>
#include <thread>
#include <vector>
#include <set>
#include <cstdlib>
#include <functional>
#include <fstream>
#include <iomanip>
#include <sstream>
#include <filesystem>

#include <Wt/WApplication.h>
#include <Wt/Test/WTestEnvironment.h>

//#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE RefLines_suite
//#include <boost/test/unit_test.hpp>
#include <boost/test/included/unit_test.hpp>

#include "rapidxml/rapidxml.hpp"

#include "SandiaDecay/SandiaDecay.h"

#include "SpecUtils/SpecFile.h"
#include "SpecUtils/StringAlgo.h"
#include "SpecUtils/Filesystem.h"
#include "SpecUtils/EnergyCalibration.h"

#include "io/DetectorResponse.h"

#include "InterSpec/SpecMeas.h"
#include "InterSpec/DrfSelect.h"
#include "InterSpec/InterSpec.h"
#include "InterSpec/MaterialDB.h"
#include "InterSpec/InterSpecApp.h"
#include "InterSpec/PhysicalUnits.h"
#include "InterSpec/RefLineDynamic.h"
#include "InterSpec/ReferenceLineInfo.h"
#include "InterSpec/CascadeSummingCalc.h"
#include "InterSpec/DecayDataBaseServer.h"
#include "InterSpec/ReferenceLinePredef.h"
#include "InterSpec/DetectorPeakResponse.h"
#include "InterSpec/GammaInteractionCalc.h"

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

  // The user's own sources; they are read once, the first time they are needed.
  const string user_dir = SpecUtils::temp_file_name( "test_RefLines_user", SpecUtils::temp_dir() );
  BOOST_REQUIRE_EQUAL( SpecUtils::create_directory( user_dir ), 1 );
  const string user_file = SpecUtils::append_path( user_dir, "add_ref_line.xml" );
  {
    ofstream file( user_file.c_str(), ios::binary );
    file << "<RefLineDefinitions>"
      "<NucMixture name=\"Ra226 ore\" default-age=\"10 y\"><Nuc name=\"Ra226\" act-frac=\"0.7\"/><Nuc name=\"Th232\" act-frac=\"0.3\"/></NucMixture>"
      "<NucMixture name=\"Cs137\"><Nuc name=\"Co60\" act-frac=\"1\"/></NucMixture>"
      "<NucMixture name=\"Background\"><Nuc name=\"Co60\" act-frac=\"1\"/></NucMixture>"
      "<NucMixture name=\"Misspelled\"><Nuc name=\"Ra2266\" act-frac=\"0.5\"/></NucMixture>"
      "<NucMixture name=\"My background\"><Nuc name=\"K40\" act-frac=\"1\"/></NucMixture>"
      "<SourceLines name=\"One value\"><Line>300</Line></SourceLines>"
      "<SourceLines name=\"Fe(n,n)\"><Line>300 1.0</Line></SourceLines>"
      "<SourceLines name=\"Fission U235 Thermal monitor\"><Line>300 1.0</Line></SourceLines>"
      "</RefLineDefinitions>";
  }
  BOOST_REQUIRE_NO_THROW( InterSpec::setWritableDataDirectory( user_dir ) );
  BOOST_REQUIRE_NO_THROW( ReferenceLineInfo::load_nuclide_mixtures() );
  InterSpec::setWritableDataDirectory( "" );
  std::filesystem::remove_all( user_dir );
}//void set_data_dir()

}//namespace


/** A session, with a flat spectrum displayed. */
struct SessionFixture
{
  unique_ptr<Wt::Test::WTestEnvironment> m_env;
  InterSpecApp *m_app = nullptr;
  unique_ptr<Wt::WApplication::UpdateLock> m_update_lock;
  InterSpec *m_interspec = nullptr;

  explicit SessionFixture( const string &writable_dir )
  {
    SetDataDirs::set_data_dir();
    InterSpec::setWritableDataDirectory( writable_dir );
    m_env.reset( new Wt::Test::WTestEnvironment( "", "", Wt::EntryPointType::Application ) );
    m_env->setAppRoot( SpecUtils::lexically_normalize_path( SpecUtils::append_path( InterSpec::staticDataDirectory(), ".." ) ) );
    m_app = new InterSpecApp( *m_env );  //owned by `m_env`
    m_update_lock.reset( new Wt::WApplication::UpdateLock( m_app ) );
    m_interspec = m_app->viewer();
    BOOST_REQUIRE( m_interspec );

    const shared_ptr<SpecUtils::EnergyCalibration> cal = make_shared<SpecUtils::EnergyCalibration>();
    cal->set_polynomial( 3000, { 0.0f, 1.0f }, {} );
    const shared_ptr<SpecUtils::Measurement> meas = make_shared<SpecUtils::Measurement>();
    meas->set_gamma_counts( make_shared<vector<float>>( 3000, 10.0f ), 300.0f, 300.0f );
    meas->set_energy_calibration( cal );
    meas->set_sample_number( 1 );
    const shared_ptr<SpecMeas> spec = make_shared<SpecMeas>();
    spec->add_measurement( meas, true );
    m_interspec->setSpectrum( spec, { 1 }, SpecUtils::SpectrumType::Foreground, {} );
  }//SessionFixture constructor

  ~SessionFixture()
  {
    m_update_lock.reset();
    m_env.reset();
    InterSpec::setWritableDataDirectory( "" );
  }

  /** Lets the session run what other threads post to it, until `done` returns true; false if this takes too long. */
  bool run_posted( const std::function<bool()> &done )
  {
    for( size_t i = 0; i < 1200; ++i )
    {
      m_update_lock.reset();
      m_env->endRequest();
      std::this_thread::sleep_for( std::chrono::milliseconds(50) );
      m_env->startRequest();
      m_update_lock.reset( new Wt::WApplication::UpdateLock( m_app ) );
      if( done() )
        return true;
    }
    return false;
  }//run_posted(...)
};//struct SessionFixture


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

  // The element and mass number may be separate, and the build-up time may be the size of a mass number
  const struct { const char *text, *nuclide, *buildup; } fission_inputs[] = {
    { "Fission U 235 Thermal, 1d buildup",       "U235",  "1 d" },
    { "Fission U 235 Thermal, 3 days buildup",   "U235",  "3 d" },
    { "Fission Pu 239 Fast, 30d buildup",        "Pu239", "30 d" },
    { "Fission U - 235 Thermal, 1d buildup",     "U235",  "1 d" },
    { "Fission U-235 Thermal, 30 d",             "U235",  "30 d" },
    { "Fission 235 U Thermal, 1 d",              "U235",  "1 d" },
    { "Fission uranium 235 thermal, 10 h",       "U235",  "10 h" },
    { "Fission U233 Thermal, 235 d buildup",     "U233",  "235 d" },
    { "Fission U 233 Thermal, 235d buildup",     "U233",  "235 d" },
    { "Fission 235d buildup, U 233 Thermal",     "U233",  "235 d" },
    { "Fission U235 Fast, 238 d buildup",        "U235",  "238 d" },
    { "Fission U235 Thermal, 5 m",               "U235",  "5 m" },
    { "Fission Pu 239 14 MeV, 90 y buildup",     "Pu239", "90 y" },
    { "Fission 90 y buildup Pu 239 Fast",        "Pu239", "90 y" },
    { "Fission 1d U235 Thermal",                 "U235",  "1 d" },
    { "Fission U235 Thermal, 1d 12h buildup",    "U235",  "36 h" },
    { "Fission U 235 Thermal, 1 d 12 h buildup", "U235",  "36 h" },
    { "Fission U235 Thermal, 1 day, 12 hours",   "U235",  "36 h" },
    { "Fission U235 Thermal, 1 y 2 d 3 h",       "U235",  "1y 2d 3h" },
    { "Fission U235 Thermal, 1.5 d",             "U235",  "36 h" },
    { "Fission Pu 239 Thermal",                  "Pu239", "0 s" },
    
    // Numbers that are not part of the build-up time
    { "Fission U235 Thermal 0.0253, 1 d buildup",    "U235", "1 d" },
    { "Fission U235 Thermal 0.0253 eV, 3 d",         "U235", "3 d" },
    { "Fission U235 Fast 2 MeV, 3 d",                "U235", "3 d" },
    { "Fission U235 Thermal 1 d buildup, 5 d decay", "U235", "1 d" },
    { "Fission U235 Thermal 1 d buildup, 5 h decay", "U235", "1 d" },
    { "Fission U235 Thermal, 1 d build-up 5 h",      "U235", "1 d" },
    { "Fission U235 Thermal, buildup 3 d",           "U235", "3 d" },
    { "Fission 3 d buildup U235 Thermal 5 h",        "U235", "3 d" },
    { "Fission 3 d U235 Thermal 5 h",                "U235", "3 d" },
    { "Fission U235 Thermal, 3 d, 5 h decay",        "U235", "3 d" },
    { "Fission U235 Thermal, 5 d decay, 3 d buildup", "U235", "3 d" },
    
    // A word like "decay" may be before its time, instead of after it
    { "Fission U235 Thermal, buildup 1 d, decay 5 h",     "U235", "1 d" },
    { "Fission U235 Thermal, buildup 30 d, cooling 2 h",  "U235", "30 d" },
    { "Fission U235 Thermal, 1 d, decay 5 h",             "U235", "1 d" },
    { "Fission U235 Thermal, 1d, decay 5h",               "U235", "1 d" },
    { "Fission U235 Thermal, 1 d, cooling 5 h",           "U235", "1 d" },
    { "Fission U235 Thermal, 1 d, cool-off 5 h",          "U235", "1 d" },
    { "Fission U235 Thermal, 1 d, decayed 3 d",           "U235", "1 d" },
    { "Fission U235 Thermal, 30 d, decay time 2 h",       "U235", "30 d" },
    { "Fission U235 Thermal, 30 d, decay time of 2 h",    "U235", "30 d" },
    { "Fission U235 Thermal, 30 d, decay=2 h",            "U235", "30 d" },
    { "Fission U235 Thermal, 30 d, cooled down for 2 h",  "U235", "30 d" },
    { "Fission U235 Thermal, 1 d cooled for 5 h",         "U235", "1 d" },
    { "Fission U235 Thermal, 1 d decay 5 h",              "U235", "1 d" },
    { "Fission U235 Thermal, buildup 1 d decay 5 h",      "U235", "1 d" },
    { "Fission U235 Thermal, 1 d buildup, decay 5 h",     "U235", "1 d" },
    { "Fission U235 Thermal, 1 d 12 h, cooling 5 h",      "U235", "36 h" },
    { "Fission 3 d decay 5 h U235 Thermal",               "U235", "3 d" },
    { "Fission U235 Thermal, cool-off 5 h, buildup 1 d",  "U235", "1 d" },
    { "Fission U235 Thermal, cooled for 5 h, 1 d",        "U235", "1 d" },
    { "Fission U235 Thermal, decay 1 d 5 h, 3 d buildup", "U235", "3 d" },
    { "Fission U235 Thermal, decay 5 h buildup 1 d",      "U235", "1 d" },
    { "Fission U235 Thermal, 5 h decay, 1 d",             "U235", "1 d" },
    { "Fission U235 Thermal, 5 h cooling after 1 d",      "U235", "1 d" },
    { "Fission U235 Thermal, 5 d decay 3 d buildup",      "U235", "3 d" },
    { "Fission U235 Thermal, buildup 1 d 5 h decay",      "U235", "1 d" },
    { "Fission U235 Thermal, 1 d + 5 h decay",            "U235", "1 d" },
    { "Fission U235 Thermal, 1 d, 5 h of cooling",        "U235", "1 d" },
    { "Fission U235 Thermal, 1 d, 5 h 30 m decay",        "U235", "1 d" },
    { "Fission U235 Thermal, 1 d, 5 h after irradiation", "U235", "1 d" },
    { "Fission U235 Thermal, 30 d buildup, decay, 2 h",   "U235", "30 d" },
    { "Fission U235 Thermal, 5 h, decay, 3 d buildup",    "U235", "3 d" },
    { "Fission U235 Thermal, 5 h decay 3 d irradiation",  "U235", "3 d" },
    { "Fission U235 Thermal, 5 h, decay, irradiated 3 d", "U235", "3 d" },
    { "Fission U235 Thermal, decay 5 h irradiated for 3 d", "U235", "3 d" },
    { "Fission U235 Thermal, 30 d, measured",             "U235", "30 d" },
    
    // It isnt clear what the build-up is, so it is left to the caller, which tells the user
    { "Fission U235 Thermal, 1,5 d",             "U235",  "0 s" },
    { "Fission U235 Thermal, 1, 5 d buildup",    "U235",  "0 s" },
    { "Fission U235 Thermal, 2 1 d",             "U235",  "0 s" },
    { "Fission U 235 Thermal, 1,000 d",          "U235",  "0 s" },
    { "Fission U235 Thermal, 1 d 1,5 h",         "U235",  "0 s" },
    { "Fission U235 Thermal, 1 d 5 d",           "U235",  "0 s" },
    { "Fission U235 Thermal, 3 d decay",         "U235",  "0 s" },
    { "Fission U235 Thermal, decay 3 d",         "U235",  "0 s" },
    { "Fission U235 Thermal, 3 d 5 h decay",     "U235",  "0 s" }
  };//fission_inputs[]
  for( const auto &val : fission_inputs )
  {
    BOOST_REQUIRE_MESSAGE( parse_fission_source_text( val.text, nuc, type, buildup ), "Failed to parse '" << val.text << "'" );
    BOOST_CHECK_MESSAGE( nuc->symbol == val.nuclide, "'" << val.text << "' gave " << nuc->symbol );
    const double expected = PhysicalUnits::stringToTimeDuration( val.buildup );
    BOOST_CHECK_MESSAGE( fabs(buildup - expected) <= 1.0E-6*expected,
                         "'" << val.text << "' gave a build-up of " << buildup/PhysicalUnits::day << " days" );
  }//for( const auto &val : fission_inputs )

  // A time that is, or may be, after the irradiation is not silently used as (part of) the build-up: either the time that is
  //  clearly the build-up is used, or none, in which case the caller tells the user
  const struct { const char *text, *buildup; } unclear_inputs[] = {
    { "30 d, decay, 2 h", "30 d" }, { "30 d, cooling, 2 h", "30 d" }, { "decay, 2 h, buildup 30 d", "30 d" }, { "decay, 2 h", "0 s" },
    { "2 h decay build up 30 d", "30 d" }, { "2 h decay 30 d build up", "30 d" },
    { "1 d, 5 h age", "1 d" }, { "1 d 5 h age", "1 d" }, { "1 d, 5 h old", "1 d" }, { "1 d, 5 h since irradiation", "1 d" }, { "5 h age", "0 s" },
    { "1 d, age 5 h", "1 d" }, { "aged 5 h", "0 s" }, { "2 h, buildup 30 d", "30 d" }, { "2 h, build up 30 d", "30 d" }, { "count 2 h, buildup 30 d", "30 d" },
    { "30 d, 2 h measurement", "30 d" }, { "30 d, 2 h count", "30 d" }, { "30 d, 2 h rest", "30 d" }, { "30 d, 2 h elapsed", "30 d" }, { "30 d count 2 h", "30 d" },
    // These are read already
    { "30 d build up", "30 d" }, { "build up 30 d, 2 h decay", "30 d" }, { "2 h decay, build up 30 d", "30 d" }, { "2 h decay, 30 d build up", "30 d" }
  };
  for( const auto &val : unclear_inputs )
  {
    const string text = string("Fission U235 Thermal, ") + val.text;
    BOOST_REQUIRE_MESSAGE( parse_fission_source_text( text, nuc, type, buildup ), "Failed to parse '" << text << "'" );
    const double expected = PhysicalUnits::stringToTimeDuration( val.buildup );
    BOOST_CHECK_MESSAGE( (buildup == 0.0) || (fabs(buildup - expected) <= 1.0E-6*expected),
                         "'" << text << "' gave a build-up of " << buildup/PhysicalUnits::hour << " hours" );
  }//for( const auto &val : unclear_inputs )

  // Meta-stable states arent supported, so shouldnt be taken as the ground state
  BOOST_CHECK( !parse_fission_source_text( "Fission Am242m Thermal, 1d", nuc, type, buildup ) );
  BOOST_CHECK( !parse_fission_source_text( "Fission Am242 m Thermal, 1d", nuc, type, buildup ) );
  BOOST_CHECK( !parse_fission_source_text( "Fission Am 242m Thermal, 1d", nuc, type, buildup ) );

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

  // The default build-up is the one day the new text says
  const std::shared_ptr<ReferenceLineInfo> one_day = ReferenceLineInfo::generateRefLineInfo( ref_lines->m_input );
  BOOST_REQUIRE_EQUAL( one_day->m_ref_lines.size(), ref_lines->m_ref_lines.size() );
  for( size_t i = 0; i < one_day->m_ref_lines.size(); ++i )
    BOOST_REQUIRE_CLOSE( one_day->m_ref_lines[i].m_decay_intensity, ref_lines->m_ref_lines[i].m_decay_intensity, 1.0E-4 );

  // A build-up that can not be interpreted isnt silently replaced
  input.m_input_txt = "Fission U235 Thermal, 1,5 d";
  BOOST_REQUIRE_NO_THROW( ref_lines = ReferenceLineInfo::generateRefLineInfo(input) );
  BOOST_CHECK( ref_lines->m_validity == ReferenceLineInfo::InputValidity::Valid );
  BOOST_CHECK_EQUAL( ref_lines->m_input.m_input_txt, "Fission U235 Thermal 1d buildup" );
  BOOST_CHECK( !ref_lines->m_input_warnings.empty() );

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


// If only a part of the build-up time is understood, that part must not be used as if it was all of it: either all of it is
//  used, or, as for "1,5 d", none of it, in which case the user is told.
BOOST_AUTO_TEST_CASE( testFissionBuildupIsNotUsedPartly )
{
  SetDataDirs::set_data_dir();

  const struct { const char *text; double days; } inputs[] = {
    { "1 week 3 d buildup",         10.0 },
    { "1 wk 3 d",                   10.0 },
    { "2 weeks, 3 d",               17.0 },
    { "1 week and 3 d",             10.0 },
    { "1 day and 12 hours",         1.5 },
    { "1 day and 12 hours buildup", 1.5 },
    { "1 d, and 12 h",              1.5 },
    { "1 d plus 12 h",              1.5 },
    { "1 hr 30 min",                1.5/24.0 },
    { "12 hrs 30 mins",             12.5/24.0 },
    { "1.000,5 d",                  1000.5 },
    { "1.000,5 d buildup",          1000.5 },
    { "1.5,5 d",                    -1.0 },
    { "1.5 1 d",                    -1.0 },
    { "1 dayz 5 h",                 -1.0 },
    { "1 d 5 hourz",                -1.0 },
    { "2 x 3 d",                    6.0 }
  };//inputs[]

  // What is clear should still be used
  for( const auto &input : { make_pair("1 day and 12 hours", 1.5), make_pair("1 d plus 12 h buildup", 1.5), make_pair("1 d of irradiation", 1.0),
                             make_pair("0.0253 1 d", 1.0), make_pair("500keV, 3 d", 3.0), make_pair("3 d at 2 MeV", 3.0) } )
  {
    const SandiaDecay::Nuclide *nuc = nullptr;
    FissionType type = FissionType::Thermal;
    double buildup = -1.0;
    BOOST_CHECK( parse_fission_source_text( string("Fission U235 Thermal ") + input.first, nuc, type, buildup ) );
    BOOST_CHECK_MESSAGE( fabs(buildup/PhysicalUnits::day - input.second) < 1.0E-3,
                         "'" << input.first << "' gave a build-up of " << buildup/PhysicalUnits::day << " days" );
  }

  for( const auto &input : inputs )
  {
    const SandiaDecay::Nuclide *nuc = nullptr;
    FissionType type = FissionType::Thermal;
    double buildup = -1.0;
    const bool understood = parse_fission_source_text( string("Fission U235 Thermal, ") + input.text, nuc, type, buildup );
    const double days = buildup / PhysicalUnits::day;
    BOOST_CHECK_MESSAGE( !understood || (buildup == 0.0) || (fabs(days - input.days) < 1.0E-3*fabs(input.days)),
                         "'" << input.text << "' gave a build-up of " << days << " days" );
  }
}//BOOST_AUTO_TEST_CASE( testFissionBuildupIsNotUsedPartly )


// The build-up time can be given in weeks
BOOST_AUTO_TEST_CASE( testFissionBuildupInWeeks )
{
  SetDataDirs::set_data_dir();

  for( const auto &input : { make_pair("1 week", 7.0), make_pair("2 weeks buildup", 14.0), make_pair("1 wk 3 d", 10.0), make_pair("1 week 3 d buildup", 10.0),
                             make_pair("1 week and 3 d", 10.0), make_pair("1.5 wks", 10.5), make_pair("2 weeks, 5 h decay", 14.0),
                             make_pair("3 d, 1 week decay", 3.0) } )
  {
    const SandiaDecay::Nuclide *nuc = nullptr;
    FissionType type = FissionType::Thermal;
    double buildup = -1.0;
    BOOST_CHECK( parse_fission_source_text( string("Fission U235 Thermal, ") + input.first, nuc, type, buildup ) );
    BOOST_CHECK_MESSAGE( fabs(buildup/PhysicalUnits::day - input.second) < 1.0E-3,
                         "'" << input.first << "' gave a build-up of " << buildup/PhysicalUnits::day << " days" );
  }

  // A week is longer than a day, so this order is not clear, as for "12 h 1 d"
  const SandiaDecay::Nuclide *nuc = nullptr;
  FissionType type = FissionType::Thermal;
  double buildup = -1.0;
  BOOST_CHECK( parse_fission_source_text( "Fission U235 Thermal, 3 d 1 week", nuc, type, buildup ) );
  BOOST_CHECK_EQUAL( buildup, 0.0 );
}//BOOST_AUTO_TEST_CASE( testFissionBuildupInWeeks )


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

  // The shielding can also be a chemical formula
  const float lead_trans = input.m_shielding_att( 661.7f );
  input.m_shielding_name = "Pb1 d=11.35";
  BOOST_REQUIRE_NO_THROW( input.setShieldingAttFcn() );
  BOOST_CHECK_CLOSE( input.m_shielding_att( 661.7f ), lead_trans, 1.0 );

  input.m_shielding_name = "Not a material";
  BOOST_CHECK_THROW( input.setShieldingAttFcn(), std::exception );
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

  // A negative age is replaced by the default age, and the user is told, for every type of source with an age
  for( const char *src : { "U238", "Pu low burnup", "Fission U235 Thermal, 1d buildup" } )
  {
    input.m_input_txt = src;
    input.m_age = "";
    const std::shared_ptr<ReferenceLineInfo> default_age = ReferenceLineInfo::generateRefLineInfo( input );
    BOOST_REQUIRE( default_age->m_validity == ReferenceLineInfo::InputValidity::Valid );
    BOOST_CHECK( default_age->m_input_warnings.empty() );

    input.m_age = "-5 y";
    ref_lines = ReferenceLineInfo::generateRefLineInfo( input );
    BOOST_REQUIRE( ref_lines->m_validity == ReferenceLineInfo::InputValidity::Valid );
    BOOST_CHECK_MESSAGE( ref_lines->m_input_warnings.size() == 1, src << " gave " << ref_lines->m_input_warnings.size() << " warnings" );
    BOOST_CHECK_EQUAL( ref_lines->m_input.m_age, default_age->m_input.m_age );
    BOOST_CHECK_EQUAL( ref_lines->m_ref_lines.size(), default_age->m_ref_lines.size() );
  }//for( loop over types of source )
}//BOOST_AUTO_TEST_CASE( testAge )


// The sources of the "add_ref_line.xml" written by set_data_dir()
BOOST_AUTO_TEST_CASE( testCustomSourceNames )
{
  SetDataDirs::set_data_dir();

  RefLineInput input;
  input.m_showGammas = true;
  input.m_showXrays = true;

  // Names holding the name of a nuclide, "background", or a fission source, are still the user's own source; as are the
  //  ones after an entry with a mistake in it.
  input.m_input_txt = "Ra226 ore";
  std::shared_ptr<ReferenceLineInfo> ref_lines = ReferenceLineInfo::generateRefLineInfo( input );
  BOOST_CHECK( ref_lines->m_validity == ReferenceLineInfo::InputValidity::Valid );
  BOOST_CHECK( ref_lines->m_source_type == ReferenceLineInfo::SourceType::NuclideMixture );
  BOOST_CHECK_EQUAL( ref_lines->m_input.m_input_txt, "Ra226 ore" );
  BOOST_CHECK_EQUAL( ref_lines->m_input.m_age, "10 y" );
  std::set<std::string> parents;
  for( const ReferenceLineInfo::RefLine &line : ref_lines->m_ref_lines )
    parents.insert( line.m_parent_nuclide ? line.m_parent_nuclide->symbol : string() );
  BOOST_CHECK( parents == (std::set<std::string>{ "Ra226", "Th232" }) );

  input.m_input_txt = "My background";
  ref_lines = ReferenceLineInfo::generateRefLineInfo( input );
  BOOST_CHECK( ref_lines->m_source_type == ReferenceLineInfo::SourceType::NuclideMixture );
  BOOST_CHECK_EQUAL( ref_lines->m_input.m_input_txt, "My background" );

  input.m_input_txt = "Fission U235 Thermal monitor";
  ref_lines = ReferenceLineInfo::generateRefLineInfo( input );
  BOOST_CHECK( ref_lines->m_source_type == ReferenceLineInfo::SourceType::OneOffSrcLines );
  BOOST_CHECK_EQUAL( ref_lines->m_input.m_input_txt, "Fission U235 Thermal monitor" );
  BOOST_CHECK_EQUAL( ref_lines->m_ref_lines.size(), 1u );
  BOOST_CHECK( ref_lines->m_input_warnings.empty() );

  // A source with the exact name of one of InterSpec's own doesnt replace it
  const pair<string,ReferenceLineInfo::SourceType> built_in[] = {
    { "Cs137",      ReferenceLineInfo::SourceType::Nuclide },
    { "background", ReferenceLineInfo::SourceType::Background },
    { "Fe(n,n)",    ReferenceLineInfo::SourceType::Reaction }
  };
  for( const auto &src : built_in )
  {
    input.m_input_txt = src.first;
    ref_lines = ReferenceLineInfo::generateRefLineInfo( input );
    BOOST_CHECK_MESSAGE( ref_lines->m_source_type == src.second, src.first << " isnt InterSpec's own" );
  }

  // The entries with a mistake arent sources
  for( const char *src : { "Misspelled", "One value" } )
  {
    input.m_input_txt = src;
    ref_lines = ReferenceLineInfo::generateRefLineInfo( input );
    BOOST_CHECK( ref_lines->m_validity == ReferenceLineInfo::InputValidity::InvalidSource );
  }
}//BOOST_AUTO_TEST_CASE( testCustomSourceNames )


// The <IndividualSource> elements of the kinetic reference lines' file
BOOST_AUTO_TEST_CASE( testIndividualSources )
{
  SetDataDirs::set_data_dir();

  const string filename = SpecUtils::temp_file_name( "test_RefLines_dynamic", SpecUtils::temp_dir() );
  {
    ofstream file( filename.c_str(), ios::binary );
    file << "<RefLineDefinitions>"
      "<NucMixture name=\"Misspelled mix\"><Nuc name=\"Ra2266\" act-frac=\"0.5\"/></NucMixture>"
      "<IndividualSource name=\"U238\" is-background=\"true\"/>"
      "<IndividualSource name=\"Cs137\" is-background=\"false\"/>"
      "<IndividualSource name=\"K40\"/>"
      "<IndividualSource name=\"Ba133\" shield-material=\"AN=26, AD=7.874\"/>"
      "<IndividualSource name=\"Eu152\" shield-material=\"Fe (iron)\" shield-thickness=\"0.1 mm\"/>"
      "<IndividualSource name=\"Eu154\" shield-material=\"Fe (iron)\"/>"
      "<IndividualSource name=\"NotASource\"/>"
      "<IndividualSource name=\"Co60\"/>"
      "</RefLineDefinitions>";
  }
  std::map<string,ReferenceLinePredef::NucMix> mixes;
  std::map<string,ReferenceLinePredef::CustomSrcLines> lines;
  vector<ReferenceLinePredef::IndividualSource> sources;
  ReferenceLinePredef::load_ref_line_file( filename, mixes, lines, &sources );
  SpecUtils::remove_file( filename );

  string names;
  for( const ReferenceLinePredef::IndividualSource &src : sources )
  {
    names += src.m_name + " ";
    BOOST_CHECK_MESSAGE( src.is_background == (src.m_name == "U238"), "Wrong background flag for " << src.m_name );
    BOOST_CHECK_EQUAL( src.shielding_material.has_value(), (src.m_name == "Ba133") || (src.m_name == "Eu152") );
    BOOST_CHECK_EQUAL( src.shielding_thickness.has_value(), (src.m_name == "Eu152") );
  }
  BOOST_CHECK_EQUAL( names, "U238 Cs137 K40 Ba133 Eu152 Co60 " );
}//BOOST_AUTO_TEST_CASE( testIndividualSources )


// The activity fractions of the plutonium mixtures in "data/add_ref_line.xml" must give the usual weight percents
BOOST_AUTO_TEST_CASE( testPlutoniumMixtures )
{
  SetDataDirs::set_data_dir();

  std::map<string,ReferenceLinePredef::NucMix> mixes;
  std::map<string,ReferenceLinePredef::CustomSrcLines> lines;
  const string filename = SpecUtils::append_path( SetDataDirs::sm_static_data_dir, "add_ref_line.xml" );
  BOOST_CHECK( ReferenceLinePredef::load_ref_line_file( filename, mixes, lines, nullptr ).empty() );

  const std::map<string,vector<double>> weight_percents{  //Pu238 through Pu242
    { "pulowburnup",  { 0.010, 93.780, 6.000, 0.200, 0.020 } },
    { "puhighburnup", { 1.500, 58.100, 24.100, 11.400, 4.900 } },
    { "puheatsource", { 83.890, 13.800, 1.900, 0.320, 0.090 } }
  };
  for( const auto &[name, expected] : weight_percents )
  {
    BOOST_REQUIRE( mixes.count(name) );
    const ReferenceLinePredef::NucMix &mix = mixes[name];
    BOOST_REQUIRE_EQUAL( mix.m_components.size(), expected.size() );
    double mass = 0.0;
    for( const ReferenceLinePredef::NucMixComp &comp : mix.m_components )
      mass += comp.m_rel_act / comp.m_nuclide->activityPerGram();
    for( size_t i = 0; i < expected.size(); ++i )
    {
      const ReferenceLinePredef::NucMixComp &comp = mix.m_components[i];
      BOOST_CHECK_EQUAL( comp.m_nuclide->symbol, "Pu" + std::to_string(238 + i) );
      BOOST_CHECK_CLOSE( 100.0 * comp.m_rel_act / comp.m_nuclide->activityPerGram() / mass, expected[i], 0.1 );
    }
  }//for( loop over mixtures )
}//BOOST_AUTO_TEST_CASE( testPlutoniumMixtures )


/** Writes a reference-line file with the given <NucMixture> elements, reads it back, and returns what was wrong with it. */
vector<string> load_mixtures( const string &mixture_xml, std::map<string,ReferenceLinePredef::NucMix> &mixes )
{
  const string filename = SpecUtils::temp_file_name( "test_RefLines_mixtures", SpecUtils::temp_dir() );
  {
    ofstream file( filename.c_str(), ios::binary );
    file << "<RefLineDefinitions>" << mixture_xml << "</RefLineDefinitions>";
  }
  std::map<string,ReferenceLinePredef::CustomSrcLines> lines;
  const vector<string> problems = ReferenceLinePredef::load_ref_line_file( filename, mixes, lines, nullptr );
  SpecUtils::remove_file( filename );
  return problems;
}//load_mixtures(...)


/** The activity of the second nuclide of a mixture, relative to the one of the first. */
double activity_ratio( const std::map<string,ReferenceLinePredef::NucMix> &mixes, const string &name )
{
  const auto pos = mixes.find( name );
  BOOST_REQUIRE_MESSAGE( pos != end(mixes), "The mixture '" << name << "' was not used" );
  BOOST_REQUIRE_GE( pos->second.m_components.size(), 2 );
  return pos->second.m_components[1].m_rel_act / pos->second.m_components[0].m_rel_act;
}


// The nuclides of a mixture can be given by mass, with "mass-frac" in place of "act-frac"
BOOST_AUTO_TEST_CASE( testMixtureMassFractions )
{
  SetDataDirs::set_data_dir();

  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
  BOOST_REQUIRE( db );
  const SandiaDecay::Nuclide * const pu239 = db->nuclide( "Pu239" ), * const pu241 = db->nuclide( "Pu241" );
  BOOST_REQUIRE( pu239 && pu241 );
  const double expected = (0.2*pu241->activityPerGram()) / (93.78*pu239->activityPerGram());
  BOOST_CHECK_CLOSE( expected, 3.568, 0.5 );  //73.849/20.696, see the comment at "Pu low burnup"
  const double ten_years = PhysicalUnits::stringToTimeDuration( "10 y" );

  std::map<string,ReferenceLinePredef::NucMix> mixes;
  const vector<string> problems = load_mixtures(
      "<NucMixture name=\"Percent\" default-age=\"20y\" reference-age=\"0y\">"
        "<Nuc name=\"Pu239\" mass-frac=\"93.78\" color=\"#ffa600\"/><Nuc name=\"Pu241\" mass-frac=\"0.2\" age-offset=\"1y\"/></NucMixture>"
      "<NucMixture name=\"Sum is not one\" reference-age=\"0y\">"
        "<Nuc name=\"Pu239\" mass-frac=\"6.5646E2\"/><Nuc name=\"Pu241\" mass-frac=\"1.4\"/></NucMixture>"
      "<NucMixture name=\"No reference age\" default-age=\"20y\">"
        "<Nuc name=\"Pu239\" mass-frac=\"0.9378\"/><Nuc name=\"Pu241\" mass-frac=\"0.002\"/></NucMixture>"
      "<NucMixture name=\"Measured at ten years\" reference-age=\"10 y\">"
        "<Nuc name=\"Pu239\" mass-frac=\"93.78\"/><Nuc name=\"Pu241\" mass-frac=\"0.2\"/></NucMixture>"
      "<NucMixture name=\"Some of none\" reference-age=\"0y\">"
        "<Nuc name=\"Pu239\" mass-frac=\"93.78\"/><Nuc name=\"Pu241\" mass-frac=\"0.2\"/><Nuc name=\"Pu242\" mass-frac=\"0\"/></NucMixture>"
      "<NucMixture name=\"With a stable one\" reference-age=\"0y\">"
        "<Nuc name=\"Pu239\" mass-frac=\"9.378\"/><Nuc name=\"Pu241\" mass-frac=\"0.02\"/><Nuc name=\"Al27\" mass-frac=\"90\"/></NucMixture>",
      mixes );
  for( const string &problem : problems )
    BOOST_ERROR( problem );

  BOOST_CHECK_CLOSE( activity_ratio( mixes, "percent" ), expected, 1.0E-6 );
  BOOST_CHECK_CLOSE( activity_ratio( mixes, "sumisnotone" ), expected, 1.0E-6 );
  BOOST_CHECK_CLOSE( activity_ratio( mixes, "noreferenceage" ), expected, 1.0E-6 );
  BOOST_CHECK_CLOSE( activity_ratio( mixes, "someofnone" ), expected, 1.0E-6 );
  BOOST_CHECK_CLOSE( activity_ratio( mixes, "withastableone" ), expected, 1.0E-6 );

  // The masses are those at the reference age, while the activities kept are those at an age of zero
  BOOST_CHECK_CLOSE( activity_ratio( mixes, "measuredattenyears" ),
                     expected * exp( ten_years * (pu241->decayConstant() - pu239->decayConstant()) ), 1.0E-6 );

  // Everything else is as for "act-frac"
  const ReferenceLinePredef::NucMix &mix = mixes["percent"];
  BOOST_CHECK_EQUAL( mix.m_name, "Percent" );
  BOOST_CHECK_EQUAL( mix.m_default_age_str, "20y" );
  BOOST_CHECK( !mix.m_fixed_act_fractions );
  BOOST_CHECK( !mix.m_components[0].m_color.isDefault() );
  BOOST_CHECK_CLOSE( mix.m_components[1].m_age_offset, PhysicalUnits::stringToTimeDuration( "1y" ), 1.0E-6 );
  BOOST_CHECK_CLOSE( mix.m_components[0].m_rel_act + mix.m_components[1].m_rel_act, 1.0, 1.0E-6 );
  BOOST_CHECK( mixes["noreferenceage"].m_fixed_act_fractions );
}//BOOST_AUTO_TEST_CASE( testMixtureMassFractions )


// Activities and masses can not be mixed; such a mixture is left out, and the message says what is wrong, and with which one
BOOST_AUTO_TEST_CASE( testMixtureActAndMassFractions )
{
  SetDataDirs::set_data_dir();

  const pair<string,string> wrong[] = {
    { "Different ones",   "<Nuc name=\"Pu239\" act-frac=\"0.9\"/><Nuc name=\"Pu241\" mass-frac=\"0.1\"/>" },
    { "Mass comes first", "<Nuc name=\"Pu239\" mass-frac=\"0.9\"/><Nuc name=\"Pu241\" act-frac=\"0.1\"/>" },
    { "Both for one",     "<Nuc name=\"Pu239\" act-frac=\"0.9\" mass-frac=\"0.9\"/><Nuc name=\"Pu241\" act-frac=\"0.1\"/>" }
  };
  for( const pair<string,string> &mixture : wrong )
  {
    std::map<string,ReferenceLinePredef::NucMix> mixes;
    const vector<string> problems = load_mixtures( "<NucMixture name=\"" + mixture.first + "\">" + mixture.second + "</NucMixture>"
          "<NucMixture name=\"After\"><Nuc name=\"Cs137\" act-frac=\"1\"/></NucMixture>", mixes );
    BOOST_CHECK_MESSAGE( (mixes.size() == 1) && mixes.count("after"), "'" << mixture.first << "' was used, or the one after it not" );
    BOOST_REQUIRE_EQUAL( problems.size(), 1 );
    BOOST_CHECK_MESSAGE( SpecUtils::contains( problems[0], mixture.first.c_str() ), problems[0] );
    BOOST_CHECK_MESSAGE( SpecUtils::contains( problems[0], "act-frac" ) && SpecUtils::contains( problems[0], "mass-frac" ), problems[0] );
  }
}//BOOST_AUTO_TEST_CASE( testMixtureActAndMassFractions )


// Mistakes that a mixture is refused for, whichever way its nuclides are given
BOOST_AUTO_TEST_CASE( testMixtureInvalidFractions )
{
  SetDataDirs::set_data_dir();

  for( const string attribute : { "act-frac", "mass-frac" } )
  {
    for( const string value : { "-0.1", "abc", "", "0" } )
    {
      std::map<string,ReferenceLinePredef::NucMix> mixes;
      const vector<string> problems = load_mixtures( "<NucMixture name=\"Wrong value\"><Nuc name=\"Pu239\" "
            + attribute + "=\"" + value + "\"/></NucMixture>", mixes );
      BOOST_CHECK_MESSAGE( mixes.empty(), attribute << "=\"" << value << "\" was used" );
      BOOST_REQUIRE_EQUAL( problems.size(), 1 );
      BOOST_CHECK_MESSAGE( SpecUtils::contains( problems[0], "Wrong value" ), problems[0] );
    }
  }//for( loop over attributes )

  std::map<string,ReferenceLinePredef::NucMix> mixes;
  BOOST_CHECK_EQUAL( load_mixtures( "<NucMixture name=\"Neither\"><Nuc name=\"Pu239\"/></NucMixture>", mixes ).size(), 1 );
  BOOST_CHECK( mixes.empty() );
}//BOOST_AUTO_TEST_CASE( testMixtureInvalidFractions )


// Activities stay as they are given, also at a reference age, and for the uranium mixtures of "data/add_ref_line.xml"
BOOST_AUTO_TEST_CASE( testMixtureActivityFractions )
{
  SetDataDirs::set_data_dir();

  std::map<string,ReferenceLinePredef::NucMix> mixes;
  const vector<string> problems = load_mixtures(
      "<NucMixture name=\"Now\" reference-age=\"0y\"><Nuc name=\"Eu152\" act-frac=\"9\"/><Nuc name=\"Eu154\" act-frac=\"1\"/></NucMixture>"
      "<NucMixture name=\"Later\" reference-age=\"5y\"><Nuc name=\"Eu152\" act-frac=\"9\"/><Nuc name=\"Eu154\" act-frac=\"1\"/></NucMixture>",
      mixes );
  BOOST_CHECK( problems.empty() );
  BOOST_CHECK_CLOSE( activity_ratio( mixes, "now" ), 1.0/9.0, 1.0E-6 );
  const vector<ReferenceLinePredef::NucMixComp> &comps = mixes["now"].m_components;
  const double decayed = exp( PhysicalUnits::stringToTimeDuration("5y")
                              * (comps[1].m_nuclide->decayConstant() - comps[0].m_nuclide->decayConstant()) );
  BOOST_CHECK_CLOSE( activity_ratio( mixes, "later" ), decayed/9.0, 1.0E-6 );

  mixes.clear();
  std::map<string,ReferenceLinePredef::CustomSrcLines> lines;
  const string filename = SpecUtils::append_path( SetDataDirs::sm_static_data_dir, "add_ref_line.xml" );
  BOOST_CHECK( ReferenceLinePredef::load_ref_line_file( filename, mixes, lines, nullptr ).empty() );
  BOOST_CHECK_EQUAL( mixes.size(), 7 );
  BOOST_CHECK_EQUAL( lines.size(), 3 );
  BOOST_CHECK_CLOSE( activity_ratio( mixes, "udepleted" ), 1.080/84.039, 1.0E-6 );  //U235 to U238
  BOOST_CHECK_CLOSE( activity_ratio( mixes, "unatural" ), 2.223/48.260, 1.0E-6 );
  BOOST_CHECK_CLOSE( activity_ratio( mixes, "u3%enriched" ), 3.153/15.858, 1.0E-6 );
  BOOST_CHECK_CLOSE( activity_ratio( mixes, "u93.3%enriched" ), 3.592/0.035, 1.0E-6 );
}//BOOST_AUTO_TEST_CASE( testMixtureActivityFractions )


// The plutonium mixtures in "data/add_ref_line.xml" have the weight percents of the table they are from, as "mass-frac"
BOOST_AUTO_TEST_CASE( testPlutoniumMixturesGivenByMass )
{
  SetDataDirs::set_data_dir();

  std::vector<char> data;
  SpecUtils::load_file_data( SpecUtils::append_path( SetDataDirs::sm_static_data_dir, "add_ref_line.xml" ).c_str(), data );
  rapidxml::xml_document<char> doc;
  doc.parse<rapidxml::parse_trim_whitespace>( &data.front() );
  const rapidxml::xml_node<char> * const base = doc.first_node( "RefLineDefinitions" );
  BOOST_REQUIRE( base );

  const std::map<string,vector<double>> weight_percents{  //Pu238 through Pu242
    { "Pu low burnup",  { 0.01, 93.78, 6.0, 0.2, 0.02 } },
    { "Pu high burnup", { 1.5, 58.1, 24.1, 11.4, 4.9 } },
    { "Pu heat source", { 83.89, 13.8, 1.9, 0.32, 0.09 } }
  };
  size_t num_found = 0;
  for( const rapidxml::xml_node<char> *mix = base->first_node("NucMixture"); mix; mix = mix->next_sibling("NucMixture") )
  {
    const rapidxml::xml_attribute<char> * const name = mix->first_attribute( "name" );
    const auto pos = weight_percents.find( name ? string(name->value(), name->value_size()) : string() );
    if( pos == end(weight_percents) )
      continue;
    num_found += 1;

    BOOST_TEST_CONTEXT( pos->first )
    {
      vector<double> given;
      for( const rapidxml::xml_node<char> *nuc = mix->first_node("Nuc"); nuc; nuc = nuc->next_sibling("Nuc") )
      {
        const rapidxml::xml_attribute<char> * const mass_frac = nuc->first_attribute( "mass-frac" );
        BOOST_CHECK( !nuc->first_attribute( "act-frac" ) );
        given.push_back( mass_frac ? std::stod( string(mass_frac->value(), mass_frac->value_size()) ) : -1.0 );
      }
      BOOST_CHECK_EQUAL_COLLECTIONS( begin(given), end(given), begin(pos->second), end(pos->second) );
    }//BOOST_TEST_CONTEXT
  }//for( loop over mixtures )
  BOOST_CHECK_EQUAL( num_found, weight_percents.size() );
}//BOOST_AUTO_TEST_CASE( testPlutoniumMixturesGivenByMass )


// The lines shown for the plutonium mixtures, relative to the 413.7 keV line of Pu239; these must not depend on how the
//  mixture is written in "data/add_ref_line.xml".
BOOST_AUTO_TEST_CASE( testPlutoniumMixtureLines )
{
  SetDataDirs::set_data_dir();

  const auto intensities = []( const string &name, const string &age ) -> vector<double> {
    RefLineInput input;
    input.m_input_txt = name;
    input.m_age = age;
    input.m_showGammas = true;
    const std::shared_ptr<ReferenceLineInfo> ref_lines = ReferenceLineInfo::generateRefLineInfo( input );
    BOOST_REQUIRE( ref_lines && (ref_lines->m_validity == ReferenceLineInfo::InputValidity::Valid) );
    vector<double> answer;
    for( const pair<const char *,double> &line : { pair<const char *,double>{"Pu239",413.71}, {"Pu238",152.72},
                                                   {"Pu240",160.31}, {"Pu241",208.0}, {"Pu241",59.54}, {"Pu242",44.9} } )
    {
      double intensity = 0.0;
      for( const ReferenceLineInfo::RefLine &l : ref_lines->m_ref_lines )
      {
        if( l.m_parent_nuclide && (l.m_parent_nuclide->symbol == line.first) && (fabs(l.m_energy - line.second) < 0.1)
           && (l.m_particle_type == ReferenceLineInfo::RefLine::Particle::Gamma) )
          intensity += l.m_decay_intensity;
      }
      answer.push_back( answer.empty() ? intensity : intensity/answer.front() );
    }
    return answer;
  };//intensities lambda

  const std::tuple<const char *,const char *,vector<double>> expected[] = {
    { "Pu low burnup",  "20y", { 0.0159367, 0.0641027, 0.518887, 1761.20, 3.32707E-4 } },
    { "Pu high burnup", "20y", { 3.85865, 0.415605, 47.7404, 162040., 0.131576 } },
    { "Pu heat source", "20y", { 908.524, 0.137944, 5.64184, 19149.5, 0.0101743 } },
    { "Pu low burnup",  "0y",  { 0.0186551, 0.0642014, 0.0, 0.0, 3.32528E-4 } }
  };
  for( const auto &[name, age, ratios] : expected )
  {
    const vector<double> found = intensities( name, age );
    BOOST_REQUIRE_EQUAL( found.size(), ratios.size() + 1 );
    BOOST_CHECK_GT( found[0], 0.0 );
    for( size_t i = 0; i < ratios.size(); ++i )
      BOOST_CHECK_MESSAGE( fabs( found[i+1] - ratios[i] ) <= 2.0E-4*ratios[i],
                           name << " at " << age << ", line " << i << ": " << std::setprecision(7) << found[i+1] << ", and not " << ratios[i] );
  }
}//BOOST_AUTO_TEST_CASE( testPlutoniumMixtureLines )


/** All types of sources in a "dynamic_ref_lines.xml" are among the kinetic reference lines, as they are in that file, and
 with their shielding.
 */
BOOST_AUTO_TEST_CASE( testKineticAlwaysSources )
{
  SetDataDirs::set_data_dir();

  const string user_dir = SpecUtils::temp_file_name( "test_RefLines_kinetic", SpecUtils::temp_dir() );
  BOOST_REQUIRE_EQUAL( SpecUtils::create_directory( user_dir ), 1 );
  {
    ofstream file( SpecUtils::append_path( user_dir, "dynamic_ref_lines.xml" ).c_str(), ios::binary );
    file << "<RefLineDefinitions>"
      "<SourceLines name=\"Annihilation\"><Line atten=\"false\">510.99891 1.0</Line></SourceLines>"
      "<SourceLines name=\"U-iso\" weight=\"3\"><Line>300 1.0</Line></SourceLines>"  //add_ref_line.xml has another U-iso
      "<NucMixture name=\"My mix\" default-age=\"1 y\" weight=\"2\"><Nuc name=\"Cs137\" act-frac=\"1\"/><Nuc name=\"Co60\" act-frac=\"1\"/></NucMixture>"
      "<IndividualSource name=\"Eu152\" shield-material=\"Fe (iron)\" shield-thickness=\"1 cm\"/>"
      "<IndividualSource name=\"Ba133\" shield-material=\"AN=26, AD=7.874\"/>"
      "<IndividualSource name=\"K40\"/>"
      "</RefLineDefinitions>";
  }

  {//begin session
    SessionFixture session( user_dir );
    RefLineDynamic * const kinetic = session.m_interspec->refLineDynamic();
    BOOST_REQUIRE( kinetic );
    kinetic->setActive( true );
    BOOST_REQUIRE( session.run_posted( [kinetic]() -> bool {
      kinetic->startPushUpdates();  //only does something if the lines need updating
      return !!kinetic->current_lines();
    } ) );
    const auto all_lines = kinetic->current_lines();

    const auto source = [&all_lines]( const string &name ) -> const pair<double,ReferenceLineInfo> & {
      for( const pair<double,ReferenceLineInfo> &src : *all_lines )
      {
        if( src.second.m_input.m_input_txt == name )
          return src;
      }
      BOOST_REQUIRE_MESSAGE( false, "No kinetic reference lines for '" << name << "'" );
      return all_lines->front();
    };

    const shared_ptr<const Material> iron = MaterialDB::instance()->material( "Fe (iron)" );
    BOOST_REQUIRE( iron );
    const auto check_shielding = []( const ReferenceLineInfo &info, const double energy, const double expected ){
      size_t num_found = 0;
      for( const ReferenceLineInfo::RefLine &line : info.m_ref_lines )
      {
        if( fabs(line.m_energy - energy) > 0.2 )
          continue;
        num_found += 1;
        BOOST_CHECK_CLOSE( line.m_shield_atten, expected, 1.0 );
      }
      BOOST_CHECK_MESSAGE( num_found, "No " << energy << " keV line for " << info.m_input.m_input_txt );
    };
    const auto iron_transmission = [&iron]( const double energy ) -> double {
      return exp( -GammaInteractionCalc::transmition_coefficient_material( iron.get(), energy, 1.0*PhysicalUnits::cm ) );
    };
    check_shielding( source( "Eu152" ).second, 121.78, iron_transmission( 121.78 ) );
    check_shielding( source( "Eu152" ).second, 1408.0, iron_transmission( 1408.0 ) );
    check_shielding( source( "Ba133" ).second, 356.0, iron_transmission( 356.0 ) );  //the same areal density of iron
    check_shielding( source( "K40" ).second, 1460.8, 1.0 );

    const pair<double,ReferenceLineInfo> &annih = source( "Annihilation" );
    BOOST_CHECK_EQUAL( annih.first, 1.0 );
    BOOST_REQUIRE_EQUAL( annih.second.m_ref_lines.size(), 1u );
    BOOST_CHECK_CLOSE( annih.second.m_ref_lines[0].m_energy, 510.99891, 1.0E-4 );

    const pair<double,ReferenceLineInfo> &u_iso = source( "U-iso" );
    BOOST_CHECK_EQUAL( u_iso.first, 3.0 );
    BOOST_REQUIRE_EQUAL( u_iso.second.m_ref_lines.size(), 1u );
    BOOST_CHECK_CLOSE( u_iso.second.m_ref_lines[0].m_energy, 300.0, 1.0E-4 );

    const pair<double,ReferenceLineInfo> &mix = source( "My mix" );
    BOOST_CHECK_EQUAL( mix.first, 2.0 );
    BOOST_CHECK( mix.second.m_source_type == ReferenceLineInfo::SourceType::NuclideMixture );
    std::set<string> parents;
    for( const ReferenceLineInfo::RefLine &line : mix.second.m_ref_lines )
      parents.insert( line.m_parent_nuclide ? line.m_parent_nuclide->symbol : string() );
    BOOST_CHECK( parents == (std::set<string>{ "Co60", "Cs137" }) );
  }//end session

  std::filesystem::remove_all( user_dir );
}//BOOST_AUTO_TEST_CASE( testKineticAlwaysSources )


// Region peaks do not have an amplitude or width; asking for them ended the program, as this is done in another thread
BOOST_AUTO_TEST_CASE( testKineticLinesWithRegionPeak )
{
  SessionFixture session( "" );
  const shared_ptr<const SpecMeas> foreground = session.m_interspec->measurment( SpecUtils::SpectrumType::Foreground );
  const shared_ptr<SpecMeas> background = make_shared<SpecMeas>();
  background->uniqueCopyContents( *foreground );
  session.m_interspec->setSpectrum( background, { 1 }, SpecUtils::SpectrumType::Background, {} );

  // Far enough above 1022 keV to have escape lines
  const shared_ptr<PeakDef> region = make_shared<PeakDef>( 2700.0, 2.0, 5000.0 );
  region->m_type = PeakDef::DataDefined;
  region->continuum()->setType( PeakContinuum::Linear );
  region->continuum()->setRange( 2680.0, 2720.0 );

  RefLineDynamic * const kinetic = session.m_interspec->refLineDynamic();
  BOOST_REQUIRE( kinetic );
  kinetic->setActive( true );
  for( const bool in_background : { false, true } )
  {
    const shared_ptr<const vector<pair<double,ReferenceLineInfo>>> prev_lines = kinetic->current_lines();
    const shared_ptr<PeakModel> model = session.m_interspec->peakModel();
    model->setPeaks( vector<shared_ptr<const PeakDef>>{ region } );
    model->setPeaks( in_background ? deque<shared_ptr<const PeakDef>>{ region } : deque<shared_ptr<const PeakDef>>{},
                     SpecUtils::SpectrumType::Background );
    BOOST_REQUIRE( session.run_posted( [&]() -> bool {
      kinetic->startPushUpdates();  //only does something if the lines need updating
      return kinetic->current_lines() && (kinetic->current_lines() != prev_lines);
    } ) );

    size_t num_escape = 0;
    for( const pair<double,ReferenceLineInfo> &src : *kinetic->current_lines() )
    {
      for( const ReferenceLineInfo::RefLine &line : src.second.m_ref_lines )
        num_escape += (fabs( line.m_energy - (2700.0 - 510.999) ) < 0.1);
    }
    BOOST_CHECK_EQUAL( num_escape, size_t(1) );
  }//for( const bool in_background : { false, true } )
}//BOOST_AUTO_TEST_CASE( testKineticLinesWithRegionPeak )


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

// The chart shows the lines while the user has not finished entering the shielding thickness, e.g. "1 c"; a developer check in
//  #ReferenceLineInfo::toJson used to throw for this, after which nothing in InterSpec could be used until the text was corrected.
BOOST_AUTO_TEST_CASE( testJsonWithUnfinishedShieldingThickness )
{
  SetDataDirs::set_data_dir();
  
  for( const string thickness : { "1 c", "1.0 cm", "" } )
  {
    RefLineInput input;
    input.m_input_txt = "Ba133";
    input.m_showGammas = true;
    input.m_shielding_name = "Fe (iron)";
    input.m_shielding_thickness = thickness;
    
    shared_ptr<ReferenceLineInfo> ref_lines;
    BOOST_REQUIRE_NO_THROW( ref_lines = ReferenceLineInfo::generateRefLineInfo(input) );
    BOOST_REQUIRE( ref_lines );
    
    string json;
    BOOST_REQUIRE_NO_THROW( ref_lines->toJson(json) );
    
    nlohmann::json parsed;
    BOOST_REQUIRE_NO_THROW( parsed = nlohmann::json::parse(json) );
    BOOST_CHECK( !parsed["lines"].empty() );
    
    // The lines are not attenuated by a thickness that can not be read, so the chart should not say that they are
    BOOST_CHECK_EQUAL( parsed.contains("shielding"), (thickness == "1.0 cm") );
    BOOST_CHECK_EQUAL( parsed.contains("shieldingThickness"), (thickness == "1.0 cm") );
  }//for( loop over thicknesses )
}//BOOST_AUTO_TEST_CASE( testJsonWithUnfinishedShieldingThickness )
