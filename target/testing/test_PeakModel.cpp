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

#include <set>
#include <array>
#include <cmath>
#include <deque>
#include <tuple>
#include <chrono>
#include <memory>
#include <string>
#include <thread>
#include <vector>
#include <sstream>
#include <functional>

#include <Wt/WApplication.h>
#include <Wt/WAbstractItemView.h>
#include <Wt/WAbstractItemDelegate.h>
#include <Wt/Test/WTestEnvironment.h>

#ifdef _WIN32
#include "winsock2.h"
#include "Windows.h"
#endif

//#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE PeakModel_suite
//#include <boost/test/unit_test.hpp>
#include <boost/test/included/unit_test.hpp>

#include <nlohmann/json.hpp>

#include "rapidxml/rapidxml.hpp"

#include "SandiaDecay/SandiaDecay.h"

#include "SpecUtils/SpecFile.h"
#include "SpecUtils/Filesystem.h"
#include "SpecUtils/StringAlgo.h"
#include "SpecUtils/EnergyCalibration.h"

#include "InterSpec/PeakDef.h"
#include "InterSpec/PeakFit.h"
#include "InterSpec/SpecMeas.h"
#include "InterSpec/InterSpec.h"
#include "InterSpec/IsotopeId.h"
#include "InterSpec/PeakModel.h"
#include "InterSpec/AuxWindow.h"
#include "InterSpec/RelEffChart.h"
#include "InterSpec/AnalystChecks.h"
#include "InterSpec/InterSpecApp.h"
#include "InterSpec/PeakFitUtils.h"
#include "InterSpec/InterSpecUser.h"
#include "InterSpec/PeakFitDetPrefs.h"
#include "InterSpec/PeakInfoDisplay.h"
#include "InterSpec/UndoRedoManager.h"
#include "InterSpec/MakeFwhmForDrf.h"
#include "InterSpec/RelActCalcAuto.h"
#include "InterSpec/UserPreferences.h"
#include "InterSpec/ReferenceLineInfo.h"
#include "InterSpec/DetectorPeakResponse.h"
#include "InterSpec/IsotopeSearchByEnergy.h"
#include "InterSpec/ReferencePhotopeakDisplay.h"
#include "InterSpec/PeakSearchGuiUtils.h"
#include "InterSpec/DecayDataBaseServer.h"
#include "InterSpec/D3SpectrumDisplayDiv.h"


using namespace std;
using namespace boost::unit_test;


std::string sm_static_data_dir = "";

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

  const std::string sandia_decay_file = SpecUtils::append_path(datadir, "sandia.decay.xml");
  BOOST_REQUIRE_MESSAGE( !sandia_decay_file.empty() && SpecUtils::is_file(sandia_decay_file),
                        "Error finding sandia.decay.xml" );
  
  // Set the static data directory so we have cross-sections, reactions, and all that
  BOOST_REQUIRE_NO_THROW( InterSpec::setStaticDataDirectory( datadir ) );

  sm_static_data_dir = datadir;

  // Make sure we can actually init the decay database
  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
  BOOST_REQUIRE_MESSAGE( db, "Error initing SandiaDecayDataBase" );
  const SandiaDecay::Nuclide * const u238 = db->nuclide("U238");
  BOOST_REQUIRE_MESSAGE( u238, "Full SandiaDecayDataBase empty?" );
}//void set_data_dir()


/** A flat spectrum of 3000 channels, to read peak CSVs against. */
shared_ptr<const SpecUtils::Measurement> make_flat_spectrum( const float keV_per_channel = 1.0f )
{
  const size_t nchannel = 3000;
  const shared_ptr<SpecUtils::EnergyCalibration> cal = make_shared<SpecUtils::EnergyCalibration>();
  cal->set_polynomial( nchannel, { 0.0f, keV_per_channel }, {} );

  const shared_ptr<SpecUtils::Measurement> meas = make_shared<SpecUtils::Measurement>();
  meas->set_gamma_counts( make_shared<vector<float>>( nchannel, 10.0f ), 300.0f, 300.0f );
  meas->set_energy_calibration( cal );

  return meas;
}//make_flat_spectrum()


/** `gammaParticleEnergy()`, or -1 if the peak has no usable source. */
double source_energy( const PeakDef &peak )
{
  try
  {
    return peak.hasSourceGammaAssigned() ? peak.gammaParticleEnergy() : -1.0;
  }catch( std::exception & )
  {
  }

  return -1.0;
}//source_energy(...)


string transition_str( const SandiaDecay::Transition * const trans )
{
  if( !trans )
    return "none";

  return (trans->parent ? trans->parent->symbol : string("null")) + "->"
         + (trans->child ? trans->child->symbol : string("null"));
}//transition_str(...)


BOOST_AUTO_TEST_CASE( testSetNuclideXrayRctn )
{
  set_data_dir();

  auto check_extract_energy = []( std::string testval, const double expected_energy, const std::string expected_str ) {
    const double energy = PeakDef::extract_energy_from_peak_source_string(testval);
    BOOST_CHECK( energy == expected_energy );
    BOOST_CHECK( testval == expected_str );
  };

  check_extract_energy( "fe xray 98.2 kev", 98.2, "fe xray" );
  check_extract_energy( "5.34e+2 kev", 534, "" );
  check_extract_energy( "hf178m 5.34e-3 Mev", 5.34, "hf178m" );
  check_extract_energy( "8.0e+02 kev hf178m", 800, "hf178m" );
  check_extract_energy( "8.0E+02 kev hf178m", 800, "hf178m" );
  check_extract_energy( "hf178m2 574. KEV", 574, "hf178m2" );
  check_extract_energy( "hf178m2 574.", 574, "hf178m2" );
  check_extract_energy( "u232 xray 98.", 98, "u232 xray" );
  check_extract_energy( "u232 xray 98", 98, "u232 xray" );
  check_extract_energy( "u232 98", 98, "u232" );
  check_extract_energy( "98 u232", -1, "98 u232" );
  check_extract_energy( "u-232", -1.0, "u-232" );
  check_extract_energy( "321 u-232", -1.0, "321 u-232" );
  check_extract_energy( "321 keV u-232", 321, "u-232" );
  check_extract_energy( "3.3mev be(a,n)", 3300, "be(a,n)" );
  check_extract_energy( "co60 1173.23", 1173.23, "co60" );
  check_extract_energy( "co60 1173.23 kev", 1173.23, "co60" );
  check_extract_energy( "1173.23 kev co60", 1173.23, "co60" );
  check_extract_energy( "CO60 1173.23", 1173.23, "CO60" );
  check_extract_energy( "CO60 1173", 1173, "CO60" );
  check_extract_energy( "1173 CO60", -1, "1173 CO60" );
  check_extract_energy( "1173.0 CO60", -1, "1173.0 CO60" );
  check_extract_energy( "Pb 98", -1, "Pb 98" );
  check_extract_energy( "Pb 98.2", 98.2, "Pb" );


  const SandiaDecay::SandiaDecayDataBase *db = DecayDataBaseServer::database();
  BOOST_REQUIRE( db );

  PeakModel::SetGammaSource result;

  PeakDef peak;
  const SandiaDecay::Nuclide *nuc = nullptr;


  peak = PeakDef( 1001, 1, 1.8E6 );
  nuc = db->nuclide( "U238" );
  result = PeakModel::setNuclide( peak, PeakDef::SourceGammaType::NormalGamma, nuc, 1001, 4.0 );
  BOOST_CHECK( result == PeakModel::SetGammaSource::SourceAndUseChanged );
  BOOST_CHECK( peak.parentNuclide() == nuc );
  BOOST_CHECK( fabs(peak.gammaParticleEnergy() - 1001) < 1.0 );

  nuc = db->nuclide( "Th232" );
  peak = PeakDef( 2614-511, 5, 1.8E6 );
  BOOST_CHECK( !peak.useForShieldingSourceFit() );
  BOOST_CHECK( !peak.useForManualRelEff() );
  result = PeakModel::setNuclide( peak, PeakDef::SourceGammaType::SingleEscapeGamma, nuc, 2614, 4.0 );
  BOOST_CHECK( result == PeakModel::SetGammaSource::SourceChange );
  BOOST_CHECK( !peak.useForShieldingSourceFit() );
  BOOST_CHECK( !peak.useForManualRelEff() );
  BOOST_CHECK( peak.parentNuclide() == nuc );
  BOOST_CHECK( fabs(peak.gammaParticleEnergy() - (2614-511)) < 1.0 );
  BOOST_CHECK( peak.sourceGammaType() == PeakDef::SourceGammaType::SingleEscapeGamma );


  nuc = db->nuclide( "Th232" );
  peak = PeakDef( 2614-511-511, 5, 1.8E6 );
  result = PeakModel::setNuclide( peak, PeakDef::SourceGammaType::DoubleEscapeGamma, nuc, 2614, -1 );
  BOOST_CHECK( result == PeakModel::SetGammaSource::SourceChange );
  BOOST_CHECK( peak.parentNuclide() == nuc );
  BOOST_CHECK( !peak.useForShieldingSourceFit() );
  BOOST_CHECK( !peak.useForManualRelEff() );
  BOOST_CHECK( fabs(peak.gammaParticleEnergy() - (2614 - 511 - 511)) < 1.0 );
  BOOST_CHECK( peak.sourceGammaType() == PeakDef::SourceGammaType::DoubleEscapeGamma );

  peak = PeakDef( 2614-511, 5, 1.8E6 );
  result = PeakModel::setNuclideXrayReaction( peak, "Th232 S.E.", -1.0 );
  BOOST_CHECK( result == PeakModel::SetGammaSource::SourceChange );
  BOOST_CHECK( peak.parentNuclide() != nullptr );
  BOOST_CHECK( fabs(peak.gammaParticleEnergy() - (2614-511)) < 1.0 );
  BOOST_CHECK( peak.sourceGammaType() == PeakDef::SourceGammaType::SingleEscapeGamma );


  peak = PeakDef( 2614 - 511 - 511, 5, 1.8E6 );
  result = PeakModel::setNuclideXrayReaction( peak, "Th232 D.E.", -1.0 );
  BOOST_CHECK( result == PeakModel::SetGammaSource::SourceChange );
  BOOST_CHECK( peak.parentNuclide() != nullptr );
  BOOST_CHECK( fabs(peak.gammaParticleEnergy() - (2614 - 511 - 511)) < 1.0 );
  BOOST_CHECK( peak.sourceGammaType() == PeakDef::SourceGammaType::DoubleEscapeGamma );

  peak = PeakDef( 2614 - 511 - 100, 5, 1.8E6 );
  result = PeakModel::setNuclideXrayReaction( peak, "Th232 2614 keV D.E.", -1.0 );
  BOOST_CHECK( result == PeakModel::SetGammaSource::SourceChange );
  BOOST_CHECK( peak.parentNuclide() != nullptr );
  BOOST_CHECK( fabs(peak.gammaParticleEnergy() - (2614 - 511 - 511)) < 1.0 );
  BOOST_CHECK( peak.sourceGammaType() == PeakDef::SourceGammaType::DoubleEscapeGamma );

  peak = PeakDef( 2223.248, 5, 1.8E6 );
  result = PeakModel::setNuclideXrayReaction( peak, "H(n,g) 2223.248 keV", -1.0 );
  BOOST_CHECK( result == PeakModel::SetGammaSource::SourceChange );
  BOOST_CHECK( peak.reaction() != nullptr );
  BOOST_CHECK( fabs(peak.gammaParticleEnergy() - 2223.248) < 1.0 );
  BOOST_CHECK( peak.sourceGammaType() == PeakDef::SourceGammaType::NormalGamma );

  peak = PeakDef( 100.0, 5, 1.8E6 );
  result = PeakModel::setNuclideXrayReaction( peak, "H(n,g) 2223.248", -1.0 );
  BOOST_CHECK( result == PeakModel::SetGammaSource::SourceChange );
  BOOST_CHECK( peak.reaction() != nullptr );
  BOOST_CHECK( fabs(peak.gammaParticleEnergy() - 2223.248) < 1.0 );
  BOOST_CHECK( peak.sourceGammaType() == PeakDef::SourceGammaType::NormalGamma );

  peak = PeakDef( 2223.248, 5, 1.8E6 );
  result = PeakModel::setNuclideXrayReaction( peak, "H(n,g)", 4.0 );
  BOOST_CHECK( result == PeakModel::SetGammaSource::SourceChange );
  BOOST_CHECK( peak.reaction() != nullptr );
  BOOST_CHECK( fabs(peak.gammaParticleEnergy() - 2223.248) < 1.0 );
  BOOST_CHECK( peak.sourceGammaType() == PeakDef::SourceGammaType::NormalGamma );

  peak = PeakDef( 2223.248, 5, 1.8E6 );
  result = PeakModel::setNuclideXrayReaction( peak, "H(n,g) 2223.248 keV S.E.", 4.0 );
  BOOST_CHECK( result == PeakModel::SetGammaSource::SourceChange );
  BOOST_CHECK( peak.reaction() != nullptr );
  BOOST_CHECK( fabs(peak.gammaParticleEnergy() - (2223.248-511)) < 1.0 );
  BOOST_CHECK( peak.sourceGammaType() == PeakDef::SourceGammaType::SingleEscapeGamma );

  peak = PeakDef( 2223.248, 5, 1.8E6 );
  result = PeakModel::setNuclideXrayReaction( peak, "H(n,g) 2223.248 keV D.E.", 4.0 );
  BOOST_CHECK( result == PeakModel::SetGammaSource::SourceChange );
  BOOST_CHECK( peak.reaction() != nullptr );
  BOOST_CHECK( fabs(peak.gammaParticleEnergy() - (2223.248-2*511)) < 2.0 );
  BOOST_CHECK( peak.sourceGammaType() == PeakDef::SourceGammaType::DoubleEscapeGamma );

  peak = PeakDef( 100, 5, 1.8E6 );
  result = PeakModel::setNuclideXrayReaction( peak, "U xray 98.4340 kev", -1. );
  BOOST_CHECK( result == PeakModel::SetGammaSource::SourceChange );
  BOOST_CHECK( peak.xrayElement() != nullptr );
  BOOST_CHECK( fabs(peak.gammaParticleEnergy() - 98.4340) < 1.0 );
  BOOST_CHECK( peak.sourceGammaType() == PeakDef::SourceGammaType::NormalGamma );

  peak = PeakDef( 574, 5, 1.8E6 );
  nuc = db->nuclide( "hf178m2" );
  BOOST_REQUIRE( nuc );
  result = PeakModel::setNuclideXrayReaction( peak, "hf178m2 574.219971 kev", -1. );
  BOOST_CHECK( result == PeakModel::SetGammaSource::SourceAndUseChanged );
  BOOST_CHECK( peak.parentNuclide() == nuc );
  BOOST_CHECK( fabs(peak.gammaParticleEnergy() - 574.219971) < 1.0 );
  BOOST_CHECK( peak.sourceGammaType() == PeakDef::SourceGammaType::NormalGamma );

  peak = PeakDef( 574, 5, 1.8E6 );
  nuc = db->nuclide( "hf178m2" );
  BOOST_REQUIRE( nuc );
  result = PeakModel::setNuclideXrayReaction( peak, "hf178m2", -1. );
  BOOST_CHECK( result == PeakModel::SetGammaSource::SourceAndUseChanged );
  BOOST_CHECK( peak.parentNuclide() == nuc );
  BOOST_CHECK( fabs(peak.gammaParticleEnergy() - 574.219971) < 1.0 );
  BOOST_CHECK( peak.sourceGammaType() == PeakDef::SourceGammaType::NormalGamma );

  peak = PeakDef( 100, 5, 1.8E6 );
  nuc = db->nuclide( "hf178m2" );
  BOOST_REQUIRE( nuc );
  result = PeakModel::setNuclideXrayReaction( peak, "hf178m2 574.219971", -1. );
  BOOST_CHECK( result == PeakModel::SetGammaSource::SourceAndUseChanged );
  BOOST_CHECK( peak.parentNuclide() == nuc );
  BOOST_CHECK( fabs(peak.gammaParticleEnergy() - 574.219971) < 1.0 );
  BOOST_CHECK( peak.sourceGammaType() == PeakDef::SourceGammaType::NormalGamma );

  peak = PeakDef( 84.9, 5, 1.8E6 );
  result = PeakModel::setNuclideXrayReaction( peak, "Pb xray 84.9 kev", -1. );
  BOOST_CHECK( result == PeakModel::SetGammaSource::SourceChange );
  BOOST_CHECK( peak.xrayElement() );
  BOOST_CHECK( fabs(peak.gammaParticleEnergy() - 84.9) < 1.0 );
  BOOST_CHECK( peak.sourceGammaType() == PeakDef::SourceGammaType::NormalGamma );

  peak = PeakDef( 84.9, 5, 1.8E6 );
  result = PeakModel::setNuclideXrayReaction( peak, "Pb 84.9 kev", -1. );
  BOOST_CHECK( result == PeakModel::SetGammaSource::SourceChange );
  BOOST_CHECK( peak.xrayElement() );
  BOOST_CHECK( fabs(peak.gammaParticleEnergy() - 84.9) < 1.0 );
  BOOST_CHECK( peak.sourceGammaType() == PeakDef::SourceGammaType::NormalGamma );

  peak = PeakDef( 84.9, 5, 1.8E6 );
  result = PeakModel::setNuclideXrayReaction( peak, "Pb212 84.9 kev", -1. );
  BOOST_CHECK( result == PeakModel::SetGammaSource::SourceChange );
  BOOST_CHECK( peak.parentNuclide() );
  BOOST_CHECK( peak.parentNuclide()->symbol == "Pb212" );
  BOOST_CHECK( fabs(peak.gammaParticleEnergy() - 84.865) < 1.0 );
  BOOST_CHECK( peak.sourceGammaType() == PeakDef::SourceGammaType::XrayGamma );

  peak = PeakDef( 511, 5, 1.8E6 );
  BOOST_CHECK( !peak.hasSourceGammaAssigned() );
  result = PeakModel::setNuclideXrayReaction( peak, "Na22 511 kev", -1. );
  BOOST_CHECK( result == PeakModel::SetGammaSource::SourceChange );
  BOOST_CHECK( peak.parentNuclide() );
  BOOST_CHECK( peak.parentNuclide()->symbol == "Na22" );
  BOOST_CHECK( fabs( peak.gammaParticleEnergy() - 511 ) < 1.0 );
  BOOST_CHECK( peak.sourceGammaType() == PeakDef::SourceGammaType::AnnihilationGamma );
  BOOST_CHECK( peak.hasSourceGammaAssigned() );

  peak = PeakDef( 511, 5, 1.8E6 );
  result = PeakModel::setNuclideXrayReaction( peak, "Na22 511 kev, I=1.8E+02%", -1. ); //e.g., from "Search for Peaks" dialog
  BOOST_CHECK( result == PeakModel::SetGammaSource::SourceChange );
  BOOST_CHECK( peak.parentNuclide() );
  BOOST_CHECK( peak.parentNuclide()->symbol == "Na22" );
  BOOST_CHECK( fabs( peak.gammaParticleEnergy() - 511 ) < 1.0 );
  BOOST_CHECK( peak.sourceGammaType() == PeakDef::SourceGammaType::AnnihilationGamma );
  BOOST_CHECK( peak.hasSourceGammaAssigned() );

  // The annihilation reaction; the first form is how peak search assigns it from reference lines
  for( const char *txt : { "Annihilation 510.998901 keV", "Annihilation" } )
  {
    peak = PeakDef( 511, 5, 1.8E6 );
    result = PeakModel::setNuclideXrayReaction( peak, txt, 4.0 );
    BOOST_CHECK_MESSAGE( result == PeakModel::SetGammaSource::SourceChange, "Failed to set '" << txt << "'" );
    BOOST_CHECK( peak.reaction() && (peak.sourceName() == "Annihilation") );
    BOOST_CHECK( fabs( source_energy(peak) - 511 ) < 1.0 );
    BOOST_CHECK( peak.sourceGammaType() == PeakDef::SourceGammaType::NormalGamma );
  }
}


// Every kind of source `write_peak_csv` writes must come back from `csv_to_candidate_fit_peaks`
//  as the same source.
BOOST_AUTO_TEST_CASE( peakCsvRoundTripKeepsSources )
{
  set_data_dir();

  const shared_ptr<const SpecUtils::Measurement> meas = make_flat_spectrum();

  struct SrcCase
  {
    double mean;                     // Where the peak is in the spectrum
    string src;                      // As a user would type it, with the photon energy
    string name;                     // Expected `PeakDef::sourceName()`
    PeakDef::SourceGammaType type;
    double energy;                   // Expected `gammaParticleEnergy()`
  };

  const double me = 510.9989;
  const vector<SrcCase> cases{
    { 2614.53,          "Th232 2614.53 keV",      "Th232",  PeakDef::NormalGamma,       2614.53 },
    { 2614.53 - me,     "Th232 2614.53 keV S.E.", "Th232",  PeakDef::SingleEscapeGamma, 2614.53 - me },
    { 2614.53 - 2.0*me, "Th232 2614.53 keV D.E.", "Th232",  PeakDef::DoubleEscapeGamma, 2614.53 - 2.0*me },
    { 2223.25,          "H(n,g) 2223.25 keV",     "H(n,g)", PeakDef::NormalGamma,       2223.25 },
    { 2223.25 - me,     "H(n,g) 2223.25 keV S.E.", "H(n,g)", PeakDef::SingleEscapeGamma, 2223.25 - me },
    { 2223.25 - 2.0*me, "H(n,g) 2223.25 keV D.E.", "H(n,g)", PeakDef::DoubleEscapeGamma, 2223.25 - 2.0*me },
    { 30.97,            "Ba133 xray 30.97 keV",   "Ba133",  PeakDef::XrayGamma,         30.97 },
    { 75.0,             "Pb xray 75.0 keV",       "Pb",     PeakDef::NormalGamma,       75.0 },
    { 511.0,            "Na22 511 keV",           "Na22",   PeakDef::AnnihilationGamma, 511.0 },
    { 511.0,            "Annihilation 511 keV",   "Annihilation", PeakDef::NormalGamma, 511.0 }
  };

  deque<shared_ptr<const PeakDef>> peaks;
  for( const SrcCase &c : cases )
  {
    PeakDef peak( c.mean, 1.0, 1000.0 );
    peak.continuum()->setRange( c.mean - 6.0, c.mean + 6.0 );

    PeakModel::setNuclideXrayReaction( peak, c.src, 4.0 );

    // Make sure the test itself set up the source it meant to
    BOOST_REQUIRE_MESSAGE( (peak.sourceName() == c.name) && (peak.sourceGammaType() == c.type)
                           && (fabs(source_energy(peak) - c.energy) < 0.5),
                          "Setting '" << c.src << "' gave '" << peak.sourceName() << "', type "
                          << int(peak.sourceGammaType()) << ", at " << source_energy(peak) << " keV" );

    peaks.push_back( make_shared<const PeakDef>( peak ) );
  }//for( const SrcCase &c : cases )

  stringstream csv;
  PeakModel::write_peak_csv( csv, "synthetic", PeakModel::PeakCsvType::Full, peaks, meas );

  stringstream in( csv.str() );
  const vector<PeakDef> read_peaks = PeakModel::csv_to_candidate_fit_peaks( meas, in );
  BOOST_REQUIRE_EQUAL( read_peaks.size(), peaks.size() );

  // Peaks are read back in the order they were written
  for( size_t i = 0; i < peaks.size(); ++i )
  {
    const PeakDef &orig = *peaks[i];
    const PeakDef &read = read_peaks[i];
    const string label = orig.sourceName() + " at " + std::to_string( orig.mean() ) + " keV";

    BOOST_REQUIRE_MESSAGE( fabs(read.mean() - orig.mean()) < 0.01,
                          label << ": read back at " << read.mean() << " keV" );
    BOOST_CHECK_MESSAGE( read.sourceGammaType() == orig.sourceGammaType(),
                        label << ": source type " << int(orig.sourceGammaType())
                        << " read back as " << int(read.sourceGammaType()) );
    BOOST_CHECK_MESSAGE( (read.parentNuclide() == orig.parentNuclide())
                         && (read.reaction() == orig.reaction())
                         && (read.xrayElement() == orig.xrayElement()),
                        label << ": source read back as '" << read.sourceName() << "'" );
    BOOST_CHECK_MESSAGE( (read.nuclearTransition() == orig.nuclearTransition())
                         && (read.decayParticleIndex() == orig.decayParticleIndex()),
                        label << ": transition " << transition_str( orig.nuclearTransition() )
                        << " read back as " << transition_str( read.nuclearTransition() ) );
    BOOST_CHECK_MESSAGE( fabs(source_energy(read) - source_energy(orig)) < 0.01,
                        label << ": gammaParticleEnergy " << source_energy(orig)
                        << " keV read back as " << source_energy(read) << " keV" );
  }//for( size_t i = 0; i < peaks.size(); ++i )
}//BOOST_AUTO_TEST_CASE( peakCsvRoundTripKeepsSources )


// Pins the source convention that existing CSV and SPE files use: an escape peak's
//  "Photopeak_Energy" is the escape-peak energy, a reaction's comma is written as a space,
//  element x-rays are written like "Pb-xray", and the annihilation reaction as "Annihilation".
BOOST_AUTO_TEST_CASE( peakCsvReadsSourcesAsWritten )
{
  set_data_dir();

  const shared_ptr<const SpecUtils::Measurement> meas = make_flat_spectrum();

  stringstream csv(
    "Centroid,Net_Area,FWHM,Nuclide,Photopeak_Energy,ROI_Lower_Energy,ROI_Upper_Energy\r\n"
    "2103.53,1000,2.35,Th232 (S.E.),2103.53,2097.5,2109.5\r\n"
    "1592.54,1000,2.35,Th232 (D.E.),1592.54,1586.5,1598.5\r\n"
    "1712.25,1000,2.35,H(n g) (S.E.),1712.25,1706.25,1718.25\r\n"
    "75.00,1000,2.35,Pb-xray,75.00,69,81\r\n"
    "511.00,1000,2.35,Annihilation,511.00,505,517\r\n" );

  const vector<PeakDef> peaks = PeakModel::csv_to_candidate_fit_peaks( meas, csv );
  BOOST_REQUIRE_EQUAL( peaks.size(), size_t(5) );

  auto check_peak = []( const PeakDef &p, const string &name, const PeakDef::SourceGammaType type,
                        const string &transition, const double energy ){
    BOOST_CHECK_MESSAGE( p.sourceName() == name, "Expected '" << name << "', got '" << p.sourceName() << "'" );
    BOOST_CHECK_MESSAGE( p.sourceGammaType() == type,
                        name << ": expected type " << int(type) << ", got " << int(p.sourceGammaType()) );
    BOOST_CHECK_MESSAGE( transition_str( p.nuclearTransition() ) == transition,
                        name << ": expected transition " << transition << ", got "
                        << transition_str( p.nuclearTransition() ) );
    BOOST_CHECK_MESSAGE( fabs(source_energy(p) - energy) < 0.01,
                        name << ": expected " << energy << " keV, got " << source_energy(p) << " keV" );
  };

  check_peak( peaks[0], "Th232",  PeakDef::SingleEscapeGamma, "Tl208->Pb208", 2103.53 );
  check_peak( peaks[1], "Th232",  PeakDef::DoubleEscapeGamma, "Tl208->Pb208", 1592.54 );
  check_peak( peaks[2], "H(n,g)", PeakDef::SingleEscapeGamma, "none",         1712.25 );
  check_peak( peaks[3], "Pb",     PeakDef::NormalGamma,       "none",         74.97 ); //rounded 75.00 snaps to Pb Ka1
  check_peak( peaks[4], "Annihilation", PeakDef::NormalGamma, "none",         511.0 );
}//BOOST_AUTO_TEST_CASE( peakCsvReadsSourcesAsWritten )


// Changing whether a continuum coefficient is fit for applies to the whole ROI, and must change nothing
//  else: the other peaks of the ROI used to all be replaced by copies of the peak being edited.
BOOST_AUTO_TEST_CASE( continuumFitForKeepsOtherPeaksOfRoi )
{
  const shared_ptr<PeakModel> model = PeakModel::create();
  model->setNoSpecMeasBacking();
  model->setForeground( make_flat_spectrum() );

  const auto make_continuum = []( const double lower, const double upper ) -> shared_ptr<PeakContinuum> {
    const shared_ptr<PeakContinuum> cont = make_shared<PeakContinuum>();
    cont->setType( PeakContinuum::Linear );
    cont->setRange( lower, upper );
    cont->setParameters( lower, vector<double>{ 10.0, 0.0 }, vector<double>{} );
    return cont;
  };//make_continuum lambda

  const auto make_peak = []( const double mean, const double sigma, const double area,
                             const shared_ptr<PeakContinuum> &cont ) -> shared_ptr<const PeakDef> {
    const shared_ptr<PeakDef> peak = make_shared<PeakDef>( mean, sigma, area );
    peak->setContinuum( cont );
    return peak;
  };//make_peak lambda

  // The first two peaks share a ROI
  const shared_ptr<PeakContinuum> shared_cont = make_continuum( 1150.0, 1200.0 );
  model->setPeaks( vector<shared_ptr<const PeakDef>>{ make_peak( 1165.0, 1.0, 5000.0, shared_cont ),
                                                      make_peak( 1180.0, 1.5, 4400.0, shared_cont ),
                                                      make_peak( 1332.5, 2.0, 3000.0, make_continuum( 1310.0, 1355.0 ) ) } );
  const double means[] = { 1165.0, 1180.0, 1332.5 };
  const double sigmas[] = { 1.0, 1.5, 2.0 };
  const double areas[] = { 5000.0, 4400.0, 3000.0 };

  const auto check_peaks = [&]( const bool roi_fits_coef_0, const string &when ){
    const shared_ptr<const deque<shared_ptr<const PeakDef>>> peaks = model->peaks();
    BOOST_REQUIRE( peaks );
    BOOST_REQUIRE_EQUAL( peaks->size(), size_t(3) );
    BOOST_REQUIRE_EQUAL( model->rowCount(), 3 );

    for( size_t i = 0; i < 3; ++i )
    {
      const shared_ptr<const PeakDef> &peak = (*peaks)[i];
      BOOST_CHECK_MESSAGE( (peak->mean() == means[i]) && (peak->sigma() == sigmas[i]) && (peak->amplitude() == areas[i]),
                          when << ": peak " << i << " is now mean=" << peak->mean() << ", sigma=" << peak->sigma()
                          << ", area=" << peak->amplitude() << " - expected " << means[i] << ", " << sigmas[i]
                          << ", " << areas[i] );
      // The rows displayed must be of these same peaks
      BOOST_CHECK_MESSAGE( model->indexOfPeak( peak ).row() == static_cast<int>(i), when << ": wrong row for peak " << i );

      const vector<bool> fit_for = peak->continuum()->fitForParameter();
      BOOST_REQUIRE_EQUAL( fit_for.size(), size_t(2) );
      BOOST_CHECK_MESSAGE( fit_for[0] == ((i < 2) ? roi_fits_coef_0 : true), when << ": wrong coefficient 0 for peak " << i );
      BOOST_CHECK_MESSAGE( fit_for[1], when << ": coefficient 1 changed for peak " << i );
    }//for( size_t i = 0; i < 3; ++i )

    BOOST_CHECK_MESSAGE( (*peaks)[0]->continuum() == (*peaks)[1]->continuum(), when << ": the ROI was split" );
    BOOST_CHECK_MESSAGE( (*peaks)[0]->continuum() != (*peaks)[2]->continuum(), when << ": the ROIs were joined" );
  };//check_peaks lambda

  check_peaks( true, "before" );

  model->setContinuumPolynomialFitFor( model->index( 0, 0 ), 0, false );
  check_peaks( false, "after pinning from the first peak" );

  model->setContinuumPolynomialFitFor( model->index( 1, 0 ), 0, true );
  check_peaks( true, "after un-pinning from the second peak" );
}//BOOST_AUTO_TEST_CASE( continuumFitForKeepsOtherPeaksOfRoi )


/** A Gaussian peak with a ROI of +-4 sigma, and optionally a source: its text, with the exact energy of the line. */
shared_ptr<const PeakDef> make_source_peak( const double mean, const double sigma, const string &src )
{
  const shared_ptr<PeakDef> peak = make_shared<PeakDef>( mean, sigma, 1000.0 );
  peak->continuum()->setType( PeakContinuum::Linear );
  peak->continuum()->setRange( mean - 4.0*sigma, mean + 4.0*sigma );
  if( !src.empty() )
  {
    BOOST_REQUIRE_MESSAGE( PeakModel::setNuclideXrayReaction( *peak, src, -1.0 ) != PeakModel::SetGammaSource::FailedSourceChange,
                           "Could not set '" << src << "'" );
  }
  return peak;
}//make_source_peak(...)


/** A model with just the one peak. */
shared_ptr<PeakModel> make_model( const shared_ptr<const PeakDef> &peak )
{
  const shared_ptr<PeakModel> model = PeakModel::create();
  model->setNoSpecMeasBacking();
  model->setForeground( make_flat_spectrum( 3.0f ) );  //to 9 MeV
  model->setPeaks( vector<shared_ptr<const PeakDef>>{ peak } );
  BOOST_REQUIRE_EQUAL( model->rowCount(), 1 );
  return model;
}//make_model(...)


/** Enters `text` in a cell of the models only peak, as the editor of the peak table does. */
bool enter_text( const shared_ptr<PeakModel> &model, const PeakModel::Columns column, const string &text )
{
  return model->setData( model->index( 0, column ), Wt::WString::fromUTF8( text ), Wt::ItemDataRole::Edit );
}

/** The text the editor of a cell starts with. */
string cell_text( const shared_ptr<PeakModel> &model, const PeakModel::Columns column )
{
  return Wt::asString( model->data( model->index( 0, column ), Wt::ItemDataRole::Edit ) ).toUTF8();
}

string source_description( const PeakDef &p )
{
  char energy[32];
  snprintf( energy, sizeof(energy), " %.2f keV", source_energy(p) );
  const char *types[] = { "", " annih.", " S.E.", " D.E.", " xray", " sum" };
  return p.sourceName() + types[static_cast<int>(p.sourceGammaType())] + energy;
}


// The energy given with a source says which line is meant, no matter how strong the lines next to it are.
BOOST_AUTO_TEST_CASE( energyInSourceTextGivesLine )
{
  set_data_dir();

  const auto check = []( const double mean, const double sigma, const string &txt, const double expected ){
    PeakDef peak( mean, sigma, 1000.0 );
    BOOST_CHECK_MESSAGE( PeakModel::setNuclideXrayReaction( peak, txt, 4.0 ) != PeakModel::SetGammaSource::FailedSourceChange,
                         "'" << txt << "' failed" );
    BOOST_CHECK_MESSAGE( fabs( source_energy(peak) - expected ) < 0.01, "'" << txt << "' on a peak at " << mean
                         << " keV gave " << source_energy(peak) << " keV - expected " << expected );
  };//check lambda

  // Widths of a NaI detector
  check( 379.42, 15.0, "Ba133 383.85 keV", 383.848 );
  check( 383.85, 15.0, "Ba133 383.85 keV", 383.848 );
  check( 379.42, 15.0, "Ba133 0.38385 MeV", 383.848 );
  check( 379.42, 15.0, "Ba133 384 keV", 383.848 );
  check( 201.0, 8.0, "U235 205.31 keV", 205.309 );
  check( 165.0, 8.0, "U235 163.36 keV", 163.357 );
  check( 1163.0, 1.0, "Cl(n,g) 1162.74 keV", 1162.74 );
  check( 778.2, 25.0, "Mo(n,g) 777.92 keV", 777.92 );

  // A rounded energy means the strong line it was rounded from, and not a very weak one that happens to be closer
  check( 351.9, 0.7, "Ra226 351.9 keV", 351.932 );
  check( 766.4, 0.9, "U238 766 keV", 766.37 );
  check( 205.3, 0.5, "U235 205 keV", 205.309 );
  check( 727.3, 0.9, "Th232 727 keV", 727.33 );
  check( 778.2, 0.7, "Mo(n,g) 778 keV", 778.22 );
  check( 696.5, 0.7, "Nd(n,g) 696 keV", 696.50 );
  check( 204.4, 0.4, "Tm(n,g) 204 keV", 204.45 );
  check( 74.7, 0.4, "U(n,g) 75 keV", 74.66 );
  check( 199.2, 0.4, "Gd(n,g) 0.199 MeV", 199.21 );

  // No line rounds to this energy, so it is the closest one, and not the much stronger one at 778.22 keV
  check( 778.2, 0.7, "Mo(n,g) 780.0 keV", 778.29 );

  // Without an energy, the strongest line that is reasonably near is still used
  check( 379.42, 15.0, "Ba133", 356.013 );

  // A CSV gives the energy of the line too
  const shared_ptr<const PeakDef> orig = make_source_peak( 379.42, 15.0, "Ba133 383.85 keV" );
  const shared_ptr<const SpecUtils::Measurement> meas = make_flat_spectrum();
  stringstream csv;
  PeakModel::write_peak_csv( csv, "nai", PeakModel::PeakCsvType::Full, { orig }, meas );
  const vector<PeakDef> read = PeakModel::csv_to_candidate_fit_peaks( meas, csv );
  BOOST_REQUIRE_EQUAL( read.size(), size_t(1) );
  BOOST_CHECK_EQUAL( source_description( read[0] ), source_description( *orig ) );
}//BOOST_AUTO_TEST_CASE( energyInSourceTextGivesLine )


// The mass number may be before the element
BOOST_AUTO_TEST_CASE( massNumberFirst )
{
  set_data_dir();

  const pair<string,string> cases[] = { {"137Cs", "Cs137"}, {"137-Cs 661.7 keV", "Cs137"}, {"60Co 1173.2 keV", "Co60"},
    {"99mTc", "Tc99m"}, {"110mAg 657.76 keV", "Ag110m"}, {"178m2Hf", "Hf178m2"}, {"99Mo", "Mo99"}, {"137 Cs", "Cs137"},
    {"Cs-137", "Cs137"}, {"hf178-meta2", "Hf178m2"}
  };
  for( const pair<string,string> &c : cases )
  {
    PeakDef peak( 661.0, 1.0, 1000.0 );
    PeakModel::setNuclideXrayReaction( peak, c.first, 4.0 );
    BOOST_CHECK_MESSAGE( peak.sourceName() == c.second, "'" << c.first << "' gave '" << peak.sourceName() << "'" );
  }

  for( const string txt : { "137", "98 U232", "137Xx", "999Cs" } )
  {
    PeakDef peak( 661.0, 1.0, 1000.0 );
    BOOST_CHECK_MESSAGE( PeakModel::setNuclideXrayReaction( peak, txt, 4.0 ) == PeakModel::SetGammaSource::FailedSourceChange,
                         "'" << txt << "' gave '" << peak.sourceName() << "'" );
  }
}//BOOST_AUTO_TEST_CASE( massNumberFirst )


// Clicking in a cell, and then somewhere else, enters the text the cell already has.
BOOST_AUTO_TEST_CASE( peakTableSameTextChangesNothing )
{
  set_data_dir();

  const pair<double,string> cases[] = { {2103.53, "Th232 2614.53 keV S.E."}, {1592.54, "Th232 2614.53 keV D.E."},
    {2742.42, "Co56 3253.42 keV S.E."}, {1732.03, "Na24 2754.03 keV D.E."}, {1712.25, "H(n,g) 2223.25 keV S.E."},
    {7120.14, "Fe(n,g) 7631.14 keV S.E."}, {6609.14, "Fe(n,g) 7631.14 keV D.E."}, {1440.14, "Cl(n,g) 1951.14 keV S.E."},
    {661.66, "Cs137 661.66 keV"}, {379.42, "Ba133 383.85 keV"}, {511.0, "Na22 511 keV"}, {75.0, "Pb xray 75.0 keV"}
  };
  for( const pair<double,string> &c : cases )
  {
    const shared_ptr<const PeakDef> orig = make_source_peak( c.first, 3.0, c.second );
    const string orig_src = source_description( *orig );

    for( const PeakModel::Columns column : { PeakModel::kIsotope, PeakModel::kPhotoPeakEnergy } )
    {
      const shared_ptr<PeakModel> model = make_model( orig );
      const string text = cell_text( model, column );
      BOOST_CHECK_MESSAGE( !enter_text( model, column, text ), "'" << text << "' was reported as a change" );
      const shared_ptr<const PeakDef> now = model->peaks()->front();
      BOOST_CHECK_MESSAGE( source_description( *now ) == orig_src,
                           "Entering '" << text << "' changed " << orig_src << " to " << source_description( *now ) );
      BOOST_CHECK( now->useForShieldingSourceFit() == orig->useForShieldingSourceFit() );
    }
  }//for( const pair<double,string> &c : cases )

  // The cell gives the energy of the gamma, for a reaction too, so that is what is read back
  const shared_ptr<PeakModel> model = make_model( make_source_peak( 7120.14, 3.0, "Fe(n,g) 7631.14 keV S.E." ) );
  BOOST_CHECK_EQUAL( cell_text( model, PeakModel::kPhotoPeakEnergy ), "S.E. 7631.14 keV" );
  BOOST_CHECK( enter_text( model, PeakModel::kPhotoPeakEnergy, "S.E. 7631.1 keV" ) );
  BOOST_CHECK_EQUAL( source_description( *model->peaks()->front() ), "Fe(n,g) S.E. 7120.14 keV" );

  // An escape peak can still be made a normal peak
  BOOST_CHECK( enter_text( model, PeakModel::kPhotoPeakEnergy, "7278.8 keV" ) );
  BOOST_CHECK_EQUAL( source_description( *model->peaks()->front() ), "Fe(n,g) 7278.84 keV" );
}//BOOST_AUTO_TEST_CASE( peakTableSameTextChangesNothing )


// 511 keV is not a gamma of the nuclide, and there is no decay for it, if several of the decays emit positrons
BOOST_AUTO_TEST_CASE( peakTableAnnihilationEnergy )
{
  set_data_dir();

  const tuple<string,double,string> cases[] = { {"Na22", 1274.54, "511 keV"}, {"Co56", 1238.29, "511"}, {"Na22", 1274.54, "511.00 keV"},
                                                {"Na22", 1274.54, "0.511 MeV"} };
  for( const tuple<string,double,string> &c : cases )
  {
    const string &nuc = get<0>(c);
    const string gamma = to_string( get<1>(c) ) + " keV";
    const shared_ptr<PeakModel> model = make_model( make_source_peak( get<1>(c), 1.0, nuc + " " + gamma ) );
    const string orig_src = source_description( *model->peaks()->front() );
    BOOST_CHECK( enter_text( model, PeakModel::kPhotoPeakEnergy, get<2>(c) ) );

    const shared_ptr<const PeakDef> peak = model->peaks()->front();
    BOOST_CHECK_EQUAL( source_description( *peak ), nuc + " annih. 511.00 keV" );
    BOOST_CHECK( !peak->useForShieldingSourceFit() );

    // And back again
    BOOST_CHECK( enter_text( model, PeakModel::kPhotoPeakEnergy, gamma ) );
    BOOST_CHECK_EQUAL( source_description( *model->peaks()->front() ), orig_src );
    BOOST_CHECK( model->peaks()->front()->useForShieldingSourceFit() );
  }//for( loop over cases )

  const shared_ptr<PeakModel> model = make_model( make_source_peak( 1274.54, 1.0, "Na22 1274.54 keV" ) );
  for( const string txt : { "1,2745 keV", "1274.5 foo", "nan" } )
    BOOST_CHECK_MESSAGE( !enter_text( model, PeakModel::kPhotoPeakEnergy, txt ), "'" << txt << "' was used" );
  BOOST_CHECK_EQUAL( source_description( *model->peaks()->front() ), "Na22 1274.54 keV" );
}//BOOST_AUTO_TEST_CASE( peakTableAnnihilationEnergy )


// Text that is only partly a number is refused, instead of using the part that is one
BOOST_AUTO_TEST_CASE( peakTableNumbers )
{
  set_data_dir();

  const auto values = []( const shared_ptr<PeakModel> &model ) -> vector<double> {
    const PeakDef &p = *model->peaks()->front();
    return { p.mean(), p.meanUncert(), p.fwhm(), p.sigmaUncert(), p.amplitude(), p.amplitudeUncert(), p.lowerX(), p.upperX() };
  };

  const pair<PeakModel::Columns,string> refused[] = {
    {PeakModel::kAmplitude, "12,34"}, {PeakModel::kAmplitude, "12345 \xC2\xB1 1,20"}, {PeakModel::kAmplitude, "12345 +- -5"},
    {PeakModel::kAmplitude, "nan"}, {PeakModel::kAmplitude, "inf"}, {PeakModel::kAmplitude, "12345 keV"}, {PeakModel::kAmplitude, ""},
    {PeakModel::kLowerX, "1,32"}, {PeakModel::kLowerX, "1.32 foo"}, {PeakModel::kUpperX, "1,3450"},
    {PeakModel::kMean, "1,33.5"}, {PeakModel::kMean, "1332.5 1"}, {PeakModel::kMean, "nan"},
    {PeakModel::kFwhm, "0"}, {PeakModel::kFwhm, "-3"}, {PeakModel::kFwhm, "nan"}, {PeakModel::kFwhm, "2,5"}, {PeakModel::kFwhm, "0.2%"}
  };
  for( const pair<PeakModel::Columns,string> &c : refused )
  {
    const shared_ptr<PeakModel> model = make_model( make_source_peak( 1332.5, 1.0, "" ) );
    const vector<double> before = values( model );
    BOOST_CHECK_MESSAGE( !enter_text( model, c.first, c.second ), "'" << c.second << "' was used for column " << int(c.first) );
    BOOST_CHECK_MESSAGE( values( model ) == before, "'" << c.second << "' changed the peak, in column " << int(c.first) );
  }

  const shared_ptr<PeakModel> model = make_model( make_source_peak( 1332.5, 1.0, "" ) );
  const auto peak = [&model]() -> const PeakDef & { return *model->peaks()->front(); };

  BOOST_CHECK( enter_text( model, PeakModel::kAmplitude, "12345 \xC2\xB1 1.2e2" ) );
  BOOST_CHECK_CLOSE( peak().amplitude(), 12345.0, 1.0E-6 );
  BOOST_CHECK_CLOSE( peak().amplitudeUncert(), 120.0, 1.0E-6 );
  BOOST_CHECK( enter_text( model, PeakModel::kFwhm, " 2.5 keV" ) );
  BOOST_CHECK_CLOSE( peak().fwhm(), 2.5, 1.0E-3 );

  const string mean_txts[] = { "1333.5 \xC2\xB1 0.4", "1.3335 +- 0.0004 MeV", "1.3335 mev +- 0.0004", "1333.5 KeV \xC2\xB1 0.4 keV",
                               "1333500 eV +- 400" };
  for( const string &txt : mean_txts )
  {
    BOOST_CHECK( enter_text( model, PeakModel::kMean, "1332.5 +- 0.1" ) );
    BOOST_CHECK_CLOSE( peak().mean(), 1332.5, 1.0E-6 );
    BOOST_CHECK_MESSAGE( enter_text( model, PeakModel::kMean, txt ), "'" << txt << "' was refused" );
    BOOST_CHECK_MESSAGE( fabs(peak().mean() - 1333.5) < 1.0E-6, "'" << txt << "' gave " << peak().mean() );
    BOOST_CHECK_MESSAGE( fabs(peak().meanUncert() - 0.4) < 1.0E-6, "'" << txt << "' gave +- " << peak().meanUncert() );
  }

  BOOST_CHECK( enter_text( model, PeakModel::kLowerX, "1.32 MeV" ) );
  BOOST_CHECK_CLOSE( peak().lowerX(), 1320.0, 1.0E-3 );

  // A comma may separate thousands
  BOOST_CHECK( enter_text( model, PeakModel::kLowerX, "1,321" ) );
  BOOST_CHECK_CLOSE( peak().lowerX(), 1321.0, 1.0E-3 );
  BOOST_CHECK( enter_text( model, PeakModel::kMean, "1,332.5 keV" ) );
  BOOST_CHECK_CLOSE( peak().mean(), 1332.5, 1.0E-6 );
  BOOST_CHECK( enter_text( model, PeakModel::kAmplitude, "23,456 +- 1,200" ) );
  BOOST_CHECK_CLOSE( peak().amplitude(), 23456.0, 1.0E-6 );
  BOOST_CHECK_CLOSE( peak().amplitudeUncert(), 1200.0, 1.0E-6 );
}//BOOST_AUTO_TEST_CASE( peakTableNumbers )


/** A session, with the flat spectrum displayed. */
struct SessionFixture
{
  unique_ptr<Wt::Test::WTestEnvironment> m_env;
  InterSpecApp *m_app = nullptr;
  unique_ptr<Wt::WApplication::UpdateLock> m_update_lock;
  InterSpec *m_interspec = nullptr;

  SessionFixture()
  {
    set_data_dir();
    m_env.reset( new Wt::Test::WTestEnvironment( "", "", Wt::EntryPointType::Application ) );
    m_env->setAppRoot( SpecUtils::lexically_normalize_path( SpecUtils::append_path( sm_static_data_dir, ".." ) ) );
    m_app = new InterSpecApp( *m_env );
    m_update_lock.reset( new Wt::WApplication::UpdateLock( m_app ) );
    m_interspec = m_app->viewer();
    BOOST_REQUIRE( m_interspec );
    UserPreferences::setPreferenceValue<bool>( "AutoSaveSpectraToDb", false, m_interspec );

    const shared_ptr<SpecUtils::Measurement> meas = make_shared<SpecUtils::Measurement>( *make_flat_spectrum() );
    meas->set_sample_number( 1 );
    const shared_ptr<SpecMeas> spec = make_shared<SpecMeas>();
    spec->add_measurement( meas, true );
    m_interspec->setSpectrum( spec, { 1 }, SpecUtils::SpectrumType::Foreground, {} );
  }//SessionFixture constructor

  ~SessionFixture()
  {
    m_update_lock.reset();
    m_env.reset();
  }

  /** The delegate the Peak Manager edits the mean with. */
  shared_ptr<Wt::WAbstractItemDelegate> mean_delegate()
  {
    BOOST_REQUIRE( m_interspec->peakModel() && m_interspec->peakInfoDisplay() );

    Wt::WAbstractItemView *table = nullptr;
    const std::function<void(Wt::WWidget *)> find_table = [&]( Wt::WWidget *w ){
      Wt::WAbstractItemView * const view = dynamic_cast<Wt::WAbstractItemView *>( w );
      if( view && (view->model() == m_interspec->peakModel()) )
        table = view;
      for( Wt::WWidget * const child : w->children() )
        find_table( child );
    };
    find_table( m_interspec->peakInfoDisplay() );
    BOOST_REQUIRE( table );
    const shared_ptr<Wt::WAbstractItemDelegate> delegate = table->itemDelegateForColumn( PeakModel::kMean );
    BOOST_REQUIRE( delegate );
    return delegate;
  }//mean_delegate()

  /** Lets the session run what other threads post to it, until `done` returns true; false if this takes too long. */
  bool run_posted( const std::function<bool()> &done )
  {
    for( size_t i = 0; i < 600; ++i )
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

  /** The spectrum chart. */
  D3SpectrumDisplayDiv *find_chart()
  {
    D3SpectrumDisplayDiv *chart = nullptr;
    const std::function<void(Wt::WWidget *)> find_in = [&]( Wt::WWidget * const w ){
      if( !chart )
        chart = dynamic_cast<D3SpectrumDisplayDiv *>( w );
      for( Wt::WWidget * const child : w->children() )
        find_in( child );
    };
    find_in( m_interspec );
    BOOST_REQUIRE( chart );
    return chart;
  }//find_chart()

  /** Displays a spectrum from 0 to 3000 keV, with `per_keV` counts per keV, and peaks of 5000 counts, with a sigma of 2 keV,
   at `means`.
   */
  void display_peaks( const vector<double> &means, const float per_keV, const SpecUtils::SpectrumType type )
  {
    const shared_ptr<SpecUtils::Measurement> meas = make_shared<SpecUtils::Measurement>( *make_flat_spectrum() );
    const shared_ptr<vector<float>> counts = make_shared<vector<float>>( meas->num_gamma_channels(), per_keV );
    for( const double mean : means )
    {
      for( size_t i = 0; i < counts->size(); ++i )
        (*counts)[i] += static_cast<float>( 5000.0/std::sqrt(2.0*3.14159265*4.0) * std::exp( -0.125*(i + 0.5 - mean)*(i + 0.5 - mean) ) );
    }
    meas->set_gamma_counts( counts, 300.0f, 300.0f );
    meas->set_sample_number( 1 );
    const shared_ptr<SpecMeas> spec = make_shared<SpecMeas>();
    spec->add_measurement( meas, true );
    m_interspec->setSpectrum( spec, { 1 }, type, {} );
  }//display_peaks(...)

  /** Displays a spectrum, from 0 to 3000 keV, with peaks of 5000 counts at 6, 1000, and 2992 keV.  Its energies are given by
   its channel edges, so can not be used past the ends of the spectrum; where a peak from elsewhere may be.
   */
  shared_ptr<const SpecUtils::Measurement> display_channel_edge_spectrum()
  {
    const shared_ptr<const SpecUtils::Measurement> flat = make_flat_spectrum();
    const shared_ptr<vector<float>> counts = make_shared<vector<float>>( *flat->gamma_counts() );
    for( const double mean : { 6.0, 1000.0, 2992.0 } )
    {
      for( size_t i = 0; i < counts->size(); ++i )
        (*counts)[i] += static_cast<float>( 5000.0/std::sqrt(2.0*3.14159265*4.0) * std::exp( -0.125*(i + 0.5 - mean)*(i + 0.5 - mean) ) );
    }
    const shared_ptr<SpecUtils::EnergyCalibration> cal = make_shared<SpecUtils::EnergyCalibration>();
    cal->set_lower_channel_energy( 3000, *flat->channel_energies() );
    const shared_ptr<SpecUtils::Measurement> meas = make_shared<SpecUtils::Measurement>( *flat );
    meas->set_gamma_counts( counts, 300.0f, 300.0f );
    meas->set_energy_calibration( cal );
    meas->set_sample_number( 1 );
    const shared_ptr<SpecMeas> spec = make_shared<SpecMeas>();
    spec->add_measurement( meas, true );
    m_interspec->setSpectrum( spec, { 1 }, SpecUtils::SpectrumType::Foreground, {} );

    const shared_ptr<const SpecUtils::Measurement> data = m_interspec->displayedHistogram( SpecUtils::SpectrumType::Foreground );
    BOOST_REQUIRE( data && (data->energy_calibration()->type() == SpecUtils::EnergyCalType::LowerChannelEdge) );
    return data;
  }//display_channel_edge_spectrum()

  /** Waits for the dialog that asks which of the fit peaks to keep, and accepts all of them. */
  void accept_fit_peaks()
  {
    AuxWindow *window = nullptr;
    BOOST_REQUIRE( run_posted( [&]() -> bool {
      for( Wt::WWidget * const child : m_app->domRoot()->children() )
      {
        AuxWindow * const w = dynamic_cast<AuxWindow *>( child );
        if( w && !w->isHidden() )
          window = w;
      }
      return window;
    } ) );
    window->accept();
  }//accept_fit_peaks()

  /** Accepts the fit peaks, and checks they are the three peaks of #display_channel_edge_spectrum. */
  void check_fit_peaks()
  {
    accept_fit_peaks();
    const deque<shared_ptr<const PeakDef>> &peaks = *m_interspec->peakModel()->peaks();
    BOOST_REQUIRE_EQUAL( peaks.size(), size_t(3) );
    BOOST_CHECK_SMALL( peaks[0]->mean() - 6.0, 0.5 );
    BOOST_CHECK_SMALL( peaks[1]->mean() - 1000.0, 0.5 );
    BOOST_CHECK_SMALL( peaks[2]->mean() - 2992.0, 0.5 );
    BOOST_CHECK_CLOSE( peaks[2]->amplitude(), 5000.0, 5.0 );
  }//check_fit_peaks()

  /** Checks the user is told that peaks could not be fit, when `fcn` fits them to a spectrum with only two channels. */
  void check_error_is_shown( const std::function<void(shared_ptr<const SpecUtils::Measurement>)> &fcn )
  {
    const shared_ptr<SpecUtils::EnergyCalibration> cal = make_shared<SpecUtils::EnergyCalibration>();
    cal->set_lower_channel_energy( 2, vector<float>{ 0.0f, 1500.0f, 3000.0f } );
    const shared_ptr<SpecUtils::Measurement> meas = make_shared<SpecUtils::Measurement>();
    meas->set_gamma_counts( make_shared<vector<float>>( 2, 10.0f ), 300.0f, 300.0f );
    meas->set_energy_calibration( cal );

    bool was_told = false;
    Wt::Signals::connection conn = m_interspec->messageLogged().connect( [&was_told]( const Wt::WString &msg, int ){
      was_told |= (msg.toUTF8().find( "The peaks could not be fit" ) != string::npos);
    } );
    BOOST_CHECK_NO_THROW( fcn( meas ) );
    BOOST_CHECK( run_posted( [&was_told](){ return was_told; } ) );
    conn.disconnect();
  }//check_error_is_shown(...)
};//struct SessionFixture


// The Peak Manager moves the ROI with the mean, so it reads the text itself, before the model gets it
BOOST_FIXTURE_TEST_CASE( peakManagerMean, SessionFixture )
{
  const shared_ptr<Wt::WAbstractItemDelegate> delegate = mean_delegate();
  const shared_ptr<PeakModel> model = m_interspec->peakModel();

  const pair<string,double> cases[] = { {"1333.5", 1333.5}, {"1.3335 MeV", 1333.5}, {"1333.5 KeV", 1333.5}, {"1333.5 +- 0.2", 1333.5},
    {"1.3335 \xC2\xB1 0.0004 MeV", 1333.5}, {"1.3335 +- 0.0004 MeV", 1333.5}, {"1.3335 MeV +- 0.0004", 1333.5}, {"1333500 +- 400 eV", 1333.5},
    {"1333.5 +- ", 1333.5}, {"1844.5 keV - 511 keV", 1333.5}, {"1844.5 keV - 511 keV \xC2\xB1 0.2", 1333.5},
    {"1,333.5", 1333.5}, {"1,333.5 keV", 1333.5}, {"1,33.5", 1332.5}, {"1333.5 1", 1332.5}, {"nan", 1332.5}, {"foo", 1332.5}, {"1.3335 +- 0,0004 MeV", 1332.5}, {"1333.5 keV +- foo", 1332.5}
  };
  for( const pair<string,double> &c : cases )
  {
    model->setPeaks( vector<shared_ptr<const PeakDef>>{ make_source_peak( 1332.5, 1.0, "" ) } );
    BOOST_REQUIRE_EQUAL( model->rowCount(), 1 );
    delegate->setModelData( Wt::cpp17::any( Wt::WString::fromUTF8(c.first) ), model.get(), model->index( 0, PeakModel::kMean ) );
    const PeakDef &peak = *model->peaks()->front();
    BOOST_CHECK_MESSAGE( fabs( peak.mean() - c.second ) < 0.001, "'" << c.first << "' gave " << peak.mean() );
    BOOST_CHECK_MESSAGE( fabs( peak.lowerX() - (c.second - 4.0) ) < 0.001, "'" << c.first << "' gave a ROI from " << peak.lowerX() );
  }
}//BOOST_FIXTURE_TEST_CASE( peakManagerMean, SessionFixture )


// All the digits, and the uncertainty, that are entered for the mean are used; and nothing is changed if the text was not
BOOST_FIXTURE_TEST_CASE( peakManagerMeanDigits, SessionFixture )
{
  const shared_ptr<Wt::WAbstractItemDelegate> delegate = mean_delegate();
  const shared_ptr<PeakModel> model = m_interspec->peakModel();
  const double mean = 1332.4921, uncert = 0.0123;

  const auto edit_first_peak = [&]( const string &txt ){
    delegate->setModelData( Wt::cpp17::any( Wt::WString::fromUTF8(txt) ), model.get(), model->index( 0, PeakModel::kMean ) );
  };

  // {text, mean, uncertainty}
  const tuple<string,double,double> cases[] = {
    { "1332.492 \xC2\xB1 0.012", mean, uncert },
    { "1332.492 \xC2\xB1 0.5", mean, 0.5 },
    { "1332.492", mean, uncert },
    { "2614.533", 2614.533, uncert },
    { "2614.533 \xC2\xB1 0.012", 2614.533, uncert },
    { "1.3345678 +- 0.0002 MeV", 1334.5678, 0.2 },
    { "1844.5331 keV - 511 keV \xC2\xB1 0.2", 1333.5331, 0.2 },
    { "1844.5331 keV - 511 keV \xC2\xB1 0.0002 MeV", 1333.5331, 0.2 },
    { "1844.5331 keV - 511 keV", 1333.5331, uncert }
  };
  for( const tuple<string,double,double> &c : cases )
  {
    const shared_ptr<PeakDef> peak = make_shared<PeakDef>( *make_source_peak( mean, 1.0, "" ) );
    peak->setMeanUncert( uncert );
    model->setPeaks( vector<shared_ptr<const PeakDef>>{ peak } );
    BOOST_REQUIRE_EQUAL( Wt::asString( model->data( model->index( 0, PeakModel::kMean ), Wt::ItemDataRole::Edit ) ).toUTF8(),
                         "1332.492 \xC2\xB1 0.012" );

    edit_first_peak( get<0>(c) );
    const PeakDef &result = *model->peaks()->front();
    BOOST_CHECK_MESSAGE( fabs( result.mean() - get<1>(c) ) < 1.0E-7, "'" << get<0>(c) << "' gave " << result.mean() );
    BOOST_CHECK_MESSAGE( fabs( result.meanUncert() - get<2>(c) ) < 1.0E-7, "'" << get<0>(c) << "' gave +- " << result.meanUncert() );
    BOOST_CHECK_MESSAGE( fabs( result.lowerX() - (get<1>(c) - 4.0) ) < 1.0E-7, "'" << get<0>(c) << "' gave a ROI from " << result.lowerX() );
  }

  // Moving a peak past another one changes its row; only its own ROI is to move with it
  model->setPeaks( vector<shared_ptr<const PeakDef>>{ make_source_peak( 1332.5, 1.0, "" ), make_source_peak( 1400.0, 1.0, "" ) } );
  edit_first_peak( "1500" );
  const deque<shared_ptr<const PeakDef>> peaks = *model->peaks();
  BOOST_REQUIRE_EQUAL( peaks.size(), size_t(2) );
  for( const shared_ptr<const PeakDef> &p : peaks )
    BOOST_CHECK_MESSAGE( fabs( p->mean() - p->lowerX() - 4.0 ) < 0.001, "Peak at " << p->mean() << " has a ROI from " << p->lowerX() );
}//BOOST_FIXTURE_TEST_CASE( peakManagerMeanDigits, SessionFixture )


// Peaks of a CSV are fit again in another thread, where an exception would end the program
BOOST_FIXTURE_TEST_CASE( importPeakWithMeanOutsideRoi, SessionFixture )
{
  const shared_ptr<const SpecUtils::Measurement> data = m_interspec->displayedHistogram( SpecUtils::SpectrumType::Foreground );
  stringstream csv( "Centroid,Net_Area,FWHM,ROI_Lower_Energy,ROI_Upper_Energy\n671,1000,2,650,670\n1000,1000,2,1100,1120\n" );
  const vector<PeakDef> peaks = PeakModel::csv_to_candidate_fit_peaks( data, csv );
  BOOST_REQUIRE_EQUAL( peaks.size(), size_t(2) );
  BOOST_CHECK_NO_THROW( PeakSearchGuiUtils::fit_template_peaks( data, peaks, {}, PeakSearchGuiUtils::PeakTemplateFitSrc::CsvFile,
                                                                make_shared<PeakFitDetPrefs>(), m_app->sessionId() ) );
  accept_fit_peaks();  //there is no dialog if there was an error
}//BOOST_FIXTURE_TEST_CASE( importPeakWithMeanOutsideRoi, SessionFixture )


// These are run in a background thread, where an exception would end the program
BOOST_FIXTURE_TEST_CASE( gadrasPeaksPastEndsOfSpectrum, SessionFixture )
{
  const shared_ptr<const SpecUtils::Measurement> data = display_channel_edge_spectrum();

  // The rows at 3500 and -20 keV are outside of the spectrum, and the one at 1500 keV has a negative width
  stringstream csv( "Energy(keV),sigma,Rate(cps),sigma,FWHM(keV),sigma,Leakage(1/s),Centroid,FileName\n"
                    "6,0.1,16.67,0.1,4.71,0.1,0,6,c.pcf\n1000,0.1,16.67,0.1,4.71,0.1,0,1000,c.pcf\n"
                    "2992,0.1,16.67,0.1,4.71,0.1,0,2992,c.pcf\n3500,0.1,16.67,0.1,4.71,0.1,0,3500,c.pcf\n"
                    "-20,0.1,16.67,0.1,4.71,0.1,0,-20,c.pcf\n1500,0.1,16.67,0.1,-4.71,0.1,0,1500,c.pcf\n" );
  const vector<PeakDef> peaks = PeakModel::gadras_peak_csv_to_peaks( data, csv );
  BOOST_CHECK_EQUAL( peaks.size(), size_t(3) );

  const auto fit = [&]( const shared_ptr<const SpecUtils::Measurement> &meas ){
    PeakSearchGuiUtils::prepare_and_add_gadras_peaks( meas, peaks, {}, make_shared<PeakFitDetPrefs>(), nullptr, m_app->sessionId() );
  };
  BOOST_REQUIRE_NO_THROW( fit( data ) );
  check_fit_peaks();
  check_error_is_shown( fit );
}//BOOST_FIXTURE_TEST_CASE( gadrasPeaksPastEndsOfSpectrum, SessionFixture )


BOOST_FIXTURE_TEST_CASE( templatePeaksPastEndsOfSpectrum, SessionFixture )
{
  const shared_ptr<const SpecUtils::Measurement> data = display_channel_edge_spectrum();

  // {mean, ROI lower, ROI upper}
  vector<PeakDef> peaks;
  for( const std::array<double,3> &p : vector<std::array<double,3>>{ {6.0,-10.0,20.0}, {1000.0,985.0,1015.0}, {2992.0,2975.0,3010.0},
                                                          {3005.0,2985.0,3020.0}, {3500.0,3480.0,3520.0} } )
  {
    PeakDef peak( p[0], 2.0, 5000.0 );
    peak.continuum()->setType( PeakContinuum::Linear );
    peak.continuum()->setRange( p[1], p[2] );
    peaks.push_back( peak );
  }

  const auto fit = [&]( const shared_ptr<const SpecUtils::Measurement> &meas ){
    PeakSearchGuiUtils::fit_template_peaks( meas, peaks, {}, PeakSearchGuiUtils::PeakTemplateFitSrc::CsvFile,
                                            make_shared<PeakFitDetPrefs>(), m_app->sessionId() );
  };
  BOOST_REQUIRE_NO_THROW( fit( data ) );
  check_fit_peaks();
  BOOST_CHECK_CLOSE( m_interspec->peakModel()->peaks()->back()->upperX(), 3000.0, 1.0E-4 );
  check_error_is_shown( fit );
}//BOOST_FIXTURE_TEST_CASE( templatePeaksPastEndsOfSpectrum, SessionFixture )


// The area of a region ("data defined") peak is what is above its continuum, also after its CSV is imported, or it is taken
//  over from the previous spectrum
BOOST_FIXTURE_TEST_CASE( templateRegionPeakArea, SessionFixture )
{
  // 5000 counts in the peak at 1000 keV, on 10 counts per keV
  const shared_ptr<const SpecUtils::Measurement> data = display_channel_edge_spectrum();
  const shared_ptr<PeakDef> region = make_shared<PeakDef>( 1000.0, 2.0, 5000.0 );
  region->m_type = PeakDef::DataDefined;
  region->continuum()->setType( PeakContinuum::Linear );
  region->continuum()->setRange( 985.0, 1015.0 );
  region->continuum()->setParameters( 1000.0, vector<double>{ 10.0, 0.0 }, vector<double>{} );

  stringstream csv;
  PeakModel::write_peak_csv( csv, "a.n42", PeakModel::PeakCsvType::Full, { region }, data );
  const vector<PeakDef> from_csv = PeakModel::csv_to_candidate_fit_peaks( data, csv );
  BOOST_REQUIRE_EQUAL( from_csv.size(), size_t(1) );
  BOOST_REQUIRE( from_csv[0].type() == PeakDef::DataDefined );
  BOOST_CHECK_CLOSE( from_csv[0].peakArea(), 5000.0, 1.0 );

  typedef PeakSearchGuiUtils::PeakTemplateFitSrc FitSrc;
  for( const FitSrc src : { FitSrc::CsvFile, FitSrc::PreviousSpectrum } )
  {
    m_interspec->peakModel()->setPeaks( vector<shared_ptr<const PeakDef>>{} );
    const vector<PeakDef> input = (src == FitSrc::CsvFile) ? from_csv : vector<PeakDef>( 1, *region );
    PeakSearchGuiUtils::fit_template_peaks( data, input, {}, src, make_shared<PeakFitDetPrefs>(), m_app->sessionId() );
    accept_fit_peaks();
    const deque<shared_ptr<const PeakDef>> &peaks = *m_interspec->peakModel()->peaks();
    BOOST_REQUIRE_EQUAL( peaks.size(), size_t(1) );
    BOOST_CHECK( peaks[0]->type() == PeakDef::DataDefined );
    BOOST_CHECK_CLOSE( peaks[0]->peakArea(), 5000.0, 1.0 );
  }
}//BOOST_FIXTURE_TEST_CASE( templateRegionPeakArea, SessionFixture )


// The area that is used for a region peak also changes when its region, or type of continuum, is changed in the table
BOOST_AUTO_TEST_CASE( regionPeakAreaAfterEdit )
{
  set_data_dir();

  // 10 counts per keV, and 100 more from 990 to 1010 keV
  const shared_ptr<SpecUtils::Measurement> data = make_shared<SpecUtils::Measurement>( *make_flat_spectrum() );
  const shared_ptr<vector<float>> counts = make_shared<vector<float>>( *data->gamma_counts() );
  for( size_t i = 990; i < 1010; ++i )
    (*counts)[i] += 100.0f;
  data->set_gamma_counts( counts, 300.0f, 300.0f );

  const string no_offset = Wt::WString::tr( PeakContinuum::offset_type_label_tr(PeakContinuum::NoOffset) ).toUTF8();
  for( const tuple<PeakModel::Columns,string,double> &c : vector<tuple<PeakModel::Columns,string,double>>{
                       {PeakModel::kLowerX, "1000", 1000.0}, {PeakModel::kUpperX, "1000", 1000.0}, {PeakModel::kContinuumType, no_offset, 2300.0} } )
  {
    const shared_ptr<PeakDef> region = make_shared<PeakDef>( 1000.0, 2.0, 2000.0 );
    region->m_type = PeakDef::DataDefined;
    region->continuum()->setType( PeakContinuum::Linear );
    region->continuum()->setRange( 985.0, 1015.0 );
    region->continuum()->setParameters( 1000.0, vector<double>{ 10.0, 0.0 }, vector<double>{} );

    const shared_ptr<PeakModel> model = PeakModel::create();
    model->setNoSpecMeasBacking();
    model->setForeground( data );
    model->setPeaks( vector<shared_ptr<const PeakDef>>{ region } );
    BOOST_CHECK( enter_text( model, get<0>(c), get<1>(c) ) );
    BOOST_CHECK_MESSAGE( fabs( model->peaks()->front()->peakArea() - get<2>(c) ) < 1.0, "After entering '" << get<1>(c) << "' the area is "
                         << model->peaks()->front()->peakArea() << ", and not " << get<2>(c) );
  }//for( loop over changes )
}//BOOST_AUTO_TEST_CASE( regionPeakAreaAfterEdit )


// Changing the type of continuum of a region peak changes it for all peaks that share the region, which stays a single one
BOOST_FIXTURE_TEST_CASE( sharedRegionPeakContinuumType, SessionFixture )
{
  // 5000 counts in the peak at 1000 keV, on 10 counts per keV; and the Gaussian peak at 1015 keV has none
  const shared_ptr<const SpecUtils::Measurement> data = display_channel_edge_spectrum();
  const shared_ptr<PeakModel> model = m_interspec->peakModel();

  const auto set_peaks = [&](){
    const shared_ptr<PeakDef> region = make_shared<PeakDef>( 1000.0, 2.0, 1.0 );
    region->m_type = PeakDef::DataDefined;
    region->continuum()->setType( PeakContinuum::Linear );
    region->continuum()->setRange( 985.0, 1030.0 );
    region->continuum()->setParameters( 1000.0, vector<double>{ 10.0, 0.0 }, vector<double>{} );
    const shared_ptr<PeakDef> gaus = make_shared<PeakDef>( 1015.0, 2.0, 100.0 );
    gaus->setContinuum( region->continuum() );
    model->setPeaks( vector<shared_ptr<const PeakDef>>{ region, gaus } );
  };

  const auto check_peaks = [&]( const PeakContinuum::OffsetType type, const double area ){
    BOOST_REQUIRE_EQUAL( model->npeaks(), size_t(2) );
    const shared_ptr<const PeakDef> region = model->peakPtr( 0 ), gaus = model->peakPtr( 1 );
    BOOST_CHECK( region->type() == PeakDef::DataDefined );
    BOOST_CHECK( gaus->type() == PeakDef::GaussianDefined );
    BOOST_CHECK( region->continuum() == gaus->continuum() );
    BOOST_CHECK_EQUAL( static_cast<int>(region->continuum()->type()), static_cast<int>(type) );
    BOOST_CHECK_EQUAL( static_cast<int>(gaus->continuum()->type()), static_cast<int>(type) );
    BOOST_CHECK_CLOSE( region->peakArea(), area, 1.0 );
    BOOST_CHECK_CLOSE( gaus->peakArea(), 100.0, 1.0E-6 );  //it is not fit again
  };

  for( const PeakContinuum::OffsetType type : { PeakContinuum::Quadratic, PeakContinuum::NoOffset, PeakContinuum::External } )
  {
    BOOST_TEST_CONTEXT( "Continuum type " << PeakContinuum::offset_type_name(type) )
    {
      const double area = (type == PeakContinuum::NoOffset) ? 5450.0 : 5000.0;

      set_peaks();
      const deque<shared_ptr<const PeakDef>> orig = *model->peaks();
      PeakSearchGuiUtils::change_continuum_type_from_right_click( m_interspec, 1000.0, type );
      check_peaks( type, area );
      BOOST_CHECK_EQUAL( static_cast<int>(orig[0]->continuum()->type()), static_cast<int>(PeakContinuum::Linear) );  //undo needs this

      // The same in the Peak Manager, from the row of either peak
      for( const int row : { 0, 1 } )
      {
        set_peaks();
        const string label = Wt::WString::tr( PeakContinuum::offset_type_label_tr(type) ).toUTF8();
        BOOST_CHECK( model->setData( model->index( row, PeakModel::kContinuumType ), Wt::WString::fromUTF8(label), Wt::ItemDataRole::Edit ) );
        check_peaks( type, area );
      }
    }//BOOST_TEST_CONTEXT
  }//for( loop over types )
}//BOOST_FIXTURE_TEST_CASE( sharedRegionPeakContinuumType, SessionFixture )


// The same, from a Gaussian peak that shares its region with a region peak
BOOST_FIXTURE_TEST_CASE( gaussianPeakSharingRegionPeakContinuumType, SessionFixture )
{
  // The Gaussian peak has 5000 counts, on 10 counts per keV; the region peak has the same region, so also the same counts
  display_peaks( { 1000.0 }, 10.0f, SpecUtils::SpectrumType::Foreground );
  const shared_ptr<PeakModel> model = m_interspec->peakModel();

  for( const PeakContinuum::OffsetType type : { PeakContinuum::Quadratic, PeakContinuum::Constant, PeakContinuum::FlatStep,
                                                PeakContinuum::NoOffset, PeakContinuum::External } )
  {
    for( const bool right_click : { true, false } )
    {
      BOOST_TEST_CONTEXT( "Continuum type " << PeakContinuum::offset_type_name(type) << (right_click ? ", right-click" : ", Peak Manager") )
      {
        const shared_ptr<PeakDef> gaus = make_shared<PeakDef>( 1000.0, 2.0, 5000.0 );
        gaus->continuum()->setType( PeakContinuum::Linear );
        gaus->continuum()->setRange( 985.0, 1030.0 );
        gaus->continuum()->setParameters( 1000.0, vector<double>{ 10.0, 0.0 }, vector<double>{} );
        const shared_ptr<PeakDef> region = make_shared<PeakDef>( 1015.0, 2.0, 1.0 );
        region->m_type = PeakDef::DataDefined;
        region->setContinuum( gaus->continuum() );
        model->setPeaks( vector<shared_ptr<const PeakDef>>{ gaus, region } );

        if( right_click )
        {
          PeakSearchGuiUtils::change_continuum_type_from_right_click( m_interspec, 1000.0, type );
        }else
        {
          const string label = Wt::WString::tr( PeakContinuum::offset_type_label_tr(type) ).toUTF8();
          BOOST_CHECK( model->setData( model->index( 0, PeakModel::kContinuumType ), Wt::WString::fromUTF8(label), Wt::ItemDataRole::Edit ) );
        }

        BOOST_REQUIRE_EQUAL( model->npeaks(), size_t(2) );
        const shared_ptr<const PeakDef> new_gaus = model->peakPtr( 0 ), new_region = model->peakPtr( 1 );
        BOOST_CHECK( new_gaus->type() == PeakDef::GaussianDefined );
        BOOST_CHECK( new_region->type() == PeakDef::DataDefined );
        BOOST_CHECK( new_gaus->continuum() == new_region->continuum() );
        BOOST_CHECK_EQUAL( static_cast<int>(new_gaus->continuum()->type()), static_cast<int>(type) );
        BOOST_CHECK_CLOSE( new_gaus->peakArea(), 5000.0, 10.0 );
        BOOST_CHECK_CLOSE( new_region->peakArea(), (type == PeakContinuum::NoOffset) ? 5450.0 : 5000.0, 2.0 );
        BOOST_CHECK_EQUAL( static_cast<int>(gaus->continuum()->type()), static_cast<int>(PeakContinuum::Linear) );  //undo needs this
      }//BOOST_TEST_CONTEXT
    }//for( const bool right_click : { true, false } )
  }//for( loop over types )

  // The skew type can not be changed, as for a region peak; the user is told why
  string message;
  Wt::Signals::connection conn = m_interspec->messageLogged().connect( [&message]( const Wt::WString &msg, int ){
    message += msg.toUTF8();
  } );
  const shared_ptr<const PeakDef> before = model->peakPtr( 0 );
  PeakSearchGuiUtils::change_skew_type_from_right_click( m_interspec, 1000.0, PeakDef::Bortel );
  conn.disconnect();
  BOOST_CHECK_MESSAGE( message.find( "is not Gaussian defined" ) != string::npos, "The message was '" << message << "'" );
  BOOST_CHECK( model->peakPtr( 0 ) == before );
}//BOOST_FIXTURE_TEST_CASE( gaussianPeakSharingRegionPeakContinuumType, SessionFixture )


// Fitting a Gaussian peak that shares its region with a region peak again leaves one region: the region peak gets the continuum
//  of the fit, and its area for it
BOOST_FIXTURE_TEST_CASE( refitPeakSharingRegionPeak, SessionFixture )
{
  // The Gaussian peak at 1000 keV has 5000 counts, on 10 counts per keV; the continuum starts at 14 counts per keV
  display_peaks( { 1000.0, 1017.0 }, 10.0f, SpecUtils::SpectrumType::Foreground );
  const shared_ptr<DetectorPeakResponse> drf = make_shared<DetectorPeakResponse>();
  drf->setFwhmCoefficients( { 4.71f*4.71f }, DetectorPeakResponse::kSqrtPolynomial );
  m_interspec->measurment( SpecUtils::SpectrumType::Foreground )->setDetector( drf );
  const shared_ptr<PeakModel> model = m_interspec->peakModel();

  typedef PeakSearchGuiUtils::RefitPeakType RefitType;
  for( const RefitType type : { RefitType::Standard, RefitType::Delicate, RefitType::RoiAgressive, RefitType::WithDrfFwhm } )
  {
    for( const size_t num_gaus : { size_t(1), size_t(2) } )
    {
      BOOST_TEST_CONTEXT( "Type of refit " << static_cast<int>(type) << ", with " << num_gaus << " Gaussian peaks" )
      {
        const shared_ptr<PeakDef> gaus = make_shared<PeakDef>( 1000.5, 2.2, 4500.0 );
        gaus->continuum()->setType( PeakContinuum::Linear );
        gaus->continuum()->setRange( 985.0, (num_gaus == 1) ? 1009.0 : 1030.0 );
        gaus->continuum()->setParameters( 1000.0, vector<double>{ 14.0, 0.0 }, vector<double>{} );
        const shared_ptr<PeakDef> region = make_shared<PeakDef>( 1007.0, 2.0, 1.0 );
        region->m_type = PeakDef::DataDefined;
        region->setContinuum( gaus->continuum() );
        vector<shared_ptr<const PeakDef>> peaks{ gaus, region };
        if( num_gaus == 2 )
        {
          const shared_ptr<PeakDef> other = make_shared<PeakDef>( *gaus );
          other->setMean( 1016.5 );
          peaks.push_back( other );
        }
        model->setPeaks( peaks );

        PeakSearchGuiUtils::refit_peaks_from_right_click( m_interspec, 1000.0, type );

        BOOST_REQUIRE_EQUAL( model->npeaks(), peaks.size() );
        double region_area = 0.0;
        for( const shared_ptr<const PeakDef> &p : *model->peaks() )
        {
          BOOST_CHECK( p->continuum() == model->peakPtr( 0 )->continuum() );
          BOOST_CHECK_CLOSE( p->continuum()->offset_integral( 990.0, 1000.0, nullptr, nullptr, 0 ), 100.0, 10.0 );
          BOOST_CHECK_CLOSE( p->lowerX(), 985.0, 1.0E-6 );
          if( p->gausPeak() )
            BOOST_CHECK_CLOSE( p->peakArea(), 5000.0, 2.0 );
          else
            region_area += p->peakArea();
        }
        BOOST_CHECK_CLOSE( region_area, 5000.0*num_gaus, 2.0 );
        BOOST_CHECK_CLOSE( gaus->continuum()->parameters().at(0), 14.0, 1.0E-6 );  //undo needs this
      }//BOOST_TEST_CONTEXT
    }//for( const size_t num_gaus : { 1, 2 } )
  }//for( loop over types of refit )
}//BOOST_FIXTURE_TEST_CASE( refitPeakSharingRegionPeak, SessionFixture )


// "Use DRF FWHM" gives all peaks of the region the width of the detector, which then is not fit, also if there is more than one
BOOST_FIXTURE_TEST_CASE( useDrfFwhmInSharedRoi, SessionFixture )
{
  // The peaks of the spectrum have a FWHM of 4.71 keV
  for( const double drf_fwhm : { 4.0, 5.5, 10.0 } )
  {
    for( const size_t num_peaks : { size_t(1), size_t(2), size_t(3) } )
    {
      BOOST_TEST_CONTEXT( "Detector FWHM " << drf_fwhm << " keV, with " << num_peaks << " peaks" )
      {
        const double means[] = { 1000.0, 1016.0, 1034.0 };
        display_peaks( { means[0], means[1], means[2], 1500.0 }, 10.0f, SpecUtils::SpectrumType::Foreground );
        const shared_ptr<DetectorPeakResponse> drf = make_shared<DetectorPeakResponse>();
        drf->setFwhmCoefficients( { static_cast<float>( drf_fwhm*drf_fwhm ) }, DetectorPeakResponse::kSqrtPolynomial );
        m_interspec->measurment( SpecUtils::SpectrumType::Foreground )->setDetector( drf );
        const shared_ptr<PeakModel> model = m_interspec->peakModel();

        const shared_ptr<PeakContinuum> continuum = make_shared<PeakContinuum>();
        continuum->setType( PeakContinuum::Linear );
        continuum->setRange( means[0] - 14.0, means[num_peaks-1] + ((num_peaks == 3) ? 14.0 : 8.0) );
        continuum->setParameters( 1000.0, vector<double>{ 10.0, 0.0 }, vector<double>{} );
        vector<shared_ptr<const PeakDef>> peaks;
        for( size_t i = 0; i < num_peaks; ++i )
        {
          const shared_ptr<PeakDef> peak = make_shared<PeakDef>( means[i], 2.0, 5000.0 );
          peak->setContinuum( continuum );
          peaks.push_back( peak );
        }
        const shared_ptr<PeakDef> other_roi = make_shared<PeakDef>( 1500.0, 2.0, 5000.0 );
        other_roi->continuum()->setType( PeakContinuum::Linear );
        other_roi->continuum()->setRange( 1485.0, 1515.0 );
        other_roi->continuum()->setParameters( 1500.0, vector<double>{ 10.0, 0.0 }, vector<double>{} );
        peaks.push_back( other_roi );
        model->setPeaks( peaks );

        PeakSearchGuiUtils::refit_peaks_from_right_click( m_interspec, means[0], PeakSearchGuiUtils::RefitPeakType::WithDrfFwhm );

        const deque<shared_ptr<const PeakDef>> result = *model->peaks();
        BOOST_REQUIRE_EQUAL( result.size(), num_peaks + 1 );
        for( size_t i = 0; i < num_peaks; ++i )
        {
          BOOST_TEST_MESSAGE( "Detector " << drf_fwhm << " keV, " << num_peaks << " peaks: at " << result[i]->mean() << " keV, FWHM "
                              << result[i]->fwhm() << ", area " << result[i]->peakArea() );
          BOOST_CHECK_CLOSE( result[i]->fwhm(), drf_fwhm, 0.01 );
          BOOST_CHECK( !result[i]->fitFor( PeakDef::CoefficientType::Sigma ) );
          BOOST_CHECK( result[i]->continuum() == result[0]->continuum() );
          BOOST_CHECK_SMALL( result[i]->mean() - means[i], 1.5 );
          if( drf_fwhm < 6.0 )
            BOOST_CHECK_CLOSE( result[i]->peakArea(), 5000.0, 25.0 );
        }

        // Peaks of other regions stay as they are
        BOOST_CHECK_CLOSE( result.back()->fwhm(), other_roi->fwhm(), 1.0E-6 );
        BOOST_CHECK( result.back()->fitFor( PeakDef::CoefficientType::Sigma ) );
        // And undo needs the original peaks
        BOOST_CHECK_CLOSE( peaks[0]->fwhm(), 2.0*2.35482, 1.0E-6 );
        BOOST_CHECK_CLOSE( continuum->parameters().at(0), 10.0, 1.0E-6 );
      }//BOOST_TEST_CONTEXT
    }//for( loop over number of peaks )
  }//for( loop over FWHM of the detector )
}//BOOST_FIXTURE_TEST_CASE( useDrfFwhmInSharedRoi, SessionFixture )


// "Fix to ... keV" sets the peak that was clicked to the energy of its line, also if other peaks share its region
BOOST_FIXTURE_TEST_CASE( fixMeanInSharedRoi, SessionFixture )
{
  const double line = 1115.54;  //of Zn65

  for( const double start : { 1115.0, 1116.2 } )
  {
    for( const size_t num_peaks : { size_t(1), size_t(2) } )
    {
      BOOST_TEST_CONTEXT( "Peak at " << start << " keV, with " << num_peaks << " peaks" )
      {
        // The peak of the spectrum is not quite at the energy of the line, so the mean would be fit to there
        const double other_mean = 1131.0;
        display_peaks( { start, other_mean }, 10.0f, SpecUtils::SpectrumType::Foreground );
        const shared_ptr<PeakModel> model = m_interspec->peakModel();

        const shared_ptr<PeakDef> peak = make_shared<PeakDef>( *make_source_peak( start, 2.0, "Zn65 1115.54 keV" ) );
        peak->setAmplitude( 5000.0 );
        peak->continuum()->setRange( 1101.0, (num_peaks == 1) ? 1124.0 : 1145.0 );
        peak->continuum()->setParameters( 1115.0, vector<double>{ 10.0, 0.0 }, vector<double>{} );
        BOOST_REQUIRE_CLOSE( peak->gammaParticleEnergy(), line, 0.001 );
        vector<shared_ptr<const PeakDef>> peaks{ peak };
        if( num_peaks == 2 )
        {
          const shared_ptr<PeakDef> other = make_shared<PeakDef>( other_mean, 2.0, 5000.0 );
          other->setContinuum( peak->continuum() );
          peaks.push_back( other );
        }
        model->setPeaks( peaks );

        PeakSearchGuiUtils::refit_peak_with_photopeak_mean( m_interspec, start, "" );

        const deque<shared_ptr<const PeakDef>> result = *model->peaks();
        BOOST_REQUIRE_EQUAL( result.size(), num_peaks );
        for( const shared_ptr<const PeakDef> &p : result )
          BOOST_TEST_MESSAGE( "From " << start << " keV, " << num_peaks << " peaks: at " << p->mean() << " keV, FWHM " << p->fwhm()
                              << ", area " << p->peakArea() << ", mean " << (p->fitFor( PeakDef::CoefficientType::Mean ) ? "fit" : "fixed") );
        BOOST_CHECK_SMALL( result[0]->mean() - line, 0.001 );
        BOOST_CHECK( !result[0]->fitFor( PeakDef::CoefficientType::Mean ) );
        BOOST_CHECK_CLOSE( result[0]->peakArea(), 5000.0, 20.0 );
        BOOST_CHECK( result[0]->parentNuclide() );
        if( num_peaks == 2 )
        {
          BOOST_CHECK( result[1]->continuum() == result[0]->continuum() );
          BOOST_CHECK_SMALL( result[1]->mean() - other_mean, 0.2 );
          BOOST_CHECK( result[1]->fitFor( PeakDef::CoefficientType::Mean ) );
          BOOST_CHECK_CLOSE( result[1]->peakArea(), 5000.0, 5.0 );
        }
        BOOST_CHECK_CLOSE( peak->mean(), start, 1.0E-6 );  //undo needs this
      }//BOOST_TEST_CONTEXT
    }//for( loop over number of peaks )
  }//for( loop over where the peak is )
}//BOOST_FIXTURE_TEST_CASE( fixMeanInSharedRoi, SessionFixture )


// A region peak does not have a width, but does not keep a double-click elsewhere in the spectrum from fitting a peak
BOOST_FIXTURE_TEST_CASE( doubleClickWithRegionPeakElsewhere, SessionFixture )
{
  for( const SpecUtils::SpectrumType type : { SpecUtils::SpectrumType::Foreground, SpecUtils::SpectrumType::Background,
                                              SpecUtils::SpectrumType::SecondForeground } )
  {
    BOOST_TEST_CONTEXT( "Spectrum type " << static_cast<int>(type) )
    {
      const Wt::WFlags<Wt::KeyboardModifier> mods = (type == SpecUtils::SpectrumType::Foreground) ? Wt::KeyboardModifier::None
                           : ((type == SpecUtils::SpectrumType::Background) ? Wt::KeyboardModifier::Alt : Wt::KeyboardModifier::Shift);
      const shared_ptr<PeakModel> model = m_interspec->peakModel();

      display_peaks( { 1000.0, 1500.0 }, 10.0f, type );
      BOOST_CHECK_NO_THROW( m_interspec->searchForSinglePeak( 1000.0, "", mods ) );
      BOOST_REQUIRE( model->peaks( type ) && (model->peaks( type )->size() == 1) );
      const shared_ptr<const PeakDef> alone = model->peaks( type )->front();

      display_peaks( { 1000.0, 1500.0 }, 10.0f, type );
      const shared_ptr<PeakDef> region = make_shared<PeakDef>( 1500.0, 2.0, 1.0 );
      region->m_type = PeakDef::DataDefined;
      region->continuum()->setType( PeakContinuum::Linear );
      region->continuum()->setRange( 1485.0, 1515.0 );
      region->continuum()->setParameters( 1500.0, vector<double>{ 10.0, 0.0 }, vector<double>{} );
      region->setAreaFromData( m_interspec->displayedHistogram( type ) );
      model->setPeaks( { region }, type );
      BOOST_CHECK_NO_THROW( m_interspec->searchForSinglePeak( 1000.0, "", mods ) );

      const deque<shared_ptr<const PeakDef>> peaks = *model->peaks( type );
      BOOST_CHECK_EQUAL( peaks.size(), size_t(2) );
      if( peaks.size() != 2 )
        continue;
      BOOST_CHECK( peaks[0]->type() == PeakDef::GaussianDefined );
      BOOST_CHECK_CLOSE( peaks[0]->mean(), alone->mean(), 1.0E-3 );
      BOOST_CHECK_CLOSE( peaks[0]->peakArea(), alone->peakArea(), 0.1 );
      BOOST_CHECK( peaks[1]->type() == PeakDef::DataDefined );
      BOOST_CHECK_CLOSE( peaks[1]->peakArea(), 5000.0, 0.1 );
    }//BOOST_TEST_CONTEXT
  }//for( loop over spectrum types )
}//BOOST_FIXTURE_TEST_CASE( doubleClickWithRegionPeakElsewhere, SessionFixture )


// The peak search that keeps the existing peaks also finds the other peaks if one of the existing ones is a region peak
BOOST_FIXTURE_TEST_CASE( peakSearchWithRegionPeak, SessionFixture )
{
  // 0.4 keV per channel, with a FWHM of 1.6 keV, as for HPGe; the region peak, at 750 keV, has no counts above the continuum
  const shared_ptr<SpecUtils::EnergyCalibration> cal = make_shared<SpecUtils::EnergyCalibration>();
  cal->set_polynomial( 4096, { 0.0f, 0.4f }, {} );
  const shared_ptr<vector<float>> counts = make_shared<vector<float>>( 4096, 40.0f );
  const vector<double> means{ 300.0, 600.0, 750.0, 900.0, 1173.2, 1332.5, 1500.0 };
  for( const double mean : means )
  {
    for( size_t i = 0; (mean != 750.0) && (i < counts->size()); ++i )
    {
      const double x = (0.4*(i + 0.5) - mean) / 0.7;
      (*counts)[i] += static_cast<float>( 5000.0*0.4/(0.7*std::sqrt(2.0*3.14159265)) * std::exp( -0.5*x*x ) );
    }
  }
  const shared_ptr<SpecUtils::Measurement> meas = make_shared<SpecUtils::Measurement>();
  meas->set_gamma_counts( counts, 300.0f, 300.0f );
  meas->set_energy_calibration( cal );
  meas->set_sample_number( 1 );
  const shared_ptr<SpecMeas> spec = make_shared<SpecMeas>();
  spec->add_measurement( meas, true );
  m_interspec->setSpectrum( spec, { 1 }, SpecUtils::SpectrumType::Foreground, {} );

  const shared_ptr<PeakDef> region = make_shared<PeakDef>( 750.0, 1.0, 1.0 );
  region->m_type = PeakDef::DataDefined;
  region->continuum()->setType( PeakContinuum::Linear );
  region->continuum()->setRange( 740.0, 760.0 );
  region->continuum()->setParameters( 750.0, vector<double>{ 100.0, 0.0 }, vector<double>{} );
  region->setAreaFromData( meas );
  m_interspec->peakModel()->setPeaks( vector<shared_ptr<const PeakDef>>{ region } );

  // The peaks get their source from the reference lines
  BOOST_REQUIRE( m_interspec->referenceLinesWidget() );
  m_interspec->referenceLinesWidget()->setNuclideAndAge( "Co60", "" );

  PeakSearchGuiUtils::automated_search_for_peaks( m_interspec, true );
  accept_fit_peaks();

  const deque<shared_ptr<const PeakDef>> &peaks = *m_interspec->peakModel()->peaks();
  BOOST_REQUIRE_EQUAL( peaks.size(), means.size() );
  for( size_t i = 0; i < means.size(); ++i )
  {
    BOOST_CHECK_SMALL( peaks[i]->mean() - means[i], 0.2 );
    BOOST_CHECK_SMALL( peaks[i]->peakArea() - ((i == 2) ? 0.0 : 5000.0), 250.0 );
    BOOST_CHECK_EQUAL( peaks[i]->gausPeak(), (i != 2) );
    BOOST_CHECK_EQUAL( peaks[i]->hasSourceGammaAssigned(), ((i == 4) || (i == 5)) );
  }

  // So does the search that is done when a file with a region peak is opened
  const shared_ptr<SpecMeas> with_region = make_shared<SpecMeas>();
  with_region->add_measurement( make_shared<SpecUtils::Measurement>( *meas ), true );
  with_region->setPeaks( { region }, { 1 } );
  m_interspec->setSpectrum( with_region, { 1 }, SpecUtils::SpectrumType::Foreground, {} );
  BOOST_REQUIRE_EQUAL( m_interspec->peakModel()->npeaks(), size_t(1) );
  bool is_set = false;
  m_interspec->hintPeaksSet().connect( [&is_set]( const SpecUtils::SpectrumType ){ is_set = true; } );
  m_interspec->searchForHintPeaks( with_region, { 1 }, m_interspec->displayedHistogram( SpecUtils::SpectrumType::Foreground ), nullptr );
  BOOST_CHECK( run_posted( [&is_set](){ return is_set; } ) );
  BOOST_REQUIRE( with_region->automatedSearchPeaks( { 1 } ) );
  BOOST_CHECK_EQUAL( with_region->automatedSearchPeaks( { 1 } )->size(), means.size() );

  // Region peaks do not have a width, so are not used to fit the width of the peaks of the detector
  MakeFwhmForDrfWindow * const window = m_interspec->fwhmFromForegroundWindow( true );
  BOOST_REQUIRE( window );
  int num_rows = 0;
  const std::function<void(Wt::WWidget *)> count_rows = [&]( Wt::WWidget * const w ){
    const Wt::WAbstractItemView * const table = dynamic_cast<const Wt::WAbstractItemView *>( w );
    if( table && table->model() )
      num_rows += table->model()->rowCount();
    for( Wt::WWidget * const child : w->children() )
      count_rows( child );
  };
  BOOST_CHECK( run_posted( [&]() -> bool { num_rows = 0; count_rows( window->tool() ); return num_rows; } ) );
  BOOST_CHECK_EQUAL( num_rows, static_cast<int>(means.size()) - 1 );
  BOOST_CHECK_NO_THROW( m_interspec->deleteFwhmFromForegroundWindow() );
}//BOOST_FIXTURE_TEST_CASE( peakSearchWithRegionPeak, SessionFixture )


// A background with a region peak, opened with a foreground.  When the peak searches of both are done, the background is searched for
//  the peaks of the foreground, in another thread, where an exception ends the program
BOOST_FIXTURE_TEST_CASE( backgroundWithRegionPeak, SessionFixture )
{
  for( const bool is_hpge : { true, false } )
  {
    BOOST_TEST_CONTEXT( (is_hpge ? "High resolution" : "Low resolution") )
    {
      const size_t nchannel = is_hpge ? 4096 : 1024;
      const double width = 1638.4 / nchannel;

      // Each line has 5000 counts in the foreground, and in the background
      const auto make_spec = [=]( const vector<double> &lines ) -> shared_ptr<SpecMeas> {
        const shared_ptr<vector<float>> counts = make_shared<vector<float>>( nchannel, static_cast<float>(100.0*width) );
        for( const double line : lines )
        {
          const double sigma = is_hpge ? 0.7 : 0.03*std::sqrt(line*661.0);
          for( size_t i = 0; i < nchannel; ++i )
          {
            const double x = (width*(i + 0.5) - line) / sigma;
            (*counts)[i] += static_cast<float>( 5000.0*width/(sigma*std::sqrt(2.0*3.14159265)) * std::exp( -0.5*x*x ) );
          }
        }//for( const double line : lines )

        const shared_ptr<SpecUtils::EnergyCalibration> cal = make_shared<SpecUtils::EnergyCalibration>();
        cal->set_polynomial( nchannel, { 0.0f, static_cast<float>(width) }, {} );
        const shared_ptr<SpecUtils::Measurement> meas = make_shared<SpecUtils::Measurement>();
        meas->set_gamma_counts( counts, 300.0f, 300.0f );
        meas->set_energy_calibration( cal );
        meas->set_sample_number( 1 );
        const shared_ptr<SpecMeas> spec = make_shared<SpecMeas>();
        spec->add_measurement( meas, true );
        return spec;
      };//make_spec

      const auto add_region = [width]( const shared_ptr<SpecMeas> &spec, const vector<pair<double,double>> &ranges ){
        deque<shared_ptr<const PeakDef>> peaks;
        for( const pair<double,double> &range : ranges )
        {
          const double mean = 0.5*(range.first + range.second);
          const shared_ptr<PeakDef> region = make_shared<PeakDef>( mean, 1.0, 1.0 );
          region->m_type = PeakDef::DataDefined;
          region->continuum()->setType( PeakContinuum::Linear );
          region->continuum()->setRange( range.first, range.second );
          region->continuum()->setParameters( mean, vector<double>{ 100.0, 0.0 }, vector<double>{} );
          region->setAreaFromData( spec->measurement_at_index( size_t(0) ) );
          peaks.push_back( region );
        }
        spec->setPeaks( peaks, { 1 } );
      };//add_region

      // The region peak of the background has no line in it; of those of the foreground, only the one at 600 keV has a line that is
      //  not in the background
      const shared_ptr<SpecMeas> fore = make_spec( { 300.0, 600.0, 900.0, 1300.0 } );
      const shared_ptr<SpecMeas> back = make_spec( { 300.0, 1300.0 } );
      const double half = is_hpge ? 10.0 : 75.0;
      add_region( fore, { {600.0 - half, 600.0 + half}, {1300.0 - half, 1300.0 + half} } );
      add_region( back, { {750.0 - half, 750.0 + half} } );
      m_interspec->setSpectrum( fore, { 1 }, SpecUtils::SpectrumType::Foreground, {} );
      m_interspec->setSpectrum( back, { 1 }, SpecUtils::SpectrumType::Background, {} );

      // As the app does when a file is opened
      m_interspec->searchForHintPeaks( fore, { 1 }, m_interspec->displayedHistogram( SpecUtils::SpectrumType::Foreground ), nullptr );
      m_interspec->searchForHintPeaks( back, { 1 }, m_interspec->displayedHistogram( SpecUtils::SpectrumType::Background ), nullptr );
      BOOST_REQUIRE( run_posted( [&back](){ return back->hasRecoveredBackgroundForForeground( { 1 }, { 1 } ); } ) );
      BOOST_REQUIRE( back->automatedSearchPeaks( { 1 } ) );
      BOOST_CHECK_EQUAL( back->automatedSearchPeaks( { 1 } )->size(), size_t(3) );

      // The peaks that are not in the background, as the assistant is given them
      AnalystChecks::DetectedPeaksOptions options;
      options.specType = SpecUtils::SpectrumType::Foreground;
      options.nonBackgroundPeaksOnly = true;
      AnalystChecks::DetectedPeakStatus detected;
      BOOST_REQUIRE_NO_THROW( detected = AnalystChecks::detected_peaks( options, m_interspec ) );
      BOOST_REQUIRE_EQUAL( detected.peaks.size(), size_t(2) );
      BOOST_CHECK( !detected.peaks[0]->gausPeak() );
      BOOST_CHECK_CLOSE( detected.peaks[0]->mean(), 600.0, 0.1 );
      BOOST_CHECK( detected.peaks[1]->gausPeak() );
      BOOST_CHECK_CLOSE( detected.peaks[1]->mean(), 900.0, 0.5 );
    }//BOOST_TEST_CONTEXT
  }//for( const bool is_hpge : { true, false } )
}//BOOST_FIXTURE_TEST_CASE( backgroundWithRegionPeak, SessionFixture )


// Peaks from a CSV, or GADRAS, can be fit if there is a region peak already; only one in its region is skipped
BOOST_FIXTURE_TEST_CASE( templatePeaksWithExistingRegionPeak, SessionFixture )
{
  display_peaks( { 1000.0, 1500.0 }, 10.0f, SpecUtils::SpectrumType::Foreground );
  const shared_ptr<const SpecUtils::Measurement> data = m_interspec->displayedHistogram( SpecUtils::SpectrumType::Foreground );
  PeakDef region( 1500.0, 2.0, 5000.0 );
  region.m_type = PeakDef::DataDefined;
  region.continuum()->setType( PeakContinuum::Linear );
  region.continuum()->setRange( 1485.0, 1515.0 );
  region.continuum()->setParameters( 1500.0, vector<double>{ 10.0, 0.0 }, vector<double>{} );

  for( const bool from_gadras : { false, true } )
  {
    BOOST_TEST_CONTEXT( (from_gadras ? "GADRAS" : "CSV") )
    {
      vector<PeakDef> input;
      for( const double mean : { 1000.0, 1500.0 } )
      {
        PeakDef peak( mean, 2.0, 5000.0 );
        peak.continuum()->setType( from_gadras ? PeakContinuum::NoOffset : PeakContinuum::Linear );
        peak.continuum()->setRange( mean - 15.0, mean + 15.0 );
        input.push_back( peak );
      }

      m_interspec->peakModel()->setPeaks( vector<PeakDef>{ region } );
      if( from_gadras )
        PeakSearchGuiUtils::prepare_and_add_gadras_peaks( data, input, { region }, make_shared<PeakFitDetPrefs>(), nullptr, m_app->sessionId() );
      else
        PeakSearchGuiUtils::fit_template_peaks( data, input, { region }, PeakSearchGuiUtils::PeakTemplateFitSrc::CsvFile,
                                                make_shared<PeakFitDetPrefs>(), m_app->sessionId() );
      accept_fit_peaks();

      const deque<shared_ptr<const PeakDef>> &peaks = *m_interspec->peakModel()->peaks();
      BOOST_REQUIRE_EQUAL( peaks.size(), size_t(2) );
      BOOST_CHECK( peaks[0]->gausPeak() );
      BOOST_CHECK_SMALL( peaks[0]->mean() - 1000.0, 0.5 );
      BOOST_CHECK( peaks[1]->type() == PeakDef::DataDefined );
      BOOST_CHECK_CLOSE( peaks[1]->peakArea(), 5000.0, 0.1 );
    }//BOOST_TEST_CONTEXT
  }//for( const bool from_gadras : { false, true } )
}//BOOST_FIXTURE_TEST_CASE( templatePeaksWithExistingRegionPeak, SessionFixture )


// The nuclide search compares the lines of a nuclide to all peaks, also region peaks; those get their area, with the counts that
//  are below the continuum subtracted
BOOST_FIXTURE_TEST_CASE( nuclideSearchWithRegionPeak, SessionFixture )
{
  display_peaks( { 1000.0, 1500.0 }, 10.0f, SpecUtils::SpectrumType::Foreground );
  const shared_ptr<const SpecUtils::Measurement> data = m_interspec->displayedHistogram( SpecUtils::SpectrumType::Foreground );
  vector<shared_ptr<const PeakDef>> peaks;
  double weights[2] = { 0.0, 0.0 };
  for( const bool region_peaks : { false, true } )
  {
    peaks.clear();
    for( const double mean : { 1000.0, 1500.0 } )
    {
      const shared_ptr<PeakDef> peak = make_shared<PeakDef>( mean, 2.0, 5000.0 );
      peak->continuum()->setType( PeakContinuum::Linear );
      peak->continuum()->setRange( mean - 15.0, mean + 15.0 );
      peak->continuum()->setParameters( mean, vector<double>{ 10.0, 0.0 }, vector<double>{} );
      if( region_peaks )
        peak->m_type = PeakDef::DataDefined;
      peaks.push_back( peak );
    }

    const vector<SandiaDecay::EnergyRatePair> lines{ { 1.0, 1000.0 }, { 0.5, 1500.0 }, { 0.4, 2000.0 } };
    BOOST_REQUIRE_NO_THROW( weights[region_peaks] = IsotopeId::profile_weight( nullptr, data, peaks, {}, lines, { 1000.0 }, { 5.0 },
                                                                               26.0, 0.0, "" ) );
  }//for( const bool region_peaks : { false, true } )
  BOOST_CHECK_CLOSE( weights[0], weights[1], 0.1 );

  // Selecting a result looks for the peaks that were searched for
  m_interspec->peakModel()->setPeaks( peaks );
  IsotopeSearchByEnergy * const search = m_interspec->nuclideSearch();
  BOOST_REQUIRE( search );
  search->setNextSearchEnergy( 1000.0, 5.0 );
  int num_peaks = -1;
  BOOST_CHECK_NO_THROW( num_peaks = search->numSearchEnergiesOnPeaks() );
  BOOST_CHECK_EQUAL( num_peaks, 1 );
}//BOOST_FIXTURE_TEST_CASE( nuclideSearchWithRegionPeak, SessionFixture )


// The background-subtracted file has all peaks, also the region peaks, with their continuum and area for the new spectrum
BOOST_FIXTURE_TEST_CASE( backgroundSubtractWithRegionPeak, SessionFixture )
{
  for( const string what : { "In a region of its own", "On a global continuum", "Sharing its region with a Gaussian peak" } )
  {
    BOOST_TEST_CONTEXT( what )
    {
      const bool shared_region = (what.find( "Sharing" ) == 0);
      // Subtracting the background leaves 6 of the 10 counts per keV, and all 5000 counts of each peak
      display_peaks( { 1000.0, 1500.0 }, 10.0f, SpecUtils::SpectrumType::Foreground );
      display_peaks( {}, 4.0f, SpecUtils::SpectrumType::Background );

      vector<shared_ptr<const PeakDef>> orig;
      for( const double mean : { 1000.0, 1500.0 } )
      {
        const shared_ptr<PeakDef> peak = make_shared<PeakDef>( mean, 2.0, 5000.0 );
        peak->continuum()->setType( PeakContinuum::Linear );
        peak->continuum()->setRange( mean - 15.0, mean + 15.0 );
        peak->continuum()->setParameters( mean, vector<double>{ 10.0, 0.0 }, vector<double>{} );
        orig.push_back( peak );
      }
      const shared_ptr<PeakDef> region = make_shared<PeakDef>( *orig[1] );
      region->m_type = PeakDef::DataDefined;
      if( shared_region )
      {
        region->setMean( 1505.0 );
        orig.push_back( region );
      }else
      {
        orig[1] = region;
        if( what == "On a global continuum" )
        {
          region->continuum()->setType( PeakContinuum::External );
          region->continuum()->setExternalContinuum( estimateContinuum( m_interspec->displayedHistogram( SpecUtils::SpectrumType::Foreground ) ) );
        }
      }//if( shared_region ) / else
      m_interspec->peakModel()->setPeaks( orig );

      const shared_ptr<const SpecMeas> before = m_interspec->measurment( SpecUtils::SpectrumType::Foreground );
      m_interspec->finishHardBackgroundSub( make_shared<bool>( false ), make_shared<bool>( false ) );
      BOOST_REQUIRE( m_interspec->measurment( SpecUtils::SpectrumType::Foreground ) != before );

      const deque<shared_ptr<const PeakDef>> peaks = *m_interspec->peakModel()->peaks();
      BOOST_CHECK_EQUAL( peaks.size(), orig.size() );
      for( size_t i = 0; i < std::min( peaks.size(), orig.size() ); ++i )
      {
        BOOST_CHECK( peaks[i]->type() == orig[i]->type() );
        BOOST_CHECK_CLOSE( peaks[i]->peakArea(), 5000.0, 2.0 );
        BOOST_CHECK_CLOSE( peaks[i]->continuum()->offset_integral( peaks[i]->lowerX(), peaks[i]->upperX(), nullptr, nullptr, 0 ), 180.0, 10.0 );
      }
      if( shared_region && (peaks.size() == 3) )
        BOOST_CHECK( peaks[1]->continuum() == peaks[2]->continuum() );
    }//BOOST_TEST_CONTEXT
  }//for( const string what : ... )
}//BOOST_FIXTURE_TEST_CASE( backgroundSubtractWithRegionPeak, SessionFixture )


// Undo gives back all of the region, after a part of it was erased by dragging over it with the shift key
BOOST_FIXTURE_TEST_CASE( undoErasingPartOfRegion, SessionFixture )
{
  for( const SpecUtils::SpectrumType type : { SpecUtils::SpectrumType::Foreground, SpecUtils::SpectrumType::Background,
                                              SpecUtils::SpectrumType::SecondForeground } )
  {
    for( const string what : { "Gaussian peak", "region peak", "two peaks", "two peaks, of which one is erased" } )
    {
      BOOST_TEST_CONTEXT( what << ", spectrum type " << static_cast<int>(type) )
      {
        display_peaks( { 1000.0, 1500.0 }, 10.0f, type );
        const shared_ptr<PeakModel> model = m_interspec->peakModel();
        UndoRedoManager * const undo = m_interspec->undoRedoManager();
        BOOST_REQUIRE( undo );

        const shared_ptr<PeakDef> peak = make_shared<PeakDef>( 1000.0, 2.0, 5000.0 );
        peak->continuum()->setType( PeakContinuum::Linear );
        peak->continuum()->setRange( 985.0, 1015.0 );
        peak->continuum()->setParameters( 1000.0, vector<double>{ 10.0, 0.0 }, vector<double>{} );
        if( what == "region peak" )
          peak->m_type = PeakDef::DataDefined;
        deque<shared_ptr<const PeakDef>> orig( 1, peak );
        if( what.find( "two peaks" ) == 0 )
        {
          const shared_ptr<PeakDef> other = make_shared<PeakDef>( (what == "two peaks") ? 1003.0 : 1011.0, 2.0, 50.0 );
          other->setContinuum( peak->continuum() );
          orig.push_back( other );
        }
        const size_t num_after = (what == "two peaks, of which one is erased") ? 1 : orig.size();
        model->setPeaks( orig, type );

        m_interspec->excludePeaksFromRange( 1009.0, 1020.0, type );
        BOOST_REQUIRE_EQUAL( model->peaks( type )->size(), num_after );
        for( const shared_ptr<const PeakDef> &p : *model->peaks( type ) )
        {
          BOOST_CHECK_CLOSE( p->lowerX(), 985.0, 1.0E-6 );
          BOOST_CHECK_CLOSE( p->upperX(), 1009.0, 1.0E-6 );
          BOOST_CHECK( p->continuum() == model->peaks( type )->front()->continuum() );
        }

        undo->executeUndo();
        BOOST_REQUIRE_EQUAL( model->peaks( type )->size(), orig.size() );
        for( const shared_ptr<const PeakDef> &p : *model->peaks( type ) )
        {
          BOOST_CHECK_CLOSE( p->lowerX(), 985.0, 1.0E-6 );
          BOOST_CHECK_CLOSE( p->upperX(), 1015.0, 1.0E-6 );
        }

        undo->executeRedo();
        BOOST_REQUIRE_EQUAL( model->peaks( type )->size(), num_after );
        BOOST_CHECK_CLOSE( model->peaks( type )->front()->upperX(), 1009.0, 1.0E-6 );
      }//BOOST_TEST_CONTEXT
    }//for( const string what : ... )
  }//for( loop over spectrum types )
}//BOOST_FIXTURE_TEST_CASE( undoErasingPartOfRegion, SessionFixture )


/** What the menu that is shown for a right-click does. */
struct RightClickMenu : public InterSpec
{
  static void make_own_continuum( InterSpec * const viewer, const double energy )
  {
    viewer->*(&RightClickMenu::m_rightClickEnergy) = energy;
    (viewer->*(&RightClickMenu::makePeakFromRightClickHaveOwnContinuum))();
  }
};//struct RightClickMenu


// Undo gives back the region of two peaks, after one of them was given its own continuum
BOOST_FIXTURE_TEST_CASE( undoOwnContinuum, SessionFixture )
{
  display_peaks( { 1000.0, 1015.0 }, 10.0f, SpecUtils::SpectrumType::Foreground );
  const shared_ptr<PeakModel> model = m_interspec->peakModel();
  UndoRedoManager * const undo = m_interspec->undoRedoManager();
  BOOST_REQUIRE( undo );

  for( const bool region_peak : { false, true } )
  {
    BOOST_TEST_CONTEXT( (region_peak ? "The other peak is a region peak" : "Two Gaussian peaks") )
    {
      const shared_ptr<PeakDef> first = make_shared<PeakDef>( 1000.0, 2.0, 5000.0 );
      first->continuum()->setType( PeakContinuum::Linear );
      first->continuum()->setRange( 985.0, 1030.0 );
      first->continuum()->setParameters( 1000.0, vector<double>{ 10.0, 0.0 }, vector<double>{} );
      const shared_ptr<PeakDef> second = make_shared<PeakDef>( 1015.0, 2.0, 5000.0 );
      second->setContinuum( first->continuum() );
      if( region_peak )
      {
        second->m_type = PeakDef::DataDefined;
        second->setAreaFromData( m_interspec->displayedHistogram( SpecUtils::SpectrumType::Foreground ) );
      }
      model->setPeaks( vector<shared_ptr<const PeakDef>>{ first, second } );

      RightClickMenu::make_own_continuum( m_interspec, 1000.0 );
      BOOST_REQUIRE_EQUAL( model->npeaks(), size_t(2) );
      const shared_ptr<const PeakDef> new_first = model->peakPtr( 0 ), new_second = model->peakPtr( 1 );
      BOOST_CHECK( new_first->continuum() != new_second->continuum() );
      BOOST_CHECK_CLOSE( new_first->peakArea(), 5000.0, 2.0 );
      BOOST_CHECK_LT( new_first->upperX(), 1020.0 );
      BOOST_CHECK_CLOSE( new_second->peakArea(), (region_peak ? 10000.0 : 5000.0), 2.0 );
      if( region_peak )
      {
        BOOST_CHECK_CLOSE( new_second->lowerX(), 985.0, 1.0E-6 );
        BOOST_CHECK_CLOSE( new_second->upperX(), 1030.0, 1.0E-6 );
      }else
      {
        BOOST_CHECK_GT( new_second->lowerX(), 995.0 );
      }

      undo->executeUndo();
      BOOST_REQUIRE_EQUAL( model->npeaks(), size_t(2) );
      for( const shared_ptr<const PeakDef> &p : *model->peaks() )
      {
        BOOST_CHECK( p->continuum() == first->continuum() );
        BOOST_CHECK_CLOSE( p->lowerX(), 985.0, 1.0E-6 );
        BOOST_CHECK_CLOSE( p->upperX(), 1030.0, 1.0E-6 );
      }

      if( region_peak )
      {
        // The same, for the region peak: it keeps its region
        RightClickMenu::make_own_continuum( m_interspec, 1015.0 );
        BOOST_REQUIRE_EQUAL( model->npeaks(), size_t(2) );
        BOOST_CHECK_LT( model->peakPtr( 0 )->upperX(), 1020.0 );
        BOOST_CHECK( model->peakPtr( 1 )->type() == PeakDef::DataDefined );
        BOOST_CHECK_CLOSE( model->peakPtr( 1 )->lowerX(), 985.0, 1.0E-6 );
        BOOST_CHECK_CLOSE( model->peakPtr( 1 )->upperX(), 1030.0, 1.0E-6 );
        BOOST_CHECK_CLOSE( model->peakPtr( 1 )->peakArea(), 10000.0, 2.0 );
      }//if( region_peak )
    }//BOOST_TEST_CONTEXT
  }//for( const bool region_peak : { false, true } )
}//BOOST_FIXTURE_TEST_CASE( undoOwnContinuum, SessionFixture )


// The peaks of a dragged out region are only for the spectrum they were fit in, and not for one that is opened during the fit
BOOST_FIXTURE_TEST_CASE( otherSpectrumDuringRegionDrag, SessionFixture )
{
  D3SpectrumDisplayDiv * const chart = find_chart();
  const shared_ptr<PeakModel> model = m_interspec->peakModel();
  for( const SpecUtils::SpectrumType type : { SpecUtils::SpectrumType::Foreground, SpecUtils::SpectrumType::Background } )
  {
    for( const bool other_spectrum : { false, true } )
    {
      BOOST_TEST_CONTEXT( "Spectrum type " << static_cast<int>(type) << (other_spectrum ? ", with" : ", without") << " another spectrum" )
      {
        display_peaks( { 1000.0 }, 10.0f, type );
        const shared_ptr<const SpecMeas> first = m_interspec->measurment( type );
        chart->performDragCreateRoiWork( 985.0, 1015.0, 1, true, -1.0, -1.0, type );
        if( other_spectrum )
          display_peaks( { 1500.0 }, 10.0f, type );

        // The peak of a second drag, in what is displayed now, is there once the first fit is done; or a little earlier
        const double second_mean = other_spectrum ? 1500.0 : 1000.0;
        if( other_spectrum )
          chart->performDragCreateRoiWork( 1485.0, 1515.0, 1, true, -1.0, -1.0, type );
        const auto num_at = [&]( const double mean ) -> size_t {
          size_t num = 0;
          for( const shared_ptr<const PeakDef> &p : *model->peaks( type ) )
            num += (fabs( p->mean() - mean ) < 5.0);
          return num;
        };
        BOOST_CHECK( run_posted( [&](){ return num_at( second_mean ) > 0; } ) );
        size_t num_waits = 0;
        run_posted( [&num_waits](){ return (++num_waits) > 20; } );

        BOOST_CHECK_EQUAL( num_at( second_mean ), size_t(1) );
        if( other_spectrum )
          BOOST_CHECK_EQUAL( num_at( 1000.0 ), size_t(0) );
      }//BOOST_TEST_CONTEXT
    }//for( const bool other_spectrum : { false, true } )
  }//for( loop over spectrum types )
}//BOOST_FIXTURE_TEST_CASE( otherSpectrumDuringRegionDrag, SessionFixture )


// The same, for a spectrum that is opened during the drag: what is added is the peak in the new spectrum, and not the one that was
//  shown before
BOOST_FIXTURE_TEST_CASE( otherSpectrumBeforeEndOfRegionDrag, SessionFixture )
{
  D3SpectrumDisplayDiv * const chart = find_chart();
  const shared_ptr<PeakModel> model = m_interspec->peakModel();
  for( const SpecUtils::SpectrumType type : { SpecUtils::SpectrumType::Foreground, SpecUtils::SpectrumType::Background,
                                              SpecUtils::SpectrumType::SecondForeground } )
  {
    BOOST_TEST_CONTEXT( "Spectrum type " << static_cast<int>(type) )
    {
      display_peaks( { 1000.0 }, 10.0f, type );
      chart->performDragCreateRoiWork( 985.0, 1015.0, -1, false, -1.0, -1.0, type );
      size_t num_waits = 0;
      run_posted( [&num_waits](){ return (++num_waits) > 20; } );  //the peak at 1000 keV is shown now
      BOOST_CHECK( model->peaks( type )->empty() );

      display_peaks( { 1500.0 }, 10.0f, type );
      chart->performDragCreateRoiWork( 1485.0, 1515.0, 1, true, -1.0, -1.0, type );
      BOOST_CHECK( run_posted( [&](){ return !model->peaks( type )->empty(); } ) );
      BOOST_REQUIRE_EQUAL( model->peaks( type )->size(), size_t(1) );
      BOOST_CHECK_SMALL( model->peaks( type )->front()->mean() - 1500.0, 1.0 );
    }//BOOST_TEST_CONTEXT
  }//for( loop over spectrum types )
}//BOOST_FIXTURE_TEST_CASE( otherSpectrumBeforeEndOfRegionDrag, SessionFixture )


// A mean that is not in the spectrum is refused, with a message; it used to remove the peak
BOOST_FIXTURE_TEST_CASE( meanOutsideOfSpectrum, SessionFixture )
{
  const shared_ptr<Wt::WAbstractItemDelegate> delegate = mean_delegate();
  const shared_ptr<PeakModel> model = m_interspec->peakModel();  //the spectrum is from 0 to 3000 keV

  int num_messages = 0;
  Wt::Signals::connection conn = m_interspec->messageLogged().connect( [&num_messages]( const Wt::WString &, int ){ num_messages += 1; } );

  for( const string txt : { "-5", "1333.5 MeV", "3500", "-1.3325 MeV" } )
  {
    for( const bool use_delegate : { true, false } )  //the table of the Energy Calibration tab does not have this delegate
    {
      BOOST_TEST_CONTEXT( "'" << txt << "' " << (use_delegate ? "in the Peak Manager" : "in another table") )
      {
        model->setPeaks( vector<shared_ptr<const PeakDef>>{ make_source_peak( 1332.5, 1.0, "" ) } );
        num_messages = 0;
        const Wt::WModelIndex index = model->index( 0, PeakModel::kMean );
        if( use_delegate )
          delegate->setModelData( Wt::cpp17::any( Wt::WString::fromUTF8(txt) ), model.get(), index );
        else
          BOOST_CHECK( !model->setData( index, Wt::cpp17::any( Wt::WString::fromUTF8(txt) ) ) );

        BOOST_CHECK_EQUAL( num_messages, 1 );
        BOOST_CHECK_EQUAL( model->rowCount(), 1 );
        if( model->rowCount() == 1 )
        {
          BOOST_CHECK_CLOSE( model->peaks()->front()->mean(), 1332.5, 1.0E-6 );
          BOOST_CHECK_CLOSE( model->peaks()->front()->lowerX(), 1328.5, 1.0E-6 );
        }
      }//BOOST_TEST_CONTEXT
    }//for( const bool use_delegate : { true, false } )
  }//for( const string txt : ... )
  conn.disconnect();
}//BOOST_FIXTURE_TEST_CASE( meanOutsideOfSpectrum, SessionFixture )


// Region limits that are reversed, or leave out the peak, are refused with a message; so is a mean outside of a shared region
BOOST_FIXTURE_TEST_CASE( regionLimitsRefused, SessionFixture )
{
  const shared_ptr<PeakModel> model = m_interspec->peakModel();
  model->setPeaks( vector<shared_ptr<const PeakDef>>{ make_source_peak( 1332.5, 1.0, "" ) } );
  const shared_ptr<const PeakDef> orig = model->peaks()->front();

  int num_messages = 0;
  Wt::Signals::connection conn = m_interspec->messageLogged().connect( [&num_messages]( const Wt::WString &, int ){ num_messages += 1; } );
  for( const pair<PeakModel::Columns,string> &c : vector<pair<PeakModel::Columns,string>>{
                        {PeakModel::kLowerX, "1400"}, {PeakModel::kLowerX, "1333"}, {PeakModel::kUpperX, "1300"}, {PeakModel::kUpperX, "1332"} } )
  {
    num_messages = 0;
    BOOST_CHECK( !enter_text( model, c.first, c.second ) );
    BOOST_CHECK_EQUAL( num_messages, 1 );
    BOOST_CHECK( model->peaks()->front() == orig );
  }

  const shared_ptr<PeakDef> other = make_shared<PeakDef>( *orig );
  other->setMean( orig->mean() + 1.0 );
  model->setPeaks( vector<shared_ptr<const PeakDef>>{ orig, other } );
  num_messages = 0;
  mean_delegate()->setModelData( Wt::cpp17::any( Wt::WString( "1400" ) ), model.get(), model->index( 0, PeakModel::kMean ) );
  BOOST_CHECK_EQUAL( num_messages, 1 );
  BOOST_CHECK( model->peaks()->front() == orig );
  conn.disconnect();
}//BOOST_FIXTURE_TEST_CASE( regionLimitsRefused, SessionFixture )


// If a spectrum is displayed as the foreground, and also as the background or secondary, these share their peaks, so the
//  chart has to be told that all of them changed
BOOST_FIXTURE_TEST_CASE( foregroundPeaksSharedWithOtherTypes, SessionFixture )
{
  const shared_ptr<PeakModel> model = m_interspec->peakModel();
  for( const SpecUtils::SpectrumType type : { SpecUtils::SpectrumType::Background, SpecUtils::SpectrumType::SecondForeground } )
  {
    m_interspec->setSpectrum( m_interspec->measurment( SpecUtils::SpectrumType::Foreground ), { 1 }, type, {} );
    BOOST_REQUIRE( model->peaks( type ) == model->peaks() );

    int num_signals = 0;
    Wt::Signal<> &signal = (type == SpecUtils::SpectrumType::Background) ? model->backgroundPeaksChanged() : model->secondaryPeaksChanged();
    Wt::Signals::connection conn = signal.connect( [&num_signals](){ num_signals += 1; } );
    const auto check_signal = [&]( const string &what ){
      BOOST_CHECK_MESSAGE( num_signals > 0, "No signal when " << what );
      num_signals = 0;
    };

    model->addNewPeak( *make_source_peak( 661.66, 1.0, "Cs137 661.66 keV" ) );
    check_signal( "a peak was added" );
    BOOST_CHECK( model->setData( model->index( 0, PeakModel::kAmplitude ), Wt::WString( "2000" ) ) );
    check_signal( "the area was changed" );
    BOOST_CHECK( model->setData( model->index( 0, PeakModel::kUserLabel ), Wt::WString( "a label" ) ) );
    check_signal( "the label was changed" );
    model->updatePeak( model->peakPtr( 0 ), *make_source_peak( 661.66, 1.5, "" ) );
    check_signal( "the peak was replaced" );
    model->removePeak( model->peakPtr( 0 ) );
    check_signal( "the peak was removed" );
    model->setPeaks( vector<shared_ptr<const PeakDef>>{ make_source_peak( 1332.5, 1.0, "" ) } );
    check_signal( "the peaks were set" );
    model->removePeak( size_t(0) );
    check_signal( "the peak was removed by its number" );
    conn.disconnect();
  }//for( loop over types )
}//BOOST_FIXTURE_TEST_CASE( foregroundPeaksSharedWithOtherTypes, SessionFixture )


// Undo takes back all of a double-click that fit a peak, also for the background and secondary, and when there was a peak
//  next to it already
BOOST_FIXTURE_TEST_CASE( doubleClickIsOneUndoStep, SessionFixture )
{
  const string path = SpecUtils::append_path( sm_static_data_dir, "reference_spectra/Common_Field_Nuclides/Detective X/U235_Unshielded.txt" );
  for( const SpecUtils::SpectrumType type : { SpecUtils::SpectrumType::Foreground, SpecUtils::SpectrumType::Background,
                                              SpecUtils::SpectrumType::SecondForeground } )
  {
    const Wt::WFlags<Wt::KeyboardModifier> mods = (type == SpecUtils::SpectrumType::Foreground) ? Wt::KeyboardModifier::None
                           : ((type == SpecUtils::SpectrumType::Background) ? Wt::KeyboardModifier::Alt : Wt::KeyboardModifier::Shift);
    for( const vector<double> &energies : { vector<double>{ 205.0 }, vector<double>{ 205.0, 202.0 } } )
    {
      BOOST_TEST_CONTEXT( energies.size() << " double-clicks, spectrum type " << static_cast<int>(type) )
      {
        const shared_ptr<SpecMeas> spec = make_shared<SpecMeas>();
        BOOST_REQUIRE( spec->load_file( path, SpecUtils::ParserType::Auto, path ) );
        m_interspec->setSpectrum( spec, spec->sample_numbers(), type, {} );
        UndoRedoManager * const undo = m_interspec->undoRedoManager();
        BOOST_REQUIRE( undo );
        bool undid_earlier_step = false;
        undo->addUndoRedoStep( [&undid_earlier_step](){ undid_earlier_step = true; }, [](){}, "An earlier step" );

        const auto peaks = [&]() -> deque<shared_ptr<const PeakDef>> { return *m_interspec->peakModel()->peaks( type ); };
        vector<deque<shared_ptr<const PeakDef>>> states( 1, peaks() );
        for( const double energy : energies )
        {
          m_interspec->searchForSinglePeak( energy, "", mods );
          states.push_back( peaks() );
          BOOST_REQUIRE_EQUAL( states.back().size(), states.size() - 1 );
        }

        for( size_t i = energies.size(); i > 0; --i )
        {
          undo->executeUndo();
          BOOST_CHECK_MESSAGE( peaks() == states[i-1], "The undo of double-click " << i << " did not give the peaks before it" );
        }
        for( size_t i = 1; i <= energies.size(); ++i )
        {
          undo->executeRedo();
          BOOST_CHECK_MESSAGE( peaks() == states[i], "The redo of double-click " << i << " did not give the peaks after it" );
        }
        for( size_t i = 0; i < energies.size(); ++i )
          undo->executeUndo();
        BOOST_CHECK( !undid_earlier_step );
        undo->executeUndo();
        BOOST_CHECK_MESSAGE( undid_earlier_step, "There are more undo steps than double-clicks" );
      }//BOOST_TEST_CONTEXT
    }//for( loop over number of double-clicks )
  }//for( loop over spectrum types )
}//BOOST_FIXTURE_TEST_CASE( doubleClickIsOneUndoStep, SessionFixture )


// A source that can not be used leaves the one the peak has
BOOST_AUTO_TEST_CASE( peakTableUnusableSource )
{
  set_data_dir();

  const shared_ptr<PeakModel> model = make_model( make_source_peak( 661.66, 1.0, "Cs137 661.66 keV" ) );
  for( const string txt : { "H3", "Zz999", "Xx(n,g)" } )
  {
    BOOST_CHECK_MESSAGE( !enter_text( model, PeakModel::kIsotope, txt ), "'" << txt << "' was reported as a change" );
    BOOST_CHECK_EQUAL( source_description( *model->peaks()->front() ), "Cs137 661.66 keV" );
  }

  // Emptying the cell still removes the source
  BOOST_CHECK( enter_text( model, PeakModel::kIsotope, "" ) );
  BOOST_CHECK( !model->peaks()->front()->hasSourceGammaAssigned() );
}//BOOST_AUTO_TEST_CASE( peakTableUnusableSource )


// Peak CSVs as spreadsheets, and other programs, write them
BOOST_AUTO_TEST_CASE( peakCsvFromSpreadsheet )
{
  set_data_dir();
  const shared_ptr<const SpecUtils::Measurement> meas = make_flat_spectrum();

  stringstream csv( "\xEF\xBB\xBF" "Centroid,Net_Area,Net_Area,FWHM,ROI_Lower_Energy,ROI_Upper_Energy,User_Label,File,Nuclide,Photopeak_Energy\r\n"
                    "keV,Counts,Uncertainty,keV,keV,keV,,Name,,keV\r\n"
                    "661.70,1000,40,1.5,655,668,plain,C:\\data\\new.n42,137Cs,661.66\r\n"
                    "\"1173.20\",\"900\",\"30\",\"1.9\",\"1166\",\"1180\",\"a, \"\"b\"\"\",f,,\r\n"
                    "1332.5,800,,2.0,,,no uncert.,f,,\r\n" );
  const vector<PeakDef> peaks = PeakModel::csv_to_candidate_fit_peaks( meas, csv );
  BOOST_REQUIRE_EQUAL( peaks.size(), size_t(3) );
  BOOST_CHECK_CLOSE( peaks[0].mean(), 661.7, 1.0E-3 );
  BOOST_CHECK_EQUAL( peaks[0].sourceName(), "Cs137" );
  BOOST_CHECK_CLOSE( peaks[1].mean(), 1173.2, 1.0E-3 );
  BOOST_CHECK_EQUAL( peaks[1].userLabel(), "a, \"b\"" );
  BOOST_CHECK_CLOSE( peaks[1].amplitudeUncert(), 30.0, 1.0E-3 );
  BOOST_CHECK_CLOSE( peaks[2].amplitude(), 800.0, 1.0E-3 );
  BOOST_CHECK( peaks[2].amplitudeUncert() <= 0.0 );
  BOOST_CHECK( (peaks[2].lowerX() < 1332.5) && (peaks[2].upperX() > 1332.5) );

  // Something other than a number still is an error that gives the line
  stringstream bad( "Centroid,Net_Area,Net_Area,FWHM\r\n661.70,1000,40,1.5\r\n1332.5,many,40,2.0\r\n" );
  BOOST_CHECK_EXCEPTION( PeakModel::csv_to_candidate_fit_peaks( meas, bad ), std::exception,
                         []( const std::exception &e ){ return SpecUtils::icontains( e.what(), "1332.5,many" ); } );

  // As is a number that would only be read up to its comma; it may be a decimal one, unless it separates the thousands of an area
  for( const string row : { "661.70,\"12,34\",120,1.5", "661.70,12345,\"1,20\",1.5", "\"661,7\",12345,120,1.5", "\"661,657\",12345,120,1.5" } )
  {
    stringstream comma( "Centroid,Net_Area,Net_Area,FWHM\r\n" + row + "\r\n" );
    BOOST_CHECK_EXCEPTION( PeakModel::csv_to_candidate_fit_peaks( meas, comma ), std::exception,
                           []( const std::exception &e ){ return SpecUtils::icontains( e.what(), "there is a comma" ); } );
  }
  stringstream thousands( "Centroid,Net_Area,Net_Area,FWHM\r\n661.70,\"12,345\",\"1,200\",1.5\r\n" );
  vector<PeakDef> large_peaks;
  BOOST_CHECK_NO_THROW( large_peaks = PeakModel::csv_to_candidate_fit_peaks( meas, thousands ) );
  BOOST_REQUIRE_EQUAL( large_peaks.size(), size_t(1) );
  BOOST_CHECK_CLOSE( large_peaks[0].amplitude(), 12345.0, 1.0E-3 );
  BOOST_CHECK_CLOSE( large_peaks[0].amplitudeUncert(), 1200.0, 1.0E-3 );

  for( const string bom : { "", "\xEF\xBB\xBF" } )
  {
    stringstream gadras( bom + "Energy(keV),sigma,Rate(cps),sigma,FWHM(keV),sigma,Leakage(1/s),Centroid,FileName\n"
                         "661.7,0.1,3.5,0.1,1.5,0.1,0,661.7,\"a,b.pcf\"\n\"1332.5\",0.1,2.5,0.1,2.0,0.1,0,1332.5,c.pcf\n" );
    vector<PeakDef> gadras_peaks;
    BOOST_CHECK_NO_THROW( gadras_peaks = PeakModel::gadras_peak_csv_to_peaks( meas, gadras ) );
    BOOST_REQUIRE_EQUAL( gadras_peaks.size(), size_t(2) );
    BOOST_CHECK_CLOSE( gadras_peaks[0].amplitude(), 3.5*300, 1.0E-3 );
    BOOST_CHECK_CLOSE( gadras_peaks[1].mean(), 1332.5, 1.0E-3 );
  }
}//BOOST_AUTO_TEST_CASE( peakCsvFromSpreadsheet )


// "inf", "nan", or a number that is too large, does not get into a peak from a CSV
BOOST_AUTO_TEST_CASE( peakCsvNotFinite )
{
  set_data_dir();
  const shared_ptr<const SpecUtils::Measurement> meas = make_flat_spectrum();

  const vector<string> good{ "661.7", "1000", "40", "1.5", "650", "670", "Linear", "Bortel", "661.7 10 0.01", "0.5" };
  const vector<pair<size_t,string>> bad{ {1, "inf"}, {1, "1e39"}, {1, "nan"}, {3, "inf"}, {3, "1e39"}, {4, "nan"}, {5, "nan"},
    {8, "661.7 nan 0.01"}, {8, "661.7 10 inf"}, {8, "661.7 1e39 0.01"}, {8, "nan 10 0.01"}, {9, "nan"}, {9, "inf"}
  };
  for( const pair<size_t,string> &b : bad )
  {
    vector<string> row = good;
    row[b.first] = b.second;
    string txt = "Centroid,Net_Area,Net_Area,FWHM,ROI_Lower_Energy,ROI_Upper_Energy,Continuum_Type,Skew_Type,Continuum_Coefficients,"
                 "Skew_Coefficients\n1332.5,1000,40,1.5,1320,1340,Linear,Bortel,1332.5 10 0.01,0.5\n";
    for( size_t i = 0; i < row.size(); ++i )
      txt += (i ? "," : "") + row[i];

    // Whether the row is left out, or the file is refused, is not checked
    stringstream csv( txt );
    vector<PeakDef> peaks;
    try
    {
      peaks = PeakModel::csv_to_candidate_fit_peaks( meas, csv );
    }catch( std::exception &e )
    {
      BOOST_TEST_MESSAGE( "Refused '" << b.second << "' in column " << b.first << ": " << e.what() );
    }

    for( const PeakDef &p : peaks )
    {
      bool finite = std::isfinite(p.mean()) && std::isfinite(p.sigma()) && std::isfinite(p.amplitude())
                    && std::isfinite(p.lowerX()) && std::isfinite(p.upperX()) && std::isfinite(p.continuum()->referenceEnergy())
                    && std::isfinite(p.coefficient(PeakDef::SkewPar0));
      for( const double val : p.continuum()->parameters() )
        finite = finite && std::isfinite(val);
      BOOST_CHECK_MESSAGE( finite, "'" << b.second << "' in column " << b.first << " was used for the peak at " << p.mean() << " keV" );
      BOOST_CHECK_MESSAGE( (p.mean() > 1000.0) || (p.lowerX() > 649.0), "'" << b.second << "' in column " << b.first << " gave a ROI from " << p.lowerX() );
      BOOST_CHECK_MESSAGE( (p.mean() > 1000.0) || (p.upperX() < 671.0), "'" << b.second << "' in column " << b.first << " gave a ROI to " << p.upperX() );
    }
  }//for( loop over bad values )
}//BOOST_AUTO_TEST_CASE( peakCsvNotFinite )


// A skew in a CSV that no peak can have is refused; one without values gets values that can be drawn
BOOST_AUTO_TEST_CASE( peakCsvSkewValues )
{
  set_data_dir();
  const shared_ptr<const SpecUtils::Measurement> meas = make_flat_spectrum();
  const auto read = [&meas]( const string &coefs ) -> vector<PeakDef> {
    stringstream csv( "Centroid,Net_Area,Net_Area,FWHM,ROI_Lower_Energy,ROI_Upper_Energy,Skew_Type,Skew_Coefficients\n"
                      "661.7,1000,40,1.5,650,670,CrystalBall," + coefs + "\n" );
    return PeakModel::csv_to_candidate_fit_peaks( meas, csv );
  };//read lambda

  BOOST_CHECK_THROW( read( "500 2" ), std::exception );
  BOOST_CHECK_THROW( read( "2 -3" ), std::exception );
  BOOST_CHECK_CLOSE( read( "2.5 1.05" ).at(0).coefficient( PeakDef::SkewPar0 ), 2.5, 1.0E-3 );
  
  const PeakDef peak = read( "" ).at( 0 );
  BOOST_CHECK( peak.skewType() == PeakDef::CrystalBall );
  BOOST_CHECK( PeakDef::is_valid_skew_value( PeakDef::CrystalBall, PeakDef::SkewPar0, peak.coefficient( PeakDef::SkewPar0 ) ) );
  BOOST_CHECK( PeakDef::is_valid_skew_value( PeakDef::CrystalBall, PeakDef::SkewPar1, peak.coefficient( PeakDef::SkewPar1 ) ) );
}//BOOST_AUTO_TEST_CASE( peakCsvSkewValues )


// The assistant, or an N42 file, can give a peak a label of more than one line
BOOST_AUTO_TEST_CASE( peakCsvLabelWithLineBreak )
{
  set_data_dir();
  const shared_ptr<const SpecUtils::Measurement> meas = make_flat_spectrum();

  for( const string label : { "two\nlines", "two\r\nlines", "behind Pb,\n3 cm thick" } )
  {
    BOOST_TEST_CONTEXT( "Label '" << label << "'" )
    {
      const shared_ptr<PeakDef> peak = make_shared<PeakDef>( 661.7, 1.0, 1000.0 );
      peak->continuum()->setType( PeakContinuum::Quadratic );
      peak->continuum()->setRange( 650.0, 670.0 );
      peak->continuum()->setParameters( 661.7, vector<double>{ 10.0, 0.01, 0.001 }, vector<double>{} );
      peak->setSkewType( PeakDef::Bortel );
      peak->set_coefficient( 0.5, PeakDef::SkewPar0 );
      peak->setUserLabel( label );

      stringstream csv;
      PeakModel::write_peak_csv( csv, "a.n42", PeakModel::PeakCsvType::Full, { peak, make_source_peak( 1332.5, 1.0, "Co60 1332.49 keV" ) }, meas );
      vector<PeakDef> peaks;
      BOOST_CHECK_NO_THROW( peaks = PeakModel::csv_to_candidate_fit_peaks( meas, csv ) );
      BOOST_CHECK_EQUAL( peaks.size(), size_t(2) );
      if( peaks.size() != 2 )
        continue;

      BOOST_CHECK( peaks[0].skewType() == PeakDef::Bortel );
      BOOST_CHECK( peaks[0].continuum()->type() == PeakContinuum::Quadratic );
      string read_label = peaks[0].userLabel(), expected = label;  //a space for the line break is fine too
      for( string * const txt : { &read_label, &expected } )
      {
        SpecUtils::ireplace_all( *txt, "\r\n", " " );
        SpecUtils::ireplace_all( *txt, "\n", " " );
      }
      BOOST_CHECK_EQUAL( read_label, expected );
      BOOST_CHECK_EQUAL( peaks[1].sourceName(), "Co60" );
    }//BOOST_TEST_CONTEXT
  }//for( loop over labels )
}//BOOST_AUTO_TEST_CASE( peakCsvLabelWithLineBreak )


// With a threshold for the shape of the peak, as the batch analysis uses, a ROI that goes to, or past, an end of the spectrum
//  is fit for every type of energy calibration
BOOST_AUTO_TEST_CASE( fitRoiToEndOfSpectrumWithThreshold )
{
  set_data_dir();

  const shared_ptr<const SpecUtils::Measurement> flat = make_flat_spectrum();  //0 to 3000 keV
  const shared_ptr<vector<float>> counts = make_shared<vector<float>>( *flat->gamma_counts() );
  for( size_t i = 0; i < counts->size(); ++i )
  {
    for( const double mean : { 6.0, 2996.0 } )
      (*counts)[i] += static_cast<float>( 5000.0/std::sqrt(2.0*3.14159265*4.0) * std::exp( -0.125*(i + 0.5 - mean)*(i + 0.5 - mean) ) );
  }
  const shared_ptr<SpecUtils::Measurement> poly_meas = make_shared<SpecUtils::Measurement>( *flat );
  poly_meas->set_gamma_counts( counts, 300.0f, 300.0f );
  const shared_ptr<SpecUtils::EnergyCalibration> cal = make_shared<SpecUtils::EnergyCalibration>();
  cal->set_lower_channel_energy( 3000, *flat->channel_energies() );
  const shared_ptr<SpecUtils::Measurement> edge_meas = make_shared<SpecUtils::Measurement>( *poly_meas );
  edge_meas->set_energy_calibration( cal );

  // {mean, ROI lower, ROI upper}; the shape is tested over +-2.5 sigma of the peak, or over all of the ROI for a step
  const vector<std::array<double,3>> rois{ {6.0,0.0,21.0}, {6.0,-10.0,21.0}, {2996.0,2981.0,3000.0}, {2996.0,2981.0,3010.0} };
  for( const std::array<double,3> &roi : rois )
  {
    for( const PeakContinuum::OffsetType type : { PeakContinuum::Linear, PeakContinuum::FlatStep } )
    {
      for( const shared_ptr<const SpecUtils::Measurement> &meas : { poly_meas, edge_meas } )
      {
        BOOST_TEST_CONTEXT( "ROI " << roi[1] << " to " << roi[2] << " keV, " << PeakContinuum::offset_type_str(type)
                            << ((meas == edge_meas) ? ", channel edges" : ", polynomial") )
        {
          PeakDef peak( roi[0], 2.0, 4000.0 );
          peak.continuum()->setRange( roi[1], roi[2] );
          peak.continuum()->setType( type );
          const vector<PeakDef> fit = fitPeaksInRange( 0.0, 3000.0, 0.0, 2.0, 1.0, { peak }, meas, {}, PeakFitUtils::CoarseResolutionType::High );
          BOOST_CHECK_EQUAL( fit.size(), 1 );
          if( fit.size() == 1 )
            BOOST_CHECK_CLOSE( fit[0].amplitude(), 5000.0, 1.0 );
        }//BOOST_TEST_CONTEXT
      }//for( loop over energy calibration types )
    }//for( loop over continuum types )
  }//for( loop over ROIs )
}//BOOST_AUTO_TEST_CASE( fitRoiToEndOfSpectrumWithThreshold )


// An ROI can reach the end of the spectrum, for every type of energy calibration
BOOST_AUTO_TEST_CASE( peakCsvRoiToEndOfSpectrum )
{
  set_data_dir();

  const shared_ptr<const SpecUtils::Measurement> poly_meas = make_flat_spectrum();
  const shared_ptr<SpecUtils::EnergyCalibration> cal = make_shared<SpecUtils::EnergyCalibration>();
  cal->set_lower_channel_energy( 3000, *poly_meas->channel_energies() );
  BOOST_REQUIRE( cal->type() == SpecUtils::EnergyCalType::LowerChannelEdge );
  const shared_ptr<SpecUtils::Measurement> edge_meas = make_shared<SpecUtils::Measurement>( *poly_meas );
  edge_meas->set_energy_calibration( cal );

  vector<double> pars[2];
  for( const shared_ptr<const SpecUtils::Measurement> &meas : { poly_meas, shared_ptr<const SpecUtils::Measurement>(edge_meas) } )
  {
    stringstream csv( "Centroid,Net_Area,FWHM,ROI_Lower_Energy,ROI_Upper_Energy\n"
                      "661.7,1000,1.5,655,668\n2990,1000,3,2980,3100\n" );
    vector<PeakDef> peaks;
    BOOST_CHECK_NO_THROW( peaks = PeakModel::csv_to_candidate_fit_peaks( meas, csv ) );
    BOOST_REQUIRE_EQUAL( peaks.size(), size_t(2) );
    BOOST_CHECK_CLOSE( peaks[1].upperX(), 3000.0, 1.0E-6 );
    pars[meas == edge_meas] = peaks[1].continuum()->parameters();
  }
  BOOST_REQUIRE( (pars[0].size() == 2) && (pars[1].size() == 2) );
  BOOST_CHECK_SMALL( pars[0][0] - pars[1][0], 1.0E-3 );
  BOOST_CHECK_SMALL( pars[0][1] - pars[1][1], 1.0E-3 );
}//BOOST_AUTO_TEST_CASE( peakCsvRoiToEndOfSpectrum )


// What a user can do to a peak must not stop the peaks of a SPE file from being read back
BOOST_AUTO_TEST_CASE( speKeepsPeaks )
{
  set_data_dir();

  const shared_ptr<const SpecUtils::Measurement> flat = make_flat_spectrum();
  const shared_ptr<SpecUtils::Measurement> meas = make_shared<SpecUtils::Measurement>( *flat );
  meas->set_sample_number( 1 );

  deque<shared_ptr<const PeakDef>> peaks;
  const auto add_peak = [&peaks]( const double mean, const double lower, const double upper, const string &label ) -> shared_ptr<PeakDef> {
    const shared_ptr<PeakDef> peak = make_shared<PeakDef>( mean, 1.0, 1000.0 );
    peak->setAmplitudeUncert( 40.0 );
    peak->continuum()->setType( PeakContinuum::Linear );
    peak->continuum()->setRange( lower, upper );
    peak->continuum()->setParameters( lower, vector<double>{ 10.0, 0.01 }, vector<double>{} );
    peak->setUserLabel( label );
    peak->setSkewType( PeakDef::Bortel );
    peaks.push_back( peak );
    return peak;
  };//add_peak lambda

  const string labels[] = { "Pu can 3\\B", "50/50\\mix", "ends in one\\", "Pu \"hot\" can", "a, \"b\"", "5\" can" };
  double mean = 200.0;
  for( const string &label : labels )
  {
    add_peak( mean, mean - 8.0, mean + 8.0, label );
    mean += 100.0;
  }
  add_peak( 971.0, 950.0, 970.0, "mean above ROI" );
  add_peak( 1049.0, 1050.0, 1070.0, "mean below ROI" );

  // 200 of the 2000 counts are the peak.  Such a peak is not Gaussian, so its FWHM is not kept.
  const shared_ptr<PeakDef> region = add_peak( 1500.0, 1400.0, 1600.0, "global continuum" );
  region->setSkewType( PeakDef::NoSkew );
  region->m_type = PeakDef::DataDefined;
  region->set_coefficient( 200.0, PeakDef::GaussAmplitude );
  region->set_uncertainty( 63.0, PeakDef::GaussAmplitude );
  region->continuum()->setType( PeakContinuum::External );
  region->continuum()->setExternalContinuum( flat );

  SpecMeas orig;
  orig.add_measurement( meas, true );
  orig.setPeaks( peaks, { 1 } );

  // A name that would make trouble in a CSV
  orig.set_filename( "/some/path/my,\"file\\1.n42" );

  stringstream spe;
  BOOST_REQUIRE( orig.write_iaea_spe( spe, { 1 }, set<int>{} ) );
  BOOST_CHECK_MESSAGE( spe.str().find( ",my--file-1.n42," ) != string::npos, "The CSV does not have the file name" );
  BOOST_CHECK( spe.str().find( "some/path" ) == string::npos );

  SpecMeas read;
  BOOST_REQUIRE( read.load_from_iaea( spe ) );
  for( const string &warning : read.parse_warnings() )
    BOOST_CHECK_MESSAGE( !SpecUtils::icontains( warning, "peak" ), warning );
  const shared_ptr<const deque<shared_ptr<const PeakDef>>> read_peaks
                                         = static_cast<const SpecMeas &>(read).peaks( read.sample_numbers() );
  BOOST_REQUIRE( read_peaks );
  BOOST_REQUIRE_EQUAL( read_peaks->size(), peaks.size() );

  for( size_t i = 0; i < peaks.size(); ++i )
  {
    const PeakDef &in = *peaks[i], &out = *(*read_peaks)[i];
    BOOST_CHECK_EQUAL( out.userLabel(), in.userLabel() );
    BOOST_CHECK_MESSAGE( out.type() == in.type(), in.userLabel() << ": type changed" );
    BOOST_CHECK_MESSAGE( out.skewType() == in.skewType(), in.userLabel() << ": skew type changed" );
    BOOST_CHECK_MESSAGE( out.continuum()->type() == in.continuum()->type(), in.userLabel() << ": continuum type changed" );
    BOOST_CHECK_CLOSE( out.mean(), in.mean(), 1.0E-3 );
    BOOST_CHECK_CLOSE( out.lowerX(), in.lowerX(), 1.0E-3 );
    BOOST_CHECK_CLOSE( out.upperX(), in.upperX(), 1.0E-3 );
    BOOST_CHECK_CLOSE( out.peakArea(), in.peakArea(), 0.1 );
    BOOST_CHECK_CLOSE( out.peakAreaUncert(), in.peakAreaUncert(), 0.1 );
  }//for( size_t i = 0; i < peaks.size(); ++i )

  // The CSV does not have the global continuum, so it is estimated again
  const shared_ptr<const SpecUtils::Measurement> global_cont = read_peaks->back()->continuum()->externalContinuum();
  BOOST_REQUIRE( global_cont );
  BOOST_CHECK_CLOSE( global_cont->gamma_integral( 1400.0f, 1600.0f ), 2000.0, 0.1 );
}//BOOST_AUTO_TEST_CASE( speKeepsPeaks )


// A label with a line break (e.g. from an N42 file, or the assistant) does not make the peaks of an SPE or CSV file unreadable;
//  the line break may become a space.
BOOST_AUTO_TEST_CASE( labelsWithLineBreaks )
{
  set_data_dir();

  const shared_ptr<const SpecUtils::Measurement> flat = make_flat_spectrum();
  const auto one_line = []( string label ) -> string {
    for( const char * const eol : { "\r\n", "\n", "\r" } )
      SpecUtils::ireplace_all( label, eol, " " );
    return label;
  };

  const string all_labels[] = { "two\nlines", "two\n3 lines", "first\r\n-7, \"x\"\r\nlast" };
  for( const string &label : all_labels )
  {
    BOOST_TEST_CONTEXT( "Label '" << one_line( label ) << "'" )
    {
      deque<shared_ptr<const PeakDef>> peaks;
      for( const double mean : { 200.0, 300.0, 400.0 } )
      {
        const shared_ptr<PeakDef> peak = make_shared<PeakDef>( mean, 1.0, 1000.0 );
        peak->setAmplitudeUncert( 40.0 );
        peak->continuum()->setType( PeakContinuum::Quadratic );
        peak->continuum()->setRange( mean - 8.0, mean + 8.0 );
        peak->continuum()->setParameters( mean, vector<double>{ 10.0, 0.01, 0.0 }, vector<double>{} );
        peak->setUserLabel( (mean == 300.0) ? label : string("plain") );
        peak->setSkewType( PeakDef::Bortel );
        peaks.push_back( peak );
      }

      const auto check_peaks = [&]( const vector<shared_ptr<const PeakDef>> &read ){
        BOOST_REQUIRE_EQUAL( read.size(), peaks.size() );
        for( size_t i = 0; i < peaks.size(); ++i )
        {
          BOOST_CHECK_EQUAL( one_line( read[i]->userLabel() ), one_line( peaks[i]->userLabel() ) );
          BOOST_CHECK_CLOSE( read[i]->mean(), peaks[i]->mean(), 1.0E-3 );
          BOOST_CHECK( read[i]->skewType() == PeakDef::Bortel );
          BOOST_CHECK( read[i]->continuum()->type() == PeakContinuum::Quadratic );
        }
      };//check_peaks

      stringstream csv;
      PeakModel::write_peak_csv( csv, "file.n42", PeakModel::PeakCsvType::Full, peaks, flat );
      vector<shared_ptr<const PeakDef>> csv_peaks;
      BOOST_CHECK_NO_THROW( for( const PeakDef &p : PeakModel::csv_to_candidate_fit_peaks( flat, csv ) )
                              csv_peaks.push_back( make_shared<PeakDef>( p ) ) );
      check_peaks( csv_peaks );

      const shared_ptr<SpecUtils::Measurement> meas = make_shared<SpecUtils::Measurement>( *flat );
      meas->set_sample_number( 1 );
      SpecMeas orig;
      orig.add_measurement( meas, true );
      orig.setPeaks( peaks, { 1 } );
      stringstream spe;
      BOOST_REQUIRE( orig.write_iaea_spe( spe, { 1 }, set<int>{} ) );
      SpecMeas read;
      BOOST_REQUIRE( read.load_from_iaea( spe ) );
      for( const string &warning : read.parse_warnings() )
        BOOST_CHECK_MESSAGE( !SpecUtils::icontains( warning, "peak" ), warning );
      const shared_ptr<const deque<shared_ptr<const PeakDef>>> spe_peaks
                                         = static_cast<const SpecMeas &>(read).peaks( read.sample_numbers() );
      BOOST_REQUIRE( spe_peaks );
      check_peaks( { begin(*spe_peaks), end(*spe_peaks) } );
    }//BOOST_TEST_CONTEXT
  }//for( const string &label : all_labels )
}//BOOST_AUTO_TEST_CASE( labelsWithLineBreaks )


// The peaks that are fit when the user lets go of the edge of a ROI are the ones to keep, also for the background.
BOOST_FIXTURE_TEST_CASE( dragBackgroundRoiEdge, SessionFixture )
{
  display_channel_edge_spectrum();
  const shared_ptr<SpecMeas> background = make_shared<SpecMeas>();
  background->uniqueCopyContents( *m_interspec->measurment( SpecUtils::SpectrumType::Foreground ) );
  m_interspec->setSpectrum( background, { 1 }, SpecUtils::SpectrumType::Background, {} );

  D3SpectrumDisplayDiv * const chart = find_chart();

  for( const SpecUtils::SpectrumType type : { SpecUtils::SpectrumType::Foreground, SpecUtils::SpectrumType::Background } )
  {
    // The peak has 5000 counts
    const shared_ptr<PeakDef> peak = make_shared<PeakDef>( 1000.0, 2.0, 4000.0 );
    peak->continuum()->setRange( 985.0, 1015.0 );
    peak->continuum()->calc_linear_continuum_eqn( m_interspec->displayedHistogram( type ), 1000.0, 985.0, 1015.0, 3, 3 );
    m_interspec->peakModel()->setPeaks( { peak }, type );

    const bool is_back = (type == SpecUtils::SpectrumType::Background);
    chart->performExistingRoiEdgeDragWork( 985.0, 1020.0, 100.0, 985.0, (is_back ? "BACKGROUND" : "FOREGROUND"), true );

    const shared_ptr<const deque<shared_ptr<const PeakDef>>> peaks = m_interspec->peakModel()->peaks( type );
    BOOST_REQUIRE( peaks && (peaks->size() == 1) );
    BOOST_CHECK_CLOSE( peaks->front()->amplitude(), 5000.0, 2.0 );
    BOOST_CHECK_CLOSE( peaks->front()->upperX(), 1020.0, 0.1 );
  }
}//BOOST_FIXTURE_TEST_CASE( dragBackgroundRoiEdge, SessionFixture )


// Fitting the peaks of a background, or secondary, by dragging on the chart, goes by the detector it is from, if this is another kind than
//  that of the foreground; and so does the search for its peaks when it is opened.
BOOST_FIXTURE_TEST_CASE( dragForOtherDetector, SessionFixture )
{
  // The lines have 5000 counts
  const vector<double> lines{ 300.0, 600.0, 900.0 };
  const auto sigma_at = []( const bool is_hpge, const double energy ) -> double { return is_hpge ? 0.7 : 0.03*std::sqrt(energy*661.0); };
  const auto make_spec = [&]( const bool is_hpge ) -> shared_ptr<SpecMeas> {
    const size_t nchannel = is_hpge ? 4096 : 1024;
    const double width = 1638.4 / nchannel;
    const shared_ptr<vector<float>> counts = make_shared<vector<float>>( nchannel, static_cast<float>(10.0*width) );
    for( const double line : lines )
    {
      const double sigma = sigma_at( is_hpge, line );
      for( size_t i = 0; i < nchannel; ++i )
      {
        const double x = (width*(i + 0.5) - line) / sigma;
        (*counts)[i] += static_cast<float>( 5000.0*width/(sigma*std::sqrt(2.0*3.14159265)) * std::exp( -0.5*x*x ) );
      }
    }//for( const double line : lines )

    const shared_ptr<SpecUtils::EnergyCalibration> cal = make_shared<SpecUtils::EnergyCalibration>();
    cal->set_polynomial( nchannel, { 0.0f, static_cast<float>(width) }, {} );
    const shared_ptr<SpecUtils::Measurement> meas = make_shared<SpecUtils::Measurement>();
    meas->set_gamma_counts( counts, 300.0f, 300.0f );
    meas->set_energy_calibration( cal );
    meas->set_sample_number( 1 );
    const shared_ptr<SpecMeas> spec = make_shared<SpecMeas>();
    spec->add_measurement( meas, true );
    spec->set_detector_type( is_hpge ? SpecUtils::DetectorType::DetectiveEx : SpecUtils::DetectorType::IdentiFinderNG );
    return spec;
  };//make_spec

  D3SpectrumDisplayDiv * const chart = find_chart();
  const shared_ptr<PeakModel> model = m_interspec->peakModel();

  for( const bool is_hpge : { true, false } )
  {
    for( const SpecUtils::SpectrumType type : { SpecUtils::SpectrumType::Background, SpecUtils::SpectrumType::SecondForeground } )
    {
      for( const bool with_drf : { false, true } )
      {
        BOOST_TEST_CONTEXT( (is_hpge ? "HPGe" : "NaI") << " spectrum, type " << static_cast<int>(type) << ", foreground of the other kind"
                            << (with_drf ? " with" : " without") << " a detector response" )
        {
          const shared_ptr<SpecMeas> fore = make_spec( !is_hpge );
          m_interspec->setSpectrum( fore, { 1 }, SpecUtils::SpectrumType::Foreground, {} );
          if( with_drf )
          {
            const shared_ptr<DetectorPeakResponse> drf = make_shared<DetectorPeakResponse>( is_hpge ? *DetectorPeakResponse::getGenericNaIDetector()
                                                                                                    : *DetectorPeakResponse::getGenericHPGeDetector() );
            // The user has set that the width of the peaks is not fit, but is that of the detector
            const shared_ptr<PeakFitDetPrefs> prefs = make_shared<PeakFitDetPrefs>( *fore->peakFitDetPrefs() );
            prefs->m_fwhm_method = PeakFitDetPrefs::FwhmMethod::DetFwhm;
            fore->setPeakFitDetPrefs( prefs );
            drf->setPeakFitDetPrefs( prefs );
            fore->setDetector( drf );
          }
          const shared_ptr<SpecMeas> other = make_spec( is_hpge );
          m_interspec->setSpectrum( other, { 1 }, type, {} );
          const shared_ptr<const SpecUtils::Measurement> data = m_interspec->displayedHistogram( type );

          const double line = 600.0, sigma = sigma_at( is_hpge, line );
          const auto check_peak = [&]( const string &what ){
            const shared_ptr<const deque<shared_ptr<const PeakDef>>> peaks = model->peaks( type );
            BOOST_REQUIRE_MESSAGE( peaks && (peaks->size() == 1), "There is no peak after " << what );
            const PeakDef &p = *peaks->front();
            BOOST_TEST_MESSAGE( (is_hpge ? "HPGe, " : "NaI, ") << what << ": at " << p.mean() << " keV, FWHM " << p.fwhm() << " keV, area " << p.peakArea() );
            BOOST_CHECK_MESSAGE( fabs( p.fwhm() - 2.35482*sigma ) < 0.05*2.35482*sigma, "FWHM is " << p.fwhm() << " keV after " << what );
            BOOST_CHECK_MESSAGE( fabs( p.peakArea() - 5000.0 ) < 150.0, "Area is " << p.peakArea() << " after " << what );
          };//check_peak

          // Drag out a new region
          model->setPeaks( deque<shared_ptr<const PeakDef>>{}, type );
          chart->performDragCreateRoiWork( line - 5.0*sigma, line + 5.0*sigma, -1, true, -1.0, -1.0, type );
          size_t num_waits = 0;
          run_posted( [&](){ return (++num_waits > 100) || !model->peaks( type )->empty(); } );
          BOOST_CHECK_EQUAL( model->peaks( type )->size(), size_t(1) );
          if( model->peaks( type )->size() == 1 )
            check_peak( "dragging out a region" );

          // Drag the edge of a region, or erase a part of it; the peak that is there is not quite right
          for( const bool erase : { false, true } )
          {
            const shared_ptr<PeakDef> peak = make_shared<PeakDef>( line, 0.9*sigma, 4000.0 );
            peak->continuum()->setRange( line - 5.0*sigma, line + 5.0*sigma );
            peak->continuum()->calc_linear_continuum_eqn( data, line, line - 5.0*sigma, line + 5.0*sigma, 3, 3 );
            model->setPeaks( deque<shared_ptr<const PeakDef>>{ peak }, type );
            if( erase )
              m_interspec->excludePeaksFromRange( line + 4.0*sigma, line + 6.0*sigma, type );
            else
              chart->performExistingRoiEdgeDragWork( line - 5.0*sigma, line + 6.0*sigma, 100.0, line - 5.0*sigma,
                                          ((type == SpecUtils::SpectrumType::Background) ? "BACKGROUND" : "SECONDARY"), true );
            check_peak( erase ? "erasing a part of the region" : "dragging the edge of the region" );
          }//for( const bool erase : { false, true } )

          if( type == SpecUtils::SpectrumType::Background )
          {
            // As the app does when a file is opened
            m_interspec->searchForHintPeaks( other, { 1 }, data, nullptr );
            BOOST_REQUIRE( run_posted( [&other](){ return !!other->automatedSearchPeaks( { 1 } ); } ) );
            const shared_ptr<const deque<shared_ptr<const PeakDef>>> found = other->automatedSearchPeaks( { 1 } );
            for( const double mean : lines )
            {
              const auto pos = std::find_if( begin(*found), end(*found), [mean]( const shared_ptr<const PeakDef> &p ){ return fabs(p->mean() - mean) < 1.0; } );
              BOOST_CHECK_MESSAGE( (pos != end(*found)) && (fabs((*pos)->peakArea() - 5000.0) < 250.0), "The search did not find the line at " << mean << " keV" );
            }
          }//if( type == SpecUtils::SpectrumType::Background )

#if( ALLOW_USE_LEGACY_ROI_CONTINUUM_RULES )
          // Which rules to use for the regions is a choice of the user, and not for a detector
          const shared_ptr<PeakFitDetPrefs> legacy = make_shared<PeakFitDetPrefs>( *fore->peakFitDetPrefs() );
          legacy->m_legacy_roi_rules = true;
          fore->setPeakFitDetPrefs( legacy );
          const shared_ptr<const PeakFitDetPrefs> used = PeakSearchGuiUtils::displayed_peak_fit_prefs( m_interspec, type );
          BOOST_REQUIRE( used );
          BOOST_CHECK( used->m_legacy_roi_rules && (used->m_det_type != legacy->m_det_type) );
#endif
        }//BOOST_TEST_CONTEXT
      }//for( const bool with_drf : { false, true } )
    }//for( loop over types of spectra )
  }//for( const bool is_hpge : { true, false } )
}//BOOST_FIXTURE_TEST_CASE( dragForOtherDetector, SessionFixture )


// A color is written as it is into the JavaScript and CSS of the app, so a file must not be able to put script in it.
BOOST_AUTO_TEST_CASE( colorsFromFiles )
{
  set_data_dir();

  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
  const string script = "red\"}]}]}]);alert(1);//";

  PeakDef peak( 661.66, 1.0, 1000.0 );
  peak.continuum()->setRange( 655.0, 668.0 );
  PeakModel::setNuclideXrayReaction( peak, "Cs137 661.657 keV", 4.0 );
  BOOST_REQUIRE( peak.parentNuclide() == db->nuclide( "Cs137" ) );

  // A peak in a N42 file, or saved state
  const auto from_xml = [&peak]( const string &color ) -> string {
    peak.setLineColor( Wt::WColor( Wt::WString::fromUTF8(color) ) );

    rapidxml::xml_document<char> doc;
    rapidxml::xml_node<char> * const peaks_node = doc.allocate_node( rapidxml::node_element, "Peaks" );
    doc.append_node( peaks_node );
    map<shared_ptr<PeakContinuum>,int> continuums;
    rapidxml::xml_node<char> * const peak_node = peak.toXml( peaks_node, peaks_node, continuums );

    map<int,shared_ptr<PeakContinuum>> continuum_ids;
    for( const auto &c : continuums )
      continuum_ids[c.second] = c.first;
    PeakDef read;
    read.fromXml( peak_node, continuum_ids );
    BOOST_CHECK( read.parentNuclide() == peak.parentNuclide() );
    return read.lineColor().isDefault() ? string() : read.lineColor().cssText( false );
  };
  for( const string color : { "red", "#aabbcc", "rgb(1,2,3)", "rgba(1, 2, 3, 0.5)" } )
    BOOST_CHECK_EQUAL( from_xml( color ), color );
  BOOST_CHECK_EQUAL( from_xml( script ), "" );

  // Reference lines, in a saved state
  const auto from_ref_line = []( const string &color ) -> string {
    RefLineInput input;
    input.m_input_txt = "Cs137";
    input.m_color = Wt::WColor( Wt::WString::fromUTF8(color) );
    rapidxml::xml_document<char> doc;
    rapidxml::xml_node<char> * const parent = doc.allocate_node( rapidxml::node_element, "Parent" );
    doc.append_node( parent );
    input.serialize( parent );
    RefLineInput read;
    read.deSerialize( parent->first_node() );
    BOOST_CHECK_EQUAL( read.m_input_txt, "Cs137" );
    return read.m_color.isDefault() ? string() : read.m_color.cssText( false );
  };
  BOOST_CHECK_EQUAL( from_ref_line( "#aabbcc" ), "#aabbcc" );
  BOOST_CHECK_EQUAL( from_ref_line( script ), "" );

  // A peak CSV file
  const shared_ptr<const SpecUtils::Measurement> meas = make_flat_spectrum();
  for( const string color : { string("#aabbcc"), string("<script>alert(1)</script>") } )
  {
    stringstream csv( "Centroid,Net_Area,FWHM,ROI_Lower_Energy,ROI_Upper_Energy,Color\r\n"
                      "661.66,1000,2.35,655,668," + color + "\r\n" );
    const vector<PeakDef> peaks = PeakModel::csv_to_candidate_fit_peaks( meas, csv );
    BOOST_REQUIRE_EQUAL( peaks.size(), 1 );
    BOOST_CHECK_EQUAL( peaks[0].lineColor().isDefault(), (color[0] != '#') );
  }

  // The JSON of the relative efficiency chart stays valid, whatever the color is.
  for( const string color : { string("#aabbcc"), script } )
  {
    peak.setLineColor( Wt::WColor( Wt::WString::fromUTF8(color) ) );

    RelActCalcAuto::RelActAutoSolution::ObsEff eff;
    eff.energy = 661.66;
    eff.observed_efficiency = 0.5;
    eff.observed_efficiency_uncert = 0.01;
    eff.curve_num_sigma_significance = 100.0;
    eff.within_roi = true;
    eff.fit_peaks = { peak };

    RelActCalcAuto::NuclideRelAct act;
    act.source = db->nuclide( "Cs137" );
    act.rel_activity = 10.0;

    RelEffChart::ReCurveInfo info;
    info.obs_eff_data = { eff };
    info.rel_acts = { act };

    const string json_txt = RelEffChart::jsonForData( vector<RelEffChart::ReCurveInfo>{ info } );
    nlohmann::json json;
    BOOST_REQUIRE_NO_THROW( json = nlohmann::json::parse( json_txt ) );
    const nlohmann::json &src = json.at(0).at("data_vals").at(0).at("nuc_info").at(0);
    BOOST_CHECK_EQUAL( src.at("nuc").get<string>(), "Cs137" );
    BOOST_CHECK_EQUAL( src.at("color").get<string>(), color );
    BOOST_CHECK_CLOSE( src.at("rel_act").get<double>(), 10.0, 0.001 );
  }//for( loop over colors )
}//BOOST_AUTO_TEST_CASE( colorsFromFiles )


// Tools clear their peaks without first checking if they have a spectrum; this used to throw, which ended
//  the users session when the Detection Confidence Tool was opened with no spectrum loaded.
BOOST_AUTO_TEST_CASE( removeAllPeaksWithoutSpectrum )
{
  const shared_ptr<PeakModel> model = PeakModel::create();
  BOOST_CHECK_NO_THROW( model->removeAllPeaks() );
  BOOST_CHECK_EQUAL( model->npeaks(), 0 );
}//BOOST_AUTO_TEST_CASE( removeAllPeaksWithoutSpectrum )
