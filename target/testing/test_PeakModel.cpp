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

#include <cmath>
#include <deque>
#include <memory>
#include <string>
#include <vector>
#include <sstream>

//#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE PeakModel_suite
//#include <boost/test/unit_test.hpp>
#include <boost/test/included/unit_test.hpp>

#include "SandiaDecay/SandiaDecay.h"

#include "SpecUtils/SpecFile.h"
#include "SpecUtils/Filesystem.h"
#include "SpecUtils/StringAlgo.h"
#include "SpecUtils/EnergyCalibration.h"

#include "InterSpec/PeakDef.h"
#include "InterSpec/InterSpec.h"
#include "InterSpec/PeakModel.h"
#include "InterSpec/DecayDataBaseServer.h"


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


/** A flat spectrum, 1 keV per channel over [0,3000] keV, to read peak CSVs against. */
shared_ptr<const SpecUtils::Measurement> make_flat_spectrum()
{
  const size_t nchannel = 3000;
  const shared_ptr<SpecUtils::EnergyCalibration> cal = make_shared<SpecUtils::EnergyCalibration>();
  cal->set_polynomial( nchannel, { 0.0f, 1.0f }, {} );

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


// Tools clear their peaks without first checking if they have a spectrum; this used to throw, which ended
//  the users session when the Detection Confidence Tool was opened with no spectrum loaded.
BOOST_AUTO_TEST_CASE( removeAllPeaksWithoutSpectrum )
{
  const shared_ptr<PeakModel> model = PeakModel::create();
  BOOST_CHECK_NO_THROW( model->removeAllPeaks() );
  BOOST_CHECK_EQUAL( model->npeaks(), 0 );
}//BOOST_AUTO_TEST_CASE( removeAllPeaksWithoutSpectrum )
