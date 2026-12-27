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
#include <cmath>
#include <deque>
#include <memory>
#include <string>
#include <vector>
#include <sstream>

#define BOOST_TEST_MODULE PeakDefSumPeak_suite
#include <boost/test/included/unit_test.hpp>

#include "rapidxml/rapidxml.hpp"
#include "rapidxml/rapidxml_print.hpp"

#include "SandiaDecay/SandiaDecay.h"

#include "SpecUtils/SpecFile.h"
#include "SpecUtils/Filesystem.h"
#include "SpecUtils/StringAlgo.h"
#include "SpecUtils/EnergyCalibration.h"

#include "InterSpec/PeakDef.h"
#include "InterSpec/InterSpec.h"
#include "InterSpec/PeakModel.h"
#include "InterSpec/SumPeakUtils.h"
#include "InterSpec/ReactionGamma.h"
#include "InterSpec/DecayDataBaseServer.h"

using namespace std;

namespace
{
void set_data_dir()
{
  static bool s_have_set = false;
  if( s_have_set )
    return;
  s_have_set = true;

  const int argc = boost::unit_test::framework::master_test_suite().argc;
  char ** const argv = boost::unit_test::framework::master_test_suite().argv;

  string datadir;
  for( int i = 1; i < argc; ++i )
  {
    const string arg = argv[i];
    if( SpecUtils::istarts_with( arg, "--datadir=" ) )
      datadir = arg.substr( 10 );
  }

  if( datadir.empty() )
  {
    for( const char *d : { "data", "../data", "../../data", "../../../data" } )
    {
      if( SpecUtils::is_file( SpecUtils::append_path(d, "sandia.reactiongamma.xml") ) )
      {
        datadir = d;
        break;
      }
    }
  }//if( datadir.empty() )

  BOOST_REQUIRE_NO_THROW( InterSpec::setStaticDataDirectory( datadir ) );
  BOOST_REQUIRE( DecayDataBaseServer::database()->nuclide( "Co60" ) );
}//set_data_dir()


shared_ptr<const SpecUtils::Measurement> make_flat_spectrum( const float live_time = 300.0f,
                                                             const float real_time = 300.0f )
{
  const size_t nchannel = 3000;
  const shared_ptr<SpecUtils::EnergyCalibration> cal = make_shared<SpecUtils::EnergyCalibration>();
  cal->set_polynomial( nchannel, { 0.0f, 1.0f }, {} );

  const shared_ptr<SpecUtils::Measurement> meas = make_shared<SpecUtils::Measurement>();
  meas->set_gamma_counts( make_shared<vector<float>>( nchannel, 10.0f ), live_time, real_time );
  meas->set_energy_calibration( cal );
  return meas;
}//make_flat_spectrum()


PeakDef make_peak( const double mean, const double area, const double fwhm = 1.5 )
{
  PeakDef peak( mean, fwhm/2.35482, area );
  peak.setAmplitudeUncert( std::sqrt( area ) );
  peak.continuum()->setRange( mean - 5.0*fwhm, mean + 5.0*fwhm );
  return peak;
}


/** Serializes `peak` to XML and reads it back; if `strip_sum_node`, the `<SumPeak>` element is
 removed first, as an earlier InterSpec, which does not know it, would see the file. */
PeakDef xml_round_trip( const PeakDef &peak, const bool strip_sum_node = false, string *xml_out = nullptr )
{
  rapidxml::xml_document<char> doc;
  rapidxml::xml_node<char> * const root = doc.allocate_node( rapidxml::node_element, "Root" );
  doc.append_node( root );

  map<shared_ptr<PeakContinuum>,int> continuums;
  rapidxml::xml_node<char> * const peak_node = peak.toXml( root, root, continuums );
  BOOST_REQUIRE( peak_node );

  if( strip_sum_node )
  {
    rapidxml::xml_node<char> * const sum_node = peak_node->first_node( "SumPeak" );
    BOOST_REQUIRE( sum_node );
    peak_node->remove_node( sum_node );
  }

  if( xml_out )
  {
    xml_out->clear();
    rapidxml::print( std::back_inserter(*xml_out), doc, 0 );
  }

  map<int,shared_ptr<PeakContinuum>> id_to_continuum;
  for( const rapidxml::xml_node<char> *cont_node = root->first_node( "PeakContinuum" ); cont_node;
       cont_node = cont_node->next_sibling( "PeakContinuum" ) )
  {
    int id = -1;
    shared_ptr<PeakContinuum> cont = make_shared<PeakContinuum>();
    cont->fromXml( cont_node, id );
    id_to_continuum[id] = cont;
  }

  PeakDef read;
  read.fromXml( peak_node, id_to_continuum );
  return read;
}//xml_round_trip(...)
}//namespace


BOOST_AUTO_TEST_CASE( SumPeakBasics )
{
  set_data_dir();
  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
  const SandiaDecay::Nuclide * const co60 = db->nuclide( "Co60" );

  PeakDef peak = make_peak( 2505.7, 50.0 );
  BOOST_CHECK( !peak.isSumPeak() );
  BOOST_CHECK( !peak.hasSourceGammaAssigned() );

  peak.setSumPeak( 1332.492f, 1173.228f, co60 );
  BOOST_CHECK( peak.isSumPeak() );
  BOOST_CHECK( peak.hasSourceGammaAssigned() );
  BOOST_CHECK( peak.sourceGammaType() == PeakDef::SumPeak );
  BOOST_CHECK_CLOSE( peak.sumPeakEnergies()[0], 1173.228, 1.0E-4 );  //sorted
  BOOST_CHECK_CLOSE( peak.sumPeakEnergies()[1], 1332.492, 1.0E-4 );
  BOOST_CHECK_CLOSE( peak.gammaParticleEnergy(), 2505.72, 1.0E-4 );
  BOOST_CHECK( peak.sumPeakNuclide() == co60 );
  BOOST_CHECK_EQUAL( peak.sourceName(), "Co60" );

  // The label is not the peak's source: nothing that fits/calibrates on a nuclide sees it.
  BOOST_CHECK( !peak.parentNuclide() );
  BOOST_CHECK( !peak.nuclearTransition() );
  BOOST_CHECK( !peak.decayParticle() );
  BOOST_CHECK( !peak.xrayElement() );
  BOOST_CHECK( !peak.reaction() );

  peak.useForShieldingSourceFit( true );
  peak.useForEnergyCalibration( true );
  peak.useForManualRelEff( true );
  BOOST_CHECK( !peak.useForShieldingSourceFit() );
  BOOST_CHECK( peak.useForShieldingSourceFitAsSumPeak() );
  BOOST_CHECK( !peak.useForEnergyCalibration() );
  BOOST_CHECK( !peak.useForManualRelEff() );

  // Setting another source clears the sum peak
  PeakDef other = peak;
  other.setXray( db->element( "Pb" ), 74.97f );
  BOOST_CHECK( !other.isSumPeak() );
  BOOST_CHECK( other.sumPeakEnergies()[0] == 0.0f );

  other = peak;
  other.clearSources();
  BOOST_CHECK( !other.isSumPeak() && !other.hasSourceGammaAssigned() );

  // setNuclearTransition / setReaction refuse the SumPeak type
  BOOST_CHECK_THROW( other.setNuclearTransition( co60, nullptr, -1, PeakDef::SumPeak ), std::exception );

  // At most one label, positive energies
  BOOST_CHECK_THROW( other.setSumPeak( 0.0f, 100.0f ), std::exception );
  BOOST_CHECK_THROW( other.setSumPeak( 50.0f, 100.0f, co60, db->element( "Pb" ) ), std::exception );

  // Copying user options carries the sum peak
  PeakDef child = make_peak( 2505.9, 55.0 );
  child.inheritUserSelectedOptions( peak, false );
  BOOST_CHECK( child.isSumPeak() );
  BOOST_CHECK( child.sumPeakNuclide() == co60 );
  BOOST_CHECK( child.useForShieldingSourceFitAsSumPeak() );
  BOOST_CHECK( peak == peak );
  BOOST_CHECK( !(child == make_peak( 2505.9, 55.0 )) );
}//SumPeakBasics


BOOST_AUTO_TEST_CASE( SumPeakXmlRoundTrip )
{
  set_data_dir();
  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();

  vector<PeakDef> peaks;
  {
    PeakDef p = make_peak( 2505.7, 50.0 );
    p.setSumPeak( 1173.228f, 1332.492f, db->nuclide( "Co60" ) );
    p.useForShieldingSourceFit( true );
    peaks.push_back( p );
  }
  {
    PeakDef p = make_peak( 2122.5, 20.0 );
    p.setSumPeak( 661.657f, 1460.82f );   //no label: a random sum of two sources
    peaks.push_back( p );
  }
  {
    PeakDef p = make_peak( 149.9, 20.0 );
    p.setSumPeak( 74.97f, 74.97f, nullptr, db->element( "Pb" ) );
    peaks.push_back( p );
  }

  for( const PeakDef &orig : peaks )
  {
    string xml;
    const PeakDef read = xml_round_trip( orig, false, &xml );
    BOOST_CHECK_MESSAGE( SpecUtils::icontains( xml, "<SumPeak>" ), "No <SumPeak> in: " << xml );
#if( PERFORM_DEVELOPER_CHECKS )
    BOOST_CHECK_NO_THROW( PeakDef::equalEnough( orig, read ) );
#endif
    BOOST_CHECK( read.isSumPeak() );
    BOOST_CHECK_CLOSE( read.gammaParticleEnergy(), orig.gammaParticleEnergy(), 1.0E-4 );
    BOOST_CHECK_EQUAL( read.sourceName(), orig.sourceName() );
    BOOST_CHECK_EQUAL( read.useForShieldingSourceFitAsSumPeak(), orig.useForShieldingSourceFitAsSumPeak() );

    // What an earlier InterSpec sees: just a peak without a source.
    const PeakDef old_read = xml_round_trip( orig, true );
    BOOST_CHECK( !old_read.hasSourceGammaAssigned() );
    BOOST_CHECK( old_read.sourceGammaType() == PeakDef::NormalGamma );
    BOOST_CHECK_CLOSE( old_read.mean(), orig.mean(), 1.0E-4 );
  }//for( const PeakDef &orig : peaks )
}//SumPeakXmlRoundTrip


BOOST_AUTO_TEST_CASE( SumPeakJson )
{
  set_data_dir();
  PeakDef p = make_peak( 2505.7, 50.0 );
  p.setSumPeak( 1173.228f, 1332.492f, DecayDataBaseServer::database()->nuclide( "Co60" ) );

  const vector<shared_ptr<const PeakDef>> peaks{ make_shared<const PeakDef>( p ) };
  const string json = PeakDef::gaus_peaks_to_json( peaks, make_flat_spectrum(), Wt::WColor(), -1 );
  BOOST_CHECK_MESSAGE( SpecUtils::icontains( json, "\"sum\":{" ), json );
  BOOST_CHECK_MESSAGE( SpecUtils::icontains( json, "\"energies\":[" ), json );
  BOOST_CHECK_MESSAGE( SpecUtils::icontains( json, "\"type\":\"sum\"" ), json );
}//SumPeakJson


// The peaks of a background or secondary spectrum are drawn faintly, whichever way their color is written.
BOOST_AUTO_TEST_CASE( FaintPeakColors )
{
  set_data_dir();

  const vector<pair<string,string>> color_rgb{
    { "rgb(1, 2, 3)", "1,2,3" }, { "rgba(1, 2, 3, 0.9)", "1,2,3" }, { "#010203", "1,2,3" }, { "red", "255,0,0" },
    { "black", "0,0,0" }, { "rgb(0, 0, 0)", "0,0,0" },
    { "darkred", "139,0,0" }, { "Yellow", "255,255,0" }, { "hsl(210, 50%, 40%)", "51,102,153" },
    { "#000000", "0,0,0" }, { "#000", "0,0,0" }, { "rgb(1 2 3)", "1,2,3" }
  };

  for( const pair<string,string> &color : color_rgb )
  {
    PeakDef p = make_peak( 661.7, 50.0 );
    p.setLineColor( Wt::WColor( color.first ) );
    const vector<shared_ptr<const PeakDef>> peaks{ make_shared<const PeakDef>( p ) };
    const auto line_color = [&peaks]( const int alpha ) -> string {
      const string json = PeakDef::gaus_peaks_to_json( peaks, make_flat_spectrum(), Wt::WColor(), alpha );
      const string key = "\"lineColor\":\"";
      const size_t pos = json.find( key );
      BOOST_REQUIRE_MESSAGE( pos != string::npos, "No color in " << json );
      return json.substr( pos + key.size(), json.find( '"', pos + key.size() ) - pos - key.size() );
    };//line_color

    BOOST_CHECK_EQUAL( line_color( 255 ), color.first );  // of the foreground
    const string faint = line_color( 55 );
    BOOST_CHECK_MESSAGE( SpecUtils::starts_with( faint, ("rgba(" + color.second + ",0.2").c_str() ),
                         "'" << color.first << "' gives '" << faint << "'" );
  }//for( loop over ways to write a color )
}//FaintPeakColors


BOOST_AUTO_TEST_CASE( SumPeakUserInput )
{
  set_data_dir();

  struct Case
  {
    string input;
    bool ok;
    float e1, e2;
    string label;
  };

  const vector<Case> cases{
    { "Co60 1173.23+1332.49 keV",       true,  1173.23f, 1332.49f, "Co60" },
    { "cascade sum 356.01 + 80.99",     true,  80.99f,   356.01f,  "" },
    { "Sum 0.662 + 0.662 MeV",          true,  662.0f,   662.0f,   "" },
    { "Pb xray 74.97+74.97 keV",        true,  74.97f,   74.97f,   "Pb xray" },
    { "random-sum 661.66keV+1460.8keV", true,  661.66f,  1460.8f,  "" },
    { "Co60 1332.49 keV",               false, 0.0f,     0.0f,     "" },
    { "Co60+Cs137",                     false, 0.0f,     0.0f,     "" }
  };

  for( const Case &c : cases )
  {
    string txt = c.input;
    float e1 = 0.0f, e2 = 0.0f;
    const bool ok = PeakDef::sumPeakFromUserInput( txt, e1, e2 );
    BOOST_CHECK_MESSAGE( ok == c.ok, "'" << c.input << "' parsed " << ok );
    if( !ok || !c.ok )
    {
      if( !ok )
        BOOST_CHECK_EQUAL( txt, c.input );
      continue;
    }

    BOOST_CHECK_CLOSE( e1, c.e1, 1.0E-3 );
    BOOST_CHECK_CLOSE( e2, c.e2, 1.0E-3 );
    BOOST_CHECK_MESSAGE( SpecUtils::iequals_ascii( txt, c.label ), "'" << c.input << "' left label '" << txt << "'" );
  }//for( const Case &c : cases )

  // "cascade sum" must not be taken as a double escape peak ("cascade" contains "de ").
  string txt = "Ba133 cascade sum";
  PeakDef::SourceGammaType type;
  PeakDef::gammaTypeFromUserInput( txt, type );
  BOOST_CHECK( type == PeakDef::NormalGamma );

  for( const char *de : { "Th232 2614 keV de", "de Th232 2614 keV", "Th232 2614 keV D.E.", "Th232 double escape" } )
  {
    txt = de;
    PeakDef::gammaTypeFromUserInput( txt, type );
    BOOST_CHECK_MESSAGE( type == PeakDef::DoubleEscapeGamma, "'" << de << "' not a D.E." );
  }
  for( const char *se : { "Th232 2614 keV se", "se Th232 2614", "Th232 S.E." } )
  {
    txt = se;
    PeakDef::gammaTypeFromUserInput( txt, type );
    BOOST_CHECK_MESSAGE( type == PeakDef::SingleEscapeGamma, "'" << se << "' not a S.E." );
  }

  // Through the Peak Manager entry point
  PeakDef peak = make_peak( 2505.7, 50.0 );
  BOOST_CHECK( PeakModel::setNuclideXrayReaction( peak, "Co60 1173.23+1332.49 keV", 4.0 )
               != PeakModel::SetGammaSource::FailedSourceChange );
  BOOST_CHECK( peak.isSumPeak() );
  BOOST_CHECK( peak.sumPeakNuclide() == DecayDataBaseServer::database()->nuclide( "Co60" ) );
  BOOST_CHECK( peak.useForShieldingSourceFitAsSumPeak() );

  // Re-labelling, as the Nuclide column shows it ("Co60 sum"), keeps the energies
  BOOST_CHECK( PeakModel::setNuclideXrayReaction( peak, "Co60 sum", 4.0 )
               == PeakModel::SetGammaSource::NoSourceChange );
  BOOST_CHECK( PeakModel::setNuclideXrayReaction( peak, "sum", 4.0 )
               == PeakModel::SetGammaSource::SourceChange );
  BOOST_CHECK( peak.isSumPeak() && !peak.sumPeakNuclide() );
  BOOST_CHECK_CLOSE( peak.gammaParticleEnergy(), 2505.72, 1.0E-3 );

  PeakDef pb = make_peak( 149.9, 50.0 );
  BOOST_CHECK( PeakModel::setNuclideXrayReaction( pb, "Pb xray 74.97+74.97 keV", 4.0 )
               != PeakModel::SetGammaSource::FailedSourceChange );
  BOOST_CHECK( pb.sumPeakElement() == DecayDataBaseServer::database()->element( "Pb" ) );

  // An unknown label fails, leaving the peak as it was
  PeakDef bad = make_peak( 149.9, 50.0 );
  BOOST_CHECK( PeakModel::setNuclideXrayReaction( bad, "Xx99 74.97+74.97 keV", 4.0 )
               == PeakModel::SetGammaSource::FailedSourceChange );
  BOOST_CHECK( !bad.hasSourceGammaAssigned() );

  // "none" clears it
  BOOST_CHECK( PeakModel::setNuclideXrayReaction( pb, "none", 4.0 ) != PeakModel::SetGammaSource::FailedSourceChange );
  BOOST_CHECK( !pb.isSumPeak() );
}//SumPeakUserInput


BOOST_AUTO_TEST_CASE( SumPeakInputEdgeCases )
{
  set_data_dir();

  // Parsing: a reaction label keeps its comma, separators at a word's ends are dropped, a unit after
  //  the second number applies to both, one after only the first number to it alone, and absurd
  //  energies are refused.
  struct Case { string input; bool ok; float e1, e2; string label; };
  const vector<Case> cases{
    { "Fe(n,n) 846.8+846.8 keV",                          true,  846.8f,   846.8f,   "Fe(n,n)" },
    { "Co60, sum 1173.23+1332.49",                        true,  1173.23f, 1332.49f, "Co60" },
    { "0.662 MeV + 662",                                  true,  662.0f,   662.0f,   "" },
    { "1.17323+1.33249 MeV",                              true,  1173.23f, 1332.49f, "" },
    { "100000000000000000000000000000000000000000+1 keV", false, 0.0f,     0.0f,     "" }
  };
  for( const Case &c : cases )
  {
    string txt = c.input;
    float e1 = 0.0f, e2 = 0.0f;
    const bool ok = PeakDef::sumPeakFromUserInput( txt, e1, e2 );
    BOOST_CHECK_MESSAGE( ok == c.ok, "'" << c.input << "' parsed: " << ok );
    if( ok && c.ok )
    {
      BOOST_CHECK_CLOSE( e1, c.e1, 1.0E-3 );
      BOOST_CHECK_CLOSE( e2, c.e2, 1.0E-3 );
      BOOST_CHECK_EQUAL( txt, c.label );
    }
  }//for( const Case &c : cases )

  // "Se 75" and "Se xray" are selenium; "Co60 se" and "se Th232 2614" are escape peaks
  {
    string txt = "Se 75";
    PeakDef::SourceGammaType type = PeakDef::NormalGamma;
    PeakDef::gammaTypeFromUserInput( txt, type );
    BOOST_CHECK( type == PeakDef::NormalGamma );
    BOOST_CHECK_EQUAL( txt, "Se 75" );

    txt = "Se xray";
    PeakDef::gammaTypeFromUserInput( txt, type );
    BOOST_CHECK( type == PeakDef::XrayGamma );
    BOOST_CHECK_EQUAL( txt, "Se" );

    txt = "Co60 se";
    PeakDef::gammaTypeFromUserInput( txt, type );
    BOOST_CHECK( type == PeakDef::SingleEscapeGamma );
    BOOST_CHECK_EQUAL( txt, "Co60" );
  }

  // The two energies must add up to about the peak's
  {
    PeakDef p = make_peak( 1323.3, 100.0 );
    BOOST_CHECK( PeakModel::setNuclideXrayReaction( p, "Cs137 661.66+700 keV", 0.0 )
                 == PeakModel::SetGammaSource::FailedSourceChange );
    BOOST_CHECK( !p.isSumPeak() );
    BOOST_CHECK( PeakModel::setNuclideXrayReaction( p, "Cs137 661.66+661.66 keV", 0.0 )
                 != PeakModel::SetGammaSource::FailedSourceChange );
    BOOST_CHECK( p.isSumPeak() );
  }

  // Annihilation and reaction labels resolve to the reaction
  {
    PeakDef p = make_peak( 1022.0, 100.0 );
    BOOST_CHECK( PeakModel::setNuclideXrayReaction( p, "Annihilation 511+511 keV", 0.0 )
                 != PeakModel::SetGammaSource::FailedSourceChange );
    BOOST_CHECK( p.isSumPeak() && p.sumPeakReaction() );
  }
  {
    vector<ReactionGamma::ReactionPhotopeak> photopeaks;
    BOOST_REQUIRE_NO_THROW( ReactionGammaServer::database()->gammas( "H(n,g)", photopeaks ) );
    BOOST_REQUIRE( !photopeaks.empty() && photopeaks.front().reaction );
    const ReactionGamma::Reaction * const rctn = photopeaks.front().reaction;
    const float e = photopeaks.front().energy;
    PeakDef p = make_peak( 2.0*e, 100.0 );
    char buffer[128];
    snprintf( buffer, sizeof(buffer), "%s %.2f+%.2f keV", rctn->name().c_str(), e, e );
    BOOST_CHECK_MESSAGE( PeakModel::setNuclideXrayReaction( p, buffer, 0.0 )
                         != PeakModel::SetGammaSource::FailedSourceChange, "'" << buffer << "'" );
    BOOST_CHECK( p.sumPeakReaction() == rctn );
  }
}//SumPeakInputEdgeCases


BOOST_AUTO_TEST_CASE( SumPeakCsvRoundTrip )
{
  set_data_dir();
  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
  const shared_ptr<const SpecUtils::Measurement> meas = make_flat_spectrum();

  deque<shared_ptr<const PeakDef>> peaks;
  {
    PeakDef p = make_peak( 2505.7, 50.0 );
    p.setSumPeak( 1173.228f, 1332.492f, db->nuclide( "Co60" ) );
    peaks.push_back( make_shared<const PeakDef>( p ) );
  }
  {
    PeakDef p = make_peak( 2122.5, 20.0 );
    p.setSumPeak( 661.657f, 1460.82f );
    peaks.push_back( make_shared<const PeakDef>( p ) );
  }
  {
    PeakDef p = make_peak( 149.9, 20.0 );
    p.setSumPeak( 74.97f, 74.97f, nullptr, db->element( "Pb" ) );
    peaks.push_back( make_shared<const PeakDef>( p ) );
  }
  {
    PeakDef p = make_peak( 661.66, 2000.0 );
    PeakModel::setNuclideXrayReaction( p, "Cs137 661.66 keV", 4.0 );
    peaks.push_back( make_shared<const PeakDef>( p ) );
  }

  stringstream csv;
  PeakModel::write_peak_csv( csv, "synthetic", PeakModel::PeakCsvType::Full, peaks, meas );
  BOOST_CHECK_MESSAGE( SpecUtils::icontains( csv.str(), "Sum_Energies" ), csv.str() );

  stringstream in( csv.str() );
  const vector<PeakDef> read = PeakModel::csv_to_candidate_fit_peaks( meas, in );
  BOOST_REQUIRE_EQUAL( read.size(), peaks.size() );

  // Peaks come back sorted by mean
  map<double,const PeakDef *> by_mean;
  for( const PeakDef &p : read )
    by_mean[p.mean()] = &p;

  for( const shared_ptr<const PeakDef> &orig : peaks )
  {
    const auto pos = by_mean.lower_bound( orig->mean() - 0.1 );
    BOOST_REQUIRE( pos != end(by_mean) );
    const PeakDef &r = *pos->second;
    BOOST_CHECK_EQUAL( r.isSumPeak(), orig->isSumPeak() );
    BOOST_CHECK_EQUAL( r.sourceName(), orig->sourceName() );
    BOOST_CHECK_CLOSE( r.gammaParticleEnergy(), orig->gammaParticleEnergy(), 1.0E-3 );
  }

  // An earlier version, which does not know the Sum_Energies column, leaves sum peaks unassigned.
  string legacy = csv.str();
  SpecUtils::ireplace_all( legacy, "Sum_Energies", "Unknown_Column" );
  stringstream legacy_in( legacy );
  const vector<PeakDef> legacy_read = PeakModel::csv_to_candidate_fit_peaks( meas, legacy_in );
  size_t nassigned = 0;
  for( const PeakDef &p : legacy_read )
    nassigned += p.hasSourceGammaAssigned();
  BOOST_CHECK_EQUAL( nassigned, 1 );   //just the Cs137 peak
}//SumPeakCsvRoundTrip


BOOST_AUTO_TEST_CASE( SumPeakUtilsRandomSums )
{
  set_data_dir();
  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();

  // A Cs137 spectrum: 662 keV at 1E6 counts over 3600 s live, a self-sum at 1323.3 keV made with
  //  tau = 0.6 us (tau*R^2*LT = 0.6E-6 * (1E6/3600)^2 * 3600 = 166.7 counts), and 30 % dead time.
  const double live_time = 3600.0, real_time = 3600.0/0.7, tau = 0.6E-6;
  const double a662 = 1.0E6;
  const double total_counts = 1.0E7;
  const double sum_factor = SumPeakUtils::pileup_sum_in_factor(       //the high-rate factor, ~1.0025
                              SumPeakUtils::pileup_tau_true_rate( tau * total_counts / live_time ) );
  const double a_sum = tau * sum_factor * a662 * a662 / live_time;

  PeakDef cs = make_peak( 661.66, a662 );
  PeakModel::setNuclideXrayReaction( cs, "Cs137 661.66 keV", 4.0 );
  PeakDef sum = make_peak( 1323.3, a_sum, 2.0 );
  PeakDef k40 = make_peak( 1460.8, 5000.0 );
  PeakModel::setNuclideXrayReaction( k40, "K40 1460.8 keV", 4.0 );

  vector<shared_ptr<const PeakDef>> peaks{ make_shared<PeakDef>( cs ), make_shared<PeakDef>( sum ),
                                           make_shared<PeakDef>( k40 ) };

  // Upper bound: the dead time per count, or (here, at 30% dead time) the most pile-up the recorded
  //  rate allows; only the latter without a dead time
  const std::optional<double> ub = SumPeakUtils::tau_upper_bound( live_time, real_time, total_counts );
  BOOST_REQUIRE( ub );
  const double pileup_limit = SumPeakUtils::max_pileup_tau_rate * live_time / total_counts;
  BOOST_CHECK_CLOSE( *ub, std::min( pileup_limit, (real_time - live_time)/total_counts ), 1.0E-6 );
  BOOST_CHECK_CLOSE( *ub, pileup_limit, 1.0E-6 );
  const std::optional<double> ub_no_dead = SumPeakUtils::tau_upper_bound( live_time, live_time, total_counts );
  BOOST_REQUIRE( ub_no_dead );
  BOOST_CHECK_CLOSE( *ub_no_dead, pileup_limit, 1.0E-6 );
  BOOST_CHECK( !SumPeakUtils::tau_upper_bound( live_time, real_time, 0.0 ) );

  // tau from the self-sum peak
  const auto window_at = []( const double e ) -> double { return std::max( 1.0, 0.0015*e ); };
  const std::optional<SumPeakUtils::TauEstimate> est
           = SumPeakUtils::estimate_resolving_time( peaks, live_time, real_time, total_counts, window_at );
  BOOST_REQUIRE( est );
  BOOST_CHECK_CLOSE( est->tau, tau, 0.5 );
  BOOST_CHECK_EQUAL( est->num_lines, 1 );
  BOOST_CHECK( est->tau_uncert > 0.0 );

  // K for the sum peak's window: just the 662 x 662 pair
  double k_uncert = 0.0;
  const double k = SumPeakUtils::random_sum_k( 1323.3, SumPeakUtils::sum_match_tolerance( 2.0 ), peaks,
                                               live_time, peaks[1].get(), &k_uncert );
  BOOST_CHECK_CLOSE( k, a662*a662/live_time, 1.0E-6 );
  BOOST_CHECK_CLOSE( tau * sum_factor * k, a_sum, 1.0E-6 );
  BOOST_CHECK_CLOSE( k_uncert, k * 2.0/std::sqrt(a662), 1.0E-3 );

  // A window no pair sums to
  BOOST_CHECK_EQUAL( SumPeakUtils::random_sum_k( 1400.0, 1.0, peaks, live_time ), 0.0 );

  // Auto-tagging finds the self sum, labels it Cs137, and leaves K40 alone
  const vector<SumPeakUtils::Candidate> cands = SumPeakUtils::find_sum_peaks( peaks, live_time, real_time,
                                                                              total_counts, true );
  BOOST_REQUIRE_EQUAL( cands.size(), 1 );
  BOOST_CHECK( cands[0].sum_peak == peaks[1] );
  BOOST_CHECK( cands[0].first == peaks[0] && cands[0].second == peaks[0] );
  BOOST_CHECK( !cands[0].cascade_nuclide );
  BOOST_CHECK( cands[0].label_nuclide == db->nuclide( "Cs137" ) );
  BOOST_CHECK_CLOSE( cands[0].implied_tau, tau, 1.0E-3 );

  vector<PeakDef> peak_vals{ cs, sum, k40 };
  BOOST_CHECK_EQUAL( SumPeakUtils::assign_sum_peak_relationships( peak_vals, live_time, real_time, total_counts ), 1 );
  BOOST_CHECK( peak_vals[1].isSumPeak() );
  BOOST_CHECK_CLOSE( peak_vals[1].gammaParticleEnergy(), 2.0*661.657, 1.0E-3 );
  BOOST_CHECK_EQUAL( peak_vals[1].sourceName(), "Cs137" );
  BOOST_CHECK( !peak_vals[2].isSumPeak() );

  // Constituents of the now-tagged sum peak
  const vector<shared_ptr<const PeakDef>> tagged{ make_shared<PeakDef>( peak_vals[0] ),
                                                  make_shared<PeakDef>( peak_vals[1] ),
                                                  make_shared<PeakDef>( peak_vals[2] ) };
  string why;
  const std::optional<SumPeakUtils::Constituents> cons
           = SumPeakUtils::resolve_constituents( *tagged[1], tagged, live_time, &why );
  BOOST_REQUIRE_MESSAGE( cons, why );
  BOOST_CHECK( cons->first == tagged[0] && cons->second == tagged[0] );
  BOOST_CHECK_CLOSE( cons->k, a662*a662/live_time, 1.0E-6 );

  // A missing constituent is reported
  PeakDef orphan = make_peak( 1800.0, 10.0 );
  orphan.setSumPeak( 900.0f, 900.0f );
  BOOST_CHECK( !SumPeakUtils::resolve_constituents( orphan, tagged, live_time, &why ) );
  BOOST_CHECK( SpecUtils::icontains( why, "900" ) );
  BOOST_CHECK( SpecUtils::icontains( why, "no fitted peak" ) );

  // A constituent that is itself a sum peak (a line piled up on a sum peak) is not used, and the
  //  reason says so rather than that nothing is fit there
  PeakDef second_order = make_peak( 1984.97f, 10.0 );
  second_order.setSumPeak( 661.657f, 1323.314f );
  BOOST_CHECK( !SumPeakUtils::resolve_constituents( second_order, tagged, live_time, &why ) );
  BOOST_CHECK( SpecUtils::icontains( why, "itself a sum peak" ) );
}//SumPeakUtilsRandomSums


BOOST_AUTO_TEST_CASE( SumPeakUtilsCascade )
{
  set_data_dir();
  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
  const SandiaDecay::Nuclide * const co60 = db->nuclide( "Co60" );

  // Co60 1173+1332 are in cascade in nearly every decay
  const SumPeakUtils::NuclideCascades cascades = SumPeakUtils::nuclide_cascades( co60 );
  BOOST_REQUIRE( cascades.cascades && !cascades.cascades->empty() );
  string type;
  const double prob = SumPeakUtils::cascade_pair_probability( cascades, 1173.228, 1.0, 1332.492, 1.0, &type );
  BOOST_CHECK_GT( prob, 0.9 );
  BOOST_CHECK_LE( prob, 1.0 );
  BOOST_CHECK_EQUAL( type, "gamma-gamma" );

  // ... and 1332 is not emitted twice in one decay
  BOOST_CHECK_EQUAL( SumPeakUtils::cascade_pair_probability( cascades, 1332.492, 1.0, 1332.492, 1.0 ), 0.0 );

  // A Co60 spectrum with a 2505 keV peak and no dead time: still a cascade sum.
  const double live_time = 1000.0;
  PeakDef p1 = make_peak( 1173.2, 1.0E5 );
  PeakModel::setNuclideXrayReaction( p1, "Co60 1173.23 keV", 4.0 );
  PeakDef p2 = make_peak( 1332.5, 0.9E5 );
  PeakModel::setNuclideXrayReaction( p2, "Co60 1332.49 keV", 4.0 );
  PeakDef sum = make_peak( 2505.7, 500.0, 2.5 );

  vector<PeakDef> peak_vals{ p1, p2, sum };
  vector<shared_ptr<const PeakDef>> peaks;
  for( const PeakDef &p : peak_vals )
    peaks.push_back( make_shared<PeakDef>( p ) );

  // Co60's own 2505.69 keV line has a yield of 2E-8, below the 1E-3 a "real line" needs.
  const vector<SumPeakUtils::Candidate> cands = SumPeakUtils::find_sum_peaks( peaks, live_time, live_time, 1.0E6, true );
  BOOST_REQUIRE_EQUAL( cands.size(), 1 );
  BOOST_CHECK( cands[0].cascade_nuclide == co60 );
  BOOST_CHECK( cands[0].label_nuclide == co60 );
}//SumPeakUtilsCascade
