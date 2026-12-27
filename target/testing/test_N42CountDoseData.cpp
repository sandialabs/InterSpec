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
 Foundation, Inc., 59 Temple Place, Suite 330, Boston, MA  02111-1307  USA
 */

// Neutron information from N42-2006 <CountDoseData> nodes.  PGT/BNC SAM files have no DetectorType
//  attribute, and mark the gamma gross counts with Detector="gamma" and the neutrons with
//  Detector="neutron"; the gamma node's count rate must not be taken as the neutron rate.

#include <string>
#include <vector>
#include <memory>

#define BOOST_TEST_MODULE test_N42CountDoseData
#include <boost/test/included/unit_test.hpp>

#include "SpecUtils/SpecFile.h"

using namespace std;

namespace
{
  const char *sm_gamma_block =
  "    <CountDoseData Detector=\"gamma\">\n"
  "      <SampleRealTime>PT301.329S</SampleRealTime>\n"
  "      <SampleLiveTime>PT300.000S</SampleLiveTime>\n"
  "      <CountRate Units=\"CPS\">450.887</CountRate>\n"
  "      <Counts>135266</Counts>\n"
  "      <DoseRate Units=\"uSv\">0.316028</DoseRate>\n"
  "    </CountDoseData>\n";

  const char *sm_neutron_block =
  "    <CountDoseData Detector=\"neutron\">\n"
  "      <SampleRealTime>PT301.329S</SampleRealTime>\n"
  "      <SampleLiveTime>PT300.000S</SampleLiveTime>\n"
  "      <CountRate Units=\"CPS\">0.553333</CountRate>\n"
  "      <Counts>166</Counts>\n"
  "    </CountDoseData>\n";

  // A Detective-style node: no DetectorType or Detector attribute, rate in CPS.
  const char *sm_unnamed_block =
  "    <CountDoseData>\n"
  "      <SampleRealTime>PT301.329S</SampleRealTime>\n"
  "      <CountRate Units=\"CPS\">2.5</CountRate>\n"
  "    </CountDoseData>\n";

  // A minimal SAM Eagle style N42-2006 file with the given <CountDoseData> nodes.
  string sam_eagle_n42( const string &count_dose_nodes )
  {
    return string(
    "<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n"
    "<N42InstrumentData xmlns=\"http://physics.nist.gov/Divisions/Div846/Gp4/ANSIN4242/2005/ANSIN4242\">\n"
    "  <Measurement>\n"
    "    <InstrumentInformation>\n"
    "      <InstrumentType>RadionuclideIdentifier</InstrumentType>\n"
    "      <Manufacturer>Princeton Gamma-Tech Instruments, Inc.</Manufacturer>\n"
    "      <InstrumentModel>SAM Eagle</InstrumentModel>\n"
    "    </InstrumentInformation>\n"
    "    <Spectrum Type=\"PHA\" CalibrationIDs=\"en\">\n"
    "      <StartTime>2014-10-28T16:16:57Z</StartTime>\n"
    "      <RealTime>PT301.329S</RealTime>\n"
    "      <LiveTime>PT300.000S</LiveTime>\n"
    "      <SourceType>Item</SourceType>\n"
    "      <ChannelData>1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16</ChannelData>\n"
    "    </Spectrum>\n" )
    + count_dose_nodes +
    "  </Measurement>\n"
    "  <Calibration Type=\"Energy\" ID=\"en\" EnergyUnits=\"keV\">\n"
    "    <Equation Model=\"Polynomial\">\n"
    "      <Coefficients>0 3</Coefficients>\n"
    "    </Equation>\n"
    "  </Calibration>\n"
    "</N42InstrumentData>\n";
  }//sam_eagle_n42(...)


  // Returns the single gamma measurement of the parsed file.
  shared_ptr<const SpecUtils::Measurement> parse_one( const string &doc )
  {
    vector<char> data( begin(doc), end(doc) );
    data.push_back( '\0' );

    SpecUtils::SpecFile spec;
    BOOST_REQUIRE( spec.load_N42_from_data( data.data(), data.data() + data.size() - 1 ) );

    shared_ptr<const SpecUtils::Measurement> gamma;
    for( const shared_ptr<const SpecUtils::Measurement> &m : spec.measurements() )
    {
      if( m && m->num_gamma_channels() )
      {
        BOOST_REQUIRE_MESSAGE( !gamma, "More than one gamma measurement" );
        gamma = m;
      }
    }

    BOOST_REQUIRE( gamma );
    BOOST_CHECK_CLOSE( gamma->gamma_count_sum(), 136.0, 1.0E-6 );

    return gamma;
  }//parse_one(...)
}//namespace


BOOST_AUTO_TEST_CASE( GammaCountRateIsNotNeutrons )
{
  // Only the gamma node: before the fix, 450.887 cps x 301.329 s of "neutrons".
  const shared_ptr<const SpecUtils::Measurement> m = parse_one( sam_eagle_n42( sm_gamma_block ) );
  BOOST_CHECK( !m->contained_neutron() );
  BOOST_CHECK_SMALL( m->neutron_counts_sum(), 1.0E-6 );
}


BOOST_AUTO_TEST_CASE( NeutronNodeUsedWhicheverOrder )
{
  const double expected = 0.553333 * 301.329;
  for( const string &nodes : { string(sm_gamma_block) + sm_neutron_block, string(sm_neutron_block) + sm_gamma_block } )
  {
    const shared_ptr<const SpecUtils::Measurement> m = parse_one( sam_eagle_n42( nodes ) );
    BOOST_CHECK( m->contained_neutron() );
    BOOST_CHECK_CLOSE( m->neutron_counts_sum(), expected, 0.01 );
  }
}


BOOST_AUTO_TEST_CASE( UnnamedCountRateStillNeutrons )
{
  // Detective files give the neutron rate in a <CountDoseData> with no attributes.
  const shared_ptr<const SpecUtils::Measurement> m = parse_one( sam_eagle_n42( sm_unnamed_block ) );
  BOOST_CHECK( m->contained_neutron() );
  BOOST_CHECK_CLOSE( m->neutron_counts_sum(), 2.5 * 301.329, 0.01 );
}
