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

// Tests reading of data/sandia.reactiongamma.xml: the per-line format, the format used before
//  2026, the handling of lines whose yield is not known, and the data file that is shipped.

#include <set>
#include <cmath>
#include <tuple>
#include <string>
#include <vector>
#include <fstream>
#include <algorithm>
#include <stdexcept>

#define BOOST_TEST_MODULE ReactionGamma_suite
#include <boost/test/included/unit_test.hpp>

#include "SpecUtils/StringAlgo.h"
#include "SpecUtils/Filesystem.h"

#include "SandiaDecay/SandiaDecay.h"

#include "InterSpec/PeakDef.h"
#include "InterSpec/InterSpec.h"
#include "InterSpec/PeakModel.h"
#include "InterSpec/ReactionGamma.h"
#include "InterSpec/ReferenceLineInfo.h"
#include "InterSpec/DecayDataBaseServer.h"
#include "InterSpec/IsotopeSearchByEnergyModel.h"

using namespace std;
using namespace boost::unit_test;

namespace
{
void set_data_dir()
{
  static bool s_have_set = false;
  if( s_have_set )
    return;
  s_have_set = true;

  const int argc = framework::master_test_suite().argc;
  char ** const argv = framework::master_test_suite().argv;

  string datadir;
  for( int i = 1; i < argc; ++i )
  {
    const string arg = argv[i];
    if( SpecUtils::istarts_with( arg, "--datadir=" ) )
      datadir = arg.substr( 10 );
  }
  SpecUtils::ireplace_all( datadir, "%20", " " );

  if( datadir.empty() )
  {
    for( const char * const d : { "data", "../data", "../../data", "../../../data" } )
    {
      if( SpecUtils::is_file( SpecUtils::append_path( d, "sandia.reactiongamma.xml" ) ) )
      {
        datadir = d;
        break;
      }
    }
  }//if( datadir.empty() )

  BOOST_REQUIRE_MESSAGE( SpecUtils::is_file( SpecUtils::append_path( datadir, "sandia.reactiongamma.xml" ) ),
                         "sandia.reactiongamma.xml not in '" << datadir << "'" );
  BOOST_REQUIRE_NO_THROW( InterSpec::setStaticDataDirectory( datadir ) );
}//void set_data_dir()


/** Writes `xml` to a temporary file, and removes the file when destructed. */
struct TempXmlFile
{
  string m_path;

  explicit TempXmlFile( const string &xml )
  {
    m_path = SpecUtils::temp_file_name( "test_reaction_gamma", SpecUtils::temp_dir() );
    ofstream out( m_path.c_str(), ios::out | ios::binary );
    out << xml;
    BOOST_REQUIRE_MESSAGE( out.good(), "Could not write '" << m_path << "'" );
  }

  ~TempXmlFile(){ SpecUtils::remove_file( m_path ); }
};//struct TempXmlFile


const ReactionGamma::Reaction *find_reaction( const ReactionGamma &db, const ReactionType type,
                                              const string &name, const string &target_nuc = "" )
{
  for( const ReactionGamma::Reaction * const rctn : db.reactions( type ) )
  {
    const string nuc = rctn->targetNuclide ? rctn->targetNuclide->symbol : string();
    if( (rctn->name() == name) && (target_nuc.empty() || (target_nuc == nuc)) )
      return rctn;
  }
  return nullptr;
}//find_reaction(...)


const ReactionGamma::Reaction::EnergyYield *find_line( const ReactionGamma::Reaction * const rctn,
                                                       const double energy )
{
  if( !rctn )
    return nullptr;
  for( const ReactionGamma::Reaction::EnergyYield &line : rctn->gammas )
  {
    if( fabs( line.energy - energy ) < 0.005 )
      return &line;
  }
  return nullptr;
}//find_line(...)


const char * const sm_new_format_xml = R"xml(<?xml version="1.0" encoding="UTF-8"?>
<reactiongammas version="2">
  <!-- A comment -->
  <sources>
    <source id="SrcA" citation="First source" url="https://example.com/a"/>
    <source id="SrcB" citation="Second source"/>
    <source id="Calc" citation="A calculation"/>
  </sources>
  <alphainelasticscatter>
    <target nuclide="Mg24" product="Mg24" src="SrcB">
      <remark>Mg-24 remark</remark>
      <line energy="1368.625" doppler="true" remark="Slight Doppler Broadened"/>
    </target>
    <target nuclide="Mg25" product="Mg25" src="SrcA" conditions="5 MeV alphas">
      <line energy="585.028" yield="58.60" remark="Narrow"/>
      <line energy="974.7" yield="1.5" yield_type="estimated"/>
    </target>
  </alphainelasticscatter>
  <neutronproton src="SrcA">
    <target nuclide="Ca40" product="K40" conditions="fast neutrons on the element">
      <line energy="770.3" yield="204.0" yield_uncert="10.0" remark="Level 799.9 keV"/>
      <line energy="891.6" yield="59.0"/>
    </target>
  </neutronproton>
  <neutroninelasticscatter src="SrcA" conditions="fast neutrons">
    <target nuclide="Fe" product="Fe">
      <!-- A comment in a target -->
      <line energy="14.413" yield="0.5" yield_type="calculated" iso="Fe57" src="Calc,SrcB" remark="Computed"/>
      <line energy="122.1" yield="2.2" yield_uncert="0.2" iso="Fe57"/>
      <line energy="846.78" yield="100.0" iso="Fe56"/>
      <line energy="992.8" yield="0.1" yield_uncert="0.03"/>
      <line energy="6.4" yield="3" xray="true" delayed="true"/>
    </target>
    <target nuclide="W" product="W">
      <line energy="111.2" yield="40" iso="W184"/>
      <line energy="738.7" yield="100"/>
    </target>
    <target nuclide="W182" product="W182" isotopic="true" xs100="2.5" conditions="enriched sample">
      <line energy="67.8"/>
      <line energy="100.1" yield="1857.0"/>
      <line energy="1121.4" yield="100.0" yield_uncert="5"/>
    </target>
  </neutroninelasticscatter>
</reactiongammas>
)xml";


const char * const sm_legacy_xml = R"xml(<?xml version="1.0" encoding="UTF-8"?>
<document>
  <alphainelasticscatter>
    <!-- A comment -->
    <target>
      <remark>Mg-25 remark</remark>
      <nuclide>Mg25</nuclide>
      <product>Mg25</product>
      <energies>
        <energy remark="Narrow">585.028</energy>
        <energy remark="Wide">974.7</energy>
        <energy>1611.7</energy>
      </energies>
      <yields>
        <yield>58.60</yield>
        <yield remark="A guess">1.5</yield>
        <yield remark="Only on yield">2.7268187115e-05</yield>
      </yields>
    </target>
  </alphainelasticscatter>
  <neutroninelasticscatter>
    <target>
      <nuclide>Fe</nuclide>
      <product>Fe</product>
      <energies>
        <energy>122.1</energy>
        <energy>846.78</energy>
      </energies>
      <yields>
        <yield>2.2</yield>
        <yield>100.0</yield>
      </yields>
    </target>
  </neutroninelasticscatter>
</document>
)xml";


// The lines of `sm_legacy_xml`, in the per-line layout
const char * const sm_legacy_as_new_xml = R"xml(<?xml version="1.0" encoding="UTF-8"?>
<reactiongammas version="2">
  <alphainelasticscatter>
    <target nuclide="Mg25" product="Mg25">
      <remark>Mg-25 remark</remark>
      <line energy="585.028" yield="58.60" remark="Narrow"/>
      <line energy="974.7" yield="1.5" remark="Wide. A guess"/>
      <line energy="1611.7" yield="2.7268187115e-05" remark="Only on yield"/>
    </target>
  </alphainelasticscatter>
  <neutroninelasticscatter>
    <target nuclide="Fe" product="Fe">
      <line energy="122.1" yield="2.2"/>
      <line energy="846.78" yield="100.0"/>
    </target>
  </neutroninelasticscatter>
</reactiongammas>
)xml";

string wrap_scatter_target( const string &target_xml, const string &sources_xml = "" )
{
  return "<reactiongammas version=\"2\">" + sources_xml
         + "<neutroninelasticscatter>" + target_xml + "</neutroninelasticscatter></reactiongammas>";
}
}//namespace


BOOST_AUTO_TEST_CASE( newFormatParsing )
{
  set_data_dir();
  const SandiaDecay::SandiaDecayDataBase * const decay_db = DecayDataBaseServer::database();
  BOOST_REQUIRE( decay_db );

  const TempXmlFile file( sm_new_format_xml );
  unique_ptr<ReactionGamma> db;
  BOOST_REQUIRE_NO_THROW( db = make_unique<ReactionGamma>( file.m_path, decay_db ) );

  typedef ReactionGamma::Reaction::YieldType YieldType;

  // The bibliography
  BOOST_REQUIRE_EQUAL( db->data_sources().size(), 3 );
  const ReactionGamma::DataSource * const src_a = db->data_source( "SrcA" );
  const ReactionGamma::DataSource * const src_b = db->data_source( "SrcB" );
  const ReactionGamma::DataSource * const src_calc = db->data_source( "Calc" );
  BOOST_REQUIRE( src_a && src_b && src_calc );
  BOOST_CHECK_EQUAL( src_a->citation, "First source" );
  BOOST_CHECK_EQUAL( src_a->url, "https://example.com/a" );
  BOOST_CHECK( src_b->url.empty() );
  BOOST_CHECK( !db->data_source( "NotThere" ) );

  // A line with no yield
  const ReactionGamma::Reaction * const mg24 = find_reaction( *db, AlphaInelasticScatter, "Mg(a,a)", "Mg24" );
  BOOST_REQUIRE( mg24 );
  BOOST_CHECK_EQUAL( mg24->remark, "Mg-24 remark" );
  BOOST_CHECK( mg24->conditions.empty() );
  BOOST_REQUIRE_EQUAL( mg24->sources.size(), 1 );
  BOOST_CHECK( mg24->sources[0] == src_b );
  BOOST_CHECK( !mg24->isotopic );
  BOOST_REQUIRE_EQUAL( mg24->gammas.size(), 1 );
  const ReactionGamma::Reaction::EnergyYield &mg24_line = mg24->gammas[0];
  BOOST_CHECK_CLOSE( mg24_line.energy, 1368.625, 1.0E-4 );
  BOOST_CHECK( !mg24_line.yield_known() );
  BOOST_CHECK( mg24_line.yield_type == YieldType::Unknown );
  BOOST_CHECK_EQUAL( mg24_line.abundance, 0.0f );
  BOOST_CHECK_LT( mg24_line.abundance_uncert, 0.0f );
  BOOST_CHECK( mg24_line.doppler_broadened );
  BOOST_CHECK( !mg24_line.delayed && !mg24_line.xray && !mg24_line.isotope );
  BOOST_CHECK_EQUAL( mg24_line.remark, "Slight Doppler Broadened" );
  BOOST_CHECK_EQUAL( ReactionGamma::line_note( mg24_line ), "yield not known, Doppler broadened" );

  // A target with its own conditions and source, and an estimated yield
  const ReactionGamma::Reaction * const mg25 = find_reaction( *db, AlphaInelasticScatter, "Mg(a,a)", "Mg25" );
  BOOST_REQUIRE( mg25 );
  BOOST_CHECK_EQUAL( mg25->conditions, "5 MeV alphas" );
  BOOST_REQUIRE_EQUAL( mg25->gammas.size(), 2 );
  BOOST_CHECK_CLOSE( mg25->gammas[0].abundance, 0.586, 1.0E-4 );
  BOOST_CHECK( mg25->gammas[0].yield_type == YieldType::Measured );
  BOOST_CHECK( mg25->gammas[0].yield_known() );
  BOOST_CHECK( ReactionGamma::line_note( mg25->gammas[0] ).empty() );
  BOOST_CHECK( mg25->gammas[1].yield_type == YieldType::Estimated );
  BOOST_CHECK_EQUAL( ReactionGamma::line_note( mg25->gammas[1] ), "estimated yield" );

  // The section's source and conditions apply to targets that give none
  const ReactionGamma::Reaction * const fe = find_reaction( *db, NeutronInelasticScatter, "Fe(n,n)" );
  BOOST_REQUIRE( fe );
  BOOST_CHECK( !fe->targetNuclide && fe->targetElement && (fe->targetElement->symbol == "Fe") );
  BOOST_CHECK_EQUAL( fe->conditions, "fast neutrons" );
  BOOST_REQUIRE_EQUAL( fe->sources.size(), 1 );
  BOOST_CHECK( fe->sources[0] == src_a );
  BOOST_REQUIRE_EQUAL( fe->gammas.size(), 5 );

  const ReactionGamma::Reaction::EnergyYield * const fe_14 = find_line( fe, 14.413 );
  BOOST_REQUIRE( fe_14 );
  BOOST_CHECK( fe_14->yield_type == YieldType::Calculated );
  BOOST_CHECK_CLOSE( fe_14->abundance, 0.005, 1.0E-4 );
  BOOST_REQUIRE( fe_14->isotope );
  BOOST_CHECK_EQUAL( fe_14->isotope->symbol, "Fe57" );
  BOOST_REQUIRE_EQUAL( fe_14->sources.size(), 2 );
  BOOST_CHECK( (fe_14->sources[0] == src_calc) && (fe_14->sources[1] == src_b) );
  BOOST_CHECK( &(fe->line_sources( *fe_14 )) == &(fe_14->sources) );
  BOOST_CHECK_EQUAL( ReactionGamma::line_note( *fe_14 ), "calculated yield" );

  const ReactionGamma::Reaction::EnergyYield * const fe_122 = find_line( fe, 122.1 );
  BOOST_REQUIRE( fe_122 );
  BOOST_CHECK_CLOSE( fe_122->abundance_uncert, 0.002, 1.0E-3 );
  BOOST_CHECK( fe_122->sources.empty() );
  BOOST_CHECK( &(fe->line_sources( *fe_122 )) == &(fe->sources) );

  const ReactionGamma::Reaction::EnergyYield * const fe_xray = find_line( fe, 6.4 );
  BOOST_REQUIRE( fe_xray );
  BOOST_CHECK( fe_xray->xray && fe_xray->delayed && !fe_xray->doppler_broadened );
  BOOST_CHECK_EQUAL( ReactionGamma::line_note( *fe_xray ), "delayed, x-ray" );

  // An isotopically enriched target is its own reaction, named by the nuclide
  const ReactionGamma::Reaction * const w182 = find_reaction( *db, NeutronInelasticScatter, "W182(n,n)" );
  BOOST_REQUIRE( w182 );
  BOOST_CHECK( w182->isotopic );
  BOOST_CHECK_EQUAL( w182->conditions, "enriched sample" );
  BOOST_CHECK_CLOSE( w182->yield_100_cross_section, 2.5, 1.0E-4 );  // barns, for a yield of 100
  BOOST_CHECK_EQUAL( fe->yield_100_cross_section, 0.0f );           // not given
  BOOST_REQUIRE_EQUAL( w182->gammas.size(), 3 );
  BOOST_CHECK( !w182->gammas[0].yield_known() );
  BOOST_CHECK_CLOSE( w182->gammas[1].abundance, 18.57, 1.0E-4 );

  vector<ReactionGamma::ReactionPhotopeak> lines;
  string names;

  // The element's reaction does not include the enriched-isotope data
  BOOST_REQUIRE_NO_THROW( names = db->gammas( "W(n,n)", lines ) );
  BOOST_CHECK_EQUAL( names, "W(n,n)" );
  BOOST_REQUIRE_EQUAL( lines.size(), 2 );
  for( const ReactionGamma::ReactionPhotopeak &line : lines )
  {
    BOOST_CHECK( line.reaction && !line.reaction->isotopic );
    BOOST_CHECK( line.line && line.yield_known() );
  }

  BOOST_REQUIRE_NO_THROW( names = db->gammas( "W182(n,n)", lines ) );
  BOOST_CHECK_EQUAL( names, "W182(n,n)" );
  BOOST_REQUIRE_EQUAL( lines.size(), 3 );
  BOOST_CHECK( !lines[0].yield_known() );
  BOOST_CHECK_EQUAL( lines[0].abundance, 0.0f );
  BOOST_CHECK( lines[1].yield_known() );

  // With no data for the pure isotope, a nuclide gets the element's lines attributed to it
  BOOST_REQUIRE_NO_THROW( names = db->gammas( "W184(n,n)", lines ) );
  BOOST_CHECK_EQUAL( names, "W(n,n)" );
  BOOST_REQUIRE_EQUAL( lines.size(), 1 );
  BOOST_CHECK_CLOSE( lines[0].energy, 111.2, 1.0E-4 );

  BOOST_REQUIRE_NO_THROW( names = db->gammas( "Fe57(n,n)", lines ) );
  BOOST_CHECK_EQUAL( lines.size(), 2 );
  BOOST_CHECK_THROW( db->gammas( "Fe58(n,n)", lines ), std::exception );

  // Targets of one element that are each attributed to an isotope make up the element's reaction
  BOOST_REQUIRE_NO_THROW( names = db->gammas( "Mg(a,a)", lines ) );
  BOOST_CHECK_EQUAL( names, "Mg(a,a)" );
  BOOST_CHECK_EQUAL( lines.size(), 3 );
  BOOST_REQUIRE_NO_THROW( names = db->gammas( "Mg24(a,a)", lines ) );
  BOOST_REQUIRE_EQUAL( lines.size(), 1 );
  BOOST_CHECK( !lines[0].yield_known() );

  // A fast-neutron (n,p) reaction
  BOOST_REQUIRE_EQUAL( db->reactions( NeutronProton ).size(), 1 );
  const ReactionGamma::Reaction * const ca_np = db->reactions( NeutronProton )[0];
  BOOST_REQUIRE( ca_np && ca_np->targetNuclide && ca_np->productNuclide );
  BOOST_CHECK_EQUAL( ca_np->name(), "Ca(n,p)" );
  BOOST_CHECK_EQUAL( ca_np->targetNuclide->symbol, "Ca40" );
  BOOST_CHECK_EQUAL( ca_np->productNuclide->symbol, "K40" );
  BOOST_CHECK_EQUAL( ca_np->conditions, "fast neutrons on the element" );
  for( const char * const name : { "Ca40(n,p)", "Ca(n,p)", "ca40(N,P)" } )
  {
    BOOST_REQUIRE_NO_THROW( names = db->gammas( name, lines ) );
    BOOST_CHECK_EQUAL( names, "Ca(n,p)" );
    BOOST_REQUIRE_EQUAL( lines.size(), 2 );
    BOOST_CHECK( lines[0].reaction == ca_np );
    BOOST_CHECK_CLOSE( lines[0].abundance, 2.04, 1.0E-4 );   // on the scale of the elements (n,n') lines
    BOOST_CHECK_CLOSE( lines[0].line->abundance_uncert, 0.1, 1.0E-4 );
  }
  BOOST_CHECK_THROW( db->gammas( "Ca(p,n)", lines ), std::exception );
  BOOST_CHECK_THROW( db->gammas( "Fe(n,p)", lines ), std::exception );

  // Search by energy
  vector<ReactionGamma::ReactionPhotopeak> near_lines;
  db->reactions( 60.0f, 70.0f, near_lines );
  BOOST_REQUIRE_EQUAL( near_lines.size(), 1 );
  BOOST_CHECK( near_lines[0].reaction == w182 );
  BOOST_CHECK( near_lines[0].line == &(w182->gammas[0]) );
  BOOST_CHECK( !near_lines[0].yield_known() );
}//BOOST_AUTO_TEST_CASE( newFormatParsing )


BOOST_AUTO_TEST_CASE( legacyFormatParsing )
{
  set_data_dir();
  const SandiaDecay::SandiaDecayDataBase * const decay_db = DecayDataBaseServer::database();
  BOOST_REQUIRE( decay_db );

  const TempXmlFile legacy_file( sm_legacy_xml ), new_file( sm_legacy_as_new_xml );
  unique_ptr<ReactionGamma> legacy, current;
  BOOST_REQUIRE_NO_THROW( legacy = make_unique<ReactionGamma>( legacy_file.m_path, decay_db ) );
  BOOST_REQUIRE_NO_THROW( current = make_unique<ReactionGamma>( new_file.m_path, decay_db ) );

  BOOST_CHECK( legacy->data_sources().empty() );

  size_t num_lines = 0;
  for( ReactionType type = ReactionType(0); type < NumReactionType; type = ReactionType(type + 1) )
  {
    const vector<const ReactionGamma::Reaction *> &lhs = legacy->reactions( type );
    const vector<const ReactionGamma::Reaction *> &rhs = current->reactions( type );
    BOOST_REQUIRE_EQUAL( lhs.size(), rhs.size() );

    for( size_t i = 0; i < lhs.size(); ++i )
    {
      BOOST_CHECK_EQUAL( lhs[i]->name(), rhs[i]->name() );
      BOOST_CHECK_EQUAL( lhs[i]->remark, rhs[i]->remark );
      BOOST_CHECK( lhs[i]->targetNuclide == rhs[i]->targetNuclide );
      BOOST_CHECK( lhs[i]->targetElement == rhs[i]->targetElement );
      BOOST_CHECK( lhs[i]->productNuclide == rhs[i]->productNuclide );
      BOOST_CHECK( !lhs[i]->isotopic && lhs[i]->sources.empty() && lhs[i]->conditions.empty() );
      BOOST_REQUIRE_EQUAL( lhs[i]->gammas.size(), rhs[i]->gammas.size() );

      for( size_t j = 0; j < lhs[i]->gammas.size(); ++j )
      {
        const ReactionGamma::Reaction::EnergyYield &l = lhs[i]->gammas[j], &r = rhs[i]->gammas[j];
        // The two layouts must give bit-identical numbers
        BOOST_CHECK_EQUAL( l.energy, r.energy );
        BOOST_CHECK_EQUAL( l.abundance, r.abundance );
        BOOST_CHECK_EQUAL( l.remark, r.remark );
        BOOST_CHECK( l.yield_known() && (l.yield_type == ReactionGamma::Reaction::YieldType::Measured) );
        ++num_lines;
      }
    }//for( size_t i = 0; i < lhs.size(); ++i )
  }//for( loop over ReactionType )

  // 5 lines from the file, plus the built-in annihilation line
  BOOST_CHECK_EQUAL( num_lines, 6 );

  const ReactionGamma::Reaction * const mg25 = find_reaction( *legacy, AlphaInelasticScatter, "Mg(a,a)" );
  BOOST_REQUIRE( mg25 && (mg25->gammas.size() == 3) );
  BOOST_CHECK_EQUAL( mg25->gammas[1].remark, "Wide. A guess" );
  BOOST_CHECK_CLOSE( mg25->gammas[2].abundance, 2.7268187115e-07, 1.0E-4 );
}//BOOST_AUTO_TEST_CASE( legacyFormatParsing )


BOOST_AUTO_TEST_CASE( invalidInput )
{
  set_data_dir();
  const SandiaDecay::SandiaDecayDataBase * const decay_db = DecayDataBaseServer::database();
  BOOST_REQUIRE( decay_db );

  const auto parses = [decay_db]( const string &xml ) -> bool {
    const TempXmlFile file( xml );
    try
    {
      const ReactionGamma db( file.m_path, decay_db );
      return true;
    }catch( std::exception & )
    {
    }
    return false;
  };//parses lambda

  const string sources = "<sources><source id=\"A\" citation=\"a\"/></sources>";

  BOOST_CHECK( parses( wrap_scatter_target( "<target nuclide=\"Fe\"><line energy=\"846.78\" yield=\"100\"/></target>" ) ) );
  BOOST_CHECK( parses( wrap_scatter_target( "<target nuclide=\"Fe\" src=\"A\"><line energy=\"846.78\" yield=\"100\"/></target>", sources ) ) );

  // A source that is not in the bibliography
  BOOST_CHECK( !parses( wrap_scatter_target( "<target nuclide=\"Fe\" src=\"B\"><line energy=\"846.78\" yield=\"100\"/></target>", sources ) ) );
  BOOST_CHECK( !parses( wrap_scatter_target( "<target nuclide=\"Fe\"><line energy=\"846.78\" yield=\"100\" src=\"A,B\"/></target>", sources ) ) );
  // A repeated source id
  BOOST_CHECK( !parses( wrap_scatter_target( "<target nuclide=\"Fe\"><line energy=\"846.78\" yield=\"100\"/></target>",
                                             "<sources><source id=\"A\" citation=\"a\"/><source id=\"A\" citation=\"b\"/></sources>" ) ) );
  // A yield type, but no yield
  BOOST_CHECK( !parses( wrap_scatter_target( "<target nuclide=\"Fe\"><line energy=\"846.78\" yield_type=\"calculated\"/></target>" ) ) );
  BOOST_CHECK( parses( wrap_scatter_target( "<target nuclide=\"Fe\"><line energy=\"846.78\" yield_type=\"unknown\"/></target>" ) ) );
  // An invalid yield type
  BOOST_CHECK( !parses( wrap_scatter_target( "<target nuclide=\"Fe\"><line energy=\"846.78\" yield=\"1\" yield_type=\"guess\"/></target>" ) ) );
  // No energy, and numbers with trailing text
  BOOST_CHECK( !parses( wrap_scatter_target( "<target nuclide=\"Fe\"><line yield=\"100\"/></target>" ) ) );
  BOOST_CHECK( !parses( wrap_scatter_target( "<target nuclide=\"Fe\"><line energy=\"846.78keV\" yield=\"100\"/></target>" ) ) );
  BOOST_CHECK( !parses( wrap_scatter_target( "<target nuclide=\"Fe\"><line energy=\"846.78\" yield=\"1O0\"/></target>" ) ) );
  // An element can not be isotopic; nor can an isotope be made up
  BOOST_CHECK( !parses( wrap_scatter_target( "<target nuclide=\"Fe\" isotopic=\"true\"><line energy=\"846.78\" yield=\"100\"/></target>" ) ) );
  BOOST_CHECK( !parses( wrap_scatter_target( "<target nuclide=\"Fe\"><line energy=\"846.78\" yield=\"100\" iso=\"Fe556\"/></target>" ) ) );
  BOOST_CHECK( !parses( wrap_scatter_target( "<target nuclide=\"Xx\"><line energy=\"846.78\" yield=\"100\"/></target>" ) ) );
  // An unknown isotope is not the natural element
  BOOST_CHECK( !parses( wrap_scatter_target( "<target nuclide=\"Fe99\"><line energy=\"846.78\" yield=\"100\"/></target>" ) ) );
  // An isotope of another element
  BOOST_CHECK( !parses( wrap_scatter_target( "<target nuclide=\"Fe\"><line energy=\"846.78\" yield=\"100\" iso=\"Cd113\"/></target>" ) ) );
  // Energies and yields that are not positive (an unknown yield is left out, not zero)
  BOOST_CHECK( !parses( wrap_scatter_target( "<target nuclide=\"Fe\"><line energy=\"-846.78\" yield=\"100\"/></target>" ) ) );
  BOOST_CHECK( !parses( wrap_scatter_target( "<target nuclide=\"Fe\"><line energy=\"0\" yield=\"100\"/></target>" ) ) );
  BOOST_CHECK( !parses( wrap_scatter_target( "<target nuclide=\"Fe\"><line energy=\"846.78\" yield=\"-5\"/></target>" ) ) );
  BOOST_CHECK( !parses( wrap_scatter_target( "<target nuclide=\"Fe\"><line energy=\"846.78\" yield=\"0\"/></target>" ) ) );
  BOOST_CHECK( !parses( wrap_scatter_target( "<target nuclide=\"Fe\"><line energy=\"846.78\" yield=\"100\" yield_uncert=\"-1\"/></target>" ) ) );
  
  // Flags are case-insensitive, and a line's isotope that is the target's own adds nothing
  {
    const TempXmlFile file( wrap_scatter_target( "<target nuclide=\"W182\" isotopic=\"True\">"
                                                 "<line energy=\"100.1\" yield=\"100\" iso=\"W182\"/></target>" ) );
    std::unique_ptr<ReactionGamma> db;
    BOOST_REQUIRE_NO_THROW( db.reset( new ReactionGamma( file.m_path, decay_db ) ) );
    vector<ReactionGamma::ReactionPhotopeak> lines;
    BOOST_REQUIRE_NO_THROW( db->gammas( "W182(n,n)", lines ) );
    BOOST_REQUIRE_EQUAL( lines.size(), 1 );
    BOOST_CHECK( lines[0].reaction->isotopic );
    BOOST_CHECK( lines[0].line && !lines[0].line->isotope );
  }
  
  // A name may write the outgoing particle of inelastic scattering with a prime
  {
    const TempXmlFile file( "<reactiongammas version=\"2\"><alphainelasticscatter><target nuclide=\"Fe\">"
                            "<line energy=\"846.78\" yield=\"100\"/></target></alphainelasticscatter></reactiongammas>" );
    std::unique_ptr<ReactionGamma> db;
    BOOST_REQUIRE_NO_THROW( db.reset( new ReactionGamma( file.m_path, decay_db ) ) );
    vector<ReactionGamma::ReactionPhotopeak> lines;
    BOOST_CHECK_NO_THROW( db->gammas( "Fe(a,a')", lines ) );
    BOOST_CHECK_EQUAL( lines.size(), 1 );
  }
}//BOOST_AUTO_TEST_CASE( invalidInput )


BOOST_AUTO_TEST_CASE( shippedDataFile )
{
  set_data_dir();

  const ReactionGamma * const db = ReactionGammaServer::database();
  const char * const init_error = ReactionGammaServer::init_error();
  BOOST_REQUIRE_MESSAGE( db, "Reaction database did not load: " << (init_error ? init_error : "") );

  BOOST_CHECK_GE( db->data_sources().size(), 4 );
  for( const std::unique_ptr<const ReactionGamma::DataSource> &src : db->data_sources() )
  {
    BOOST_REQUIRE( src );
    BOOST_CHECK( !src->id.empty() && !src->citation.empty() );
  }

  typedef ReactionGamma::Reaction::YieldType YieldType;

  size_t num_lines = 0, num_unknown = 0, num_calculated = 0;
  for( ReactionType type = ReactionType(0); type < NumReactionType; type = ReactionType(type + 1) )
  {
    for( const ReactionGamma::Reaction * const rctn : db->reactions( type ) )
    {
      BOOST_REQUIRE( rctn );
      BOOST_CHECK( rctn->targetElement || rctn->targetNuclide || (type == AnnihilationReaction) );
      BOOST_CHECK_MESSAGE( !rctn->gammas.empty(), rctn->name() << " has no lines" );

      if( (type == NeutronCapture) || (type == NeutronInelasticScatter) )
      {
        BOOST_CHECK_MESSAGE( !rctn->sources.empty(), rctn->name() << " has no source" );
        BOOST_CHECK_MESSAGE( !rctn->conditions.empty(), rctn->name() << " has no conditions" );
      }

      float prev_energy = 0.0f;
      for( const ReactionGamma::Reaction::EnergyYield &line : rctn->gammas )
      {
        ++num_lines;
        num_unknown += !line.yield_known();
        num_calculated += (line.yield_type == YieldType::Calculated);

        BOOST_CHECK_MESSAGE( std::isfinite( line.energy ) && (line.energy > 1.0f) && (line.energy < 25000.0f),
                             rctn->name() << " has a line with energy " << line.energy << " keV" );
        BOOST_CHECK_MESSAGE( line.energy >= prev_energy, rctn->name() << " lines are not in order of energy, at "
                             << line.energy << " keV" );
        prev_energy = line.energy;

        BOOST_CHECK_MESSAGE( std::isfinite( line.abundance ) && (line.abundance >= 0.0f),
                             rctn->name() << " " << line.energy << " keV has an invalid yield" );

        // No placeholder yields: a yield is either known and positive, or marked as not known
        BOOST_CHECK_MESSAGE( line.yield_known() == (line.abundance > 0.0f),
                             rctn->name() << " " << line.energy << " keV: yield " << line.abundance
                             << " but yield_known=" << line.yield_known() );

        // A computed yield must say where it is from, and how it was made
        if( line.yield_type == YieldType::Calculated )
        {
          BOOST_CHECK_MESSAGE( !line.remark.empty() && !rctn->line_sources( line ).empty(),
                               rctn->name() << " " << line.energy << " keV is calculated, but has no remark or source" );
        }

        if( line.isotope && rctn->targetElement )
          BOOST_CHECK_MESSAGE( line.isotope->atomicNumber == rctn->targetElement->atomicNumber,
                               rctn->name() << " " << line.energy << " keV is attributed to " << line.isotope->symbol );
      }//for( loop over lines )
    }//for( loop over reactions )
  }//for( loop over ReactionType )

  BOOST_CHECK_GT( num_lines, 42000 );
  BOOST_CHECK_GT( num_unknown, 50 );
  BOOST_TEST_MESSAGE( "Reaction data has " << num_lines << " lines; " << num_unknown
                      << " without a known yield, and " << num_calculated << " calculated." );

  // Some specific things
  vector<ReactionGamma::ReactionPhotopeak> lines;
  BOOST_REQUIRE_NO_THROW( db->gammas( "Fe(n,n)", lines ) );
  bool found_847 = false;
  for( const ReactionGamma::ReactionPhotopeak &line : lines )
  {
    if( fabs( line.energy - 846.78 ) < 0.01 )
    {
      found_847 = true;
      BOOST_CHECK_CLOSE( line.abundance, 1.0, 1.0E-4 );
      BOOST_REQUIRE( line.line && line.line->isotope );
      BOOST_CHECK_EQUAL( line.line->isotope->symbol, "Fe56" );
      BOOST_CHECK( line.line->yield_type == YieldType::Measured );
    }
  }
  BOOST_CHECK( found_847 );

  // The Baghdad Atlas has next to nothing below ~120 keV; the Fe-57 14.4 keV line is calculated
  bool found_14 = false;
  for( const ReactionGamma::ReactionPhotopeak &line : lines )
  {
    if( fabs( line.energy - 14.413 ) > 0.01 )
      continue;

    found_14 = true;
    BOOST_REQUIRE( line.line && line.line->isotope && line.reaction );
    BOOST_CHECK_EQUAL( line.line->isotope->symbol, "Fe57" );
    BOOST_CHECK( line.line->yield_type == YieldType::Calculated );
    BOOST_CHECK( line.yield_known() );
    BOOST_CHECK_GT( line.abundance, 0.001f );   // relative to the 846.78 keV line
    BOOST_CHECK_LT( line.abundance, 0.05f );
    BOOST_CHECK_GT( line.line->abundance_uncert, 0.0f );
    BOOST_CHECK( !line.remark.empty() );

    bool has_calc_source = false;
    for( const ReactionGamma::DataSource * const src : line.reaction->line_sources( *line.line ) )
      has_calc_source |= (src && (src->id == "Calc2026"));
    BOOST_CHECK( has_calc_source );
  }//for( loop over Fe(n,n) lines )
  BOOST_CHECK( found_14 );
  BOOST_CHECK_GT( num_calculated, size_t(100) );

  // ... and is found by a search on the isotope
  BOOST_REQUIRE_NO_THROW( db->gammas( "Fe57(n,n)", lines ) );
  found_14 = false;
  for( const ReactionGamma::ReactionPhotopeak &line : lines )
    found_14 |= (fabs( line.energy - 14.413 ) < 0.01);
  BOOST_CHECK( found_14 );

  // Mg-24(a,a') 1368.6 keV was observed, but not quantified
  BOOST_REQUIRE_NO_THROW( db->gammas( "Mg24(a,a)", lines ) );
  BOOST_REQUIRE_EQUAL( lines.size(), 1 );
  BOOST_CHECK( !lines[0].yield_known() );
  BOOST_REQUIRE( lines[0].line );
  BOOST_CHECK( lines[0].line->doppler_broadened );

  // The enriched W-182 sample is separate from natural tungsten
  string names;
  BOOST_REQUIRE_NO_THROW( names = db->gammas( "W182(n,n)", lines ) );
  BOOST_CHECK_EQUAL( names, "W182(n,n)" );
  for( const ReactionGamma::ReactionPhotopeak &line : lines )
    BOOST_CHECK( line.reaction && line.reaction->isotopic );

  BOOST_REQUIRE_NO_THROW( names = db->gammas( "W(n,n)", lines ) );
  BOOST_CHECK_EQUAL( names, "W(n,n)" );
  for( const ReactionGamma::ReactionPhotopeak &line : lines )
    BOOST_CHECK( line.reaction && !line.reaction->isotopic );

  // Natural aluminium (was mislabeled Al26 before 2026)
  BOOST_REQUIRE_NO_THROW( names = db->gammas( "Al(n,n)", lines ) );
  BOOST_CHECK_EQUAL( names, "Al(n,n)" );
  BOOST_CHECK_GT( lines.size(), 20 );
  BOOST_CHECK_THROW( db->gammas( "Al26(n,n)", lines ), std::exception );

  // Fast-neutron (n,p) and (n,alpha) reactions; the Baghdad Atlas has their lines among those of the
  //  element, and on the same scale
  BOOST_REQUIRE_NO_THROW( names = db->gammas( "Ca40(n,p)", lines ) );
  BOOST_CHECK_EQUAL( names, "Ca(n,p)" );
  float ca_np_770 = -1.0f;
  for( const ReactionGamma::ReactionPhotopeak &line : lines )
  {
    BOOST_REQUIRE( line.reaction && line.line );
    BOOST_CHECK( line.reaction->type == NeutronProton );
    BOOST_REQUIRE( line.reaction->productNuclide );
    BOOST_CHECK_EQUAL( line.reaction->productNuclide->symbol, "K40" );
    BOOST_CHECK( !line.reaction->sources.empty() && !line.reaction->conditions.empty() );
    if( fabs( line.energy - 770.3 ) < 0.05 )
    {
      ca_np_770 = line.abundance;
      BOOST_CHECK( line.yield_known() && (line.line->abundance_uncert > 0.0f) );
    }
  }//for( loop over Ca40(n,p) lines )
  BOOST_CHECK_GT( ca_np_770, 0.0f );

  BOOST_REQUIRE_NO_THROW( db->gammas( "Ca(n,n)", lines ) );
  bool ca_nn_has_770 = false;
  for( const ReactionGamma::ReactionPhotopeak &line : lines )
  {
    if( fabs( line.energy - 770.3 ) < 0.05 )
    {
      ca_nn_has_770 = true;
      BOOST_CHECK_CLOSE( line.abundance, ca_np_770, 1.0E-4 );
      BOOST_CHECK( line.remark.find( "Ca40(n,p)K40" ) != string::npos );
    }
  }
  BOOST_CHECK( ca_nn_has_770 );

  BOOST_REQUIRE_NO_THROW( names = db->gammas( "S32(n,a)", lines ) );
  BOOST_CHECK_EQUAL( names, "S(n,a)" );
  BOOST_CHECK_EQUAL( lines.size(), 3 );  // Two of the Atlas, and one measured with fission neutrons
  BOOST_CHECK_NO_THROW( db->gammas( "B10(n,a)", lines ) );

  // The decay of the (n,alpha) product is a delayed line
  BOOST_REQUIRE_NO_THROW( db->gammas( "Al27(n,a)", lines ) );
  BOOST_REQUIRE( !lines.empty() );
  for( const ReactionGamma::ReactionPhotopeak &line : lines )
    BOOST_CHECK( line.line && line.line->delayed );

  // The noble gases are not in the Atlas; their (n,n') lines are calculated only
  BOOST_REQUIRE_NO_THROW( names = db->gammas( "Ar(n,n)", lines ) );
  BOOST_CHECK_EQUAL( names, "Ar(n,n)" );
  bool found_ar_1461 = false;
  for( const ReactionGamma::ReactionPhotopeak &line : lines )
  {
    BOOST_REQUIRE( line.line );
    BOOST_CHECK( line.line->yield_type == YieldType::Calculated );
    if( fabs( line.energy - 1460.82 ) < 0.05 )
    {
      found_ar_1461 = true;
      BOOST_CHECK_CLOSE( line.abundance, 1.0, 1.0E-4 );
      BOOST_REQUIRE( line.line->isotope );
      BOOST_CHECK_EQUAL( line.line->isotope->symbol, "Ar40" );
    }
  }
  BOOST_CHECK( found_ar_1461 );
  for( const char * const el : { "Ne(n,n)", "Kr(n,n)", "Xe(n,n)" } )
    BOOST_CHECK_NO_THROW( db->gammas( el, lines ) );

  // Capture lines know which isotope captures, and whether they are from the decay of the product
  BOOST_REQUIRE_NO_THROW( db->gammas( "H(n,g)", lines ) );
  bool found_2223 = false;
  for( const ReactionGamma::ReactionPhotopeak &line : lines )
  {
    if( fabs( line.energy - 2223.25 ) > 0.05 )
      continue;
    found_2223 = true;
    BOOST_REQUIRE( line.line && line.line->isotope );
    BOOST_CHECK_EQUAL( line.line->isotope->symbol, "H1" );
    BOOST_CHECK( !line.line->delayed );
  }
  BOOST_CHECK( found_2223 );

  BOOST_REQUIRE_NO_THROW( db->gammas( "Al(n,g)", lines ) );
  bool found_al_1779 = false, found_al_7724 = false;
  for( const ReactionGamma::ReactionPhotopeak &line : lines )
  {
    BOOST_REQUIRE( line.line );
    if( fabs( line.energy - 1778.92 ) < 0.05 )
    {
      found_al_1779 = true;
      BOOST_CHECK( line.line->delayed );      // the decay of Al28
      BOOST_CHECK( line.line->isotope && (line.line->isotope->symbol == "Al27") );
    }else if( fabs( line.energy - 7724.03 ) < 0.05 )
    {
      found_al_7724 = true;
      BOOST_CHECK( !line.line->delayed );
      BOOST_CHECK( line.line->isotope && (line.line->isotope->symbol == "Al27") );
    }
  }//for( loop over Al(n,g) lines )
  BOOST_CHECK( found_al_1779 && found_al_7724 );

  // The yields of an element are in proportion to the IAEA cross sections per atom of the element
  //  (before 2026 the isotopic abundance was in them twice, and Cr 7938 keV was the strongest line)
  BOOST_REQUIRE_NO_THROW( db->gammas( "Cr(n,g)", lines ) );
  bool found_cr_835 = false, found_cr_7938 = false;
  for( const ReactionGamma::ReactionPhotopeak &line : lines )
  {
    BOOST_REQUIRE( line.line && line.reaction );
    BOOST_CHECK_LE( line.abundance, 1.0f + 1.0E-6f );
    if( fabs( line.energy - 834.849 ) < 0.01 )
    {
      found_cr_835 = true;
      BOOST_CHECK_CLOSE( line.abundance, 1.0, 1.0E-3 );
      BOOST_CHECK( line.line->isotope && (line.line->isotope->symbol == "Cr53") );
      BOOST_CHECK_CLOSE( line.reaction->yield_100_cross_section, 1.38, 0.01 );  // barns
    }else if( fabs( line.energy - 7938.46 ) < 0.01 )
    {
      found_cr_7938 = true;
      BOOST_CHECK_CLOSE( line.abundance, 0.424/1.38, 0.01 );
      BOOST_CHECK( line.line->isotope && (line.line->isotope->symbol == "Cr52") );
      BOOST_CHECK_CLOSE( line.line->abundance_uncert, 0.011/1.38, 5.0 );
    }
  }//for( loop over Cr(n,g) lines )
  BOOST_CHECK( found_cr_835 && found_cr_7938 );

  // ... so a line of the element can be asked for by its isotope
  BOOST_REQUIRE_NO_THROW( db->gammas( "Cd113(n,g)", lines ) );
  bool found_cd_558 = false;
  for( const ReactionGamma::ReactionPhotopeak &line : lines )
  {
    found_cd_558 |= (fabs( line.energy - 558.32 ) < 0.1);
    BOOST_CHECK( line.line && line.line->isotope && (line.line->isotope->symbol == "Cd113") );
  }
  BOOST_CHECK( found_cd_558 );

  // The IAEA data has the Cd110 245.3 keV line at 274 b, two hundred times all of Cd110's capture;
  //  the Cd110 lines are scaled down to what its capture cross section allows
  BOOST_REQUIRE_NO_THROW( db->gammas( "Cd(n,g)", lines ) );
  bool found_cd_245 = false;
  for( const ReactionGamma::ReactionPhotopeak &line : lines )
  {
    BOOST_REQUIRE( line.line );
    if( (fabs( line.energy - 245.3 ) < 0.01) && line.line->isotope && (line.line->isotope->symbol == "Cd110") )
    {
      found_cd_245 = true;
      BOOST_CHECK_LT( line.abundance, 1.0E-3f );
    }
  }//for( loop over Cd(n,g) lines )
  BOOST_CHECK( found_cd_245 );

  // U capture: the lines of the natural radioactivity of U (185.7 keV of U235 was the strongest)
  //  are not capture gammas and are not listed, so the strongest line (100) is one of capture; the
  //  decay gammas of Np239, which U238 capture makes, are U lines
  BOOST_REQUIRE_NO_THROW( db->gammas( "U(n,g)", lines ) );
  bool found_u_186 = false, found_u_75 = false, found_np239_106 = false;
  for( const ReactionGamma::ReactionPhotopeak &line : lines )
  {
    BOOST_REQUIRE( line.line && line.reaction );
    if( fabs( line.energy - 185.715 ) < 0.01 )
    {
      found_u_186 = true;
    }else if( fabs( line.energy - 74.664 ) < 0.01 )
    {
      found_u_75 = true;     // the decay of U239
      BOOST_CHECK_CLOSE( line.abundance, 1.0, 1.0E-3 );
      BOOST_CHECK_CLOSE( line.reaction->yield_100_cross_section, 1.3, 1.0 );  // barns
    }else if( fabs( line.energy - 106.123 ) < 0.01 )
    {
      found_np239_106 = true;
      BOOST_CHECK( line.line->delayed && line.yield_known() );
      BOOST_CHECK( line.line->isotope && (line.line->isotope->symbol == "U238") );
    }
  }//for( loop over U(n,g) lines )
  BOOST_CHECK( !found_u_186 && found_u_75 && found_np239_106 );

  // The primary gammas of Np237 and Pu239 that have no published intensity
  const vector<pair<string,double>> no_intensity = {
    { "Np237(n,g)", 5162.8 }, { "Np237(n,g)", 5202.2 }, { "Pu239(n,g)", 4652.7 },
    { "Pu239(n,g)", 4757.7 }, { "Pu239(n,g)", 5045.8 }, { "Pu239(n,g)", 5094.8 }
  };

  // Isotopes of elements the IAEA capture data does not have
  for( const char * const nuc : { "Tc99(n,g)", "Np237(n,g)", "Pu239(n,g)", "Am241(n,g)" } )
  {
    BOOST_REQUIRE_NO_THROW( names = db->gammas( nuc, lines ) );
    BOOST_CHECK_EQUAL( names, nuc );
    BOOST_CHECK( !lines.empty() );
    for( const ReactionGamma::ReactionPhotopeak &line : lines )
    {
      BOOST_CHECK( line.reaction && line.reaction->isotopic );
      const bool unknown = std::any_of( begin(no_intensity), end(no_intensity),
        [&]( const pair<string,double> &val ){ return (val.first == nuc) && (fabs(val.second - line.energy) < 0.1); } );
      BOOST_CHECK_MESSAGE( line.yield_known() != unknown, nuc << " " << line.energy );
    }
  }//for( isotopes the IAEA capture data does not have )
}//BOOST_AUTO_TEST_CASE( shippedDataFile )


// The lines added December 2026: capture on Pu242 and U234, primary gammas, (n,n') lines the Baghdad
//  Atlas does not list, and more product-level gammas of the alpha reactions.
BOOST_AUTO_TEST_CASE( shippedDataAdditions )
{
  set_data_dir();

  const ReactionGamma * const db = ReactionGammaServer::database();
  BOOST_REQUIRE( db );

  // The line of `rctn` nearest `energy`, which must be within 0.05 keV
  const auto get_line = [db]( const string &rctn, const double energy ) -> ReactionGamma::ReactionPhotopeak {
    vector<ReactionGamma::ReactionPhotopeak> lines;
    BOOST_REQUIRE_NO_THROW( db->gammas( rctn, lines ) );
    BOOST_REQUIRE_MESSAGE( !lines.empty(), "no lines for " << rctn );
    const vector<ReactionGamma::ReactionPhotopeak>::const_iterator pos
      = std::min_element( begin(lines), end(lines), [energy]( const ReactionGamma::ReactionPhotopeak &lhs,
                                                              const ReactionGamma::ReactionPhotopeak &rhs ){
          return fabs(lhs.energy - energy) < fabs(rhs.energy - energy);
        } );
    BOOST_CHECK_MESSAGE( fabs(pos->energy - energy) < 0.05, rctn << " has no " << energy << " keV line" );
    return *pos;
  };//get_line

  // Pu242(n,g): 287.4 keV is the strongest line, 416.5 keV the next; primaries are on the same scale
  BOOST_CHECK_CLOSE( get_line( "Pu242(n,g)", 287.4 ).abundance, 1.0, 0.01 );
  BOOST_CHECK_CLOSE( get_line( "Pu242(n,g)", 416.5 ).abundance, 1.16/8.51, 1.0 );
  BOOST_CHECK_CLOSE( get_line( "Pu242(n,g)", 3519.1 ).abundance, 0.05/8.51, 1.0 );
  for( const double energy : { 242.0, 275.1, 343.9, 402.6, 526.2, 564.7, 813.8, 1176.5 } )
    BOOST_CHECK( get_line( "Pu242(n,g)", energy ).yield_known() );

  BOOST_CHECK_CLOSE( get_line( "U234(n,g)", 637.77 ).abundance, 1.0, 0.01 );

  // Primary gammas: the strongest of Np237, Am241 and Am243 are about 1% of the strongest line, as the three
  //  have the same spacing of resonances (the ENSDF scale of the Np237 ones is ten times too high)
  for( const pair<const char *,double> &primary : { make_pair("Np237(n,g)",5352.0), make_pair("Am241(n,g)",5174.0),
                                                    make_pair("Am243(n,g)",4909.5) } )
  {
    const ReactionGamma::ReactionPhotopeak line = get_line( primary.first, primary.second );
    BOOST_CHECK_MESSAGE( line.yield_known() && (line.abundance > 0.003) && (line.abundance < 0.03),
                         primary.first << " " << primary.second << ": " << line.abundance );
    BOOST_CHECK( line.line && (line.line->yield_type != ReactionGamma::Reaction::YieldType::Measured) );
  }//for( loop over primary gammas )
  BOOST_CHECK( get_line( "Np237(n,g)", 2630.7 ).yield_known() );
  BOOST_CHECK( get_line( "Pu240(n,g)", 3883.89 ).yield_known() );
  BOOST_CHECK( !get_line( "Pu239(n,g)", 4652.7 ).yield_known() );

  // Capture by an isotope that is a negligible part of its element: there when asked for by isotope,
  //  and far too weak to matter in the element
  const ReactionGamma::ReactionPhotopeak gd158 = get_line( "Gd158(n,g)", 507.727 );
  BOOST_CHECK( gd158.yield_known() && gd158.line && gd158.line->isotope && (gd158.line->isotope->symbol == "Gd158") );
  BOOST_CHECK_LT( get_line( "Gd(n,g)", 507.727 ).abundance, 1.0E-4 );
  BOOST_CHECK_LT( get_line( "Pb(n,g)", 1567.1 ).abundance, 0.01 );

  // (n,n') lines the Atlas does not list, on the scale of their element
  for( const pair<const char *,double> &added : { make_pair("U(n,n)",1209.2), make_pair("Gd(n,n)",762.69),
        make_pair("Pb(n,n)",510.74), make_pair("Cu(n,n)",955.0), make_pair("Nd(n,n)",601.57), make_pair("K(n,n)",1593.4),
        make_pair("Ba(n,n)",516.7), make_pair("Mo(n,n)",791.646), make_pair("Nb(n,n)",964.0), make_pair("Ga(n,n)",430.31),
        make_pair("Ge(n,n)",1113.6), make_pair("Sn(n,n)",515.78), make_pair("Sr(n,n)",4035.5), make_pair("Ce(n,n)",1877.51),
        make_pair("Au(n,n)",594.4), make_pair("Au(n,n)",433.1), make_pair("Au(n,n)",234.4), make_pair("Cu(n,n)",1119.0),
        make_pair("Cu(n,n)",1261.0), make_pair("Cu(n,n)",3355.2) } )
  {
    const ReactionGamma::ReactionPhotopeak line = get_line( added.first, added.second );
    BOOST_CHECK_MESSAGE( line.yield_known() && (line.abundance < 0.25), added.first << " " << added.second );
  }

  // The Atlas line of Cu at 1050.7 keV (2.6%) is two lines, which share its yield
  const double cu_doublet = get_line( "Cu(n,n)", 1049.0 ).abundance + get_line( "Cu(n,n)", 1052.0 ).abundance;
  BOOST_CHECK( (cu_doublet > 0.02) && (cu_doublet < 0.04) );

  // Lines measured with fission neutrons, on the same scale as the Atlas
  BOOST_CHECK_CLOSE( get_line( "K(n,n)", 2143.71 ).abundance, 0.0470, 2.0 );
  BOOST_CHECK_CLOSE( get_line( "Nd(n,n)", 1323.43 ).abundance, 0.0335, 2.0 );
  BOOST_CHECK( get_line( "Tb(n,n)", 103.6 ).yield_known() );
  // ... with the values of the papers, typed in from their tables
  BOOST_CHECK_CLOSE( get_line( "Ni58(n,p)", 58.49 ).abundance, 0.0139, 1.0 );
  BOOST_CHECK_CLOSE( get_line( "Ca40(n,p)", 29.83 ).abundance, 15.89, 1.0 );
  BOOST_CHECK_CLOSE( get_line( "Ce(n,n)", 1877.51 ).abundance, 0.0065, 1.0 );
  BOOST_CHECK_CLOSE( get_line( "Tb(n,n)", 183.10 ).abundance, 0.127, 1.0 );
  // Sm is not on the scale of the Atlas in its paper (12.1 for this line)
  BOOST_CHECK( get_line( "Sm(n,n)", 1049.04 ).abundance < 0.09 );

  // The lines of (n,p) and (n,a) reactions, of samples of the element, are lines of the element as well
  const vector<pair<string,string>> also_in_element = {
    { "K39(n,p)", "K(n,n)" }, { "S32(n,p)", "S(n,n)" }, { "S32(n,a)", "S(n,n)" }, { "Ca40(n,p)", "Ca(n,n)" },
    { "Ni58(n,p)", "Ni(n,n)" }, { "Cl35(n,p)", "Cl(n,n)" }, { "Cl35(n,a)", "Cl(n,n)" }
  };
  for( const pair<string,string> &names : also_in_element )
  {
    vector<ReactionGamma::ReactionPhotopeak> reaction_lines;
    BOOST_REQUIRE_NO_THROW( db->gammas( names.first, reaction_lines ) );
    BOOST_CHECK( !reaction_lines.empty() );
    for( const ReactionGamma::ReactionPhotopeak &line : reaction_lines )
      BOOST_CHECK_CLOSE( get_line( names.second, line.energy ).abundance, line.abundance, 0.1 );
  }

  // One gamma is one line, when the Atlas and another source have it at a slightly different energy, and an Atlas
  //  line that is two gammas is not listed along with them
  const vector<tuple<string,double,double,size_t>> num_lines = {
    { "Tb(n,n)", 147.5, 149.5, 1 }, { "Tb(n,n)", 182.5, 185.5, 2 }, { "Tb(n,n)", 1092.0, 1096.0, 2 },
    { "Dy(n,n)", 291.5, 295.5, 2 }, { "La(n,n)", 1253.0, 1258.0, 2 }, { "Cu(n,n)", 1048.0, 1053.0, 2 }
  };
  for( const tuple<string,double,double,size_t> &range : num_lines )
  {
    vector<ReactionGamma::ReactionPhotopeak> lines;
    BOOST_REQUIRE_NO_THROW( db->gammas( get<0>(range), lines ) );
    const size_t num = std::count_if( begin(lines), end(lines), [&]( const ReactionGamma::ReactionPhotopeak &line ){
      return (line.energy > get<1>(range)) && (line.energy < get<2>(range));
    } );
    BOOST_CHECK_MESSAGE( num == get<3>(range), get<0>(range) << " has " << num << " lines from " << get<1>(range) );
  }

  // Lines that were calculated on too high a scale: now measured, or within the total inelastic cross section
  BOOST_CHECK_CLOSE( get_line( "U(n,n)", 103.5 ).abundance, 0.71, 2.0 );
  BOOST_CHECK_CLOSE( get_line( "U(n,n)", 44.915 ).abundance, 0.034, 2.0 );
  BOOST_CHECK( get_line( "Hf(n,n)", 93.324 ).abundance < 0.5 );
  BOOST_CHECK_CLOSE( get_line( "Er(n,n)", 79.804 ).abundance, 0.69, 2.0 );
  const double dy_80 = get_line( "Dy(n,n)", 80.659 ).abundance;
  BOOST_CHECK( (dy_80 > 2.5) && (dy_80 < 3.6) );
  // The sample of the Ca measurement was a carbonate: the lines of its oxygen are not lines of Ca
  vector<ReactionGamma::ReactionPhotopeak> ca_lines;
  BOOST_REQUIRE_NO_THROW( db->gammas( "Ca(n,n)", ca_lines ) );
  for( const ReactionGamma::ReactionPhotopeak &line : ca_lines )
    BOOST_CHECK( fabs(line.energy - 6129.5) > 3.0 );

  // Lines the Atlas has, but that newer measurements show, or suspect, are not of the element, were removed
  const vector<pair<string,vector<double>>> removed_lines = {
    { "Cu(n,n)", { 525.0, 1013.5, 1955.4 } },
    { "Al(n,n)", { 4307.0 } },
    { "Cl(n,n)", { 824.8, 922.0, 1676.4, 2832.9, 3195.9 } },
    { "Ti(n,n)", { 134.8, 708.2, 962.8, 1613.6, 1911.2, 1932.6, 2088.2, 2140.5, 2575.1, 3287.0 } },
    { "Fe(n,n)", { 1213.0, 1454.5, 1528.6, 1760.8, 3634.9, 4541.7 } },
    { "Sm(n,n)", { 228.5, 361.6 } }
  };
  for( const pair<string,vector<double>> &removed : removed_lines )
  {
    vector<ReactionGamma::ReactionPhotopeak> lines;
    BOOST_REQUIRE_NO_THROW( db->gammas( removed.first, lines ) );
    for( const ReactionGamma::ReactionPhotopeak &line : lines )
    {
      for( const double energy : removed.second )
        BOOST_CHECK_MESSAGE( fabs(line.energy - energy) > 0.3, removed.first << " still has a " << energy << " keV line" );
    }
  }//for( loop over removed_lines )

  // ... but not these, that are known gammas of Fe56 and Fe57
  for( const double energy : { 2027.0, 2062.4, 2192.9 } )
    BOOST_CHECK( get_line( "Fe(n,n)", energy ).yield_known() );

  // Yields that were calculated, and are now from a measurement: Gd157 95.7 keV was 58.1, W183 107.9 keV was 17
  const ReactionGamma::ReactionPhotopeak gd_96 = get_line( "Gd(n,n)", 95.7 ), w_108 = get_line( "W(n,n)", 107.931 );
  BOOST_CHECK( (gd_96.abundance > 0.10) && (gd_96.abundance < 0.20) );
  BOOST_CHECK( (w_108.abundance > 0.25) && (w_108.abundance < 0.45) );

  // Energies that were off with the energy scale of the Atlas
  get_line( "Mn(n,n)", 2976.1 );   // was 2977.5
  get_line( "Co(n,n)", 2585.8 );   // was 2586.8
  get_line( "Br(n,n)", 1513.0 );   // was 1511.7

  // Li7(a,n)B10 has no measured yields
  for( const double energy : { 414.1, 718.353, 1021.7, 1435.8, 1740.0, 2154.1, 4054.8, 4772.8 } )
    BOOST_CHECK( !get_line( "Li7(a,n)", energy ).yield_known() );
  BOOST_CHECK( get_line( "Li7(a,n)", 1021.7 ).line->doppler_broadened );
  BOOST_CHECK( get_line( "F19(a,p)", 4088.4 ).yield_known() );
  BOOST_CHECK( !get_line( "K39(a,p)", 1227.65 ).yield_known() );
}//BOOST_AUTO_TEST_CASE( shippedDataAdditions )


BOOST_AUTO_TEST_CASE( unknownYieldReferenceLines )
{
  set_data_dir();

  RefLineInput input;
  input.m_input_txt = "Mg(a,a)";
  input.m_showGammas = true;
  input.m_showXrays = true;

  std::shared_ptr<ReferenceLineInfo> ref_lines;
  BOOST_REQUIRE_NO_THROW( ref_lines = ReferenceLineInfo::generateRefLineInfo( input ) );
  BOOST_REQUIRE( ref_lines );
  BOOST_CHECK( ref_lines->m_validity == ReferenceLineInfo::InputValidity::Valid );
  BOOST_CHECK( ref_lines->m_source_type == ReferenceLineInfo::SourceType::Reaction );

  const ReferenceLineInfo::RefLine *unknown_line = nullptr, *known_line = nullptr;
  for( const ReferenceLineInfo::RefLine &line : ref_lines->m_ref_lines )
  {
    if( fabs( line.m_energy - 1368.625 ) < 0.01 )
      unknown_line = &line;
    else if( fabs( line.m_energy - 585.028 ) < 0.01 )
      known_line = &line;
  }

  BOOST_REQUIRE_MESSAGE( unknown_line, "The Mg-24 1368.6 keV line, of unknown yield, should be a reference line" );
  BOOST_REQUIRE( known_line );

  BOOST_CHECK( unknown_line->m_intensity_unknown );
  BOOST_CHECK_CLOSE( unknown_line->m_normalized_intensity, ReferenceLineInfo::RefLine::sm_unknown_intensity_height, 1.0E-6 );
  BOOST_CHECK( !unknown_line->m_major_line );
  BOOST_CHECK( SpecUtils::icontains( unknown_line->m_decaystr, "not known" ) );

  BOOST_CHECK( !known_line->m_intensity_unknown );
  BOOST_CHECK_CLOSE( known_line->m_normalized_intensity, 1.0, 1.0E-6 );

  // The chart is told which lines have no known amplitude
  string json;
  ref_lines->toJson( json );
  BOOST_CHECK_MESSAGE( json.find( "\"unk\":1" ) != string::npos, "JSON should flag the unknown-amplitude line: " << json );

  // A reaction where every yield is known does not get the flag
  input.m_input_txt = "Fe(n,g)";
  BOOST_REQUIRE_NO_THROW( ref_lines = ReferenceLineInfo::generateRefLineInfo( input ) );
  BOOST_REQUIRE( ref_lines );
  for( const ReferenceLineInfo::RefLine &line : ref_lines->m_ref_lines )
    BOOST_CHECK( !line.m_intensity_unknown );
  json.clear();
  ref_lines->toJson( json );
  BOOST_CHECK( json.find( "\"unk\"" ) == string::npos );

  // A reaction with no known yield at all (Cr52(a,a'), not seen in the 5 MeV alpha data) still
  //  gives its line
  input.m_input_txt = "Cr52(a,a)";
  BOOST_REQUIRE_NO_THROW( ref_lines = ReferenceLineInfo::generateRefLineInfo( input ) );
  BOOST_REQUIRE( ref_lines );
  BOOST_CHECK( ref_lines->m_validity == ReferenceLineInfo::InputValidity::Valid );
  BOOST_CHECK_GE( ref_lines->m_ref_lines.size(), 1 );
  for( const ReferenceLineInfo::RefLine &line : ref_lines->m_ref_lines )
  {
    BOOST_CHECK( line.m_intensity_unknown );
    BOOST_CHECK( std::isfinite( line.m_normalized_intensity ) );
  }
}//BOOST_AUTO_TEST_CASE( unknownYieldReferenceLines )


BOOST_AUTO_TEST_CASE( peakSourceAssignment )
{
  // Assigning a reaction line to a peak from text, as the peak table, peak CSV files, the LLM tools
  //  and fitting with reference lines showing all do.
  set_data_dir();
  BOOST_REQUIRE( ReactionGammaServer::database() );
  
  const auto assign = []( const double energy, const string &label ) -> PeakDef {
    PeakDef peak( energy, 1.0, 1000.0 );
    const PeakModel::SetGammaSource result = PeakModel::setNuclideXrayReaction( peak, label, -1.0 );
    BOOST_CHECK_MESSAGE( result != PeakModel::SetGammaSource::FailedSourceChange, "Could not assign '" + label + "'" );
    return peak;
  };//assign lambda
  
  // A reaction named by an isotope is not taken for the nuclide
  PeakDef peak = assign( 100.1, "W182(n,n) 100.100000 keV" );
  BOOST_CHECK( peak.reaction() && (peak.reaction()->name() == "W182(n,n)") && !peak.parentNuclide() );
  
  peak = assign( 5575.0, "Pu239(n,g) 5575.000000 keV" );
  BOOST_CHECK( peak.reaction() && (peak.reaction()->name() == "Pu239(n,g)") && !peak.parentNuclide() );
  BOOST_CHECK_CLOSE( peak.reactionEnergy(), 5575.0, 1.0E-3 );
  
  // The line is chosen from every target the name gives, and the peak gets the target that has it
  peak = assign( 211.0, "Fe(n,p) 211.000000 keV" );
  BOOST_REQUIRE( peak.reaction() );
  BOOST_CHECK_EQUAL( peak.reaction()->name(), "Fe(n,p)" );
  BOOST_CHECK( peak.reaction()->targetNuclide && (peak.reaction()->targetNuclide->symbol == "Fe56") );
  BOOST_CHECK_CLOSE( peak.reactionEnergy(), 211.0, 0.1 );
  
  peak = assign( 585.0, "Mg(a,a) 585.000000 keV" );
  BOOST_REQUIRE( peak.reaction() );
  BOOST_CHECK( peak.reaction()->targetNuclide && (peak.reaction()->targetNuclide->symbol == "Mg25") );
  BOOST_CHECK_CLOSE( peak.reactionEnergy(), 585.03, 0.01 );
  
  // A nuclide is still a nuclide, and an element's reaction still works
  peak = assign( 661.66, "Cs137 661.657 keV" );
  BOOST_CHECK( peak.parentNuclide() && !peak.reaction() );
  peak = assign( 846.78, "Fe(n,n) 846.780000 keV" );
  BOOST_CHECK( peak.reaction() && (peak.reaction()->name() == "Fe(n,n)") );
}//BOOST_AUTO_TEST_CASE( peakSourceAssignment )


BOOST_AUTO_TEST_CASE( energySearchUnknownYield )
{
  // The Nuclide Search shows "?" for the B.R. of a reaction line the data has no yield for (the
  //  Mg24(a,a) 1368.6 keV line); sorting by that column must not read the text as a number.
  set_data_dir();
  BOOST_REQUIRE( ReactionGammaServer::database() );
  
  const vector<double> energies{ 1368.6 }, windows{ 1.0 };
  IsotopeSearchByEnergyModel::SearchResults answer;
  IsotopeSearchByEnergyModel::reactionsWithAllEnergies( energies, windows, nullptr, nullptr, {}, {}, {}, answer );
  
  size_t num_unknown = 0;
  for( const vector<IsotopeSearchByEnergyModel::IsotopeMatch> &match : answer )
  {
    for( const IsotopeSearchByEnergyModel::IsotopeMatch &m : match )
    {
      if( m.m_reaction && !m.m_reactionEnergy.yield_known() )
      {
        num_unknown += 1;
        BOOST_CHECK( m.m_displayData[IsotopeSearchByEnergyModel::BranchRatio] == "?" );
      }
    }
  }//for( loop over matches )
  BOOST_CHECK( num_unknown > 0 );
  
  for( const Wt::SortOrder order : { Wt::SortOrder::Ascending, Wt::SortOrder::Descending } )
    BOOST_CHECK_NO_THROW( IsotopeSearchByEnergyModel::sortData( answer, energies,
                                                  IsotopeSearchByEnergyModel::BranchRatio, order ) );
}//BOOST_AUTO_TEST_CASE( energySearchUnknownYield )
