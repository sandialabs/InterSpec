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
#ifdef _WIN32
  #define WIN32_LEAN_AND_MEAN
  #include <winsock2.h>
  #include <windows.h>
#endif

#define BOOST_TEST_MODULE test_NuclideAgeSensitivity_suite
#include <boost/test/included/unit_test.hpp>

#include <cmath>
#include <cfloat>
#include <chrono>
#include <string>
#include <vector>
#include <cstdio>
#include <iostream>

#include "SpecUtils/StringAlgo.h"
#include "SpecUtils/Filesystem.h"

#include "SandiaDecay/SandiaDecay.h"

#include "InterSpec/PeakDef.h"
#include "InterSpec/InterSpec.h"
#include "InterSpec/PhysicalUnits.h"
#include "InterSpec/DecayDataBaseServer.h"
#include "InterSpec/NuclideAgeSensitivity.h"
#include "InterSpec/ShieldingSourceFitCalc.h"

using namespace std;
using namespace AgeSensitivity;

namespace
{
  std::string g_data_dir = "";
  bool g_dump_flips = false;
  std::string g_dump_table;  //Nuclide whose age table to print, from `--dump-table=<nuc>`
  std::string g_describe;    //Comma-separated nuclides to summarize, from `--describe=<nuc>,<nuc>`

  const SandiaDecay::SandiaDecayDataBase *database()
  {
    static bool s_have_init = false;
    if( !s_have_init )
    {
      s_have_init = true;

      const int argc = boost::unit_test::framework::master_test_suite().argc;
      char **argv = boost::unit_test::framework::master_test_suite().argv;
      for( int i = 1; i < argc; ++i )
      {
        const string arg = argv[i];
        if( arg.find("--datadir=") == 0 )
          g_data_dir = arg.substr( 10 );
        if( arg == "--dump-flips" )
          g_dump_flips = true;
        if( arg.find("--dump-table=") == 0 )
          g_dump_table = arg.substr( 13 );
        if( arg.find("--describe=") == 0 )
          g_describe = arg.substr( 11 );
      }

      SpecUtils::ireplace_all( g_data_dir, "%20", " " );
      if( g_data_dir.empty() )
      {
        for( const char * const d : { "data", "../data", "../../data", "../../../data" } )
        {
          if( SpecUtils::is_file( SpecUtils::append_path(d, "sandia.decay.xml") ) )
          {
            g_data_dir = d;
            break;
          }
        }
      }

      BOOST_REQUIRE_MESSAGE( !g_data_dir.empty(), "Could not find the data directory (--datadir=...)" );
      const string decay_xml = SpecUtils::append_path( g_data_dir, "sandia.decay.xml" );
      BOOST_REQUIRE_NO_THROW( DecayDataBaseServer::setDecayXmlFile( decay_xml ) );
      BOOST_REQUIRE_NO_THROW( InterSpec::setStaticDataDirectory( g_data_dir ) );
    }//if( !s_have_init )

    const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
    BOOST_REQUIRE( db );
    return db;
  }//database()


  const SandiaDecay::Nuclide *nuclide( const string &name )
  {
    const SandiaDecay::Nuclide * const nuc = database()->nuclide( name );
    BOOST_REQUIRE_MESSAGE( nuc, "No nuclide " + name );
    return nuc;
  }


  /** Copy of the pre-2026-12 `PeakDef::ageFitNotAllowed`, for the classification flip table. */
  bool old_gives_off_gammas( const SandiaDecay::Nuclide *nuc )
  {
    if( !nuc )
      return false;
    for( const SandiaDecay::Transition *t : nuc->decaysToChildren )
    {
      for( const SandiaDecay::RadParticle &p : t->products )
        if( p.type == SandiaDecay::GammaParticle )
          return true;
      if( old_gives_off_gammas( t->child ) )
        return true;
    }
    return false;
  }

  bool old_age_fit_not_allowed( const SandiaDecay::Nuclide *nuc )
  {
    if( !nuc || nuc->decaysToStableChildren() )
      return true;
    const double hl = nuc->halfLife;
    const double prompt = nuc->promptEquilibriumHalfLife();
    const double secular = nuc->secularEquilibriumHalfLife();
    const bool simpleFast = ( (prompt > DBL_MIN) && (prompt < 0.01*hl) && (secular < hl)
                             && (prompt < 86400.0*SandiaDecay::second)
                             && (secular < 86400.0*SandiaDecay::second) );
    if( simpleFast )
      return true;
    for( const SandiaDecay::Transition *t : nuc->decaysToChildren )
      if( old_gives_off_gammas( t->child ) )
        return false;
    return true;
  }


  string age_str( const double age )
  {
    return PhysicalUnits::printToBestTimeUnits( age, 3 );
  }


  /** A peak at `energy` with a +-1 keV window, attributed to `emitter`. */
  PeakInput peak( const double energy, const double weight, const string &emitter )
  {
    PeakInput p;
    p.energy = energy;
    p.half_width = 1.0;
    p.weight = weight;
    p.emitter = nuclide( emitter );
    return p;
  }


  GroupMember member( const string &nuc, const vector<PeakInput> &peaks, const bool profiled = true )
  {
    GroupMember m;
    m.nuclide = nuclide( nuc );
    m.activity_profiled = profiled;
    m.peaks = peaks;
    return m;
  }


  AgeConstraint constraint( const vector<GroupMember> &members )
  {
    const SandiaDecay::Nuclide * const nuc = members.front().nuclide;
    const double lo = gate_low_age( nuc, 20.0*PhysicalUnits::year );  //a typical starting age
    return age_constraint( members, lo, 200.0*PhysicalUnits::year );
  }
}//namespace


string describe( const string &name )
{
  const shared_ptr<const NuclideAgeTable> t = age_table( nuclide(name) );
  char buffer[512];
  snprintf( buffer, sizeof(buffer), "%-7s ageable=%d best pair %.1f keV (%s) / %.1f keV (%s), ln-range %.3g;"
            " plausible [%s, %s], fixed age %s, saturation %s",
            name.c_str(), int(t->age_changes_spectrum),
            t->best_pair_energy[0], (t->best_pair_emitter[0] ? t->best_pair_emitter[0]->symbol.c_str() : "-"),
            t->best_pair_energy[1], (t->best_pair_emitter[1] ? t->best_pair_emitter[1]->symbol.c_str() : "-"),
            t->best_pair_ln_ratio_range, age_str(t->plausible_min_age).c_str(),
            age_str(t->plausible_max_age).c_str(), age_str(t->fixed_age).c_str(),
            (t->saturation_age ? age_str(*t->saturation_age).c_str() : "none") );
  return buffer;
}


BOOST_AUTO_TEST_CASE( nuclide_only_classification )
{
  const vector<string> ageable = { "U238", "U235", "U232", "U233", "Th232", "Th228", "Ra226", "Ra228",
    "Ac227", "Am243", "Np237", "Pu241", "Ba140", "Zr95", "Mo99", "Te132", "I131", "Sb125",
    "Am241" /*Pa233 311.9 keV vs Am241 662.4 keV*/, "Pb210" /*Po210 803 keV*/, "Ru97", "Pu237" };
  const vector<string> not_ageable = { "Pu239", "Pu240", "Pu242", "Te129m", "Cf252", "U236",
    "Cs137", "Sn113", "Ce144", "Ge68", "Ag110m", "Eu152", "Co60", "Ba133" };
  const vector<string> borderline = { "U234", "Pu238", "Cm244", "Ti44", "Th234" };


  for( const string &name : ageable )
  {
    BOOST_TEST_MESSAGE( describe(name) );
    BOOST_CHECK_MESSAGE( age_changes_spectrum( nuclide(name) ), name << " should be ageable: " << describe(name) );
  }

  for( const string &name : not_ageable )
  {
    BOOST_TEST_MESSAGE( describe(name) );
    BOOST_CHECK_MESSAGE( !age_changes_spectrum( nuclide(name) ), name << " should not be ageable: " << describe(name) );
  }

  for( const string &name : borderline )
    cout << "Borderline: " << describe(name) << endl;

  // Existing expectations elsewhere in the test suite
  BOOST_CHECK( !age_changes_spectrum( nuclide("Eu152") ) );
  BOOST_CHECK( age_changes_spectrum( nuclide("Th228") ) );
  BOOST_CHECK( !age_changes_spectrum( nuclide("Ba133") ) );
  BOOST_CHECK( !age_changes_spectrum( nullptr ) );

  // The fixed age lies in the plausible range, so the spectrum there represents any plausible age
  for( const string &name : not_ageable )
  {
    const shared_ptr<const NuclideAgeTable> t = age_table( nuclide(name) );
    if( t->emitters.size() > 1 )
    {
      BOOST_CHECK( t->fixed_age >= t->plausible_min_age*0.999 );
      BOOST_CHECK( t->fixed_age <= t->plausible_max_age*1.001 );
    }
  }
}//nuclide_only_classification


BOOST_AUTO_TEST_CASE( line_dependence )
{
  // Parent lines never depend on age; ingrowing progeny do, regardless of line yield.
  BOOST_CHECK( !line_depends_on_age( nuclide("U235"), nuclide("U235") ) );
  BOOST_CHECK( line_depends_on_age( nuclide("U238"), nuclide("Pa234m") ) );
  BOOST_CHECK( !line_depends_on_age( nuclide("Cs137"), nuclide("Ba137m") ) );
  BOOST_CHECK( line_depends_on_age( nuclide("Ra226"), nuclide("Bi214") ) );
  BOOST_CHECK( line_depends_on_age( nuclide("Am241"), nuclide("Pa233") ) );   //tiny, but real
  BOOST_CHECK( line_depends_on_age( nuclide("Pu239"), nuclide("U235") ) );    //tiny, but real

  // Weak lines: dependence comes from the emitter's activity, so a parent's weak lines are treated
  //  exactly like its strong ones (no yield floor).
  BOOST_CHECK( !line_depends_on_age( nuclide("Pu239"), nuclide("Pu239") ) );
  BOOST_CHECK( !line_depends_on_age( nuclide("Np237"), nuclide("Np237") ) );
  BOOST_CHECK( line_depends_on_age( nuclide("Np237"), nuclide("Pa233") ) );
}//line_dependence


BOOST_AUTO_TEST_CASE( data_aware_constraint )
{
  // Ra226 with only Pb214 + Bi214 peaks: daughters in mutual equilibrium, so degenerate with activity.
  {
    const AgeConstraint c = constraint( { member( "Ra226", { peak(351.93, 1.0E4, "Pb214"), peak(609.31, 1.0E4, "Bi214") } ) } );
    BOOST_CHECK( c.structurally_degenerate );
    BOOST_CHECK( !c.constrainable );
  }

  // ... adding the Ra226 186 keV line breaks the degeneracy.
  {
    const AgeConstraint c = constraint( { member( "Ra226", { peak(186.21, 1.0E4, "Ra226"),
      peak(351.93, 1.0E4, "Pb214"), peak(609.31, 1.0E4, "Bi214") } ) } );
    BOOST_CHECK( !c.structurally_degenerate );
    BOOST_CHECK_MESSAGE( c.constrainable, "best sigma_ln_age=" << c.best_sigma_ln_age );
  }

  // ... and with a known activity (not profiled), Pb214 alone constrains the Rn222 ingrowth.
  {
    const AgeConstraint c = constraint( { member( "Ra226", { peak(351.93, 1.0E4, "Pb214") }, false ) } );
    BOOST_CHECK( !c.structurally_degenerate );
    BOOST_CHECK_MESSAGE( c.constrainable, "best sigma_ln_age=" << c.best_sigma_ln_age );
  }

  // U238 with only Th234 63 keV + Pa234m 1001 keV: degenerate.
  {
    const AgeConstraint c = constraint( { member( "U238", { peak(63.29, 1.0E4, "Th234"), peak(1001.03, 1.0E4, "Pa234m") } ) } );
    BOOST_CHECK( c.structurally_degenerate );
    BOOST_CHECK( !c.constrainable );
  }

  // U238's own 49.55 keV line plus 1001 keV: constrainable with good statistics, not with poor.
  const auto u238 = []( const double w ){
    return constraint( { member( "U238", { peak(49.55, w, "U238"), peak(1001.03, w, "Pa234m") } ) } );
  };
  {
    const AgeConstraint good = u238( 1.0E4 ), poor = u238( 1.0 ), medium = u238( 100.0 );
    BOOST_CHECK( !good.structurally_degenerate );
    BOOST_CHECK_MESSAGE( good.constrainable, "best sigma_ln_age=" << good.best_sigma_ln_age );
    BOOST_CHECK_MESSAGE( !poor.constrainable, "best sigma_ln_age=" << poor.best_sigma_ln_age );

    BOOST_REQUIRE( good.effective_max_age.has_value() );
    BOOST_REQUIRE( medium.effective_max_age.has_value() );
    BOOST_CHECK_MESSAGE( *medium.effective_max_age < *good.effective_max_age,
                         "medium=" << age_str(*medium.effective_max_age) << ", good=" << age_str(*good.effective_max_age) );
    cout << "U238 49.55+1001 keV: effective max age w=1E4: " << age_str(*good.effective_max_age)
         << ", w=100: " << age_str(*medium.effective_max_age)
         << "; best sigma_ln_age(w=1E4)=" << good.best_sigma_ln_age << " at " << age_str(good.best_age) << endl;

    BOOST_CHECK( good.is_lower_limit( 20.0*PhysicalUnits::year ) );
    BOOST_CHECK( !good.is_lower_limit( 10.0*PhysicalUnits::day ) );
    BOOST_CHECK( good.sigma_ln_age_at( 10.0*PhysicalUnits::day ) < 1.0 );
    BOOST_CHECK( good.sigma_ln_age_at( 20.0*PhysicalUnits::year ) > 1.0 );
  }

  // A shared U235/U238 age: U238's peaks alone are degenerate, but U235 with its Th231 84 keV line is not.
  {
    const AgeConstraint c = constraint( {
      member( "U238", { peak(63.29, 1.0E4, "Th234"), peak(1001.03, 1.0E4, "Pa234m") } ),
      member( "U235", { peak(185.72, 1.0E4, "U235"), peak(84.21, 1.0E4, "Th231") } ) } );
    BOOST_CHECK( !c.structurally_degenerate );
    BOOST_CHECK( c.constrainable );
  }

  // A nuclide whose age doesn't change its spectrum
  {
    const AgeConstraint c = constraint( { member( "Cs137", { peak(661.66, 1.0E6, "Ba137m") } ) } );
    BOOST_CHECK( c.no_sensitivity );
    BOOST_CHECK( !c.constrainable );
  }
}//data_aware_constraint


BOOST_AUTO_TEST_CASE( saturation_ages )
{
  for( const string name : { "U238", "U235", "Th228", "Np237", "Pu241", "Ra226", "Mo99", "Th232", "U232" } )
  {
    const std::optional<double> sat = saturation_age( nuclide(name) );
    cout << "Saturation age " << name << ": " << (sat ? age_str(*sat) : string("none")) << endl;
  }

  const std::optional<double> u238 = saturation_age( nuclide("U238") );
  BOOST_REQUIRE( u238.has_value() );
  BOOST_CHECK( (*u238 > 60.0*PhysicalUnits::day) && (*u238 < 300.0*PhysicalUnits::day) );

  const std::optional<double> th228 = saturation_age( nuclide("Th228") );
  BOOST_REQUIRE( th228.has_value() );
  BOOST_CHECK( (*th228 > 10.0*PhysicalUnits::day) && (*th228 < 120.0*PhysicalUnits::day) );

  const std::optional<double> np237 = saturation_age( nuclide("Np237") );
  BOOST_REQUIRE( np237.has_value() );
  BOOST_CHECK( (*np237 > 60.0*PhysicalUnits::day) && (*np237 < 400.0*PhysicalUnits::day) );

  BOOST_CHECK( !saturation_age( nuclide("Pu241") ).has_value() );
  BOOST_CHECK( !saturation_age( nuclide("Ra226") ).has_value() );  //Pb210 still growing in at 100 y

  // Restricting to ROIs: U238 lines only above 900 keV (just Pa234m) never change ratios.
  const vector<pair<double,double>> high_rois = { { 990.0, 1010.0 }, { 760.0, 770.0 } };
  const std::optional<double> u238_high = saturation_age( nuclide("U238"), &high_rois );
  BOOST_REQUIRE( u238_high.has_value() );
  BOOST_CHECK( *u238_high <= age_table(nuclide("U238"))->plausible_min_age*1.001 );
}//saturation_ages


BOOST_AUTO_TEST_CASE( lines_in_ranges )
{
  // U238 lines only from Th234 (63 keV) and Pa234m (1001 keV) are in mutual equilibrium...
  const vector<pair<double,double>> daughters = { { 60.0, 66.0 }, { 990.0, 1010.0 } };
  BOOST_CHECK( !lines_depend_on_age( nuclide("U238"), daughters ) );

  // ... adding U238's own 49.55 keV line makes them depend on age.
  vector<pair<double,double>> with_parent = daughters;
  with_parent.push_back( { 45.0, 52.0 } );
  BOOST_CHECK( lines_depend_on_age( nuclide("U238"), with_parent ) );

  // Never for a nuclide whose age can't be set, or with no lines in the ranges.
  BOOST_CHECK( !lines_depend_on_age( nuclide("Pu239"), { { 100.0, 700.0 } } ) );
  BOOST_CHECK( !lines_depend_on_age( nuclide("U238"), { { 3000.0, 3100.0 } } ) );
  BOOST_CHECK( lines_depend_on_age( nuclide("Ra226"), { { 180.0, 620.0 } } ) );
}//lines_in_ranges


namespace
{
  /** A fit peak for the gamma of `emitter` (a descendant of `parent`) nearest `energy`. */
  PeakDef chain_peak( const string &parent, const string &emitter, const double energy,
                      const double area, const double area_uncert )
  {
    const SandiaDecay::Nuclide * const emit = nuclide( emitter );
    const SandiaDecay::Transition *best_trans = nullptr;
    int best_index = -1;
    double best_diff = 1.0;
    for( const SandiaDecay::Transition * const trans : emit->decaysToChildren )
    {
      for( size_t i = 0; i < trans->products.size(); ++i )
      {
        const SandiaDecay::RadParticle &part = trans->products[i];
        if( (part.type == SandiaDecay::GammaParticle) && (std::fabs(part.energy - energy) < best_diff) )
        {
          best_diff = std::fabs( part.energy - energy );
          best_trans = trans;
          best_index = static_cast<int>( i );
        }
      }
    }
    BOOST_REQUIRE_MESSAGE( best_trans, "No " << emitter << " gamma near " << energy << " keV" );

    PeakDef peak( best_trans->products[best_index].energy, 1.0, area );
    peak.setAmplitudeUncert( area_uncert );
    peak.setNuclearTransition( nuclide(parent), best_trans, best_index, PeakDef::NormalGamma );
    peak.useForShieldingSourceFit( true );
    return peak;
  }

  ShieldingSourceFitCalc::SourceFitDef point_source( const string &nuc, const bool fit_age )
  {
    ShieldingSourceFitCalc::SourceFitDef src;
    src.nuclide = nuclide( nuc );
    src.activity = 1.0E6*PhysicalUnits::bq;
    src.fitActivity = true;
    src.age = 20.0*PhysicalUnits::year;
    src.fitAge = fit_age;
    return src;
  }

  vector<const PeakDef *> pointers( const vector<PeakDef> &peaks )
  {
    vector<const PeakDef *> answer;
    for( const PeakDef &p : peaks )
      answer.push_back( &p );
    return answer;
  }
}//namespace


BOOST_AUTO_TEST_CASE( shielding_age_sanitize )
{
  // Pu239 can't have its age fit, whatever the peaks.
  {
    vector<ShieldingSourceFitCalc::SourceFitDef> srcs = { point_source( "Pu239", true ) };
    const vector<PeakDef> peaks = { chain_peak( "Pu239", "Pu239", 129.3, 1.0E6, 1.0E3 ),
                                    chain_peak( "Pu239", "Pu239", 413.7, 1.0E6, 1.0E3 ) };
    const vector<string> notes = ShieldingSourceFitCalc::sanitize_age_fits( srcs, pointers(peaks), 1.25 );
    BOOST_CHECK( !srcs[0].fitAge );
    BOOST_CHECK_EQUAL( notes.size(), 1 );
  }

  // U238 from only Th234 63 keV + Pa234m 1001 keV: degenerate, so turned off.
  {
    vector<ShieldingSourceFitCalc::SourceFitDef> srcs = { point_source( "U238", true ) };
    const vector<PeakDef> peaks = { chain_peak( "U238", "Th234", 63.3, 1.0E6, 1.0E3 ),
                                    chain_peak( "U238", "Pa234m", 1001.0, 1.0E6, 1.0E3 ) };
    ShieldingSourceFitCalc::sanitize_age_fits( srcs, pointers(peaks), 1.25 );
    BOOST_CHECK( !srcs[0].fitAge );

    // An age that isotopes share is then fit for none of them
    srcs = { point_source( "U234", true ), point_source( "U238", true ) };
    srcs[0].ageDefiningNuc = srcs[1].nuclide;
    ShieldingSourceFitCalc::sanitize_age_fits( srcs, pointers(peaks), 1.25 );
    BOOST_CHECK( !srcs[0].fitAge );
    BOOST_CHECK( !srcs[1].fitAge );
  }

  // ... but U238's own 49.55 keV line with good statistics makes the age fittable.
  {
    vector<ShieldingSourceFitCalc::SourceFitDef> srcs = { point_source( "U238", true ) };
    srcs[0].age = 30.0*PhysicalUnits::day;
    const vector<PeakDef> peaks = { chain_peak( "U238", "U238", 49.55, 1.0E6, 1.0E3 ),
                                    chain_peak( "U238", "Pa234m", 1001.0, 1.0E6, 1.0E3 ) };
    const vector<string> notes = ShieldingSourceFitCalc::sanitize_age_fits( srcs, pointers(peaks), 1.25 );
    BOOST_CHECK( srcs[0].fitAge );
    BOOST_CHECK( notes.empty() );

    const AgeConstraint c = ShieldingSourceFitCalc::shared_age_constraint( srcs[0].nuclide, srcs,
                                                                           pointers(peaks), 1.25, -1.0 );
    BOOST_CHECK( c.constrainable );
    BOOST_REQUIRE( c.effective_max_age.has_value() );
    BOOST_CHECK( c.is_lower_limit( 20.0*PhysicalUnits::year ) );
    BOOST_CHECK( !c.is_lower_limit( 10.0*PhysicalUnits::day ) );
    cout << "U238 49.55+1001 keV (1e3 sigma): effective max age " << age_str(*c.effective_max_age) << endl;
  }

  // A shared Pu age defined by Pu239 gets handed to Pu241, whose spectrum does change.
  {
    vector<ShieldingSourceFitCalc::SourceFitDef> srcs = { point_source( "Pu239", true ),
                                                          point_source( "Pu241", false ) };
    srcs[1].ageDefiningNuc = srcs[0].nuclide;
    const vector<PeakDef> peaks = { chain_peak( "Pu239", "Pu239", 129.3, 1.0E6, 1.0E3 ),
                                    chain_peak( "Pu241", "Pu241", 148.57, 1.0E5, 5.0E2 ),
                                    chain_peak( "Pu241", "Am241", 59.54, 1.0E6, 1.0E3 ) };
    ShieldingSourceFitCalc::sanitize_age_fits( srcs, pointers(peaks), 1.25 );
    BOOST_CHECK( !srcs[0].fitAge );
    BOOST_CHECK( srcs[0].ageDefiningNuc == srcs[1].nuclide );
    BOOST_CHECK( srcs[1].fitAge );
    BOOST_CHECK( srcs[1].ageDefiningNuc == nullptr );
  }

  // The GUI evaluates this while rendering, so it must be fast.
  {
    const vector<ShieldingSourceFitCalc::SourceFitDef> srcs = { point_source( "U238", true ) };
    const vector<PeakDef> peaks = { chain_peak( "U238", "U238", 49.55, 1.0E6, 1.0E3 ),
                                    chain_peak( "U238", "Th234", 63.3, 1.0E6, 1.0E3 ),
                                    chain_peak( "U238", "Th234", 92.38, 1.0E6, 1.0E3 ),
                                    chain_peak( "U238", "Pa234m", 766.4, 1.0E6, 1.0E3 ),
                                    chain_peak( "U238", "Pa234m", 1001.0, 1.0E6, 1.0E3 ) };
    const vector<const PeakDef *> ptrs = pointers( peaks );
    const auto t0 = std::chrono::steady_clock::now();
    for( int i = 0; i < 100; ++i )
      ShieldingSourceFitCalc::shared_age_constraint( srcs[0].nuclide, srcs, ptrs, 1.25, -1.0 );
    const double each_ms = std::chrono::duration<double,std::milli>( std::chrono::steady_clock::now() - t0 ).count() / 100.0;
    cout << "shared_age_constraint, U238 with 5 peaks: " << each_ms << " ms" << endl;
    BOOST_CHECK( each_ms < 20.0 );
  }
}//shielding_age_sanitize


BOOST_AUTO_TEST_CASE( lower_limit_strings )
{
  BOOST_CHECK_EQUAL( lower_limit_age_str( 63.0*PhysicalUnits::year ), "60+ y" );
  BOOST_CHECK_EQUAL( lower_limit_age_str( 136.0*PhysicalUnits::day ), "130+ d" );
  BOOST_CHECK_EQUAL( lower_limit_age_str( 1.73*PhysicalUnits::year ), "1.7+ y" );
  BOOST_CHECK_EQUAL( lower_limit_age_str( 5.0*PhysicalUnits::hour ), "5+ h" );
  BOOST_CHECK_EQUAL( lower_limit_age_str( 1.0*PhysicalUnits::year ), "1+ y" );
  BOOST_CHECK_EQUAL( lower_limit_age_str( 63.0*PhysicalUnits::year, false ), "60 y" );
  BOOST_CHECK_CLOSE( lower_limit_age_rounded( 63.0*PhysicalUnits::year ), 60.0*PhysicalUnits::year, 1.0E-6 );
}//lower_limit_strings


BOOST_AUTO_TEST_CASE( timing )
{
  // Th232 isn't touched by other tests above, so this builds its table cold.
  const auto t0 = std::chrono::steady_clock::now();
  const shared_ptr<const NuclideAgeTable> table = age_table( nuclide("Th232") );
  const auto t1 = std::chrono::steady_clock::now();
  for( int i = 0; i < 1000; ++i )
    age_changes_spectrum( nuclide("Th232") );
  const auto t2 = std::chrono::steady_clock::now();

  const double build_ms = std::chrono::duration<double,std::milli>( t1 - t0 ).count();
  const double lookup_us = std::chrono::duration<double,std::micro>( t2 - t1 ).count() / 1000.0;
  cout << "Th232 table: " << build_ms << " ms to build (" << table->emitters.size() << " emitters, "
       << table->lines.size() << " lines, " << table->ages.size() << " ages); cached lookup "
       << lookup_us << " us" << endl;
  BOOST_CHECK( build_ms < 200.0 );  //generous, for Debug builds; Release is ~ms
  BOOST_CHECK( lookup_us < 50.0 );
}//timing


BOOST_AUTO_TEST_CASE( settable_vs_fittable )
{
  // Settable: some descendant's lines change at all (however weak); fittable: the spectrum shape
  //  changes meaningfully.  Fittable implies settable.
  const vector<string> settable_not_fittable = { "Pu239", "Pu240", "Pu242", "U236", "Te129m", "Cf252" };
  const vector<string> not_settable = { "Cs137", "Co60", "Eu152", "Ba133", "Na22", "Mn54", "Co57",
                                        "Y88", "Ir192", "Se75", "Ge68", "Sn113", "Ce144", "Ag110m" };

  for( const string &name : settable_not_fittable )
  {
    BOOST_CHECK_MESSAGE( age_can_be_set( nuclide(name) ), name << " age should be settable: " << describe(name) );
    BOOST_CHECK_MESSAGE( !age_changes_spectrum( nuclide(name) ), name << " age should not be fittable: " << describe(name) );
    BOOST_CHECK( PeakDef::ageFitNotAllowed( nuclide(name) ) && !PeakDef::ageSetNotAllowed( nuclide(name) ) );
  }

  for( const string &name : not_settable )
  {
    BOOST_CHECK_MESSAGE( !age_can_be_set( nuclide(name) ), name << " age should not be settable: " << describe(name) );
    BOOST_CHECK( PeakDef::ageSetNotAllowed( nuclide(name) ) );
  }

  BOOST_CHECK( !age_can_be_set( nullptr ) );

  // Decaying straight to stable children, the age changes nothing; keep the usual default
  for( const char *name : { "Co60", "Na22", "Mn54", "Ba133" } )
    BOOST_CHECK_EQUAL( fixed_age( nuclide(name) ), PeakDef::defaultDecayTime( nuclide(name) ) );
  BOOST_CHECK( age_can_be_set( nuclide("Am241") ) );
  BOOST_CHECK( age_can_be_set( nuclide("U238") ) );

  // Fittable implies settable, for every nuclide in the database
  for( const SandiaDecay::Nuclide *nuc : database()->nuclides() )
  {
    if( nuc && !nuc->isStable() && age_changes_spectrum( nuc ) )
      BOOST_CHECK_MESSAGE( age_can_be_set( nuc ), nuc->symbol << " is fittable but not settable" );
  }

  // Summary table, for review
  const vector<string> common = { "Am241", "Ba133", "Co57", "Co60", "Cs137", "Eu152", "Eu154", "Ir192",
    "Na22", "Mn54", "Y88", "Se75", "Ba140", "I131", "Mo99", "Tc99m", "Ra226", "Th228", "Th232", "U232",
    "U233", "U234", "U235", "U236", "U238", "Np237", "Pu238", "Pu239", "Pu240", "Pu241", "Pu242", "Am243",
    "Cm244", "Cf252", "Sr90", "Pb210", "K40", "Ac227", "Ra228", "Ge68", "Sb125", "Zr95", "Ce144", "Te132" };
  printf( "%-7s %-9s %-8s %-11s %-11s %-12s %s\n", "Nuclide", "Settable", "Fittable", "Fixed age",
          "Saturates", "Ratio chg", "Brightest changing descendant (activity rel. to parent, over plausible range)" );
  for( const string &name : common )
  {
    const SandiaDecay::Nuclide * const nuc = nuclide( name );
    BOOST_REQUIRE( nuc );
    const shared_ptr<const NuclideAgeTable> t = age_table( nuc );

    string most_changing = "-";
    double most_change = 0.0;
    for( size_t e = 0; e < t->emitters.size(); ++e )
    {
      if( (t->emitters[e] == nuc) || !line_depends_on_age( nuc, t->emitters[e] ) )
        continue;
      double lo = std::numeric_limits<double>::infinity(), hi = 0.0;
      for( size_t i = 0; i < t->ages.size(); ++i )
      {
        if( (t->ages[i] < t->plausible_min_age) || (t->ages[i] > t->plausible_max_age) )
          continue;
        lo = std::min( lo, t->emitter_activity[e][i] );
        hi = std::max( hi, t->emitter_activity[e][i] );
      }
      // Rank changing descendants by their strongest photon line, at the end of the range
      double max_yield = 0.0;
      for( const ChainLine &l : t->lines )
        max_yield = (l.emitter == e) ? std::max( max_yield, l.yield ) : max_yield;
      const double output = hi * max_yield;
      if( output > most_change )
      {
        most_change = output;
        char buffer[128];
        snprintf( buffer, sizeof(buffer), "%s %.3g -> %.3g (line yield %.2g)", t->emitters[e]->symbol.c_str(),
                  lo, hi, max_yield );
        most_changing = buffer;
      }
    }//for( loop over emitters )

    char ratio[32];
    snprintf( ratio, sizeof(ratio), "%.3g%%", 100.0*(std::exp( t->best_pair_ln_ratio_range ) - 1.0) );
    printf( "%-7s %-9s %-8s %-11s %-11s %-12s %s\n", name.c_str(), (t->age_can_be_set ? "yes" : "no"),
            (t->age_changes_spectrum ? "yes" : "no"),
            (t->age_can_be_set ? "-" : age_str(t->fixed_age).c_str()),
            (t->saturation_age ? age_str(*t->saturation_age).c_str() : "-"),
            ratio, most_changing.c_str() );
  }//for( const string &name : common )
}//settable_vs_fittable


BOOST_AUTO_TEST_CASE( classification_flip_table )
{
  // Lists every nuclide whose classification differs from the old `PeakDef::ageFitNotAllowed`.
  //  Printed only with `--dump-flips`; always prints the counts.
  const SandiaDecay::SandiaDecayDataBase * const db = database();
  size_t num_old_ageable = 0, num_new_ageable = 0, num_flip_to_not = 0, num_flip_to_ageable = 0;
  const auto t0 = std::chrono::steady_clock::now();
  for( const SandiaDecay::Nuclide *nuc : db->nuclides() )
  {
    if( !nuc || nuc->isStable() || (nuc->halfLife < 60.0*PhysicalUnits::minute) )
      continue;

    const bool old_ageable = !old_age_fit_not_allowed( nuc );
    const bool new_ageable = age_changes_spectrum( nuc );
    num_old_ageable += old_ageable;
    num_new_ageable += new_ageable;
    if( old_ageable == new_ageable )
      continue;

    num_flip_to_not += old_ageable;
    num_flip_to_ageable += new_ageable;
    if( g_dump_flips )
    {
      const shared_ptr<const NuclideAgeTable> t = age_table( nuc );
      printf( "FLIP %-8s HL=%-12s %s -> %s; best pair %.1f keV (%s) / %.1f keV (%s), ln-range %.4f\n",
              nuc->symbol.c_str(), age_str(nuc->halfLife).c_str(),
              old_ageable ? "ageable" : "fixed", new_ageable ? "ageable" : "fixed",
              t->best_pair_energy[0], (t->best_pair_emitter[0] ? t->best_pair_emitter[0]->symbol.c_str() : "-"),
              t->best_pair_energy[1], (t->best_pair_emitter[1] ? t->best_pair_emitter[1]->symbol.c_str() : "-"),
              t->best_pair_ln_ratio_range );
    }
  }//for( loop over nuclides )
  const double secs = std::chrono::duration<double>( std::chrono::steady_clock::now() - t0 ).count();

  cout << "Nuclides with HL >= 1 hour: old ageable " << num_old_ageable << ", new ageable " << num_new_ageable
       << "; " << num_flip_to_not << " became fixed-age, " << num_flip_to_ageable << " became ageable ("
       << secs << " s for all tables)" << endl;
}//classification_flip_table


BOOST_AUTO_TEST_CASE( dump_table )
{
  // Diagnostic: `--dump-table=<nuc>` prints the emitter activity table (relative to the parent).
  database();
  if( g_dump_table.empty() )
    return;

  const shared_ptr<const NuclideAgeTable> t = age_table( nuclide(g_dump_table) );
  for( size_t i = 0; i < t->ages.size(); ++i )
  {
    printf( "%12s:", age_str(t->ages[i]).c_str() );
    for( size_t e = 0; e < t->emitters.size(); ++e )
      printf( " %s=%.6g", t->emitters[e]->symbol.c_str(), t->emitter_activity[e][i] );
    printf( "\n" );
  }
}//dump_table


BOOST_AUTO_TEST_CASE( describe_nuclides )
{
  // Diagnostic: `--describe=<nuc>,<nuc>` prints each nuclide's classification summary.
  database();
  vector<string> names;
  SpecUtils::split( names, g_describe, "," );
  for( const string &name : names )
    cout << describe( name ) << endl;
}//describe_nuclides
