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

/** Tests of the `--batch-cascade-factors` mode (BatchCascadeFactors.h):
 - its numbers are the Activity/Shielding fit's: a scene built by hand, with peaks at the reported
   windows, evaluated through ShieldingSourceChi2Fcn, gives the same counts and summing factors;
   and its pure-sum rates are a fit's sum-peak cascade counts;
 - Co-60 / Ba-133 behave physically (summing-out < 1 rising toward 1 with distance, the 2505 keV
   crossover window dominated by summing-in, 437 keV a pure sum);
 - the volumetric pure sums agree with the point source for a tiny source, and a point-only scene
   is unchanged by sum windows;
 - argument parsing: every nuclide/age form and error, the geometry/shield/trace/self-atten
   syntax, the DRF and FWHM rules, and the output.
 */

#include "InterSpec_config.h"

#include <map>
#include <cmath>
#include <deque>
#include <limits>
#include <string>
#include <vector>
#include <memory>
#include <fstream>
#include <sstream>
#include <iostream>
#include <iterator>
#include <optional>
#include <algorithm>
#include <filesystem>

#define BOOST_TEST_MODULE BatchCascadeFactors_suite
#include <boost/test/included/unit_test.hpp>

#include "rapidxml/rapidxml.hpp"
#include "rapidxml/rapidxml_print.hpp"

#include "external_libs/SpecUtils/3rdparty/nlohmann/json.hpp"

#include "SpecUtils/SpecFile.h"
#include "SpecUtils/StringAlgo.h"
#include "SpecUtils/Filesystem.h"

#include "SandiaDecay/SandiaDecay.h"

#include "InterSpec/PeakDef.h"
#include "InterSpec/InterSpec.h"
#include "InterSpec/MaterialDB.h"
#include "InterSpec/PhysicalUnits.h"
#include "InterSpec/CascadeSummingCalc.h"
#include "InterSpec/BatchCascadeFactors.h"
#include "InterSpec/DecayDataBaseServer.h"
#include "InterSpec/DetectorPeakResponse.h"
#include "InterSpec/GammaInteractionCalc.h"
#include "InterSpec/ShieldingSourceFitCalc.h"
#include "InterSpec/ShieldingSourceDisplay.h"

using namespace std;
using namespace boost::unit_test;

using GammaInteractionCalc::PeakDetail;
using GammaInteractionCalc::GeometryType;
using GammaInteractionCalc::TraceActivityType;
using GammaInteractionCalc::ShieldSourceConfig;
using GammaInteractionCalc::ShieldingSourceChi2Fcn;
using ShieldingSourceFitCalc::SourceFitDef;
using ShieldingSourceFitCalc::ShieldingInfo;
using ShieldingSourceFitCalc::ModelSourceType;
using ShieldingSourceFitCalc::TraceSourceInfo;

namespace
{
string g_data_dir, g_test_data_dir;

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
    if( SpecUtils::istarts_with( arg, "--testfiledir=" ) )
      g_test_data_dir = arg.substr( 14 );
  }

  SpecUtils::ireplace_all( datadir, "%20", " " );
  SpecUtils::ireplace_all( g_test_data_dir, "%20", " " );

  BOOST_REQUIRE_MESSAGE( !datadir.empty() && !g_test_data_dir.empty(),
                         "Need --datadir=... and --testfiledir=... after the '--'" );

  g_data_dir = datadir;
  BOOST_REQUIRE_NO_THROW( InterSpec::setStaticDataDirectory( datadir ) );
  BOOST_REQUIRE_NO_THROW( MaterialDB::initialize() );
}//set_data_dir()


/** Fewer lines per source shell for the volumetric line path, for the duration of a test case (both
 sides of every comparison see the same value - it is read when a model is created). */
struct FewVolumetricLines
{
  const int m_prev;
  FewVolumetricLines()
    : m_prev( ShieldingSourceChi2Fcn::sm_default_volumetric_num_lines )
  {
    ShieldingSourceChi2Fcn::sm_default_volumetric_num_lines = 4096;
  }
  ~FewVolumetricLines()
  {
    ShieldingSourceChi2Fcn::sm_default_volumetric_num_lines = m_prev;
  }
};//struct FewVolumetricLines


string drf_path()
{
  return SpecUtils::append_path( g_test_data_dir, "rel_act_cascade/example_hpge_mc.drf.xml" );
}


string read_file( const string &path )
{
  std::ifstream input( path.c_str(), ios::in | ios::binary );
  BOOST_REQUIRE_MESSAGE( input.is_open(), "Could not open " << path );
  return string( (std::istreambuf_iterator<char>( input )), std::istreambuf_iterator<char>() );
}


string write_temp_file( const string &base, const string &contents )
{
  const string path = SpecUtils::temp_file_name( base, SpecUtils::temp_dir() );
  std::ofstream output( path.c_str(), ios::out | ios::binary );
  BOOST_REQUIRE( output.is_open() );
  output << contents;
  return path;
}


/** The example DRF, with each `first` replaced by its `second` in its XML (which must contain it). */
string modified_drf( const string &base, const vector<pair<string,string>> &replacements )
{
  string xml = read_file( drf_path() );
  for( const pair<string,string> &rep : replacements )
  {
    BOOST_REQUIRE_MESSAGE( xml.find( rep.first ) != string::npos, "DRF XML has no '" << rep.first << "'" );
    SpecUtils::ireplace_all( xml, rep.first.c_str(), rep.second.c_str() );
  }

  // The DRF loader recognizes the format by the extension.
  const string path = SpecUtils::temp_file_name( base, SpecUtils::temp_dir() ) + ".drf.xml";
  std::ofstream output( path.c_str(), ios::out | ios::binary );
  BOOST_REQUIRE( output.is_open() );
  output << xml;
  return path;
}


vector<string> args( const vector<string> &extra )
{
  vector<string> answer = { "--batch-cascade-factors", "--drf-file", drf_path() };
  answer.insert( end(answer), begin(extra), end(extra) );
  return answer;
}


BatchCascadeFactors::Inputs parse( const vector<string> &extra )
{
  return BatchCascadeFactors::parse_arguments( args( extra ) );
}


BatchCascadeFactors::Results compute( const vector<string> &extra )
{
  const BatchCascadeFactors::Inputs inputs = parse( extra );
  return BatchCascadeFactors::compute( inputs );
}


/** That parsing `extra` throws, with a message containing `fragment`. */
void check_parse_error( const vector<string> &extra, const string &fragment )
{
  bool threw = false;
  try
  {
    parse( extra );
  }catch( std::exception &e )
  {
    threw = true;
    BOOST_CHECK_MESSAGE( SpecUtils::icontains( e.what(), fragment ),
                         "Error was '" << e.what() << "', expected it to mention '" << fragment << "'" );
  }
  if( !threw )
  {
    string joined;
    for( const string &a : extra )
      joined += " '" + a + "'";
    BOOST_ERROR( "Expected an error mentioning '" << fragment << "' for:" << joined );
  }
}//check_parse_error(...)


const SandiaDecay::Nuclide *nuc( const char *symbol )
{
  const SandiaDecay::Nuclide * const n = DecayDataBaseServer::database()->nuclide( symbol );
  BOOST_REQUIRE_MESSAGE( n, "No nuclide " << symbol );
  return n;
}


shared_ptr<const Material> material( const string &name )
{
  const shared_ptr<const Material> mat = MaterialDB::materialFromNameOrFormula( name, DecayDataBaseServer::database() );
  BOOST_REQUIRE_MESSAGE( mat, "No material " << name );
  return mat;
}


const BatchCascadeFactors::NuclideResult &nuclide_result( const BatchCascadeFactors::Results &results,
                                                          const char *symbol )
{
  for( const BatchCascadeFactors::NuclideResult &nr : results.nuclides )
  {
    if( nr.nuclide == nuc( symbol ) )
      return nr;
  }
  BOOST_FAIL( "No result for " << symbol );
  return results.nuclides.front();
}


/** The window nearest `energy` within `tol` keV, or null. */
const BatchCascadeFactors::WindowResult *window_at( const BatchCascadeFactors::NuclideResult &nr,
                                                    const double energy, const double tol = 1.0 )
{
  const BatchCascadeFactors::WindowResult *best = nullptr;
  for( const BatchCascadeFactors::WindowResult &wr : nr.windows )
  {
    if( (fabs( wr.energy_keV - energy ) <= tol)
        && (!best || (fabs( wr.energy_keV - energy ) < fabs( best->energy_keV - energy ))) )
      best = &wr;
  }
  return best;
}


/** A fit peak at `energy`, assigned to the decay-chain line of `parent` nearest it (within 0.05 keV). */
shared_ptr<const PeakDef> line_peak( const SandiaDecay::Nuclide *parent, const double energy,
                                     const double sigma, const double area = 1.0E4 )
{
  auto peak = make_shared<PeakDef>( energy, sigma, area );
  peak->setAmplitudeUncert( std::sqrt( area ) );

  const SandiaDecay::Transition *best_trans = nullptr;
  int best_index = -1;
  PeakDef::SourceGammaType best_type = PeakDef::NormalGamma;
  double best_diff = 0.05;
  for( const SandiaDecay::Nuclide *member : parent->descendants() )
  {
    for( const SandiaDecay::Transition *trans : member->decaysToChildren )
    {
      for( size_t i = 0; i < trans->products.size(); ++i )
      {
        const SandiaDecay::RadParticle &part = trans->products[i];
        double diff = best_diff;
        PeakDef::SourceGammaType type = PeakDef::NormalGamma;
        if( (part.type == SandiaDecay::GammaParticle) || (part.type == SandiaDecay::XrayParticle) )
        {
          diff = fabs( part.energy - energy );
          type = (part.type == SandiaDecay::XrayParticle) ? PeakDef::XrayGamma : PeakDef::NormalGamma;
        }else if( part.type == SandiaDecay::PositronParticle )
        {
          diff = fabs( energy - 510.99891 );
          type = PeakDef::AnnihilationGamma;
        }

        if( diff < best_diff )
        {
          best_diff = diff;
          best_trans = trans;
          best_index = static_cast<int>( i );
          best_type = type;
        }
      }//for( loop over products )
    }//for( loop over transitions )
  }//for( loop over chain members )

  BOOST_REQUIRE_MESSAGE( best_trans, "No line of " << parent->symbol << "'s chain at " << energy << " keV" );
  peak->setNuclearTransition( parent, best_trans, best_index, best_type );
  peak->useForShieldingSourceFit( true );
  return peak;
}//line_peak(...)


ShieldingInfo material_shell( const string &mat, const GeometryType geom, const double d0,
                              const double d1 = 0.0, const double d2 = 0.0 )
{
  ShieldingInfo shield;
  shield.m_geometry = geom;
  shield.m_isGenericMaterial = false;
  shield.m_forFitting = false;
  shield.m_material = material( mat );
  shield.m_dimensions[0] = d0;
  shield.m_dimensions[1] = d1;
  shield.m_dimensions[2] = d2;
  shield.m_fitDimensions[0] = shield.m_fitDimensions[1] = shield.m_fitDimensions[2] = false;
  return shield;
}


SourceFitDef unit_source( const SandiaDecay::Nuclide *n, const ModelSourceType type )
{
  SourceFitDef src;
  src.nuclide = n;
  src.activity = 1.0 * PhysicalUnits::bq;
  src.fitActivity = false;
  src.age = PeakDef::defaultDecayTime( n );
  src.fitAge = false;
  src.ageDefiningNuc = nullptr;
  src.sourceType = type;
  return src;
}


/** The options the mode evaluates every scene with: the GUI defaults, with cascade summing on. */
ShieldingSourceFitCalc::ShieldingSourceFitOptions mode_options()
{
  ShieldingSourceFitCalc::ShieldingSourceFitOptions opts;
  opts.correct_for_cascade_summing = true;
  opts.multiple_nucs_contribute_to_peaks = true;
  opts.account_for_decay_during_meas = false;
  opts.compute_effective_shielding = false;
  opts.random_sum.enabled = false;
  opts.back_decay.enabled = false;
  return opts;
}


/** A hand-built evaluation of `scene` (one nuclide) through the fit's model, with a peak at each
 reported line window and the reported pure-sum windows as explicit cascade-sum windows. */
struct HandEval
{
  shared_ptr<ShieldingSourceChi2Fcn> fcn;
  vector<double> params;
  vector<PeakDetail> log;
  double per_bq_s = 0.0;   //1 / (total activity [Bq] x live time [s])
};


HandEval hand_evaluate( const ShieldSourceConfig &scene, const shared_ptr<const DetectorPeakResponse> &drf,
                        const BatchCascadeFactors::NuclideResult &nr )
{
  ShieldingSourceChi2Fcn::ShieldSourceInput input;
  input.config = scene;
  input.detector = drf;
  input.supplemental_options.compute = false;
  for( const BatchCascadeFactors::WindowResult &wr : nr.windows )
  {
    if( wr.pure_sum )
      input.cascade_sum_windows.emplace_back( wr.energy_keV, wr.half_width_keV );
    else
    {
      // Exactly at the window's line, as the mode's own peak is.
      const shared_ptr<const PeakDef> peak = line_peak( nr.nuclide, wr.energy_keV, wr.fwhm_keV / 2.354820045030949 );
      BOOST_REQUIRE_SMALL( peak->gammaParticleEnergy() - wr.energy_keV, 1.0E-6 * wr.energy_keV );
      input.foreground_peaks.push_back( peak );
    }
  }

  HandEval answer;
  const pair<shared_ptr<ShieldingSourceChi2Fcn>, ShieldingSourceFitCalc::FitParameters> created
                                                           = ShieldingSourceChi2Fcn::create( input );
  answer.fcn = created.first;
  answer.params = created.second.values();
  ShieldingSourceChi2Fcn::NucMixtureCache cache;
  answer.fcn->energy_chi_contributions( answer.params, vector<double>( answer.params.size(), 0.0 ), cache, &answer.log );
  answer.per_bq_s = 1.0 / ((answer.fcn->totalActivity( nr.nuclide, answer.params ) / PhysicalUnits::bq)
                           * (answer.fcn->liveTime() / PhysicalUnits::second));
  return answer;
}//hand_evaluate(...)


const PeakDetail &detail_at( const vector<PeakDetail> &log, const double energy )
{
  for( const PeakDetail &d : log )
  {
    if( fabs( d.decayParticleEnergy - energy ) < 1.0E-6 * energy )
      return d;
  }
  BOOST_FAIL( "No log entry at " << energy << " keV" );
  return log.front();
}


/** The batch's per-window numbers match the hand-built evaluation of the same scene. */
void check_sync( const BatchCascadeFactors::NuclideResult &nr, const HandEval &hand, const double rel_tol )
{
  BOOST_REQUIRE( !nr.windows.empty() );

  map<double,double> sum_rates;
  for( const ShieldingSourceChi2Fcn::CascadeSumWindowRate &r : hand.fcn->cascadeSumWindowRates( hand.params ) )
  {
    if( r.nuclide == nr.nuclide )
      sum_rates[r.window_energy] += r.rate;
  }

  for( const BatchCascadeFactors::WindowResult &wr : nr.windows )
  {
    if( wr.pure_sum )
    {
      BOOST_REQUIRE( wr.pure_sum_rate );
      BOOST_CHECK( wr.lines.empty() );
      BOOST_CHECK( !wr.fep_absolute && !wr.summing_net );
      const double hand_rate = sum_rates[wr.energy_keV] * hand.per_bq_s * (hand.fcn->liveTime() / PhysicalUnits::second);
      BOOST_CHECK_CLOSE( *wr.pure_sum_rate, hand_rate, 100.0 * rel_tol );
      BOOST_CHECK_EQUAL( *wr.pure_sum_rate, wr.counts_per_bq_s );
      continue;
    }

    const PeakDetail &d = detail_at( hand.log, wr.energy_keV );
    BOOST_CHECK_CLOSE( wr.counts_per_bq_s, d.expectedCounts * hand.per_bq_s, 100.0 * rel_tol );

    BOOST_REQUIRE( wr.summing_net && wr.summing_out && wr.summing_in );
    if( d.cascadeCorrApplied )
    {
      BOOST_CHECK_CLOSE( *wr.summing_net, d.cascadeNetMult, 100.0 * rel_tol );
      BOOST_CHECK_CLOSE( *wr.summing_out, d.cascadeSummingOut, 100.0 * rel_tol );
      BOOST_CHECK_SMALL( *wr.summing_in - d.cascadeSummingIn, rel_tol * std::max( 1.0, d.cascadeSummingIn ) );
    }else
    {
      BOOST_CHECK_EQUAL( *wr.summing_net, 1.0 );
    }

    // The efficiency decomposition is exact.
    BOOST_REQUIRE( wr.fep_absolute && wr.fep_intrinsic && wr.geometric_factor && wr.transmission );
    BOOST_CHECK_CLOSE( *wr.fep_absolute, (*wr.fep_intrinsic) * (*wr.geometric_factor) * (*wr.transmission), 1.0E-9 );
    BOOST_CHECK_GT( *wr.transmission, 0.0 );
    BOOST_CHECK_LE( *wr.transmission, 1.0 + 1.0E-9 );
  }//for( const BatchCascadeFactors::WindowResult &wr : nr.windows )
}//check_sync(...)


void check_same_windows( const BatchCascadeFactors::NuclideResult &a, const BatchCascadeFactors::NuclideResult &b,
                         const double rel_tol )
{
  BOOST_REQUIRE_EQUAL( a.windows.size(), b.windows.size() );
  for( size_t i = 0; i < a.windows.size(); ++i )
  {
    const BatchCascadeFactors::WindowResult &wa = a.windows[i], &wb = b.windows[i];
    BOOST_CHECK_EQUAL( wa.energy_keV, wb.energy_keV );
    BOOST_CHECK_EQUAL( wa.pure_sum, wb.pure_sum );
    BOOST_CHECK_CLOSE( wa.counts_per_bq_s, wb.counts_per_bq_s, 100.0 * rel_tol );
    BOOST_CHECK_EQUAL( wa.summing_net.has_value(), wb.summing_net.has_value() );
    if( wa.summing_net && wb.summing_net )
      BOOST_CHECK_CLOSE( *wa.summing_net, *wb.summing_net, 100.0 * rel_tol );
    BOOST_CHECK_EQUAL( wa.lines.size(), wb.lines.size() );
  }
}//check_same_windows(...)
}//namespace


// ------------------------------------------------------------------------------------------------
// Argument parsing
// ------------------------------------------------------------------------------------------------

BOOST_AUTO_TEST_CASE( NuclideAndAgeForms )
{
  set_data_dir();
  const vector<string> geom = { "--distance", "10cm" };
  const auto with_geom = [&geom]( vector<string> extra ) {
    extra.insert( end(extra), begin(geom), end(geom) );
    return extra;
  };

  const double year = PhysicalUnits::year;

  {
    const BatchCascadeFactors::Inputs in = parse( with_geom( { "--nuclide", "Cs137" } ) );
    BOOST_REQUIRE_EQUAL( in.nuclides.size(), 1 );
    BOOST_CHECK( in.nuclides[0].nuclide == nuc( "Cs137" ) );
    BOOST_CHECK_CLOSE( in.nuclides[0].age, PeakDef::defaultDecayTime( nuc( "Cs137" ) ), 1.0E-9 );
    BOOST_CHECK_EQUAL( in.nuclides[0].age_source, "default" );
    BOOST_REQUIRE( in.config );
    BOOST_REQUIRE_EQUAL( in.config->sources.size(), 1 );
    BOOST_CHECK( in.config->sources[0].sourceType == ModelSourceType::Point );
  }

  {
    // nuclide:age, a separate age token (with a space), a half-life age, and a default
    const BatchCascadeFactors::Inputs in = parse( with_geom( { "--nuclide", "U235:5y", "U238", "2 years",
                                                                "Am241", "2 HL", "Ra226" } ) );
    BOOST_REQUIRE_EQUAL( in.nuclides.size(), 4 );
    BOOST_CHECK_CLOSE( in.nuclides[0].age, 5.0 * year, 1.0E-6 );
    BOOST_CHECK_EQUAL( in.nuclides[0].age_source, "command-line" );
    BOOST_CHECK_CLOSE( in.nuclides[1].age, 2.0 * year, 1.0E-6 );
    BOOST_CHECK_CLOSE( in.nuclides[2].age, 2.0 * nuc( "Am241" )->halfLife, 1.0E-6 );
    BOOST_CHECK_EQUAL( in.nuclides[3].age_source, "default" );
    BOOST_CHECK_CLOSE( in.nuclides[3].age, PeakDef::defaultDecayTime( nuc( "Ra226" ) ), 1.0E-9 );
  }

  {
    // Repeated --nuclide options compose, and --age applies to the only nuclide.
    const BatchCascadeFactors::Inputs in = parse( with_geom( { "--nuclide", "U235", "--age", "20 y" } ) );
    BOOST_REQUIRE_EQUAL( in.nuclides.size(), 1 );
    BOOST_CHECK_CLOSE( in.nuclides[0].age, 20.0 * year, 1.0E-6 );

    const BatchCascadeFactors::Inputs two = parse( with_geom( { "--nuclide", "Cs137", "--nuclide", "Co60" } ) );
    BOOST_CHECK_EQUAL( two.nuclides.size(), 2 );
  }

  // A nuclide whose age can not change its spectrum takes only its default age.
  BOOST_REQUIRE( PeakDef::ageSetNotAllowed( nuc( "Co60" ) ) );
  BOOST_CHECK_NO_THROW( parse( with_geom( { "--nuclide", "Co60:0s" } ) ) );
  check_parse_error( with_geom( { "--nuclide", "Co60:1y" } ), "age" );

  check_parse_error( with_geom( { "--nuclide", "90y" } ), "Y90" );                 //nuclide or an age?
  check_parse_error( with_geom( { "--nuclide", "5 years", "U235" } ), "does not follow" );
  check_parse_error( with_geom( { "--nuclide", "U235", "5y", "6y" } ), "two ages" );
  check_parse_error( with_geom( { "--nuclide", "Cs137:5y" } ), "does not age" );     //Cs137 is not aged
  check_parse_error( with_geom( { "--nuclide", "Cs137", "Cs137" } ), "more than once" );
  check_parse_error( with_geom( { "--nuclide", "Cs137", "notanuclide" } ), "notanuclide" );
  check_parse_error( with_geom( { "--nuclide", "Fe56" } ), "stable" );
  check_parse_error( with_geom( { "--nuclide", "Cs137", "5" } ), "unit" );
  check_parse_error( with_geom( { "--nuclide", "Cs137", "Co60", "--age", "5y" } ), "--age" );
  check_parse_error( with_geom( { "--nuclide", "U235:-2y" } ), "negative" );
  check_parse_error( with_geom( {} ), "--nuclide" );

  // The physics switches default to the Activity/Shielding tool's settings.
  {
    const BatchCascadeFactors::Inputs def = parse( with_geom( { "--nuclide", "Cs137" } ) );
    BOOST_CHECK( def.shield_scatter && def.angular_correlation );
    BOOST_CHECK_EQUAL( def.config->options.attenuate_for_air,
                       ShieldingSourceFitCalc::ShieldingSourceFitOptions().attenuate_for_air );
    const BatchCascadeFactors::Inputs off = parse( with_geom( { "--nuclide", "Cs137", "--shield-scatter=false",
                                                    "--angular-correlation=0", "--air-attenuation=false" } ) );
    BOOST_CHECK( !off.shield_scatter && !off.angular_correlation && !off.config->options.attenuate_for_air );
  }
}//BOOST_AUTO_TEST_CASE( NuclideAndAgeForms )


BOOST_AUTO_TEST_CASE( GeometryShieldAndSourceSyntax )
{
  set_data_dir();
  const double cm = PhysicalUnits::cm;

  {
    const BatchCascadeFactors::Inputs in = parse( { "--nuclide", "Cs137", "--distance", "25",
                                                    "--shield", "Fe: t=1cm", "--shield", "Pb: t=2 mm",
                                                    "--shield", "generic: an=26, ad=10" } );
    BOOST_CHECK_CLOSE( in.config->distance, 25.0 * cm, 1.0E-9 );   //a bare number is cm
    BOOST_REQUIRE_EQUAL( in.config->shieldings.size(), 3 );
    BOOST_CHECK( in.config->shieldings[0].m_material == material( "Fe" ) );
    BOOST_CHECK_CLOSE( in.config->shieldings[0].m_dimensions[0], 1.0 * cm, 1.0E-9 );
    BOOST_CHECK_CLOSE( in.config->shieldings[1].m_dimensions[0], 0.2 * cm, 1.0E-9 );
    BOOST_CHECK( in.config->shieldings[2].m_isGenericMaterial );
    BOOST_CHECK_CLOSE( in.config->shieldings[2].m_dimensions[0], 26.0, 1.0E-9 );
    BOOST_CHECK_CLOSE( in.config->shieldings[2].m_dimensions[1], 10.0 * PhysicalUnits::g / PhysicalUnits::cm2, 1.0E-9 );
  }

  {
    const BatchCascadeFactors::Inputs in = parse( { "--nuclide", "Eu152", "Cs137", "--geometry", "cylinder-end-on",
                                                    "--distance", "30cm", "--shield", "Concrete: r=5cm, l=3cm",
                                                    "--shield", "stainless-steel: r=0.3cm, l=0.3cm",
                                                    "--trace", "Eu152: layer=1, type=per-cm3" } );
    BOOST_CHECK( in.config->geometry == GeometryType::CylinderEndOn );
    BOOST_REQUIRE_EQUAL( in.config->shieldings.size(), 2 );
    BOOST_CHECK_CLOSE( in.config->shieldings[0].m_dimensions[0], 5.0 * cm, 1.0E-9 );
    BOOST_CHECK_CLOSE( in.config->shieldings[0].m_dimensions[1], 3.0 * cm, 1.0E-9 );
    BOOST_REQUIRE_EQUAL( in.config->shieldings[0].m_traceSources.size(), 1 );
    BOOST_CHECK( in.config->shieldings[0].m_traceSources[0].m_type == TraceActivityType::ActivityPerCm3 );
    BOOST_REQUIRE_EQUAL( in.config->sources.size(), 2 );
    BOOST_CHECK( in.config->sources[0].sourceType == ModelSourceType::Trace );
    BOOST_CHECK( in.config->sources[1].sourceType == ModelSourceType::Point );
  }

  {
    const BatchCascadeFactors::Inputs in = parse( { "--nuclide", "U235", "U238", "--distance", "30cm",
                                                    "--shield", "U: t=0.5cm",
                                                    "--self-atten", "U235: layer=1, frac=0.2",
                                                    "--self-atten", "U238: layer=1, frac=0.8" } );
    BOOST_REQUIRE_EQUAL( in.config->shieldings.size(), 1 );
    BOOST_CHECK_EQUAL( in.config->shieldings[0].m_nuclideFractions_.size(), 1 );
    BOOST_CHECK( in.config->sources[0].sourceType == ModelSourceType::Intrinsic );
  }

  const vector<string> cs = { "--nuclide", "Cs137" };
  const auto plus = [&cs]( const vector<string> &extra ) {
    vector<string> answer = cs;
    answer.insert( end(answer), begin(extra), end(extra) );
    return answer;
  };

  check_parse_error( { "--nuclide", "Cs137" }, "--distance" );
  check_parse_error( plus( { "--distance", "-5cm" } ), "--distance" );
  check_parse_error( plus( { "--distance", "10cm", "--geometry", "pyramid" } ), "pyramid" );
  check_parse_error( plus( { "--distance", "10cm", "--shield", "Unobtainium: t=1cm" } ), "Unobtainium" );
  check_parse_error( plus( { "--distance", "10cm", "--shield", "Fe: r=1cm" } ), "r" );            //not a sphere key
  check_parse_error( plus( { "--distance", "10cm", "--shield", "Fe" } ), "Fe" );
  check_parse_error( plus( { "--distance", "10cm", "--shield", "Fe: t=1cm",
                             "--trace", "Cs137: layer=2, type=total" } ), "layer" );
  check_parse_error( { "--nuclide", "Co60", "--distance", "10cm", "--shield", "Fe: t=1cm",
                       "--trace", "Cs137: layer=1, type=total" }, "--nuclide" );
  check_parse_error( plus( { "--distance", "10cm", "--shield", "Fe: t=1cm", "--shield", "Pb: t=1cm",
                             "--trace", "Cs137: layer=2, type=exponential, relax=1cm" } ), "layer" );
  check_parse_error( plus( { "--distance", "10cm", "--shield", "Fe: t=1cm",
                             "--trace", "Cs137: layer=1, type=sometimes" } ), "sometimes" );
  check_parse_error( { "--nuclide", "U235", "U238", "--distance", "30cm", "--shield", "U: t=0.5cm",
                       "--self-atten", "U235: layer=1, frac=0.6",
                       "--self-atten", "U238: layer=1, frac=0.6" }, "1" );
  check_parse_error( { "--nuclide", "U235", "--distance", "30cm", "--shield", "Fe: t=0.5cm",
                       "--self-atten", "U235: layer=1, frac=0.5" }, "U" );
  check_parse_error( { "--nuclide", "U235", "--distance", "30cm", "--shield", "U: t=0.5cm",
                       "--self-atten", "U235: layer=1, frac=1.5" }, "frac" );
  check_parse_error( plus( { "--distance", "10cm", "--no-such-option", "1" } ), "no-such-option" );
  BOOST_CHECK( !parse( plus( { "--distance", "10cm", "--shield-scatter", "false" } ) ).shield_scatter );
  check_parse_error( plus( { "--distance", "10cm", "--shield", "Fe: t=1cm", "Co60" } ), "positional" );
  check_parse_error( plus( { "--distance", "10cm", "--output-format", "xml" } ), "xml" );
  check_parse_error( plus( { "--distance", "10cm", "--output-format", "json,csv" } ), "--out-file" );
  check_parse_error( plus( { "--distance", "10cm", "--volumetric-eff-method", "magic" } ), "magic" );
}//BOOST_AUTO_TEST_CASE( GeometryShieldAndSourceSyntax )


BOOST_AUTO_TEST_CASE( DetectorAndFwhmRules )
{
  set_data_dir();
  const vector<string> rest = { "--nuclide", "Cs137", "--distance", "10cm" };

  {
    const BatchCascadeFactors::Inputs in = parse( rest );
    BOOST_REQUIRE( in.drf );
    BOOST_CHECK_EQUAL( in.fwhm_source, "detector response" );
    BOOST_CHECK_CLOSE( in.fwhm( 661.657 ), in.drf->peakResolutionFWHM( 661.657f ), 1.0E-4 );
    BOOST_CHECK_CLOSE( in.min_energy, in.drf->lowerEnergy(), 1.0E-9 );
    BOOST_CHECK_CLOSE( in.max_energy, in.drf->upperEnergy(), 1.0E-9 );
  }

  {
    // The command line's FWHM is used in place of the DRF's, with a note.
    vector<string> extra = rest;
    extra.insert( end(extra), { "--fwhm", "2.0" } );
    const BatchCascadeFactors::Inputs in = parse( extra );
    BOOST_CHECK_EQUAL( in.fwhm_source, "command line" );
    BOOST_CHECK_CLOSE( in.fwhm( 661.657 ), 2.0, 1.0E-9 );
    const bool noted = std::any_of( begin(in.messages), end(in.messages), []( const string &m ){
      return SpecUtils::icontains( m, "fwhm" );
    } );
    BOOST_CHECK( noted );

    vector<string> form_args = rest;
    form_args.insert( end(form_args), { "--fwhm-form", "sqrt-poly", "--fwhm-coefs", "1,3" } );
    const BatchCascadeFactors::Inputs form = parse( form_args );
    BOOST_CHECK_EQUAL( form.fwhm_source, "command line" );
    BOOST_CHECK_CLOSE( form.fwhm( 1000.0 ), 2.0, 1.0E-4 );   //sqrt(1 + 3*(1000/1000))

    vector<string> both = rest;
    both.insert( end(both), { "--fwhm", "2.0", "--fwhm-form", "sqrt-poly", "--fwhm-coefs", "1,3" } );
    check_parse_error( both, "not both" );
  }

  // A DRF without FWHM: the command line must give it, one way.
  const string no_fwhm = modified_drf( "no_fwhm_drf", { {"<ResolutionForm>SqrtPolynomial</ResolutionForm>",
                                                         "<ResolutionForm>Undefined</ResolutionForm>"},
                                                        {"<ResolutionCoefficients>1.99 2.34</ResolutionCoefficients>",
                                                         "<ResolutionCoefficients></ResolutionCoefficients>"} } );
  const auto with_drf = [&rest]( const string &drf, const vector<string> &extra ) {
    vector<string> answer = { "--batch-cascade-factors", "--drf-file", drf };
    answer.insert( end(answer), begin(rest), end(rest) );
    answer.insert( end(answer), begin(extra), end(extra) );
    return answer;
  };
  {
    const BatchCascadeFactors::Inputs in = BatchCascadeFactors::parse_arguments( with_drf( no_fwhm, { "--fwhm", "1.5" } ) );
    BOOST_CHECK_EQUAL( in.fwhm_source, "command line" );
    BOOST_CHECK_CLOSE( in.fwhm( 100.0 ), 1.5, 1.0E-9 );
    BOOST_CHECK_CLOSE( in.fwhm( 2000.0 ), 1.5, 1.0E-9 );

    const BatchCascadeFactors::Inputs form = BatchCascadeFactors::parse_arguments(
                     with_drf( no_fwhm, { "--fwhm-form", "sqrt-poly", "--fwhm-coefs", "1.99,2.34" } ) );
    BOOST_CHECK_EQUAL( form.fwhm_source, "command line" );
    BOOST_CHECK_CLOSE( form.fwhm( 661.657 ), parse( rest ).fwhm( 661.657 ), 1.0E-4 );
  }
  const auto drf_error = [&with_drf]( const string &drf, const vector<string> &extra, const string &fragment ) {
    bool threw = false;
    try
    {
      BatchCascadeFactors::parse_arguments( with_drf( drf, extra ) );
    }catch( std::exception &e )
    {
      threw = true;
      BOOST_CHECK_MESSAGE( SpecUtils::icontains( e.what(), fragment ),
                           "Error '" << e.what() << "' does not mention '" << fragment << "'" );
    }
    BOOST_CHECK_MESSAGE( threw, "Expected an error mentioning '" << fragment << "'" );
  };
  drf_error( no_fwhm, {}, "fwhm" );
  drf_error( no_fwhm, { "--fwhm", "1.5", "--fwhm-form", "sqrt-poly", "--fwhm-coefs", "1,2" }, "fwhm" );
  drf_error( no_fwhm, { "--fwhm-form", "sqrt-poly" }, "fwhm-coefs" );
  drf_error( no_fwhm, { "--fwhm", "-1" }, "fwhm" );

  // A fixed-geometry DRF, and one with no total efficiency, can not be used.
  const string fixed = modified_drf( "fixed_geom_drf", { {"<Geometry>FAR-FIELD-ABSOLUTE</Geometry>",
                                                          "<Geometry>FIXED-TOTAL</Geometry>"} } );
  drf_error( fixed, {}, "fixed" );
  drf_error( SpecUtils::append_path( g_test_data_dir, "RelActAutoBatch/Eu152/other_det_eff.drf.xml" ), {},
             "total-efficiency" );
  drf_error( "/no/such/file.drf.xml", {}, "detector response" );

  {
    bool threw = false;
    try
    {
      BatchCascadeFactors::parse_arguments( { "--batch-cascade-factors", "--nuclide", "Cs137", "--distance", "10cm" } );
    }catch( std::exception &e )
    {
      threw = true;
      BOOST_CHECK( SpecUtils::icontains( e.what(), "detector response" ) );
    }
    BOOST_CHECK( threw );
  }

  SpecUtils::remove_file( no_fwhm );
  SpecUtils::remove_file( fixed );
}//BOOST_AUTO_TEST_CASE( DetectorAndFwhmRules )


// ------------------------------------------------------------------------------------------------
// The numbers are the fit's
// ------------------------------------------------------------------------------------------------

/** Co-60, a point source behind iron and lead: the mode's numbers are those of a hand-built fit
 scene; the same scene from an .act.shield.xml file gives the same numbers; and a two-nuclide run
 gives each nuclide's single-nuclide numbers. */
BOOST_AUTO_TEST_CASE( SyncPointSourceAndFileForm )
{
  set_data_dir();
  const double cm = PhysicalUnits::cm;
  const vector<string> cl = { "--nuclide", "Co60", "--distance", "25cm",
                              "--shield", "Fe: t=0.5cm", "--shield", "Pb: t=0.3cm" };

  const BatchCascadeFactors::Inputs inputs = parse( cl );
  const BatchCascadeFactors::Results results = BatchCascadeFactors::compute( inputs );
  const BatchCascadeFactors::NuclideResult &co60 = nuclide_result( results, "Co60" );
  BOOST_CHECK_EQUAL( co60.source_type, "point" );
  BOOST_REQUIRE( window_at( co60, 1173.228 ) && window_at( co60, 1332.492 ) );

  ShieldSourceConfig scene;
  scene.geometry = GeometryType::Spherical;
  scene.distance = 25.0 * cm;
  scene.shieldings = { material_shell( "Fe", GeometryType::Spherical, 0.5 * cm ),
                       material_shell( "Pb", GeometryType::Spherical, 0.3 * cm ) };
  scene.sources = { unit_source( nuc( "Co60" ), ModelSourceType::Point ) };
  scene.options = mode_options();
  check_sync( co60, hand_evaluate( scene, inputs.drf, co60 ), 1.0E-9 );

  // The same scene, from a file.
  {
    rapidxml::xml_document<char> doc;
    ShieldingSourceDisplay::ShieldingSourceDisplayState state;
    state.config = inputs.config;
    state.serialize( &doc );
    string xml;
    rapidxml::print( std::back_inserter( xml ), doc, 0 );
    const string file = write_temp_file( "cascade_factors.act.shield.xml", xml );

    const BatchCascadeFactors::Results from_file = compute( { "--act-shield-file", file } );
    check_same_windows( nuclide_result( from_file, "Co60" ), co60, 1.0E-12 );
    BOOST_CHECK_EQUAL( from_file.inputs.nuclides.at( 0 ).age_source, "act-shield-file" );

    // ... which can not be combined with the command-line geometry.
    check_parse_error( { "--act-shield-file", file, "--distance", "10cm" }, "can not be combined" );
    check_parse_error( { "--act-shield-file", file, "--nuclide", "Cs137" }, "can not be combined" );
    SpecUtils::remove_file( file );
  }

  // Two nuclides: each as on its own.
  {
    vector<string> two = cl;
    two.insert( begin(two) + 2, "Ba133" );   //--nuclide Co60 Ba133 ...
    const BatchCascadeFactors::Results both = compute( two );
    BOOST_REQUIRE_EQUAL( both.nuclides.size(), 2 );
    check_same_windows( nuclide_result( both, "Co60" ), co60, 1.0E-12 );

    const BatchCascadeFactors::Results ba_only = compute( { "--nuclide", "Ba133", "--distance", "25cm",
                                                             "--shield", "Fe: t=0.5cm", "--shield", "Pb: t=0.3cm" } );
    check_same_windows( nuclide_result( both, "Ba133" ), nuclide_result( ba_only, "Ba133" ), 1.0E-12 );
  }
}//BOOST_AUTO_TEST_CASE( SyncPointSourceAndFileForm )


/** Eu-152 spread through a concrete cylinder (per cm3) inside a steel shell: the mode's numbers -
 line windows and the volumetric pure sums - are those of the hand-built fit scene. */
BOOST_AUTO_TEST_CASE( SyncTraceSource )
{
  set_data_dir();
  const FewVolumetricLines few_lines;
  const double cm = PhysicalUnits::cm;

  const BatchCascadeFactors::Inputs inputs = parse( { "--nuclide", "Eu152", "--geometry", "cylinder-end-on",
                                    "--distance", "30cm", "--shield", "Concrete: r=5cm, l=3cm",
                                    "--shield", "stainless-steel: r=0.3cm, l=0.3cm",
                                    "--trace", "Eu152: layer=1, type=per-cm3",
                                    "--min-intensity", "0.02", "--min-sum-rate-rel", "1E-3" } );
  const BatchCascadeFactors::Results results = BatchCascadeFactors::compute( inputs );
  const BatchCascadeFactors::NuclideResult &eu = nuclide_result( results, "Eu152" );
  BOOST_CHECK_EQUAL( eu.source_type, "trace" );
  BOOST_REQUIRE( window_at( eu, 344.2785 ) );

  ShieldingInfo concrete = material_shell( "Concrete", GeometryType::CylinderEndOn, 5.0 * cm, 3.0 * cm );
  TraceSourceInfo trace;
  trace.m_type = TraceActivityType::ActivityPerCm3;
  trace.m_fitActivity = false;
  trace.m_nuclide = nuc( "Eu152" );
  trace.m_activity = 1.0 * PhysicalUnits::bq;
  trace.m_relaxationDistance = 0.0f;
  concrete.m_traceSources.push_back( trace );

  ShieldSourceConfig scene;
  scene.geometry = GeometryType::CylinderEndOn;
  scene.distance = 30.0 * cm;
  scene.shieldings = { concrete, material_shell( "stainless-steel", GeometryType::CylinderEndOn, 0.3 * cm, 0.3 * cm ) };
  scene.sources = { unit_source( nuc( "Eu152" ), ModelSourceType::Trace ) };
  scene.options = mode_options();
  check_sync( eu, hand_evaluate( scene, inputs.drf, eu ), 1.0E-9 );

  for( const BatchCascadeFactors::WindowResult &wr : eu.windows )
  {
    if( wr.pure_sum || !wr.fep_absolute || !wr.total_absolute )
      continue;
    BOOST_CHECK_GT( *wr.total_absolute, *wr.fep_absolute );
  }
}//BOOST_AUTO_TEST_CASE( SyncTraceSource )


/** Uranium self-attenuating sphere: a two-nuclide run gives each nuclide what a run of it alone does
 (the other nuclide is then just part of the uranium). */
BOOST_AUTO_TEST_CASE( SelfAttenuatingSource )
{
  set_data_dir();
  const FewVolumetricLines few_lines;

  const vector<string> common = { "--distance", "30cm", "--shield", "U: t=0.5cm", "--min-intensity", "0.02",
                                  "--max-energy", "1100", "--min-sum-rate-rel", "1E-3" };
  vector<string> both_args = { "--nuclide", "U235", "U238",
                               "--self-atten", "U235: layer=1, frac=0.2", "--self-atten", "U238: layer=1, frac=0.8" };
  both_args.insert( end(both_args), begin(common), end(common) );
  vector<string> one_args = { "--nuclide", "U235", "--self-atten", "U235: layer=1, frac=0.2" };
  one_args.insert( end(one_args), begin(common), end(common) );

  const BatchCascadeFactors::Results both = compute( both_args );
  const BatchCascadeFactors::Results one = compute( one_args );
  const BatchCascadeFactors::NuclideResult &u235 = nuclide_result( both, "U235" );
  BOOST_CHECK_EQUAL( u235.source_type, "self-attenuating" );
  BOOST_REQUIRE( window_at( u235, 185.715 ) );
  check_same_windows( u235, nuclide_result( one, "U235" ), 1.0E-12 );

  // Self-absorption in 5 mm of uranium: lower energies are attenuated more.
  const BatchCascadeFactors::WindowResult * const w186 = window_at( u235, 185.715 );
  BOOST_REQUIRE( w186->transmission );
  BOOST_CHECK_LT( *w186->transmission, 0.5 );
  const BatchCascadeFactors::NuclideResult &u238 = nuclide_result( both, "U238" );
  const BatchCascadeFactors::WindowResult * const w63 = window_at( u238, 63.29, 0.2 );
  BOOST_REQUIRE( w63 && w63->transmission );
  BOOST_CHECK_LT( *w63->transmission, *w186->transmission );
}//BOOST_AUTO_TEST_CASE( SelfAttenuatingSource )


/** The Ba-133 437 keV pure sum is the cascade part of a fit's 437 keV sum peak, for a point source
 and for a (tiny) trace source - which also agree with each other. */
BOOST_AUTO_TEST_CASE( PureSumMatchesSumPeak )
{
  set_data_dir();
  const FewVolumetricLines few_lines;
  const double cm = PhysicalUnits::cm;
  const SandiaDecay::Nuclide * const ba133 = nuc( "Ba133" );

  const vector<string> common = { "--nuclide", "Ba133", "--distance", "10cm", "--min-sum-rate-rel", "1E-4" };
  vector<string> trace_args = common;
  trace_args.insert( end(trace_args), { "--shield", "void: t=0.1cm", "--trace", "Ba133: layer=1, type=total" } );

  const BatchCascadeFactors::Results point_res = compute( common );
  const BatchCascadeFactors::Results trace_res = compute( trace_args );

  for( const bool is_trace : { false, true } )
  {
    const BatchCascadeFactors::NuclideResult &nr = nuclide_result( is_trace ? trace_res : point_res, "Ba133" );
    const BatchCascadeFactors::WindowResult * const w437 = window_at( nr, 437.01 );
    BOOST_REQUIRE_MESSAGE( w437, "No 437 keV window (" << (is_trace ? "trace" : "point") << ")" );
    BOOST_CHECK( w437->pure_sum );
    BOOST_CHECK( w437->lines.empty() );
    BOOST_REQUIRE( w437->pure_sum_rate && w437->pure_sum_energy_keV );
    BOOST_CHECK_GT( *w437->pure_sum_rate, 0.0 );
    BOOST_CHECK_SMALL( *w437->pure_sum_energy_keV - 437.01, 1.0 );

    // A fit scene with the 81 and 356 keV peaks and the 437 keV sum peak, random summing on with a
    //  zero resolving time - so the sum peak's counts are its cascade part only.
    const double live_time = 3600.0;
    auto foreground = make_shared<SpecUtils::Measurement>();
    foreground->set_gamma_counts( make_shared<vector<float>>( 4, 1.0E5f ), static_cast<float>( live_time ),
                                  static_cast<float>( live_time ) );

    ShieldingSourceChi2Fcn::ShieldSourceInput input;
    input.config.geometry = GeometryType::Spherical;
    input.config.distance = 10.0 * cm;
    input.config.options = mode_options();
    input.config.options.random_sum.enabled = true;
    input.config.options.random_sum.fit_time = false;
    input.config.options.random_sum.resolving_time = 0.0;
    if( is_trace )
    {
      ShieldingInfo sphere = material_shell( "void", GeometryType::Spherical, 0.1 * cm );
      TraceSourceInfo trace;
      trace.m_type = TraceActivityType::TotalActivity;
      trace.m_fitActivity = false;
      trace.m_nuclide = ba133;
      trace.m_activity = 1.0 * PhysicalUnits::bq;
      trace.m_relaxationDistance = 0.0f;
      sphere.m_traceSources.push_back( trace );
      input.config.shieldings = { sphere };
    }
    input.config.sources = { unit_source( ba133, is_trace ? ModelSourceType::Trace : ModelSourceType::Point ) };
    input.detector = point_res.inputs.drf;
    input.foreground = foreground;
    input.supplemental_options.compute = false;
    input.foreground_peaks.push_back( line_peak( ba133, 80.9979, 0.6, 1.0E6 ) );
    input.foreground_peaks.push_back( line_peak( ba133, 356.0129, 0.7, 1.0E6 ) );
    auto sum = make_shared<PeakDef>( 437.01, w437->half_width_keV / input.config.options.photopeak_cluster_sigma, 1.0E4 );
    sum->setPeakAreaUncert( 100.0 );
    sum->setSumPeak( 80.9979f, 356.0129f, ba133 );
    sum->useForShieldingSourceFit( true );
    input.foreground_peaks.push_back( sum );

    const pair<shared_ptr<ShieldingSourceChi2Fcn>, ShieldingSourceFitCalc::FitParameters> created
                                                           = ShieldingSourceChi2Fcn::create( input );
    const shared_ptr<ShieldingSourceChi2Fcn> &fcn = created.first;
    BOOST_REQUIRE( fcn->sumPeakHasCascadePart( fcn->peaks().back() ) );
    const vector<double> params = created.second.values();
    vector<PeakDetail> log;
    ShieldingSourceChi2Fcn::NucMixtureCache cache;
    fcn->energy_chi_contributions( params, vector<double>( params.size(), 0.0 ), cache, &log );
    BOOST_REQUIRE_EQUAL( log.size(), 3 );
    BOOST_REQUIRE( log[2].isSumPeak );

    const double per_bq_s = 1.0 / ((fcn->totalActivity( ba133, params ) / PhysicalUnits::bq)
                                   * (fcn->liveTime() / PhysicalUnits::second));
    BOOST_TEST_MESSAGE( (is_trace ? "trace" : "point") << ": batch 437 keV rate " << *w437->pure_sum_rate
                        << ", fit sum-peak cascade part " << log[2].sumCascadeCounts * per_bq_s );
    BOOST_CHECK_CLOSE( *w437->pure_sum_rate, log[2].sumCascadeCounts * per_bq_s, 1.0E-6 );
  }//for( const bool is_trace : { false, true } )

  // A 1 mm radius source in nothing is a point source.
  const BatchCascadeFactors::NuclideResult &pt = nuclide_result( point_res, "Ba133" );
  const BatchCascadeFactors::NuclideResult &tr = nuclide_result( trace_res, "Ba133" );
  BOOST_CHECK_CLOSE( *window_at( tr, 437.01 )->pure_sum_rate, *window_at( pt, 437.01 )->pure_sum_rate, 0.5 );
  const BatchCascadeFactors::WindowResult * const pt356 = window_at( pt, 356.0129, 0.1 );
  const BatchCascadeFactors::WindowResult * const tr356 = window_at( tr, 356.0129, 0.1 );
  BOOST_REQUIRE( pt356 && tr356 );
  BOOST_CHECK_CLOSE( tr356->counts_per_bq_s, pt356->counts_per_bq_s, 0.5 );
  BOOST_CHECK_CLOSE( *tr356->summing_net, *pt356->summing_net, 0.5 );
  BOOST_REQUIRE( tr356->total_absolute && pt356->total_absolute );
  BOOST_CHECK_GT( *tr356->total_absolute, *tr356->fep_absolute );
  BOOST_CHECK_CLOSE( *tr356->total_absolute, *pt356->total_absolute, 0.5 );
}//BOOST_AUTO_TEST_CASE( PureSumMatchesSumPeak )


/** Explicit cascade-sum windows leave a point-only scene's line counts unchanged, bit for bit (no
 extra partner energies); a volumetric scene gets partner energies at its windows, and its line
 counts do not move either - but for the scatter model's energy grid (CascadeScatterModel), which
 spans the partner energies, so a window above them all shifts its interpolation by ~5E-6. */
BOOST_AUTO_TEST_CASE( SumWindowsLeaveLinesUnchanged )
{
  set_data_dir();
  const FewVolumetricLines few_lines;
  const double cm = PhysicalUnits::cm;
  const SandiaDecay::Nuclide * const ba133 = nuc( "Ba133" );
  const shared_ptr<const DetectorPeakResponse> drf = parse( { "--nuclide", "Ba133", "--distance", "10cm" } ).drf;

  for( const bool is_trace : { false, true } )
  {
    const auto evaluate = [&]( const vector<pair<double,double>> &sum_windows,
                               vector<double> &partners ) -> vector<double> {
      ShieldingSourceChi2Fcn::ShieldSourceInput input;
      input.config.geometry = GeometryType::Spherical;
      input.config.distance = 10.0 * cm;
      input.config.options = mode_options();
      if( is_trace )
      {
        ShieldingInfo sphere = material_shell( "Fe", GeometryType::Spherical, 0.5 * cm );
        TraceSourceInfo trace;
        trace.m_type = TraceActivityType::TotalActivity;
        trace.m_fitActivity = false;
        trace.m_nuclide = ba133;
        trace.m_activity = 1.0 * PhysicalUnits::bq;
        trace.m_relaxationDistance = 0.0f;
        sphere.m_traceSources.push_back( trace );
        input.config.shieldings = { sphere };
      }else
      {
        input.config.shieldings = { material_shell( "Fe", GeometryType::Spherical, 0.5 * cm ) };
      }
      input.config.sources = { unit_source( ba133, is_trace ? ModelSourceType::Trace : ModelSourceType::Point ) };
      input.detector = drf;
      input.supplemental_options.compute = false;
      input.cascade_sum_windows = sum_windows;
      for( const double energy : { 80.9979, 276.3989, 302.8508, 356.0129, 383.8485 } )
        input.foreground_peaks.push_back( line_peak( ba133, energy, 0.65 ) );

      const pair<shared_ptr<ShieldingSourceChi2Fcn>, ShieldingSourceFitCalc::FitParameters> created
                                                             = ShieldingSourceChi2Fcn::create( input );
      partners = created.first->cascadeCalc()->allPartnerEnergies();
      ShieldingSourceChi2Fcn::NucMixtureCache cache;
      return created.first->expected_peak_counts_imp<double>( created.second.values(), cache );
    };//evaluate

    vector<double> partners_without, partners_with;
    const vector<double> without = evaluate( {}, partners_without );
    const vector<double> with = evaluate( { {437.01, 0.8}, {659.0, 0.9} }, partners_with );
    BOOST_REQUIRE_EQUAL( without.size(), with.size() );

    const auto has_partner = []( const vector<double> &partners, const double energy ) {
      return std::any_of( begin(partners), end(partners), [energy]( const double e ){ return fabs( e - energy ) < 0.25; } );
    };

    if( !is_trace )
    {
      BOOST_CHECK( partners_without == partners_with );
      for( size_t i = 0; i < with.size(); ++i )
        BOOST_CHECK_EQUAL( with[i], without[i] );
    }else
    {
      BOOST_CHECK( has_partner( partners_with, 437.01 ) && has_partner( partners_with, 659.0 ) );
      BOOST_CHECK( !has_partner( partners_without, 659.0 ) );
      for( size_t i = 0; i < with.size(); ++i )
        BOOST_CHECK_CLOSE( with[i], without[i], 2.0E-3 );
    }
  }//for( const bool is_trace : { false, true } )
}//BOOST_AUTO_TEST_CASE( SumWindowsLeaveLinesUnchanged )


// ------------------------------------------------------------------------------------------------
// Physics sanity
// ------------------------------------------------------------------------------------------------

BOOST_AUTO_TEST_CASE( Co60PointSanity )
{
  set_data_dir();

  double prev_out_1173 = 0.0, prev_out_1332 = 0.0, prev_sum_in_rate = std::numeric_limits<double>::max();
  for( const char *distance : { "5cm", "10cm", "25cm" } )
  {
    const BatchCascadeFactors::Results res = compute( { "--nuclide", "Co60", "--distance", distance } );
    const BatchCascadeFactors::NuclideResult &co60 = nuclide_result( res, "Co60" );

    const BatchCascadeFactors::WindowResult * const w1173 = window_at( co60, 1173.228, 0.1 );
    const BatchCascadeFactors::WindowResult * const w1332 = window_at( co60, 1332.492, 0.1 );
    const BatchCascadeFactors::WindowResult * const w2505 = window_at( co60, 2505.69, 1.0 );
    BOOST_REQUIRE( w1173 && w1332 );
    BOOST_REQUIRE_MESSAGE( w2505, "No 2505 keV window at " << distance );

    BOOST_REQUIRE( w1173->summing_out && w1332->summing_out );
    BOOST_CHECK_LT( *w1173->summing_out, 1.0 );
    BOOST_CHECK_LT( *w1332->summing_out, 1.0 );
    BOOST_CHECK_GT( *w1173->summing_out, prev_out_1173 );
    BOOST_CHECK_GT( *w1332->summing_out, prev_out_1332 );
    prev_out_1173 = *w1173->summing_out;
    prev_out_1332 = *w1332->summing_out;

    BOOST_REQUIRE( w1173->lines.size() >= 1 );
    BOOST_CHECK_CLOSE( w1173->lines.front().intensity, 0.9985, 0.5 );
    BOOST_CHECK_EQUAL( w1173->lines.front().type, "gamma" );
    BOOST_CHECK( w1173->total_absolute && (*w1173->total_absolute > *w1173->fep_absolute) );
    BOOST_CHECK( w1173->summing_model_complete && *w1173->summing_model_complete );

    // 2505 keV: the decay data's weak crossover line, so a line window - summed into a thousandfold.
    BOOST_CHECK( !w2505->pure_sum );
    BOOST_REQUIRE( !w2505->lines.empty() );
    BOOST_CHECK( w2505->lines.front().below_min_intensity );
    BOOST_REQUIRE( w2505->summing_in && w2505->summing_net );
    BOOST_CHECK_GT( *w2505->summing_in, 100.0 );
    const double sum_in_rate = w2505->counts_per_bq_s * (*w2505->summing_in) / (*w2505->summing_net);
    BOOST_CHECK_LT( sum_in_rate, prev_sum_in_rate );
    prev_sum_in_rate = sum_in_rate;
    BOOST_TEST_MESSAGE( "Co60 at " << distance << ": summing_out(1173)=" << *w1173->summing_out
                        << ", summing_out(1332)=" << *w1332->summing_out
                        << ", summing_in(2505)=" << *w2505->summing_in );

    for( const BatchCascadeFactors::WindowResult &wr : co60.windows )
    {
      BOOST_CHECK( (wr.energy_keV >= res.inputs.min_energy) && (wr.energy_keV <= res.inputs.max_energy) );
      if( wr.pure_sum )
        BOOST_CHECK_GE( wr.counts_per_bq_s, co60.sum_rate_threshold );
    }
  }//for( distances )
}//BOOST_AUTO_TEST_CASE( Co60PointSanity )


// ------------------------------------------------------------------------------------------------
// Output
// ------------------------------------------------------------------------------------------------

BOOST_AUTO_TEST_CASE( RunAndOutput )
{
  set_data_dir();
  const vector<string> co60 = { "--nuclide", "Co60", "--distance", "10cm" };

  {
    std::ostringstream out, err;
    BOOST_CHECK_EQUAL( BatchCascadeFactors::run( args( co60 ), out, err ), 0 );
    BOOST_CHECK( err.str().empty() );

    const nlohmann::json root = nlohmann::json::parse( out.str() );
    BOOST_CHECK( root.contains( "interspec" ) && root.contains( "inputs" ) && root.contains( "messages" ) );
    BOOST_REQUIRE( root["nuclides"].is_array() && (root["nuclides"].size() == 1) );
    const nlohmann::json &n = root["nuclides"][0];
    BOOST_CHECK_EQUAL( n["nuclide"].get<string>(), "Co60" );
    BOOST_REQUIRE( n["windows"].is_array() && !n["windows"].empty() );
    for( const char *key : { "energy_keV", "half_width_keV", "fwhm_keV", "pure_sum", "lines", "fep_intrinsic",
                             "geometric_factor", "transmission", "fep_absolute", "total_absolute", "summing_out",
                             "summing_in", "summing_net", "summing_factor_unc", "summing_model_complete",
                             "fep_rel_unc", "counts_per_bq_s", "pure_sum_rate", "pure_sum_energy_keV" } )
      BOOST_CHECK_MESSAGE( n["windows"][0].contains( key ), "Window has no '" << key << "'" );
    BOOST_CHECK( root["inputs"]["nuclides"][0]["age_source"].get<string>() == "default" );
    const string messages = root["messages"].dump();
    BOOST_CHECK( SpecUtils::icontains( messages, "fluorescence" ) );
  }

  {
    vector<string> csv_args = co60;
    csv_args.insert( end(csv_args), { "--output-format", "csv" } );
    std::ostringstream out, err;
    BOOST_CHECK_EQUAL( BatchCascadeFactors::run( args( csv_args ), out, err ), 0 );
    const string csv = out.str();
    BOOST_CHECK( SpecUtils::starts_with( csv, "#" ) );
    BOOST_CHECK( csv.find( "\nnuclide,source_type,label,requested_energy_keV,energy_keV," ) != string::npos );
    BOOST_CHECK( csv.find( "\nCo60,point,,,1173.228" ) != string::npos );
  }

  {
    // Errors: a message on err, nothing on out.
    std::ostringstream out, err;
    BOOST_CHECK_NE( BatchCascadeFactors::run( args( { "--nuclide", "Fe56", "--distance", "10cm" } ), out, err ), 0 );
    BOOST_CHECK( out.str().empty() );
    BOOST_CHECK( SpecUtils::starts_with( err.str(), "Error:" ) );
  }

  {
    std::ostringstream out, err;
    BOOST_CHECK_EQUAL( BatchCascadeFactors::run( { "--batch-cascade-factors", "--help" }, out, err ), 0 );
    BOOST_CHECK( out.str().find( "--nuclide" ) != string::npos );
    BOOST_CHECK( out.str().find( "--act-shield-file" ) != string::npos );
  }

  {
    // Both formats to files; an existing file is only replaced when asked.
    const string stem = SpecUtils::temp_file_name( "cascade_factors_out", SpecUtils::temp_dir() );
    vector<string> file_args = co60;
    file_args.insert( end(file_args), { "--output-format", "json,csv", "--out-file", stem + ".json" } );

    std::ostringstream out, err;
    BOOST_CHECK_EQUAL( BatchCascadeFactors::run( args( file_args ), out, err ), 0 );
    BOOST_CHECK( out.str().empty() );
    BOOST_CHECK( SpecUtils::is_file( stem + ".json" ) && SpecUtils::is_file( stem + ".csv" ) );
    BOOST_CHECK( nlohmann::json::accept( read_file( stem + ".json" ) ) );

    std::ostringstream out2, err2;
    BOOST_CHECK_NE( BatchCascadeFactors::run( args( file_args ), out2, err2 ), 0 );
    BOOST_CHECK( SpecUtils::icontains( err2.str(), "overwrite" ) );

    file_args.push_back( "--overwrite-output-files" );
    std::ostringstream out3, err3;
    BOOST_CHECK_EQUAL( BatchCascadeFactors::run( args( file_args ), out3, err3 ), 0 );

    SpecUtils::remove_file( stem + ".json" );
    SpecUtils::remove_file( stem + ".csv" );
  }
}//BOOST_AUTO_TEST_CASE( RunAndOutput )


// The sum windows reported are exactly the candidates whose rates pass the threshold: the
//  pre-screen drops none.  Checked against a run with zero thresholds, which evaluates every
//  candidate.  A trace source in lead is the hard case: at the assembly centre the lead attenuates
//  Ba-133's 81 keV line by ~e^-27, far more than it does the source as a whole.
BOOST_AUTO_TEST_CASE( PrescreenDropsNoReportedSumWindow )
{
  set_data_dir();
  const FewVolumetricLines few_lines;

  const vector<string> scene = { "--nuclide", "Ba133", "--shield", "Pb: t=1cm",
                                 "--trace", "Ba133: layer=1, type=total", "--distance", "10cm",
                                 "--min-intensity", "0.01" };
  vector<string> all_args = scene;
  all_args.insert( end(all_args), { "--min-sum-rate-rel", "0", "--min-sum-rate", "0" } );

  const BatchCascadeFactors::Results def_res = compute( scene );
  const BatchCascadeFactors::Results all_res = compute( all_args );
  const BatchCascadeFactors::NuclideResult &def = nuclide_result( def_res, "Ba133" );
  const BatchCascadeFactors::NuclideResult &all = nuclide_result( all_res, "Ba133" );
  const double threshold = def.sum_rate_threshold;
  BOOST_REQUIRE( threshold > 0.0 );

  // A window's sum rate, if it is a sum window: a pure sum's rate, or the summing-in rate of a
  //  window that only holds lines below --min-intensity.
  const auto sum_rate_of = []( const BatchCascadeFactors::WindowResult &wr ) -> std::optional<double> {
    if( wr.pure_sum )
      return wr.counts_per_bq_s;
    bool all_weak = !wr.lines.empty();
    for( const BatchCascadeFactors::LineResult &line : wr.lines )
      all_weak = (all_weak && line.below_min_intensity);
    if( !all_weak )
      return std::nullopt;
    const double net = wr.summing_net.value_or( 1.0 );
    return (net > 0.0) ? (wr.counts_per_bq_s * wr.summing_in.value_or( 0.0 ) / net) : 0.0;
  };

  size_t num_sum_windows = 0;
  for( const BatchCascadeFactors::WindowResult &wr : all.windows )
  {
    const std::optional<double> rate = sum_rate_of( wr );
    const BatchCascadeFactors::WindowResult * const reported = window_at( def, wr.energy_keV, 0.01 );
    if( !rate || (*rate >= threshold * (1.0 + 1.0E-6)) )
    {
      num_sum_windows += (rate ? 1 : 0);
      BOOST_CHECK_MESSAGE( reported, "The window at " << wr.energy_keV << " keV (sum rate "
                           << (rate ? *rate : 0.0) << ", threshold " << threshold << ") was not reported" );
      if( reported )
        BOOST_CHECK_CLOSE( reported->counts_per_bq_s, wr.counts_per_bq_s, 1.0E-4 );
    }else if( *rate < threshold * (1.0 - 1.0E-6) )
    {
      BOOST_CHECK_MESSAGE( !reported, "The window at " << wr.energy_keV << " keV is under the threshold, but reported" );
    }
  }//for( loop over every candidate's window )

  for( const BatchCascadeFactors::WindowResult &wr : def.windows )
    BOOST_CHECK_MESSAGE( window_at( all, wr.energy_keV, 0.01 ), "The window at " << wr.energy_keV << " keV is not a candidate" );

  // The Ba-133 crossover, which pre-screening at the assembly centre used to drop, among others.
  BOOST_CHECK_GE( num_sum_windows, 5 );
  const BatchCascadeFactors::WindowResult * const w437 = window_at( def, 437.01, 0.1 );
  BOOST_REQUIRE( w437 );
  BOOST_CHECK( w437->pure_sum );
}//BOOST_AUTO_TEST_CASE( PrescreenDropsNoReportedSumWindow )


// A run mixing source types gives each nuclide what a run of it alone does.
BOOST_AUTO_TEST_CASE( MixedSourceTypesMatchSeparateRuns )
{
  set_data_dir();
  const FewVolumetricLines few_lines;

  const vector<string> common = { "--shield", "Concrete: t=3cm", "--distance", "20cm" };
  const auto with = [&common]( const vector<string> &extra ) -> vector<string> {
    vector<string> answer = common;
    answer.insert( end(answer), begin(extra), end(extra) );
    return answer;
  };

  const BatchCascadeFactors::Results mixed
              = compute( with( { "--nuclide", "Co60", "Cs137", "--trace", "Cs137: layer=1, type=total" } ) );
  const BatchCascadeFactors::Results co_alone = compute( with( { "--nuclide", "Co60" } ) );
  const BatchCascadeFactors::Results cs_alone
              = compute( with( { "--nuclide", "Cs137", "--trace", "Cs137: layer=1, type=total" } ) );

  BOOST_CHECK_EQUAL( nuclide_result( mixed, "Co60" ).source_type, "point" );
  BOOST_CHECK_EQUAL( nuclide_result( mixed, "Cs137" ).source_type, "trace" );
  check_same_windows( nuclide_result( mixed, "Co60" ), nuclide_result( co_alone, "Co60" ), 1.0E-12 );
  check_same_windows( nuclide_result( mixed, "Cs137" ), nuclide_result( cs_alone, "Cs137" ), 1.0E-12 );
  BOOST_CHECK_EQUAL( mixed.resolved_volumetric_eff_method, cs_alone.resolved_volumetric_eff_method );
}//BOOST_AUTO_TEST_CASE( MixedSourceTypesMatchSeparateRuns )


// With two output files, one that can not be written leaves the other as it was.
BOOST_AUTO_TEST_CASE( UnwritableOutputLeavesOthersUntouched )
{
  set_data_dir();

  const string stem = SpecUtils::temp_file_name( "cascade_factors_unwritable", SpecUtils::temp_dir() );
  const string json_path = stem + ".json", csv_path = stem + ".csv";
  {
    std::ofstream previous( json_path.c_str(), ios::out | ios::binary );
    previous << "previous contents";
  }
  BOOST_REQUIRE( std::filesystem::create_directory( csv_path ) );   //where the CSV would be written

  std::ostringstream out, err;
  const int rc = BatchCascadeFactors::run( args( { "--nuclide", "Co60", "--distance", "10cm",
                                                   "--output-format", "json,csv", "--out-file", stem,
                                                   "--overwrite-output-files" } ), out, err );
  BOOST_CHECK_NE( rc, 0 );
  BOOST_CHECK( out.str().empty() );
  BOOST_CHECK( SpecUtils::icontains( err.str(), csv_path ) );
  BOOST_CHECK_EQUAL( read_file( json_path ), "previous contents" );

  SpecUtils::remove_file( json_path );
  std::filesystem::remove( csv_path );
}//BOOST_AUTO_TEST_CASE( UnwritableOutputLeavesOthersUntouched )


// Every listed line is a photon the nuclide emits - a pure E0 transition (stored as a gamma record, e.g.,
//  Eu152's 615.4 keV in Gd152, Bi212's 1800.2 keV) is not, and must neither be listed nor start a window.
BOOST_AUTO_TEST_CASE( ListedLinesAreEmittedPhotons )
{
  set_data_dir();

  const vector<pair<string,double>> cases = { {"Eu152", 615.4}, {"Eu154", 680.72}, {"Th228", 1800.2} };
  for( const pair<string,double> &c : cases )
  {
    const BatchCascadeFactors::Results results
              = compute( { "--nuclide", c.first, "--distance", "10cm", "--min-sum-rate-rel", "1",
                           "--min-sum-rate", "1" } );
    const BatchCascadeFactors::NuclideResult &nr = nuclide_result( results, c.first.c_str() );

    SandiaDecay::NuclideMixture mix;
    mix.addAgedNuclideByActivity( nr.nuclide, 1.0*SandiaDecay::becquerel, nr.age / PhysicalUnits::second );
    map<float,double> photons;  //energy -> photons per parent decay, as the fit clusters them
    for( const SandiaDecay::EnergyRatePair &erp : mix.photons( 0.0 ) )
      photons[static_cast<float>( erp.energy )] += erp.numPerSecond / SandiaDecay::becquerel;

    map<float,double> listed;
    for( const BatchCascadeFactors::WindowResult &wr : nr.windows )
    {
      for( const BatchCascadeFactors::LineResult &line : wr.lines )
      {
        listed[static_cast<float>( line.energy_keV )] += line.intensity;
        BOOST_CHECK_MESSAGE( fabs( line.energy_keV - c.second ) > 0.01,
                             c.first << ": the E0 transition at " << c.second << " keV is listed" );
      }
    }
    BOOST_CHECK( listed.size() > 10 );

    for( const pair<const float,double> &l : listed )
    {
      const map<float,double>::const_iterator pos = photons.find( l.first );
      BOOST_CHECK_MESSAGE( pos != end(photons), c.first << ": " << l.first << " keV is not an emitted photon" );
      if( pos != end(photons) )
        BOOST_CHECK_MESSAGE( l.second <= pos->second * (1.0 + 1.0E-9),
                             c.first << ": " << l.first << " keV lists " << l.second << " per decay, of "
                             << pos->second << " emitted" );
    }
  }//for( const pair<string,double> &c : cases )
}//BOOST_AUTO_TEST_CASE( ListedLinesAreEmittedPhotons )


// ------------------------------------------------------------------------------------------------
// Windows given by the caller (--window, --windows-file)
// ------------------------------------------------------------------------------------------------

namespace
{
/** A number, to full precision, for a command-line argument. */
string exact( const double value )
{
  std::ostringstream strm;
  strm.precision( 17 );
  strm << value;
  return strm.str();
}


/** The --window arguments that give back the windows of `nr` (each at its centre, with its FWHM). */
vector<string> windows_of( const BatchCascadeFactors::NuclideResult &nr )
{
  vector<string> answer = { "--window" };
  for( const BatchCascadeFactors::WindowResult &wr : nr.windows )
    answer.push_back( exact( wr.energy_keV ) + "," + exact( wr.fwhm_keV ) + ",w" + std::to_string( answer.size() ) );
  return answer;
}


/** Giving the windows the tool found, back to it, gives the same numbers - in the order given. */
void check_found_windows_given_back( const vector<string> &cl, const char *symbol )
{
  const BatchCascadeFactors::Results found = compute( cl );
  const BatchCascadeFactors::NuclideResult &nr = nuclide_result( found, symbol );
  BOOST_REQUIRE( nr.windows.size() > 2 );

  // In reverse energy order, to check the output keeps the order given.
  vector<string> win = windows_of( nr );
  std::reverse( begin(win) + 1, end(win) );
  vector<string> given_args = cl;
  for( const char *option : { "--min-intensity", "--min-sum-rate-rel", "--min-sum-rate", "--min-energy", "--max-energy" } )
  {
    const vector<string>::iterator pos = std::find( begin(given_args), end(given_args), string( option ) );
    if( (pos != end(given_args)) && (option != string( "--min-intensity" )) )
      given_args.erase( pos, pos + 2 );
  }
  given_args.insert( end(given_args), begin(win), end(win) );

  const BatchCascadeFactors::Results given = compute( given_args );
  BatchCascadeFactors::NuclideResult reversed = nuclide_result( given, symbol );
  BOOST_REQUIRE_EQUAL( reversed.windows.size(), nr.windows.size() );
  for( size_t i = 0; i + 1 < reversed.windows.size(); ++i )
    BOOST_CHECK_GT( reversed.windows[i].energy_keV, reversed.windows[i + 1].energy_keV );
  for( const BatchCascadeFactors::WindowResult &wr : reversed.windows )
  {
    BOOST_REQUIRE( wr.requested_energy_keV && wr.label );
    BOOST_CHECK_SMALL( *wr.requested_energy_keV - wr.energy_keV, 1.0E-9 * wr.energy_keV );
    BOOST_CHECK( SpecUtils::starts_with( *wr.label, "w" ) );
  }

  std::reverse( begin(reversed.windows), end(reversed.windows) );
  check_same_windows( reversed, nr, 1.0E-9 );
  for( size_t i = 0; i < nr.windows.size(); ++i )
  {
    const BatchCascadeFactors::WindowResult &a = reversed.windows[i], &b = nr.windows[i];
    BOOST_CHECK_CLOSE( a.half_width_keV, b.half_width_keV, 1.0E-9 );
    BOOST_CHECK_EQUAL( a.fep_absolute.has_value(), b.fep_absolute.has_value() );
    if( a.fep_absolute && b.fep_absolute )
      BOOST_CHECK_CLOSE( *a.fep_absolute, *b.fep_absolute, 1.0E-7 );
    if( a.pure_sum_rate && b.pure_sum_rate )
      BOOST_CHECK_CLOSE( *a.pure_sum_rate, *b.pure_sum_rate, 1.0E-7 );
  }
}//check_found_windows_given_back(...)
}//namespace


BOOST_AUTO_TEST_CASE( GivenWindowsReproduceFoundWindows )
{
  set_data_dir();
  // Line windows (including Co-60's 2505 keV crossover) and pure sums (Ba-133's 437 keV).
  check_found_windows_given_back( { "--nuclide", "Co60", "--distance", "10cm" }, "Co60" );
  check_found_windows_given_back( { "--nuclide", "Ba133", "--distance", "5cm", "--min-sum-rate-rel", "1E-4" }, "Ba133" );
  check_found_windows_given_back( { "--nuclide", "Eu152", "--distance", "10cm", "--min-intensity", "0.01",
                                    "--min-sum-rate-rel", "1E-3" }, "Eu152" );
}//BOOST_AUTO_TEST_CASE( GivenWindowsReproduceFoundWindows )


BOOST_AUTO_TEST_CASE( GivenWindowsTraceSource )
{
  set_data_dir();
  const FewVolumetricLines few_lines;
  check_found_windows_given_back( { "--nuclide", "Ba133", "--distance", "20cm", "--shield", "Concrete: t=3cm",
                                    "--trace", "Ba133: layer=1, type=per-cm3", "--min-intensity", "0.01",
                                    "--min-sum-rate-rel", "1E-3" }, "Ba133" );
}//BOOST_AUTO_TEST_CASE( GivenWindowsTraceSource )


/** Windows are reported in the order given, with their labels and FWHMs; one with none of a
 nuclide's lines is a pure-sum window; a nuclide with no line in any window still gets its pure sums;
 and the numbers are the fit's, for those windows. */
BOOST_AUTO_TEST_CASE( GivenWindowsCentreOrderAndLabels )
{
  set_data_dir();
  const double cm = PhysicalUnits::cm;

  const BatchCascadeFactors::Inputs inputs = parse( { "--nuclide", "Co60", "--distance", "10cm",
                                    "--window", "1332.492,2.2,second", "1173.228,,first", "1250,2.0" } );
  BOOST_CHECK_EQUAL( inputs.fwhm_source, "detector response" );
  const BatchCascadeFactors::Results results = BatchCascadeFactors::compute( inputs );
  const BatchCascadeFactors::NuclideResult &co60 = nuclide_result( results, "Co60" );
  BOOST_REQUIRE_EQUAL( co60.windows.size(), 3 );

  const BatchCascadeFactors::WindowResult &w1332 = co60.windows[0], &w1173 = co60.windows[1], &w1250 = co60.windows[2];
  BOOST_CHECK_CLOSE( w1332.energy_keV, 1332.492, 1.0E-5 );
  BOOST_CHECK_CLOSE( *w1332.requested_energy_keV, 1332.492, 1.0E-9 );
  BOOST_CHECK_EQUAL( *w1332.label, "second" );
  BOOST_CHECK_CLOSE( w1332.fwhm_keV, 2.2, 1.0E-9 );
  BOOST_CHECK_CLOSE( w1173.energy_keV, 1173.228, 1.0E-5 );
  BOOST_CHECK_CLOSE( w1173.fwhm_keV, inputs.drf->peakResolutionFWHM( 1173.228f ), 1.0E-4 );
  BOOST_CHECK_EQUAL( *w1173.label, "first" );
  BOOST_CHECK( w1250.pure_sum && w1250.lines.empty() && w1250.pure_sum_rate );
  BOOST_CHECK_EQUAL( *w1250.label, "" );

  // The fit's numbers, for those windows.
  ShieldSourceConfig scene;
  scene.geometry = GeometryType::Spherical;
  scene.distance = 10.0 * cm;
  scene.sources = { unit_source( nuc( "Co60" ), ModelSourceType::Point ) };
  scene.options = mode_options();
  check_sync( co60, hand_evaluate( scene, inputs.drf, co60 ), 1.0E-9 );

  // A window at no nuclide's line (e.g., a fitted centroid) is centred on the nuclide's line in it
  //  nearest the energy given, with a note.
  {
    const BatchCascadeFactors::Results off = compute( { "--nuclide", "Co60", "--distance", "10cm",
                                                        "--window", "1332.3,2.2", "1173.228" } );
    const BatchCascadeFactors::WindowResult &w = nuclide_result( off, "Co60" ).windows.at( 0 );
    BOOST_CHECK_CLOSE( w.energy_keV, 1332.492, 1.0E-5 );
    BOOST_CHECK_CLOSE( *w.requested_energy_keV, 1332.3, 1.0E-9 );
    BOOST_REQUIRE( w.summing_net && w1332.summing_net );
    BOOST_CHECK_CLOSE( w.counts_per_bq_s, w1332.counts_per_bq_s, 1.0E-9 );
    BOOST_CHECK_CLOSE( *w.summing_net, *w1332.summing_net, 1.0E-9 );

    string messages;
    for( const string &m : off.messages )
      messages += m + "\n";
    BOOST_CHECK_MESSAGE( SpecUtils::icontains( messages, "1332.3 -> 1332.49" ), "Messages: " << messages );
  }

  // Line energies to two decimals are those lines; a window no sums land in has no sum energy.
  {
    const BatchCascadeFactors::Results rounded = compute( { "--nuclide", "Co60", "--distance", "10cm",
                                                            "--window", "1332.49,2.2", "2505.69", "661.66" } );
    const BatchCascadeFactors::NuclideResult &nr = nuclide_result( rounded, "Co60" );
    BOOST_REQUIRE_EQUAL( nr.windows.size(), 3 );
    BOOST_CHECK_CLOSE( nr.windows[0].counts_per_bq_s, w1332.counts_per_bq_s, 1.0E-9 );
    BOOST_CHECK_CLOSE( nr.windows[1].energy_keV, 2505.692, 1.0E-5 );
    BOOST_CHECK( !nr.windows[1].pure_sum );
    BOOST_CHECK( nr.windows[2].pure_sum && nr.windows[2].pure_sum_rate );
    BOOST_CHECK_EQUAL( nr.windows[2].counts_per_bq_s, 0.0 );
    BOOST_CHECK( !nr.windows[2].pure_sum_energy_keV );
    for( const string &m : rounded.messages )
      BOOST_CHECK_MESSAGE( m.find( " -> " ) == string::npos, "Unexpected message: " << m );
  }

  // Every window applies to every nuclide; Ba-133 has no line in either of these, so both are its
  //  pure sums - 437 keV as the window the tool finds there.
  const BatchCascadeFactors::Results found = compute( { "--nuclide", "Ba133", "--distance", "10cm" } );
  const BatchCascadeFactors::WindowResult * const ba437 = window_at( nuclide_result( found, "Ba133" ), 437.0, 0.5 );
  BOOST_REQUIRE( ba437 && ba437->pure_sum && ba437->pure_sum_rate );

  const BatchCascadeFactors::Results two = compute( { "--nuclide", "Co60", "Ba133", "--distance", "10cm",
                                                      "--window", exact( ba437->energy_keV ) + "," + exact( ba437->fwhm_keV ),
                                                      "1332.492" } );
  const BatchCascadeFactors::NuclideResult &ba = nuclide_result( two, "Ba133" );
  BOOST_REQUIRE_EQUAL( ba.windows.size(), 2 );
  BOOST_CHECK( ba.windows[0].pure_sum && ba.windows[1].pure_sum );
  BOOST_CHECK_CLOSE( *ba.windows[0].pure_sum_rate, *ba437->pure_sum_rate, 1.0E-7 );
  const BatchCascadeFactors::NuclideResult &co = nuclide_result( two, "Co60" );
  BOOST_REQUIRE_EQUAL( co.windows.size(), 2 );
  BOOST_CHECK( co.windows[0].pure_sum && !co.windows[1].pure_sum );
}//BOOST_AUTO_TEST_CASE( GivenWindowsCentreOrderAndLabels )


/** Two nuclides sharing peaks: a fit of both, with each peak assigned to one nuclide's line, predicts
 for each peak what the two nuclides' numbers at those windows add up to - including Eu-152's
 1005.27 keV line in the peak assigned to Eu-154's 1004.76 keV line, and its summing there. */
BOOST_AUTO_TEST_CASE( GivenWindowsMatchMultiNuclideFit )
{
  set_data_dir();
  const double cm = PhysicalUnits::cm;
  const vector<pair<const char *,double>> peaks = { {"Eu152", 344.2785}, {"Eu154", 1004.76}, {"Eu152", 1408.006},
                                                    {"Eu154", 1274.429}, {"Eu154", 123.0706}, {"Eu152", 121.7817} };
  const double fwhm = 2.0;

  vector<string> cl = { "--nuclide", "Eu152", "Eu154", "--distance", "5cm", "--window" };
  for( const pair<const char *,double> &p : peaks )
    cl.push_back( exact( p.second ) + "," + exact( fwhm ) );
  const BatchCascadeFactors::Inputs inputs = parse( cl );
  const BatchCascadeFactors::Results results = BatchCascadeFactors::compute( inputs );
  const BatchCascadeFactors::NuclideResult &eu152 = nuclide_result( results, "Eu152" );
  const BatchCascadeFactors::NuclideResult &eu154 = nuclide_result( results, "Eu154" );
  BOOST_REQUIRE_EQUAL( eu152.windows.size(), peaks.size() );
  BOOST_REQUIRE_EQUAL( eu154.windows.size(), peaks.size() );

  // Eu-152's 1005.27 keV line is in the window at Eu-154's line, which is centred there.
  const BatchCascadeFactors::WindowResult &w1004 = eu152.windows[1];
  BOOST_REQUIRE( !w1004.pure_sum );
  BOOST_CHECK_CLOSE( w1004.energy_keV, 1004.76, 1.0E-6 );
  BOOST_CHECK( std::any_of( begin(w1004.lines), end(w1004.lines), []( const BatchCascadeFactors::LineResult &l ){
    return fabs( l.energy_keV - 1005.27 ) < 0.05;
  } ) );

  // The fit, with both nuclides as point sources of 1 Bq.
  ShieldingSourceChi2Fcn::ShieldSourceInput input;
  input.config.geometry = GeometryType::Spherical;
  input.config.distance = 5.0 * cm;
  input.config.sources = { unit_source( nuc( "Eu152" ), ModelSourceType::Point ),
                           unit_source( nuc( "Eu154" ), ModelSourceType::Point ) };
  input.config.options = mode_options();
  input.detector = inputs.drf;
  input.supplemental_options.compute = false;
  for( const pair<const char *,double> &p : peaks )
    input.foreground_peaks.push_back( line_peak( nuc( p.first ), p.second, fwhm / 2.354820045030949 ) );

  const pair<shared_ptr<ShieldingSourceChi2Fcn>, ShieldingSourceFitCalc::FitParameters> created
                                                           = ShieldingSourceChi2Fcn::create( input );
  const vector<double> params = created.second.values();
  vector<PeakDetail> log;
  ShieldingSourceChi2Fcn::NucMixtureCache cache;
  created.first->energy_chi_contributions( params, vector<double>( params.size(), 0.0 ), cache, &log );
  const double live_time = created.first->liveTime() / PhysicalUnits::second;

  for( size_t i = 0; i < peaks.size(); ++i )
  {
    const PeakDetail &d = detail_at( log, input.foreground_peaks[i]->gammaParticleEnergy() );
    // The fit counts a nuclide's pure sums only in a sum peak.
    double tool = 0.0;
    for( const BatchCascadeFactors::WindowResult *w : { &eu152.windows[i], &eu154.windows[i] } )
      tool += w->pure_sum ? 0.0 : w->counts_per_bq_s;
    BOOST_CHECK_CLOSE( tool, d.expectedCounts / live_time, 1.0E-7 );
  }
}//BOOST_AUTO_TEST_CASE( GivenWindowsMatchMultiNuclideFit )


BOOST_AUTO_TEST_CASE( GivenWindowsParsing )
{
  set_data_dir();
  const vector<string> co60 = { "--nuclide", "Co60", "--distance", "10cm" };
  const auto with = [&co60]( const vector<string> &extra ) {
    vector<string> answer = co60;
    answer.insert( end(answer), begin(extra), end(extra) );
    return answer;
  };

  const string file = write_temp_file( "cascade_windows.csv",
                                       "# my fitted peaks\n"
                                       "energy_keV, fwhm_keV, label\n"
                                       "1173.228, 1.9, first  # a comment\n"
                                       "\n"
                                       "1332.492\t2.0\tsecond\n"
                                       "661.657,,cs\n" );
  {
    const BatchCascadeFactors::Inputs in = parse( with( { "--windows-file", file, "--window", "2505.69,2.5,sum" } ) );
    BOOST_REQUIRE_EQUAL( in.windows.size(), 4 );
    BOOST_CHECK_EQUAL( in.windows[0].energy_keV, 1173.228 );
    BOOST_CHECK_EQUAL( in.windows[0].fwhm_keV, 1.9 );
    BOOST_CHECK_EQUAL( in.windows[0].label, "first" );
    BOOST_CHECK_EQUAL( in.windows[1].label, "second" );
    BOOST_CHECK_EQUAL( in.windows[1].fwhm_keV, 2.0 );
    BOOST_CHECK_LE( in.windows[2].fwhm_keV, 0.0 );
    BOOST_CHECK_EQUAL( in.windows[2].label, "cs" );
    BOOST_CHECK_EQUAL( in.windows[3].energy_keV, 2505.69 );
    BOOST_CHECK_EQUAL( in.windows_file, file );
  }

  check_parse_error( with( { "--window", "abc" } ), "energy" );
  check_parse_error( with( { "--window", "661.657,-1" } ), "FWHM" );
  check_parse_error( with( { "--window", "661.657,1,a,b" } ), "expected" );
  check_parse_error( with( { "--window", "661.657", "661.657" } ), "Two windows" );
  check_parse_error( with( { "--window", "661.657", "--min-energy", "100" } ), "does not apply" );
  check_parse_error( with( { "--window", "661.657", "--min-sum-rate", "1E-5" } ), "does not apply" );
  check_parse_error( with( { "--windows-file", "/no/such/windows.csv" } ), "Could not open" );

  // Only a first row of column names is a header; a malformed first window is an error, as later ones are.
  check_parse_error( with( { "--windows-file", write_temp_file( "cascade_windows_bad1.csv",
                                                               ",2.0,mylabel\n1332.492,2.2,second\n" ) } ), "expected" );
  check_parse_error( with( { "--windows-file", write_temp_file( "cascade_windows_bad2.csv",
                                                               "abc,2.0,x\n1332.492,2.2\n" ) } ), "energy" );
  check_parse_error( with( { "--windows-file", write_temp_file( "cascade_windows_bad3.csv",
                                                               "1332.49O\n1173.228\n" ) } ), "energy" );
  check_parse_error( with( { "--windows-file", write_temp_file( "cascade_windows_header_only.csv",
                                                               "energy_keV fwhm_keV label\n" ) } ), "no windows" );
  {
    const BatchCascadeFactors::Inputs in = parse( with( { "--windows-file", write_temp_file( "cascade_windows_ws.txt",
                                                          "Energy FWHM\n1332.492 2.2\n" ) } ) );
    BOOST_REQUIRE_EQUAL( in.windows.size(), 1 );
    BOOST_CHECK_EQUAL( in.windows[0].energy_keV, 1332.492 );
  }

  // Spreadsheets start a "CSV UTF-8" file with a byte-order mark.
  for( const string first_row : { "energy,fwhm\n", "" } )
  {
    const string bom_file = write_temp_file( "cascade_windows_bom.csv", "\xEF\xBB\xBF" + first_row + "1332.492,2.2\n" );
    const BatchCascadeFactors::Inputs in = parse( with( { "--windows-file", bom_file } ) );
    BOOST_REQUIRE_EQUAL( in.windows.size(), 1 );
    BOOST_CHECK_EQUAL( in.windows[0].energy_keV, 1332.492 );
    SpecUtils::remove_file( bom_file );
  }

  // A DRF without FWHM needs none from the command line when every window gives its own.
  const string no_fwhm = modified_drf( "no_fwhm_drf2", { {"<ResolutionForm>SqrtPolynomial</ResolutionForm>",
                                                          "<ResolutionForm>Undefined</ResolutionForm>"},
                                                         {"<ResolutionCoefficients>1.99 2.34</ResolutionCoefficients>",
                                                          "<ResolutionCoefficients></ResolutionCoefficients>"} } );
  vector<string> no_fwhm_args = { "--batch-cascade-factors", "--drf-file", no_fwhm };
  no_fwhm_args.insert( end(no_fwhm_args), begin(co60), end(co60) );
  {
    vector<string> ok_args = no_fwhm_args;
    ok_args.insert( end(ok_args), { "--window", "1173.228,1.9", "1332.492,2.0" } );
    const BatchCascadeFactors::Inputs in = BatchCascadeFactors::parse_arguments( ok_args );
    BOOST_CHECK_EQUAL( in.fwhm_source, "none" );
    const BatchCascadeFactors::Results res = BatchCascadeFactors::compute( in );
    BOOST_CHECK_EQUAL( nuclide_result( res, "Co60" ).windows.size(), 2 );

    vector<string> bad_args = no_fwhm_args;
    bad_args.insert( end(bad_args), { "--window", "1173.228,1.9", "1332.492" } );
    bool threw = false;
    try
    {
      BatchCascadeFactors::parse_arguments( bad_args );
    }catch( std::exception &e )
    {
      threw = true;
      BOOST_CHECK( SpecUtils::icontains( e.what(), "FWHM" ) );
    }
    BOOST_CHECK( threw );
  }

  // The output carries the windows given, their labels and energies; the sum thresholds are null.
  {
    std::ostringstream out, err;
    BOOST_CHECK_EQUAL( BatchCascadeFactors::run( args( with( { "--windows-file", file } ) ), out, err ), 0 );
    const nlohmann::json root = nlohmann::json::parse( out.str() );
    BOOST_REQUIRE( root["inputs"]["windows"].is_array() && (root["inputs"]["windows"].size() == 3) );
    BOOST_CHECK( root["inputs"]["windows"][2]["fwhm_keV"].is_null() );
    BOOST_CHECK( root["inputs"]["thresholds"]["sum_rate_threshold_by_nuclide"].is_null() );
    const nlohmann::json &w = root["nuclides"][0]["windows"];
    BOOST_REQUIRE( w.is_array() && (w.size() == 3) );
    BOOST_CHECK_EQUAL( w[0]["label"].get<string>(), "first" );
    BOOST_CHECK_EQUAL( w[2]["label"].get<string>(), "cs" );
    BOOST_CHECK( w[2]["pure_sum"].get<bool>() );   //Co-60 has no 662 keV line
    BOOST_CHECK_CLOSE( w[1]["requested_energy_keV"].get<double>(), 1332.492, 1.0E-9 );

    vector<string> csv_args = with( { "--windows-file", file, "--output-format", "csv" } );
    std::ostringstream csv_out, csv_err;
    BOOST_CHECK_EQUAL( BatchCascadeFactors::run( args( csv_args ), csv_out, csv_err ), 0 );
    BOOST_CHECK( csv_out.str().find( "\nCo60,point,first,1173.228,1173.228" ) != string::npos );
  }

  SpecUtils::remove_file( file );
  SpecUtils::remove_file( no_fwhm );
}//BOOST_AUTO_TEST_CASE( GivenWindowsParsing )
