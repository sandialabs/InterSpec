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

/** The mass fractions of self-attenuating (intrinsic) sources are fractions of the nuclides element, not of the whole
 material: 0.2 for U235 in UO2 means the uranium is 20% U235.  These tests check the fit model, the
 Activity/Shielding Fit GUI, the Simple Activity Calculator, and saved states (including those of versions that
 used the number as a fraction of the whole material) all agree on that.
 */

#include "InterSpec_config.h"

#include <map>
#include <cmath>
#include <deque>
#include <tuple>
#include <memory>
#include <string>
#include <vector>
#include <fstream>
#include <iostream>

#include <Wt/WPushButton.h>
#include <Wt/WApplication.h>
#include <Wt/WContainerWidget.h>
#include <Wt/Test/WTestEnvironment.h>

#ifdef _WIN32
#include "winsock2.h"
#include "Windows.h"
#endif

#define BOOST_TEST_MODULE SelfAttenMassFraction_suite
#include <boost/test/included/unit_test.hpp>

#include "rapidxml/rapidxml.hpp"
#include "rapidxml/rapidxml_print.hpp"

#include "SandiaDecay/SandiaDecay.h"

#include "SpecUtils/SpecFile.h"
#include "SpecUtils/Filesystem.h"
#include "SpecUtils/StringAlgo.h"
#include "SpecUtils/RapidXmlUtils.hpp"

#include "InterSpec/PeakDef.h"
#include "InterSpec/PeakModel.h"
#include "InterSpec/InterSpec.h"
#include "InterSpec/MaterialDB.h"
#include "InterSpec/InterSpecApp.h"
#include "InterSpec/SimpleDialog.h"
#include "InterSpec/UserLibrary.h"
#include "InterSpec/PhysicalUnits.h"
#include "InterSpec/ShieldingSelect.h"
#include "InterSpec/SpecMeasManager.h"
#include "InterSpec/UserPreferences.h"
#include "InterSpec/SimpleActivityCalc.h"
#include "InterSpec/DecayDataBaseServer.h"
#include "InterSpec/DetectorPeakResponse.h"
#include "InterSpec/GammaInteractionCalc.h"
#include "InterSpec/ShieldingSourceFitCalc.h"
#include "InterSpec/ShieldingSourceDisplay.h"

using namespace std;

using GammaInteractionCalc::GeometryType;
using ShieldingSourceFitCalc::ShieldingInfo;
using GammaInteractionCalc::ShieldingSourceChi2Fcn;

namespace
{
string g_test_file_dir;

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
    if( SpecUtils::istarts_with( arg, "--testfiledir=" ) )
      g_test_file_dir = arg.substr( 14 );
  }

  BOOST_REQUIRE_MESSAGE( SpecUtils::is_file( SpecUtils::append_path(datadir, "sandia.decay.xml") ),
                         "sandia.decay.xml not in '" << datadir << "'" );
  BOOST_REQUIRE_NO_THROW( InterSpec::setStaticDataDirectory( datadir ) );
  BOOST_REQUIRE( DecayDataBaseServer::database() );
  BOOST_REQUIRE_NO_THROW( MaterialDB::initialize() );
}//void set_data_dir()


shared_ptr<const Material> material( const string &name )
{
  const shared_ptr<const Material> mat
                = MaterialDB::materialFromNameOrFormula( name, DecayDataBaseServer::database() );
  BOOST_REQUIRE_MESSAGE( mat, "No material '" << name << "'" );
  return mat;
}


const SandiaDecay::Nuclide *nuclide( const string &name )
{
  const SandiaDecay::Nuclide * const nuc = DecayDataBaseServer::database()->nuclide( name );
  BOOST_REQUIRE_MESSAGE( nuc, "No nuclide '" << name << "'" );
  return nuc;
}


const SandiaDecay::Element *element_of( const SandiaDecay::Nuclide * const nuc )
{
  return DecayDataBaseServer::database()->element( nuc->atomicNumber );
}


/** The activity of `nuc` in a sphere, when it is `frac` of its element, straight from the definition. */
double sphere_activity( const SandiaDecay::Nuclide * const nuc, const double frac,
                        const Material &mat, const double radius )
{
  const double volume = (4.0/3.0) * PhysicalUnits::pi * radius * radius * radius;
  const double element_mass = mat.massFractionOfElementInMaterial( element_of(nuc) ) * mat.density * volume;
  return frac * (element_mass / PhysicalUnits::gram) * nuc->activityPerGram();
}


shared_ptr<PeakDef> make_peak( const SandiaDecay::Nuclide * const nuc, const double energy )
{
  auto peak = make_shared<PeakDef>( energy, 1.0, 1.0E4 );
  peak->setPeakAreaUncert( 100.0 );

  size_t transition_index = 0;
  const SandiaDecay::Transition *transition = nullptr;
  PeakDef::SourceGammaType gamma_type = PeakDef::SourceGammaType::NormalGamma;
  PeakDef::findNearestPhotopeak( nuc, energy, 0.5, false, -1.0, transition, transition_index, gamma_type );
  BOOST_REQUIRE_MESSAGE( transition, "No gamma of " << nuc->symbol << " near " << energy << " keV" );

  peak->setNuclearTransition( nuc, transition, static_cast<int>(transition_index), gamma_type );
  peak->useForShieldingSourceFit( true );
  return peak;
}//make_peak(...)


struct Component{ const SandiaDecay::Nuclide *nuc; double frac; bool fit; double energy; };

const double ns_radius = 1.0*PhysicalUnits::cm;

/** A bare sphere of `mat`, 1 m from the detector, whose sources are the given components. */
ShieldingSourceChi2Fcn::ShieldSourceInput sphere_input( const shared_ptr<const Material> &mat,
                                                        const vector<Component> &components )
{
  ShieldingInfo shell;
  shell.m_geometry = GeometryType::Spherical;
  shell.m_isGenericMaterial = false;
  shell.m_forFitting = true;
  shell.m_material = mat;
  shell.m_dimensions[0] = ns_radius;
  shell.m_dimensions[1] = shell.m_dimensions[2] = 0.0;
  shell.m_fitDimensions[0] = shell.m_fitDimensions[1] = shell.m_fitDimensions[2] = false;

  ShieldingSourceChi2Fcn::ShieldSourceInput input;
  for( const Component &comp : components )
  {
    shell.m_nuclideFractions_[element_of(comp.nuc)].emplace_back( comp.nuc, comp.frac, comp.fit );

    ShieldingSourceFitCalc::SourceFitDef src;
    src.nuclide = comp.nuc;
    src.activity = 1.0*PhysicalUnits::microCi;
    src.fitActivity = false;
    src.age = 20.0*PhysicalUnits::year;
    src.fitAge = false;
    src.ageDefiningNuc = nullptr;
    src.sourceType = ShieldingSourceFitCalc::ModelSourceType::Intrinsic;
    input.config.sources.push_back( src );
    input.foreground_peaks.push_back( make_peak( comp.nuc, comp.energy ) );
  }

  auto detector = make_shared<DetectorPeakResponse>();
  detector->fromExpOfLogPowerSeries( {0.0f, 0.0f}, {}, 100*PhysicalUnits::cm, 5*PhysicalUnits::cm,
                                     PhysicalUnits::keV, 0, 3000*PhysicalUnits::keV,
                                     DetectorPeakResponse::EffGeometryType::FarFieldAbsolute );

  auto foreground = make_shared<SpecUtils::Measurement>();
  foreground->set_gamma_counts( make_shared<vector<float>>( 16, 1.0f ), 600.0f, 600.0f );

  input.config.distance = 100.0*PhysicalUnits::cm;
  input.config.geometry = GeometryType::Spherical;
  input.config.shieldings = { shell };
  input.config.options.attenuate_for_air = false;
  input.detector = detector;
  input.foreground = foreground;
  return input;
}//sphere_input(...)


/** The counts the model predicts in each peak, and optionally the activity it uses for each source. */
vector<double> model_counts( const ShieldingSourceChi2Fcn::ShieldSourceInput &input,
                             vector<double> *activities = nullptr )
{
  const pair<shared_ptr<ShieldingSourceChi2Fcn>,ShieldingSourceFitCalc::FitParameters> fcn_pars
                                                                  = ShieldingSourceChi2Fcn::create( input );
  const vector<double> params = fcn_pars.second.values();
  const vector<double> no_errors( params.size(), 0.0 );

  if( activities )
  {
    activities->clear();
    for( const ShieldingSourceFitCalc::SourceFitDef &src : input.config.sources )
    {
      activities->push_back( fcn_pars.first->totalActivity( src.nuclide, params ) );
      // This re-computes the activity on its own, and throws if it does not match
      BOOST_CHECK_NO_THROW( fcn_pars.first->totalActivityUncertainty( src.nuclide, params, no_errors ) );
    }
  }//if( activities )

  vector<double> answer;
  ShieldingSourceChi2Fcn::NucMixtureCache cache;
  for( const GammaInteractionCalc::PeakResultPlotInfo &p
         : fcn_pars.first->energy_chi_contributions( params, {}, cache ) )
    answer.push_back( p.expectedCounts );
  return answer;
}//model_counts(...)


/** The <Shielding> element InterSpec 1.0.14 wrote for a 1 cm sphere; `nuclides` is {name, MassFrac, Fit}. */
string old_shielding_xml( const string &material_name, const vector<tuple<string,double,bool>> &nuclides )
{
  string xml = "<Shielding version=\"0.3\"><ForFitting>1</ForFitting><Geometry>Spherical</Geometry><Material><Name>"
    + material_name + "</Name><Thickness Fit=\"0\" Remark=\"SphericalThickness\">1 cm</Thickness>"
    "<SphericalThickness Fit=\"0\">1 cm</SphericalThickness>";
  for( const tuple<string,double,bool> &n : nuclides )
    xml += "<Nuclide><Name>" + get<0>(n) + "</Name><MassFrac>" + SpecUtils::printCompact(get<1>(n),12)
           + "</MassFrac><Fit>" + (get<2>(n) ? "1" : "0") + "</Fit></Nuclide>";
  return xml + "</Material></Shielding>";
}


ShieldingInfo from_xml( string xml )
{
  rapidxml::xml_document<char> doc;
  doc.parse<rapidxml::parse_trim_whitespace>( &(xml[0]) );
  ShieldingInfo info;
  BOOST_REQUIRE_NO_THROW( info.deSerialize( doc.first_node() ) );
  return info;
}


/** Fraction of its element; a null nuclide is the "other" (non-source) part of `el`. */
double fraction_of( const ShieldingInfo &info, const SandiaDecay::Element * const el,
                    const SandiaDecay::Nuclide * const nuc )
{
  const auto pos = info.m_nuclideFractions_.find( el );
  BOOST_REQUIRE( pos != end(info.m_nuclideFractions_) );
  for( const tuple<const SandiaDecay::Nuclide *,double,bool> &n : pos->second )
    if( get<0>(n) == nuc )
      return get<1>(n);
  BOOST_REQUIRE_MESSAGE( false, "No fraction for " << (nuc ? nuc->symbol : string("other")) );
  return -1.0;
}


class InterSpecTestFixture
{
public:
  unique_ptr<Wt::Test::WTestEnvironment> m_env;
  InterSpecApp *m_app = nullptr;
  unique_ptr<Wt::WApplication::UpdateLock> m_update_lock;
  InterSpec *m_interspec = nullptr;

  InterSpecTestFixture()
  {
    set_data_dir();
    const string app_root = SpecUtils::append_path( InterSpec::staticDataDirectory(), ".." );
    m_env.reset( new Wt::Test::WTestEnvironment( "", "", Wt::EntryPointType::Application ) );
    m_env->setAppRoot( SpecUtils::lexically_normalize_path( app_root ) );
    m_app = new InterSpecApp( *m_env );
    m_update_lock.reset( new Wt::WApplication::UpdateLock( m_app ) );
    m_interspec = m_app->viewer();
    BOOST_REQUIRE( m_interspec );
    UserPreferences::setPreferenceValue<bool>( "AutoSaveSpectraToDb", false, m_interspec );

    // Uranium peaks, and a model of a uranium metal sphere
    const string path = SpecUtils::append_path( g_test_file_dir, "../analysis_tests/u238_u235_1kg.n42" );
    BOOST_REQUIRE_MESSAGE( SpecUtils::is_file(path), "No file '" << path << "'" );
    m_interspec->userOpenFileFromFilesystem( path, path );
    BOOST_REQUIRE( m_interspec->measurment( SpecUtils::SpectrumType::Foreground ) );
  }

  ~InterSpecTestFixture()
  {
    m_update_lock.reset();
    m_env.reset();
  }
};//class InterSpecTestFixture


template<class T> void find_widgets( Wt::WWidget * const parent, vector<T *> &found )
{
  if( T * const w = dynamic_cast<T *>( parent ) )
    found.push_back( w );
  for( Wt::WWidget * const child : parent->children() )
    find_widgets( child, found );
}


/** The row of `nuc` in the list of nuclides a shielding can be a self-attenuating source of. */
SourceCheckbox *source_checkbox( ShieldingSelect * const select, const SandiaDecay::Nuclide * const nuc )
{
  vector<SourceCheckbox *> cbs;
  find_widgets( select, cbs );
  for( SourceCheckbox * const cb : cbs )
    if( cb->isotope() == nuc )
      return cb;
  BOOST_REQUIRE_MESSAGE( false, "The shielding can not be a source of " << nuc->symbol );
  return nullptr;
}


/** The row of the non-source rest of the element that `cb` is a nuclide of. */
SourceCheckbox *other_checkbox( SourceCheckbox * const cb )
{
  vector<SourceCheckbox *> cbs;
  find_widgets( cb->parent(), cbs );
  for( SourceCheckbox * const c : cbs )
    if( !c->isotope() )
      return c;
  BOOST_REQUIRE_MESSAGE( false, "No 'other' row for the element of " << cb->isotope()->symbol );
  return nullptr;
}


void tick_source( SourceCheckbox * const cb )
{
  cb->setUseAsSource( true );
  cb->checked().emit();
}


void type_fraction( SourceCheckbox * const cb, const double frac )
{
  cb->setMassFraction( frac, 0.0 );
  cb->massFractionChanged().emit( static_cast<float>(frac) );
}


/** The row of `nuc` in the table of sources. */
ShieldingSourceFitCalc::SourceFitDef displayed_source( ShieldingSourceDisplay * const gui,
                                                       const SandiaDecay::Nuclide * const nuc )
{
  const ShieldingSourceDisplay::ShieldingSourceDisplayState state = gui->serialize();
  for( const ShieldingSourceFitCalc::SourceFitDef &src : state.config->sources )
    if( src.nuclide == nuc )
      return src;
  BOOST_REQUIRE_MESSAGE( false, nuc->symbol << " is not in the table of sources" );
  return ShieldingSourceFitCalc::SourceFitDef();
}


double displayed_activity( ShieldingSourceDisplay * const gui, const SandiaDecay::Nuclide * const nuc )
{
  return displayed_source( gui, nuc ).activity;
}


void load_model( ShieldingSourceDisplay * const gui, string xml )
{
  rapidxml::xml_document<char> doc;
  doc.parse<rapidxml::parse_trim_whitespace>( &(xml[0]) );
  BOOST_REQUIRE_NO_THROW( gui->deSerialize( doc.first_node(), Wt::WFlags<ShieldingSourceDisplay::DeserializeOptions>{} ) );
}


/** The XML of the model in the GUI, but with the shielding replaced by `shielding_xml`, and the {activity, uncertainty}
 of the sources in it replaced by the ones given. */
string model_xml( ShieldingSourceDisplay * const gui, const string &shielding_xml,
                  const map<const SandiaDecay::Nuclide *,pair<double,double>> &activities )
{
  ShieldingSourceDisplay::ShieldingSourceDisplayState state = gui->serialize();
  auto config = make_shared<GammaInteractionCalc::ShieldSourceConfig>( *state.config );
  for( ShieldingSourceFitCalc::SourceFitDef &src : config->sources )
  {
    const auto pos = activities.find( src.nuclide );
    if( pos == end(activities) )
      continue;
    src.activity = pos->second.first;
    src.activityUncertainty = pos->second.second;
    src.sourceType = ShieldingSourceFitCalc::ModelSourceType::Intrinsic;
  }
  state.config = config;

  rapidxml::xml_document<char> doc;
  state.serialize( &doc );
  string xml;
  rapidxml::print( std::back_inserter(xml), doc, rapidxml::print_no_indenting );

  const string open_tag = "<Shieldings>", close_tag = "</Shieldings>";
  const size_t start = xml.find( open_tag ), stop = xml.find( close_tag );
  BOOST_REQUIRE( (start != string::npos) && (stop != string::npos) );
  return xml.substr( 0, start + open_tag.size() ) + shielding_xml + xml.substr( stop );
}


/** Lets a test see what the calculator would compute from its current inputs. */
struct TestSimpleActivityCalc : public SimpleActivityCalc
{
  using SimpleActivityCalc::SimpleActivityCalc;
  using SimpleActivityCalc::createCalcInput;
};
}//namespace


BOOST_AUTO_TEST_CASE( ModelUsesFractionOfElement )
{
  set_data_dir();

  const SandiaDecay::Nuclide * const u235 = nuclide( "U235" );
  const SandiaDecay::Nuclide * const u238 = nuclide( "U238" );
  const SandiaDecay::Nuclide * const pu239 = nuclide( "Pu239" );

  struct Case{ string material; vector<Component> components; };
  const vector<Case> cases = {
    { "U (uranium)", { {u235, 0.2, false, 185.7}, {u238, 0.8, false, 1001.0} } },
    { "UO2",         { {u235, 0.2, false, 185.7}, {u238, 0.8, false, 1001.0} } },
    { "UF6",         { {u235, 0.2, false, 185.7}, {u238, 0.8, false, 1001.0} } },
    { "UF6",         { {u235, 0.2, true,  185.7}, {u238, 0.8, true,  1001.0} } },  //as fit parameters
    { "PuO2 - 4.5% Pu240 Plutonium dioxide", { {pu239, 0.9, false, 413.7} } }      //lists nuclides, not Pu
  };

  for( const Case &c : cases )
  {
    BOOST_TEST_CONTEXT( c.material << (c.components[0].fit ? ", fitting the fractions" : "") )
    {
      const shared_ptr<const Material> mat = material( c.material );
      ShieldingSourceChi2Fcn::ShieldSourceInput input = sphere_input( mat, c.components );

      vector<double> activities;
      const vector<double> counts = model_counts( input, &activities );
      BOOST_REQUIRE_EQUAL( activities.size(), c.components.size() );
      BOOST_REQUIRE_EQUAL( counts.size(), c.components.size() );

      for( size_t i = 0; i < c.components.size(); ++i )
        BOOST_CHECK_CLOSE( activities[i], sphere_activity( c.components[i].nuc, c.components[i].frac, *mat, ns_radius ), 1.0E-4 );

      // The same activity, given as a trace source of the same sphere, must give the same peaks; the
      //  source strength per volume of the two kinds of source is computed separately.
      ShieldingInfo &shell = input.config.shieldings[0];
      shell.m_nuclideFractions_.clear();
      for( size_t i = 0; i < c.components.size(); ++i )
      {
        ShieldingSourceFitCalc::TraceSourceInfo trace;
        trace.m_type = GammaInteractionCalc::TraceActivityType::TotalActivity;
        trace.m_fitActivity = false;
        trace.m_nuclide = c.components[i].nuc;
        trace.m_activity = sphere_activity( c.components[i].nuc, c.components[i].frac, *mat, ns_radius );
        trace.m_relaxationDistance = 0.0f;
        shell.m_traceSources.push_back( trace );
        input.config.sources[i].activity = trace.m_activity;
        input.config.sources[i].sourceType = ShieldingSourceFitCalc::ModelSourceType::Trace;
      }

      const vector<double> trace_counts = model_counts( input );
      BOOST_REQUIRE_EQUAL( trace_counts.size(), counts.size() );
      for( size_t i = 0; i < counts.size(); ++i )
        BOOST_CHECK_CLOSE( counts[i], trace_counts[i], 0.01 );
    }//BOOST_TEST_CONTEXT
  }//for( const Case &c : cases )
}//BOOST_AUTO_TEST_CASE( ModelUsesFractionOfElement )


/** States from before the fraction was of the element: the calculation used the saved number as a fraction of the
 whole material, so converting must leave the activity as it was. */
BOOST_AUTO_TEST_CASE( OldStatesAreConverted )
{
  set_data_dir();

  const SandiaDecay::Nuclide * const u235 = nuclide( "U235" );
  const SandiaDecay::Nuclide * const u238 = nuclide( "U238" );
  const SandiaDecay::Element * const u = element_of( u235 );
  const double u_in_uo2 = material("UO2")->massFractionOfElementInMaterial( u );
  BOOST_REQUIRE_CLOSE( u_in_uo2, 0.88197, 0.1 );

  // A metal is the same either way.
  ShieldingInfo info = from_xml( old_shielding_xml( "U (uranium)", { {"U235",0.2,true}, {"U238",0.8,true} } ) );
  BOOST_CHECK_CLOSE( fraction_of(info,u,u235), 0.2, 1.0E-5 );
  BOOST_CHECK_CLOSE( fraction_of(info,u,u238), 0.8, 1.0E-5 );

  // In the oxide, 0.2 of the material was 0.2268 of the uranium, and the non-source part is what is left.
  info = from_xml( old_shielding_xml( "UO2", { {"U235",0.2,true}, {"U",0.8,true} } ) );
  BOOST_CHECK_CLOSE( fraction_of(info,u,u235), 0.2/u_in_uo2, 1.0E-4 );
  BOOST_CHECK_CLOSE( fraction_of(info,u,nullptr), 1.0 - 0.2/u_in_uo2, 1.0E-4 );
  BOOST_CHECK( get<2>( info.m_nuclideFractions_[u].front() ) );

  // The activity is what the old version computed: 0.2 of the mass of the whole sphere.
  const shared_ptr<const Material> uo2 = material( "UO2" );
  const double volume = (4.0/3.0) * PhysicalUnits::pi * ns_radius * ns_radius * ns_radius;
  BOOST_CHECK_CLOSE( sphere_activity( u235, fraction_of(info,u,u235), *uo2, ns_radius ),
                     0.2 * (uo2->density*volume/PhysicalUnits::gram) * u235->activityPerGram(), 1.0E-4 );

  // Someone who entered enrichments, as the label asked for, ended up with more U235 and U238 than there is uranium;
  //  there can only be 100%, which gives back the enrichment they entered.
  info = from_xml( old_shielding_xml( "UO2", { {"U235",0.9,false}, {"U238",0.1,false} } ) );
  BOOST_CHECK_CLOSE( fraction_of(info,u,u235), 0.9, 1.0E-4 );
  BOOST_CHECK_CLOSE( fraction_of(info,u,u238), 0.1, 1.0E-4 );

  info = from_xml( old_shielding_xml( "UO2", { {"U235",0.95,true}, {"U",0.05,true} } ) );
  BOOST_CHECK_CLOSE( fraction_of(info,u,u235), 1.0, 1.0E-4 );
  BOOST_CHECK_SMALL( fraction_of(info,u,nullptr), 1.0E-6 );
}//BOOST_AUTO_TEST_CASE( OldStatesAreConverted )


BOOST_AUTO_TEST_CASE( StateRoundTrip )
{
  set_data_dir();

  const SandiaDecay::Nuclide * const u235 = nuclide( "U235" );
  const SandiaDecay::Nuclide * const pu239 = nuclide( "Pu239" );

  struct Case{ string material; const SandiaDecay::Nuclide *nuc; double frac; };
  const vector<Case> cases = { {"UO2", u235, 0.9}, {"UF6", u235, 0.2}, {"U (uranium)", u235, 0.2},
                               {"PuO2 - 4.5% Pu240 Plutonium dioxide", pu239, 0.94} };
  for( const Case &c : cases )
  {
    BOOST_TEST_CONTEXT( c.material )
    {
      const shared_ptr<const Material> mat = material( c.material );
      const SandiaDecay::Element * const el = element_of( c.nuc );
      ShieldingInfo info = sphere_input( mat, { {c.nuc, c.frac, true, (c.nuc == u235) ? 185.7 : 413.7} } ).config.shieldings[0];
      info.m_nuclideFractions_[el].emplace_back( nullptr, 1.0 - c.frac, true );  //the non-source part of the element

      rapidxml::xml_document<char> doc;
      const rapidxml::xml_node<char> *node = nullptr;
      BOOST_REQUIRE_NO_THROW( node = info.serialize( &doc ) );

      ShieldingInfo loaded;
      BOOST_REQUIRE_NO_THROW( loaded.deSerialize( node ) );
      BOOST_CHECK_NO_THROW( ShieldingInfo::equalEnough( info, loaded ) );
      BOOST_CHECK_CLOSE( fraction_of(loaded,el,c.nuc), c.frac, 1.0E-4 );

      // Versions that only know <MassFrac>, and use it as a fraction of the material, must still get the right activity.
      const rapidxml::xml_node<char> * const nuc_node = node->first_node("Material")->first_node("Nuclide");
      BOOST_REQUIRE( nuc_node && nuc_node->first_node("MassFrac") );
      const double old_frac = stod( SpecUtils::xml_value_str( nuc_node->first_node("MassFrac") ) );
      BOOST_CHECK_CLOSE( old_frac, c.frac * mat->massFractionOfElementInMaterial(el), 1.0E-4 );
    }//BOOST_TEST_CONTEXT
  }//for( const Case &c : cases )
}//BOOST_AUTO_TEST_CASE( StateRoundTrip )


/** Ticks U235 as a source of a UO2 shielding, then types an enrichment, as a user would. */
BOOST_AUTO_TEST_CASE( GuiUsesFractionOfElement )
{
  InterSpecTestFixture fixture;
  const SandiaDecay::Nuclide * const u235 = nuclide( "U235" );

  ShieldingSourceDisplay * const gui = fixture.m_interspec->shieldingSourceFit();
  BOOST_REQUIRE( gui );

  vector<ShieldingSelect *> selects;
  find_widgets( gui, selects );
  BOOST_REQUIRE_EQUAL( selects.size(), 1 );

  // The entered age must stay when the nuclide becomes a source in the shielding
  SourceFitModel * const sources = gui->sourceFitModel();
  BOOST_REQUIRE( sources->setData( sources->index( u235, SourceFitModel::kAge ), string("30 y") ) );

  for( const string name : { "UO2", "UF6" } )
  {
    BOOST_TEST_CONTEXT( name )
    {
      BOOST_REQUIRE_NO_THROW( selects[0]->setMaterialNameAndThickness( name, "1 cm" ) );
      const shared_ptr<const Material> mat = selects[0]->material();
      BOOST_REQUIRE( mat );

      SourceCheckbox * const cb = source_checkbox( selects[0], u235 );
      SourceCheckbox * const other_cb = other_checkbox( cb );

      tick_source( cb );
      BOOST_CHECK_CLOSE( displayed_source( gui, u235 ).age, 30.0*PhysicalUnits::year, 1.0E-3 );
      BOOST_CHECK_CLOSE( cb->massFraction(), 0.0072, 1.5 );  //natural uranium
      BOOST_CHECK_CLOSE( cb->massFraction() + other_cb->massFraction(), 1.0, 1.0E-3 );
      BOOST_CHECK_CLOSE( displayed_activity( gui, u235 ), sphere_activity( u235, cb->massFraction(), *mat, ns_radius ), 0.01 );

      type_fraction( cb, 0.9 );
      BOOST_CHECK_CLOSE( other_cb->massFraction(), 0.1, 1.0E-3 );
      BOOST_CHECK_CLOSE( displayed_activity( gui, u235 ), sphere_activity( u235, 0.9, *mat, ns_radius ), 0.01 );
    }//BOOST_TEST_CONTEXT
  }//for( loop over materials )
}//BOOST_AUTO_TEST_CASE( GuiUsesFractionOfElement )


/** The uranium and the plutonium of MOX each have their own 100%, so ticking sources of one must not take from the other. */
BOOST_AUTO_TEST_CASE( GuiElementsDoNotShareFractions )
{
  InterSpecTestFixture fixture;
  const SandiaDecay::Nuclide * const u235 = nuclide( "U235" );
  const SandiaDecay::Nuclide * const u238 = nuclide( "U238" );
  const SandiaDecay::Nuclide * const pu239 = nuclide( "Pu239" );
  const SandiaDecay::Nuclide * const pu241 = nuclide( "Pu241" );

  // The file already has uranium peaks
  fixture.m_interspec->peakModel()->addPeaks( vector<PeakDef>{ *make_peak( pu239, 413.7 ), *make_peak( pu241, 148.6 ) } );

  ShieldingSourceDisplay * const gui = fixture.m_interspec->shieldingSourceFit();
  BOOST_REQUIRE( gui );

  vector<ShieldingSelect *> selects;
  find_widgets( gui, selects );
  BOOST_REQUIRE_EQUAL( selects.size(), 1 );

  const shared_ptr<const Material> mox = material( "MOX" );
  const auto fraction_in_mox = [&mox]( const SandiaDecay::Nuclide * const nuc ) -> double {
    double in_mat = 0.0;
    for( const Material::NuclideFractionPair &n : mox->nuclides )
      in_mat += (n.first == nuc) ? n.second : 0.0f;
    return in_mat / mox->massFractionOfElementInMaterial( element_of(nuc) );
  };
  BOOST_REQUIRE_CLOSE( fraction_in_mox( u238 ), 0.998, 0.1 );
  BOOST_REQUIRE_CLOSE( fraction_in_mox( pu239 ), 0.874, 0.1 );

  const vector<vector<const SandiaDecay::Nuclide *>> orders = {
    { u238, pu239 }, { pu239, u238 }, { u238, u235, pu239, pu241 }, { pu241, pu239, u235, u238 }
  };

  for( const vector<const SandiaDecay::Nuclide *> &order : orders )
  {
    string order_str;
    for( const SandiaDecay::Nuclide * const nuc : order )
      order_str += " " + nuc->symbol;

    BOOST_TEST_CONTEXT( "Ticking" << order_str )
    {
      // Going through another material clears what was ticked before
      BOOST_REQUIRE_NO_THROW( selects[0]->setMaterialNameAndThickness( "Fe (iron)", "1 cm" ) );
      BOOST_REQUIRE_NO_THROW( selects[0]->setMaterialNameAndThickness( "MOX", "1 cm" ) );

      for( const SandiaDecay::Nuclide * const nuc : order )
        tick_source( source_checkbox( selects[0], nuc ) );

      map<short,double> used_of_element;
      for( const SandiaDecay::Nuclide * const nuc : order )
      {
        BOOST_TEST_CONTEXT( nuc->symbol )
        {
          const double expected = fraction_in_mox( nuc );
          used_of_element[nuc->atomicNumber] += expected;
          BOOST_CHECK_CLOSE( source_checkbox( selects[0], nuc )->massFraction(), expected, 0.01 );
          BOOST_CHECK_CLOSE( displayed_activity( gui, nuc ), sphere_activity( nuc, expected, *mox, ns_radius ), 0.01 );
        }
      }

      for( const SandiaDecay::Nuclide * const nuc : { u238, pu239 } )
      {
        const double other = other_checkbox( source_checkbox( selects[0], nuc ) )->massFraction();
        BOOST_CHECK_SMALL( other - (1.0 - used_of_element[nuc->atomicNumber]), 1.0E-5 );
      }
    }//BOOST_TEST_CONTEXT
  }//for( loop over orders to tick the sources in )
}//BOOST_AUTO_TEST_CASE( GuiElementsDoNotShareFractions )


/** Opening an old model must leave its activities alone, unless its fractions have to be scaled down; then the activities
 in the table must follow. */
BOOST_AUTO_TEST_CASE( GuiActivityOfOldModels )
{
  InterSpecTestFixture fixture;
  const SandiaDecay::Nuclide * const u235 = nuclide( "U235" );
  const SandiaDecay::Nuclide * const u238 = nuclide( "U238" );

  ShieldingSourceDisplay * const gui = fixture.m_interspec->shieldingSourceFit();
  BOOST_REQUIRE( gui );

  const shared_ptr<const Material> uo2 = material( "UO2" );
  const double u_in_uo2 = uo2->massFractionOfElementInMaterial( element_of( u235 ) );

  // What an old version calculated: the number is a fraction of the whole material.
  const auto old_activity = [&]( const SandiaDecay::Nuclide * const nuc, const double frac ) -> double {
    return sphere_activity( nuc, frac/u_in_uo2, *uo2, ns_radius );
  };

  // Enrichments, as the label asked for, which made 113% of the uranium there is.
  const double u235_act = old_activity( u235, 0.9 ), u238_act = old_activity( u238, 0.1 );
  load_model( gui, model_xml( gui, old_shielding_xml( "UO2", { {"U235",0.9,false}, {"U238",0.1,false} } ),
                              { {u235, {u235_act, 0.1*u235_act}}, {u238, {u238_act, 0.1*u238_act}} } ) );

  // The second time around is the model as this version saves it, which does not need converting anymore.
  for( const string when : { "opened", "saved and opened again" } )
  {
    BOOST_TEST_CONTEXT( when )
    {
      vector<ShieldingSelect *> selects;
      find_widgets( gui, selects );
      BOOST_REQUIRE_EQUAL( selects.size(), 1 );
      BOOST_CHECK_CLOSE( source_checkbox( selects[0], u235 )->massFraction(), 0.9, 1.0E-3 );
      BOOST_CHECK_CLOSE( source_checkbox( selects[0], u238 )->massFraction(), 0.1, 1.0E-3 );

      const map<const SandiaDecay::Nuclide *,double> expected = {
        { u235, sphere_activity( u235, 0.9, *uo2, ns_radius ) }, { u238, sphere_activity( u238, 0.1, *uo2, ns_radius ) }
      };
      for( const pair<const SandiaDecay::Nuclide * const,double> &nuc_act : expected )
      {
        BOOST_TEST_CONTEXT( nuc_act.first->symbol )
        {
          const ShieldingSourceFitCalc::SourceFitDef src = displayed_source( gui, nuc_act.first );
          BOOST_CHECK_CLOSE( src.activity, nuc_act.second, 0.01 );
          BOOST_REQUIRE( src.activityUncertainty.has_value() );
          BOOST_CHECK_CLOSE( *src.activityUncertainty, 0.1*nuc_act.second, 0.01 );
        }
      }//for( loop over nuclides )
    }//BOOST_TEST_CONTEXT

    rapidxml::xml_document<char> doc;
    gui->serialize( &doc );
    string xml;
    rapidxml::print( std::back_inserter(xml), doc, rapidxml::print_no_indenting );
    load_model( gui, xml );
  }//for( the old model, then the one saved from it )

  // Fractions that fit in the uranium.  After fitting a thickness, only two decimals of it are saved, so the saved
  //  activity is more exact than what the saved thickness gives; it, and its uncertainty, must stay as they are.
  const double fit_act = 1.01*old_activity( u235, 0.2 );
  load_model( gui, model_xml( gui, old_shielding_xml( "UO2", { {"U235",0.2,false} } ),
                              { {u235, {fit_act, 0.05*fit_act}} } ) );
  const ShieldingSourceFitCalc::SourceFitDef src = displayed_source( gui, u235 );
  BOOST_CHECK_CLOSE( src.activity, fit_act, 1.0E-4 );
  BOOST_REQUIRE( src.activityUncertainty.has_value() );
  BOOST_CHECK_CLOSE( *src.activityUncertainty, 0.05*fit_act, 1.0E-4 );
}//BOOST_AUTO_TEST_CASE( GuiActivityOfOldModels )


/** The message that the fractions of an old model were scaled is for when the model is opened, not when it is only looked at,
 and must be translatable. */
BOOST_AUTO_TEST_CASE( ScaledFractionsMessageOnlyWhenOpened )
{
  InterSpecTestFixture fixture;
  const SandiaDecay::Nuclide * const u235 = nuclide( "U235" );
  const SandiaDecay::Nuclide * const u238 = nuclide( "U238" );

  ShieldingSourceDisplay * const gui = fixture.m_interspec->shieldingSourceFit();
  BOOST_REQUIRE( gui );
  const string xml = model_xml( gui, old_shielding_xml( "UO2", { {"U235",0.9,false}, {"U238",0.1,false} } ),
                                { {u235, {1.0E6, 1.0E5}}, {u238, {1.0E6, 1.0E5}} } );

  vector<Wt::WString> messages;
  fixture.m_interspec->messageLogged().connect( [&messages]( const Wt::WString &msg, int ){
    if( msg.toUTF8().find( "add up to" ) != string::npos )
      messages.push_back( msg );
  } );

  const string path = SpecUtils::temp_file_name( "old_uo2_model", SpecUtils::temp_dir() ) + ".act.shield.xml";
  {
    ofstream out( path.c_str(), ios::binary | ios::out );
    out << xml;
  }

  // When listed among the files of the user
  UserLibrary::FoundItem item;
  item.path = path;
  BOOST_CHECK( UserLibrary::validateItem( "act_shield_setup", item ).status == UserLibrary::Status::Ok );
  BOOST_CHECK_EQUAL( messages.size(), size_t(0) );
  messages.clear();

  // When dropped on InterSpec, which asks whether to use it
  BOOST_REQUIRE( fixture.m_interspec->fileManager()->handleNonSpectrumFile( "old.act.shield.xml", path, SpecUtils::SpectrumType::Foreground ) );
  SpecUtils::remove_file( path );
  BOOST_CHECK_EQUAL( messages.size(), size_t(0) );
  messages.clear();

  // And when it is accepted
  Wt::WPushButton *yes = nullptr;
  for( Wt::WWidget * const widget : fixture.m_app->domRoot()->children() )
  {
    vector<Wt::WPushButton *> buttons;
    if( SimpleDialog * const dialog = dynamic_cast<SimpleDialog *>( widget ) )
      find_widgets( static_cast<Wt::WWidget *>(dialog->footer()), buttons );
    for( Wt::WPushButton * const button : buttons )
      yes = (button->text().toUTF8() == "Yes") ? button : yes;
  }
  BOOST_REQUIRE_MESSAGE( yes, "No dialog asking to use the model" );
  yes->clicked().emit( Wt::WMouseEvent() );
  BOOST_CHECK_CLOSE( displayed_activity( gui, u235 ), 1.0E6 * material("UO2")->massFractionOfElementInMaterial( element_of(u235) ), 0.1 );
  BOOST_CHECK_EQUAL( messages.size(), size_t(1) );
  for( const Wt::WString &msg : messages )
    BOOST_CHECK_MESSAGE( !msg.key().empty(), "Not translatable: '" << msg.toUTF8() << "'" );
}//BOOST_AUTO_TEST_CASE( ScaledFractionsMessageOnlyWhenOpened )


/** The nuclides of one element can not be more than all of it. */
BOOST_AUTO_TEST_CASE( GuiFractionsOfAnElementAddUpToOne )
{
  InterSpecTestFixture fixture;
  const SandiaDecay::Nuclide * const u235 = nuclide( "U235" );
  const SandiaDecay::Nuclide * const u238 = nuclide( "U238" );

  ShieldingSourceDisplay * const gui = fixture.m_interspec->shieldingSourceFit();
  BOOST_REQUIRE( gui );

  vector<ShieldingSelect *> selects;
  find_widgets( gui, selects );
  BOOST_REQUIRE_EQUAL( selects.size(), 1 );

  // A fraction set by the program is not checked, so it is all of them that must be scaled down
  BOOST_REQUIRE_NO_THROW( selects[0]->setMaterialNameAndThickness( "UO2", "1 cm" ) );
  SourceCheckbox *u235_cb = source_checkbox( selects[0], u235 );
  SourceCheckbox *u238_cb = source_checkbox( selects[0], u238 );
  tick_source( u235_cb );
  tick_source( u238_cb );
  const double u238_frac = u238_cb->massFraction();
  BOOST_REQUIRE_CLOSE( u238_frac, 0.9927, 0.1 );  //natural uranium

  BOOST_REQUIRE_NO_THROW( selects[0]->setMassFraction( u235, 0.9, 0.0 ) );
  BOOST_CHECK_CLOSE( u235_cb->massFraction(), 0.9/(0.9 + u238_frac), 0.001 );
  BOOST_CHECK_CLOSE( u238_cb->massFraction(), u238_frac/(0.9 + u238_frac), 0.001 );
  BOOST_CHECK_SMALL( other_checkbox( u235_cb )->massFraction(), 1.0E-6 );

  // A newly ticked nuclide only gets what the others of its element leave
  BOOST_REQUIRE_NO_THROW( selects[0]->setMaterialNameAndThickness( "Fe (iron)", "1 cm" ) );
  BOOST_REQUIRE_NO_THROW( selects[0]->setMaterialNameAndThickness( "UO2", "1 cm" ) );
  u235_cb = source_checkbox( selects[0], u235 );
  u238_cb = source_checkbox( selects[0], u238 );
  tick_source( u235_cb );
  type_fraction( u235_cb, 0.9 );
  tick_source( u238_cb );
  BOOST_CHECK_CLOSE( u235_cb->massFraction(), 0.9, 0.001 );
  BOOST_CHECK_CLOSE( u238_cb->massFraction(), 0.1, 0.001 );
}//BOOST_AUTO_TEST_CASE( GuiFractionsOfAnElementAddUpToOne )


BOOST_AUTO_TEST_CASE( SimpleCalculatorUsesFractionOfElement )
{
  InterSpecTestFixture fixture;
  InterSpec * const interspec = fixture.m_interspec;
  const SandiaDecay::Nuclide * const pu239 = nuclide( "Pu239" );

  interspec->peakModel()->addPeaks( vector<PeakDef>{ *make_peak( pu239, 413.7 ) } );

  const shared_ptr<const Material> mat = material( "PuO2 - 4.5% Pu240 Plutonium dioxide" );
  ShieldingInfo shield = sphere_input( mat, {} ).config.shieldings[0];
  shield.m_forFitting = false;

  TestSimpleActivityCalc * const calc = Wt::WApplication::instance()->root()->addNew<TestSimpleActivityCalc>( interspec );
  SimpleActivityCalcState state;
  state.peakEnergy = 413.7;
  state.nuclideName = "Pu239";
  state.nuclideAgeStr = "20 y";
  state.distanceStr = "1 m";
  state.geometryType = SimpleActivityGeometryType::SelfAttenuating;
  state.shielding = shield;
  BOOST_REQUIRE_NO_THROW( calc->setState( state ) );

  SimpleActivityCalcInput input;
  BOOST_REQUIRE_NO_THROW( input = calc->createCalcInput() );
  BOOST_REQUIRE_EQUAL( input.shielding.size(), 1 );

  // This material is given as nuclides, so the plutonium is as it says: 84.07 of its 88.2 percent is Pu239.
  double pu239_in_mat = 0.0;
  for( const Material::NuclideFractionPair &n : mat->nuclides )
    pu239_in_mat += (n.first == pu239) ? n.second : 0.0f;
  const double expected = pu239_in_mat / mat->massFractionOfElementInMaterial( element_of(pu239) );
  BOOST_REQUIRE_CLOSE( expected, 0.953, 0.5 );
  BOOST_CHECK_CLOSE( fraction_of( input.shielding[0], element_of(pu239), pu239 ), expected, 1.0E-3 );
}//BOOST_AUTO_TEST_CASE( SimpleCalculatorUsesFractionOfElement )
