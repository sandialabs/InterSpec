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

/** Tests that the Isotopics tools give back, and save, the configuration that is loaded into them. */

#include "InterSpec_config.h"

#include <cmath>
#include <memory>
#include <string>
#include <vector>
#include <cstring>
#include <algorithm>

#include <Wt/WCheckBox.h>
#include <Wt/WComboBox.h>
#include <Wt/WLineEdit.h>
#include <Wt/WApplication.h>
#include <Wt/WPushButton.h>
#include <Wt/WContainerWidget.h>
#include <Wt/Test/WTestEnvironment.h>

#ifdef _WIN32
#include "winsock2.h"
#include "Windows.h"
#endif

#define BOOST_TEST_MODULE RelActAutoGui_suite
#include <boost/test/included/unit_test.hpp>

#include "rapidxml/rapidxml.hpp"
#include "rapidxml/rapidxml_print.hpp"

#include "SpecUtils/SpecFile.h"
#include "SpecUtils/Filesystem.h"
#include "SpecUtils/StringAlgo.h"

#include "SandiaDecay/SandiaDecay.h"

#include "InterSpec/PeakDef.h"
#include "InterSpec/SpecMeas.h"
#include "InterSpec/AuxWindow.h"
#include "InterSpec/InterSpec.h"
#include "InterSpec/PeakModel.h"
#include "InterSpec/MaterialDB.h"
#include "InterSpec/RelActCalc.h"
#include "InterSpec/WidgetUtils.h"
#include "InterSpec/InterSpecApp.h"
#include "InterSpec/PeakFitUtils.h"
#include "InterSpec/InterSpecUser.h"
#include "InterSpec/PhysicalUnits.h"
#include "InterSpec/ReactionGamma.h"
#include "InterSpec/RelActAutoGui.h"
#include "InterSpec/RelActCalcAuto.h"
#include "InterSpec/RelActCalcManual.h"
#include "InterSpec/PeakFitDetPrefs.h"
#include "InterSpec/RelActManualGui.h"
#include "InterSpec/UndoRedoManager.h"
#include "InterSpec/UserPreferences.h"
#include "InterSpec/RelEffShieldWidget.h"
#include "InterSpec/DecayDataBaseServer.h"
#include "InterSpec/DetectorPeakResponse.h"
#include "InterSpec/RelActAutoGuiNuclide.h"
#include "InterSpec/RelActAutoGuiRelEffOptions.h"

using namespace std;

using RelActCalcAuto::Options;
using RelActCalc::PuCorrMethod;
using RelActCalcAuto::FloatingPeak;
using RelActCalcAuto::RelEffCurveInput;
using RelActCalcAuto::RelActAutoGuiState;
using RelActCalc::PhysicalModelShieldInput;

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

  BOOST_REQUIRE_MESSAGE( SpecUtils::is_file( SpecUtils::append_path(datadir, "sandia.decay.xml") ),
                         "sandia.decay.xml not in '" << datadir << "'" );
  BOOST_REQUIRE_NO_THROW( InterSpec::setStaticDataDirectory( datadir ) );
  BOOST_REQUIRE( DecayDataBaseServer::database() );
  BOOST_REQUIRE_NO_THROW( MaterialDB::initialize() );
}//void set_data_dir()


/** One of the presets that come with InterSpec. */
RelActAutoGuiState load_preset( const string &name )
{
  const string path = SpecUtils::append_path( SpecUtils::append_path( InterSpec::staticDataDirectory(), "rel_act" ), name );
  vector<char> data;
  BOOST_REQUIRE_NO_THROW( SpecUtils::load_file_data( path.c_str(), data ) );

  rapidxml::xml_document<char> doc;
  doc.parse<rapidxml::parse_trim_whitespace>( &(data[0]) );
  RelActAutoGuiState state;
  BOOST_REQUIRE_NO_THROW( state.deSerialize( doc.first_node( "RelActCalcAuto" ) ) );
  BOOST_REQUIRE( !state.options.rel_eff_curves.empty() );
  return state;
}//load_preset(...)


/** A session with a spectrum, and the tool open. */
class ToolFixture
{
public:
  unique_ptr<Wt::Test::WTestEnvironment> m_env;
  InterSpecApp *m_app = nullptr;
  unique_ptr<Wt::WApplication::UpdateLock> m_update_lock;
  RelActAutoGui *m_gui = nullptr;

  ToolFixture( const bool phone = false )
  {
    set_data_dir();
    const string app_root = SpecUtils::append_path( InterSpec::staticDataDirectory(), ".." );
    m_env.reset( new Wt::Test::WTestEnvironment( "", "", Wt::EntryPointType::Application ) );
    m_env->setAppRoot( SpecUtils::lexically_normalize_path( app_root ) );
    if( phone )
      m_env->setParameterMap( { {"isphone", {"1"}} } );
    m_app = new InterSpecApp( *m_env );
    m_update_lock.reset( new Wt::WApplication::UpdateLock( m_app ) );
    InterSpec * const interspec = m_app->viewer();
    BOOST_REQUIRE( interspec );
    UserPreferences::setPreferenceValue<bool>( "AutoSaveSpectraToDb", false, interspec );

    const string path = SpecUtils::append_path( InterSpec::staticDataDirectory(),
                                "reference_spectra/Common_Field_Nuclides/Detective X/Br82_Unshielded.txt" );
    const auto meas = make_shared<SpecMeas>();
    BOOST_REQUIRE_MESSAGE( meas->load_file( path, SpecUtils::ParserType::Auto, path ), "Could not load '" << path << "'" );
    interspec->setSpectrum( meas, { *begin(meas->sample_numbers()) }, SpecUtils::SpectrumType::Foreground, {} );

    m_gui = interspec->relActAutoWindow( true );
    BOOST_REQUIRE( m_gui );
  }//ToolFixture constructor

  ~ToolFixture()
  {
    m_update_lock.reset();
    m_env.reset();
  }

  /** Loads the state in the tool, and returns what the tool would then use, or save. */
  RelActAutoGuiState round_trip( const RelActAutoGuiState &state )
  {
    m_gui->deSerialize( state );
    m_gui->updateDuringRenderForNuclideChange();  //what the next render of the tool does
    RelActAutoGuiState answer;
    m_gui->serialize( answer );
    BOOST_REQUIRE_EQUAL( answer.options.rel_eff_curves.size(), state.options.rel_eff_curves.size() );
    return answer;
  }//round_trip(...)
};//class ToolFixture


shared_ptr<const PhysicalModelShieldInput> fixed_shield( const shared_ptr<const Material> &material, const double g_cm2 )
{
  const auto shield = make_shared<PhysicalModelShieldInput>();
  shield->material = material;
  shield->areal_density = g_cm2 * PhysicalUnits::g_per_cm2;
  shield->fit_areal_density = false;
  return shield;
}//fixed_shield(...)


/** Iron from the material database, with another density and name. */
shared_ptr<const Material> custom_iron( const double density_mult, const string &name )
{
  const shared_ptr<const MaterialDB> db = MaterialDB::instance();
  BOOST_REQUIRE( db );
  const auto material = make_shared<Material>( *db->material( "Fe (iron)" ) );
  material->density *= density_mult;
  material->name = name;
  return material;
}//custom_iron(...)


void check_shield( const shared_ptr<const PhysicalModelShieldInput> &shield, const shared_ptr<const Material> &material,
                   const double g_cm2 )
{
  BOOST_REQUIRE_MESSAGE( shield && shield->material, "'" << material->name << "' was dropped" );
  BOOST_CHECK_EQUAL( shield->material->name, material->name );
  BOOST_CHECK_CLOSE( shield->material->density, material->density, 1.0E-4 );
  BOOST_CHECK_CLOSE( shield->areal_density / PhysicalUnits::g_per_cm2, g_cm2, 1.0E-3 );
}//check_shield(...)


void clear_constraints( RelEffCurveInput &curve )
{
  curve.act_ratio_constraints.clear();
  curve.mass_fraction_constraints.clear();
  for( RelActCalcAuto::NucInputInfo &nuc : curve.nuclides )
  {
    nuc.min_rel_act.reset();
    nuc.max_rel_act.reset();
  }
}//clear_constraints(...)


/** All widgets of the type in `parent`, in order. */
template<class T>
vector<T *> widgets_of( Wt::WWidget * const parent )
{
  vector<T *> answer;
  for( Wt::WWidget * const child : parent->children() )
  {
    if( T * const widget = dynamic_cast<T *>( child ) )
      answer.push_back( widget );
    const vector<T *> sub = widgets_of<T>( child );
    answer.insert( end(answer), begin(sub), end(sub) );
  }
  return answer;
}//widgets_of(...)


/** Does what the event loop does after an event; `RelActManualGui::render(...)` is protected. */
void render_tool( RelActManualGui * const gui )
{
  struct Access : public RelActManualGui
  {
    static void render_it( RelActManualGui *g ){ (g->*(&Access::render))( Wt::RenderFlag::Update ); }
  };
  Access::render_it( gui );
}//render_tool(...)


/** Shows a result in the tool, as when a calculation is done; `RelActManualGui::updateGuiWithResults(...)` is protected. */
void show_result( RelActManualGui * const gui, const shared_ptr<RelActCalcManual::RelEffSolution> &solution )
{
  struct Access : public RelActManualGui
  {
    static void show( RelActManualGui *g, const shared_ptr<RelActCalcManual::RelEffSolution> &s )
    {
      (g->*(&Access::updateGuiWithResults))( s );
    }
  };
  Access::show( gui, solution );
}//show_result(...)


/** The input the tool makes for its calculation, from its options and the peaks; the functions are protected. */
RelActCalcManual::RelEffInput manual_calc_input( RelActManualGui * const gui )
{
  struct Access : public RelActManualGui
  {
    static RelActCalcManual::RelEffInput get( RelActManualGui *g )
    {
      RelActCalcManual::RelEffInput answer;
      prepare_calc_input( (g->*(&Access::get_raw_info_for_calc_input))(), answer );
      return answer;
    }
  };
  return Access::get( gui );
}//manual_calc_input(...)
}//namespace


/** What is written to XML is what is read back, and values that are not understood are refused. */
BOOST_AUTO_TEST_CASE( StateXmlValues )
{
  set_data_dir();

  const auto to_xml = []( const RelActAutoGuiState &state ) -> string {
    rapidxml::xml_document<char> doc;
    state.serialize( &doc );
    string answer;
    rapidxml::print( std::back_inserter(answer), doc, 0 );
    return answer;
  };//to_xml

  const auto from_xml = []( string xml ) -> RelActAutoGuiState {
    rapidxml::xml_document<char> doc;
    doc.parse<rapidxml::parse_trim_whitespace>( &(xml[0]) );
    RelActAutoGuiState state;
    state.deSerialize( doc.first_node( "RelActCalcAuto" ) );
    return state;
  };//from_xml

  // `xml`, with the first `from` in it changed to `to`
  const auto change = []( string xml, const string &from, const string &to ) -> string {
    const size_t pos = xml.find( from );
    BOOST_REQUIRE_MESSAGE( pos != string::npos, "No '" << from << "' in the XML" );
    return xml.replace( pos, from.size(), to );
  };//change

  const RelActAutoGuiState preset = load_preset( "HPGe Pu (120-780 keV).xml" );

  // Limits of a fitted age, including the age being at its limit
  for( const double years : { 1.007, 19.998, 1250.0, 1234.5678, 0.0151 } )
  {
    BOOST_TEST_CONTEXT( "Age of " << years << " years" )
    {
      const double age = years * PhysicalUnits::year;
      for( const bool is_min : { true, false } )
      {
        RelActAutoGuiState state = preset;
        for( RelActCalcAuto::NucInputInfo &nuc : state.options.rel_eff_curves[0].nuclides )
        {
          const SandiaDecay::Nuclide * const nuclide = RelActCalcAuto::nuclide( nuc.source );
          if( !nuclide || (nuclide->atomicNumber != 94) )
            continue;
          nuc.fit_age = true;
          nuc.age = age;
          nuc.fit_age_min = is_min ? age : 0.5*age;
          nuc.fit_age_max = is_min ? 2.0*age : age;
        }
        BOOST_REQUIRE_NO_THROW( state.options.rel_eff_curves[0].check_nuclide_constraints() );

        RelActAutoGuiState reloaded;
        BOOST_REQUIRE_NO_THROW( reloaded = from_xml( to_xml( state ) ) );
        const RelActCalcAuto::NucInputInfo &nuc = reloaded.options.rel_eff_curves[0].nuclides[0];
        BOOST_REQUIRE( nuc.fit_age_min.has_value() && nuc.fit_age_max.has_value() );
        BOOST_CHECK_CLOSE( nuc.fit_age_min.value(), is_min ? age : 0.5*age, 1.0E-6 );
        BOOST_CHECK_CLOSE( nuc.fit_age_max.value(), is_min ? 2.0*age : age, 1.0E-6 );
        BOOST_CHECK_NO_THROW( reloaded.options.rel_eff_curves[0].check_nuclide_constraints() );
      }//for( age is at its minimum, or its maximum )
    }//BOOST_TEST_CONTEXT
  }//for( loop over ages )

  const string xml = to_xml( preset );

  // Yes or no options
  const string background_node = "<BackgroundSubtract>true</BackgroundSubtract>";
  const string ref_line_node = "<ShowRefGammaLines>true</ShowRefGammaLines>";
  RelActAutoGuiState all_on = preset;
  all_on.background_subtract = all_on.show_ref_lines = true;
  const string on_xml = to_xml( all_on );
  for( const string value : { "true", "True", "1", "yes", "false", "0", "no" } )
  {
    BOOST_TEST_CONTEXT( "Value '" << value << "'" )
    {
      const bool expected = (SpecUtils::iequals_ascii( value, "true" ) || (value == "1") || (value == "yes"));
      const auto node = [&value]( const string &name ){ return "<" + name + ">" + value + "</" + name + ">"; };
      BOOST_CHECK_EQUAL( from_xml( change( on_xml, background_node, node("BackgroundSubtract") ) ).background_subtract, expected );
      BOOST_CHECK_EQUAL( from_xml( change( on_xml, ref_line_node, node("ShowRefGammaLines") ) ).show_ref_lines, expected );
    }
  }//for( loop over values )
  BOOST_CHECK( !from_xml( change( on_xml, background_node, "" ) ).background_subtract );
  BOOST_CHECK( !from_xml( change( on_xml, ref_line_node, "" ) ).show_ref_lines );
  BOOST_CHECK_THROW( from_xml( change( on_xml, background_node, "<BackgroundSubtract>on</BackgroundSubtract>" ) ), std::exception );

  // The remark on the correction function says what leaving the element out does
  const size_t corr_start = xml.find( "<CorrectionFcnType" );
  const size_t corr_end = xml.find( "</CorrectionFcnType>" );
  BOOST_REQUIRE( (corr_start != string::npos) && (corr_end != string::npos) );
  const string corr_node = xml.substr( corr_start, corr_end + 20 - corr_start );
  BOOST_CHECK_MESSAGE( SpecUtils::contains( corr_node, "None if absent" ), corr_node );
  string no_corr = change( xml, corr_node, "" );
  const size_t legacy_start = no_corr.find( "<PhysModelUseHoerl" );
  const size_t legacy_end = no_corr.find( "</PhysModelUseHoerl>" );
  if( legacy_start != string::npos )
    no_corr.erase( legacy_start, legacy_end + 20 - legacy_start );
  BOOST_CHECK( from_xml( no_corr ).options.rel_eff_curves[0].phys_model_corr.corr_fcn == RelActCalc::PhysModelCorrFcn::None );

  // The Pu242 correlation
  BOOST_CHECK( from_xml( xml ).options.rel_eff_curves[0].pu242_correlation_method == PuCorrMethod::ByPu239Only );
  const string pu242_node = "<Pu242CorrMethod>ByPu239Only</Pu242CorrMethod>";
  const string no_pu242 = change( xml, pu242_node, "" );
  BOOST_CHECK( from_xml( no_pu242 ).options.rel_eff_curves[0].pu242_correlation_method == PuCorrMethod::NotApplicable );
  for( const PuCorrMethod method : { PuCorrMethod::Bignan95_PWR, PuCorrMethod::Bignan95_BWR, PuCorrMethod::NotApplicable } )
  {
    const string this_xml = change( xml, "ByPu239Only", RelActCalc::to_str( method ) );
    BOOST_CHECK( from_xml( this_xml ).options.rel_eff_curves[0].pu242_correlation_method == method );
  }
  for( const char * const bad : { "ByPu239", "Bignan95" } )
    BOOST_CHECK_THROW( from_xml( change( xml, "ByPu239Only", bad ) ), std::exception );
}//BOOST_AUTO_TEST_CASE( StateXmlValues )


// A configuration without a Pu242 correlation must not keep the one of the configuration before it
BOOST_AUTO_TEST_CASE( Pu242CorrelationIsReset )
{
  ToolFixture fixture;

  RelActAutoGuiState state = load_preset( "HPGe Pu (120-780 keV).xml" );
  PuCorrMethod &method = state.options.rel_eff_curves[0].pu242_correlation_method;

  for( const PuCorrMethod m : { PuCorrMethod::ByPu239Only, PuCorrMethod::NotApplicable, PuCorrMethod::Bignan95_BWR,
                                PuCorrMethod::Bignan95_PWR, PuCorrMethod::NotApplicable, PuCorrMethod::ByPu239Only } )
  {
    method = m;
    const RelActAutoGuiState out = fixture.round_trip( state );
    BOOST_CHECK_MESSAGE( out.options.rel_eff_curves[0].pu242_correlation_method == m, "Loading '" << RelActCalc::to_str( m )
                << "' gave '" << RelActCalc::to_str( out.options.rel_eff_curves[0].pu242_correlation_method ) << "'" );
  }

  // Through a configuration without plutonium
  fixture.round_trip( load_preset( "HPGe U (120-1001 keV).xml" ) );
  method = PuCorrMethod::NotApplicable;
  BOOST_CHECK( fixture.round_trip( state ).options.rel_eff_curves[0].pu242_correlation_method == PuCorrMethod::NotApplicable );
}//BOOST_AUTO_TEST_CASE( Pu242CorrelationIsReset )


// The material of a shield is used as the configuration defines it, and not as the local material database does
BOOST_AUTO_TEST_CASE( ShieldMaterialDefinitionIsKept )
{
  ToolFixture fixture;

  RelActAutoGuiState state = load_preset( "HPGe U (120-1001 keV).xml" );
  state.options.rel_eff_curves.resize( 1 );
  RelActCalcAuto::RelEffCurveInput &curve = state.options.rel_eff_curves[0];
  curve.rel_eff_eqn_type = RelActCalc::RelEffEqnForm::FramPhysicalModel;
  curve.rel_eff_eqn_order = 0;

  const shared_ptr<const Material> half_density = custom_iron( 0.5, "Fe (iron)" );
  const shared_ptr<const Material> not_in_db = custom_iron( 1.1, "MyCustomSteel" );
  const shared_ptr<const Material> plain = custom_iron( 1.0, "Fe (iron)" );
  curve.phys_model_self_atten = fixed_shield( not_in_db, 3.0 );
  curve.phys_model_external_atten = { fixed_shield( half_density, 2.0 ), fixed_shield( not_in_db, 1.0 ) };

  RelActAutoGuiState out = fixture.round_trip( state );
  const auto check_out = [&](){
    const RelActCalcAuto::RelEffCurveInput &out_curve = out.options.rel_eff_curves[0];
    check_shield( out_curve.phys_model_self_atten, not_in_db, 3.0 );
    BOOST_REQUIRE_EQUAL( out_curve.phys_model_external_atten.size(), size_t(2) );
    check_shield( out_curve.phys_model_external_atten[0], half_density, 2.0 );
    check_shield( out_curve.phys_model_external_atten[1], not_in_db, 1.0 );
  };
  check_out();

  // What it gave, as when undoing a change
  out = fixture.round_trip( out );
  check_out();

  // The definition does not stay for another configuration with a material of the same name
  curve.phys_model_external_atten = { fixed_shield( plain, 2.0 ) };
  out = fixture.round_trip( state );
  BOOST_REQUIRE_EQUAL( out.options.rel_eff_curves[0].phys_model_external_atten.size(), size_t(1) );
  check_shield( out.options.rel_eff_curves[0].phys_model_external_atten[0], plain, 2.0 );

  // Choosing a material in the widget uses the one of the database
  RelEffShieldWidget * const widget = fixture.m_gui->addNew<RelEffShieldWidget>( RelEffShieldWidget::ShieldType::ExternalAtten );
  RelEffShieldState shield_state;
  shield_state.setStateFromFitInput( *fixed_shield( half_density, 2.0 ) );
  widget->setState( shield_state );
  check_shield( widget->fitInput(), half_density, 2.0 );
  check_shield( widget->state()->fitInput(), half_density, 2.0 );
  widget->setMaterial( "Fe (iron)" );
  BOOST_REQUIRE( widget->material() );
  BOOST_CHECK_CLOSE( widget->material()->density, plain->density, 1.0E-4 );
}//BOOST_AUTO_TEST_CASE( ShieldMaterialDefinitionIsKept )


// The thickness field also accepts text that is not a thickness; this used to be used as 0 cm, without a message
BOOST_AUTO_TEST_CASE( UnreadableThicknessIsNotUsed )
{
  ToolFixture fixture;

  const shared_ptr<const Material> iron = custom_iron( 1.0, "Fe (iron)" );
  const double g_cm2_per_cm = iron->density * PhysicalUnits::cm / PhysicalUnits::g_per_cm2;
  RelEffShieldWidget * const widget = fixture.m_gui->addNew<RelEffShieldWidget>( RelEffShieldWidget::ShieldType::ExternalAtten );
  RelEffShieldState state;
  state.setStateFromFitInput( *fixed_shield( iron, 2.0*g_cm2_per_cm ) );
  widget->setState( state );
  check_shield( widget->fitInput(), iron, 2.0*g_cm2_per_cm );

  Wt::WLineEdit *edit = nullptr;
  for( Wt::WLineEdit * const e : widgets_of<Wt::WLineEdit>( widget ) )
    edit = (e->text() == widget->thicknessTxt()) ? e : edit;
  BOOST_REQUIRE( edit );

  int num_changed = 0;
  widget->changed().connect( [&num_changed](){ num_changed += 1; } );
  const auto enter = [edit]( const string &txt ){
    edit->setText( Wt::WString::fromUTF8(txt) );
    edit->changed().emit();
  };

  // Goes back to the previous thickness
  const string orig_txt = widget->thicknessTxt().toUTF8();
  for( const string txt : { "1 cm 50", "5 ft 10", "1 cm 5", "widgets", "-3 cm", "1e" } )
  {
    enter( txt );
    BOOST_CHECK_EQUAL( widget->thicknessTxt().toUTF8(), orig_txt );
    check_shield( widget->fitInput(), iron, 2.0*g_cm2_per_cm );
  }
  BOOST_CHECK_EQUAL( num_changed, 0 );

  enter( "1 cm 5 mm" );
  BOOST_CHECK_EQUAL( num_changed, 1 );
  check_shield( widget->fitInput(), iron, 1.5*g_cm2_per_cm );
  enter( "1 cm 50" );
  BOOST_CHECK_EQUAL( widget->thicknessTxt().toUTF8(), "1 cm 5 mm" );

  // A number is in cm, as for the shieldings of the other tools
  enter( "5" );
  BOOST_CHECK_EQUAL( widget->thicknessTxt().toUTF8(), "5 cm" );
  check_shield( widget->fitInput(), iron, 5.0*g_cm2_per_cm );

  // Such text in a state saved by an older version still gives the thickness that was used then
  state.thickness = "1 cm 50";
  rapidxml::xml_document<char> doc;
  state.toXml( &doc );
  RelEffShieldState from_xml;
  BOOST_REQUIRE_NO_THROW( from_xml.fromXml( doc.first_node( "RelEffShield" ) ) );
  check_shield( from_xml.fitInput(), iron, 1.0*g_cm2_per_cm );
}//BOOST_AUTO_TEST_CASE( UnreadableThicknessIsNotUsed )


// A material that can not be read used to be cleared without a message, so the shield was left out of the fit
BOOST_AUTO_TEST_CASE( UnreadableMaterialGivesMessage )
{
  ToolFixture fixture;

  const shared_ptr<const Material> iron = custom_iron( 1.0, "Fe (iron)" );
  RelEffShieldWidget * const widget = fixture.m_gui->addNew<RelEffShieldWidget>( RelEffShieldWidget::ShieldType::ExternalAtten );
  RelEffShieldState state;
  state.setStateFromFitInput( *fixed_shield( iron, 2.0 ) );

  Wt::WLineEdit *edit = nullptr;
  widget->setState( state );
  for( Wt::WLineEdit * const e : widgets_of<Wt::WLineEdit>( widget ) )
    edit = (e->text() == widget->materialNameTxt()) ? e : edit;
  BOOST_REQUIRE( edit );

  vector<string> messages;
  Wt::Signals::connection conn = fixture.m_app->viewer()->messageLogged().connect( [&messages]( const Wt::WString &msg, int ){
    messages.push_back( msg.toUTF8() );
  } );
  const auto enter = [&]( const string &txt ){
    messages.clear();
    edit->setText( Wt::WString::fromUTF8(txt) );
    edit->changed().emit();
  };

  for( const string txt : { "Unobtainium", "U235", "Fe1 d=7,87" } )
  {
    widget->setState( state );
    enter( txt );
    BOOST_CHECK_MESSAGE( messages.size() == 1, "'" << txt << "' gave " << messages.size() << " messages, and the material field has '"
                         << widget->materialNameTxt().toUTF8() << "'" );
    BOOST_CHECK_MESSAGE( messages.empty() || SpecUtils::contains( messages[0], txt.c_str() ), messages[0] );
  }

  // Materials that can be read, or removing the shield, need no message
  for( const string txt : { "Pb (lead)", "lead", "cu7zn3 d=8.5", "" } )
  {
    widget->setState( state );
    enter( txt );
    BOOST_CHECK_MESSAGE( messages.empty(), "'" << txt << "': " << messages.front() );
    BOOST_CHECK_EQUAL( !widget->material(), txt.empty() );
  }

  // Nor does a space before or after the name, as phone keyboards add
  for( const pair<string,string> &txt_name : vector<pair<string,string>>{ {"water ", "water"}, {" lead", "lead"},
                                                          {" Pb (lead) ", "Pb (lead)"}, {"cu7zn3 d=8.5 ", "cu7zn3 d=8.5"}, {" ", ""} } )
  {
    widget->setState( state );
    enter( txt_name.first );
    BOOST_CHECK_MESSAGE( messages.empty(), "'" << txt_name.first << "': " << messages.front() );
    const shared_ptr<const Material> expected = RelEffShieldWidget::material( txt_name.second ), mat = widget->material();
    BOOST_CHECK_EQUAL( !expected, txt_name.second.empty() );
    BOOST_CHECK_EQUAL( mat ? mat->name : string(), expected ? expected->name : string() );
    BOOST_CHECK_EQUAL( widget->materialNameTxt().toUTF8(), expected ? expected->name : string() );
  }

  // A space does not replace the definition the shield came with by the material of this name in the database
  const shared_ptr<const Material> half_density = custom_iron( 0.5, "Fe (iron)" );
  state.setStateFromFitInput( *fixed_shield( half_density, 2.0 ) );
  widget->setState( state );
  enter( "Fe (iron) " );
  BOOST_CHECK( messages.empty() );
  check_shield( widget->fitInput(), half_density, 2.0 );
  conn.disconnect();
}//BOOST_AUTO_TEST_CASE( UnreadableMaterialGivesMessage )


// A shield of "Isotopics from peaks" with a material that can not be read used to be left out of the fit, without a message
BOOST_AUTO_TEST_CASE( UnreadableSavedShieldMaterial )
{
  ToolFixture fixture;
  RelActManualGui * const tool = fixture.m_app->viewer()->createRelActManualWidget();
  BOOST_REQUIRE( tool );

  const auto state_xml = []( const string &material, const string &material_defined = "true" ) -> string {
    return "<RelActManualGui version=\"" + to_string(RelActManualGui::sm_xmlSerializationMajorVersion) + ".0\">"
           "<RelEffEqnForm>" + string(RelActCalc::to_str(RelActCalc::RelEffEqnForm::FramPhysicalModel)) + "</RelEffEqnForm>"
           "<NucDataSrc>SandiaDecay</NucDataSrc><MatchTolerance>0.5</MatchTolerance>"
           "<AddUncertainty>" + string(RelActManualGui::to_str(RelActManualGui::AddUncert::StatOnly)) + "</AddUncertainty>"
           "<ResultTabShowing>0</ResultTabShowing><NuclideAges/><PhysicalModelShields><ExternalAttenShields><RelEffShield>"
           "<MaterialDefined>" + material_defined + "</MaterialDefined><material>" + material + "</material>"
           "<thickness>1 cm</thickness><fitThickness>false</fitThickness><atomicNumber>26</atomicNumber>"
           "<fitAtomicNumber>false</fitAtomicNumber><arealDensity>2</arealDensity><fitArealDensity>false</fitArealDensity>"
           "</RelEffShield></ExternalAttenShields></PhysicalModelShields></RelActManualGui>";
  };//state_xml

  // Loads the state in the tool, and returns the shields the tool would then save, and use
  const auto load = [tool]( string xml ) -> vector<shared_ptr<const PhysicalModelShieldInput>> {
    rapidxml::xml_document<char> doc, out_doc;
    doc.parse<rapidxml::parse_trim_whitespace>( &(xml[0]) );
    tool->deSerialize( doc.first_node() );

    RelActManualGui::GuiState out;
    out.deSerialize( tool->serialize( &out_doc ) );
    vector<shared_ptr<const PhysicalModelShieldInput>> answer;
    for( const unique_ptr<RelEffShieldState> &shield : out.m_externalShields )
      answer.push_back( shield->fitInput() );
    return answer;
  };//load

  const double g_cm3 = PhysicalUnits::g / PhysicalUnits::cm3;
  for( const string material : { "cu7zn3 d=8.5", "Cu0.7Zn0.3 d=8.5 gm/cc" } )
  {
    vector<shared_ptr<const PhysicalModelShieldInput>> shields;
    BOOST_REQUIRE_NO_THROW( shields = load( state_xml( material ) ) );
    BOOST_REQUIRE_MESSAGE( (shields.size() == 1) && shields[0] && shields[0]->material, "No shield for '" << material << "'" );
    BOOST_CHECK_CLOSE( shields[0]->material->density / g_cm3, 8.5, 1.0E-3 );
    BOOST_CHECK_CLOSE( shields[0]->areal_density / PhysicalUnits::g_per_cm2, 8.5, 1.0E-3 );
  }

  for( const string material : { "CO2 d=0.00198", "Fe1 d=7,87", "Unobtainium" } )
  {
    BOOST_CHECK_EXCEPTION( load( state_xml( material ) ), std::exception,
      [&material]( const std::exception &e ){ return SpecUtils::contains( e.what(), material.c_str() ); } );
  }

  // The material is not used, or not entered
  BOOST_CHECK_NO_THROW( BOOST_CHECK_EQUAL( load( state_xml( "Unobtainium", "false" ) ).size(), size_t(1) ) );
  BOOST_CHECK_NO_THROW( BOOST_CHECK( load( state_xml( "" ) ).empty() ) );
}//BOOST_AUTO_TEST_CASE( UnreadableSavedShieldMaterial )


// "Isotopics from peaks" with peaks of reactions
BOOST_AUTO_TEST_CASE( ManualToolReactionPeaks )
{
  ToolFixture fixture;
  InterSpec * const viewer = fixture.m_app->viewer();
  RelActManualGui * const tool = viewer->createRelActManualWidget();
  BOOST_REQUIRE( tool );

  const auto set_det_type = [viewer]( const PeakFitUtils::CoarseResolutionType type ){
    const auto prefs = make_shared<PeakFitDetPrefs>();
    prefs->m_det_type = type;
    viewer->measurment( SpecUtils::SpectrumType::Foreground )->setPeakFitDetPrefs( prefs );
  };//set_det_type

  // A peak of O(a,n) at 350.7 keV is matched to its line; the 1395.1 keV line is Doppler broadened, and the yield of the
  //  78.07 keV line of Si(a,p) is an estimate.
  vector<shared_ptr<const PeakDef>> peaks;
  for( const pair<string,double> &line : vector<pair<string,double>>{ {"Si(a,p)", 78.07}, {"O(a,n)", 350.725},
                                                                      {"O(a,n)", 1395.131}, {"O(a,n)", 2437.84} } )
  {
    auto peak = make_shared<PeakDef>( line.second, 1.0, 1.0E4 );
    peak->setAmplitudeUncert( 100.0 );
    peak->setReaction( ReactionGammaServer::database()->reaction( line.first ), static_cast<float>(line.second),
                       PeakDef::NormalGamma );
    peak->useForManualRelEff( true );
    peaks.push_back( peak );
  }
  viewer->peakModel()->setPeaks( peaks );

  for( const PeakFitUtils::CoarseResolutionType type : { PeakFitUtils::CoarseResolutionType::High,
                                                         PeakFitUtils::CoarseResolutionType::Low } )
  {
    const bool is_hpge = (type == PeakFitUtils::CoarseResolutionType::High);
    BOOST_TEST_CONTEXT( (is_hpge ? "HPGe" : "NaI") )
    {
      set_det_type( type );
      RelActCalcManual::RelEffInput input;
      BOOST_REQUIRE_NO_THROW( input = manual_calc_input( tool ) );
      BOOST_REQUIRE_EQUAL( input.peaks.size(), 3 );
      for( const RelActCalcManual::GenericPeakInfo &peak : input.peaks )
      {
        BOOST_REQUIRE_EQUAL( peak.m_source_gammas.size(), 1 );
        BOOST_CHECK_EQUAL( peak.m_source_gammas[0].m_isotope, "O(a,n)" );
      }
      BOOST_CHECK_CLOSE( input.peaks[0].m_source_gammas[0].m_yield, 1.0, 0.01 );

      size_t num_broad = 0, num_estimated = 0;
      for( const string &warning : input.prep_warnings )
      {
        BOOST_CHECK_MESSAGE( !SpecUtils::contains( warning, "??" ), "Text is missing: " << warning );
        num_broad += (SpecUtils::contains( warning, "Doppler" ) && SpecUtils::contains( warning, "O(a,n) 1395.1 keV (ROI " ));
        num_estimated += (SpecUtils::contains( warning, "78.07 keV" ) && SpecUtils::contains( warning, "Si(a,p)" ));
      }
      BOOST_CHECK_EQUAL( num_broad, (is_hpge ? 1 : 0) );
      BOOST_CHECK_EQUAL( num_estimated, 1 );
    }//BOOST_TEST_CONTEXT
  }//for( loop over detector types )
}//BOOST_AUTO_TEST_CASE( ManualToolReactionPeaks )


// The manual tool also uses region peaks; their area is a number of counts too, as for Gaussian peaks
BOOST_AUTO_TEST_CASE( ManualToolRegionPeak )
{
  ToolFixture fixture;
  InterSpec * const viewer = fixture.m_app->viewer();
  RelActManualGui * const tool = viewer->createRelActManualWidget();
  BOOST_REQUIRE( tool );

  vector<shared_ptr<const PeakDef>> peaks;
  for( const double energy : { 350.725, 2437.84 } )
  {
    auto peak = make_shared<PeakDef>( energy, 1.0, 1.0E4 );
    peak->setAmplitudeUncert( 100.0 );
    peak->setReaction( ReactionGammaServer::database()->reaction( "O(a,n)" ), static_cast<float>(energy), PeakDef::NormalGamma );
    peak->useForManualRelEff( true );
    peak->continuum()->setType( PeakContinuum::Linear );
    peak->continuum()->setRange( energy - 5.0, energy + 5.0 );
    peak->m_type = (peaks.empty() ? PeakDef::GaussianDefined : PeakDef::DataDefined);
    peaks.push_back( peak );
  }
  viewer->peakModel()->setPeaks( peaks );

  RelActCalcManual::RelEffInput input;
  BOOST_REQUIRE_NO_THROW( input = manual_calc_input( tool ) );
  BOOST_REQUIRE_EQUAL( input.peaks.size(), size_t(2) );
  for( const RelActCalcManual::GenericPeakInfo &peak : input.peaks )
  {
    BOOST_CHECK_CLOSE( peak.m_counts, 1.0E4, 1.0E-6 );
    BOOST_CHECK_CLOSE( peak.m_counts_uncert, 100.0, 1.0E-6 );
  }
}//BOOST_AUTO_TEST_CASE( ManualToolRegionPeak )


// Peaks saved before the reaction data was corrected keep their old energy, if it is within 1 keV of the new one; and some lines
//  do not have a yield any more.  Neither may stop the calculation.
BOOST_AUTO_TEST_CASE( ManualToolPeaksOfOldReactionData )
{
  ToolFixture fixture;
  InterSpec * const viewer = fixture.m_app->viewer();
  RelActManualGui * const tool = viewer->createRelActManualWidget();
  BOOST_REQUIRE( tool );

  // The energies the peaks were saved with, and of their lines now; zero for a line without a yield
  const vector<pair<string,vector<pair<double,double>>>> sources{
    { "W(a,a)", { {100.0, 100.11}, {111.0, 111.22}, {122.0, 122.64} } },
    { "F(a,n)", { {73.9, 0.0}, {583.04, 583.04}, {890.89, 890.87} } },
  };
  for( const auto &[reaction, energies] : sources )
  {
    BOOST_TEST_CONTEXT( reaction )
    {
      vector<shared_ptr<const PeakDef>> peaks;
      vector<double> expected;
      for( const pair<double,double> &energy : energies )
      {
        auto peak = make_shared<PeakDef>( energy.first, 0.3, 1.0E4 );
        peak->setAmplitudeUncert( 100.0 );
        peak->setReaction( ReactionGammaServer::database()->reaction( reaction ), static_cast<float>(energy.first),
                           PeakDef::NormalGamma );
        peak->useForManualRelEff( true );
        peaks.push_back( peak );
        if( energy.second > 0.0 )
          expected.push_back( energy.second );
      }
      viewer->peakModel()->setPeaks( peaks );

      RelActCalcManual::RelEffInput input;
      BOOST_REQUIRE_NO_THROW( input = manual_calc_input( tool ) );
      BOOST_REQUIRE_EQUAL( input.peaks.size(), expected.size() );
      for( size_t i = 0; i < expected.size(); ++i )
      {
        BOOST_CHECK_SMALL( input.peaks[i].m_energy - expected[i], 0.01 );
        BOOST_REQUIRE_EQUAL( input.peaks[i].m_source_gammas.size(), 1 );
        BOOST_CHECK_EQUAL( input.peaks[i].m_source_gammas[0].m_isotope, reaction );
      }

      const size_t num_unknown = std::count_if( begin(input.prep_warnings), end(input.prep_warnings), []( const string &warning ){
        return SpecUtils::contains( warning, "73.90 keV" ) && SpecUtils::contains( warning, "not known" );
      } );
      BOOST_CHECK_EQUAL( num_unknown, energies.size() - expected.size() );
    }//BOOST_TEST_CONTEXT
  }//for( loop over reactions )
}//BOOST_AUTO_TEST_CASE( ManualToolPeaksOfOldReactionData )


// The source an activity ratio is relative to must not move to another one of the list
BOOST_AUTO_TEST_CASE( ActRatioControllingSourceIsKept )
{
  ToolFixture fixture;
  RelActAutoGuiState state = load_preset( "HPGe U (120-1001 keV).xml" );
  RelEffCurveInput &curve = state.options.rel_eff_curves[0];
  clear_constraints( curve );
  BOOST_REQUIRE_GE( curve.nuclides.size(), size_t(4) );

  const auto check_ratio = [&]( const RelActAutoGuiState &out, const string &when ){
    const RelEffCurveInput &out_curve = out.options.rel_eff_curves[0];
    BOOST_REQUIRE_MESSAGE( out_curve.act_ratio_constraints.size() == 1, "The activity ratio was lost " << when );
    const RelEffCurveInput::ActRatioConstraint &ratio = out_curve.act_ratio_constraints[0];
    BOOST_CHECK_EQUAL( RelActCalcAuto::to_name( ratio.constrained_source ), curve.nuclides[0].name() );
    BOOST_CHECK_MESSAGE( ratio.controlling_source == curve.nuclides[1].source, "The controlling source changed to "
                         << RelActCalcAuto::to_name( ratio.controlling_source ) << " " << when );
    BOOST_CHECK_CLOSE( ratio.constrained_to_controlled_activity_ratio, 0.05, 1.0E-4 );
  };//check_ratio

  RelEffCurveInput::ActRatioConstraint ratio;
  ratio.constrained_source = curve.nuclides[0].source;
  ratio.controlling_source = curve.nuclides[1].source;
  ratio.constrained_to_controlled_activity_ratio = 0.05;
  curve.act_ratio_constraints = { ratio };

  check_ratio( fixture.round_trip( state ), "when loading" );

  fixture.m_gui->handleNuclidesChanged(); //what any edit of a nuclide does
  RelActAutoGuiState out;
  fixture.m_gui->serialize( out );
  check_ratio( out, "after an edit" );

  // Without the controlling source there is no ratio, instead of one to some other source
  for( RelActAutoGuiNuclide * const nuc : widgets_of<RelActAutoGuiNuclide>( fixture.m_gui ) )
  {
    if( nuc->source() == curve.nuclides[1].source )
      fixture.m_gui->handleRemoveNuclide( nuc );
  }
  fixture.m_gui->serialize( out );
  BOOST_CHECK_EQUAL( out.options.rel_eff_curves[0].nuclides.size(), curve.nuclides.size() - 1 );
  BOOST_CHECK( out.options.rel_eff_curves[0].act_ratio_constraints.empty() );
}//BOOST_AUTO_TEST_CASE( ActRatioControllingSourceIsKept )


// Which tab, or curve, is showing, or if the window is just being closed, does not change the configuration
BOOST_AUTO_TEST_CASE( HiddenWidgetsAreStillUsed )
{
  for( const bool phone : { false, true } )
  {
    ToolFixture fixture( phone );
    BOOST_REQUIRE_EQUAL( fixture.m_app->viewer()->isPhone(), phone );

    RelActAutoGuiState state = load_preset( "HPGe U (120-1001 keV).xml" );
    state.options.energy_cal_type = RelActCalcAuto::EnergyCalFitType::LinearFit;
    RelEffCurveInput curve = state.options.rel_eff_curves[0];
    clear_constraints( curve );
    BOOST_REQUIRE_GE( curve.nuclides.size(), size_t(3) );
    curve.nuclides[0].min_rel_act = 1.0;
    curve.nuclides[0].max_rel_act = 5.0;
    curve.nuclides[1].max_rel_act = 7.0;
    curve.nuclides[2].min_rel_act = 0.25;
    state.options.rel_eff_curves = { curve, curve };
    state.options.rel_eff_curves[1].name = "Second";

    const RelActCalcAuto::RoiRange &roi = *std::max_element( begin(state.options.rois), end(state.options.rois),
      []( const RelActCalcAuto::RoiRange &lhs, const RelActCalcAuto::RoiRange &rhs ){
        return (lhs.upper_energy - lhs.lower_energy) < (rhs.upper_energy - rhs.lower_energy);
    } );
    FloatingPeak known, observed;
    known.energy = 0.5*(roi.lower_energy + roi.upper_energy);
    known.energy_origin = FloatingPeak::EnergyType::Known;
    observed.energy = 0.25*roi.lower_energy + 0.75*roi.upper_energy;
    observed.energy_origin = FloatingPeak::EnergyType::ObservedInSpectrum;
    state.options.floating_peaks = { known, observed };

    const auto check = [&]( const RelActAutoGuiState &out, const string &when ){
      const string msg = when + (phone ? " (phone)" : "");
      BOOST_REQUIRE_EQUAL( out.options.rel_eff_curves.size(), size_t(2) );
      for( size_t i = 0; i < 2; ++i )
      {
        const vector<RelActCalcAuto::NucInputInfo> &nuclides = out.options.rel_eff_curves[i].nuclides;
        BOOST_REQUIRE_EQUAL( nuclides.size(), curve.nuclides.size() );
        for( size_t j = 0; j < nuclides.size(); ++j )
        {
          BOOST_CHECK_MESSAGE( (nuclides[j].min_rel_act == curve.nuclides[j].min_rel_act)
                               && (nuclides[j].max_rel_act == curve.nuclides[j].max_rel_act),
                               "Range of " << nuclides[j].name() << " of curve " << i << " changed " << msg );
        }
      }//for( loop over curves )

      BOOST_REQUIRE_EQUAL( out.options.floating_peaks.size(), size_t(2) );
      for( size_t i = 0; i < 2; ++i )
        BOOST_CHECK_MESSAGE( out.options.floating_peaks[i].energy_origin == state.options.floating_peaks[i].energy_origin,
                             "Energy type of floating peak " << i << " changed " << msg );
    };//check

    RelActAutoGuiState out = fixture.round_trip( state );
    fixture.m_gui->updateDuringRenderForFreePeakChange();
    fixture.m_gui->serialize( out );
    check( out, "when loading" );

    // What the "Close" button, and then the signal it causes, do
    AuxWindow *window = nullptr;
    for( Wt::WWidget *w = fixture.m_gui; w && !window; w = w->parent() )
      window = dynamic_cast<AuxWindow *>( w );
    BOOST_REQUIRE( window );
    fixture.m_gui->deSerializeWithUndo( state, "Test" );
    window->hide();
    InterSpec * const interspec = fixture.m_app->viewer();
    interspec->handleRelActAutoClose();
    const auto meas = interspec->measurment( SpecUtils::SpectrumType::Foreground );
    BOOST_REQUIRE( meas );
    const unique_ptr<RelActAutoGuiState> saved
                      = meas->getRelActAutoGuiState( interspec->displayedSamples( SpecUtils::SpectrumType::Foreground ) );
    BOOST_REQUIRE( saved );
    check( *saved, "when closing the tool" );
  }//for( const bool phone : { false, true } )
}//BOOST_AUTO_TEST_CASE( HiddenWidgetsAreStillUsed )


BOOST_AUTO_TEST_CASE( RangeOfOnlySourceIsKept )
{
  ToolFixture fixture;
  RelActAutoGuiState state = load_preset( "HPGe U (120-1001 keV).xml" );
  RelEffCurveInput &curve = state.options.rel_eff_curves[0];
  clear_constraints( curve );
  curve.nuclides.resize( 1 );
  curve.nuclides[0].max_rel_act = 5.0;
  const RelActAutoGuiState out = fixture.round_trip( state );
  BOOST_REQUIRE_EQUAL( out.options.rel_eff_curves[0].nuclides.size(), size_t(1) );
  BOOST_CHECK( !out.options.rel_eff_curves[0].nuclides[0].min_rel_act );
  BOOST_CHECK( out.options.rel_eff_curves[0].nuclides[0].max_rel_act == curve.nuclides[0].max_rel_act );
}//BOOST_AUTO_TEST_CASE( RangeOfOnlySourceIsKept )


BOOST_AUTO_TEST_CASE( FixedAgeIsNotRounded )
{
  ToolFixture fixture;
  RelActAutoGuiState state = load_preset( "HPGe Pu (120-780 keV).xml" );
  RelEffCurveInput &curve = state.options.rel_eff_curves[0];

  for( const double years : { 20.0, 1.2345, 0.5, 1250.0, 12345.678 } )
  {
    for( RelActCalcAuto::NucInputInfo &nuc : curve.nuclides )
    {
      nuc.age = years * PhysicalUnits::year;
      nuc.fit_age = false;
      nuc.fit_age_min.reset();
      nuc.fit_age_max.reset();
    }

    const RelActAutoGuiState out = fixture.round_trip( state );
    for( const RelActCalcAuto::NucInputInfo &nuc : out.options.rel_eff_curves[0].nuclides )
    {
      if( !PeakDef::ageSetNotAllowed( RelActCalcAuto::nuclide( nuc.source ) ) )
        BOOST_CHECK_CLOSE( nuc.age / PhysicalUnits::year, years, 1.0E-4 );
    }
  }//for( const double years : ... )

  // Ages that need no more digits still look the same
  curve.nuclides[0].age = 20.0 * PhysicalUnits::year;
  RelActAutoGuiNuclide * const widget = widgets_of<RelActAutoGuiNuclide>( fixture.m_gui ).at( 0 );
  widget->fromNucInputInfo( curve.nuclides[0] );
  BOOST_CHECK_EQUAL( widget->ageStr().toUTF8(), "20.00 y" );
}//BOOST_AUTO_TEST_CASE( FixedAgeIsNotRounded )


// Options the tool has no input for are used, and saved, as they were loaded
BOOST_AUTO_TEST_CASE( OptionsNotShownAreKept )
{
  ToolFixture fixture;
  RelActAutoGui * const gui = fixture.m_gui;

  RelActAutoGuiState state = load_preset( "HPGe U (120-1001 keV).xml" );
  state.description = "Some description";
  Options &options = state.options;
  options.random_sum_peaks = true;
  options.iodine_escape_peaks = true;
  options.model_lines_outside_roi_span = false;
  options.additional_br_min_yield_fraction = 0.1;
  options.fwhm_max_ratio_to_start = 1.5;
  options.fwhm_channel_floor_factor = 2.0;
  options.starting_fwhm_form = DetectorPeakResponse::ResolutionFnctForm::kSqrtPolynomial;
  options.starting_fwhm_coefficients = { 1.0f, 0.5f };
  options.roi_settings.continuum_switch_min_improvement = 5.0;

  // Two physical model curves, and then one that isnt
  const double g_cm2 = PhysicalUnits::g_per_cm2;
  RelEffCurveInput physical = options.rel_eff_curves[0];
  clear_constraints( physical );
  physical.rel_eff_eqn_type = RelActCalc::RelEffEqnForm::FramPhysicalModel;
  physical.rel_eff_eqn_order = 0;
  physical.phys_model_corr.corr_fcn = RelActCalc::PhysModelCorrFcn::None;
  physical.cascade_summing.enabled = true;
  physical.cascade_summing.fit_distance = false;
  physical.cascade_summing.distance = 5.0*PhysicalUnits::cm;
  physical.nuclides[0].starting_rel_act = 3.0;
  physical.nuclides[0].gammas_to_exclude = { 185.715 };
  const auto generic = make_shared<PhysicalModelShieldInput>();
  generic->atomic_number = 30.0;
  generic->fit_atomic_number = true;
  generic->lower_fit_atomic_number = 20.0;
  generic->upper_fit_atomic_number = 40.0;
  generic->fit_areal_density = true;
  generic->lower_fit_areal_density = 0.5*g_cm2;
  generic->upper_fit_areal_density = 4.0*g_cm2;
  const auto iron = make_shared<PhysicalModelShieldInput>();
  iron->material = custom_iron( 1.0, "Fe (iron)" );
  iron->areal_density = 2.5*g_cm2;
  iron->fit_areal_density = true;
  iron->lower_fit_areal_density = 2.0*g_cm2;
  iron->upper_fit_areal_density = 3.0*g_cm2;
  iron->ad_bias.use = true;
  iron->ad_bias.value = 0.25;
  physical.phys_model_self_atten = generic;
  physical.phys_model_external_atten = { iron };
  physical.name = "First";

  RelEffCurveInput plain = physical;
  plain.name = "Second";
  plain.cascade_summing = RelEffCurveInput::CascadeSummingInput{};

  RelEffCurveInput polynomial = options.rel_eff_curves[0];
  clear_constraints( polynomial );
  polynomial.name = "Third";
  polynomial.rel_eff_eqn_type = RelActCalc::RelEffEqnForm::LnY;
  polynomial.rel_eff_eqn_order = 9;
  polynomial.phys_model_self_atten = nullptr;
  polynomial.phys_model_external_atten.clear();
  options.rel_eff_curves = { physical, plain, polynomial };

  Options::ProfileTarget target;
  target.kind = Options::ProfileTarget::Kind::ActivityRatio;
  target.source = polynomial.nuclides[0].source;
  target.denominator = polynomial.nuclides[1].source;
  target.rel_eff_curve_index = target.denominator_curve_index = 2;
  options.profile_targets = { target };

  Options::OptionRule rule;
  rule.name = "Test rule";
  Options::OptionRule::Condition condition;
  condition.quantity = target;
  condition.lower = 0.5;
  rule.conditions = { condition };
  rule.random_sum_peaks = false;
  Options::OptionRule::CurveChange change;
  change.rel_eff_curve_index = 0;
  change.phys_model_corr_fcn = RelActCalc::PhysModelCorrFcn::Hoerl;
  rule.curve_changes = { change };
  options.option_rules = { rule };
  BOOST_REQUIRE_EQUAL( options.why_not_usable(), "" );

  const auto check_shield = [g_cm2]( const shared_ptr<const PhysicalModelShieldInput> &in,
                                     const shared_ptr<const PhysicalModelShieldInput> &out ){
    BOOST_REQUIRE( out );
    BOOST_CHECK_NO_THROW( out->check_valid() );
    BOOST_CHECK_EQUAL( out->fit_atomic_number, in->fit_atomic_number );
    BOOST_CHECK_CLOSE( out->lower_fit_atomic_number, in->lower_fit_atomic_number, 1.0E-4 );
    BOOST_CHECK_CLOSE( out->upper_fit_atomic_number, in->upper_fit_atomic_number, 1.0E-4 );
    BOOST_CHECK_EQUAL( out->fit_areal_density, in->fit_areal_density );
    BOOST_CHECK_CLOSE( out->lower_fit_areal_density/g_cm2, in->lower_fit_areal_density/g_cm2, 1.0E-4 );
    BOOST_CHECK_CLOSE( out->upper_fit_areal_density/g_cm2, in->upper_fit_areal_density/g_cm2, 1.0E-4 );
    BOOST_CHECK( out->ad_bias == in->ad_bias );
  };//check_shield

  const auto check = [&]( const RelActAutoGuiState &out ){
    const Options &o = out.options;
    BOOST_CHECK_EQUAL( out.description, state.description );
    BOOST_CHECK_EQUAL( o.random_sum_peaks, options.random_sum_peaks );
    BOOST_CHECK_EQUAL( o.iodine_escape_peaks, options.iodine_escape_peaks );
    BOOST_CHECK_EQUAL( o.model_lines_outside_roi_span, options.model_lines_outside_roi_span );
    BOOST_CHECK_EQUAL( o.additional_br_min_yield_fraction, options.additional_br_min_yield_fraction );
    BOOST_CHECK_EQUAL( o.fwhm_max_ratio_to_start, options.fwhm_max_ratio_to_start );
    BOOST_CHECK_EQUAL( o.fwhm_channel_floor_factor, options.fwhm_channel_floor_factor );
    BOOST_CHECK( o.starting_fwhm_form == options.starting_fwhm_form );
    BOOST_CHECK( o.starting_fwhm_coefficients == options.starting_fwhm_coefficients );
    BOOST_CHECK( o.roi_settings == options.roi_settings );
    BOOST_CHECK( o.profile_targets == options.profile_targets );
    BOOST_CHECK( o.option_rules == options.option_rules );
    BOOST_REQUIRE_EQUAL( o.rel_eff_curves.size(), options.rel_eff_curves.size() );
    for( size_t i = 0; i < o.rel_eff_curves.size(); ++i )
    {
      const RelEffCurveInput &in_curve = options.rel_eff_curves[i], &out_curve = o.rel_eff_curves[i];
      BOOST_CHECK_EQUAL( out_curve.rel_eff_eqn_order, in_curve.rel_eff_eqn_order );
      BOOST_CHECK( out_curve.cascade_summing == in_curve.cascade_summing );
      BOOST_CHECK( out_curve.nuclides[0].starting_rel_act == in_curve.nuclides[0].starting_rel_act );
      BOOST_CHECK( out_curve.nuclides[0].gammas_to_exclude == in_curve.nuclides[0].gammas_to_exclude );
      BOOST_REQUIRE_EQUAL( out_curve.phys_model_external_atten.size(), in_curve.phys_model_external_atten.size() );
      BOOST_CHECK_EQUAL( !out_curve.phys_model_self_atten, !in_curve.phys_model_self_atten );
      if( in_curve.phys_model_self_atten )
        check_shield( in_curve.phys_model_self_atten, out_curve.phys_model_self_atten );
      for( size_t j = 0; j < in_curve.phys_model_external_atten.size(); ++j )
        check_shield( in_curve.phys_model_external_atten[j], out_curve.phys_model_external_atten[j] );
    }//for( loop over curves )
    BOOST_CHECK_EQUAL( o.why_not_usable(), "" );
  };//check

  RelActAutoGuiState out = fixture.round_trip( state );
  check( out );
  out = fixture.round_trip( out ); //as when undoing a change
  check( out );

  // The limits of a shield are not shown, so there is a way to be rid of them
  RelEffShieldWidget * const shield = gui->addNew<RelEffShieldWidget>( RelEffShieldWidget::ShieldType::ExternalAtten );
  RelEffShieldState shield_state;
  shield_state.setStateFromFitInput( *iron );
  shield->setState( shield_state );
  check_shield( iron, shield->fitInput() );
  Wt::WCheckBox *fit_thickness = nullptr;
  for( Wt::WCheckBox * const cb : widgets_of<Wt::WCheckBox>( shield ) )
    fit_thickness = (!fit_thickness && (cb->text().toUTF8() == "Fit")) ? cb : fit_thickness;
  BOOST_REQUIRE( fit_thickness && fit_thickness->isChecked() );
  fit_thickness->setUnChecked();
  fit_thickness->unChecked().emit();
  fit_thickness->setChecked();
  fit_thickness->checked().emit();
  BOOST_REQUIRE( shield->fitInput() && shield->fitInput()->fit_areal_density );
  BOOST_CHECK_EQUAL( shield->fitInput()->upper_fit_areal_density, 0.0 );
  gui->removeWidget( shield );

  // The indexes of curves in the options are still right when a curve is removed
  const vector<RelActAutoGuiRelEffOptions *> curves = widgets_of<RelActAutoGuiRelEffOptions>( gui );
  BOOST_REQUIRE_EQUAL( curves.size(), size_t(3) );
  curves[0]->delRelEffCurve().emit( curves[0] );
  gui->serialize( out );
  BOOST_REQUIRE_EQUAL( out.options.rel_eff_curves.size(), size_t(2) );
  BOOST_REQUIRE_EQUAL( out.options.profile_targets.size(), size_t(1) );
  BOOST_CHECK_EQUAL( out.options.profile_targets[0].rel_eff_curve_index, size_t(1) );
  BOOST_CHECK_EQUAL( out.options.profile_targets[0].denominator_curve_index, size_t(1) );
  BOOST_REQUIRE_EQUAL( out.options.option_rules.size(), size_t(1) );
  BOOST_CHECK_EQUAL( out.options.option_rules[0].conditions.at(0).quantity.rel_eff_curve_index, size_t(1) );
  BOOST_CHECK( out.options.option_rules[0].curve_changes.empty() );
  BOOST_CHECK_EQUAL( out.options.why_not_usable(), "" );

  // The user can not see the profile that was asked for, so removing its nuclide must not stop the fit from running
  for( RelActAutoGuiNuclide * const nuc : widgets_of<RelActAutoGuiNuclide>( gui ) )
  {
    if( nuc->source() == target.source )
      gui->handleRemoveNuclide( nuc );
  }
  gui->serialize( out );
  BOOST_CHECK( out.options.profile_targets.empty() );
  BOOST_CHECK_EQUAL( out.options.why_not_usable(), "" );

  // None of it stays for the next configuration
  const RelActAutoGuiState other = load_preset( "HPGe U (120-1001 keV).xml" );
  out = fixture.round_trip( other );
  BOOST_CHECK_EQUAL( out.description, other.description );
  BOOST_CHECK( !out.options.random_sum_peaks && !out.options.iodine_escape_peaks );
  BOOST_CHECK( out.options.model_lines_outside_roi_span );
  BOOST_CHECK( out.options.option_rules.empty() && out.options.profile_targets.empty() );
  for( const RelEffCurveInput &curve : out.options.rel_eff_curves )
  {
    BOOST_CHECK( !curve.cascade_summing.enabled );
    BOOST_CHECK( !curve.nuclides[0].starting_rel_act && curve.nuclides[0].gammas_to_exclude.empty() );
  }

  // Or for the blank entry of the list
  fixture.round_trip( state );
  Wt::WComboBox *presets = nullptr;
  for( Wt::WComboBox * const combo : widgets_of<Wt::WComboBox>( gui ) )
  {
    for( int i = 0; !presets && (i < combo->count()); ++i )
      presets = (combo->itemText( i ).toUTF8().find( "HPGe multiple U" ) != string::npos) ? combo : nullptr;
  }
  BOOST_REQUIRE( presets );
  gui->showLoadedStateAsCustom();
  presets->setCurrentIndex( 0 );
  gui->handlePresetChange();
  gui->serialize( out );
  BOOST_REQUIRE_EQUAL( out.options.rel_eff_curves.size(), size_t(1) );
  BOOST_CHECK( out.options.rel_eff_curves[0].nuclides.empty() );
  BOOST_CHECK( !out.options.rel_eff_curves[0].cascade_summing.enabled );
  BOOST_CHECK( !out.options.random_sum_peaks && out.options.option_rules.empty() && out.description.empty() );
}//BOOST_AUTO_TEST_CASE( OptionsNotShownAreKept )


// Sharing the external shielding is only for the physical model curves; the others cant have any
BOOST_AUTO_TEST_CASE( SharedShieldingIsForPhysicalModelOnly )
{
  ToolFixture fixture;
  RelActAutoGuiState state = load_preset( "HPGe U (120-1001 keV).xml" );
  RelEffCurveInput curve = state.options.rel_eff_curves[0];
  clear_constraints( curve );
  RelEffCurveInput physical = curve;
  physical.rel_eff_eqn_type = RelActCalc::RelEffEqnForm::FramPhysicalModel;
  physical.rel_eff_eqn_order = 0;
  physical.phys_model_external_atten = { fixed_shield( custom_iron( 1.0, "Fe (iron)" ), 2.0 ) };
  curve.rel_eff_eqn_type = RelActCalc::RelEffEqnForm::LnY;
  curve.rel_eff_eqn_order = 3;
  curve.phys_model_self_atten = nullptr;
  curve.phys_model_external_atten.clear();
  state.options.rel_eff_curves = { physical, physical, curve };
  state.options.rel_eff_curves[1].name = "Second";
  state.options.rel_eff_curves[2].name = "Third";
  state.options.same_external_shielding_for_all_rel_eff_curves = true;

  const RelActAutoGuiState out = fixture.round_trip( state );
  BOOST_CHECK( out.options.same_external_shielding_for_all_rel_eff_curves );
  BOOST_CHECK_EQUAL( out.options.rel_eff_curves[0].phys_model_external_atten.size(), size_t(1) );
  BOOST_CHECK_EQUAL( out.options.rel_eff_curves[1].phys_model_external_atten.size(), size_t(1) );
  BOOST_CHECK( out.options.rel_eff_curves[2].phys_model_external_atten.empty() );
}//BOOST_AUTO_TEST_CASE( SharedShieldingIsForPhysicalModelOnly )


// A configuration without a shield must not keep a generic shield of the configuration before it
BOOST_AUTO_TEST_CASE( GenericShieldIsReset )
{
  ToolFixture fixture;
  RelActAutoGuiState state = load_preset( "HPGe U (120-1001 keV).xml" );
  state.options.rel_eff_curves.resize( 1 );
  RelEffCurveInput &curve = state.options.rel_eff_curves[0];
  curve.rel_eff_eqn_type = RelActCalc::RelEffEqnForm::FramPhysicalModel;
  curve.rel_eff_eqn_order = 0;

  const auto generic = make_shared<PhysicalModelShieldInput>();
  generic->atomic_number = 82.0;
  generic->fit_areal_density = true;
  curve.phys_model_self_atten = generic;
  curve.phys_model_external_atten = { generic };
  RelActAutoGuiState out = fixture.round_trip( state );
  BOOST_CHECK( out.options.rel_eff_curves[0].phys_model_self_atten );
  BOOST_CHECK_EQUAL( out.options.rel_eff_curves[0].phys_model_external_atten.size(), size_t(1) );

  curve.phys_model_self_atten = nullptr;
  curve.phys_model_external_atten.clear();
  out = fixture.round_trip( state );
  BOOST_CHECK( !out.options.rel_eff_curves[0].phys_model_self_atten );
  BOOST_CHECK( out.options.rel_eff_curves[0].phys_model_external_atten.empty() );
}//BOOST_AUTO_TEST_CASE( GenericShieldIsReset )


// Isotopics from peaks: changing only a shield is a change to be saved, and undone
BOOST_AUTO_TEST_CASE( ManualToolShieldEditIsSaved )
{
  ToolFixture fixture;
  InterSpec * const interspec = fixture.m_app->viewer();

  const auto tool_state = []( RelActManualGui * const gui ) -> shared_ptr<RelActManualGui::GuiState> {
    rapidxml::xml_document<char> doc;
    const auto state = make_shared<RelActManualGui::GuiState>();
    state->deSerialize( gui->serialize( &doc ) );
    return state;
  };//tool_state

  RelActManualGui *gui = interspec->relActManualWidget( true );
  BOOST_REQUIRE( gui );
  {// Begin select the physical model
    RelActManualGui::GuiState state;
    rapidxml::xml_document<char> doc, new_doc;
    state.deSerialize( gui->serialize( &doc ) );
    state.m_relEffEqnFormIndex = RelActCalc::RelEffEqnForm::FramPhysicalModel;
    gui->deSerialize( state.serialize( &new_doc ) );
  }// End select the physical model

  render_tool( gui );
  gui->markStateSaved();
  BOOST_REQUIRE( !gui->stateNeedsSaving() );
  BOOST_REQUIRE( !tool_state( gui )->m_selfAttenShield );

  const auto edit_shield = [&]( const bool material, const string &thickness ){
    vector<RelEffShieldWidget *> shields = widgets_of<RelEffShieldWidget>( gui );
    BOOST_REQUIRE_EQUAL( shields.size(), size_t(2) );
    RelEffShieldState shield;
    shield.materialSelected = material;
    shield.material = "Fe (iron)";
    shield.thickness = thickness;
    shield.fitThickness = shield.fitAtomicNumber = shield.fitArealDensity = false;
    shield.atomicNumber = 26.0;
    shield.arealDensity = 1.0;
    shields[0]->setState( shield );
    shields[0]->changed().emit(); //what the inputs of the shield do
    render_tool( gui );
  };//edit_shield

  edit_shield( true, "2 cm" );
  BOOST_REQUIRE_MESSAGE( gui->stateNeedsSaving(), "The shield would not be saved" );

  UndoRedoManager * const undo = UndoRedoManager::instance();
  BOOST_REQUIRE( undo );
  edit_shield( false, "" );
  BOOST_REQUIRE( tool_state( gui )->m_selfAttenShield );
  BOOST_CHECK( !tool_state( gui )->m_selfAttenShield->materialSelected );
  undo->executeUndo();
  render_tool( gui );
  BOOST_REQUIRE( tool_state( gui )->m_selfAttenShield );
  BOOST_CHECK( tool_state( gui )->m_selfAttenShield->materialSelected );
  BOOST_CHECK_EQUAL( tool_state( gui )->m_selfAttenShield->thickness, "2 cm" );
  undo->executeRedo();
  render_tool( gui );
  BOOST_CHECK( !tool_state( gui )->m_selfAttenShield->materialSelected );
  undo->executeUndo();
  undo->executeUndo();
  render_tool( gui );
  BOOST_CHECK_MESSAGE( !tool_state( gui )->m_selfAttenShield, "Undo did not remove the shield" );
  undo->executeRedo();
  render_tool( gui );

  interspec->handleRelActManualClose();
  gui = interspec->relActManualWidget( true );
  BOOST_REQUIRE( gui );
  const shared_ptr<RelActManualGui::GuiState> reopened = tool_state( gui );
  BOOST_REQUIRE_MESSAGE( reopened->m_selfAttenShield, "The shield was not saved when closing the tool" );
  BOOST_CHECK_EQUAL( reopened->m_selfAttenShield->material, "Fe (iron)" );
  BOOST_CHECK_EQUAL( reopened->m_selfAttenShield->thickness, "2 cm" );

  // A choice this version does not know is refused, as for the other options, and not taken to be "50%"
  rapidxml::xml_document<char> doc;
  rapidxml::xml_node<char> * const node = gui->serialize( &doc );
  rapidxml::xml_node<char> * const uncert = node->first_node( "AddUncertainty" );
  BOOST_REQUIRE( uncert );
  for( const char * const value : { "SomeNewOption", "NumAddUncert", "" } )
  {
    uncert->value( value, strlen( value ) );
    RelActManualGui::GuiState state;
    BOOST_CHECK_THROW( state.deSerialize( node ), std::exception );
  }
  for( int i = 0; i < static_cast<int>(RelActManualGui::AddUncert::NumAddUncert); ++i )
  {
    const char * const value = RelActManualGui::to_str( RelActManualGui::AddUncert(i) );
    uncert->value( value, strlen( value ) );
    RelActManualGui::GuiState state;
    BOOST_REQUIRE_NO_THROW( state.deSerialize( node ) );
    BOOST_CHECK_EQUAL( static_cast<int>(state.m_addUncertIndex), i );
  }
}//BOOST_AUTO_TEST_CASE( ManualToolShieldEditIsSaved )


// Numbers of a saved setup of Isotopics from peaks that can not be read must be refused, and not be read as another number
BOOST_AUTO_TEST_CASE( ManualToolInvalidNumbersAreRefused )
{
  set_data_dir();

  RelActManualGui::GuiState state;
  state.m_relEffEqnFormIndex = RelActCalc::RelEffEqnForm::LnX;
  state.m_relEffEqnOrderIndex = 3;
  state.m_nucDataSrcIndex = RelActCalcManual::PeakCsvInput::NucDataSrc::SandiaDecay;
  state.m_matchToleranceValue = 0.5f;
  state.m_addUncertIndex = RelActManualGui::AddUncert::StatOnly;
  state.nucAge["U235"] = 30.0*PhysicalUnits::year;
  rapidxml::xml_document<char> doc;
  state.serialize( &doc );
  string xml;
  rapidxml::print( std::back_inserter(xml), doc, rapidxml::print_no_indenting );

  const auto read = [&xml]( const string &name, const string &value ) -> RelActManualGui::GuiState {
    string text = xml;
    const size_t start = text.find( "<" + name + ">" ) + name.size() + 2, end = text.find( "</" + name + ">" );
    BOOST_REQUIRE( (end != string::npos) && (start < end) );
    text.replace( start, end - start, value );
    rapidxml::xml_document<char> new_doc;
    new_doc.parse<rapidxml::parse_trim_whitespace>( &(text[0]) );
    RelActManualGui::GuiState answer;
    answer.deSerialize( new_doc.first_node() );
    return answer;
  };//read

  BOOST_CHECK_EQUAL( read( "RelEffEqnOrder", "2" ).m_relEffEqnOrderIndex, 2 );
  BOOST_CHECK_CLOSE( read( "MatchTolerance", "0.25" ).m_matchToleranceValue, 0.25f, 1.0E-4 );
  BOOST_CHECK_CLOSE( read( "Age", "1.5E8" ).nucAge["U235"], 1.5E8, 1.0E-6 );
  for( const string bad : { "1,5", "1x", "abc" } )
  {
    BOOST_CHECK_THROW( read( "RelEffEqnOrder", bad ), std::exception );
    BOOST_CHECK_THROW( read( "MatchTolerance", bad ), std::exception );
    BOOST_CHECK_THROW( read( "Age", bad ), std::exception );
  }
}//BOOST_AUTO_TEST_CASE( ManualToolInvalidNumbersAreRefused )


// The additional uncertainty is used, and saved, as it is in the configuration, also if it is not one of the choices in the tool
BOOST_AUTO_TEST_CASE( AdditionalUncertIsKept )
{
  ToolFixture fixture;
  RelActAutoGuiState state = load_preset( "HPGe U (120-1001 keV).xml" );
  for( const double uncert : { 0.0, 0.0001, 0.001, 0.01, 0.05, 0.1, 0.25, 0.5, 0.75, 1.0, 0.03, 0.02, 0.15, 0.005 } )
  {
    state.options.additional_br_uncert = uncert;
    const RelActAutoGuiState out = fixture.round_trip( state );
    BOOST_CHECK_MESSAGE( fabs( out.options.additional_br_uncert - uncert ) < 1.0E-6,
                         "An additional uncertainty of " << uncert << " became " << out.options.additional_br_uncert );

    // The one that is not a choice otherwise is shown as one, but only while it is used
    vector<string> choices;
    for( Wt::WComboBox * const combo : widgets_of<Wt::WComboBox>( fixture.m_gui ) )
    {
      if( combo->findText( "0.01%" ) < 0 )
        continue;
      for( int i = 0; i < combo->count(); ++i )
        choices.push_back( combo->itemText( i ).toUTF8() );
      if( uncert > 0.0 )
        BOOST_CHECK_EQUAL( combo->currentText().toUTF8(), SpecUtils::printCompact( 100.0*uncert, 4 ) + "%" );
    }
    const bool is_extra = ((uncert == 0.03) || (uncert == 0.02) || (uncert == 0.15) || (uncert == 0.005));
    BOOST_CHECK_EQUAL( choices.size(), size_t(is_extra ? 11 : 10) );
  }//for( loop over uncertainties )
}//BOOST_AUTO_TEST_CASE( AdditionalUncertIsKept )


// Not fitting the energy calibration hides the "True Energy" choice of floating peaks, but must not change it
BOOST_AUTO_TEST_CASE( TrueEnergyIsKeptWithoutEnergyCal )
{
  ToolFixture fixture;
  RelActAutoGuiState state = load_preset( "HPGe U (120-1001 keV).xml" );
  const RelActCalcAuto::RoiRange &roi = *std::max_element( begin(state.options.rois), end(state.options.rois),
    []( const RelActCalcAuto::RoiRange &lhs, const RelActCalcAuto::RoiRange &rhs ){
      return (lhs.upper_energy - lhs.lower_energy) < (rhs.upper_energy - rhs.lower_energy);
  } );
  FloatingPeak known, observed;
  known.energy = 0.5*(roi.lower_energy + roi.upper_energy);
  known.energy_origin = FloatingPeak::EnergyType::Known;
  observed.energy = 0.25*roi.lower_energy + 0.75*roi.upper_energy;
  observed.energy_origin = FloatingPeak::EnergyType::ObservedInSpectrum;
  state.options.floating_peaks = { known, observed };

  for( const RelActCalcAuto::EnergyCalFitType type : { RelActCalcAuto::EnergyCalFitType::LinearFit, RelActCalcAuto::EnergyCalFitType::NoFit } )
  {
    state.options.energy_cal_type = type;
    fixture.round_trip( state );
    fixture.m_gui->updateDuringRenderForFreePeakChange();
    RelActAutoGuiState saved;
    fixture.m_gui->serialize( saved );
    BOOST_REQUIRE( saved.options.energy_cal_type == type );
    BOOST_REQUIRE_EQUAL( saved.options.floating_peaks.size(), size_t(2) );

    // What is saved is loaded again, and then the energy calibration is fit
    saved.options.energy_cal_type = RelActCalcAuto::EnergyCalFitType::LinearFit;
    fixture.round_trip( saved );
    fixture.m_gui->updateDuringRenderForFreePeakChange();
    RelActAutoGuiState out;
    fixture.m_gui->serialize( out );
    BOOST_REQUIRE_EQUAL( out.options.floating_peaks.size(), size_t(2) );
    for( size_t i = 0; i < 2; ++i )
      BOOST_CHECK_MESSAGE( out.options.floating_peaks[i].energy_origin == state.options.floating_peaks[i].energy_origin,
                           "Energy type of floating peak " << i << " changed, when saved with the energy calibration set to "
                           << RelActCalcAuto::to_str( type ) );
  }//for( loop over energy calibration types )
}//BOOST_AUTO_TEST_CASE( TrueEnergyIsKeptWithoutEnergyCal )


// Isotopics from peaks: a calculation that was started before the areal density of a shield was changed must not put its
//  areal density in the atomic number input.  Calculations are not canceled when an input changes, so this can happen.
BOOST_AUTO_TEST_CASE( ManualToolResultOfEarlierInput )
{
  ToolFixture fixture;
  RelActManualGui * const gui = fixture.m_app->viewer()->relActManualWidget( true );
  BOOST_REQUIRE( gui );
  {// Begin select the physical model
    RelActManualGui::GuiState state;
    rapidxml::xml_document<char> doc, new_doc;
    state.deSerialize( gui->serialize( &doc ) );
    state.m_relEffEqnFormIndex = RelActCalc::RelEffEqnForm::FramPhysicalModel;
    gui->deSerialize( state.serialize( &new_doc ) );
  }// End select the physical model
  render_tool( gui );

  const auto set_areal_density = [&]( const double g_cm2 ) -> RelEffShieldWidget * {
    const vector<RelEffShieldWidget *> shields = widgets_of<RelEffShieldWidget>( gui );
    BOOST_REQUIRE_EQUAL( shields.size(), size_t(2) );
    RelEffShieldState shield;
    shield.materialSelected = false;
    shield.fitThickness = shield.fitAtomicNumber = shield.fitArealDensity = false;
    shield.atomicNumber = 26.0;
    shield.arealDensity = g_cm2;
    shields[0]->setState( shield );
    return shields[0];
  };//set_areal_density

  // A result for an areal density of 5 g/cm2
  RelEffShieldWidget *shield = set_areal_density( 5.0 );
  RelActCalcManual::RelEffInput input;
  input.eqn_form = RelActCalc::RelEffEqnForm::FramPhysicalModel;
  input.eqn_order = 0;
  input.use_ceres_to_fit_eqn = true;
  input.phys_model_use_hoerl = false;
  input.phys_model_self_atten = shield->fitInput();
  BOOST_REQUIRE( input.phys_model_self_atten );
  BOOST_REQUIRE_CLOSE( input.phys_model_self_atten->areal_density, 5.0*PhysicalUnits::g_per_cm2, 1.0E-4 );
  const auto detector = make_shared<DetectorPeakResponse>();
  detector->fromExpOfLogPowerSeries( {0.0f, 0.0f}, {}, 100*PhysicalUnits::cm, 5*PhysicalUnits::cm, PhysicalUnits::keV, 0,
                                     3000*PhysicalUnits::keV, DetectorPeakResponse::EffGeometryType::FarFieldAbsolute );
  input.phys_model_detector = detector;
  for( const pair<double,double> &line : vector<pair<double,double>>{ {344.28,0.266}, {778.90,0.130}, {964.08,0.145}, {1408.01,0.208} } )
  {
    RelActCalcManual::GenericPeakInfo peak;
    peak.m_energy = peak.m_mean = line.first;
    peak.m_fwhm = 2.0;
    peak.m_counts = 1.0E4 * line.second;
    peak.m_counts_uncert = sqrt( peak.m_counts );
    peak.m_base_rel_eff_uncert = 0.0;
    peak.m_source_gammas.emplace_back( line.second, "Eu152" );
    input.peaks.push_back( peak );
  }
  const auto solution = make_shared<RelActCalcManual::RelEffSolution>( RelActCalcManual::solve_relative_efficiency( input ) );
  BOOST_REQUIRE_MESSAGE( solution->m_status == RelActCalcManual::ManualSolutionStatus::Success, solution->m_error_message );
  show_result( gui, solution );
  BOOST_CHECK_CLOSE( shield->atomicNumber(), 26.0, 1.0E-4 );
  BOOST_CHECK_CLOSE( shield->arealDensity(), 5.0, 1.0E-4 );

  // The areal density is changed before the result is there
  shield = set_areal_density( 20.0 );
  BOOST_REQUIRE_CLOSE( shield->arealDensity(), 20.0, 1.0E-4 );
  show_result( gui, solution );
  BOOST_CHECK_CLOSE( shield->atomicNumber(), 26.0, 1.0E-4 );
}//BOOST_AUTO_TEST_CASE( ManualToolResultOfEarlierInput )


// A widget, like the row of a removed nuclide, is deleted a little after it was removed; the session can end before that.
//  (Last, as without a fix this ends the test program.)
BOOST_AUTO_TEST_CASE( SessionEndsAfterRemovingWidget )
{
  ToolFixture fixture;
  Wt::WContainerWidget * const parent = fixture.m_app->root()->addNew<Wt::WContainerWidget>();
  Wt::WContainerWidget * const child = parent->addNew<Wt::WContainerWidget>();
  child->addNew<Wt::WPushButton>( "A button" )->clicked().connect( [](){} );
  const Wt::Core::observing_ptr<Wt::WContainerWidget> watch( child );

  WidgetUtils::removeWidgetLater( child );
  BOOST_CHECK( watch ); //not deleted right away, as this can be called from a signal of the widget
  BOOST_CHECK_EQUAL( parent->count(), 0 );

  fixture.m_update_lock.reset();
  fixture.m_env.reset();
  BOOST_CHECK( !watch );
}//BOOST_AUTO_TEST_CASE( SessionEndsAfterRemovingWidget )
