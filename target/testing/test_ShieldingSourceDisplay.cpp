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

/** Tests that the Activity/Shielding Fit tool's model can still be fit, saved, and opened again, when the peaks and the
 model do not match up: peaks of a nuclide that others share the age of are removed, a peak is predicted to have no counts,
 a model can not be loaded, etc.
 */

#include "InterSpec_config.h"

#include <new>
#include <cmath>
#include <atomic>
#include <chrono>
#include <regex>
#include <limits>
#include <memory>
#include <tuple>
#include <string>
#include <thread>
#include <vector>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <algorithm>

#if( defined(__APPLE__) )
#include <malloc/malloc.h>
#elif( defined(__linux__) )
#include <malloc.h>
#endif

#include <Wt/WComboBox.h>
#include <Wt/WLineEdit.h>
#include <Wt/WPushButton.h>
#include <Wt/WApplication.h>
#include <Wt/WContainerWidget.h>
#include <Wt/Test/WTestEnvironment.h>

#ifdef _WIN32
#include "winsock2.h"
#include "Windows.h"
#endif

#define BOOST_TEST_MODULE ShieldingSourceDisplay_suite
#include <boost/test/included/unit_test.hpp>

#include "rapidxml/rapidxml.hpp"
#include "rapidxml/rapidxml_print.hpp"

#include "SandiaDecay/SandiaDecay.h"

#include "SpecUtils/SpecFile.h"
#include "SpecUtils/Filesystem.h"
#include "SpecUtils/StringAlgo.h"
#include "SpecUtils/EnergyCalibration.h"

#include "InterSpec/PeakDef.h"
#include "InterSpec/SpecMeas.h"
#include "InterSpec/InterSpec.h"
#include "InterSpec/PeakModel.h"
#include "InterSpec/MaterialDB.h"
#include "InterSpec/InterSpecApp.h"
#include "InterSpec/BatchActivity.h"
#include "InterSpec/InjaLogDialog.h"
#include "InterSpec/InterSpecUser.h"
#include "InterSpec/PhysicalUnits.h"
#include "InterSpec/ShieldingSelect.h"
#include "InterSpec/UndoRedoManager.h"
#include "InterSpec/UserPreferences.h"
#include "InterSpec/UndoRedoManager.h"
#include "InterSpec/DecayDataBaseServer.h"
#include "InterSpec/DetectorPeakResponse.h"
#include "InterSpec/GammaInteractionCalc.h"
#include "InterSpec/ShieldingSourceFitCalc.h"
#include "InterSpec/ShieldingSourceDisplay.h"

using namespace std;

using ShieldingSourceFitCalc::SourceFitDef;
using ShieldingSourceFitCalc::ShieldingInfo;
using ShieldingSourceFitCalc::ModelSourceType;
typedef ShieldingSourceDisplay::ShieldingSourceDisplayState DisplayState;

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


const SandiaDecay::Nuclide *nuclide( const string &name )
{
  set_data_dir();
  const SandiaDecay::Nuclide * const nuc = DecayDataBaseServer::database()->nuclide( name );
  BOOST_REQUIRE_MESSAGE( nuc, "No nuclide '" << name << "'" );
  return nuc;
}


/** A peak marked to be used in the fit. */
PeakDef make_peak( const string &nuc_name, const double energy )
{
  PeakDef peak( energy, 1.0, 1.0E4 );
  peak.setPeakAreaUncert( 100.0 );
  peak.continuum()->setRange( energy - 6.0, energy + 6.0 );
  peak.continuum()->setType( PeakContinuum::OffsetType::Linear );

  const SandiaDecay::Nuclide * const nuc = nuclide( nuc_name );
  size_t transition_index = 0;
  const SandiaDecay::Transition *transition = nullptr;
  PeakDef::SourceGammaType gamma_type = PeakDef::SourceGammaType::NormalGamma;
  PeakDef::findNearestPhotopeak( nuc, energy, 0.5, false, -1.0, transition, transition_index, gamma_type );
  BOOST_REQUIRE_MESSAGE( transition, "No gamma of " << nuc->symbol << " near " << energy << " keV" );

  peak.setNuclearTransition( nuc, transition, static_cast<int>(transition_index), gamma_type );
  peak.useForShieldingSourceFit( true );
  return peak;
}//make_peak(...)


/** The spectrum of some uranium, with a detector response, but without peaks or a saved model. */
shared_ptr<SpecMeas> uranium_spectrum()
{
  const string path = SpecUtils::append_path( g_test_file_dir, "../analysis_tests/u238_u235_1kg.n42" );
  SpecMeas orig;
  BOOST_REQUIRE_MESSAGE( orig.load_file( path, SpecUtils::ParserType::Auto ), "Could not load '" << path << "'" );

  auto meas = make_shared<SpecMeas>();
  static_cast<SpecUtils::SpecFile &>( *meas ) = static_cast<const SpecUtils::SpecFile &>( orig );

  auto detector = make_shared<DetectorPeakResponse>();
  detector->fromExpOfLogPowerSeries( {0.0f, 0.0f}, {}, 100*PhysicalUnits::cm, 5*PhysicalUnits::cm,
                                     PhysicalUnits::keV, 0, 3000*PhysicalUnits::keV,
                                     DetectorPeakResponse::EffGeometryType::FarFieldAbsolute );
  meas->setDetector( detector );
  return meas;
}//uranium_spectrum()


/** A session showing the uranium spectrum, with the given peaks, and the (new) Activity/Shielding Fit tool open. */
class ToolFixture
{
public:
  unique_ptr<Wt::Test::WTestEnvironment> m_env;
  InterSpecApp *m_app = nullptr;
  unique_ptr<Wt::WApplication::UpdateLock> m_update_lock;
  InterSpec *m_interspec = nullptr;
  shared_ptr<PeakModel> m_peaks;
  ShieldingSourceDisplay *m_gui = nullptr;
  SourceFitModel *m_sources = nullptr;

  explicit ToolFixture( const vector<PeakDef> &peaks, const bool phone = false )
  {
    set_data_dir();
    const string app_root = SpecUtils::append_path( InterSpec::staticDataDirectory(), ".." );
    m_env.reset( new Wt::Test::WTestEnvironment( "", "", Wt::EntryPointType::Application ) );
    m_env->setAppRoot( SpecUtils::lexically_normalize_path( app_root ) );
    if( phone )
      m_env->setParameterMap( { {"isphone", {"1"}} } );
    m_app = new InterSpecApp( *m_env );
    m_update_lock.reset( new Wt::WApplication::UpdateLock( m_app ) );
    m_interspec = m_app->viewer();
    BOOST_REQUIRE( m_interspec );
    UserPreferences::setPreferenceValue<bool>( "AutoSaveSpectraToDb", false, m_interspec );

    const shared_ptr<SpecMeas> meas = uranium_spectrum();
    m_interspec->setSpectrum( meas, { *begin(meas->sample_numbers()) }, SpecUtils::SpectrumType::Foreground, {} );

    m_peaks = m_interspec->peakModel();
    BOOST_REQUIRE( m_peaks );
    BOOST_REQUIRE_EQUAL( m_peaks->npeaks(), 0 );
    m_peaks->addPeaks( peaks );

    m_gui = m_interspec->shieldingSourceFit();
    BOOST_REQUIRE( m_gui );
    m_sources = m_gui->sourceFitModel();
    BOOST_REQUIRE( m_sources );
  }

  ~ToolFixture()
  {
    m_update_lock.reset();
    m_env.reset();
  }

  string displayed_age( const SandiaDecay::Nuclide * const nuc ) const
  {
    return Wt::asString( m_sources->data( m_sources->index( nuc, SourceFitModel::kAge ) ) ).toUTF8();
  }

  /** The model in the tool, with a copy of its configuration that can be changed. */
  pair<DisplayState,shared_ptr<GammaInteractionCalc::ShieldSourceConfig>> state()
  {
    DisplayState answer = m_gui->serialize( false );
    auto config = make_shared<GammaInteractionCalc::ShieldSourceConfig>( *answer.config );
    answer.config = config;
    return { answer, config };
  }
};//class ToolFixture


template<class T> void find_widgets( Wt::WWidget * const parent, vector<T *> &found )
{
  if( T * const w = dynamic_cast<T *>( parent ) )
    found.push_back( w );
  for( Wt::WWidget * const child : parent->children() )
    find_widgets( child, found );
}


string to_xml( const DisplayState &state )
{
  rapidxml::xml_document<char> doc;
  state.serialize( &doc );
  string xml;
  rapidxml::print( std::back_inserter(xml), doc, rapidxml::print_no_indenting );
  return xml;
}


DisplayState from_xml( string xml )
{
  rapidxml::xml_document<char> doc;
  doc.parse<rapidxml::parse_trim_whitespace>( &(xml[0]) );
  DisplayState state;
  BOOST_REQUIRE_NO_THROW( state.deSerialize( doc.first_node() ) );
  return state;
}


SourceFitDef point_source( const string &name, const double age, const SandiaDecay::Nuclide * const age_definer = nullptr )
{
  SourceFitDef src;
  src.nuclide = nuclide( name );
  src.activity = 1.0*PhysicalUnits::microCi;
  src.fitActivity = true;
  src.age = age;
  src.fitAge = false;
  src.ageDefiningNuc = age_definer;
  src.sourceType = ModelSourceType::Point;
  return src;
}


ShieldingInfo sphere( const string &material, const double thickness )
{
  ShieldingInfo info;
  info.m_geometry = GammaInteractionCalc::GeometryType::Spherical;
  info.m_isGenericMaterial = false;
  info.m_forFitting = true;
  info.m_material = MaterialDB::materialFromNameOrFormula( material, DecayDataBaseServer::database() );
  BOOST_REQUIRE_MESSAGE( info.m_material, "No material '" << material << "'" );
  info.m_dimensions[0] = thickness;
  info.m_dimensions[1] = info.m_dimensions[2] = 0.0;
  info.m_fitDimensions[0] = info.m_fitDimensions[1] = info.m_fitDimensions[2] = false;
  return info;
}

const Wt::WFlags<ShieldingSourceDisplay::DeserializeOptions> ns_keep_peaks{};
}//namespace


/** The nuclides of an element share the age of one of them; removing the last used peak of that one must leave a model that
 works, with the age that was shown. */
BOOST_AUTO_TEST_CASE( RemovingAgeDefiningNuclide )
{
  const SandiaDecay::Nuclide * const u235 = nuclide( "U235" );
  const SandiaDecay::Nuclide * const u238 = nuclide( "U238" );

  const auto peak_row = []( const ToolFixture &fixture, const SandiaDecay::Nuclide * const nuc, const bool used ) -> int {
    for( int row = 0; row < fixture.m_peaks->rowCount(); ++row )
    {
      const PeakDef &peak = fixture.m_peaks->peak( static_cast<size_t>(row) );
      if( (peak.parentNuclide() == nuc) && (peak.useForShieldingSourceFit() == used) )
        return row;
    }
    BOOST_REQUIRE_MESSAGE( false, "No such peak of " << nuc->symbol );
    return -1;
  };

  for( const auto &[delete_peak, has_unused] : { make_pair(true,false), make_pair(false,false), make_pair(true,true) } )
  {
    BOOST_TEST_CONTEXT( (delete_peak ? "Deleting" : "Un-ticking") << " the peak"
                        << (has_unused ? ", with an un-ticked one left" : "") )
    {
      vector<PeakDef> peaks{ make_peak("U235",185.7), make_peak("U238",1001.0), make_peak("Cs137",661.66) };
      if( has_unused )
      {
        for( PeakDef unused : { make_peak("U235",143.76), make_peak("U238",766.4) } )
        {
          unused.useForShieldingSourceFit( false );
          peaks.push_back( unused );
        }
      }//if( has_unused )

      ToolFixture fixture( peaks );
      BOOST_REQUIRE_EQUAL( fixture.m_sources->numNuclides(), 3 );

      const SandiaDecay::Nuclide * const definer = fixture.m_sources->ageDefiningNuclide( u235 );
      BOOST_REQUIRE( (definer == u235) || (definer == u238) );
      BOOST_REQUIRE_EQUAL( fixture.m_sources->ageDefiningNuclide( u238 ), definer );
      const SandiaDecay::Nuclide * const other = (definer == u235) ? u238 : u235;

      vector<SourceFitDef> sources = fixture.m_sources->underlyingData();
      for( SourceFitDef &src : sources )
        src.age = ((src.nuclide == definer) ? 31.0 : 7.0) * PhysicalUnits::year;
      fixture.m_sources->setUnderlyingData( sources );
      const string age = fixture.displayed_age( other );
      BOOST_REQUIRE_MESSAGE( age.find("31") != string::npos, "Shown age is '" << age << "'" );

      const int row = peak_row( fixture, definer, true );
      if( delete_peak )
      {
        BOOST_CHECK_NO_THROW( fixture.m_peaks->removePeak( static_cast<size_t>(row) ) );
        BOOST_CHECK_EQUAL( fixture.m_peaks->npeaks(), peaks.size() - 1 );
      }else
      {
        BOOST_CHECK( fixture.m_peaks->setData( fixture.m_peaks->index( row, PeakModel::kUseForShieldingSourceFit ), false ) );
      }

      const auto check_sources = [&](){
        BOOST_CHECK_EQUAL( fixture.m_sources->numNuclides(), 2 );
        BOOST_CHECK_EQUAL( fixture.m_sources->row( definer ), -1 );
        BOOST_CHECK_EQUAL( fixture.m_sources->ageDefiningNuclide( other ), other );
        BOOST_CHECK_EQUAL( fixture.displayed_age( other ), age );
        BOOST_CHECK_NO_THROW( fixture.m_gui->shieldingFitnessFcn() );
      };
      check_sources();

      if( has_unused )
      {
        // Deleting an un-ticked peak changes nothing, whether or not its nuclide is a source
        for( const SandiaDecay::Nuclide * const nuc : { definer, other } )
          BOOST_CHECK_NO_THROW( fixture.m_peaks->removePeak( static_cast<size_t>( peak_row( fixture, nuc, false ) ) ) );
        BOOST_CHECK_EQUAL( fixture.m_peaks->npeaks(), 2 );
        check_sources();
      }//if( has_unused )
    }//BOOST_TEST_CONTEXT
  }//for( loop over ways of removing the peak )
}//BOOST_AUTO_TEST_CASE( RemovingAgeDefiningNuclide )


/** Opening a model that shares the age of a nuclide there now is no peak of. */
BOOST_AUTO_TEST_CASE( OpeningModelWithoutAgeDefiningNuclide )
{
  ToolFixture fixture( { make_peak("U235",185.7) } );
  const SandiaDecay::Nuclide * const u235 = nuclide( "U235" );
  const SandiaDecay::Nuclide * const u238 = nuclide( "U238" );

  auto [state, config] = fixture.state();
  config->sources = { point_source( "U235", 7.0*PhysicalUnits::year, u238 ), point_source( "U238", 31.0*PhysicalUnits::year ) };
  config->shieldings = { sphere( "Fe (iron)", 1.0*PhysicalUnits::cm ) };

  BOOST_CHECK_NO_THROW( fixture.m_gui->deSerialize( state, ns_keep_peaks ) );
  BOOST_CHECK_EQUAL( fixture.m_gui->numberShieldings(), 1 );
  BOOST_REQUIRE_EQUAL( fixture.m_sources->numNuclides(), 1 );
  BOOST_CHECK_EQUAL( fixture.m_sources->ageDefiningNuclide( u235 ), u235 );
  BOOST_CHECK_CLOSE( fixture.m_sources->age( 0 ), 31.0*PhysicalUnits::year, 1.0E-6 );
  BOOST_CHECK_NO_THROW( fixture.m_gui->shieldingFitnessFcn() );
}//BOOST_AUTO_TEST_CASE( OpeningModelWithoutAgeDefiningNuclide )


/** The batch version: the exemplar has uranium 235 and 238 sharing an age, but the spectrum to fit has no U235 peak. */
BOOST_AUTO_TEST_CASE( BatchWithoutAgeDefiningNuclide )
{
  ToolFixture fixture( { make_peak("U235",185.7), make_peak("U238",1001.0) } );
  const SandiaDecay::Nuclide * const u235 = nuclide( "U235" );
  const SandiaDecay::Nuclide * const u238 = nuclide( "U238" );

  auto [state, config] = fixture.state();
  config->sources = { point_source( "U235", 31.0*PhysicalUnits::year ), point_source( "U238", 7.0*PhysicalUnits::year, u235 ) };
  config->shieldings.clear();
  BOOST_REQUIRE_NO_THROW( fixture.m_gui->deSerialize( state, ns_keep_peaks ) );
  fixture.m_interspec->saveShieldingSourceModelToForegroundSpecMeas();
  const shared_ptr<SpecMeas> exemplar = fixture.m_interspec->measurment( SpecUtils::SpectrumType::Foreground );
  BOOST_REQUIRE( exemplar );

  // The same spectrum, but flat around the U235 peak
  const shared_ptr<SpecMeas> to_fit = uranium_spectrum();
  const vector<shared_ptr<const SpecUtils::Measurement>> orig_meass = to_fit->measurements();
  for( const shared_ptr<const SpecUtils::Measurement> &m : orig_meass )
  {
    auto counts = make_shared<vector<float>>( *m->gamma_counts() );
    for( size_t i = m->find_gamma_channel( 170.0f ); i < m->find_gamma_channel( 215.0f ); ++i )
      (*counts)[i] = 100.0f;
    auto flat = make_shared<SpecUtils::Measurement>( *m );
    flat->set_gamma_counts( counts, m->live_time(), m->real_time() );
    to_fit->remove_measurement( m, false );
    to_fit->add_measurement( flat, true );
  }

  BatchActivity::BatchActivityFitOptions options;
  options.fit_all_peaks = options.to_stdout = options.refit_energy_cal = options.use_exemplar_energy_cal = false;
  options.write_n42_with_results = options.show_nonfit_peaks = options.overwrite_output_files = false;
  options.create_csv_output = options.create_json_output = options.concatenate_to_n42 = false;
  options.use_existing_background_peaks = options.use_exemplar_energy_cal_for_background = false;
  options.use_bq = options.hard_background_sub = false;
  options.peak_stat_threshold = 2.0;
  options.peak_hypothesis_threshold = 1.0;
  options.not_fit_peak_mda = BatchPeak::NotFitPeakMdaMethod::None;

  BatchActivity::BatchActivityFitResult result;
  BOOST_REQUIRE_NO_THROW( result = BatchActivity::fit_activities_in_file( "exemplar.n42", exemplar->sample_numbers(), exemplar,
                                                      "to_fit.n42", to_fit, to_fit->sample_numbers(), options ) );
  BOOST_REQUIRE_MESSAGE( (result.m_result_code == BatchActivity::BatchActivityFitResult::ResultCode::Success)
                         && result.m_fit_results, "Batch fit failed: " << result.m_error_msg );
  BOOST_REQUIRE_EQUAL( result.m_fit_results->fit_src_info.size(), 1 );
  const SourceFitDef &src = result.m_fit_results->fit_src_info[0];
  BOOST_CHECK_EQUAL( src.nuclide, u238 );
  BOOST_CHECK( !src.ageDefiningNuc );
  BOOST_CHECK_CLOSE( src.age, 31.0*PhysicalUnits::year, 1.0E-6 );
}//BOOST_AUTO_TEST_CASE( BatchWithoutAgeDefiningNuclide )


/** A batch fit must say so if the fractions of the exemplar, from an earlier version, had to be scaled, as the activities are lower. */
BOOST_AUTO_TEST_CASE( BatchWarnsOfScaledFractions )
{
  ToolFixture fixture( { make_peak("U235",185.7), make_peak("U238",1001.0) } );
  const SandiaDecay::Nuclide * const u235 = nuclide( "U235" );
  const SandiaDecay::Nuclide * const u238 = nuclide( "U238" );

  auto [state, config] = fixture.state();
  config->shieldings = { sphere( "UO2", 1.0*PhysicalUnits::cm ) };
  config->shieldings[0].m_nuclideFractions_[DecayDataBaseServer::database()->element( 92 )] = { {u235, 0.9, false}, {u238, 0.1, false} };
  config->sources = { point_source( "U235", 20.0*PhysicalUnits::year ), point_source( "U238", 20.0*PhysicalUnits::year ) };
  for( SourceFitDef &src : config->sources )
  {
    src.sourceType = ModelSourceType::Intrinsic;
    src.fitActivity = false;
  }

  BatchActivity::BatchActivityFitOptions options;
  options.fit_all_peaks = options.to_stdout = options.refit_energy_cal = options.use_exemplar_energy_cal = false;
  options.write_n42_with_results = options.show_nonfit_peaks = options.overwrite_output_files = false;
  options.create_csv_output = options.create_json_output = options.concatenate_to_n42 = false;
  options.use_existing_background_peaks = options.use_exemplar_energy_cal_for_background = false;
  options.use_bq = options.hard_background_sub = false;
  options.peak_stat_threshold = 2.0;
  options.peak_hypothesis_threshold = 1.0;
  options.not_fit_peak_mda = BatchPeak::NotFitPeakMdaMethod::None;

  const shared_ptr<SpecMeas> exemplar = fixture.m_interspec->measurment( SpecUtils::SpectrumType::Foreground );
  BOOST_REQUIRE( exemplar );
  for( const bool old_version : { false, true } )
  {
    string xml = to_xml( state );
    if( old_version )  // Which only had <MassFrac>, that the user may have entered as a fraction of the uranium
      xml = std::regex_replace( std::regex_replace( xml, std::regex("<MassFrac>[^<]*</MassFrac>"), "" ), std::regex("ElementMassFrac"), "MassFrac" );
    rapidxml::xml_document<char> doc;
    doc.parse<rapidxml::parse_trim_whitespace>( &(xml[0]) );
    exemplar->setToolState( SpecMeas::ToolState::ShieldingSourceFit, exemplar->sample_numbers(),
                            SampleKeyedToolStates::cloneToDoc( doc.first_node() ) );

    const shared_ptr<SpecMeas> to_fit = uranium_spectrum();
    BatchActivity::BatchActivityFitResult result;
    BOOST_REQUIRE_NO_THROW( result = BatchActivity::fit_activities_in_file( "exemplar.n42", exemplar->sample_numbers(), exemplar,
                                                        "to_fit.n42", to_fit, to_fit->sample_numbers(), options ) );
    const auto num_warnings = std::count_if( begin(result.m_warnings), end(result.m_warnings), []( const string &warning ){
      return warning.find( "add up to 113" ) != string::npos;
    } );
    BOOST_CHECK_EQUAL( num_warnings, (old_version ? 1 : 0) );
  }//for( const bool old_version : { false, true } )
}//BOOST_AUTO_TEST_CASE( BatchWarnsOfScaledFractions )


/** The energy calibration of the exemplar is that of the samples the user specified. */
BOOST_AUTO_TEST_CASE( BatchExemplarSamplesForEnergyCal )
{
  set_data_dir();

  const auto make_measurement = []( const int sample, const float gain ) -> shared_ptr<SpecUtils::Measurement> {
    auto cal = make_shared<SpecUtils::EnergyCalibration>();
    cal->set_polynomial( 1024, {0.0f, gain}, {} );
    auto counts = make_shared<vector<float>>( 1024 );
    for( size_t i = 0; i < counts->size(); ++i )
      (*counts)[i] = 200.0f + 2000.0f * static_cast<float>( std::exp( -0.5*std::pow( (i*3.1 - 662.0)/20.0, 2.0 ) ) );
    auto m = make_shared<SpecUtils::Measurement>();
    m->set_gamma_counts( counts, 100.0f, 100.0f );
    m->set_energy_calibration( cal );
    m->set_sample_number( sample );
    return m;
  };//make_measurement

  // Samples one and two of the exemplar both have peaks, but another energy calibration
  const auto make_exemplar = [&]( const SpecUtils::SourceType first_type ) -> shared_ptr<SpecMeas> {
    auto meas = make_shared<SpecMeas>();
    for( const int sample : { 1, 2 } )
    {
      const shared_ptr<SpecUtils::Measurement> m = make_measurement( sample, (sample == 1) ? 3.1f : 2.5f );
      m->set_source_type( (sample == 1) ? first_type : SpecUtils::SourceType::Foreground );
      meas->add_measurement( m, false );
    }
    meas->cleanup_after_load( SpecUtils::SpecFile::DontChangeOrReorderSamples );
    for( const int sample : { 1, 2 } )
    {
      auto peak = make_shared<PeakDef>( 662.0, 20.0, 30000.0 );
      peak->continuum()->setRange( 580.0, 740.0 );
      peak->continuum()->setType( PeakContinuum::Linear );
      meas->setPeaks( { peak }, { sample } );
    }
    return meas;
  };//make_exemplar

  BatchActivity::BatchActivityFitOptions options;
  options.fit_all_peaks = options.to_stdout = options.refit_energy_cal = false;
  options.use_exemplar_energy_cal = true;
  options.write_n42_with_results = options.show_nonfit_peaks = options.overwrite_output_files = false;
  options.create_csv_output = options.create_json_output = options.concatenate_to_n42 = false;
  options.use_existing_background_peaks = options.use_exemplar_energy_cal_for_background = false;
  options.use_bq = options.hard_background_sub = false;
  options.peak_stat_threshold = 2.0;
  options.peak_hypothesis_threshold = 1.0;
  options.not_fit_peak_mda = BatchPeak::NotFitPeakMdaMethod::None;

  // With two foregrounds it is ambiguous which to use, unless the user says so; and with a background and a
  //  foreground, the foreground must not be used when the user said to use the background.
  for( const SpecUtils::SourceType first_type : { SpecUtils::SourceType::Foreground, SpecUtils::SourceType::Background } )
  {
    BOOST_TEST_CONTEXT( "Type of the first sample: " << static_cast<int>(first_type) )
    {
      auto to_fit = make_shared<SpecMeas>();
      to_fit->add_measurement( make_measurement( 1, 2.9f ), true );

      BatchActivity::BatchActivityFitResult result;
      BOOST_REQUIRE_NO_THROW( result = BatchActivity::fit_activities_in_file( "exemplar.n42", {1}, make_exemplar(first_type),
                                                                    "to_fit.n42", to_fit, {1}, options ) );

      // It gets as far as needing the model, which the exemplar does not have
      BOOST_CHECK_MESSAGE( result.m_result_code == BatchActivity::BatchActivityFitResult::ResultCode::NoInputSrcShieldModel,
                           result.m_error_msg );
      BOOST_REQUIRE( result.m_foreground && result.m_foreground->energy_calibration() );
      BOOST_REQUIRE_EQUAL( result.m_foreground->energy_calibration()->coefficients().size(), 2 );
      BOOST_CHECK_CLOSE( result.m_foreground->energy_calibration()->coefficients()[1], 3.1f, 1.0E-3 );
    }//BOOST_TEST_CONTEXT
  }//for( loop over type of the first sample )
}//BOOST_AUTO_TEST_CASE( BatchExemplarSamplesForEnergyCal )


/** The "isotopes of an element have the same age" option must say what the model does. */
BOOST_AUTO_TEST_CASE( SameAgeOptionMatchesModel )
{
  ToolFixture fixture( { make_peak("U235",185.7), make_peak("U238",1001.0) } );
  const SandiaDecay::Nuclide * const u234 = nuclide( "U234" );
  const SandiaDecay::Nuclide * const u235 = nuclide( "U235" );
  const SandiaDecay::Nuclide * const u238 = nuclide( "U238" );

  // A new tool has them the same
  BOOST_CHECK_EQUAL( fixture.m_sources->ageDefiningNuclide( u235 ), fixture.m_sources->ageDefiningNuclide( u238 ) );
  BOOST_CHECK( fixture.m_gui->fitOptions().same_age_isotopes );

  // A model with independent ages; a nuclide added after opening it must be independent too
  auto [state, config] = fixture.state();
  config->options.same_age_isotopes = false;
  config->sources = { point_source( "U235", 7.0*PhysicalUnits::year ), point_source( "U238", 31.0*PhysicalUnits::year ) };
  BOOST_REQUIRE_NO_THROW( fixture.m_gui->deSerialize( from_xml( to_xml(state) ), ns_keep_peaks ) );
  BOOST_CHECK( !fixture.m_gui->fitOptions().same_age_isotopes );
  fixture.m_peaks->addPeaks( { make_peak("U234",120.9) } );
  BOOST_REQUIRE_EQUAL( fixture.m_sources->numNuclides(), 3 );
  for( const SandiaDecay::Nuclide * const nuc : { u234, u235, u238 } )
    BOOST_CHECK_EQUAL( fixture.m_sources->ageDefiningNuclide( nuc ), nuc );

  // What earlier versions saved by default: the option as off, but the ages tied together.
  config->sources = { point_source( "U234", 31.0*PhysicalUnits::year ), point_source( "U235", 31.0*PhysicalUnits::year, u234 ),
                      point_source( "U238", 31.0*PhysicalUnits::year, u234 ) };
  BOOST_REQUIRE( to_xml(state).find( "<SameAgeIsotopes>0</SameAgeIsotopes>" ) != string::npos );
  BOOST_REQUIRE_NO_THROW( fixture.m_gui->deSerialize( from_xml( to_xml(state) ), ns_keep_peaks ) );
  BOOST_CHECK( fixture.m_gui->fitOptions().same_age_isotopes );
  for( const SandiaDecay::Nuclide * const nuc : { u234, u235, u238 } )
    BOOST_CHECK_EQUAL( fixture.m_sources->ageDefiningNuclide( nuc ), u234 );

  // and changing the age of one, changes it for all
  BOOST_CHECK( fixture.m_sources->setData( fixture.m_sources->index( u238, SourceFitModel::kAge ), string("12 y") ) );
  for( const SandiaDecay::Nuclide * const nuc : { u234, u235, u238 } )
    BOOST_CHECK_CLOSE( fixture.m_sources->age( fixture.m_sources->row(nuc) ), 12.0*PhysicalUnits::year, 1.0E-6 );

  // Two of the three share an age, and the third is younger; sharing the ages must make that one define the age of all, and
  //  doing it again must change nothing.  (U234 has an old age of its own here, which is not the one it uses.)
  const vector<SourceFitDef> sources_of_three = { point_source( "U234", 1.0*PhysicalUnits::year, u235 ), point_source( "U235", 31.0*PhysicalUnits::year ),
                       point_source( "U238", 7.0*PhysicalUnits::year ) };
  fixture.m_sources->setUnderlyingData( sources_of_three );
  for( size_t i = 0; i < 2; ++i )
  {
    fixture.m_sources->shareAgesOfIsotopes();
    for( const SandiaDecay::Nuclide * const nuc : { u234, u235, u238 } )
      BOOST_CHECK_EQUAL( fixture.m_sources->ageDefiningNuclide( nuc ), u238 );
    BOOST_CHECK_CLOSE( fixture.m_sources->age( fixture.m_sources->row(u238) ), 7.0*PhysicalUnits::year, 1.0E-6 );
  }
}//BOOST_AUTO_TEST_CASE( SameAgeOptionMatchesModel )


/** A model opened when there is also a used peak of a nuclide it does not have: with the "same age" option on, that nuclide
 must take the age of those in the model, not the other way around; with the option off it must be independent. */
BOOST_AUTO_TEST_CASE( SameAgeOptionWithExtraNuclide )
{
  const SandiaDecay::Nuclide * const u234 = nuclide( "U234" );
  const SandiaDecay::Nuclide * const u235 = nuclide( "U235" );
  const SandiaDecay::Nuclide * const u238 = nuclide( "U238" );

  struct Case{ vector<SourceFitDef> saved; const SandiaDecay::Nuclide *extra; };
  const vector<Case> cases{
    { { point_source( "U238", 30.0*PhysicalUnits::year ) }, u235 },
    { { point_source( "U235", 30.0*PhysicalUnits::year ) }, u238 },
    { { point_source( "U235", 30.0*PhysicalUnits::year ), point_source( "U238", 9.0*PhysicalUnits::year, u235 ) }, u234 },
    // The nuclide that defined the age was gone when these were saved, so the age is the one U238 has itself
    { { point_source( "U238", 30.0*PhysicalUnits::year, u234 ) }, u235 },
    { { point_source( "U238", 30.0*PhysicalUnits::year, u234 ) }, u234 }
  };
  
  for( const Case &c : cases )
  {
    vector<const SandiaDecay::Nuclide *> nucs{ c.extra };
    for( const SourceFitDef &src : c.saved )
      nucs.push_back( src.nuclide );
    
    vector<PeakDef> peaks;
    for( const SandiaDecay::Nuclide * const nuc : nucs )
      peaks.push_back( make_peak( nuc->symbol, (nuc == u234) ? 120.9 : ((nuc == u235) ? 185.7 : 1001.0) ) );
    
    for( const bool same_age : { true, false } )
    {
      if( !same_age && c.saved[0].ageDefiningNuc )
        continue;  //Opened with the option on, no matter what was saved
      
      BOOST_TEST_CONTEXT( c.saved.size() << " saved, extra " << c.extra->symbol << ", same_age=" << same_age )
      {
        ToolFixture reopened( peaks );
        auto [saved_state, saved_config] = reopened.state();
        saved_config->options.same_age_isotopes = same_age;
        saved_config->sources = c.saved;
        for( SourceFitDef &src : saved_config->sources )
          src.ageDefiningNuc = same_age ? src.ageDefiningNuc : nullptr;
        BOOST_REQUIRE_NO_THROW( reopened.m_gui->deSerialize( from_xml( to_xml(saved_state) ), ns_keep_peaks ) );
        
        BOOST_CHECK_EQUAL( reopened.m_gui->fitOptions().same_age_isotopes, same_age );
        BOOST_REQUIRE_EQUAL( reopened.m_sources->numNuclides(), static_cast<int>(nucs.size()) );
        for( const SandiaDecay::Nuclide * const nuc : nucs )
        {
          BOOST_CHECK_EQUAL( reopened.m_sources->ageDefiningNuclide( nuc )->symbol, (same_age ? c.saved[0].nuclide : nuc)->symbol );
          const string age = reopened.displayed_age( nuc );
          if( same_age )
            BOOST_CHECK_MESSAGE( age.find("30") != string::npos, nuc->symbol << " age is shown as '" << age << "'" );
        }
        BOOST_CHECK_NO_THROW( reopened.m_gui->shieldingFitnessFcn() );
      }//BOOST_TEST_CONTEXT
    }//for( const bool same_age : { true, false } )
  }//for( const Case &c : cases )

  // Nuclides saved with separate ages, although the option is on, keep them
  ToolFixture fixture( { make_peak("U234",120.9), make_peak("U235",185.7), make_peak("U238",1001.0) } );
  auto [state, config] = fixture.state();
  config->options.same_age_isotopes = true;
  config->sources = { point_source( "U235", 30.0*PhysicalUnits::year ), point_source( "U238", 9.0*PhysicalUnits::year ) };
  BOOST_REQUIRE_NO_THROW( fixture.m_gui->deSerialize( from_xml( to_xml(state) ), ns_keep_peaks ) );
  BOOST_CHECK_EQUAL( fixture.m_sources->ageDefiningNuclide( u235 ), u235 );
  BOOST_CHECK_EQUAL( fixture.m_sources->ageDefiningNuclide( u238 ), u238 );
  BOOST_CHECK_NE( fixture.m_sources->ageDefiningNuclide( u234 ), u234 );
}//BOOST_AUTO_TEST_CASE( SameAgeOptionWithExtraNuclide )


/** Using one more peak of an element, by ticking it, must not replace the age that was entered for the nuclides of that element
 that are already used; the same as when a used peak is added. */
BOOST_AUTO_TEST_CASE( TickingPeakKeepsEnteredAge )
{
  const SandiaDecay::Nuclide * const u234 = nuclide( "U234" );
  const SandiaDecay::Nuclide * const u235 = nuclide( "U235" );
  const SandiaDecay::Nuclide * const u238 = nuclide( "U238" );
  const double default_age = PeakDef::defaultDecayTime( u234 );
  BOOST_REQUIRE_CLOSE( default_age, 20.0*PhysicalUnits::year, 1.0 );

  for( const bool ticked : { false, true } )
  {
    for( const string entered : { "30 y", "5 y" } )
    {
      BOOST_TEST_CONTEXT( (ticked ? "ticking" : "adding") << " a U234 peak, with " << entered << " entered" )
      {
        ToolFixture fixture( { make_peak("U235",185.7), make_peak("U238",1001.0) } );
        BOOST_REQUIRE_EQUAL( fixture.m_sources->numNuclides(), 2 );
        BOOST_REQUIRE( fixture.m_sources->setData( fixture.m_sources->index( u238, SourceFitModel::kAge ), entered ) );

        PeakDef u234_peak = make_peak( "U234", 120.9 );
        u234_peak.useForShieldingSourceFit( !ticked );
        fixture.m_peaks->addPeaks( { u234_peak } );
        BOOST_REQUIRE_EQUAL( fixture.m_sources->numNuclides(), (ticked ? 2 : 3) );
        for( int row = 0; ticked && (row < fixture.m_peaks->rowCount()); ++row )
        {
          const Wt::WModelIndex index = fixture.m_peaks->index( row, PeakModel::kUseForShieldingSourceFit );
          if( fixture.m_peaks->peak( index )->parentNuclide() == u234 )
            BOOST_REQUIRE( fixture.m_peaks->setData( index, true ) );
        }
        BOOST_REQUIRE_EQUAL( fixture.m_sources->numNuclides(), 3 );

        for( const SandiaDecay::Nuclide * const nuc : { u234, u235, u238 } )
        {
          BOOST_CHECK_NE( fixture.m_sources->ageDefiningNuclide( nuc ), u234 );
          const string age = fixture.displayed_age( nuc );
          BOOST_CHECK_MESSAGE( age.find( entered.substr( 0, entered.find(' ') ) ) == 0, nuc->symbol << " age is shown as '" << age << "'" );
        }
      }//BOOST_TEST_CONTEXT
    }//for( loop over entered ages )
  }//for( const bool ticked : { false, true } )

  // An age that a nuclide has from before it shared the age of another one is not shown anywhere, so must not come back
  ToolFixture fixture( { make_peak("U235",185.7), make_peak("U238",1001.0) } );
  auto [state, config] = fixture.state();
  config->options.same_age_isotopes = true;
  config->sources = { point_source( "U235", 30.0*PhysicalUnits::year ), point_source( "U238", 9.0*PhysicalUnits::year, u235 ) };
  BOOST_REQUIRE_NO_THROW( fixture.m_gui->deSerialize( from_xml( to_xml(state) ), ns_keep_peaks ) );
  BOOST_REQUIRE_EQUAL( fixture.displayed_age( u238 ).find( "30" ), size_t(0) );
  PeakDef u234_peak = make_peak( "U234", 120.9 );
  u234_peak.useForShieldingSourceFit( false );
  fixture.m_peaks->addPeaks( { u234_peak } );
  BOOST_REQUIRE( fixture.m_peaks->setData( fixture.m_peaks->index( 0, PeakModel::kUseForShieldingSourceFit ), true ) );
  BOOST_REQUIRE_EQUAL( fixture.m_sources->numNuclides(), 3 );
  for( const SandiaDecay::Nuclide * const nuc : { u234, u235, u238 } )
    BOOST_CHECK_MESSAGE( fixture.displayed_age( nuc ).find( "30" ) == 0, nuc->symbol << " age is shown as '" << fixture.displayed_age( nuc ) << "'" );

  // If the ones already used do not share an age, the youngest one that was entered is used
  BOOST_REQUIRE( fixture.m_peaks->setData( fixture.m_peaks->index( 0, PeakModel::kUseForShieldingSourceFit ), false ) );
  BOOST_REQUIRE_EQUAL( fixture.m_sources->numNuclides(), 2 );
  config->sources = { point_source( "U235", 40.0*PhysicalUnits::year ), point_source( "U238", 30.0*PhysicalUnits::year ) };
  BOOST_REQUIRE_NO_THROW( fixture.m_gui->deSerialize( from_xml( to_xml(state) ), ns_keep_peaks ) );
  BOOST_REQUIRE_EQUAL( fixture.displayed_age( u235 ).find( "40" ), size_t(0) );
  BOOST_REQUIRE( fixture.m_peaks->setData( fixture.m_peaks->index( 0, PeakModel::kUseForShieldingSourceFit ), true ) );
  BOOST_REQUIRE_EQUAL( fixture.m_sources->numNuclides(), 3 );
  for( const SandiaDecay::Nuclide * const nuc : { u234, u235, u238 } )
    BOOST_CHECK_MESSAGE( fixture.displayed_age( nuc ).find( "30" ) == 0, nuc->symbol << " age is shown as '" << fixture.displayed_age( nuc ) << "'" );
}//BOOST_AUTO_TEST_CASE( TickingPeakKeepsEnteredAge )


/** Opening a model must show the activities, and uncertainties, that were saved, no matter how many layers it has.  After a fit
 the thickness is saved with only two decimals, so an activity calculated from it can be off by a percent or so. */
BOOST_AUTO_TEST_CASE( OpeningModelKeepsActivities )
{
  const SandiaDecay::Nuclide * const u235 = nuclide( "U235" );
  const SandiaDecay::Nuclide * const u238 = nuclide( "U238" );
  const SandiaDecay::Element * const uranium = DecayDataBaseServer::database()->element( 92 );

  ToolFixture fixture( { make_peak("U235",185.7), make_peak("U238",1001.0) } );

  // What is in the 1 cm radius sphere of uranium oxide, if a fifth of the uranium is U235
  const ShieldingInfo oxide = sphere( "UO2", 1.0*PhysicalUnits::cm );
  const double volume = (4.0/3.0) * PhysicalUnits::pi * std::pow( 1.0*PhysicalUnits::cm, 3.0 );
  const double grams = 0.2 * oxide.m_material->massFractionOfElementInMaterial( uranium ) * oxide.m_material->density * volume / PhysicalUnits::gram;
  const double activity = 1.01 * grams * u235->activityPerGram();

  for( const ModelSourceType type : { ModelSourceType::Intrinsic, ModelSourceType::Trace } )
  {
    ShieldingInfo source_layer = oxide;
    if( type == ModelSourceType::Intrinsic )
    {
      source_layer.m_nuclideFractions_[uranium].emplace_back( u235, 0.2, false );
    }else
    {
      ShieldingSourceFitCalc::TraceSourceInfo trace;
      trace.m_type = GammaInteractionCalc::TraceActivityType::TotalActivity;
      trace.m_fitActivity = true;
      trace.m_nuclide = u235;
      trace.m_activity = activity;
      trace.m_relaxationDistance = 0.0f;
      source_layer.m_traceSources = { trace };
    }

    const ShieldingInfo iron = sphere( "Fe (iron)", 0.5*PhysicalUnits::cm ), lead = sphere( "Pb (lead)", 0.5*PhysicalUnits::cm );
    const vector<pair<string,vector<ShieldingInfo>>> models = {
      { "one layer", { source_layer } }, { "source in the first of two layers", { source_layer, iron } },
      { "source in the first of three layers", { source_layer, iron, lead } }
    };

    for( const pair<string,vector<ShieldingInfo>> &model : models )
    {
      BOOST_TEST_CONTEXT( ((type == ModelSourceType::Intrinsic) ? "Self-attenuating" : "Trace") << ", " << model.first )
      {
        auto [state, config] = fixture.state();
        config->shieldings = model.second;
        config->options.same_age_isotopes = false;
        config->sources = { point_source( "U235", 30.0*PhysicalUnits::year ), point_source( "U238", 40.0*PhysicalUnits::year ) };
        for( SourceFitDef &src : config->sources )
        {
          src.activityUncertainty = 0.05 * src.activity;
          if( src.nuclide != u235 )
            continue;
          src.sourceType = type;
          src.activity = activity;
          src.activityUncertainty = 0.05 * activity;
        }
        BOOST_REQUIRE_NO_THROW( fixture.m_gui->deSerialize( from_xml( to_xml(state) ), ns_keep_peaks ) );

        const auto [opened, opened_config] = fixture.state();
        BOOST_REQUIRE_EQUAL( opened_config->shieldings.size(), model.second.size() );
        BOOST_REQUIRE_EQUAL( opened_config->sources.size(), size_t(2) );
        for( const SourceFitDef &src : opened_config->sources )
        {
          const double expected = (src.nuclide == u235) ? activity : 1.0*PhysicalUnits::microCi;
          BOOST_CHECK_CLOSE( src.activity, expected, 1.0E-3 );
          BOOST_CHECK_MESSAGE( src.activityUncertainty.has_value(), "The uncertainty of " << src.nuclide->symbol << " was dropped" );
          if( src.activityUncertainty )
            BOOST_CHECK_CLOSE( *src.activityUncertainty, 0.05*expected, 1.0E-3 );
          BOOST_CHECK_CLOSE( src.age / PhysicalUnits::year, (src.nuclide == u235) ? 30.0 : 40.0, 1.0E-3 );
          BOOST_CHECK( src.sourceType == ((src.nuclide == u235) ? type : ModelSourceType::Point) );
          BOOST_CHECK( src.fitActivity );
        }
      }//BOOST_TEST_CONTEXT
    }//for( loop over models )
  }//for( loop over types of source )
}//BOOST_AUTO_TEST_CASE( OpeningModelKeepsActivities )


/** The activity in the table, of a trace source that is given per volume, must be the one of the layer, even if that differs from
 the saved one because the thickness was rounded. */
BOOST_AUTO_TEST_CASE( OpeningModelWithTraceSourcePerVolume )
{
  const SandiaDecay::Nuclide * const u238 = nuclide( "U238" );
  ToolFixture fixture( { make_peak("U238",1001.0) } );

  const double volume_cm3 = (4.0/3.0) * PhysicalUnits::pi, act_per_cm3 = 2.0*PhysicalUnits::microCi;
  for( const double saved_mult : { 1.0, 1.01 } )
  {
    ShieldingSourceFitCalc::TraceSourceInfo trace;
    trace.m_type = GammaInteractionCalc::TraceActivityType::ActivityPerCm3;
    trace.m_fitActivity = true;
    trace.m_nuclide = u238;
    trace.m_activity = act_per_cm3;
    trace.m_relaxationDistance = 0.0f;

    auto [state, config] = fixture.state();
    config->shieldings = { sphere( "Fe (iron)", 1.0*PhysicalUnits::cm ), sphere( "Pb (lead)", 0.5*PhysicalUnits::cm ) };
    config->shieldings[0].m_traceSources = { trace };
    config->sources = { point_source( "U238", 40.0*PhysicalUnits::year ) };
    config->sources[0].fitAge = true;
    config->sources[0].sourceType = ModelSourceType::Trace;
    config->sources[0].activity = saved_mult * act_per_cm3 * volume_cm3;
    config->sources[0].activityUncertainty = 0.05 * config->sources[0].activity;
    BOOST_REQUIRE_NO_THROW( fixture.m_gui->deSerialize( from_xml( to_xml(state) ), ns_keep_peaks ) );

    const auto [opened, opened_config] = fixture.state();
    BOOST_REQUIRE_EQUAL( opened_config->sources.size(), size_t(1) );
    const SourceFitDef &src = opened_config->sources[0];
    BOOST_CHECK_CLOSE( src.activity, act_per_cm3 * volume_cm3, 1.0E-3 );
    BOOST_REQUIRE( src.activityUncertainty.has_value() );
    BOOST_CHECK_CLOSE( *src.activityUncertainty, 0.05*src.activity, 1.0E-3 );
    BOOST_CHECK_CLOSE( src.age, 40.0*PhysicalUnits::year, 1.0E-3 );
    BOOST_CHECK( src.fitAge );
  }//for( const double saved_mult : { 1.0, 1.01 } )

  // A change by the user recalculates the activity, which removes the uncertainty; the age stays, also when undoing the change
  vector<ShieldingSelect *> selects;
  find_widgets( fixture.m_gui, selects );
  BOOST_REQUIRE_EQUAL( selects.size(), 2 );
  const auto shielding_xml = [&selects]() -> shared_ptr<const string> {
    rapidxml::xml_document<char> doc;
    selects[0]->serialize( &doc );
    auto xml = make_shared<string>();
    rapidxml::print( std::back_inserter(*xml), doc, rapidxml::print_no_indenting );
    return xml;
  };//shielding_xml
  const auto check_source = [&]( const double volume_mult ){
    const auto [changed, changed_config] = fixture.state();
    BOOST_REQUIRE_EQUAL( changed_config->sources.size(), size_t(1) );
    BOOST_CHECK_CLOSE( changed_config->sources[0].activity, volume_mult * act_per_cm3 * volume_cm3, 1.0E-3 );
    BOOST_CHECK( !changed_config->sources[0].activityUncertainty.has_value() );
    BOOST_CHECK_CLOSE( changed_config->sources[0].age, 40.0*PhysicalUnits::year, 1.0E-3 );
  };//check_source

  const shared_ptr<const string> prev_shielding = shielding_xml();
  BOOST_REQUIRE_NO_THROW( selects[0]->setMaterialNameAndThickness( "Fe (iron)", "2 cm" ) );
  check_source( 8.0 );

  UndoRedoManager * const undo = fixture.m_interspec->undoRedoManager();
  BOOST_REQUIRE( undo );
  undo->clearUndoRedu();
  selects[0]->userChangedStateSignal().emit( selects[0], prev_shielding, shielding_xml() );
  BOOST_REQUIRE( undo->canUndo() );
  undo->executeUndo();
  check_source( 1.0 );
  undo->executeRedo();
  check_source( 8.0 );
}//BOOST_AUTO_TEST_CASE( OpeningModelWithTraceSourcePerVolume )


/** A peak predicted to have no counts (e.g., the activity is zero) has an infinite observed/expected ratio; that must not
 keep the model from being opened again. */
BOOST_AUTO_TEST_CASE( PeakWithNoPredictedCounts )
{
  ToolFixture fixture( { make_peak("Cs137",661.66), make_peak("U238",1001.0) } );
  DisplayState state = fixture.state().first;

  const double inf = std::numeric_limits<double>::infinity();
  DisplayState::Chi2Elements chi2;
  chi2.chi2 = 104.0;
  chi2.numParametersFit = 2;
  chi2.evalPoints.resize( 3 );
  chi2.evalPoints[0].energy = 185.7;
  chi2.evalPoints[0].chi = 2.0;
  chi2.evalPoints[0].scale = 1.25;
  chi2.evalPoints[0].scaleUncert = 0.125;
  chi2.evalPoints[1].energy = 661.66;
  chi2.evalPoints[1].chi = 10.0;
  chi2.evalPoints[1].scale = inf;
  chi2.evalPoints[1].scaleUncert = inf;
  chi2.evalPoints[2].energy = 1001.0;
  chi2.evalPoints[2].chi = std::numeric_limits<double>::quiet_NaN();
  chi2.evalPoints[2].scale = 0.5;
  chi2.evalPoints[2].scaleUncert = 0.25;
  state.chi2Elements = chi2;

  // Earlier versions can not read "inf" or "nan"
  const string xml = to_xml( state );
  const string points = xml.substr( xml.find( "<EvaluatedEnergies>" ) );
  BOOST_CHECK_MESSAGE( (points.find("inf") == string::npos) && (points.find("nan") == string::npos), points );

  // but did write them
  string old_xml = xml;
  const string close_tag = "</EvaluatedEnergies>";
  const size_t pos = old_xml.find( close_tag );
  BOOST_REQUIRE( pos != string::npos );
  old_xml.insert( pos, "<EvalPoint><Energy>661.66</Energy><Chi>10.0</Chi><Scale>inf</Scale><Color/><ScaleUncert>inf</ScaleUncert>"
                       "</EvalPoint><EvalPoint><Energy>661.66</Energy><Chi>10.0</Chi><Scale>1.5</Scale><Color/>"
                       "<ScaleUncert>nan</ScaleUncert></EvalPoint>" );

  const DisplayState loaded = from_xml( xml ), old_loaded = from_xml( old_xml );
  BOOST_REQUIRE( loaded.chi2Elements.has_value() && old_loaded.chi2Elements.has_value() );
  BOOST_REQUIRE_EQUAL( loaded.chi2Elements->evalPoints.size(), 1 );
  BOOST_CHECK_CLOSE( loaded.chi2Elements->evalPoints[0].scale, 1.25, 1.0E-4 );
  BOOST_CHECK_CLOSE( loaded.chi2Elements->evalPoints[0].scaleUncert, 0.125, 1.0E-4 );
  BOOST_REQUIRE_EQUAL( old_loaded.chi2Elements->evalPoints.size(), 2 );
  BOOST_CHECK_CLOSE( old_loaded.chi2Elements->evalPoints[1].scale, 1.5, 1.0E-4 );
  BOOST_CHECK_EQUAL( old_loaded.chi2Elements->evalPoints[1].scaleUncert, -1.0 );
}//BOOST_AUTO_TEST_CASE( PeakWithNoPredictedCounts )


#if( USE_DB_TO_STORE_SPECTRA )
/** If a model from the database can not be loaded, the one the user had must be put back. */
BOOST_AUTO_TEST_CASE( FailedLoadKeepsModel )
{
  ToolFixture fixture( { make_peak("Cs137",661.66) } );

  auto [state, config] = fixture.state();
  config->distance = 25.0*PhysicalUnits::cm;
  config->shieldings = { sphere( "Fe (iron)", 1.0*PhysicalUnits::cm ) };
  BOOST_REQUIRE_NO_THROW( fixture.m_gui->deSerialize( state, ns_keep_peaks ) );

  // A shielding that is not for a fit is only refused after the tool was cleared
  config->distance = 300.0*PhysicalUnits::cm;
  config->shieldings = { sphere( "Pb (lead)", 2.0*PhysicalUnits::cm ) };
  config->shieldings[0].m_forFitting = false;

  Wt::Dbo::ptr<ShieldingSourceModel> model( std::make_unique<ShieldingSourceModel>() );
  model.modify()->xmlData = to_xml( state );
  BOOST_CHECK( !fixture.m_gui->loadModelFromDb( model ) );

  const DisplayState after = fixture.m_gui->serialize( false );
  BOOST_CHECK_CLOSE( after.config->distance, 25.0*PhysicalUnits::cm, 1.0E-4 );
  BOOST_REQUIRE_EQUAL( after.config->shieldings.size(), 1 );
  BOOST_REQUIRE( after.config->shieldings[0].m_material );
  BOOST_CHECK_EQUAL( after.config->shieldings[0].m_material->name, "Fe (iron)" );
  BOOST_REQUIRE_EQUAL( after.config->sources.size(), 1 );
  BOOST_CHECK_EQUAL( after.config->sources[0].nuclide, nuclide("Cs137") );
}//BOOST_AUTO_TEST_CASE( FailedLoadKeepsModel )
#endif //USE_DB_TO_STORE_SPECTRA


/** The background in the calculation log must be scaled by the live times, as the table next to it says. */
BOOST_AUTO_TEST_CASE( CalcLogBackgroundScale )
{
  ToolFixture fixture( { make_peak("Cs137",661.66) } );

  const shared_ptr<SpecMeas> background = uranium_spectrum();
  const vector<shared_ptr<const SpecUtils::Measurement>> back_meass = background->measurements();
  for( const shared_ptr<const SpecUtils::Measurement> &m : back_meass )
    background->set_live_time( 8.0f*m->live_time(), m );
  fixture.m_interspec->setSpectrum( background, { *begin(background->sample_numbers()) }, SpecUtils::SpectrumType::Background, {} );

  const shared_ptr<ShieldingSourceFitCalc::ModelFitResults> results = fixture.m_gui->doModelFit( false, false );
  BOOST_REQUIRE( results );
  BOOST_REQUIRE( results->successful == ShieldingSourceFitCalc::ModelFitResults::FitStatus::Final );
  BOOST_REQUIRE( results->background_normalization_factor < 0.0 );  //there are no background peaks

  fixture.m_gui->showCalcLog();
  vector<InjaLogDialog *> logs;
  find_widgets( static_cast<Wt::WWidget *>( fixture.m_app->domRoot() ), logs );
  BOOST_REQUIRE_EQUAL( logs.size(), 1 );

  const string &html = logs[0]->current_content();
  const string heading = "Live Time Normalization Factor:", key = "\"yScaleFactor\":";
  const size_t heading_pos = html.find( heading );
  BOOST_REQUIRE( heading_pos != string::npos );
  BOOST_CHECK_MESSAGE( html.substr( heading_pos, 150 ).find( " 0.125 " ) != string::npos, html.substr( heading_pos, 150 ) );

  vector<double> scales;
  for( size_t pos = html.find( key ); pos != string::npos; pos = html.find( key, pos + 1 ) )
    scales.push_back( stod( html.substr( pos + key.size(), 20 ) ) );
  BOOST_REQUIRE_EQUAL( scales.size(), 2 );
  BOOST_CHECK_CLOSE( scales[0], 1.0, 1.0E-4 );
  BOOST_CHECK_CLOSE( scales[1], 0.125, 1.0E-4 );
}//BOOST_AUTO_TEST_CASE( CalcLogBackgroundScale )


/** If a template can not be rendered, there must be nothing to download, instead of the report of the previous template. */
BOOST_AUTO_TEST_CASE( LogDialogTemplateWithError )
{
  ToolFixture fixture( { make_peak("Cs137",661.66) } );

  typedef function<string(inja::Environment&, const nlohmann::json&)> RenderFcn;
  const RenderFcn good = []( inja::Environment &, const nlohmann::json & ) -> string { return "<html><body>Good</body></html>"; };
  const RenderFcn bad = []( inja::Environment &env, const nlohmann::json &data ) -> string { return env.render( "{{ missing }}", data ); };
  const vector<tuple<Wt::WString, string, InjaLogDialog::LogType, RenderFcn>> templates = {
    { "Good", "_good.html", InjaLogDialog::LogType::Html, good }, { "Bad", "_bad.csv", InjaLogDialog::LogType::Text, bad }
  };
  nlohmann::json data;
  data["Filename"] = "spec.n42";
  InjaLogDialog * const dialog = SimpleDialog::make<InjaLogDialog>( Wt::WString("Log"), data, templates );

  vector<Wt::WComboBox *> menus;
  find_widgets( static_cast<Wt::WWidget *>( dialog->contents() ), menus );
  BOOST_REQUIRE_EQUAL( menus.size(), 1 );

  // Number of widgets with this style class, that are shown
  const auto num_shown = [dialog]( const char * const style ) -> size_t {
    vector<Wt::WWebWidget *> widgets;
    find_widgets( static_cast<Wt::WWidget *>( dialog->contents() ), widgets );
    return std::count_if( begin(widgets), end(widgets), [style]( const Wt::WWebWidget *w ){ return w->hasStyleClass(style) && !w->isHidden(); } );
  };//num_shown

  for( const int index : { 0, 1, 0 } )
  {
    menus[0]->setCurrentIndex( index );
    menus[0]->changed().emit();
    const bool is_good = (index == 0);
    BOOST_CHECK_EQUAL( dialog->current_suggested_name(), (is_good ? "spec_good.html" : "spec_bad.csv") );
    BOOST_CHECK_EQUAL( dialog->current_content(), (is_good ? "<html><body>Good</body></html>" : "") );
    BOOST_CHECK_EQUAL( num_shown( "InjaLogDownloadBtn" ), (is_good ? 1 : 0) );
    BOOST_CHECK_EQUAL( num_shown( "InjaLogDialogIFrameHolder" ), (is_good ? 1 : 0) );
    BOOST_CHECK_EQUAL( num_shown( "InjaLogDialogInjaError" ), (is_good ? 0 : 1) );
  }//for( loop over the templates to select )
}//BOOST_AUTO_TEST_CASE( LogDialogTemplateWithError )


/** The nuclide menu of a trace source leaves out self-attenuating sources; it must still show the right nuclide after
 the shielding changes. */
BOOST_AUTO_TEST_CASE( TraceSourceMenu )
{
  ToolFixture fixture( { make_peak("Co60",1173.23), make_peak("Cs137",661.66), make_peak("U235",185.7) } );
  const SandiaDecay::Nuclide * const co60 = nuclide( "Co60" );
  const SandiaDecay::Nuclide * const cs137 = nuclide( "Cs137" );

  ShieldingInfo cobalt = sphere( "Co (cobalt)", 0.1*PhysicalUnits::cm );
  cobalt.m_nuclideFractions_[DecayDataBaseServer::database()->element("Co")].emplace_back( co60, 0.001, false );

  ShieldingInfo water = sphere( "water", 5.0*PhysicalUnits::cm );
  ShieldingSourceFitCalc::TraceSourceInfo trace;
  trace.m_type = GammaInteractionCalc::TraceActivityType::TotalActivity;
  trace.m_fitActivity = true;
  trace.m_nuclide = cs137;
  trace.m_activity = 1.0*PhysicalUnits::microCi;
  trace.m_relaxationDistance = 0.0f;
  water.m_traceSources.push_back( trace );

  auto [state, config] = fixture.state();
  config->shieldings = { cobalt, water };
  for( SourceFitDef &src : config->sources )
  {
    src.sourceType = (src.nuclide == co60) ? ModelSourceType::Intrinsic
                                           : ((src.nuclide == cs137) ? ModelSourceType::Trace : ModelSourceType::Point);
    src.fitActivity = (src.sourceType != ModelSourceType::Intrinsic);
  }
  BOOST_REQUIRE_NO_THROW( fixture.m_gui->deSerialize( state, ns_keep_peaks ) );

  vector<ShieldingSelect *> selects;
  find_widgets( static_cast<Wt::WWidget *>( fixture.m_gui ), selects );
  BOOST_REQUIRE_EQUAL( selects.size(), 2 );
  ShieldingSelect * const water_select = selects[1];

  const auto shown_nuclide = [water_select]() -> string {
    vector<Wt::WComboBox *> menus;
    find_widgets( static_cast<Wt::WWidget *>( water_select ), menus );
    for( const Wt::WComboBox * const menu : menus )
    {
      if( menu->findText( "Cs137" ) >= 0 )
        return menu->currentText().toUTF8();
    }
    return "no menu";
  };

  BOOST_REQUIRE_EQUAL( shown_nuclide(), "Cs137" );
  BOOST_REQUIRE_NO_THROW( water_select->setMaterialNameAndThickness( water_select->material()->name, "6 cm" ) );
  BOOST_CHECK_EQUAL( shown_nuclide(), "Cs137" );
  BOOST_REQUIRE_EQUAL( water_select->traceSourceNuclides().size(), 1 );
  BOOST_CHECK_EQUAL( water_select->traceSourceNuclides()[0], cs137 );
}//BOOST_AUTO_TEST_CASE( TraceSourceMenu )


/** A relaxation distance without a unit is in cm; it was replaced by 1 cm, with a message. */
BOOST_AUTO_TEST_CASE( RelaxationDistanceWithoutUnit )
{
  ToolFixture fixture( { make_peak("Cs137",661.66) } );

  ShieldingInfo soil = sphere( "water", 50.0*PhysicalUnits::cm );
  ShieldingSourceFitCalc::TraceSourceInfo trace;
  trace.m_type = GammaInteractionCalc::TraceActivityType::ExponentialDistribution;
  trace.m_fitActivity = true;
  trace.m_nuclide = nuclide( "Cs137" );
  trace.m_activity = 1.0*PhysicalUnits::microCi/PhysicalUnits::m2;
  trace.m_relaxationDistance = 7.25*PhysicalUnits::cm;
  soil.m_traceSources.push_back( trace );

  auto [state, config] = fixture.state();
  config->shieldings = { soil };
  for( SourceFitDef &src : config->sources )
    src.sourceType = ModelSourceType::Trace;
  BOOST_REQUIRE_NO_THROW( fixture.m_gui->deSerialize( state, ns_keep_peaks ) );

  vector<ShieldingSelect *> selects;
  find_widgets( static_cast<Wt::WWidget *>( fixture.m_gui ), selects );
  BOOST_REQUIRE_EQUAL( selects.size(), 1 );
  vector<Wt::WLineEdit *> edits;
  find_widgets( static_cast<Wt::WWidget *>( selects[0] ), edits );
  const string initial = PhysicalUnits::printToBestLengthUnits( 7.25*PhysicalUnits::cm );
  const auto pos = std::find_if( begin(edits), end(edits), [&initial]( const Wt::WLineEdit *e ){ return e->text().toUTF8() == initial; } );
  BOOST_REQUIRE( pos != end(edits) );
  Wt::WLineEdit * const edit = *pos;

  size_t num_messages = 0;
  fixture.m_interspec->messageLogged().connect( [&num_messages]( const Wt::WString &, int ){ num_messages += 1; } );

  for( const bool with_enter : { false, true } )
  {
    for( const auto &[text, shown, distance] : { make_tuple( string("2.5"), string("2.5 cm"), 2.5 ), make_tuple( string("3 mm"), string("3 mm"), 0.3 ) } )
    {
      edit->setText( text );
      BOOST_CHECK( edit->validate() == Wt::ValidationState::Valid );
      (with_enter ? edit->enterPressed() : edit->changed()).emit();
      BOOST_CHECK_EQUAL( edit->text().toUTF8(), shown );
      BOOST_CHECK_CLOSE( selects[0]->relaxationLength( nuclide("Cs137") ), distance*PhysicalUnits::cm, 1.0E-4 );
    }
  }//for( loop over ways to finish entering it )
  BOOST_CHECK_EQUAL( num_messages, 0 );

  // Not a possible distance, so there is a message, and it is replaced
  for( const string text : { "0", "abc", "" } )
  {
    num_messages = 0;
    edit->setText( text );
    edit->changed().emit();
    BOOST_CHECK_EQUAL( edit->text().toUTF8(), "1.0 cm" );
    BOOST_CHECK_EQUAL( num_messages, 1 );
  }
}//BOOST_AUTO_TEST_CASE( RelaxationDistanceWithoutUnit )


/** The uncertainty of a thickness is dropped when the thickness is edited, and a number without a unit is in cm; also if it has both. */
BOOST_AUTO_TEST_CASE( ThicknessWithUncertaintyWithoutUnit )
{
  ToolFixture fixture( { make_peak("Cs137",661.66) } );
  ShieldingSelect select;
  Wt::WLineEdit * const edit = select.thicknessEdit();

  const vector<pair<string,string>> cases{ {"2.5", "2.5 cm"}, {"2.5 (\xC2\xB1 0.3) cm", "2.5 cm"}, {"2.5000 (\xC2\xB1" "0.7500) cm", "2.5000 cm"},
                                           {"2.5 (\xC2\xB1 0.3)", "2.5 cm"}, {"2.5 (+- 0.3)", "2.5 cm"} };
  for( const pair<string,string> &c : cases )
  {
    BOOST_TEST_CONTEXT( "Thickness '" << c.first << "'" )
    {
      select.setMaterialNameAndThickness( "Fe (iron)", "1 cm" );
      edit->setText( Wt::WString::fromUTF8( c.first ) );
      edit->changed().emit();
      BOOST_CHECK_EQUAL( SpecUtils::trim_copy( edit->text().toUTF8() ), c.second );
      double thickness = -1.0;
      BOOST_CHECK_NO_THROW( thickness = select.thickness() );
      BOOST_CHECK_CLOSE( thickness, 2.5*PhysicalUnits::cm, 1.0E-4 );
    }
  }//for( loop over texts )
}//BOOST_AUTO_TEST_CASE( ThicknessWithUncertaintyWithoutUnit )


/** Mass fractions of an element that add up to more than one, from an edited file, are scaled down for the calculation; the
 tool must show those, and how much of the element is not a source. */
BOOST_AUTO_TEST_CASE( DisplayedMassFractions )
{
  ToolFixture fixture( { make_peak("U235",185.7), make_peak("U238",1001.0) } );
  const SandiaDecay::Nuclide * const u235 = nuclide( "U235" );
  const SandiaDecay::Nuclide * const u238 = nuclide( "U238" );
  const SandiaDecay::Element * const u = DecayDataBaseServer::database()->element( "U" );

  struct Case{ double u235, u238, expected_u235, expected_u238, expected_other; };
  for( const Case &c : { Case{0.8, 0.7, 0.8/1.5, 0.7/1.5, 0.0}, Case{0.2, 0.5, 0.2, 0.5, 0.3} } )
  {
    BOOST_TEST_CONTEXT( "U235=" << c.u235 << ", U238=" << c.u238 )
    {
      ShieldingInfo uranium = sphere( "U (uranium)", 1.0*PhysicalUnits::cm );
      uranium.m_nuclideFractions_[u] = { {u235, c.u235, false}, {u238, c.u238, false} };

      auto [state, config] = fixture.state();
      config->shieldings = { uranium };
      for( SourceFitDef &src : config->sources )
      {
        src.sourceType = ModelSourceType::Intrinsic;
        src.fitActivity = false;
      }
      BOOST_REQUIRE_NO_THROW( fixture.m_gui->deSerialize( state, ns_keep_peaks ) );

      vector<SourceCheckbox *> cbs;
      find_widgets( static_cast<Wt::WWidget *>( fixture.m_gui ), cbs );
      int num_checked = 0;
      for( const SourceCheckbox * const cb : cbs )
      {
        const double expected = (cb->isotope() == u235) ? c.expected_u235
                                                        : ((cb->isotope() == u238) ? c.expected_u238 : c.expected_other);
        BOOST_CHECK_SMALL( cb->massFraction() - expected, 1.0E-6 );
        num_checked += 1;
      }
      BOOST_CHECK_EQUAL( num_checked, 3 );
    }//BOOST_TEST_CONTEXT
  }//for( const Case &c : ... )
}//BOOST_AUTO_TEST_CASE( DisplayedMassFractions )


/** A thickness that is blank, or not finished, must not keep the user from saving the model, opening another spectrum, or closing the tool. */
BOOST_AUTO_TEST_CASE( IncompleteShieldingThickness )
{
  for( const char *text : { "", "1 c" } )
  {
    BOOST_TEST_CONTEXT( "Thickness '" << text << "'" )
    {
      ToolFixture fixture( { make_peak("Cs137",661.66) } );
      auto [state, config] = fixture.state();
      config->shieldings = { sphere( "Fe (iron)", 1.0*PhysicalUnits::cm ) };
      fixture.m_gui->deSerialize( state, ns_keep_peaks );

      vector<ShieldingSelect *> shieldings;
      find_widgets( static_cast<Wt::WWidget *>( fixture.m_gui ), shieldings );
      BOOST_REQUIRE_EQUAL( shieldings.size(), 1 );
      shieldings[0]->thicknessEdit()->setText( text );
      BOOST_CHECK_NO_THROW( shieldings[0]->thicknessEdit()->changed().emit() );

      BOOST_CHECK_NO_THROW( fixture.m_interspec->saveShieldingSourceModelToForegroundSpecMeas() );

      const shared_ptr<SpecMeas> other = uranium_spectrum();
      BOOST_CHECK_NO_THROW( fixture.m_interspec->setSpectrum( other, { *begin(other->sample_numbers()) }, SpecUtils::SpectrumType::Foreground, {} ) );
      BOOST_CHECK( fixture.m_interspec->measurment( SpecUtils::SpectrumType::Foreground ) == other );

      BOOST_CHECK_NO_THROW( fixture.m_interspec->closeShieldingSourceFit() );
    }//BOOST_TEST_CONTEXT
  }//for( loop over thicknesses )
}//BOOST_AUTO_TEST_CASE( IncompleteShieldingThickness )


/** The state of a shielding is part of the state of all the tools that have one, so it has to be written, in a form that can be read,
 also if the thickness is blank or not finished; but it can not be used for calculations then.
 */
BOOST_AUTO_TEST_CASE( ShieldingStateWithIncompleteThickness )
{
  ToolFixture fixture( { make_peak("Cs137",661.66) } );
  ShieldingSelect select;
  Wt::WLineEdit * const edit = select.thicknessEdit();

  for( const string text : { "", " ", "1 c", "0", "2.5", "3 cm (\xC2\xB1 1 cm)" } )
  {
    BOOST_TEST_CONTEXT( "Thickness '" << text << "'" )
    {
      select.setMaterialNameAndThickness( "Fe (iron)", "1 cm" );
      edit->setText( Wt::WString::fromUTF8(text) );
      edit->changed().emit();

      const bool blank = (text.empty() || (text == " ")), understood = (!blank && (text != "1 c"));
      const double thickness = ((text == "2.5") ? 2.5 : ((text.size() > 4) ? 3.0 : 0.0)) * PhysicalUnits::cm;
      BOOST_CHECK_EQUAL( select.isNoShielding(), blank || (text == "0") );
      if( blank )
        BOOST_CHECK_EQUAL( edit->text().toUTF8(), text );
      if( understood )
        BOOST_CHECK_CLOSE_FRACTION( select.toShieldingInfo().m_dimensions[0] + 1.0, thickness + 1.0, 1.0E-6 );
      else
        BOOST_CHECK_THROW( select.toShieldingInfo(), std::exception );

      ShieldingSourceFitCalc::ShieldingInfo from_url, from_xml;
      BOOST_REQUIRE_NO_THROW( from_url.handleAppUrl( select.encodeStateToUrl() ) );
      rapidxml::xml_document<char> doc;
      BOOST_REQUIRE_NO_THROW( select.serialize( &doc ) );
      BOOST_REQUIRE_NO_THROW( from_xml.deSerialize( doc.first_node() ) );
      for( const ShieldingSourceFitCalc::ShieldingInfo &info : { from_url, from_xml } )
      {
        BOOST_REQUIRE( info.m_material );
        BOOST_CHECK_EQUAL( info.m_material->name, "Fe (iron)" );
        BOOST_CHECK_CLOSE_FRACTION( info.m_dimensions[0] + 1.0, thickness + 1.0, 1.0E-6 );
      }
    }//BOOST_TEST_CONTEXT
  }//for( loop over thicknesses )
}//BOOST_AUTO_TEST_CASE( ShieldingStateWithIncompleteThickness )


/** Undoing the removal of a layer must bring back the sources that were in it too, with their activity and age, and redoing it
 must make them point sources again. */
BOOST_AUTO_TEST_CASE( UndoRemovingLayerWithSource )
{
  const SandiaDecay::Nuclide * const u235 = nuclide( "U235" );
  const SandiaDecay::Nuclide * const cs137 = nuclide( "Cs137" );
  const SandiaDecay::Element * const uranium = DecayDataBaseServer::database()->element( 92 );

  ToolFixture fixture( { make_peak("U235",185.7), make_peak("Cs137",661.66) } );
  UndoRedoManager * const undo = fixture.m_interspec->undoRedoManager();
  BOOST_REQUIRE( undo );

  ShieldingSourceFitCalc::TraceSourceInfo trace;
  trace.m_type = GammaInteractionCalc::TraceActivityType::TotalActivity;
  trace.m_fitActivity = true;
  trace.m_nuclide = cs137;
  trace.m_activity = 3.0*PhysicalUnits::microCi;
  trace.m_relaxationDistance = 0.0f;

  // The uranium oxide has U235 as a self-attenuating source, and the iron has Cs137 as a trace source
  const auto set_model = [&](){
    auto [state, config] = fixture.state();
    config->shieldings = { sphere( "UO2", 1.0*PhysicalUnits::cm ), sphere( "Fe (iron)", 0.5*PhysicalUnits::cm ) };
    config->shieldings[0].m_nuclideFractions_[uranium].emplace_back( u235, 0.2, false );
    config->shieldings[1].m_traceSources = { trace };
    config->options.same_age_isotopes = false;
    config->sources = { point_source( "U235", 30.0*PhysicalUnits::year ), point_source( "Cs137", PeakDef::defaultDecayTime(cs137) ) };
    config->sources[0].sourceType = ModelSourceType::Intrinsic;
    config->sources[1].sourceType = ModelSourceType::Trace;
    config->sources[1].activity = trace.m_activity;
    BOOST_REQUIRE_NO_THROW( fixture.m_gui->deSerialize( from_xml( to_xml(state) ), ns_keep_peaks ) );
  };//set_model

  const auto source = [&fixture]( const SandiaDecay::Nuclide * const nuc ) -> SourceFitDef {
    const shared_ptr<const GammaInteractionCalc::ShieldSourceConfig> config = fixture.state().second;
    for( const SourceFitDef &src : config->sources )
    {
      if( src.nuclide == nuc )
        return src;
    }
    BOOST_REQUIRE_MESSAGE( false, "No " << nuc->symbol << " in the model" );
    return SourceFitDef();
  };//source

  for( const size_t layer : { size_t(0), size_t(1) } )
  {
    BOOST_TEST_CONTEXT( (layer ? "Trace source in iron" : "Self-attenuating source in uranium oxide") )
    {
      set_model();
      const SandiaDecay::Nuclide * const nuc = layer ? cs137 : u235;
      const SourceFitDef orig = source( nuc );
      const ModelSourceType type = layer ? ModelSourceType::Trace : ModelSourceType::Intrinsic;
      BOOST_REQUIRE( orig.sourceType == type );

      vector<ShieldingSelect *> selects;
      find_widgets( fixture.m_gui, selects );
      BOOST_REQUIRE_EQUAL( selects.size(), 2 );
      vector<Wt::WPushButton *> buttons;
      find_widgets( static_cast<Wt::WWidget *>( selects[layer] ), buttons );
      Wt::WPushButton *remove = nullptr;
      for( Wt::WPushButton * const button : buttons )
        remove = button->hasStyleClass( "ShieldingDelete" ) ? button : remove;
      BOOST_REQUIRE( remove );

      undo->clearUndoRedu();
      remove->clicked().emit( Wt::WMouseEvent() );

      const auto check_removed = [&](){
        BOOST_CHECK_EQUAL( fixture.m_gui->numberShieldings(), 1 );
        BOOST_CHECK( source( nuc ).sourceType == ModelSourceType::Point );
      };
      const auto check_restored = [&](){
        const shared_ptr<GammaInteractionCalc::ShieldSourceConfig> config = fixture.state().second;
        BOOST_REQUIRE_EQUAL( config->shieldings.size(), 2 );
        const ShieldingInfo &shield = config->shieldings[layer];
        const bool in_layer = layer ? (shield.m_traceSources.size() == 1) && (shield.m_traceSources[0].m_nuclide == cs137)
                                    : (shield.m_nuclideFractions_.size() == 1);
        BOOST_CHECK_MESSAGE( in_layer, nuc->symbol << " is no longer a source in the layer" );
        const SourceFitDef src = source( nuc );
        BOOST_CHECK_MESSAGE( src.sourceType == type, nuc->symbol << " is now a source of type " << static_cast<int>(src.sourceType) );
        BOOST_CHECK_CLOSE( src.activity, orig.activity, 1.0E-3 );
        BOOST_CHECK_CLOSE( src.age, orig.age, 1.0E-3 );
        BOOST_CHECK_EQUAL( src.fitActivity, orig.fitActivity );
        // The source in the other layer is not affected
        BOOST_CHECK( source( layer ? u235 : cs137 ).sourceType == (layer ? ModelSourceType::Intrinsic : ModelSourceType::Trace) );
      };//check_restored

      check_removed();
      BOOST_REQUIRE( undo->canUndo() );
      undo->executeUndo();
      check_restored();
      BOOST_REQUIRE( undo->canRedo() );
      undo->executeRedo();
      check_removed();
      undo->executeUndo();
      check_restored();

      // Once the steps are cleared, there is nothing left to redo
      undo->clearUndoRedu();
      BOOST_CHECK( !undo->canRedo() );
    }//BOOST_TEST_CONTEXT
  }//for( const size_t layer : { size_t(0), size_t(1) } )
}//BOOST_AUTO_TEST_CASE( UndoRemovingLayerWithSource )


/** Lets a test use the "Material" and "Generic" buttons of a shielding. */
struct ShieldingTypeAccess : public ShieldingSelect
{
  static void choose_generic( ShieldingSelect &select, const bool generic ){ (select.*(&ShieldingTypeAccess::handleMaterialTypeToggle))( generic ); }
};//struct ShieldingTypeAccess


/** Switching a material to "Generic" must give what is between the source and the detector: the areal density along the dimension towards
 the detector, which is the one that switching back to a material sets, and that the attenuation is calculated with; also for an outer layer.
 */
BOOST_AUTO_TEST_CASE( MaterialToGenericInEachGeometry )
{
  using GammaInteractionCalc::GeometryType;
  const double cm = PhysicalUnits::cm, g_cm2 = PhysicalUnits::g / PhysicalUnits::cm2;

  struct Case{ GeometryType geometry; string name; size_t dimension; };
  const vector<Case> cases = { { GeometryType::Spherical, "Sphere", 0 }, { GeometryType::CylinderEndOn, "Cylinder, end-on", 1 },
                               { GeometryType::CylinderSideOn, "Cylinder, side-on", 0 }, { GeometryType::Rectangular, "Box", 2 } };

  for( const Case &c : cases )
  {
    for( const size_t layer : { size_t(0), size_t(1) } )
    {
      BOOST_TEST_CONTEXT( c.name << ", " << (layer ? "outer" : "inner") << " layer" )
      {
        ToolFixture fixture( { make_peak("Cs137",661.66) } );
        UndoRedoManager * const undo = fixture.m_interspec->undoRedoManager();
        BOOST_REQUIRE( undo );

        // Undo steps for changes to a shielding are added after the event
        const auto let_posted_functions_run = [&fixture](){
          for( size_t i = 0; i < 10; ++i )
          {
            fixture.m_update_lock.reset();
            fixture.m_env->endRequest();
            std::this_thread::sleep_for( std::chrono::milliseconds(20) );
            fixture.m_env->startRequest();
            fixture.m_update_lock.reset( new Wt::WApplication::UpdateLock( fixture.m_app ) );
          }
        };//let_posted_functions_run

        // All the dimensions are different, and none is what a new shielding has
        auto [state, config] = fixture.state();
        config->geometry = c.geometry;
        config->distance = 100.0*cm;
        config->shieldings = { sphere( "Al (aluminum)", 0.0 ), sphere( "Fe (iron)", 0.0 ) };
        const double dims[2][3] = { { 2.0*cm, 3.0*cm, 4.0*cm }, { 5.0*cm, 6.0*cm, 7.0*cm } };
        const size_t num_dims = (c.geometry == GeometryType::Spherical) ? 1 : ((c.geometry == GeometryType::Rectangular) ? 3 : 2);
        for( size_t i = 0; i < 2; ++i )
        {
          config->shieldings[i].m_geometry = c.geometry;
          for( size_t dim = 0; dim < num_dims; ++dim )
            config->shieldings[i].m_dimensions[dim] = dims[i][dim];
        }
        BOOST_REQUIRE_NO_THROW( fixture.m_gui->deSerialize( state, ns_keep_peaks ) );
        let_posted_functions_run();
        undo->clearUndoRedu();

        const auto shielding = [&fixture,layer]() -> ShieldingSelect & {
          vector<ShieldingSelect *> found;
          find_widgets( static_cast<Wt::WWidget *>( fixture.m_gui ), found );
          BOOST_REQUIRE_EQUAL( found.size(), 2 );
          return *found[layer];
        };
        const auto check_material = [&]( const string &when ){
          BOOST_TEST_CONTEXT( when )
          {
            const ShieldingInfo info = shielding().toShieldingInfo();
            BOOST_REQUIRE( !info.m_isGenericMaterial && info.m_material );
            BOOST_CHECK( info.m_geometry == c.geometry );
            for( size_t dim = 0; dim < num_dims; ++dim )
              BOOST_CHECK_CLOSE( info.m_dimensions[dim]/cm, dims[layer][dim]/cm, 0.1 );
          }
        };//check_material
        const double expected_ad = config->shieldings[layer].m_material->density * dims[layer][c.dimension];
        const auto check_generic = [&]( const string &when ){
          BOOST_TEST_CONTEXT( when )
          {
            BOOST_REQUIRE( shielding().isGenericMaterial() );
            BOOST_CHECK_CLOSE( shielding().arealDensity()/g_cm2, expected_ad/g_cm2, 0.1 );
            BOOST_CHECK_CLOSE( shielding().atomicNumber(), (layer ? 26.0 : 13.0), 0.1 );
          }
        };//check_generic

        check_material( "At first" );
        ShieldingTypeAccess::choose_generic( shielding(), true );
        check_generic( "Generic" );
        let_posted_functions_run();
        BOOST_REQUIRE( undo->canUndo() );
        undo->executeUndo();
        check_material( "Undone" );
        undo->executeRedo();
        check_generic( "Redone" );
        undo->executeUndo();
        let_posted_functions_run();

        ShieldingTypeAccess::choose_generic( shielding(), true );
        ShieldingTypeAccess::choose_generic( shielding(), false );
        check_material( "Back to a material" );
      }//BOOST_TEST_CONTEXT
    }//for( loop over layers )
  }//for( loop over geometries )
}//BOOST_AUTO_TEST_CASE( MaterialToGenericInEachGeometry )


/** A generic shielding stays in the geometry of the tool when it comes from a saved model, or from redoing the switch to "Generic";
 else, choosing "Material" then gives it the input for the thickness of a sphere, which the rest of the tool can not use.
 */
BOOST_AUTO_TEST_CASE( GenericShieldingKeepsGeometry )
{
  using GammaInteractionCalc::GeometryType;
  const double cm = PhysicalUnits::cm;

  for( const GeometryType geometry : { GeometryType::Spherical, GeometryType::CylinderEndOn, GeometryType::CylinderSideOn, GeometryType::Rectangular } )
  {
    BOOST_TEST_CONTEXT( "Geometry " << static_cast<int>(geometry) )
    {
      ToolFixture fixture( { make_peak("Cs137",661.66) } );
      auto [state, config] = fixture.state();
      config->geometry = geometry;
      config->distance = 100.0*cm;
      ShieldingInfo generic;
      generic.m_geometry = GeometryType::NumGeometryType;
      generic.m_isGenericMaterial = true;
      generic.m_forFitting = true;
      generic.m_dimensions[0] = 26.0;
      generic.m_dimensions[1] = 7.874*PhysicalUnits::g/PhysicalUnits::cm2;
      config->shieldings = { generic };
      BOOST_REQUIRE_NO_THROW( fixture.m_gui->deSerialize( from_xml( to_xml(state) ), ns_keep_peaks ) );

      vector<ShieldingSelect *> found;
      find_widgets( static_cast<Wt::WWidget *>( fixture.m_gui ), found );
      BOOST_REQUIRE_EQUAL( found.size(), 1 );
      BOOST_CHECK_EQUAL( static_cast<int>( found[0]->geometry() ), static_cast<int>( geometry ) );

      ShieldingTypeAccess::choose_generic( *found[0], false );
      const ShieldingInfo info = found[0]->toShieldingInfo();
      BOOST_CHECK_EQUAL( static_cast<int>( info.m_geometry ), static_cast<int>( geometry ) );
      const size_t dimension = (geometry == GeometryType::CylinderEndOn) ? 1 : ((geometry == GeometryType::Rectangular) ? 2 : 0);
      BOOST_CHECK_CLOSE( info.m_dimensions[dimension]/cm, 1.0, 0.1 );
    }//BOOST_TEST_CONTEXT
  }//for( loop over geometries )
}//BOOST_AUTO_TEST_CASE( GenericShieldingKeepsGeometry )


/** If set, deleted memory is overwritten, and not given to anything else, so that using it does not go unnoticed. */
std::atomic<bool> g_overwrite_deleted( false );

#if( (defined(__APPLE__) || defined(__linux__)) && !defined(__SANITIZE_ADDRESS__) )
void operator delete( void *ptr ) noexcept
{
  if( ptr && g_overwrite_deleted )
  {
#if( defined(__APPLE__) )
    memset( ptr, 0x55, malloc_size( ptr ) );
#else
    memset( ptr, 0x55, malloc_usable_size( ptr ) );
#endif
    return;
  }
  free( ptr );
}

void operator delete( void *ptr, std::size_t ) noexcept
{
  operator delete( ptr );
}
#endif


/** The state of a shielding is noted, for undo and redo, only after the event that changed it; the shielding may be gone by then.

 If the deleted shielding is used, this test crashes, so it is the last one, since the ones after it would then not be run.
 */
BOOST_AUTO_TEST_CASE( ShieldingRemovedInEventThatChangedIt )
{
  // On phones, the shieldings are in a tab that is not shown at first
  for( const bool phone : { false, true } )
  {
    ToolFixture fixture( { make_peak("Cs137",661.66) }, phone );
    BOOST_REQUIRE_EQUAL( fixture.m_interspec->isPhone(), phone );
    UndoRedoManager * const undo = fixture.m_interspec->undoRedoManager();
    BOOST_REQUIRE( undo );

    const auto let_posted_functions_run = [&fixture](){
      for( size_t i = 0; i < 10; ++i )
      {
        fixture.m_update_lock.reset();
        fixture.m_env->endRequest();
        std::this_thread::sleep_for( std::chrono::milliseconds(20) );
        fixture.m_env->startRequest();
        fixture.m_update_lock.reset( new Wt::WApplication::UpdateLock( fixture.m_app ) );
      }
    };//let_posted_functions_run

    const auto shielding = [&fixture]() -> ShieldingSelect * {
      vector<ShieldingSelect *> found;
      find_widgets( static_cast<Wt::WWidget *>( fixture.m_gui ), found );
      BOOST_REQUIRE_EQUAL( found.size(), 1 );
      return found[0];
    };

    const auto enter_thickness = [&shielding]( const string &thickness ){
      shielding()->thicknessEdit()->setText( thickness );
      shielding()->thicknessEdit()->changed().emit();
    };

    const DisplayState no_shielding = fixture.state().first;
    BOOST_REQUIRE( no_shielding.config && no_shielding.config->shieldings.empty() );
    auto [state, config] = fixture.state();
    config->shieldings = { sphere( "Fe (iron)", 1.0*PhysicalUnits::cm ) };

    for( const bool by_undo : { false, true } )
    {
      BOOST_TEST_CONTEXT( (by_undo ? "Changed by undo" : "Changed by the user") << (phone ? ", phone" : "") )
      {
        fixture.m_gui->deSerialize( state, ns_keep_peaks );
        let_posted_functions_run();
        undo->clearUndoRedu();
        enter_thickness( "2 cm" );

        if( by_undo )
        {
          let_posted_functions_run();
          BOOST_REQUIRE( undo->canUndo() );
          undo->executeUndo();
          BOOST_CHECK_CLOSE( shielding()->thickness(), 1.0*PhysicalUnits::cm, 1.0E-4 );
        }

        // Another model is loaded in the same event, like by a second undo, which removes the shielding
        g_overwrite_deleted = true;
        fixture.m_gui->deSerialize( no_shielding, ns_keep_peaks );
        g_overwrite_deleted = false;
        BOOST_REQUIRE_EQUAL( fixture.m_gui->numberShieldings(), 0 );
        let_posted_functions_run();
        BOOST_CHECK_EQUAL( fixture.m_gui->numberShieldings(), 0 );
      }//BOOST_TEST_CONTEXT
    }//for( const bool by_undo : { false, true } )
  }//for( const bool phone : { false, true } )
}//BOOST_AUTO_TEST_CASE( ShieldingRemovedInEventThatChangedIt )
