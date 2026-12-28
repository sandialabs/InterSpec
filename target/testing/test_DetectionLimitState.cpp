/* InterSpec: an application to analyze spectral gamma radiation data.

 Copyright 2018 National Technology & Engineering Solutions of Sandia, LLC (NTESS).
 Under the terms of Contract DE-NA0003525 with NTESS, the U.S. Government retains certain
 rights in this software.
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

// Must be defined before Windows.h (or any header that includes it) is included; see CLAUDE.md.
#ifdef _WIN32
  #define WIN32_LEAN_AND_MEAN
  #include <winsock2.h>
  #include <windows.h>
#endif

#include "InterSpec_config.h"

#include <cmath>
#include <chrono>
#include <string>
#include <memory>
#include <thread>
#include <vector>
#include <iostream>

#define BOOST_TEST_MODULE TestDetectionLimitState
#include <boost/test/included/unit_test.hpp>

#include <Wt/WText.h>
#include <Wt/WLocale.h>
#include <Wt/WCheckBox.h>
#include <Wt/WLineEdit.h>
#include <Wt/WApplication.h>
#include <Wt/Test/WTestEnvironment.h>

#include "SpecUtils/SpecFile.h"
#include "SpecUtils/Filesystem.h"
#include "SpecUtils/StringAlgo.h"

#include "InterSpec/PeakDef.h"
#include "InterSpec/FluxTool.h"
#include "InterSpec/SpecMeas.h"
#include "InterSpec/GammaXsGui.h"
#include "InterSpec/PhysicalUnits.h"
#include "InterSpec/PhysicalUnitsLocalized.h"
#include "InterSpec/NuclideSourceEnter.h"
#include "InterSpec/DecayDataBaseServer.h"
#include "InterSpec/DetectorPeakResponse.h"
#include "InterSpec/InterSpec.h"
#include "InterSpec/InterSpecApp.h"
#include "InterSpec/DataBaseUtils.h"
#include "InterSpec/InterSpecUser.h"
#include "InterSpec/UndoRedoManager.h"
#include "InterSpec/DoseCalcWidget.h"
#include "InterSpec/ShieldingSelect.h"
#include "InterSpec/DetectionLimitCalc.h"
#include "InterSpec/D3SpectrumDisplayDiv.h"
#include "InterSpec/DetectionLimitTool.h"
#include "InterSpec/DetectionLimitSimple.h"
#include "InterSpec/SimpleActivityCalc.h"
#include "InterSpec/ExportSpecFileCAM.h"
#include "InterSpec/ShieldingSourceDisplay.h"
#include "InterSpec/NativeFloatSpinBox.h"
#include "InterSpec/ReferencePhotopeakDisplay.h"

using namespace std;
using namespace boost::unit_test;


/** The state a detection-limit URI encodes has to keep decoding forever: both tools persist it in
 the database and in QR codes.  These cases pin the grammar and, above all, the migration of the
 retired "assume no signal is present" continuum option - which must never be reinterpreted
 silently, because it measured about 40% coverage where 95% was claimed.

 Deliberately tests the pure helpers rather than the widgets: the migration decision is the part
 that can silently change what a saved number means, and it needs no Wt session to check.
 */

namespace
{
  /** Convenience wrapper: decodes a token and returns the whole outcome. */
  struct Decoded
  {
    bool recognized = false;
    DetectionLimitCalc::DeconContinuumNorm norm = DetectionLimitCalc::DeconContinuumNorm::Floating;
    DetectionLimitCalc::DeconMeasurementModel model
          = DetectionLimitCalc::DeconMeasurementModel::CurrentSpectrum;
    bool migrated = false;
  };

  /** Decodes twice from OPPOSITE seeds and requires the two runs to agree.

   Seeding once cannot detect an output the function never writes: whichever seed you pick happens
   to equal the expected value for some token, and the assertion on it silently goes vacuous.  (It
   did: seeding `BackgroundReference`/`migrated=true` made both of the assertions that
   `DeprecatedTokensMigrateVisibly` exists to make unfalsifiable.)  Two seedings have no such blind
   spot - an unwritten output shows up as a disagreement whatever the token.
   */
  Decoded decode( const string &token )
  {
    Decoded a, b;

    a.norm = DetectionLimitCalc::DeconContinuumNorm::FixedByFullRange;
    a.model = DetectionLimitCalc::DeconMeasurementModel::BackgroundReference;
    a.migrated = true;
    a.recognized = DetectionLimitCalc::decode_continuum_norm_token( token, a.norm, a.model,
                                                                    a.migrated );

    b.norm = DetectionLimitCalc::DeconContinuumNorm::FixedByEdges;
    b.model = DetectionLimitCalc::DeconMeasurementModel::CurrentSpectrum;
    b.migrated = false;
    b.recognized = DetectionLimitCalc::decode_continuum_norm_token( token, b.norm, b.model,
                                                                    b.migrated );

    BOOST_REQUIRE_MESSAGE( a.recognized == b.recognized,
                          "decode of '" << token << "' depended on the seed values" );

    // Only meaningful when recognized: the contract for an unrecognized token is to leave the
    //  outputs untouched, so the two seedings are *supposed* to differ there.
    if( a.recognized )
    {
      BOOST_REQUIRE_MESSAGE( a.norm == b.norm,
                            "decode left `norm` unwritten for '" << token << "'" );
      BOOST_REQUIRE_MESSAGE( a.model == b.model,
                            "decode left `model` unwritten for '" << token << "'" );
      BOOST_REQUIRE_MESSAGE( a.migrated == b.migrated,
                            "decode left `migrated` unwritten for '" << token << "'" );
    }

    return a;
  }
}//namespace


BOOST_AUTO_TEST_CASE( Ver1ContinuumTokensStillDecode )
{
  using namespace DetectionLimitCalc;

  // Simple MDA, VER=1 vocabulary.  "UNKNOWN" and "FIXED" describe continuum treatments that still
  // exist, so they decode unchanged and raise no notice.
  const Decoded unknown = decode( "UNKNOWN" );
  BOOST_REQUIRE( unknown.recognized );
  BOOST_CHECK( unknown.norm == DeconContinuumNorm::Floating );
  BOOST_CHECK( unknown.model == DeconMeasurementModel::CurrentSpectrum );
  BOOST_CHECK( !unknown.migrated );

  const Decoded fixed = decode( "FIXED" );
  BOOST_REQUIRE( fixed.recognized );
  BOOST_CHECK( fixed.norm == DeconContinuumNorm::FixedByEdges );
  BOOST_CHECK( fixed.model == DeconMeasurementModel::CurrentSpectrum );
  BOOST_CHECK( !fixed.migrated );

  // The old decoders matched by prefix, and abbreviated tokens are in the wild.
  BOOST_CHECK( decode("UNK").norm == DeconContinuumNorm::Floating );
  BOOST_CHECK( decode("FIX").norm == DeconContinuumNorm::FixedByEdges );
  BOOST_CHECK( decode("NOS").migrated );

  // Case-insensitive, as every other token in these URIs is.
  BOOST_CHECK( decode("unknown").norm == DeconContinuumNorm::Floating );
  BOOST_CHECK( decode("Fixed").norm == DeconContinuumNorm::FixedByEdges );
}//BOOST_AUTO_TEST_CASE( Ver1ContinuumTokensStillDecode )


BOOST_AUTO_TEST_CASE( DeprecatedTokensMigrateVisibly )
{
  using namespace DetectionLimitCalc;

  // The whole point of the migration: NOSIG (Simple, v1) and FULL (Tool, v1) were the retired
  // "assume no signal is present" option.  It was never a continuum treatment - it asserted the
  // spectrum is signal-free and predicted a future measurement from it - so it becomes a floating
  // continuum on a background-reference measurement, and the caller is told.
  for( const char * const token : { "NOSIG", "FULL", "nosig", "full", "NOS" } )
  {
    const Decoded d = decode( token );
    BOOST_REQUIRE_MESSAGE( d.recognized, "token '" << token << "' was not recognized" );
    BOOST_CHECK_MESSAGE( d.norm == DeconContinuumNorm::Floating,
                        "token '" << token << "' did not migrate to a floating continuum" );
    BOOST_CHECK_MESSAGE( d.model == DeconMeasurementModel::BackgroundReference,
                        "token '" << token << "' did not migrate to a background reference" );
    BOOST_CHECK_MESSAGE( d.migrated,
                        "token '" << token << "' migrated SILENTLY - the notice would not fire" );
  }

  // ... and the treatments that were not retired must NOT raise a notice, or the warning becomes
  // noise the user learns to ignore.
  for( const char * const token : { "UNKNOWN", "FIXED", "FLOAT", "EDGES" } )
    BOOST_CHECK_MESSAGE( !decode(token).migrated, "token '" << token << "' raised a spurious notice" );
}//BOOST_AUTO_TEST_CASE( DeprecatedTokensMigrateVisibly )


BOOST_AUTO_TEST_CASE( Ver2TokensRoundTrip )
{
  using namespace DetectionLimitCalc;

  for( const DeconContinuumNorm norm : { DeconContinuumNorm::Floating,
                                         DeconContinuumNorm::FixedByEdges } )
  {
    const string token = continuum_norm_token( norm );

    const Decoded d = decode( token );
    BOOST_REQUIRE_MESSAGE( d.recognized, "emitted token '" << token << "' does not decode" );
    BOOST_CHECK( d.norm == norm );
    BOOST_CHECK( d.model == DeconMeasurementModel::CurrentSpectrum );
    BOOST_CHECK( !d.migrated );
  }

  BOOST_CHECK_EQUAL( continuum_norm_token( DeconContinuumNorm::Floating ), "FLOAT" );
  BOOST_CHECK_EQUAL( continuum_norm_token( DeconContinuumNorm::FixedByEdges ), "EDGES" );

  // The deprecated value must never be written back out - a state carrying it is migrated on
  // decode, so re-emitting it would resurrect the retired option in a freshly saved URI.
  BOOST_CHECK_THROW( continuum_norm_token( DeconContinuumNorm::FixedByFullRange ), std::exception );
}//BOOST_AUTO_TEST_CASE( Ver2TokensRoundTrip )


BOOST_AUTO_TEST_CASE( UnknownTokenIsRejectedNotGuessed )
{
  using namespace DetectionLimitCalc;

  // An unrecognized token must leave the outputs alone so the caller can log and keep its default,
  // rather than have a typo silently select a different statistical treatment.
  for( const char * const token : { "BOGUS", "", "F", "NO", "FI" } )
  {
    DeconContinuumNorm norm = DeconContinuumNorm::FixedByEdges;
    DeconMeasurementModel model = DeconMeasurementModel::BackgroundReference;
    bool migrated = true;

    const bool ok = decode_continuum_norm_token( token, norm, model, migrated );
    BOOST_CHECK_MESSAGE( !ok, "token '" << token << "' was accepted but should not be" );
    if( !ok )
    {
      BOOST_CHECK( norm == DeconContinuumNorm::FixedByEdges );
      BOOST_CHECK( model == DeconMeasurementModel::BackgroundReference );
      BOOST_CHECK( migrated );
    }
  }
}//BOOST_AUTO_TEST_CASE( UnknownTokenIsRejectedNotGuessed )


BOOST_AUTO_TEST_CASE( ComboIndexMappingIsGuarded )
{
  using namespace DetectionLimitCalc;

  // Simple MDA's continuum combo used to run index 1 -> FixedByFullRange, index 2 -> FixedByEdges,
  // the reverse of the enum for two of three values, with no static_assert guarding it.  Both
  // widgets and both URL decoders now share this mapping.
  BOOST_CHECK_EQUAL( num_selectable_continuum_norms(), 2 );

  BOOST_CHECK( continuum_norm_from_index(0) == DeconContinuumNorm::Floating );
  BOOST_CHECK( continuum_norm_from_index(1) == DeconContinuumNorm::FixedByEdges );
  BOOST_CHECK_EQUAL( index_from_continuum_norm( DeconContinuumNorm::Floating ), 0 );
  BOOST_CHECK_EQUAL( index_from_continuum_norm( DeconContinuumNorm::FixedByEdges ), 1 );

  // The deprecated value has no combo slot; asking for one means a stored state reached a widget
  // without being migrated, which must fail loudly rather than display as something else.
  BOOST_CHECK_THROW( index_from_continuum_norm( DeconContinuumNorm::FixedByFullRange ),
                     std::exception );

  // Out-of-range indices throw rather than silently selecting the first entry.
  BOOST_CHECK_THROW( continuum_norm_from_index(-1), std::exception );
  BOOST_CHECK_THROW( continuum_norm_from_index(2), std::exception );

  BOOST_CHECK( measurement_model_from_index(0) == DeconMeasurementModel::CurrentSpectrum );
  BOOST_CHECK( measurement_model_from_index(1) == DeconMeasurementModel::BackgroundReference );
  BOOST_CHECK_EQUAL( index_from_measurement_model( DeconMeasurementModel::CurrentSpectrum ), 0 );
  BOOST_CHECK_EQUAL( index_from_measurement_model( DeconMeasurementModel::BackgroundReference ), 1 );
  BOOST_CHECK_THROW( measurement_model_from_index(2), std::exception );

  BOOST_CHECK( limit_type_from_index(0) == DeconLimitType::OneSidedUpperLimit );
  BOOST_CHECK( limit_type_from_index(1) == DeconLimitType::CentralInterval );
  BOOST_CHECK_EQUAL( index_from_limit_type( DeconLimitType::OneSidedUpperLimit ), 0 );
  BOOST_CHECK_EQUAL( index_from_limit_type( DeconLimitType::CentralInterval ), 1 );
  BOOST_CHECK_THROW( limit_type_from_index(2), std::exception );
}//BOOST_AUTO_TEST_CASE( ComboIndexMappingIsGuarded )


namespace
{
/** Points InterSpec at its data directory; the round-trip cases below need a real session, and a
 session needs the decay database.  Same `--datadir=` convention the other test targets use.
 */
void set_state_test_data_dir()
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

  SpecUtils::ireplace_all( datadir, "%20", " " );

  if( datadir.empty() )
  {
    for( const char * const d : { "data", "../data", "../../data", "../../../data" } )
    {
      if( SpecUtils::is_file( SpecUtils::append_path(d, "sandia.decay.xml") ) )
      {
        datadir = d;
        break;
      }
    }
  }//if( datadir.empty() )

  const string decay_file = SpecUtils::append_path( datadir, "sandia.decay.xml" );
  BOOST_REQUIRE_MESSAGE( SpecUtils::is_file(decay_file),
                        "sandia.decay.xml not at '" << decay_file << "'" );
  BOOST_REQUIRE_NO_THROW( InterSpec::setStaticDataDirectory( datadir ) );
}//set_state_test_data_dir()
}//namespace


/** The tools' own URI round trip, which is what undo/redo actually rides on.

 The cases above test the pure token helpers.  They cannot see the thing that breaks undo/redo in
 practice: a control whose value `encodeStateToUrl()` does not write, or writes but
 `handleAppUrl()` does not read.  Either way the two states encode to the same string, so
 `render()`'s `sameAsPrev` check records no undo step and the change simply cannot be undone - and
 nothing fails loudly, which is why it needs a test rather than a review.

 The invariant checked is `encode -> decode -> encode` stability, plus, for each control, that
 changing it changes the URI.  Both need a real widget, hence a Wt test session.
 */
namespace
{
/** A minimal InterSpec session with a spectrum loaded, enough to build the two tools. */
class ToolSessionFixture
{
public:
  std::unique_ptr<Wt::Test::WTestEnvironment> m_env;
  InterSpecApp *m_app = nullptr;
  std::unique_ptr<Wt::WApplication::UpdateLock> m_lock;
  InterSpec *m_interspec = nullptr;

  ToolSessionFixture()
  {
    set_state_test_data_dir();

    string app_root = SpecUtils::append_path( InterSpec::staticDataDirectory(), ".." );
    app_root = SpecUtils::lexically_normalize_path( app_root );

    m_env.reset( new Wt::Test::WTestEnvironment( "", "", Wt::EntryPointType::Application ) );
    m_env->setAppRoot( app_root );
    m_app = new InterSpecApp( *m_env );
    m_lock.reset( new Wt::WApplication::UpdateLock(m_app) );
    m_interspec = m_app->viewer();
    BOOST_REQUIRE( m_interspec );

    // Both tools need a foreground before they will compute anything.
    const string spec = SpecUtils::append_path( InterSpec::staticDataDirectory(),
                    "reference_spectra/Common_Field_Nuclides/Detective X/Br82_Unshielded.txt" );
    BOOST_REQUIRE_MESSAGE( SpecUtils::is_file(spec), "test spectrum not at '" << spec << "'" );

    auto meas = std::make_shared<SpecMeas>();
    BOOST_REQUIRE( meas->load_file( spec, SpecUtils::ParserType::Auto, spec ) );
    BOOST_REQUIRE( meas->num_measurements() > 0 );
    const std::shared_ptr<const SpecUtils::Measurement> m = meas->measurement_at_index( 0 );
    BOOST_REQUIRE( !!m );

    // The Detection Confidence Tool builds one row per gamma line, and it needs a detector response
    //  with resolution information to give each row a region of interest.  Without one there are no
    //  rows at all, and the per-row half of the state round trip would go untested.
    auto drf = std::make_shared<DetectorPeakResponse>();
    drf->setIntrinsicEfficiencyFormula( "exp(-343.63 + 269.10*log(x) - 83.80*log(x)^2"
                                        " + 12.44*log(x)^3 - 0.708*log(x)^4)",
                                        2.54f*PhysicalUnits::cm, PhysicalUnits::keV,
                                        0.0f, 0.0f,
                                        DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic );
    drf->setFwhmCoefficients( std::vector<float>{ 1.5f, 0.035f },
                             DetectorPeakResponse::ResolutionFnctForm::kSqrtPolynomial );
    BOOST_REQUIRE( drf->isValid() && drf->hasResolutionInfo() );
    meas->setDetector( drf );

    m_interspec->setSpectrum( meas, {m->sample_number()}, SpecUtils::SpectrumType::Foreground, {} );
  }

  ~ToolSessionFixture()
  {
    // `m_app` is owned by the environment - deleting it here as well crashes during teardown,
    //  after the test body has already passed, which reads confusingly as a product failure.
    m_lock.reset();
    m_env.reset();
    m_interspec = nullptr;
    m_app = nullptr;
  }
};//class ToolSessionFixture
}//namespace


BOOST_AUTO_TEST_CASE( SimpleMdaStateRoundTrips )
{
  ToolSessionFixture fixture;

  DetectionLimitSimpleWindow * const window = fixture.m_interspec->showSimpleMdaWindow();
  BOOST_REQUIRE( window && window->tool() );
  DetectionLimitSimple * const tool = window->tool();

  // A state exercising every control the tool serializes, including the ones this increment
  //  touched: the measurement model, the continuum type, and the planned measurement time.
  const string uri = "DECON?VER=2.1&NUC=Cs137&ENERGY=661.657&DIST=100 cm&LROI=640&UROI=680"
                     "&CL=95&NSIDE=4&MODEL=BACKREF&CONTNORM=FLOAT&CONTTYPE=QUAD&SCALE=1800s"
                     "&ADV=1&ALPHA=0.02&BETA=0.1&DISTUNCERT=2 cm&EFFUNCERT=5";

  BOOST_REQUIRE_NO_THROW( tool->handleAppUrl( uri ) );

  const string once = tool->encodeStateToUrl();
  BOOST_REQUIRE( !once.empty() );

  // Decoding what we just encoded, then encoding again, must give the same string.  Anything the
  //  encoder writes but the decoder drops (or vice versa) shows up right here.
  BOOST_REQUIRE_NO_THROW( tool->handleAppUrl( once ) );
  const string twice = tool->encodeStateToUrl();

  BOOST_CHECK_MESSAGE( once == twice,
                      "Simple MDA state did not survive a round trip:\n  first:  " << once
                      << "\n  second: " << twice );

  // And the settings this increment cares about have to actually be in there - a round trip is
  //  stable if a field is dropped by *both* halves, so stability alone is not enough.
  BOOST_CHECK_MESSAGE( once.find("MODEL=BACKREF") != string::npos,
                      "measurement model missing from encoded state: " << once );
  BOOST_CHECK_MESSAGE( once.find("CONTTYPE=QUAD") != string::npos,
                      "continuum type missing from encoded state: " << once );
  BOOST_CHECK_MESSAGE( once.find("SCALE=") != string::npos,
                      "planned measurement time missing from encoded state: " << once );
  BOOST_CHECK_MESSAGE( SpecUtils::istarts_with(once, "DECON"),
                      "calculation method missing from encoded state: " << once );

  // Changing a setting must change the URI, or `render()` sees `sameAsPrev` and records no undo
  //  step.  Flipping the measurement model is the one this increment added behaviour to.
  const string backref_uri = tool->encodeStateToUrl();
  string current_uri = backref_uri;
  SpecUtils::ireplace_all( current_uri, "MODEL=BACKREF", "MODEL=CUR" );
  BOOST_REQUIRE( current_uri != backref_uri );

  BOOST_REQUIRE_NO_THROW( tool->handleAppUrl( current_uri ) );
  const string after_current = tool->encodeStateToUrl();
  BOOST_CHECK_MESSAGE( after_current != backref_uri,
                      "switching the measurement model left the encoded state unchanged, so the"
                      " change cannot be undone" );
  BOOST_CHECK_MESSAGE( after_current.find("MODEL=CUR") != string::npos,
                      "measurement model did not switch: " << after_current );

  // ---- the "Advanced" section ------------------------------------------------------------------
  BOOST_CHECK_MESSAGE( once.find("ADV=1") != string::npos,
                      "advanced checkbox missing from encoded state: " << once );
  BOOST_CHECK_MESSAGE( once.find("ALPHA=") != string::npos,
                      "alpha missing from encoded state: " << once );
  BOOST_CHECK_MESSAGE( once.find("BETA=") != string::npos,
                      "beta missing from encoded state: " << once );
  BOOST_CHECK_MESSAGE( once.find("DISTUNCERT=") != string::npos,
                      "distance uncertainty missing from encoded state: " << once );
  BOOST_CHECK_MESSAGE( once.find("EFFUNCERT=") != string::npos,
                      "efficiency uncertainty missing from encoded state: " << once );

  // Turning "Advanced" off has to change the URI, or the change cannot be undone.
  {
    string adv_off = once;
    SpecUtils::ireplace_all( adv_off, "&ADV=1", "" );
    BOOST_REQUIRE( adv_off != once );

    BOOST_REQUIRE_NO_THROW( tool->handleAppUrl( adv_off ) );
    const string after_adv_off = tool->encodeStateToUrl();
    BOOST_CHECK_MESSAGE( after_adv_off.find("ADV=1") == string::npos,
                        "advanced checkbox stayed on after being removed from the URI: "
                        << after_adv_off );
    BOOST_CHECK_MESSAGE( after_adv_off != once,
                        "turning the advanced section off left the encoded state unchanged, so the"
                        " change cannot be undone" );
  }

  // Alpha and beta track the confidence level until edited, and the ALPHA/BETA tokens are how that
  //  latch is encoded.  A state without ALPHA must come back still tracking - otherwise loading a
  //  state, then changing the confidence level, silently stops moving the error rates.  A plain
  //  round trip cannot see this: both halves agree on a value either way.
  {
    const string tracking = "CURRIE?VER=2.1&NUC=Cs137&ENERGY=661.657&DIST=100 cm&LROI=640&UROI=680"
                            "&CL=95&NSIDE=4&MODEL=CUR&ADV=1";
    BOOST_REQUIRE_NO_THROW( tool->handleAppUrl( tracking ) );

    const string no_alpha = tool->encodeStateToUrl();
    BOOST_CHECK_MESSAGE( no_alpha.find("ADV=1") != string::npos, no_alpha );
    BOOST_CHECK_MESSAGE( no_alpha.find("ALPHA=") == string::npos,
                        "alpha latched by a state that never set it, so it has stopped following"
                        " the confidence level: " << no_alpha );
    BOOST_CHECK_MESSAGE( no_alpha.find("BETA=") == string::npos,
                        "beta latched by a state that never set it: " << no_alpha );
    BOOST_CHECK_MESSAGE( no_alpha.find("DISTUNCERT=") == string::npos,
                        "distance uncertainty survived a state that did not carry it: " << no_alpha );
    BOOST_CHECK_MESSAGE( no_alpha.find("EFFUNCERT=") == string::npos,
                        "efficiency uncertainty survived a state that did not carry it: " << no_alpha );

    // ...and it must still round trip in that un-latched condition.
    BOOST_REQUIRE_NO_THROW( tool->handleAppUrl( no_alpha ) );
    BOOST_CHECK_MESSAGE( tool->encodeStateToUrl() == no_alpha,
                        "un-latched advanced state did not survive a round trip" );
  }

  // A VER=2 URI predates the advanced section entirely, and must decode to Advanced-off rather than
  //  inheriting whatever the tool happened to be showing.
  {
    const string legacy = "CURRIE?VER=2&NUC=Cs137&ENERGY=661.657&DIST=100 cm&LROI=640&UROI=680"
                          "&CL=95&NSIDE=4&MODEL=CUR";
    BOOST_REQUIRE_NO_THROW( tool->handleAppUrl( legacy ) );

    const string from_legacy = tool->encodeStateToUrl();
    BOOST_CHECK_MESSAGE( from_legacy.find("ADV=") == string::npos,
                        "a pre-advanced URI left the advanced section on: " << from_legacy );
    BOOST_CHECK_MESSAGE( from_legacy.find("DISTUNCERT=") == string::npos,
                        "a pre-advanced URI left a stale distance uncertainty: " << from_legacy );
  }
}// BOOST_AUTO_TEST_CASE( SimpleMdaStateRoundTrips )


namespace
{
/** The first text input within `parent` that has the text; nullptr if there is none. */
Wt::WLineEdit *find_edit( Wt::WWidget *parent, const string &text )
{
  for( Wt::WWidget * const child : parent->children() )
  {
    Wt::WLineEdit *edit = dynamic_cast<Wt::WLineEdit *>( child );
    if( !edit || (edit->text().toUTF8() != text) )
      edit = find_edit( child, text );
    if( edit )
      return edit;
  }

  return nullptr;
}//find_edit(...)


/** The CNF export options, with the efficiency to be written. */
class CnfOptions : public ExportSpecFileCAM::GenieCnfOptionsWidget
{
public:
  using ExportSpecFileCAM::GenieCnfOptionsWidget::GenieCnfOptionsWidget;
  void setWriteEfficiency()
  {
    m_writeEfficiencyCb->setChecked( true );
    handleEfficiencyOrEnergyCalChanged();
  }
};//class CnfOptions
}//namespace


/** The distance inputs mark a number without a unit as valid, so take it: to be in cm, as in the Activity/Shielding Fit. */
BOOST_AUTO_TEST_CASE( DistanceWithoutUnit )
{
  ToolSessionFixture fixture;

  const auto check = []( Wt::WWidget *tool, const string &initial, const string &name ){
    Wt::WLineEdit * const edit = find_edit( tool, initial );
    BOOST_REQUIRE_MESSAGE( edit, "No distance input found for the " << name );
    edit->setText( "50" );
    BOOST_CHECK( edit->validate() == Wt::ValidationState::Valid );
    edit->changed().emit();
    BOOST_CHECK_MESSAGE( edit->text().toUTF8() == "50 cm", "The distance of the " << name << " is '" << edit->text().toUTF8() << "'" );
  };//check

  DetectionLimitSimpleWindow * const simple = fixture.m_interspec->showSimpleMdaWindow();
  BOOST_REQUIRE( simple && simple->tool() );
  check( simple->tool(), "100 cm", "simple MDA tool" );

  DetectionLimitWindow * const window = fixture.m_interspec->createDetectionLimitTool();
  BOOST_REQUIRE( window && window->tool() );
  check( window->tool(), "100 cm", "detection limit tool, for an activity limit" );
  check( window->tool(), "1m", "detection limit tool, for a distance limit" );

  FluxToolWindow * const flux = fixture.m_interspec->createFluxTool();
  BOOST_REQUIRE( flux );
  check( flux, "100 cm", "flux tool" );

  const shared_ptr<const SpecMeas> meas = fixture.m_interspec->measurment( SpecUtils::SpectrumType::Foreground );
  BOOST_REQUIRE( meas && meas->detector() );
  CnfOptions * const cnf = fixture.m_app->root()->addNew<CnfOptions>( fixture.m_interspec );
  cnf->updateForFile( meas, meas->sample_numbers() );
  cnf->setWriteEfficiency();
  BOOST_CHECK_CLOSE( cnf->currentEfficiencyDistance(), 100.0*PhysicalUnits::cm, 1.0E-6 );
  BOOST_CHECK( cnf->canExport() );
  check( cnf, "1 m", "CNF export" );
  BOOST_CHECK_CLOSE( cnf->currentEfficiencyDistance(), 50.0*PhysicalUnits::cm, 1.0E-6 );
  BOOST_CHECK( cnf->canExport() );
}//BOOST_AUTO_TEST_CASE( DistanceWithoutUnit )


namespace
{
/** To get at the (protected) distance inputs of the tools. */
struct XsDistances : public GammaXsGui
{
  static Wt::WLineEdit *thickness( GammaXsGui *tool ){ return tool->*(&XsDistances::m_thickness); }
  static Wt::WLineEdit *distance( GammaXsGui *tool ){ return tool->*(&XsDistances::m_detectorDistance); }
};
struct DoseDistances : public DoseCalcWidget
{
  static Wt::WLineEdit *distance( DoseCalcWidget *tool ){ return tool->*(&DoseDistances::m_distanceEnter); }
  static ShieldingSelect *shielding( DoseCalcWidget *tool ){ return tool->*(&DoseDistances::m_enterShieldingSelect); }
};
struct SimpleActivityDistances : public SimpleActivityCalc
{
  static Wt::WLineEdit *distance( SimpleActivityCalc *tool ){ return tool->*(&SimpleActivityDistances::m_distanceEdit); }
};
struct SimpleMdaDistances : public DetectionLimitSimple
{
  static Wt::WLineEdit *uncertainty( DetectionLimitSimple *tool ){ return tool->*(&SimpleMdaDistances::m_distanceUncert); }
};
struct RefLineDistances : public ReferencePhotopeakDisplay
{
  static Wt::WLineEdit *cascade( ReferencePhotopeakDisplay *tool ){ return tool->*(&RefLineDistances::m_cascadeDistance); }
};
struct ActShieldDistances : public ShieldingSourceDisplay
{
  static vector<Wt::WLineEdit *> all( ShieldingSourceDisplay *tool )
  {
    return { tool->*(&ActShieldDistances::m_distanceEdit), tool->*(&ActShieldDistances::m_offsetEdit1), tool->*(&ActShieldDistances::m_offsetEdit2) };
  }
};


/** Enters numbers without a unit in a distance input, like the user would: when the field is left, or Enter is pressed, the text has to
 say that they were taken as cm. */
void check_plain_number_is_cm( Wt::WLineEdit * const edit, const string &name )
{
  BOOST_TEST_CONTEXT( "The " << name )
  {
    BOOST_REQUIRE( edit );
    edit->setText( "7" );
    BOOST_CHECK_MESSAGE( edit->validate() == Wt::ValidationState::Valid, "A number without a unit is marked as not valid" );
    BOOST_CHECK_NO_THROW( edit->changed().emit() );
    BOOST_CHECK_EQUAL( edit->text().toUTF8(), "7 cm" );
    BOOST_CHECK_NO_THROW( edit->blurred().emit() );
    BOOST_CHECK_EQUAL( edit->text().toUTF8(), "7 cm" );

    edit->setText( " 8.5 " );
    BOOST_CHECK_NO_THROW( edit->enterPressed().emit() );
    BOOST_CHECK_EQUAL( edit->text().toUTF8(), "8.5 cm" );
    BOOST_CHECK_NO_THROW( edit->changed().emit() );
    BOOST_CHECK_EQUAL( edit->text().toUTF8(), "8.5 cm" );

    // Text with a unit is left as it is
    for( const string text : { "9 cm", "0.2 m", "3 in", "1 ft 2 in" } )
    {
      edit->setText( text );
      BOOST_CHECK( edit->validate() == Wt::ValidationState::Valid );
      BOOST_CHECK_NO_THROW( edit->changed().emit() );
      BOOST_CHECK_EQUAL( edit->text().toUTF8(), text );
    }

    // A blank field does not get just a unit
    edit->setText( "" );
    BOOST_CHECK_NO_THROW( edit->changed().emit() );
    BOOST_CHECK_NO_THROW( edit->blurred().emit() );
    BOOST_CHECK_NE( SpecUtils::trim_copy( edit->text().toUTF8() ), "cm" );
    edit->setText( "9 cm" );
    BOOST_CHECK_NO_THROW( edit->changed().emit() );
  }//BOOST_TEST_CONTEXT
}//check_plain_number_is_cm(...)
}//namespace


/** The other distance inputs: a number without a unit was refused, or was used without it being shown that it is in cm. */
BOOST_AUTO_TEST_CASE( PlainNumberInEveryDistanceField )
{
  ToolSessionFixture fixture;
  InterSpec * const viewer = fixture.m_interspec;

  GammaXsWindow * const xs = viewer->showGammaXsTool();
  BOOST_REQUIRE( xs && xs->xstool() );
  check_plain_number_is_cm( XsDistances::thickness( xs->xstool() ), "thickness of the gamma XS tool" );
  check_plain_number_is_cm( XsDistances::distance( xs->xstool() ), "detector distance of the gamma XS tool" );

  // There is no source yet, so nothing is calculated
  DoseCalcWindow * const dose = viewer->showDoseTool();
  BOOST_REQUIRE( dose && dose->tool() );
  check_plain_number_is_cm( DoseDistances::distance( dose->tool() ), "distance of the dose tool" );

  SimpleActivityCalcWindow * const simple_act = viewer->showSimpleActivityCalcWindow();
  BOOST_REQUIRE( simple_act && simple_act->tool() );
  check_plain_number_is_cm( SimpleActivityDistances::distance( simple_act->tool() ), "distance of the simple activity calculator" );

  DetectionLimitSimpleWindow * const simple_mda = viewer->showSimpleMdaWindow();
  BOOST_REQUIRE( simple_mda && simple_mda->tool() );
  check_plain_number_is_cm( SimpleMdaDistances::uncertainty( simple_mda->tool() ), "distance uncertainty of the simple MDA tool" );

  ReferencePhotopeakDisplay * const ref_lines = viewer->referenceLinesWidget();
  BOOST_REQUIRE( ref_lines );
  check_plain_number_is_cm( RefLineDistances::cascade( ref_lines ), "distance for cascade sums of the reference lines" );
}//BOOST_AUTO_TEST_CASE( PlainNumberInEveryDistanceField )


/** The distance inputs that already took a number without a unit to be in cm, and showed it; these must stay so. */
BOOST_AUTO_TEST_CASE( PlainNumberInFieldsThatShowedUnit )
{
  ToolSessionFixture fixture;
  InterSpec * const viewer = fixture.m_interspec;

  ShieldingSourceDisplay * const act_shield = viewer->shieldingSourceFit();
  BOOST_REQUIRE( act_shield );
  const vector<Wt::WLineEdit *> edits = ActShieldDistances::all( act_shield );
  for( size_t i = 0; i < edits.size(); ++i )
    check_plain_number_is_cm( edits[i], "distance or offset " + to_string(i) + " of the Activity/Shielding Fit" );

  // An offset may be negative
  edits[1]->setText( "-3" );
  edits[1]->changed().emit();
  BOOST_CHECK_EQUAL( edits[1]->text().toUTF8(), "-3 cm" );

  DoseCalcWindow * const dose = viewer->showDoseTool();
  BOOST_REQUIRE( dose && dose->tool() && DoseDistances::shielding( dose->tool() ) );
  check_plain_number_is_cm( DoseDistances::shielding( dose->tool() )->thicknessEdit(), "thickness of a shielding" );
}//BOOST_AUTO_TEST_CASE( PlainNumberInFieldsThatShowedUnit )


/** Adding the unit to a number is not another step to undo, and undoing it does not give the text without the unit. */
BOOST_AUTO_TEST_CASE( PlainNumberIsOneUndoStep )
{
  ToolSessionFixture fixture;
  InterSpec * const viewer = fixture.m_interspec;
  UndoRedoManager * const undo = viewer->undoRedoManager();
  BOOST_REQUIRE( undo );

  GammaXsWindow * const xs = viewer->showGammaXsTool();
  ShieldingSourceDisplay * const act_shield = viewer->shieldingSourceFit();
  BOOST_REQUIRE( xs && xs->xstool() && act_shield );

  for( Wt::WLineEdit * const edit : { XsDistances::thickness( xs->xstool() ), ActShieldDistances::all( act_shield )[0] } )
  {
    // Enters the text, as when the field is left; returns the number of steps this can be undone in, and the texts these and a redo give
    const auto enter = [edit,undo]( const string &text ) -> string {
      edit->setText( "50 cm" );
      edit->changed().emit();
      undo->clearUndoRedu();

      edit->focussed().emit();
      edit->setText( text );
      edit->changed().emit();
      edit->blurred().emit();

      string answer;
      size_t num_steps = 0;
      for( ; (num_steps < 10) && undo->canUndo(); ++num_steps )
      {
        undo->executeUndo();
        answer += edit->text().toUTF8() + ";";
      }
      for( size_t i = 0; i < num_steps; ++i )
        undo->executeRedo();
      return to_string( num_steps ) + " steps: " + answer + " redo: " + edit->text().toUTF8();
    };//enter

    const string with_unit = enter( "7 cm" );
    BOOST_CHECK_EQUAL( with_unit, "1 steps: 50 cm; redo: 7 cm" );
    BOOST_CHECK_EQUAL( enter( "7" ), with_unit );
  }//for( loop over fields )
}//BOOST_AUTO_TEST_CASE( PlainNumberIsOneUndoStep )


/** The uncertainty of the distance in the simple MDA tool: "2" was used as text without a unit, which then stopped the calculation. */
BOOST_AUTO_TEST_CASE( PlainNumberAsDistanceUncertainty )
{
  ToolSessionFixture fixture;
  DetectionLimitSimpleWindow * const window = fixture.m_interspec->showSimpleMdaWindow();
  BOOST_REQUIRE( window && window->tool() );
  DetectionLimitSimple * const tool = window->tool();
  BOOST_REQUIRE_NO_THROW( tool->handleAppUrl( "CURRIE?VER=2.1&NUC=Cs137&ENERGY=661.657&DIST=100 cm&LROI=640&UROI=680&CL=95&NSIDE=4&ADV=1" ) );

  Wt::WLineEdit * const edit = SimpleMdaDistances::uncertainty( tool );
  const vector<pair<string,string>> cases{ {"2", "2 cm"}, {"0", "0 cm"}, {"3 mm", "3 mm"} };
  for( const pair<string,string> &c : cases )
  {
    edit->setText( c.first );
    edit->changed().emit();
    const string url = tool->encodeStateToUrl();
    BOOST_CHECK_MESSAGE( (url + "&").find( "&DISTUNCERT=" + c.second + "&" ) != string::npos, "'" << c.first << "' gave " << url );
  }

  // Blank is no uncertainty
  edit->setText( "" );
  edit->changed().emit();
  BOOST_CHECK_EQUAL( edit->text().toUTF8(), "" );
  BOOST_CHECK( !SpecUtils::contains( tool->encodeStateToUrl(), "DISTUNCERT" ) );
}//BOOST_AUTO_TEST_CASE( PlainNumberAsDistanceUncertainty )


BOOST_AUTO_TEST_CASE( DetectionLimitToolStateRoundTrips )
{
  ToolSessionFixture fixture;

  DetectionLimitWindow * const window = fixture.m_interspec->createDetectionLimitTool();
  BOOST_REQUIRE( window && window->tool() );
  DetectionLimitTool * const tool = window->tool();

  // Includes a per-row entry that deviates from the row defaults on every axis the encoder tests
  //  (used-for-likelihood, side channels, continuum type), because rows at their defaults are
  //  deliberately *not* emitted - that is a URL-size optimization, not a gap.
  const string uri = "VER=1&NUC=Cs137&AGE=20y&LIM=ACT&DIST=100 cm&CL=95&AIRATTN=1"
                     "&MODEL=BACKREF&LIMTYPE=UPPER&SCALE=1800s"
                     "&ROW0=E:661.657,U:1,L:650,H:670,N:8,CN:FLOAT,CT:QUAD";

  BOOST_REQUIRE_NO_THROW( tool->handleAppUrl( uri ) );

  const string once = tool->encodeStateToUrl();
  BOOST_REQUIRE( !once.empty() );

  BOOST_REQUIRE_NO_THROW( tool->handleAppUrl( once ) );
  const string twice = tool->encodeStateToUrl();

  BOOST_CHECK_MESSAGE( once == twice,
                      "Detection Confidence Tool state did not survive a round trip:\n  first:  "
                      << once << "\n  second: " << twice );

  BOOST_CHECK_MESSAGE( once.find("MODEL=") != string::npos,
                      "measurement model missing from encoded state: " << once );
  BOOST_CHECK_MESSAGE( once.find("LIMTYPE=") != string::npos,
                      "limit type missing from encoded state: " << once );

  // Per-row settings have no equivalent in the Simple MDA tool and are where a dropped field would
  //  be least obvious.  A row is only emitted when it deviates from its defaults, so the input
  //  above deviates deliberately; if the session produced no rows at all (no detector response,
  //  so no gamma lines to make rows from) there is nothing to assert and saying so beats a
  //  vacuous pass.
  //  The fixture installs a detector response with resolution info precisely so rows exist, so
  //  "no rows" is the regression worth failing on rather than skipping past.
  BOOST_REQUIRE_MESSAGE( once.find("ROW") != string::npos,
                        "no per-row state encoded, so the row round trip is untested: " << once );
  {
    BOOST_CHECK_MESSAGE( once.find("U:1") != string::npos,
                        "row's use-for-likelihood flag lost: " << once );
    BOOST_CHECK_MESSAGE( once.find("N:8") != string::npos,
                        "row's side-channel count lost: " << once );
    BOOST_CHECK_MESSAGE( once.find("CT:QUAD") != string::npos,
                        "row's continuum type lost: " << once );
  }
}// BOOST_AUTO_TEST_CASE( DetectionLimitToolStateRoundTrips )


/** The settings of the rows are saved with the energy of their gamma line, so that has to lead back to the same line. */
BOOST_AUTO_TEST_CASE( DetectionLimitToolRowSettings )
{
  ToolSessionFixture fixture;

  DetectionLimitWindow * const window = fixture.m_interspec->createDetectionLimitTool();
  BOOST_REQUIRE( window && window->tool() );
  DetectionLimitTool * const tool = window->tool();

  const string co60 = "VER=2&NUC=Co60&AGE=5y&LIM=ACT&DIST=100 cm&CL=95";
  const string cs137 = "VER=2&NUC=Cs137&AGE=20y&LIM=ACT&DIST=100 cm&CL=95";

  // The settings of the row at `energy`, as the tool writes them; empty if they are not written, since at their defaults
  const auto row_settings = [tool]( const double energy ) -> string {
    vector<string> fields;
    SpecUtils::split( fields, tool->encodeStateToUrl(), "&" );
    for( const string &field : fields )
    {
      const size_t energy_pos = field.find( "=E:" ), settings_pos = field.find( ",U:" );
      if( SpecUtils::starts_with( field, "ROW" ) && (energy_pos != string::npos) && (settings_pos != string::npos)
         && (fabs( stod( field.substr( energy_pos + 3 ) ) - energy ) < 0.01) )
        return field.substr( settings_pos );
    }
    return "";
  };

  // Both ways the energy has been written: rounded to six digits, and not
  for( const string &energy : { "1173.23", "1173.228", "1332.49", "1332.492" } )
  {
    BOOST_TEST_CONTEXT( "Row energy " << energy )
    {
      const bool first_line = (stod(energy) < 1200.0);
      const string low = first_line ? "1165" : "1325", high = first_line ? "1181" : "1341";
      BOOST_REQUIRE_NO_THROW( tool->handleAppUrl( co60 + "&ROW0=E:" + energy + ",U:1,L:" + low + ",H:" + high + ",N:8,CN:FLOAT,CT:QUAD" ) );
      const string settings = row_settings( stod(energy) );
      BOOST_CHECK_MESSAGE( SpecUtils::starts_with( settings, ",U:1," ), settings );
      BOOST_CHECK_MESSAGE( settings.find( ",N:8,CN:FLOAT,CT:QUAD" ) != string::npos, settings );
      BOOST_CHECK_MESSAGE( row_settings( first_line ? 1332.492 : 1173.228 ).find( ",N:8" ) == string::npos, tool->encodeStateToUrl() );

      // And what the tool writes itself, also after another state
      const string url = tool->encodeStateToUrl();
      BOOST_REQUIRE_NO_THROW( tool->handleAppUrl( cs137 ) );
      BOOST_REQUIRE_NO_THROW( tool->handleAppUrl( url ) );
      BOOST_CHECK_EQUAL( tool->encodeStateToUrl(), url );
    }
  }//for( loop over energies )

  // A state only has the rows that are not at their defaults, so the others must not keep what they had before
  BOOST_REQUIRE_NO_THROW( tool->handleAppUrl( cs137 ) );
  const string at_defaults = tool->encodeStateToUrl();
  BOOST_REQUIRE_NO_THROW( tool->handleAppUrl( cs137 + "&ROW0=E:661.657,U:1,L:650,H:670,N:8,CN:FLOAT,CT:QUAD" ) );
  BOOST_CHECK( row_settings( 661.657 ).find( ",N:8" ) != string::npos );
  BOOST_REQUIRE_NO_THROW( tool->handleAppUrl( cs137 ) );
  BOOST_CHECK_EQUAL( tool->encodeStateToUrl(), at_defaults );
}// BOOST_AUTO_TEST_CASE( DetectionLimitToolRowSettings )


/** A limit without the shielding of the state is another limit, so the user has to be told if it can not be used. */
BOOST_AUTO_TEST_CASE( DetectionLimitToolUnknownShielding )
{
  ToolSessionFixture fixture;

  DetectionLimitWindow * const window = fixture.m_interspec->createDetectionLimitTool();
  BOOST_REQUIRE( window && window->tool() );
  DetectionLimitTool * const tool = window->tool();

  vector<string> messages;
  Wt::Signals::connection conn = fixture.m_interspec->messageLogged().connect( [&messages]( const Wt::WString &msg, int ){
    messages.push_back( msg.toUTF8() );
  } );

  const string cs137 = "VER=2&NUC=Cs137&AGE=20y&LIM=ACT&DIST=100 cm&CL=95";
  for( const string &shielding : { "", "&SHIELD=&V=1&N=Fe (iron)&G=S&D1=2 cm", "&SHIELD=&V=1&AN=26&AD=7.2" } )
  {
    BOOST_REQUIRE_NO_THROW( tool->handleAppUrl( cs137 + shielding ) );
    BOOST_CHECK_EQUAL( tool->encodeStateToUrl().find("&SHIELD=") == string::npos, shielding.empty() );
    BOOST_CHECK_MESSAGE( messages.empty(), messages.front() );
  }

  const vector<pair<string,string>> unusable = { {"&V=1&N=MyLabSteel&G=S&D1=2 cm", "MyLabSteel"}, {"&V=1&N=Fe (iron)&ND=nan&G=S&D1=2 cm", "nan"},
                              {"&V=1&N=Fe (iron)&ND=7,2&G=S&D1=2 cm", "7,2"}, {"&V=1&AN=nan&AD=7.2", "nan"}, {"&V=1&AN=26&AD=7,2", "7,2"} };
  for( const pair<string,string> &shielding : unusable )
  {
    messages.clear();
    BOOST_REQUIRE_NO_THROW( tool->handleAppUrl( cs137 + "&SHIELD=" + shielding.first ) );
    BOOST_REQUIRE_MESSAGE( messages.size() == 1, shielding.first << ": " << messages.size() << " messages" );
    BOOST_CHECK_MESSAGE( messages[0].find( shielding.second ) != string::npos, messages[0] );
    BOOST_CHECK( tool->encodeStateToUrl().find("&SHIELD=") == string::npos );
  }

  conn.disconnect();
}// BOOST_AUTO_TEST_CASE( DetectionLimitToolUnknownShielding )


namespace
{
/** Lets a test see which of the windows are open. */
struct ViewerAccess : public InterSpec
{
  static DetectionLimitWindow *detection_limit_window( const InterSpec &viewer )
  {
    return (viewer.*(&ViewerAccess::m_detectionLimitWindow)).get();
  }

  static DetectionLimitSimpleWindow *simple_mda_window( const InterSpec &viewer )
  {
    return (viewer.*(&ViewerAccess::m_simpleMdaWindow)).get();
  }

  static SimpleActivityCalcWindow *simple_activity_window( const InterSpec &viewer )
  {
    return (viewer.*(&ViewerAccess::m_simpleActivityCalcWindow)).get();
  }
};//struct ViewerAccess


/** Lets a test see the reference lines of a chart. */
struct ChartAccess : public D3SpectrumDisplayDiv
{
  static bool has_reference_lines( const D3SpectrumDisplayDiv &chart )
  {
    return !(chart.*(&ChartAccess::m_referencePhotoPeakLines)).m_ref_lines.empty();
  }
};//struct ChartAccess


/** Lets a test see the shielding input, how many gamma lines are listed, and what is shown. */
struct ToolAccess : public DetectionLimitTool
{
  static ShieldingSelect *shielding( const DetectionLimitTool &tool )
  {
    return tool.*(&ToolAccess::m_shieldingSelect);
  }

  static size_t num_gamma_lines( const DetectionLimitTool &tool )
  {
    return (tool.*(&ToolAccess::m_peaks))->children().size();
  }

  /** The fraction of the gammas of a line that get through the shielding; throws if this can not be calculated. */
  static double shield_transmission( const DetectionLimitTool &tool, const double energy )
  {
    for( const GammaLineInfo &line : (tool.*(&ToolAccess::gammaLines))( true ) )
    {
      if( fabs(line.energy - energy) < 0.1 )
        return line.shield_transmission;
    }
    throw runtime_error( "No line at " + to_string(energy) + " keV" );
  }

  static bool has_reference_lines( const DetectionLimitTool &tool )
  {
    return ChartAccess::has_reference_lines( *(tool.*(&ToolAccess::m_chart)) );
  }

  static string error_message( const DetectionLimitTool &tool )
  {
    const Wt::WText * const txt = tool.*(&ToolAccess::m_errorMsg);
    return txt->isHidden() ? string() : txt->text().toUTF8();
  }

  static void enter_nuclide( const DetectionLimitTool &tool, const string &text )
  {
    Wt::WLineEdit * const edit = tool.*(&ToolAccess::m_nuclideEdit);
    edit->setText( Wt::WString::fromUTF8(text) );
    edit->changed().emit();
  }

  static void enter_distance( const DetectionLimitTool &tool, const string &text )
  {
    Wt::WLineEdit * const edit = tool.*(&ToolAccess::m_distanceForActivityLimit);
    edit->setText( Wt::WString::fromUTF8(text) );
    edit->changed().emit();
  }

  static void enter_min_intensity( const DetectionLimitTool &tool, const float value )
  {
    NativeFloatSpinBox * const edit = tool.*(&ToolAccess::m_minRelIntensity);
    edit->setValue( value );
    edit->valueChanged().emit( value );
  }

  static float min_intensity( const DetectionLimitTool &tool ){ return (tool.*(&ToolAccess::m_minRelIntensity))->value(); }

  /** Does the calculation that is waiting for the tool to be drawn, and returns the number of peaks its chart shows. */
  static size_t num_shown_peaks( DetectionLimitTool &tool )
  {
    if( tool.*(&ToolAccess::m_needsUpdate) )
      (tool.*(&ToolAccess::doCalc))();
    tool.*(&ToolAccess::m_needsUpdate) = false;
    return (tool.*(&ToolAccess::m_peakModel))->npeaks();
  }
};//struct ToolAccess
}//namespace


/** A URL, or QR code, for the tool has to be used also if the tool is already open. */
BOOST_AUTO_TEST_CASE( DetectionLimitToolUrlWhileOpen )
{
  ToolSessionFixture fixture;
  InterSpec &viewer = *fixture.m_interspec;

  const auto nuclide = [&viewer]() -> string {
    DetectionLimitWindow * const window = ViewerAccess::detection_limit_window( viewer );
    BOOST_REQUIRE( window && window->tool() );
    vector<string> fields;
    SpecUtils::split( fields, window->tool()->encodeStateToUrl(), "&" );
    for( const string &field : fields )
    {
      if( SpecUtils::istarts_with( field, "NUC=" ) )
        return field.substr( 4 );
    }
    return "";
  };

  const string start = "interspec://detection-limit/?", end = "&AGE=20y&LIM=ACT&DIST=100 cm&CL=95";
  BOOST_REQUIRE_NO_THROW( viewer.handleAppUrl( start + "VER=2&NUC=Cs137" + end ) );
  BOOST_CHECK_EQUAL( nuclide(), "Cs137" );

  BOOST_REQUIRE_NO_THROW( viewer.handleAppUrl( start + "VER=2&NUC=Co60" + end ) );
  BOOST_CHECK_EQUAL( nuclide(), "Co60" );

  // Just showing the tool, like from the "Tools" menu, leaves it as it is
  BOOST_REQUIRE_NO_THROW( viewer.showDetectionLimitTool( "" ) );
  BOOST_CHECK_EQUAL( nuclide(), "Co60" );

  // Undo puts back what was in the tool, and only closes it for the URL that opened it
  UndoRedoManager * const undo = viewer.undoRedoManager();
  BOOST_REQUIRE( undo );
  undo->executeUndo();
  BOOST_CHECK_EQUAL( nuclide(), "Cs137" );
  undo->executeRedo();
  BOOST_CHECK_EQUAL( nuclide(), "Co60" );
  undo->executeUndo();
  undo->executeUndo();
  BOOST_CHECK( !ViewerAccess::detection_limit_window( viewer ) );

  // The shielding thickness in the open tool may be blank, or not finished being entered
  const string co60 = start + "VER=2&NUC=Co60&AGE=1y&LIM=DIST&ACT=1uCi&CL=99&AIRATTN=0";
  for( const string thickness : { "", "1 c" } )
  {
    for( const string shielding : { "", "&SHIELD=&V=1&N=Fe (iron)&G=S&D1=3 cm", "&SHIELD=&V=1&AN=26&AD=7.2" } )
    {
      BOOST_TEST_CONTEXT( "Thickness '" << thickness << "', new shielding '" << shielding << "'" )
      {
        BOOST_REQUIRE_NO_THROW( viewer.handleAppUrl( start + "VER=2&NUC=Cs137" + end + "&SHIELD=&V=1&N=Fe (iron)&G=S&D1=2 cm" ) );
        BOOST_REQUIRE( ViewerAccess::detection_limit_window( viewer ) );
        const DetectionLimitTool &tool = *ViewerAccess::detection_limit_window( viewer )->tool();
        ToolAccess::shielding( tool )->thicknessEdit()->setText( thickness );

        BOOST_CHECK_NO_THROW( viewer.handleAppUrl( co60 + shielding ) );
        BOOST_CHECK_EQUAL( nuclide(), "Co60" );
        BOOST_CHECK_GT( ToolAccess::num_gamma_lines( tool ), 0u );
        BOOST_CHECK_EQUAL( ToolAccess::shielding( tool )->isNoShielding(), shielding.empty() );

        undo->executeUndo();
        BOOST_CHECK_EQUAL( nuclide(), "Cs137" );
        BOOST_CHECK_GT( ToolAccess::num_gamma_lines( tool ), 0u );
        undo->executeRedo();
        BOOST_CHECK_EQUAL( nuclide(), "Co60" );
        BOOST_CHECK_GT( ToolAccess::num_gamma_lines( tool ), 0u );
      }//BOOST_TEST_CONTEXT
    }//for( loop over shieldings of the URL )
  }//for( loop over thicknesses )
}// BOOST_AUTO_TEST_CASE( DetectionLimitToolUrlWhileOpen )


/** A shielding thickness that is blank, or not finished being entered, is an error to show in the tool; it must not stop
 what the rest of InterSpec is doing, like loading a state, or changing the spectrum.
 */
BOOST_AUTO_TEST_CASE( DetectionLimitToolUnfinishedThickness )
{
  const string start = "interspec://detection-limit/?";
  const string cs137 = start + "VER=2&NUC=Cs137&AGE=20y&LIM=ACT&DIST=100 cm&CL=95&SHIELD=&V=1&N=Fe (iron)&G=S&D1=2 cm";
  const string co60 = start + "VER=2&NUC=Co60&AGE=1y&LIM=DIST&ACT=1uCi&CL=99&AIRATTN=0";
  const string shielding_error = "Error Calculating effects of shielding";

  for( const string thickness : { "", "1 c" } )
  {
    BOOST_TEST_CONTEXT( "Entering thickness '" << thickness << "'" )
    {
      ToolSessionFixture fixture;
      BOOST_REQUIRE_NO_THROW( fixture.m_interspec->handleAppUrl( cs137 ) );
      const DetectionLimitTool &tool = *ViewerAccess::detection_limit_window( *fixture.m_interspec )->tool();
      Wt::WLineEdit * const edit = ToolAccess::shielding( tool )->thicknessEdit();
      const size_t num_lines = ToolAccess::num_gamma_lines( tool );
      BOOST_CHECK_GT( num_lines, 0u );
      BOOST_CHECK( ToolAccess::has_reference_lines( tool ) );
      BOOST_CHECK_EQUAL( ToolAccess::error_message( tool ), "" );

      edit->setText( thickness );
      BOOST_CHECK_NO_THROW( edit->changed().emit() );
      BOOST_CHECK_EQUAL( ToolAccess::num_gamma_lines( tool ), 0u );
      BOOST_CHECK( !ToolAccess::has_reference_lines( tool ) );
      BOOST_CHECK_EQUAL( ToolAccess::error_message( tool ), shielding_error );

      edit->setText( "3 cm" );
      BOOST_CHECK_NO_THROW( edit->changed().emit() );
      BOOST_CHECK_EQUAL( ToolAccess::num_gamma_lines( tool ), num_lines );
      BOOST_CHECK( ToolAccess::has_reference_lines( tool ) );
      BOOST_CHECK_EQUAL( ToolAccess::error_message( tool ), "" );
    }//BOOST_TEST_CONTEXT

    for( const string shielding : { "", "&SHIELD=&V=1&N=Pb (lead)&G=S&D1=3 cm" } )
    {
      BOOST_TEST_CONTEXT( "Loading a state with shielding '" << shielding << "', with thickness '" << thickness << "' in the tool" )
      {
        ToolSessionFixture fixture;
        InterSpec &viewer = *fixture.m_interspec;
        BOOST_REQUIRE_NO_THROW( viewer.handleAppUrl( co60 + shielding ) );
        const size_t num_lines = ToolAccess::num_gamma_lines( *ViewerAccess::detection_limit_window( viewer )->tool() );
        BOOST_CHECK_GT( num_lines, 0u );
        viewer.finishStoreStateInDb( "Saved", "", Wt::Dbo::ptr<UserState>(), {} );

        Wt::Dbo::ptr<UserState> state;
        {
          DataBaseUtils::DbTransaction transaction( *viewer.sql() );
          state = viewer.sql()->session()->find<UserState>().where( "id = ?" ).bind( viewer.currentAppStateDbId() ).resultValue();
          transaction.commit();
        }
        BOOST_REQUIRE( state );
        const string saved_uri = state->detectionSensitivityToolUri;
        BOOST_REQUIRE( !saved_uri.empty() );

        BOOST_REQUIRE_NO_THROW( viewer.handleAppUrl( cs137 ) );
        ToolAccess::shielding( *ViewerAccess::detection_limit_window( viewer )->tool() )->thicknessEdit()->setText( thickness );
        BOOST_CHECK_NO_THROW( viewer.loadStateFromDb( state ) );
        BOOST_REQUIRE( ViewerAccess::detection_limit_window( viewer ) );
        const DetectionLimitTool &tool = *ViewerAccess::detection_limit_window( viewer )->tool();
        BOOST_CHECK_EQUAL( tool.encodeStateToUrl(), saved_uri );
        BOOST_CHECK_EQUAL( ToolAccess::num_gamma_lines( tool ), num_lines );
        BOOST_CHECK_EQUAL( ToolAccess::error_message( tool ), "" );
      }//BOOST_TEST_CONTEXT
    }//for( loop over shieldings of the state )

    for( const bool other_drf : { false, true } )
    {
      BOOST_TEST_CONTEXT( "Changing to a spectrum with " << (other_drf ? "another" : "the same")
                          << " detector response, with thickness '" << thickness << "' in the tool" )
      {
        ToolSessionFixture fixture;
        InterSpec &viewer = *fixture.m_interspec;
        BOOST_REQUIRE_NO_THROW( viewer.handleAppUrl( cs137 ) );
        const DetectionLimitTool &tool = *ViewerAccess::detection_limit_window( viewer )->tool();
        ToolAccess::shielding( tool )->thicknessEdit()->setText( thickness );

        const shared_ptr<SpecMeas> original = viewer.measurment( SpecUtils::SpectrumType::Foreground );
        BOOST_REQUIRE( original && original->detector() );
        auto drf = make_shared<DetectorPeakResponse>( *original->detector() );
        if( other_drf )
          drf->setFwhmCoefficients( { 3.0f, 0.05f }, DetectorPeakResponse::ResolutionFnctForm::kSqrtPolynomial );
        auto other = make_shared<SpecMeas>();
        other->uniqueCopyContents( *original );
        other->setDetector( other_drf ? drf : original->detector() );

        BOOST_CHECK_NO_THROW( viewer.setSpectrum( other, original->displayedSampleNumbers(), SpecUtils::SpectrumType::Foreground, {} ) );
        BOOST_CHECK( viewer.measurment( SpecUtils::SpectrumType::Foreground ) == other );
        BOOST_CHECK_EQUAL( ToolAccess::error_message( tool ), shielding_error );

        // Once the thickness is finished, it is for the new spectrum
        ToolAccess::shielding( tool )->thicknessEdit()->setText( "2 cm" );
        BOOST_CHECK_NO_THROW( ToolAccess::shielding( tool )->thicknessEdit()->changed().emit() );
        BOOST_CHECK_GT( ToolAccess::num_gamma_lines( tool ), 0u );
        BOOST_CHECK_EQUAL( ToolAccess::error_message( tool ), "" );
      }//BOOST_TEST_CONTEXT
    }//for( loop over whether the detector response is another one )
  }//for( loop over thicknesses )
}// BOOST_AUTO_TEST_CASE( DetectionLimitToolUnfinishedThickness )


/** The tool starts with the source and shielding of the reference lines, whose thickness may be blank, or not finished
 being entered; that must not keep the tool from being opened.
 */
BOOST_AUTO_TEST_CASE( DetectionLimitToolOpenWithUnfinishedReferenceShielding )
{
  const string link = "interspec://detection-limit/?VER=2&NUC=Co60&AGE=1y&LIM=ACT&DIST=100 cm&CL=95&SHIELD=&V=1&N=Pb (lead)&G=S&D1=3 cm";

  const vector<pair<string,string>> ref_shieldings = {
    { "Fe (iron)", "2 cm" }, { " Fe (iron) ", "2 cm" }, { "Fe (iron)", "" }, { "Fe (iron)", "1 c" }, { "Fe (iron)", "1 2 cm" }, { "Unobtainium", "2 cm" }
  };
  for( const pair<string,string> &ref_shield : ref_shieldings )
  {
    const string &material = ref_shield.first, &thickness = ref_shield.second;
    for( const string &url : { string(), link } )
    {
      BOOST_TEST_CONTEXT( "Reference lines with " << thickness << " of '" << material << "', opened with '" << url << "'" )
      {
        ToolSessionFixture fixture;
        InterSpec &viewer = *fixture.m_interspec;
        ReferencePhotopeakDisplay * const ref_lines = viewer.referenceLinesWidget();
        BOOST_REQUIRE( ref_lines );
        ref_lines->setNuclideAndAge( "Cs137", "" );
        ref_lines->setShieldingMaterialAndThickness( "Fe (iron)", "1 cm" );
        const ShieldingSelect &ref_shielding = *ref_lines->shieldingSelect();
        Wt::WLineEdit * const edit = const_cast<ShieldingSelect &>( ref_shielding ).thicknessEdit();
        edit->setText( thickness );
        BOOST_REQUIRE_NO_THROW( edit->changed().emit() );
        Wt::WLineEdit * const material_edit = const_cast<ShieldingSelect &>( ref_shielding ).materialEdit();
        material_edit->setText( material );
        BOOST_REQUIRE_NO_THROW( material_edit->changed().emit() );

        if( url.empty() )
          BOOST_CHECK_NO_THROW( viewer.showDetectionLimitTool( "" ) );  //as the item in the "Tools" menu does
        else
          BOOST_CHECK_NO_THROW( viewer.handleAppUrl( url ) );

        DetectionLimitWindow * const window = ViewerAccess::detection_limit_window( viewer );
        BOOST_CHECK_MESSAGE( window && window->tool(), "The tool did not open" );
        if( !window || !window->tool() )
          continue;

        const DetectionLimitTool &tool = *window->tool();
        const string state = tool.encodeStateToUrl();
        BOOST_CHECK_MESSAGE( state.find( url.empty() ? "NUC=Cs137" : "NUC=Co60" ) != string::npos, state );

        // A valid shielding is that of the reference lines, or link
        const bool is_valid = ((thickness == "2 cm") && (material != "Unobtainium"));
        const string expected = !url.empty() ? "3 cm" : (is_valid ? "2 cm" : "");
        if( !expected.empty() )
        {
          BOOST_CHECK_EQUAL( ToolAccess::shielding( tool )->thicknessEdit()->text().toUTF8(), expected );
          BOOST_CHECK_GT( ToolAccess::num_gamma_lines( tool ), 0u );
          BOOST_CHECK_EQUAL( ToolAccess::error_message( tool ), "" );
        }
      }//BOOST_TEST_CONTEXT
    }//for( loop over opening from the menu, and with a link )
  }//for( loop over shieldings of the reference lines )
}// BOOST_AUTO_TEST_CASE( DetectionLimitToolOpenWithUnfinishedReferenceShielding )


/** Lets a test use the shielding of a tool as the user does. */
struct ShieldingAccess : public ShieldingSelect
{
  static void choose_generic( ShieldingSelect &select, const bool generic ){ (select.*(&ShieldingAccess::handleMaterialTypeToggle))( generic ); }

  static void enter( NativeFloatSpinBox *edit, const string &text )
  {
    edit->setText( text );
    edit->changed().emit();
  }
};//struct ShieldingAccess


/** After "Generic" is chosen without a material, the atomic number and areal density are blank; the reference lines must still be
 cleared, as the "Clear" button, loading a state, and closing the session, do.
 */
BOOST_AUTO_TEST_CASE( ReferenceLinesClearWithGenericShielding )
{
  const vector<pair<string,string>> an_ads = { { "", "" }, { "26", "" }, { "", "10" }, { "26", "10" } };

  for( const pair<string,string> &an_ad : an_ads )
  {
    for( const bool with_nuclide : { false, true } )
    {
      BOOST_TEST_CONTEXT( "Atomic number '" << an_ad.first << "', areal density '" << an_ad.second << "', "
                          << (with_nuclide ? "with" : "without") << " a nuclide" )
      {
        ToolSessionFixture fixture;
        ReferencePhotopeakDisplay * const ref_lines = fixture.m_interspec->referenceLinesWidget();
        BOOST_REQUIRE( ref_lines );
        if( with_nuclide )
          ref_lines->setNuclideAndAge( "Cs137", "" );

        ShieldingSelect &shielding = const_cast<ShieldingSelect &>( *ref_lines->shieldingSelect() );
        BOOST_REQUIRE_NO_THROW( ShieldingAccess::choose_generic( shielding, true ) );
        BOOST_REQUIRE( shielding.isGenericMaterial() );
        if( !an_ad.first.empty() )
          BOOST_CHECK_NO_THROW( ShieldingAccess::enter( shielding.atomicNumberEdit(), an_ad.first ) );
        if( !an_ad.second.empty() )
          BOOST_CHECK_NO_THROW( ShieldingAccess::enter( shielding.arealDensityEdit(), an_ad.second ) );

        BOOST_TEST_MESSAGE( "The fields are '" << shielding.atomicNumberEdit()->text().toUTF8() << "' and '"
                            << shielding.arealDensityEdit()->text().toUTF8() << "'" );

        string xml;
        BOOST_CHECK_NO_THROW( ref_lines->serialize( xml ) );
        BOOST_CHECK_NO_THROW( ref_lines->clearAllLines() );
        BOOST_CHECK( !ref_lines->currentlyShowingNuclide().m_nuclide );
        BOOST_CHECK( shielding.isNoShielding() );
        BOOST_CHECK_NO_THROW( ref_lines->deSerialize( xml ) );
        BOOST_CHECK_EQUAL( !!ref_lines->currentlyShowingNuclide().m_nuclide, with_nuclide );
      }//BOOST_TEST_CONTEXT, which closes the session, where the lines are cleared too
    }//for( loop over if there is a nuclide )
  }//for( loop over what is entered )
}// BOOST_AUTO_TEST_CASE( ReferenceLinesClearWithGenericShielding )


/** After "Generic" is chosen without a material, the atomic number and areal density are entered one after the other; the first one
 must still be there when the second one is entered.
 */
BOOST_AUTO_TEST_CASE( ReferenceLinesEnterGenericShielding )
{
  for( const bool an_first : { true, false } )
  {
    BOOST_TEST_CONTEXT( (an_first ? "Atomic number" : "Areal density") << " first" )
    {
      ToolSessionFixture fixture;
      ReferencePhotopeakDisplay * const ref_lines = fixture.m_interspec->referenceLinesWidget();
      BOOST_REQUIRE( ref_lines );
      ref_lines->setNuclideAndAge( "Cs137", "" );
      ShieldingSelect &shielding = const_cast<ShieldingSelect &>( *ref_lines->shieldingSelect() );
      ShieldingAccess::choose_generic( shielding, true );

      NativeFloatSpinBox * const an_edit = shielding.atomicNumberEdit(), * const ad_edit = shielding.arealDensityEdit();
      ShieldingAccess::enter( an_first ? an_edit : ad_edit, an_first ? "26" : "10" );
      BOOST_CHECK_EQUAL( (an_first ? an_edit : ad_edit)->text().toUTF8(), an_first ? "26" : "10" );
      ShieldingAccess::enter( an_first ? ad_edit : an_edit, an_first ? "10" : "26" );
      BOOST_CHECK_EQUAL( an_edit->text().toUTF8(), "26" );
      BOOST_CHECK_EQUAL( ad_edit->text().toUTF8(), "10" );
      BOOST_CHECK_EQUAL( ref_lines->currentlyShowingNuclide().m_input.m_shielding_an, "26" );
      BOOST_CHECK_EQUAL( ref_lines->currentlyShowingNuclide().m_input.m_shielding_ad, "10" );
    }//BOOST_TEST_CONTEXT
  }//for( loop over which one is entered first )
}// BOOST_AUTO_TEST_CASE( ReferenceLinesEnterGenericShielding )


/** The Detection Confidence Tool opens also if the generic shielding of the reference lines is not finished being entered, or is of
 a thick material that was switched to "Generic", which can be more than the tool allows.
 */
BOOST_AUTO_TEST_CASE( DetectionLimitToolOpenWithGenericReferenceShielding )
{
  const string link = "interspec://detection-limit/?VER=2&NUC=Co60&AGE=1y&LIM=ACT&DIST=100 cm&CL=95&SHIELD=&V=1&N=Pb (lead)&G=S&D1=3 cm";

  // The thickness of lead before "Generic" was chosen, and the atomic number and areal density entered then, if any
  struct Shielding { string thickness, an, ad; };
  const vector<Shielding> shieldings = { { "1 cm", "", "" }, { "", "", "" }, { "", "", "10" }, { "", "26", "" }, { "", "26", "10" }, { "1 m", "", "" } };

  for( const Shielding &shield : shieldings )
  {
    for( const string &url : { string(), link } )
    {
      BOOST_TEST_CONTEXT( "Lead of '" << shield.thickness << "', then AN='" << shield.an << "', AD='" << shield.ad << "', opened with '" << url << "'" )
      {
        ToolSessionFixture fixture;
        InterSpec &viewer = *fixture.m_interspec;
        ReferencePhotopeakDisplay * const ref_lines = viewer.referenceLinesWidget();
        BOOST_REQUIRE( ref_lines );
        ref_lines->setNuclideAndAge( "Cs137", "" );
        if( !shield.thickness.empty() )
          ref_lines->setShieldingMaterialAndThickness( "Pb (lead)", shield.thickness );
        ShieldingSelect &ref_shielding = const_cast<ShieldingSelect &>( *ref_lines->shieldingSelect() );
        BOOST_REQUIRE_NO_THROW( ShieldingAccess::choose_generic( ref_shielding, true ) );
        if( !shield.an.empty() )
          BOOST_CHECK_NO_THROW( ShieldingAccess::enter( ref_shielding.atomicNumberEdit(), shield.an ) );
        if( !shield.ad.empty() )
          BOOST_CHECK_NO_THROW( ShieldingAccess::enter( ref_shielding.arealDensityEdit(), shield.ad ) );
        BOOST_TEST_MESSAGE( "The fields are '" << ref_shielding.atomicNumberEdit()->text().toUTF8() << "' and '"
                            << ref_shielding.arealDensityEdit()->text().toUTF8() << "'" );

        if( url.empty() )
          BOOST_CHECK_NO_THROW( viewer.showDetectionLimitTool( "" ) );
        else
          BOOST_CHECK_NO_THROW( viewer.handleAppUrl( url ) );

        DetectionLimitWindow * const window = ViewerAccess::detection_limit_window( viewer );
        BOOST_CHECK_MESSAGE( window && window->tool(), "The tool did not open" );
        if( window && window->tool() )
        {
          const DetectionLimitTool &tool = *window->tool();
          BOOST_CHECK_GT( ToolAccess::num_gamma_lines( tool ), 0u );
          BOOST_CHECK_EQUAL( ToolAccess::error_message( tool ), "" );
          if( url.empty() && (shield.thickness == "1 cm") )
          {
            BOOST_CHECK( ToolAccess::shielding( tool )->isGenericMaterial() );
            BOOST_CHECK_CLOSE( ToolAccess::shielding( tool )->arealDensity()*PhysicalUnits::cm2/PhysicalUnits::g, 11.35, 1.0 );
          }
        }//if( the tool opened )
      }//BOOST_TEST_CONTEXT
    }//for( loop over opening from the menu, and with a link )
  }//for( loop over shieldings of the reference lines )
}// BOOST_AUTO_TEST_CASE( DetectionLimitToolOpenWithGenericReferenceShielding )


/** A generic shielding needs an atomic number: without one there is an error, as for a thickness that is blank, and no limit, instead of
 one for hydrogen.  With both of its inputs blank, as clearing the shielding leaves them, or no areal density, there is no shielding.
 */
BOOST_AUTO_TEST_CASE( DetectionLimitToolBlankAtomicNumber )
{
  const string cs137 = "interspec://detection-limit/?VER=2&NUC=Cs137&AGE=20y&LIM=ACT&DIST=100 cm&CL=95";
  const string shielding_error = "Error Calculating effects of shielding";

  ToolSessionFixture fixture;
  BOOST_REQUIRE_NO_THROW( fixture.m_interspec->handleAppUrl( cs137 ) );
  const DetectionLimitTool &tool = *ViewerAccess::detection_limit_window( *fixture.m_interspec )->tool();
  ShieldingSelect &shielding = *ToolAccess::shielding( tool );
  const size_t num_lines = ToolAccess::num_gamma_lines( tool );
  BOOST_REQUIRE_GT( num_lines, 0u );
  ShieldingAccess::choose_generic( shielding, true );

  const auto enter = [&shielding]( const string &an, const string &ad ){
    ShieldingAccess::enter( shielding.atomicNumberEdit(), an );
    ShieldingAccess::enter( shielding.arealDensityEdit(), ad );
    BOOST_CHECK_EQUAL( shielding.atomicNumberEdit()->text().toUTF8(), an );
    BOOST_CHECK_EQUAL( shielding.arealDensityEdit()->text().toUTF8(), ad );
  };//enter

  const auto check_transmission = [&]( const double expected ){
    BOOST_CHECK_EQUAL( ToolAccess::error_message( tool ), "" );
    BOOST_CHECK_EQUAL( ToolAccess::num_gamma_lines( tool ), num_lines );
    BOOST_CHECK( ToolAccess::has_reference_lines( tool ) );
    double transmission = -1.0;
    BOOST_CHECK_NO_THROW( transmission = ToolAccess::shield_transmission( tool, 661.657 ) );
    BOOST_CHECK_CLOSE( transmission, expected, 3.0 );
  };//check_transmission

  BOOST_TEST_CONTEXT( "Just switched to generic" )
  {
    check_transmission( 1.0 );
  }

  BOOST_TEST_CONTEXT( "Iron" )
  {
    enter( "26", "10" );
    check_transmission( 0.48 );
  }

  BOOST_TEST_CONTEXT( "Atomic number blank" )
  {
    enter( "", "10" );
    BOOST_CHECK_EQUAL( ToolAccess::error_message( tool ), shielding_error );
    BOOST_CHECK_EQUAL( ToolAccess::num_gamma_lines( tool ), 0u );
    BOOST_CHECK( !ToolAccess::has_reference_lines( tool ) );
    double transmission = -1.0;
    BOOST_CHECK_THROW( transmission = ToolAccess::shield_transmission( tool, 661.657 ), std::exception );
    BOOST_TEST_MESSAGE( "Transmission " << transmission << ", state " << tool.encodeStateToUrl() );
  }

  BOOST_TEST_CONTEXT( "Atomic number entered again" )
  {
    enter( "26", "10" );
    check_transmission( 0.48 );
  }

  BOOST_TEST_CONTEXT( "Both blank" )
  {
    enter( "", "" );
    check_transmission( 1.0 );
  }

  BOOST_TEST_CONTEXT( "Shielding cleared" )
  {
    enter( "26", "10" );
    BOOST_REQUIRE_NO_THROW( shielding.setToNoShielding() );
    check_transmission( 1.0 );
  }
}// BOOST_AUTO_TEST_CASE( DetectionLimitToolBlankAtomicNumber )


/** The areal density of a thick material that is switched to "Generic" can not be more than what can be entered, or read back. */
BOOST_AUTO_TEST_CASE( ThickMaterialToGenericShielding )
{
  ToolSessionFixture fixture;
  InterSpec &viewer = *fixture.m_interspec;
  ReferencePhotopeakDisplay * const ref_lines = viewer.referenceLinesWidget();
  BOOST_REQUIRE( ref_lines );
  ref_lines->setNuclideAndAge( "Cs137", "" );
  ref_lines->setShieldingMaterialAndThickness( "Pb (lead)", "1 m" );
  ShieldingSelect &shielding = const_cast<ShieldingSelect &>( *ref_lines->shieldingSelect() );
  const auto entered = [&shielding]() -> string {
    return shielding.isGenericMaterial() ? (shielding.atomicNumberEdit()->text() + "," + shielding.arealDensityEdit()->text()).toUTF8() : "material";
  };

  ShieldingAccess::choose_generic( shielding, true );
  BOOST_CHECK_EQUAL( entered(), "82,500" );

  // The shielding comes back when clearing the lines is undone
  ref_lines->clearAllLines();
  BOOST_CHECK_EQUAL( entered(), "," );
  viewer.undoRedoManager()->executeUndo();
  BOOST_CHECK_EQUAL( entered(), "82,500" );
  BOOST_CHECK_EQUAL( ref_lines->currentlyShowingNuclide().m_input.m_input_txt, "Cs137" );

  // A state of an earlier version may have more
  string xml;
  ref_lines->serialize( xml );
  const size_t ad_pos = xml.find( "<ArealDensity" ), begin_pos = xml.find( '>', ad_pos ) + 1, end_pos = xml.find( '<', begin_pos );
  BOOST_REQUIRE( (ad_pos != string::npos) && (end_pos != string::npos) );
  xml.replace( begin_pos, end_pos - begin_pos, to_string( 1135.0 * PhysicalUnits::g / PhysicalUnits::cm2 ) );
  ref_lines->clearAllLines();
  BOOST_CHECK_NO_THROW( ref_lines->deSerialize( xml ) );
  BOOST_CHECK_EQUAL( entered(), "82,500" );

  // The Detection Confidence Tool can read back its own state
  BOOST_REQUIRE_NO_THROW( viewer.showDetectionLimitTool( "" ) );
  DetectionLimitWindow * const window = ViewerAccess::detection_limit_window( viewer );
  BOOST_REQUIRE( window && window->tool() );
  const string state = window->tool()->encodeStateToUrl();
  BOOST_CHECK_MESSAGE( state.find( "AD=500" ) != string::npos, state );
  BOOST_CHECK_NO_THROW( window->tool()->handleAppUrl( state ) );
  BOOST_CHECK_EQUAL( window->tool()->encodeStateToUrl(), state );
}// BOOST_AUTO_TEST_CASE( ThickMaterialToGenericShielding )


/** Only about the 20 strongest lines are listed to start with, also if the shielding was not finished when the nuclide was chosen. */
BOOST_AUTO_TEST_CASE( DetectionLimitToolManyLinesUnfinishedThickness )
{
  const string cs137 = "interspec://detection-limit/?VER=2&NUC=Cs137&AGE=20y&LIM=ACT&DIST=100 cm&CL=95&SHIELD=&V=1&N=Fe (iron)&G=S&D1=2 cm";

  size_t num_usual = 0;
  for( const string thickness : { "2 cm", "", "1 c" } )
  {
    BOOST_TEST_CONTEXT( "Thickness '" << thickness << "'" )
    {
      ToolSessionFixture fixture;
      BOOST_REQUIRE_NO_THROW( fixture.m_interspec->handleAppUrl( cs137 ) );
      const DetectionLimitTool &tool = *ViewerAccess::detection_limit_window( *fixture.m_interspec )->tool();
      Wt::WLineEdit * const edit = ToolAccess::shielding( tool )->thicknessEdit();
      edit->setText( thickness );
      BOOST_REQUIRE_NO_THROW( edit->changed().emit() );
      BOOST_REQUIRE_NO_THROW( ToolAccess::enter_nuclide( tool, "Ra226" ) );
      edit->setText( "2 cm" );
      BOOST_REQUIRE_NO_THROW( edit->changed().emit() );
      BOOST_CHECK_EQUAL( ToolAccess::error_message( tool ), "" );

      const size_t num_lines = ToolAccess::num_gamma_lines( tool );
      if( num_usual == 0 )
        num_usual = num_lines;
      BOOST_CHECK_GE( num_lines, 10u );
      BOOST_CHECK_MESSAGE( num_lines <= 2*num_usual, num_lines << " lines are listed, instead of the usual " << num_usual );

      // What the user entered is kept
      ToolAccess::enter_min_intensity( tool, 0.5f );
      const size_t num_strong = ToolAccess::num_gamma_lines( tool );
      BOOST_CHECK_LT( num_strong, num_usual );
      for( const string next : { "", "1 c", "2 cm" } )
      {
        edit->setText( next );
        BOOST_REQUIRE_NO_THROW( edit->changed().emit() );
        BOOST_CHECK_EQUAL( ToolAccess::min_intensity( tool ), 0.5f );
      }
      BOOST_CHECK_EQUAL( ToolAccess::num_gamma_lines( tool ), num_strong );
    }//BOOST_TEST_CONTEXT
  }//for( loop over thicknesses )
}// BOOST_AUTO_TEST_CASE( DetectionLimitToolManyLinesUnfinishedThickness )


/** While there is an error instead of a limit, the peak for the previous limit must not be left on the chart. */
BOOST_AUTO_TEST_CASE( DetectionLimitToolNoPeaksWithError )
{
  ToolSessionFixture fixture;
  BOOST_REQUIRE_NO_THROW( fixture.m_interspec->handleAppUrl( "interspec://detection-limit/?VER=2&NUC=Cs137&AGE=20y&LIM=ACT&DIST=100 cm"
                             "&CL=95&ROW0=E:661.657,U:1,L:650,H:670,N:4,CN:FLOAT,CT:LIN&SHIELD=&V=1&N=Fe (iron)&G=S&D1=2 cm" ) );
  DetectionLimitTool &tool = *ViewerAccess::detection_limit_window( *fixture.m_interspec )->tool();
  Wt::WLineEdit * const thickness = ToolAccess::shielding( tool )->thicknessEdit();

  const auto check_valid = [&tool](){
    BOOST_CHECK_EQUAL( ToolAccess::num_shown_peaks( tool ), 1u );
    BOOST_CHECK_EQUAL( ToolAccess::error_message( tool ), "" );
    BOOST_CHECK( ToolAccess::has_reference_lines( tool ) );
  };
  const auto check_error = [&tool]( const string &what ){
    BOOST_CHECK_MESSAGE( ToolAccess::num_shown_peaks( tool ) == 0, what << ": the chart still shows a peak, next to '"
                         << ToolAccess::error_message( tool ) << "'" );
    BOOST_CHECK_MESSAGE( !ToolAccess::error_message( tool ).empty(), what );
  };

  check_valid();
  ToolAccess::enter_distance( tool, "1 c" );
  check_error( "Distance" );
  ToolAccess::enter_distance( tool, "100 cm" );
  check_valid();

  thickness->setText( "1 c" );
  thickness->changed().emit();
  check_error( "Thickness" );
  thickness->setText( "2 cm" );
  thickness->changed().emit();
  check_valid();

  ToolAccess::enter_nuclide( tool, "" );
  check_error( "Nuclide" );
  BOOST_CHECK_MESSAGE( !ToolAccess::has_reference_lines( tool ), "The chart still shows the lines of the previous nuclide" );
}// BOOST_AUTO_TEST_CASE( DetectionLimitToolNoPeaksWithError )


/** Undo and redo of closing the tool has to be for this tool, and not for the simple one. */
BOOST_AUTO_TEST_CASE( DetectionLimitToolRedoClose )
{
  ToolSessionFixture fixture;
  InterSpec &viewer = *fixture.m_interspec;
  UndoRedoManager * const undo = viewer.undoRedoManager();
  BOOST_REQUIRE( undo );

  // A window is only taken to be closed once the event that hid it is over
  const auto let_window_close = [&fixture](){
    for( size_t i = 0; i < 10; ++i )
    {
      fixture.m_lock.reset();
      fixture.m_env->endRequest();
      std::this_thread::sleep_for( std::chrono::milliseconds(20) );
      fixture.m_env->startRequest();
      fixture.m_lock.reset( new Wt::WApplication::UpdateLock( fixture.m_app ) );
    }
  };

  viewer.showDetectionLimitTool( "VER=2&NUC=Cs137&AGE=20y&LIM=ACT&DIST=100 cm&CL=95" );
  viewer.showSimpleMdaWindow();
  let_window_close();
  BOOST_REQUIRE( ViewerAccess::detection_limit_window( viewer ) && ViewerAccess::simple_mda_window( viewer ) );

  ViewerAccess::detection_limit_window( viewer )->hide();  //as the "Close" button does
  let_window_close();
  BOOST_CHECK( !ViewerAccess::detection_limit_window( viewer ) );
  BOOST_CHECK( ViewerAccess::simple_mda_window( viewer ) );

  undo->executeUndo();
  let_window_close();
  BOOST_CHECK_MESSAGE( ViewerAccess::detection_limit_window( viewer ), "Undoing the closing did not open the tool again" );
  BOOST_CHECK( ViewerAccess::simple_mda_window( viewer ) );

  undo->executeRedo();
  let_window_close();
  BOOST_CHECK_MESSAGE( !ViewerAccess::detection_limit_window( viewer ), "Redoing the closing did not close the tool" );
  BOOST_CHECK_MESSAGE( ViewerAccess::simple_mda_window( viewer ), "Redoing the closing closed the simple tool" );
}// BOOST_AUTO_TEST_CASE( DetectionLimitToolRedoClose )


/** Undoing the opening of a tool must delete its window, and not just hide it, which would leave one more for each undo. */
BOOST_AUTO_TEST_CASE( UndoOfOpeningDeletesWindow )
{
  ToolSessionFixture fixture;
  InterSpec &viewer = *fixture.m_interspec;
  UndoRedoManager * const undo = viewer.undoRedoManager();
  BOOST_REQUIRE( undo );

  const string simple_mda = "interspec://simple-mda/DECON?VER=2.1&NUC=Cs137&ENERGY=661.657&DIST=100 cm&LROI=640&UROI=680&CL=95&NSIDE=4";
  for( const string &url : { string("interspec://detection-limit/?VER=2&NUC=Cs137&AGE=20y&LIM=ACT&DIST=100 cm&CL=95"),
                             simple_mda, string("interspec://simple-activity/?V=1&DIST=1 m&GEOM=Point") } )
  {
    BOOST_TEST_CONTEXT( url )
    {
      BOOST_REQUIRE_NO_THROW( viewer.handleAppUrl( url ) );
      Wt::WWidget *opened = ViewerAccess::detection_limit_window( viewer );
      if( !opened )
        opened = ViewerAccess::simple_mda_window( viewer );
      if( !opened )
        opened = ViewerAccess::simple_activity_window( viewer );
      BOOST_REQUIRE( opened );
      const Wt::Core::observing_ptr<Wt::WWidget> window( opened );
      undo->executeUndo();
      BOOST_CHECK( !window );
    }//BOOST_TEST_CONTEXT
  }//for( loop over tools )
}// BOOST_AUTO_TEST_CASE( UndoOfOpeningDeletesWindow )


// The planned measurement time can be entered in the user's language, as its validator allows.
BOOST_AUTO_TEST_CASE( PlannedTimeInOtherLanguage )
{
  // To get at the (protected) text inputs
  struct SimpleAccess : public DetectionLimitSimple
  {
    static Wt::WLineEdit *timeEdit( DetectionLimitSimple *tool ){ return tool->*(&SimpleAccess::m_planTimeEdit); }
    static string age( DetectionLimitSimple *tool ){ return (tool->*(&SimpleAccess::m_nucEnterController))->nuclideAgeStr().toUTF8(); }
  };
  struct ToolAccess : public DetectionLimitTool
  {
    static Wt::WLineEdit *timeEdit( DetectionLimitTool *tool ){ return tool->*(&ToolAccess::m_planTimeEdit); }
  };

  ToolSessionFixture fixture;
  fixture.m_app->setLocale( Wt::WLocale("fr") );

  DetectionLimitSimpleWindow * const simple_window = fixture.m_interspec->showSimpleMdaWindow();
  BOOST_REQUIRE( simple_window && simple_window->tool() );
  DetectionLimitSimple * const simple = simple_window->tool();
  BOOST_REQUIRE_NO_THROW( simple->handleAppUrl( "DECON?VER=2.1&NUC=Cs137&ENERGY=661.657&DIST=100 cm&LROI=640&UROI=680&CL=95"
                                                "&NSIDE=4&MODEL=BACKREF&CONTNORM=FLOAT&CONTTYPE=QUAD&SCALE=864000s" ) );
  BOOST_CHECK_EQUAL( SimpleAccess::timeEdit( simple )->text().toUTF8(), PhysicalUnitsLocalized::printToBestTimeUnits( 10.0*PhysicalUnits::day, 4 ) );
  SimpleAccess::timeEdit( simple )->setText( "5 j" );
  BOOST_CHECK_MESSAGE( simple->encodeStateToUrl().find( "&SCALE=432000s" ) != string::npos, simple->encodeStateToUrl() );

  // The age that is filled in for a peak
  simple->setNuclide( DecayDataBaseServer::database()->nuclide( "Th232" ), 5.0*PhysicalUnits::year, 583.19 );
  BOOST_CHECK_EQUAL( SimpleAccess::age( simple ), PhysicalUnitsLocalized::printToBestTimeUnits( 5.0*PhysicalUnits::year, 5 ) );

  DetectionLimitWindow * const window = fixture.m_interspec->createDetectionLimitTool();
  BOOST_REQUIRE( window && window->tool() );
  DetectionLimitTool * const tool = window->tool();
  BOOST_REQUIRE_NO_THROW( tool->handleAppUrl( "VER=1&NUC=Cs137&LIM=ACT&DIST=100 cm&MODEL=BACKREF&SCALE=864000s" ) );
  BOOST_CHECK_EQUAL( ToolAccess::timeEdit( tool )->text().toUTF8(), PhysicalUnitsLocalized::printToBestTimeUnits( 10.0*PhysicalUnits::day, 4 ) );
  ToolAccess::timeEdit( tool )->setText( "5 j" );
  BOOST_CHECK_MESSAGE( tool->encodeStateToUrl().find( "&SCALE=432000s" ) != string::npos, tool->encodeStateToUrl() );
}//BOOST_AUTO_TEST_CASE( PlannedTimeInOtherLanguage )


// The age of a nuclide in the table of the CNF export can be entered in the user's language, and is shown in it
BOOST_AUTO_TEST_CASE( CnfLibraryAgeInOtherLanguage )
{
  using ExportSpecFileCAM::GenieLibraryModel;
  ToolSessionFixture fixture;

  ExportSpecFileCAM::GenieLibrarySource source;
  source.name = "Test-1";
  source.is_ageable = true;
  source.half_life_seconds = static_cast<float>( 100.0*PhysicalUnits::year/PhysicalUnits::second );
  source.age_seconds = 2.0*PhysicalUnits::year/PhysicalUnits::second;
  GenieLibraryModel model;
  model.setSources( { source } );
  const Wt::WModelIndex index = model.index( 0, static_cast<int>(GenieLibraryModel::Column::Age) );

  const auto entered_age = [&]( const string &text ) -> double {
    const bool taken = model.setData( index, Wt::cpp17::any( Wt::WString::fromUTF8(text) ), Wt::ItemDataRole::Edit );
    return taken ? model.sources()[0].age_seconds*PhysicalUnits::second/PhysicalUnits::day : -1.0;
  };//entered_age

  BOOST_CHECK_CLOSE( entered_age( "3 d" ), 3.0, 1.0E-4 );
  BOOST_CHECK_LT( entered_age( "3 jours" ), 0.0 );

  fixture.m_app->setLocale( Wt::WLocale("fr") );
  BOOST_CHECK_CLOSE( entered_age( "3 d" ), 3.0, 1.0E-4 );
  BOOST_CHECK_CLOSE( entered_age( "5 jours" ), 5.0, 1.0E-4 );
  BOOST_CHECK_LT( entered_age( "5 foos" ), 0.0 );
  BOOST_CHECK_CLOSE( model.sources()[0].age_seconds*PhysicalUnits::second/PhysicalUnits::day, 5.0, 1.0E-4 );
  const Wt::WString shown = Wt::cpp17::any_cast<Wt::WString>( model.data( index, Wt::ItemDataRole::Edit ) );
  BOOST_CHECK_EQUAL( shown.toUTF8(), PhysicalUnitsLocalized::printToBestTimeUnits( 5.0*PhysicalUnits::day ) );
}//BOOST_AUTO_TEST_CASE( CnfLibraryAgeInOtherLanguage )
