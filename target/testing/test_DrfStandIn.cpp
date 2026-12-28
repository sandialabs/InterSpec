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

#include <tuple>
#include <memory>
#include <string>
#include <thread>
#include <vector>
#include <functional>

#if( USE_LLM_INTERFACE )
#include <Wt/WApplication.h>
#include <Wt/Test/WTestEnvironment.h>
#endif

#ifdef _WIN32
#include "winsock2.h"
#include "Windows.h"
#endif

#define BOOST_TEST_MODULE DrfStandIn_suite
#include <boost/test/included/unit_test.hpp>

#include "SpecUtils/SpecFile.h"
#include "SpecUtils/Filesystem.h"
#include "SpecUtils/StringAlgo.h"

#include "InterSpec/PeakDef.h"
#include "InterSpec/PeakFit.h"
#include "InterSpec/SpecMeas.h"
#include "InterSpec/InterSpec.h"
#include "InterSpec/PeakFitUtils.h"
#include "InterSpec/AnalystChecks.h"
#include "InterSpec/PeakFitDetPrefs.h"
#include "InterSpec/DecayDataBaseServer.h"
#include "InterSpec/DetectorPeakResponse.h"

#if( USE_LLM_INTERFACE )
#include "InterSpec/LlmConfig.h"
#include "InterSpec/InterSpecApp.h"
#include "InterSpec/UserPreferences.h"
#include "InterSpec/LlmToolRegistry.h"
#include "external_libs/SpecUtils/3rdparty/nlohmann/json.hpp"
#endif

using namespace std;

/* When a spectrum has no DRF, the LLM assistant's qualitative tools use a stand-in DRF for its
 detector class (AnalystChecks::drf_for_checks), which PeakFitUtils::guess_detector_class picks from
 the file's detector type, its metadata, and the automated-search peak widths.  These tests check the
 guess on shipped reference spectra, the stand-in, and that quantitative tools still refuse without a
 real DRF.
 */

namespace
{
  using PeakFitUtils::DetectorClassBasis;
  using PeakFitUtils::CoarseResolutionType;

  string g_data_dir;

  void set_data_dir()
  {
    static bool s_have_set = false;
    if( s_have_set )
      return;
    s_have_set = true;

    const int argc = boost::unit_test::framework::master_test_suite().argc;
    char **argv = boost::unit_test::framework::master_test_suite().argv;

    for( int i = 1; i < argc; ++i )
    {
      const string arg = argv[i];
      if( SpecUtils::istarts_with( arg, "--datadir=" ) )
        g_data_dir = arg.substr( 10 );
    }

    SpecUtils::ireplace_all( g_data_dir, "%20", " " );

    if( g_data_dir.empty() )
    {
      for( const char * const d : { "data", "../data", "../../data", "../../../data" } )
      {
        if( SpecUtils::is_file( SpecUtils::append_path( d, "sandia.decay.xml" ) ) )
        {
          g_data_dir = d;
          break;
        }
      }
    }

    BOOST_REQUIRE_MESSAGE( !g_data_dir.empty(), "Could not find data directory" );
    BOOST_REQUIRE_NO_THROW( InterSpec::setStaticDataDirectory( g_data_dir ) );
    DecayDataBaseServer::setDecayXmlFile( SpecUtils::append_path( g_data_dir, "sandia.decay.xml" ) );
  }//set_data_dir()


  /** A reference spectrum (its first record) with its automated-search peaks. */
  struct RefSpectrum
  {
    shared_ptr<SpecMeas> spec;
    shared_ptr<const SpecUtils::Measurement> meas;
    vector<shared_ptr<const PeakDef>> peaks;
  };


  /** Clears what the class could be read from besides the data: the detector type, the
   manufacturer/model/instrument type strings, and the file name (whose folder names the detector -
   see SpecMeas::guessDetectorTypeFromFileName). */
  void strip_metadata( SpecMeas &spec )
  {
    spec.set_filename( "spectrum.txt" );
    spec.set_detector_type( SpecUtils::DetectorType::Unknown );
    spec.set_manufacturer( "" );
    spec.set_instrument_model( "" );
    spec.set_instrument_type( "" );
    spec.set_remarks( vector<string>{} );
  }


  /** Loads a Common_Field_Nuclides reference spectrum; `edit` changes its metadata before the
   automated peak search, which gets its peak-fit prefs as the app's does: from the detector type,
   else from classifying the data. */
  RefSpectrum load_reference( const string &detector_dir, const string &filename,
                              const std::function<void(SpecMeas &)> &edit = nullptr )
  {
    set_data_dir();
    const string path = SpecUtils::append_path( g_data_dir,
                          SpecUtils::append_path( "reference_spectra/Common_Field_Nuclides",
                                                  SpecUtils::append_path( detector_dir, filename ) ) );
    BOOST_REQUIRE_MESSAGE( SpecUtils::is_file( path ), "Missing reference spectrum: " << path );

    RefSpectrum answer;
    answer.spec = make_shared<SpecMeas>();
    BOOST_REQUIRE( answer.spec->load_file( path, SpecUtils::ParserType::Auto, path ) );
    if( edit )
      edit( *answer.spec );

    answer.meas = answer.spec->measurement_at_index( 0 );
    BOOST_REQUIRE( answer.meas && (answer.meas->num_gamma_channels() > 16) );

    shared_ptr<const PeakFitDetPrefs> prefs = PeakFitDetPrefs::defaultForDetectorType(
          static_cast<int>( answer.spec->detector_type() ), answer.spec->manufacturer(), answer.spec->instrument_model() );
    if( !prefs || (prefs->m_det_type == CoarseResolutionType::Unknown) )
    {
      const shared_ptr<PeakFitDetPrefs> classified = prefs ? make_shared<PeakFitDetPrefs>( *prefs ) : make_shared<PeakFitDetPrefs>();
      classified->m_det_type = PeakFitUtils::coarse_det_type( answer.meas, nullptr );
      prefs = classified;
    }

    answer.peaks = ExperimentalAutomatedPeakSearch::search_for_peaks( answer.meas, nullptr, nullptr, true, prefs );
    return answer;
  }//load_reference(...)


  void check_guess( const RefSpectrum &ref, const CoarseResolutionType type, const DetectorClassBasis basis,
                    const string &label )
  {
    const PeakFitUtils::DetectorClassGuess guess = PeakFitUtils::guess_detector_class( ref.meas, ref.spec, ref.peaks );
    BOOST_CHECK_MESSAGE( guess.type == type, label << ": class " << PeakFitDetPrefs::to_str( guess.type )
                         << ", expected " << PeakFitDetPrefs::to_str( type ) );
    BOOST_CHECK_MESSAGE( guess.basis == basis, label << ": basis '" << PeakFitUtils::to_str( guess.basis )
                         << "', expected '" << PeakFitUtils::to_str( basis ) << "'" );
  }//check_guess(...)


  const auto set_h3d = []( SpecMeas &spec ){ spec.set_manufacturer( "H3D, Inc." ); };
  const auto set_identifinder_unknown = []( SpecMeas &spec ){
    spec.set_detector_type( SpecUtils::DetectorType::IdentiFinderUnknown );
    spec.set_manufacturer( "FLIR" );
    spec.set_instrument_model( "identiFINDER" );
  };
}//namespace


BOOST_AUTO_TEST_CASE( guess_from_file_metadata )
{
  // The parsed detector type of a model with one crystal
  check_guess( load_reference( "Detective X", "Cs137_Unshielded.txt" ),
               CoarseResolutionType::High, DetectorClassBasis::FileDetectorType, "Detective X" );
  check_guess( load_reference( "RadSeeker-CL-LaBr", "Cs137_Unshielded.txt" ),
               CoarseResolutionType::LaBr, DetectorClassBasis::FileDetectorType, "RadSeeker-CL" );
  check_guess( load_reference( "Verifinder-NaI", "Cs137_Unshielded.txt" ),
               CoarseResolutionType::Low, DetectorClassBasis::FileDetectorType, "Verifinder-NaI" );

  // No detector type parsed; the model says NaI
  check_guess( load_reference( "2x4x16-NaI", "Cs137_Unshielded.txt" ),
               CoarseResolutionType::Low, DetectorClassBasis::Metadata, "2x4x16-NaI" );

  // A pixelated CZT detector is known by its manufacturer
  check_guess( load_reference( "CZT_H3D_M400", "Cs137_Unshielded.txt", set_h3d ),
               CoarseResolutionType::CZT, DetectorClassBasis::Metadata, "H3D M400" );
}//guess_from_file_metadata


BOOST_AUTO_TEST_CASE( guess_from_peak_widths )
{
  check_guess( load_reference( "Detective X", "Cs137_Unshielded.txt", strip_metadata ),
               CoarseResolutionType::High, DetectorClassBasis::PeakWidths, "Detective X, no metadata" );
  check_guess( load_reference( "2x4x16-NaI", "Cs137_Unshielded.txt", strip_metadata ),
               CoarseResolutionType::Low, DetectorClassBasis::PeakWidths, "2x4x16-NaI, no metadata" );
  check_guess( load_reference( "RadSeeker-CL-LaBr", "Ir192_Unshielded.txt", strip_metadata ),
               CoarseResolutionType::LaBr, DetectorClassBasis::PeakWidths, "RadSeeker-CL Ir192, no metadata" );

  // Pixelated CZT peaks are about as narrow as a small HPGe's: with nothing else to go on (and too
  //  few channels for an HPGe), no class - and so no stand-in, rather than a wrong one.
  check_guess( load_reference( "CZT_H3D_M400", "Cs137_Unshielded.txt", strip_metadata ),
               CoarseResolutionType::Unknown, DetectorClassBasis::None, "M400, no metadata" );

  // LaBr3 widths between CZT's and LaBr3's usual ones: medium resolution, which has no stand-in
  check_guess( load_reference( "RadSeeker-CL-LaBr", "I131_Unshielded.txt", strip_metadata ),
               CoarseResolutionType::MedRes, DetectorClassBasis::PeakWidths, "RadSeeker-CL I131, no metadata" );

  // No peaks, but many channels: HPGe
  const RefSpectrum hpge = load_reference( "Detective X", "Cs137_Unshielded.txt", strip_metadata );
  const PeakFitUtils::DetectorClassGuess no_peaks = PeakFitUtils::guess_detector_class( hpge.meas, hpge.spec, {} );
  BOOST_CHECK( no_peaks.type == CoarseResolutionType::High );
  BOOST_CHECK( no_peaks.basis == DetectorClassBasis::ChannelCount );

  // fwhm_percent_at_662: the Detective X Cs137 line is ~0.3% FWHM, the 2x4x16 NaI's ~7-8%.
  const double hpge_662 = PeakFitUtils::fwhm_percent_at_662( hpge.peaks, hpge.meas );
  BOOST_CHECK_MESSAGE( (hpge_662 > 0.1) && (hpge_662 < 0.5), "Detective X FWHM at 662: " << hpge_662 << "%" );
  const RefSpectrum nai = load_reference( "2x4x16-NaI", "Cs137_Unshielded.txt" );
  const double nai_662 = PeakFitUtils::fwhm_percent_at_662( nai.peaks, nai.meas );
  BOOST_CHECK_MESSAGE( (nai_662 > 6.0) && (nai_662 < 9.0), "2x4x16-NaI FWHM at 662: " << nai_662 << "%" );
  BOOST_CHECK( PeakFitUtils::fwhm_percent_at_662( {}, nai.meas ) < 0.0 );
}//guess_from_peak_widths


BOOST_AUTO_TEST_CASE( guess_identifinder_of_unknown_model )
{
  // An identiFINDER of unknown model is NaI or LaBr3 (SpecUtils::DetectorType::IdentiFinderUnknown,
  //  whose class is NaI): the peak widths decide.
  check_guess( load_reference( "RadSeeker-CL-LaBr", "Ir192_Unshielded.txt", set_identifinder_unknown ),
               CoarseResolutionType::LaBr, DetectorClassBasis::PeakWidths, "LaBr3 as identiFINDER" );

  // Widths between CZT's and LaBr3's: LaBr3, the type's medium-resolution crystal
  check_guess( load_reference( "RadSeeker-CL-LaBr", "I131_Unshielded.txt", set_identifinder_unknown ),
               CoarseResolutionType::LaBr, DetectorClassBasis::PeakWidths, "LaBr3 I131 as identiFINDER" );

  check_guess( load_reference( "IdentiFINDER-NG", "Cs137_Unshielded.txt", set_identifinder_unknown ),
               CoarseResolutionType::Low, DetectorClassBasis::PeakWidths, "NaI as identiFINDER" );

  // Without peaks, the type's own class
  const RefSpectrum labr = load_reference( "RadSeeker-CL-LaBr", "Ir192_Unshielded.txt", set_identifinder_unknown );
  const PeakFitUtils::DetectorClassGuess no_peaks = PeakFitUtils::guess_detector_class( labr.meas, labr.spec, {} );
  BOOST_CHECK( no_peaks.type == CoarseResolutionType::Low );
  BOOST_CHECK( no_peaks.basis == DetectorClassBasis::FileDetectorType );
}//guess_identifinder_of_unknown_model


BOOST_AUTO_TEST_CASE( stand_in_drf )
{
  // Class generic DRFs: efficiency-only copies, which the spectrum does not get
  const vector<tuple<string,string,function<void(SpecMeas &)>,string>> cases{
    { "RadSeeker-CL-LaBr", "Ir192_Unshielded.txt", strip_metadata, "LaBr 10%" },
    { "2x4x16-NaI",        "Cs137_Unshielded.txt", strip_metadata, "NaI 2x2" },
    { "Detective X",       "Cs137_Unshielded.txt", strip_metadata, "HPGe 40%" },
    { "CZT_H3D_M400",      "Cs137_Unshielded.txt", set_h3d,        "CZT 1.5cm-2cm-2cm" },
    { "RadSeeker-CL-LaBr", "Ir192_Unshielded.txt", set_identifinder_unknown, "LaBr 10%" }
  };

  for( const tuple<string,string,function<void(SpecMeas &)>,string> &c : cases )
  {
    const RefSpectrum ref = load_reference( get<0>(c), get<1>(c), get<2>(c) );
    const AnalystChecks::ChecksDrf checks = AnalystChecks::drf_for_checks( ref.spec, ref.meas, ref.peaks );
    const string label = get<0>(c) + "/" + get<1>(c);

    BOOST_CHECK_MESSAGE( checks.isStandIn, label << ": no stand-in" );
    BOOST_REQUIRE_MESSAGE( checks.drf && checks.drf->isValid(), label << ": no valid DRF" );
    BOOST_CHECK_MESSAGE( checks.standInName == get<3>(c), label << ": stand-in '" << checks.standInName
                         << "', expected '" << get<3>(c) << "'" );
    BOOST_CHECK_MESSAGE( SpecUtils::icontains( checks.standInSource, "generic" ), label << ": " << checks.standInSource );
    BOOST_CHECK( !checks.drf->hasResolutionInfo() );
    BOOST_CHECK( !checks.drf->peakFitDetPrefs() );
    BOOST_CHECK( !ref.spec->detector() );

    // Loaded once: the same object every time
    BOOST_CHECK( AnalystChecks::drf_for_checks( ref.spec, ref.meas, ref.peaks ).drf == checks.drf );
  }//for( const auto &c : cases )

  // An ambiguous class gets no stand-in
  {
    const RefSpectrum ref = load_reference( "CZT_H3D_M400", "Cs137_Unshielded.txt", strip_metadata );
    const AnalystChecks::ChecksDrf checks = AnalystChecks::drf_for_checks( ref.spec, ref.meas, ref.peaks );
    BOOST_CHECK( !checks.drf );
    BOOST_CHECK( !checks.isStandIn );
    BOOST_CHECK( checks.detectorClass.type == CoarseResolutionType::Unknown );
  }

  // A detector type with a default DRF of its own gets that, as the app would load it
  {
    const RefSpectrum ref = load_reference( "Detective X", "Cs137_Unshielded.txt" );
    BOOST_REQUIRE( ref.spec->detector_type() == SpecUtils::DetectorType::DetectiveX );
    const AnalystChecks::ChecksDrf checks = AnalystChecks::drf_for_checks( ref.spec, ref.meas, ref.peaks );
    BOOST_CHECK( checks.isStandIn );
    BOOST_REQUIRE( checks.drf && checks.drf->isValid() );
    BOOST_CHECK_MESSAGE( SpecUtils::icontains( checks.standInSource, "default" ), checks.standInSource );
    BOOST_CHECK_MESSAGE( SpecUtils::icontains( checks.standInName, "Detective" ), checks.standInName );
    BOOST_CHECK( !checks.drf->hasResolutionInfo() );
  }

  // The spectrum's own valid DRF is used as is
  {
    const RefSpectrum ref = load_reference( "RadSeeker-CL-LaBr", "Ir192_Unshielded.txt", strip_metadata );
    const shared_ptr<const DetectorPeakResponse> stand_in = AnalystChecks::drf_for_checks( ref.spec, ref.meas, ref.peaks ).drf;
    BOOST_REQUIRE( stand_in );
    const shared_ptr<DetectorPeakResponse> own = make_shared<DetectorPeakResponse>( *stand_in );
    ref.spec->setDetector( own );

    const AnalystChecks::ChecksDrf checks = AnalystChecks::drf_for_checks( ref.spec, ref.meas, ref.peaks );
    BOOST_CHECK( checks.drf == own );
    BOOST_CHECK( !checks.isStandIn );
    BOOST_CHECK( checks.standInName.empty() );
  }

  // Thread safe: concurrent lookups get the one cached stand-in
  {
    const RefSpectrum ref = load_reference( "2x4x16-NaI", "Cs137_Unshielded.txt", strip_metadata );
    vector<shared_ptr<const DetectorPeakResponse>> found( 8 );
    vector<std::thread> threads;
    for( size_t i = 0; i < found.size(); ++i )
      threads.emplace_back( [&ref, &found, i](){ found[i] = AnalystChecks::drf_for_checks( ref.spec, ref.meas, ref.peaks ).drf; } );
    for( std::thread &t : threads )
      t.join();
    for( const shared_ptr<const DetectorPeakResponse> &drf : found )
      BOOST_CHECK( drf && (drf == found.front()) );
  }
}//stand_in_drf


#if( USE_LLM_INTERFACE )
/** A session with a LaBr3 spectrum and no DRF as its foreground. */
class NoDrfSessionFixture
{
public:
  unique_ptr<Wt::Test::WTestEnvironment> m_env;
  InterSpecApp *m_app = nullptr;
  unique_ptr<Wt::WApplication::UpdateLock> m_update_lock;
  InterSpec *m_interspec = nullptr;
  shared_ptr<LlmTools::ToolRegistry> m_registry;

  NoDrfSessionFixture()
  {
    set_data_dir();

    const string wt_app_root = SpecUtils::lexically_normalize_path( SpecUtils::append_path( g_data_dir, ".." ) );
    m_env.reset( new Wt::Test::WTestEnvironment( "", "", Wt::EntryPointType::Application ) );
    m_env->setAppRoot( wt_app_root );
    m_app = new InterSpecApp( *m_env );
    m_update_lock.reset( new Wt::WApplication::UpdateLock( m_app ) );
    m_interspec = m_app->viewer();
    BOOST_REQUIRE( m_interspec );
    UserPreferences::setPreferenceValue<bool>( "AutoSaveSpectraToDb", false, m_interspec );

    const shared_ptr<const LlmConfig> config = LlmConfig::load();
    BOOST_REQUIRE( config );
    m_registry = make_shared<LlmTools::ToolRegistry>( *config );

    const RefSpectrum ref = load_reference( "RadSeeker-CL-LaBr", "Ir192_Unshielded.txt", strip_metadata );
    m_interspec->setSpectrum( ref.spec, { ref.meas->sample_number() }, SpecUtils::SpectrumType::Foreground, {} );
    BOOST_REQUIRE( m_interspec->measurment( SpecUtils::SpectrumType::Foreground ) == ref.spec );
    BOOST_REQUIRE( !ref.spec->detector() );
  }

  ~NoDrfSessionFixture()
  {
    m_registry.reset();
    m_update_lock.reset();
    m_env.reset();
  }
};//class NoDrfSessionFixture


BOOST_FIXTURE_TEST_CASE( tools_report_stand_in_and_quantitative_refuse, NoDrfSessionFixture )
{
  using nlohmann::json;
  const shared_ptr<SpecMeas> fore = m_interspec->measurment( SpecUtils::SpectrumType::Foreground );

  // get_spectrum_info names the stand-in
  const json info = m_registry->executeTool( "get_spectrum_info", json::object(), m_interspec );
  BOOST_REQUIRE_MESSAGE( info.contains( "standInDrf" ), info.dump() );
  BOOST_CHECK_EQUAL( info["standInDrf"]["name"].get<string>(), "LaBr 10%" );
  BOOST_CHECK_EQUAL( info["standInDrf"]["detectorClass"].get<string>(), "LaBr3" );
  BOOST_CHECK_EQUAL( info["standInDrf"]["basis"].get<string>(), "peak widths" );
  BOOST_CHECK( info["standInDrf"].contains( "usedFor" ) );

  // A qualitative source fit uses it, and says so; the session still has no DRF
  json fit_params;
  fit_params["source"] = "Ir192";
  const json fit = m_registry->executeTool( "add_analysis_peaks_for_source", fit_params, m_interspec );
  BOOST_CHECK_MESSAGE( fit.contains( "peaks" ) && !fit["peaks"].empty(), fit.dump() );
  BOOST_CHECK_MESSAGE( fit.contains( "standInDrf" ) && (fit["standInDrf"] == "LaBr 10%"), fit.dump() );
  BOOST_CHECK( !fore->detector() );

  // Quantitative tools still need a real DRF
  json mda_params;
  mda_params["energy"] = 316.5;
  mda_params["nuclide"] = "Ir192";
  mda_params["distance"] = "1 m";
  // (the detection limit is then only given in counts)
  json mda;
  BOOST_REQUIRE_NO_THROW( mda = m_registry->executeTool( "currie_mda_calc", mda_params, m_interspec ) );
  BOOST_CHECK_MESSAGE( mda.contains( "detectionLimit" ) && !mda.contains( "detectionLimitActivity" ), mda.dump() );
  BOOST_CHECK_MESSAGE( SpecUtils::icontains( mda.value( "noActivityGiven", "" ), "stand-in" ), mda.dump() );

  string info_error;
  try
  {
    m_registry->executeTool( "detector_efficiency_function_info", json::object(), m_interspec );
  }catch( std::exception &e )
  {
    info_error = e.what();
  }
  BOOST_CHECK_MESSAGE( SpecUtils::icontains( info_error, "No detector efficiency function currently loaded" )
                       && SpecUtils::icontains( info_error, "LaBr 10%" ), "DRF info: '" << info_error << "'" );
  BOOST_CHECK( !fore->detector() );
}//tools_report_stand_in_and_quantitative_refuse
#endif //USE_LLM_INTERFACE
