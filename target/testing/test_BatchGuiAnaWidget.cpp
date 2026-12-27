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

/** Tests of the options of the batch analysis window, in a real session. */

// Must be defined before Windows.h (or any header that includes it) is included.
#ifdef _WIN32
  #define WIN32_LEAN_AND_MEAN
  #include <winsock2.h>
  #include <windows.h>
#endif

#include "InterSpec_config.h"

#include <memory>
#include <string>
#include <utility>

#include <Wt/WCheckBox.h>
#include <Wt/WApplication.h>
#include <Wt/WContainerWidget.h>
#include <Wt/Test/WTestEnvironment.h>

#define BOOST_TEST_MODULE BatchGuiAnaWidget_suite
#include <boost/test/included/unit_test.hpp>

#include "SpecUtils/Filesystem.h"
#include "SpecUtils/StringAlgo.h"

#include "InterSpec/GroupBox.h"
#include "InterSpec/SpecMeas.h"
#include "InterSpec/BatchPeak.h"
#include "InterSpec/InterSpec.h"
#include "InterSpec/MaterialDB.h"
#include "InterSpec/InterSpecApp.h"
#include "InterSpec/BatchGuiAnaWidget.h"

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

  SpecUtils::ireplace_all( datadir, "%20", " " );
  BOOST_REQUIRE_MESSAGE( SpecUtils::is_file( SpecUtils::append_path(datadir, "sandia.decay.xml") ),
                         "sandia.decay.xml not in '" << datadir << "'" );
  BOOST_REQUIRE_NO_THROW( InterSpec::setStaticDataDirectory( datadir ) );
  BOOST_REQUIRE_NO_THROW( MaterialDB::initialize() );
}//void set_data_dir()


/** Lets a test use the check boxes of the peak fit options. */
struct PeakFitAccess : public BatchGuiPeakFitWidget
{
  static Wt::WCheckBox *fit_all( BatchGuiPeakFitWidget &w ){ return w.*(&PeakFitAccess::m_fit_all_peaks); }
  static Wt::WCheckBox *use_current_background( BatchGuiPeakFitWidget &w ){ return w.*(&PeakFitAccess::m_use_current_background); }
  static bool background_choices_shown( BatchGuiPeakFitWidget &w ){ return !(w.*(&PeakFitAccess::m_background_input))->isHidden(); }
};//struct PeakFitAccess


void set_checked( Wt::WCheckBox * const cb, const bool checked )
{
  cb->setChecked( checked );
  (checked ? cb->checked() : cb->unChecked()).emit();
}


/** A session with a spectrum, that is displayed as foreground and as background. */
class BatchFixture
{
public:
  unique_ptr<Wt::Test::WTestEnvironment> m_env;
  unique_ptr<Wt::WApplication::UpdateLock> m_lock;
  BatchGuiPeakFitWidget *m_widget = nullptr;

  BatchFixture()
  {
    set_data_dir();
    m_env = make_unique<Wt::Test::WTestEnvironment>( "", "", Wt::EntryPointType::Application );
    m_env->setAppRoot( SpecUtils::lexically_normalize_path( SpecUtils::append_path( InterSpec::staticDataDirectory(), ".." ) ) );
    InterSpecApp * const app = new InterSpecApp( *m_env );  //owned by `m_env`
    m_lock = make_unique<Wt::WApplication::UpdateLock>( app );
    InterSpec * const viewer = app->viewer();
    BOOST_REQUIRE( viewer );

    const string path = SpecUtils::append_path( InterSpec::staticDataDirectory(),
                                "reference_spectra/Common_Field_Nuclides/Detective X/Br82_Unshielded.txt" );
    for( const SpecUtils::SpectrumType type : { SpecUtils::SpectrumType::Foreground, SpecUtils::SpectrumType::Background } )
    {
      auto meas = make_shared<SpecMeas>();
      BOOST_REQUIRE_MESSAGE( meas->load_file( path, SpecUtils::ParserType::Auto, path ), "Could not load '" << path << "'" );
      viewer->setSpectrum( meas, { *begin(meas->sample_numbers()) }, type, {} );
      BOOST_REQUIRE( viewer->displayedHistogram( type ) );
    }
    m_widget = app->root()->addNew<BatchGuiPeakFitWidget>();
  }

  ~BatchFixture()
  {
    m_lock.reset();
    m_env.reset();
  }
};//class BatchFixture
}//namespace


/** The background must not be subtracted, nor asked for, while its options are hidden. */
BOOST_AUTO_TEST_CASE( FitAllPeaksBackground )
{
  BatchFixture fixture;
  BatchGuiPeakFitWidget &widget = *fixture.m_widget;

  const auto subtracts_background = [&widget]() -> bool {
    const BatchPeak::BatchPeakFitOptions options = widget.getPeakFitOptions();
    return options.cached_background_subtract_spec || !options.background_subtract_file.empty();
  };

  // The displayed background is used by default
  BOOST_CHECK( PeakFitAccess::background_choices_shown( widget ) );
  BOOST_CHECK( subtracts_background() );

  set_checked( PeakFitAccess::fit_all( widget ), true );
  BOOST_CHECK_MESSAGE( PeakFitAccess::background_choices_shown( widget ) || !subtracts_background(),
                       "The background is subtracted, but the choices for it are hidden" );
  BOOST_CHECK( widget.canDoAnalysis().first );

  // Without the displayed background, a file has to be given, so there must be a place to do that
  set_checked( PeakFitAccess::fit_all( widget ), false );
  set_checked( PeakFitAccess::use_current_background( widget ), false );
  set_checked( PeakFitAccess::fit_all( widget ), true );
  const pair<bool,Wt::WString> status = widget.canDoAnalysis();
  BOOST_CHECK_MESSAGE( PeakFitAccess::background_choices_shown( widget ) || status.first,
                       "Can not do the analysis ('" << status.second.toUTF8() << "'), but the choices for the background are hidden" );
}//BOOST_AUTO_TEST_CASE( FitAllPeaksBackground )
