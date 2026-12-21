 cmake_minimum_required(VERSION 3.20 FATAL_ERROR)

# Use the installed BoostConfig.cmake instead of the removed FindBoost module.
# CMP0167 was introduced in CMake 3.30; older CMake (e.g. the Android SDK's
# bundled 3.22.1) doesn't know about it, so guard the SET.
if(POLICY CMP0167)
  cmake_policy(SET CMP0167 NEW)
endif()

# Default macOS deployment target, if not explicitly specified, so Xcode doesn't fall back to the default SDK version
if(APPLE AND NOT DEFINED CMAKE_OSX_DEPLOYMENT_TARGET)
  set(CMAKE_OSX_DEPLOYMENT_TARGET "13.3" CACHE STRING "macOS deployment target")
endif()
# CMake 4.0 made `cmake_minimum_required` below 3.5 a hard error.  Several projects we build as
#  sub-projects still declare less than that - the fetched zlib 1.2.12, plus
#  vendored/submoduled muparserx and SandiaDecay - so configuring with CMake 4 fails
#  without this.  Raising the floor to 3.5 for those sub-projects is what the variable is for,
#  and lets us fix it in one place rather than patching each dependency (some are submodules we
#  cannot change from here).  The variable is new in CMake 3.31 and simply ignored before that.
set( CMAKE_POLICY_VERSION_MINIMUM 3.5 )

project(InterSpec VERSION 1.0.14)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set( CMAKE_POSITION_INDEPENDENT_CODE ON CACHE BOOL "Set PIC to make InterSpec static lib" )

if( CONTAINER_LIBC OR CONTAINER_MUSL)
  set( BUILD_AS_LOCAL_SERVER OFF CACHE INTERNAL "" )
  set( CMAKE_BUILD_TYPE "Release" CACHE STRING "" FORCE)
  set( USE_REL_ACT_TOOL ON CACHE INTERNAL "")
  set( BUILD_FOR_WEB_DEPLOYMENT ON CACHE INTERNAL "" )
  set( CMAKE_INTERPROCEDURAL_OPTIMIZATION TRUE)
  #set( Boost_INCLUDE_DIR "build/_deps/boost-src/libs")
  set( ZLIB_INCLUDE_DIR:STRING "build/_deps/zlib-build")
  set( SpecUtils_PYTHON_BINDINGS ON )
  set( InterSpec_FETCH_DEPENDENCIES ON CACHE INTERNAL "" )
  if( CONTAINER_MUSL )
    # In Alpine, the hardening and link-time-optimization clash for `vsnprintf`, so we need to disable one
    # of these - and for serving to web, lto seems like the better one to disable.
    #set( CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -U_FORTIFY_SOURCE" ) # or  set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -D_FORTIFY_SOURCE=0")
    set(CMAKE_INTERPROCEDURAL_OPTIMIZATION FALSE)
    set( CMAKE_EXE_LINKER_FLAGS "-static -static-libgcc -static-libstdc++" CACHE INTERNAL "")
    set( CMAKE_FIND_LIBRARY_SUFFIXES ".a" CACHE INTERNAL "")
  endif()
endif()

# The multi-session MCP analysis server is built from target/mcp_http, which sets this and the other
#  options it needs before adding this directory; see target/mcp_http/README.md.
option( BUILD_AS_MCP_HTTP_SERVER "Set by target/mcp_http: build the multi-session MCP HTTP analysis server" OFF )

# The browserless, single-session MCP server that clients launch and talk to over stdin/stdout is
#  built from target/mcp_stdio; it hosts its session with Wt's libwttest instead of libwthttp, so
#  it builds its own (static) InterSpecLib.  See target/mcp_stdio/README.md.
option( BUILD_AS_MCP_STDIO_SERVER "Set by target/mcp_stdio: build the stdio MCP server" OFF )

if( InterSpec_FETCH_DEPENDENCIES )
  include( cmake/FetchInterSpecDeps.cmake )
endif( InterSpec_FETCH_DEPENDENCIES )

# If we are the top-level project, we'll build the local-server exe
get_directory_property(hasParent PARENT_DIRECTORY)

option(
    BUILD_AS_ELECTRON_APP
    "Configures the executable to be ran as a Electron app"
    OFF
)
option(
    BUILD_AS_WX_WIDGETS_APP
    "Configures executable to be ran as a wxWidgets-based app"
    OFF
)
option(
    BUILD_FOR_WEB_DEPLOYMENT
    "Selects options appropriate for the web in the future"
    OFF
)
option(
    PRUNE_WT_RESOURCES
    "Remove Wt resources InterSpec never loads (unused themes, font-awesome, jPlayer, IE/RTL assets) from the bundled copy"
    ON
)
if( hasParent )
  option( BUILD_AS_LOCAL_SERVER "Build for use as a server for localhost" OFF )
else( hasParent )
  option( BUILD_AS_LOCAL_SERVER "Build for use as a server for localhost" ON )
endif( hasParent )

if( BUILD_AS_MCP_HTTP_SERVER )
  if( NOT hasParent )
    message( FATAL_ERROR "The MCP HTTP server is built from target/mcp_http, not the top-level directory." )
  endif()
  if( BUILD_FOR_WEB_DEPLOYMENT OR BUILD_AS_ELECTRON_APP OR BUILD_AS_WX_WIDGETS_APP OR NOT BUILD_AS_LOCAL_SERVER )
    message( FATAL_ERROR "BUILD_AS_MCP_HTTP_SERVER is a local-server build, and can not be combined with other app types." )
  endif()
endif( BUILD_AS_MCP_HTTP_SERVER )

if( BUILD_AS_MCP_STDIO_SERVER )
  if( NOT hasParent )
    message( FATAL_ERROR "The stdio MCP server is built from target/mcp_stdio, not the top-level directory." )
  endif()
  if( BUILD_AS_MCP_HTTP_SERVER OR BUILD_AS_UNIT_TEST_SUITE OR BUILD_FOR_WEB_DEPLOYMENT OR BUILD_AS_ELECTRON_APP
      OR BUILD_AS_WX_WIDGETS_APP OR NOT BUILD_AS_LOCAL_SERVER )
    message( FATAL_ERROR "BUILD_AS_MCP_STDIO_SERVER is a local-server build, and can not be combined with other app types." )
  endif()
endif( BUILD_AS_MCP_STDIO_SERVER )


option(
    INCLUDE_ANALYSIS_TEST_SUITE
    "Allow whether user can save and load test spectra"
    OFF
)
option(
    PERFORM_DEVELOPER_CHECKS
    "Performs additional computationally expensive tests during execution"
    OFF
)
option(
    USE_OSX_NATIVE_MENU
    "Mirrors WMenus with OSX native NSMenu (not fully implemented)"
    OFF
)
option(
    USING_ELECTRON_NATIVE_MENU
    "Mirrors WMenus with Electrons native Menu; if off will use the HTML based menus"
    OFF
)

if( USING_ELECTRON_NATIVE_MENU AND NOT BUILD_AS_ELECTRON_APP )
  message( FATAL_ERROR "USING_ELECTRON_NATIVE_MENU requires BUILD_AS_ELECTRON_APP" )
endif()

if( USING_ELECTRON_NATIVE_MENU AND USE_OSX_NATIVE_MENU )
  message( FATAL_ERROR "USING_ELECTRON_NATIVE_MENU and USE_OSX_NATIVE_MENU are mutually exclusive" )
endif()


if( NOT DEFINED TRY_TO_STATIC_LINK )
  if(WIN32)
    set( TRY_TO_STATIC_LINK ON )
  else(WIN32)
    option(TRY_TO_STATIC_LINK "Try to link to static libs whenever possible" OFF)
  endif(WIN32)
endif( NOT DEFINED TRY_TO_STATIC_LINK )

option(
    DRAW_GAMMA_LINES_LOG_AND_LIN
    "Have gamma lines indicators be drawn in log mode when y-axis is log"
    OFF
)
option(USE_DB_TO_STORE_SPECTRA "Use the database to store spectra" ON)
option(
    USE_SPECRUM_FILE_QUERY_WIDGET
    "Enables compilation of the spectrum file query tool (not for web deployment)"
    ON
)
option(
    USE_SEARCH_MODE_3D_CHART
    "Enable 3D chart or searchmode/passthrough data.  Requires Wt >=3.3.4 compiled with WebGL/OpenGL support"
    ON
)
option(USE_TERMINAL_WIDGET "Enables use of terminal widget" ON)

option(USE_DETECTION_LIMIT_TOOL "Enables under-development detection limit tool" ON)

option(USE_QR_CODES "Enables generating QR codes for like DRFs" ON)

option(
    USE_SQLITE3_DB
    "Use SQLITE3 database to store user preferences and spectra"
    ON
)
option(
    USE_MYSQL_DB
    "Use MySQL database to store user preferences and spectra"
    OFF
)
option(USE_GOOGLE_MAP "Use google maps widget" OFF)
set(GOOGLE_MAPS_KEY "" CACHE STRING "Google maps api key.")

option(USE_LEAFLET_MAP "Use leaflet-based maps widget" OFF)
set(LEAFLET_MAPS_KEY "n/a" CACHE STRING "Leaflet maps api key.")

option(USE_REMOTE_RID "Enables using remote RID tool" ON)
option(USE_REL_ACT_TOOL "Enables Relative Activity tool" ON)
option(USE_LLM_INTERFACE "Enables the AI/LLM interface and MCP server code" ON)

# The MCP server exposes this process to outside clients, so it is only built for desktop-style
#  builds; on iOS/Android the LLM assistant itself is still available, just without MCP.  Web
#  deployments get neither, since the LLM config (API keys included) is shared process-wide.
if( USE_LLM_INTERFACE AND NOT (IOS OR ANDROID OR BUILD_FOR_WEB_DEPLOYMENT) )
  set( USE_MCP_SERVER ON )
else()
  set( USE_MCP_SERVER OFF )
endif()

# LLM API calls are normally made by the browser via fetch(), which gets us the system trust
#  store, proxy configuration, PAC/WPAD and often SSO for free.  That only works for providers
#  sending permissive CORS headers though; for one that does not, we need to make the HTTPS
#  request from C++.  This enables a small transport backed by the platform's own HTTP stack
#  (WinHTTP / NSURLSession / Wt::Http::Client) - see InterSpec/NativeHttpClient.h.
#  Which backend is used is decided by platform, not by the user.
#  Defaulted ON where we ship a platform-native backend (Apple and Windows), but only for builds
#  that actually have the LLM interface to use it - see the consistency check further down.  The
#  NSURLSession backend is iOS-clean, so iOS is included here (the iOS Xcode project links the
#  Security and CFNetwork frameworks it needs).
#  On Linux the backend is libcurl, loaded at run time (so only its headers are needed to build).
if( USE_LLM_INTERFACE AND (NOT BUILD_FOR_WEB_DEPLOYMENT) AND (APPLE OR WIN32 OR (UNIX AND NOT ANDROID)) )
  set( DEFAULT_USE_NATIVE_HTTP_CLIENT ON )
else()
  set( DEFAULT_USE_NATIVE_HTTP_CLIENT OFF )
endif()

option(USE_NATIVE_HTTP_CLIENT "Enables a native per-platform HTTPS client for LLM API calls" ${DEFAULT_USE_NATIVE_HTTP_CLIENT})

# How PNG/JPEG images of server-side painted charts (SpectrumChartImage) are made:
#  - Native:  the platform's graphics library - CoreGraphics on macOS/iOS, Wt's Direct2D WRasterImage
#             on Windows (or a Wt built with WRasterImage elsewhere, if asked for explicitly);
#  - Plutovg: plutovg, fetched and compiled in (cmake/Plutovg.cmake); the stdio MCP server's default
#             on every platform, and never the default otherwise;
#  - Browser: no server-side raster; the SVG is rasterized by the connected browser
#             (ClientImageRasterizer).
#  Empty (the default) picks per build, once Wt has been found (below).
if( NOT DEFINED INTERSPEC_RASTER_BACKEND )  # (so a parent project may set it as a normal variable)
  set( INTERSPEC_RASTER_BACKEND "" CACHE STRING "Raster image backend: Native, Plutovg, Browser, or empty for this build's default" )
  set_property( CACHE INTERSPEC_RASTER_BACKEND PROPERTY STRINGS "" Native Plutovg Browser )
endif()


if(BUILD_FOR_WEB_DEPLOYMENT)
    set(TRY_TO_STATIC_LINK OFF)
    set(CMAKE_BUILD_TYPE:STRING "Release")
    set(USE_DB_TO_STORE_SPECTRA ON)
    set(PERFORM_DEVELOPER_CHECKS OFF CACHE INTERNAL "")
    set(SpecUtils_ENABLE_EQUALITY_CHECKS OFF CACHE INTERNAL "")
    set(USE_SPECRUM_FILE_QUERY_WIDGET OFF)
endif(BUILD_FOR_WEB_DEPLOYMENT)


if( IOS OR ANDROID OR BUILD_FOR_WEB_DEPLOYMENT )
  set(USE_BATCH_CLI_TOOLS OFF CACHE INTERNAL "")
  set(USE_BATCH_GUI_TOOLS OFF CACHE INTERNAL "")
else()
  option( USE_BATCH_CLI_TOOLS "Enables command line batch processing." ON )
  option( USE_BATCH_GUI_TOOLS "Enables GUI batch processing." ON )
endif()

if(MSVC)
  option(${PROJECT_NAME}_USE_MSVC_MultiThreadDLL "Use dynamically-link runtime library." OFF)

  if( ${PROJECT_NAME}_USE_MSVC_MultiThreadDLL)
    set(Boost_USE_STATIC_RUNTIME OFF)
    set(CMAKE_MSVC_RUNTIME_LIBRARY "MultiThreaded$<$<CONFIG:Debug>:Debug>DLL")
  else()
    set(Boost_USE_STATIC_RUNTIME ON)
    set(CMAKE_MSVC_RUNTIME_LIBRARY "MultiThreaded$<$<CONFIG:Debug>:Debug>")
  endif()
  message(STATUS "Using CMAKE_MSVC_RUNTIME_LIBRARY ${CMAKE_MSVC_RUNTIME_LIBRARY}")
endif()


set(MAX_SPECTRUM_MEMMORY_SIZE_MB 256
    CACHE STRING
    "Amount of memory to allow spectra to take up before trying to offload them onto disk when not in use"
)

# If we are creating the command-line batch exe, or macOS Quick Look extensions, we will compile
# LibInterSpec as a shared library, so all exe's can use it.  Otherwise we'll statically link everything.
#  (Electron doesnt need a separate exe for batch, and we dont care about disk space for unit tests)
#  The Linux wxWidgets app is one executable that also runs the batch commands (like Electron's
#  `interspec` did), so it links InterSpecLib statically too.
if( (USE_BATCH_CLI_TOOLS OR USE_MACOS_QUICK_LOOK) AND NOT BUILD_AS_ELECTRON_APP AND NOT BUILD_AS_UNIT_TEST_SUITE AND NOT BUILD_AS_MCP_STDIO_SERVER
    AND NOT (BUILD_AS_WX_WIDGETS_APP AND UNIX AND NOT APPLE) )
  set( INTERSPEC_LIB_TYPE SHARED )
  set( BUILD_LibInterSpec_SHARED ON )
else()
  set( INTERSPEC_LIB_TYPE STATIC )
  set( BUILD_LibInterSpec_SHARED OFF )
endif()


SET(MYSQL_DATABASE_TO_USE "dev" CACHE STRING "Which mysql database to use (if applicable): dev/qc/prod")

# Make a cached variable available to parent cmake projects
set( INTERSPEC_VERSION "${PROJECT_VERSION}" CACHE STRING "InterSpec version" )

if(NOT CMAKE_BUILD_TYPE)
    #Default to debug
    SET(CMAKE_BUILD_TYPE Debug CACHE STRING
        "Choose the type of build, options are: None Debug Release RelWithDebInfo MinSizeRel."
        FORCE
    )

    # Set the possible values of build type for cmake-gui
    set_property(
        CACHE CMAKE_BUILD_TYPE
        PROPERTY STRINGS "Debug" "Release" "MinSizeRel" "RelWithDebInfo"
    )
endif(NOT CMAKE_BUILD_TYPE)


if(BUILD_AS_LOCAL_SERVER AND NOT BUILD_AS_MCP_HTTP_SERVER AND NOT BUILD_AS_MCP_STDIO_SERVER)
    set(PERFORM_DEVELOPER_CHECKS ON CACHE INTERNAL "")
    set(SpecUtils_ENABLE_EQUALITY_CHECKS ON CACHE INTERNAL "")
endif(BUILD_AS_LOCAL_SERVER AND NOT BUILD_AS_MCP_HTTP_SERVER AND NOT BUILD_AS_MCP_STDIO_SERVER)


if(BUILD_FOR_WEB_DEPLOYMENT AND BUILD_AS_LOCAL_SERVER )
  message( FATAL_ERROR "You can not build for both local webserver and web deployment" )
endif()



#try to link to static libraries whenever possible
if( TRY_TO_STATIC_LINK )
    if(WIN32)
        SET( ZLIB_USE_STATIC_LIBS "ON" )
        SET(CMAKE_FIND_LIBRARY_SUFFIXES .lib ${CMAKE_FIND_LIBRARY_SUFFIXES})
    else(WIN32)
        SET(CMAKE_FIND_LIBRARY_SUFFIXES .a ${CMAKE_FIND_LIBRARY_SUFFIXES})
    endif(WIN32)
else(TRY_TO_STATIC_LINK)
    SET(CMAKE_FIND_LIBRARY_SUFFIXES .so .dylib ${CMAKE_FIND_LIBRARY_SUFFIXES})
endif(TRY_TO_STATIC_LINK)

find_package( ZLIB REQUIRED )
find_package( Threads REQUIRED )

if( InterSpec_FETCH_DEPENDENCIES )
  set( Wt_INCLUDE_DIR "${wt_SOURCE_DIR}/src" )
else( InterSpec_FETCH_DEPENDENCIES )
  # Static Boost (what the dependency prefixes provide), unless overridden - e.g.
  #  `-DBoost_USE_STATIC_LIBS=OFF` to link a distribution's shared Boost.
  if( NOT DEFINED Boost_USE_STATIC_LIBS )
    set( Boost_USE_STATIC_LIBS ON )
  endif()
  set( Boost_USE_MULTITHREADED ON )
  # Boost.System has been header-only since 1.69, and 1.89 removed its stub library (so asking for
  #  the `system` component fails there); Boost::headers covers it.
  find_package( Boost 1.78 REQUIRED COMPONENTS thread date_time filesystem program_options regex random )

  find_package( Eigen3 REQUIRED NO_MODULE )
  find_package( Ceres REQUIRED )

  # Find Wt 4 via its installed CMake config.  Wt's version file only matches the version as
  #  precisely as it is asked for (`find_package(wt 4.15)` would reject 4.16), so check it here.
  #  Releases are built and tested against 4.15; 4.12.2 is the oldest that compiles (see the
  #  `WT_VERSION` guards, and the static_assert in InterSpecApp.cpp; 4.12.0/4.12.1 can't connect a
  #  lambda of more than three arguments to a signal, WT-9864).
  # wt-config.cmake sets Boost_USE_STATIC_LIBS OFF (for its own Boost lookup); keep ours, so the
  #  later SpecUtils find_package(Boost) still accepts the prefix's static libraries.
  set( _interspec_boost_static ${Boost_USE_STATIC_LIBS} )
  find_package( wt CONFIG REQUIRED )
  set( Boost_USE_STATIC_LIBS ${_interspec_boost_static} )
  if( wt_VERSION VERSION_LESS 4.12.2 )
    message( FATAL_ERROR "InterSpec requires Wt 4.12.2 or newer (found ${wt_VERSION}); 4.15 is recommended." )
  elseif( wt_VERSION VERSION_LESS 4.15 )
    message( WARNING "Building against Wt ${wt_VERSION}: InterSpec is developed and tested with Wt 4.15,"
                     " and older versions have known bugs (some fixed in 4.13, others in 4.15)." )
  endif()

  # Set Wt_INCLUDE_DIR for backward compatibility with downstream references
  get_target_property( _wt_inc Wt::Wt INTERFACE_INCLUDE_DIRECTORIES )
  set( Wt_INCLUDE_DIR "${_wt_inc}" CACHE PATH "Wt include directory" FORCE )
endif( InterSpec_FETCH_DEPENDENCIES )


# Resolve INTERSPEC_RASTER_BACKEND (see its declaration above).  Into a normal variable, so that
#  the cached value stays "" (= per-build default) and switching build kinds never leaves a stale choice.
set( _wt_config_h "" )
foreach( _dir ${Wt_INCLUDE_DIR} "${wt_BINARY_DIR}" )
  if( _dir AND EXISTS "${_dir}/Wt/WConfig.h" )
    set( _wt_config_h "${_dir}/Wt/WConfig.h" )
    break()
  endif()
endforeach()
if( _wt_config_h )
  file( STRINGS "${_wt_config_h}" _wt_raster_define REGEX "^#define WT_HAS_WRASTERIMAGE" )
  if( _wt_raster_define )
    set( WT_HAS_WRASTERIMAGE ON )
  else()
    set( WT_HAS_WRASTERIMAGE OFF )
  endif()
else()
  set( WT_HAS_WRASTERIMAGE ${WIN32} )  # Wt's default WRasterImage is Direct2D on Windows only
endif()

if( INTERSPEC_RASTER_BACKEND )
  set( _raster_backend "${INTERSPEC_RASTER_BACKEND}" )
elseif( BUILD_AS_MCP_STDIO_SERVER )
  set( _raster_backend Plutovg )
elseif( APPLE OR (WIN32 AND WT_HAS_WRASTERIMAGE) )
  set( _raster_backend Native )
else()
  # Linux included, even with a Wt that has WRasterImage: that is GraphicsMagick there.
  set( _raster_backend Browser )
  if( WIN32 )
    message( WARNING "This Wt has no WRasterImage (Direct2D), so chart images will be rasterized by the "
                     "browser; build Wt with WT_WRASTERIMAGE_IMPLEMENTATION=Direct2D (its Windows default)." )
  endif()
endif()

if( NOT _raster_backend MATCHES "^(Native|Plutovg|Browser)$" )
  message( FATAL_ERROR "INTERSPEC_RASTER_BACKEND must be Native, Plutovg, Browser, or empty; not '${_raster_backend}'" )
endif()
if( (_raster_backend STREQUAL "Native") AND NOT (APPLE OR WT_HAS_WRASTERIMAGE) )
  message( FATAL_ERROR "INTERSPEC_RASTER_BACKEND=Native needs CoreGraphics (Apple) or a Wt with WRasterImage." )
endif()
if( (_raster_backend STREQUAL "Browser") AND BUILD_AS_MCP_STDIO_SERVER )
  message( FATAL_ERROR "The stdio MCP server has no browser, so INTERSPEC_RASTER_BACKEND can not be Browser." )
endif()

set( INTERSPEC_RASTER_NATIVE OFF )
set( INTERSPEC_RASTER_PLUTOVG OFF )
set( INTERSPEC_RASTER_BROWSER OFF )
string( TOUPPER "${_raster_backend}" _raster_backend_upper )
set( INTERSPEC_RASTER_${_raster_backend_upper} ON )
message( STATUS "Raster image backend: ${_raster_backend}" )




set(sources
    src/InterSpecApp.cpp
    src/DecayDataBaseServer.cpp
    src/IsotopeSelectionAids.cpp
    src/IsotopeId.cpp
    src/MaterialDB.cpp
    src/PhysicalUnits.cpp
    src/PhysicalUnitsLocalized.cpp
    src/MassAttenuationTool.cpp
    src/DetectorEfficiency.cpp
    src/DetectorPeakResponse.cpp
    src/DetectorEffG2kPar.cpp
    src/DrfAppearance.cpp
    src/DrfImport.cpp
    src/DrfLibrary.cpp
    src/UserLibrary.cpp
    src/UserLibraryPackage.cpp
    src/UserLibraryWindow.cpp
    src/UserLibraryImportDialog.cpp
    src/DrfLibraryWidgets.cpp
    src/AngleOutxImport.cpp
    src/GadrasDetectorDat.cpp
    src/GammaInteractionCalc.cpp
    src/GroupBox.cpp
    src/ShieldingSourceDisplay.cpp
    src/SourceFitNuclideDisplay.cpp
    src/ShieldingSourceDiagram.cpp
    src/ShieldingSourceFitCalc.cpp
    src/ShieldSourcePullTrend.cpp
    src/ShieldingSelect.cpp
    src/ShieldMaterialSuggestion.cpp
    src/GammaXsGui.cpp
    src/ReferenceLineInfo.cpp
    src/ReferenceLinePredef.cpp
    src/ReferencePhotopeakDisplay.cpp
    src/IsotopeNameFilterModel.cpp
    src/ReactionGamma.cpp
    src/IsotopeSearchByEnergy.cpp
    src/IsotopeSearchByEnergyModel.cpp
    src/SpectrumChart.cpp
    src/SpectrumChartImage.cpp
    src/SessionTimer.cpp
    src/ClientImageRasterizer.cpp
    src/SpectrumDataModel.cpp
    src/HelpSystem.cpp
    src/InjaLogDialog.cpp
    src/InterSpec.cpp
    src/InterSpecServer.cpp
    src/PopupDiv.cpp
    src/SpecMeas.cpp
    src/SampleKeyedToolStates.cpp
    src/PeakFit.cpp
    src/PeakFitUtils.cpp
    src/PeakFitDetPrefs.cpp
    src/PeakRoiPolicy.cpp
    src/PeakSkewDetect.cpp
    src/PeakFitDetPrefsGui.cpp
    src/FitSkewParamsTool.cpp
    src/SkewParamsGrid.cpp
    src/PeakFitSpecImp.cpp
    src/PeakDef.cpp
    src/PeakDists.cpp
    src/BersteinPolynomial.cpp
    src/XRayWidthServer.cpp
    src/SpectraFileModel.cpp
    src/AuxWindow.cpp
    src/WidgetUtils.cpp
    src/PeakModel.cpp
    src/PeakInfoDisplay.cpp
    src/WarningWidget.cpp
    src/SpecMeasManager.cpp
    src/InterSpecUser.cpp
    src/CompactFileManager.cpp
    src/OneOverR2Calc.cpp
    src/UnitsConverterTool.cpp
    src/DecayWindow.cpp
    src/DecayActivityDiv.cpp
    src/DecayActivityCalc.cpp
    src/DecayBatchCalc.cpp
    src/DecayBatchCalcWidget.cpp
    src/DecayChainChart.cpp
    src/DecaySelectNuclideDiv.cpp
    src/SpecFileSummary.cpp
    src/GammaCountDialog.cpp
    src/PeakEdit.cpp
    src/UseInfoWindow.cpp
    src/LicenseAndDisclaimersWindow.cpp
    src/FileDragUploadResource.cpp
    src/LocalTimeDelegate.cpp
    src/RowStretchTreeView.cpp
    src/DataBaseVersionUpgrade.cpp
    src/DataBaseUtils.cpp
    src/GadrasShieldScatter.cpp
    src/DoseCalc.cpp
    src/DoseCalcWidget.cpp
    src/GadrasGamFileParser.cpp
    src/ColorSelect.cpp
    src/ColorTheme.cpp
    src/ColorThemeWidget.cpp
    src/ColorThemeWindow.cpp
    src/PeakSearchGuiUtils.cpp
    src/DrfSelect.cpp
    src/DrfChart.cpp
    src/MakeDrf.cpp
    src/MakeDrfPeakEditWindow.cpp
    src/MakeDrfSrcDef.cpp
    src/MakeDrfChart.cpp
    src/MakeDrfFit.cpp
    src/MakeDrfCalc.cpp
    src/MakeDrfWorkspace.cpp
    src/MakeDrfSumming.cpp
    src/MakeFwhmForDrf.cpp
    src/CeeLoUtils.cpp
    src/CascadeSummingCalc.cpp
    src/MakeFixedGeomResponse.cpp
    src/MakeMcResponseForDrf.cpp
    src/DetectorGeometryState.cpp
    src/DetectorGeometryInput.cpp
    src/DetectorGeometryDiagram.cpp
    src/EccUncertOptions.cpp
    src/DrfModifyWidget.cpp
    src/DrfImportWidget.cpp
    src/DrfModifyCalc.cpp
    src/FluxTool.cpp
    src/FluxToolCalc.cpp
    src/NativeFloatSpinBox.cpp
    src/SwitchCheckbox.cpp
    src/EnergyCalTool.cpp
    src/EnergyCal.cpp
    src/EnergyCalGraphical.cpp
    src/EnergyCalUndoRedo.cpp
    src/EnergyCalDevPairWidget.cpp
    src/EnergyCalAddActions.cpp
    src/EnergyCalPreserveWindow.cpp
    src/EnergyCalMultiFile.cpp
    src/EnergyCalGainMatch.cpp
    src/EnergyCalGainGuess.cpp
    src/FitPeaksForNuclides.cpp
    src/FitPeaksForNuclidesGui.cpp
    src/SimpleDialog.cpp
    src/FeatureMarkerWidget.cpp
    src/ShowRiidInstrumentsAna.cpp
    src/D3SpectrumDisplayDiv.cpp
    external_libs/SpecUtils/d3_resources/SpectrumChartD3.js
    external_libs/SpecUtils/d3_resources/SpectrumChartD3.css
    src/D3TimeChart.cpp
    src/GpsSpeed.cpp
    src/ZipArchive.cpp
    src/MultimediaDisplay.cpp
    src/MoreNuclideInfo.cpp
    src/MoreNuclideInfoDisplay.cpp
    src/UndoRedoManager.cpp
    src/AppUtils.cpp
    src/ExportSpecFile.cpp
    src/ExportSpecFileCAM.cpp
    src/EnterAppUrlWindow.cpp
    src/ExternalRidResult.cpp
    src/NuclideSourceEnter.cpp
    src/AddNewPeakDialog.cpp
    src/UserPreferences.cpp
    src/RefSpectraWidget.cpp
    src/RefSpectraModel.cpp
    src/SimpleActivityCalc.cpp
    src/RefLineDynamic.cpp
    src/AnalystChecks.cpp
    src/SumPeakUtils.cpp
    src/BatchPeak.cpp
    src/BatchActivity.cpp
    src/BatchInfoLog.cpp
    src/BatchCascadeFactors.cpp
    src/BatchSampleSelect.cpp
    src/js_inline/SpectrumChart.js
    src/js_inline/InterSpec.js
)

set(headers
    InterSpec/InterSpec_config.h.in
    InterSpec/InterSpecApp.h
    InterSpec/DecayDataBaseServer.h
    InterSpec/IsotopeSelectionAids.h
    InterSpec/IsotopeId.h
    InterSpec/MaterialDB.h
    InterSpec/PhysicalUnits.h
    InterSpec/PhysicalUnitsLocalized.h
    InterSpec/MassAttenuationTool.h
    InterSpec/MassAttenuationTool_imp.hpp
    InterSpec/DetectorEfficiency.h
    InterSpec/DetectorPeakResponse.h
    InterSpec/DetectorEffG2kPar.h
    InterSpec/DrfAppearance.h
    InterSpec/DrfImport.h
    InterSpec/DrfLibrary.h
    InterSpec/UserLibrary.h
    InterSpec/UserLibraryPackage.h
    InterSpec/UserLibraryWindow.h
    InterSpec/UserLibraryImportDialog.h
    InterSpec/DrfLibraryWidgets.h
    InterSpec/AngleOutxImport.h
    InterSpec/GadrasDetectorDat.h
    InterSpec/GammaInteractionCalc.h
    InterSpec/GammaInteractionCalc_imp.hpp
    InterSpec/VolumetricLineIntegration_imp.hpp
    InterSpec/VolumetricElementAperture_imp.hpp
    InterSpec/ShieldingSourceDisplay.h
    InterSpec/SourceFitNuclideDisplay.h
    InterSpec/ShieldingSourceDiagram.h
    InterSpec/ShieldingSourceFitCalc.h
    InterSpec/ShieldSourcePullTrend.h
    InterSpec/ShieldingSelect.h
    InterSpec/ShieldMaterialSuggestion.h
    InterSpec/GammaXsGui.h
    InterSpec/ReferenceLineInfo.h
    InterSpec/ReferenceLinePredef.h
    InterSpec/ReferencePhotopeakDisplay.h
    InterSpec/IsotopeNameFilterModel.h
    InterSpec/ReactionGamma.h
    InterSpec/IsotopeSearchByEnergy.h
    InterSpec/IsotopeSearchByEnergyModel.h
    InterSpec/SpectrumChart.h
    InterSpec/SpectrumChartImage.h
    InterSpec/SessionTimer.h
    InterSpec/ClientImageRasterizer.h
    InterSpec/SpectrumDataModel.h
    InterSpec/HelpSystem.h
    InterSpec/InjaLogDialog.h
    InterSpec/InterSpec.h
    InterSpec/InterSpecServer.h
    InterSpec/PopupDiv.h
    InterSpec/SpecMeas.h
    InterSpec/SampleKeyedToolStates.h
    InterSpec/PeakFit.h
    InterSpec/PeakFit_imp.hpp
    InterSpec/PeakFitUtils.h
    InterSpec/CeresUtils.hpp
    InterSpec/PeakFitDetPrefs.h
    InterSpec/PeakRoiPolicy.h
    InterSpec/PeakSkewDetect.h
    InterSpec/PeakFitDetPrefsGui.h
    InterSpec/SkewParamsGrid.h
    InterSpec/PeakFitSpecImp.h
    InterSpec/PeakDef.h
    InterSpec/PeakDists.h
    InterSpec/PeakDists_imp.hpp
    InterSpec/XRayWidthServer.h
    InterSpec/SpectraFileModel.h
    InterSpec/AuxWindow.h
    InterSpec/WidgetUtils.h
    InterSpec/PeakModel.h
    InterSpec/PeakInfoDisplay.h
    InterSpec/WarningWidget.h
    InterSpec/SpecMeasManager.h
    InterSpec/InterSpecUser.h
    InterSpec/CompactFileManager.h
    InterSpec/OneOverR2Calc.h
    InterSpec/UnitsConverterTool.h
    InterSpec/DecayWindow.h
    InterSpec/DecayActivityDiv.h
    InterSpec/DecayActivityCalc.h
    InterSpec/DecayBatchCalc.h
    InterSpec/DecayBatchCalcWidget.h
    InterSpec/DecayChainChart.h
    InterSpec/DecaySelectNuclideDiv.h
    InterSpec/SpecFileSummary.h
    InterSpec/GammaCountDialog.h
    InterSpec/PeakEdit.h
    InterSpec/UseInfoWindow.h
    InterSpec/LicenseAndDisclaimersWindow.h
    InterSpec/FileDragUploadResource.h
    InterSpec/LocalTimeDelegate.h
    InterSpec/RowStretchTreeView.h
    InterSpec/DataBaseVersionUpgrade.h
    InterSpec/DataBaseUtils.h
    InterSpec/GadrasShieldScatter.h
    InterSpec/DoseCalc.h
    InterSpec/DoseCalcWidget.h
    InterSpec/GadrasGamFileParser.h
    InterSpec/ColorSelect.h
    InterSpec/ColorTheme.h
    InterSpec/ColorThemeWidget.h
    InterSpec/ColorThemeWindow.h
    InterSpec/PeakSearchGuiUtils.h
    InterSpec/DrfSelect.h
    InterSpec/DrfChart.h
    InterSpec/MakeDrf.h
    InterSpec/MakeDrfPeakEditWindow.h
    InterSpec/MakeDrfSrcDef.h
    InterSpec/MakeDrfChart.h
    InterSpec/MakeDrfFit.h
    InterSpec/MakeDrfCalc.h
    InterSpec/MakeDrfWorkspace.h
    InterSpec/MakeDrfSumming.h
    InterSpec/MakeFwhmForDrf.h
    InterSpec/CeeLoUtils.h
    InterSpec/CascadeSummingCalc.h
    InterSpec/MakeFixedGeomResponse.h
    InterSpec/MakeMcResponseForDrf.h
    InterSpec/DetectorGeometryState.h
    InterSpec/DetectorGeometryInput.h
    InterSpec/DetectorGeometryDiagram.h
    InterSpec/EccUncertOptions.h
    InterSpec/DrfModifyWidget.h
    InterSpec/DrfImportWidget.h
    InterSpec/DrfModifyCalc.h
    InterSpec/FluxTool.h
    InterSpec/FluxToolCalc.h
    InterSpec/NativeFloatSpinBox.h
    InterSpec/SwitchCheckbox.h
    InterSpec/EnergyCalTool.h
    InterSpec/EnergyCal.h
    InterSpec/EnergyCalGraphical.h
    InterSpec/EnergyCalUndoRedo.h
    InterSpec/EnergyCalDevPairWidget.h
    InterSpec/EnergyCalAddActions.h
    InterSpec/EnergyCalPreserveWindow.h
    InterSpec/EnergyCalMultiFile.h
    InterSpec/EnergyCalGainMatch.h
    InterSpec/EnergyCalGainGuess.h
    InterSpec/FitPeaksForNuclides.h
    InterSpec/FitPeaksForNuclidesGui.h
    InterSpec/SimpleDialog.h
    InterSpec/FeatureMarkerWidget.h
    InterSpec/ShowRiidInstrumentsAna.h
    InterSpec/D3SpectrumDisplayDiv.h
    InterSpec/D3TimeChart.h
    InterSpec/GpsSpeed.h
    InterSpec/ZipArchive.h
    InterSpec/MultimediaDisplay.h
    InterSpec/MoreNuclideInfo.h
    InterSpec/MoreNuclideInfoDisplay.h
    InterSpec/UndoRedoManager.h
    InterSpec/AppUtils.h
    InterSpec/BersteinPolynomial.hpp
    InterSpec/ExportSpecFile.h
    InterSpec/ExportSpecFileCAM.h
    InterSpec/ExternalRidResult.h
    InterSpec/EnterAppUrlWindow.h
    InterSpec/NuclideSourceEnter.h
    InterSpec/AddNewPeakDialog.h
    InterSpec/UserPreferences.h
    InterSpec/XmlUtils.hpp
    InterSpec/RefSpectraWidget.h
    InterSpec/RefSpectraModel.h
    InterSpec/SimpleActivityCalc.h
    InterSpec/RefLineDynamic.h
    InterSpec/AnalystChecks.h
    InterSpec/SumPeakUtils.h
    InterSpec/BatchPeak.h
    InterSpec/BatchActivity.h
    InterSpec/BatchInfoLog.h
    InterSpec/BatchCascadeFactors.h
    InterSpec/BatchSampleSelect.h
)

if(USE_DB_TO_STORE_SPECTRA)
    list(APPEND sources src/DbFileBrowser.cpp src/UserStatePackage.cpp)
    list(APPEND headers InterSpec/DbFileBrowser.h InterSpec/UserStatePackage.h)
endif(USE_DB_TO_STORE_SPECTRA)


if(INCLUDE_ANALYSIS_TEST_SUITE)
    set(TEST_SUITE_BASE_DIR "." CACHE STRING "Directory containing a 'analysis_tests' directory containing N42 analyst test files.")
    list(APPEND sources src/SpectrumViewerTester.cpp)
    list(APPEND headers InterSpec/SpectrumViewerTester.h)
endif(INCLUDE_ANALYSIS_TEST_SUITE)


#if(IOS)
#    list(APPEND sources target/ios/InterSpec/FileHandling.mm)
#    list(APPEND headers target/ios/InterSpec/FileHandling.h)
#endif(IOS)

if(USE_GOOGLE_MAP)
    list(APPEND sources src/GoogleMap.cpp)
    list(APPEND headers InterSpec/GoogleMap.h)
endif(USE_GOOGLE_MAP)

if(USE_LEAFLET_MAP)
    list(APPEND sources src/LeafletRadMap.cpp)
    list(APPEND headers InterSpec/LeafletRadMap.h)
    list(APPEND OTHER_InterSpec_SUPPORT_FILES InterSpec_resources/LeafletRadMap.js)
endif(USE_LEAFLET_MAP)

if(USE_SEARCH_MODE_3D_CHART)
    list(APPEND sources src/SearchMode3DChart.cpp src/SearchMode3DDataModel.cpp)
    list( APPEND headers InterSpec/SearchMode3DChart.h InterSpec/SearchMode3DDataModel.h )
endif(USE_SEARCH_MODE_3D_CHART)

if(USE_TERMINAL_WIDGET)
    list( APPEND sources src/TerminalModel.cpp src/TerminalWidget.cpp src/js_inline/TerminalWidget.js )
    list( APPEND headers InterSpec/TerminalModel.h InterSpec/TerminalWidget.h )
endif(USE_TERMINAL_WIDGET)

if(USE_DETECTION_LIMIT_TOOL)
    list( APPEND sources src/DetectionLimitCalc.cpp src/DetectionLimitTool.cpp src/DetectionLimitSimple.cpp )
    list( APPEND headers InterSpec/DetectionLimitCalc.h InterSpec/DetectionLimitTool.h InterSpec/DetectionLimitSimple.h )
endif(USE_DETECTION_LIMIT_TOOL)

if(USE_QR_CODES)
  list( APPEND sources external_libs/QR-Code-generator/cpp/qrcodegen.cpp 
        src/QrCode.cpp 
        src/QRSpectrum.cpp
  )

  list( APPEND headers external_libs/QR-Code-generator/cpp/qrcodegen.hpp 
        InterSpec/QrCode.h 
        InterSpec/QRSpectrum.h 
  )
endif(USE_QR_CODES)

if(USE_SPECRUM_FILE_QUERY_WIDGET)
  if( BUILD_FOR_WEB_DEPLOYMENT )
    message( FATAL_ERROR "The spectrum file query widget can not be enabled for web deployments." )
  endif( BUILD_FOR_WEB_DEPLOYMENT )
        
  list( APPEND sources src/SpecFileQuery.cpp src/SpecFileQueryWidget.cpp src/SpecFileQueryDbCache.cpp )
  list( APPEND headers InterSpec/SpecFileQuery.h InterSpec/SpecFileQueryWidget.h InterSpec/SpecFileQueryDbCache.h )
  list( APPEND sources src/js_inline/SpecFileQueryWidget.js )

  # FARM analyses (peak search, GADRAS ID, RelActCalcAuto/FRAM isotopics) run while caching Spectrum File Query results
  list( APPEND sources src/FarmOptions.cpp src/FarmAnalysis.cpp src/EnrichmentResults.cpp
                       src/FarmOptionsWindow.cpp src/FramPopupBox.cpp src/FramPopupDelegate.cpp )
  list( APPEND headers InterSpec/FarmOptions.h InterSpec/FarmAnalysis.h InterSpec/EnrichmentResults.h
                       InterSpec/FarmOptionsWindow.h InterSpec/FramResults.h InterSpec/FramPopupBox.h
                       InterSpec/FramPopupDelegate.h )
endif(USE_SPECRUM_FILE_QUERY_WIDGET)


if( USE_REMOTE_RID )
  list( APPEND sources src/RemoteRid.cpp  )
  list( APPEND headers InterSpec/RemoteRid.h )
endif( USE_REMOTE_RID )


if( USE_REL_ACT_TOOL )
  list( APPEND sources
        src/PeakFitLM.cpp
        src/RelActCalc.cpp
        src/RelActCalcCascade.cpp
        src/RelActCalcAuto.cpp
        src/RelActCalcAuto_Roi.cpp
        src/RelActCalcManual.cpp
        src/RelActAutoGui.cpp
        src/RelActManualGui.cpp
        src/RelActTxtResults.cpp
        src/RelEffChart.cpp
        src/RelEffShieldWidget.cpp
        src/RelActAutoGuiRelEffOptions.cpp
        src/RelActAutoGuiEnergyRange.cpp
        src/RelActAutoGuiNuclide.cpp
        src/RelActAutoGuiFreePeak.cpp
        src/RelActAutoReport.cpp
        src/RelActAutoDev.cpp
        src/BatchRelActAuto.cpp
        src/ShieldingSourceFitPlot.cpp
  )
  
  list( APPEND headers
        InterSpec/PeakFitLM.h
        InterSpec/PeakFitLMObjective_imp.hpp
        InterSpec/RelActCalc.h
        InterSpec/RelActCalc_imp.hpp
        InterSpec/RelActCalc_CeresJetTraits.hpp
        InterSpec/RelActCalcCascade.h
        InterSpec/RelActCalcCascade_imp.hpp
        InterSpec/RelActCalcAuto.h
        InterSpec/RelActCalcAuto_imp.hpp
        InterSpec/RelActCalcAuto_Roi.h
        InterSpec/RelActCalcAuto_EnergyCal_imp.hpp
        InterSpec/RelActCalcAuto_ActiveSet.hpp
        InterSpec/RelActCalcAuto_PreFit.hpp
        InterSpec/RelActCalcAuto_Conditioning.hpp
        InterSpec/RelActCalcAuto_Search_imp.hpp
        InterSpec/RelActCalcAuto_Profile_imp.hpp
        InterSpec/RelActCalcManual.h
        InterSpec/RelActAutoGui.h
        InterSpec/RelActManualGui.h
        InterSpec/RelActTxtResults.h
        InterSpec/RelEffChart.h
        InterSpec/RelEffShieldWidget.h
        InterSpec/ShieldingSourceFitPlot.h
        InterSpec/RelActAutoGuiRelEffOptions.h
        InterSpec/RelActAutoGuiEnergyRange.h
        InterSpec/RelActAutoGuiNuclide.h
        InterSpec/RelActAutoGuiFreePeak.h
        InterSpec/RelActAutoReport.h
        InterSpec/RelActAutoDev.h
        InterSpec/BatchRelActAuto.h
  )
endif( USE_REL_ACT_TOOL )


if( USE_BATCH_CLI_TOOLS )
  list( APPEND sources src/BatchCommandLine.cpp )
  list( APPEND headers InterSpec/BatchCommandLine.h )
endif( USE_BATCH_CLI_TOOLS )


if( USE_BATCH_GUI_TOOLS )
  list( APPEND sources
        src/BatchGuiWidget.cpp
        src/BatchGuiAnaWidget.cpp
        src/BatchGuiInputFile.cpp
  )
  
  list( APPEND headers
        InterSpec/BatchGuiWidget.h
        InterSpec/BatchGuiAnaWidget.h
        InterSpec/BatchGuiInputFile.h
  )
endif( USE_BATCH_GUI_TOOLS )

if( (NOT IOS) AND (NOT ANDROID) AND (NOT BUILD_FOR_WEB_DEPLOYMENT) )
  list( APPEND sources src/DirectorySelector.cpp )
  list( APPEND headers InterSpec/DirectorySelector.h )
endif( (NOT IOS) AND (NOT ANDROID) AND (NOT BUILD_FOR_WEB_DEPLOYMENT) )


# CoreGraphics paint device: Quick Look uses it whatever the raster backend, and it is the Native one.
if( APPLE )
  list( APPEND sources src/CGPaintDevice.cpp )
  list( APPEND headers InterSpec/CGPaintDevice.h )
endif( APPLE )

if( INTERSPEC_RASTER_PLUTOVG )
  include( ${CMAKE_CURRENT_SOURCE_DIR}/cmake/Plutovg.cmake )
endif( INTERSPEC_RASTER_PLUTOVG )

if( BUILD_AS_OSX_APP )
  list( APPEND sources target/macos/macOsUtils.mm target/macos/NativeMenu.mm )
  list( APPEND headers target/macos/macOsUtils.h target/macos/NativeMenu.h )
elseif( APPLE AND BUILD_AS_WX_WIDGETS_APP )
  list( APPEND sources target/macos/macOsUtils.mm )
  list( APPEND headers target/macos/macOsUtils.h )
endif()

if( USE_LLM_INTERFACE )
  if( USE_MCP_SERVER )
    list( APPEND sources src/LlmMcpDispatcher.cpp src/LlmMcpResource.cpp )
    list( APPEND headers InterSpec/LlmMcpDispatcher.h InterSpec/LlmMcpResource.h )
  endif( USE_MCP_SERVER )

  list( APPEND sources src/LlmInterface.cpp src/LlmApiProtocol.cpp src/LlmToolRegistry.cpp src/LlmKnowledgeBase.cpp src/LlmIsotopicsTool.cpp src/LlmActivityFitTool.cpp src/LlmDrfTool.cpp src/LlmRelActManualTool.cpp src/LlmConfig.cpp src/LlmModelPresets.cpp src/LlmPromptTemplate.cpp src/LlmConfigWindow.cpp src/LlmConversationHistory.cpp src/LlmToolGui.cpp src/LlmJsSandboxBridge.cpp src/LlmInteractionDisplay.cpp src/LlmSubAgentFollowup.cpp src/LlmBenchmarkRunner.cpp )
  list( APPEND headers InterSpec/LlmInterface.h InterSpec/LlmApiProtocol.h InterSpec/LlmToolRegistry.h InterSpec/LlmKnowledgeBase.h InterSpec/LlmIsotopicsTool.h InterSpec/LlmActivityFitTool.h InterSpec/LlmDrfTool.h InterSpec/LlmRelActManualTool.h InterSpec/LlmConfig.h InterSpec/LlmModelPresets.h InterSpec/LlmPromptTemplate.h InterSpec/LlmConfigWindow.h InterSpec/LlmConversationHistory.h InterSpec/LlmToolGui.h InterSpec/LlmJsSandboxBridge.h InterSpec/LlmInteractionDisplay.h InterSpec/LlmSubAgentFollowup.h InterSpec/LlmBenchmarkRunner.h )
  list( APPEND OTHER_InterSpec_SUPPORT_FILES InterSpec_resources/LlmJsSandbox.js )
  list( APPEND OTHER_InterSpec_SUPPORT_FILES data/llm_model_presets.xml data/llm_tools_config.xml
    data/llm_agent_MainAgent.xml data/llm_agent_NuclideId.xml data/llm_agent_ActivityFit.xml
    data/llm_agent_Isotopics.xml data/llm_agent_KnowledgeBase.xml data/llm_agent_EnergyCalibration.xml
    data/llm_agent_SpectrumTimeHistory.xml data/llm_agent_InSitu.xml data/llm_judge_prompt.xml
  )

  # The native HTTPS transport: one platform-independent file, plus (once written) exactly one
  #  backend chosen by platform.  Until a platforms backend exists, NativeHttpClient.cpp
  #  supplies a stub that reports Error::BackendUnavailable, so this option always builds and
  #  always links - it just does not do anything useful yet.
  if( USE_NATIVE_HTTP_CLIENT )
    list( APPEND sources src/NativeHttpClient.cpp )
    list( APPEND headers InterSpec/NativeHttpClient.h InterSpec/NativeHttpClientImpl.h )

    # Testing knob: build the Wt::Http::Client backend even where a platform-native one exists, so
    #  the Linux/Android path can be exercised on a development machine.  Needs a dependency
    #  prefix built with WT_ENABLE_SSL=ON (target/dep_build/dep_build_linux.sh), or Wt cannot do https.
    option( USE_LLM_FORCED_NATIVE_WT_HTTP_BACKEND
            "Use the Wt::Http::Client HTTP backend even on platforms with a native one (testing)"
            OFF )
    mark_as_advanced( USE_LLM_FORCED_NATIVE_WT_HTTP_BACKEND )

    # Likewise for the libcurl backend (e.g., on macOS, which has a libcurl).
    option( USE_LLM_FORCED_NATIVE_CURL_HTTP_BACKEND
            "Use the libcurl HTTP backend even on platforms with a native one (testing)"
            OFF )
    mark_as_advanced( USE_LLM_FORCED_NATIVE_CURL_HTTP_BACKEND )
    if( WIN32 AND USE_LLM_FORCED_NATIVE_CURL_HTTP_BACKEND )
      message( FATAL_ERROR "USE_LLM_FORCED_NATIVE_CURL_HTTP_BACKEND is not supported on Windows (the libcurl"
               " backend loads libcurl with dlopen); Windows builds use WinHTTP." )
    endif()

    # libcurl on Linux; it is loaded at run time, so only its headers are needed here.  The
    #  multi-session MCP server keeps Wt::Http::Client, as its container does not ship libcurl.
    set( NATIVE_HTTP_CURL_BACKEND OFF )
    if( USE_LLM_FORCED_NATIVE_CURL_HTTP_BACKEND
        OR (UNIX AND NOT APPLE AND NOT ANDROID AND NOT USE_LLM_FORCED_NATIVE_WT_HTTP_BACKEND
            AND NOT BUILD_AS_MCP_HTTP_SERVER) )
      find_path( CURL_INCLUDE_DIR curl/curl.h )
      if( CURL_INCLUDE_DIR )
        set( NATIVE_HTTP_CURL_BACKEND ON )
      else()
        MESSAGE( WARNING "libcurl headers (curl/curl.h) were not found, so the native HTTP client will"
                 " use Wt::Http::Client, which has no proxy support; install libcurl's development"
                 " headers (e.g., libcurl-devel or libcurl4-openssl-dev) to use libcurl." )
      endif()
    endif()

    if( NATIVE_HTTP_CURL_BACKEND )
      list( APPEND sources src/NativeHttpClient_curl.cpp )
      set( NATIVE_HTTP_HAVE_BACKEND ON )
    elseif( APPLE AND NOT USE_LLM_FORCED_NATIVE_WT_HTTP_BACKEND )
      # One .mm serves both macOS and iOS.  ARC is set per-file because the projects other .mm
      #  files predate it and are written for manual retain/release.
      list( APPEND sources src/NativeHttpClient_apple.mm )
      set_source_files_properties( src/NativeHttpClient_apple.mm
                                   PROPERTIES COMPILE_OPTIONS "-fobjc-arc" )
      set( NATIVE_HTTP_HAVE_BACKEND ON )
    elseif( WIN32 AND NOT USE_LLM_FORCED_NATIVE_WT_HTTP_BACKEND )
      list( APPEND sources src/NativeHttpClient_winhttp.cpp )
      set( NATIVE_HTTP_HAVE_BACKEND ON )
      # NOTE: winhttp is linked further down, after add_library() - target_link_libraries() here
      #  would be a configure error, since InterSpecLib does not exist yet at this point.
      set( NATIVE_HTTP_WINHTTP_BACKEND ON )
    elseif( UNIX OR USE_LLM_FORCED_NATIVE_WT_HTTP_BACKEND )
      list( APPEND sources src/NativeHttpClient_wt.cpp )
      set( NATIVE_HTTP_HAVE_BACKEND ON )
    endif()

    if( NATIVE_HTTP_HAVE_BACKEND )
      # Suppresses the "no backend" stub at the bottom of NativeHttpClient.cpp.
      set_source_files_properties( src/NativeHttpClient.cpp
                                   PROPERTIES COMPILE_DEFINITIONS "NATIVE_HTTP_HAVE_BACKEND=1" )
    else()
      MESSAGE( WARNING "USE_NATIVE_HTTP_CLIENT is enabled, but there is no native HTTP backend"
               " for this platform yet; LLM requests will report BackendUnavailable if routed"
               " to it." )
    endif( NATIVE_HTTP_HAVE_BACKEND )
  endif( USE_NATIVE_HTTP_CLIENT )

  if( BUILD_FOR_WEB_DEPLOYMENT )
    MESSAGE(FATAL_ERROR "The LLM interface can not be enabled for web deployment builds")
  endif( BUILD_FOR_WEB_DEPLOYMENT )
endif( USE_LLM_INTERFACE )

# A native HTTP client with no LLM interface to use it would be a silent no-op, so say so.
if( USE_NATIVE_HTTP_CLIENT AND NOT USE_LLM_INTERFACE )
  MESSAGE(FATAL_ERROR "USE_NATIVE_HTTP_CLIENT is enabled but USE_LLM_INTERFACE is not; the native"
          " HTTP client exists only to serve LLM API calls.  Enable USE_LLM_INTERFACE, or set"
          " USE_NATIVE_HTTP_CLIENT to OFF." )
endif( USE_NATIVE_HTTP_CLIENT AND NOT USE_LLM_INTERFACE )

#Copy D3 resources into InterSpec_resources directory at compile time
include(cmake/DeployJsAndCss.cmake)

# Provides prune_wt_resources(); used below to slim the bundled Wt resources copy
include(cmake/PruneWtResources.cmake)

list(APPEND sources external_libs/SpecUtils/d3_resources/d3.v3.min.js)
deploy_js_resource("${CMAKE_CURRENT_SOURCE_DIR}/external_libs/SpecUtils/d3_resources/d3.v3.min.js"
                    "${CMAKE_CURRENT_BINARY_DIR}/InterSpec_resources/d3.v3.min.js"
)



list( APPEND OTHER_InterSpec_SUPPORT_FILES
  ${CMAKE_CURRENT_SOURCE_DIR}/InterSpec_resources/D3TimeChart.js
  ${CMAKE_CURRENT_SOURCE_DIR}/InterSpec_resources/ShieldingSourceFitPlot.js
  ${CMAKE_CURRENT_SOURCE_DIR}/InterSpec_resources/ShieldingSourceFitPlot.css
  ${CMAKE_CURRENT_SOURCE_DIR}/InterSpec_resources/Shielding3DView.js
  ${CMAKE_CURRENT_SOURCE_DIR}/InterSpec_resources/GltfMini.js
  ${CMAKE_CURRENT_SOURCE_DIR}/InterSpec_resources/Shielding3DView.css
  ${CMAKE_CURRENT_SOURCE_DIR}/InterSpec_resources/Shielding2DView.js
  ${CMAKE_CURRENT_SOURCE_DIR}/InterSpec_resources/Shielding2DView.css
)

deploy_js_resource("${CMAKE_CURRENT_SOURCE_DIR}/external_libs/SpecUtils/d3_resources/SpectrumChartD3.js"
         "${CMAKE_CURRENT_BINARY_DIR}/InterSpec_resources/SpectrumChartD3.js"
         
)

set( CSS_RESOURCES_TO_COPY "SpectrumChartD3.css" )
    
foreach(_file ${CSS_RESOURCES_TO_COPY})
  deploy_css_resource("${CMAKE_CURRENT_SOURCE_DIR}/external_libs/SpecUtils/d3_resources/${_file}"
          "${CMAKE_CURRENT_BINARY_DIR}/InterSpec_resources/${_file}"
  )
endforeach()


if( NOT WT_RESOURCES_DIRECTORY )
  find_path( WT_RESOURCES_DIRECTORY
    form.css
    HINTS ${Wt_INCLUDE_DIR}/../share/Wt/resources
    NO_DEFAULT_PATH
  )
endif( NOT WT_RESOURCES_DIRECTORY )

#Set SpecUtils compile options
set(SpecUtils_NO_BOOST_LIB OFF
    CACHE BOOL "Use boost for threading primitives in SpecUtils"
)

if( APPLE OR ANDROID )
  set(SpecUtils_USE_WT_THREADPOOL OFF CACHE BOOL "")
else( APPLE OR ANDROID  )
  set(SpecUtils_USE_WT_THREADPOOL ON CACHE BOOL "")
endif( APPLE OR ANDROID  )
set(SpecUtils_EXTERNALLY_DEFINED_LOG_MESSAGE ON CACHE BOOL "")
set(SpecUtils_BUILD_UNIT_TESTS OFF CACHE BOOL "")
set(SpecUtils_BUILD_REGRESSION_TEST OFF CACHE BOOL "")
set(SpecUtils_PYTHON_BINDINGS OFF CACHE BOOL "")
set(SpecUtils_JAVA_SWIG OFF CACHE BOOL "")
set(SpecUtils_ENABLE_D3_CHART ON CACHE BOOL "")
set(SpecUtils_D3_SUPPORT_FILE_STATIC OFF CACHE BOOL "")
set(SpecUtils_D3_SCRIPTS_RUNTIME_DIR "InterSpec_resources" CACHE STRING "")
set(SpecUtils_ENABLE_URI_SPECTRA ${USE_QR_CODES} CACHE BOOL "")
set(SpecUtils_FLT_PARSE_METHOD "boost" CACHE STRING "")

#add in all the subdirectories the project will always use
add_subdirectory(external_libs/SpecUtils)
add_subdirectory(external_libs/SandiaDecay)
add_subdirectory(external_libs/muparserx-4.0.7)
add_subdirectory(external_libs/VoigtDistribution)

# CeeLo Monte-Carlo detector-response library (MC-parameterized DRFs).
# CeeLo's CMake disables -march=native when built as a subproject, and skips
# its own SandiaDecay add_subdirectory when the target already exists (it does
# here, since SandiaDecay is added above).  The CeeLoCascade adapter needs the
# "enriched" SandiaDecay (a2/a4, level-scheme topology, beta level feeds);
# external_libs/SandiaDecay carries it on its feature/cascadeDetails branch, so
# CeeLo and InterSpec compile against one and the same decay library.
set(CEELO_BUILD_TESTS OFF CACHE BOOL "")
set(CEELO_BUILD_EXAMPLES OFF CACHE BOOL "")
set(CEELO_WITH_SANDIADECAY ON CACHE BOOL "")
set(CEELO_BUILD_RESPONSE ON CACHE BOOL "")
# CeeLo does not vendor rapidxml; point it at SpecUtils' copy (same headers
# InterSpec itself compiles against, so ODR-safe).
set(CEELO_RAPIDXML_DIR "${CMAKE_CURRENT_SOURCE_DIR}/external_libs/SpecUtils/3rdparty" CACHE PATH "")
add_subdirectory(external_libs/CeeLo)

add_library(InterSpecLib ${INTERSPEC_LIB_TYPE} ${sources} ${headers} )

# How libstdc++/libgcc get linked, in one place, for every consumer of InterSpecLib.
#  Must come after InterSpecLib exists, since the policy is attached to that target.
include( ${CMAKE_CURRENT_SOURCE_DIR}/cmake/CxxRuntimePolicy.cmake )

# If we are the top-level project, we'll build the local-server exe
if( NOT hasParent)
  add_executable(InterSpecExe main.cpp)
  target_link_libraries(InterSpecExe PUBLIC InterSpecLib)
  set_target_properties(InterSpecExe PROPERTIES OUTPUT_NAME "InterSpec")
  # Tell the runtime linker to search ../lib beside the executable
  if(UNIX AND NOT APPLE)           # $ORIGIN is a Linux/BSD feature
    set_target_properties(InterSpecExe PROPERTIES
        BUILD_RPATH  "$ORIGIN/../lib"
        INSTALL_RPATH "$ORIGIN/../lib")
    # makes variables such as $ORIGIN legal in BUILD_RPATH
    set(CMAKE_BUILD_RPATH_USE_ORIGIN ON)
  endif()
endif()


set_target_properties(InterSpecLib PROPERTIES PREFIX "")
set_target_properties(InterSpecLib PROPERTIES OUTPUT_NAME "InterSpec")

if((UNIX AND NOT APPLE) AND (BUILD_FOR_WEB_DEPLOYMENT OR BUILD_AS_LOCAL_SERVER) AND TARGET InterSpecExe )           # $ORIGIN is a Linux/BSD feature
  set_target_properties(InterSpecExe PROPERTIES
      BUILD_RPATH  "$ORIGIN/../lib"
      INSTALL_RPATH "$ORIGIN/../lib")
  # makes variables such as $ORIGIN legal in BUILD_RPATH
  set(CMAKE_BUILD_RPATH_USE_ORIGIN ON)
endif()

# Turn off some compiler warnings
target_compile_options(InterSpecLib PRIVATE
     $<$<OR:$<CXX_COMPILER_ID:Clang>,$<CXX_COMPILER_ID:AppleClang>,$<CXX_COMPILER_ID:GNU>>:
          -Wno-inconsistent-missing-override>  # Turn off a bunch of warnings like: WTreeView:399:20: warning: 'headerWidget' overrides a member function but is not marked 'override' [-Winconsistent-missing-override]
     $<$<CXX_COMPILER_ID:MSVC>:
          >)

# TODO: Remove BOOST_BIND_GLOBAL_PLACEHOLDERS once Wt 4 migration is complete
#  (Wt 3 triggered this, but InterSpec code may still use boost::bind global placeholders)
SET(CMAKE_CXX_FLAGS  "${CMAKE_CXX_FLAGS} -D BOOST_BIND_GLOBAL_PLACEHOLDERS")
          
if(WIN32)
  target_compile_options( InterSpecLib PUBLIC /bigobj )
  #0x0A00==Win10 (Windows 10 is the minimum supported OS)
  # NOMINMAX: <windows.h> otherwise defines function-like min(a,b)/max(a,b) macros that turn any
  #  later std::max(a,b), std::numeric_limits<T>::max(), etc. into MSVC error C2589.  A couple of
  #  translation units (e.g. InterSpecApp.cpp, RemoteRid.cpp) pull in <windows.h> without guarding
  #  this themselves, and it is PUBLIC so it also reaches the wx/electron/batch executable sources
  #  that include <windows.h> via wxWidgets.  (The testing target sets this too.)
  target_compile_definitions( InterSpecLib PUBLIC -D _WIN32_WINNT=0x0A00 -D WINVER=0x0A00 -D _SCL_SECURE_NO_WARNINGS -D NOMINMAX )
  target_compile_definitions( InterSpecLib PRIVATE InterSpec_EXPORTS )
        
  if( INTERSPEC_LIB_TYPE STREQUAL "SHARED" )
    # We get error compiling multi-processor debug build of shared LibInterSpec, presumably due to some 
    #  file locking issues, so only enable parallel builds for release, if we are building shared LibInterSpec
    target_compile_options( InterSpecLib PUBLIC $<$<CONFIG:Release>:/MP> )
  else()
    add_definitions( /MP )
  endif()
endif(WIN32)

target_link_libraries(
    InterSpecLib
    PUBLIC
    Threads::Threads
    SpecUtils
    SandiaDecay
    muparserx
    Boost::thread
    Boost::date_time
    $<TARGET_NAME_IF_EXISTS:Boost::system>
    $<TARGET_NAME_IF_EXISTS:Boost::headers>
    Boost::filesystem
    Boost::program_options
    Boost::regex
    Boost::random
    ZLIB::ZLIB
    Eigen3::Eigen
    ${CMAKE_DL_LIBS}
    VoigtDistribution
    CeeLo
    PRIVATE
    Ceres::ceres
)

# The cascade adapter is only built when CEELO_WITH_SANDIADECAY is ON (needs
# the enriched SandiaDecay).  Link it only if the target actually exists, so a
# build tree configured with it OFF does not try to link a bare -lCeeLoCascade.
if( TARGET CeeLoCascade )
  target_link_libraries( InterSpecLib PUBLIC CeeLoCascade )
endif()

if( USE_SPECRUM_FILE_QUERY_WIDGET )
    add_subdirectory(external_libs/pugixml-1.9)
    target_link_libraries(InterSpecLib PUBLIC pugixml)
endif( USE_SPECRUM_FILE_QUERY_WIDGET )


if(USE_MYSQL_DB EQUAL USE_SQLITE3_DB)
    MESSAGE(FATAL_ERROR "Exactly one type of database (MySQL or SQLITE3) must be chosen")
endif()

set( RAPID_XML_INC_DIR ${CMAKE_CURRENT_SOURCE_DIR}/external_libs/SpecUtils/3rdparty )

target_include_directories( InterSpecLib
  PUBLIC
    ${CMAKE_CURRENT_SOURCE_DIR}
    ${CMAKE_BINARY_DIR}
    ${RAPID_XML_INC_DIR}
    external_libs
)

# Mark Wt headers as SYSTEM to suppress warnings from those headers
if( InterSpec_FETCH_DEPENDENCIES )
  target_include_directories( InterSpecLib SYSTEM PUBLIC ${wt_SOURCE_DIR}/src )
else()
  target_include_directories( InterSpecLib SYSTEM PUBLIC ${Wt_INCLUDE_DIR} )
endif()


if( InterSpec_FETCH_DEPENDENCIES )
  if( BUILD_AS_MCP_STDIO_SERVER )
    set( INTERSPEC_WT_CONNECTOR_LIB wttest )
  else()
    set( INTERSPEC_WT_CONNECTOR_LIB wthttp )
  endif()

  target_link_libraries( InterSpecLib
    PUBLIC
      Boost::math Boost::scope_exit Boost::uuid Boost::iostreams Boost::assign Boost::multi_array Boost::crc Boost::process
      wt
      ${INTERSPEC_WT_CONNECTOR_LIB}
      wtdbosqlite3
      wtdbo
  )

  target_include_directories( InterSpecLib SYSTEM
    PUBLIC
      ${wt_BINARY_DIR}
      ${INTERSPEC_FETCH_BOOST_INCLUDES}
  )
else( InterSpec_FETCH_DEPENDENCIES )
  # Wt 4 modern CMake targets; include dirs and transitive deps are automatic
  if( BUILD_AS_UNIT_TEST_SUITE OR BUILD_AS_MCP_STDIO_SERVER )
    target_link_libraries( InterSpecLib PUBLIC Wt::Test )
  else( BUILD_AS_UNIT_TEST_SUITE OR BUILD_AS_MCP_STDIO_SERVER )
    target_link_libraries( InterSpecLib PUBLIC Wt::HTTP )
  endif( BUILD_AS_UNIT_TEST_SUITE OR BUILD_AS_MCP_STDIO_SERVER )

  target_link_libraries( InterSpecLib PUBLIC Wt::Wt Wt::Dbo Wt::DboSqlite3 )
endif( InterSpec_FETCH_DEPENDENCIES )

# NOTE: upstream carried a Linux-only fixup here that repeated the Boost archives by file path
#  after the Wt libraries, because the old cmake/FindWt.cmake handed us bare `.a` paths and CMake
#  had no idea Wt depended on Boost, so ld saw libwt.a after the Boost archives were consumed.
#  Wt 4 is found with `find_package(wt CONFIG)`, which yields real imported targets carrying
#  their own INTERFACE_LINK_LIBRARIES, so CMake orders Boost after Wt by itself.  FindWt.cmake is
#  gone; the fixup went with it.


if( BUILD_AS_OSX_APP OR (APPLE AND BUILD_AS_WX_WIDGETS_APP) )
  FIND_LIBRARY(COCOA_LIBRARY Cocoa)
  FIND_LIBRARY(COREDATA_LIBRARY CoreData)
  FIND_LIBRARY(APPKIT_LIBRARY AppKit)
  FIND_LIBRARY(FOUNDATION_LIBRARY Foundation)

  MARK_AS_ADVANCED( COCOA_LIBRARY COREDATA_LIBRARY APPKIT_LIBRARY FOUNDATION_LIBRARY )

  target_link_libraries( InterSpecLib PUBLIC ${COCOA_LIBRARY} ${APPKIT_LIBRARY} ${COREDATA_LIBRARY} ${FOUNDATION_LIBRARY} )
endif()

if( APPLE )
  # For CGPaintDevice.  (Cocoa/Carbon would bring these in for some builds, but not a plain local server.)
  FIND_LIBRARY( COREGRAPHICS_LIBRARY CoreGraphics )
  FIND_LIBRARY( CORETEXT_LIBRARY CoreText )
  FIND_LIBRARY( IMAGEIO_LIBRARY ImageIO )
  FIND_LIBRARY( COREFOUNDATION_LIBRARY CoreFoundation )
  MARK_AS_ADVANCED( COREGRAPHICS_LIBRARY CORETEXT_LIBRARY IMAGEIO_LIBRARY COREFOUNDATION_LIBRARY )
  target_link_libraries( InterSpecLib PUBLIC ${COREGRAPHICS_LIBRARY} ${CORETEXT_LIBRARY}
                                             ${IMAGEIO_LIBRARY} ${COREFOUNDATION_LIBRARY} )
endif( APPLE )

if( INTERSPEC_RASTER_PLUTOVG )
  target_link_libraries( InterSpecLib PRIVATE plutovg::plutovg )
endif( INTERSPEC_RASTER_PLUTOVG )

if( WIN32 AND INTERSPEC_RASTER_NATIVE )
  # Wt's Direct2D WRasterImage; only pulled out of a static wt.lib once InterSpec references it.
  target_link_libraries( InterSpecLib PUBLIC d2d1 dwrite windowscodecs )
endif( WIN32 AND INTERSPEC_RASTER_NATIVE )

# The native HTTP backends need frameworks/libs the blocks above do not necessarily provide -
#  Foundation is only linked for the app-bundle and wxWidgets builds, which misses the plain
#  BUILD_AS_LOCAL_SERVER build used during development.  (FIND_LIBRARY caches, so asking again
#  for something already found above is free.)
if( USE_NATIVE_HTTP_CLIENT )
  if( APPLE )
    FIND_LIBRARY( FOUNDATION_LIBRARY Foundation )  # NSURLSession
    FIND_LIBRARY( SECURITY_LIBRARY Security )      # SecTrust*, for the custom-CA escape hatch
    FIND_LIBRARY( CFNETWORK_LIBRARY CFNetwork )    # kCFNetworkProxies*, for the proxy override
    MARK_AS_ADVANCED( FOUNDATION_LIBRARY SECURITY_LIBRARY CFNETWORK_LIBRARY )
    target_link_libraries( InterSpecLib PUBLIC ${FOUNDATION_LIBRARY} ${SECURITY_LIBRARY}
                                               ${CFNETWORK_LIBRARY} )
  elseif( NATIVE_HTTP_WINHTTP_BACKEND )
    # Ships with every Windows install; no third-party dependency.
    target_link_libraries( InterSpecLib PUBLIC winhttp )
  endif()

  if( NATIVE_HTTP_CURL_BACKEND )
    # Headers only (libcurl itself is dlopen'ed); on macOS they come with the SDK.
    if( NOT APPLE )
      target_include_directories( InterSpecLib PRIVATE ${CURL_INCLUDE_DIR} )
    endif()
    target_link_libraries( InterSpecLib PUBLIC ${CMAKE_DL_LIBS} )
  endif( NATIVE_HTTP_CURL_BACKEND )

endif( USE_NATIVE_HTTP_CLIENT )


# If the Wt we are linking against was built with SSL, we have to supply OpenSSL at this final
#  link, whatever else is enabled: Wt links it PRIVATE into a static libwt.a, and InterSpecServer
#  already pulls in Wt/Http/Client, so Client.o - and its OpenSSL references - is always present.
#  Deliberately NOT gated on USE_NATIVE_HTTP_CLIENT: a prefix built with WT_ENABLE_SSL=ON would
#  otherwise fail to link any build that has the native transport switched off.
#
#  WConfig.h is the authoritative signal; the presence of libssl.a in the prefix is not, since a
#  prefix can contain OpenSSL while its Wt was configured without it.
if( EXISTS "${Wt_INCLUDE_DIR}/Wt/WConfig.h" )
  file( READ "${Wt_INCLUDE_DIR}/Wt/WConfig.h" _wt_config_contents )
  string( REGEX MATCH "\n#define WT_WITH_SSL" _wt_has_ssl "${_wt_config_contents}" )

  if( _wt_has_ssl )
    find_library( INTERSPEC_SSL_LIB    NAMES ssl    HINTS ${CMAKE_PREFIX_PATH} ${Wt_INCLUDE_DIR}/../lib PATH_SUFFIXES lib )
    find_library( INTERSPEC_CRYPTO_LIB NAMES crypto HINTS ${CMAKE_PREFIX_PATH} ${Wt_INCLUDE_DIR}/../lib PATH_SUFFIXES lib )
    mark_as_advanced( INTERSPEC_SSL_LIB INTERSPEC_CRYPTO_LIB )

    if( INTERSPEC_SSL_LIB AND INTERSPEC_CRYPTO_LIB )
      message( STATUS "Wt was built with SSL; linking ${INTERSPEC_SSL_LIB}" )
      target_link_libraries( InterSpecLib PUBLIC ${INTERSPEC_SSL_LIB} ${INTERSPEC_CRYPTO_LIB} )
    else()
      message( FATAL_ERROR "Wt was built with SSL support (WT_WITH_SSL is defined in its"
               " WConfig.h), but no OpenSSL could be found to link against.  Point"
               " CMAKE_PREFIX_PATH at the dependency prefix that Wt was built into." )
    endif()
  endif( _wt_has_ssl )
endif()

if( BUILD_AS_OSX_APP )
  if( INTERSPEC_LIB_TYPE STREQUAL "SHARED" )
    set_target_properties( InterSpecLib PROPERTIES
      FRAMEWORK TRUE
      FRAMEWORK_VERSION A
      MACOSX_FRAMEWORK_IDENTIFIER gov.sandia.InterSpecFramework
      MACOSX_FRAMEWORK_SHORT_VERSION_STRING 1.0
      MACOSX_FRAMEWORK_BUNDLE_VERSION 1.0.0
      MACOSX_FRAMEWORK_COPYRIGHT "© 2024 Sandia National Laboratories"
      # XCODE_ATTRIBUTE_INSTALL_PATH @executable_path/../Frameworks/
      XCODE_ATTRIBUTE_SKIP_INSTALL "Yes"
    )
    
    set_target_properties( InterSpecLib PROPERTIES
      XCODE_ATTRIBUTE_PRODUCT_BUNDLE_IDENTIFIER gov.sandia.InterSpecFramework
    )
    
    set_target_properties( InterSpecLib PROPERTIES
      PUBLIC_HEADER "InterSpec_config.h"
    )
  endif( INTERSPEC_LIB_TYPE STREQUAL "SHARED" )
endif( BUILD_AS_OSX_APP )


if( BUILD_AS_LOCAL_SERVER AND (CMAKE_GENERATOR STREQUAL "Xcode") )
    # Setting Xcode working directory requires cmake 3.17
    if( (${CMAKE_VERSION} VERSION_GREATER_EQUAL "3.17.0") AND TARGET InterSpecExe )
        set_target_properties(InterSpecExe PROPERTIES
            XCODE_GENERATE_SCHEME TRUE
            XCODE_SCHEME_WORKING_DIRECTORY "${CMAKE_BINARY_DIR}"
        )
    endif()
    
    set(CMAKE_XCODE_ATTRIBUTE_CODE_SIGNING_ALLOWED "NO") #macOS 26 requires this, or else we get some error for development
endif( BUILD_AS_LOCAL_SERVER AND (CMAKE_GENERATOR STREQUAL "Xcode") )

if(MSVC AND (NOT hasParent))
  set_target_properties( InterSpecExe PROPERTIES VS_DEBUGGER_WORKING_DIRECTORY "${CMAKE_SOURCE_DIR}")
endif(MSVC AND (NOT hasParent))

#bellow is what I need to get things working 20131120 for statically linked
if(TRY_TO_STATIC_LINK)
    if(APPLE AND NOT IOS)
        find_library( CARBON_LIBRARY Carbon REQUIRED )
        find_library( FOUNDATION_LIBRARY Foundation REQUIRED )
        mark_as_advanced( CARBON_LIBRARY FOUNDATION_LIBRARY )
        target_link_libraries( InterSpecLib PUBLIC ${CARBON_LIBRARY} ${FOUNDATION_LIBRARY} )

        if(USE_OSX_NATIVE_MENU)
          find_library( APP_KIT_LIBRARY AppKit REQUIRED )
          mark_as_advanced( APP_KIT_LIBRARY )
          target_link_libraries( InterSpecLib PUBLIC ${APP_KIT_LIBRARY} )
        endif(USE_OSX_NATIVE_MENU)
    endif(APPLE AND NOT IOS)

    if( USE_MYSQL_DB AND TARGET Wt::DboMySQL )
      target_link_libraries( InterSpecLib PUBLIC Wt::DboMySQL )
    endif( USE_MYSQL_DB AND TARGET Wt::DboMySQL )

    if(("${CMAKE_SYSTEM}" MATCHES "Linux") AND (NOT ANDROID))
        # librt is folded into libc since glibc 2.34 (where it may exist only as an empty archive)
        find_library( RT_LIB rt )
        if( RT_LIB )
          target_link_libraries(InterSpecLib PUBLIC ${RT_LIB})
        endif()

        # libstdc++/libgcc linkage is handled by cmake/CxxRuntimePolicy.cmake
        #Next line statically links to pthread, copying whole archive into exe
        #set(CMAKE_EXE_LINKER_FLAGS ${CMAKE_EXE_LINKER_FLAGS} "-static -pthread -Wl,--whole-archive -lpthread -Wl,--no-whole-archive")
    endif(("${CMAKE_SYSTEM}" MATCHES "Linux") AND (NOT ANDROID))
endif(TRY_TO_STATIC_LINK)


if( TARGET Wt::DboSqlite3 OR InterSpec_FETCH_DEPENDENCIES )
  set( HAS_WT_DBO_SQLITE3 TRUE )
  set( HAS_WTDBOSQLITE3 1 )
endif()

if( TARGET Wt::DboMySQL )
  set( HAS_WT_DBO_MYSQL TRUE )
  set( HAS_WTDBOMYSQL 1 )
endif()


if(HAS_WT_DBO_MYSQL AND BUILD_FOR_WEB_DEPLOYMENT AND USE_MYSQL_DB)
    set(DATABASE_PASSWORD_FILE "/path/to/passwords/databases.xml"
        CACHE STRING
        "Location of the XML passwords file for connecting to MySQL database"
    )
endif(HAS_WT_DBO_MYSQL AND BUILD_FOR_WEB_DEPLOYMENT AND USE_MYSQL_DB)

if(USE_MYSQL_DB AND NOT HAS_WT_DBO_MYSQL)
    MESSAGE(FATAL_ERROR   "You do not have the MySQL Wt Dbo backend installed, but you have asked to use it")
endif(USE_MYSQL_DB AND NOT HAS_WT_DBO_MYSQL)

if(USE_SQLITE3_DB AND NOT HAS_WT_DBO_SQLITE3 AND NOT WIN32 AND NOT InterSpec_FETCH_DEPENDENCIES )
    MESSAGE(FATAL_ERROR   "You do not have the SQLITE3 Wt Dbo backend installed, but you have asked to use it")
endif(USE_SQLITE3_DB AND NOT HAS_WT_DBO_SQLITE3 AND NOT WIN32 AND NOT InterSpec_FETCH_DEPENDENCIES )

configure_file(
    ${CMAKE_CURRENT_SOURCE_DIR}/InterSpec/InterSpec_config.h.in
    ${CMAKE_BINARY_DIR}/InterSpec_config.h
)

#if(ANDROID)
#    target_include_directories(InterSpecLib PUBLIC target)
#endif(ANDROID)

# Wt 3.7.1-specific Windows libs (opengl32, d2d1, windowscodecs, Dwrite) removed for Wt 4

# after the target_link_libraries() for InterSpecLib / InterSpecExe
if (CMAKE_CXX_STANDARD LESS 17)
    # GCC < 9 still needs libstdc++fs for <experimental/filesystem>
    if (CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
        target_link_libraries(InterSpecLib PUBLIC stdc++fs)
    endif()
endif()

#if( ${PERFORM_DEVELOPER_CHECKS} EQUAL ${SpecUtils_ENABLE_EQUALITY_CHECKS} )
#  MESSAGE(FATAL_ERROR "PERFORM_DEVELOPER_CHECKS (${PERFORM_DEVELOPER_CHECKS}) must be equal to SpecUtils_ENABLE_EQUALITY_CHECKS (${SpecUtils_ENABLE_EQUALITY_CHECKS})")
#endif()


# I cant seems to get more complex regexs to work, so we'll use many simple ones.
FILE(GLOB JS_BASE_FILES InterSpec_resources/*.js )
FILE(GLOB_RECURSE CSS_BASE_FILES LIST_DIRECTORIES TRUE InterSpec_resources/*.css )
list(FILTER CSS_BASE_FILES EXCLUDE REGEX ".*SpectrumChartD3.*css")
list(FILTER CSS_BASE_FILES EXCLUDE REGEX ".min.css")
FILE(GLOB STATIC_XML_FILES InterSpec_resources/static_text/*.xml )
FILE(GLOB STATIC_HTML_TMPLTS_FILES InterSpec_resources/static_text/*.html )
FILE(GLOB STATIC_ADD_XML_FILES InterSpec_resources/static_text/*/*.xml )
FILE(GLOB STATIC_ADD_CSS_FILES InterSpec_resources/static_text/*/*.css )

list( APPEND OTHER_InterSpec_SUPPORT_FILES
     ${JS_BASE_FILES}
     ${CSS_BASE_FILES}
     ${STATIC_XML_FILES}
     ${STATIC_ADD_XML_FILES}
     ${STATIC_ADD_CSS_FILES}
     ${STATIC_HTML_TMPLTS_FILES}
     ${CMAKE_CURRENT_SOURCE_DIR}/InterSpec_resources/static_text/help.json
     ${CMAKE_CURRENT_SOURCE_DIR}/README.md
  )

add_custom_target(interspec_resources SOURCES ${OTHER_InterSpec_SUPPORT_FILES})


# Make a target for the XML files that hold the (internationalized) text for the app
FILE(GLOB APP_TEXT_FILES InterSpec_resources/app_text/*.xml )
add_custom_target( interspec_app_text SOURCES ${APP_TEXT_FILES} )


#Copy files to the install directory
foreach(_file ${OTHER_FILES})
    configure_file(
        ${PROJECT_SOURCE_DIR}/${_file}
        ${PROJECT_BINARY_DIR}/${_file}
        COPYONLY
    )
endforeach()

if(IOS)
    MESSAGE("CMAKE_CURRENT_SOURCE_DIR is ${CMAKE_CURRENT_SOURCE_DIR}")

    MESSAGE("Looking for form.css in ${CMAKE_CURRENT_SOURCE_DIR}/wt-3.3.1/resources")
    if(NOT WT_RESOURCES_DIRECTORY)
        FIND_PATH(WT_RESOURCES_DIRECTORY form.css HINTS ${CMAKE_CURRENT_SOURCE_DIR}/wt-3.3.1/resources NO_DEFAULT_PATHS NO_SYSTEM_ENVIRONMENT_PATH NO_CMAKE_FIND_ROOT_PATH)
    endif(NOT WT_RESOURCES_DIRECTORY)
    MESSAGE("***** WT_RESOURCES_DIRECTORY is ${WT_RESOURCES_DIRECTORY}")

    MESSAGE("WT_RESOURCES_DIRECTORY IS ${WT_RESOURCES_DIRECTORY}")
endif(IOS)

if(NOT WT_RESOURCES_DIRECTORY)
    MESSAGE("Could not find the Wt resources path to copy into current directory")
else(NOT WT_RESOURCES_DIRECTORY)
    # Remember the pristine Wt resources dir exactly once.  On a re-configure
    # WT_RESOURCES_DIRECTORY may already point at the pruned build-tree copy, so
    # this guard guarantees we always copy/prune from the original (no self-copy,
    # no progressive deletion), and is robust to FetchContent (orig under _deps).
    if(NOT WT_RESOURCES_ORIG_DIR)
      set(WT_RESOURCES_ORIG_DIR "${WT_RESOURCES_DIRECTORY}" CACHE INTERNAL "Pristine (un-pruned) Wt resources dir")
    endif(NOT WT_RESOURCES_ORIG_DIR)

    if(PRUNE_WT_RESOURCES)
      # Copy + prune into the build tree, then repoint WT_RESOURCES_DIRECTORY at
      # the pruned copy.  It is a CACHE INTERNAL var and every packaging target
      # add_subdirectory()'s this (root) project before reading it, so all
      # consumers -- install(DIRECTORY ...), the macOS/wxWidgets GLOB+embed, the
      # web-server INSTALL below, the dev server, and Android's build-tree zip --
      # pick up the pruned set with no per-target edits.  Must run at configure
      # time so the macOS/wxWidgets file(GLOB_RECURSE) sees the pruned file list.
      MESSAGE("Using PRUNED Wt resources, copied from ${WT_RESOURCES_ORIG_DIR}")
      prune_wt_resources("${WT_RESOURCES_ORIG_DIR}" "${PROJECT_BINARY_DIR}/resources")
      set(WT_RESOURCES_DIRECTORY "${PROJECT_BINARY_DIR}/resources" CACHE INTERNAL "Wt resources dir (pruned)" FORCE)
    else(PRUNE_WT_RESOURCES)
      MESSAGE("Using FULL Wt resources from ${WT_RESOURCES_ORIG_DIR}")
      file(COPY ${WT_RESOURCES_ORIG_DIR} DESTINATION ${PROJECT_BINARY_DIR}/)
      set(WT_RESOURCES_DIRECTORY "${WT_RESOURCES_ORIG_DIR}" CACHE INTERNAL "Wt resources dir (full)" FORCE)
    endif(PRUNE_WT_RESOURCES)

    if(BUILD_FOR_WEB_DEPLOYMENT)
      # Web deployment serves from ${PROJECT_BINARY_DIR}/resources and additionally
      # needs Wt's resources/ nested beneath it; mirror whatever (pruned or full)
      # WT_RESOURCES_DIRECTORY now points at.
      file(COPY ${WT_RESOURCES_DIRECTORY} DESTINATION ${PROJECT_BINARY_DIR}/resources)
    endif(BUILD_FOR_WEB_DEPLOYMENT)
endif(NOT WT_RESOURCES_DIRECTORY)

if(NOT ANDROID)
    SET( SUPPORT_DIRECTORIES InterSpec_resources data example_spectra )
endif(NOT ANDROID)

foreach(_dir ${SUPPORT_DIRECTORIES})
    if(WIN32)
        #        file(COPY ${PROJECT_SOURCE_DIR}/${_dir} DESTINATION ${PROJECT_BINARY_DIR}/ )
    else(WIN32)
        execute_process(
            COMMAND
                ${CMAKE_COMMAND} -E create_symlink ${PROJECT_SOURCE_DIR}/${_dir}
                ${PROJECT_BINARY_DIR}/${_dir}
        )
    endif(WIN32)
endforeach()

# TODO: I think we can get rid of this next part, but need to modify in the code a little bit probably
if(INCLUDE_ANALYSIS_TEST_SUITE)
    if(WIN32)
        #        file(COPY ${PROJECT_SOURCE_DIR}/target/testing/analysis_tests DESTINATION ${PROJECT_BINARY_DIR}/analysis_tests )
    else(WIN32)
        execute_process(
            COMMAND
                ${CMAKE_COMMAND} -E create_symlink
                ${PROJECT_SOURCE_DIR}/target/testing/analysis_tests
                ${PROJECT_BINARY_DIR}/analysis_tests
        )
    endif(WIN32)
endif()

if( IS_SYMLINK "${PROJECT_BINARY_DIR}/data" )
  # data/ in the build directory is the source data/ (symlinked above), so this writes the decay
  #  data into the source tree, for running from the build directory; if the source is read-only
  #  (e.g., a packaging build) that is skipped - installs get it from their own install() rules.
  execute_process(
    COMMAND ${CMAKE_COMMAND} -E copy_if_different
            ${PROJECT_SOURCE_DIR}/external_libs/SandiaDecay/sandia.decay.min.xml
            ${PROJECT_BINARY_DIR}/data/sandia.decay.xml
    RESULT_VARIABLE _sandia_decay_copy_rc
    ERROR_QUIET
  )
  if( NOT _sandia_decay_copy_rc EQUAL 0 )
    message( STATUS "Could not write ${PROJECT_SOURCE_DIR}/data/sandia.decay.xml (read-only source?);"
                    " running from the build directory will not find the decay data." )
  endif()
else()
  configure_file(
      ${PROJECT_SOURCE_DIR}//external_libs/SandiaDecay/sandia.decay.min.xml
      ${PROJECT_BINARY_DIR}/data/sandia.decay.xml
      COPYONLY
  )

  configure_file(
      ${PROJECT_SOURCE_DIR}/data/xray_widths.xml
      ${PROJECT_BINARY_DIR}/data/xray_widths.xml
      COPYONLY
  )
endif()

# Only create an install target if this is a top-level project (e.g., not Electron, or iOS, etc);
#  target/mcp_http installs its own executable, but these same resources.
if( NOT hasParent OR BUILD_AS_MCP_HTTP_SERVER )
  if( NOT hasParent )
    INSTALL(TARGETS InterSpecExe DESTINATION bin)
  endif()
  
  if( INTERSPEC_LIB_TYPE STREQUAL "SHARED" )
    INSTALL(TARGETS InterSpecLib DESTINATION lib)
  endif()
  
  INSTALL(DIRECTORY data example_spectra InterSpec_resources DESTINATION share/interspec)
  INSTALL(DIRECTORY ${WT_RESOURCES_DIRECTORY}/ DESTINATION share/interspec/resources)
endif( NOT hasParent OR BUILD_AS_MCP_HTTP_SERVER )
