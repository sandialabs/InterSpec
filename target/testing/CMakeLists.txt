cmake_minimum_required(VERSION 3.20 FATAL_ERROR)

if(POLICY CMP0167)
  cmake_policy(SET CMP0167 NEW)
endif()

project( InterSpecTests )

set( CMAKE_CXX_STANDARD 20 )
set( CMAKE_CXX_STANDARD_REQUIRED ON )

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

  # <windows.h> defines function-like min(a,b)/max(a,b) macros unless NOMINMAX is defined first,
  #  which turns any later `std::max( a, b )`, `std::numeric_limits<T>::max()` or even `obj.max()`
  #  into MSVC error C2589.  This seems to affect the unit tests mostly, so we will take the 
  #  heavy-handed approach of adding it to the compiler command line.
  add_compile_definitions( NOMINMAX )
endif()

enable_testing()


#if (WIN32)
#  add_definitions( -DBOOST_ALL_NO_LIB )
#  add_definitions( -DBOOST_ALL_DYN_LINK )
#endif()
#if(BUILD_AS_UNIT_TEST_SUITE)
#    target_link_libraries(
#        InterSpecLib
#        PUBLIC
#        ${Boost_UNIT_TEST_FRAMEWORK_LIBRARY}
#    )
#endif(BUILD_AS_UNIT_TEST_SUITE)


set( BUILD_AS_UNIT_TEST_SUITE ON CACHE BOOL "" )
set( INCLUDE_ANALYSIS_TEST_SUITE ON CACHE BOOL "" )
set( BUILD_AS_OFFLINE_ANALYSIS_TEST_SUITE ON CACHE BOOL "")


set(BUILD_AS_LOCAL_SERVER OFF CACHE BOOL "")
set(USE_DB_TO_STORE_SPECTRA ON CACHE BOOL "")
set(PERFORM_DEVELOPER_CHECKS ON CACHE BOOL "")
set(SpecUtils_ENABLE_EQUALITY_CHECKS ON CACHE BOOL "")
set(USE_SPECRUM_FILE_QUERY_WIDGET ON CACHE BOOL "")
set(USE_BATCH_CLI_TOOLS OFF CACHE INTERNAL "")
set(USE_BATCH_GUI_TOOLS ON CACHE INTERNAL "")

set(TEST_SUITE_BASE_DIR "${CMAKE_CURRENT_SOURCE_DIR}/test_data"
    CACHE STRING
    "Path to directory that contains the \"analysis_tests\" directory for saving N42 test states."
)

add_subdirectory( ${CMAKE_CURRENT_SOURCE_DIR}/../.. ${CMAKE_CURRENT_BINARY_DIR}/LibInterSpec )

# Set the common arguments that are interpreted by boost unit_test
#  Note: not using quotes in next line; if we do, then all arguments will be passed as a quoted
#        single argument, which isnt what we want.
set( BOOST_TEST_CL_ARGS --log_level=test_suite --catch_system_error=yes --report_level=detailed )

# The arguments passed to our code, so the code can know where static nuclear data is, as well spectra and such
set( DATA_DIR_ARGS --datadir=${CMAKE_CURRENT_SOURCE_DIR}/../../data --testfiledir=${CMAKE_CURRENT_SOURCE_DIR}/test_data )


# Drift gate for the Wt resource prune (target/tools/wt_resource_audit/wt_resource_audit.py): fails
# if the committed manifest no longer matches the Wt resources + InterSpec source
# (e.g. after a Wt upgrade adds/renames a resource or a widget's usage changes).
# Pure-Python, so it runs without building InterSpecLib (ctest -R WtResourcePruneManifest).
find_package( Python3 COMPONENTS Interpreter QUIET )
if( Python3_Interpreter_FOUND AND WT_RESOURCES_ORIG_DIR )
  add_test( NAME WtResourcePruneManifest
    COMMAND ${Python3_EXECUTABLE}
            "${CMAKE_CURRENT_SOURCE_DIR}/../tools/wt_resource_audit/wt_resource_audit.py" --check
            --wt-resources "${WT_RESOURCES_ORIG_DIR}"
            --interspec-root "${CMAKE_CURRENT_SOURCE_DIR}/../.."
            --manifest "${CMAKE_CURRENT_SOURCE_DIR}/../tools/wt_resource_audit/wt_resources_manifest.json"
    WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
  )
endif()

# Tests of the browser and Electron JavaScript; also needs nothing built.
find_program( NODE_EXECUTABLE node )
if( NODE_EXECUTABLE )
  add_test( NAME JavaScript COMMAND ${NODE_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/test_JavaScript.js" )
endif()

add_executable( test_PhysicalUnits test_PhysicalUnits.cpp )
target_link_libraries( test_PhysicalUnits PRIVATE InterSpecLib )
add_test( NAME PhysicalUnits
  COMMAND $<TARGET_FILE:test_PhysicalUnits> ${BOOST_TEST_CL_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

add_executable( test_PhysicalUnitsLocalized test_PhysicalUnitsLocalized.cpp )
target_link_libraries( test_PhysicalUnitsLocalized PRIVATE InterSpecLib )
add_test( NAME test_PhysicalUnitsLocalized
  COMMAND $<TARGET_FILE:test_PhysicalUnitsLocalized> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)


add_executable( test_UnitsConverterTool test_UnitsConverterTool.cpp )
target_link_libraries( test_UnitsConverterTool PRIVATE InterSpecLib )
add_test( NAME TUnitsConverterTool
  COMMAND $<TARGET_FILE:test_UnitsConverterTool> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

add_executable( test_MathFormula test_MathFormula.cpp )
target_link_libraries( test_MathFormula PRIVATE InterSpecLib )
add_test( NAME TMathFormula
  COMMAND $<TARGET_FILE:test_MathFormula> ${BOOST_TEST_CL_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)


if( USE_TERMINAL_WIDGET )
  add_executable( test_Terminal test_Terminal.cpp )
  target_link_libraries( test_Terminal PRIVATE InterSpecLib )
  add_test( NAME TTerminal
    COMMAND $<TARGET_FILE:test_Terminal> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
    WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
  )
endif( USE_TERMINAL_WIDGET )


add_executable( test_findCharacteristics test_findCharacteristics.cpp )
target_link_libraries( test_findCharacteristics PRIVATE InterSpecLib )
add_test( NAME FindCharacteristicNuclides
  COMMAND $<TARGET_FILE:test_findCharacteristics> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)


add_executable( test_nuclideSearch test_nuclideSearch.cpp )
target_link_libraries( test_nuclideSearch PRIVATE InterSpecLib ${Wt_TEST_LIBRARY} )
add_test( NAME NuclideSearch
  COMMAND $<TARGET_FILE:test_nuclideSearch> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)


add_executable( test_RefLines test_RefLines.cpp )
target_link_libraries( test_RefLines PRIVATE InterSpecLib ${Wt_TEST_LIBRARY} )
add_test( NAME TesRefLines
  COMMAND $<TARGET_FILE:test_RefLines> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)


add_executable( test_ReactionGamma test_ReactionGamma.cpp )
target_link_libraries( test_ReactionGamma PRIVATE InterSpecLib )
add_test( NAME TReactionGamma
  COMMAND $<TARGET_FILE:test_ReactionGamma> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)


add_executable( test_CascadeRefLineSumming test_CascadeRefLineSumming.cpp )
target_link_libraries( test_CascadeRefLineSumming PRIVATE InterSpecLib )
add_test( NAME TCascadeRefLineSumming
  COMMAND $<TARGET_FILE:test_CascadeRefLineSumming> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)


add_executable( test_DoseCalc test_DoseCalc.cpp )
target_link_libraries( test_DoseCalc PRIVATE InterSpecLib )
add_test( NAME TDoseCalc
  COMMAND $<TARGET_FILE:test_DoseCalc> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)


add_executable( test_GpsSpeed test_GpsSpeed.cpp )
target_link_libraries( test_GpsSpeed PRIVATE InterSpecLib )
add_test( NAME TGpsSpeed
  COMMAND $<TARGET_FILE:test_GpsSpeed> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)


# Compiles src/LeafletRadMap.cpp itself if USE_LEAFLET_MAP is off
add_executable( test_LeafletRadMap test_LeafletRadMap.cpp )
target_link_libraries( test_LeafletRadMap PRIVATE InterSpecLib ${Wt_TEST_LIBRARY} )
add_test( NAME TLeafletRadMap
  COMMAND $<TARGET_FILE:test_LeafletRadMap> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)


add_executable( test_SpecMeasDisplayLabel test_SpecMeasDisplayLabel.cpp )
target_link_libraries( test_SpecMeasDisplayLabel PRIVATE InterSpecLib )
add_test( NAME TSpecMeasDisplayLabel
  COMMAND $<TARGET_FILE:test_SpecMeasDisplayLabel> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)


add_executable( test_SpectrumChartPeaks test_SpectrumChartPeaks.cpp )
target_link_libraries( test_SpectrumChartPeaks PRIVATE InterSpecLib )
add_test( NAME TSpectrumChartPeaks
  COMMAND $<TARGET_FILE:test_SpectrumChartPeaks> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)


add_executable( test_ChartImageRender test_ChartImageRender.cpp )
target_link_libraries( test_ChartImageRender PRIVATE InterSpecLib )
add_test( NAME TChartImageRender
  COMMAND $<TARGET_FILE:test_ChartImageRender> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

add_executable( test_DrfSelect test_DrfSelect.cpp )
target_link_libraries( test_DrfSelect PRIVATE InterSpecLib ${Wt_TEST_LIBRARY} )
add_test( NAME TDrfSelect
  COMMAND $<TARGET_FILE:test_DrfSelect> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)


# The painter-based DRF images: the efficiency chart with its residual strip, and the detector
#  geometry cross-section.  Needs Wt::Test for the in-session case (translated text).
add_executable( test_DrfImages test_DrfImages.cpp )
target_link_libraries( test_DrfImages PRIVATE InterSpecLib ${Wt_TEST_LIBRARY} )
add_test( NAME TDrfImages
  COMMAND $<TARGET_FILE:test_DrfImages> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)


# The library of the unit tests does not have the batch command line, so compile it into the test.
add_executable( test_BatchCommandLine test_BatchCommandLine.cpp ${CMAKE_CURRENT_SOURCE_DIR}/../../src/BatchCommandLine.cpp )
target_link_libraries( test_BatchCommandLine PRIVATE InterSpecLib )
add_test( NAME TBatchCommandLine
  COMMAND $<TARGET_FILE:test_BatchCommandLine> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)


if( USE_BATCH_GUI_TOOLS )
  add_executable( test_BatchGuiAnaWidget test_BatchGuiAnaWidget.cpp )
  target_link_libraries( test_BatchGuiAnaWidget PRIVATE InterSpecLib ${Wt_TEST_LIBRARY} )
  add_test( NAME TBatchGuiAnaWidget
    COMMAND $<TARGET_FILE:test_BatchGuiAnaWidget> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
    WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
  )
endif( USE_BATCH_GUI_TOOLS )


if( USE_SPECRUM_FILE_QUERY_WIDGET )
  add_executable( test_SpecFileQuery test_SpecFileQuery.cpp )
  target_link_libraries( test_SpecFileQuery PRIVATE InterSpecLib ${Wt_TEST_LIBRARY} )
  add_test( NAME TSpecFileQuery
    COMMAND $<TARGET_FILE:test_SpecFileQuery> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
    WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
  )
endif( USE_SPECRUM_FILE_QUERY_WIDGET )


add_executable( test_DecayBatchCalc test_DecayBatchCalc.cpp )
target_link_libraries( test_DecayBatchCalc PRIVATE InterSpecLib ${Wt_TEST_LIBRARY} )
add_test( NAME TDecayBatchCalc
  COMMAND $<TARGET_FILE:test_DecayBatchCalc> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)


add_executable( test_NuclideAgeSensitivity test_NuclideAgeSensitivity.cpp )
target_link_libraries( test_NuclideAgeSensitivity PRIVATE InterSpecLib )
add_test( NAME TNuclideAgeSensitivity
  COMMAND $<TARGET_FILE:test_NuclideAgeSensitivity> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)


add_executable( test_DecayActivityCalc test_DecayActivityCalc.cpp )
target_link_libraries( test_DecayActivityCalc PRIVATE InterSpecLib )
add_test( NAME TDecayActivityCalc
  COMMAND $<TARGET_FILE:test_DecayActivityCalc> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)


add_executable( test_RelEffManual test_RelEffManual.cpp )
target_link_libraries( test_RelEffManual PRIVATE InterSpecLib )
add_test( NAME TestRelEffManual
  COMMAND $<TARGET_FILE:test_RelEffManual> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

add_executable( test_RelEffAuto test_RelEffAuto.cpp )
target_link_libraries( test_RelEffAuto PRIVATE InterSpecLib )
add_test( NAME TestRelEffAuto
  COMMAND $<TARGET_FILE:test_RelEffAuto> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

add_executable( test_RelActAutoTruthManifest test_RelActAutoTruthManifest.cpp )
target_link_libraries( test_RelActAutoTruthManifest PRIVATE InterSpecLib )
add_test( NAME TRelActAutoTruthManifest
  COMMAND $<TARGET_FILE:test_RelActAutoTruthManifest> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

add_executable( test_PeakInfoDisplay test_PeakInfoDisplay.cpp )
target_link_libraries( test_PeakInfoDisplay PRIVATE InterSpecLib )
add_test( NAME TPeakInfoDisplay
  COMMAND $<TARGET_FILE:test_PeakInfoDisplay> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

add_executable( test_RelActAutoGui test_RelActAutoGui.cpp )
target_link_libraries( test_RelActAutoGui PRIVATE InterSpecLib )
add_test( NAME TRelActAutoGui
  COMMAND $<TARGET_FILE:test_RelActAutoGui> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

add_executable( test_Lifetime test_Lifetime.cpp )
target_link_libraries( test_Lifetime PRIVATE InterSpecLib ${Wt_TEST_LIBRARY} )
add_test( NAME TLifetime
  COMMAND $<TARGET_FILE:test_Lifetime> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

add_executable( test_RelActAutoReport test_RelActAutoReport.cpp )
target_link_libraries( test_RelActAutoReport PRIVATE InterSpecLib )
add_test( NAME TRelActAutoReport
  COMMAND $<TARGET_FILE:test_RelActAutoReport> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

add_executable( test_RelActCalcAuto_GradientCheck test_RelActCalcAuto_GradientCheck.cpp )
target_link_libraries( test_RelActCalcAuto_GradientCheck PRIVATE InterSpecLib )
add_test( NAME TRelActCalcAuto_GradientCheck
  COMMAND $<TARGET_FILE:test_RelActCalcAuto_GradientCheck> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

add_executable( test_RelActCalcAuto_LineWindow test_RelActCalcAuto_LineWindow.cpp )
target_link_libraries( test_RelActCalcAuto_LineWindow PRIVATE InterSpecLib )
add_test( NAME TRelActCalcAuto_LineWindow
  COMMAND $<TARGET_FILE:test_RelActCalcAuto_LineWindow> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

add_executable( test_RelActCalcAuto_ProfileApi test_RelActCalcAuto_ProfileApi.cpp )
target_link_libraries( test_RelActCalcAuto_ProfileApi PRIVATE InterSpecLib )
add_test( NAME TRelActCalcAuto_ProfileApi
  COMMAND $<TARGET_FILE:test_RelActCalcAuto_ProfileApi> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

add_executable( test_RelActCalcAuto_ProfileFit test_RelActCalcAuto_ProfileFit.cpp )
target_link_libraries( test_RelActCalcAuto_ProfileFit PRIVATE InterSpecLib )
add_test( NAME TRelActCalcAuto_ProfileFit
  COMMAND $<TARGET_FILE:test_RelActCalcAuto_ProfileFit> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

add_executable( test_RelActCalcAuto_ProfileScan test_RelActCalcAuto_ProfileScan.cpp )
target_link_libraries( test_RelActCalcAuto_ProfileScan PRIVATE InterSpecLib )
add_test( NAME TRelActCalcAuto_ProfileScan
  COMMAND $<TARGET_FILE:test_RelActCalcAuto_ProfileScan> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

# Developer tool, deliberately not a ctest: it sweeps the local IDB/JRC corpora (about 1 GB of
# licensed scratch data that cannot live in the repository) for non-graceful RelActCalcAuto behavior
# - NaN/Inf, out-of-range mass fractions, unusable statuses with no explanation, throws, hangs - and
# dumps per-profile-sample delta-chi2 so scan convergence can be studied over a population.
add_executable( rel_act_corpus_sweep rel_act_corpus_sweep.cpp )
target_link_libraries( rel_act_corpus_sweep PRIVATE InterSpecLib )

# The fit-peaks-for-nuclides corpus evaluation (fit_peaks_corpus_eval) and its scorer's unit test
# (TFitPeaksCorpusScore) live with the rest of the peak-fit improvement tools.
add_subdirectory( "${CMAKE_CURRENT_SOURCE_DIR}/../peak_fit_improve_ai"
                  "${CMAKE_CURRENT_BINARY_DIR}/peak_fit_improve_ai" )

# The JRC known-truth plutonium grid always builds, so its sources are compile-checked with every
# other test, but it is not registered as a ctest by default: each of the three cases runs a free-age
# solve plus bounded profile-likelihood scans over every Pu isotope, which makes the whole target a
# multi-hour run.  Enable the option to register it, and run it with `-L long`.
# Follows the INTERSPEC_ENABLE_DECON_COVERAGE_TEST precedent further down this file.
add_executable( test_RelActCalcAuto_Pu610775 test_RelActCalcAuto_Pu610775.cpp )
target_link_libraries( test_RelActCalcAuto_Pu610775 PRIVATE InterSpecLib )
option( INTERSPEC_ENABLE_JRC_PU_GRID_TEST
        "Register the licensed-fixture JRC plutonium profile grid as a ctest (runs for hours)" OFF )
if( INTERSPEC_ENABLE_JRC_PU_GRID_TEST )
  add_test( NAME TRelActCalcAuto_Pu610775
    COMMAND $<TARGET_FILE:test_RelActCalcAuto_Pu610775> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
    WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
  )
  set_tests_properties( TRelActCalcAuto_Pu610775 PROPERTIES
    TIMEOUT 7200
    LABELS "long" )
endif()

# The detector-characterization .PAR + DETECTOR.txt reader validation test always
# builds (so the reader stays compile-checked with every build), but is not a
# ctest by default: it validates against a corpus of .PAR/DETECTOR.txt/.ecc/.gis
# files that cannot live in the repository (vendor IP).  Enable the option and set
# INTERSPEC_G2K_PAR_DIR to the corpus root to register + run it; the test itself
# graceful-skips when --pardir is empty.  Mirrors INTERSPEC_ENABLE_JRC_PU_GRID_TEST.
add_executable( test_DetectorEffG2kPar test_DetectorEffG2kPar.cpp )
target_link_libraries( test_DetectorEffG2kPar PRIVATE InterSpecLib )
option( INTERSPEC_ENABLE_G2K_PAR_TEST
        "Register the uncommitted detector-characterization .PAR corpus validation as a ctest" OFF )
set( INTERSPEC_G2K_PAR_DIR "" CACHE STRING
     "Root directory of the (uncommitted) .PAR/DETECTOR.txt/.ecc corpus, one subdir per detector" )
if( INTERSPEC_ENABLE_G2K_PAR_TEST )
  add_test( NAME TDetectorEffG2kPar
    COMMAND $<TARGET_FILE:test_DetectorEffG2kPar> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS} --pardir=${INTERSPEC_G2K_PAR_DIR}
    WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
  )
  # Measured ~1600s for 64 detectors with the .ecc/.gis cases, and the optional
  #  python grid-parity case shells out per query, so allow the long budget the
  #  other corpus-sweeping tests use.
  set_tests_properties( TDetectorEffG2kPar PROPERTIES TIMEOUT 7200 )
endif()

add_executable( test_BatchSampleSelect test_BatchSampleSelect.cpp )
target_link_libraries( test_BatchSampleSelect PRIVATE InterSpecLib )
add_test( NAME TBatchSampleSelect
  COMMAND $<TARGET_FILE:test_BatchSampleSelect> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

add_executable( test_BatchPeakMda test_BatchPeakMda.cpp )
target_link_libraries( test_BatchPeakMda PRIVATE InterSpecLib )
add_test( NAME TBatchPeakMda
  COMMAND $<TARGET_FILE:test_BatchPeakMda> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

add_executable( test_BatchRelActAuto test_BatchRelActAuto.cpp )
target_link_libraries( test_BatchRelActAuto PRIVATE InterSpecLib )
add_test( NAME TBatchRelActAuto
  COMMAND $<TARGET_FILE:test_BatchRelActAuto> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

add_executable( test_PeakDists test_PeakDists.cpp )
target_link_libraries( test_PeakDists PRIVATE InterSpecLib )
add_test( NAME TPeakDists
  COMMAND $<TARGET_FILE:test_PeakDists> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

add_executable( test_PeakRoiPolicy test_PeakRoiPolicy.cpp )
target_link_libraries( test_PeakRoiPolicy PRIVATE InterSpecLib )
add_test( NAME TPeakRoiPolicy
  COMMAND $<TARGET_FILE:test_PeakRoiPolicy> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

add_executable( test_CrystalBall_CZT_fit test_CrystalBall_CZT_fit.cpp )
target_link_libraries( test_CrystalBall_CZT_fit PRIVATE InterSpecLib )
add_test( NAME TCrystalBall_CZT_fit
  COMMAND $<TARGET_FILE:test_CrystalBall_CZT_fit> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

add_executable( test_PeakFitLM_MultiPeak test_PeakFitLM_MultiPeak.cpp )
target_link_libraries( test_PeakFitLM_MultiPeak PRIVATE InterSpecLib )
add_test( NAME TPeakFitLM_MultiPeak
  COMMAND $<TARGET_FILE:test_PeakFitLM_MultiPeak> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

add_executable( test_PeakFitLM_Likelihood test_PeakFitLM_Likelihood.cpp )
target_link_libraries( test_PeakFitLM_Likelihood PRIVATE InterSpecLib )
add_test( NAME TPeakFitLM_Likelihood
  COMMAND $<TARGET_FILE:test_PeakFitLM_Likelihood> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

add_executable( test_PeakFitLM_LinearSolve test_PeakFitLM_LinearSolve.cpp )
target_link_libraries( test_PeakFitLM_LinearSolve PRIVATE InterSpecLib )
add_test( NAME TPeakFitLM_LinearSolve
  COMMAND $<TARGET_FILE:test_PeakFitLM_LinearSolve> ${BOOST_TEST_CL_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

add_executable( test_PeakContinuumCdfStep test_PeakContinuumCdfStep.cpp )
target_link_libraries( test_PeakContinuumCdfStep PRIVATE InterSpecLib )
add_test( NAME TPeakContinuumCdfStep
  COMMAND $<TARGET_FILE:test_PeakContinuumCdfStep> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

add_executable( test_GadrasPeakDists test_GadrasPeakDists.cpp )
target_link_libraries( test_GadrasPeakDists PRIVATE InterSpecLib )
add_test( NAME TGadrasPeakDists
  COMMAND $<TARGET_FILE:test_GadrasPeakDists> ${BOOST_TEST_CL_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

add_executable( test_RelActCalcAuto_EnergyCal_imp test_RelActCalcAuto_EnergyCal_imp.cpp )
target_link_libraries( test_RelActCalcAuto_EnergyCal_imp PRIVATE InterSpecLib )
add_test( NAME TRelActCalcAuto_EnergyCal_imp
  COMMAND $<TARGET_FILE:test_RelActCalcAuto_EnergyCal_imp> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

add_executable( test_RelActCalcAuto_AgeDerivative test_RelActCalcAuto_AgeDerivative.cpp )
target_link_libraries( test_RelActCalcAuto_AgeDerivative PRIVATE InterSpecLib )
add_test( NAME TRelActCalcAuto_AgeDerivative
  COMMAND $<TARGET_FILE:test_RelActCalcAuto_AgeDerivative> ${BOOST_TEST_CL_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

add_executable( test_RelActCalcAuto_ConvergenceAudit test_RelActCalcAuto_ConvergenceAudit.cpp )
target_link_libraries( test_RelActCalcAuto_ConvergenceAudit PRIVATE InterSpecLib )
add_test( NAME TRelActCalcAuto_ConvergenceAudit
  COMMAND $<TARGET_FILE:test_RelActCalcAuto_ConvergenceAudit> ${BOOST_TEST_CL_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

add_executable( test_RelActCalcAuto_Search test_RelActCalcAuto_Search.cpp )
target_link_libraries( test_RelActCalcAuto_Search PRIVATE InterSpecLib )
add_test( NAME TRelActCalcAuto_Search
  COMMAND $<TARGET_FILE:test_RelActCalcAuto_Search> ${BOOST_TEST_CL_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

add_executable( test_RelActCalcAuto_Roi test_RelActCalcAuto_Roi.cpp )
target_link_libraries( test_RelActCalcAuto_Roi PRIVATE InterSpecLib )
add_test( NAME TRelActCalcAuto_Roi
  COMMAND $<TARGET_FILE:test_RelActCalcAuto_Roi> ${BOOST_TEST_CL_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

add_executable( test_RelActCalcAuto_LineAnchoredFit test_RelActCalcAuto_LineAnchoredFit.cpp )
target_link_libraries( test_RelActCalcAuto_LineAnchoredFit PRIVATE InterSpecLib )
add_test( NAME TRelActCalcAuto_LineAnchoredFit
  COMMAND $<TARGET_FILE:test_RelActCalcAuto_LineAnchoredFit> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

add_executable( test_RelActCalcAuto_Provisional test_RelActCalcAuto_Provisional.cpp )
target_link_libraries( test_RelActCalcAuto_Provisional PRIVATE InterSpecLib )
add_test( NAME TRelActCalcAuto_Provisional
  COMMAND $<TARGET_FILE:test_RelActCalcAuto_Provisional> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

add_executable( test_RelActCalcAuto_Conditioning test_RelActCalcAuto_Conditioning.cpp )
target_link_libraries( test_RelActCalcAuto_Conditioning PRIVATE InterSpecLib )
add_test( NAME TRelActCalcAuto_Conditioning
  COMMAND $<TARGET_FILE:test_RelActCalcAuto_Conditioning> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

add_executable( test_RelActCalcAuto_ActiveSet test_RelActCalcAuto_ActiveSet.cpp )
target_link_libraries( test_RelActCalcAuto_ActiveSet PRIVATE InterSpecLib )
add_test( NAME TRelActCalcAuto_ActiveSet
  COMMAND $<TARGET_FILE:test_RelActCalcAuto_ActiveSet> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

add_executable( test_RelActCalcAuto_CovarianceQuality test_RelActCalcAuto_CovarianceQuality.cpp )
target_link_libraries( test_RelActCalcAuto_CovarianceQuality PRIVATE InterSpecLib )
add_test( NAME TRelActCalcAuto_CovarianceQuality
  COMMAND $<TARGET_FILE:test_RelActCalcAuto_CovarianceQuality> ${BOOST_TEST_CL_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

add_executable( test_RelActCalcAuto_MassFracConstraint test_RelActCalcAuto_MassFracConstraint.cpp )
target_link_libraries( test_RelActCalcAuto_MassFracConstraint PRIVATE InterSpecLib )
add_test( NAME TRelActCalcAuto_MassFracConstraint
  COMMAND $<TARGET_FILE:test_RelActCalcAuto_MassFracConstraint> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

add_executable( test_JointPeakPlanner test_JointPeakPlanner.cpp )
target_link_libraries( test_JointPeakPlanner PRIVATE InterSpecLib )
add_test( NAME TJointPeakPlanner
  COMMAND $<TARGET_FILE:test_JointPeakPlanner> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

add_executable( test_SceneFit test_SceneFit.cpp )
target_link_libraries( test_SceneFit PRIVATE InterSpecLib )
add_test( NAME TSceneFit
  COMMAND $<TARGET_FILE:test_SceneFit> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

add_executable( test_RelActCalcAuto_FwhmForm test_RelActCalcAuto_FwhmForm.cpp )
target_link_libraries( test_RelActCalcAuto_FwhmForm PRIVATE InterSpecLib )
add_test( NAME TRelActCalcAuto_FwhmForm
  COMMAND $<TARGET_FILE:test_RelActCalcAuto_FwhmForm> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

add_executable( test_RelActCalcAuto_Skew test_RelActCalcAuto_Skew.cpp )
target_link_libraries( test_RelActCalcAuto_Skew PRIVATE InterSpecLib )
add_test( NAME TRelActCalcAuto_Skew
  COMMAND $<TARGET_FILE:test_RelActCalcAuto_Skew> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

add_executable( test_RelActCalcAuto_FloatingPeakFwhm test_RelActCalcAuto_FloatingPeakFwhm.cpp )
target_link_libraries( test_RelActCalcAuto_FloatingPeakFwhm PRIVATE InterSpecLib )
add_test( NAME TRelActCalcAuto_FloatingPeakFwhm
  COMMAND $<TARGET_FILE:test_RelActCalcAuto_FloatingPeakFwhm> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

add_executable( test_RelActCalcAuto_MicroCalFwhm test_RelActCalcAuto_MicroCalFwhm.cpp )
target_link_libraries( test_RelActCalcAuto_MicroCalFwhm PRIVATE InterSpecLib )
add_test( NAME TRelActCalcAuto_MicroCalFwhm
  COMMAND $<TARGET_FILE:test_RelActCalcAuto_MicroCalFwhm> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

add_executable( test_RelActCalc_FluorescenceDepth test_RelActCalc_FluorescenceDepth.cpp )
target_link_libraries( test_RelActCalc_FluorescenceDepth PRIVATE InterSpecLib )
add_test( NAME TRelActCalc_FluorescenceDepth
  COMMAND $<TARGET_FILE:test_RelActCalc_FluorescenceDepth> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

add_executable( test_RelActCalcAuto_PreFit test_RelActCalcAuto_PreFit.cpp )
target_link_libraries( test_RelActCalcAuto_PreFit PRIVATE InterSpecLib )
add_test( NAME TRelActCalcAuto_PreFit
  COMMAND $<TARGET_FILE:test_RelActCalcAuto_PreFit> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

add_executable( test_RelActCalcCascade test_RelActCalcCascade.cpp )
target_link_libraries( test_RelActCalcCascade PRIVATE InterSpecLib )
add_test( NAME TRelActCalcCascade
  COMMAND $<TARGET_FILE:test_RelActCalcCascade> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

add_executable( test_RelActCalcManual_XrayFluorescence test_RelActCalcManual_XrayFluorescence.cpp )
target_link_libraries( test_RelActCalcManual_XrayFluorescence PRIVATE InterSpecLib )
add_test( NAME TRelActCalcManual_XrayFluorescence
  COMMAND $<TARGET_FILE:test_RelActCalcManual_XrayFluorescence> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

add_executable( test_RelActCalcAuto_XrayObsEff test_RelActCalcAuto_XrayObsEff.cpp )
target_link_libraries( test_RelActCalcAuto_XrayObsEff PRIVATE InterSpecLib )
add_test( NAME TRelActCalcAuto_XrayObsEff
  COMMAND $<TARGET_FILE:test_RelActCalcAuto_XrayObsEff> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

add_executable( test_RelActCalcAuto_ObsEffFilter test_RelActCalcAuto_ObsEffFilter.cpp )
target_link_libraries( test_RelActCalcAuto_ObsEffFilter PRIVATE InterSpecLib )
add_test( NAME TRelActCalcAuto_ObsEffFilter
  COMMAND $<TARGET_FILE:test_RelActCalcAuto_ObsEffFilter> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

add_executable( test_RelActCalcAuto_MultiCurve test_RelActCalcAuto_MultiCurve.cpp )
target_link_libraries( test_RelActCalcAuto_MultiCurve PRIVATE InterSpecLib )
add_test( NAME TRelActCalcAuto_MultiCurve
  COMMAND $<TARGET_FILE:test_RelActCalcAuto_MultiCurve> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

add_executable( test_XRayWidthServer test_XRayWidthServer.cpp )
target_link_libraries( test_XRayWidthServer PRIVATE InterSpecLib )
add_test( NAME TXRayWidthServer
  COMMAND $<TARGET_FILE:test_XRayWidthServer> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)


add_executable( test_AppUtils test_AppUtils.cpp )
target_link_libraries( test_AppUtils PRIVATE InterSpecLib )
add_test( NAME TAppUtils
  COMMAND $<TARGET_FILE:test_AppUtils> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

add_executable( test_ShieldingSourceFitCalc test_ShieldingSourceFitCalc.cpp )
target_link_libraries( test_ShieldingSourceFitCalc PRIVATE InterSpecLib )
add_test( NAME TShieldingSourceFitCalc
  COMMAND $<TARGET_FILE:test_ShieldingSourceFitCalc> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

add_executable( test_ShieldSourceBackDecay test_ShieldSourceBackDecay.cpp )
target_link_libraries( test_ShieldSourceBackDecay PRIVATE InterSpecLib )
add_test( NAME TShieldSourceBackDecay
  COMMAND $<TARGET_FILE:test_ShieldSourceBackDecay> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

add_executable( test_SelfAttenMassFraction test_SelfAttenMassFraction.cpp )
target_link_libraries( test_SelfAttenMassFraction PRIVATE InterSpecLib )
add_test( NAME TSelfAttenMassFraction
  COMMAND $<TARGET_FILE:test_SelfAttenMassFraction> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

add_executable( test_ShieldingSourceDisplay test_ShieldingSourceDisplay.cpp )
target_link_libraries( test_ShieldingSourceDisplay PRIVATE InterSpecLib )
add_test( NAME TShieldingSourceDisplay
  COMMAND $<TARGET_FILE:test_ShieldingSourceDisplay> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

add_executable( test_MaterialDB test_MaterialDB.cpp )
target_link_libraries( test_MaterialDB PRIVATE InterSpecLib )
add_test( NAME TMaterialDB
  COMMAND $<TARGET_FILE:test_MaterialDB> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

add_executable( test_VolumetricIntegration test_VolumetricIntegration.cpp VolumetricIntegrationFixtures.h )
target_link_libraries( test_VolumetricIntegration PRIVATE InterSpecLib )
add_test( NAME TVolumetricIntegration
  COMMAND $<TARGET_FILE:test_VolumetricIntegration> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

add_executable( test_ShieldingDimLimit test_ShieldingDimLimit.cpp VolumetricIntegrationFixtures.h )
target_link_libraries( test_ShieldingDimLimit PRIVATE InterSpecLib )
add_test( NAME TShieldingDimLimit
  COMMAND $<TARGET_FILE:test_ShieldingDimLimit> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

# Act/Shield-fit truth tests vs CeeLo FullRealization cascade MC (Detective-X
# model grounded to the LANL curve).  Fixtures live in test_data/cascade_truth/
# (committed); the test never runs MC unless invoked with `--regenerate`.
add_executable( test_CascadeSummingFit test_CascadeSummingFit.cpp )
target_link_libraries( test_CascadeSummingFit PRIVATE InterSpecLib )
add_test( NAME TCascadeSummingFit
  COMMAND $<TARGET_FILE:test_CascadeSummingFit> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)
# The whole 46-scene matrix runs in well under a minute; the generous ceiling is there so that a
#  regression in the cascade memos (which are what make it fast - see applyCascadeToClusterMap)
#  reports as a slow test rather than as a bare ctest timeout, which is how it read before them.
set_tests_properties( TCascadeSummingFit PROPERTIES TIMEOUT 1800 )

# The held single-scatter correction of the cascade partner totals (CascadeScatterModel) vs CeeLo
# full-physics MC partner totals; fixtures in test_data/cascade_scatter/ (committed, no MC is run).
add_executable( test_CascadeScatterModel test_CascadeScatterModel.cpp )
target_link_libraries( test_CascadeScatterModel PRIVATE InterSpecLib )
add_test( NAME TCascadeScatterModel
  COMMAND $<TARGET_FILE:test_CascadeScatterModel> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

# CeeLo MC-parameterized detector-response validation: golden response XMLs +
# fresh MC probe banks live in test_data/ceelo_drf/ (committed fixtures); the
# test never runs Monte Carlo.
add_executable( test_CeeLoDrfIntegration test_CeeLoDrfIntegration.cpp )
target_link_libraries( test_CeeLoDrfIntegration PRIVATE InterSpecLib )
add_test( NAME TCeeLoDrfIntegration
  COMMAND $<TARGET_FILE:test_CeeLoDrfIntegration> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)
# Several cases run real MC cross-validation; minutes in Release, far longer in a Debug build.
set_tests_properties( TCeeLoDrfIntegration PROPERTIES TIMEOUT 5400 )

# A detector geometry entered as text to a ceelo::GeometryDescriptor and back, and which input is
# at fault when it can not be (DetectorGeometryState); the last case checks the form against it.
add_executable( test_DetectorGeometryState test_DetectorGeometryState.cpp )
target_link_libraries( test_DetectorGeometryState PRIVATE InterSpecLib ${Wt_TEST_LIBRARY} )
add_test( NAME TDetectorGeometryState
  COMMAND $<TARGET_FILE:test_DetectorGeometryState> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

# The detector-geometry cross-section drawing's model (regions, volumes, masses, JSON): pure C++,
# no Wt session needed.
add_executable( test_DetectorGeometryDiagram test_DetectorGeometryDiagram.cpp )
target_link_libraries( test_DetectorGeometryDiagram PRIVATE InterSpecLib )
add_test( NAME TDetectorGeometryDiagram
  COMMAND $<TARGET_FILE:test_DetectorGeometryDiagram> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

# Volumetric (trace / self-attenuating) source efficiency against extended-source Monte-Carlo truth.
#  The MC itself is a disabled generator that records a goldens bank; the enabled cases only read it,
#  so this target does NOT run Monte Carlo.  Two enabled passes over the bank: VolumetricNearFieldVsTruth
#  on the element (reference) quadrature over all 144 rows, and VolumetricNearFieldVsTruthLinePath on
#  the PRODUCTION line quadrature over a spanning subset.
#  (The note that used to stand here about KNOWN-FAILING rows is retired: the per-ray kernel and the
#  survival-removal-mu work it was waiting on both landed, and there is no expected_failures in this
#  target any more.)
add_executable( test_VolumetricNearField test_VolumetricNearField.cpp
                VolumetricNearFieldScenarios.h VolumetricNearFieldTruth.h )
target_link_libraries( test_VolumetricNearField PRIVATE InterSpecLib )
add_test( NAME TVolumetricNearField
  COMMAND $<TARGET_FILE:test_VolumetricNearField> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

# The incremental validation LADDER for the volumetric-source per-ray kernel: geometry audits (enabled,
#  no Monte Carlo) plus developer-only rungs that compare against CeeLo MC at 0.25% through an on-disk
#  cache (`--cachedir=`).  Shares VolumetricNearFieldHarness.h with test_VolumetricNearField.
add_executable( test_VolumetricLadder test_VolumetricLadder.cpp
                VolumetricNearFieldHarness.h VolumetricNearFieldScenarios.h VolumetricNearFieldTruth.h
                VolumetricReferenceIntegrator.h )
target_link_libraries( test_VolumetricLadder PRIVATE InterSpecLib )
add_test( NAME TVolumetricLadder
  COMMAND $<TARGET_FILE:test_VolumetricLadder> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

# The detector-side LINE integration path (VolumetricLineIntegration_imp.hpp) against the element
#  path on the pieces the line path adds beyond the plain integral: the per-point shell walk that
#  feeds the cascade correction and the effective-shielding report, and those reports themselves.
#  No Monte Carlo; seconds.  Shares VolumetricNearFieldHarness.h with the ladder.
add_executable( test_VolumetricLinePath test_VolumetricLinePath.cpp
                VolumetricNearFieldHarness.h VolumetricNearFieldScenarios.h VolumetricNearFieldTruth.h
                VolumetricReferenceIntegrator.h )
target_link_libraries( test_VolumetricLinePath PRIVATE InterSpecLib )
add_test( NAME TVolumetricLinePath
  COMMAND $<TARGET_FILE:test_VolumetricLinePath> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

# Regenerating the CeeLo golden fixtures runs REAL Monte Carlo (several
# minutes); opt in with -DINTERSPEC_REGEN_CEELO_GOLDENS=ON, then build the
# `regen_ceelo_goldens` target.  Deterministic seeds: regenerated probe
# truths reproduce within their recorded MC sigma.
option( INTERSPEC_REGEN_CEELO_GOLDENS "Add a target to regenerate CeeLo golden fixtures (runs minutes of MC)" OFF )
if( INTERSPEC_REGEN_CEELO_GOLDENS )
  set( _ceelo_fixture_dir "${CMAKE_CURRENT_SOURCE_DIR}/test_data/ceelo_drf" )
  add_custom_target( regen_ceelo_goldens
    COMMAND ${CMAKE_COMMAND} -E make_directory "${_ceelo_fixture_dir}"
    # High-statistics fixtures: tight per-node precision with raised caps
    #  (max_events / max_cpu_s) so it is actually reached. czt_box is a box
    #  (4x the angular nodes via its phi axis), so a lighter target keeps it
    #  practical. Args: <preset> <dir> <profile> <precision> <n_probes> <seed>
    #  <max_events> <max_cpu_s> (CPU-s summed over worker threads; ~10x the
    #  old wall-s caps at ~10 threads, so the same budget, load-invariant).
    COMMAND $<TARGET_FILE:make_golden_response> nai3x3 "${_ceelo_fixture_dir}" general 0.001 120 1 200000000 600
    COMMAND $<TARGET_FILE:make_golden_response> hpge_coax "${_ceelo_fixture_dir}" general 0.001 120 1 200000000 600
    COMMAND $<TARGET_FILE:make_golden_response> czt_box "${_ceelo_fixture_dir}" far-field 0.0015 90 1 200000000 250
    # Detective-X-like coax HPGe (public specs), the Act/Shield cascade-truth
    #  detector; grounded to the ORTEC Detective-X_LANL_100cm curve by
    #  test_CascadeSummingFit's --regenerate mode (see test_data/cascade_truth/).
    COMMAND $<TARGET_FILE:make_golden_response> detective_x "${_ceelo_fixture_dir}" general 0.001 120 1 200000000 600
    COMMENT "Regenerating CeeLo golden response fixtures (real MC; ~hours at high stats)"
    VERBATIM
  )
  add_dependencies( regen_ceelo_goldens make_golden_response )
endif( INTERSPEC_REGEN_CEELO_GOLDENS )

option( RECORD_GEOM_GOLDENS "Print (instead of check) geometry golden values" OFF )
add_executable( test_ShieldingGeomGolden test_ShieldingGeomGolden.cpp VolumetricIntegrationFixtures.h )
target_link_libraries( test_ShieldingGeomGolden PRIVATE InterSpecLib )
if( RECORD_GEOM_GOLDENS )
  target_compile_definitions( test_ShieldingGeomGolden PRIVATE RECORD_GEOM_GOLDENS=1 )
endif()
add_test( NAME TShieldingGeomGolden
  COMMAND $<TARGET_FILE:test_ShieldingGeomGolden> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

add_executable( test_DetectionLimit test_DetectionLimit.cpp )
target_link_libraries( test_DetectionLimit PRIVATE InterSpecLib )
add_test( NAME test_DetectionLimit
  COMMAND $<TARGET_FILE:test_DetectionLimit> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

add_executable( test_DetectionLimitState test_DetectionLimitState.cpp )
# Needs Wt::Test as well: the state round-trip cases drive the real tool widgets, which is the
#  only level at which a control missing from `encodeStateToUrl()` is visible.
target_link_libraries( test_DetectionLimitState PRIVATE InterSpecLib ${Wt_TEST_LIBRARY} )
add_test( NAME TDetectionLimitState
  COMMAND $<TARGET_FILE:test_DetectionLimitState> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

# Needs a Wt test session: checks the Spectrum Manager keeps displayed files in its file model.
add_executable( test_SpecMeasManager test_SpecMeasManager.cpp )
target_link_libraries( test_SpecMeasManager PRIVATE InterSpecLib ${Wt_TEST_LIBRARY} )
add_test( NAME TSpecMeasManager
  COMMAND $<TARGET_FILE:test_SpecMeasManager> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

add_executable( test_AppStateDb test_AppStateDb.cpp )
target_link_libraries( test_AppStateDb PRIVATE InterSpecLib ${Wt_TEST_LIBRARY} )
add_test( NAME TAppStateDb
  COMMAND $<TARGET_FILE:test_AppStateDb> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

# The schema-16 database upgrade (merging the old per-device "_phone"/"_tablet" users, the provenance
#  column), run against the schema-15 databases in test_data/db_upgrade.
add_executable( test_DbUserMerge test_DbUserMerge.cpp )
target_link_libraries( test_DbUserMerge PRIVATE InterSpecLib ${Wt_TEST_LIBRARY} )
add_test( NAME TDbUserMerge
  COMMAND $<TARGET_FILE:test_DbUserMerge> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

# The same tests' app sessions, on an upgraded copy of each fixture database - one process per fixture, as
#  the app's database can only be set once per process.
foreach( fixture v11_single_user v11_split_users v12_single_user v12_split_users v15_single_user v15_split_users )
  add_test( NAME TDbUpgradeApp_${fixture}
    COMMAND $<TARGET_FILE:test_DbUserMerge> ${BOOST_TEST_CL_ARGS} --run_test=AppSessionsOnFixture -- ${DATA_DIR_ARGS} --fixture=${fixture}.sqlite
    WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
  )
endforeach()

# The deconvolution coverage study is a report, not a gate: it is opt-in, it is held to a
#  wall-clock budget rather than a fixed trial count, and `DeconCoverageGate` inside
#  test_DetectionLimit is what actually guards against regressions on every build.
option( INTERSPEC_ENABLE_DECON_COVERAGE_TEST
        "Register the opt-in deconvolution coverage study as a ctest (runs about an hour)" OFF )
if( INTERSPEC_ENABLE_DECON_COVERAGE_TEST )
  add_test( NAME TDeconCoverageStudy
    COMMAND $<TARGET_FILE:test_DetectionLimit> --run_test=DeconCoverageStudy
            ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
    WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
  )
  set_tests_properties( TDeconCoverageStudy PROPERTIES
    TIMEOUT 7200
    LABELS "long"
    ENVIRONMENT "INTERSPEC_RUN_DECON_COVERAGE=1" )
endif()

# ISO-style deconvolution characteristic-limit validation.  This resamples both the ROI and the
# FixedByEdges control channels at every checked continuum level, so it is intentionally opt-in:
# Floating at 0.1, 1, 10 and 100 counts/channel, and FixedByEdges at 1, 10 and 100.  FixedByEdges
# at 0.1 is excluded - for the supplied 4+4 sideband geometry it measured a false-positive
# probability of 0.083 against a nominal 0.05, outside the local-normal applicability range.
option( INTERSPEC_ENABLE_DECON_CHARACTERISTIC_MC_TEST
        "Register the opt-in deconvolution Lc/Ld Monte Carlo study" OFF )
if( INTERSPEC_ENABLE_DECON_CHARACTERISTIC_MC_TEST )
  add_test( NAME TDeconCharacteristicLimitsMonteCarlo
    COMMAND $<TARGET_FILE:test_DetectionLimit>
            --run_test=DeconCharacteristicLimitsMonteCarlo
            ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
    WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
  )
  set_tests_properties( TDeconCharacteristicLimitsMonteCarlo PROPERTIES
    TIMEOUT 7200
    LABELS "long"
    ENVIRONMENT "INTERSPEC_RUN_DECON_CHARACTERISTIC_MC=1" )
endif()

add_executable( test_AppTextBundles test_AppTextBundles.cpp )
target_link_libraries( test_AppTextBundles PRIVATE InterSpecLib )
add_test( NAME TAppTextBundles
  COMMAND $<TARGET_FILE:test_AppTextBundles> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

add_executable( test_ColorTheme test_ColorTheme.cpp )
target_link_libraries( test_ColorTheme PRIVATE InterSpecLib ${Wt_TEST_LIBRARY} )
add_test( NAME TColorTheme
  COMMAND $<TARGET_FILE:test_ColorTheme> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

add_executable( test_MoreNuclideInfo test_MoreNuclideInfo.cpp )
target_link_libraries( test_MoreNuclideInfo PRIVATE InterSpecLib ${Wt_TEST_LIBRARY} )
add_test( NAME TMoreNuclideInfo
  COMMAND $<TARGET_FILE:test_MoreNuclideInfo> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

add_executable( test_ShieldSourcePullTrend test_ShieldSourcePullTrend.cpp )
target_link_libraries( test_ShieldSourcePullTrend PRIVATE InterSpecLib )
add_test( NAME TShieldSourcePullTrend
  COMMAND $<TARGET_FILE:test_ShieldSourcePullTrend> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

add_executable( test_MakeDrfSrcDef test_MakeDrfSrcDef.cpp )
target_link_libraries( test_MakeDrfSrcDef PRIVATE InterSpecLib ${Wt_TEST_LIBRARY} )
add_test( NAME TMakeDrfSrcDef
  COMMAND $<TARGET_FILE:test_MakeDrfSrcDef> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

add_executable( test_GammaInteractionCalc test_GammaInteractionCalc.cpp GeometryReference.h )
target_link_libraries( test_GammaInteractionCalc PRIVATE InterSpecLib )
add_test( NAME TGammaInteractionCalc
  COMMAND $<TARGET_FILE:test_GammaInteractionCalc> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

# Proves the double ray-tracing primitives, now thin `_imp<double>` wrappers, still agree with the
#  frozen pre-refactor bodies (LegacyGeometryRef.h) everywhere except the three documented bug
#  fixes, and that those fixes agree with independent references (GeometryReference.h).
#  Pure arithmetic - needs no static data - so it is fast enough to use as an inner loop.
#  Retires together with LegacyGeometryRef.h once the migration has shipped a release cycle.
add_executable( test_GeometryLegacyParity test_GeometryLegacyParity.cpp
                LegacyGeometryRef.h GeometryReference.h )
target_link_libraries( test_GeometryLegacyParity PRIVATE InterSpecLib )
add_test( NAME TGeometryLegacyParity
  COMMAND $<TARGET_FILE:test_GeometryLegacyParity> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

# VoigtDistribution unit tests (requires Eigen3 and Ceres)
find_package(Eigen3 3.4...6.0 QUIET)
find_package(Ceres QUIET)
find_package(Boost COMPONENTS unit_test_framework QUIET)

if(Eigen3_FOUND AND Ceres_FOUND AND Boost_UNIT_TEST_FRAMEWORK_FOUND)
    message(STATUS "Building VoigtDistribution unit tests (Eigen3, Ceres, and Boost unit_test_framework found)")

    add_executable( test_VoigtDistribution
        ${CMAKE_CURRENT_SOURCE_DIR}/../../external_libs/VoigtDistribution/unit_tests/test_pseudo_voigt_exp_tail.cpp
        ${CMAKE_CURRENT_SOURCE_DIR}/../../external_libs/VoigtDistribution/unit_tests/test_faddeeva_templated.cpp
        ${CMAKE_CURRENT_SOURCE_DIR}/../../external_libs/VoigtDistribution/unit_tests/test_voigt_against_mit_imp.cpp
        ${CMAKE_CURRENT_SOURCE_DIR}/../../external_libs/VoigtDistribution/unit_tests/voigt_cdf_reference.hpp
        ${CMAKE_CURRENT_SOURCE_DIR}/../../external_libs/VoigtDistribution/unit_tests/voigt_distribution_tests.cpp
        ${CMAKE_CURRENT_SOURCE_DIR}/../../external_libs/VoigtDistribution/unit_tests/3rd_party/Faddeeva_MIT/Faddeeva.cc
    )

    target_include_directories( test_VoigtDistribution PRIVATE
        ${CMAKE_CURRENT_SOURCE_DIR}/../../external_libs/VoigtDistribution
        ${CMAKE_CURRENT_SOURCE_DIR}/../../external_libs/VoigtDistribution/unit_tests/3rd_party
        ${EIGEN3_INCLUDE_DIRS}
    )

    target_link_libraries( test_VoigtDistribution PRIVATE
        Eigen3::Eigen
        Ceres::ceres
        Boost::unit_test_framework
    )

    add_test( NAME TVoigtDistribution
        COMMAND $<TARGET_FILE:test_VoigtDistribution> ${BOOST_TEST_CL_ARGS}
        WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
    )
else()
    message(STATUS "Skipping VoigtDistribution unit tests (requires Eigen3, Ceres, and Boost unit_test_framework)")
endif()

add_executable( test_GammaXsGui test_GammaXsGui.cpp )
target_link_libraries( test_GammaXsGui PRIVATE InterSpecLib ${Wt_TEST_LIBRARY} )
add_test( NAME TGammaXsGui
  COMMAND $<TARGET_FILE:test_GammaXsGui> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

# Also has cases that drive the real tool, which need Wt::Test
add_executable( test_SimpleActivityCalc test_SimpleActivityCalc.cpp )
target_link_libraries( test_SimpleActivityCalc PRIVATE InterSpecLib ${Wt_TEST_LIBRARY} )
add_test( NAME TSimpleActivityCalc
  COMMAND $<TARGET_FILE:test_SimpleActivityCalc> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

add_executable( test_BersteinPolynomial test_BersteinPolynomial.cpp )
target_link_libraries( test_BersteinPolynomial PRIVATE InterSpecLib )
add_test( NAME TBersteinPolynomial
  COMMAND $<TARGET_FILE:test_BersteinPolynomial> ${BOOST_TEST_CL_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

add_executable( test_MakeDrfFit test_MakeDrfFit.cpp )
target_link_libraries( test_MakeDrfFit PRIVATE InterSpecLib )
add_test( NAME TMakeDrfFit
  COMMAND $<TARGET_FILE:test_MakeDrfFit> ${BOOST_TEST_CL_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

# Create-DRF: what records a characterization - sample times, source decay and remarks, the
#  characterization spectrum file, and the CSV summary (MakeDrfCalc); no Wt session needed.
add_executable( test_MakeDrfExport test_MakeDrfExport.cpp )
target_link_libraries( test_MakeDrfExport PRIVATE InterSpecLib )
add_test( NAME TMakeDrfExport
  COMMAND $<TARGET_FILE:test_MakeDrfExport> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

# Create-DRF, one calibration spectrum at a time (MakeDrfWorkspace): a source from its certificate
#  to the measurement, entries and backgrounds, the fit with points left out of it, and the fit of
#  background peaks at the source peaks' energies; no Wt session needed.
add_executable( test_MakeDrfWorkspace test_MakeDrfWorkspace.cpp )
target_link_libraries( test_MakeDrfWorkspace PRIVATE InterSpecLib )
add_test( NAME TMakeDrfWorkspace
  COMMAND $<TARGET_FILE:test_MakeDrfWorkspace> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

# Make Detector Response's optional coincidence-summing correction of its efficiency points
#  (MakeDrfSumming): the factors divided out, the resolving time fit or entered, and kept with the DRF
#  (which the Activity/Shielding fit then uses); no Wt session needed.
add_executable( test_MakeDrfSumming test_MakeDrfSumming.cpp )
target_link_libraries( test_MakeDrfSumming PRIVATE InterSpecLib )
add_test( NAME TMakeDrfSumming
  COMMAND $<TARGET_FILE:test_MakeDrfSumming> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

# Create-DRF: each source peak to an absolute-efficiency point (line clustering, decay during the
#  measurement, shielding/air, background subtraction, unusable-source guard).
add_executable( test_MakeDrfSamplePoints test_MakeDrfSamplePoints.cpp )
target_link_libraries( test_MakeDrfSamplePoints PRIVATE InterSpecLib )
add_test( NAME TMakeDrfSamplePoints
  COMMAND $<TARGET_FILE:test_MakeDrfSamplePoints> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

# Create-DRF path validated end-to-end against a stored CeeLo Monte-Carlo truth table (fit,
#  covariance calibration, mixed distances, and an activity fit through the made DRF).  The
#  table regenerates with INTERSPEC_REGEN_MAKEDRF_MC_TRUTH=1 (minutes of MC).
add_executable( test_MakeDrfEndToEnd test_MakeDrfEndToEnd.cpp )
target_link_libraries( test_MakeDrfEndToEnd PRIVATE InterSpecLib )
add_test( NAME TMakeDrfEndToEnd
  COMMAND $<TARGET_FILE:test_MakeDrfEndToEnd> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)
set_tests_properties( TMakeDrfEndToEnd PROPERTIES TIMEOUT 1800 )

add_executable( test_EnergyCal test_EnergyCal.cpp )
target_link_libraries( test_EnergyCal PRIVATE InterSpecLib )
add_test( NAME TEnergyCal
  COMMAND $<TARGET_FILE:test_EnergyCal> ${BOOST_TEST_CL_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

add_executable( test_EnergyCalGainMatch test_EnergyCalGainMatch.cpp )
target_link_libraries( test_EnergyCalGainMatch PRIVATE InterSpecLib )
add_test( NAME TEnergyCalGainMatch
  COMMAND $<TARGET_FILE:test_EnergyCalGainMatch> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

add_executable( test_EnergyCalGainGuess test_EnergyCalGainGuess.cpp )
target_link_libraries( test_EnergyCalGainGuess PRIVATE InterSpecLib )
add_test( NAME TEnergyCalGainGuess
  COMMAND $<TARGET_FILE:test_EnergyCalGainGuess> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

add_executable( test_PeakModel test_PeakModel.cpp )
target_link_libraries( test_PeakModel PRIVATE InterSpecLib )
add_test( NAME TPeakModel
  COMMAND $<TARGET_FILE:test_PeakModel> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

add_executable( test_ShieldSourceRandomSum test_ShieldSourceRandomSum.cpp )
target_link_libraries( test_ShieldSourceRandomSum PRIVATE InterSpecLib )
add_test( NAME TShieldSourceRandomSum
  COMMAND $<TARGET_FILE:test_ShieldSourceRandomSum> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

add_executable( test_BatchCascadeFactors test_BatchCascadeFactors.cpp )
target_link_libraries( test_BatchCascadeFactors PRIVATE InterSpecLib )
add_test( NAME TBatchCascadeFactors
  COMMAND $<TARGET_FILE:test_BatchCascadeFactors> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

# --batch-cascade-factors against measured certified sources on a GEM35-70 HPGe (test_data/gem35_70_summing).
add_executable( test_CascadeSummingMeasured test_CascadeSummingMeasured.cpp )
target_link_libraries( test_CascadeSummingMeasured PRIVATE InterSpecLib )
add_test( NAME TCascadeSummingMeasured
  COMMAND $<TARGET_FILE:test_CascadeSummingMeasured> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

add_executable( test_PeakDefSumPeak test_PeakDefSumPeak.cpp )
target_link_libraries( test_PeakDefSumPeak PRIVATE InterSpecLib )
add_test( NAME TPeakDefSumPeak
  COMMAND $<TARGET_FILE:test_PeakDefSumPeak> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

add_executable( test_fitPeaksForSources test_fitPeaksForSources.cpp )
target_link_libraries( test_fitPeaksForSources PRIVATE InterSpecLib )
add_test( NAME TFitPeaksForSources
  COMMAND $<TARGET_FILE:test_fitPeaksForSources> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)
# test_norm_fit_preserves_existing_rois fits all background peaks of a crowded spectrum, which alone can take 25 minutes
set_tests_properties( TFitPeaksForSources PROPERTIES TIMEOUT 7200 )

add_executable( test_BackgroundPeakRecovery test_BackgroundPeakRecovery.cpp )
target_link_libraries( test_BackgroundPeakRecovery PRIVATE InterSpecLib )
add_test( NAME TBackgroundPeakRecovery
  COMMAND $<TARGET_FILE:test_BackgroundPeakRecovery> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

add_executable( test_PeakSearchNearStrongLine test_PeakSearchNearStrongLine.cpp )
target_link_libraries( test_PeakSearchNearStrongLine PRIVATE InterSpecLib )
add_test( NAME TPeakSearchNearStrongLine
  COMMAND $<TARGET_FILE:test_PeakSearchNearStrongLine> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

# The detector-class guess, and the stand-in DRF the LLM assistant's qualitative tools use without a DRF
add_executable( test_DrfStandIn test_DrfStandIn.cpp )
target_link_libraries( test_DrfStandIn PRIVATE InterSpecLib ${Wt_TEST_LIBRARY} )
add_test( NAME TDrfStandIn
  COMMAND $<TARGET_FILE:test_DrfStandIn> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

# Neutron counts from N42-2006 <CountDoseData> nodes (PGT SAM gamma gross counts are not neutrons)
add_executable( test_N42CountDoseData test_N42CountDoseData.cpp )
target_link_libraries( test_N42CountDoseData PRIVATE InterSpecLib ${Wt_TEST_LIBRARY} )
add_test( NAME TN42CountDoseData
  COMMAND $<TARGET_FILE:test_N42CountDoseData> ${BOOST_TEST_CL_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

if( USE_LLM_INTERFACE )
  add_executable( test_LlmToolRegistry test_LlmToolRegistry.cpp )
  target_link_libraries( test_LlmToolRegistry PRIVATE InterSpecLib ${Wt_TEST_LIBRARY} )
  add_test( NAME TLlmToolRegistry
    COMMAND $<TARGET_FILE:test_LlmToolRegistry> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
    WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
  )

  add_executable( test_LlmKnowledgeBase test_LlmKnowledgeBase.cpp )
  target_link_libraries( test_LlmKnowledgeBase PRIVATE InterSpecLib )
  add_test( NAME TLlmKnowledgeBase
    COMMAND $<TARGET_FILE:test_LlmKnowledgeBase> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
    WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
  )

  add_executable( test_LlmPromptTemplate test_LlmPromptTemplate.cpp )
  target_link_libraries( test_LlmPromptTemplate PRIVATE InterSpecLib ${Wt_TEST_LIBRARY} )
  add_test( NAME TLlmPromptTemplate
    COMMAND $<TARGET_FILE:test_LlmPromptTemplate> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
    WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
  )

  add_executable( test_LlmIsotopicsTool test_LlmIsotopicsTool.cpp )
  target_link_libraries( test_LlmIsotopicsTool PRIVATE InterSpecLib ${Wt_TEST_LIBRARY} )
  add_test( NAME TLlmIsotopicsTool
    COMMAND $<TARGET_FILE:test_LlmIsotopicsTool> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
    WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
  )

  # The tools that build a detector efficiency function from calibration-source spectra: the DRF
  #  workspace of a session, driven through the tool registry (drf_set_detector_geometry, ...).
  add_executable( test_LlmDrfTool test_LlmDrfTool.cpp )
  target_link_libraries( test_LlmDrfTool PRIVATE InterSpecLib ${Wt_TEST_LIBRARY} )
  add_test( NAME TLlmDrfTool
    COMMAND $<TARGET_FILE:test_LlmDrfTool> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
    WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
  )

  # The DRF tools on a real detector: the JRC open-data point-source spectra of a coaxial HPGe at
  #  three distances.  Always built (so it stays compile-checked), but only a ctest when the option
  #  is on and INTERSPEC_JRC_POINT_SOURCE_DIR is the directory of the (uncommitted) spectra, their
  #  certificates, and the sources.json that gives the test the geometry and certificate values.
  #  Mirrors INTERSPEC_ENABLE_G2K_PAR_TEST.
  add_executable( test_DrfJrcPointSources test_DrfJrcPointSources.cpp )
  target_link_libraries( test_DrfJrcPointSources PRIVATE InterSpecLib ${Wt_TEST_LIBRARY} )
  option( INTERSPEC_ENABLE_JRC_POINT_SOURCE_TEST
          "Register the JRC point-source detector characterization (uncommitted data) as a ctest" OFF )
  set( INTERSPEC_JRC_POINT_SOURCE_DIR "" CACHE STRING
       "Directory of the (uncommitted) JRC point-source spectra, with its sources.json" )
  if( INTERSPEC_ENABLE_JRC_POINT_SOURCE_TEST )
    # Without the directory the test passes having done nothing
    if( NOT INTERSPEC_JRC_POINT_SOURCE_DIR )
      message( FATAL_ERROR "INTERSPEC_ENABLE_JRC_POINT_SOURCE_TEST is on, but INTERSPEC_JRC_POINT_SOURCE_DIR is not set." )
    endif()
    add_test( NAME TDrfJrcPointSources
      COMMAND $<TARGET_FILE:test_DrfJrcPointSources> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS} "--jrcdir=${INTERSPEC_JRC_POINT_SOURCE_DIR}"
      WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
    )
    set_tests_properties( TDrfJrcPointSources PROPERTIES TIMEOUT 1800 )
  endif()

  # The Activity/Shielding fit's cascade and random summing corrections against the JRC point
  #  sources, as characterized in InterSpec: an N42 with peak fits and source item records, and a
  #  DRF with total efficiency (neither committed).  Without them the test passes having done nothing.
  add_executable( test_JrcSumming test_JrcSumming.cpp )
  target_link_libraries( test_JrcSumming PRIVATE InterSpecLib ${Wt_TEST_LIBRARY} )
  option( INTERSPEC_ENABLE_JRC_SUMMING_TEST
          "Register the JRC point-source summing-correction check (uncommitted data) as a ctest" OFF )
  set( INTERSPEC_JRC_SUMMING_N42 "" CACHE STRING "N42 of the JRC point-source spectra, with peak fits and source records" )
  set( INTERSPEC_JRC_SUMMING_DRF "" CACHE STRING "DRF XML (with total efficiency) for INTERSPEC_JRC_SUMMING_N42" )
  if( INTERSPEC_ENABLE_JRC_SUMMING_TEST )
    if( NOT INTERSPEC_JRC_SUMMING_N42 OR NOT INTERSPEC_JRC_SUMMING_DRF )
      message( FATAL_ERROR "INTERSPEC_ENABLE_JRC_SUMMING_TEST is on, but INTERSPEC_JRC_SUMMING_N42 or INTERSPEC_JRC_SUMMING_DRF is not set." )
    endif()
    add_test( NAME TJrcSumming
      COMMAND $<TARGET_FILE:test_JrcSumming> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
              "--n42=${INTERSPEC_JRC_SUMMING_N42}" "--drf=${INTERSPEC_JRC_SUMMING_DRF}"
      WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
    )
    set_tests_properties( TJrcSumming PROPERTIES TIMEOUT 1800 )
  endif()

  add_executable( test_LlmActivityFitTool test_LlmActivityFitTool.cpp )
  target_link_libraries( test_LlmActivityFitTool PRIVATE InterSpecLib ${Wt_TEST_LIBRARY} )
  add_test( NAME TLlmActivityFitTool
    COMMAND $<TARGET_FILE:test_LlmActivityFitTool> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
    WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
  )

  add_executable( test_LlmRelActManualTool test_LlmRelActManualTool.cpp )
  target_link_libraries( test_LlmRelActManualTool PRIVATE InterSpecLib ${Wt_TEST_LIBRARY} )
  add_test( NAME TLlmRelActManualTool
    COMMAND $<TARGET_FILE:test_LlmRelActManualTool> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
    WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
  )

  add_executable( test_LlmApiProtocol test_LlmApiProtocol.cpp )
  target_link_libraries( test_LlmApiProtocol PRIVATE InterSpecLib ${Wt_TEST_LIBRARY} )
  add_test( NAME TLlmApiProtocol
    COMMAND $<TARGET_FILE:test_LlmApiProtocol> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
    WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
  )

  add_executable( test_LlmConversationLog test_LlmConversationLog.cpp )
  target_link_libraries( test_LlmConversationLog PRIVATE InterSpecLib )
  add_test( NAME TLlmConversationLog
    COMMAND $<TARGET_FILE:test_LlmConversationLog> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
    WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
  )

  add_executable( test_LlmBenchmarkJudge test_LlmBenchmarkJudge.cpp )
  target_link_libraries( test_LlmBenchmarkJudge PRIVATE InterSpecLib )
  add_test( NAME TLlmBenchmarkJudge
    COMMAND $<TARGET_FILE:test_LlmBenchmarkJudge> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
    WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
  )

  add_executable( test_LlmModelPresets test_LlmModelPresets.cpp )
  target_link_libraries( test_LlmModelPresets PRIVATE InterSpecLib )
  add_test( NAME TLlmModelPresets
    COMMAND $<TARGET_FILE:test_LlmModelPresets> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
    WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
  )

  # The MCP agent server (env() config references, path confinement, analysis N42 round trip);
  #  the MCP server is only built for desktop-style platforms.  The session manager is built into the
  #  test, as it is part of target/mcp_http rather than InterSpecLib.
  if( NOT (IOS OR ANDROID) )
    add_executable( test_McpAgentServer test_McpAgentServer.cpp ${CMAKE_CURRENT_SOURCE_DIR}/../mcp_http/McpSessionManager.cpp )
    target_link_libraries( test_McpAgentServer PRIVATE InterSpecLib )
    add_test( NAME TMcpAgentServer
      COMMAND $<TARGET_FILE:test_McpAgentServer> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
      WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
    )

    add_executable( test_LlmMcpDispatcher test_LlmMcpDispatcher.cpp )
    target_link_libraries( test_LlmMcpDispatcher PRIVATE InterSpecLib )
    add_test( NAME TLlmMcpDispatcher
      COMMAND $<TARGET_FILE:test_LlmMcpDispatcher> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
      WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
    )
  endif( NOT (IOS OR ANDROID) )

  add_executable( test_LlmInterface test_LlmInterface.cpp )
  target_link_libraries( test_LlmInterface PRIVATE InterSpecLib ${Wt_TEST_LIBRARY} )
  add_test( NAME TLlmInterface
    COMMAND $<TARGET_FILE:test_LlmInterface> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
    WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
  )

  # Resuming a conversation cut off when the LLM Assistant, or the session, was closed.
  add_executable( test_LlmResume test_LlmResume.cpp )
  target_link_libraries( test_LlmResume PRIVATE InterSpecLib ${Wt_TEST_LIBRARY} )
  add_test( NAME TLlmResume
    COMMAND $<TARGET_FILE:test_LlmResume> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
    WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
  )

  # Claude's thinking being sent back, unchanged, and the rest of the conversation staying as it was.
  add_executable( test_LlmClaudeThinking test_LlmClaudeThinking.cpp )
  target_link_libraries( test_LlmClaudeThinking PRIVATE InterSpecLib ${Wt_TEST_LIBRARY} )
  add_test( NAME TLlmClaudeThinking
    COMMAND $<TARGET_FILE:test_LlmClaudeThinking> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
    WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
  )

  add_executable( test_AnalystChecks test_AnalystChecks.cpp )
  target_link_libraries( test_AnalystChecks PRIVATE InterSpecLib ${Wt_TEST_LIBRARY} )
  add_test( NAME TAnalystChecks
    COMMAND $<TARGET_FILE:test_AnalystChecks> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
    WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
  )

  add_executable( test_LlmTimeHistoryTools test_LlmTimeHistoryTools.cpp )
  target_link_libraries( test_LlmTimeHistoryTools PRIVATE InterSpecLib ${Wt_TEST_LIBRARY} )
  add_test( NAME TLlmTimeHistoryTools
    COMMAND $<TARGET_FILE:test_LlmTimeHistoryTools> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
    WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
  )
endif( USE_LLM_INTERFACE )

# The Flux Tool's per-peak math (FluxToolCalc), and the background-peak helpers it shares with the
#  Activity/Shielding fit.
add_executable( test_FluxTool test_FluxTool.cpp )
target_link_libraries( test_FluxTool PRIVATE InterSpecLib )
add_test( NAME TFluxTool
  COMMAND $<TARGET_FILE:test_FluxTool> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

add_executable( test_DetectorPeakResponse test_DetectorPeakResponse.cpp )
target_link_libraries( test_DetectorPeakResponse PRIVATE InterSpecLib )
add_test( NAME TDetectorPeakResponse
  COMMAND $<TARGET_FILE:test_DetectorPeakResponse> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

# The apply paths of the "Modify Detector Response" tool (DrfModifyCalc): that an edit writes what the
#  user was shown, and that the DRF that comes out is one self-consistent description of a detector.
add_executable( test_DrfModify test_DrfModify.cpp )
target_link_libraries( test_DrfModify PRIVATE InterSpecLib )
add_test( NAME TDrfModify
  COMMAND $<TARGET_FILE:test_DrfModify> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

# Identifying detector-efficiency files and building DRFs from them (DrfImport) - the DRF Select
#  "Import" tab and the dialog for a DRF file dropped onto the app, less the widgets.
add_executable( test_DrfImport test_DrfImport.cpp )
target_link_libraries( test_DrfImport PRIVATE InterSpecLib ${Wt_TEST_LIBRARY} )
add_test( NAME TDrfImport
  COMMAND $<TARGET_FILE:test_DrfImport> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

# The Detector Efficiency dialog's Library data (DrfLibrary): detector summaries, the cache that is
#  reused until a file or database row changes, merging database rows into detectors found on disk,
#  and the rows the list shows for a filter.
add_executable( test_DrfLibrary test_DrfLibrary.cpp )
target_link_libraries( test_DrfLibrary PRIVATE InterSpecLib )
add_test( NAME TDrfLibrary
  COMMAND $<TARGET_FILE:test_DrfLibrary> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

add_executable( test_UserLibrary test_UserLibrary.cpp )
target_link_libraries( test_UserLibrary PRIVATE InterSpecLib )
add_test( NAME TUserLibrary
  COMMAND $<TARGET_FILE:test_UserLibrary> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

add_executable( test_ImportedGridDrf test_ImportedGridDrf.cpp )
target_link_libraries( test_ImportedGridDrf PRIVATE InterSpecLib )
add_test( NAME TImportedGridDrf
  COMMAND $<TARGET_FILE:test_ImportedGridDrf> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

add_executable( test_DetectorEfficiency test_DetectorEfficiency.cpp )
target_link_libraries( test_DetectorEfficiency PRIVATE InterSpecLib )
add_test( NAME TDetectorEfficiency
  COMMAND $<TARGET_FILE:test_DetectorEfficiency> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

add_executable( test_DrfAppearance test_DrfAppearance.cpp )
target_link_libraries( test_DrfAppearance PRIVATE InterSpecLib )
add_test( NAME TDrfAppearance
  COMMAND $<TARGET_FILE:test_DrfAppearance> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

add_executable( test_InjaTemplates test_InjaTemplates.cpp )
target_link_libraries( test_InjaTemplates PRIVATE InterSpecLib )
add_test( NAME TInjaTemplates
  COMMAND $<TARGET_FILE:test_InjaTemplates> ${BOOST_TEST_CL_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

add_executable( test_ZipArchive test_ZipArchive.cpp )
target_link_libraries( test_ZipArchive PRIVATE InterSpecLib )
add_test( NAME TZipArchive
  COMMAND $<TARGET_FILE:test_ZipArchive> ${BOOST_TEST_CL_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

add_executable( test_SecurityHardening test_SecurityHardening.cpp )
target_link_libraries( test_SecurityHardening PRIVATE InterSpecLib )
add_test( NAME TSecurityHardening
  COMMAND $<TARGET_FILE:test_SecurityHardening> ${BOOST_TEST_CL_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

if( USE_REMOTE_RID )
  add_executable( test_RemoteRid test_RemoteRid.cpp )
  target_link_libraries( test_RemoteRid PRIVATE InterSpecLib ${Wt_TEST_LIBRARY} )
  add_test( NAME TRemoteRid
    COMMAND $<TARGET_FILE:test_RemoteRid> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
    WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
  )
endif( USE_REMOTE_RID )

add_executable( test_GadrasDetectorDat test_GadrasDetectorDat.cpp )
target_link_libraries( test_GadrasDetectorDat PRIVATE InterSpecLib )
add_test( NAME TGadrasDetectorDat
  COMMAND $<TARGET_FILE:test_GadrasDetectorDat> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

add_executable( test_PeakFitLM test_PeakFitLM.cpp )
target_link_libraries( test_PeakFitLM PRIVATE InterSpecLib )
add_test( NAME TPeakFitLM
  COMMAND $<TARGET_FILE:test_PeakFitLM> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

add_executable( test_PeakFitDetPrefs test_PeakFitDetPrefs.cpp )
target_link_libraries( test_PeakFitDetPrefs PRIVATE InterSpecLib )
add_test( NAME TPeakFitDetPrefs
  COMMAND $<TARGET_FILE:test_PeakFitDetPrefs> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

add_executable( test_PeakSkewDetect test_PeakSkewDetect.cpp )
target_link_libraries( test_PeakSkewDetect PRIVATE InterSpecLib )
add_test( NAME TPeakSkewDetect
  COMMAND $<TARGET_FILE:test_PeakSkewDetect> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

add_executable( test_GadrasShieldScatter test_GadrasShieldScatter.cpp )
target_link_libraries( test_GadrasShieldScatter PRIVATE InterSpecLib )
add_test( NAME TGadrasShieldScatter
  COMMAND $<TARGET_FILE:test_GadrasShieldScatter> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

add_executable( test_ExportSpecFile test_ExportSpecFile.cpp )
target_link_libraries( test_ExportSpecFile PRIVATE InterSpecLib )
add_test( NAME TExportSpecFile
  COMMAND $<TARGET_FILE:test_ExportSpecFile> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

add_executable( test_SpecMeasN42RoundTrip test_SpecMeasN42RoundTrip.cpp )
target_link_libraries( test_SpecMeasN42RoundTrip PRIVATE InterSpecLib )
add_test( NAME TSpecMeasN42RoundTrip
  COMMAND $<TARGET_FILE:test_SpecMeasN42RoundTrip> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

add_executable( test_EnergyCalTool test_EnergyCalTool.cpp )
target_link_libraries( test_EnergyCalTool PRIVATE InterSpecLib )
add_test( NAME TEnergyCalTool
  COMMAND $<TARGET_FILE:test_EnergyCalTool> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

add_executable( test_ExportCAM test_ExportCAM.cpp )
target_link_libraries( test_ExportCAM PRIVATE InterSpecLib )
add_test( NAME TExportCAM
  COMMAND $<TARGET_FILE:test_ExportCAM> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

# ./test_offlineAnalysis.cpp
#target_link_libraries(test_offlineAnalysis PUBLIC 
#            debug "${Wt_TEST_DEBUG_LIBRARY}"
#            optimized "${Wt_TEST_LIBRARY}"
#)


# Sources beside / behind the detector: Monte-Carlo truth banks (opt-in generation) and how the
#  responses measure against them.
add_executable( test_BackIncidence test_BackIncidence.cpp )
target_link_libraries( test_BackIncidence PRIVATE InterSpecLib )
add_test( NAME TBackIncidence
  COMMAND $<TARGET_FILE:test_BackIncidence> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

# The energy axis of generated CeeLo responses against direct Monte Carlo between (and beyond) the
#  stored nodes.  Opt-in study (--grid-out=<dir>); without it every case is a no-op.
add_executable( test_CeeLoEnergyGrid test_CeeLoEnergyGrid.cpp )
target_link_libraries( test_CeeLoEnergyGrid PRIVATE InterSpecLib )
add_test( NAME TCeeLoEnergyGrid
  COMMAND $<TARGET_FILE:test_CeeLoEnergyGrid> ${BOOST_TEST_CL_ARGS} -- ${DATA_DIR_ARGS}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)


# For some reason in Xcode, the RUN_TESTS target doesnt cause the executables to be built if there
# is code changes - it will just run the already compiled tests.  To get around this we will define
# a target that depends on ALL_BUILD and RUN_TESTS.
# Note however, that Xcode wont show result of tests - it only will display an error if a test fails
if( CMAKE_GENERATOR STREQUAL "Xcode" )
  add_custom_target( build_then_run_tests DEPENDS ALL_BUILD RUN_TESTS )
endif( CMAKE_GENERATOR STREQUAL "Xcode" )

# libFuzzer-based fuzz harnesses live in a separate, standalone CMake project at
# target/fuzzing/ - they cannot be mixed with the unit-test build because the
# sanitizer-instrumented InterSpecLib does not link cleanly with un-instrumented
# test binaries.  See target/fuzzing/README.md.
