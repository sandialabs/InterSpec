add_library(CeeLo
    cross_sections/CrossSectionData.cpp
    cross_sections/element_data.cpp
    cross_sections/photon_epics_data.cpp
    cross_sections/relaxation_epics_data.cpp
    cross_sections/electron_elastic_data.cpp
    cross_sections/electron_ionization_data.cpp
    materials/Material.cpp
    materials/BuiltinMaterials.cpp
    geometry/Cylinder.cpp
    geometry/Box.cpp
    geometry/RayTrace.cpp
    geometry/GeometryDescriptor.cpp
    geometry/BoundingCone.cpp
    geometry/ConvexSeparation.cpp
    geometry/SourceGeometry.cpp
    geometry/EnvironmentGeometry.cpp
    transport/FluenceTally.cpp
    transport/NextEventEstimator.cpp
    transport/ComptonScatter.cpp
    transport/RayleighAngular.cpp
    transport/AngularNorms.cpp
    transport/PhotonTransport.cpp
    transport/TransportUtils.cpp
    physics/BremsAngular.cpp
    physics/ElectronCsda.cpp
    physics/estar_stopping_data.cpp
    cascade/AnalyticCascade.cpp
    cascade/BetaSpectrum.cpp
    efficiency/EfficiencyCalculator.cpp
    efficiency/SourceDimensionEstimator.cpp
    export/Geant4Export.cpp
    io/VirtualDepthFit.cpp
    io/Pchip.cpp
    io/EnvScatterKernel.cpp
    io/EnvFitArchive.cpp
    io/EnvFitBlockBuilder.cpp
    io/EnvFitPayload.cpp
    full_spectrum/FullSpectrumModel.cpp
    full_spectrum/ArrivalResponse.cpp
)

# Storable detector-response payload (optional; see CEELO_BUILD_RESPONSE in the
# top-level CMakeLists, which also locates rapidxml in CEELO_RAPIDXML_DIR).
if(CEELO_BUILD_RESPONSE)
    target_sources(CeeLo PRIVATE
        io/DetectorEtendue.cpp
        io/DetectorResponse.cpp
        io/EfficiencyTransfer.cpp
        io/ResponseGenerator.cpp
        io/ResponseKernel.cpp
    )
    target_include_directories(CeeLo PRIVATE ${CEELO_RAPIDXML_DIR})
endif()

target_include_directories(CeeLo
    PUBLIC
        ${CMAKE_CURRENT_SOURCE_DIR}
)

# EfficiencyCalculator.cpp and ResponseGenerator.cpp use std::thread, which on
# libstdc++ needs -pthread at link time; without it consumers fail with undefined
# references to pthread_create/pthread_join. macOS does not need it -- pthread
# lives in libSystem there -- which is why this only shows up on Linux.
set(THREADS_PREFER_PTHREAD_FLAG ON)
find_package(Threads REQUIRED)

# The library itself includes no Boost headers -- Boost is a test-only
# dependency (Boost.Test), found in tests/CMakeLists.txt.
# Threads::Threads is PUBLIC so the flag propagates to everything linking CeeLo
# (make_golden_response, the examples and tests, InterSpecLib, ...).
target_link_libraries(CeeLo
    PUBLIC
        Eigen3::Eigen
        Threads::Threads
)

# Strict warnings
target_compile_options(CeeLo PRIVATE
    $<$<NOT:$<CXX_COMPILER_ID:MSVC>>:-Wall -Wextra -Wpedantic>
    $<$<CXX_COMPILER_ID:MSVC>:/W4>
)

# -fno-math-errno: nothing here reads errno, and without it GCC must branch to libm on
#  every sqrt that could set it and treat calls like log/exp as side effects (no CSE or
#  hoisting).  Apple clang already defaults to it.  It changes no result - errno is all
#  it affects.  `NOT MSVC` (true for clang-cl too, which ignores the GCC spelling).
if(NOT MSVC)
    target_compile_options(CeeLo PRIVATE -fno-math-errno)
    if(CEELO_OPTIMIZE_IN_DEBUG)
        target_compile_options(CeeLo PRIVATE $<$<CONFIG:Debug>:-O2>)
    endif()
endif()

# MSVC portability: NOMINMAX stops <windows.h> from defining function-like min/max
#  macros that turn std::min/std::max/std::clamp into errors (C2589/C2143); and
#  _USE_MATH_DEFINES makes <cmath> declare M_PI et al. used in EfficiencyCalculator.cpp
#  and ElectronCsda.cpp.  Inert on non-MSVC compilers.
target_compile_definitions(CeeLo PRIVATE
    $<$<CXX_COMPILER_ID:MSVC>:NOMINMAX _USE_MATH_DEFINES>
)

# Optional SandiaDecay -> DecayCascade adapter (CMake-gated; keeps the core
# library free of any SandiaDecay dependency). Built as a separate static
# library that links both CeeLo and SandiaDecay.
if(CEELO_WITH_SANDIADECAY)
    add_library(CeeLoCascade STATIC cascade/SandiaDecayCascade.cpp)
    target_link_libraries(CeeLoCascade PUBLIC CeeLo SandiaDecay)
    target_compile_definitions(CeeLoCascade PUBLIC CEELO_WITH_SANDIADECAY)
    # Not -Wpedantic here: SandiaDecay.h is a third-party header.
    target_compile_options(CeeLoCascade PRIVATE
        $<$<NOT:$<CXX_COMPILER_ID:MSVC>>:-Wall -Wextra>
        $<$<CXX_COMPILER_ID:MSVC>:/W4>
    )
    if(NOT MSVC)
        target_compile_options(CeeLoCascade PRIVATE -fno-math-errno)
        if(CEELO_OPTIMIZE_IN_DEBUG)
            target_compile_options(CeeLoCascade PRIVATE $<$<CONFIG:Debug>:-O2>)
        endif()
    endif()
    target_compile_definitions(CeeLoCascade PRIVATE
        $<$<CXX_COMPILER_ID:MSVC>:NOMINMAX _USE_MATH_DEFINES>
    )
endif()
