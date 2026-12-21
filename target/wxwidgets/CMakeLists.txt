cmake_minimum_required(VERSION 3.20 FATAL_ERROR)

if(POLICY CMP0167)
  cmake_policy(SET CMP0167 NEW)
endif()

project( wxInterSpec )

if( UNIX AND NOT APPLE )
  # Linux installs to one self-contained app directory (see the install section below), which in
  #  the default /usr/local would scatter data/, InterSpec_resources/, etc. across it; so install
  #  into the build tree unless a prefix was asked for.
  if( CMAKE_INSTALL_PREFIX_INITIALIZED_TO_DEFAULT )
    set( CMAKE_INSTALL_PREFIX "${CMAKE_BINARY_DIR}/install" CACHE PATH "Install prefix" FORCE )
  endif()

  option( INTERSPEC_LINUX_PACKAGE_LAYOUT
          "Install with the RPM/DEB layout (opt/InterSpec + usr/share, relative to the prefix) instead of one relocatable app directory"
          OFF )

  # glibc stays dynamic, and so must its libm and librt: their static archives need glibc's static
  #  libc.  TRY_TO_STATIC_LINK makes find_library() prefer `.a` files, which distributions that ship
  #  glibc's static archives (Debian/Ubuntu always do) would then pick for muparserx's
  #  find_library( M_LIBRARY m ) and InterSpecLib's find_library( RT_LIB rt ); so name them up front.
  set( M_LIBRARY "m" CACHE STRING "The C math library; linked dynamically, as glibc is" FORCE )
  set( RT_LIB "rt" CACHE STRING "The POSIX realtime library; linked dynamically, as glibc is" FORCE )
endif( UNIX AND NOT APPLE )

set( BUILD_AS_WX_WIDGETS_APP ON CACHE BOOL "Set to build wxWidget target" )
set( TRY_TO_STATIC_LINK ON CACHE BOOL "Lets statically link everything" )
set( BUILD_AS_LOCAL_SERVER OFF CACHE BOOL "N/A" )
set( USE_OSX_NATIVE_MENU OFF CACHE BOOL "N/A" )
set( USE_SPECRUM_FILE_QUERY_WIDGET ON CACHE BOOL "Enable Spectrum File Query Widget" )
set( USE_BATCH_CLI_TOOLS ON CACHE BOOL "Enables command line batch processing." )
set( USE_BATCH_GUI_TOOLS ON CACHE BOOL "Enables GUI batch processing." )

if( APPLE )
  # Without an explicit deployment target the build picks up whatever SDK
  # version is current (e.g. macOS 26.2), which then refuses to launch on
  # older systems.  Match target/macos/CMakeLists.txt and target the same
  # baseline as the macOS native build (Ventura 13.3, required for the
  # C++20 libc++ features used elsewhere in the project).  Bump if the
  # installed wxWidgets requires a newer macOS.
  set( CMAKE_OSX_DEPLOYMENT_TARGET "13.3" CACHE INTERNAL "macOS deployment target" )
endif()

IF(WIN32)
  add_definitions(-DBOOST_ALL_NO_LIB) #Prevent boost auto-linking, which seems to call in vc141 boost libs instead of vc142
  add_definitions(-D _WIN32_WINNT=0x0A00 -D WINVER=0x0A00 -D _SCL_SECURE_NO_WARNINGS ) #0x0A00==Win10
ENDIF(WIN32)
 

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

if( APPLE )
  set( EXE_TYPE "MACOSX_BUNDLE" )
elseif(WIN32)
  set( EXE_TYPE "WIN32" )
endif( APPLE )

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

  add_definitions( -DwxUSE_RC_MANIFEST=1 -DwxUSE_DPI_AWARE_MANIFEST=2 )
endif()


if( NOT InterSpec_FETCH_DEPENDENCIES )
  # I havent gotten the above to find_package(...) call to actually work yet
  # with wxWidgets I compile with CMake on Windows, so we'll keep compiling
  # as a subdirectory for now... 
  set( wxWidgets_USE_STATIC ON CACHE BOOL "" )
  # `net` is needed for wxTCPServer/wxTCPClient, which is the backend of
  #  wxWidgets IPC (wxServer/wxClient) on Unix. Without it, single-instance
  #  open-file forwarding silently fails on Linux multilib builds.
  #  These four are all the app uses (the Windows deps script doesn't build the others).
  find_package( wxWidgets REQUIRED core base net webview )

#  set(wxBUILD_SHARED OFF CACHE BOOL "")
#  if(WIN32)
#    set(wxUSE_WEBVIEW_EDGE ON CACHE BOOL "")
#    set(wxUSE_WEBVIEW_EDGE_STATIC ON CACHE BOOL "")
#    # TODO: static runtime should be set off of wxInterSpec_USE_MSVC_MultiThreadDLL
#    set(wxBUILD_USE_STATIC_RUNTIME ON CACHE BOOL "")
#  endif(WIN32)

  # We could pre-download the source code add add it, like:
  #add_subdirectory(3rd_party/wxWidgets-3.2.1 EXCLUDE_FROM_ALL)

#  # But for the moment we'll use CMake FetchContent to simplify other build scripts
#  message( "Using FetchContent to retrieve wxWidgets" )
#  include(FetchContent)
#  FetchContent_Declare( wxWidgets
#    GIT_REPOSITORY https://github.com/wxWidgets/wxWidgets.git
#    GIT_TAG        97e99707c5d2271a70cb686720b48dbf34ced496 # release-3.2.1
#    GIT_SHALLOW    ON
#  )

#  FetchContent_GetProperties(wxWidgets)
#  if(NOT wxWidgets_POPULATED)
#    FetchContent_Populate(wxWidgets)
#    message( "wxWidgets_SOURCE_DIR=${wxWidgets_SOURCE_DIR}")
#    message( "wxWidgets_BINARY_DIR=${wxWidgets_BINARY_DIR}")
#    add_subdirectory( ${wxWidgets_SOURCE_DIR} ${wxWidgets_BINARY_DIR} EXCLUDE_FROM_ALL)
#  endif(NOT wxWidgets_POPULATED)
endif( NOT InterSpec_FETCH_DEPENDENCIES )


add_subdirectory( ${CMAKE_CURRENT_SOURCE_DIR}/../.. ${CMAKE_CURRENT_BINARY_DIR}/LibInterSpec )
 
if(WIN32)
  list(APPEND sources
    ../electron/windows/InterSpec.rc
    windows/InterSpec.manifest
  )
endif(WIN32)
 
list(APPEND sources
  InterSpecWxUtils.h
  InterSpecWxUtils.cpp
  InterSpecWxApp.h
  InterSpecWxApp.cpp
  InterSpecWebFrame.h
  InterSpecWebFrame.cpp
  wxMain.cpp
)

if( USE_BATCH_CLI_TOOLS AND UNIX AND NOT APPLE )
  # On Linux the one `interspec` executable also runs the batch commands, as the Electron build's
  #  did (`interspec --batch-peak-fit ...`; see wxMain.cpp), so there is no InterSpec_batch.
  list( APPEND sources ../batch/BatchMain.h ../batch/BatchMain.cpp )
endif()

if( APPLE )
  # Bundle data/, InterSpec_resources/, and Wt resources into InterSpec.app at
  # build time (not just install time) so Xcode "Run" can launch the app
  # without first running `cmake --install`.  Mirrors target/macos/CMakeLists.txt.
  file( GLOB_RECURSE DATA_RES_SOURCES      "${CMAKE_CURRENT_SOURCE_DIR}/../../data/*" )
  file( GLOB_RECURSE INTERSPEC_RES_SOURCES "${CMAKE_CURRENT_SOURCE_DIR}/../../InterSpec_resources/*" )
  file( GLOB_RECURSE WT_RES_SOURCES        "${WT_RESOURCES_DIRECTORY}/*" )

  list( APPEND sources
    ${DATA_RES_SOURCES}
    ${INTERSPEC_RES_SOURCES}
    ${WT_RES_SOURCES}
  )
endif( APPLE )

add_executable(${PROJECT_NAME} ${EXE_TYPE} ${sources})

if( APPLE )
  # Place each globbed resource at the right relative location inside the
  # .app bundle's Contents/Resources directory.
  foreach( RES_FILE ${DATA_RES_SOURCES} )
    file( RELATIVE_PATH RES_PATH "${CMAKE_CURRENT_SOURCE_DIR}/../../data" "${RES_FILE}" )
    get_filename_component( RES_PATH "${RES_PATH}" DIRECTORY )
    set_property( SOURCE "${RES_FILE}"
      PROPERTY MACOSX_PACKAGE_LOCATION "Resources/data/${RES_PATH}" )
    source_group( "Resources/data/${RES_PATH}" FILES "${RES_FILE}" )
  endforeach()

  foreach( RES_FILE ${INTERSPEC_RES_SOURCES} )
    file( RELATIVE_PATH RES_PATH "${CMAKE_CURRENT_SOURCE_DIR}/../../InterSpec_resources" "${RES_FILE}" )
    get_filename_component( RES_PATH "${RES_PATH}" DIRECTORY )
    set_property( SOURCE "${RES_FILE}"
      PROPERTY MACOSX_PACKAGE_LOCATION "Resources/InterSpec_resources/${RES_PATH}" )
    source_group( "Resources/InterSpec_resources/${RES_PATH}" FILES "${RES_FILE}" )
  endforeach()

  foreach( RES_FILE ${WT_RES_SOURCES} )
    file( RELATIVE_PATH RES_PATH "${WT_RESOURCES_DIRECTORY}" "${RES_FILE}" )
    get_filename_component( RES_PATH "${RES_PATH}" DIRECTORY )
    set_property( SOURCE "${RES_FILE}"
      PROPERTY MACOSX_PACKAGE_LOCATION "Resources/resources/${RES_PATH}" )
    source_group( "Resources/resources/${RES_PATH}" FILES "${RES_FILE}" )
  endforeach()

  # Bundle metadata so wxStandardPaths and macOS treat the app consistently.
  # The macOS native build uses gov.sandia.macOS.InterSpec; distinguish the
  # wxWidgets variant so they can coexist on the same system.
  set_target_properties( ${PROJECT_NAME} PROPERTIES
    MACOSX_BUNDLE                              TRUE
    MACOSX_BUNDLE_BUNDLE_NAME                  "InterSpec"
    MACOSX_BUNDLE_GUI_IDENTIFIER               "gov.sandia.wxWidgets.InterSpec"
    MACOSX_BUNDLE_BUNDLE_VERSION               "${INTERSPEC_VERSION}"
    MACOSX_BUNDLE_SHORT_VERSION_STRING         "${INTERSPEC_VERSION}"
    MACOSX_BUNDLE_INFO_STRING                  "InterSpec - Sandia National Laboratories"
    MACOSX_BUNDLE_COPYRIGHT                    "© Sandia National Laboratories"
  )
endif( APPLE )


if( USE_BATCH_CLI_TOOLS AND (WIN32 OR APPLE) )
  add_subdirectory( ${CMAKE_CURRENT_SOURCE_DIR}/../batch InterSpec_batch )
  add_dependencies( ${PROJECT_NAME} InterSpec_batch )

  # Post-build command to copy the DLL to the executable directory
  # (we build LibInterSpec as a static library if NOT using batch
  #  tools, but a shared library if including batch tools)
  if(WIN32)
    add_custom_command(TARGET ${PROJECT_NAME} POST_BUILD
      COMMAND ${CMAKE_COMMAND} -E copy_if_different
      $<TARGET_FILE:InterSpecLib>
      $<TARGET_FILE_DIR:${PROJECT_NAME}>)
  endif(WIN32)

  if(APPLE)
    # Copy the InterSpec dylib into InterSpec.app/Contents/Frameworks/ so the
    # bundle is self-contained and runnable from anywhere (not dependent on
    # the build-tree rpath).  The rpath is set on the executable below.
    add_custom_command(TARGET ${PROJECT_NAME} POST_BUILD
      COMMAND ${CMAKE_COMMAND} -E make_directory
        $<TARGET_BUNDLE_DIR:${PROJECT_NAME}>/Contents/Frameworks
      COMMAND ${CMAKE_COMMAND} -E copy_if_different
        $<TARGET_FILE:InterSpecLib>
        $<TARGET_BUNDLE_DIR:${PROJECT_NAME}>/Contents/Frameworks/
    )

    # InterSpecLib is built with install_name @rpath/InterSpec.dylib, so the
    # executable just needs an LC_RPATH entry pointing at Contents/Frameworks.
    # BUILD_WITH_INSTALL_RPATH bakes the install rpath into the binary at
    # link time so launching from the build tree works the same as launching
    # from /Applications.
    set_target_properties( ${PROJECT_NAME} PROPERTIES
      INSTALL_RPATH "@executable_path/../Frameworks"
      BUILD_WITH_INSTALL_RPATH 1
    )
  endif(APPLE)
endif( USE_BATCH_CLI_TOOLS AND (WIN32 OR APPLE) )

if( InterSpec_FETCH_DEPENDENCIES )
  target_link_libraries(${PROJECT_NAME} PUBLIC wx::core wx::base wx::net wx::webview ${wxWidgets_LIBRARIES} )
else( InterSpec_FETCH_DEPENDENCIES )
  # Not sure what wxWidgets_USE_FILE actually buys us 
  include( ${wxWidgets_USE_FILE} )

  # Not sure wx::core, wx::base, etc wont work in this case
  if( APPLE )
    # macOS needs wx::net, I am guessing for wxSingleInstanceChecker
    target_link_libraries(${PROJECT_NAME} PUBLIC ${wxWidgets_LIBRARIES} "-lwx_baseu_net-3.2")
  else( APPLE )
      target_link_libraries(${PROJECT_NAME} PUBLIC ${wxWidgets_LIBRARIES})
  endif( APPLE )
  target_include_directories( ${PROJECT_NAME} PUBLIC ${wxWidgets_INCLUDE_DIRS} )

  # We need to let the linker know where to find WebView2LoaderStatic.lib
  # TODO: use find file to find this better - for the moment we'll just assume we copied this file to the root lib directory
  target_link_directories( ${PROJECT_NAME} PUBLIC "${wxWidgets_ROOT_DIR}/lib" )
endif( InterSpec_FETCH_DEPENDENCIES )

target_link_libraries(${PROJECT_NAME} PUBLIC ${CMAKE_JS_LIB} InterSpecLib )
set_target_properties(${PROJECT_NAME} PROPERTIES OUTPUT_NAME "InterSpec")

if( UNIX AND NOT APPLE )
  # InterSpecWebFrame calls GTK directly, to hand window moves to the window manager.
  find_package( PkgConfig REQUIRED )
  pkg_check_modules( GTK3 REQUIRED IMPORTED_TARGET gtk+-3.0 )
  target_link_libraries( ${PROJECT_NAME} PRIVATE PkgConfig::GTK3 )

  # Keep the statically linked libraries' symbols out of the dynamic symbol table, and don't
  #  record a dependency on shared libraries nothing uses (Fedora's linker doesn't default to it).
  #  libstdc++ stays a shared library - see target/electron/linux/check_elf_compat.py.
  target_link_options( ${PROJECT_NAME} PRIVATE "LINKER:--exclude-libs,ALL" "LINKER:--as-needed" )

  # Same executable name, app id and install location as the Electron build had on Linux, so this
  #  build replaces it (desktop entry, file associations, `interspec` on the PATH).
  set_target_properties( ${PROJECT_NAME} PROPERTIES OUTPUT_NAME "interspec" )
endif( UNIX AND NOT APPLE )

# Turn off "note: The practice of declaring the Bind placeholders (_1, _2, ...) in the global namespace is deprecated...."
# warnings (these come from Wt I think, not our code)
SET(CMAKE_CXX_FLAGS  "${CMAKE_CXX_FLAGS} -D BOOST_BIND_GLOBAL_PLACEHOLDERS")

set(CMAKE_SKIP_INSTALL_ALL_DEPENDENCY true)


if( APPLE )
  # TODO: for macOS
  #  - Create proper Info.plist
  #  - App icon doesnt seem to actually be set correctly
  #  - Need to have CMake "package" target be dependant on the ${PROJECT_NAME} executable
  #  - Remove the top os titlebar
  
  
  set( CPACK_GENERATOR "ZIP;DragNDrop" )
  set( CPACK_BINARY_ZIP ON )
  set( CPACK_BINARY_DRAGNDROP ON )
  
  set( CPACK_BUNDLE_NAME "InterSpec.app" )
  set( CPACK_BUNDLE_ICON "${CMAKE_CURRENT_SOURCE_DIR}/../osx/InterSpec.icns" )
  set( CPACK_BUNDLE_PLIST "${CMAKE_CURRENT_SOURCE_DIR}/../osx/build_xcode//CMakeFiles/InterSpecApp.dir/Info.plist" )

  set( RESOURCE_DEST_DIR "InterSpec.app/Contents/Resources" )

  install(TARGETS ${PROJECT_NAME}
    BUNDLE DESTINATION . COMPONENT Runtime
    RUNTIME DESTINATION bin COMPONENT Runtime
  )
elseif( WIN32 )
  set( RESOURCE_DEST_DIR "bin/.." )
  
  set(CPACK_BINARY_ZIP ON)
  set(CPACK_BINARY_NSIS OFF)
  set(CPACK_SOURCE_ZIP ON)
  set(CPACK_SOURCE_TGZ ON) #linux

  # We get an error if the destination is empty, or just ".", but the following seems to work
  install( TARGETS ${PROJECT_NAME} RUNTIME DESTINATION "bin/.." )

  if( USE_BATCH_CLI_TOOLS AND WIN32 )
    # The CMakeLists.txt for InterSpec_batch will take care of installing that exe,
    #  but we still need to copy over the InterSpec shared lib, since no install target 
    #  is defined for it.
    install( TARGETS InterSpecLib RUNTIME DESTINATION "bin/.." )
  endif( USE_BATCH_CLI_TOOLS AND WIN32 )
else()
  # Linux: everything in one app directory - `interspec` with data/, InterSpec_resources/, etc.
  #  beside it (it finds them relative to itself), plus a share/ tree with the desktop entry,
  #  icons, MIME types and AppStream metadata.  The portable layout is the app directory itself
  #  (the tar.gz and AppImage; install-desktop-integration.sh registers it for the user); the
  #  package layout puts it at /opt/InterSpec with the share/ tree in /usr/share.
  if( INTERSPEC_LINUX_PACKAGE_LAYOUT )
    set( RESOURCE_DEST_DIR "opt/InterSpec" )
    set( LINUX_SHARE_DEST_DIR "usr/share" )
    set( INTERSPEC_DESKTOP_EXEC "/opt/InterSpec/interspec" )
  else()
    set( RESOURCE_DEST_DIR "." )
    set( LINUX_SHARE_DEST_DIR "share" )
    set( INTERSPEC_DESKTOP_EXEC "interspec" )
  endif()

  install( TARGETS ${PROJECT_NAME} RUNTIME DESTINATION "${RESOURCE_DEST_DIR}" )

  set( LINUX_ASSETS_DIR "${CMAKE_CURRENT_SOURCE_DIR}/linux" )
  set( ELECTRON_LINUX_DIR "${CMAKE_CURRENT_SOURCE_DIR}/../electron/linux" )

  configure_file( "${LINUX_ASSETS_DIR}/interspec.desktop.in" "${CMAKE_CURRENT_BINARY_DIR}/interspec.desktop" @ONLY )
  install( FILES "${CMAKE_CURRENT_BINARY_DIR}/interspec.desktop" DESTINATION "${LINUX_SHARE_DEST_DIR}/applications" )

  foreach( ICON_SIZE 16 32 48 64 128 256 512 )
    install( FILES "${ELECTRON_LINUX_DIR}/icons/${ICON_SIZE}x${ICON_SIZE}.png"
             DESTINATION "${LINUX_SHARE_DEST_DIR}/icons/hicolor/${ICON_SIZE}x${ICON_SIZE}/apps"
             RENAME "interspec.png" )
  endforeach()

  install( FILES "${ELECTRON_LINUX_DIR}/gov.sandia.InterSpec.xml" DESTINATION "${LINUX_SHARE_DEST_DIR}/mime/packages" )
  install( FILES "${ELECTRON_LINUX_DIR}/gov.sandia.InterSpec.metainfo.xml" DESTINATION "${LINUX_SHARE_DEST_DIR}/metainfo" )

  if( NOT INTERSPEC_LINUX_PACKAGE_LAYOUT )
    install( PROGRAMS "${LINUX_ASSETS_DIR}/install-desktop-integration.sh"
                      "${LINUX_ASSETS_DIR}/uninstall-desktop-integration.sh"
             DESTINATION "${RESOURCE_DEST_DIR}" )
  endif()
endif( APPLE )


install(
  DIRECTORY
    ${CMAKE_CURRENT_SOURCE_DIR}/../../InterSpec_resources
    ${CMAKE_CURRENT_SOURCE_DIR}/../../data
    ${CMAKE_CURRENT_SOURCE_DIR}/../../example_spectra
    ${WT_RESOURCES_DIRECTORY}
  DESTINATION
    ${RESOURCE_DEST_DIR}
)

install(
  FILES
    ${CMAKE_CURRENT_SOURCE_DIR}/../../LICENSE.txt
    ${CMAKE_CURRENT_SOURCE_DIR}/../../NOTICE.html
  DESTINATION
    ${RESOURCE_DEST_DIR}
)

install(
  FILES
    ${CMAKE_CURRENT_SOURCE_DIR}/../../external_libs/SpecUtils/d3_resources/d3.v3.min.js
    ${CMAKE_CURRENT_SOURCE_DIR}/../../external_libs/SpecUtils/d3_resources/SpectrumChartD3.css
    ${CMAKE_CURRENT_SOURCE_DIR}/../../external_libs/SpecUtils/d3_resources/SpectrumChartD3.js
  DESTINATION
    "${RESOURCE_DEST_DIR}/InterSpec_resources"
)

install(
  FILES
    ${CMAKE_CURRENT_SOURCE_DIR}/../../external_libs/SandiaDecay/sandia.decay.min.xml
  DESTINATION
    "${RESOURCE_DEST_DIR}/data"
  RENAME
    "sandia.decay.xml"
)


# Remove developer artifacts that end up in the install prefix but are of no use to someone
#  running InterSpec - roughly 21 MB of them in a Windows package.
#  - include/ and lib/ come from the vendored VoigtDistribution and friends, which declare their
#    own install() rules for headers, static libraries and CMake package files.  Those rules run
#    because the projects are pulled in by the add_subdirectory() near the top of this file, and
#    they inherit this project's install prefix.
#  - bin/ is left behind empty by the `RUNTIME DESTINATION "bin/.."` workaround above: the path
#    resolves to the prefix root, but CMake still creates `bin` on the way.
#
# This has to run after those subprojects install, which it does: CMake emits install rules in
#  the order the commands appear, and the add_subdirectory() calls are far above this point.
#
# Not done on Linux, where the prefix may well be shared (e.g. a system-packages build installed to
#  ~/.local); nothing else installs there anyway since VoigtDistribution only declares its install
#  rules when it is the top-level project.
if( APPLE )
  # `bin` is a real destination on macOS (see the RUNTIME DESTINATION above), so leave it alone.
  install( CODE [[
    file( REMOVE_RECURSE "${CMAKE_INSTALL_PREFIX}/include" "${CMAKE_INSTALL_PREFIX}/lib" )
  ]] )
elseif( WIN32 )
  install( CODE [[
    file( REMOVE_RECURSE "${CMAKE_INSTALL_PREFIX}/include"
                         "${CMAKE_INSTALL_PREFIX}/lib"
                         "${CMAKE_INSTALL_PREFIX}/bin" )
  ]] )
endif( APPLE )


set(CPACK_PACKAGE_NAME "InterSpec")
set(CPACK_PACKAGE_VENDOR "Sandia National Laboratories")
set(CPACK_PACKAGE_DESCRIPTION_SUMMARY
    "InterSpec assists in analyzing spectral nuclear radiation data, using a peak-based methodology.")
set(CPACK_PACKAGE_VERSION "${INTERSPEC_VERSION}")
#set(CPACK_PACKAGE_VERSION_MAJOR "1")
#set(CPACK_PACKAGE_VERSION_MINOR "0")
#set(CPACK_PACKAGE_VERSION_PATCH "0")
#CPACK_INSTALL_PREFIX
#set(CPACK_PACKAGE_INSTALL_DIRECTORY "release_builds/InterSpec-${CMAKE_SYSTEM_NAME}-x64")

if( UNIX AND NOT APPLE )
  include( "${CMAKE_CURRENT_SOURCE_DIR}/linux/LinuxPackaging.cmake" )
endif()


include(CPack)
