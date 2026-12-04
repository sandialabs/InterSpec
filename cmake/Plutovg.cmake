# The "Plutovg" raster backend (INTERSPEC_RASTER_BACKEND): server-side PNG/JPEG chart images drawn
#  with plutovg (MIT; plain C, no dependencies), using DejaVu Sans (Bitstream Vera license) compiled
#  into the library.  Only the stdio MCP server uses this by default; desktop builds draw with the
#  platform's graphics library, or have the browser rasterize SVG, so they do not carry plutovg.
#
# Included from the top-level CMakeLists.txt before InterSpecLib is defined; it appends to `sources`
#  and `headers`, and the caller links `plutovg::plutovg` to InterSpecLib.

include( FetchContent )
FetchContent_Declare( plutovg
  GIT_REPOSITORY https://github.com/sammycage/plutovg.git
  GIT_TAG        bbd91f0d06a71491691b36330f29dffa4af87ccf  # v1.3.3
)
FetchContent_Declare( dejavu_fonts
  URL      https://github.com/dejavu-fonts/dejavu-fonts/releases/download/version_2_37/dejavu-fonts-ttf-2.37.zip
  URL_HASH SHA256=7576310b219e04159d35ff61dd4a4ec4cdba4f35c00e002a136f00e96a908b0a
  DOWNLOAD_EXTRACT_TIMESTAMP TRUE
)

# plutovg is always compiled into InterSpecLib, whatever the rest of the build does.
set( _interspec_prev_build_shared_libs ${BUILD_SHARED_LIBS} )
set( BUILD_SHARED_LIBS OFF )
set( PLUTOVG_BUILD_EXAMPLES OFF CACHE BOOL "" FORCE )
FetchContent_MakeAvailable( plutovg dejavu_fonts )
set( BUILD_SHARED_LIBS ${_interspec_prev_build_shared_libs} )
unset( _interspec_prev_build_shared_libs )

set( INTERSPEC_EMBEDDED_FONT_CPP "${CMAKE_BINARY_DIR}/EmbeddedFont.cpp" )
add_custom_command(
  OUTPUT  "${INTERSPEC_EMBEDDED_FONT_CPP}"
  COMMAND ${CMAKE_COMMAND} -DINPUT_FILE=${dejavu_fonts_SOURCE_DIR}/ttf/DejaVuSans.ttf
                           -DOUTPUT_FILE=${INTERSPEC_EMBEDDED_FONT_CPP} -DSYMBOL=g_embedded_font_ttf
                           -P ${CMAKE_CURRENT_LIST_DIR}/embed_file.cmake
  DEPENDS "${dejavu_fonts_SOURCE_DIR}/ttf/DejaVuSans.ttf" "${CMAKE_CURRENT_LIST_DIR}/embed_file.cmake"
  COMMENT "Embedding DejaVuSans.ttf"
)

list( APPEND sources src/PlutoPaintDevice.cpp "${INTERSPEC_EMBEDDED_FONT_CPP}" )
list( APPEND headers InterSpec/PlutoPaintDevice.h )
