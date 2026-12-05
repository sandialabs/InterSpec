#!/bin/sh

# Exit immediately if a command exits with a non-zero status
set -e

# Check the number of arguments
if [ "$#" -lt 2 ] || [ "$#" -gt 3 ]; then
    echo "Usage: $0 <interspec_src_dir> <working_directory> [<install_directory>]"
    exit 1
fi

# Set proxy, if you need it
#export http_proxy=http://proxy.sandia.gov:80
#export https_proxy=http://proxy.sandia.gov:80

# Everything this script needs is either a POSIX basic (sh, curl, tar, gzip, awk, sha256sum) or a
#  build tool (a C/C++ compiler, make, cmake, git).  Every archive downloaded is a gzipped tarball
#  and Eigen/Ceres come from git, so nothing here needs `unzip` - which is what lets the manylinux
#  CI container run this without installing a single package.
#
# On Alpine linux, you need at least the following packages
# apk add --no-cache alpine-sdk cmake linux-headers curl git

# If you need to insecurely bypass proxy or something, you can have curl not check the ssl certificate (not recommended)
curl_extra_args=""
# curl_extra_args="--insecure"


_working_dir_arg=$2
_install_dir_arg=$3
# Default to however many cores the build machine has, but stay overridable so it can be dialed
#  back (or up, where nproc under-reports), e.g. `_ncore=16 ./dep_build_linux.sh ...`
_ncore=${_ncore:-$(nproc 2>/dev/null || echo 4)}

if [ ! -d "$1" ]; then
  echo "The first argument (InterSpec source code directory '$1') is not a valid directory."
  exit 1
fi

# Get absolute path for interspec_src_dir
# Assumes $1 is an existing directory due to the check above
interspec_src=$(cd "$1" && pwd)
if [ $? -ne 0 ] || [ -z "$interspec_src" ]; then
    echo "Error: Failed to resolve absolute path for InterSpec source directory '$1'."
    exit 1
fi

PATCH_DIR="${interspec_src}/target/dep_build/patches/"
if [ ! -d "${PATCH_DIR}" ]; then
  echo "The InterSpec patch directory at '${PATCH_DIR}' is invalid."
  exit 1
fi

# Use working_directory argument for initial path
working_directory="$_working_dir_arg"

# Create the working directory if it doesn't exist
if [ ! -d "$working_directory" ]; then
    mkdir -p "$working_directory"
    if [ $? -ne 0 ]; then
        echo "Error: Failed to create working directory '$working_directory'."
        exit 1
    fi
    echo "Created working directory: $working_directory"
else
    echo "Working directory already exists: $working_directory"
fi

# Handle install_directory: if not provided, use working_directory/install
if [ -z "$_install_dir_arg" ]; then
    install_directory="${working_directory}/install"
    echo "Install directory not specified, using default: '$install_directory'"
else
    install_directory="$_install_dir_arg"
fi

# Create the install directory if it doesn't exist
if [ ! -d "$install_directory" ]; then
    mkdir -p "$install_directory"
    if [ $? -ne 0 ]; then
        echo "Error: Failed to create install directory '$install_directory'."
        exit 1
    fi
    echo "Created install directory: $install_directory"
else
    echo "Install directory already exists: $install_directory"
fi

# Get absolute paths for working_directory and install_directory
# These directories should exist at this point
_orig_wd="$working_directory"
working_directory=$(cd "$working_directory" && pwd)
if [ $? -ne 0 ] || [ -z "$working_directory" ]; then
    echo "Error: Failed to resolve absolute path for working directory '$_orig_wd'."
    exit 1
fi

_orig_id="$install_directory"
install_directory=$(cd "$install_directory" && pwd)
if [ $? -ne 0 ] || [ -z "$install_directory" ]; then
    echo "Error: Failed to resolve absolute path for install directory '$_orig_id'."
    exit 1
fi


# Output the assigned variables
echo "InterSpec Source Directory: $interspec_src"
echo "Working Directory: $working_directory"
echo "Install Directory: $install_directory"


# git patching will fail if our working directory is a sub-directory of the InterSpec source code
case "$working_directory" in
  "$interspec_src"*) # Check if working_directory starts with interspec_src
    echo "The working directory (second argument) must not be a subdirectory of the InterSpec source directory (first argument)."
    exit 1
    ;;
esac

export MY_WT_PREFIX="$install_directory"

# CMake 4.0 made `cmake_minimum_required` below 3.5 a hard error.  Wt itself asks for 3.13, but
#  zlib and Ceres ask for less, so raise the floor for every sub-build here rather than patching
#  each dependency.  The variable is new in CMake 3.31 and ignored
#  before that.  The top-level InterSpec CMakeLists.txt does the same thing for its own build.
export CMAKE_POLICY_VERSION_MINIMUM=3.5

# HTTPS for Wt::Http::Client, which is the USE_NATIVE_HTTP_CLIENT transport of the MCP agent server
#  container (it uses it for all LLM calls).  Other Linux builds use libcurl instead, loaded at run
#  time, so they need only libcurl's headers to build (e.g., libcurl-devel or libcurl4-openssl-dev)
#  and not this; without those headers they fall back to Wt::Http::Client.  With WT_ENABLE_SSL=ON, Wt is built against the
#  OpenSSL development files of the build system (e.g. Debian's libssl-dev), and InterSpec's
#  CMakeLists.txt links that OpenSSL when it sees WT_WITH_SSL in Wt's WConfig.h.  The resulting
#  binary needs the same OpenSSL at run time - fine for a container image, which pins its
#  distribution.  Default OFF so no existing build changes behaviour.
#
# TODO: for a portable binary (e.g., the manylinux build), build a static OpenSSL into the prefix
#  instead; Wt 4 needs no source patching for that, just OPENSSL_ROOT_DIR pointed at the prefix.
WT_ENABLE_SSL=${WT_ENABLE_SSL:-OFF}
echo "WT_ENABLE_SSL: ${WT_ENABLE_SSL}"

# Wt looks for OpenSSL only under its SSL_PREFIX, which defaults to CMAKE_PREFIX_PATH (this prefix);
#  an empty SSL_PREFIX lets CMake's FindOpenSSL search the system (including Debian's multiarch
#  library directories).  Set WT_SSL_PREFIX to use an OpenSSL installed somewhere else.
_wt_ssl_args=""
if [ "${WT_ENABLE_SSL}" = "ON" ]; then
  _wt_ssl_args="-DSSL_PREFIX=${WT_SSL_PREFIX:-}"
fi

# A `wt.installed` sentinel from an earlier run without SSL makes the Wt block below a no-op, so the
#  prefix would silently keep a Wt without https; refuse rather than guess.
if [ "${WT_ENABLE_SSL}" = "ON" ] && [ -f "${working_directory}/wt.installed" ]; then
  if [ ! -f "${MY_WT_PREFIX}/include/Wt/WConfig.h" ] \
     || ! grep -q "^#define WT_WITH_SSL" "${MY_WT_PREFIX}/include/Wt/WConfig.h"; then
    echo ""
    echo "ERROR: WT_ENABLE_SSL=ON, but this working directory already has a Wt built WITHOUT SSL."
    echo "       Wt will not be rebuilt while its sentinel exists.  Remove these and re-run:"
    echo "         rm ${working_directory}/wt.installed"
    echo "         rm -rf ${working_directory}/wt-4.15.0"
    echo ""
    exit 1
  fi
fi


# Define a function to download a file and check its hash
download_file() {
  _file_url="$1"
  _file_name="$2"
  _expected_sha256="$3"
  _downloaded_sha256="" # Initialize

  if [ -f "$_file_name" ]; then
    echo "File '$_file_name' already exists. Skipping download."
  else
    # --retry/--retry-connrefused because these are the only network steps in the whole build and
    #  a transient failure otherwise fails CI.  --fail so an HTTP error page is not silently saved
    #  as the "archive" (the sha256 check would catch it, but the error message would be useless).
    curl ${curl_extra_args} -fL --retry 5 --retry-delay 5 --retry-connrefused \
         --connect-timeout 30 "$_file_url" --output "$_file_name"
  fi

  # Ensure sha256sum is available (external dependency)
  if ! command -v sha256sum > /dev/null; then
    echo "Error: sha256sum command not found. Please install it."
    exit 1
  fi
  _downloaded_sha256=$(sha256sum "$_file_name" | awk '{ print $1 }')

  if [ "$_downloaded_sha256" != "$_expected_sha256" ]; then
    echo "Error: SHA-256 hash mismatch for '$_file_name'."
    echo "Expected: $_expected_sha256"
    echo "Got: $_downloaded_sha256"
    exit 1
  else
    echo "SHA-256 hash verified for '$_file_name'."
  fi
}


# Change to the working directory
cd "$working_directory"
if [ $? -ne 0 ]; then
    echo "Error: Failed to change to working directory '$working_directory'."
    exit 1
fi


## Build boost
if [ -f "${working_directory}/boost.installed" ]; then
    echo "Boost already installed (as indicated by existence of boost.installed file) - skipping."
else
  # Use the .tar.gz rather than the .zip: it needs no `unzip`, is a smaller download, and is the
  #  Unix-flavoured archive (the .zip is the Windows one, with CRLF line endings - which
  #  ./bootstrap.sh below does not appreciate).  Hashes are the ones published alongside the
  #  release, e.g. https://archives.boost.io/release/1.84.0/source/boost_1_84_0.tar.gz.json
  #  archives.boost.io rather than sourceforge: sourceforge bounces through two redirects to a
  #  randomly chosen mirror, and when that mirror is unhealthy curl just stalls and exits 7 -
  #  observed while testing this script.  archives.boost.io is Boost's own archive and serves the
  #  file directly, with no redirect and no mirror roulette.
  _file_url="https://archives.boost.io/release/1.84.0/source/boost_1_84_0.tar.gz"
  _file_name="boost_1_84_0.tar.gz"
  _expected_sha256="a5800f405508f5df8114558ca9855d2640a2de8f0445f051fa1c7c3383045724"
  _src_dir="boost_1_84_0"
  #
  # Wt fails to compile against boost 1.85, but you just need to modify:
  #  - wt-3.7.1/src/web/FileUtils.C to include boost/filesystem.hpp
  #  - wt-3.7.1/src/http/Configuration.h to change `bool hasSslPasswordCallback()` to be { return !sslPasswordCallback_.empty(); }
  #_file_url="https://archives.boost.io/release/1.85.0/source/boost_1_85_0.tar.gz"
  #_file_name="boost_1_85_0.tar.gz"
  #_expected_sha256="be0d91732d5b0cc6fbb275c7939974457e79b54d6f07ce2e3dfdd68bef883b0b"
  #_src_dir="boost_1_85_0"

  download_file "${_file_url}" "${_file_name}" "${_expected_sha256}"

  # untar and change into resulting directory
  if [ -d "${_src_dir}" ]; then
    echo "Boost already un-tarred, not doing again."
  else
    tar -xzf "${_file_name}" # tar is an external dependency
  fi

  cd "${_src_dir}"

  if [ -e "${working_directory}/boost.built" ]; then
    echo "Boost already built - not rebuilding."
  else
    if [ -e "b2" ]; then
      echo "Boost bootstrap looks to be done - not doing again"
    else
      # build the b2 executable
      ./bootstrap.sh --prefix="${MY_WT_PREFIX}" --without-icu
    fi # if b2 already built / else

    # No ICU: b2 otherwise builds Boost.Regex and Boost.Locale against any system ICU it finds (the
    #  WebKitGTK dev packages the wx build images need pull it in), and their CMake configs then link
    #  libicu*.so - whose soname changes with every ICU release, so the binary would only run on
    #  the distro version it was built on.
    # Boost.Log and Boost.Wave aren't used; see README.md ("Boost libraries") for others that aren't.
    ./b2 -j${_ncore} --without-python --without-log --without-wave --disable-icu boost.locale.icu=off -q cxxflags="-std=c++20 -fPIC -fvisibility=default" linkflags="-std=c++20 -fPIC -fvisibility=default" cflags=-fPIC link=static variant=release threading=multi --build-dir=linux_build --prefix="${MY_WT_PREFIX}" -a install

    touch "${working_directory}/boost.built"
  fi

  touch "${working_directory}/boost.installed"
fi #if boost.installed exists / else


cd "${working_directory}"


## Build zlib 1.3.2
if [ -f "${working_directory}/zlib.installed" ]; then
    echo "zlib already installed (as indicated by existence of zlib.installed file) - skipping."
else
  _src_dir="zlib-1.3.2"
  # zlib version 1.3.2
  _git_hash="da607da739fa6047df13e66a2af6b8bec7c2a498"

  if [ -d "${_src_dir}" ]; then
    echo "zlib cloned - not doing it again."
    cd "${_src_dir}"
  else
    git clone --recursive https://github.com/madler/zlib.git --branch master --single-branch --depth 1 "${_src_dir}"
    cd "${_src_dir}"
    git fetch --depth 1 origin ${_git_hash}
    git checkout ${_git_hash}
    git submodule update --init --recursive
  fi

  if [ -d build ]; then
    rm -r build
    echo "Deleted previous zlib build directory."
  fi

  mkdir build
  cd build

  # CMAKE_INSTALL_LIBDIR=lib is set on every CMake sub-build here so the whole prefix keeps one
  #  layout.  boost's b2 and Wt always install into `lib`, but any dependency using GNUInstallDirs
  #  would pick `lib64` on a RHEL-family distro, and two places assume `lib`: the
  #  `rm -f .../lib/libz.so*` below, and cmake/FindWt.cmake's `HINTS ${Wt_INCLUDE_DIR}/../lib`.
  #  (zlib 1.3.1 has its own INSTALL_LIB_DIR that already defaults to lib, so here it is belt and
  #  braces; for abseil and Ceres it is doing real work.)
  cmake -DCMAKE_BUILD_TYPE=Release -DZLIB_BUILD_EXAMPLES=OFF -DCMAKE_POSITION_INDEPENDENT_CODE=ON -DCMAKE_INSTALL_LIBDIR=lib -DCMAKE_INSTALL_PREFIX="${MY_WT_PREFIX}" .. # cmake is an external dependency
  make -j${_ncore} install # make is an external dependency
  rm -rf ./*
  rm -f "${MY_WT_PREFIX}/lib/libz.so"
  rm -f "${MY_WT_PREFIX}/lib/libz.so.1"
  rm -f "${MY_WT_PREFIX}/lib/libz.so.1.3.2"

  touch "${working_directory}/zlib.installed"
fi #if zlib.installed exists / else


cd "${working_directory}"


## Build Wt 4.15.0
if [ -f "${working_directory}/wt.installed" ]; then
    echo "Wt already installed (as indicated by existence of wt.installed file) - skipping."
else
  _src_dir="wt-4.15.0"
  _git_hash="43a1b94e827196ae47a0bdc3ecd3c19f0a89c919"

  if [ -d "${_src_dir}" ]; then
    echo "Wt cloned - not doing it again."
    cd "${_src_dir}"
  else
    git clone --recursive https://github.com/emweb/wt.git --branch master --single-branch --depth 1 "${_src_dir}"
    cd "${_src_dir}"
    git fetch --depth 1 origin ${_git_hash}
    git checkout ${_git_hash}
    git submodule update --init --recursive
  fi

  if [ -d build ]; then
    rm -r build
    echo "Deleted previous Wt build directory."
  fi

  mkdir build
  cd build

  # Force Wt to use its bundled Howard Hinnant date library for time-zone support;
  # std::chrono tzdb availability varies across libstdc++/libc++ versions and host tzdata,
  # so we standardize on the bundled implementation across all platforms.
  cmake -DCMAKE_BUILD_TYPE=Release -DCMAKE_PREFIX_PATH="${MY_WT_PREFIX}" -DCMAKE_POSITION_INDEPENDENT_CODE=ON -DBoost_INCLUDE_DIR="${MY_WT_PREFIX}/include" -DBOOST_PREFIX="${MY_WT_PREFIX}" -DSHARED_LIBS=OFF -DCMAKE_INSTALL_PREFIX="${MY_WT_PREFIX}" -DENABLE_HARU=OFF -DENABLE_SSL=${WT_ENABLE_SSL} ${_wt_ssl_args} -DCONNECTOR_FCGI=OFF -DBUILD_EXAMPLES=OFF -DBUILD_TESTS=OFF -DENABLE_MYSQL=OFF -DENABLE_POSTGRES=OFF -DENABLE_PANGO=OFF -DENABLE_FIREBIRD=OFF -DENABLE_MSSQLSERVER=OFF -DENABLE_OPENGL=ON -DENABLE_QT4=OFF -DENABLE_QT5=OFF -DENABLE_QT6=OFF -DENABLE_LIBWTTEST=ON -DENABLE_SAML=OFF -DENABLE_UNWIND=OFF -DHTTP_WITH_ZLIB=OFF -DCMAKE_CXX_STANDARD=20 -DWT_CPP20_DATE_TZ_IMPLEMENTATION=date -DCONFIGURATION=data/config/wt_config_web.xml -DWTHTTP_CONFIGURATION=data/config/wthttpd -DCONFIGDIR="${MY_WT_PREFIX}/etc/wt" -S ..
  cmake --build . --config Release --target install --parallel ${_ncore}

  # Wt quietly builds without SSL if it can not find OpenSSL; that must not pass unnoticed.
  if [ "${WT_ENABLE_SSL}" = "ON" ] && ! grep -q "^#define WT_WITH_SSL" "${MY_WT_PREFIX}/include/Wt/WConfig.h"; then
    echo "ERROR: WT_ENABLE_SSL=ON, but Wt was built without SSL (OpenSSL not found; see WT_SSL_PREFIX)."
    exit 1
  fi

  touch "${working_directory}/wt.installed"
fi #if wt.installed exists / else


cd "${working_directory}"


## Install Eigen
if [ -f "${working_directory}/Eigen.installed" ]; then
    echo "Eigen already installed (as indicated by existance of Eigen.installed file) - skipping."
else
  # Build Eigen, which is required by ceres-solver, and used a few other places
  # in InterSpec if its available

  _src_dir="eigen-5.x"
  # Get version 5.0.1 (minimizing how much history we download)
  _git_hash="bc3b39870ecb690a623a3f49149a358b95c5781d"

  if [ -d "${_src_dir}" ]; then
    echo "Eigen cloned - not doing it again."
    cd "${_src_dir}"
  else
    git clone --recursive https://gitlab.com/libeigen/eigen.git --branch master --single-branch --depth 1 "${_src_dir}"
    cd "${_src_dir}"
    git fetch --depth 1 origin ${_git_hash}
    git checkout ${_git_hash}
    git submodule update --init --recursive
  fi

  if [ -d build ]; then
    rm -r build
    echo "Deleted previous Eigen build directory."
  fi

  mkdir build
  cd build

  cmake -DCMAKE_INSTALL_PREFIX="${MY_WT_PREFIX}" -DCMAKE_BUILD_TYPE=Release -DCMAKE_POSITION_INDEPENDENT_CODE=ON -DCMAKE_INSTALL_LIBDIR=lib -DEIGEN_MPL2_ONLY=1 -DEIGEN_BUILD_SHARED_LIBS=OFF -DEIGEN_BUILD_DOC=OFF -DEIGEN_BUILD_TESTING=OFF ..
  cmake --build . --config Release --target install --parallel ${_ncore}

  touch "${working_directory}/Eigen.installed"
fi #if Eigen.installed exists / else


cd "${working_directory}"

## Build Abseil
if [ -f "${working_directory}/abseil.installed" ]; then
    echo "Abseil already installed (as indicated by existence of abseil.installed file) - skipping."
else
  # Abseil is required by ceres-solver.
  # Using LTS 20260107.1
  _src_dir="abseil-cpp"
  _git_hash="255c84dadd029fd8ad25c5efb5933e47beaa00c7"

  if [ -d "${_src_dir}" ]; then
    echo "Abseil cloned - not doing it again."
    cd "${_src_dir}"
  else
    git clone --recursive https://github.com/abseil/abseil-cpp.git --branch master --single-branch --depth 1 "${_src_dir}"
    cd "${_src_dir}"
    git fetch --depth 1 origin ${_git_hash}
    git checkout ${_git_hash}
    git submodule update --init --recursive
  fi

  if [ -d build ]; then
    rm -r build
    echo "Deleted previous Abseil build directory."
  fi

  mkdir build
  cd build

  cmake -DCMAKE_INSTALL_PREFIX="${MY_WT_PREFIX}" -DCMAKE_BUILD_TYPE=Release -DCMAKE_POSITION_INDEPENDENT_CODE=ON -DCMAKE_INSTALL_LIBDIR=lib -DABSL_BUILD_TESTING=OFF -DABSL_USE_GOOGLETEST_HEAD=OFF -DCMAKE_CXX_STANDARD=20 -DBUILD_SHARED_LIBS=OFF ..
  cmake --build . --config Release --target install --parallel ${_ncore}

  touch "${working_directory}/abseil.installed"
fi #if abseil.installed exists / else


cd "${working_directory}"


## Build Ceres-Solver
if [ -f "${working_directory}/Ceres.installed" ]; then
    echo "Ceres-Solver already installed (as indicated by existence of Ceres.installed file) - skipping."
else
  # Build ceres-solver; this is the optimizer used for the relative efficiency
  # tool, and a small amount of the peak fitting.
  git clone --recursive https://github.com/ceres-solver/ceres-solver.git --branch master --single-branch --depth 1
  cd ceres-solver
  # Get HEAD version from Mar 22, 2026 (minimizing how much history we download)
  git fetch --depth 1 origin 2f946a582ae4a9e7ee0492030ec12d9b1f3dbade
  git checkout 2f946a582ae4a9e7ee0492030ec12d9b1f3dbade
  git submodule update --init --recursive

  # Remove bundled abseil so Ceres uses the system-installed one (avoids CMake
  # export-set errors when bundled abseil targets arent in the CeresExport set)
  rm -rf third_party/abseil-cpp/*

  if [ -d build_linux ]; then
    rm -r build_linux
    echo "Deleted previous Ceres-Solver build_linux directory."
  fi

  mkdir build_linux
  cd build_linux

  cmake -DCMAKE_PREFIX_PATH="${MY_WT_PREFIX}" -DCMAKE_INSTALL_PREFIX="${MY_WT_PREFIX}" -DCMAKE_POSITION_INDEPENDENT_CODE=ON -DCMAKE_INSTALL_LIBDIR=lib -DACCELERATESPARSE=OFF -DUSE_CUDA=OFF -DEXPORT_BUILD_DIR=OFF -DBUILD_TESTING=OFF -DBUILD_EXAMPLES=OFF -DPROVIDE_UNINSTALL_TARGET=OFF -DBUILD_SHARED_LIBS=OFF -DCMAKE_CXX_STANDARD=20 ..
  cmake --build . --config Release --target install --parallel ${_ncore}

  touch "${working_directory}/Ceres.installed"
fi #if Ceres.installed exists / else

cd "${working_directory}"

echo "Have successfully installed all libraries to ${install_directory}"

## Build wxWidgets 3.3.4 (optional; only the target/wxwidgets desktop app needs it).
#  Static, GTK 3, with the WebKitGTK webview backend: wx's CMake uses webkit2gtk-4.1 when its
#  development files are installed, else webkit2gtk-4.0 (e.g., EL8/EL9), and the app follows
#  whichever it was built against.  png/jpeg/expat/regex are wx's built-in copies, so the only
#  shared libraries this adds are GTK/WebKitGTK and what they need; zlib is the static one above.
#  Optional features that would pull in more shared libraries (GStreamer, libnotify, libsecret,
#  OpenGL, libcurl, XTest, ...) are off; the app doesn't use them.
#  (Windows stays on wx 3.2.1 - see dep_build_msvc2022.bat.)
if [ "${BUILD_WXWIDGETS}" != "1" ]; then
    echo "Skipping wxWidgets build (set BUILD_WXWIDGETS=1 to enable)."
elif [ -f "${working_directory}/wxWidgets.installed" ]; then
    echo "wxWidgets already installed (as indicated by existence of wxWidgets.installed file) - skipping."
else
  _src_dir="wxWidgets-3.3.4"
  _git_tag="v3.3.4"
  _git_hash="6a42a4b999b127cf28a8b5fe686da6b8ca93a9b8"
  # wx's source tree has its own top-level build/ directory, so the CMake binary dir is beside it.
  _build_dir="wxWidgets-3.3.4-build"

  if [ -d "${_src_dir}" ]; then
    echo "wxWidgets cloned - not doing it again."
  else
    git clone https://github.com/wxWidgets/wxWidgets.git --branch ${_git_tag} --single-branch --depth 1 "${_src_dir}"
    # Only the submodules of the built-in libraries used below.
    git -C "${_src_dir}" submodule update --init --depth 1 src/png src/jpeg src/expat 3rdparty/pcre 3rdparty/nanosvg
  fi

  if [ "$(git -C "${_src_dir}" rev-parse HEAD)" != "${_git_hash}" ]; then
    echo "wxWidgets ${_git_tag} is not at the expected commit ${_git_hash}"
    exit 1
  fi

  if [ -d "${_build_dir}" ]; then
    rm -r "${_build_dir}"
    echo "Deleted previous wxWidgets build directory."
  fi

  mkdir "${_build_dir}"
  cd "${_build_dir}"

  cmake -DCMAKE_BUILD_TYPE=Release \
        -DCMAKE_PREFIX_PATH="${MY_WT_PREFIX}" \
        -DCMAKE_INSTALL_PREFIX="${MY_WT_PREFIX}" \
        -DCMAKE_INSTALL_LIBDIR=lib \
        -DwxBUILD_SHARED=OFF \
        -DwxBUILD_TOOLKIT=gtk3 \
        -DwxBUILD_PIC=ON \
        -DwxBUILD_TESTS=OFF \
        -DwxBUILD_SAMPLES=OFF \
        -DwxBUILD_DEMOS=OFF \
        -DwxBUILD_BENCHMARKS=OFF \
        -DwxUSE_WEBVIEW=ON \
        -DwxUSE_WEBVIEW_CHROMIUM=OFF \
        -DwxUSE_WEBREQUEST=OFF \
        -DwxUSE_STC=OFF \
        -DwxUSE_MEDIACTRL=OFF \
        -DwxUSE_LIBNOTIFY=OFF \
        -DwxUSE_SECRETSTORE=OFF \
        -DwxUSE_SPELLCHECK=OFF \
        -DwxUSE_OPENGL=OFF \
        -DwxUSE_GLCANVAS_EGL=OFF \
        -DwxUSE_LIBSDL=OFF \
        -DwxUSE_LIBMSPACK=OFF \
        -DwxUSE_LIBGNOMEVFS=OFF \
        -DwxUSE_XTEST=OFF \
        -DwxUSE_UIACTIONSIMULATOR=OFF \
        -DwxUSE_LIBLZMA=OFF \
        -DwxUSE_LIBTIFF=OFF \
        -DwxUSE_LIBWEBP=OFF \
        -DwxUSE_LUNASVG=OFF \
        -DwxUSE_NANOSVG=builtin \
        -DwxUSE_LIBPNG=builtin \
        -DwxUSE_LIBJPEG=builtin \
        -DwxUSE_EXPAT=builtin \
        -DwxUSE_REGEX=builtin \
        -DwxUSE_ZLIB=sys \
        -DZLIB_ROOT="${MY_WT_PREFIX}" \
        -DZLIB_USE_STATIC_LIBS=ON \
        "${working_directory}/${_src_dir}"
  cmake --build . --config Release --target install --parallel ${_ncore}

  touch "${working_directory}/wxWidgets.installed"
fi #if wxWidgets.installed exists / else

cd "${working_directory}"
