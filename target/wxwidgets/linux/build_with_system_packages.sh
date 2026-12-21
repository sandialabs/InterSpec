#!/bin/bash
# Build the InterSpec wxWidgets desktop app on Linux against your distribution's packages.
#
# Boost, Eigen, Ceres, zlib(-ng), wxGTK and WebKitGTK come from the package manager.  Wt does not:
# Fedora no longer packages it, and Debian/Ubuntu's "witty" is years out of date, so this script
# builds Wt (a static library, against the system Boost) into the dependency directory first.
#
# Usage:
#   build_with_system_packages.sh [options]
#
# Options:
#   --prefix DIR        Where to install InterSpec            (default: ~/.local/opt/InterSpec)
#   --work-dir DIR      Build trees and the Wt prefix         (default: ~/.cache/InterSpec-build)
#   --wt-tag TAG        Wt git tag to build                    (default: 4.15.0; 4.12.2 is the oldest supported)
#   --jobs N            Parallel compile jobs                  (default: number of CPUs)
#   --install-packages  Install the needed distro packages with sudo first (dnf, apt, zypper or pacman)
#   --desktop           Add a menu entry, icon and file associations for the current user (~/.local/share)
#   --debug             Debug build instead of Release
#
# A portable, mostly-statically-linked build (what the release packages are) is made by
# build_linux_wx_from_container.sh instead.
set -euo pipefail

script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
src_dir="$(cd "${script_dir}/../../.." && pwd)"

prefix="${HOME}/.local/opt/InterSpec"
work_dir="${HOME}/.cache/InterSpec-build"
wt_tag="4.15.0"
jobs="$(getconf _NPROCESSORS_ONLN 2>/dev/null || echo 4)"
install_packages=0
desktop=0
build_type=Release

while [ $# -gt 0 ]; do
  case "$1" in
    --prefix) prefix="$2"; shift 2 ;;
    --work-dir) work_dir="$2"; shift 2 ;;
    --wt-tag) wt_tag="$2"; shift 2 ;;
    --jobs) jobs="$2"; shift 2 ;;
    --install-packages) install_packages=1; shift ;;
    --desktop) desktop=1; shift ;;
    --debug) build_type=Debug; shift ;;
    -h|--help) sed -n '2,22p' "$0"; exit 0 ;;
    *) echo "Unknown option: $1" >&2; exit 1 ;;
  esac
done

# ---- Distro packages ---------------------------------------------------------------------------
. /etc/os-release 2>/dev/null || true
distro_family=""
for id in ${ID:-} ${ID_LIKE:-}; do
  case "$id" in
    fedora|rhel|centos) distro_family=fedora; break ;;
    debian|ubuntu) distro_family=debian; break ;;
    opensuse*|suse) distro_family=suse; break ;;
    arch) distro_family=arch; break ;;
  esac
done

case "$distro_family" in
  fedora)
    pkg_install="sudo dnf install -y"
    # flexiblas-devel: Ceres' CMake config needs SuiteSparse's BLAS, which ceres-solver-devel doesn't
    #  pull in on every Fedora release (43 doesn't)
    packages="gcc-c++ cmake ninja-build git pkgconf-pkg-config boost-devel eigen3-devel ceres-solver-devel
              flexiblas-devel zlib-ng-compat-devel wxGTK-devel gtk3-devel webkit2gtk4.1-devel libcurl-devel" ;;
  debian)
    pkg_install="sudo apt-get install -y"
    packages="g++ cmake ninja-build git pkg-config libboost-all-dev libeigen3-dev libceres-dev zlib1g-dev
              libwxgtk3.2-dev libwxgtk-webview3.2-dev libgtk-3-dev libwebkit2gtk-4.1-dev libcurl4-openssl-dev" ;;
  suse)
    pkg_install="sudo zypper install -y"
    packages="gcc-c++ cmake ninja git pkg-config boost-devel eigen3-devel ceres-solver-devel zlib-devel
              wxGTK3-devel gtk3-devel webkit2gtk3-devel libcurl-devel" ;;
  arch)
    pkg_install="sudo pacman -S --needed --noconfirm"
    packages="gcc cmake ninja git pkgconf boost eigen ceres-solver zlib wxwidgets-gtk3 gtk3 webkit2gtk-4.1 curl" ;;
  *)
    pkg_install=""
    packages="" ;;
esac

if [ "$install_packages" = 1 ]; then
  if [ -z "$pkg_install" ]; then
    echo "Don't know the package manager for this distribution; install the equivalents of: C++ compiler," \
         "cmake, ninja, git, Boost, Eigen3, Ceres, zlib, wxWidgets (GTK3, with webview), GTK3, WebKitGTK, libcurl." >&2
    exit 1
  fi
  # shellcheck disable=SC2086
  $pkg_install $packages
fi

# wxWidgets ships wx-config under a versioned name on some distros (wx-config-3.2 on Fedora/Debian).
wx_config=""
for c in wx-config wx-config-3.3 wx-config-3.2 wx-config-gtk3; do
  if command -v "$c" >/dev/null 2>&1; then wx_config="$(command -v "$c")"; break; fi
done

missing=""
for c in cmake git g++ pkg-config; do
  command -v "$c" >/dev/null 2>&1 || missing="$missing $c"
done
[ -n "$wx_config" ] || missing="$missing wx-config"
if ! pkg-config --exists webkit2gtk-4.1 2>/dev/null && ! pkg-config --exists webkit2gtk-4.0 2>/dev/null; then
  missing="$missing webkit2gtk"
fi

if [ -n "$missing" ]; then
  echo "Missing build requirements:$missing" >&2
  if [ -n "$pkg_install" ]; then
    echo "Install them with (or re-run this script with --install-packages):" >&2
    echo "  $pkg_install $(echo $packages)" >&2
  fi
  exit 1
fi

generator=()
if command -v ninja >/dev/null 2>&1; then generator=(-G Ninja); fi

mkdir -p "$work_dir"
wt_prefix="${work_dir}/wt-${wt_tag}-prefix"

# ---- Wt ----------------------------------------------------------------------------------------
# A static Wt has the system Boost's headers compiled in, so it is rebuilt when that Boost changes.
boost_version=$(printf '#include <boost/version.hpp>\nBOOST_LIB_VERSION\n' | "${CXX:-c++}" -E -P -x c++ - | tail -n 1)
if [ -f "${wt_prefix}/.installed" ] && [ "$(cat "${wt_prefix}/.installed")" = "boost ${boost_version}" ]; then
  echo "Using Wt ${wt_tag} from ${wt_prefix}"
else
  rm -rf "$wt_prefix"
  wt_src="${work_dir}/wt-${wt_tag}-src"
  if [ ! -d "$wt_src" ]; then
    git clone --depth 1 --branch "$wt_tag" https://github.com/emweb/wt.git "$wt_src"
  fi
  rm -rf "${work_dir}/wt-${wt_tag}-build"
  # Static Wt (so the installed app doesn't need Wt at runtime), linked against the shared system
  # Boost; Dbo + its bundled SQLite are what InterSpec needs.  Same feature set as dep_build_linux.sh.
  cmake -S "$wt_src" -B "${work_dir}/wt-${wt_tag}-build" "${generator[@]}" \
    -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_PREFIX="$wt_prefix" -DCMAKE_INSTALL_LIBDIR=lib \
    -DCMAKE_POSITION_INDEPENDENT_CODE=ON -DSHARED_LIBS=OFF -DBoost_USE_STATIC_LIBS=OFF \
    -DCMAKE_CXX_STANDARD=20 -DWT_CPP20_DATE_TZ_IMPLEMENTATION=date \
    -DBUILD_EXAMPLES=OFF -DBUILD_TESTS=OFF -DENABLE_LIBWTTEST=OFF -DENABLE_LIBWTDBO=ON -DENABLE_SQLITE=ON \
    -DENABLE_SSL=OFF -DENABLE_HARU=OFF -DENABLE_PANGO=OFF -DENABLE_OPENGL=OFF -DENABLE_UNWIND=OFF \
    -DENABLE_MYSQL=OFF -DENABLE_POSTGRES=OFF -DENABLE_FIREBIRD=OFF -DENABLE_MSSQLSERVER=OFF \
    -DENABLE_QT4=OFF -DENABLE_QT5=OFF -DENABLE_QT6=OFF -DENABLE_SAML=OFF \
    -DCONNECTOR_FCGI=OFF -DCONNECTOR_HTTP=ON -DHTTP_WITH_ZLIB=OFF \
    -DCONFIGDIR="${wt_prefix}/etc/wt"
  cmake --build "${work_dir}/wt-${wt_tag}-build" --parallel "$jobs"
  cmake --install "${work_dir}/wt-${wt_tag}-build"
  rm -rf "${work_dir}/wt-${wt_tag}-build"
  echo "boost ${boost_version}" > "${wt_prefix}/.installed"
fi

# ---- InterSpec ---------------------------------------------------------------------------------
build_dir="${work_dir}/interspec-build"
cmake -S "${src_dir}/target/wxwidgets" -B "$build_dir" "${generator[@]}" \
  -DCMAKE_BUILD_TYPE="$build_type" \
  -DCMAKE_INSTALL_PREFIX="$prefix" \
  -DCMAKE_PREFIX_PATH="$wt_prefix" \
  -DInterSpec_FETCH_DEPENDENCIES=OFF \
  -DTRY_TO_STATIC_LINK=OFF \
  -DBoost_USE_STATIC_LIBS=OFF \
  -DwxWidgets_USE_STATIC=OFF \
  -DwxWidgets_CONFIG_EXECUTABLE="$wx_config"
cmake --build "$build_dir" --parallel "$jobs"
cmake --install "$build_dir"

echo
echo "InterSpec installed to ${prefix}; run it with: ${prefix}/interspec"

if [ "$desktop" = 1 ]; then
  "${prefix}/install-desktop-integration.sh"
fi
