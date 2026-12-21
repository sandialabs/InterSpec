#!/bin/bash
# Builds, checks and packages the portable Linux wxWidgets InterSpec app.  Run it inside one of the
#  build images in ./containers (ubuntu2204 for the "modern" flavor, el8 for the "el8" one), against
#  a dependency prefix built in that same image by
#    BUILD_WXWIDGETS=1 target/electron/build_linux_deps_from_docker.sh <src> <deps work dir> <prefix>
#
# Usage: build_linux_wx_from_container.sh <InterSpec src> <build dir> <deps prefix> <output dir> <modern|el8>
#
#  modern: webkit2gtk-4.1, glibc 2.35 - tar.gz, AppImage, DEB and RPM
#  el8:    webkit2gtk-4.0, glibc 2.28 (RHEL/Alma/Rocky 8 and 9) - tar.gz and RPM
#
# Optional environment variables:
#  LEAFLET_KEY                     - key for the map tiles (USE_LEAFLET_MAP)
#  INTERSPEC_LINUX_PACKAGE_RELEASE - RPM release / DEB revision (see linux/LinuxPackaging.cmake)
#  SKIP_APPIMAGE=1                 - don't make the AppImage (it downloads appimagetool)
#  _ncore                          - parallel build jobs (default: all cores)
#
# For example, from a checkout at ~/InterSpec, with podman:
#  podman build -t interspec-wx-modern -f target/wxwidgets/linux/containers/ubuntu2204.containerfile .
#  podman run --rm -v ~/InterSpec:/src:O -v deps:/deps_prefix -v work:/work interspec-wx-modern bash -c \
#    'BUILD_WXWIDGETS=1 /src/target/electron/build_linux_deps_from_docker.sh /src /work/deps /deps_prefix &&
#     /src/target/wxwidgets/linux/build_linux_wx_from_container.sh /src /work/build /deps_prefix /work/out modern'
#  (The `:O` overlay mount lets the build write into the source tree without touching your checkout;
#   the build copies a few generated files into InterSpec_resources/.)

set -euo pipefail

if [ $# -ne 5 ]; then
  echo "Usage: $0 <InterSpec src> <build dir> <deps prefix> <output dir> <modern|el8>"
  exit 1
fi

SrcDir=$(cd "$1" && pwd)
BuildDir="$2"
DepsPrefix=$(cd "$3" && pwd)
OutDir="$4"
Flavor="$5"
Jobs=${_ncore:-$(nproc)}

case "${Flavor}" in
  modern) WebKitPkg="webkit2gtk-4.1"; ElfProfile="wx-gtk-4.1"; PlatformTag="linux"; Generators="DEB;RPM" ;;
  el8)    WebKitPkg="webkit2gtk-4.0"; ElfProfile="wx-gtk-4.0"; PlatformTag="el8";   Generators="RPM" ;;
  *) echo "Unknown flavor '${Flavor}' (expected modern or el8)"; exit 1 ;;
esac

if [ ! -f "${DepsPrefix}/.interspec_deps_complete" ] || [ ! -x "${DepsPrefix}/bin/wx-config" ]; then
  echo "Error: '${DepsPrefix}' is not a completed dependency prefix with wxWidgets in it; build it with"
  echo "  BUILD_WXWIDGETS=1 target/electron/build_linux_deps_from_docker.sh"
  exit 1
fi
cat "${DepsPrefix}/.interspec_deps_complete"

# wx picks the webkit2gtk API at its own configure time; make sure it is the one this flavor means,
#  since the two can't be mixed in one process.
if ! grep -q "${WebKitPkg}" "${DepsPrefix}"/lib/wx/config/* ; then
  echo "Error: the wxWidgets in ${DepsPrefix} was not built against ${WebKitPkg}."
  exit 1
fi

mkdir -p "${BuildDir}" "${OutDir}"
BuildDir=$(cd "${BuildDir}" && pwd)
OutDir=$(cd "${OutDir}" && pwd)
Arch=$(uname -m)

# (The bind-mounted checkout belongs to another user.  Added once, so a run outside a container
#  doesn't grow ~/.gitconfig.)
if ! git config --global --get-all safe.directory 2> /dev/null | grep -qxF "${SrcDir}"; then
  git config --global --add safe.directory "${SrcDir}" || true
fi


# --- Configure and build (portable layout first; see linux/LinuxPackaging.cmake) ---
FeatureArgs=( -DUSE_REMOTE_RID=ON -DUSE_REL_ACT_TOOL=ON -DUSE_DETECTION_LIMIT_TOOL=ON -DUSE_LLM_INTERFACE=ON )
if [ -n "${LEAFLET_KEY:-}" ]; then
  FeatureArgs+=( -DUSE_LEAFLET_MAP=ON -DLEAFLET_MAPS_KEY="${LEAFLET_KEY}" )
fi

Generator=()
command -v ninja > /dev/null 2>&1 && Generator=( -G Ninja )

cmake -S "${SrcDir}/target/wxwidgets" -B "${BuildDir}" "${Generator[@]}" \
  -DCMAKE_BUILD_TYPE=Release \
  -DInterSpec_FETCH_DEPENDENCIES=OFF \
  -DCMAKE_PREFIX_PATH="${DepsPrefix}" \
  -DZLIB_ROOT="${DepsPrefix}" \
  -DTRY_TO_STATIC_LINK=ON \
  -DwxWidgets_USE_STATIC=ON \
  -DwxWidgets_CONFIG_EXECUTABLE="${DepsPrefix}/bin/wx-config" \
  -DINTERSPEC_LINUX_PACKAGE_LAYOUT=OFF \
  ${INTERSPEC_LINUX_PACKAGE_RELEASE:+-DINTERSPEC_LINUX_PACKAGE_RELEASE="${INTERSPEC_LINUX_PACKAGE_RELEASE}"} \
  "${FeatureArgs[@]}"

cmake --build "${BuildDir}" --parallel "${Jobs}"

Version=$(sed -n 's/^INTERSPEC_VERSION:STRING=//p' "${BuildDir}/CMakeCache.txt")
[ -n "${Version}" ] || { echo "Error: could not read INTERSPEC_VERSION from the CMake cache"; exit 1; }
BaseName="InterSpec-${Version}-${PlatformTag}-${Arch}"

StageDir="${BuildDir}/stage/${BaseName}"
rm -rf "${BuildDir}/stage"
cmake --install "${BuildDir}" --strip --prefix "${StageDir}"


# --- Check the binary: runtime floor, library allowlist, and nothing static leaking out ---
python3 "${SrcDir}/target/electron/linux/check_elf_compat.py" --profile "${ElfProfile}" "${StageDir}/interspec"

# Symbols from the static libraries in the dynamic symbol table could be interposed by (or
#  interpose on) a same-named library some GTK module loads; -Wl,--exclude-libs,ALL keeps them out.
Leaked=$(nm -D --defined-only "${StageDir}/interspec" | c++filt | grep -cE ' (boost::|Wt::|wx[A-Z]|ceres::|Eigen::|png_|deflate|inflate)' || true)
if [ "${Leaked}" -ne 0 ]; then
  echo "Error: ${Leaked} symbols of statically linked libraries are exported from interspec:"
  nm -D --defined-only "${StageDir}/interspec" | c++filt | grep -E ' (boost::|Wt::|wx[A-Z]|ceres::|Eigen::|png_|deflate|inflate)' | head -20
  exit 1
fi

if command -v desktop-file-validate > /dev/null 2>&1; then
  desktop-file-validate "${StageDir}/share/applications/interspec.desktop"
fi


# --- tar.gz: the relocatable app directory (install-desktop-integration.sh registers it) ---
tar -C "${BuildDir}/stage" -czf "${OutDir}/${BaseName}.tar.gz" "${BaseName}"


# --- AppImage (modern flavor only: EL8/9 users get the RPM or tar.gz) ---
if [ "${Flavor}" = "modern" ] && [ "${SKIP_APPIMAGE:-0}" != "1" ]; then
  # Pinned release assets, checked against the digests GitHub publishes for them.
  case "${Arch}" in
    x86_64)  ToolSha="ed4ce84f0d9caff66f50bcca6ff6f35aae54ce8135408b3fa33abfc3cb384eb0"
             RuntimeSha="2fca8b443c92510f1483a883f60061ad09b46b978b2631c807cd873a47ec260d" ;;
    aarch64) ToolSha="f0837e7448a0c1e4e650a93bb3e85802546e60654ef287576f46c71c126a9158"
             RuntimeSha="00cbdfcf917cc6c0ff6d3347d59e0ca1f7f45a6df1a428a0d6d8a78664d87444" ;;
    *) echo "No pinned appimagetool for ${Arch}"; exit 1 ;;
  esac

  ToolDir="${BuildDir}/appimagetool"
  mkdir -p "${ToolDir}"
  Tool="${ToolDir}/appimagetool-${Arch}.AppImage"
  Runtime="${ToolDir}/runtime-${Arch}"
  [ -f "${Tool}" ] || curl -fsSL -o "${Tool}" "https://github.com/AppImage/appimagetool/releases/download/1.9.1/appimagetool-${Arch}.AppImage"
  [ -f "${Runtime}" ] || curl -fsSL -o "${Runtime}" "https://github.com/AppImage/type2-runtime/releases/download/20251108/runtime-${Arch}"
  echo "${ToolSha}  ${Tool}" | sha256sum -c -
  echo "${RuntimeSha}  ${Runtime}" | sha256sum -c -
  chmod +x "${Tool}"

  # The app directory goes in as-is (interspec finds data/ etc. beside itself); AppRun is just a
  #  link to it.  GTK and WebKitGTK come from the host, like for the other formats.
  AppDir="${BuildDir}/InterSpec.AppDir"
  rm -rf "${AppDir}"
  mkdir -p "${AppDir}"
  cp -a "${StageDir}" "${AppDir}/InterSpec"
  rm -f "${AppDir}/InterSpec/install-desktop-integration.sh" "${AppDir}/InterSpec/uninstall-desktop-integration.sh"
  ln -s InterSpec/interspec "${AppDir}/AppRun"
  cp "${StageDir}/share/applications/interspec.desktop" "${AppDir}/interspec.desktop"
  cp "${StageDir}/share/icons/hicolor/256x256/apps/interspec.png" "${AppDir}/interspec.png"
  ln -s interspec.png "${AppDir}/.DirIcon"

  # appimagetool is itself an AppImage; containers have no FUSE, so have it extract itself instead.
  APPIMAGE_EXTRACT_AND_RUN=1 ARCH="${Arch}" "${Tool}" --no-appstream --runtime-file "${Runtime}" \
    "${AppDir}" "${OutDir}/${BaseName}.AppImage"
fi


# --- RPM / DEB: same build, installed with the /opt/InterSpec + /usr/share layout ---
cmake -S "${SrcDir}/target/wxwidgets" -B "${BuildDir}" -DINTERSPEC_LINUX_PACKAGE_LAYOUT=ON
cmake --build "${BuildDir}" --parallel "${Jobs}"   # (nothing to compile; the layout is install-only)
( cd "${BuildDir}" && cpack -G "${Generators}" -B "${BuildDir}/cpack" )
find "${BuildDir}/cpack" -maxdepth 1 \( -name '*.rpm' -o -name '*.deb' \) -exec cp {} "${OutDir}/" \;

# Leave the build directory configured for the portable layout again, so a re-run starts the same.
cmake -S "${SrcDir}/target/wxwidgets" -B "${BuildDir}" -DINTERSPEC_LINUX_PACKAGE_LAYOUT=OFF > /dev/null

echo "=== Built ==="
ls -la "${OutDir}"
