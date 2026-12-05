# CPack settings for the Linux RPM and DEB packages of the wxWidgets app; included from
#  ../CMakeLists.txt.  Configure with INTERSPEC_LINUX_PACKAGE_LAYOUT=ON, then run `cpack`.
#  (The tar.gz and AppImage are made from the portable layout by build_linux_wx_from_container.sh.)
#
# The packages replace the Electron build's: same package names (RPM `InterSpec`, DEB `interspec`),
#  /opt/InterSpec, /usr/bin/interspec, interspec.desktop - so installing one upgrades it in place.

if( NOT INTERSPEC_LINUX_PACKAGE_LAYOUT )
  # Packages from the portable layout would install the app directly into /
  set( CPACK_GENERATOR "TGZ" )
  return()
endif()

set( INTERSPEC_LINUX_PACKAGE_RELEASE "2" CACHE STRING
     "RPM release / DEB revision of the packages; the Electron 1.0.14 ones were release 1, so this must be higher for them to upgrade it" )

set( _pkg_dir "${CMAKE_CURRENT_LIST_DIR}/packaging" )

set( CPACK_GENERATOR "DEB;RPM" )
set( CPACK_PACKAGING_INSTALL_PREFIX "/" )
set( CPACK_STRIP_FILES TRUE )
set( CPACK_PACKAGE_CONTACT "InterSpec <InterSpec@sandia.gov>" )
set( CPACK_PACKAGE_HOMEPAGE_URL "https://sandialabs.github.io/InterSpec/" )
set( CPACK_PACKAGE_DESCRIPTION
     "InterSpec assists in analyzing spectral nuclear radiation data, using a peak-based methodology.
It identifies nuclides, fits activities and shielding, performs uranium and plutonium isotopics,
detection-limit, energy calibration, detector response and decay calculations." )

# --- DEB ---
set( CPACK_DEBIAN_PACKAGE_NAME "interspec" )
set( CPACK_DEBIAN_FILE_NAME DEB-DEFAULT )
set( CPACK_DEBIAN_PACKAGE_RELEASE "${INTERSPEC_LINUX_PACKAGE_RELEASE}" )
set( CPACK_DEBIAN_PACKAGE_SECTION "science" )
# Library dependencies (GTK, WebKitGTK, libstdc++, ...) are worked out by dpkg-shlibdeps.
set( CPACK_DEBIAN_PACKAGE_SHLIBDEPS ON )
# libcurl is dlopen'ed for HTTPS requests (External RID, LLM assistant), so isn't a hard dependency.
set( CPACK_DEBIAN_PACKAGE_RECOMMENDS "libcurl4t64 | libcurl4, xdg-utils" )
set( CPACK_DEBIAN_PACKAGE_CONTROL_EXTRA "${_pkg_dir}/deb/postinst;${_pkg_dir}/deb/prerm" )
set( CPACK_DEBIAN_PACKAGE_CONTROL_STRICT_PERMISSION TRUE )

# --- RPM ---
set( CPACK_RPM_PACKAGE_NAME "InterSpec" )
set( CPACK_RPM_FILE_NAME RPM-DEFAULT )
set( CPACK_RPM_PACKAGE_RELEASE "${INTERSPEC_LINUX_PACKAGE_RELEASE}" )
# Appends the build system's %{dist} (".el8" for the EL8/9 build; nothing for the modern build, made
#  on Ubuntu), which keeps the two flavors' RPMs apart.
set( CPACK_RPM_PACKAGE_RELEASE_DIST ON )
set( CPACK_RPM_PACKAGE_LICENSE "LGPL-2.1-only" )
set( CPACK_RPM_PACKAGE_GROUP "Applications/Engineering" )
set( CPACK_RPM_PACKAGE_URL "${CPACK_PACKAGE_HOMEPAGE_URL}" )
# Library dependencies come from rpmbuild's automatic soname requirements.
set( CPACK_RPM_PACKAGE_AUTOREQ ON )
set( CPACK_RPM_PACKAGE_AUTOPROV OFF )
set( CPACK_RPM_POST_TRANS_SCRIPT_FILE "${_pkg_dir}/rpm/posttrans.sh" )
set( CPACK_RPM_PRE_UNINSTALL_SCRIPT_FILE "${_pkg_dir}/rpm/preun.sh" )
# Already stripped (CPACK_STRIP_FILES); skip the distribution's post-install processing
#  (debuginfo extraction, /usr/lib/.build-id links) which assumes an rpmbuild-native build.
# Plus weak dependencies (installed by default by dnf and zypper; names a distribution lacks are
#  ignored): libcurl is dlopen'ed, as for the DEB; and WebKitGTK's web process aborts ("Could not
#  create surfaceless EGL display") without Mesa's DRI drivers, which EL8's webkit2gtk3 doesn't
#  require.  Given here, as CPACK_RPM_PACKAGE_RECOMMENDS is ignored before CMake 4.
set( CPACK_RPM_SPEC_MORE_DEFINE "%define _build_id_links none
%define __os_install_post %{nil}
Recommends: libcurl.so.4()(64bit)
Recommends: xdg-utils
Recommends: mesa-dri-drivers" )

# Directories the package puts files in, but doesn't own (they belong to filesystem,
#  hicolor-icon-theme, shared-mime-info, ...).
set( CPACK_RPM_EXCLUDE_FROM_AUTO_FILELIST_ADDITION
  /opt
  /usr/share/applications
  /usr/share/icons
  /usr/share/icons/hicolor
  /usr/share/mime
  /usr/share/mime/packages
  /usr/share/metainfo
)
foreach( _size 16 32 48 64 128 256 512 )
  list( APPEND CPACK_RPM_EXCLUDE_FROM_AUTO_FILELIST_ADDITION
        "/usr/share/icons/hicolor/${_size}x${_size}"
        "/usr/share/icons/hicolor/${_size}x${_size}/apps" )
endforeach()
