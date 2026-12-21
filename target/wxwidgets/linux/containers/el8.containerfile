# Build environment for the EL8/EL9 portable Linux wxWidgets app: glibc 2.28 and webkit2gtk-4.0
#  (libsoup 2) - Red Hat ships no webkit2gtk-4.1 for RHEL 8 or 9 (and its clones), so they need
#  their own build.  This is the manylinux_2_28 image the Electron build and dependency prefix
#  already use (AlmaLinux 8 + gcc-toolset-14, whose libstdc++_nonshared keeps the C++ runtime
#  requirements at what EL8 provides), plus the GTK/WebKitGTK development files.
#
#  BASE_IMAGE: quay.io/pypa/manylinux_2_28_x86_64 or quay.io/pypa/manylinux_2_28_aarch64 (CI pins
#  them by digest).
ARG BASE_IMAGE=quay.io/pypa/manylinux_2_28_x86_64:latest
FROM ${BASE_IMAGE}

RUN dnf -y install gtk3-devel webkit2gtk3-devel libcurl-devel rpm-build desktop-file-utils \
 && dnf clean all
