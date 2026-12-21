# Fedora with the distro packages needed to build InterSpec's wxWidgets app via
# ../build_with_system_packages.sh (plus what the smoke test needs to run it headless).
# Used by CI to keep the system-packages build path from rotting, and for local testing.
ARG FEDORA_VERSION=45
FROM registry.fedoraproject.org/fedora:${FEDORA_VERSION}

RUN dnf -y install --setopt=install_weak_deps=False \
      gcc-c++ cmake ninja-build git pkgconf-pkg-config \
      boost-devel eigen3-devel ceres-solver-devel flexiblas-devel zlib-ng-compat-devel \
      wxGTK-devel gtk3-devel webkit2gtk4.1-devel libcurl-devel \
      xorg-x11-server-Xvfb xorg-x11-xauth dbus-daemon dbus-x11 dejavu-sans-fonts mesa-dri-drivers \
      which file findutils procps-ng \
 && dnf clean all
