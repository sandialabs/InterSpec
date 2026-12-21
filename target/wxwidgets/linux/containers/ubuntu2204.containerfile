# Build environment for the "modern" portable Linux wxWidgets app: glibc 2.35 and webkit2gtk-4.1
#  (libsoup 3), so the result runs on Ubuntu 22.04+, Debian 12+, Fedora 37+, RHEL/Alma/Rocky 10,
#  openSUSE Tumbleweed / Leap 16, Arch, ... - every distribution that ships webkit2gtk-4.1 has a
#  newer glibc than this.  gcc-12 is the newest compiler whose libstdc++ Ubuntu 22.04 itself ships
#  (GLIBCXX_3.4.30), so the binary needs nothing newer than the oldest of those distributions has.
#
#  The dependency prefix (target/dep_build/dep_build_linux.sh, with BUILD_WXWIDGETS=1) and the app
#  (../build_linux_wx_from_container.sh) are both built in this image.
#  Pinned (multi-arch index digest), since the dependency prefix built in it is cached; bumping it is a
#  deliberate prefix rebuild.
ARG BASE_IMAGE=docker.io/library/ubuntu:jammy-20261114.1@sha256:b000e69a50ff940390233025e7a337fb8469b509e2334fa4d018ac30f3e18cdb
FROM ${BASE_IMAGE}

ENV DEBIAN_FRONTEND=noninteractive
RUN apt-get update \
 && apt-get install -y --no-install-recommends \
      gcc-12 g++-12 make git curl ca-certificates patch file xz-utils bzip2 \
      python3 python3-pip pkg-config \
      libgtk-3-dev libwebkit2gtk-4.1-dev libcurl4-openssl-dev \
      dpkg-dev rpm desktop-file-utils appstream \
 && rm -rf /var/lib/apt/lists/* \
 && update-alternatives --install /usr/bin/gcc gcc /usr/bin/gcc-12 100 \
 && update-alternatives --install /usr/bin/g++ g++ /usr/bin/g++-12 100 \
 && update-alternatives --install /usr/bin/cc cc /usr/bin/gcc-12 100 \
 && update-alternatives --install /usr/bin/c++ c++ /usr/bin/g++-12 100 \
 && pip3 install --no-cache-dir "cmake==3.31.*" "ninja==1.13.*"
