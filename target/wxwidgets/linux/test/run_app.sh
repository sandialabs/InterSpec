#!/bin/bash
# Run a command in a container that draws into the display container's Wayland session (started
# by run_display.sh).  Any distro image works, as long as it has GTK3 and WebKitGTK installed.
#
#   run_app.sh <image> [extra container-run args --] <command...>
#
# Example:
#   run_app.sh localhost/interspec-fedora-sys -v "$HOME/InterSpecInstall:/opt/InterSpec:ro" -- \
#       /opt/InterSpec/interspec
#
# Set GDK_BACKEND=x11 (e.g. `-e GDK_BACKEND=x11` before the `--`) to test X11 through Xwayland.
set -euo pipefail

tool="${CONTAINER_TOOL:-podman}"
image="$1"; shift

extra=()
if [[ " $* " == *" -- "* ]]; then
  while [[ "$1" != "--" ]]; do extra+=("$1"); shift; done
  shift
fi

# WEBKIT_DISABLE_SANDBOX_THIS_IS_DANGEROUS: WebKitGTK's bubblewrap sandbox needs unprivileged user
#  namespaces, which a rootless container doesn't have.  Test-harness only - never set in packages.
# label=disable: see run_display.sh.
exec "$tool" run --rm -it \
  --security-opt label=disable \
  -v interspec-wl-runtime:/run/wl \
  -v interspec-x11-unix:/tmp/.X11-unix \
  -e XDG_RUNTIME_DIR=/run/wl \
  -e WAYLAND_DISPLAY=wayland-0 \
  -e DISPLAY=:0 \
  -e WEBKIT_DISABLE_SANDBOX_THIS_IS_DANGEROUS=1 \
  --shm-size=1g \
  ${extra[@]+"${extra[@]}"} \
  "$image" "$@"
