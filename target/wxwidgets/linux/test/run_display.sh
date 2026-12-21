#!/bin/bash
# Build (if needed) and start the headless Wayland display container; view it with any VNC client
# at localhost:5900 (e.g. macOS: `open vnc://localhost:5900`).
#
#   run_display.sh [labwc|sway] [WIDTHxHEIGHT]
#
# Works with podman or docker (set CONTAINER_TOOL=docker).  App containers join the session with
# run_app.sh.  Stop it with `podman rm -f interspec-wl-display`.
set -euo pipefail

tool="${CONTAINER_TOOL:-podman}"
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
image=interspec-wl-display
name=interspec-wl-display

"$tool" build -q -t "$image" -f "$here/display.containerfile" "$here" >/dev/null
"$tool" volume create --ignore interspec-wl-runtime >/dev/null 2>&1 || "$tool" volume create interspec-wl-runtime >/dev/null 2>&1 || true
"$tool" volume create --ignore interspec-x11-unix >/dev/null 2>&1 || "$tool" volume create interspec-x11-unix >/dev/null 2>&1 || true
"$tool" rm -f "$name" >/dev/null 2>&1 || true

# SHOTS_DIR: where `grim` screenshots taken inside the display container land (mounted at /shots).
shots="${SHOTS_DIR:-$PWD}"

# label=disable: the compositor and app containers pass file descriptors (keymaps, buffers) over
#  the Wayland socket, which SELinux blocks between containers with different labels - the app
#  then dies on its first input event with "Error reading events from display: Invalid argument".
"$tool" run -d --name "$name" \
  --security-opt label=disable \
  -p 127.0.0.1:5900:5900 \
  -v interspec-wl-runtime:/run/wl \
  -v interspec-x11-unix:/tmp/.X11-unix \
  -v "$shots":/shots \
  "$image" "$@"

echo "Display container '$name' started; VNC at localhost:5900"
