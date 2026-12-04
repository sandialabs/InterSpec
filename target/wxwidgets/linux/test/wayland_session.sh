#!/bin/bash
# Entry point of the display container (display.containerfile): starts a headless wlroots
# compositor with wayvnc on port 5900.
#
#   wayland_session.sh [labwc|sway] [WIDTHxHEIGHT]
#
# The Wayland socket ($XDG_RUNTIME_DIR/wayland-0) and the Xwayland socket (/tmp/.X11-unix/X0) live
# on volumes shared with app containers.  Everything runs as root so the sockets' owner matches.
set -euo pipefail

# On a real machine this would delete the desktop's X11 sockets and overwrite root's compositor
#  config, so it only runs inside a container (podman makes /run/.containerenv, docker /.dockerenv).
if [ ! -e /run/.containerenv ] && [ ! -e /.dockerenv ]; then
  echo "wayland_session.sh is the display container's entry point (see run_display.sh); not running it here." >&2
  exit 1
fi

compositor="${1:-labwc}"
size="${2:-1600x1000}"

export XDG_RUNTIME_DIR=/run/wl
mkdir -p "$XDG_RUNTIME_DIR" /tmp/.X11-unix
chmod 0700 "$XDG_RUNTIME_DIR"
chmod 1777 /tmp/.X11-unix
rm -f "$XDG_RUNTIME_DIR"/wayland-* /tmp/.X11-unix/X* /tmp/.X*-lock

export WLR_BACKENDS=headless
export WLR_RENDERER=pixman
export WLR_LIBINPUT_NO_DEVICES=1
export WLR_HEADLESS_OUTPUTS=1
export XDG_SESSION_TYPE=wayland

# wayvnc needs the compositor's output up first, so it is started by the compositor itself.
case "$compositor" in
  labwc)
    mkdir -p /root/.config/labwc
    cat > /root/.config/labwc/autostart <<EOF
wlr-randr --output HEADLESS-1 --custom-mode ${size} &
wayvnc 0.0.0.0 5900 &
EOF
    exec dbus-run-session -- labwc
    ;;
  sway)
    mkdir -p /root/.config/sway
    cat > /root/.config/sway/config <<EOF
output HEADLESS-1 mode --custom ${size} bg #3a4450 solid_color
# Float every window, so title-bar moves and edge resizes behave as on a stacking desktop.
for_window [app_id=".*"] floating enable
for_window [class=".*"] floating enable
default_border pixel 1
xwayland enable
exec wayvnc 0.0.0.0 5900
# sway names its socket wayland-1; app containers expect wayland-0
exec ln -sf "\$WAYLAND_DISPLAY" "\$XDG_RUNTIME_DIR/wayland-0"
EOF
    exec dbus-run-session -- sway --unsupported-gpu
    ;;
  *)
    echo "Unknown compositor '$compositor' (use labwc or sway)" >&2
    exit 1
    ;;
esac
