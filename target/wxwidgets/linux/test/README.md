# Testing the Linux wxWidgets app

Dev tooling for checking the Linux build of `target/wxwidgets` from any machine that can run
containers (podman or docker; on macOS, `podman machine` works).  Nothing here is packaged.

## Headless desktop over VNC

```bash
./run_display.sh labwc            # or: sway; optional WIDTHxHEIGHT
open vnc://localhost:5900         # or any VNC viewer
./run_app.sh <image> -v /path/to/installed/InterSpec:/opt/InterSpec:ro -- /opt/InterSpec/interspec
```

`run_display.sh` starts a wlroots compositor (labwc behaves like GNOME/KDE for moving and
resizing windows; sway is a tiling one) with wayvnc on `localhost:5900`.  `run_app.sh` runs the
app in a separate container, of whichever distribution you want to test, that draws into that
session; the image just needs GTK 3 and WebKitGTK (e.g. `../containers/fedora_system_packages.containerfile`).
Add `-e GDK_BACKEND=x11` before the `--` to test X11 through Xwayland.

The display container has `grim` (screenshots land in `$SHOTS_DIR`, mounted at `/shots`) and
`vncdotool`, which sends real pointer/keyboard events through the compositor - so title-bar drags,
edge resizes and double-clicks can be scripted, e.g.:

```bash
podman exec interspec-wl-display vncdo -s localhost::5900 move 400 12 mousedown 1 drag 700 300 mouseup 1
podman exec interspec-wl-display grim /shots/after_drag.png
```

`run_app.sh` sets `WEBKIT_DISABLE_SANDBOX_THIS_IS_DANGEROUS=1` because rootless containers lack
the user namespaces WebKitGTK's sandbox wants; never set it outside a test container.

## Smoke test

`smoke_test.sh <interspec or AppImage>` launches the app on a private Xvfb with `--test-load`; it
exits 0 once a session has loaded in the webview.  CI runs it against each package installed in a
clean container (`.github/workflows/build_linux_wx.yml`).

## Building

- Portable packages (tar.gz, AppImage, DEB, RPM): `../build_linux_wx_from_container.sh`, in the
  `../containers/ubuntu2204.containerfile` (modern, webkit2gtk-4.1) or `el8.containerfile`
  (RHEL/Alma/Rocky 8 and 9, webkit2gtk-4.0) image; see the comments at the top of the script.
- From distribution packages: `../build_with_system_packages.sh`.

When the source is bind-mounted into a container, mount it with podman's `:O` (overlay) option, or
read-write: the build copies a few generated files into `InterSpec_resources/`.

## On macOS with podman

```bash
brew install podman
podman machine init --cpus 6 --memory 8192 --disk-size 120
podman machine start
```

- Containers run natively as arm64, so local builds make the aarch64 packages; x86_64 ones come
  from CI (emulated x86_64 works, but is many times slower).
- With 8 GB, the largest files (e.g. `RelActCalcAuto.cpp`) get OOM-killed at two or more parallel
  compiles: use `_ncore=1` for `build_linux_wx_from_container.sh` and `--jobs 1` for
  `build_with_system_packages.sh`, or give the VM more memory.
- Build trees and dependency prefixes belong on named volumes (`-v work:/work`), not the shared
  macOS folder, which is much slower.
- To try a package: build it (commands at the top of `build_linux_wx_from_container.sh`), start the
  display, then e.g.
  `./run_app.sh fedora:latest -v /path/to/out:/dist:ro -- bash -c 'dnf install -y /dist/*.aarch64.rpm && interspec'`.
- X11 window managers differ from the Wayland compositors here: GNOME/Cinnamon's mutter enforces the
  window's Motif hints, labwc and sway ignore them.  To check, run the app in an `ubuntu:24.04`
  container with `Xvfb :1 &`, `DISPLAY=:1 mutter --x11 --replace &`, then the app with
  `GDK_BACKEND=x11`, and look at `xprop _NET_WM_ALLOWED_ACTIONS` on its window.
- Clean up with `podman rm -f interspec-wl-display`, `podman system prune -a --volumes`, and
  `podman machine stop`; the VM's disk image stays until `podman machine rm`.
