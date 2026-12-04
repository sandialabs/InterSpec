# A headless Wayland "desktop" for testing the Linux wxWidgets build of InterSpec, viewable over VNC.
#
# It runs a wlroots compositor (labwc, a stacking compositor that moves/resizes windows like GNOME
# and KDE do; or sway) on a virtual output, plus wayvnc.  The app under test runs in a *separate*
# container (any distro) that shares this container's Wayland socket and X11 socket directories
# through named volumes - see run_display.sh and run_app.sh.
#
# Tools for scripted checks are included: grim (screenshots), vncdotool (real pointer and key
# events delivered through the compositor, exactly as a user's would be), wlr-randr.

FROM registry.fedoraproject.org/fedora:45

RUN dnf -y install --setopt=install_weak_deps=False \
      labwc sway wayvnc grim wlr-randr xorg-x11-server-Xwayland \
      dbus-daemon foot dejavu-sans-fonts dejavu-sans-mono-fonts \
      python3-pip procps-ng \
 && dnf clean all \
 && pip3 install --no-cache-dir vncdotool \
 && setcap -r /usr/bin/sway
# (sway ships with cap_sys_nice, which a container can't grant: exec fails "Operation not permitted")

COPY wayland_session.sh /usr/local/bin/wayland_session.sh
RUN chmod +x /usr/local/bin/wayland_session.sh

EXPOSE 5900
ENTRYPOINT ["/usr/local/bin/wayland_session.sh"]
