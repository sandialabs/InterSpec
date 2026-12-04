#!/bin/bash
# Launches InterSpec on a private Xvfb display with --test-load, which makes it exit 0 once a session
#  has loaded in the webview, and non-zero on a JavaScript error, a failed page load, or its own
#  timeout.  Used by CI (.github/workflows/build_linux_wx.yml) to check installed packages work.
#
# Usage: smoke_test.sh <interspec executable, or AppImage> [extra arguments]
#  (Needs Xvfb; uses dbus-run-session too, if it is installed.)
#
# The app runs with a throwaway profile (XDG config, data and cache directories), so running this
#  outside a container doesn't touch your own ~/.config/InterSpec or WebKit's caches.

set -euo pipefail

if [ $# -lt 1 ]; then
  echo "Usage: $0 <interspec executable or AppImage> [extra arguments]"
  exit 1
fi

Exe="$1"
shift

TmpDir=$(mktemp -d)
XvfbPid=""
cleanup()
{
  if [ -n "${XvfbPid}" ]; then
    kill "${XvfbPid}" 2> /dev/null || true
    wait "${XvfbPid}" 2> /dev/null || true
  fi
  rm -rf "${TmpDir}"
}
trap cleanup EXIT

export XDG_CONFIG_HOME="${TmpDir}/config" XDG_DATA_HOME="${TmpDir}/data" XDG_CACHE_HOME="${TmpDir}/cache"
mkdir -p "${XDG_CONFIG_HOME}" "${XDG_DATA_HOME}" "${XDG_CACHE_HOME}"

# Xvfb picks a free display number, and writes it to fd 3 once it is accepting connections.
Xvfb -displayfd 3 -screen 0 1600x1000x24 -nolisten tcp 3> "${TmpDir}/display" > "${TmpDir}/xvfb.log" 2>&1 &
XvfbPid=$!

for _ in $(seq 1 100); do
  [ -s "${TmpDir}/display" ] && break
  kill -0 "${XvfbPid}" 2> /dev/null || break
  sleep 0.1
done
if [ ! -s "${TmpDir}/display" ]; then
  echo "Xvfb didn't start:" >&2
  cat "${TmpDir}/xvfb.log" >&2
  exit 1
fi

export DISPLAY=":$(tr -d '[:space:]' < "${TmpDir}/display")"
export GDK_BACKEND=x11

Runner=()
command -v dbus-run-session > /dev/null 2>&1 && Runner=( dbus-run-session -- )

# `timeout` is only the backstop; --test-load has its own timer.
timeout --signal=KILL 300 "${Runner[@]}" "${Exe}" --test-load --mult-instance --no-restore "$@"
echo "InterSpec launched and loaded a session: ${Exe}"
