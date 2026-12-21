# %preun of the InterSpec RPM: on uninstall only (not upgrade), remove the /usr/bin/interspec link.
if [ "$1" -eq 0 ]; then
  for c in update-alternatives alternatives; do
    if command -v "$c" >/dev/null 2>&1; then
      "$c" --remove interspec /opt/InterSpec/interspec >/dev/null 2>&1 || true
      break
    fi
  done
  if [ -L /usr/bin/interspec ] && [ "$(readlink /usr/bin/interspec)" = /opt/InterSpec/interspec ]; then
    rm -f /usr/bin/interspec
  fi
fi
exit 0
