# %posttrans of the InterSpec RPM: puts `interspec` on the PATH through the alternatives system,
#  as the Electron package did.  %posttrans (rather than %post) because it runs after the
#  %postun of a package being upgraded from, and the Electron package's %postun removes the link.
#  Desktop, MIME and icon caches are refreshed by the distributions' RPM file triggers.
alt=""
for c in update-alternatives alternatives; do
  if command -v "$c" >/dev/null 2>&1; then alt="$c"; break; fi
done

if [ -n "$alt" ]; then
  if [ -L /usr/bin/interspec ] && [ "$(readlink /usr/bin/interspec)" != /etc/alternatives/interspec ]; then
    rm -f /usr/bin/interspec
  fi
  "$alt" --install /usr/bin/interspec interspec /opt/InterSpec/interspec 200 \
    || ln -sf /opt/InterSpec/interspec /usr/bin/interspec
else
  ln -sf /opt/InterSpec/interspec /usr/bin/interspec
fi
exit 0
