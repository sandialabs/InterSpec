#!/bin/sh
# Undoes install-desktop-integration.sh: removes InterSpec's launcher, icons, file associations
# and ~/.local/bin/interspec link for the current user.  Your InterSpec data (in
# ~/.config/InterSpec) and this directory are left alone.
#
# Only if the menu entry is this copy's: if another InterSpec directory was registered since, its
# entry, icons and file associations stay.
set -eu

app_dir=$(cd "$(dirname "$0")" && pwd -P)
data_home=${XDG_DATA_HOME:-$HOME/.local/share}
desktop_file="$data_home/applications/interspec.desktop"

# install-desktop-integration.sh writes Exec="<this dir>/interspec" %U (with \ " ` $ escaped).
exec_path=$(printf '%s' "$app_dir/interspec" | sed -e 's/\\/\\\\\\\\/g' -e 's/["`$]/\\\\&/g' -e 's/%/%%/g')
if [ -f "$desktop_file" ] && ! grep -qxF "Exec=\"$exec_path\" %U" "$desktop_file"; then
  echo "The InterSpec menu entry belongs to another InterSpec directory; leaving it in place." >&2
else
  rm -f "$desktop_file" \
        "$data_home/mime/packages/gov.sandia.InterSpec.xml" \
        "$data_home"/icons/hicolor/*/apps/interspec.png

  if command -v update-mime-database >/dev/null 2>&1 && [ -d "$data_home/mime" ]; then
    update-mime-database "$data_home/mime" >/dev/null 2>&1 || true
  fi
  if command -v update-desktop-database >/dev/null 2>&1 && [ -d "$data_home/applications" ]; then
    update-desktop-database "$data_home/applications" >/dev/null 2>&1 || true
  fi
  echo "Removed InterSpec from your applications menu."
fi

if [ -L "$HOME/.local/bin/interspec" ] && [ "$(readlink "$HOME/.local/bin/interspec")" = "$app_dir/interspec" ]; then
  rm -f "$HOME/.local/bin/interspec"
fi
