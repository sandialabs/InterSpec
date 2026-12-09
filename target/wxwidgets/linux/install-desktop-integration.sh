#!/bin/sh
# Adds InterSpec, run from this directory, to the current user's application menu: launcher,
# icon, spectrum-file associations and the interspec:// and raddata:// URL schemes, all under
# ~/.local/share (and an `interspec` command in ~/.local/bin, if that is on your PATH).
#
# Re-run it after moving this directory; uninstall-desktop-integration.sh undoes it.  Nothing here
# needs root, and the RPM/DEB packages do the equivalent system-wide themselves.
set -eu

app_dir=$(cd "$(dirname "$0")" && pwd -P)
data_home=${XDG_DATA_HOME:-$HOME/.local/share}

if [ ! -x "$app_dir/interspec" ]; then
  echo "Can't find $app_dir/interspec" >&2
  exit 1
fi

# Exec= value per the Desktop Entry spec: the path in double quotes, with \ " ` $ backslash-escaped
#  - and those backslashes escaped again, as string escapes are undone first - and % doubled.
exec_path=$(printf '%s' "$app_dir/interspec" | sed -e 's/\\/\\\\\\\\/g' -e 's/["`$]/\\\\&/g' -e 's/%/%%/g')

mkdir -p "$data_home/applications" "$data_home/mime/packages"
while IFS= read -r line || [ -n "$line" ]; do
  case "$line" in
    Exec=*) printf 'Exec="%s" %%U\n' "$exec_path" ;;
    *) printf '%s\n' "$line" ;;
  esac
done < "$app_dir/share/applications/interspec.desktop" > "$data_home/applications/interspec.desktop"

for icon in "$app_dir"/share/icons/hicolor/*/apps/interspec.png; do
  size_dir=$(basename "$(dirname "$(dirname "$icon")")")
  mkdir -p "$data_home/icons/hicolor/$size_dir/apps"
  cp -f "$icon" "$data_home/icons/hicolor/$size_dir/apps/interspec.png"
done

cp -f "$app_dir/share/mime/packages/gov.sandia.InterSpec.xml" "$data_home/mime/packages/"

if command -v update-mime-database >/dev/null 2>&1; then
  update-mime-database "$data_home/mime" >/dev/null 2>&1 || true
fi
if command -v update-desktop-database >/dev/null 2>&1; then
  update-desktop-database "$data_home/applications" >/dev/null 2>&1 || true
fi
if command -v gtk-update-icon-cache >/dev/null 2>&1 && [ -f "$data_home/icons/hicolor/index.theme" ]; then
  gtk-update-icon-cache -q -t "$data_home/icons/hicolor" >/dev/null 2>&1 || true
fi

case ":${PATH:-}:" in
  *":$HOME/.local/bin:"*)
    # Replaces only a link (e.g., to an older InterSpec directory), never a file of the user's.
    if [ -e "$HOME/.local/bin/interspec" ] && [ ! -L "$HOME/.local/bin/interspec" ]; then
      echo "Not adding the 'interspec' command: ~/.local/bin/interspec already exists and isn't a link."
    else
      mkdir -p "$HOME/.local/bin"
      ln -sfn "$app_dir/interspec" "$HOME/.local/bin/interspec"
      echo "Added the 'interspec' command to ~/.local/bin"
    fi ;;
esac

echo "InterSpec added to your applications menu (it may take a moment, or a re-login, to show up)."
