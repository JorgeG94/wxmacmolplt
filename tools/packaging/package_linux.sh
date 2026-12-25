#!/usr/bin/env bash
# Packages a built wxMacMolPlt as an AppImage.
#
#   package_linux.sh BUILD_DIR OUTPUT_APPIMAGE
#
# Needs patchelf, file, curl and dpkg (Ubuntu 24.04). The GTK 3 desktop stack,
# OpenGL and X11 come from the host; wxWidgets, GLEW and the other libraries
# listed below are copied into the AppImage.
set -euo pipefail

[[ $# -eq 2 ]] || { echo "usage: $0 BUILD_DIR OUTPUT_APPIMAGE" >&2; exit 2; }
repo=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)
build=$(realpath "$1")
output=$(realpath -m "$2")

APPIMAGETOOL_URL=https://github.com/AppImage/appimagetool/releases/download/1.9.1/appimagetool-x86_64.AppImage
APPIMAGETOOL_SHA256=ed4ce84f0d9caff66f50bcca6ff6f35aae54ce8135408b3fa33abfc3cb384eb0
RUNTIME_URL=https://github.com/AppImage/type2-runtime/releases/download/20251108/runtime-x86_64
RUNTIME_SHA256=2fca8b443c92510f1483a883f60061ad09b46b978b2631c807cd873a47ec260d

# Sonames copied into the AppImage. libXtst, libSM and libICE are not installed
# along with GTK 3, so a desktop may lack them.
BUNDLE='^lib(wx_.*|GLEW|GLU|Xtst|SM|ICE|jpeg|tiff|webp|sharpyuv|Lerc|jbig|deflate|pcre2-32|notify)\.so'
# Sonames a desktop Linux system provides. A dependency in neither list stops
# the script, so that a new one is a decision and not an accident.
HOST='^(ld-linux.*|lib(c|m|dl|rt|pthread|resolv|stdc\+\+|gcc_s)'
HOST+='|lib(GL|GLX|OpenGL|GLdispatch|EGL)|lib(X[A-Za-z0-9]*|X11|xcb.*|xkbcommon|wayland-.*)'
HOST+='|lib(gtk-3|gdk-3|gdk_pixbuf-2\.0|glib-2\.0|gobject-2\.0|gio-2\.0|gmodule-2\.0)'
HOST+='|lib(pango.*|cairo.*|atk.*|atspi|epoxy|pixman-1|harfbuzz|fribidi|thai|datrie|graphite2)'
HOST+='|lib(fontconfig|freetype|expat|png16|z|bz2|lzma|zstd|lz4|brotli.*|uuid|ffi|pcre2-8)'
HOST+='|lib(mount|blkid|selinux|dbus-1|systemd|cap|gcrypt|gpg-error|bsd|md))\.so'

die() { echo "package_linux: $*" >&2; exit 1; }

work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
appdir=$work/wxMacMolPlt.AppDir

# Downloads $1 to $3 and checks it against the SHA256 $2.
fetch() {
	curl --fail --silent --show-error --location --retry 3 --output "$3" "$1"
	echo "$2  $3" | sha256sum --check --quiet
}

cmake --install "$build" --prefix "$appdir/usr" --strip
binary=$appdir/usr/bin/wxmacmolplt
[[ -x $binary ]] || die "no executable at $binary"

mkdir -p "$appdir/usr/lib"
licenses=$appdir/usr/share/doc/wxmacmolplt/licenses
mkdir -p "$licenses/third_party" "$licenses/bundled"
cp "$repo/LICENSE" "$repo/resources/fonts/COPYRIGHT.DEJAVU" "$licenses/"
for file in "$repo"/third_party/*/LICENSE; do
	cp "$file" "$licenses/third_party/$(basename "$(dirname "$file")").txt"
done

deps=$(ldd "$binary")
if grep -q 'not found' <<<"$deps"; then die "unresolved libraries: $deps"; fi
while read -r soname path; do
	if [[ $soname =~ $BUNDLE ]]; then
		cp -L "$path" "$appdir/usr/lib/$soname"
		chmod u+w "$appdir/usr/lib/$soname"
		# $ORIGIN is for the dynamic linker, not the shell.
		# shellcheck disable=SC2016
		patchelf --set-rpath '$ORIGIN' "$appdir/usr/lib/$soname"
		# The Debian copyright file of the package the library came from.
		owner=$(dpkg -S "*/$(basename "$(readlink -f "$path")")" | head -n 1)
		owner=${owner%%:*}
		cp "/usr/share/doc/$owner/copyright" "$licenses/bundled/$owner.txt"
	elif [[ ! ${soname##*/} =~ $HOST ]]; then
		die "library $soname is in neither the BUNDLE nor the HOST list"
	fi
done < <(awk '$2 == "=>" { print $1, $3 } $1 ~ /ld-linux/ { print $1, $1 }' <<<"$deps")
# $ORIGIN is for the dynamic linker, not the shell.
# shellcheck disable=SC2016
patchelf --set-rpath '$ORIGIN/../lib' "$binary"

install -m 755 "$repo/tools/packaging/AppRun" "$appdir/AppRun"
# appimagetool validates the desktop file; drop the deprecated key and value.
sed -e '/^Encoding=/d' -e 's/^Terminal=0$/Terminal=false/' \
	"$appdir/usr/share/applications/wxmacmolplt.desktop" >"$appdir/wxmacmolplt.desktop"
cp "$appdir/wxmacmolplt.desktop" "$appdir/usr/share/applications/wxmacmolplt.desktop"
cp "$appdir/usr/share/pixmaps/wxmacmolplt.png" "$appdir/wxmacmolplt.png"
ln -s wxmacmolplt.png "$appdir/.DirIcon"

fetch "$APPIMAGETOOL_URL" "$APPIMAGETOOL_SHA256" "$work/appimagetool"
fetch "$RUNTIME_URL" "$RUNTIME_SHA256" "$work/runtime"
chmod +x "$work/appimagetool"
mkdir -p "$(dirname "$output")"
ARCH=x86_64 "$work/appimagetool" --appimage-extract-and-run \
	--no-appstream --runtime-file "$work/runtime" "$appdir" "$output"
chmod +x "$output"
echo "Wrote $output"
