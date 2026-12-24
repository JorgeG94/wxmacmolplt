#!/usr/bin/env bash
# Unzips the package elsewhere, hides the Homebrew libraries it was built
# against and runs it.
#
#   smoke_test_macos.sh ZIP FORMULAE_FILE OUTPUT_DIR
#
# It renames Homebrew kegs (and puts them back on exit): meant for CI runners.
set -euo pipefail

[[ $# -eq 3 ]] || { echo "usage: $0 ZIP FORMULAE_FILE OUTPUT_DIR" >&2; exit 2; }
repo=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)
zip=$1
formulae=$2
mkdir -p "$3"
out=$(cd "$3" && pwd)

die() { echo "smoke_test_macos: $*" >&2; exit 1; }

# Not Homebrew's Python, which may need one of the kegs hidden below.
python=/usr/bin/python3
cellar=$(brew --cellar)

work=$(mktemp -d)
hidden=()
restore() {
	for keg in "${hidden[@]+"${hidden[@]}"}"; do
		mv "$keg.hidden" "$keg"
	done
	rm -rf "$work"
}
trap restore EXIT

ditto -x -k "$zip" "$work"
app=$work/wxMacMolPlt.app
codesign --verify --deep --strict "$app"
"$python" -B "$repo/tools/packaging/check_manual.py" "$app/Contents/Resources"

grep -q '^wxwidgets' "$formulae" || die "no wxwidgets library was bundled"
grep -qx 'glew' "$formulae" || die "no glew library was bundled"
while read -r formula; do
	keg=$cellar/$formula
	[[ -d $keg ]] || die "no keg at $keg"
	mv "$keg" "$keg.hidden"
	hidden+=("$keg")
done <"$formulae"

# What the golden scripts run in place of the application. The alarm ends a run
# stuck in a dialog (macOS has no timeout command).
cat >"$work/app" <<APP
#!/bin/sh
exec perl -e 'alarm shift; exec @ARGV' 120 "$app/Contents/MacOS/wxMacMolPlt" "\$@"
APP
chmod +x "$work/app"

"$work/app" --golden-dump "$repo/samples/water.log" "$out/water.log.dump"
test -s "$out/water.log.dump"
"$python" -B "$repo/tests/golden/run_goldens.py" --app "$work/app" samples/water.log

"$work/app" --render-image "$repo/samples/water.log" default "$out/water-default.png" 800x600
test -s "$out/water-default.png"
"$python" -B "$repo/tests/golden/run_render_goldens.py" --app "$work/app" \
	samples/water.log default water-default
