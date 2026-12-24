#!/usr/bin/env bash
# Packages a built wxMacMolPlt.app as a self-contained, ad-hoc signed zip.
#
#   package_macos.sh BUILD_DIR OUTPUT_ZIP FORMULAE_FILE
#
# FORMULAE_FILE receives the Homebrew formulae whose libraries were bundled,
# for smoke_test_macos.sh.
set -euo pipefail

[[ $# -eq 3 ]] || { echo "usage: $0 BUILD_DIR OUTPUT_ZIP FORMULAE_FILE" >&2; exit 2; }
repo=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)
build=$1
output=$2
formulae=$3

work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
app=$work/wxMacMolPlt.app
# The build-tree bundle, not an installed one: it keeps the rpaths needed to
# find the libraries.
ditto "$build/src/wxMacMolPlt.app" "$app"
strip -S "$app/Contents/MacOS/wxMacMolPlt"

licenses=$app/Contents/Resources/licenses
mkdir -p "$licenses/third_party"
cp "$repo/LICENSE" "$repo/resources/fonts/COPYRIGHT.DEJAVU" "$licenses/"
for file in "$repo"/third_party/*/LICENSE; do
	cp "$file" "$licenses/third_party/$(basename "$(dirname "$file")").txt"
done

python3 "$repo/tools/packaging/bundle_macos.py" "$app" "$formulae"

# Rewriting load paths broke the signatures, and arm64 will not run such code.
# Inner code first, then the bundle.
find "$app/Contents/Frameworks" -type f -print0 |
	xargs -0 -n 1 codesign --force --sign -
codesign --force --sign - "$app"
codesign --verify --deep --strict --verbose=2 "$app"

mkdir -p "$(dirname "$output")"
rm -f "$output"
ditto -c -k --keepParent "$app" "$output"
echo "Wrote $output"
