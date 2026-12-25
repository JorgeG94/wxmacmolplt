#!/usr/bin/env bash
# Runs the AppImage in a clean ubuntu:24.04 container that has a desktop's GTK
# and Mesa but neither wxWidgets nor GLEW.
#
#   smoke_test_linux.sh APPIMAGE OUTPUT_DIR
#
# Needs Docker. Leaves the dump and the rendered PNG in OUTPUT_DIR.
set -euo pipefail

[[ $# -eq 2 ]] || { echo "usage: $0 APPIMAGE OUTPUT_DIR" >&2; exit 2; }
repo=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)
appimage=$(realpath "$1")
mkdir -p "$2"
out=$(realpath "$2")

docker run --rm \
	--volume "$repo:/repo:ro" \
	--volume "$appimage:/pkg/wxMacMolPlt.AppImage:ro" \
	--volume "$out:/out" \
	ubuntu:24.04 bash /repo/tools/packaging/smoke_test_linux_inside.sh
