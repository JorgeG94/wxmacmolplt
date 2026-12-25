#!/usr/bin/env bash
# Prints the project version (CMakeLists.txt) after checking that Globals.h and
# pyproject.toml agree with it. With a tag name as argument, also checks that
# the tag is v<version>, optionally followed by a -suffix or +suffix.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")/../.."

die() { echo "check_version: $*" >&2; exit 1; }

cmake_version=$(sed -nE 's/^[[:space:]]*VERSION[[:space:]]+([0-9]+\.[0-9]+\.[0-9]+).*/\1/p' CMakeLists.txt)
header_version=$(sed -nE 's/^#define wxMacMolPlt_VERSION "([^"]*)".*/\1/p' src/core/model/Globals.h)
python_version=$(sed -nE 's/^version = "([^"]*)".*/\1/p' pyproject.toml)

[[ $cmake_version =~ ^[0-9]+\.[0-9]+\.[0-9]+$ ]] ||
	die "no single project version found in CMakeLists.txt"
[[ $header_version == "$cmake_version" ]] ||
	die "Globals.h has '$header_version', CMakeLists.txt has '$cmake_version'"
[[ $python_version == "$cmake_version" ]] ||
	die "pyproject.toml has '$python_version', CMakeLists.txt has '$cmake_version'"

if [[ $# -gt 0 ]]; then
	pattern="^v${cmake_version//./\\.}([-+][0-9A-Za-z._-]+)?\$"
	[[ $1 =~ $pattern ]] || die "tag '$1' does not match version v$cmake_version"
fi

echo "$cmake_version"
