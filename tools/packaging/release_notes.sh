#!/usr/bin/env bash
# Prints the text of a release.
#
#   release_notes.sh TAG COMMIT OWNER/REPOSITORY
set -euo pipefail

[[ $# -eq 3 ]] || { echo "usage: $0 TAG COMMIT OWNER/REPOSITORY" >&2; exit 2; }
tag=$1
commit=$2
repository=$3

cat <<NOTES
wxMacMolPlt $tag, based on Brett Bode's wxMacMolPlt.

This is an **unofficial, modified build** from the fork
[$repository](https://github.com/$repository). It is not a release by the
original author.

- Commit: $commit
- Source of this build: https://github.com/$repository/tree/$tag
- Original project: https://github.com/brettbode/wxmacmolplt
- License: GNU General Public License, version 2 or later. The license texts,
  with those of the bundled libraries, are inside each package.

## macOS (Apple silicon, macOS 15 or later)

The app is not notarized by Apple, so macOS blocks it the first time.

1. Unzip and move wxMacMolPlt.app to Applications.
2. Open it once and dismiss the warning.
3. In System Settings > Privacy & Security, choose **Open Anyway**.

Or, in Terminal: \`xattr -dr com.apple.quarantine /Applications/wxMacMolPlt.app\`

## Linux (x86_64)

Needs glibc 2.39 or later (Ubuntu 24.04, Debian 13, Fedora 40 or newer), GTK 3,
OpenGL and an X server (XWayland on Wayland).

\`\`\`sh
chmod +x wxMacMolPlt-*-linux-x86_64.AppImage
./wxMacMolPlt-*-linux-x86_64.AppImage
\`\`\`

Without FUSE, add \`--appimage-extract-and-run\`.

## Checking a download

\`SHA256SUMS\` lists the checksums: \`sha256sum -c --ignore-missing SHA256SUMS\`
(macOS: \`shasum -a 256 -c --ignore-missing SHA256SUMS\`).
NOTES
