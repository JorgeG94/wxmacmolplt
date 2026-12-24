#!/usr/bin/env bash
# Run by smoke_test_linux.sh inside the container: the repository is at /repo,
# the package at /pkg/wxMacMolPlt.AppImage and results go to /out.
set -euo pipefail

export DEBIAN_FRONTEND=noninteractive
apt-get update -qq
apt-get install -qq -y --no-install-recommends \
	xvfb xauth python3 libgtk-3-0t64 libgl1 libopengl0 libglx-mesa0 libgl1-mesa-dri >/dev/null

if ldconfig -p | grep -E 'libwx|libGLEW'; then
	echo "the container has wxWidgets or GLEW, so this test would prove nothing" >&2
	exit 1
fi

# What the golden scripts run in place of the application.
cat >/tmp/app <<'APP'
#!/bin/sh
exec xvfb-run -a timeout -k 10 120 /pkg/wxMacMolPlt.AppImage --appimage-extract-and-run "$@"
APP
chmod +x /tmp/app

/tmp/app --golden-dump /repo/samples/water.log /out/water.log.dump
test -s /out/water.log.dump
python3 -B /repo/tests/golden/run_goldens.py --app /tmp/app samples/water.log

/tmp/app --render-image /repo/samples/water.log default /out/water-default.png 800x600
test -s /out/water-default.png
python3 -B /repo/tests/golden/run_render_goldens.py --app /tmp/app \
	samples/water.log default water-default

# The packaged manual and everything it links to.
(cd /tmp && /pkg/wxMacMolPlt.AppImage --appimage-extract >/dev/null)
python3 -B /repo/tools/packaging/check_manual.py /tmp/squashfs-root/usr/share/wxmacmolplt
