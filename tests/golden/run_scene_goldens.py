#!/usr/bin/env python3
"""Generate and compare deterministic core scene dumps."""

import argparse
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
MANIFEST = os.path.join(HERE, "scene_manifest.txt")
EXPECTED = os.path.join(HERE, "scene_expected")


def read_manifest():
    entries = []
    with open(MANIFEST, encoding="utf-8") as manifest:
        for raw in manifest:
            line = raw.split("#", 1)[0].strip()
            if line:
                fields = [field.strip() for field in line.split("|")]
                if len(fields) != 3:
                    raise ValueError("invalid scene manifest entry: " + line)
                entries.append(tuple(fields))
    return entries


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--exe", required=True)
    parser.add_argument("--prefs", required=True)
    parser.add_argument("--update", action="store_true")
    parser.add_argument("--check", action="store_true")
    parser.add_argument("entry", nargs="*", help="optional input style name")
    args = parser.parse_args()

    entries = read_manifest()
    if args.entry:
        if len(args.entry) != 3:
            parser.error("entry requires input, style and name")
        entries = [entry for entry in entries if entry == tuple(args.entry)]
        if not entries:
            print("no matching scene golden", file=sys.stderr)
            return 1

    os.makedirs(EXPECTED, exist_ok=True)
    failures = 0
    for input_path, style, name in entries:
        command = [
            args.exe,
            args.prefs,
            os.path.join(REPO, input_path),
            style,
        ]
        process = subprocess.run(command, capture_output=True, text=True, timeout=600)
        if process.returncode:
            print("FAIL    %s/%s: exit %d\n%s" %
                  (input_path, style, process.returncode, process.stderr))
            failures += 1
            continue

        expected = os.path.join(EXPECTED, name + ".dump")
        if args.update:
            with open(expected, "w", encoding="utf-8", newline="\n") as baseline:
                baseline.write(process.stdout)
            print("UPDATED %s/%s" % (input_path, style))
            continue
        if not os.path.exists(expected):
            print("FAIL    %s/%s: no baseline %s" % (input_path, style, expected))
            failures += 1
            continue
        with open(expected, encoding="utf-8") as baseline:
            if baseline.read() != process.stdout:
                print("FAIL    %s/%s: scene dump differs" % (input_path, style))
                failures += 1
            else:
                print("ok      %s/%s" % (input_path, style))
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
