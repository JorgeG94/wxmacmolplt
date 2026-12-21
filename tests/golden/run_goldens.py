#!/usr/bin/env python3
"""Golden-output regression tests for wxMacMolPlt.

Each input listed in manifest.txt is read headless, by the core-only
core_dump (--core-dump) or by the app (--app, wxMacMolPlt --golden-dump
<input> <output>), and the dump is compared with
expected/<input name>.dump. Numbers are compared with a tolerance so
harmless floating-point differences between platforms don't fail the tests;
everything else must match exactly.

    run_goldens.py --core-dump PATH --prefs XML   # check every input
    run_goldens.py --app PATH water.log           # check inputs whose name matches
    run_goldens.py --app PATH --update            # regenerate expected dumps

Exit status is 0 when every checked input matches.
"""

import argparse
import math
import os
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
MANIFEST = os.path.join(HERE, "manifest.txt")
EXPECTED = os.path.join(HERE, "expected")

# Tolerances (relative, absolute) by kind of value:
# - energies are doubles parsed from the output: should match essentially exactly
# - grid values are computed in single precision (threads, possibly FMA): loose
# - everything else is single precision, parsed or lightly computed
ENERGY_TOL = (1e-12, 1e-12)
GRID_TOL = (1e-4, 1e-5)
DEFAULT_TOL = (1e-6, 1e-9)
MAX_REPORTED = 15


def read_manifest():
    inputs = []
    with open(MANIFEST) as f:
        for line in f:
            line = line.split("#", 1)[0].strip()
            if line:
                inputs.append(line)
    return inputs


def expected_path(rel_input):
    return os.path.join(EXPECTED, os.path.basename(rel_input) + ".dump")


def run_dump(command, rel_input, out_path):
    """command is the dump program plus the arguments that precede the input."""
    proc = subprocess.run(
        command + [os.path.join(REPO, rel_input), out_path],
        capture_output=True, text=True, timeout=600)
    return proc.returncode, proc.stderr


def to_number(token):
    try:
        value = float(token)
    except ValueError:
        return None
    return value if math.isfinite(value) else None


def numbers_close(a, b, tol):
    rel, absolute = tol
    return abs(a - b) <= absolute + rel * max(abs(a), abs(b))


def tolerance_for(section, line):
    key = line.strip().split(":", 1)[0]
    if key in ("energy", "energy_value"):
        return ENERGY_TOL
    if section.startswith("grid"):
        return GRID_TOL
    return DEFAULT_TOL


def compare(expected_lines, actual_lines):
    """Returns a list of human-readable differences (empty when they match)."""
    diffs = []
    if len(expected_lines) != len(actual_lines):
        diffs.append("line count: expected %d, got %d"
                     % (len(expected_lines), len(actual_lines)))
    section = ""
    for lineno, (exp, act) in enumerate(zip(expected_lines, actual_lines), 1):
        if not exp.startswith(" "):
            section = exp.split(":", 1)[0]
        if exp == act:
            continue
        exp_tokens, act_tokens = exp.split(), act.split()
        problem = None
        if len(exp_tokens) != len(act_tokens):
            problem = "different number of fields"
        else:
            for e, a in zip(exp_tokens, act_tokens):
                ne, na = to_number(e), to_number(a)
                if ne is not None and na is not None:
                    if not numbers_close(ne, na, tolerance_for(section, exp)):
                        problem = "%s != %s" % (e, a)
                        break
                elif e != a:
                    problem = "%r != %r" % (e, a)
                    break
        if problem:
            diffs.append("line %d [%s]: %s\n      expected: %s\n      actual:   %s"
                         % (lineno, section, problem, exp.strip()[:120], act.strip()[:120]))
    return diffs


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--app", help="path to the wxMacMolPlt executable")
    parser.add_argument("--core-dump", help="path to the core_dump executable")
    parser.add_argument("--prefs", help="default preferences XML (with --core-dump)")
    parser.add_argument("--update", action="store_true", help="rewrite the expected dumps")
    parser.add_argument("filters", nargs="*", help="only inputs whose path contains one of these")
    args = parser.parse_args()
    if bool(args.app) == bool(args.core_dump):
        parser.error("give exactly one of --app and --core-dump")
    if args.core_dump:
        if not args.prefs:
            parser.error("--core-dump needs --prefs")
        command = [args.core_dump, args.prefs]
    else:
        command = [args.app, "--golden-dump"]

    inputs = read_manifest()
    if args.filters:
        inputs = [i for i in inputs if any(f in i for f in args.filters)]
        if not inputs:
            print("no inputs match %s" % args.filters)
            return 1

    os.makedirs(EXPECTED, exist_ok=True)
    failures = 0
    with tempfile.TemporaryDirectory() as tmp:
        for rel_input in inputs:
            name = os.path.basename(rel_input)
            out_path = os.path.join(tmp, name + ".dump")
            status, stderr = run_dump(command, rel_input, out_path)
            if not os.path.exists(out_path):
                print("FAIL    %s: no dump written (exit %d)\n%s" % (rel_input, status, stderr))
                failures += 1
                continue
            with open(out_path) as f:
                actual = f.read().splitlines()

            if args.update:
                with open(expected_path(rel_input), "w") as f:
                    f.write("\n".join(actual) + "\n")
                print("UPDATED %s (exit %d)" % (rel_input, status))
                continue

            if not os.path.exists(expected_path(rel_input)):
                print("FAIL    %s: no expected dump; run with --update" % rel_input)
                failures += 1
                continue
            with open(expected_path(rel_input)) as f:
                expected = f.read().splitlines()

            diffs = compare(expected, actual)
            if diffs:
                failures += 1
                print("FAIL    %s: %d difference(s)" % (rel_input, len(diffs)))
                for d in diffs[:MAX_REPORTED]:
                    print("    " + d)
                if len(diffs) > MAX_REPORTED:
                    print("    ... %d more" % (len(diffs) - MAX_REPORTED))
                if stderr.strip():
                    print("    stderr:\n" + stderr)
            else:
                print("ok      %s" % rel_input)

    if not args.update:
        print("\n%d of %d inputs passed" % (len(inputs) - failures, len(inputs)))
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
