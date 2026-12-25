#!/usr/bin/env python3
"""Compare the core's fragmenter with references from metalquicha's Fortran one.

The references come from the Fortran program alone: --update needs it, and
never runs the core's code.
"""

import argparse
import difflib
import json
import os
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
MANIFEST = os.path.join(HERE, "fragmenter_manifest.txt")
EXPECTED = os.path.join(HERE, "fragmenter_expected")
SUMMARY = "--- summary ---\n"

# A phrase of each of the Fortran program's refusals, and the core's kind.
REFUSALS = [
    ("has unknown element", "UnknownElement"),
    ("has a coordinate that is not a number", "BadCoordinate"),
    ("are at the same place", "CoincidentAtoms"),
    ("the first line is not an atom count", "InvalidInput"),
    ("cannot read atom", "InvalidInput"),
    ("must not be negative", "InvalidOption"),
    ("a fragment count sets the size bound", "FragmentCountWithSize"),
    ("which does not exist", "NoSuchAtom"),
    ("is given two charges", "ConflictingCharges"),
    ("multi-centre bond, so their charges", "UnknownCharges"),
    ("state the system charge with --charge", "ChargeNotGiven"),
    ("the formal charges found add up to", "ChargeMismatch"),
    ("the structure ends as one fragment", "SingleFragment"),
    ("with a cut too many", "SharedCaps"),
    ("is impossible for fragment", "ImpossibleMultiplicity"),
    ("has an odd number of electrons", "OddElectrons"),
]


def read_manifest():
    entries = []
    with open(MANIFEST, encoding="utf-8") as manifest:
        for raw in manifest:
            line = raw.split("#", 1)[0].strip()
            if line:
                fields = [field.strip() for field in line.split("|")]
                if len(fields) != 3:
                    raise ValueError("invalid fragmenter manifest entry: " + line)
                entries.append(tuple(fields))
    return entries


def from_fortran(program, input_path, options):
    """The reference text of one case."""
    with tempfile.TemporaryDirectory() as work:
        deck = os.path.join(work, "deck.json")
        process = subprocess.run(
            [program, os.path.join(REPO, input_path), "-o", deck] + options,
            capture_output=True, text=True, timeout=600)
        if process.returncode == 0:
            with open(deck, encoding="utf-8") as written:
                text = written.read()
            # The deck lies elsewhere, so it names the geometry by its full path.
            text = text.replace(os.path.join(REPO, input_path), os.path.basename(input_path))
            log = [line for line in process.stdout.splitlines(True)
                   if not line.startswith("wrote ")]
            return text + SUMMARY + "".join(log)
        message = process.stdout.strip() or process.stderr.strip()
        for phrase, kind in REFUSALS:
            if process.returncode == 1 and phrase in message:
                return "refusal: %s\n%s\n" % (kind, message.replace(REPO + os.sep, ""))
        raise RuntimeError("%s failed (%d):\n%s%s" %
                           (program, process.returncode, process.stdout, process.stderr))


def from_core(exe, input_path, options):
    process = subprocess.run([exe, os.path.join(REPO, input_path)] + options,
                             capture_output=True, text=True, timeout=600)
    if process.returncode not in (0, 3):
        raise RuntimeError("exit %d\n%s" % (process.returncode, process.stderr))
    return process.stdout


def parsed(text):
    """What must agree: a refusal's kind, or the deck and the summary."""
    if text.startswith("refusal: "):
        return text.split("\n", 1)[0]
    deck, summary = text.split(SUMMARY)
    return json.loads(deck), summary


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--exe", help="the fragment_dump test program")
    parser.add_argument("--reference", help="the Fortran mqc-fragmenter, for --update")
    parser.add_argument("--update", action="store_true")
    parser.add_argument("names", nargs="*", help="cases to run; all by default")
    args = parser.parse_args()
    if args.update and not args.reference:
        parser.error("--update takes its answers from --reference, the Fortran mqc-fragmenter")
    if not args.update and not args.exe:
        parser.error("--exe is required")

    entries = read_manifest()
    if args.names:
        entries = [entry for entry in entries if entry[2] in args.names]
        if len(entries) != len(set(args.names)):
            print("no such fragmenter golden", file=sys.stderr)
            return 1

    os.makedirs(EXPECTED, exist_ok=True)
    failures = 0
    for input_path, option_text, name in entries:
        options = option_text.split()
        expected = os.path.join(EXPECTED, name + ".ref")
        if args.update:
            text = from_fortran(os.path.abspath(args.reference), input_path, options)
            with open(expected, "w", encoding="utf-8", newline="\n") as reference:
                reference.write(text)
            print("UPDATED", name)
            continue
        if not os.path.exists(expected):
            print("FAIL    %s: no reference %s" % (name, expected))
            failures += 1
            continue
        with open(expected, encoding="utf-8") as reference:
            want = reference.read()
        got = from_core(args.exe, input_path, options)
        if parsed(got) == parsed(want):
            print("ok     ", name)
        else:
            failures += 1
            print("FAIL    %s" % name)
            sys.stdout.writelines(difflib.unified_diff(
                want.splitlines(True), got.splitlines(True), "Fortran", "core"))
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
