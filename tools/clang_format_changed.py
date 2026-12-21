#!/usr/bin/env python3
"""Check that the lines a change touches follow .clang-format.

Only changed lines are checked; unchanged lines in a touched file are never
reformatted. Run it through pre-commit (staged changes), or by hand:

    python tools/clang_format_changed.py              # staged changes
    python tools/clang_format_changed.py --base REF   # working tree vs REF
    python tools/clang_format_changed.py --fix        # rewrite staged lines

It uses the clang-format version installed next to this interpreter (the one
pinned in .pre-commit-config.yaml), not whatever is first on PATH.
"""

import argparse
import os
import shutil
import sys

try:
    from clang_format.git_clang_format import main as git_clang_format
except ImportError:
    sys.exit("clang-format is not installed here: pip install 'clang-format==18.1.8'")

EXTENSIONS = "c,cc,cpp,cxx,h,hh,hpp,hxx,m,mm"


def find_binary():
    bindir = os.path.dirname(sys.executable)
    found = shutil.which("clang-format", path=bindir + os.pathsep + os.environ.get("PATH", ""))
    if not found:
        sys.exit("clang-format executable not found next to " + sys.executable)
    return found


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--base", help="compare the working tree with this commit instead of the index")
    parser.add_argument("--fix", action="store_true", help="rewrite the changed lines instead of failing")
    args = parser.parse_args()

    argv = ["git-clang-format", "--binary", find_binary(), "--extensions", EXTENSIONS]
    if not args.base:
        argv.append("--staged")
    if not args.fix:
        argv.append("--diff")
    if args.base:
        argv.append(args.base)
    sys.argv = argv
    status = git_clang_format()
    if status and not args.fix:
        print("Changed lines are not formatted. Apply the diff above with:\n"
              "    pip install clang-format==18.1.8 && python tools/clang_format_changed.py --fix\n"
              "then git add the files again.", file=sys.stderr)
    return status


if __name__ == "__main__":
    sys.exit(main())
