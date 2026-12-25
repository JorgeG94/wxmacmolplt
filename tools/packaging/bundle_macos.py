#!/usr/bin/env python3
"""Makes a macOS app bundle self-contained.

    bundle_macos.py APP FORMULAE_FILE

Copies every library the program needs from outside the system into
Contents/Frameworks, following dependencies (including @rpath and @loader_path
references), rewrites the load paths, and copies the license files of the
Homebrew formulae. A formula without one is an error.
The names of the Homebrew formulae copied from go to FORMULAE_FILE. Signatures
are invalid afterwards: the caller must sign the bundle again.
"""

import os
import re
import shutil
import subprocess
import sys

SYSTEM_PREFIXES = ("/usr/lib/", "/System/")
BUNDLED_PREFIX = "@executable_path/../Frameworks/"
MACHO_MAGICS = (b"\xcf\xfa\xed\xfe", b"\xca\xfe\xba\xbe", b"\xce\xfa\xed\xfe")
# License texts for formulae whose kegs have none. wxwidgets/licence.txt and
# lgpl.txt, which it refers to, are docs/licence.txt and docs/lgpl.txt of the
# wxWidgets source, unchanged: github.com/wxWidgets/wxWidgets, tag v3.3.1.
OWN_LICENSES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "licenses")


def tool(*args):
    result = subprocess.run(args, capture_output=True, text=True)
    if result.returncode != 0:
        sys.exit("bundle_macos: %s failed:\n%s" % (" ".join(args), result.stderr))
    return result.stdout


def load_commands(path):
    """Returns (dependencies, rpaths, install name or None) of a Mach-O file."""
    deps, rpaths, install_name, command = [], [], None, None
    for line in tool("otool", "-l", path).splitlines():
        fields = line.split()
        if len(fields) >= 2 and fields[0] == "cmd":
            command = fields[1]
            continue
        match = re.match(r"\s+(?:name|path) (.*) \(offset \d+\)$", line)
        if not match:
            continue
        value = match.group(1)
        if command == "LC_RPATH":
            rpaths.append(value)
        elif command == "LC_ID_DYLIB":
            install_name = value
        elif command in ("LC_LOAD_DYLIB", "LC_LOAD_WEAK_DYLIB", "LC_REEXPORT_DYLIB",
                         "LC_LAZY_LOAD_DYLIB", "LC_LOAD_UPWARD_DYLIB"):
            deps.append(value)
    return deps, rpaths, install_name


def expand(path, loader, executable):
    """Expands @loader_path and @executable_path as dyld would."""
    path = path.replace("@loader_path", os.path.dirname(loader), 1)
    return path.replace("@executable_path", os.path.dirname(executable), 1)


def resolve(dep, loader, loader_rpaths, executable, executable_rpaths):
    """Returns the file on this machine that loader's dependency dep names."""
    if dep.startswith("@rpath/"):
        rest = dep[len("@rpath/"):]
        candidates = [os.path.join(expand(r, loader, executable), rest)
                      for r in loader_rpaths]
        candidates += [os.path.join(expand(r, executable, executable), rest)
                       for r in executable_rpaths]
        # A library that references a sibling without an rpath of its own.
        candidates.append(os.path.join(os.path.dirname(loader), rest))
    else:
        candidates = [expand(dep, loader, executable)]
    for candidate in candidates:
        if os.path.isfile(candidate):
            return os.path.realpath(candidate)
    sys.exit("bundle_macos: cannot resolve %s needed by %s; tried %s"
             % (dep, loader, ", ".join(candidates)))


def bundle(app, executable):
    """Returns the files copied into the bundle, as {source: file name}."""
    frameworks = os.path.join(app, "Contents", "Frameworks")
    os.makedirs(frameworks, exist_ok=True)
    executable_rpaths = load_commands(executable)[1]
    names = {}  # real path of a library -> its file name in Frameworks
    queue = [(executable, executable)]  # (original location, file in the bundle)
    while queue:
        source, target = queue.pop(0)
        deps, rpaths, install_name = load_commands(target)
        changes = []
        for dep in deps:
            if dep.startswith(SYSTEM_PREFIXES) or dep == install_name:
                continue
            real = resolve(dep, source, rpaths, executable, executable_rpaths)
            if real not in names:
                name = os.path.basename(dep)
                copy = os.path.join(frameworks, name)
                if os.path.exists(copy):
                    sys.exit("bundle_macos: two different libraries are named " + name)
                shutil.copyfile(real, copy)
                os.chmod(copy, 0o755)
                names[real] = name
                queue.append((real, copy))
            changes += ["-change", dep, BUNDLED_PREFIX + names[real]]
        if target != executable:
            changes += ["-id", BUNDLED_PREFIX + os.path.basename(target)]
        # One -delete_rpath removes one LC_RPATH, so repeats are listed again.
        for rpath in sorted(set(rpaths)):
            for _ in range(rpaths.count(rpath)):
                tool("install_name_tool", "-delete_rpath", rpath, target)
        if changes:
            tool("install_name_tool", *changes, target)
    return names


def is_macho(path):
    with open(path, "rb") as stream:
        return stream.read(4) in MACHO_MAGICS


def verify(app, executable):
    """Fails if any Mach-O in the bundle still depends on something outside it."""
    problems = []
    for directory, _, files in os.walk(app):
        for file in files:
            path = os.path.join(directory, file)
            if os.path.islink(path) or not is_macho(path):
                continue
            deps, rpaths, install_name = load_commands(path)
            for value in deps + rpaths + ([install_name] if install_name else []):
                if "/opt/homebrew" in value or "/usr/local" in value:
                    problems.append("%s refers to %s" % (path, value))
            for dep in deps:
                if dep.startswith(SYSTEM_PREFIXES):
                    continue
                if (not dep.startswith(BUNDLED_PREFIX)
                        or not os.path.isfile(expand(dep, path, executable))):
                    problems.append("%s needs %s, which is not in the bundle" % (path, dep))
    if problems:
        sys.exit("bundle_macos:\n" + "\n".join(problems))


def copy_licenses(app, sources):
    """Copies the license files at the top of each Homebrew keg used, or else
    those kept in OWN_LICENSES. Returns the formula names."""
    destination = os.path.join(app, "Contents", "Resources", "licenses", "bundled")
    os.makedirs(destination, exist_ok=True)
    kegs = {}
    for source in sources:
        match = re.match(r"(.*/Cellar/([^/]+)/([^/]+))/", source)
        if not match:
            sys.exit("bundle_macos: %s is not from a Homebrew keg, license unknown" % source)
        kegs[match.group(2)] = (match.group(1), match.group(3))
    listing = []
    for formula, (keg, version) in sorted(kegs.items()):
        found = [os.path.join(keg, f) for f in sorted(os.listdir(keg))
                 if re.match(r"(LICEN[CS]E|COPYING|COPYRIGHT|NOTICE)", f, re.IGNORECASE)
                 and os.path.isfile(os.path.join(keg, f))]
        # A versioned formula, such as wxwidgets@3.2, has the same license.
        own = os.path.join(OWN_LICENSES, formula.split("@")[0])
        if not found and os.path.isdir(own):
            found = [os.path.join(own, f) for f in sorted(os.listdir(own))]
        if not found:
            sys.exit("bundle_macos: no license file in the %s keg (%s) and none in %s"
                     % (formula, keg, own))
        for path in found:
            shutil.copyfile(path, os.path.join(destination, "%s-%s"
                                               % (formula, os.path.basename(path))))
        listing.append("%s %s" % (formula, version))
    with open(os.path.join(destination, "libraries.txt"), "w") as stream:
        stream.write("Libraries from Homebrew in Contents/Frameworks:\n"
                     + "\n".join(listing) + "\n")
    return sorted(kegs)


def main():
    if len(sys.argv) != 3:
        sys.exit("usage: bundle_macos.py APP FORMULAE_FILE")
    app = os.path.abspath(sys.argv[1])
    executable = os.path.join(app, "Contents", "MacOS", "wxMacMolPlt")
    names = bundle(app, executable)
    verify(app, executable)
    formulae = copy_licenses(app, names)
    with open(sys.argv[2], "w") as stream:
        stream.write("\n".join(formulae) + "\n")
    print("Bundled %d libraries: %s" % (len(names), ", ".join(sorted(names.values()))))


if __name__ == "__main__":
    main()
