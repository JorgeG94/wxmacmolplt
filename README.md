[![CI](https://github.com/JorgeG94/wxmacmolplt/actions/workflows/ci.yml/badge.svg)](https://github.com/JorgeG94/wxmacmolplt/actions/workflows/ci.yml)

wxMacMolPlt is a molecular visualization program for GAMESS and other quantum
chemistry output: geometries, trajectories, normal modes, orbitals, densities
and electrostatic potentials, plus a GAMESS input builder. It is a wxWidgets
rewrite of MacMolPlt by Brett Bode's research group at Iowa State University.
The source code is released under the terms of the LICENSE file in this
directory.

*Subwindow > Metalquicha and terco Input* writes input files for metalquicha
(`.json`) and terco (`.toml` with its `.xyz`) from the molecule on show, with a
live preview and a list of what the program would refuse. Given the path of the
`mqc` or `terco` executable it also saves and runs the calculation on this
machine, shows the log, and opens the result (Linux and macOS; untested on
Windows).

An HTML manual (`MacMolPlt_Manual.html`) includes a quick walkthrough of the
program's capabilities.

## Building

Requirements: a C++17 compiler, CMake 3.21 or later, wxWidgets 3.2 or later
built with OpenGL support, GLEW, and OpenGL/GLU. Ninja is recommended.

macOS (Homebrew):

```sh
brew install cmake ninja wxwidgets glew
cmake -S . -B build -G Ninja
cmake --build build
open build/src/wxMacMolPlt.app
```

Debian/Ubuntu:

```sh
sudo apt install cmake ninja-build g++ libwxgtk3.2-dev libglew-dev libglu1-mesa-dev
cmake -S . -B build -G Ninja
cmake --build build
./build/bin/wxmacmolplt
```

On Linux the build tree mirrors the install layout (`bin/` and
`share/wxmacmolplt/`), so the program finds its resources when run from it.
`cmake --install build --prefix <dir>` installs it.

## Releases

Packaged builds of this fork (version 8.0.0, based on Brett Bode's wxMacMolPlt)
come as a macOS zip (Apple silicon, macOS 15 or later) and a Linux x86_64
AppImage. They are unofficial and not notarized.

To cut one, set the version in `CMakeLists.txt`, `src/core/model/Globals.h` and
`pyproject.toml` (they must agree), then tag the commit and push the tag:

```sh
git tag v8.0.0          # or a suffix, such as v8.0.0-rc1
git push origin v8.0.0
```

`.github/workflows/release.yml` builds, tests and packages both, and creates a
*draft* release; check it and publish it on GitHub. Pushing a `feat/release-*`
branch builds the packages as workflow artifacts without a release.

**macOS.** Unzip and move `wxMacMolPlt.app` to Applications. macOS blocks it the
first time: open it once, then choose *Open Anyway* in *System Settings >
Privacy & Security*. Or remove the download mark:

```sh
xattr -dr com.apple.quarantine /Applications/wxMacMolPlt.app
```

**Linux.** Needs glibc 2.39 or later (Ubuntu 24.04 or newer), GTK 3, OpenGL and
an X server (XWayland on Wayland):

```sh
chmod +x wxMacMolPlt-*-linux-x86_64.AppImage
./wxMacMolPlt-*-linux-x86_64.AppImage   # without FUSE: add --appimage-extract-and-run
```

## Core library only

The science core (readers, orbitals, grids, GAMESS input model) builds on its own,
without wxWidgets, OpenGL or GLEW:

```sh
cmake -S . -B build-core -G Ninja -DMMP_BUILD_APP=OFF
cmake --build build-core
ctest --test-dir build-core
```

## Python

The core is also a Python package (`pip install .` builds it, no GUI
libraries needed):

```python
import macmolplt

mol = macmolplt.read("samples/water.log")     # GAMESS, Molden, XYZ, PDB, CML, metalquicha, terco, ...
frame = mol.frame(-1)
frame.energy, frame.atomic_numbers, frame.coordinates    # Hartree, Angstrom
orbs = frame.orbital_sets[0]
orbs.energies, orbs.symmetries, orbs.coefficients        # NumPy arrays
grid = mol.orbital_grid(orbs.num_occupied_alpha - 1, points=40)   # HOMO
grid.values, grid.origin, grid.spacing
mol.total_density_grid(), mol.mep_grid()
```

## Publication images

A still picture of the atoms and bonds, drawn on the CPU with soft shadows and
thin outlines (no OpenGL; surfaces, labels and arrows are not drawn yet and are
listed). In the app, File > Export Publication Image... shows a preview of the
current view and saves it as PNG or TIFF at the size and DPI you choose, on a
white or transparent background. From the command line:

```sh
wxmacmolplt --publication-image <input> <preset> <out.png> [WIDTHxHEIGHT]
```

The presets are `soft`, `flat` and `glossy`; add `+wireframe` for a stick
picture and `+transparent` for a transparent background (the default is white).
The view is the one the file opens with, not one you turned in the app. A display is still needed (`xvfb-run`
on a Linux machine without one).

## Tests

Golden-output regression tests check what the program reads from files and
computes from them (see `tests/golden/README.md`):

```sh
cd build && ctest --output-on-failure
```

Set `MMP_FRAME_TIMING=1` when running the app to print frame times to stderr.

## Logs for bug reports

Warnings and errors from the program are printed to stderr. To collect more for
a bug report, set `MMP_LOG` to `debug`, `info`, `warning` (the default),
`error` or `off`, and `MMP_LOG_FILE` to append to a file instead:

```sh
MMP_LOG=info MMP_LOG_FILE=macmolplt.log wxmacmolplt
```

The log names the files you opened; check it before you send it.
