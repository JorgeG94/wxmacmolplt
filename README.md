[![CI](https://github.com/JorgeG94/wxmacmolplt/actions/workflows/ci.yml/badge.svg)](https://github.com/JorgeG94/wxmacmolplt/actions/workflows/ci.yml)

wxMacMolPlt is a molecular visualization program for GAMESS and other quantum
chemistry output: geometries, trajectories, normal modes, orbitals, densities
and electrostatic potentials, plus a GAMESS input builder. It is a wxWidgets
rewrite of MacMolPlt by Brett Bode's research group at Iowa State University.
The source code is released under the terms of the LICENSE file in this
directory.

A damaged or incomplete file is refused with a message that says what is wrong
and where, rather than opened in part. That includes the log of a GAMESS job
that is still running or was killed.

*Subwindow > Input Builder* writes input files for GAMESS, metalquicha
(`.json`) and terco (`.toml` with its `.xyz`), as chosen at its top. For the
last two it shows a live preview of the files for the molecule on show and a
list of what the program would refuse. Given the path of the
`mqc` or `terco` executable it also saves and runs the calculation on this
machine, shows the log, and opens the result (Linux and macOS; untested on
Windows).

*Workflows > Transition State Setup* goes from a reactant to a guess at a
transition state in four steps: draw or open the reactant and clean it up; make
the product from it by changing bonds, or draw or open one, whose atoms are then
matched to the reactant's; make the path between them, in even steps of the
distances between atoms (IDPP) or along straight lines; and pick a structure with
the slider, which shows the lengths of the bonds that break and form. The Input
Builder then opens on it, set to search for a saddle point. and compute its
frequencies.

*Workflows > Confirm Transition State* goes on from there: it sets up the saddle
search and the frequencies, reads the result into the document and says whether
the imaginary mode connects the reactant and the product. It lists what the mode
does to each bond that breaks or forms, and shows the mode as arrows towards the
product or as an animation.

For fragmented calculations, *Workflows > Fragments* divides the molecule: one
fragment per molecule, a limit on the size, or a number of fragments, cutting
bonds where it must. It lists the fragments, also those of metalquicha decks and
outputs and of GAMESS FMO inputs, and shows the selected ones alone. *View >
Color by Fragment* colours them and marks the bonds they cut. The Input Builder
writes them into a metalquicha input, for a many-body expansion or FMO.

*Workflows > Z-Matrix* builds and edits a molecule by bond lengths, angles and
dihedrals: click an atom to add the next one to it, edit any value in the table,
or turn a group with the slider. The three atoms that place the selected one are
ringed in the molecule. It also reads a z-matrix pasted from a GAMESS or Gaussian
input, with its variables, which become plain numbers.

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
