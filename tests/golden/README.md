# Golden-output tests

These tests pin down what wxMacMolPlt reads from files and computes from
them. Each input in `manifest.txt` is read by the core alone, with no display:

```sh
core_dump <preferences.xml> <input> <output>
```

These are the `golden/` CTest entries; they also run in the core-only build.
The `golden-app/` entries run the same inputs against the same references
through the app, which goes through the `MolDisplayWin::OpenFile` path of the
GUI in a window that is never shown:

```sh
wxMacMolPlt --golden-dump <input> <output>
```

Both use default preferences only and produce the same bytes. The dump
(`src/core/model/GoldenDump.cpp`) contains:

- every frame: energies, atoms, bonds, gradient, vibrations, orbital sets
- the basis set
- for small basis sets: HOMO, LUMO, total density and MEP grids on the current
  frame, plus the triangle counts from contouring them
- the GAMESS input deck regenerated from the parsed options

`expected/` holds the reference dumps. `run_goldens.py` compares numbers with
tolerances that depend on the kind of value (energies near-exact, grid values
loose) and everything else exactly.

## Running

```sh
cmake --build build-cmake && (cd build-cmake && ctest --output-on-failure)
# or directly
python3 tests/golden/run_goldens.py --core-dump build-cmake/core_dump --prefs resources/MacMolPlt.Prefs.xml
```

## Publication images

```sh
wxMacMolPlt --publication-image <input> <preset> <output.png> [WIDTHxHEIGHT]
```

The `publication/` CTest entries render `publication_manifest.txt` with the
core's CPU ray tracer (`src/core/model/PublicationImage.cpp`; presets `soft`,
`flat` and `glossy`, with `+wireframe` and `+transparent`) and compare with
`publication_expected/`, with the strict rule of the image baselines below.
Update them with `run_render_goldens.py --publication --app <executable>
--update`. What the pixels must satisfy is also tested without the app by
`core/publication-image`.

## Image baselines

Stage 0 can also render fixed PNG baselines with the current legacy OpenGL
backend:

```sh
wxMacMolPlt --render-image <input> <style> <output.png> [WIDTHxHEIGHT]
```

Styles are the ones `ApplyRenderStyle` in `src/app/main.cpp` accepts:

- Molecule: `default` (also `ballstick`), `wireframe`, `labels`, `vibration`
  (arrows of the last normal mode), `gradient`, `highlight` (atoms 0 and 1
  selected, highlighting on), `highlight-halo` (those atoms ringed too, as for
  a peak of the NMR spectrum) and `symmetry-edit` (symmetry editing on, for a
  file with a point group).
- Restyle surfaces already in the file (log files have none, so these render
  like `default`): `surface-solid`, `surface-wire`, `surface-transparent`.
- Create a surface from the file's orbitals, with a 40-point grid:
  `orbital-solid`, `orbital-wire`, `orbital-transparent` (3D surface of the
  HOMO of the first orbital set), `orbital-beta` (the beta HOMO, solid),
  `density-mep` (solid total-density surface coloured by the electrostatic
  potential), `orbital-2d` (HOMO contours in the plane of the screen) and
  `density-1d` (total density along the line from atom 1 to atom 2),
  `orbital-2d-dashed` (as `orbital-2d`, negative contours dashed) and
  `orbital-2d-wide` (as `orbital-2d`, contours as cylinders).

The image manifest is `render_manifest.txt`; references live in
`render_expected/`. Generate or update them with:

```sh
python3 tests/golden/run_render_goldens.py \
  --app <executable> --update
```

CTest runs the reference comparison automatically when the app and Python 3
are available. On Linux `render/dark-mode-water-default` renders
`water-default` under `GTK_THEME=Adwaita:dark` and compares it with the same
reference, which fails if the dark-mode background inversion reaches
`--render-image`.

Images are drawn into an offscreen framebuffer at the requested size, and the
system's dark mode is ignored, so references made on any machine match. A
channel may differ by up to 24, and up to 4 pixels (silhouette pixels that GPUs
rasterize differently; Linux llvmpipe and an Apple GPU differ by 1) may differ
by more. The limit is an absolute count, not a fraction, so that it stays below
what a small regression changes: a wrong atom-number label changes about 24
pixels.

Surface images (`SHIFT_TOLERANT_STYLES` in `run_render_goldens.py`: the
`orbital-*` styles, `density-mep` and `density-1d`, plus `hbonds`) get one more allowance,
because contour and wire lines land one pixel apart on different GPUs (Linux
llvmpipe vs an Apple GPU: 1361 and 826 pixels in `water-orbital-wire` and
`water-orbital-2d`). A pixel that differs still matches if the actual pixel is
within tolerance of an expected pixel in the 3x3 block around it, and the
expected pixel is within tolerance of an actual pixel in that block. Both
directions are required, so a missing line does not pass. All other styles are
strict: a swapped label digit ("3" for "8") would be absorbed by the shift
rule, and surface styles draw no labels. A failure message gives the count
after the allowance and the direct count. Set `MMP_RENDER_FAILURES_DIR` to a
directory and a failing comparison saves the actual image and a difference
image (mismatches in red) there; CI uploads it.

`orbital-wire` (`COLOUR_GROUP_STYLES`) is compared by colour group instead of
exact shade. Where wire lines cross, which line wins a depth tie differs
between Linux llvmpipe and an Apple GPU, so a crossing pixel is `ff4242` on one
and `bf0303` on the other. In `water-orbital-wire` that gave 1361 direct
mismatches and 1087 after the shift allowance, of which 1081 were line pixels in
both images with a different shade (a radius of 3 would still leave 714: it is
shade, not position). `colour_group()` puts each pixel in one of `background`
(within 24 of the reference's corner pixel), `neutral` (channel spread below
40: grey, black), `red`, `green` or `blue` (dominant channel); the reference
has no spread between 16 and 63, so the threshold sits in a gap. A pixel
matches if the groups are equal, with the same symmetric 3x3 shift allowance
applied to groups. The limit for these styles is
`STYLE_PIXEL_LIMITS["orbital-wire"] = 16` instead of 4: the Apple GPU draws 5
line tips one pixel short (257,124; 542,124; 475,131; 257,475; 542,475) and the
count varies by a few pixels per run. The repository owner approved the colour
group rule and this limit for this style only. Swapped lobe colours (70694
mismatches), erased lines (76047) and a render with every 10th triangle's lines
skipped (54, 130 before the allowance) still fail.

`hbonds` is `default` under another name, used only by `exam30-hbonds`, so that
image alone gets the 1-pixel shift allowance (other `default` images stay
strict). On an Apple GPU 6 sphere and bond edge pixels differ directly and 2
after the allowance. The owner approved this.

`orbital-2d-wide` has a limit of 16 mismatched pixels (`STYLE_PIXEL_LIMITS`),
like `orbital-wire`: an Apple GPU draws the outer tips of the thick contours one
pixel longer or shorter (9 direct, 6 after the shift allowance). The owner
approved this limit for these two styles only.

## Fragmenter

`src/core/fragmenter/` is a C++ translation of metalquicha's
`tools/fragmenter` (Fortran) as of commit `47a9918`, built against pic
`v0.9.2`. The Fortran is the reference: where the two disagree, the C++ is
wrong. Each line of `fragmenter_manifest.txt` is an input, the options of the
Fortran program and a name; the `fragmenter/` CTest entries run it through the
core with `fragment_dump` and compare with `fragmenter_expected/<name>.ref`:

- a success is the Fortran's deck and its summary lines. The deck's fields
  (fragments, charges, multiplicities, cut bonds, detached atoms, the rest of
  its settings) and the summary must agree exactly;
- a refusal is the Fortran's message under the name of its kind. Only the kind
  is compared: the core words its messages for a window.

The references are written by the Fortran program only, never by the core:

```sh
cmake -S <metalquicha at 47a9918>/tools/fragmenter -B build-fragmenter
cmake --build build-fragmenter
python3 tests/golden/run_fragmenter_goldens.py \
  --update --reference build-fragmenter/mqc-fragmenter
```

Building the reference needs a Fortran compiler; building and testing this
repository does not. Some choices turn on the last digit of a coordinate, on
structures with a symmetry: a compiler that fuses multiply and add can split
them differently. The core's fragmenter is therefore built with
`-ffp-contract=off` on GCC and Clang (MSVC does not fuse by default). The
Fortran, built where its compiler fuses, may still differ on such structures.

## When output changes on purpose

Regenerate the references and review the diff before committing it:

```sh
python3 tests/golden/run_goldens.py --core-dump <core_dump> --prefs resources/MacMolPlt.Prefs.xml --update
git diff tests/golden/expected
```

## Adding an input

Put the file under `tests/golden/inputs/` (or reference one under `samples/`),
add its path to `manifest.txt`, run with `--update`, and check the new dump
looks right. File names must be unique.
