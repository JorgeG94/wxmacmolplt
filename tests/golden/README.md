# Golden-output tests

These tests pin down what wxMacMolPlt reads from files and computes from
them. Each input in `manifest.txt` is opened by the app in headless mode:

```sh
wxMacMolPlt --golden-dump <input> <output>
```

The input goes through the same `MolDisplayWin::OpenFile` path as the GUI, in
a window that is never shown, using default preferences only. The dump
(`src/GoldenDump.cpp`) contains:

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
python3 tests/golden/run_goldens.py --app build-cmake/src/wxMacMolPlt.app/Contents/MacOS/wxMacMolPlt
```

## When output changes on purpose

Regenerate the references and review the diff before committing it:

```sh
python3 tests/golden/run_goldens.py --app <executable> --update
git diff tests/golden/expected
```

## Adding an input

Put the file under `tests/golden/inputs/` (or reference one under `samples/`),
add its path to `manifest.txt`, run with `--update`, and check the new dump
looks right. File names must be unique.
