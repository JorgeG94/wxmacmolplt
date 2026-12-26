# Core cleanup plan

Status (2026-12-26): stages 0-9 are done except for what is listed here; each
stage's notes have the details. Every first-party target builds with
`-Wall -Wextra -Werror` on GCC and Clang (`MMP_WARNINGS_AS_ERRORS`, see
AGENTS.md); fixing what that found is in the history from e329285 to 45e9ef0.
Waiting for the owner:

- Stage 1 item 4: real sample files for MolPlt, Molekel, MOPAC, Tinker and
  GAMESS DRC/TRJ. Those readers are tested only with files written by hand.
- Stage 9: whether Python gets the file writers, and how (frame index, string
  or path).
- Stage 10: when to reformat everything, and the style choices.

Left as they are, none of them a known defect: the reader side and the CML
code of stage 7 do not use the keyword tables; `SCFTYP=NONE` decks still get
`CITYP=NONE` (needs the GAMESS documentation); headers were not checked with
include-what-you-use (stage 9).

Goal: make the old part of `src/core/` safe, readable and testable without
changing what it computes.
Read `AGENTS.md` first; the stage briefs below follow its rules (every commit
builds and passes, no reference changes without an explanation, one owner per
file).

## Scope

In scope: the old code in `src/core/model/`, `src/core/io/`,
`src/core/quantum/` and `src/core/api/` (57 files, 44.9k lines).

Out of scope, written in the renderer refactor and held to the `cpp-design`
standards already: `model/Scene*`, `SceneSurfaceGeometry*`, `ScenePick*`,
`ScenePicker*`, `Camera*`, `BondSites*`, and `src/core/text/`. Do not touch
them except to follow a renamed legacy type. `src/app` writers (XYZ, MDL,
VRML, POV in `FileExport.cpp`) and `third_party/` are also out of scope; stage 9
mentions the writers.

Where API changes are allowed:

- `src/core/api` (namespace `mmp`) is the contract with the Python package.
  Adding to it is fine. Changing or removing an existing function, field or
  exception type needs the owner's go-ahead and a matching change to
  `python/src/bindings.cpp` and `python/tests` in the same commit.
- The legacy headers (`Frame.h`, `MoleculeData.h`, `MyTypes.h`, `Prefs.h`, ...)
  are internal, but `src/app` and `src/render` use them (156 `Atoms[` and 28
  `Bonds[` uses in the app, 458 and 97 in the core). A stage that changes a
  member there keeps the old accessor working or edits the app files in the
  same commit; the brief must list those app files.

## State of the code

Measured on main at b806448. All of `src/core`: 162 `new T[]`, 229 `delete[]`,
281 `sprintf/strcpy/strcat`, 172 `#define`; also 339 `sscanf` (40 at fixed
offsets such as `sscanf(&Line[7], ...)`), 235 `throw`, 22 `catch (...)`.

- **Ownership.** `Frame`, `OrbitalRec`, `GradientData`, `Surface`, `Internals`,
  `XML` and `BufferFile` own raw arrays with hand-written constructors and
  destructors; none follows the rule of five. `Frame` has 49 `friend class`
  lines naming app dialogs, so its members are public in practice. `BasisSet`
  already uses `std::vector`: copy that style. `Frame` copies atoms with
  `memcpy` of non-trivial classes (`-Wclass-memaccess`, 6). 44
  `catch (std::bad_alloc)` and 79 `throw MemoryError()` guard `new`, which never
  returns null, so each `if (ptr) ... else throw MemoryError()` is dead code.
- **Strings.** 112 fixed `char` buffers (`char Out[133]`) filled by `sprintf`
  (107 in `InputData.cpp`, 97 in `BasisSet.cpp`). `ExeType` is `strcpy`ed from
  a file and `sprintf`ed into `char Out[133]` (`InputData.cpp:472`, `:885`): a
  long `EXETYP=` value should overflow the stack. A 150-character value did
  not reach the writer in my probe, so this is unconfirmed.
- **Errors.** Readers return `long` (0/1) and also throw `MemoryError`,
  `DataError`, `FileError`, `UserCancel`; none derives from `std::exception`.
  `catch (...)` blocks swallow errors and then use the result (bug 4).
  `WriteInputFile` returns 1 even when it failed (`InputData.cpp:4300-4335`).
  63 `MessageAlert` calls sit in core code (they go through the sink in
  `Messages.cpp`, the right mechanism, but they mix "report" with "return an
  error").
- **Size.** `OpenGAMESSlog` is 1342 lines (`Files.cpp:2555`), `OpenGAMESSInput`
  682, `OpenMKLFile` 591, `Orb3DSurface::CalculateGridStreamlined` 545,
  `BasisShell::GetLabel` 527, `OrbitalRec::RotateVectors` 517. 27 functions
  exceed 200 lines. `Files.cpp` also holds `MoleculeData::`/`SystemGroup::`
  methods that are not readers.
- **Globals, macros, types.** `gPreferences`/`gPrefDefaults` are used in six
  core files (37 uses). `InputData.h` has 50 `#define`s, `CML.h` 15,
  `Globals.h` 13 (`MAX`/`MIN`), `RysPolynomial.cpp` 25. Mac-era types remain
  (`Boolean` 41 uses, `Ptr`, `Str255`, `OSErr`). `typedef class X X;` x19,
  `using namespace std;` in `MMPPrefs.cpp`, a core signature with a UI type
  (`WriteInputFile(..., MolDisplayWin *)`).
- **Compiler warnings** (core-only Debug, `-Wall -Wextra -Wconversion -Wshadow`,
  unique, out-of-scope files excluded; about 750, of which `-Wall -Wextra`
  alone gives 190). Per file: `orbitals.cpp` 138, `Files.cpp` 90,
  `SurfaceBase.cpp` 66, `MoleculeData.cpp` 63, `InputData.cpp`/`.h` 83,
  `DataClasses.cpp` 47, `Frame.cpp` 27, `MEP.cpp` 26, `CML.cpp` 23,
  `Internals.cpp` 21, `MMPPrefs.cpp` 20. By kind: `-Wconversion` 318,
  `-Wfloat-conversion` 306, `-Wdeprecated-copy` 98 (`CPoint3D` has a copy
  constructor but no assignment), `-Wsign-compare` 43, `-Wunused-but-set-variable`
  27, `-Wshadow` 20, `-Wmisleading-indentation` 15 (`CML.cpp:1261-1297`,
  `DataClasses.cpp:851-1038`: cosmetic), `-Wclass-memaccess` 6,
  `-Wstringop-truncation` 3 (`Files.cpp:4841-4850`, `strncpy` without a
  terminator). The conversion noise is last; read the rest.
- **clang-tidy** (`clang-analyzer-*`, `bugprone-*`; cppcheck is not installed):
  182 unique findings, mostly 48 dead stores and 41 switches without default.
  Unconfirmed leads, to be checked by the stage that touches the file:
  `Geometries.cpp:61,74` (`delete` of `new float[]` in `Matrix2D`),
  `Frame.cpp:991`, `orbitals.cpp:2172,2655` (leaks on exception paths),
  `InputData.cpp:3252` (null object), `Math3D.cpp:530`, `BasisSet.cpp:233,282`
  (garbage return), `MMPPrefs.cpp:703-707`, uninitialised arguments at
  `Files.cpp:3505-3582` and `orbitals.cpp:1670,1911,3340`.

## What protects what

| Part | Protected by | Gaps |
| --- | --- | --- |
| GAMESS log readers (`OpenGAMESSlog`, IRC) | 49 `golden/exam*`, `sample.irc`, `water.log`, `scene/`, `core/readers`, pytest | error paths: truncated or malformed files (no test) |
| GAMESS input reader and deck writer | `golden/water_rhf.inp` (dump includes the regenerated deck) | only one input file; options not present in `water_rhf.inp` are not written; deck writer for other run types only through the 49 logs' parsed options |
| XYZ, PDB, MDL mol, Molden | one golden each (`ethanol*`, `geoconv.molden` in `core/readers`) | Molden is not in the golden manifest; no energy check (see bug 2) |
| MolPlt, Molekel, MOPAC arc/mop, GAMESS DRC/TRJ, Tinker, SIMOMM | none (`molplt_no_atoms.txt` only checks that a bad file fails) | no fixtures |
| CML reader/writer | `core/readers` gradient round trip for exam02 and exam10 (`readPrefs=false`) | no golden for CML; basis set, input options, preferences, orbitals, surfaces, vibrations are not compared; `readPrefs=true` is never exercised |
| Frame, bonding, `SetBonds` | goldens (atoms, bonds), `scene/` | symmetry operations, `MoleculeData` editing methods |
| Orbitals, grids, contouring | goldens (HOMO/LUMO/density/MEP grids and triangle counts for small basis sets), `core/basis`, `core/contours`, `core/surface-*`, `MMP_THREADS=64` pass | large basis sets, `RotateVectors`, MEP, 2D/1D surfaces beyond the images |
| Preferences XML | none in core (images use defaults) | `ReadMMPPrefs`/`WriteMMPPrefs` round trip |
| `src/core/api` | `python/tests` (144 lines, 8 tests) | no writer, no error path beyond three cases |

Under ASan/UBSan the core-only build runs 19 CTest tests: 17 pass and
`core/readers` and `scene/exam02-gradient` fail on a leak (bug 3). Seven of the
19 also print UBSan reports that do not fail the test (bugs 5 and 6). The app
build under ASan passes 55 of the 56 `golden/` tests; `golden/exam40.log` fails
on bug 3.

## Defects found

Measured with:

```sh
cmake -S . -B build-asan -G Ninja -DCMAKE_BUILD_TYPE=RelWithDebInfo -DMMP_BUILD_APP=OFF \
  -DCMAKE_CXX_FLAGS="-fsanitize=address,undefined -fno-omit-frame-pointer" \
  -DCMAKE_EXE_LINKER_FLAGS="-fsanitize=address,undefined"
cmake --build build-asan && (cd build-asan && ctest -V)       # also: same flags without -DMMP_BUILD_APP=OFF, xvfb-run -a ctest -R golden
```

plus a truncation sweep (every `exam*.log`, `water.log`, `sample.irc`, the XYZ, PDB, MOL,
Molden and `.inp` inputs cut at 3, 10, 33, 50, 77 and 95 percent, read with
`FileReader::ReadFile`) and a CML round trip of every golden input
(`write(read(write(x)))`). The golden app run leaks 92 KB per run from
`MolStatusBar` (`app/MolDisplayWin.cpp:3790`), which is app noise, not core.

Confirmed bugs, in the order they should be fixed. Reproduce with the
`scene_dump` binary of an ASan build: `scene_dump resources/MacMolPlt.Prefs.xml <input> default`.

1. **`BufferFile` reads past its buffer at the end of the file**
   (`io/BFiles.cpp:547` `SkipnLines`, `:580` `FindBlankLine`): after the
   last character the code tests `Buffer[BufferPos+1]` for `\n` without
   checking `BufferPos+1 < BufferSize`. Heap-buffer-overflow (read) for any
   file whose last line has no newline, i.e. every truncated file: 26 of the 336 truncation
   runs hit it (each a different input). Repro: `head -c
   $(( $(stat -c %s exam01.log) / 10 )) exam01.log > t.log`, then `scene_dump`
   on `t.log`. Normal GAMESS logs end in a newline, so users see it only with
   cut files.
2. **`FindKeyWord(LineText, "done:", 5)` never matches** (`io/Files.cpp:2151`,
   Molden `[GEOMETRIES] XYZ` energies): the function uppercases the buffer and
   compares it with the keyword as given (`BFiles.cpp:33`, "Must be
   uppercase"), so a lower-case keyword returns -1. Verified:
   `FindKeyWord("scf done: -76.5", "done:", 5)` is -1, `"DONE:"` is 4. The
   fixture `tests/golden/inputs/molden/geoconv.molden` contains `scf done:`
   lines, so energies are never read. Fix: use `"DONE:"`; add an energy check
   to `core/readers` (it checks frames and gradients only). Debug builds
   (`__WXDEBUG__`) already log "keyword search on lower case keyword", which
   nobody sees in release.
3. **`OrbitalRec::ReSize` leaks, frees with the wrong operator and copies
   from the wrong size** (`quantum/orbitals.cpp:244-300`):
   - `delete Vectors; delete Energy; delete SymType;` (and the `B` arrays) free
     `new[]` memory with `delete` (`:248-250`, `:278-280`). ASan:
     alloc-dealloc-mismatch on a complete golden input, `exam40.log`
     (`ReSize` called from `Frame::ParseGAMESSEigenVectors`, `Frame.cpp:1379`);
     golden test `golden/exam40.log` fails under ASan.
   - `float *tempEnergy = new float[nBetaOrbs]` is allocated before the
     `if (EnergyB)` that frees/assigns it, so it leaks when `EnergyB` is null:
     12 bytes per call, `exam02.log` (UHF) via `Frame::ParseGAMESSLMOs`
     (`Frame.cpp:2059`), seen in `core/readers` and `scene/exam02-gradient`.
   - `memcpy(tempVectors, Vectors, nAlphaOrbs*NumBasisFunctions*4)` copies the
     new size from the old array: it reads past the old array when growing and
     from null when `Vectors` is null (`:259`, `:285`).
4. **A caught exception is followed by a null dereference**
   (`model/Frame.cpp:1665-1671` `ParseGAMESSCIVectors`, `:1766-1770`
   `ParseGAMESSEOM_CC_Vectors`): `catch (...) { delete OrbSet; OrbSet = NULL; }`
   then `OrbSet->NumAlphaOrbs = ...`. Segfault when the file is cut inside the
   vectors: `exam32.log`, `exam34.log`, `exam45.log` at 77 percent. Same
   pattern (swallow, then use) is a lead for the other 21 `catch (...)`.
5. **`WinPrefs::FlipGradient` is never initialised** (`model/MMPPrefs.cpp:231`
   constructor; `Prefs.h:195`): UBSan "load of value 190, not a valid value
   for type 'bool'" at `Prefs.h:286` from `WriteMMPPrefs` (`MMPPrefs.cpp:888`)
   and `Scene.cpp:914`. Every CML written without prefs read first can
   contain a random `InvertGradient`. Other members of `WinPrefs`, `mpAtom`
   (`fragmentId` is not set by the default constructor but copied by the copy
   constructor) and `Surf3DBase` should be checked in the same pass (the last
   class had `MaxMEPValue`, fixed in 746265c).
6. **`MoleculeData::SetupFrameMemory` passes null to `memcpy`**
   (`model/MoleculeData.cpp:81-82`): UBSan on every first frame of every file
   (every golden input that opens, and 7 of the 19 core-only tests). Harmless today, but it trips `-fsanitize`
   in CI and `memcpy` of `mpAtom`/`Bond` is also `-Wclass-memaccess`.
7. **CML round trip loses and corrupts data** (`io/CML.cpp`). Write, read with
   `readPrefs=true`, write again; the two files differ for every golden input:
   - Vibration symmetry labels are written under the title `"invalid"`
     (`CML_convert(MMP_VibRecNameSpace)` has no case for `MMP_Symmetry`,
     `CML.cpp:2857-2880`), so the reader logs `Unknown CML element in
     VibRec::ReadXML: array` and drops the labels (exam10, 17, 18, 21, 36, 39).
     This is the log line from the brief.
   - Intensities, reduced masses and Raman intensities are read back as all
     zeros (`water.log`: `Intensity 4.03725 0.53431 ...` becomes `0 0 0 ...`).
     Cause not yet diagnosed.
   - Colours drift by one step per round trip: the writer prints 6 digits and
     the reader truncates `(unsigned short)(tf*65535.0)` instead of rounding
     (`GradientColor 0.991836` becomes `0.991821`).
   - The MDL title (`<cml title="ethanol">`) is lost; exam39's `<NoSym>` appears
     only after the round trip.
   `core/readers` passes because it compares only the gradient and reads
   without prefs.
8. **`GradientData::WriteXML`** (`io/CML.cpp:816-851`): skips `RMS` and
   `Maximum` when they are exactly 0 (`> 0.0`), so a converged gradient reads
   back as "not available" (`HasRMSGradient()` is false). Values go through
   `ostringstream` at the default 6 significant digits (the core test
   tolerates 1e-5 relative; Hessian-quality gradients lose digits). The
   brief's "unused `line` variable" is not confirmed: `line` is used for the
   `rows` attribute at the end.
9. **`VibRec::ReadXML` normal-mode parsing** (`io/CML.cpp:2281-2300`): if
   `sscanf` returns fewer than 3, `nchar` is used uninitialised and the
   partial vector is pushed first; `rows/NumAtoms` divides by zero for a file
   with `NumAtoms == 0`. Lead; fix with a test that reads a hand-edited file.

Not reproduced, listed so they are not lost: the `ExeType` overflow (see
state), `Matrix2D::Init` and `~Matrix2D` using `delete` for `new float[]`
(clang-tidy; `Matrix2D` is not reached by any test), the `strncpy` without
terminator in `OpenGAMESSDRC` (`Files.cpp:4841-4850`).

Found by `core/writers` (stage 1 item 5), listed in its `kKnownBroken`:

10. **`EXETYP` overflow**, now reproduced: an `EXETYP` of 125 or more
    characters writes past `char Out[133]` in `InputGroupsControl.cpp`
    (ASan stack-buffer-overflow in `vsprintf`). Stage 3.
11. **`GUESS=MOREAD` without a basis set**: `GuessGroup::WriteVecGroup`
    calls a member of a null `BasisSet` (`InputGroupsDataGuess.cpp:602`,
    UBSan; segfault in a normal build).
12. **`MoleculeData::WriteINDAT` overread**: with FMO fragments it reads
    `FMOFragmentIds[size]` for the fragment of the last atom
    (`InputGroupsDFTFragments.cpp:568`, ASan heap-buffer-overflow).
13. **`WinPrefs::ReadUserPrefs` always returns false**: `result` is never set.

## Stages

Sizes: small is under a day of agent work and one to three commits, medium
is a few days, large needs splitting. "Parallel" means it can run at the same
time as the named stages without sharing a file.

### 0. Fix the defects (small to medium, can split by bug)

- Problem: bugs 1-9. Fix them test first, one commit per bug.
- Target: each fix is the smallest change; no refactor.
- Files: `io/BFiles.cpp` (1), `io/Files.cpp` (2), `quantum/orbitals.cpp` (3),
  `model/Frame.cpp` (4), `model/MMPPrefs.cpp`, `model/Prefs.h`, `model/MyTypes.h`
  (5), `model/MoleculeData.cpp` (6), `io/CML.cpp` (7-9), tests.
- Tests to add first (each must fail before the fix): `core_reader_test` or a
  new `core_reader_errors_test`: a truncated `exam01.log` read under the
  normal build must return 0 and not crash; Molden energies equal -75.9 and
  -75.95; a CML round trip of exam10 with `readPrefs=true` keeps symmetry,
  intensities, reduced masses; gradient with RMS 0 round-trips; `WinPrefs`
  default `InvertGradient()` is false. A sanitizer build of the core is only
  a CI job after stage 1; until then the agent runs the ASan commands above
  and reports the output.
- Done when: the ASan core-only build runs `ctest` with no report; the app ASan
  build passes `golden/` (including exam40); the normal full suite passes;
  no golden changes (bug 7 changes only CML output, which no golden dumps;
  if a dump changes, stop and explain).
- Risks: bug 2 changes Molden energies (core test only). Bug 7: writing
  `Symmetry` under a new title changes the CML files users already saved;
  keep the reader accepting `"invalid"`. Bug 8 (`>= 0`) changes written files
  too.
- Parallel: bugs 1-6 touch different files and can go to separate agents;
  bugs 7-9 share `CML.cpp`, so one agent.

### 1. Close the test gaps before refactoring (medium, parallel with 0)

- Problem: the table above. Writers, CML, preferences and most formats have
  no test; goldens need the app and `xvfb`.
- Target:
  1. A core-only data dump: move `GoldenDump` (`src/app/GoldenDump.cpp`) to a
     class that needs only the core, keep the app's `--golden-dump` as a thin
     wrapper, and run `golden/` from `core_dump` in the core-only job (no
     display, ASan-friendly). Output must be byte-identical to the existing
     references; the app mode stays as a cross-check.
  2. `tests/core/core_roundtrip_test.cpp`: for every golden input,
     `read -> write CML (readPrefs on) -> read -> dump` equals the original
     dump; `write -> write` is byte-identical. Known failures from bug 7
     are listed in the test and removed as the fix lands.
  3. `core_reader_errors_test`: each input truncated at 5 cut points returns
     cleanly (0 or a partial result), plus empty files, binary garbage and a
     file with a 10 000-character line. Run in the sanitizer job.
  4. Small fixtures (with the owner's help if real files are needed) for
     MolPlt, Molekel, MOPAC arc/mop, GAMESS DRC/TRJ and Tinker: one
     golden each. Without a real sample, do not write one by hand and pin
     whatever the reader does.
  5. Writer tests: GAMESS input deck from a molecule built in code for each
     `RunType`, `WriteMMPPrefs` round trip, `$VEC` group writer.
  6. CI (needs the owner's go-ahead, AGENTS.md rule 3 and 5): a Linux job with
     `-fsanitize=address,undefined` running the core-only `ctest` and the
     truncation test.
- Files: `tests/core/*`, `tests/CMakeLists`-equivalent in the top-level
  `CMakeLists.txt`, `src/app/GoldenDump.*` (move), `.github/workflows/ci.yml`.
- Protects: itself; every later stage depends on it.
- Done when: new tests pass and fail when the bug in the table is reintroduced
  (check once per test); core-only job runs the golden dumps.
- Risks: moving `GoldenDump` must not change a byte of the dump
  (`Frame` friends; it needs access to private members, so it becomes a
  friend of the core types instead of the app class). Items 1 and 6 change
  build and CI; ask first.
- Size: medium; items 1, 2-3 and 4-5 are independent agents (item 1 owns
  `GoldenDump` and the manifests, item 2 the roundtrip test).

### 2. Split the large files without changing them (medium, partly parallel)

- Problem: `Files.cpp` 5781 lines (all readers plus 14 `MoleculeData::` and
  `SystemGroup::` methods that are not readers), `InputData.cpp` 4335,
  `CML.cpp` 4067, `orbitals.cpp` 3697, `Frame.cpp` 2645. Every later stage
  would otherwise edit the same file, which AGENTS.md allows one agent at a
  time.
- Target: pure moves, no edits inside functions.
  - `io/readers/`: `GamessLogReader.cpp` (`OpenGAMESSlog`, IRC, DRC, TRJ,
    GlobOp, `ParseGLogLine`), `GamessInputReader.cpp`, `MoldenReader.cpp`,
    `MolekelReader.cpp`, `MopacReader.cpp`, `XYZReader.cpp`, `PDBReader.cpp`,
    `MDLReader.cpp`, `MolPltReader.cpp`; `FileReader` keeps `Read`/`ReadFile`
    and the shared helpers (`SetAtomType`, `LocateKeyWord`, `FileToString`)
    move to `io/ReaderUtil.cpp`. The `MoleculeData::Read*Options` and
    `SystemGroup::ReadSystemOptions` go next to `InputData.cpp`.
  - `CML.cpp` into `CMLWrite.cpp`, `CMLRead.cpp`, `CMLNames.cpp` (the
    `CML_convert` tables, 800+ lines).
  - `orbitals.cpp` into `OrbitalRec.cpp`, `MOAmplitude.cpp`, `Orb3DSurface.cpp`.
  - `FileReader.h` stays the one public header; method declarations do not
    move.
- Files: the five above, `src/CMakeLists.txt` (new files go on the `-Werror`
  list where they were already; new files that compile warning-free join it).
- Protects: goldens, `scene/`, `core/readers`, pytest (a move that breaks
  linkage or static initialisation order fails the build).
- Done when: `git diff --color-moved` shows only moves; the full suite and the
  core-only build pass; line counts of the old files are under 1500.
- Risks: static helper functions with the same name in several readers
  (`static` per file becomes ambiguous), `#include` order dependencies,
  anything that relied on being in one translation unit. No behaviour change
  is allowed, and bugs found while moving are reported, not fixed.
- Parallel: the four splits touch different files and can be four agents;
  `src/CMakeLists.txt` has one owner, so the agents hand their file lists to
  one integrator, or work in sequence on that file.
- Done (2026-12-21): `Files.cpp` became `Files.cpp` (dispatch only),
  `ReaderUtil.cpp`, `InputDataRead.cpp` and eleven files in `io/readers/`
  (the GAMESS log reader is three: `GamessLogReader`, `GamessLogHelpers`,
  `GamessTrajectoryReader`); `InputData.cpp` became `InputGroups*.cpp` by
  class family plus `InputDeckWriter.cpp`; `CML.cpp` became `CMLWrite`,
  `CMLRead`, `CMLReadData`, `CMLNames`; `orbitals.cpp` became `OrbitalRec`,
  `MOAmplitude`, `Orb2DSurface`, `Orb3DSurface`, `TEDensity3DSurface` (the
  name tables stay in `orbitals.cpp`); `Frame.cpp` lost `FrameOrbitals` and
  `FrameVibrations`. Every file is under 1500 lines; sorted-line diffs show
  no removed line. Found while moving, not fixed: gcc `-Wformat-overflow` in
  `InputDeckWriter.cpp` (MOPAC Z-matrix, `%s` up to 255 bytes into
  `char[133]`) and `InputGroupsControl`/`InputGroupsDataGuess` (stage 3);
  `InputGroupsSolver.cpp` compares the float `DisplacementSize != 0.01`, which
  clang flags as always true, so `VIBSIZ` is always written (stage 5 or 7);
  dead `temp.clear(); temp << num;` and a signed/unsigned compare in
  `XMLElement::AddLongArray` (`CMLWrite.cpp`). The new files compile
  warning-free on gcc and clang apart from those, but stay off the `-Werror`
  list until stage 3: MSVC `/WX` would fail on their `sprintf`/`strcpy`
  (C4996).

### 3. String and buffer safety (medium to large, parallel by file)

- Problem: 281 `sprintf/strcpy/strcat`, 112 fixed `char` buffers, 339
  `sscanf` (40 at fixed offsets), `strncpy` without terminator, `Str255`.
  Examples: `InputData.cpp:867` (`char Out[133]`, 107 `sprintf`),
  `BasisSet.cpp:160` (97), `DataClasses.cpp` (27), `SurfaceBase.cpp:79-88`,
  `MoleculeData.cpp:356`, `Files.cpp:4841`.
- Target: writers build lines with `std::string`/`snprintf` into a local
  `std::string` (a small `Format()` helper in `io/`), owned strings in classes
  (`std::string Label`, `ExeType`, `Title`), and `BufferFile::WriteLine(const
  std::string &)`. Readers use one line type (`std::string` or `string_view`)
  and a tokenizer helper instead of `sscanf(&Line[7], ...)`; each `sscanf`
  checks its return value. `FindKeyWord`'s uppercase contract becomes a
  case-insensitive search that accepts any case (removes bug 2's class).
  Output text must stay byte-identical, except where an overflow is removed.
- Files: `io/InputData.*`, `quantum/BasisSet.cpp`, `quantum/DataClasses.cpp`,
  `quantum/SurfaceBase.cpp`, `model/MoleculeData.cpp`, `io/BFiles.*` (the
  `WriteLine` signature), the reader files from stage 2.
- Protects: golden dumps (the regenerated GAMESS deck for 49 logs and one
  input), `core/readers`. Add before starting: stage 1 items 3 and 5 (deck
  writer for each run type, long-string input).
- Done when: no `sprintf/strcpy/strcat` in the touched file; `-Wformat` and
  ASan clean; goldens unchanged.
- Risks: the deck has trailing spaces and exact column formats; compare the
  written files byte for byte, not only through the dump. Locale: `snprintf`
  and `ostringstream` both follow the global locale.
- Parallel: by file group (InputData; BasisSet and DataClasses; readers);
  `BFiles.h` is shared, so change its `WriteLine` overloads first and alone.
- Done (2026-12-21): no `sprintf/strcpy/strcat` left in `src/core/` or in
  `app/FileExport.cpp` and `app/choosevecgroup.cpp`; every core file that was
  cleaned is on the `-Werror` list. Output stayed byte-identical (checked
  through `core/writers`, the new `core/surface-text` and POV cases, and
  throwaway comparisons of the app's exports). Defects fixed on the way:
  EXETYP overflow (10), MOREAD without a basis (11), `WriteINDAT` overread
  (12), `WriteLine` overrun on a line longer than the buffer, `&#xD;` read
  as a vertical tab, surface labels shared between copies, unchecked IRC/DRC
  point and time reads, and `ParseGAMESSBasisSet` reading past the atoms.
  Then (2026-12-26): the readers' numbers and words at a fixed column go
  through `io/LineScan.h`, which returns nothing when the line is too short or
  holds no number (111 ignored `sscanf` results, `core/line-scan`); this also
  made the logs' `POLAR=` setting readable. `FindKeyWord` ignores the case of
  the keyword too, and the app's clipboard code has no `strcpy`/`strncpy`
  left (one wrote a byte past the buffer).

### 4. Ownership: raw arrays to RAII (large, split in steps)

- Problem: 162 `new T[]`, 229 `delete[]`, 59 raw pointer members in the
  headers, no rule of five, `friend` list of 49. Examples:
  `OrbitalRec` (9 arrays, `orbitals.cpp:200-300`), `Frame::Atoms/Bonds`
  (`Frame.cpp:85`), `GradientData`, `Surf3DBase` (`List`, `Grid`,
  `ContourHndl`, `SurfaceNormals`, `VertexList`), `Internals`, `XML`.
- Target, in dependency order, one commit per class:
  1. `OrbitalRec` and `AODensity`: `std::vector<float>` plus `std::string
     Label`; `ReSize` becomes `resize` (removes bug 3's whole class). Public
     `getVectors()` returns `const float *`/span for the existing numeric
     code, so `orbitals.cpp`'s inner loops are untouched.
  2. `GradientData`, `Internals`, `SpecialAtoms`: vectors.
  3. Surfaces: `Surf3DBase` and friends hold vectors; `Surface *NextSurface`
     list becomes `std::vector<std::unique_ptr<Surface>>` in `Frame`
     (`Frame.h:60-67`, `Frame.cpp:97`).
  4. `Frame::Atoms/Bonds` become `std::vector<mpAtom>`/`std::vector<Bond>`
     with `AtomAllocation` growth replaced by `reserve`; `NumAtoms` stays as
     the logical size for now. This has the biggest blast radius (154 app
     lines), so keep `Atoms[i]` working through an accessor that returns the
     vector's data, convert the app in a separate commit.
  5. `Frame::NextFrame/PreviousFrame` linked list to `std::vector<std::unique_ptr<Frame>>`
     in `MoleculeData` (touches the app's frame navigation; own stage with the
     owner's go-ahead).
  6. `BufferFile` (`Buffer`, `BlockLengths`) and `XML*` classes.
  Delete the dead `if (!ptr) throw MemoryError()` and the `catch
  (std::bad_alloc)` blocks as each class moves.
- Protects: goldens, scene tests, `core/surface-*`, `MMP_THREADS=64` run,
  pytest. Add before starting: leak/ASan job from stage 1 (this stage is
  where it earns its keep), a copy-constructor/assignment test for each
  class that is copied (`Frame` copies in `MoleculeData::AddFrame`, `Surface`
  copies in the surface dialogs).
- Done when: each class has no `new[]`/`delete[]`, defaulted or deleted
  special members, ASan and UBSan clean, goldens unchanged, `WorkerThread` run
  with 64 threads unchanged.
- Risks: `memcpy`/`realloc` growth code (`SetupFrameMemory`, `AddAtom`) must
  be rewritten, not mechanically converted (aliasing, null source); the
  hot loops in `orbitals.cpp`/`MEP.cpp` index raw pointers, keep them on
  `data()` so the grid goldens and timings do not move; `Frame` is copied by
  value somewhere in the app (find with a deleted copy constructor first).
- Size: large; steps 1-3 are independent agents (different files after stage
  2); steps 4-5 are single-owner and need the app files in the brief.
- Done (2026-12-21): step 1 (`OrbitalRec`, `AODensity`); step 2
  (`GradientData`, `MOPacInternals`, `Internals` and `MoleculeData::IntCoords`;
  `SpecialAtoms` is a `Frame` member and moves with step 4); step 3 for the
  `Surf1D/2D/3DBase` arrays, with `core/surface-storage`. No class among them
  is copyable; each has a `static_assert` in the tests. New arrays are
  zero-filled; `Allocate*` on a surface replaces its data instead of leaking
  it. Step 3 then finished: `Frame` holds its surfaces in
  `std::vector<std::unique_ptr<Surface>>` (`NextSurface` is gone),
  `Surface::Label` is a `std::string`, and `Frame::Gradient` and
  `SpecialAtoms` are a `unique_ptr` and a vector. Step 4: `Frame::Atoms` and
  `Bonds` are vectors whose sizes are the counts (`NumAtoms`, `NumBonds` and
  the allocation counters are gone; `SetupFrameMemory` only reserves); the
  hot loops index `.data()` and the 100^3 grid timings did not move. The
  builder's `Structure` prototypes moved to vectors too. `Frame` is not
  copyable. Fixed on the way: `memcpy` over overlapping atoms in
  `DeleteAtom`, special-atom offsets not following inserted or deleted atoms,
  and paste storing special atoms at the clipboard line number. Code that
  wrote past the count and then set `NumAtoms` now resizes (`CreateLLM`).
  Step 6: `BufferFile` holds a `std::vector<char>` and a `BlockLengths`
  vector; the `XML*` classes hold `std::string`s, `std::optional` values and
  `std::vector<std::unique_ptr<>>` children, and `XMLDocument` owns its
  buffer (CML parsing got about 20% faster). Then (2026-12-22): no `new[]`
  is left in `src/core/model`: `MoleculeData::RotCoords` and `Description`,
  the `CreateLLM`/`CreateInternalLLM` and Jacobi scratch arrays,
  `EFrag::ParseText`, the guess-vector occupancies (leaked on the normal
  path), `Matrix2D` and `GenerateOctahedron` (an `OctahedronMesh` of
  vectors, `core/geometries`). `XMLElement::getChildren()` and
  `getElementsByName()` return a non-owning list by value, and the CML
  reader's text buffers are vectors (one was sized from the wrong token).
  Then (2026-12-23): the objects the model adopts are owned by
  `std::unique_ptr` (`Frame::Vibs`, a frame's orbital sets,
  `MoleculeData::Annotations` and `Basis`); the adding functions take a
  `unique_ptr`, the getters still return plain pointers. Readers that
  replaced a frame's normal modes no longer leak the old set, and an MKL file
  with unreadable alpha coefficients no longer leaves a null orbital set. No
  `new[]` is left in `src/core`. Fixed on the way, each with a damaged log in
  `core/reader-input-defects`: a cut-short localized orbital section, GVB
  core and open shell counts that do not fit the basis, and a GVB log
  without its input echo crashed the GAMESS log reader.
  Then step 5: `MoleculeData` owns its frames in
  `std::vector<std::unique_ptr<Frame>>`, the current frame is an index and
  `Frame` has no neighbour links; `core/frame-list` pinned the list's
  behaviour before the switch. The frame number is derived from that index,
  which fixed an all-frames GAMESS export that left the last frame shown and
  wrote it N times on a second export. Also fixed: Minimize Frame Movements
  divided by zero with the last frame current, `CreateInternalLLM` without
  internal coordinates crashed (both in `core/frame-path`), `ReadMP2Vectors`
  leaked the `.dat` file, and `WinPrefs` lost an unused owning `char *`. The
  unused Xerces-C code in `XML.*` is deleted. Since fixed: Minimize Frame
  Movements left fitted frames off by the molecule's centroid, and
  `Progress::Create` returned a raw owner.

### 5. Error handling (medium; after 3, partly with 4)

- Problem: readers return 0/1 and also throw; `MemoryError`, `DataError`,
  `FileError`, `UserCancel` are unrelated types without `what()`; 22 `catch
  (...)`; writers ignore failures (`WriteInputFile`); 63 `MessageAlert` calls
  in core code decide UI behaviour.
- Target: all core exceptions derive from `mmp::Error` (or a core base that
  `mmp::Error` already extends: move `mmp::Error` out of the API header);
  `UserCancel` stays a distinct type. Readers: `FileReader::Read*` return
  `bool`/an enum plus `AbortMessage()`, no throw across the public
  boundary; `ReadFile` is the only function that catches. Writers return a
  status and throw `mmp::Error` for I/O failure; they do not call
  `MessageAlert`. No `catch (...)` that continues: each remaining one logs and
  rethrows or returns. `FileReader`'s result for a partial file is explicit
  ("opened with warnings": the frames read so far and a message).
- Files: `model/GlobalExceptions.h`, `io/FileReader.h` and the readers,
  `io/InputData.cpp` (`WriteInputFile`), `io/BFiles.cpp`, `model/Frame.cpp`
  (parsers), `api/MacMolPlt.*` (map to `mmp::Error`), and the app callers of
  `MolDisplayWin::OpenFile`/export (list them in the brief).
- Protects: stage 1 truncation and error tests, pytest `test_errors`.
  Add before: tests that a corrupt `$DATA` group or a read-only output path
  gives an error, not a crash or a silent "success".
- Done when: no `catch (...)` without a rethrow or a reason in a comment; a
  failed write is detected by the caller; the app shows the same dialog text
  for the cases the golden/manual list covers (ask the owner for the list).
- Risks: this changes behaviour the app relies on (partial files currently
  open). Decide the policy per format with the owner; pytest message
  matching (`"unable to read"`) is part of the API contract.
- Notes (2026-12-23): `MemoryError`, `DataError` and `FileError` derive from
  `mmp::Error` (now in `model/CoreError.h`), with messages; `UserCancel` does
  not. Every `catch (...)` in core and app logs what it swallowed
  (`MMP_LOG_CAUGHT`) or rethrows, and the few that must swallow say why;
  behaviour and message text are unchanged. Writers report failure:
  `BufferFile::Flush()` throws `FileError`, the destructor no longer throws,
  `WriteInputFile` returns 0 on a failed write, and saves and exports show
  "Error attempting to write file." (`core/write-errors`). Fixed on the way:
  `getLongArray` overran its vector on a long token, an empty structure
  library crashed the app, a directory as the preferences path aborted, and
  surfaces and special atom offsets did not move with the atoms when
  coordinates were made permanent or frames fitted (`core/surface-move`).
  `StickCoordinates` still moves only the current frame, which is all the undo
  snapshot holds. Since fixed: gradients turn with the frame, an empty structure library reads, an
  unknown CML element is no longer read as one it was not, Edit Input does
  not open an unwritten deck, and the surface export offers only text (the
  CCP4 and CNS writers were never written, and their stubs are gone).
  Since fixed too (round 21): self-closing CML elements no
  longer give a `std::string` a null pointer; `ReadDefaultPrefs` reports a
  file that does not parse; CML1 bonds given as two `atomRef` strings are
  read; the CML readers check every count read from the file before they
  allocate or index with it. Round 22: normal modes are reached through
  `VibRec::GetModeVectors`/`GetFrequencyText`, which return nothing for a
  mode that is not stored, so the app, the exporters and the readers no
  longer index past them; the GAMESS frequency line, Molekel `$FREQ` and an
  empty frequency label are read within bounds; a z-matrix (GAMESS, MOPAC,
  CML) whose connection does not name an earlier atom ends there (CML: is
  dropped), with a warning, and a half-read atom is removed;
  `AddInternalCoordinate` and `UpdateInternalValuesAtom` stay inside the
  arrays, which also brings the last z-matrix atom into the count. Then
  (2026-12-26): z-matrices stay valid when atoms are reordered, the
  coordinates window does not let an atom refer to itself, MOPAC third-atom
  lines are read with or without their connections, and an unknown element
  ends a z-matrix.
- Damaged files (decided by the owner, 2026-12-26): a damaged file is refused,
  with a message that says what was expected and on which line; it is never
  opened in part (`io/DamagedFile.h`, `core/reader-errors`,
  `core/reader-input-defects`). A GAMESS log must hold the line in which GAMESS
  reports the end of the run, normal or abnormal, so the log of a job that is
  still running or was killed does not open. A failed append leaves the open
  molecule as it was. Not refused, because the file is not damaged: a section
  of a complete log that this program cannot parse (skipped with a warning),
  ghost atoms, PDB pseudo atoms, a MolDen orbital layout that is not known, and
  a CML z-matrix that does not fit (dropped, older versions wrote them). A cut
  exactly between two structures cannot be seen in a format without an end
  mark (XYZ, IRC).

### 6. Macros, constants and Mac-era types (small to medium, parallel)

- Problem: 172 `#define`; `InputData.h` 50 (`kMaxLineLength`, option
  codes), `CML.h` 15, `Globals.h` (`MAX`/`MIN`, `kPi` as 3.141592654,
  `kBohr2AngConversion`), `RysPolynomial.cpp` 25; `Boolean` (41 uses),
  `Ptr`, `Str255`, `OSErr`.
- Target: `constexpr`/`enum class` with explicit underlying types where the
  value is stored in a file or an array index (CML names, `TypeOfRun`,
  `TypeOfPointGroup`); `std::min/std::max`; keep numeric constants
  value-identical (`kPi` stays 3.141592654 until a golden-checked change).
  `Boolean` to `bool` last, because the prefs reader depends on size.
- Files: the headers above and their users; one agent per header family.
- Protects: goldens (any enum numbering change shows up in dumps), CML
  round trip from stage 1. Check that enumerators written to CML/prefs files
  keep their numeric values.
- Done when: no macro left except include guards and `MMP_PRINTF_FORMAT`;
  `-Wswitch` clean (41 switches without default are in tidy's list).
- Risks: `enum class` breaks implicit int arithmetic across 400 uses; do it
  header by header, not globally. Do not fix `-Wconversion` noise here.
- Done (2026-12-21): `MAX`/`MIN` are `std::max`/`std::min` (with casts
  where the macro mixed types; on a tie or NaN `std::max(a, b)` returns `a`,
  which the macro did not always do, and no golden moved); the `Globals.h`
  and `RysPolynomial.cpp` constants are `inline constexpr double` with the
  same values (`kPi` is still 3.141592654); the `CML.h` names are
  `inline constexpr char[]`; the 60 unused dialog-item macros in
  `InputData.h` are gone; `Ptr`, `Str255` (and the Pascal-string
  `GetAtomLabel`/`SetAtomLabel` overloads), `OSErr` and `Boolean` are gone.
  The prefs are XML, so `Boolean` to `bool` changed no file format. Then the
  rest: typed constants in `XML.hpp`, `BFiles.h`, `MyTypes.h`, `MEP.cpp` and
  `OrbitalsInternal.h`, functions for `NR_SIGN`/`PYTHAG` and `MATCH`, a
  lambda for `DO_SITE`; unused resource-string macros deleted. The macros
  left are include guards, `MMP_PRINTF_FORMAT`/`MMP_PRINTF_LIKE`,
  `MMP_FORCE_INLINE`, `wxMacMolPlt_VERSION` (pasted into string literals),
  `ENABLE_INTERACTIVE_MODE` and `STB_TRUETYPE_IMPLEMENTATION`. Fixed on the
  way: on MSVC, `XML.cpp` compared booleans case-sensitively. Then
  (2026-12-23): 18 of the 19 enums of `InputData.h` are `enum class : int`
  with unchanged values (`EnumValue()` gives the number where a menu or a
  stored member needs it). `GAMESS_BasisSet` is left as it is: typing it
  needed about 50 casts, half in the input builder, for little safety while
  `SetBasis(short)` stays. `GAMESS_BasisSet` is scoped too (2026-12-23), so
  all 19 `InputData.h` enums are; `BasisGroup` still stores a `short`.
  Round 21 deleted
  the three unused ones and scoped `AnnotationType`, `SurfaceType`,
  `TypeOfOrbital` and `TypeOfWavefunction`; round 22 scoped `TypeOfEnergy`,
  `EnergyUnit` and `BondOrder`; `GAMESSPointGroup` followed (2026-12-26).
  `-Wswitch-default` is not used: `-Wswitch` names a missing enumerator, which
  a `default` would hide. Survey of `MyTypes.h`:
  `TypeOfPointGroup`, `OrbitalGeometry` and `OrbitalHybridization` are unused;
  then, from fewest to most users, `AnnotationType`, `EnergyUnit` (saved in
  prefs as a boolean), `TypeOfEnergy`, `SurfaceType`, `TypeOfOrbital`,
  `TypeOfWavefunction` (cast from `GetSCFType()`), `GAMESSPointGroup` (stored
  as `char`, menu and list offsets) and `BondOrder` (array index, menu IDs,
  MDL numbers). All can be scoped without changing a value or a file format.

### 7. `InputData` and the GAMESS deck writer (medium to large)

- Problem: 4335 lines; 11 `*Group` classes each with `WriteToFile`,
  `WriteXML`, `ReadXML`, getters/setters that take `char *`; 50 macros;
  `WriteInputFile(MoleculeData *, MolDisplayWin *)` in a core class; options
  are read in `Files.cpp` (`ReadControlOptions`, `ReadBasisOptions`).
- Target: each group is a value type with `std::string` fields, a `Read`/`Write`
  pair that the reader and the writer both use, and a table of keyword,
  type and default driving the common cases instead of 100 near-identical
  `if (x) sprintf` blocks. `InputData` stays copyable (the builder copies it).
- Protects: golden decks (49 logs + 1 input), stage 1 item 5. Without that
  item this stage is not safe: add a deck-writer test for every group first.
- Done when: written decks are byte-identical for all test inputs and for
  every `RunType` in the new test; no `MolDisplayWin` in a core signature.
- Risks: GAMESS keyword spelling and option order are user-visible; the
  wizard in `src/app/InputWizard.cpp` and `inputbuilder.cpp` call these
  setters (list them in the brief).
- Size: large; one owner of `InputData.*`, so serial inside the stage, but
  parallel with 4 and 8.
- Done (2026-12-21): no `MolDisplayWin` in a core signature (the
  save-as and edit-deck dialogs are `MolDisplayWin` methods in the app);
  `InputData` and `MoleculeData::InputOptions` own their groups through
  `std::unique_ptr` with real copy operations (`core/inputdata-copy` writes
  the deck of a copy and checks the original is unchanged); the groups copy
  by default and `DataGroup::Title` is a `std::string`. Fixed on the way:
  `FMOGroup`'s copy dropped the INDAT order flag. Then (2026-12-22):
  `core/deck-options` pins every option of every group writer (6193 cases,
  references written by the unchanged writer; every writer line runs except
  IFOLOW, which no setter reaches), and `$CONTRL`, `$SYSTEM`, `$BASIS`,
  `$MP2`, `$FORCE` and `$STATPT` are written from keyword tables
  (`InputDataKeywords.h`), `$SCF` and `$GUESS` partly; `$DATA`, `$EFRAG`,
  `$FMOXYZ`, `$FMO`/INDAT and `$DFT` stay hand-written (coordinates,
  arrays, one keyword). The code is not shorter; each keyword's condition and
  format now sit together. The writer defects this found are fixed, each
  with a test (`core/deck-defects`, `core/deck-options`): `$GUESS` and NPREO
  read out of bounds, `SetModeFollow` always stored 1 (IFOLOW was never
  written), a UHF run with only mixing wrote an empty `$GUESS $END`, eight
  setters accepted out-of-range values, VIBSIZ was written at its default
  (a float compared with a double), and `EFrag::ParseText` ran past STOP.
  `SCFTYP=NONE` decks still get `CITYP=NONE` when no CI type is set (in the
  code since 2006; not changed without the GAMESS documentation). The input
  builder's out-of-bounds `$GUESS` index is fixed too
  (`GuessGroup::EffectiveVecSource`). The text setters take
  `std::string_view`; `SetUnits(const char *)` is `SetUnitsFromText` (a
  literal would otherwise pick `SetUnits(bool)`), and `SetPointGroup` no
  longer rewrites the caller's text (it read past the end of "S2"). Open:
  the reader side (the GAMESS input reader lives in `io/readers/`) and the
  CML `WriteXML`/`ReadXML` (their own names and storage).

### 8. `orbitals.cpp` and `quantum/` (medium to large)

- Problem: three 500-line functions (`CalculateGridStreamlined`, `RotateVectors`,
  `GetLabel`), a 363-line `SetupMOScreens`, 138 warnings, 12 clang-tidy
  uninitialised-value leads (`orbitals.cpp:1670, 1911, 2517, 3340, 3471`).
- Target: after stage 4 step 1, split `RotateVectors` by shell type,
  `GetLabel` into a lookup table, `CalculateGridStreamlined` into
  per-shell-type kernels behind one interface; fix the leaks on exception
  paths (`:2172`, `:2655`) by RAII. No algorithm change; results must match
  to the goldens' tolerances and be independent of the thread count.
- Protects: grid and contour goldens for small basis sets; add before
  starting: a golden for a d/f-shell molecule and for `RotateVectors`
  (only small basis sets are in the goldens now) and a timing note, since
  the hot loops are the point of the file.
- Done when: goldens unchanged and `MMP_THREADS=64` pass; no function over
  200 lines in the files touched; no performance regression above 5 percent
  on the water grid and one larger example (report the numbers).
- Risks: floating-point summation order (never reorder a sum without a
  test); `float`/`double` mixing (`-Wfloat-conversion` 105 here) is behaviour,
  not noise: change it only with a golden-checked reason.
- Done (2026-12-21): `RotateVectors` (510 lines) is one generic rotation of
  Cartesian shells; `CalculateGridStreamlined` (546 lines) and
  `SetupMOScreens`/`CalculateMOAmplitude` are split into per-shell kernels.
  The splits give bit-identical grids (checked on 62 inputs and synthetic
  bases with every shell type, at 1, 4 and 64 threads) and are not slower.
  New tests: `core/rotate-vectors` (rotating coordinates and coefficients
  together leaves amplitudes unchanged), `core/basis-labels`,
  `core/orbital-grid` (streamlined grid against `CalculateMOAmplitude` for
  every shell type, with screening) and `core/grid-thread-invariance`
  (bit-identical grids for 1, 2, 3, 7 and 64 threads). Bugs fixed:
  `RotateVectors` gave wrong d, f and g coefficients; spherical g shells in
  the 3D grid missed a factor x^2-y^2; a screened spherical shell shifted the
  coefficients of the shells after it; reverse phase did nothing for 3D
  orbitals; grids depended on the thread count; the progress counters raced
  (ThreadSanitizer is now clean); a basis map entry of -1 read out of
  bounds. `CalculateMOAmplitude2` (unused and wrong) is gone. Then: the grid
  workers run in a `WorkerThreadGroup` that joins on every path (it fixed a
  stack-use-after-return at 64 threads), `BasisSet::AtomShells` replaces the
  hand-indexed `BasisMap` loops, the 2D and 1D density surfaces read the
  selected orbital set, and the orbital and density buffers are vectors
  (`core/worker-threads-*`, `core/density-grids`, `core/surface-update`).
  `Matrix2D::SVD` is a correct SVD for any shape (`core/svd`; the sort
  dropped V and corrupted tall matrices). `RotateVectors` also rotates
  shells stored with a spherical harmonic shell type (no reader makes them:
  GAMESS vectors are Cartesian even with ISPHER=1, and MolDen spherical
  orbitals are skipped). Two spherical kernel functions were wrong and are
  fixed: i shell function 1 had one power of z too many, and h shell
  function 9 was 4 times too small (`core/orbital-grid` now checks that
  every spherical function has unit mean square over the sphere). No golden
  input has spherical h or i shells.

### 9. Globals, headers and layering (small to medium; last)

- Problem: `gPreferences`/`gPrefDefaults` used by `Frame.cpp`, `MMPPrefs.cpp`,
  `BFiles.cpp`, `Files.cpp`, `api/MacMolPlt.cpp` (the Python API even returns
  the global); 49 `friend class` entries naming app dialogs; `using namespace
  std;` in `MMPPrefs.cpp`; `typedef class X X;`; `MoleculeOwner`,
  `MolDisplayWin` in core headers; `-Wdeprecated-copy` (98, `CPoint3D`).
- Target: pass `const WinPrefs &` to the functions that read it (`SetBonds`
  already takes one); `CoreAccess` and test accessors replace friends to app
  classes (the app uses accessors); headers include what they use and forward
  declare the rest; `CPoint3D` gets `= default` copy operations; the app
  keeps its own `MolDisplayWin` forward declaration.
- Protects: everything; the core-only build and the app build check the layering.
- Risks: removing a `friend` forces accessors to be public API of a legacy
  type; do it per class with the app's use listed. A file that read
  `gPreferences` indirectly through a helper (`LocateKeyWord`) is found only
  by the build.
- Done (2026-12-21): `CPoint3D` has defaulted copies (no
  `-Wdeprecated-copy`), no `typedef class X X;` in `src/`, no
  `using namespace std;`, `override` on the app's `wxApp` overrides (the
  clang app build works). Then: no core class names an app class as a
  friend (the app uses accessors); `BufferFile` takes its line-ending default
  from the app (`SetNativeEOLDefault`) instead of reading `gPreferences`;
  the app's writers (GAMESS data, energies, frequencies, XYZ, MDL Mol, VRML,
  POV-Ray) are `mmp::Write*` in `src/core/io/writers/`, checked against
  references made from the old code (`core/export-writers`). Then
  (2026-12-23): the core has no global preferences. The functions that
  restore factory values take the defaults as an argument, a
  `PreferenceSet` holds defaults and current values for code without the
  app (`api/MacMolPlt.cpp` owns one; the tests use `tests/core/TestPrefs.h`),
  and the app defines its own `gPreferences`/`gPrefDefaults`
  (`src/app/AppPrefs.h`). Open: exposing the writers to Python (owner's
  call: frame index, string or path); include-what-you-use.

### 10. Reformat everything with clang-format (small; after all the above)

- Problem: the style is mixed; a full `clang-format` run would change about
  33,000 of 97,500 lines today. Until then the pre-commit hook and the CI
  check format only the lines a commit changes.
- Target: one commit that runs `clang-format -i` over `src/`, `tests/` and
  `python/src/` (not `third_party/`), with no other change, listed in
  `.git-blame-ignore-revs`; then the CI check covers whole files.
- Protects: every test; the commit must build and pass unchanged, and the
  object files should be identical apart from line numbers in debug info.
- Risks: it conflicts with every open branch, so it waits until stages 0-9
  are merged and nothing else is in flight (the owner's decision). Settle the
  remaining `.clang-format` choices (column limit, include sorting) first.

## Recommended order

1. **Stage 0 and stage 1 together** (they run in parallel): real crashes and
   data loss on current inputs, and the net that makes everything below
   safe. Nothing in stages 2-9 should start before the ASan job and the
   round-trip and truncation tests exist.
2. **Stage 2** (split the large files): zero-risk, golden-protected, and the
   thing that lets later stages run as parallel agents, each owning
   its own file.
3. **Stage 4 steps 1-3**, with **stage 3** in parallel on other files, then
   stage 5. Stage 6 whenever an agent is free; stages 7 and 8 after 3 and 4;
   stage 9 after them.
4. **Stage 10** (the bulk reformat) at the very end, once no other branch is
   open.

Every stage ends with the `cpp-design` check on the lines it touched and with
the sanitizer commands above run by the agent, with their output in the
report.
