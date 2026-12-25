# AGENTS.md

Instructions for coding agents (and the people who brief them) working on
wxMacMolPlt: a wxWidgets/OpenGL molecular viewer for GAMESS and other quantum
chemistry output, with a GUI-free C++ core that is also a Python package.

Read this file first. `README.md` covers users; `tests/golden/README.md` covers
the golden tests; `docs/renderer-plan.md` is the plan for the renderer work.

## Layout

| Path | What | Rules |
| --- | --- | --- |
| `src/core/` | `libmacmolplt`: model, readers (`io/`), basis sets, orbitals, grids (`quantum/`), scene builder, camera, public API (`api/`) | Plain C++17. No wxWidgets, OpenGL or app headers; they are not on its include path, and the core-only CI job enforces it. |
| `src/render/` | `RenderBackend.h` (the interface), `GLRenderBackend` (legacy OpenGL), `GLPreviewRenderer` (builder preview) | Draws from `Scene` and `Camera`; no wx or GL in the interface header. |
| `src/app/` | wxWidgets GUI, canvas (input only; it owns the backend), `WindowProjection`, dialogs, headless modes (`main.cpp`) | No GL calls. |
| `python/` | nanobind bindings (`src/bindings.cpp`), package, pytest tests | Built by `pip install .` with the app off. |
| `tests/core/` | C++ tests of the core: readers, camera, `scene_dump` | Built with `-Werror`. |
| `tests/golden/` | Golden tests: data dumps, scene dumps, PNG images | See below. |
| `samples/`, `tests/golden/inputs/` | Input files; `inputs/gamess/` holds the 49 GAMESS standard examples | |
| `docs/renderer-plan.md` | Renderer refactor stages and the feature parity checklist | Update it when a stage changes. |

## Build

Linux (Ubuntu 24.04) needs
`ninja-build libwxgtk3.2-dev libglew-dev libglu1-mesa-dev xvfb`; macOS needs
`brew install wxwidgets glew ninja`.

```sh
cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=RelWithDebInfo
cmake --build build
```

- App binary: `build/bin/wxmacmolplt` (Linux),
  `build/src/wxMacMolPlt.app/Contents/MacOS/wxMacMolPlt` (macOS).
- Core only, no GUI libraries: add `-DMMP_BUILD_APP=OFF` (use `build-core/`).
- Python: `python -m pip install ".[test]"`, then run
  `python -m pytest -q python/tests` from outside the source tree with
  `MMP_SOURCE_DIR` set to the checkout.
- `MMP_WARNINGS_AS_ERRORS` (on by default) builds every target of ours with
  `-Wall -Wextra -Werror` on GCC/Clang; new targets call `mmp_enable_warnings()`.
  Do not turn it off to get a build through. MSVC: `/WX` on files in `src/CMakeLists.txt`.

## Test

```sh
cd build
xvfb-run -a ctest --output-on-failure            # Linux: the app needs an X display
ctest --output-on-failure                        # macOS
MMP_THREADS=64 xvfb-run -a ctest --output-on-failure -R golden   # threads > grid planes
```

The CTest names say what kind of test it is:

| Prefix | Checks | Runs | References |
| --- | --- | --- | --- |
| `core/` | Core library (readers, damaged files, CML round trip, camera) | C++ executables | in the test code |
| `scene/` | What the scene builder produces per input and style | `scene_dump` (core only) | `tests/golden/scene_expected/*.dump` |
| `golden/` | Everything read and computed from each input | `core_dump` (core only) | `tests/golden/expected/*.dump` |
| `golden-app/` | The same dumps from the app, so both agree | app `--golden-dump` | the same |
| `render/` | Pixels of the legacy renderer | app `--render-image` | `tests/golden/render_expected/*.png` |
| `publication/` | Pixels of the CPU publication renderer | app `--publication-image` | `tests/golden/publication_expected/*.png` |
| `fragmenter/` | The fragmenter's answers against the Fortran's | `fragment_dump` (core only) | `tests/golden/fragmenter_expected/*.ref` |

Run one test with `ctest -R '^render/water-default$'`. The headless modes also run alone:

```sh
build/bin/wxmacmolplt --golden-dump <input> <out.dump>
build/bin/wxmacmolplt --render-image <input> <style> <out.png> [WxH]
build/bin/wxmacmolplt --publication-image <input> soft|flat|glossy <out.png> [WxH]
```

Render styles are the ones `ApplyRenderStyle` in `src/app/main.cpp` accepts
(`default`, `wireframe`, `labels`, `vibration`, `gradient`, `surface-solid`,
`surface-wire`, `surface-transparent`, ...). Look at a rendered PNG before you
trust it.

CI (`.github/workflows/ci.yml`) runs on pushes to `main` and on pull requests:
the full suite on Linux and macOS, the core-only build, the core under ASan
and UBSan, and the Python package on both. For another branch, start it by hand:
`gh api -X POST repos/JorgeG94/wxmacmolplt/actions/workflows/ci.yml/dispatches -f ref=<branch>`.

## Rules

1. **Every commit builds and passes the full suite.** Run the build and
   `ctest` before each commit, not only at the end. Never commit work in
   progress or a declaration without its definition.
2. **Never update a reference to make a test pass.** A reference changes only
   when the output changed on purpose and you can say why. Before updating:
   - data and scene dumps: read the diff and explain every changed line;
   - images: view the old and new PNGs, and when the renderer changed, render
     the same input with a build of the previous commit and compare. The
     difference must be the one you intended;
   - say in the commit message what changed in the output and why.
   Produce references with the scripts' `--update`. The data dumps were made
   on a Mac; on Linux `--update` also rewrites unrelated values (float noise
   within tolerance): commit only the changed sections you can explain.
3. **Do not loosen a test** (tolerances, `PIXEL_TOLERANCE`,
   `MAX_MISMATCHED_PIXELS`, skipped or deleted tests, removed manifest entries)
   without the owner's go-ahead, with the reason in the commit.
4. **Image tests must be deterministic.** Anything machine-dependent (system
   dark mode, window size, display scale, user preferences) must not reach
   `--render-image` or `--golden-dump`; both use default preferences only.
5. **The core stays GUI-free.** Nothing in `src/core/` may include wx, GL or
   `src/app`/`src/render` headers. Core changes need the core-only build
   (`-DMMP_BUILD_APP=OFF`) and, when the API changes, the Python tests.
6. **Keep changes focused.** One concern per commit. No drive-by reformatting
   (the code uses tabs), renames or "while I was here" edits; report them
   instead. Format only the lines you change: `pip install pre-commit && pre-commit
   install` runs a pinned clang-format on changed lines at each commit; fix with
   `python tools/clang_format_changed.py --fix`.
7. **No status files.** Do not add SUMMARY.md, NOTES.md, TODO lists or
   progress logs. Git history is the record: what changed and why goes in
   commit messages; stage status goes in `docs/renderer-plan.md`.
8. **Git:** never push to `main`, force-push or rewrite pushed history without
   the owner's OK. Always name branches like `feat/input-builder`, not `claude/x`.
9. **Diagnostics use `MMP_LOG_*`** (`src/core/model/Log.h`), not `cout`/`cerr`/
   `stderr`; what the user must see uses `Messages.h`; CLI output is neither.

### Commit messages

Follow the history (`git log --oneline`): `Area: what changed`, short, present
tense, no trailing period. Areas: `Core`, `Grids`, `Renderer`, `Render goldens`,
`Golden tests`, `Python`, `CI`. The body says why, what the tests showed and what
a reviewer must know (references updated, behaviour changed, what is not covered).

## Pitfalls

- **wxGTK asserts on a hidden GL window**, and the assert dialog then waits
  forever, so a headless run looks like a hang (the test script stops it after
  600 s). `--render-image` shows its window for this reason; `--golden-dump`
  must not touch GL. If a headless run hangs, run it with `timeout`, read stderr.
- **Linux needs `xvfb-run -a`** for any test that starts the app.
- **System appearance:** the renderer turns a white background black in dark
  mode. References made on a dark-mode Mac differ from CI everywhere.
- **Threads:** grid results must not depend on the thread count; run the
  `MMP_THREADS=64` pass after touching `WorkerThread` or grid code.
- **A test can pass on a stale binary.** If the build failed, the tests ran
  against the previous binary. Check that the build succeeded before reading
  test results.

## Working with sub-agents

Sub-agents start with no memory of the conversation: this file and the brief
are all they know. They also cannot see each other's work.

### When to split work

- Split only work that is independent: different files, and neither needs the
  other's result. Good splits: a reader fix in `src/core/io` and a Python
  binding; new image goldens and a picking prototype; reviewing a diff while
  you continue.
- Do not split one feature across agents, and never let two agents edit the
  same file at once. `GLRenderBackend.cpp`, `Scene.*`, `main.cpp`,
  `MolDisplayWin.*`, CMake files and the test manifests have one owner at a
  time.
- Searching and reading (where is X drawn, what calls Y) suit a read-only
  agent; ask for the answer with file:line references, not file dumps.
- Use a separate git worktree (or branch) per agent that edits code.

### Writing a brief

A brief answers these, in this order:

1. **Goal**: one sentence, with the stage of `docs/renderer-plan.md` if any.
2. **Context**: what is already known or ruled out, with file paths and commit
   hashes. Give facts, not your hypothesis to confirm.
3. **Scope**: the files and directories it may change, and those it must not.
4. **Done when**: the exact commands that must succeed (build, `ctest` with
   `-R` patterns, core-only build, pytest), and anything to look at (PNGs).
5. **Stop and ask** before: updating any reference, loosening a test, changing
   CI or CMake options, touching files outside its scope, pushing.
6. **Report**: what it changed (files, commits), the commands it ran with their
   results, what it did not verify, and open questions.

Example:

> Goal: image goldens for 3D surfaces (renderer plan, stage 3). Context:
> `--render-image` has `surface-*` styles (`src/app/main.cpp`) but
> `render_manifest.txt` has no surface entries. Scope: that manifest, new PNGs,
> and `main.cpp` if a style must create a surface; not `src/render/` or
> `src/core/`. Done when: the full `xvfb-run -a ctest` passes and you have
> viewed each new PNG. Stop and ask if a surface does not draw or a test
> outside `render/` fails. Report: entries added, what each image shows,
> commands and results.

### Checking a sub-agent's work

- Treat its report as a claim. Re-run the "done when" commands yourself, read
  the diff, and look at any new images before merging or pushing.
- "Should pass" or "probably fixed" means not verified.
- For a review, give the reviewer the diff and the goal, not your conclusion.
- An agent that hit a rule in this file and stopped did the right thing; do
  not re-brief it to push past the rule without the owner's go-ahead.

### Handing work on

When a session ends with work unfinished, leave the branch building and
passing, commit what is done with a message that says what remains, and
report the rest to the owner. Do not leave half-made edits for the next agent.
