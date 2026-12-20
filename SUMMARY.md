# Renderer refactor status

The renderer refactor separates renderer-independent scene data from drawing,
while keeping the legacy OpenGL renderer working during migration.

## Current status

- Stage 3 implementation now covers axes, symmetry, surfaces, and atom
  overlays in addition to atoms, bonds, vectors, and annotations.
- The application builds and all 74 tests pass, on Linux (Xvfb) and in CI.
- `render/exam02-gradient` is resolved. Its old baseline showed no gradient
  arrows: it came from the display path that built only atoms and bonds. A
  pre-migration build (`8d628bb` with the `gradient` style added) renders the
  same image as the migrated renderer, arrows included, so the baseline was
  regenerated.
- All image baselines were regenerated with the default white background.
  `--render-image` now draws into an offscreen framebuffer and ignores the
  system's dark mode, which had turned the old baselines' background black.
- `Scene.h` declared an unused `includeVectors` parameter for
  `SceneBuilder::BuildInternal` that `Scene.cpp` lacked, so the branch did
  not compile; the parameter was removed. The display path needs all vectors.

## Completed

- **Stage 0 — image baselines:** added headless PNG rendering and tolerant
  image-golden tests.
- **Stage 1 — camera:** extracted camera projection, trackball rotation, and
  zoom into the core library.
- **Stage 2 — scene builder:** added a core-only `Scene` and deterministic
  scene dumps for atoms, bonds, vectors, annotations, surfaces, symmetry
  operations, and overlays. Scene goldens cover styles, hidden atoms, labels,
  normal modes, symmetry, axes, annotations, and surface meshes.
- **Stage 3 — atom and bond rendering:** migrated the OpenGL atom and bond
  paths to consume scene records, including visibility, selection, symmetry
  edit behavior, EFP wireframe, atom patterns, and bond coloring. The preview
  canvas retains its existing bond API through a scene-backed adapter.
- **Stage 3 — vectors:** migrated normal-mode and gradient arrows to scene
  vectors, including hidden-atom filtering and render widths. Added gradient
  scene and image goldens.
- **Stage 3 — annotations:** moved OpenGL annotation drawing to scene records
  with validated atom positions and precomputed bond/marker dimensions. Added
  scene coverage for marker, length, angle, and dihedral annotations.
- **Stage 3 — axes and symmetry:** added scene records for coordinate axes and
  GAMESS symmetry planes, rotation axes, and inversion points; OpenGL draws
  these records rather than reading point-group settings directly.
- **Stage 3 — surfaces and overlays:** moved 1D/2D contour and 3D mesh drawing
  to scene surface records, preserving transparent triangle sorting. Atom
  labels now use world-space overlay records with their scale and offset.
  Display scene construction omits unused 3D grid copies.
- Changed renderer code and related test targets treat warnings as errors.

## Verification

- Full application build succeeds; all 74 tests pass, also with
  `MMP_THREADS=64`.

## Next

Continue the renderer plan in `docs/renderer-plan.md`.

## Milestone commits

- `434d241` — `Renderer: add camera and image baselines`
- `7eacfaf` — `Renderer: add scene builder and scene goldens`
