# Renderer refactor status

The renderer refactor separates renderer-independent scene data from drawing,
while keeping the legacy OpenGL renderer working during migration.

## Current status

- Stage 3 implementation now covers axes, symmetry, surfaces, and atom
  overlays in addition to atoms, bonds, vectors, and annotations.
- The application builds; all 73 tests other than `render/exam02-gradient`
  pass. Scene dump baselines were refreshed and pass.
- **Stopped at:** `render/exam02-gradient` differs from its existing PNG
  baseline. The reviewer traced the changed pixels to gradient vectors now
  reaching OpenGL through the full scene; the earlier display path built only
  atoms and bonds. The legacy renderer did draw these vectors, so the baseline
  needs comparison against that behavior. A read-only comparison with the
  pre-migration executable could not run because it does not support the
  gradient render style argument. A refresh of this PNG was denied; do not
  retry without explicit authorization.
- The work is uncommitted. Unrelated untracked `docs/`, `msn.xyz`, and
  `waterbox.xyz` have been left untouched.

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

- Full application build succeeds. The 73-test suite excluding
  `render/exam02-gradient` passes.

## Next

Compare the gradient render against legacy output, resolve the image baseline
difference, and complete the full 74-test verification.

## Milestone commits

- `434d241` — `Renderer: add camera and image baselines`
- `7eacfaf` — `Renderer: add scene builder and scene goldens`
