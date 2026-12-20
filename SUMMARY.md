# Renderer refactor status

The renderer refactor separates renderer-independent scene data from drawing,
while keeping the legacy OpenGL renderer working during migration.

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
- Changed renderer code and related test targets treat warnings as errors.

## Verification

- Full application build: 74 CTests pass, including reader, scene, and image
  goldens.

## Next

Continue Stage 3 by migrating axes/symmetry, surfaces, and overlays, checking
image baselines after each feature.

## Milestone commits

- `434d241` — `Renderer: add camera and image baselines`
- `7eacfaf` — `Renderer: add scene builder and scene goldens`
