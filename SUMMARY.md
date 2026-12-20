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
- Changed renderer code and related test targets treat warnings as errors.

## Verification

- Core-only build: 9 CTests pass.
- Full application build: 72 CTests pass, including reader, scene, and image
  goldens.

## Next

Stage 3 is to move legacy OpenGL drawing to consume `Scene`, feature by
feature, checking the existing image baselines as each feature moves.

## Milestone commits

- `434d241` — `Renderer: add camera and image baselines`
- `7eacfaf` — `Renderer: add scene builder and scene goldens`
