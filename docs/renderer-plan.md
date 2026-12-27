# Renderer refactor plan

Status: in progress (updated 2026-12-21). Stages 0-6 are implemented (each
stage's status is under it; the owner's on-screen check of stage 6 is
pending); stage 7 is a spike. Goal: replace the legacy OpenGL renderer with a
WebGPU one, by first separating *what to draw* from *how to draw it*.

## Where we started

- About 10k lines of drawing code: `src/render/OpenGLGraphics.cpp` (4.3k),
  `src/render/glf.cpp` (1.7k, bitmap/texture fonts), `src/app/mpGLCanvas.cpp`
  (3.4k, canvas + mouse handling + export), `src/app/preview_canvas.cpp`
  (builder preview, 0.5k).
- Fixed-function OpenGL throughout: immediate mode, display lists, GLU
  quadrics for every sphere and cylinder, `glLight`/`glMaterial`, the matrix
  stack, and picking with `GL_SELECT` (`SELECT_BUFFER_SIZE` 128, which
  overflows on dense scenes).
- Two optional GLSL 1.x shaders (`resources/shaders`: per-pixel light,
  shadows with a depth FBO), quad-buffer stereo, export through
  `glReadPixels` (hi-res images, printing via `MolPrintOut`, GIF movies).
- Drawing code reads `MoleculeData` and `WinPrefs` and issues GL calls as it
  goes; deciding what to draw and drawing it are one step.
- On macOS a legacy GL context (2.1) and a modern one can't be mixed, so the
  old renderer can't be converted call by call.

## Target architecture

```
 core library (molecule, surfaces, prefs)          no GL, no wx
        |
        v
 Camera  +  SceneBuilder  ------------------->  Scene          no GL, no wx
                                                  |  spheres, cylinders, lines,
                                                  |  meshes, labels, overlays,
                                                  |  ids for picking
              +-----------------------------------+------------------+
              v                                   v                  v
        Picking (CPU rays)               RenderBackend         RenderBackend
                                         legacy GL (interim)   WebGPU (wgpu-native)
              ^                                   ^                  ^
              +------------------ wx app (canvas, input, export) ----+
```

- `Camera`: view and projection matrices, trackball, zoom, fit. Builds on
  `MoleculeData::TotalRotation` and the core `VirtualSphere`.
- `Scene`: plain data. Rebuilt only when the molecule, frame, preferences or
  selection change; rotating changes only the camera.
- `RenderBackend` (`src/render/RenderBackend.h`, no GL or wx headers):
  `Configure(RenderSettings)`, `Resize`, `Render(scene, camera, FrameOptions)`,
  `RenderOffscreen(scene, camera, FrameOptions, w, h) -> RGBA`,
  `ReleaseSceneResources`, `Finish`. Export, printing and movies use the
  offscreen call.
- Scene, camera and picking depend on neither GL nor wx, so they can be tested
  headless and reused from Python later.

## Stages

Each stage leaves the app working and is committed to main on its own.

### 0. Image baselines

- Add `--render-image <input> <style> <out.png>`: open a file, render
  offscreen with the current renderer, write a PNG (same headless mode as
  `--golden-dump`).
- A reference set: water.log, an orbital surface, a vibration, msn.xyz, a
  PDB, a builder structure; ball-and-stick, wireframe, labels on, surfaces
  solid/wire/transparent.
- Done when: references exist and the image comparison runs in CTest
  (with a tolerance; Mesa under xvfb on Linux CI).
- You check: the reference images look like the app.

### 1. Camera

- Replace `glRotate`/`gluPerspective`/matrix-stack code with an explicit
  `Camera`; the legacy renderer loads its matrices with `glLoadMatrixf`.
- Move trackball and zoom maths out of `mpGLCanvas`.
- Done when: unit tests for the camera maths; image baselines unchanged.
- You check: rotate, zoom, translate, the View > Rotate menu items, rotate
  animation.

### 2. Scene builder

- `Scene` types and a core-only `SceneBuilder` from molecule + prefs +
  selection.
- Preserve hidden atoms and bonds, styles, labels, bond orders, colour bond
  halves, EFP state, normal-mode and gradient vectors, and annotations.
- Capture 1D/2D grids and 3D surface grids/meshes, symmetry operations, and
  world- or screen-space overlays as renderer-independent records.
- Done when: scene goldens (a text dump of the scene per input and style)
  run in CTest, including representative annotations, hidden geometry,
  surfaces, symmetry, and overlays.
- You check: nothing yet; no visible change.

### 3. Legacy renderer draws from the scene

- Rewrite `OpenGLGraphics.cpp` to draw a `Scene`, feature by feature, each
  step checked against the stage-0 images.
- This proves the scene holds everything the app shows, with the renderer we
  trust; differences are scene-builder bugs, not renderer bugs.
- Done when: every feature goes through the scene; images match.
- You check: each feature as it moves over (list below).

Status: every feature draws from the scene (commit 7cead11), and the images
that exist match the pre-migration renderer. A design review of the scene
layer found what remains; finish it in this order, each step checked against
the images. Steps 1 to 6 are done (8cdfc3a, e53c637, f1703ca, 9114fed,
34fd67a, 640640d) with their leftovers (image goldens for vibration arrows,
dashed and wide contours, highlight, symmetry edit and hydrogen bonds, and a
dark-mode test: 4309e65..e1754bd; surface mesh reuse, the smaller
`GLRenderCache::Key` and the 1D plot in the scene: 8e2d474..4b6f2bc), and
step 7 is done (22458bc..3c60508): stage 3 is complete. Step 5 is more cautious than written: many paths change the model
and only call `Draw()`, so every draw rebuilds the scene except the
camera-only draws from `MolDisplayWin::Rotate`; paint, expose and resize still
rebuild (cheap now that unchanged surface meshes are reused). Known oddities
kept as they were: the 1D plot's axis and end spheres take the GL colour left
by the previous drawing, and its marker sphere is drawn only when the first
value is non-zero. The steps:

1. Image goldens for surfaces: 3D solid/wire/transparent, MEP colouring,
   2D contours, 1D plots, verified against the pre-migration renderer.
   Surface drawing was migrated without them. Also: the `exam10-vibration`
   golden draws no vibration arrows, and the dark-mode guard has no test.
2. Surface mesh cache key: `GLRenderCache` keys surface meshes on addresses of
   the per-draw scene (`OpenGLGraphics.cpp`, `DrawSceneSurfaceMesh`), so hits
   depend on the allocator and GPU memory grows. Key on a stable surface id
   plus a mesh revision.
3. Delete the dead legacy surface code (`Surf*::Draw3DGL`,
   `Contour2DGrid3DGL`, `CreateSolidSurface`/`CreateWireSurface`, about 640
   lines in `OpenGLGraphics.cpp`, still declared in `SurfaceTypes.h`).
4. Builder reads, never writes: bring 1D/2D surface grids up to date before
   building (where `ReleaseLists`/`UpdateSurface` already run) so
   `SceneBuilder` takes `const MoleculeData &` and `const WinPrefs &`. Split
   `BuildInternal` (about 350 lines; annotations are built twice).
5. Keep the scene: the window owns a `Scene` and a generation counter,
   rebuilt on the same signals as `ReleaseLists`, and the renderer takes
   `const Scene &`. Rotating then changes only the camera, as designed above.
6. Decisions out of the renderer: 2D contouring (with a guard for a zero
   contour increment, now undefined behaviour), which lobes to draw, value
   colouring, normals and alpha become resolved records (a mesh with
   per-vertex position, normal and RGBA and `uint32_t` indices; line sets with
   colour and dash). Hydrogen-bond colour, the bond-half split point, line
   widths, label and annotation colours, and highlight / symmetry-edit state
   move into the scene too. Backend quality options (tessellation, shaders)
   may stay renderer settings.
7. Clear record types: split `SceneSurface` (one struct for 1D, 2D and 3D)
   into per-kind records with enums instead of `int`s; give `SceneAtom` both
   the sphere radius and the drawn radius; make ids explicit (atom index vs a
   typed pick id) before stage 4 relies on them.

### 4. CPU picking

- Ray cast against scene spheres and cylinders (and surface triangles where
  needed), with the camera; replace `GL_SELECT` in the main and preview
  canvases.
- Done when: picking tests in CTest (known click -> known atom/bond).
- Status: bond sites are scene records (98cf617..ea22ab3) and the core has a
  CPU picker, `ScenePicker::Pick`, with `Camera::RayThroughPixel` and the
  `core/picking` tests (b457927); it picks bond sites too (6746eac). Both
  canvases pick with it (0ca27b0). While the GL path remained,
  `--pick-compare` picked every 4th pixel of an 800x600 window both ways and
  the `pick/` CTest entries failed when the pickers disagreed more than a
  per-case limit allowed (1d6878c); it found that `GL_SELECT` itself had
  picked over the whole window since 434d241 (fixed in 2555d79). Known
  differences from the old GL pick: silhouettes differ by about a pixel (GL
  took the whole pixel square, the CPU takes a ray through its centre);
  length and angle annotations are picked as solid tubes (GL drew dashed
  screen-facing strips); labels are not picked (GL picked a label as its
  atom); the preview canvas casts one ray where GL used a 2x2 pixel region.
  No spatial acceleration yet. The owner checked clicking by hand, and the
  GL path was deleted: `PickWithGL`, `PrepareToPick`, `MMP_GL_PICKING`,
  `--pick-compare`, the `pick/` tests (they used `GL_SELECT` as their
  reference) and the GL selection names in the renderer and the text
  renderer. The `core/picking` tests remain. Stage 4 is complete. Not
  checked: zoomed or moved views on other GL drivers.
- You check: selecting atoms and bonds, builder clicks, annotations, on
  msn.xyz too.

### 5. Text

- Glyph atlas rasterised on the CPU (stb_truetype, bundled DejaVu Sans from
  `resources/fonts`), drawn as textured quads; remove `glf`.
- Done when: labels and annotations render from the atlas; images within
  tolerance.
- You check: atom labels, numbers, annotation values, sizes from preferences.
- Status: the core builds the atlas and lays text out (`src/core/text/`,
  stb_truetype vendored under `third_party/stb`, DejaVu Sans in
  `resources/fonts`; ccad240, `core/text` test). The OpenGL renderer draws
  atom labels, axis labels, annotation values and the rotation angles line
  from it (a467468), alpha blended: world text is queued and drawn after the
  opaque geometry and before the transparent surfaces. The
  `render/ethanol-pdb-labels` reference changed with it (glyphs only). `glf`
  and its fonts (`arial1.*`, `BsVeraSans.fdb`, `COPYRIGHT.BITSTREAM`) and
  the font loading in `main.cpp` and `mpGLCanvas` are removed; images are
  byte-identical before and after. Stage 5 is complete. Not checked: macOS, HiDPI scale, non-ASCII text,
  other glyph weights.

### 6. Canvas split

- Split `mpGLCanvas` into input handling (rotate, zoom, select, build tools)
  and a `RenderBackend` the canvas owns; export, print and movies use
  `RenderOffscreen`.
- The legacy GL code is now one backend behind the interface.
- Done when: no GL calls outside the backend; images unchanged.
- You check: export image, print, GIF movie, builder preview.
- Status: `MpGLCanvas` keeps the input and owns a `RenderBackend`;
  `GLRenderBackend` (`src/render/GLRenderBackend.{h,cpp}`, the former
  `OpenGLGraphics.cpp`) is the legacy GL implementation. It owns what the
  window used to keep for drawing (sphere list, shaders and shadow map,
  annotation texture, `GLRenderCache`, sorted transparent triangles) and no
  longer reads `MoleculeData` or `WinPrefs`. What the interface needs beyond
  the scene and the camera: `RenderSettings` (atom quality, shader mode,
  lighting, background colour, shader folder; applied by `Configure`) and
  `FrameOptions` (stereo eye and offset, rotation overlay, selection
  rectangle, shadow focus). `Camera` now keeps the arguments of `SetView`
  (rotation, centroid, zoom), which the legacy backend places the model with.
  `getImage`, tiled export, printing and GIF frames render with
  `RenderOffscreen` into a framebuffer object, one canvas sized tile at a time
  with a frustum from `MpGLCanvas::MakeTileCamera`. Picking and editing no
  longer ask GL for matrices (`WindowProjection`). `src/app` has no GL calls.
  `--render-image` images are byte-identical to before. Tiles of exports and
  prints are drawn into a framebuffer instead of the window's back buffer, and
  Mesa rasterises the two with mirrored tie breaking along facet edges. Against
  3a13ea1 (water, ethanol labels, vibration and orbital images at five export
  and print sizes) about 0.1 to 0.7% of the pixels differ by 1 in a colour
  channel, and 0 to 2 pixels per image, on a facet edge, differ by more (the
  worst: 178). The float frustum of `MakeTileCamera` is not the cause: tiles
  drawn into the back buffer again are byte-identical to the old ones, and a
  16 bit depth buffer makes the difference much larger. Rendering the tiles
  with the projection mirrored in y reproduces the old bytes exactly, but it
  would mirror polygon stipples, so it is not done. Without framebuffer
  objects the offscreen call fails: the export, print, GIF and clipboard code
  tell the user and stop (there is no back buffer path). The builder preview is not
  drawn through `RenderBackend`: it has its own lighting, culling and GLU
  spheres, and a `Scene` drawn by the main backend would change how it looks.
  Its GL moved as it was into `GLPreviewRenderer`; giving the backend a
  preview frame style is left for stage 8. Not changed: shadows (shader mode
  2) are only rendered for on-screen frames, as before, so exports use a
  stale shadow map. Not checked: macOS, stereo, printing to a real printer, the builder preview, interactive
  use.

### 7. WebGPU spike (can run any time after stage 1)

- Small test program: a wx window showing a few thousand impostor spheres via
  `wgpu-native` on macOS (CAMetalLayer on the NSView) and Linux (X11 and
  Wayland under GTK).
- CI: run it headless with lavapipe (Mesa software Vulkan).
- Decision gate: if the glue is not workable, stages 0-6 still stand and the
  backend is GL 4.1 core instead.
- Status: the spike is in `spikes/webgpu/` (standalone CMake, pinned
  `wgpu-native` v29.0.0.0, impostor spheres). It runs on Linux under X11 and
  under Wayland (GTK, via a sub-surface), and headless on lavapipe (`--screenshot`).
  The macOS path (`CAMetalLayer` on the `NSView`) is written but not built or run.
  Recommendation: WebGPU via `wgpu-native`; see the README there.

### 8. WebGPU backend

- Implements `RenderBackend`, selected with `MMP_RENDERER=webgpu` or a
  preference; the legacy backend stays the default.
- Atoms and bonds as instanced ray-cast impostors (exact spheres and
  cylinders); surfaces as meshes; transparency (sorted or weighted blended);
  per-pixel lighting, optional ambient occlusion and outlines; text from the
  stage-5 atlas; offscreen rendering for export.
- Shaders in WGSL.
- Done when: the image baselines pass with the WebGPU backend (own tolerance),
  on Linux CI with lavapipe.
- You check: everything in the parity list, plus speed on msn.xyz.

Beside this stage there is already a CPU ray tracer for still pictures of
atoms and bonds (`src/core/model/PublicationImage.cpp`); it does not implement
`RenderBackend` and does not replace either backend.

### 9. Switch and delete

- WebGPU becomes the default after a period of use; then delete the legacy
  backend, GLU, GLEW, display lists and the old shaders.
- Quad-buffer stereo is dropped (see decisions); side-by-side or anaglyph can
  be added as a backend option.

## Feature parity checklist

| Feature | Current code | Notes |
| --- | --- | --- |
| Atoms, bonds: ball-and-stick, wireframe | `DrawMoleculeCoreGL`, `DrawBond`, `GLRenderCache` | bond orders, colour bond halves, bond patterns |
| Hydrogen bonds | `DrawHydrogenBond` | dashed |
| EFP fragments, EFP wireframe | `DrawMoleculeCoreGL` | `ShowEFPWireFrame` |
| Selection highlight | `patterns.h` stipple | needs a shader effect instead of stipple |
| Halos around the atoms of an NMR peak or a z-matrix row (coloured) | `DrawAtomHalos` | `SceneAtomHalo` records; flat inside faces of a larger sphere |
| Atom labels: symbol, number, custom | `DrawLabel`, `GLTextRenderer` | stage 5 |
| Annotations: length, angle, dihedral, marker | `Annotation*::draw` | text + lines |
| Axes, symmetry elements | `AddAxisGL`, `AddSymmetryOperators` | |
| Normal mode vectors, gradient vectors | `DrawMoleculeCoreGL` | arrows; mode animation |
| 3D surfaces: orbital, density, MEP, general | `Surf3DBase::Create*Surface`, `Draw3DGL` | solid, wire, transparent (sorted triangles), coloured by MEP |
| 2D/1D surfaces in 3D | `Surf2DBase::Draw3DGL`, `Surf1DBase::Draw3DGL` | contour lines in a plane |
| Builder bonding sites, preview canvas | `DrawBondingSites`, `preview_canvas.cpp` | |
| Static and window labels | `DrawStaticLabel` | overlays |
| Lighting, shadows | `perpixel_dirlight`, `shadows` shaders | standard in the new backend |
| Stereo | `WX_GL_STEREO`, `StereoOffset` | quad-buffer dropped |
| Image export, hi-res, printing | `GenerateHiResImage`, `MolPrintOut` | offscreen render |
| GIF movies (frames, modes) | `WriteGIFMovie` | offscreen render per frame |

## Testing

- Scene goldens: text dumps of the scene per input and style; headless, on
  every CI platform (stage 2).
- Image goldens: offscreen PNGs compared with a tolerance; legacy backend on
  Mesa/xvfb, WebGPU backend on lavapipe (stages 0, 3, 8).
- Picking tests: scripted clicks against known scenes (stage 4).
- Camera unit tests (stage 1).
- Existing reader and grid goldens keep running throughout.
- On-screen checks by you at the end of each stage, using the "You check"
  list.

## Risks

- wgpu-native's `webgpu.h` is still settling; pin a release and wrap it in
  our own thin layer.
- wx on GTK/Wayland: getting a surface for WebGPU may need a sub-surface or
  X11 fallback; the stage-7 spike finds out.
- Image comparisons across GPUs and drivers vary; tolerances and Mesa on CI
  keep them stable, with on-screen checks as the final word.
- Scene rebuild cost on large files (msn.xyz, 15k atoms): rebuild only on
  change, upload instance buffers once.
- Transparency of surfaces needs a sorting or order-independent method; the
  current code sorts triangles on the CPU.

## Open decisions

- Quad-buffer stereo: drop it (proposed). Keep side-by-side or anaglyph as an
  option if anyone uses stereo.
- WebGPU implementation: `wgpu-native` (proposed: prebuilt binaries, shared
  with `wgpu-py`) or Dawn.
- Python rendering later: scene from the bindings plus `wgpu-py`/`pygfx`, or
  our backend exposed directly. Out of scope for this plan.
