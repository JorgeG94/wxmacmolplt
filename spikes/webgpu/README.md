# WebGPU spike (renderer plan, stage 7)

A wxWidgets window that draws 4000 overlapping impostor spheres with
`wgpu-native`: instanced billboards, the fragment shader intersects the exact
sphere, writes the depth (`frag_depth`) and lights it (Lambert plus a specular
term). It answers the stage 7 decision gate: can WebGPU be glued into a wx
window on Linux (X11, Wayland under GTK) and macOS, and does it run headless on
Mesa's software Vulkan (lavapipe).

Standalone: not part of the top-level build, nothing here is built by CI.

## Build

Linux: `libwxgtk3.2-dev libgtk-3-dev ninja-build xvfb mesa-vulkan-drivers`
(add `libwayland-dev` for the Wayland path; it is detected automatically).
macOS: `brew install wxwidgets ninja`.

```sh
cmake -S spikes/webgpu -B build-webgpu -G Ninja
cmake --build build-webgpu
```

Configure downloads the pinned `wgpu-native` release (`v29.0.0.0`, prebuilt
shared library plus `webgpu.h`) into the build directory and checks its SHA-256.
The pin and hashes are in `cmake/FetchWgpu.cmake`. Nothing downloaded is
committed.

## Run

```sh
xvfb-run -a build-webgpu/wgpu_spike --screenshot out.png   # headless, offscreen, exits
xvfb-run -a build-webgpu/wgpu_spike --frames 60            # live window, present 60 frames, resize halfway, exit
build-webgpu/wgpu_spike                                    # interactive: drag rotates, wheel zooms
```

`--size WxH` sets the window or screenshot size. `--screenshot` does not create
a window (the X server is only there so the same command works everywhere).
`MMP_SPIKE_HOLD=1` with `--frames` keeps the window open after the frames, for
taking a screen capture. Force a GDK backend with `GDK_BACKEND=x11|wayland`.

Wayland, headless: `weston --backend=headless --renderer=pixman --socket=wl-spike --debug &`,
then `WAYLAND_DISPLAY=wl-spike GDK_BACKEND=wayland MMP_SPIKE_HOLD=1 build-webgpu/wgpu_spike --frames 20 &`
and `WAYLAND_DISPLAY=wl-spike weston-screenshooter` (needs `XDG_RUNTIME_DIR`).

## Files

| File | What |
| --- | --- |
| `src/SphereRenderer.*` | All WebGPU: instance, device, pipeline, WGSL, surface and offscreen rendering with readback. No wx. |
| `src/Surface.h`, `Surface_gtk.cpp`, `Surface_wayland.inc` | wx window to `WGPUSurface` on GTK (X11 Xlib window; Wayland `wl_subsurface`). |
| `src/Surface_mac.mm` | Same for macOS: `NSView` gets a `CAMetalLayer`. |
| `src/main.cpp` | Options, wx frame and canvas, mouse rotation, resize. |
| `src/Png.*` | Dependency-free PNG writer for `--screenshot`. |

## What was found

Verified here (Ubuntu 24.04, wxGTK 3.2, GTK 3.24, lavapipe/llvmpipe, Mesa):

- **Offscreen on lavapipe**: works; `--screenshot` renders 800x600, reads back
  through a `MapRead` buffer and writes a PNG. Spheres are shaded and the depth
  is right where they intersect.
- **X11 (xvfb)**: works. The surface is made from the canvas's own X window;
  60 frames present, and resizing (done by the program halfway through
  `--frames`) reconfigures the surface and depth buffer without errors. A screen
  capture of the live window shows the same image as the offscreen one.
- **Wayland (GTK, weston headless)**: works, with a sub-surface. Presenting
  straight into the toplevel's `wl_surface` cannot work because GTK commits its
  own buffers there, so the canvas gets its own `wl_surface` as a
  `wl_subsurface` (desynchronised, empty input region). The globals
  (`wl_compositor`, `wl_subcompositor`) are bound on a private event queue.
  Not done: following the widget's position when the layout changes, and
  client-side-decoration offsets (the position is taken once, at creation).
- **macOS**: written (`Surface_mac.mm`), **not built or run**: there is no Mac
  here. It sets `wantsLayer`, installs a `CAMetalLayer` on the `NSView`,
  sets `contentsScale`, and passes the layer to `WGPUSurfaceSourceMetalLayer`.
  The `wgpu-native` macOS archives are pinned and hashed in the CMake file,
  but the macOS link flags and the Objective-C++ file are unverified. Expect to
  fix small things (the `wxWindow::GetHandle()` cast, drawable size on Retina).

Frame times on lavapipe (software, 4000 spheres, 800x600, 8 cores shared with
the build box, so only indicative): about 20-40 ms per presented frame in the
window, 30-50 ms for an offscreen frame with readback (first frame 40-160 ms with
pipeline and shader compilation). A GPU would be orders of magnitude faster.

## Gotchas

- `webgpu.h` has churned: v29 uses `WGPUStringView`, callback-info structs with
  `userdata1/2`, `WGPUSurfaceSource*` (not `...Descriptor...`), `depthSlice`
  and `WGPU_*_INIT` macros. Use the `_INIT` macros for every struct: it
  survived several field additions. Pin the release and keep all calls in
  `SphereRenderer.cpp`.
- Callbacks: requests use `WGPUCallbackMode_AllowSpontaneous` and complete
  inside the call on wgpu-native; map readback needs `wgpuDevicePoll(wait)`.
- GTK realisation: create the surface after the frame has been shown and the
  event loop has run (`CallAfter` from `OnInit`). `GetHandle()` is the
  `GtkWidget`; the drawable is `GTKGetDrawingWindow()`, and in GTK 3 it is
  client-side unless `gdk_window_ensure_native()` is called first. Sync the
  display (`gdk_display_sync`) so the XID exists on the server before wgpu
  uses it.
- wx must not paint over the canvas: `wxBG_STYLE_PAINT`, empty erase handler,
  and a `wxPaintDC` in `OnPaint` to validate the region.
- The shared library has no SONAME, so CMake marks it `IMPORTED_NO_SONAME` and
  sets a build rpath; without that a relative `-B` makes the binary look for
  the library by a relative path.
- Present mode Fifo (vsync) is used; on xvfb/lavapipe this is not throttled
  to a display rate.
- Sphere impostor quad size must cover the perspective silhouette (plane
  through the centre, 15 percent margin); depth is written from the ray hit,
  so spheres intersect correctly.

## Recommendation (decision gate)

Go with WebGPU through prebuilt `wgpu-native`. The surface glue is small (about
30 lines per platform), it ran on X11 and on Wayland with a sub-surface, the
same code renders offscreen for tests, and lavapipe runs it in CI with no GPU.
Dawn would add a large build for no benefit here; GL 4.1 core stays the
fallback only if macOS fails when someone builds `Surface_mac.mm` on a Mac.
Before stage 8: build and run the macOS path, and decide how the Wayland
sub-surface follows layout changes.
