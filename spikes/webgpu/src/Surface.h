#pragma once
#include <webgpu/webgpu.h>

class wxWindow;

// Creates a wgpu surface for a realised, shown wx window. The window must have
// a native handle (X11 window / wl_surface / NSView) when this is called.
// Returns null on failure and writes a reason to stderr.
WGPUSurface CreateSurfaceForWindow(WGPUInstance instance, wxWindow *window);
