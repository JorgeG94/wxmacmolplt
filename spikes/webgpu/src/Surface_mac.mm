// Surface creation for wxOSX (Cocoa): the NSView gets a CAMetalLayer and wgpu
// renders into it. Written without access to a Mac: not built or run.
#include "Surface.h"
#include <wx/window.h>
#import <AppKit/AppKit.h>
#import <QuartzCore/CAMetalLayer.h>
#include <cstdio>

WGPUSurface CreateSurfaceForWindow(WGPUInstance instance, wxWindow *window) {
	NSView *view = (NSView *)window->GetHandle();
	if (!view) { fprintf(stderr, "no NSView\n"); return nullptr; }
	CAMetalLayer *layer = [CAMetalLayer layer];
	layer.contentsScale = window->GetContentScaleFactor();
	[view setWantsLayer:YES];
	[view setLayer:layer];
	// The layer's drawable size follows the view; wgpu sets it from the
	// configured surface size (pixels, so multiply points by the scale).

	WGPUSurfaceSourceMetalLayer src = WGPU_SURFACE_SOURCE_METAL_LAYER_INIT;
	src.layer = (__bridge void *)layer;
	WGPUSurfaceDescriptor sd = WGPU_SURFACE_DESCRIPTOR_INIT;
	sd.nextInChain = &src.chain;
	return wgpuInstanceCreateSurface(instance, &sd);
}
