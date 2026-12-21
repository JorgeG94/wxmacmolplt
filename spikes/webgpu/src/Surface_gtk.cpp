// Surface creation for wxGTK (GTK 3): X11 via Xlib window, Wayland via a
// wl_subsurface (see Surface_wayland.inc).
#include "Surface.h"
#include <wx/window.h>
#include <gtk/gtk.h>
#include <gdk/gdk.h>
#include <gdk/gdkx.h>
#ifdef GDK_WINDOWING_WAYLAND
#include <gdk/gdkwayland.h>
#endif
#include <cstdio>
#include <cstring>

#ifdef MMP_SPIKE_WAYLAND
#include "Surface_wayland.inc"
#endif

static WGPUSurface CreateX11Surface(WGPUInstance instance, GdkWindow *gw) {
	// wx draws into the widget's own GdkWindow. GTK 3 makes child windows
	// client-side by default; force an X11 window so we have an XID.
	gdk_window_ensure_native(gw);
	Display *dpy = gdk_x11_display_get_xdisplay(gdk_window_get_display(gw));
	Window xid = gdk_x11_window_get_xid(gw);
	gdk_display_sync(gdk_window_get_display(gw)); // the XID must exist on the server
	WGPUSurfaceSourceXlibWindow src = WGPU_SURFACE_SOURCE_XLIB_WINDOW_INIT;
	src.display = dpy;
	src.window = uint64_t(xid);
	WGPUSurfaceDescriptor sd = WGPU_SURFACE_DESCRIPTOR_INIT;
	sd.nextInChain = &src.chain;
	return wgpuInstanceCreateSurface(instance, &sd);
}

WGPUSurface CreateSurfaceForWindow(WGPUInstance instance, wxWindow *window) {
	GtkWidget *w = static_cast<GtkWidget *>(window->GetHandle());
	if (!w || !gtk_widget_get_realized(w)) {
		fprintf(stderr, "window is not realised yet\n");
		return nullptr;
	}
	GdkWindow *gw = window->GTKGetDrawingWindow();
	if (!gw) { fprintf(stderr, "no GdkWindow\n"); return nullptr; }
	GdkDisplay *gd = gdk_window_get_display(gw);
	if (GDK_IS_X11_DISPLAY(gd)) return CreateX11Surface(instance, gw);
#ifdef MMP_SPIKE_WAYLAND
	if (GDK_IS_WAYLAND_DISPLAY(gd)) return CreateWaylandSurface(instance, window, gw);
#endif
	fprintf(stderr, "unsupported GDK backend\n");
	return nullptr;
}
