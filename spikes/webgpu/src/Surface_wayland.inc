// Wayland under GTK 3. GTK owns the toplevel's wl_surface and commits its own
// buffers to it, so wgpu cannot render into it directly: the canvas gets its own
// wl_surface, attached to the toplevel as a wl_subsurface. Included from
// Surface_gtk.cpp when wayland-client is available.
#include <wayland-client.h>

namespace {
struct WlGlobals { wl_compositor *compositor = nullptr; wl_subcompositor *sub = nullptr; };
void OnGlobal(void *data, wl_registry *reg, uint32_t name, const char *iface, uint32_t version) {
	auto *g = static_cast<WlGlobals *>(data);
	if (!strcmp(iface, "wl_compositor"))
		g->compositor = static_cast<wl_compositor *>(wl_registry_bind(reg, name, &wl_compositor_interface, version < 4 ? version : 4));
	else if (!strcmp(iface, "wl_subcompositor"))
		g->sub = static_cast<wl_subcompositor *>(wl_registry_bind(reg, name, &wl_subcompositor_interface, 1));
}
void OnGlobalRemove(void *, wl_registry *, uint32_t) {}
const wl_registry_listener kRegistryListener = {OnGlobal, OnGlobalRemove};
}

static WGPUSurface CreateWaylandSurface(WGPUInstance instance, wxWindow *window, GdkWindow *gw) {
	GdkDisplay *gd = gdk_window_get_display(gw);
	wl_display *display = gdk_wayland_display_get_wl_display(gd);
	GdkWindow *top = gdk_window_get_toplevel(gw);
	wl_surface *parent = gdk_wayland_window_get_wl_surface(top);
	if (!display || !parent) { fprintf(stderr, "no wl_surface for the toplevel\n"); return nullptr; }

	// Bind the globals on a private queue so GDK's own dispatching is untouched.
	wl_event_queue *q = wl_display_create_queue(display);
	wl_display *wrapped = static_cast<wl_display *>(wl_proxy_create_wrapper(display));
	wl_proxy_set_queue(reinterpret_cast<wl_proxy *>(wrapped), q);
	WlGlobals g;
	wl_registry *reg = wl_display_get_registry(wrapped);
	wl_registry_add_listener(reg, &kRegistryListener, &g);
	wl_display_roundtrip_queue(display, q);
	if (!g.compositor || !g.sub) { fprintf(stderr, "compositor lacks wl_subcompositor\n"); return nullptr; }

	wl_surface *child = wl_compositor_create_surface(g.compositor);
	wl_subsurface *ss = wl_subcompositor_get_subsurface(g.sub, child, parent);
	wl_subsurface_set_desync(ss); // present independently of GTK's commits
	// Position relative to the toplevel (does not follow later layout changes
	// or client-side-decoration offsets: a real backend must).
	int x = 0, y = 0;
	GtkWidget *w = static_cast<GtkWidget *>(window->GetHandle());
	gtk_widget_translate_coordinates(w, gtk_widget_get_toplevel(w), 0, 0, &x, &y);
	wl_subsurface_set_position(ss, x, y);
	// Let pointer input fall through to GTK.
	wl_region *empty = wl_compositor_create_region(g.compositor);
	wl_surface_set_input_region(child, empty);
	wl_region_destroy(empty);
	wl_surface_commit(child);
	wl_display_roundtrip_queue(display, q);

	WGPUSurfaceSourceWaylandSurface src = WGPU_SURFACE_SOURCE_WAYLAND_SURFACE_INIT;
	src.display = display;
	src.surface = child;
	WGPUSurfaceDescriptor sd = WGPU_SURFACE_DESCRIPTOR_INIT;
	sd.nextInChain = &src.chain;
	return wgpuInstanceCreateSurface(instance, &sd);
}
