#include "Globals.h"
#include "mmp_gl.h"
#include "preview_canvas.h"
#include "Math3D.h"
#include "VirtualSphere.h"
#include "WxCoreConvert.h"
#include "Prefs.h"
#include "MolDisplayWin.h"
#include "Camera.h"
#include "ScenePicker.h"

#include <cstdlib>
#include <iostream>
#include <algorithm>

extern WinPrefs *gPreferences;

/* ------------------------------------------------------------------------- */

PreviewCanvas::PreviewCanvas(wxWindow *parent,
							 wxWindowID id,
							 int *attributes,
							 const wxPoint& position,
							 const wxSize& size,
							 long style,
							 const wxString& name)
	:
	  wxGLCanvas(parent, id, attributes, position, size, style, name),
	  centroid(0, 0, 0) {

	context = new wxGLContext(this);

	InitRotationMatrix(global_rotation);
	struc = NULL;
	fov = 45.0f;

	was_dragging = false;
	selected = -1;

}

/* ------------------------------------------------------------------------- */

PreviewCanvas::~PreviewCanvas() {

	if (context) {
		delete context;
		context = NULL;
	}
	
}

/* ------------------------------------------------------------------------- */

/* ------------------------------------------------------------------------- */

void PreviewCanvas::OnPaint(wxPaintEvent& /*event*/) {

	wxPaintDC paintDC(this);
	Render();

}  

/* ------------------------------------------------------------------------- */
   
void PreviewCanvas::OnSize(wxSizeEvent& /*event*/) {
	
	/* wxGLCanvas::OnSize(event); */

	Refresh();
	Update();

}

/* ------------------------------------------------------------------------- */
/**
 * This function draws the preview of the currently selected structure, if
 * any.  It makes and leaves the canvas' own OpenGL context current.  The
 * background color of the canvas and all other parameters are set by the
 * global preferences for now.
 */

void PreviewCanvas::Render() {

	SetCurrent(*context);

	int width, height;
	GetClientSize(&width, &height);
	double scaleContent = GetContentScaleFactor();
	width *= scaleContent;
	height *= scaleContent;

	PreviewFrame frame;
	if (struc) {
		frame.atoms = struc->atoms.data();
		frame.atomCount = struc->GetNumAtoms();
		frame.bonds = struc->bonds.data();
		frame.bondCount = struc->GetNumBonds();
		frame.pruneAtom = struc->atom_to_prune;
	}
	frame.prefs = gPreferences;
	CopyMatrix(global_rotation, frame.rotation);
	frame.centroid = centroid;
	frame.fieldOfView = fov;
	frame.width = width;
	frame.height = height;
	RGBColor *BackgroundColor = gPreferences->GetBackgroundColorLoc();
	frame.background = SceneColor{BackgroundColor->red / 65536.0f,
								  BackgroundColor->green / 65536.0f,
								  BackgroundColor->blue / 65536.0f, 1.0f};
	renderer.Draw(frame);

	SwapBuffers();

}

/* ------------------------------------------------------------------------- */

/**
 * This function causes the preview canvas to display the specified structure.
 * The canvas does not make its own copy of the structure and will not free
 * the structure on deletion.  The parent control should manage this (as
 * the BuilderDlg does).
 * @param structure A pointer to the structure to display.
 */
void PreviewCanvas::SetStructure(Structure *structure) {

	struc = structure;

	// If we have a new structure to show, let's figure out its centroid so
	// we make sure it's in view.
	// TODO: We also need to get the projection set correctly.  For very large
	// structures, we need to consider the spatial extent in setting the fov.
	if (struc) {
		centroid = CPoint3D(0, 0, 0);
		for (int i = 0; i < struc->GetNumAtoms(); i++) {
			centroid += struc->atoms[i].Position;
		}
		centroid *= 1.0f / struc->GetNumAtoms();
	}

	selected = -1;

	Render();

}

/* ------------------------------------------------------------------------- */

void PreviewCanvas::OnLeftMouseDown(wxMouseEvent& event) {

	int width, height;
	
	GetClientSize(&width, &height);
	
	curr_mouse = event.GetPosition();
	double scaleContent = GetContentScaleFactor();
	curr_mouse.x *= scaleContent;
	curr_mouse.y *= scaleContent;
	prev_mouse = curr_mouse;
	was_dragging = false;

	CaptureMouse();
	Render();

}

/* ------------------------------------------------------------------------- */

/**
 * The atom under the mouse, or -1: the nearest sphere along the ray through
 * the mouse position, for the camera Render draws with (a perspective of
 * `fov`, the eye 10 away from the centroid, turned by global_rotation).
 */
int PreviewCanvas::Pick() {
	if (!struc) return -1;

	int width, height;
	GetClientSize(&width, &height);
	double scaleContent = GetContentScaleFactor();
	width *= scaleContent;
	height *= scaleContent;
	if (width < 1 || height < 1) return -1;

	Camera camera;
	camera.SetPerspective(fov, ((float) width) / height, 0.1f, 1000.0f);
	camera.SetView(global_rotation, centroid, 10.0f);
	Viewport viewport;
	viewport.width = width;
	viewport.height = height;
	Ray ray;
	if (!camera.RayThroughPixel(viewport, (float) curr_mouse.x, (float) curr_mouse.y, ray)) {
		return -1;
	}

	int nearestAtom = -1;
	float nearest = 0.0f;
	for (int i = 0; i < struc->GetNumAtoms(); i++) {
		const mpAtom & atom = struc->atoms[i];
		// The sphere GLPreviewRenderer draws.
		const float radius = gPreferences->GetAtomScale() *
							 gPreferences->GetAtomSize(atom.Type - 1);
		float distance = 0.0f;
		if (ScenePicker::IntersectSphere(ray, atom.Position, radius, distance) &&
			(nearestAtom < 0 || distance < nearest)) {
			nearestAtom = i;
			nearest = distance;
		}
	}
	return nearestAtom;
}

/* ------------------------------------------------------------------------- */

void PreviewCanvas::OnMiddleMouseDown(wxMouseEvent& event) {

	curr_mouse = event.GetPosition();
	double scaleContent = GetContentScaleFactor();
	curr_mouse.x *= scaleContent;
	curr_mouse.y *= scaleContent;
	prev_mouse = curr_mouse;
	was_dragging = false;

	CaptureMouse();
	
}

/* ------------------------------------------------------------------------- */

void PreviewCanvas::OnMouseDrag(wxMouseEvent& event) {

	if (!event.Dragging()) {
		return;
	}

	int width, height;

	GetClientSize(&width, &height);

	prev_mouse = curr_mouse;
	curr_mouse = event.GetPosition();
	double scaleContent = GetContentScaleFactor();
	curr_mouse.x *= scaleContent;
	curr_mouse.y *= scaleContent;
	width *= scaleContent;
	height *= scaleContent;

	was_dragging = true;

	if (event.MiddleIsDown() || (event.LeftIsDown() && event.ShiftDown())) {
		fov += curr_mouse.y - prev_mouse.y;
		if (fov < 1e-6f) {
			fov = 1e-6f;
		}
	}

	else if (event.LeftIsDown()) {
		wxPoint sphere_center;
		sphere_center.x = width / 2;
		sphere_center.y = height / 2;

		long sphere_radius = (long) (std::max(sphere_center.x, sphere_center.y) * 0.9f);
		Matrix4D local_rotation;
		Matrix4D tempcopyMatrix;

		VirtualSphereQD3D(ToScreenPoint(prev_mouse), ToScreenPoint(curr_mouse), ToScreenPoint(sphere_center), sphere_radius,
						  local_rotation, global_rotation);
		MultiplyMatrix(local_rotation, global_rotation, tempcopyMatrix);
		CopyMatrix(tempcopyMatrix, global_rotation);
		OrthogonalizeRotationMatrix(global_rotation);
	}

	Render();
	Refresh(false);

}

// --------------------------------------------------------------------------- 

void PreviewCanvas::OnMiddleMouseUp(wxMouseEvent& /*event*/) {

	if (HasCapture()) {
		ReleaseMouse();
	}

}

// --------------------------------------------------------------------------- 

void PreviewCanvas::OnLeftMouseUp(wxMouseEvent& event) {

	if (HasCapture()) {
		ReleaseMouse();
	}

	if (!event.ShiftDown() && !was_dragging) {
		int lSelected = Pick();
		if (lSelected >= 0 && struc->atoms[lSelected].Type == 1 && struc->FragName.size() <=0) {
			struc->SetPruneAtom(lSelected);
		}
	}

	Render();

}

// --------------------------------------------------------------------------- 

void PreviewCanvas::OnMouseEnterWindow(wxMouseEvent& event) {

	curr_mouse = event.GetPosition();
	double scaleContent = GetContentScaleFactor();
	curr_mouse.x *= scaleContent;
	curr_mouse.y *= scaleContent;
	prev_mouse = curr_mouse;

}

/* ------------------------------------------------------------------------- */

void PreviewCanvas::OnIdle(wxIdleEvent& event) {

	Render();
	event.RequestMore();

}

/* ------------------------------------------------------------------------- */

void PreviewCanvas::OnKey(wxKeyEvent& event) {

	/* std::cout << "event.GetKeyCode(): " << event.GetKeyCode() << std::endl; */
	event.Skip();

}	

/* ------------------------------------------------------------------------- */

BEGIN_EVENT_TABLE(PreviewCanvas, wxGLCanvas)
	EVT_PAINT(PreviewCanvas::OnPaint)
	EVT_SIZE(PreviewCanvas::OnSize)
	/* EVT_CHAR(PreviewCanvas::OnKey) */
	EVT_LEFT_DOWN(PreviewCanvas::OnLeftMouseDown)
	EVT_MIDDLE_DOWN(PreviewCanvas::OnMiddleMouseDown)
	EVT_LEFT_UP(PreviewCanvas::OnLeftMouseUp)
	EVT_MIDDLE_UP(PreviewCanvas::OnMiddleMouseUp)
	EVT_MOTION(PreviewCanvas::OnMouseDrag)
	EVT_ERASE_BACKGROUND(PreviewCanvas::OnErase)
	EVT_ENTER_WINDOW(PreviewCanvas::OnMouseEnterWindow)
	/* EVT_IDLE(PreviewCanvas::OnIdle) */
END_EVENT_TABLE()

/* ------------------------------------------------------------------------- */

