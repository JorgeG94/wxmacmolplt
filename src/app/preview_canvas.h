#ifndef PREVIEW_CANVAS_H
#define PREVIEW_CANVAS_H

#include "wx/wx.h"
#include "mmp_gl.h"
#include "GLPreviewRenderer.h"
#include "Geometries.h"
#include "build_palette.h"
#include "MyTypes.h"
#include "mmp_gl.h"

class Structure;

class PreviewCanvas : public wxGLCanvas {
	public:
		PreviewCanvas(wxWindow *parent,
					  wxWindowID id = wxID_ANY, int *attributes = 0,
					  const wxPoint& position = wxDefaultPosition,
					  const wxSize& size = wxDefaultSize,
					  long style = wxFULL_REPAINT_ON_RESIZE,
					  const wxString& name = _T("GL Canvas"));
		~PreviewCanvas();
		void Render();
		void SetStructure(Structure *structure);

	private:
		void OnErase(wxEraseEvent& /*event*/) {}
		void OnPaint(wxPaintEvent& event);
		void OnSize(wxSizeEvent& event);
		void OnIdle(wxIdleEvent& event);
		void OnLeftMouseDown(wxMouseEvent& event);
		void OnMiddleMouseDown(wxMouseEvent& event);
		void OnLeftMouseUp(wxMouseEvent& event);
		void OnMiddleMouseUp(wxMouseEvent& event);
		void OnMouseEnterWindow(wxMouseEvent& event);
		void OnMouseDrag(wxMouseEvent& event);
		void OnKey(wxKeyEvent& event);
		/// The index of the atom at curr_mouse, or -1.
		int Pick();
		
		wxPoint curr_mouse;
		wxPoint prev_mouse;
		Matrix4D global_rotation;
		Structure *struc;
		CPoint3D centroid;
		GLPreviewRenderer renderer;
		float fov;
		int selected;
		bool was_dragging;
		wxGLContext *context;

	DECLARE_EVENT_TABLE()
};

#endif
