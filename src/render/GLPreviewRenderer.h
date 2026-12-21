/*
 * GLPreviewRenderer: draws the structure the builder previews (the atom type
 * and fragment palette) with the legacy OpenGL pipeline.
 *
 * It is not a RenderBackend: the preview has its own lighting (a positional
 * light over the viewer's shoulder), back face culling, smooth spheres from
 * GLU, a fixed eye 10 away from the structure and a prune atom marker, and a
 * backend that drew it from a Scene would change how it looks. It keeps the GL
 * calls out of the canvas until a backend grows such a frame style.
 */

#ifndef GLPREVIEWRENDERER_H
#define GLPREVIEWRENDERER_H

#include "Geometries.h"
#include "Scene.h"

class Bond;
class mpAtom;
class WinPrefs;
struct GLUquadric;

/// What one preview frame shows. The pointers are borrowed for the call.
struct PreviewFrame {
	const mpAtom * atoms = nullptr;
	long atomCount = 0;
	const Bond * bonds = nullptr;
	long bondCount = 0;
	/// The atom marked with a big red X (the one to prune when the structure
	/// is dropped on a bonding site), or -1.
	long pruneAtom = -1;
	const WinPrefs * prefs = nullptr;
	Matrix4D rotation;
	CPoint3D centroid;
	float fieldOfView = 45.0f;	///< degrees
	int width = 0;				///< of the canvas in device pixels
	int height = 0;
	SceneColor background;
};

class GLPreviewRenderer {
public:
	GLPreviewRenderer();
	~GLPreviewRenderer();
	GLPreviewRenderer(const GLPreviewRenderer &) = delete;
	GLPreviewRenderer & operator=(const GLPreviewRenderer &) = delete;

	/// Draws the frame into the current context (the caller presents it). The
	/// first call sets up the context's state.
	void Draw(const PreviewFrame & frame);

private:
	void InitializeContext();
	void DrawAtoms(const PreviewFrame & frame, unsigned int sphereList);

	bool initialized_ = false;
	GLUquadric * quadric_ = nullptr;
};

#endif
