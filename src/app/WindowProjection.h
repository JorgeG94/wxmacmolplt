/*
 * WindowProjection: the maths of gluProject and gluUnProject for a Camera, so
 * that the canvas can turn model coordinates into window positions (and back)
 * without asking OpenGL for the matrices of whatever was drawn last.
 */

#ifndef WINDOWPROJECTION_H
#define WINDOWPROJECTION_H

#include "Camera.h"

class WindowProjection {
public:
	/// The camera's matrices over a viewport of the given size in pixels,
	/// whose lower left corner is the window's (0, 0).
	WindowProjection(const Camera & camera, int viewportWidth, int viewportHeight);

	/// The window coordinates of a model point as gluProject makes them: x
	/// and y in pixels from the lower left corner, z the depth from 0 (near
	/// plane) to 1 (far plane). False for a point the projection cannot
	/// place (on the plane through the eye).
	bool Project(double x, double y, double z, double window[3]) const;

	/// The model point at window coordinates as Project makes them, like
	/// gluUnProject. False when the matrices cannot be inverted.
	bool Unproject(double windowX, double windowY, double windowZ, double model[3]) const;

	/// Row `row` of the model view matrix's rotation, the eye's `row` axis in
	/// model coordinates (as OpenGL's matrix [row], [4 + row], [8 + row]).
	void EyeAxis(int row, double axis[3]) const;

	int ViewportHeight() const { return height; }

private:
	double modelView[16];
	double projection[16];
	double inverse[16];		///< of projection * modelView
	bool invertible;
	int width;
	int height;
};

#endif
