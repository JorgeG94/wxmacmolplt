#ifndef MACMOLPLT_CAMERA_H
#define MACMOLPLT_CAMERA_H

#include "Globals.h"
#include "Geometries.h"

/// The part of the window the scene is drawn in, in pixels, as OpenGL's
/// viewport: x and y locate the lower left corner.
struct Viewport {
	int x = 0;
	int y = 0;
	int width = 0;
	int height = 0;
};

/// A half line in the model's coordinates: the points origin + direction * t
/// for t >= 0. direction is a unit vector for rays the camera makes.
struct Ray {
	CPoint3D origin;
	CPoint3D direction;
};

class Camera {
public:
	Camera();

	void SetPerspective(float fovDegrees, float aspectRatio, float nearPlane, float farPlane);
	void SetFrustum(float left, float right, float bottom, float top,
					float nearPlane, float farPlane);
	void SetOrthographic(float left, float right, float bottom, float top,
						 float nearPlane, float farPlane);
	void SetViewSize(float aspectRatio, float windowSize, float fovDegrees);
	/// Gives the projection this aspect ratio (width / height) by showing more
	/// in one direction, never less in the other: what was visible stays
	/// visible, centred and unstretched. An aspect ratio that is not a positive
	/// finite number changes nothing.
	void WidenToAspect(float aspectRatio);

	const float *GetProjectionMatrix(void) const { return projection; }

	/// Places the model the way the canvas draws it: the model's point
	/// `centroid` goes to the origin, is rotated by `rotation` (MoleculeData's
	/// TotalRotation, which also carries a translation in its last row) and
	/// then moved `windowSize` away from the camera along its view axis.
	void SetView(const Matrix4D rotation, const CPoint3D & centroid, float windowSize);
	/// The model view matrix SetView made, in OpenGL's column major order
	/// (identity until SetView is called).
	const float *GetModelViewMatrix(void) const { return modelView; }
	/// The arguments of the last SetView (identity, the origin and 0 before
	/// it). A renderer that places the model step by step, or that needs the
	/// molecule's orientation or the zoom, reads them here rather than from
	/// the model, so that it draws from the scene and the camera alone.
	const Matrix4D & GetViewRotation(void) const { return viewRotation; }
	const CPoint3D & GetViewCentroid(void) const { return viewCentroid; }
	float GetViewWindowSize(void) const { return viewWindowSize; }

	/// Where a point of the model lands in the window: x and y in pixels from
	/// the viewport's top left corner (the y axis wx uses; the viewport's own
	/// x and y do not matter), depth the distance
	/// in front of the camera along its view axis. False for a point at or
	/// behind the camera's plane, or when the matrices cannot be used.
	bool ProjectToWindow(const Viewport & viewport, const CPoint3D & point,
						 float & x, float & y, float & depth) const;
	/// The ray through the window position (x, y), in pixels from the
	/// viewport's top left corner, in the model's coordinates. It starts on
	/// the near plane and runs away from the camera. False when the matrices
	/// cannot be inverted or the viewport is empty.
	bool RayThroughPixel(const Viewport & viewport, float x, float y, Ray & ray) const;
	static float ZoomFromWheel(float currentWindowSize, int wheelRotation, int wheelDelta);
	static float ZoomByFactor(float currentWindowSize, float factor);

	static void TrackballRotate(const ScreenPoint & from,
								const ScreenPoint & to,
								const ScreenPoint & center,
								long radius,
								Matrix4D modelRotation,
								Matrix4D result);

private:
	float projection[16];
	float modelView[16];
	Matrix4D viewRotation;
	CPoint3D viewCentroid;
	float viewWindowSize;
};

#endif
