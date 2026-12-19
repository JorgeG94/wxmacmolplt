#ifndef MACMOLPLT_CAMERA_H
#define MACMOLPLT_CAMERA_H

#include "Globals.h"
#include "Geometries.h"

class Camera {
public:
	Camera();

	void SetPerspective(float fovDegrees, float aspectRatio, float nearPlane, float farPlane);
	void SetFrustum(float left, float right, float bottom, float top,
					float nearPlane, float farPlane);
	void SetOrthographic(float left, float right, float bottom, float top,
						 float nearPlane, float farPlane);
	void SetViewSize(float aspectRatio, float windowSize, float fovDegrees);

	const float *GetProjectionMatrix(void) const { return projection; }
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
};

#endif
