#include "Camera.h"
#include "Math3D.h"

#include <cmath>
#include <cstdio>

namespace {

bool Close(float actual, float expected, float tolerance = 1e-5f) {
	return std::fabs(actual - expected) <= tolerance;
}

} // namespace

int main() {
	Camera camera;
	camera.SetFrustum(-1.0f, 1.0f, -0.5f, 0.5f, 0.1f, 100.0f);
	const float * m = camera.GetProjectionMatrix();
	if (!Close(m[0], 0.1f) || !Close(m[5], 0.2f) ||
		!Close(m[10], -(100.1f / 99.9f)) || !Close(m[11], -1.0f) ||
		!Close(m[14], -(20.0f / 99.9f))) {
		std::fprintf(stderr, "unexpected frustum matrix\n");
		return 1;
	}

	camera.SetViewSize(2.0f, 10.0f, 45.0f);
	m = camera.GetProjectionMatrix();
	for (int i = 0; i < 16; i++) {
		if (!std::isfinite(m[i])) {
			std::fprintf(stderr, "view-size projection contains a non-finite value\n");
			return 2;
		}
	}

	if (!Close(Camera::ZoomFromWheel(10.0f, 120, 120), 10.1f) ||
		!Close(Camera::ZoomFromWheel(10.0f, -120, 120), 9.9f) ||
		!Close(Camera::ZoomByFactor(10.0f, 1.1f), 11.0f)) {
		std::fprintf(stderr, "unexpected zoom calculation\n");
		return 2;
	}

	Matrix4D model;
	Matrix4D result;
	InitRotationMatrix(model);
	Camera::TrackballRotate(ScreenPoint(25, 50), ScreenPoint(75, 50),
							ScreenPoint(50, 50), 50, model, result);
	for (int i = 0; i < 4; i++) {
		for (int j = 0; j < 4; j++) {
			if (!std::isfinite(result[i][j])) {
				std::fprintf(stderr, "trackball produced a non-finite matrix\n");
				return 3;
			}
		}
	}

	{
		// SetView keeps its arguments, for renderers that place the model
		// themselves.
		Camera view;
		Matrix4D rotation;
		InitRotationMatrix(rotation);
		rotation[0][0] = 0.0f;
		rotation[0][1] = 1.0f;
		rotation[1][0] = -1.0f;
		rotation[1][1] = 0.0f;
		view.SetView(rotation, CPoint3D(1.0f, 2.0f, 3.0f), 7.0f);
		if (!Close(view.GetViewRotation()[0][1], 1.0f) ||
			!Close(view.GetViewRotation()[1][0], -1.0f) ||
			!Close(view.GetViewCentroid().y, 2.0f) ||
			!Close(view.GetViewWindowSize(), 7.0f)) {
			std::fprintf(stderr, "SetView arguments not kept\n");
			return 4;
		}
	}

	std::printf("camera tests passed\n");
	return 0;
}
